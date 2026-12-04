#!/usr/bin/env python3
"""Recover missing family metadata from exact original GBIF species keys, then replay unchanged fit."""
import argparse,concurrent.futures as cf,datetime,hashlib,importlib.util,io,json,pathlib,time,urllib.request,urllib.error,zipfile
import pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261204_basin_tail_host_family/fit.py"
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
assert blob(P.read_bytes())=="44aaf78a37be767b3dd84690adeed130e5f4a0aa"
OLD_SHA="869de892965df84036d19bf81d9a4a9126a8f305856bf1f957f0d213dd0d1001"
EIV_SHA="1d3051d4c527421bec3ec3ba917422a9162afb81cc7f38db0d8130287174a14c"
MEMBER_SHA="ab45f36c0dad047442bb958bcef3135b45014bafec8a70811bcafb6109a02679"
EIV_MEMBER="EU454_PLANT_11511_SOURCE_EIV_EXACT_CROSSWALK.csv"
def inputs(work):
    f=work/"prior222.zip";assert sha(f.read_bytes())==OLD_SHA
    with zipfile.ZipFile(f) as z:
        files=[n for n in z.namelist() if pathlib.PurePosixPath(n).name=="host_family_source.csv"];assert len(files)==1
        old=pd.read_csv(io.BytesIO(z.read(files[0])),dtype=str,keep_default_na=False)
    assert len(old)==824 and old.plantKey.nunique()==824
    assert set(old.family_status)<= {"exact_key","conflict","unresolved"}
    assert ((old.family!="UNKNOWN")==old.family_status.eq("exact_key")).all()
    f=work/"gesui_eiv_source.zip";assert sha(f.read_bytes())==EIV_SHA
    with zipfile.ZipFile(f) as z:b=z.read(EIV_MEMBER)
    assert sha(b)==MEMBER_SHA
    tx=pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False)
    assert len(tx)==11511 and tx.speciesKey.nunique()==11511
    tx=tx.set_index("speciesKey").loc[old.plantKey].reset_index()
    assert ((tx.GBIF_source_status=="OK")&(tx.gbif_rank=="SPECIES")&(tx.gbif_taxon_status=="ACCEPTED")&(tx.gbif_phylum=="Tracheophyta")&(tx.gbif_kingdom=="Plantae")).all()
    assert tx.gbif_canonical_name.ne("").all()
    return old,tx

def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def validate(k,name,obj):
    if not isinstance(obj,dict):return "not_object",""
    if str(obj.get("key"))!=k:return "response_key_mismatch",""
    for field in ("acceptedKey","speciesKey"):
        if field in obj and str(obj[field])!=k:return field+"_mismatch",""
    if str(obj.get("taxonomicStatus","")).upper()!="ACCEPTED":return "not_accepted",""
    if str(obj.get("rank","")).upper()!="SPECIES":return "not_species",""
    if obj.get("kingdom")!="Plantae" or obj.get("phylum")!="Tracheophyta":return "not_vascular_plant",""
    if obj.get("canonicalName")!=name:return "canonical_name_changed",""
    f=obj.get("family");fk=obj.get("familyKey")
    if not isinstance(f,str) or not f.strip() or f.strip().upper()=="UNKNOWN" or not isinstance(fk,int) or fk<=0:return "missing_family",""
    return "accepted",f.strip()

def fetch(item):
    k,name=item;url="https://api.gbif.org/v1/species/"+k
    rec=dict(plantKey=k,original_canonical_name=name,url=url,attempts=[],timestamp_utc=utc(),raw_json=None,body_sha256=None,body_text=None,family="",status="unresolved")
    for i in range(3):
        try:
            req=urllib.request.Request(url,headers={"Accept":"application/json","User-Agent":"gesui-research/1.0 (exact-key taxonomy metadata audit)"})
            with urllib.request.urlopen(req,timeout=15) as f:
                body=f.read();status=int(f.status)
            rec["attempts"].append(dict(status=status))
            rec["body_sha256"]=sha(body);rec["body_text"]=body.decode("utf-8")
            try:obj=json.loads(body)
            except (ValueError,UnicodeError):rec["status"]="invalid_json";break
            rec["raw_json"]=obj;rec["status"],rec["family"]=validate(k,name,obj);break
        except urllib.error.HTTPError as ex:
            rec["attempts"].append(dict(status=int(ex.code)))
            rec["status"]="http_"+str(ex.code)
            if ex.code not in (429,500,502,503,504):break
        except (OSError,TimeoutError) as ex:
            rec["attempts"].append(dict(error=type(ex).__name__))
            rec["status"]="network_error"
        if i<2:time.sleep(2**(i+1))
    rec["timestamp_utc"]=utc();return rec

def selftest():
    obj=dict(key=123,speciesKey=123,taxonomicStatus="ACCEPTED",rank="SPECIES",kingdom="Plantae",phylum="Tracheophyta",canonicalName="A b",family="Fabaceae",familyKey=42)
    assert validate("123","A b",obj)==("accepted","Fabaceae")
    assert validate("124","A b",obj)[0]=="response_key_mismatch"
    assert validate("123","A c",obj)[0]=="canonical_name_changed"
    assert validate("123","A b",dict(obj,taxonomicStatus="SYNONYM"))[0]=="not_accepted"

def acquire(work,out):
    selftest();out.mkdir(parents=True,exist_ok=True);old,tx=inputs(work)
    canonical=tx.set_index("speciesKey").gbif_canonical_name.to_dict()
    todo=sorted(old.loc[(old.family=="UNKNOWN")&(old.family_status=="unresolved"),"plantKey"])
    assert len(todo)>0
    print("ACQUIRE_TARGETS",len(todo),flush=True)
    with cf.ThreadPoolExecutor(max_workers=4) as pool:
        records=list(pool.map(fetch,[(k,canonical[k]) for k in todo]))
    assert [r["plantKey"] for r in records]==todo
    raw="".join(json.dumps(r,ensure_ascii=False,allow_nan=False)+"\n" for r in records).encode("utf-8")
    (out/"raw_responses.jsonl").write_bytes(raw)
    df=pd.DataFrame([{k:r[k] for k in ["plantKey","original_canonical_name","status","family","body_sha256","timestamp_utc"]} for r in records])
    df.to_csv(out/"recovered.csv",index=False)
    s=dict(status="COMPLETE_SOURCE_AUDIT",prior222_sha=OLD_SHA,eiv_sha=EIV_SHA,eiv_member_sha=MEMBER_SHA,
        targets=len(todo),accepted=int(df.status.eq("accepted").sum()),status_counts=df.status.value_counts().to_dict(),
        original_known=int(old.family.ne("UNKNOWN").sum()),original_conflict=int(old.family_status.eq("conflict").sum()),
        raw_sha256=sha(raw),recovered_sha256=sha((out/"recovered.csv").read_bytes()),completed_utc=utc(),
        limits="Current GBIF exact-key metadata, not historical taxonomy; no new record or graph data.")
    (out/"source_receipt.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n")
    print("SOURCE_RECEIPT",json.dumps(s,allow_nan=False),flush=True)

def fit(work,source,out):
    selftest();old,tx=inputs(work);out.mkdir(parents=True,exist_ok=True)
    rec=json.loads((source/"source_receipt.json").read_text());raw=(source/"raw_responses.jsonl").read_bytes()
    assert rec["prior222_sha"]==OLD_SHA and rec["eiv_sha"]==EIV_SHA and rec["eiv_member_sha"]==MEMBER_SHA
    assert sha(raw)==rec["raw_sha256"] and sha((source/"recovered.csv").read_bytes())==rec["recovered_sha256"]
    df=pd.read_csv(source/"recovered.csv",dtype=str,keep_default_na=False)
    records=[json.loads(x) for x in raw.decode("utf-8").splitlines()]
    todo=sorted(old.loc[(old.family=="UNKNOWN")&(old.family_status=="unresolved"),"plantKey"])
    assert list(df.plantKey)==[r["plantKey"] for r in records]==todo
    canonical=tx.set_index("speciesKey").gbif_canonical_name.to_dict()
    recovered={}
    for r in records:
        k=r["plantKey"]
        if r["body_text"] is not None:assert sha(r["body_text"].encode("utf-8"))==r["body_sha256"]
        if r["raw_json"] is not None:
            assert json.loads(r["body_text"])==r["raw_json"]
            assert validate(k,canonical[k],r["raw_json"])==(r["status"],r["family"])
        if r["status"]=="accepted":
            assert validate(k,canonical[k],r["raw_json"])==("accepted",r["family"])
            recovered[k]=r["family"]
    assert len(recovered)==rec["accepted"]==int(df.status.eq("accepted").sum())
    assert dict(zip(df.loc[df.status=="accepted","plantKey"],df.loc[df.status=="accepted","family"]))==recovered
    if not recovered:
        (out/"receipt.json").write_text(json.dumps(dict(status="STOP_NO_VERIFIED_METADATA",source=rec),indent=2))
        print("FINAL_STATUS STOP_NO_VERIFIED_METADATA False",flush=True);return
    spec=importlib.util.spec_from_file_location("prior222",P);p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p)
    original=p.family_map
    oldfam=dict(zip(old.plantKey,old.family));oldstatus=dict(zip(old.plantKey,old.family_status))
    calls=[]
    def enriched(cross,keys):
        f,s=original(cross,keys)
        if len(keys)==824:
            assert set(keys)==set(oldfam) and f==oldfam and s==oldstatus
            assert all(f[k]=="UNKNOWN" and s[k]=="unresolved" for k in recovered)
            for k,v in recovered.items():f[k]=v;s[k]="exact_key_current_gbif"
            calls.append(len(recovered))
        return f,s
    p.family_map=enriched
    try:p.main(work,out)
    finally:p.family_map=original
    assert calls==[len(recovered)]
    r=json.loads((out/"receipt.json").read_text())
    r["metadata_recovery_source_receipt"]=rec;r["prior222_family_source_stop_retained"]=True
    r["limits"]+=" Current exact-key metadata completion after prior STOP; not independent confirmatory study."
    (out/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("RECOVERED_FINAL_STATUS",r["status"],r["joint"],flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--source",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path);ap.add_argument("--phase",choices=["source","fit"],required=True);a=ap.parse_args()
    if a.phase=="source":acquire(a.work,a.source)
    else:assert a.out is not None;fit(a.work,a.source,a.out)
