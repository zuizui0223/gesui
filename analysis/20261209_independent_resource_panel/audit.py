#!/usr/bin/env python3
"""Source-only repeated-resource panel audit; no ecological effects opened."""
import collections as C,csv,gzip,hashlib,io,json,pathlib,sys,urllib.request,urllib.error,datetime as dt,math
PIN="31716d21d5aad8c27c1d91dd0620149ef42e8836"
BASE=f"https://raw.githubusercontent.com/joseblanuza/EuPPollNet/{PIN}/Data/3_Final_data/"
FILES={"Flower_counts.csv":(20315455,"8543e446a53f3b7cffece76e1699489e7169f7fd"),"Interaction_data.csv.gz":(2373239,"876db2c6fc2aec465be0b69f735922800f202bb2"),"Metadata.csv":(28483,"f9708e2f2b142ab2437a8be9d16e33aaefdef0ed")}
MISSING={"","na","nan","null","none","unknown"}
def value(x):return str(x or "").strip()
def present(x):return value(x).casefold() not in MISSING
def require(v,msg):
    if not v:raise ValueError(msg)
def read_url(u,cap,timeout=60):
    with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"academic-source-audit/1.0"}),timeout=timeout) as r:
        b=r.read(cap+1);require(len(b)<=cap,"response too large");return b
def digest(b):return hashlib.sha256(b).hexdigest()
def load(name):
    n,sha=FILES[name];b=read_url(BASE+name,n)
    require(len(b)==n,"original file size mismatch "+name)
    require(hashlib.sha1(b"blob "+str(n).encode()+b"\0"+b).hexdigest()==sha,"original Git blob mismatch "+name)
    payload=gzip.decompress(b) if name.endswith(".gz") else b
    decoded=payload.decode("utf-8-sig",errors="surrogateescape")
    bad=sum(0xDC80<=ord(ch)<=0xDCFF for ch in decoded)
    reader=csv.DictReader(io.StringIO(decoded))
    return reader,{"size":n,"blob":sha,"sha256":digest(b),"header":reader.fieldnames,"invalid_utf8_bytes":bad}
def fdate(r):
    try:return dt.date(int(r["Year"]),int(r["Month"]),int(r["Day"])).isoformat()
    except (TypeError,ValueError):return None
def day(s):return s[0:10] if len(s)>=10 else ""
def year(d):return int(d[:4])
def counts(d):return len(d)
def corrupted(r):return any(0xDC80<=ord(ch)<=0xDCFF for v in r.values() for ch in str(v or ""))
def spain():
    u="https://zenodo.org/api/records/17362189"
    try:
        j=json.loads(read_url(u,2000000,25));m=j.get("metadata",{})
        require(j.get("id")==17362189 and "REWIRING" in m.get("title","").upper(),"Spain record identity")
        return {"status":"PUBLIC_METADATA","doi":j.get("doi"),"title":m.get("title"),"version":m.get("version"),"access_right":m.get("access_right"),"access":j.get("access"),"files":[{"key":f.get("key"),"size":f.get("size"),"checksum":f.get("checksum")} for f in j.get("files",[])],"no_file_download":True}
    except Exception as e:return {"status":"METADATA_ACCESS_HOLD","error":type(e).__name__,"reason":str(e)[:160]}
def main():
    f,fr=load("Flower_counts.csv")
    require({"Study_id","Network_id","Day","Month","Year","Site_id","Plant_species","Flower_count","Units","Flower_data_merger"}<=set(f.fieldnames),"flower schema mismatch")
    # Count source support, not abundance response. No zero filling missing censuses.
    flower=C.defaultdict(lambda:{"keys":set(),"units":set(),"plants":set(),"n":0})
    flower_year=C.defaultdict(set);fkeys=C.defaultdict(set);fstat=C.Counter();fstud=C.Counter();quarantine=set();quarantine_study=set()
    for r in f:
        fstat["rows"]+=1;fstud[value(r["Study_id"])]+=1
        s,n,d=value(r["Study_id"]),value(r["Network_id"]),fdate(r)
        if corrupted(r):
            require(present(s) and not corrupted({"s":s}),"invalid UTF8 row without recoverable study key")
            if d and present(n) and not corrupted({"n":n}):quarantine.add((s,n,d))
            else:quarantine_study.add(s)
            fstat["invalid_utf8_rows_quarantined"]+=1;continue
        if not d or not present(s) or not present(n):fstat["invalid_site_date"]+=1;continue
        unit,plant=value(r["Units"]),value(r["Plant_species"])
        try:x=float(r["Flower_count"]);valid=math.isfinite(x) and x>=0
        except (ValueError,TypeError):valid=False
        if not valid or not present(unit) or not present(plant):fstat["invalid_count_unit_plant"]+=1;continue
        k=(s,n,d);z=flower[k];z["n"]+=1;z["plants"].add(plant);z["units"].add(unit)
        flower_year[s,n].add(year(d))
        link=value(r["Flower_data_merger"])
        if present(link):
            z["keys"].add(link);fkeys[(s,n,d,link)].add(plant)
        fstat["valid_rows"]+=1
    i,ir=load("Interaction_data.csv.gz")
    require({"Study_id","Network_id","Date","Latitude","Longitude","Sampling_method","Plant_original_name","Plant_accepted_name","Pollinator_accepted_name","Interaction","Flower_data_merger"}<=set(i.fieldnames),"interaction schema mismatch")
    visits=C.defaultdict(lambda:{"n":0,"matched":0,"plants":set(),"consumers":set(),"methods":set(),"coordinates":set()})
    istat=C.Counter();istud=C.Counter()
    for r in i:
        istat["rows"]+=1;istud[value(r["Study_id"])]+=1
        s,n,d=value(r["Study_id"]),value(r["Network_id"]),day(value(r["Date"]))
        if corrupted(r):
            require(present(s) and not corrupted({"s":s}),"invalid UTF8 interaction study key")
            try:dt.date.fromisoformat(d);valid_d=True
            except ValueError:valid_d=False
            if valid_d and present(n) and not corrupted({"n":n}):quarantine.add((s,n,d))
            else:quarantine_study.add(s)
            istat["invalid_utf8_rows_quarantined"]+=1;continue
        try:dt.date.fromisoformat(d)
        except ValueError:istat["invalid_date"]+=1;continue
        if not present(s) or not present(n):istat["invalid_network"]+=1;continue
        # Jan 1 is potentially an imputed date in the author script. Exclude.
        if d[5:]=="01-01":istat["jan1_excluded"]+=1;continue
        k=(s,n,d);z=visits[k];z["n"]+=1
        z["plants"].add(value(r["Plant_accepted_name"]));z["consumers"].add(value(r["Pollinator_accepted_name"]))
        z["methods"].add(value(r["Sampling_method"]));z["coordinates"].add((value(r["Latitude"]),value(r["Longitude"])))
        link=value(r["Flower_data_merger"])
        if present(link) and value(r["Plant_original_name"]) in fkeys.get((s,n,d,link),set()):z["matched"]+=1
    m,mr=load("Metadata.csv");metadata=list(m)
    require("Study_id" in m.fieldnames,"metadata study id")
    require(not any(corrupted(r) for r in metadata),"metadata invalid UTF8")
    meta_ids={value(r["Study_id"]) for r in metadata}
    # Strict same-study/network/day, only single floral unit, single method and coordinate per day.
    # Link-match fraction is a linkage diagnostic, not an ecological endpoint.
    by=C.defaultdict(list);study_day=C.Counter();cohort_counts=C.Counter()
    cohort_counts["quarantined_site_dates"]=len(quarantine)
    for k in sorted((flower.keys() & visits.keys()) - quarantine):
        if k[0] in quarantine_study:cohort_counts["quarantined_study_days"]+=1;continue
        a,b=flower[k],visits[k]
        cohort_counts["same_day_keys"]+=1
        if len(a["units"])!=1 or len(b["methods"])!=1 or len(b["coordinates"])!=1:
            cohort_counts["mixed_units_methods_coordinates"]+=1;continue
        method=next(iter(b["methods"]));coord=next(iter(b["coordinates"]))
        if not present(method) or not all(map(present,coord)):cohort_counts["missing_method_coordinate"]+=1;continue
        if b["matched"]<.8*b["n"]:cohort_counts["below_80pct_exact_link_match"]+=1;continue
        if len(a["plants"])<3:cohort_counts["fewer_than_three_flower_labels"]+=1;continue
        s,n,d=k
        by[s,n,year(d)].append((d,next(iter(a["units"])),method,coord,a["n"],b["n"],b["matched"]))
        study_day[s]+=1
        cohort_counts["qualified_day_keys"]+=1
    sy=C.defaultdict(list)
    for (s,n,y),days in sorted(by.items()):
        # At least 3 source-matched dates; constant unit, method and coordinate.
        if len(days)<3:cohort_counts["year_lt3_days"]+=1;continue
        if len({(d[1],d[2],d[3]) for d in days})!=1:cohort_counts["year_semantics_mixed"]+=1;continue
        sig=(days[0][1],days[0][2],days[0][3])
        sy[s,n,sig].append(y)
    # Require consecutive four-year run with same reported source semantics.
    # This is an upper bound pending study-level verification of effort and floral protocol.
    eligible=C.defaultdict(set);lengths=C.Counter();cohort_rows=[]
    for (s,n,sig),ys in sorted(sy.items()):
        ys=sorted(set(ys));maxrun=run=1
        for a,b in zip(ys,ys[1:]):
            run=run+1 if b==a+1 else 1;maxrun=max(maxrun,run)
        lengths[maxrun]+=1
        if maxrun>=4:
            eligible[s].add((n,sig[2]))
            cohort_rows.append({"study":s,"years":ys,"longest_consecutive":maxrun,"unit":sig[0],"method":sig[1],"n_qualified_years":len(ys)})
    out={"status":"SOURCE_AUDIT_COMPLETE","claim":"structural upper bound only; no abundance effects fitted; original effort and study-year matching not yet certified","source_commit":PIN,"receipts":{"flower":fr,"interaction":ir,"metadata":mr},"flower":dict(fstat),"interaction":dict(istat),"study_counts":{"flower":len(fstud),"interaction":len(istud),"metadata":len(meta_ids)},"flower_site_years":sum(map(len,flower_year.values())),"quarantined_studies":sorted(quarantine_study),"same_day_audit":dict(cohort_counts),"qualified_site_year_semantics":sum(map(len,sy.values())),"longest_run_histogram":dict(lengths),"eligible_study_site_counts":{s:len(v) for s,v in sorted(eligible.items())},"studies_with_at_least_five_sites":sum(len(v)>=5 for v in eligible.values()),"candidate_panels":cohort_rows,"spain":spain()}
    return out
if __name__=="__main__":
    dest=pathlib.Path(sys.argv[1]);dest.mkdir(parents=True,exist_ok=True)
    try:result=main()
    except Exception as e:result={"status":"SOURCE_OR_SCHEMA_HOLD","type":type(e).__name__,"reason":str(e)[:400]}
    (dest/"audit.json").write_text(json.dumps(result,indent=2,ensure_ascii=True)+"\n");print(json.dumps(result,ensure_ascii=False),flush=True)
    if result["status"]!="SOURCE_AUDIT_COMPLETE":raise SystemExit(1)
