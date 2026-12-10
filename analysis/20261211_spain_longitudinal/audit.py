#!/usr/bin/env python3
"""Source-only Spain long-term floral resources and visitation inventory."""
import csv, hashlib, io, json, pathlib, re, sys, urllib.request, urllib.parse, zipfile
RECORD=17362189
DOI="10.5281/zenodo.17362189"
KEY="Sup_CODE_Resubmission.zip"
SIZE=9398956
MD5="7243776b1fd8f2b9340321be5e7a4185"
UA="academic source audit/1.0"
def need(b,msg):
    if not b: raise ValueError(msg)
def get(url,cap):
    u=urllib.parse.urlsplit(url)
    need(u.scheme=="https" and u.hostname=="zenodo.org" and not u.username and not u.password,"nonofficial request URL")
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":UA,"Accept-Encoding":"identity"}),timeout=90) as r:
        b=r.read(cap+1); need(len(b)<=cap,"response exceeds byte cap"); return b
def sha(b):return hashlib.sha256(b).hexdigest()
def inspect(z,prefix="",depth=0):
    need(depth<=2,"nested archive depth")
    infos=z.infolist(); need(len({x.filename for x in infos})==len(infos),"duplicate archive name")
    need(sum(x.file_size for x in infos)<=500*1024**2,"expanded archive size limit")
    rows=[]
    for i in infos:
        if i.is_dir():continue
        path=pathlib.PurePosixPath(i.filename)
        need(not path.is_absolute() and ".." not in path.parts and "\\" not in i.filename,"unsafe member path")
        b=z.read(i);n=prefix+i.filename
        r={"path":n,"bytes":len(b),"sha256":sha(b)};rows.append(r)
        ext=path.suffix.lower()
        if ext==".zip":
            with zipfile.ZipFile(io.BytesIO(b)) as sub:rows.extend(inspect(sub,n+"::",depth+1))
        elif ext in {".csv",".tsv",".txt"} and len(b)<40*1024**2:
            try:
                t=b.decode("utf-8-sig")
                sep="\t" if ext==".tsv" else None
                if sep is None:
                    sample="\n".join(t.splitlines()[:8])
                    try:sep=csv.Sniffer().sniff(sample,delimiters=",;\t").delimiter
                    except csv.Error:sep=None
                if sep:
                    rd=csv.reader(io.StringIO(t),delimiter=sep)
                    hdr=next(rd,[]); r["columns"]=[x[:180] for x in hdr][:100]
                    r["rows"]=sum(1 for _ in rd);r["delimiter"]=sep
                else:r["text_schema"]="REVIEW_REQUIRED"
            except UnicodeError:r["text_schema"]="ENCODING_REVIEW_REQUIRED"
        elif ext in {".r",".rmd",".qmd"}:
            try:
                t=b.decode("utf-8-sig")
                # Only code lines referring to import/measurement/aggregation; not data values.
                r["source_code_refs"]=[x.strip()[:360] for x in t.splitlines() if re.search(r"read[._]?csv|read[._]?table|readRDS|load\(|read_excel|read_delim|read\.xlsx|flower|floral|sampling|effort|abund|phenolog",x,re.I)][:45]
            except UnicodeError:r["text_schema"]="ENCODING_REVIEW_REQUIRED"
        elif ext in {".rdata",".rda",".rds",".xlsx",".xls"}:r["binary_schema"]="REVIEW_REQUIRED"
    return rows
def main(out):
    raw=get(f"https://zenodo.org/api/records/{RECORD}",2*1024**2)
    j=json.loads(raw);m=j["metadata"]
    need(j.get("id")==RECORD and j.get("doi")==DOI,"record/DOI drift")
    need("PLANT-POLLINATOR INTERACTION REWIRING" in m["title"].upper(),"title mismatch")
    rights=m.get("access_right")
    access=j.get("access") or {}
    license=m.get("license")
    lic=license.get("id") if isinstance(license,dict) else str(license)
    need(rights=="open" and access.get("files","public") in {"public","open"},"file access is not publicly open")
    need(str(lic).lower().replace("_","-") in {"cc-by-4.0","cc-by-4.0-international"},"license review required")
    fs=[x for x in j.get("files",[]) if x.get("key")==KEY]
    need(len(fs)==1,"file identity")
    f=fs[0];need(f.get("size")==SIZE and f.get("checksum")=="md5:"+MD5,"file metadata changed")
    url=(f.get("links") or {}).get("self")
    need(isinstance(url,str),"public API download URL unavailable")
    b=get(url,SIZE);need(len(b)==SIZE and hashlib.md5(b).hexdigest()==MD5,"archive bytes mismatch")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        inventory=inspect(z)
        readme=z.read("Sup_CODE/Readme").decode("utf-8",errors="replace")
        code_refs={}
        for name in ("Figure4_Table1_FigS5.py","Functions.py","Figure2.py","Table_S2.py","Fig_S10_S11_S12_TableS4.py","Fig_S8_S9.py"):
            t=z.read("Sup_CODE/Code/"+name).decode("utf-8",errors="replace")
            lines=t.splitlines()
            ix=set()
            for k,line in enumerate(lines):
                if re.search(r"Abn_Pheno|AbundanceP|P_Abn|A_Abn|Ilist_byyear|Abundance\b|sampling effort",line):
                    ix.update(range(max(0,k-1),min(len(lines),k+2)))
            code_refs[name]=[str(i+1)+": "+lines[i][:300] for i in sorted(ix)][:130]
        # Source presence and key coverage only, not effect magnitudes.
        panels={}
        for name,keys in [("Abn_Pheno_P.csv",["Site_ID","Year","Plant_gen_sp"]),("Abn_Pheno.csv",["Site_ID","Year","Pol_gen_sp"]),("Ilist_byyear.csv",["Site_ID","Year","Plant_gen_sp","Pollinator_gen_sp"]),("Overlap_matrices.csv",["Site_ID","Year","Plant_gen_sp","Pollinator_gen_sp"])]:
            rd=csv.DictReader(io.StringIO(z.read("Sup_CODE/Data/"+name).decode("utf-8-sig")))
            rr=[tuple(r[k] for k in keys) for r in rd]
            groups={}
            for site,y,*rest in rr:groups.setdefault(site,set()).add(y)
            panels[name]={"key_rows":len(rr),"unique_keys":len(set(rr)),"site_count":len(groups),"site_year_counts":sorted(len(ys) for ys in groups.values()),"year_literals":sorted(set(r[1] for r in rr))}
        print("SEMANTICS",json.dumps({"readme":readme,"code_refs":code_refs,"panels":panels},ensure_ascii=True),flush=True)
    # No raw bytes are committed, uploaded, or rehosted. Only source inventory.
    return {"status":"SOURCE_ACQUIRED_SCHEMA_REVIEW_REQUIRED","doi":DOI,"title":m["title"],"access_right":rights,"license":lic,"metadata_sha256":sha(raw),"archive":{"key":KEY,"size":SIZE,"md5":MD5,"sha256":sha(b)},"members":inventory,"source_key_support":panels,"ecological_model_fitted":False}
if __name__=="__main__":
    out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    try:r=main(out)
    except Exception as e:r={"status":"SOURCE_HOLD","type":type(e).__name__,"reason":str(e).split("?")[0][:250],"ecological_model_fitted":False}
    (out/"audit.json").write_text(json.dumps(r,indent=2,ensure_ascii=True)+"\n")
    print(json.dumps(r,ensure_ascii=True),flush=True)
    if r["status"]=="SOURCE_HOLD":raise SystemExit(1)
