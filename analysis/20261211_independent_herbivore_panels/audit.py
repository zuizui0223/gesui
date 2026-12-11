#!/usr/bin/env python3
"""Fixed independent plant/arthropod source inventory; no ecological response fits."""
import collections as C,csv,hashlib,io,json,pathlib,re,sys,urllib.request,urllib.parse,zipfile
import openpyxl
PINS={
 32196165:{"doi":"10.6084/m9.figshare.32196165","article":"10.1038/s41467-026-75366-1","title_tokens":["stability","bef"]},
 29203865:{"doi":"10.6084/m9.figshare.29203865","article":"10.1111/1365-2656.70318","title_tokens":["stability"]}}
UA="academic original source audit/1.0"
MAX=120*1024**2
MISSING={"","na","nan","null","none"}
def need(x,msg):
    if not x:raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def get(url,cap):
    p=urllib.parse.urlsplit(url);h=p.hostname or ""
    need(p.scheme=="https" and not p.username and not p.password and (h=="figshare.com" or h.endswith(".figshare.com") or h.endswith(".figshareusercontent.com") or h=="api.datacite.org"),"non-Figshare source URL")
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":UA,"Accept-Encoding":"identity"}),timeout=90) as r:
        b=r.read(cap+1);need(len(b)<=cap,"response byte cap")
        return b
def inspect(b,name,depth=0):
    rec={"path":name,"bytes":len(b),"sha256":sha(b)}
    ext=pathlib.PurePosixPath(name).suffix.lower()
    if ext==".zip":
        need(depth<2,"nested archive depth")
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            members=z.infolist()
            need(len({x.filename for x in members})==len(members),"duplicate zip path")
            need(sum(x.file_size for x in members)<500*1024**2,"expanded bytes cap")
            out=[]
            for x in members:
                if x.is_dir():continue
                p=pathlib.PurePosixPath(x.filename)
                need(not p.is_absolute() and ".." not in p.parts,"unsafe zip name")
                out.append(inspect(z.read(x),name+"::"+x.filename,depth+1))
            rec["members"]=out
    elif ext in {".xlsx",".xlsm"}:
        wb=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=False)
        rec["sheets"]=[{"name":w.title,"rows_including_header":w.max_row,"columns":w.max_column,
                        "header":[str(x)[:120] if x is not None else "" for x in next(w.iter_rows(min_row=1,max_row=1,values_only=True),())][:100]} for w in wb]
        wb.close()
    elif ext in {".csv",".tsv",".txt",".md",".r",".rmd",".py",""} and len(b)<40*1024**2:
        try:t=b.decode("utf-8-sig")
        except UnicodeError:
            rec["status"]="ENCODING_REVIEW_REQUIRED";return rec
        if ext in {".csv",".tsv"}:
            try:
                sep="\t" if ext==".tsv" else csv.Sniffer().sniff("\n".join(t.splitlines()[:8]),delimiters=",;\t").delimiter
                rd=csv.reader(io.StringIO(t),delimiter=sep);h=next(rd,[])
                n=bad=0
                for r in rd:n+=1;bad+=int(len(r)!=len(h))
                rec.update({"header":h[:160],"n_columns":len(h),"rows":n,"width_mismatch":bad,"delimiter":sep})
            except csv.Error:rec["status"]="CSV_SCHEMA_REVIEW_REQUIRED"
        elif "readme" in name.lower() or ext in {".md",""}:
            # Source documentation only; no personal contact fields or raw observations.
            rec["source_semantics"]=[line.strip()[:300] for line in t.splitlines() if re.search(r"species|plot|year|abundan|biomass|growth|herbiv|plant|sampling|host|mass|stabil|unit",line,re.I) and not re.search(r"@|e.mail",line,re.I)][:80]
        else:
            rec["source_code_refs"]=[line.strip()[:300] for line in t.splitlines() if re.search(r"read[._]?csv|read[._]?table|readRDS|read_excel|read\.xlsx|load\(|read_delim|read_tsv",line,re.I)][:50]
    elif ext in {".rdata",".rds",".rda",".xls",".pkl",".pickle"}:rec["status"]="BINARY_SCHEMA_REVIEW_REQUIRED"
    return rec
def one(i,expected):
    base=f"https://api.figshare.com/v2/articles/{i}"
    try:
        raw=get(base,4*1024**2);j=json.loads(raw)
        need(j["id"]==i and (j.get("doi") or "").lower().startswith(expected["doi"]),"record identity")
        title=j.get("title") or "";need(all(t in title.lower() for t in expected["title_tokens"]),"source title review")
        version=int(j["version"]);need(version>=1,"version")
        # Bind exact published version before opening files.
        ver=get(base+f"/versions/{version}",4*1024**2);v=json.loads(ver)
        need(v["id"]==i and int(v["version"])==version and (v.get("doi") or "").lower().startswith(expected["doi"]),"version identity")
        lic=v.get("license") or {};lname=(lic.get("name") or "") if isinstance(lic,dict) else str(lic)
        lurl=(lic.get("url") or "") if isinstance(lic,dict) else ""
        print("METADATA_CHECK",json.dumps({"id":i,"version":version,"title":title,"latest_license":j.get("license"),"version_license":lic,"version_file_count":len(v.get("files") or []),"version_doi":v.get("doi")}),flush=True)
        if not lname and lurl:lname=lurl
        def license_ok(s):
            s=s.lower().strip()
            return "cc by" in s or s in {"cc-by-4.0","cc0-1.0"} or "https://creativecommons.org/licenses/by/" in s or "https://creativecommons.org/publicdomain/zero/" in s or "http://creativecommons.org/licenses/by/" in s
        if not license_ok(lname):
            # Official DOI metadata fallback. Require the exact version and a matching rights URI.
            dc={}
            try:
                d=get("https://api.datacite.org/dois/"+v["doi"],4*1024**2)
                dj=json.loads(d)["data"]["attributes"]
                need(dj.get("doi","").lower()==v["doi"].lower(),"DataCite version DOI mismatch")
                dc={"doi":dj["doi"],"sha256":sha(d),"rightsList":dj.get("rightsList",[])}
            except Exception as e:dc={"status":"DATACITE_HOLD","type":type(e).__name__,"reason":str(e)[:180]}
            print("DATACITE_CHECK",json.dumps({"id":i,**dc},ensure_ascii=True),flush=True)
            rights=[x.get("rightsUri") or x.get("rightsIdentifier") or "" for x in dc.get("rightsList",[])]
            good=[x for x in rights if license_ok(x)]
            if good:lname=good[0]
        # Names and file sizes are public catalogue metadata; record even when rights are unresolved.
        print("FILE_METADATA",json.dumps({"id":i,"files":[{"id":f.get("id"),"name":f.get("name"),"size":f.get("size"),"md5":f.get("computed_md5") or f.get("supplied_md5")} for f in v.get("files") or []]}),flush=True)
        need(license_ok(lname),"reuse license review")
        need(not v.get("is_embargoed") and not v.get("is_confidential") and not v.get("is_metadata_record"),"public file gate")
        files=v.get("files",[]);need(files and sum(f["size"] for f in files)<=MAX,"file inventory cap")
        out={"status":"METADATA_PASS","id":i,"title":title,"doi":v.get("doi"),"version":version,"license":lname,"metadata_sha256":sha(ver),"files":[]}
        for f in files:
            rec={"id":f["id"],"name":f["name"],"bytes":f["size"],"expected_md5":f.get("computed_md5") or f.get("supplied_md5")}
            out["files"].append(rec)
            try:
                need(not f.get("is_link_only") and rec["expected_md5"],"file checksum or direct source missing")
                b=get(f["download_url"],f["size"])
                need(len(b)==f["size"] and hashlib.md5(b).hexdigest()==rec["expected_md5"].lower(),"publisher MD5 mismatch")
                rec["inventory"]=inspect(b,f["name"])
                rec["status"]="VERIFIED_BYTES"
            except Exception as e:rec.update(status="FILE_HOLD",error=type(e).__name__,reason=str(e).split("?")[0][:220])
        out["status"]="SOURCE_ACQUIRED_SCHEMA_REVIEW_REQUIRED" if all(f["status"]=="VERIFIED_BYTES" for f in out["files"]) else "PARTIAL_FILE_HOLD"
        return out
    except Exception as e:return {"id":i,"status":"SOURCE_HOLD","error":type(e).__name__,"reason":str(e).split("?")[0][:300]}
def main():
    return {"status":"AUDIT_COMPLETE","sources":[one(i,p) for i,p in PINS.items()],"model_fitted":False,
            "limits":"Schema and original-source inventory only. Require annual physical plot/species measurements, independent resource and consumer sampling, complete effort/zero semantics, actual host identities for consumer-specific opportunity. Wood growth is not leaf resource amount. Do not treat precomputed stability indices as annual species records."}
if __name__=="__main__":
    out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True);j=main()
    (out/"audit.json").write_text(json.dumps(j,indent=2,ensure_ascii=True)+"\n")
    print("HERBIVORE_SOURCE_AUDIT",json.dumps(j,ensure_ascii=True),flush=True)
