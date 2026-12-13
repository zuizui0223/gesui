#!/usr/bin/env python3
"""Pinned original Swiss lakes source, plus separate Como archive metadata. No effect estimates."""
import csv,hashlib,io,json,pathlib,re,sys,urllib.request,urllib.parse,zipfile
import openpyxl
REC=3582838
DOI="10.5281/zenodo.3582838"
KEY="Lake_data.zip"
MD5="3dc4c06c6bcf6c02ebeed47f2b244ff1"
CAP=100*1024**2
def need(ok,msg):
    if not ok:raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def get(url,cap):
    u=urllib.parse.urlsplit(url)
    need(u.scheme=="https" and u.hostname=="zenodo.org" and not u.username and not u.password,"official Zenodo URL")
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"academic source verification/1.0","Accept-Encoding":"identity"}),timeout=90) as r:
        b=r.read(cap+1);need(len(b)<=cap,"byte cap")
    return b
def metadata(rec):
    b=get(f"https://zenodo.org/api/records/{rec}",4*1024**2);j=json.loads(b)
    need(j["id"]==rec,"record ID")
    m=j["metadata"];lic=m.get("license") or {};license=lic.get("id") if isinstance(lic,dict) else str(lic)
    return j,{"id":rec,"doi":j["doi"],"title":m["title"],"license":license,"access_right":m.get("access_right"),"metadata_sha256":sha(b),"files":[{"key":x["key"],"size":x["size"],"checksum":x["checksum"]} for x in j.get("files",[])]}
def table_info(t,ext):
    sample="\n".join(t.splitlines()[:12])
    try:sep="\t" if ext==".tsv" else csv.Sniffer().sniff(sample,delimiters=",;\t").delimiter
    except csv.Error:return {"status":"DELIMITER_REVIEW"}
    rd=csv.reader(io.StringIO(t),delimiter=sep);h=next(rd,[]);rows=bad=0
    for r in rd:rows+=1;bad+=int(len(r)!=len(h))
    return {"header":h[:150],"n_columns":len(h),"rows":rows,"width_mismatch":bad,"delimiter":sep}
def inspect(name,b):
    r={"path":name,"bytes":len(b),"sha256":sha(b)}
    ext=pathlib.PurePosixPath(name).suffix.lower()
    if ext in {".xlsx",".xlsm"}:
        wb=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=False)
        r["sheets"]=[{"name":w.title,"rows_including_header":w.max_row,"columns":w.max_column,"header":[str(x)[:150] if x is not None else "" for x in next(w.iter_rows(min_row=1,max_row=1,values_only=True),())][:100]} for w in wb];wb.close()
    elif ext in {".csv",".tsv",".txt",".r",".md",".rmd",""} and len(b)<50*1024**2:
        try:t=b.decode("utf-8-sig")
        except UnicodeError:
            r["status"]="ENCODING_REVIEW";return r
        if ext in {".csv",".tsv"}:r.update(table_info(t,ext))
        elif ext==".r" or ext==".rmd":
            r["code_refs"]=[x.strip()[:240] for x in t.splitlines() if re.search(r"read[._]?csv|read[._]?table|load\(|read_excel|readRDS",x,re.I)][:30]
        elif "readme" in name.lower() or "meta" in name.lower() or "description" in name.lower():
            r["semantics"]=[x.strip()[:280] for x in t.splitlines() if re.search(r"phytoplankton|zooplankton|lake|phosph|date|biomass|biovolume|abundance|unit|taxon|size|graz",x,re.I) and not re.search(r"@|e.mail",x,re.I)][:70]
        else:r.update(table_info(t,ext))
    elif ext in {".rdata",".rda",".rds",".xls"}:r["status"]="BINARY_SCHEMA_REVIEW"
    return r
def main():
    j,m=metadata(REC)
    need(m["doi"]==DOI and "eight swiss lakes" in m["title"].lower(),"title/DOI")
    need(m["access_right"]=="open" and str(m["license"]).lower()=="cc-by-4.0","public license")
    files=[x for x in j["files"] if x["key"]==KEY]
    need(len(files)==1,"published archive identity")
    f=files[0];n=f["size"];need(0<n<=CAP and f["checksum"]=="md5:"+MD5,"published MD5 or cap")
    b=get(f["links"]["self"],n)
    need(len(b)==n and hashlib.md5(b).hexdigest()==MD5,"archive byte identity")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        mm=z.infolist();need(sum(x.file_size for x in mm)<300*1024**2,"expanded cap")
        need(len({x.filename for x in mm})==len(mm),"duplicate member")
        out=[]
        for x in mm:
            if x.is_dir():continue
            p=pathlib.PurePosixPath(x.filename);need(not p.is_absolute() and ".." not in p.parts,"unsafe member")
            out.append(inspect(x.filename,z.read(x)))
    try:_,como=metadata(17483832)
    except Exception as e:como={"status":"METADATA_HOLD","error":type(e).__name__,"reason":str(e).split("?")[0][:200]}
    return {"status":"SOURCE_ACQUIRED_SCHEMA_REVIEW_REQUIRED","swiss":m,"archive":{"bytes":len(b),"md5":MD5,"sha256":sha(b)},"members":out,"como_metadata":como,"model_fitted":False,"limits":"No taxa or measurement unit equivalence assumed; source inventory only. Full plant and independent grazer date/lake support and zero semantics needed."}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:r={"status":"SOURCE_HOLD","error":type(e).__name__,"reason":str(e).split("?")[0][:300]}
    (o/"audit.json").write_text(json.dumps(r,indent=2,ensure_ascii=True)+"\n");print("SWISS_AUDIT",json.dumps(r,ensure_ascii=True),flush=True)
