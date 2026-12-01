#!/usr/bin/env python3
"""Source-only audit for whole-community aquatic nutrient manipulations.
No ecological model; provider metadata and file checksum verification first."""
import hashlib, io, json, pathlib, sys, time, zipfile
from urllib.parse import quote,urljoin
import pandas as pd
import requests
from openpyxl import load_workbook

OUT=pathlib.Path(sys.argv[1]); OUT.mkdir(parents=True,exist_ok=True)
S=requests.Session()
S.headers.update({"User-Agent":"gesui-source-audit/1.0 (published scientific dataset reproducibility)", "Accept":"*/*"})
LIMIT=65_000_000
def download(url):
    error=None
    for i in range(2):
        try:
            with S.get(url,timeout=(15,90),stream=True) as r:
                r.raise_for_status()
                b=bytearray()
                for chunk in r.iter_content(65536):
                    b.extend(chunk)
                    if len(b)>LIMIT: raise ValueError("file exceeds fixed size cap")
                return bytes(b),r.url,r.headers.get("content-type","")
        except (requests.RequestException,ValueError) as e:
            error=e
            if i==0: time.sleep(2)
    raise error

def jget(url):
    b,final,_=download(url); return json.loads(b),final,hashlib.sha256(b).hexdigest()

def file_receipt(name,b,url,md5=None):
    actual=hashlib.md5(b).hexdigest()
    if md5 is not None and actual.lower()!=md5.lower(): raise ValueError("MD5 mismatch "+name)
    return dict(name=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),md5=actual,provider_md5=md5,url=url)

def tab_summary(df):
    cols=[]
    for i,c in enumerate(df.columns):
        v=df.iloc[:,i]
        a=v.dropna()
        n=int(a.nunique())
        item=dict(name=str(c),dtype=str(v.dtype),nonmissing=int(a.size),unique=n)
        # Low-cardinality metadata levels only; never export long raw arrays.
        if n<=16: item["levels"]=[str(x)[:160] for x in a.unique().tolist()]
        cols.append(item)
    return dict(rows=int(len(df)),columns=int(len(df.columns)),schema=cols)

def inspect(name,b):
    low=name.lower()
    if low.endswith((".csv",".tsv",".txt")):
        if "description" in low or "readme" in low:
            return dict(description=b.decode("utf-8",errors="replace")[:14000])
        sep="\t" if low.endswith(".tsv") else None
        for encoding in ["utf-8-sig","latin1"]:
            try:
                df=pd.read_csv(io.BytesIO(b),sep=sep,engine="python",encoding=encoding)
                if len(df.columns)<2: return dict(text_preview=b.decode(encoding,errors="replace")[:1200])
                return tab_summary(df)
            except Exception as e: err=e
        return dict(parse_error=str(err)[:500])
    if low.endswith((".xlsx",".xlsm")):
        x=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        sheets={}
        for w in x.worksheets:
            # record literal top cells as a schema preview; no assumption about header rows
            top=[[None if v is None else str(v)[:120] for v in row] for row in w.iter_rows(min_row=1,max_row=min(5,w.max_row),max_col=min(w.max_column,25),values_only=True)]
            sheets[w.title]={"rows":w.max_row,"columns":w.max_column,"first_rows":top}
            try:
                df=pd.read_excel(io.BytesIO(b),sheet_name=w.title,engine="openpyxl")
                sheets[w.title]["header1_summary"]=tab_summary(df)
            except Exception as e: sheets[w.title]["parse_error"]=str(e)[:500]
        x.close()
        return dict(sheets=sheets)
    if low.endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert z.testzip() is None
            inventory=[dict(name=x.filename,bytes=x.file_size) for x in z.infolist() if not x.is_dir()]
            selected={}
            for x in inventory:
                n=x["name"]; q=n.lower()
                if x["bytes"]<=LIMIT and (("raw_data/" in q and q.endswith((".csv",".txt"))) or ("derived_data/" in q and q.endswith("ma_database_processed.csv")) or (len(inventory)<=15 and q.endswith((".csv",".xlsx",".txt",".tsv")))):
                    selected[n]=inspect(n,z.read(n))
            return dict(zip_inventory=inventory,selected=selected)
    return dict(inspection="format not parsed")

def fetch_figshare():
    meta,url,sha=jget("https://api.figshare.com/v2/articles/11791287")
    doi=meta.get("doi","")
    assert doi.startswith("10.6084/m9.figshare.11791287"),doi
    print("FIGSHARE_METADATA",json.dumps({"title":meta.get("title"),"version":meta.get("version"),"files":[{k:f.get(k) for k in ["id","name","size","download_url","computed_md5"]} for f in meta["files"]]},ensure_ascii=False),flush=True)
    result=dict(doi=doi,version=meta.get("version"),title=meta.get("title"),description=meta.get("description"),metadata_url=url,metadata_sha256=sha,files=[])
    for f in meta["files"]:
        b,final,ctype=download(f["download_url"])
        checksum=f.get("computed_md5") or f.get("supplied_md5")
        r=file_receipt(f["name"],b,final,checksum)
        assert int(f["size"])==len(b)
        r["schema"]=inspect(f["name"],b)
        result["files"].append(r)
    if not result["files"]: raise ValueError("no Figshare files")
    return result

def fetch_zenodo():
    meta,url,sha=jget("https://zenodo.org/api/records/10372444")
    assert str(meta["id"])=="10372444"
    f=[f for f in meta["files"] if f.get("checksum")=="md5:14d7f1d6430873247a77ccca550aa4bf"]
    assert len(f)==1
    f=f[0]
    b,final,_=download(f["links"]["self"])
    r=file_receipt(f["key"],b,final,"14d7f1d6430873247a77ccca550aa4bf")
    assert len(b)==int(f["size"])
    r["schema"]=inspect(f["key"],b)
    return dict(doi="10.5281/zenodo.10372444",title=meta["metadata"]["title"],metadata_url=url,metadata_sha256=sha,files=[r])

def link(meta, name, base):
    l=meta["_links"][name]
    if isinstance(l,list): l=l[0]
    return urljoin(base,l["href"])

def fetch_dryad():
    doi="doi:10.5061/dryad.f8qm2d7"
    api="https://datadryad.org/api/v2/datasets/"+quote(doi,safe="")
    meta,url,sha=jget(api)
    assert str(meta.get("identifier","")).lower()==doi.lower()
    ver,vurl,vsha=jget(link(meta,"stash:version",url))
    fl,furl,fsha=jget(link(ver,"stash:files",vurl))
    files=fl["_embedded"]["stash:files"]
    expected={"Bg_byAnnual.csv","Bg_bySeason.csv","Factors_byAnnual.csv","Factors_bySeason.csv"}
    assert {pathlib.PurePosixPath(f["path"]).name for f in files}==expected
    result=dict(doi=doi,version=ver.get("versionNumber"),title=meta.get("title"),metadata_url=url,metadata_sha256=sha,version_url=vurl,version_sha256=vsha,filelist_url=furl,filelist_sha256=fsha,files=[])
    for f in files:
        name=pathlib.PurePosixPath(f["path"]).name
        b,final,_=download(link(f,"stash:download",furl))
        md5=None
        if str(f.get("digestType","")).lower()=="md5": md5=f.get("digest")
        r=file_receipt(name,b,final,md5)
        if f.get("size") is not None: assert len(b)==int(f["size"])
        if str(f.get("digestType","")).lower()=="sha-256":
            assert r["sha256"]==f["digest"]
        r["schema"]=inspect(name,b); result["files"].append(r)
    return result

if __name__=="__main__":
    allr={}
    for key,fn in [("figshare_china",fetch_figshare),("dryad_demi",fetch_dryad),("zenodo_neijnens",fetch_zenodo)]:
        try:
            result=fn()
            result["status"]="ACQUIRED_SCHEMA_REVIEW_REQUIRED"
        except Exception as e:
            result=dict(status="SOURCE_STOP",error=type(e).__name__+": "+str(e)[:1000])
        allr[key]=result
        (OUT/(key+".json")).write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
        print("SOURCE",key,result["status"],flush=True)
        if "error" in result: print("ERROR",result["error"],flush=True)
        for f in result.get("files",[]):
            print("FILE",json.dumps({k:f[k] for k in ["name","bytes","sha256","provider_md5"]},ensure_ascii=False),flush=True)
            schema=f["schema"]
            if "sheets" in schema:
                print("SHEETS",json.dumps({k:{"rows":v["rows"],"columns":v["columns"],"first_rows":v["first_rows"],"headers":[c["name"] for c in v.get("header1_summary",{}).get("schema",[])]} for k,v in schema["sheets"].items()},ensure_ascii=False),flush=True)
            if "schema" in schema:
                print("SCHEMA",json.dumps(schema,ensure_ascii=False),flush=True)
            if "selected" in schema:
                for n,s in schema["selected"].items():
                    print("ZIP_SCHEMA",n,json.dumps(s,ensure_ascii=False),flush=True)
    print("FINAL_STATUS",json.dumps({k:v["status"] for k,v in allr.items()}),flush=True)
