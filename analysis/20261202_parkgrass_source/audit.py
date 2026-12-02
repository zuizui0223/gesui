#!/usr/bin/env python3
"""Official public Park Grass source audit; no ecological inference or raw rehosting."""
import hashlib,io,json,pathlib,re,sys,zipfile
from urllib.parse import urljoin,urlsplit,unquote
import pandas as pd
import requests
from bs4 import BeautifulSoup
from openpyxl import load_workbook
OUT=pathlib.Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
S=requests.Session();S.headers["User-Agent"]="gesui-academic-source-audit/1.0 (public metadata and downloadable research data)"
SPECS=[
("flowers","10.23637/rpg5-fspecies_2223-01","flowering plant"),
("visits","10.23637/rpg5-PGinsects_2223-1","insect pollinator"),
("plants1991","10.23637/rpg5-species_1991-2000-01","species"),
("plants2010","10.23637/rpg5-species_2010-2012-01","species"),
("timeline","10.23637/rpg5-PGtimeline-1856-2025-01","timeline"),
("ph","10.23637/rpg5-PGsoilpH-1876-2023-01","soil ph"),
("yield","10.23637/rpg5-PGYields19652024-2","yield")]
LIMIT=64*1024*1024
def allowed(url):
    p=urlsplit(url);h=(p.hostname or "").lower()
    return p.scheme=="https" and p.username is None and p.password is None and p.port in (None,443) and (h in ("doi.org","api.datacite.org","era.rothamsted.ac.uk","www.era.rothamsted.ac.uk","repository.rothamsted.ac.uk","rothamsted.ac.uk","www.rothamsted.ac.uk","data.rothamsted.ac.uk") or h.endswith(".rothamsted.ac.uk"))
def get(url,cap=LIMIT):
    trail=[]
    for _ in range(8):
        if not allowed(url):raise ValueError("unapproved redirect: "+urlsplit(url).netloc)
        with S.get(url,timeout=(12,40),stream=True,allow_redirects=False) as r:
            trail.append(dict(url=r.url,status=r.status_code))
            if r.is_redirect:
                url=urljoin(r.url,r.headers["location"]);continue
            r.raise_for_status();b=bytearray()
            for c in r.iter_content(65536):
                b.extend(c)
                if len(b)>cap:raise ValueError("download size cap")
            return bytes(b),r.url,r.headers.get("Content-Type",""),trail
    raise RuntimeError("redirect limit")
def digest(b):return hashlib.sha256(b).hexdigest()
def colinfo(d):
    cols=[]
    for j,k in enumerate(d.columns):
        a=d.iloc[:,j].dropna();s=dict(name=str(k),dtype=str(a.dtype),nonmissing=len(a),unique=int(a.nunique()))
        if a.nunique()<=12:s["levels"]=[str(v)[:120] for v in a.unique()]
        cols.append(s)
    return dict(rows=len(d),columns=len(d.columns),schema=cols)
def inspect(name,b,depth=0):
    low=name.lower().split("?")[0]
    if depth>2:raise ValueError("nested depth cap")
    if b.startswith(b"PK") and low.endswith((".xlsx",".xlsm")):
        wb=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        res={}
        for w in wb.worksheets:
            top=[[str(x)[:140] if x is not None else None for x in row] for row in w.iter_rows(min_row=1,max_row=min(5,w.max_row or 5),max_col=min(25,w.max_column or 25),values_only=True)]
            res[w.title]=dict(rows=w.max_row,columns=w.max_column,first_rows=top)
        wb.close();return dict(kind="xlsx",sheets=res)
    if b.startswith(b"PK"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            if sum(x.file_size for x in z.infolist())>128*1024*1024:raise ValueError("expanded zip cap")
            assert z.testzip() is None
            res={}
            for i in z.infolist():
                if i.is_dir():continue
                n=i.filename
                rec=dict(bytes=i.file_size)
                if n.lower().endswith((".csv",".tsv",".json",".xlsx",".txt",".md")):
                    x=z.read(n);rec["sha256"]=digest(x)
                    try:rec["schema"]=inspect(n,x,depth+1)
                    except Exception as e:rec["error"]=type(e).__name__+": "+str(e)[:200]
                res[n]=rec
            return dict(kind="zip",members=res)
    if low.endswith(".json"):
        j=json.loads(b)
        if isinstance(j,dict) and "resources" in j:
            return dict(kind="frictionless",title=j.get("title"),licenses=j.get("licenses"),resources=[{k:r.get(k) for k in ("name","path","format","schema","mediatype","bytes","hash") if k in r} for r in j["resources"]])
        return dict(kind="json",keys=list(j)[:100] if isinstance(j,dict) else None,n=len(j))
    if low.endswith((".csv",".tsv")):
        if re.search(br"<(?:!doctype|html)\b",b[:2000],re.I):raise ValueError("HTML masquerading as data")
        d=pd.read_csv(io.BytesIO(b),sep="\t" if low.endswith(".tsv") else ",",encoding="utf-8-sig",low_memory=False)
        return dict(kind="table",**colinfo(d))
    if low.endswith((".txt",".md")):
        return dict(kind="text",preview=b.decode("utf-8",errors="replace")[:10000])
    return dict(kind="unparsed",first_bytes_hex=b[:16].hex())

def audit(label,doi,hint):
    r=dict(label=label,doi=doi,status="SOURCE_STOP",files=[],attempts=[],metadata=None)
    landing=None;rights=[];metadata_urls=[]
    try:
        b,u,ct,t=get("https://api.datacite.org/dois/"+doi.lower(),2*1024*1024)
        m=json.loads(b)["data"]["attributes"]
        assert str(m["doi"]).casefold()==doi.casefold()
        titles=[x["title"] for x in m.get("titles",[])]
        assert any("park grass" in x.lower() and hint in x.lower() for x in titles),titles
        rights=m.get("rightsList",[]);landing=m.get("url")
        metadata_urls=m.get("contentUrl") or []
        r["metadata"]={k:m.get(k) for k in ["doi","titles","creators","publicationYear","publisher","rightsList","url","contentUrl","relatedIdentifiers","version"]}
        r["metadata_sha256"]=digest(b);r["attempts"].append(dict(stage="datacite",trail=t))
    except Exception as e:r["attempts"].append(dict(stage="datacite",error=type(e).__name__+": "+str(e)[:450]))
    urls=list(dict.fromkeys([x for x in [landing,"https://doi.org/"+doi] if x]))
    candidates={}
    for v in metadata_urls:
        if isinstance(v,str) and allowed(v):candidates[v]="DataCite contentUrl"
    for url in urls:
        try:
            b,u,ct,t=get(url,4*1024*1024);s=BeautifulSoup(b,"html.parser")
            title=s.title.get_text(" ",strip=True) if s.title else ""
            txt=s.get_text(" ",strip=True)
            # Explicit matching DOI on official landing, or authenticated DataCite landing URL.
            verified=doi.casefold() in txt.casefold() or (r["metadata"] is not None and url==landing)
            if not verified or "park grass" not in txt.casefold():raise ValueError("landing DOI/title not verified")
            r["landing"]=u;r["landing_sha256"]=digest(b);r["title"]=title
            r["attempts"].append(dict(stage="landing",trail=t))
            # Capture public metadata and terms context, not accept any form.
            terms=[]
            for pat in [r"conditions of use",r"creative commons",r"licen[cs]e",r"download",r"dataset contains"]:
                for a in list(re.finditer(pat,txt,re.I))[:4]:
                    terms.append(txt[max(0,a.start()-100):a.end()+350])
            r["landing_terms"]=terms
            r["forms"]=[dict(action=urljoin(u,f.get("action","")),method=f.get("method","get"),inputs=[{k:x.get(k) for k in ("name","type","required") if x.has_attr(k)} for x in f.select("input,button")]) for f in s.select("form")]
            links=[]
            for a in s.select("a[href]"):
                h=urljoin(u,a["href"]);text=a.get_text(" ",strip=True)
                if not allowed(h):continue
                l=dict(url=h,label=text[:180]);path=urlsplit(h).path.lower()
                if re.search(r"\.(zip|csv|tsv|xlsx|xlsm|json)(?:$|/)",path):
                    candidates[h]=text or "explicit file link"
                elif re.search(r"download|frictionless|data package|conditions of use|licen[cs]e",text,re.I):
                    links.append(l)
                    # GET only; no form submissions or non-advertised endpoints.
                    if re.search(r"download",text,re.I) and not re.search(r"guidance|condition|how to|register|terms|license",text,re.I):
                        candidates[h]=text
            r["related_links"]=links[:40]
            break
        except Exception as e:r["attempts"].append(dict(stage="landing",url=url,error=type(e).__name__+": "+str(e)[:450]))
    # Only download if provider openly licenses reuse or page explicitly provides public download.
    # No click-through or registration circumvention; don't submit forms. Save summaries only.
    r["candidate_links"]=candidates
    for u,lab in list(candidates.items())[:10]:
        try:
            b,v,ct,t=get(u)
            name=unquote(urlsplit(v).path.rsplit("/",1)[-1])
            if not name:name=unquote(urlsplit(u).path.rsplit("/",1)[-1])
            if re.search(br"<(?:!doctype|html)\b",b[:2000],re.I) or "text/html" in ct.lower():
                s=BeautifulSoup(b,"html.parser")
                r["attempts"].append(dict(stage="download",url=u,status="HTML_NOT_DATA",title=s.title.get_text(" ",strip=True) if s.title else "",trail=t))
                continue
            if not re.search(r"\.(zip|csv|tsv|xlsx|xlsm|json)$",name,re.I):
                if b.startswith(b"PK"):name=name+".zip"
                elif "csv" in ct.lower():name=name+".csv"
                elif "json" in ct.lower():name=name+".json"
                else:raise ValueError("unverified data format")
            sc=inspect(name,b)
            r["files"].append(dict(name=name,label=lab,url=v,bytes=len(b),sha256=digest(b),schema=sc,trail=t))
        except Exception as e:r["attempts"].append(dict(stage="download",url=u,error=type(e).__name__+": "+str(e)[:450]))
    r["status"]="ACQUIRED_SCHEMA_REVIEW_REQUIRED" if r["files"] else ("METADATA_ONLY_STOP" if r.get("landing") or r["metadata"] else "SOURCE_STOP")
    return r

for label,doi,hint in SPECS:
    try:r=audit(label,doi,hint)
    except Exception as e:r=dict(label=label,doi=doi,status="SOURCE_STOP",error=type(e).__name__+": "+str(e)[:500])
    (OUT/(label+".json")).write_text(json.dumps(r,indent=2,ensure_ascii=False,default=str)+"\n")
    print("SOURCE",label,r["status"],flush=True)
    print("RECEIPT",label,json.dumps(r,ensure_ascii=False,default=str)[:26000],flush=True)
print("FINAL_STATUS SOURCE_AUDIT_FINISHED",flush=True)
