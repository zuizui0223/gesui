#!/usr/bin/env python3
"""Acquire independent original study data and report exact schema; no inferred effects.
Source panel frozen before payload access. Separate manipulated fertilizer from
cross-host chemistry and field occupancy. Never bypass access restrictions.
"""
import csv, hashlib, io, json, re, zipfile, argparse
from collections import Counter
from pathlib import Path
from urllib.request import Request,urlopen
from urllib.error import HTTPError,URLError
from urllib.parse import quote

SOURCES={
 "audusseau2015":{"doi":"10.5061/dryad.cc3jg","paper":"10.1371/journal.pone.0124616","design":"N/P factorial on Urtica; three butterfly species"},
 "grutters2017":{"doi":"10.5061/dryad.8ct25","design":"Aquatic moth feeding across 11 macrophytes, plant CNP and consumed biomass; cross-host, not fertilizer experiment","files":["caterpillar.txt","plantCNP.txt"]},
 "fertilizer_mycorrhiza":{"doi":"10.5061/dryad.6djh9w10m","design":"Fertilizer formulation/quantity and mycorrhiza; Trichoplusia ni six-day performance; not pure N contrast"}
}
BASE="https://datadryad.org"
def fetch(url,limit=8_000_000):
    req=Request(url,headers={"User-Agent":"gesui-source-audit/1.0","Accept":"*/*"})
    with urlopen(req,timeout=45) as res:b=res.read(limit+1)
    if len(b)>limit:raise ValueError("response exceeds guard")
    return b
def api(path):
    if path.startswith(BASE):return path
    if not path.startswith("/api/v2/"):raise ValueError("Unexpected API path "+path)
    return BASE+path
def sha(b):return hashlib.sha256(b).hexdigest()
def read_schema(b,name):
    if Path(name).suffix.lower() not in {".csv",".tsv",".txt"}:return {}
    s=None
    for enc in ("utf-8-sig","latin1"):
        try:s=b.decode(enc);break
        except UnicodeDecodeError:pass
    try:
        d=csv.Sniffer().sniff(s[:8192],delimiters=",;\t")
        r=csv.reader(io.StringIO(s),d);h=next(r);rows=[x for x in r if any(x)]
        if not h or len(h)<2:return {}
        out={"header":h,"n_rows":len(rows),"width_counts":dict(Counter(map(len,rows)))}
        # Source structure, not outcome modeling. Restrict examples to
        # categorical design columns, and report labels with exact spelling.
        for i,k in enumerate(h):
            if re.search(r"species|treatment|fertiliz|group|block|family|stage|plant|diet|mycorrh|replicate|host",k,re.I):
                vals=Counter(x[i] for x in rows if len(x)==len(h))
                if len(vals)<=40:out.setdefault("design_labels",{})[k]=dict(vals)
        return out
    except (csv.Error,StopIteration,TypeError):return {}
def audit(key,spec,out):
    p=out/key;p.mkdir(parents=True,exist_ok=True)
    d={"study":key,**spec,"status":"HOLD"}
    try:
        root="/api/v2/datasets/"+quote("doi:"+spec["doi"],safe="")
        b=fetch(api(root));meta=json.loads(b);(p/"dataset.json").write_bytes(b)
        if spec["doi"].lower() not in str(meta.get("identifier","")).lower():raise ValueError("DOI mismatch")
        b=fetch(api(root+"/versions"));versions=json.loads(b);(p/"versions.json").write_bytes(b)
        rows=versions.get("_embedded",{}).get("stash:versions",[])
        vs=[v for v in rows if v.get("curationStatus")=="Published" and v.get("visibility")=="public" and isinstance(v.get("versionNumber"),int)]
        d["versions"]=[{"version":v.get("versionNumber"),"date":v.get("publicationDate"),"self":v.get("_links",{}).get("self",{}).get("href")} for v in vs]
        if not vs:raise ValueError("No public published versions")
        maxv=max(v["versionNumber"] for v in vs)
        selected=[v for v in vs if v["versionNumber"]==maxv]
        if len(selected)!=1:raise ValueError("Ambiguous latest version")
        v=selected[0];d["version"]=maxv;vp=v["_links"]["self"]["href"]
        if not re.fullmatch(r"/api/v2/versions/\d+",vp):raise ValueError("Unexpected version href")
        d["version_path"]=vp
        b=fetch(api(vp+"/files?per_page=100"));m=json.loads(b);(p/"files.json").write_bytes(b)
        files=m.get("_embedded",{}).get("stash:files",[])
        if not files or m.get("total",len(files))>len(files):raise ValueError("Incomplete file manifest")
        d["file_manifest"]=[{k:x.get(k) for k in ("path","size","digest","digestType")} for x in files]
        if not set(spec.get("files",[]))<={Path(x["path"]).name for x in files}:raise ValueError("Expected filenames missing")
        b=fetch(api(vp+"/download"))
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            d["files"]=[]
            for x in files:
                name=Path(x["path"]).name
                matches=[n for n in z.namelist() if not n.endswith("/") and Path(n).name==name]
                if len(matches)!=1:raise ValueError("Ambiguous or missing payload "+name)
                zi=z.getinfo(matches[0])
                if zi.file_size>8_000_000:raise ValueError("Member exceeds guard")
                raw=z.read(zi)
                if len(raw)!=int(x["size"]):raise ValueError("Size mismatch "+name)
                algo=str(x.get("digestType","")).lower().replace("-","")
                if algo not in {"md5","sha1","sha256"} or not x.get("digest"):raise ValueError("Missing usable publisher digest "+name)
                if hashlib.new(algo,raw).hexdigest().lower()!=x["digest"].lower():raise ValueError("Digest mismatch "+name)
                d["files"].append({"name":name,"bytes":len(raw),"sha256":sha(raw),"publisher_digest_verified":True,"schema":read_schema(raw,name)})
            (p/"source.zip").write_bytes(b)
            d["archive_sha256"]=sha(b)
            d["status"]="RAW_SOURCE_VERIFIED_SCHEMA_ONLY"
    except (HTTPError,URLError,TimeoutError,ValueError,KeyError,TypeError,zipfile.BadZipFile) as e:
        d["error"]=str(e);d["status"]="HOLD_SOURCE_ACCESS_OR_VALIDATION"
    print("SOURCE_AUDIT",json.dumps(d,ensure_ascii=False),flush=True)
    return d
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    result={k:audit(k,s,a.out) for k,s in SOURCES.items()}
    (a.out/"audit.json").write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n")
if __name__=="__main__":main()
