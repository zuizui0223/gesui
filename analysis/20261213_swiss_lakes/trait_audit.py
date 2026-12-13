#!/usr/bin/env python3
"""Original Rimet & Druart workbook and Swiss native-label coverage census, no effect fitting."""
import collections as C,io,json,pathlib,sys,hashlib,re,unicodedata
import openpyxl
import semantics as sem
import compensation as cp
REC=1164834;DOI="10.5281/zenodo.1164834"
KEY="Appendix-1-Phytoplankton metrics database-revised.xlsx"
MD5="f71eb3e7c3d498a8ced0ac4c67908df9"
def need(b,msg):
    if not b:raise ValueError(msg)
def retrieve():
    j,m=sem.a.metadata(REC)
    need(m["doi"]==DOI and "trait database for phytoplankton" in m["title"].lower(),"record identity")
    need(m["access_right"]=="open" and str(m["license"]).lower() in {"cc-by-4.0","cc0-1.0","cc-by-3.0"},"public license "+str(m["license"]))
    fs=[x for x in j["files"] if x["key"]==KEY];need(len(fs)==1,"exact workbook")
    f=fs[0];need(f["checksum"]=="md5:"+MD5 and 0<f["size"]<5*1024**2,"pinned workbook metadata")
    b=sem.a.get(f["links"]["self"],f["size"])
    need(len(b)==f["size"] and hashlib.md5(b).hexdigest()==MD5,"workbook byte identity")
    return b,{"metadata":m,"size":len(b),"md5":MD5,"sha256":hashlib.sha256(b).hexdigest()}
def main():
    b,receipt=retrieve()
    wb=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    sheets=[]
    for s in wb:
        rr=list(s.values)
        # Public trait source examples and literal headers only, no ecological estimates.
        top=[[str(v)[:200] if v is not None else "" for v in row] for row in rr[:7]]
        sheets.append({"sheet":s.title,"rows":len(rr),"columns":s.max_column,"top_rows":top,"nonempty_per_column":[sum(v is not None and str(v).strip()!="" for v in col) for col in zip(*rr)]})
    wb.close()
    z=sem.retrieve();meta=cp.read(z,*cp.META,sep=";")
    ids=set()
    for l,(name,h,field,n) in cp.PINS.items():ids.update(r["taxon"] for r in cp.read(z,name,h,n))
    use=[r for r in meta if r["id_CH"] in ids and cp.usable(r["phylum"])]
    # Only source name schema, do not infer rank from the first two words.
    exact=[r for r in use if re.fullmatch(r"[A-Za-z]+",r["genus"] or "") and re.fullmatch(r"[a-z][a-z-]+",r["species"] or "") and r["species"] not in {"sp","spp","cf","aff","indet"}]
    return {"status":"SOURCE_SCHEMA_AUDIT_COMPLETE","trait_source":receipt,"sheets":sheets,"native_metadata":{"known_phylum_ids":len({r["id_CH"] for r in use}),"literal_binomial_ids":len({r["id_CH"] for r in exact}),"example_names":[{k:r[k] for k in ("id_CH","phylum","genus","species","affiliation","size")} for r in use[:12]]},"model_fitted":False,"limits":"Rimet nano/micro edibility classification is a morphological proxy based on reference maximum length and biovolume (article section 2.3), not measured Daphnia ingestion. Source license/identity gate, no genus inheritance, no trait matching yet."}
if __name__=="__main__":
    out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    try:j=main()
    except Exception as e:j={"status":"SOURCE_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (out/"trait_audit.json").write_text(json.dumps(j,indent=2,ensure_ascii=True)+"\n")
    print("TRAIT_AUDIT",json.dumps(j,ensure_ascii=True),flush=True)
    if j["status"]!="SOURCE_SCHEMA_AUDIT_COMPLETE":raise SystemExit(1)
