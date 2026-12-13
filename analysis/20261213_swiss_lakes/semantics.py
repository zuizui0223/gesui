#!/usr/bin/env python3
"""Source semantics check, strictly before compensation effect fitting."""
import collections as C,csv,hashlib,io,json,math,pathlib,re,sys,zipfile
import audit as a
SHA="1445ce0557dda94c1b8c0593c74efb55176e9c0920e8838db3a83d0d274aba5e"
def retrieve():
    j,m=a.metadata(a.REC)
    a.need(m["doi"]==a.DOI and m["access_right"]=="open" and m["license"]=="cc-by-4.0","source metadata")
    f=[x for x in j["files"] if x["key"]==a.KEY]
    a.need(len(f)==1 and f[0]["size"]==1280021 and f[0]["checksum"]=="md5:"+a.MD5,"archive identity")
    b=a.get(f[0]["links"]["self"],1280021)
    a.need(len(b)==1280021 and hashlib.sha256(b).hexdigest()==SHA,"archive hash")
    return zipfile.ZipFile(io.BytesIO(b))
def decode(b):
    try:return b.decode("utf-8-sig"),"utf-8"
    except UnicodeError:
        # Preserve literal non-UTF8 bytes without repairing taxon names.
        return b.decode("utf-8-sig",errors="surrogateescape"),"utf8-surrogateescape"
def read(z,name):
    t,encoding=decode(z.read(name))
    rd=csv.DictReader(io.StringIO(t))
    a.need(rd.fieldnames and len(rd.fieldnames)==len(set(rd.fieldnames)),"header collision")
    return list(rd),rd.fieldnames,encoding
def finite(s):
    try:
        v=float(s)
        return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None
def main():
    z=retrieve();out=[]
    for name in sorted(z.namelist()):
        if not name.endswith(".csv"):continue
        rr,h,enc=read(z,name)
        num={}
        for k in h:
            vals=[v for r in rr if (v:=finite(r[k])) is not None]
            if vals:num[k]={"finite":len(vals),"zero":sum(v==0 for v in vals),"negative":sum(v<0 for v in vals),"min":min(vals),"max":max(vals)}
        # Show bounded examples of source measurement semantics, not any personal fields.
        examples=[{k:r[k] for k in h[:20]} for r in rr[:3]]
        keys=[k for k in h if re.search(r"^(date|lake|taxon|species|name|id|class|group|division|phylum|genus|biov|unit)",k,re.I)]
        unique={k:len({r[k] for r in rr}) for k in keys}
        category={k:sorted({r[k] for r in rr})[:25] for k in h if re.search(r"class|division|phylum|group|unit",k,re.I)}
        out.append({"name":name,"encoding":enc,"header":h,"rows":len(rr),"numeric":num,"distinct_key_counts":unique,"category_literals":category,"examples":examples,"sha256":a.sha(z.read(name))})
    return {"status":"SOURCE_SEMANTICS_CENSUS","members":out,"model_fitted":False}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:r={"status":"SOURCE_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (o/"semantics.json").write_text(json.dumps(r,indent=2,ensure_ascii=True)+"\n")
    print("SWISS_SEMANTICS",json.dumps(r,ensure_ascii=True),flush=True)
