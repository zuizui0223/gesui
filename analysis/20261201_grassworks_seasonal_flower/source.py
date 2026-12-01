#!/usr/bin/env python3
import argparse,hashlib,io,json,pathlib,re,zipfile,urllib.request,collections
import pandas as pd
SHA="f9a7882b90a88c3cd441275df692515654b7ccf72c548e99d55f5b1a76fc599f"
def sha(b):return hashlib.sha256(b).hexdigest()
def gitsha(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def table(b):
 s=b.decode("utf-8-sig");m=re.match(r"\s*/\*.*?\*/\s*\n",s,re.S);assert m
 return pd.read_csv(io.StringIO(s[m.end():]),sep="\t",dtype=str,keep_default_na=False),s[:m.end()]
def get(doi):
 u="https://doi.pangaea.de/10.1594/PANGAEA."+doi+"?format=textfile"
 with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"gesui-seasonal-floral-source-audit/20261201"}),timeout=120) as f:
  b=f.read(35*1024**2+1);end=f.geturl()
 assert 0<len(b)<=35*1024**2
 d,m=table(b);assert "10.1594/PANGAEA."+doi in m
 return b,d,m,{"doi":"10.1594/PANGAEA."+doi,"url":u,"final_url":end,"sha256":sha(b),"bytes":len(b),"rows":len(d)}
def schema(d,meta,ids):
 cols=[]
 for k in d:
  v=d[k].astype(str).str.strip()
  row={"column":k,"unique":int(v.nunique()),"blank":int(v.eq("").sum()),"matching_site_ids":len(set(v.str.replace("-","_",regex=False))&ids)}
  if re.search(r"date|time|transect|event|image|cover|height|color|colour|round|plot",k,re.I):
   row["example_values"]=sorted(set(v))[:6] if not re.search(r"event|image|date|time|plot",k,re.I) else []
   row["finite_numeric_rows"]=int(pd.to_numeric(v,errors="coerce").notna().sum())
  cols.append(row)
 excerpts=[x.strip() for x in meta.splitlines() if re.search(r"Abstract:|Parameter\(s\):|sub.transect|colour|color|coverage|flower|height|observation|date",x,re.I)]
 return {"columns":cols,"metadata_excerpt":"\n".join(excerpts)[:20000]}
def keys(d,ids):
 ec=[k for k in d if k=="Event"];sc=[k for k in d if k.casefold()=="subtransect"];dc=[k for k in d if k.casefold()=="date/time"]
 if len(ec)!=1 or len(sc)!=1 or len(dc)!=1:return None,{"status":"STOP_NATIVE_KEY_SCHEMA","event":ec,"subtransect":sc,"date":dc}
 e=d[ec[0]].str.strip().str.replace("-","_",regex=False);s=d[sc[0]].str.strip();dates=pd.to_datetime(d[dc[0]],format="mixed",errors="coerce")
 valid=e.isin(ids)&s.isin(["A1","A2","A3","A4"])&dates.notna()
 x=pd.DataFrame({"site":e[valid],"day":dates[valid].dt.date.astype(str),"subtransect":s[valid]})
 K=set(map(tuple,x.to_numpy()))
 return K,{"status":"KEYS_IDENTIFIED","eligible_rows":int(valid.sum()),"sites":x.site.nunique(),"site_dates":x[["site","day"]].drop_duplicates().shape[0],"distinct_keys":len(K),"rows_per_key_range":[int(x.groupby(["site","day","subtransect"]).size().min()),int(x.groupby(["site","day","subtransect"]).size().max())] if len(x) else None,"date_range":[str(dates[valid].min()),str(dates[valid].max())] if len(x) else None}
def main(source,out):
 out.mkdir(parents=True,exist_ok=True);(out/"source").mkdir(exist_ok=True)
 b=source.read_bytes();assert sha(b)==SHA
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  files={pathlib.PurePosixPath(k).name:k for k in z.namelist() if not k.endswith("/")}
  rec=json.loads(z.read(files["receipt.json"]));assert rec["status"]=="SOURCE_COMPLETE"
  for n,r in rec["github"].items():
   a=z.read(files[n]);assert sha(a)==r["sha256"] and gitsha(a)==r["git_blob_sha1"]
  for n,r in rec["pangaea"].items():assert sha(z.read(files[n+".tab"]))==r["sha256"]
  bt,bm=table(z.read(files["butterfly.tab"]))
  e=pd.read_csv(z.open(files["data_site_environment.csv"]),dtype=str,keep_default_na=False)
  block=pd.read_csv(z.open(files["data_nature_regions_Germany.csv"]),dtype=str,keep_default_na=False)
 ids=set(e["id.site"]);assert len(ids)==187
 report={"status":"SOURCE_ONLY","source_13_Git_and_4_PANGAEA_verified":True,"no_ecological_fit":True,"original_butterfly":schema(bt,bm,ids)}
 data={};K={}
 K["butterfly"],report["original_butterfly"]["keys"]=keys(bt,ids)
 for name,doi in [("flower","993515"),("height","993514")]:
  try:
   raw,d,m,r=get(doi);(out/"source"/(name+".tab")).write_bytes(raw)
   r.update(schema(d,m,ids));K[name],r["keys"]=keys(d,ids);data[name]=r
  except Exception as exc:data[name]={"status":"STOP_RETRIEVAL_OR_SCHEMA","error":type(exc).__name__+": "+str(exc)[:350]}
 report["new_sources"]=data
 for name,r in data.items():print("SEASONAL_SOURCE",name,json.dumps(r,ensure_ascii=False),flush=True)
 print("BUTTERFLY_SOURCE",json.dumps(report["original_butterfly"],ensure_ascii=False),flush=True)
 if all(K.get(k) is not None for k in ["flower","height","butterfly"]):
  common=K["flower"]&K["height"]&K["butterfly"]
  site={k[0] for k in common};bb=block[block["id.site"].isin(site)]
  report["matched_key_support"]={"butterfly_keys":len(K["butterfly"]),"flower_keys":len(K["flower"]),"height_keys":len(K["height"]),"flower_butterfly":len(K["flower"]&K["butterfly"]),"height_butterfly":len(K["height"]&K["butterfly"]),"all_three":len(common),"sites":len(site),"site_dates":len({k[:2] for k in common}),"OD3":bb["nat.reg.OD3"].nunique()}
  report["status"]="SOURCE_KEYS_REVIEW_REQUIRED"
 else:report["status"]="STOP_NATIVE_KEY_SCHEMA_OR_RETRIEVAL"
 (out/"receipt.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
 print("FINAL_STATUS",report["status"],json.dumps(report.get("matched_key_support",{})),flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--source",required=True,type=pathlib.Path);p.add_argument("--out",required=True,type=pathlib.Path);a=p.parse_args();main(a.source,a.out)
