#!/usr/bin/env python3
"""Original Grassworks source audit, no ecological response model."""
import argparse, hashlib, io, json, pathlib, re, time, urllib.request
import pandas as pd
from openpyxl import load_workbook
REF="cd5d4c12fc9cf8233aace69b89e9a449ff3ee01e"
GH="https://raw.githubusercontent.com/LineSturm/2026_grassworks_butterflies/"+REF+"/"
FILES={
"data/raw/data_butterfly_raw.csv":"b63c9611c527da85b992a25ce43dca216ae357ef",
"data/raw/data_butterfly_rl_traits_grassworks.csv":"086cd8dc1495c4f19924e49a902f03961e673863",
"data/raw/data_butterfly_rl_traits_grassworks_metad.xlsx":"ed6f59b0364cdc99ba87ab80eeaec9a8f5c81473",
"data/raw/data_vegetation_variables.csv":"94221b422d48ce7489eed053d54665dbec69a882",
"data/raw/data_vegetation_variables_metad.xlsx":"6c326903791973c5b02372465a46ed8c09a720fd",
"data/raw/data_site_environment.csv":"0f7daaea51f506b85594de18144a4b11bc3fb0a8",
"data/raw/data_site_environment_metad.xlsx":"6666a821ddabe6c256f756a0a5c95f35f712c40a",
"data/raw/data_landscape_variables.csv":"601c3ed81fc124f73efe5a7440041fa7a9616787",
"data/raw/data_landscape_variables_metad.xlsx":"bcf8eb7aca5a45a8cd6d8992661137dc906b65b4",
"data/raw/data_nature_regions_Germany.csv":"71bf5fc18e6b9d70e13a5c799a11be3bc4378476",
"data/raw/data_site_coords_blurred.csv":"2b35809c5f22adbf44fd4d23b2badf2ecceb3746",
"data/processed/data_all.csv":"e226d4111983e22952f4b5afe44514a3b33b85d1",
"R/1.1_prepare_butterfly_data.R":"56b29309fd0ad511c7bdf55a20ed5780c14803ba",
}
PANGAEA={"plant_species":"993406","plant_groups":"993401","soil":"988202","butterfly":"982396"}
def sha(b):return hashlib.sha256(b).hexdigest()
def gitsha(b):return hashlib.sha1(("blob %d\0"%len(b)).encode()+b).hexdigest()
def get(url,limit=35*1024*1024):
 for i in range(3):
  try:
   with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"gesui-Grassworks-source-audit/20261201","Accept":"*/*"}),timeout=90) as r:
    b=r.read(limit+1);u=r.geturl();typ=r.headers.get("Content-Type","")
   assert 0<len(b)<=limit
   return b,{"url":url,"final_url":u,"content_type":typ,"size":len(b),"sha256":sha(b)}
  except Exception:
   if i==2:raise
   time.sleep(2**i)
def table(b):
 s=b.decode("utf-8-sig")
 m=re.match(r"\s*/\*.*?\*/\s*\n",s,flags=re.S)
 assert m,"missing PANGAEA metadata block"
 return pd.read_csv(io.StringIO(s[m.end():]),sep="\t",dtype=str,keep_default_na=False),s[:m.end()]
def meta_workbook(b):
 w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
 return {s.title:[[str(x) if x is not None else "" for x in r] for r in s.values][:250] for s in w}
def main(out):
 out.mkdir(parents=True,exist_ok=True);raw=out/"source";raw.mkdir(exist_ok=True)
 receipt={"status":"SOURCE_AUDIT","original_github_commit":REF,"github":{},"pangaea":{},"no_ecological_models":True}
 frames={}
 for path,blob in FILES.items():
  b,r=get(GH+path);assert gitsha(b)==blob,path
  n=pathlib.PurePosixPath(path).name;(raw/n).write_bytes(b)
  r["git_blob_sha1"]=blob
  if n.endswith(".csv"):
   d=pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False);frames[n]=d
   r.update(rows=len(d),columns=list(d.columns))
  elif n.endswith(".xlsx"):r["metadata"]=meta_workbook(b)
  receipt["github"][n]=r
 s=frames["data_site_environment.csv"];ids=set(s["id.site"]);assert len(ids)==187 and len(s)==187
 assert set(s.region)=={"north","centre","south"}
 sy=set(zip(s["id.site"],s["obs.year"]));assert len(sy)==187
 for n in ["data_vegetation_variables.csv","data_site_coords_blurred.csv","data_nature_regions_Germany.csv","data_landscape_variables.csv","data_all.csv"]:
  d=frames[n];r=receipt["github"][n]
  if "id.site" in d:
   r["sites_matching_original"]=len(ids&set(d["id.site"]));r["sites_unique"]=d["id.site"].nunique()
   r["duplicate_site_rows"]=int(d["id.site"].duplicated().sum())
 b=frames["data_butterfly_raw.csv"];assert set(b["id.site"])<=ids
 t=frames["data_butterfly_rl_traits_grassworks.csv"];assert not t["butterfly.name"].duplicated().any()
 r=receipt["github"]["data_butterfly_raw.csv"];r.update(sites=b["id.site"].nunique(),rounds=b["observation"].value_counts().to_dict(),subtransect=b["sub.transect"].value_counts().to_dict(),trait_matched_labels=len(set(b["butterfly.name"])&set(t["butterfly.name"])),unmatched_labels=sorted(set(b["butterfly.name"])-set(t["butterfly.name"])))
 receipt["github"]["data_butterfly_rl_traits_grassworks.csv"]["native_trait_codes"]=t["larval.feeding.type"].value_counts().to_dict()
 for label,doi in PANGAEA.items():
  url="https://doi.pangaea.de/10.1594/PANGAEA."+doi+"?format=textfile"
  try:
   bb,q=get(url);d,metadata=table(bb);assert "10.1594/PANGAEA."+doi in metadata
   q.update(status="OK",rows=len(d),columns=list(d.columns),metadata_excerpt=metadata[:18000])
   # No fuzzy mapping, no use of outcome directions. Determine exact published IDs and year fields.
   candidates=[]
   for c in d:
    v=d[c].astype(str).str.strip();n=len(set(v)&ids)
    if n>0:candidates.append(dict(column=c,n_exact_site_ids=n,matching_rows=int(v.isin(ids).sum()),distinct=v.nunique()))
   q["site_id_candidates"]=sorted(candidates,key=lambda x:-x["n_exact_site_ids"])
   q["potential_date_depth_columns"]=[c for c in d if re.search(r"date|year|depth|layer",c,re.I)]
   (raw/(label+".tab")).write_bytes(bb)
  except Exception as e:
   q={"status":"SOURCE_STOP","url":url,"error":type(e).__name__+": "+str(e)[:500]}
  receipt["pangaea"][label]=q
  print(label,q["status"],q.get("rows"),q.get("site_id_candidates"),flush=True)
 receipt["status"]="SOURCE_COMPLETE" if all(x["status"]=="OK" for x in receipt["pangaea"].values()) else "SOURCE_PARTIAL"
 receipt["original_sites"]=len(ids);receipt["region_sites"]=s.region.value_counts().to_dict();receipt["year_sites"]=s["obs.year"].value_counts().to_dict()
 (out/"receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False,default=str))
 print(json.dumps({k:v for k,v in receipt.items() if k not in ("github","pangaea")},ensure_ascii=False))
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.out)
