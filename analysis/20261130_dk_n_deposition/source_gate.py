#!/usr/bin/env python3
"""Source-only 2022–24 modelled atmospheric nitrogen deposition gate.
Never reads eBMS occurrence counts. Fixed 286-site metadata from PR43.
No imputation or nearest-cell snapping. Raw coordinate rows not exported.
"""
import argparse, hashlib, json, math, re, urllib.request
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pyarrow.parquet as pq
from pyproj import Transformer,CRS
from shapely import from_wkb,Point,STRtree
ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"results/ebms_denmark_2023_2024_WWTP_source_only"
URL="https://datagrundlag.s3.eu-west-1.amazonaws.com/filer/dk/schema=luftkvalitet/relation=deposition_2022_2024_totn/_gc2_snapshot_date=2026-11-18/data-0feb1985-6726-4deb-a2d1-4de4e604bb2c.parquet"
PINS={
"DENMARK_EBMS2023_2024_EEA2022_WWTP_SOURCEONLY_EVENT_QC.json":"d4ccd06a5f12824981e5276d37c57bd89e0dfc74",
"DENMARK_2025_NEW399_SITE_EVENT_ANY_OCC_WWTP20_SOURCE_GATE_BEFORE_FAMILY.json":"98ac4f03d7a28b0f5ea8abe8dfc34c4ac82748e9",
"DK2025_NEW399_286SITE_WORLD_COVER2021_500M_NO_FAMILY_SOURCE.json":"d9bef7b2eff8731e43cc8bb403d1dc201f137de2"}
def read(name):
 b=(D/name).read_bytes()
 assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==PINS[name]
 return json.loads(b)
def main():
 p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--input",type=Path,required=True);a=p.parse_args()
 a.out.parent.mkdir(parents=True,exist_ok=True)
 receipt={"status":"STOP","url":URL,"source":"DCE NOVANA DEHM 2022–24 mean, third-party archived government layer; modeled, not measured or effluent-specific","dataset_catalog":"https://datagrundlag.dk/data/luftkvalitet/deposition_2022_2024_totn/","government_release":"https://www.husdyrgodkendelse.dk/Nyheder"}
 try:
  with urllib.request.urlopen(urllib.request.Request(URL,headers={"User-Agent":"gesui-source-gate/1.0"}),timeout=90) as r:
   b=r.read(10_000_001)
  assert len(b)<10_000_001 and b[:4]==b"PAR1" and b[-4:]==b"PAR1"
  a.input.write_bytes(b);receipt.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
  assert receipt["sha256"]=="49babb5e1a260fbb743416eb5997c3b23c19c2141b9e49e3183e2cc2469ed00c"
  tab=pq.read_table(a.input)
  receipt.update(columns=tab.column_names,n_rows=tab.num_rows,geo_metadata=(tab.schema.metadata or {}).get(b"geo",b"").decode())
  assert tab.num_rows==4406
  assert {"gid","gml_id","tot_n","enhed","aarstal","ansvar","the_geom"}<=set(tab.column_names)
  d=tab.to_pydict()
  receipt.update(units=dict(Counter(map(str,d["enhed"]))),years=dict(Counter(map(str,d["aarstal"]))),providers=dict(Counter(map(str,d["ansvar"]))))
  # Units and dates independently checked against government release. STOP if ambiguous.
  unit=lambda x:re.sub(r"\s+","",str(x).lower())
  assert set(d["enhed"])=={"kilogram N pr. hektar pr. aar, i gennemsnit over 3 aar"},"ambiguous unit"
  assert all("2022" in str(x) and "2024" in str(x) for x in d["aarstal"]),"ambiguous period"
  if receipt["geo_metadata"]:
   meta=json.loads(receipt["geo_metadata"])["columns"]["the_geom"]
   if meta.get("crs") is not None:assert CRS.from_user_input(meta["crs"]).equals(CRS.from_epsg(25832))
  geom=from_wkb(d["the_geom"]);ids=list(map(str,d["gml_id"]));assert len(set(ids))==4406
  vals=np.array([float(v) if v is not None else np.nan for v in d["tot_n"]])
  assert all(g is not None and g.is_valid and not g.is_empty and g.geom_type in ("Polygon","MultiPolygon") for g in geom)
  assert all(0<=v<=200 for v in vals if np.isfinite(v))
  receipt["source_value_range"]=[float(np.nanmin(vals)),float(np.nanmax(vals))]
  orig=read(next(iter(PINS)))["original_2023_2024_repeated_event_site_source_metadata"]
  original={x["site_id_SHA256"]:x for x in orig}
  ss=read(list(PINS)[1])["all_original_399_source_only_new_site_2025_documented_visit_metadata"]
  qualified={x["site_id_SHA256"]:x for x in ss if x["pre_2025_family_any_occurrence_linked_site_source_gate_pass"]}
  hab=read(list(PINS)[2])["original_site_geo_worldcover_source_counts"]
  assert len(qualified)==286 and set(qualified)=={x["source_original_public_site_SHA256"] for x in hab}
  tr=Transformer.from_crs(4326,25832,always_xy=True);tree=STRtree(geom)
  out=[];loss=Counter()
  for sid,s in sorted(qualified.items()):
   z=original[sid];lat,lon=z["lat"],z["lon"];assert hashlib.sha256(f"{lat:.5f}|{lon:.5f}".encode()).hexdigest()==sid
   pt=Point(*tr.transform(lon,lat));hits=tree.query(pt,predicate="within")
   if len(hits)!=1:loss["no_unique_containing_cell"]+=1;continue
   i=int(hits[0]);v=vals[i]
   if not np.isfinite(v):loss["missing_deposition"]+=1;continue
   out.append({"site_hash":sid,"region":s["original_1degree_region"],"band":s["source_band"],"cell":ids[i],"N_kg_ha_year":float(v)})
  g=defaultdict(list)
  for x in out:g[x["region"]].append(x)
  support={r:{"sites":len(q),"cells":len({x["cell"] for x in q}),"sd":float(np.std([x["N_kg_ha_year"] for x in q]))} for r,q in sorted(g.items())}
  valid=[r for r,z in support.items() if z["sites"]>=5 and z["cells"]>=3 and z["sd"]>=.25]
  use=[x for x in out if x["region"] in valid]
  gate=len(use)>=200 and len(valid)>=8 and len({x["cell"] for x in use})>=80
  receipt.update(matched=len(out),loss=dict(loss),band_counts=dict(Counter(x["band"] for x in out)),regional_support=support,eligible_regions=valid,eligible_sites=len(use),eligible_cells=len({x["cell"] for x in use}),status="PASS_SOURCE_ONLY" if gate else "STOP_SUPPORT")
  # Hash-keyed derived exposure only, no coordinates or counts.
  if gate:(a.out.parent/"exposure.json").write_text(json.dumps(use,indent=2)+"\n")
 except Exception as e:receipt["error"]=f"{type(e).__name__}: {e}"
 a.out.write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
 print(json.dumps(receipt,indent=2,allow_nan=False))
if __name__=="__main__":main()
