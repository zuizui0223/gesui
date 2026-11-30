#!/usr/bin/env python3
import argparse,csv,gzip,hashlib,io,json,math,sys,zipfile
from datetime import date
import xml.etree.ElementTree as ET
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import rasterio
ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT/"scripts"),str(ROOT/"analysis/20261130_dk_host_guild")]
import validate as v
import gesui_DK_EBMS_V14_2023_2024_licensed_family_count_panel_after_taxonomy as prior
import gesui_DK2025_NEW399_ESA_WorldCover2021_raw500m_source_only as wc
D=v.D
def read(name,sha=None):
 p=D/name
 if sha:assert v.gitblob(p)==sha
 return json.loads(p.read_text())
def cellrows(rows):
 g=defaultdict(list)
 for x in rows:g[x["cell"]].append(x)
 out=[];cross=0
 for cell,rr in sorted(g.items()):
  c=Counter(x["region"] for x in rr);cross+=len(c)>1
  reg=sorted(c,key=lambda k:(-c[k],k))[0]
  assert len({x["N"] for x in rr})==1
  z={"cell":cell,"region":reg,"nsites":len(rr)}
  for k in rr[0]:
   if k in {"cell","region"}:continue
   a=np.array([x[k] for x in rr],float)
   z[k]=float(np.mean(a[np.isfinite(a)])) if np.isfinite(a).any() else np.nan
  out.append(z)
 return out,cross
def gate(rows):
 c,cross=cellrows(rows);g=defaultdict(list)
 for q in c:g[q["region"]].append(q)
 support={r:{"cells":len(q),"sites":sum(x["nsites"] for x in q),"N_sd":float(np.std([x["N"] for x in q]))} for r,q in g.items()}
 good={r for r,z in support.items() if z["cells"]>=3 and z["sites"]>=5 and z["N_sd"]>=.25}
 use=[q for q in c if q["region"] in good]
 rec={"raw_sites":len(rows),"raw_cells":len(c),"cross_region_cells":cross,"eligible_sites":sum(x["nsites"] for x in use),"eligible_cells":len(use),"eligible_regions":len(good),"regional_support":support}
 rec["pass"]=rec["eligible_sites"]>=200 and len(use)>=80 and len(good)>=8
 return use,rec
def reconstruct(original,new,old,qa,taxa):
 mp={n:(k,t["family"]) for k,t in taxa.items() for n in t["source_names"]}
 coords={f'{original[s]["lat"]:.5f}|{original[s]["lon"]:.5f}':s for s in list(new)+list(old)}
 assert len(coords)==506
 ss=defaultdict(Counter);fd=defaultdict(set);ld=defaultdict(set);ev={};qc=Counter()
 raw=prior.download();assert hashlib.sha256(raw).hexdigest()==prior.ORIGINAL_SHA
 with zipfile.ZipFile(io.BytesIO(raw)) as z:
  xml=ET.fromstring(z.read("meta.xml"))
  core=xml.find(prior.NS+"core");ext=[x for x in xml.findall(prior.NS+"extension") if x.attrib.get("rowType")=="http://rs.tdwg.org/dwc/terms/Occurrence"]
  assert len(ext)==1
  ef,en,es,ei=prior.core_terms(core);of,on,os,oi=prior.core_terms(ext[0])
  eid=ei("id");oid=oi("coreid");seen=set()
  for row in prior.stream_csv(z,en,es):
   qc["events"]+=1;key=row[eid].strip();assert key and key not in seen;seen.add(key)
   dt=row[ef["eventDate"]].strip()[:10]
   if dt[:4]!="2025":continue
   try:p=f'{float(row[ef["decimalLatitude"]]):.5f}|{float(row[ef["decimalLongitude"]]):.5f}'
   except ValueError:continue
   if p not in coords:continue
   sid=coords[p];ev[key]=(sid,dt);fd[sid].add(dt)
  for row in prior.stream_csv(z,on,os):
   qc["occurrences"]+=1
   if row[oid].strip() not in ev:continue
   sid,dt=ev[row[oid].strip()];ld[sid].add(dt)
   status=row[of["occurrenceStatus"]].strip().lower()
   if status and status not in ("present","presence"):continue
   n=prior.floatcount(row[of["individualCount"]]);name=row[of["scientificName"]].strip()
   if n is None or name not in mp:continue
   ss[sid][mp[name][0]]+=n
 assert qc=={"events":15606,"occurrences":21617}
 for sid,row in list(new.items())+list(old.items()):
  expected=row["family_individualCount"] if sid in new else row["family_counts"]
  ed=row["original_event_visit_days"] if sid in new else row["visit_days"]
  l=row["linked_visit_days"] if sid in new else qa[sid]["original_distinct_dates_with_at_least_one_Occurrence_n"]
  assert len(fd[sid])==ed and len(ld[sid])==l,(sid,ed,l)
  rebuilt=Counter()
  for k,n in ss[sid].items():rebuilt[taxa[k]["family"]]+=n
  assert all(rebuilt[f]==n for f,n in expected.items()),(sid,rebuilt,expected)
 return ss,dict(qc),fd,ld
def model(rows,y,cov,seed=20261130):
 rows=[x for x in rows if all(np.isfinite(x[k]) for k in cov+[y])]
 g=defaultdict(list)
 for q in rows:g[q["region"]].append(q)
 names=sorted(g);blocks=[]
 for k in names:
  z=np.array([[x[a] for a in cov+[y]] for x in g[k]],float)
  z-=z.mean(0);blocks.append((z[:,:-1],z[:,-1]))
 def fit(idx,drop=False):
  xx=np.concatenate([blocks[i][0] for i in idx]);yy=np.concatenate([blocks[i][1] for i in idx]);xx=xx[:,1:] if drop else xx
  b,_,rank,_=np.linalg.lstsq(xx,yy,rcond=None)
  return b if rank==xx.shape[1] else None
 ix=list(range(len(names)));b=fit(ix)
 if b is None or len(names)<8:return {"status":"STOP_RANK_OR_REGIONS","cells":len(rows),"regions":len(names)}
 rng=np.random.default_rng(seed);bb=[]
 for _ in range(9999):
  a=fit(rng.integers(0,len(ix),len(ix)))
  if a is not None:bb.append(a)
 if len(bb)<9000:return {"status":"STOP_BOOTSTRAP_RANK","cells":len(rows),"regions":len(names),"nboot":len(bb)}
 bb=np.array(bb);lo={};loss0=[];loss1=[]
 for i,k in enumerate(names):
  train=[j for j in ix if j!=i];a=fit(train);base=fit(train,True)
  lo[k]=a.tolist() if a is not None else None
  if a is not None and base is not None:
   xx,yy=blocks[i];loss0.append(float(np.mean((yy-xx[:,1:]@base)**2)));loss1.append(float(np.mean((yy-xx@a)**2)))
 return {"status":"fit","cells":len(rows),"regions":len(names),"coefficients":dict(zip(cov,b.tolist())),"ci95":dict(zip(cov,np.quantile(bb,[.025,.975],axis=0).T.tolist())),"ci97_5":dict(zip(cov,np.quantile(bb,[.0125,.9875],axis=0).T.tolist())),"loo_N":{k:(a[0] if a is not None else None) for k,a in lo.items()},"nboot":len(bb),"relative_region_centered_gain_pct":float(100*(1-np.mean(loss1)/np.mean(loss0))) if len(loss0)==len(names) and np.mean(loss0)>0 else None}
def main():
 p=argparse.ArgumentParser();p.add_argument("--source",type=Path,required=True);p.add_argument("--audit",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
 a.out.parent.mkdir(parents=True,exist_ok=True)
 receipt=json.loads((a.source/"receipt.json").read_text());assert receipt["status"]=="PASS_SOURCE_ONLY" and receipt["eligible_sites"]==349 and receipt["eligible_cells"]==85 and receipt["sha256"]=="49babb5e1a260fbb743416eb5997c3b23c19c2141b9e49e3183e2cc2469ed00c"
 exp=json.loads((a.source/"exposure.json").read_text());assert len(exp)==349 and len({x["cell"] for x in exp})==85
 orig=read("DENMARK_EBMS2023_2024_EEA2022_WWTP_SOURCEONLY_EVENT_QC.json","d4ccd06a5f12824981e5276d37c57bd89e0dfc74")
 orig={x["site_id_SHA256"]:x for x in orig["original_2023_2024_repeated_event_site_source_metadata"]}
 hab=read("DK2025_NEW399_286SITE_WORLD_COVER2021_500M_NO_FAMILY_SOURCE.json","d9bef7b2eff8731e43cc8bb403d1dc201f137de2")
 hm={x["source_original_public_site_SHA256"]:x["fractions"] for x in hab["original_site_geo_worldcover_source_counts"] if x["source_QC"]=="COMPLETE"}
 assert len(hm)==286
 lib=ROOT/wc.LANDLIB;assert v.sha(lib)=="437a644fe0d46f6f9282fdd1c78fa00798d266782797dfa1704f62b72325f6c5"
 world=wc.load_module(lib)
 with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",GDAL_HTTP_MAX_RETRY="3",GDAL_HTTP_CONNECTTIMEOUT="30",GDAL_HTTP_TIMEOUT="90",GDAL_CACHEMAX=256):
  with world.SourceTiles() as ts:
   for x in exp:
    sid=x["site_hash"]
    if sid in hm:continue
    z=orig[sid];lat,lon=z["lat"],z["lon"];counts=Counter();total=0;missing=False
    for t in world.window_tiles(lon,lat,500):
     raster=ts.get(t)
     if raster is None:missing=True;continue
     res=world.disk_stat(raster,lon,lat,500)
     if res["tiles_overlap"]:counts.update(res["counts"]);total+=res["circle_pixels"]
    land=sum(counts[c] for c in wc.NONWATER)
    if missing or total<500 or land<200 or any(c not in wc.KNOWN for c in counts):continue
    hm[sid]={k:counts[c]/land for c,k in [(10,"tree"),(30,"grass"),(40,"crop"),(50,"built")]}
 print("HABITAT_COMPLETE",sum(x["site_hash"] in hm for x in exp),"/349",flush=True)
 source=[]
 for x in exp:
  sid=x["site_hash"]
  if sid not in hm:continue
  z=orig[sid]
  source.append({"site_hash":sid,"region":x["region"],"cell":x["cell"],"N":x["N_kg_ha_year"],"old":float(x["frame"]=="old107"),"logdays":math.log(x["linked_days"]),"logdist":math.log1p(z["nearest_qualified_EEA2022_DK_FW_outfall_km"]),**{k:hm[sid][k] for k in ["crop","built","grass","tree"]}})
 # Remove hash before source-only cell aggregation.
 _,srcgate=gate([{k:w for k,w in x.items() if k!="site_hash"} for x in source])
 out={"status":"STOP_HABITAT_OR_CELL_SUPPORT","source_gate":srcgate}
 a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
 print("SOURCE_GATE",json.dumps(srcgate),flush=True)
 if not srcgate["pass"]:return
 new=read("DENMARK_2025_NEW399_SITE_LYCAENIDAE_FAMILY_POST_SOURCE_GATE_COUNTS.json")["2025_original_399_site_accepted_family_counts"]
 new={x["original_public_site_SHA256"]:x for x in new}
 old=read("DENMARK_2025_ORIGINAL107_LYCAENIDAE_OUTOFTIME_FAMILY_AND_MONTH_RESULTS.json","5ab3fe87d85cea6f851dead75159a7b339a53007")["original_2025_new_site_year_accepted_aggregate_individualCounts"]
 old={x["source_site_id_SHA256"]:x for x in old};assert len(new)==399 and len(old)==107 and set(new).isdisjoint(old)
 qa=read("DK_EBMS_2025_ORIGINAL_EVENT_OCCURRENCE_PUBLICATION_MISSINGNESS_QA.json","ed3d9b36a2d1b07111e99e6fde03e25962b32f54")["all_source_site_year_published_record_link_support"]
 qa={x["source_rounded_site_hash"]:x for x in qa if x["original_year"]==2025}
 # Rebuild strict accepted taxa directly from the original source-blind taxonomy.
 tm=read("DENMARK_EBMS_V14_ORIGINAL_SCIENTIFICNAME_GBIF_FAMILY_BLIND_TAXONOMY.json")["original_scientificName_GBIF_taxonomic_source_match_audit"]
 taxa={}
 for t in tm:
  if not t["authoritative_family_accepted"] or t["gbif_family"] not in v.old.FAMS:continue
  k=str(t["gbif_usageKey"]);f=t["gbif_family"];z=taxa.setdefault(k,{"family":f,"canonical_species":t["gbif_scientificName"],"source_names":[]});assert z["family"]==f;z["source_names"].append(t["original_scientificName"])
 assert len(taxa)==63
 ss,qc,fd,ld=reconstruct(orig,new,old,qa,taxa)
 previous=read("DK2025_NEW399_ORIGINAL_65SPECIES_3VS5_FAMILY_DECOMPOSITION.json","87231e37972b0501c2bd503884d32da1df6867d6")
 pooled={b:Counter() for b in v.BANDS}
 for sid,q in new.items():
  if q["source_gate_2plus_any_Occurrence_dates"]:pooled[q["source_band"]].update(ss[sid])
 for q in previous["all_accepted_five_family_species_2025_individual_count_by_source_band"]:
  k=q["gbif_accepted_usageKey"]
  assert all(pooled[b][k]==q["per_group"][b]["original_2025_eBMS_individualCount"] for b in v.BANDS)
 assert v.sha(a.audit)=="d4289738eee7556c93ca060784d0a100af18afb5f5fd6775417a156e18f18a1f"
 with gzip.open(a.audit,"rt",encoding="utf8") as f:rows=list(csv.DictReader(f))
 assert len(rows)==5589
 _,names,guild=v.classify(rows,taxa,2);assert Counter(guild.values())=={"grass":11,"other":44,"unknown":8}
 expmap={x["site_hash"]:x for x in exp};base=[]
 for x in source:
  sid=x["site_hash"];e=expmap[sid];q=ss[sid]
  if sum(q.values())>0:base.append(x)
 _,pg=gate([{k:w for k,w in x.items() if k!="site_hash"} for x in base])
 out.update(response_gate=pg,source_replay=qc,family_site_reconciled=506)
 if not pg["pass"]:
  out["status"]="STOP_PRIMARY_RESPONSE_SUPPORT";a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n");print(json.dumps(out));return
 # Prior main result numerical reproduction at cell level before new tests.
 def prepare(x):
  sid=x["site_hash"];q=ss[sid];e=expmap[sid];z={k:w for k,w in x.items() if k!="site_hash"}
  counts=np.array([n for n in q.values() if n>0],dtype=np.int64);n=int(counts.sum())
  assert n>0
  ds=np.array([date.fromisoformat(t).timetuple().tm_yday for t in sorted(ld[sid])],float)
  assert len(ds)==e["linked_days"]
  z.update(v.metrics(q,list(taxa),names,guild,e["linked_days"]))
  z.update(Nrecord=float(n),logNrecord=math.log(n),doy_mean=float(ds.mean()),doy_sd=float(ds.std()))
  if n>=2:z["D_pair"]=float(np.sum(counts*(counts-1))/(n*(n-1)))
  else:z["D_pair"]=np.nan
  return z,counts
 prepared=[prepare(x) for x in base]
 rows0=[z for z,q in prepared]
 cells0,g0=gate(rows0);assert g0["pass"] and len(cells0)==85
 controls=["logdays","crop","built","grass","tree","old"]
 models={};gates={};qa_mc=[]
 for y,expected in [("top_share",-.022344236781632217),("D",-.02056960881559199),("excess",-.016279765229510593)]:
  m=model(cells0,y,["N"]+controls);assert m["status"]=="fit" and abs(m["coefficients"]["N"]-expected)<1e-9
  models["replay/"+y]=m
 for threshold in [2,10,20]:
  rr=[];rng=np.random.default_rng(20261130+threshold)
  for z,q in prepared:
   n=int(q.sum())
   if n<threshold:continue
   z=z.copy()
   if threshold>=10:
    m=threshold
    # Expected richness from exact finite-population inclusion probabilities.
    absent=np.ones(len(q))
    for j in range(m):absent*=np.maximum(0,(n-q-j)/(n-j))
    s=float(np.sum(1-absent));d=(m-1)/m*z["D_pair"]+1/m
    draws=rng.multivariate_hypergeometric(q,m,size=4096)
    rs=np.count_nonzero(draws,axis=1);rd=np.sum(draws.astype(float)**2,axis=1)/m**2
    rt=draws.max(axis=1)/m
    sf=float(np.mean(1/rs));assert abs(float(rs.mean())-s)<=5*float(rs.std())/64+.003
    assert abs(float(rd.mean())-d)<=5*float(rd.std())/64+.003
    z.update(rareS=s,rareD=d,rareTop=float(rt.mean()),rareFloor=sf,rareExcess=d-sf,rareN2S=float(np.mean(1/(rd*rs))))
    qa_mc.append(float(rt.std()/64))
   rr.append(z)
  cells,gc=gate(rr);gates[str(threshold)]=gc
  print("SAMPLE_GATE",threshold,json.dumps(gc),flush=True)
  if not gc["pass"]:continue
  ys=["D_pair","top_share","D","excess","S","Nrecord"]
  if threshold>=10:ys+=["rareTop","rareD","rareExcess","rareS","rareN2S"]
  for y in ys:
   for lab,cv in [("base",controls),("season_distance",["logdist"]+controls+["doy_mean","doy_sd"])]:
    m=model(cells,y,["N"]+cv);k=f"{threshold}/{lab}/{y}";models[k]=m
    if m["status"]=="fit":
     print(json.dumps({"model":k,"N":m["coefficients"]["N"],"ci95":m["ci95"]["N"],"ci97_5":m["ci97_5"]["N"],"loo_N":m["loo_N"],"gain":m["relative_region_centered_gain_pct"],"cells":m["cells"],"regions":m["regions"]},separators=(",",":")),flush=True)
 # Primary, two endpoints and fixed controls, on distinct fixed threshold supports.
 prim=[models.get("2/season_distance/D_pair"),models.get("10/season_distance/rareTop")]
 passes=[bool(m and m.get("status")=="fit" and m["ci97_5"]["N"][1]<0 and all(x is not None and x<0 for x in m["loo_N"].values())) for m in prim]
 out.update(status="COMPLETED_POSTHOC_FALSIFIER",sample_gates=gates,models=models,primary_pass=passes,joint_pass=all(passes),rarefaction_max_mc_se=max(qa_mc,default=None))
 a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
 print("FINAL_STATUS",out["status"],"JOINT_PASS",all(passes),"RARE_MAX_MC_SE",out["rarefaction_max_mc_se"],flush=True)
if __name__=="__main__":main()
