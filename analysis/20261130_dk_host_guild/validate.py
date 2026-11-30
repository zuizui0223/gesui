#!/usr/bin/env python3
"""Retrospective DK guild dominance, locked original PR43 and Clarke audit.
The pooled association is already known. No causal sewage/nutrient inference.
All site rows are in-memory only; export aggregate QC, coefficients and bootstrap.
"""
import argparse,csv,gzip,hashlib,json,math,sys
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"scripts"))
import gesui_DK2025_NEW399_original_taxa_pooled_3vs5_denominator_decomposition as old

D=ROOT/"results/ebms_denmark_2023_2024_WWTP_source_only"
BANDS=("near5","intermediate","remote10")
TOP={"Maniola jurtina","Aphantopus hyperantus"}
def norm(s):return " ".join(s.strip().casefold().split()[:2])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gitblob(p):
 b=p.read_bytes();return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def classify(rows, taxa, cutoff):
 out={};names={};guild={}
 for key,t in taxa.items():
  name=norm(t["canonical_species"])
  rr=[x for x in rows if x["butterflyKey"]==key or (not x["butterflyKey"] and norm(x["accepted_butterfly"])==name)]
  n={x["accepted_butterfly"] for x in rr}
  assert len(n)<=1, (key,n)
  fam={x["plant_family"] for x in rr if x["valid_country_present"]=="True" and int(x["status"])<=cutoff and x["plant_family"]}
  out[key]=fam;names[key]=name
  guild[key]="unknown" if not fam else "grass" if "Poaceae" in fam else "other"
 return out,names,guild

def fit(records,y,cov,seed):
 # Site-equal within-region linear model; no region-level pseudo-replication.
 rr=[a for a in records if np.isfinite(a[y])]
 grouped=defaultdict(list)
 for a in rr:grouped[a["region"]].append(a)
 G=sorted(grouped)
 blocks=[]
 for g in G:
  q=grouped[g]
  z=np.array([[a[k] for k in cov+[y]] for a in q],float)
  z-=z.mean(0)
  blocks.append((z[:,:-1],z[:,-1]))
 def beta(ix):
  xx=np.concatenate([blocks[i][0] for i in ix],0);yy=np.concatenate([blocks[i][1] for i in ix],0)
  b,_,rank,_=np.linalg.lstsq(xx,yy,rcond=None)
  return float(b[0]) if rank==len(cov) else None
 if len(G)<5: return {"status":"STOP_regions","n":len(rr),"regions":len(G)}
 ii=list(range(len(G)));point=beta(ii)
 if point is None:return {"status":"STOP_rank","n":len(rr),"regions":len(G)}
 rng=np.random.default_rng(seed);bs=[]
 for _ in range(3000):
  v=beta(rng.integers(0,len(G),len(G)))
  if v is not None:bs.append(v)
 return {"status":"exploratory","n":len(rr),"regions":len(G),"beta":point,"nominal_bootstrap95":np.quantile(bs,[.025,.975]).tolist() if len(bs)>=2700 else None,"bootstrap_n":len(bs),"leave_region_out":{g:beta([j for j in ii if j!=i]) for i,g in enumerate(G)}}

def metrics(counts,keys,names,guild,den):
 n=sum(counts[k] for k in keys);g=sum(counts[k] for k in keys if guild[k]=="grass");o=sum(counts[k] for k in keys if guild[k]=="other");u=n-g-o
 p=np.array([counts[k]/n for k in keys if counts[k]>0]) if n else np.array([])
 s=len(p);d=float(p@p) if n else np.nan
 top=max((counts[k] for k in keys),default=0)
 return {"total_rate":n/den,"grass_rate":g/den,"other_known_rate":o/den,"unknown_rate":u/den,"grass_minus_other":(g-o)/den,"grass_share":g/n if n else np.nan,"grass_share_known":g/(g+o) if g+o else np.nan,"top_rate":top/den,"rest_rate":(n-top)/den,"top_minus_rest":(2*top-n)/den,"top_share":top/n if n else np.nan,"D":d,"S":float(s),"floor":1/s if s else np.nan,"excess":d-1/s if s else np.nan,"N2S":1/(d*s) if s else np.nan}

def main():
 p=argparse.ArgumentParser();p.add_argument("--audit",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
 assert sha(a.audit)=="d4289738eee7556c93ca060784d0a100af18afb5f5fd6775417a156e18f18a1f"
 with gzip.open(a.audit,"rt",encoding="utf-8",newline="") as f: rows=list(csv.DictReader(f))
 assert len(rows)==5589
 # Existing calculate independently verifies raw archive SHA, 399 sites and every family sum.
 res,ss,sites,taxa=old.calculate(ROOT,return_site_level_for_internal_validation=True)
 original=D/"DK2025_NEW399_ORIGINAL_65SPECIES_3VS5_FAMILY_DECOMPOSITION.json"
 assert gitblob(original)=="87231e37972b0501c2bd503884d32da1df6867d6"
 previous=json.loads(original.read_text())
 assert previous["all_accepted_five_family_species_2025_individual_count_by_source_band"]==res["all_accepted_five_family_species_2025_individual_count_by_source_band"]
 assert len(taxa)==63
 hab=json.loads((D/"DK2025_NEW399_286SITE_WORLD_COVER2021_500M_NO_FAMILY_SOURCE.json").read_text())
 hm={x["source_original_public_site_SHA256"]:x for x in hab["original_site_geo_worldcover_source_counts"]}
 assert len(hm)==286
 records={}
 receipt={}
 for cut in [2,3]:
  fam,names,guild=classify(rows,taxa,cut)
  assert Counter(guild.values())=={"grass":11,"other":44,"unknown":8}
  agg={band:Counter() for band in BANDS}
  qualified=[k for k,x in sites.items() if x["pre_2025_family_any_occurrence_linked_site_source_gate_pass"]]
  assert set(qualified)==set(hm)
  for sid in qualified:
   x=sites[sid];band=x["source_band"];z=hm[sid]
   assert band==z["source_band"] and x["original_1degree_region"]==z["original_1degree_region"]
   for key,n in ss[sid].items():agg[band][guild[key]]+=n
  assert [agg[b]["grass"] for b in BANDS]==[3451,6806,1699]
  assert [agg[b]["unknown"] for b in BANDS]==[12,216,41]
  assert [sum(agg[b].values()) for b in BANDS]==[5256,16195,6982]
  receipt[str(cut)]={"taxon_guild_counts":dict(Counter(guild.values())),"group_counts":{b:dict(agg[b]) for b in BANDS}}
  for subset in ["all","exclude_top2","nymphalidae"]:
   keys=[k for k in taxa if subset=="all" or (subset=="exclude_top2" and names[k] not in {s.casefold() for s in TOP}) or (subset=="nymphalidae" and taxa[k]["family"]=="Nymphalidae")]
   for denom in ["linked","event"]:
    rr=[]
    for sid in qualified:
     z=hm[sid];x=sites[sid];b=x["source_band"];counts=ss[sid]
     n=z["original_2025_any_published_Occurrence_linked_dates"] if denom=="linked" else z["original_2025_all_Event_survey_dates"]
     assert n>=2 and z["source_QC"]=="COMPLETE"
     q={"region":z["original_1degree_region"],"band":b,"near":float(b=="near5"),"logdays":math.log(n),**{k:z["fractions"][k] for k in ["crop","built","grass","tree"]}}
     q.update(metrics(counts,keys,names,guild,n));rr.append(q)
    shared=defaultdict(set)
    for q in rr:
     if q["band"]!="intermediate":shared[q["region"]].add(q["band"])
    shared={g for g,b in shared.items() if len(b)==2}
    near=[q for q in rr if q["band"]!="intermediate" and q["region"] in shared]
    assert len(near)==139 and len(shared)==6
    for exposure,support,cov in [("near_vs_remote",near,["near","logdays","crop","built","grass","tree"]),("crop_fraction",rr,["crop","logdays","built","grass","tree"])]:
     for y in ["grass_share","grass_share_known","grass_rate","other_known_rate","grass_minus_other","total_rate","top_rate","rest_rate","top_minus_rest","top_share","D","S","floor","excess","N2S"]:
      k=f"{cut}/{subset}/{denom}/{exposure}/{y}"
      records[k]=fit(support,y,cov,20261130)
 out={"status":"completed_retrospective","source_archive_sha256":old.prior.ORIGINAL_SHA,"audit_sha256":sha(a.audit),"counts_replayed":True,"receipt":receipt,"models":records,"caveats":["Only reported individualCounts, not density/biomass","Near/remote is static 2022 registered geography, not nutrient dose; hydrological gate failed","Crop fraction is habitat, not nutrient exposure","Conditional on archived publication eligibility; missing visits not absence","Six regions and posthoc unadjusted intervals; no independent confirmation","Family and diet may be phylogenetically confounded","No site-by-species raw data exported"]}
 a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
 print(json.dumps({"status":out["status"],"receipt":receipt,"primary":{k:v for k,v in records.items() if k.startswith("2/all/linked/near_vs_remote")}},indent=2))
if __name__=="__main__":main()
