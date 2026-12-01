#!/usr/bin/env python3
import argparse,csv,gzip,hashlib,io,json,pathlib,re,zipfile,collections
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
def sha(b):return hashlib.sha256(b).hexdigest()
def gitsha(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def bn(s):
 s=" ".join(str(s).strip().split())
 return s.casefold() if re.fullmatch(r"[A-Z][a-zA-Z-]+ [a-z][a-z-]+",s) else None
def table(b):
 s=b.decode("utf-8-sig");m=re.match(r"\s*/\*.*?\*/\s*\n",s,re.S);assert m
 return pd.read_csv(io.StringIO(s[m.end():]),sep="\t",dtype=str,keep_default_na=False),s[:m.end()]
def main(path,audit,receipt,out):
 out.mkdir(parents=True,exist_ok=True);status={"status":"STOP_SOURCE","no_ecological_models":True}
 def save():
  (out/"receipt.json").write_text(json.dumps(status,indent=2,allow_nan=False)+"\n")
  print("HOST_COVER_GATE",json.dumps(status,allow_nan=False),flush=True)
 raw=path.read_bytes();assert sha(raw)=="f9a7882b90a88c3cd441275df692515654b7ccf72c548e99d55f5b1a76fc599f"
 b=receipt.read_bytes();assert sha(b)=="a7462eb5f72376d4d3443f0ce98e65bda62553397df72e822ee549c1c439a4b4"
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  prev=json.loads(z.read("receipt.json"))
 assert prev["strict_catalogue_butterfly_overlap"]==55 and prev["plant_author_parser_replayed_all_5589_rows"]
 assert sha(audit.read_bytes())=="d4289738eee7556c93ca060784d0a100af18afb5f5fd6775417a156e18f18a1f"
 with zipfile.ZipFile(io.BytesIO(raw)) as z:
  names={pathlib.PurePosixPath(x).name:x for x in z.namelist() if not x.endswith("/")}
  r=json.loads(z.read(names["receipt.json"]));assert r["status"]=="SOURCE_COMPLETE"
  for n,v in r["github"].items():
   b=z.read(names[n]);assert sha(b)==v["sha256"] and gitsha(b)==v["git_blob_sha1"]
  for n,v in r["pangaea"].items():assert sha(z.read(names[n+".tab"]))==v["sha256"]
  plant,meta=table(z.read(names["plant_species.tab"]))
  def df(n,cols=None):return pd.read_csv(z.open(names[n]),dtype=str,keep_default_na=False,usecols=cols)
  env=df("data_site_environment.csv",["id.site","region","obs.year"])
  block=df("data_nature_regions_Germany.csv",["id.site","nat.reg.OD3"])
  trait=df("data_butterfly_rl_traits_grassworks.csv",["butterfly.name","rang","family","larval.feeding.type"])
  obs=df("data_butterfly_raw.csv",["id.site","observation","sub.transect","butterfly.name","cf"])
 assert len(plant)==19271 and len(env)==187 and env["id.site"].nunique()==187
 cols=["Survey method","Subtransect","ID qualifier","Cov class","Cov range","Cov [%]","Sample area [m**2]"]
 status["published_plant_field_values"]={k:plant[k].value_counts().to_dict() for k in cols}
 status["plant_metadata_parameter_excerpt"]="\n".join(x for x in meta.splitlines() if re.search(r"quadrat|cover|survey method|subtransect|qualifier|parameter",x,re.I))[:14000]
 print("SOURCE_FIELD_QA",json.dumps(status,ensure_ascii=False),flush=True)
 # Source metadata explicitly defines the two native method labels.
 semantics=('"Vegetation survey" = data from full vegetation survey of the 2 m × 2 m quadrat' in meta and '"Total species list" = Data from supplemental search of the full transect' in meta and '"cf." (confer)' in meta)
 methods=["Vegetation survey"] if semantics and set(plant["Survey method"])=={"Vegetation survey","Total species list"} else []
 if len(methods)!=1:
  status["status"]="STOP_QUADRAT_SEMANTICS";save();return
 q=plant[plant["Survey method"]==methods[0]].copy()
 q["site"]=q.Event.str.replace("-","_",regex=False);q["year"]=pd.to_datetime(q["Date/Time"],errors="coerce",format="mixed").dt.year
 years=env.set_index("id.site")["obs.year"].astype(int)
 assert len(q)==16272 and set(q.site)==set(years.index)
 assert set(q["Sample area [m**2]"])=={"4"} and set(q.Subtransect)=={"A1","A2","A3","A4"}
 extra=plant[plant["Survey method"]=="Total species list"]
 assert len(extra)==2999 and set(extra["Sample area [m**2]"])=={"1000"} and extra["Cov [%]"].eq("").all()
 assert q.groupby("site").Subtransect.apply(lambda a:set(a)=={"A1","A2","A3","A4"}).all()
 assert q.groupby("site").Subtransect.nunique().eq(4).all()
 assert not q.duplicated(["site","Subtransect","Taxa"]).any()
 assert q.year.notna().all() and np.array_equal(q.year.to_numpy(int),q.site.map(years).to_numpy(int))
 q["cover"]=pd.to_numeric(q["Cov [%]"],errors="coerce")
 assert q.cover.notna().all() and q.cover.between(0,100).all()
 qualifiers=set(q["ID qualifier"]);status["quadrat_qualifier_values"]=q["ID qualifier"].value_counts().to_dict()
 if not qualifiers<={"","cf."}:
  status["status"]="STOP_QUALIFIER_SEMANTICS";save();return
 q["name"]=q.Taxa.map(bn)
 q=q[q.name.notna() & q["ID qualifier"].eq("")].copy()
 assert not q.duplicated(["site","Subtransect","name"]).any()
 W=q.groupby(["site","name"]).cover.sum().unstack(fill_value=0).reindex(years.index,fill_value=0)/4
 assert W.shape[0]==187
 with gzip.open(audit,"rt",encoding="utf8",newline="") as f:cl=list(csv.DictReader(f))
 assert len(cl)==5589
 forms=collections.defaultdict(set)
 for x in cl:
  p=x["plant_binomial"]
  if p:forms[p].add(" ".join(x["accepted_plant"].split()))
 rel=collections.defaultdict(set)
 for x in cl:
  if int(x["status"])>2 or x["valid_country_present"]!="True":continue
  b=bn(x["accepted_butterfly"]);p=x["plant_binomial"]
  if b and p and len(forms[p])==1:rel[b].add(p)
 # Match exact prior structural roster, not butterfly count support.
 obs=obs[obs["observation"].isin(["May","June","July","August"]) & obs["sub.transect"].isin(["A1","A2","A3","A4"])] if {"May","June","July","August"}<=set(obs.observation) else obs[obs["observation"].ne("April") & obs["sub.transect"].isin(["A1","A2","A3","A4"])]
 tr=trait[(trait.rang=="SPE")&(trait.family!="Zygaenidae")]
 names={bn(x):x for x in tr["butterfly.name"] if bn(x)}
 recorded=set(obs.loc[obs.cf.str.casefold()=="false","butterfly.name"])
 eligible=sorted(k for k,v in names.items() if v in recorded and k in rel)
 assert len(eligible)==55
 regions=env.set_index("id.site").region.reindex(W.index)
 assert regions.notna().all() and set(regions)=={"north","centre","south"}
 block=block.set_index("id.site").reindex(W.index);assert block["nat.reg.OD3"].ne("").all() and block["nat.reg.OD3"].notna().all()
 resources={};summary=[]
 for b in eligible:
  hs=sorted(rel[b]&set(W.columns));H=W[hs].sum(1)
  nc=(W[hs]>0).sum(1)
  by={}
  for reg in sorted(set(regions)):
   t=H[regions.eq(reg)];by[reg]={"positive":int(t.gt(0).sum()),"zero_recorded":int(t.eq(0).sum())}
  ok=int(H.gt(0).sum())>=10 and int(H.eq(0).sum())>=10 and sum(v["positive"]>=5 and v["zero_recorded"]>=5 for v in by.values())>=2
  summary.append({"butterfly":b,"catalogue_host_labels":len(rel[b]),"strict_quadrat_host_labels":len(hs),"positive_sites":int(H.gt(0).sum()),"zero_recorded_sites":int(H.eq(0).sum()),"mean_host_cover":float(H.mean()),"regional_support":by,"pass":bool(ok)})
  if ok:resources[b]=(H,nc)
 blocks=block["nat.reg.OD3"].nunique();passed=len(resources)>=30 and len(W)>=120 and blocks>=30
 status.update(source_method_metadata_verified=True,status="PASS_HOST_RESOURCE_SOURCE_ONLY" if passed else "STOP_HOST_RESOURCE_SUPPORT",sites=len(W),blocks=int(blocks),quadrat_rows=16272,strict_unqualified_quadrat_rows=len(q),strict_plant_labels=len(W.columns),exact_host_labels_in_quadrats=len(set().union(*(rel[k] for k in eligible))&set(W.columns)),matched_butterflies=len(eligible),supported_butterflies=len(resources),species_support=summary)
 # Derived resource metrics can be recomputed locally; do not export per-site rows until model protocol.
 save()
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--source",type=pathlib.Path,required=True);p.add_argument("--audit",type=pathlib.Path,required=True);p.add_argument("--receipt",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.source,a.audit,a.receipt,a.out)
