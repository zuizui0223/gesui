#!/usr/bin/env python3
import argparse,collections,hashlib,io,json,pathlib,re,zipfile
import numpy as np,pandas as pd
from statsmodels.stats.multitest import multipletests
SEED=20261201
SHA="f9a7882b90a88c3cd441275df692515654b7ccf72c548e99d55f5b1a76fc599f"
def sha(b):return hashlib.sha256(b).hexdigest()
def gitsha(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def bn(s):
 x=" ".join(str(s).strip().split())
 return x.casefold() if re.fullmatch(r"[A-Z][A-Za-z-]+ [a-z][a-z-]+",x) else None
def load(path):
 b=path.read_bytes();assert sha(b)==SHA
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  files={pathlib.PurePosixPath(k).name:k for k in z.namelist() if not k.endswith("/")}
  rec=json.loads(z.read(files["receipt.json"]));assert rec["status"]=="SOURCE_COMPLETE"
  for n,r in rec["github"].items():
   a=z.read(files[n]);assert sha(a)==r["sha256"] and gitsha(a)==r["git_blob_sha1"]
  for n,r in rec["pangaea"].items():assert sha(z.read(files[n+".tab"]))==r["sha256"] and r["status"]=="OK"
  raw=z.read(files["butterfly.tab"]).decode("utf-8-sig")
  match=re.match(r"\s*/\*.*?\*/\s*\n",raw,re.S);assert match
  meta=raw[:match.end()];excerpts=[x.strip() for x in meta.splitlines() if re.search(r"nectar|activity|behavior|behaviour",x,re.I)]
  # Source explicit nectar plant parameter; do not infer actual nectar from host catalogue.
  ok=("10.1594/PANGAEA.982396" in meta and "nectar" in meta.casefold() and ("sucking" in meta.casefold() or "feeding" in meta.casefold()))
  def read(n,cols):return pd.read_csv(z.open(files[n]),dtype=str,keep_default_na=False,usecols=cols)
  d=read("data_butterfly_raw.csv",["id.site","observation","sub.transect","butterfly.name","cf","butterfly.no","activity","nectar.plant"])
  tr=read("data_butterfly_rl_traits_grassworks.csv",["butterfly.name","rang","family","larval.feeding.type"])
  e=read("data_site_environment.csv",["id.site","region"])
  b=read("data_nature_regions_Germany.csv",["id.site","nat.reg.OD3"])
 assert len(e)==187 and e["id.site"].is_unique and b["id.site"].is_unique and tr["butterfly.name"].is_unique
 e=e.merge(b,on="id.site",validate="one_to_one");assert len(e)==187 and e["nat.reg.OD3"].nunique()==36
 d=d[d.observation.isin(["Mai","Juni","Juli","August"])&d["sub.transect"].isin(["A1","A2","A3","A4"])].copy()
 d["n"]=pd.to_numeric(d["butterfly.no"],errors="raise")
 assert len(d)==6634 and d.n.sum()==14167 and d.n.ge(0).all() and (d.n==np.floor(d.n)).all()
 d=d.merge(tr,on="butterfly.name",how="left",validate="many_to_one")
 d=d[d.family.ne("Zygaenidae")];assert d.n.sum()==13975
 d=d[d.rang.eq("SPE")&d.cf.str.casefold().eq("false")&d["larval.feeding.type"].isin(["g","f","w"])].copy()
 assert d.n.sum()==13230 and d["butterfly.name"].nunique()==60
 d=d.merge(e,on="id.site",validate="many_to_one")
 d=d.rename(columns={"id.site":"site","nat.reg.OD3":"block","observation":"round"})
 d["b"]=d["butterfly.name"].map(bn);d["plant"]=d["nectar.plant"].map(bn)
 d["group"]=d.family+"|"+d["larval.feeding.type"]
 named=~d["nectar.plant"].isin(["","NA","na"])
 info={"metadata_semantics_pass":bool(ok),"source_metadata_excerpt":excerpts[:12],"strict_classified_records":len(d),"strict_individuals":int(d.n.sum()),"activity_counts":d.activity.value_counts().to_dict(),"activity_named_nectar":d[named].activity.value_counts().to_dict(),"named_nectar_rows":int(named.sum()),"named_sa_rows":int((named&d.activity.eq("sa")).sum())}
 x=d[d.activity.eq("sa")&named&d.b.notna()&d.plant.notna()&d.n.gt(0)].copy()
 info.update(strict_nectar_rows=len(x),strict_nectar_count_sum=int(x.n.sum()),nectar_sites=x.site.nunique(),nectar_blocks=x.block.nunique(),nectar_butterfly_labels=x.b.nunique(),nectar_plant_labels=x.plant.nunique(),nectar_groups=x.group.nunique(),unique_pairs=x[["b","plant"]].drop_duplicates().shape[0],site_rounds=x[["site","round"]].drop_duplicates().shape[0])
 print("NECTAR_SOURCE",json.dumps(info,ensure_ascii=False),flush=True)
 return x,e,info
def split(e):
 B=[]
 for block,g in e.groupby("nat.reg.OD3"):
  reg=sorted(g.region.value_counts().items(),key=lambda x:(-x[1],x[0]))[0][0]
  B.append((str(block),reg,len(g)))
 parts={}
 for reg in sorted(set(x[1] for x in B)):
  cnt=[0,0]
  for block,r,n in sorted([x for x in B if x[1]==reg],key=lambda x:(-x[2],x[0])):
   j=0 if cnt[0]<=cnt[1] else 1;parts[block]=j;cnt[j]+=n
 assert len(parts)==36 and set(parts.values())=={0,1}
 return parts
def score_model(tr):
 # Training-only taxon eligibility. Plant pool probability estimated from the
 # same strict training rows (unseen labels cannot be evaluated in this model).
 b=tr.groupby("b").site.nunique();p=tr.groupby("plant").site.nunique()
 bs=sorted(b[b>=3].index);ps=sorted(p[p>=3].index)
 u=tr[tr.b.isin(bs)&tr.plant.isin(ps)].copy()
 bs=sorted(u.b.unique());ps=sorted(u.plant.unique())
 if not bs or not ps:return {},{},None,None,None
 gr=sorted(u.group.unique());bi={k:i for i,k in enumerate(bs)};pi={k:i for i,k in enumerate(ps)};gi={k:i for i,k in enumerate(gr)}
 C=np.zeros((len(bs),len(ps)));G=np.zeros((len(gr),len(ps)))
 for r in u.itertuples(index=False):
  C[bi[r.b],pi[r.plant]]+=1;G[gi[r.group],pi[r.plant]]+=1
 bg=(C.sum(0)+.5)/(C.sum()+.5*len(ps))
 mp=u[["b","group"]].drop_duplicates();assert mp.b.is_unique
 bgidx=np.array([gi[mp.set_index("b").loc[k,"group"]] for k in bs])
 GP=(G+10*bg)/(G.sum(1,keepdims=True)+10)
 SP=(C+10*GP[bgidx])/(C.sum(1,keepdims=True)+10)
 np.testing.assert_allclose(SP.sum(1),1,atol=1e-12)
 return bi,pi,np.log(SP)-np.log(GP[bgidx]),np.log(GP[bgidx])-np.log(bg),len(u)
def evaluate(te,score,bi,pi,mode,rng):
 key=["site","round","group"] if mode=="species" else ["site","round"]
 groups=[]
 for _,g in te.groupby(key,sort=True):
  if g.b.nunique()<2 or g.plant.nunique()<2:continue
  if mode=="group" and g.group.nunique()<2:continue
  a=np.array([bi[v] for v in g.b]);b=np.array([pi[v] for v in g.plant])
  mat=score[a[:,None],b[None,:]]
  if np.ptp(mat)<1e-14:continue
  groups.append((g.site.iloc[0],g.block.iloc[0],mat,set(g.b)))
 rows=sum(len(m) for s,b,m,t in groups);sites=sorted(set(s for s,b,m,t in groups));blocks=sorted(set(b for s,b,m,t in groups));species=set().union(*(t for s,b,m,t in groups)) if groups else set()
 support=dict(rows=rows,sites=len(sites),blocks=len(blocks),species=len(species),strata=len(groups))
 if rows<100 or len(sites)<20 or len(blocks)<10 or len(species)<10:return dict(status="STOP_INFORMATIVE_SUPPORT",**support)
 ns=collections.Counter();siteblocks=collections.defaultdict(set)
 for s,b,m,t in groups:ns[s]+=len(m);siteblocks[b].add(s)
 assert sum(map(len,siteblocks.values()))==len(sites)
 perm=np.zeros(9999);blocksum=collections.defaultdict(float);obs=0.;expected=0.
 for s,b,m,t in groups:
  n=len(m);w=1/(len(blocks)*len(siteblocks[b])*ns[s]);actual=float(np.trace(m));ex=float(m.mean()*n)
  obs+=w*actual;expected+=w*ex;blocksum[b]+=(actual-ex)/(len(siteblocks[b])*ns[s])
  # Uniform random row permutations; conditional on both recorded label margins.
  idx=np.argsort(rng.random((len(perm),n)),axis=1)
  perm+=w*m[np.arange(n)[None,:],idx].sum(1)
 assert abs(obs-expected-np.mean(list(blocksum.values())))<1e-12
 mc=float(perm.std(ddof=1)/np.sqrt(len(perm)))
 assert abs(float(perm.mean())-expected)<=5*mc+1e-10
 v=np.array([blocksum[b] for b in blocks]);J=rng.integers(0,len(v),(9999,len(v)))
 ci=np.quantile(v[J].mean(1),[.025,.975])
 return dict(status="COMPLETE",**support,observed_score=obs,exact_null_score=expected,excess=obs-expected,ci95=ci.tolist(),permutation_p=float((1+(perm>=obs-1e-14).sum())/10000),positive_blocks=int((v>0).sum()),null_mean_error=float(abs(perm.mean()-expected)),null_mean_mc_se=mc)
def main(path,out):
 out.mkdir(parents=True,exist_ok=True);x,e,info=load(path);receipt={"status":"STOP_SOURCE_SEMANTICS","source":info,"results":[],"no_field_preference_inference":True}
 if info["metadata_semantics_pass"] and len(x)>=100:
  parts=split(e);x["half"]=x.block.map(parts);assert x.half.notna().all()
  summary=[]
  for direction in [0,1]:
   tr=x[x.half==direction];te=x[x.half!=direction];assert not set(tr.block)&set(te.block)
   bi,pi,sp,gp,n=score_model(tr)
   te=te[te.b.isin(bi)&te.plant.isin(pi)]
   meta=dict(train_half=direction,train_rows=len(tr),train_eligible_rows=n,test_eligible_rows=len(te),train_species=len(bi),train_plants=len(pi))
   print("NECTAR_SPLIT",json.dumps(meta),flush=True)
   for mode,score in [("species",sp),("group",gp)]:
    r=dict(**meta,mode=mode)
    if score is None:r["status"]="STOP_TRAIN_SUPPORT"
    else:r.update(evaluate(te,score,bi,pi,mode,np.random.default_rng(SEED+10*direction+(mode=="group"))))
    summary.append(r)
  prim=[r for r in summary if r["mode"]=="species"]
  if all(r["status"]=="COMPLETE" for r in prim):
   adj=multipletests([r["permutation_p"] for r in prim],method="holm")[1]
   for r,p in zip(prim,adj):r["holm_p"]=float(p);r["pass"]=bool(p<.05 and r["ci95"][0]>0)
   receipt["primary_joint_pass"]=all(r["pass"] for r in prim);receipt["status"]="COMPLETE"
  else:receipt["status"]="STOP_PRIMARY_SUPPORT"
  receipt["results"]=summary
  for r in summary:print("NECTAR_TEST",json.dumps(r,separators=(",",":")),flush=True)
 (out/"receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
 print("FINAL_STATUS",receipt["status"],flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--source",required=True,type=pathlib.Path);p.add_argument("--out",required=True,type=pathlib.Path);a=p.parse_args();main(a.source,a.out)
