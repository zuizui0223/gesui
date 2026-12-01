#!/usr/bin/env python3
import argparse,collections,gzip,hashlib,inspect,io,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
from sklearn.model_selection import GroupKFold
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261201_grassworks_host_cover"))
import source as S
SEED=20261201
CAT=["region","obs.year","mngm.type","hydrology","site.type"]
NUM=["pH.site","agrar.r600","lc.shannon.div.r600","hanski.lcp.grasslands.r600","cover.grass","forb.grass.ratio","flower.cover","cover.vegetation","plant.richness","veg.heterogeneity"]
ALPHA=.025
def source_replay(path,audit,old,gate,out):
 p=ROOT/"analysis/20261201_grassworks_host_cover/source.py";b=p.read_bytes()
 assert S.gitsha(b)=="7ac01d8ee400fe082f1ade4e95633d4f1d7fb37c"
 assert S.sha(gate.read_bytes())=="db1801b5e6f1590ffa0ccbd53c7831755f373fee477e931c6412ed1aa98365fd"
 with zipfile.ZipFile(gate) as z:gold=json.loads(z.read("receipt.json"))
 assert gold["status"]=="PASS_HOST_RESOURCE_SOURCE_ONLY"
 script=inspect.getsource(S.main);anchor=" # Derived resource metrics can be recomputed locally; do not export per-site rows until model protocol.\n save()"
 assert script.count(anchor)==1
 ns=dict(S.__dict__);exec(compile(script.replace(anchor,anchor+"\n return W,resources,summary,rel,env,block,extra,q,eligible"),"<pinned source replay return>", "exec"),ns)
 W,resources,summary,rel,env,block,extra,q,eligible=ns["main"](path,audit,old,out/"source_replay")
 assert len(resources)==33 and len(W)==187 and W.shape[1]==465
 assert summary==gold["species_support"]
 names=sorted(resources);assert names==sorted(x["butterfly"] for x in gold["species_support"] if x["pass"])
 ex=extra.copy();ex["site"]=ex.Event.str.replace("-","_",regex=False)
 years=env.set_index("id.site")["obs.year"].astype(int)
 assert set(ex.site)<=set(years.index)
 assert pd.to_datetime(ex["Date/Time"],format="mixed").dt.year.eq(ex.site.map(years)).all()
 assert set(ex["ID qualifier"])<={"","cf."}
 ex["name"]=ex.Taxa.map(S.bn);ex=ex[ex.name.notna()&ex["ID qualifier"].eq("")]
 # All four quadrats and additional transect search, presence only.
 seen={s:set(g.name) for s,g in ex.groupby("site")}
 H=np.column_stack([resources[k][0].reindex(W.index).to_numpy(float) for k in names])
 Q=(H>0).astype(float);P=Q.copy()
 for i,s in enumerate(W.index):
  for j,k in enumerate(names):
   if seen.get(s,set())&rel[k]:P[i,j]=1
 assert (P>=Q).all()
 with zipfile.ZipFile(path) as z:
  files={pathlib.PurePosixPath(k).name:k for k in z.namelist() if not k.endswith("/")}
  def df(n,cols):return pd.read_csv(z.open(files[n]),dtype=str,keep_default_na=False,usecols=cols)
  f=df("data_all.csv",["id.site"]+CAT+NUM).set_index("id.site").reindex(W.index)
  obs=df("data_butterfly_raw.csv",["id.site","observation","sub.transect","butterfly.name","cf","butterfly.no"])
  tr=df("data_butterfly_rl_traits_grassworks.csv",["butterfly.name","rang","family","larval.feeding.type"])
 assert f.index.is_unique and len(f)==187 and tr["butterfly.name"].is_unique
 # Exact previous survey scope, label census.
 rounds=sorted(set(obs.observation))
 use_rounds=["May","June","July","August"] if {"May","June","July","August"}<=set(rounds) else [v for v in rounds if v!="April"]
 obs=obs[obs.observation.isin(use_rounds)&obs["sub.transect"].isin(["A1","A2","A3","A4"])].copy()
 obs["n"]=pd.to_numeric(obs["butterfly.no"],errors="raise")
 assert obs.n.ge(0).all() and np.all(obs.n==np.floor(obs.n))
 assert len(obs)==6634 and obs.n.sum()==14167,(len(obs),float(obs.n.sum()),rounds)
 obs=obs.merge(tr,on="butterfly.name",how="left",validate="many_to_one")
 # Earlier whole non-Zygaenidae count includes uncertain native labels.
 obs=obs[obs.family.ne("Zygaenidae")].copy()
 assert obs.n.sum()==13975
 strict=obs[obs.rang.eq("SPE")&obs.cf.str.casefold().eq("false")].copy()
 strict["name"]=strict["butterfly.name"].map(S.bn)
 strict=strict[strict.name.notna()]
 counts=strict.groupby(["id.site","name"]).n.sum().unstack(fill_value=0).reindex(index=W.index,columns=names,fill_value=0).to_numpy(float)
 assert np.isfinite(counts).all() and counts.min()>=0
 for c in CAT:f[c]=f[c].replace({"":"UNKNOWN","NA":"UNKNOWN"})
 for c in NUM:f[c]=pd.to_numeric(f[c],errors="coerce")
 valid=np.isfinite(f[NUM].to_numpy(float)).all(1)&(counts.sum(1)>0)
 blocks=block["nat.reg.OD3"].reindex(W.index).to_numpy(str)
 region=f.region.to_numpy(str)
 support={"source_sites":187,"source_blocks":36,"species":len(names),"strict_source_counts":float(strict.n.sum()),"selected_counts":float(counts.sum()),"positive_selected_sites":int((counts.sum(1)>0).sum()),"complete_positive_sites":int(valid.sum()),"complete_blocks":int(len(set(blocks[valid]))),"region_sites":dict(collections.Counter(region[valid])),"additional_host_presence_cells":int((P>Q).sum()),"quadrat_presence_fraction":float(Q.mean()),"transect_union_presence_fraction":float(P.mean()),"rounds_used":use_rounds,"selected_species":names}
 support["pass"]=valid.sum()>=120 and len(set(blocks[valid]))>=30 and len(support["region_sites"])==3 and min(support["region_sites"].values())>=20
 print("RESPONSE_SUPPORT",json.dumps(support),flush=True)
 return f.iloc[np.flatnonzero(valid)],counts[valid],P[valid],Q[valid],np.log1p(H[valid]),blocks[valid],region[valid],support
def design(f,tr,te):
 x=f[NUM].to_numpy(float);mu=x[tr].mean(0);sd=x[tr].std(0);keep=sd>1e-12
 x=(x[:,keep]-mu[keep])/sd[keep]
 features=[np.ones((len(f),1)),x]
 for k in CAT:
  a=f[k].to_numpy(str);levels=sorted(set(a[tr]));features.append(np.column_stack([a==v for v in levels]).astype(float))
 X=np.column_stack(features)
 return X[tr],X[te]
def host_scale(H,tr,te):
 mu=H[tr].mean(0);sd=H[tr].std(0);use=sd>1e-10;Z=np.zeros_like(H)
 Z[:,use]=(H[:,use]-mu[use])/sd[use]
 return Z[tr],Z[te]
def fit(X,Y,hosts,Z,host_test):
 n,k=Y.shape;p=X.shape[1];m=len(hosts)
 def calc(theta,grad=True):
  b=theta[:p*k].reshape(p,k);c=theta[p*k:]
  a=X@b
  for j,h in enumerate(hosts):a+=c[j]*h
  lp=a-logsumexp(a,axis=1,keepdims=True);res=(np.exp(lp)-Y)/n
  loss=-float(np.sum(Y*lp)/n)+ALPHA/2*float(theta@theta)
  g=np.r_[(X.T@res).ravel(),[float(np.sum(res*h)) for h in hosts]]+ALPHA*theta
  return loss,g
 theta=np.zeros(p*k+m)
 rng=np.random.default_rng(SEED);direction=rng.normal(size=len(theta));direction/=np.linalg.norm(direction)
 f,g=calc(theta);step=1e-5;err=abs((calc(theta+step*direction)[0]-calc(theta-step*direction)[0])/(2*step)-g@direction);assert err<1e-7,err
 res=minimize(calc,theta,method="L-BFGS-B",jac=True,options={"maxiter":1000,"ftol":1e-12,"gtol":1e-7})
 gn=float(np.max(np.abs(res.jac)));assert res.success and gn<1e-4,(res.message,gn)
 b=res.x[:p*k].reshape(p,k);c=res.x[p*k:];v=Z@b
 for j,h in enumerate(host_test):v+=c[j]*h
 lp=v-logsumexp(v,axis=1,keepdims=True)
 np.testing.assert_allclose(np.exp(lp).sum(1),1,atol=1e-12)
 return lp,c,gn,err
def evaluate(f,N,P,Q,H,blocks,regions):
 count=N/N.sum(1,keepdims=True);inc=(N>0)/(N>0).sum(1,keepdims=True)
 rows=[];details=[]
 splits=list(GroupKFold(n_splits=5).split(f,groups=blocks))
 assert len(splits)==5
 for split_type,folds in [("OD3",splits),("macroregion",[(np.flatnonzero(regions!=r),np.flatnonzero(regions==r)) for r in sorted(set(regions))])]:
  for i,(tr,te) in enumerate(folds):
   # For macroregion folds explicitly purge cross-region OD3 groups.
   if split_type=="macroregion":tr=tr[~np.isin(blocks[tr],blocks[te])]
   if len(tr)<60 or len(te)==0:
    details.append(dict(split=split_type,fold=i,status="STOP_TRAIN_SUPPORT",train=len(tr),test=len(te)));continue
   assert not set(blocks[tr])&set(blocks[te])
   X,Z=design(f,tr,te)
   a,b=zip(*(host_scale(h,tr,te) for h in [P,Q,H]))
   for kind,Y in [("count",count),("incidence",inc)]:
    for m,tag in enumerate(["B","P","PQ","PQH"]):
     lp,c,gn,err=fit(X,Y[tr],list(a[:m]),Z,list(b[:m]))
     true=N[te]==N[te].max(1,keepdims=True);T=true/true.sum(1,keepdims=True)
     top=lp==lp.max(1,keepdims=True);top=top/top.sum(1,keepdims=True)
     ce=-(Y[te]*lp).sum(1);win=-(T*lp).sum(1)
     details.append(dict(split=split_type,fold=i,kind=kind,model=tag,status="FIT",train=len(tr),test=len(te),host_coeff=c.tolist(),max_gradient=gn,finite_difference_error=err))
     for j,s in enumerate(te):rows.append(dict(split=split_type,fold=i,kind=kind,model=tag,block=blocks[s],region=regions[s],ce=float(ce[j]),winner_nll=float(win[j]),top1=float((T[j]*top[j]).sum())))
 d=pd.DataFrame(rows);assert len(d[d.split=="OD3"])==len(f)*8
 agg=d.groupby(["split","kind","model","fold","block"],as_index=False)[["ce","winner_nll","top1"]].mean()
 results=[]
 for (split,kind),g in agg.groupby(["split","kind"]):
  for metric in ["ce","winner_nll","top1"]:
   tab=g.pivot(index=["fold","block"],columns="model",values=metric)
   assert not tab.isna().any().any()
   # Each OD3 is only one primary fold. Macroregion overlaps in OD3 possible, descriptive only.
   if split=="OD3":assert tab.index.get_level_values("block").is_unique
   rng=np.random.default_rng(SEED);J=rng.integers(0,len(tab),(9999,len(tab)))
   for u,v in [("B","P"),("P","PQ"),("PQ","PQH"),("B","PQH")]:
    x=tab[u].to_numpy();y=tab[v].to_numpy();delta=(y-x) if metric=="top1" else x-y
    b=delta[J].mean(1);r={"split":split,"kind":kind,"metric":metric,"base":u,"alt":v,"improvement":float(delta.mean()),"ci95":np.quantile(b,[.025,.975]).tolist(),"ci97_5":np.quantile(b,[.0125,.9875]).tolist(),"positive_blocks":int((delta>0).sum()),"blocks":len(tab)}
    folds=tab.index.get_level_values("fold").to_numpy()
    loo=[float(delta[folds!=k].mean()) for k in sorted(set(folds)) if (folds!=k).any()]
    r["loo_minmax"]=[min(loo),max(loo)] if loo else None
    if metric!="top1":r["gain_pct"]=float(100*delta.mean()/x.mean());r["gain95"]=np.quantile(100*b/x[J].mean(1),[.025,.975]).tolist()
    if split=="OD3" and kind=="count" and metric=="ce" and (u,v) in [("B","P"),("PQ","PQH")]:r["primary_pass"]=bool(r["ci97_5"][0]>0 and len(loo)==5 and min(loo)>0)
    results.append(r)
 return agg,details,results
def main(a):
 a.out.mkdir(parents=True,exist_ok=True)
 f,N,P,Q,H,blocks,regions,support=source_replay(a.source,a.audit,a.old,a.gate,a.out)
 info={"status":"STOP_RESPONSE_SUPPORT","support":support,"source_replay":True,"soil_TN_TOC_not_included":True}
 if support["pass"]:
  L,F,R=evaluate(f,N,P,Q,H,blocks,regions)
  L.to_csv(a.out/"block_losses.csv",index=False)
  pd.DataFrame(F).to_csv(a.out/"fold_models.csv",index=False)
  info.update(status="COMPLETE",results=R,fold_models=F,primary_joint_pass=all(x["primary_pass"] for x in R if "primary_pass" in x))
  for x in R:print("MODEL",json.dumps(x,separators=(",",":")),flush=True)
 (a.out/"receipt.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
 print("FINAL_STATUS",info["status"],flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser()
 for k in ["source","audit","old","gate","out"]:p.add_argument("--"+k,required=True,type=pathlib.Path)
 main(p.parse_args())
