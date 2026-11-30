#!/usr/bin/env python3
import argparse,collections,hashlib,io,json,math,pathlib,re,zipfile
import numpy as np,pandas as pd
from scipy.special import logsumexp
from scipy.stats import rankdata
from sklearn.feature_extraction import DictVectorizer
from sklearn.linear_model import Ridge
ROOT=pathlib.Path(__file__).resolve().parents[2]
SOURCE_SHA="23dfc003ad8fe09399d52e24cc3b3e27c6a3fe853b1ac87a1a847bcfdf6f64da"
RAW="raw cover data for control and NPK at 72 NutNet sites.csv"
META="sites with geolocation and experimental years used.csv"
KNOWN={"GRASS","LEGUME","FORB","GRAMINOID","WOODY","CACTUS","UNKNOWN"}
def load(path):
 b=path.read_bytes();assert hashlib.sha256(b).hexdigest()==SOURCE_SHA
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  files={pathlib.PurePosixPath(x).name:x for x in z.namelist() if not x.endswith("/")}
  receipt=json.loads(z.read(files["source_receipt.json"]));assert receipt["status"]=="ACQUIRED_SCHEMA_REVIEW_REQUIRED" and len(receipt["files"])==9
  for x in receipt["files"]:
   a=z.read(files[x["name"]]);assert len(a)==x["bytes"] and hashlib.sha256(a).hexdigest()==x["sha256"] and hashlib.md5(a).hexdigest()==x["md5"]
  assert next(x["sha256"] for x in receipt["files"] if x["name"]==RAW)=="33135011701f0f8652bc070e8e2808e08017e8fb989ac520867061837abf2a1a"
  assert next(x["sha256"] for x in receipt["files"] if x["name"]==META)=="b69703ad3ebfe0924b40c0449ad1d96ce47eccfd6af68e15f8dba051d7799f20"
  d=pd.read_csv(z.open(files[RAW]));meta=pd.read_csv(z.open(files[META]))
 return d,meta
def make(d,meta):
 assert len(d)==5668 and len(meta)==72 and meta.site_code.nunique()==72
 d=d.loc[d.year_trt==4].copy();d["arm"]=d.trt.astype(str).str.strip().str.casefold()
 assert set(d.arm)=={"control","npk"},set(d.arm)
 assert d.max_cover.notna().all() and (d.max_cover>=0).all()
 d=d[d.max_cover>0].copy();assert len(d)==4934
 assert d.standard_taxon.notna().all()
 d["tax"]=d.standard_taxon.astype(str).str.strip();assert (d.tax!="").all()
 d["group"]=d.functional_group.fillna("UNKNOWN").astype(str).str.strip().str.upper()
 assert set(d.group)<=KNOWN,set(d.group)
 key=["site_code","block","arm","plot","tax"]
 assert not d.duplicated(key).any()
 plots=d[["site_code","block","arm","plot"]].drop_duplicates()
 assert len(plots)==444 and d.site_code.nunique()==72
 m=meta.set_index("site_code");coord={s:(float(x.Latitude),float(x.Longitude)) for s,x in m.iterrows()};assert len(set(coord.values()))==70
 countries={s:s.rsplit(".",1)[-1].lower() for s in coord}
 assert all(re.fullmatch("[a-z]{2,3}",x) for x in countries.values()),sorted(set(countries.values()))
 assert len(set(countries.values()))>=8
 data=[];arms=[];blocks=[]
 for s,g in d.groupby("site_code",sort=True):
  blk=sorted(g.block.unique());assert len(blk)==3
  arm={};gd={}
  for b in blk:
   for a in ["control","npk"]:
    sub=g[(g.block==b)&(g.arm==a)];n=sub["plot"].nunique();assert n>=1
    cv=(sub.groupby("tax").max_cover.sum()/n).to_dict();assert cv
    arm[b,a]=cv
    if a=="control":gd[b]={k:set(v.group) for k,v in sub.groupby("tax")}
  for b in blk:
   other=[x for x in blk if x!=b]
   labels=sorted(set().union(*(set(arm[x,"control"]) for x in other)))
   pool={k:sum(arm[x,"control"].get(k,0) for x in other)/2 for k in labels}
   assert all(x>0 for x in pool.values())
   cv,ev=arm[b,"control"],arm[b,"npk"]
   maxima={a:{k for k,v in z.items() if v==max(z.values())} for a,z in [("control",cv),("npk",ev)]}
   ref=sorted(k for k,x in pool.items() if x==max(pool.values()))[0]
   tag=str(s)+"|"+str(b)
   arms.append(dict(site=s,block=tag,country=countries[s],coord=coord[s],total_delta=sum(ev.values())-sum(cv.values()),max_delta=max(ev.values())-max(cv.values()),ref_control=float(ref in maxima["control"]),ref_npk=float(ref in maxima["npk"]),cov_control=len(maxima["control"]&set(labels))/len(maxima["control"]),cov_npk=len(maxima["npk"]&set(labels))/len(maxima["npk"])))
   blocks.append((tag,s,countries[s],len(labels)))
   for k in labels:
    gs=set().union(*(gd[x].get(k,set()) for x in other));group=next(iter(gs)) if len(gs)==1 and "UNKNOWN" not in gs else "UNKNOWN"
    data.append(dict(site=s,block=tag,country=countries[s],coord=coord[s],tax=k,group=group,donor=math.log1p(pool[k]),control=math.log1p(cv.get(k,0)),npk=math.log1p(ev.get(k,0)),true_control=(1/len(maxima["control"]) if k in maxima["control"] else 0.),true_npk=(1/len(maxima["npk"]) if k in maxima["npk"] else 0.)))
 a=pd.DataFrame(arms);x=pd.DataFrame(data);assert len(a)==216
 means=a.groupby("site")[["total_delta","max_delta","ref_control","ref_npk","cov_control","cov_npk"]].mean().mean().to_dict()
 assert abs(means["total_delta"]-10.053519)<1e-5 and abs(means["max_delta"]-11.21181)<1e-5,means
 assert abs(means["ref_control"]-.52315)<1e-5 and abs(means["ref_npk"]-.35648)<1e-5,means
 return x,a,means
def weights(df):
 n=df.groupby("block").block.transform("size").to_numpy(float);w=1/n
 # Every site has three held blocks.
 return w*len(w)/w.sum()
def features(df,mode,eligible):
 out=[]
 for x in df.itertuples(index=False):
  g=x.group;k=x.tax+"|"+g;z={"donor":float(x.donor)}
  if mode in ("group","identity"):z.update({"group="+g:1.,"donor:group="+g:float(x.donor)})
  if mode=="identity" and k in eligible:z["identity="+k]=1.
  out.append(z)
 return out
def fit(tr,te,y,mode,eligible):
 vec=DictVectorizer(sparse=False);X=vec.fit_transform(features(tr,mode,eligible));Z=vec.transform(features(te,mode,eligible));w=weights(tr)
 # Fixed donor coordinate is log1p cover, group/identity one-hot not rescaled.
 model=Ridge(alpha=10,solver="svd").fit(X,y,sample_weight=w);out=model.predict(Z)
 a=np.column_stack([np.ones(len(X)),X]);b=np.column_stack([np.ones(len(Z)),Z]);sw=np.sqrt(w);pen=np.diag([0.]+[math.sqrt(10)]*X.shape[1])
 co=np.linalg.lstsq(np.vstack([a*sw[:,None],pen]),np.r_[np.asarray(y)*sw,np.zeros(len(pen))],rcond=None)[0]
 err=float(np.max(np.abs(out-b@co)));assert err<1e-8
 return out,err
def losses(z,true,actual):
 p=z-logsumexp(z);ranks=rankdata(-z,method="average")
 top=z==z.max();pred=top/top.sum();mass=true.sum()
 # Tie-weighted outside candidate wins yield zero on unconditional rank metrics.
 return dict(winner_nll=float(-(true*p).sum()/mass) if mass>0 else np.nan,top1=float(true@pred),mrr=float((true/ranks).sum()),logcover_mse=float(np.mean((actual-z)**2)),coverage=float(mass))
def main(path,out):
 out.mkdir(parents=True,exist_ok=True);d,m=load(path);x,a,means=make(d,m)
 countries=sorted(x.country.unique());rows=[];support=[];maxerr=0
 # Audit every held-country training support before fitting any responses.
 folds=[];stops=[]
 for country in countries:
  te=x[x.country==country].copy();tr=x[x.country!=country].copy()
  tr=tr[~tr.coord.isin(set(te.coord))]
  assert not set(tr.site)&set(te.site) and not set(tr.coord)&set(te.coord)
  z=dict(country=country,train_sites=int(tr.site.nunique()),target_sites=int(te.site.nunique()))
  if z["train_sites"]<40:stops.append(z)
  else:folds.append(z)
 print("COUNTRY_SOURCE_SUPPORT",json.dumps({"eligible":folds,"stopped":stops}),flush=True)
 allowed={z["country"] for z in folds}
 evalsites=x[x.country.isin(allowed)].site.nunique()
 if evalsites<50 or len(allowed)<8:
  summary={"status":"STOP_COUNTRY_TRAIN_SUPPORT","source_sha":SOURCE_SHA,"original_replay":means,"eligible_folds":folds,"stopped_folds":stops,"eligible_sites":int(evalsites),"eligible_countries":len(allowed),"no_ecological_models_fitted":True}
  (out/"receipt.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n");print("FINAL_STATUS",json.dumps(summary),flush=True);return
 for country in sorted(allowed):
  te=x[x.country==country].copy();tr=x[x.country!=country].copy()
  forbidden=set(te.coord);tr=tr[~tr.coord.isin(forbidden)]
  assert tr.site.nunique()>=40 and not set(tr.site)&set(te.site) and not set(tr.coord)&set(te.coord)
  t=tr.assign(id=tr.tax+"|"+tr.group)
  binomial=t.tax.str.fullmatch(r"[A-Z][A-Za-z-]+ [a-z][a-z-]+")
  supportid=t[binomial].groupby("id").agg(sites=("site","nunique"),countries=("country","nunique"))
  elig=set(supportid.index[(supportid.sites>=3)&(supportid.countries>=2)])
  cb,e=fit(tr,te,tr.control,"group",set());maxerr=max(maxerr,e)
  delta=tr.npk-tr.control;S,e=fit(tr,te,delta,"shared",set());maxerr=max(maxerr,e)
  G,e=fit(tr,te,delta,"group",set());maxerr=max(maxerr,e)
  I,e=fit(tr,te,delta,"identity",elig);maxerr=max(maxerr,e)
  te=te.assign(donor_only=te.donor.to_numpy(),control_model=cb,shared=cb+S,group_model=cb+G,identity_model=cb+I)
  support.append(dict(country=country,train_sites=int(tr.site.nunique()),target_sites=int(te.site.nunique()),eligible_identity_labels=len(elig),target_identity_label_coverage=float((te.tax+"|"+te.group).isin(elig).mean())))
  for block,q in te.groupby("block",sort=True):
   for model in ["donor_only","control_model","shared","group_model","identity_model"]:
    for arm in ["npk","control"]:
     ll=losses(q[model].to_numpy(),q["true_"+arm].to_numpy(),q[arm].to_numpy())
     rows.append({"country":country,"site":q.site.iloc[0],"block":block,"model":model,"arm":arm,**ll})
 df=pd.DataFrame(rows);assert len(df)==int(evalsites)*3*5*2
 # Primary conditional NLL averages observed winner mass across supported blocks per site.
 # Other metrics retain all blocks, even when the winner is outside the donor pool.
 s=df.groupby(["country","site","model","arm"]).mean(numeric_only=True).reset_index()
 tab=s.groupby(["country","model","arm"]).mean(numeric_only=True).reset_index()
 for k in ["npk","control"]:
  v=df[(df.arm==k)&(df.model=="donor_only")];assert len(v)==int(evalsites)*3
  expected=a[a.country.isin(allowed)].groupby("site")["cov_"+k].mean().mean()
  assert abs(v.groupby("site").coverage.mean().mean()-expected)<1e-12
 nvalid=s[(s.arm=="npk")&(s.model=="shared")].dropna(subset=["winner_nll"])
 gate=nvalid.site.nunique()>=50 and nvalid.country.nunique()>=8
 result=[];rng=np.random.default_rng(20261201)
 for arm in ["npk","control"]:
  for metric in ["winner_nll","top1","mrr","logcover_mse"]:
   T=tab[tab.arm==arm].pivot(index="country",columns="model",values=metric).dropna()
   names=sorted(T.index);T=T.reindex(names);J=rng.integers(0,len(T),(9999,len(T)))
   for a0,b0 in [("donor_only","control_model"),("control_model","shared"),("shared","group_model"),("group_model","identity_model")]:
    u,v=T[a0].to_numpy(),T[b0].to_numpy()
    diff=(v-u) if metric in ("top1","mrr") else (u-v)
    B=diff[J].mean(1);loo=[float(np.delete(diff,i).mean()) for i in range(len(T))]
    z=dict(arm=arm,metric=metric,base=a0,alternative=b0,countries=len(T),improvement=float(diff.mean()),ci95=np.quantile(B,[.025,.975]).tolist(),ci97_5=np.quantile(B,[.0125,.9875]).tolist(),positive_countries=int((diff>0).sum()),loo_minmax=[min(loo),max(loo)])
    if metric not in ("top1","mrr"):
     z["relative_gain_pct"]=float(100*diff.mean()/u.mean())
    if arm=="npk" and metric=="winner_nll" and (a0,b0) in [("shared","group_model"),("group_model","identity_model")]:
     z["primary_pass"]=bool(gate and z["ci97_5"][0]>0 and min(loo)>0)
    result.append(z)
 tab.to_csv(out/"country_losses.csv",index=False);pd.DataFrame(support).to_csv(out/"support.csv",index=False)
 summary={"status":"COMPLETE" if gate else "STOP_CONDITIONAL_WINNER_SUPPORT","source_sha":SOURCE_SHA,"original_replay":means,"sites":72,"blocks":216,"countries":len(countries),"evaluated_sites":int(evalsites),"eligible_folds":folds,"stopped_folds":stops,"conditional_npk_sites":int(nvalid.site.nunique()),"conditional_npk_countries":int(nvalid.country.nunique()),"candidate_rows":len(x),"solver_error":maxerr,"country_equal_means":tab.groupby(["arm","model"]).mean(numeric_only=True).reset_index().replace({np.nan:None}).to_dict(orient="records"),"contrasts":result,"interpretation":"Conditional on donor-observed candidates; no temporal, universal causal nutrient, biomass or sewage inference."}
 (out/"receipt.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
 print("NUTNET_SUPPORT",json.dumps({k:v for k,v in summary.items() if k not in {"contrasts","country_equal_means"}},allow_nan=False),flush=True)
 print("MEANS",json.dumps(summary["country_equal_means"],allow_nan=False),flush=True)
 for z in result:print(json.dumps(z,separators=(",",":")),flush=True)
 print("FINAL_STATUS",summary["status"],flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--source",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.source,a.out)
