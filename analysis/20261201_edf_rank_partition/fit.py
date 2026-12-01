#!/usr/bin/env python3
import argparse,json,pathlib,sys,collections,math,zipfile
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261130_chempop_family_identity"))
import audit_identity as P
CHEM=list(P.CHEM);EDF="edf_log1p";BG=[k for k in P.BASE if k!=EDF]
Y0=["log_rare50","simpson","log_total"]
Y1=["total","top_count","rest_count","floor","excess","hill2_over_S","low_share","high_share","low_minus_high"]
Y=Y0+Y1;SEED=20261201
def design(q):
 cols=BG+[EDF]+CHEM
 z=q[cols].astype(float);sd=z.std(ddof=0);assert (sd>1e-12).all()
 z=(z-z.mean())/sd
 X=np.column_stack([np.ones(len(q)),z,pd.get_dummies(q.region,drop_first=True,dtype=float)])
 w=1/q.groupby("site_region_id").site_region_id.transform("size").to_numpy(float)
 j=1+len(BG);ic=np.arange(j+1,j+4);short=np.array([i for i in range(X.shape[1]) if i not in ic])
 assert np.linalg.matrix_rank(X)==X.shape[1]
 vif={}
 for k,i in zip([EDF]+CHEM,[j,*ic]):
  x=X[:,i];a=np.delete(X,i,axis=1);res=x-a@np.linalg.lstsq(a,x,rcond=None)[0]
  vif[k]=float(x@x/(res@res))
 return X,w,j,ic,short,z[CHEM].to_numpy(),vif
def fit_partition(q):
 X,w,j,ic,short,C,vif=design(q);assert max(vif.values())<=15,vif
 V=q[Y].to_numpy(float);sw=np.sqrt(w)
 A=X*sw[:,None];Z=np.column_stack([V,C])*sw[:,None]
 # Cluster sufficient statistics; site-equal weights fixed for all fits.
 g=q.site_region_id.to_numpy();sites,iv=np.unique(g,return_inverse=True)
 G=len(sites);k=X.shape[1];m=Z.shape[1];XX=np.zeros((G,k,k));XZ=np.zeros((G,k,m))
 for i in range(len(q)):
  XX[iv[i]]+=np.outer(A[i],A[i]);XZ[iv[i]]+=np.outer(A[i],Z[i])
 region=np.array([q.loc[q.site_region_id.eq(s),"region"].iloc[0] for s in sites])
 assert all(q.groupby("site_region_id").region.nunique()==1)
 groups=[np.flatnonzero(region==r) for r in sorted(set(region))]
 def calc(ix):
  a=XX[ix].sum(0);b=XZ[ix].sum(0)
  aa=a[np.ix_(short,short)];bb=b[short]
  if np.linalg.matrix_rank(a)<len(a) or np.linalg.matrix_rank(aa)<len(aa):return None
  f=np.linalg.solve(a,b)[:,:len(Y)];s=np.linalg.solve(aa,bb)
  marginal=s[np.where(short==j)[0][0],:len(Y)]
  aux=s[np.where(short==j)[0][0],len(Y):]
  residual=f[j];prod=aux[:,None]*f[ic]
  removed=marginal-residual
  assert np.max(np.abs(removed-prod.sum(0)))<1e-7
  return np.vstack([marginal,residual,removed,prod,aux[:,None]*np.ones((3,len(Y)))])
 ids=np.arange(G);obs=calc(ids);assert obs is not None
 full=np.linalg.lstsq(A,Z[:,:len(Y)],rcond=None)[0]
 small=np.linalg.lstsq(A[:,short],Z,rcond=None)[0]
 np.testing.assert_allclose(obs[0],small[np.where(short==j)[0][0],:len(Y)],atol=1e-8,rtol=0)
 np.testing.assert_allclose(obs[1],full[j],atol=1e-8,rtol=0)
 rng=np.random.default_rng(SEED);draws=[]
 for _ in range(4999):
  z=calc(np.concatenate([rng.choice(a,len(a),replace=True) for a in groups]))
  if z is not None:draws.append(z)
 assert len(draws)>=4750
 boot=np.array(draws)
 # Region deletion uses same original scaling and drops zero region columns for stability;
 # retain region effects within remaining support by rebuilding design of same columns.
 loo=[]
 for group in groups:
  mask=~np.isin(iv,group);a=A[mask];b=Z[mask]
  def lst(a,b):return np.linalg.lstsq(a,b,rcond=None)[0]
  F=lst(a,b[:,:len(Y)]);S=lst(a[:,short],b)
  sidx=np.where(short==j)[0][0];marg=S[sidx,:len(Y)];res=F[j];aux=S[sidx,len(Y):];pr=aux[:,None]*F[ic]
  np.testing.assert_allclose(marg-res,pr.sum(0),atol=1e-7,rtol=0)
  loo.append(np.vstack([marg,res,marg-res,pr,aux[:,None]*np.ones((3,len(Y)))]))
 loo=np.array(loo)
 tags=["edf_background","edf_after_chem","shared_chemistry_accounting"]+["product_"+c for c in CHEM]+["edf_to_"+c for c in CHEM]
 rows=[]
 for i,t in enumerate(tags):
  for l,y in enumerate(Y if i<6 else ["chemistry_auxiliary"]):
   if i>=6:l=0
   v=float(obs[i,l]);q95=np.quantile(boot[:,i,l],[.025,.975]);qadj=np.quantile(boot[:,i,l],[1/240,239/240])
   rows.append(dict(component=t,response=y,beta=v,lo=float(q95[0]),hi=float(q95[1]),lo99_167=float(qadj[0]),hi99_167=float(qadj[1]),loo_min=float(loo[:,i,l].min()),loo_max=float(loo[:,i,l].max())))
 for i in range(6):
  v=dict(zip(Y,obs[i]));assert abs(v["total"]-v["top_count"]-v["rest_count"])<1e-7
  assert abs(v["simpson"]-v["floor"]-v["excess"])<1e-7
  assert abs(v["low_minus_high"]-v["low_share"]+v["high_share"])<1e-8
 return rows,dict(bootstrap_n=len(draws),vif=vif,site_count=G,regional_support={str(r):len(a) for r,a in zip(sorted(set(region)),groups)},max_partition_error=float(np.max(np.abs(obs[0]-obs[1]-obs[3:6].sum(0)))))
def predict(q,work):
 rows=[];summary=[]
 models={"B":BG,"EDF":BG+[EDF],"chem":BG+CHEM,"joint":BG+[EDF]+CHEM}
 for y in Y0+["top_count","rest_count","excess","hill2_over_S","low_minus_high"]+CHEM:
  ll=[]
  for reg in sorted(q.region.unique()):
   te=q[q.region==reg];tr=q[(q.region!=reg)&~q.site.isin(te.site)]
   if te.site.nunique()<10 or tr.site.nunique()<70:continue
   assert not set(te.site)&set(tr.site)
   a={"region":reg,"response":y,"n_test_sites":int(te.site.nunique()),"n_train_sites":int(tr.site.nunique())}
   for tag,cols in models.items():
    if y in CHEM and tag in ("chem","joint"):continue
    pp=P.prev.predict(tr,te,y,cols)
    a[tag]=float(te.assign(e=(te[y]-pp)**2).groupby("site_region_id").e.mean().mean())
   rows.append(a);ll.append(a)
  assert len(ll)==6
  L=pd.DataFrame(ll);B=L.B.to_numpy();E=L.EDF.to_numpy()
  parts=[("EDF_after_background",B-E,B)]
  if y not in CHEM:
   C=L.chem.to_numpy();F=L.joint.to_numpy()
   parts += [("chem_after_background",B-C,B),("joint",B-F,B),("EDF_after_chem",C-F,C),("chem_after_EDF",E-F,E),("shapley_EDF",((B-E)+(C-F))/2,B),("shapley_chem",((B-C)+(E-F))/2,B)]
   np.testing.assert_allclose(parts[-1][1]+parts[-2][1],B-F,atol=1e-12)
  J=np.random.default_rng(SEED).integers(0,len(ll),(5000,len(ll)))
  for tag,a,b in parts:
   p=100*a.mean()/b.mean();ci=np.quantile(100*a[J].mean(1)/b[J].mean(1),[.025,.975])
   summary.append(dict(response=y,contrast=tag,gain=float(p),lo=float(ci[0]),hi=float(ci[1]),regions_improved=int((a>0).sum())))
 # Exact old point gains, using original prior BASE order (joint columns same).
 with zipfile.ZipFile(work/"concentration.zip") as z:
  original=pd.read_csv(z.open("results.csv")).set_index("response")
 gold={y:float(original.loc[y,"gain"]) for y in Y0}
 for y,v in gold.items():
  g=next(r["gain"] for r in summary if r["response"]==y and r["contrast"]=="chem_after_EDF")
  assert abs(g-v)<1e-8,(g,v)
 return summary,rows
def main(work,out):
 out.mkdir(parents=True,exist_ok=True)
 d,q,C,_,_,scores,orders,wrapper,hashes=P.load(work)
 assert (len(d),len(q),q.site_region_id.nunique())==(1152,700,279)
 assert d.edf_pct.between(0,100).all()
 assert d.groupby("site_region_id").edf_pct.nunique().max()==1
 for name,cols in [("low_share",[k for k in C if k in scores and scores[k]<=4]),("high_share",[k for k in C if k in scores and scores[k]>7])]:d[name]=C[cols].sum(1)/d.total
 d["low_minus_high"]=d.low_share-d.high_share
 key=["site_region_id","site","region","year"]
 x=d.groupby(key,sort=True,as_index=False)[["low_share","high_share","low_minus_high"]].mean()
 q=q.merge(x,on=key,validate="one_to_one");assert len(q)==700
 coeff,qa=fit_partition(q);gain,loss=predict(q,work)
 pd.DataFrame(coeff).to_csv(out/"coefficients.csv",index=False);pd.DataFrame(gain).to_csv(out/"prediction.csv",index=False);pd.DataFrame(loss).to_csv(out/"regional_losses.csv",index=False)
 s={"status":"COMPLETE","prior14_replayed":True,"source_35_members":hashes,"source_wrapper":wrapper,"samples":len(d),"siteyears":len(q),"sites":q.site_region_id.nunique(),"edf_site_constant":True,"edf_pct_range":[float(d.edf_pct.min()),float(d.edf_pct.max())],"qa":qa,"coefficients":coeff,"prediction":gain,"limits":["static modeled effluent percentage, not measured mass","algebraic OVB not causal mediation","no true abundance, biomass or source apportionment","fixed regional prediction losses"]}
 (out/"receipt.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n")
 print("SOURCE_QA",json.dumps({k:v for k,v in s.items() if k not in ("coefficients","prediction","source_35_members")},allow_nan=False),flush=True)
 for x in coeff:print("COEF",json.dumps(x,separators=(",",":")),flush=True)
 for x in gain:print("PRED",json.dumps(x,separators=(",",":")),flush=True)
 print("FINAL_STATUS COMPLETE",flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--work",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.work,a.out)
