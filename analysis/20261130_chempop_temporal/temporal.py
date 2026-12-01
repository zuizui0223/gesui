#!/usr/bin/env python3
"""Fixed adjacent-year contemporaneous differences, not causal or prospective."""
import argparse,pathlib,sys,json
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261130_chempop_family_identity"))
import audit_identity as prior
Y=["log_total","log_rare50","simpson","total","top_count","rest_count","hill2_over_S"]
CHEM=prior.CHEM
B=["early_year","gap","d_month_sin","d_month_cos"]
def main(work,out):
 out.mkdir(parents=True,exist_ok=True)
 _,ag,_,_,_,_,_,wrapper,hashes=prior.load(work)
 assert (len(ag),ag.site_region_id.nunique())==(700,279)
 C=ag[CHEM];z=(C-C.mean())/C.std(ddof=0)
 ag=ag.copy();ag["index"]=z.mean(axis=1)/z.mean(axis=1).std(ddof=0)
 rows=[]
 for sid,g in ag.groupby("site_region_id"):
  g=g.sort_values("year")
  for i in range(1,len(g)):
   a,b=g.iloc[i-1],g.iloc[i];gap=int(b.year-a.year);assert gap>0
   if gap>2:continue
   assert a.site==b.site and a.region==b.region
   r=dict(site_region_id=sid,site=a.site,region=a.region,early_year=float(a.year),gap=gap)
   for k in ["month_sin","month_cos","index"]+CHEM:r["d_"+k]=float(b[k]-a[k])
   for k in Y:r[k]=float(b[k]-a[k])
   rows.append(r)
 q=pd.DataFrame(rows);rc=q.groupby("region").site_region_id.nunique().to_dict() if len(q) else {}
 s=dict(status="STOP_SUPPORT",source_wrapper=wrapper,source_35_members=hashes,prior14_replayed=True,pairs=len(q),sites=int(q.site_region_id.nunique()) if len(q) else 0,regions=rc)
 def save():
  (out/"receipt.json").write_text(json.dumps(s,indent=2,allow_nan=False));print(json.dumps(s,allow_nan=False))
 if len(q)<200 or s["sites"]<100 or sum(v>=10 for v in rc.values())<4:save();return
 w=1/q.groupby("site_region_id").site_region_id.transform("size").to_numpy(float)
 x=q[B].to_numpy(float);x=(x-x.mean(0))/np.where(x.std(0)>0,x.std(0),1)
 X=np.column_stack((np.ones(len(q)),x,pd.get_dummies(q.region,drop_first=True,dtype=float),q.d_index))
 if np.linalg.matrix_rank(X)!=X.shape[1]:s["status"]="STOP_RANK";save();return
 res=[];loss=[]
 for y in Y:
  fit=sm.WLS(q[y],X,weights=w).fit(cov_type="cluster",cov_kwds={"groups":q.site_region_id},use_t=False)
  co=np.linalg.lstsq(X*np.sqrt(w)[:,None],q[y].to_numpy()*np.sqrt(w),rcond=None)[0];np.testing.assert_allclose(co,fit.params,atol=1e-8)
  lo,hi=np.asarray(fit.conf_int())[-1];r=dict(response=y,beta=float(co[-1]),lo=float(lo),hi=float(hi),p=float(fit.pvalues.iloc[-1]));ll=[]
  for reg in sorted(rc):
   te=q[q.region==reg];tr=q[(q.region!=reg)&~q.site.isin(te.site)]
   if te.site.nunique()<10 or tr.site.nunique()<70:continue
   wt=1/tr.groupby("site_region_id").site_region_id.transform("size").to_numpy(float);wt*=len(tr)/wt.sum()
   pred=[]
   for cols in [B,B+["d_"+k for k in CHEM]]:
    sc=StandardScaler().fit(tr[cols]);A=sc.transform(tr[cols]);Z=sc.transform(te[cols]);pred.append(Ridge(alpha=10,solver="svd").fit(A,tr[y],sample_weight=wt).predict(Z))
   v=te.assign(base=(te[y]-pred[0])**2,chem=(te[y]-pred[1])**2,nochange=te[y]**2).groupby("site_region_id")[["base","chem","nochange"]].mean().mean().to_numpy()
   ll.append(v);loss.append(dict(response=y,region=reg,base=float(v[0]),chem=float(v[1]),nochange=float(v[2])))
  if len(ll)>=4:
   a=np.array(ll);mu=a.mean(0);bb=a[np.random.default_rng(20261130).integers(0,len(a),(5000,len(a)))].mean(1)
   for label,i in [("gain",0),("vs_nochange",2)]:r[label]=float(100*(1-mu[1]/mu[i]));r[label+"_95"]=np.quantile(100*(1-bb[:,1]/bb[:,i]),[.025,.975]).tolist()
  res.append(r)
 for r,p in zip(res[:3],multipletests([r["p"] for r in res[:3]],method="holm")[1]):r["holm_p"]=float(p)
 v={r["response"]:r["beta"] for r in res};np.testing.assert_allclose(v["total"],v["top_count"]+v["rest_count"],atol=1e-8)
 s.update(status="COMPLETE",results=res);pd.DataFrame(loss).to_csv(out/"region_losses.csv",index=False);save()
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--work",required=True,type=pathlib.Path);p.add_argument("--out",required=True,type=pathlib.Path);a=p.parse_args();main(a.work,a.out)
