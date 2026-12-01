#!/usr/bin/env python3
import argparse,hashlib,json,pathlib,sys,zipfile,collections
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261130_chempop_family_identity"))
import audit_identity as P
CHEM=list(P.CHEM);BASE=list(P.BASE)
Y=["log_rare50","simpson","log_total","total","top_count","rest_count","floor","excess","hill2_over_S"]
SEED=20261201
def main(work,out):
 out.mkdir(parents=True,exist_ok=True)
 path=work/"edf.zip";assert hashlib.sha256(path.read_bytes()).hexdigest()=="458fcf38bc87f68981fe387c920fd7b97c0c44b5741787ac24d92c727c7d6371"
 with zipfile.ZipFile(path) as z:
  gold=json.loads(z.read("receipt.json"))
 assert gold["status"]=="COMPLETE" and gold["prior14_replayed"]
 d,q,C,_,_,scores,orders,wrapper,hashes=P.load(work)
 assert (len(d),len(q),q.site_region_id.nunique())==(1152,700,279) and hashes==gold["source_35_members"]
 assert d.groupby("site_region_id").edf_pct.nunique().max()==1
 edf=q.site_region_id.map(np.log1p(d.groupby("site_region_id").edf_pct.first())).to_numpy()
 error=float(np.max(np.abs(q.edf_log1p.to_numpy()-edf)))
 assert error<1e-12,error
 print("EDF_SOURCE_QA",json.dumps({"raw_site_constancy":True,"maximum_siteyear_roundoff":error}),flush=True)
 q=q.copy();q["edf_log1p"]=edf;q["original_year"]=q.year;z=q[CHEM];z=(z-z.mean())/z.std(ddof=0)
 q["nutrient_index"]=z.mean(axis=1)/z.mean(axis=1).std(ddof=0)
 for col in CHEM:q[col]=z[col]
 # Global standardization fixed, identical between and within estimands.
 for col in BASE:
  q[col]=(q[col]-q[col].mean())/q[col].std(ddof=0)
 summaries=[];results=[];seed=np.random.default_rng(SEED)
 for min_years in [2,3]:
  q0=q[q.groupby("site_region_id").year.transform("size")>=min_years].copy()
  groups=list(q0.groupby("site_region_id",sort=True))
  rc=collections.Counter(g.region.iloc[0] for s,g in groups)
  vary=np.array([g.nutrient_index.std(ddof=0)>1e-10 for s,g in groups])
  # Recover actual years from original scaling for source gap report.
  gaps=[float(x) for _,g in groups for x in np.diff(np.sort(g.original_year.to_numpy()))]
  support={"threshold_years":min_years,"siteyears":len(q0),"sites":len(groups),"regions":dict(rc),"nonzero_within_index_fraction":float(vary.mean()) if len(vary) else 0.}
  if groups:
   mu=np.array([g.nutrient_index.mean() for _,g in groups])
   within=float(np.mean([g.nutrient_index.var(ddof=0) for _,g in groups]))
   between=float(mu.var(ddof=0))
   support["site_equal_nutrient_within_variance"]=within
   support["site_equal_nutrient_between_variance"]=between
   support["within_variance_fraction"]=within/(within+between)
  support["year_gap_min_median_max"]=[min(gaps),float(np.median(gaps)),max(gaps)] if gaps else None
  support["pass"]=len(groups)>=100 and len(q0)>=200 and sum(n>=10 for n in rc.values())>=4 and support["nonzero_within_index_fraction"]>=.8
  summaries.append(support);print("SUPPORT",json.dumps(support),flush=True)
  if not support["pass"]:continue
  regions=sorted(rc);G=len(groups)
  for exps in [["nutrient_index"],CHEM]:
   # Only time-varying nuisance terms are estimable in a within-site fit.
   wcols=[c for c in BASE if any(np.ptp(g[c].to_numpy())>1e-10 for _,g in groups)]
   assert "edf_log1p" not in wcols and "year" in wcols
   cols=exps+wcols;bcols=exps+BASE
   xs=[];ys=[];xb=[];yb=[];reg=[]
   for sid,g in groups:
    a=g[cols].to_numpy(float);b=g[Y].to_numpy(float);n=len(g)
    xs.append((a-a.mean(0))/np.sqrt(n));ys.append((b-b.mean(0))/np.sqrt(n))
    r=g.region.iloc[0];reg.append(r)
    xb.append(np.r_[1.,g[bcols].mean().to_numpy(float),[float(r==x) for x in regions[1:]]]);yb.append(b.mean(0))
   X=np.concatenate(xs);V=np.concatenate(ys);B=np.array(xb);U=np.array(yb)
   # Drop constant/dependent nuisance columns by fixed listed order, never drop exposures.
   def independent(a,nprotected):
    keep=[]
    for j in range(a.shape[1]):
     c=keep+[j]
     if np.linalg.matrix_rank(a[:,c],tol=1e-9)==len(c):keep.append(j)
     elif j<nprotected:return None
    return keep
   iw=independent(X,len(exps));ib=independent(B,1+len(exps))
   if iw is None or ib is None:
    print("STOP_RANK",min_years,exps,flush=True);continue
   X=X[:,iw];B=B[:,ib];xs=[a[:,iw] for a in xs]
   wc=[cols[i] for i in iw];bc=[(["intercept"]+bcols+["region_"+x for x in regions[1:]])[i] for i in ib]
   # Independent direct weighted site fixed-effects regression.
   full=np.concatenate([g[wc].to_numpy(float)/np.sqrt(len(g)) for _,g in groups])
   A=np.zeros((len(X),G));i=0
   for j,(_,g) in enumerate(groups):
    A[i:i+len(g),j]=1/np.sqrt(len(g));i+=len(g)
   rawY=np.concatenate([g[Y].to_numpy(float)/np.sqrt(len(g)) for _,g in groups])
   beta=np.linalg.lstsq(X,V,rcond=None)[0]
   direct=np.linalg.lstsq(np.column_stack([full,A]),rawY,rcond=None)[0][:len(wc)]
   err=float(np.max(np.abs(beta-direct)));assert err<1e-7,err
   AA=np.array([a.T@a for a in xs]);AZ=np.array([a.T@v for a,v in zip(xs,ys)])
   BB=np.einsum("gi,gj->gij",B,B);BZ=np.einsum("gi,gj->gij",B,U)
   rg=[np.flatnonzero(np.array(reg)==r) for r in regions]
   def fit(ix,allow_rank=False):
    a=AA[ix].sum(0);b=BB[ix].sum(0)
    if not allow_rank and (np.linalg.matrix_rank(a)<len(a) or np.linalg.matrix_rank(b)<len(b)):return None
    w=np.linalg.lstsq(a,AZ[ix].sum(0),rcond=None)[0][:len(exps)]
    v=np.linalg.lstsq(b,BZ[ix].sum(0),rcond=None)[0][1:1+len(exps)]
    return np.stack([w,v,v-w])
   obs=fit(np.arange(G));assert obs is not None
   np.testing.assert_allclose(obs[0],beta[:len(exps)],atol=1e-7,rtol=0)
   draws=[]
   for _ in range(4999):
    z=fit(np.concatenate([seed.choice(ix,len(ix),replace=True) for ix in rg]))
    if z is not None:draws.append(z)
   assert len(draws)>=4750
   boot=np.array(draws);loo=[]
   for ix in rg:
    remaining=np.setdiff1d(np.arange(G),ix)
    # direct region-deleted fit; fixed design may contain dependent region columns, so drop them.
    xx=np.concatenate([xs[i] for i in remaining]);vv=np.concatenate([ys[i] for i in remaining])
    bb=B[remaining];uu=U[remaining]
    a=independent(xx,len(exps));b=independent(bb,1+len(exps))
    if a is None or b is None:continue
    w=np.linalg.lstsq(xx[:,a],vv,rcond=None)[0][:len(exps)]
    v=np.linalg.lstsq(bb[:,b],uu,rcond=None)[0][1:1+len(exps)]
    loo.append(np.stack([w,v,v-w]))
   loo=np.array(loo)
   for e,name in enumerate(exps):
    for i,tag in enumerate(["within","between","between_minus_within"]):
     for j,y in enumerate(Y):
      v=float(obs[i,e,j]);ci=np.quantile(boot[:,i,e,j],[.025,.975]);adj=np.quantile(boot[:,i,e,j],[1/120,119/120])
      r=dict(threshold_years=min_years,exposure=name,component=tag,response=y,beta=v,lo=float(ci[0]),hi=float(ci[1]),lo98_333=float(adj[0]),hi98_333=float(adj[1]),loo_min=float(loo[:,i,e,j].min()) if len(loo) else None,loo_max=float(loo[:,i,e,j].max()) if len(loo) else None,loo_n=len(loo),bootstrap_n=len(draws),independent_QA=err)
      results.append(r);print("COEF",json.dumps(r,separators=(",",":")),flush=True)
     z=dict(zip(Y,obs[i,e]));assert abs(z["total"]-z["top_count"]-z["rest_count"])<1e-6;assert abs(z["simpson"]-z["floor"]-z["excess"])<1e-8
   support["within_covariates"]=wcols;support["between_columns"]=bc
 info=dict(status="COMPLETE" if results else "STOP_SUPPORT",prior14_replayed=True,prior_EDF_receipt_verified=True,source_wrapper=wrapper,support=summaries,results=results,limits=["all observed years not adjacent-year change","site fixed effects do not eliminate time-varying confounding","EDF is static and cannot enter within-site model","reported counts not density","no causal source attribution"])
 (out/"receipt.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
 pd.DataFrame(results).to_csv(out/"coefficients.csv",index=False)
 print("FINAL_STATUS",info["status"],flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--work",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.work,a.out)
