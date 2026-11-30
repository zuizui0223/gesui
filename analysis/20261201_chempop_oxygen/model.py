#!/usr/bin/env python3
"""Same-support BOD / dissolved oxygen / nutrient contrast after source gate."""
import argparse,pathlib,sys,json,zipfile,hashlib
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
import source_with_return as S
P=S.prior
BASE=list(S.BASE);CHEM=list(S.CHEM);OXY=["log_bod","do"]
Y=S.Y
def read(path,sha):
 assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
 with zipfile.ZipFile(path) as z:return json.loads(z.read("receipt.json"))
def agg(x,kind):
 key=["site_region_id","site","region","year"];bc=[k for k in BASE if k!="year"]
 a=x.groupby(key,sort=True,as_index=False)[bc+Y].mean()
 c=x.drop_duplicates(key+["sample_date"]).groupby(key,as_index=False)[CHEM+["bod"+kind,"do"+kind]].mean()
 c[CHEM]=np.log1p(c[CHEM]);c["log_bod"]=np.log1p(c["bod"+kind]);c["do"]=c["do"+kind]
 q=a.merge(c[key+CHEM+OXY],on=key,validate="one_to_one");assert len(a)==len(q)
 return q
def design(q,cols):
 z=q[cols].astype(float);sd=z.std(ddof=0);assert (sd>1e-12).all()
 z=(z-z.mean())/sd
 cat=pd.get_dummies(q.region,drop_first=True,dtype=float)
 X=sm.add_constant(pd.concat([z,cat],axis=1)).to_numpy(float)
 assert np.linalg.matrix_rank(X)==X.shape[1]
 w=1/q.groupby("site_region_id").site_region_id.transform("size").to_numpy(float)
 return X,w
def vif(q,cols):
 X,w=design(q,cols);result={}
 for name in CHEM+OXY+["edf_log1p"]:
  if name not in cols:continue
  i=cols.index(name)+1;x=X[:,i];Z=np.delete(X,i,axis=1)
  e=x-Z@np.linalg.lstsq(Z,x,rcond=None)[0]
  result[name]=float((x@x)/(e@e))
 return result
def regress(q,y,cols,exposures):
 X,w=design(q,cols);sw=np.sqrt(w)
 fit=sm.WLS(q[y],X,weights=w).fit(cov_type="cluster",cov_kwds={"groups":q.site_region_id},use_t=False)
 c=np.linalg.lstsq(X*sw[:,None],q[y].to_numpy()*sw,rcond=None)[0]
 np.testing.assert_allclose(c,np.asarray(fit.params),atol=1e-7,rtol=0)
 ci=np.asarray(fit.conf_int());p=np.asarray(fit.pvalues)
 return [dict(exposure=k,beta=float(c[cols.index(k)+1]),lo=float(ci[cols.index(k)+1,0]),hi=float(ci[cols.index(k)+1,1]),p=float(p[cols.index(k)+1])) for k in exposures]
def index(q):
 a=q[CHEM];a=(a-a.mean())/a.std(ddof=0)
 q=q.copy();q["nutrient_index"]=a.mean(axis=1);return q
def predict(q,y,cols0,cols1):
 losses=[]
 for r in sorted(q.region.unique()):
  te=q[q.region==r];tr=q[(q.region!=r)&~q.site.isin(te.site)]
  if te.site.nunique()<10 or tr.site.nunique()<70:continue
  assert not set(tr.site)&set(te.site)
  a=P.prev.predict(tr,te,y,cols0);b=P.prev.predict(tr,te,y,cols1)
  e=te.assign(base=(te[y]-a)**2,full=(te[y]-b)**2).groupby("site_region_id")[["base","full"]].mean().mean()
  losses.append(dict(region=r,base=float(e.base),full=float(e.full),train_sites=tr.site.nunique(),test_sites=te.site.nunique()))
 if len(losses)<4:return dict(pred_status="STOP_REGION_SUPPORT",n_regions=len(losses)),losses
 a=np.array([[v["base"],v["full"]] for v in losses]);g,l,h=P.prev.ci(a)
 return dict(pred_status="COMPLETE",n_regions=len(losses),gain=g,gain_lo=l,gain_hi=h,improved_regions=int((a[:,1]<a[:,0]).sum())),losses
def fit(q,tag,do_prediction):
 # Identical design for all responses preserves count accounting.
 base=BASE+CHEM;full=base+OXY
 v=vif(q,full)
 if max(v.values())>15:return [],[],dict(status="STOP_VIF",vif=v)
 q=index(q);rows=[];loss=[]
 for y in Y:
  for lab,cols,exp in [
   ("NP_before",BASE+["nutrient_index"],["nutrient_index"]),
   ("NP_after",BASE+["nutrient_index"]+OXY,["nutrient_index"]),
   ("joint",full,OXY+CHEM+["edf_log1p"])]:
   for r in regress(q,y,cols,exp):rows.append(dict(panel=tag,response=y,model=lab,**r))
  if do_prediction:
   for lab,c0,c1 in [
    ("NP_to_joint",base,full),("NP_to_BOD",base,base+[OXY[0]]),("NP_to_DO",base,base+[OXY[1]]),
    ("NP_BOD_to_joint",base+[OXY[0]],full),("NP_DO_to_joint",base+[OXY[1]],full),
    ("oxygen_to_joint",BASE+OXY,full),("without_EDF_to_joint",[k for k in full if k!="edf_log1p"],full)]:
    # Primary prediction endpoints only. Count components have coefficient accounting.
    if y not in Y[:3]:continue
    r,ll=predict(q,y,c0,c1);rows.append(dict(panel=tag,response=y,model=lab,exposure="prediction",**r))
    loss.extend(dict(panel=tag,response=y,model=lab,**a) for a in ll)
 r=pd.DataFrame(rows)
 for mod in ["NP_before","NP_after","joint"]:
  for expo,g in r[r.model.eq(mod)].groupby("exposure"):
   b=g.set_index("response").beta
   np.testing.assert_allclose(b.total,b.top_count+b.rest_count,atol=1e-7,rtol=0)
   np.testing.assert_allclose(b.total,b.low_count+b.mid_count+b.high_count+b.unscored_count,atol=1e-7,rtol=0)
 mask=r.model.eq("joint")&r.exposure.isin(OXY)&r.response.isin(Y[:3])
 r.loc[mask,"holm_oxygen_primary"]=multipletests(r.loc[mask,"p"],method="holm")[1]
 return r.to_dict(orient="records"),loss,dict(status="COMPLETE",vif=v)
def main(work,out):
 out.mkdir(parents=True,exist_ok=True)
 gold=read(work/"oxygen.zip","5b98d9edb9e04c503c4d24ecd4628317e275ce5c9d502a1a5531116e10ecdccf")
 docs=read(work/"docs.zip","6b82b538f0ad62a0c5f316c45b31c514aa0448524ba97c299a24516cce0284c3")
 txt=" ".join(r["excerpt"] for r in docs["matched_excerpts"] if r["path"].endswith(".docx"))
 assert "BOD : 5 Day ATU mg/l BOD" in txt and "Oxygen, Dissolved as O2 mg/l OxygenDissolved" in txt and "6-month preceding period" in txt and "WQ_MEAN_LOQ2" in txt
 x,status=S.main(work,out/"source_replay")
 assert status["status"]=="SOURCE_READY_FOR_SEMANTIC_REVIEW"
 assert status["source_support"]==gold["source_support"] and status["source_summary"]==gold["source_summary"] and status["prior_member_hashes"]==gold["prior_member_hashes"]
 with zipfile.ZipFile(work/"oxygen.zip") as z:old=pd.read_csv(z.open("source_members.csv"))
 new=pd.read_csv(out/"source_replay/source_members.csv");pd.testing.assert_frame_equal(old,new)
 q=agg(x,"");assert len(q)==258 and q.site_region_id.nunique()==118
 rows,loss,primary=fit(q,"LOQ2",True)
 sens=[]
 # LOQ1 and LOQ3 must use exact same restricted roster; never choose by signs.
 cols=[k+s for k in ["bod","do"] for s in ["_lo","_hi"]]
 mask=np.isfinite(x[cols]).all(axis=1)&x[cols].ge(0).all(axis=1)
 sub=x[mask].copy()
 status_sens=dict(source_support=S.desc(sub),same_as_primary=len(sub)==len(x))
 if S.gate(status_sens["source_support"]):
  for kind,tag in [("","LOQ2_common"),("_lo","LOQ1_common"),("_hi","LOQ3_common")]:
   rr,_,ss=fit(agg(sub,kind),tag,False);sens.append(dict(panel=tag,**ss));rows.extend(rr)
 else:sens.append(dict(status="STOP_SUPPORT"))
 r=pd.DataFrame(rows);r.to_csv(out/"results.csv",index=False);pd.DataFrame(loss).to_csv(out/"regional_losses.csv",index=False)
 info=dict(status=primary["status"],source_support=status["source_support"],primary=primary,LOQ_sensitivity=status_sens,sensitivity_models=sens,prior14_replayed=True,source_14_oxygen_member_hashes=old[["file","sha256"]].to_dict(orient="records"),results=json.loads(r.to_json(orient="records")),not_sewage_specific=True)
 (out/"receipt.json").write_text(json.dumps(info,indent=2,allow_nan=False))
 print(r[(r.panel.eq("LOQ2"))&r.response.isin(Y[:3])].to_string(index=False));print(json.dumps({k:v for k,v in info.items() if k!="results"},allow_nan=False))
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--work",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.work,a.out)
