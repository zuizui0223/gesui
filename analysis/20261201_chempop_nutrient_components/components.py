#!/usr/bin/env python3
"""Fixed chemical-specific prediction and contrast analysis, not causal attribution."""
import argparse,pathlib,sys,json,zipfile,hashlib,inspect,itertools
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261201_chempop_oxygen"))
import model as M
S=M.S;CHEM=M.CHEM;BASE=M.BASE;OXY=M.OXY
Y0=["log_total","log_rare50","simpson"]
Y1=["low_share","high_share","low_minus_high"]
Y=Y0+Y1
SHORT=dict(zip(CHEM,["P","NO3","NH4N"]))
SEED=20261201
def load(work,out):
 gold=M.read(work/"oxygen.zip","5b98d9edb9e04c503c4d24ecd4628317e275ce5c9d502a1a5531116e10ecdccf")
 docs=M.read(work/"docs.zip","6b82b538f0ad62a0c5f316c45b31c514aa0448524ba97c299a24516cce0284c3")
 txt=" ".join(r["excerpt"] for r in docs["matched_excerpts"] if r["path"].endswith(".docx"))
 assert "BOD : 5 Day ATU mg/l BOD" in txt and "Oxygen, Dissolved as O2 mg/l OxygenDissolved" in txt and "6-month preceding period" in txt
 code=inspect.getsource(S.main);assert code.count("return x,status")==1
 ns=dict(S.__dict__);exec(compile(code.replace("return x,status","return x,status,d"),"<exact-source-return-extension>","exec"),ns)
 x,status,d=ns["main"](work,out/"source_replay")
 assert status["status"]=="SOURCE_READY_FOR_SEMANTIC_REVIEW" and status["source_support"]==gold["source_support"]
 for k in ["source_summary","prior_member_hashes"]:assert status[k]==gold[k]
 with zipfile.ZipFile(work/"oxygen.zip") as z:pd.testing.assert_frame_equal(pd.read_csv(z.open("source_members.csv")),pd.read_csv(out/"source_replay/source_members.csv"))
 q=M.agg(x,"");assert (len(q),q.site_region_id.nunique())==(258,118)
 rr,_,ss=M.fit(q,"LOQ2",False);assert ss["status"]=="COMPLETE"
 p=work/"oxygen_model.zip";assert hashlib.sha256(p.read_bytes()).hexdigest()=="ff59963fda5d3dc8e84ffd51fec9b0822a82e58b8044e03272469f5a2f902b8a"
 with zipfile.ZipFile(p) as z:
  old=pd.read_csv(z.open("results.csv"));old=old[(old.panel=="LOQ2")&old.exposure.ne("prediction")]
 new=pd.DataFrame(rr);idx=["response","model","exposure"]
 old=old.set_index(idx).sort_index();new=new.set_index(idx).sort_index()
 assert len(new)==len(old)==80 and new.index.equals(old.index)
 for k in ["beta","lo","hi","p"]:np.testing.assert_allclose(new[k],old[k],atol=1e-7,rtol=0)
 return x,d
def aggregate(d,oxygen):
 d=d.copy()
 assert d.total.gt(0).all()
 d["low_share"]=d.low_count/d.total;d["high_share"]=d.high_count/d.total;d["low_minus_high"]=d.low_share-d.high_share
 key=["site_region_id","site","region","year"];bc=[k for k in BASE if k!="year"]
 q=d.groupby(key,sort=True,as_index=False)[bc+Y].mean()
 c=d.drop_duplicates(key+["sample_date"]).groupby(key,as_index=False)[CHEM+(["bod","do"] if oxygen else [])].mean()
 c[CHEM]=np.log1p(c[CHEM])
 if oxygen:c["log_bod"]=np.log1p(c.bod)
 q=q.merge(c[key+CHEM+(OXY if oxygen else [])],on=key,validate="one_to_one")
 return q
def coeff(q,y,cols):
 X,w=M.design(q,cols);sw=np.sqrt(w);fit=sm.WLS(q[y],X,weights=w).fit(cov_type="cluster",cov_kwds={"groups":q.site_region_id},use_t=False)
 b=np.linalg.lstsq(X*sw[:,None],q[y].to_numpy()*sw,rcond=None)[0];np.testing.assert_allclose(b,fit.params,atol=1e-8,rtol=0)
 rows=[]
 for k in CHEM:
  e=np.zeros(len(b));e[cols.index(k)+1]=1
  z=fit.t_test(e);lo,hi=np.asarray(z.conf_int())[0];rows.append(dict(response=y,contrast="partial",component=SHORT[k],beta=float(e@b),lo=float(lo),hi=float(hi),p=float(np.asarray(z.pvalue).item())))
 for a,b0 in itertools.combinations(CHEM,2):
  e=np.zeros(len(b));e[cols.index(a)+1]=1;e[cols.index(b0)+1]=-1
  z=fit.t_test(e);lo,hi=np.asarray(z.conf_int())[0];rows.append(dict(response=y,contrast="difference",component=SHORT[a]+"-"+SHORT[b0],beta=float(e@b),lo=float(lo),hi=float(hi),p=float(np.asarray(z.pvalue).item())))
 return rows
SUB=list(itertools.chain.from_iterable(itertools.combinations(CHEM,k) for k in range(4)))
def key(s):return "+".join(SHORT[k] for k in CHEM if k in s) or "base"
def score(L):
 # L: regions x 8 models, same heldout sites in all models.
 names=[key(s) for s in SUB];i={k:j for j,k in enumerate(names)};full=key(CHEM)
 def g(s):return i[key(s)]
 A=L[:,i["base"]];F=L[:,i[full]]
 vals={"joint":A-F}
 for k in CHEM:
  vals["first_"+SHORT[k]]=A-L[:,g([k])]
  vals["last_"+SHORT[k]]=L[:,g([x for x in CHEM if x!=k])]-F
  sh=np.zeros(len(L))
  for perm in itertools.permutations(CHEM):
   j=perm.index(k);bef=perm[:j];aft=perm[:j+1];sh+=(L[:,g(bef)]-L[:,g(aft)])/6
  vals["shapley_"+SHORT[k]]=sh
 np.testing.assert_allclose(sum(vals["shapley_"+SHORT[k]] for k in CHEM),vals["joint"],atol=1e-12,rtol=0)
 ix=np.random.default_rng(SEED).integers(0,len(L),(5000,len(L)));rows=[]
 for k,v in vals.items():
  den=A
  if k.startswith("last_"):
   target=k[5:];den=L[:,g([x for x in CHEM if SHORT[x]!=target])]
  gain=100*v.mean()/den.mean();boot=100*v[ix].mean(axis=1)/den[ix].mean(axis=1);lo,hi=np.quantile(boot,[.025,.975])
  rows.append(dict(metric=k,gain=float(gain),lo=float(lo),hi=float(hi),improved_regions=int((v>0).sum()),n_regions=len(L)))
 return rows
def predict(q,y,base):
 rows=[]
 for reg in sorted(q.region.unique()):
  te=q[q.region==reg];tr=q[(q.region!=reg)&~q.site.isin(te.site)]
  if te.site.nunique()<10 or tr.site.nunique()<70:continue
  assert not set(tr.site)&set(te.site)
  r=dict(region=reg,n_test_sites=te.site.nunique(),n_train_sites=tr.site.nunique())
  for s in SUB:
   p=M.P.prev.predict(tr,te,y,base+list(s))
   r[key(s)]=float(te.assign(err=(te[y]-p)**2).groupby("site_region_id").err.mean().mean())
  rows.append(r)
 if len(rows)<4:return [],rows
 L=pd.DataFrame(rows)[[key(s) for s in SUB]].to_numpy()
 return score(L),rows
def main(work,out):
 out.mkdir(parents=True,exist_ok=True)
 x,d=load(work,out);panels=[("full1152",aggregate(d,False),BASE),("matched441_without_oxygen",aggregate(x,False),BASE),("matched441_with_oxygen",aggregate(x,True),BASE+OXY)]
 rows=[];gains=[];loss=[];supports=[]
 for name,q,base in panels:
  cols=base+CHEM
  v=M.vif(q,cols);status="COMPLETE" if max(v.values())<=15 else "STOP_VIF"
  supports.append(dict(panel=name,n=len(q),sites=q.site_region_id.nunique(),regions=q.region.nunique(),vif=v,status=status))
  if status!="COMPLETE":continue
  for y in Y:
   rows.extend(dict(panel=name,**r) for r in coeff(q,y,cols))
   if y in Y0:
    res,ll=predict(q,y,base);gains.extend(dict(panel=name,response=y,**r) for r in res);loss.extend(dict(panel=name,response=y,**r) for r in ll)
 r=pd.DataFrame(rows)
 for panel in r.panel.unique():
  for lab,ys in [("primary",Y0),("secondary",Y1)]:
   for k in ["partial","difference"]:
    ix=r.panel.eq(panel)&r.response.isin(ys)&r.contrast.eq(k);r.loc[ix,"holm_"+lab+"_"+k]=multipletests(r.loc[ix,"p"],method="holm")[1]
  p=r[r.panel.eq(panel)&r.contrast.eq("partial")].pivot(index="response",columns="component",values="beta")
  np.testing.assert_allclose(p.loc["low_minus_high"],p.loc["low_share"]-p.loc["high_share"],atol=1e-9,rtol=0)
 r.to_csv(out/"coefficients.csv",index=False);pd.DataFrame(gains).to_csv(out/"gains.csv",index=False);pd.DataFrame(loss).to_csv(out/"region_model_losses.csv",index=False)
 info=dict(status="COMPLETE",prior80_replayed=True,panels=supports,coefficients=json.loads(r.to_json(orient="records")),gains=gains,not_sewage_specific=True)
 (out/"receipt.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
 print(r[r.response.isin(Y0)&r.contrast.eq("partial")].to_string(index=False));print(pd.DataFrame(gains).to_string(index=False))
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--work",required=True,type=pathlib.Path);p.add_argument("--out",required=True,type=pathlib.Path);a=p.parse_args();main(a.work,a.out)
