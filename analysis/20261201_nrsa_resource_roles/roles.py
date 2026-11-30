#!/usr/bin/env python3
"""Fixed NRSA feeding-role contrasts and measured areal pigment check."""
import os,pathlib,runpy,json,zipfile,hashlib
import numpy as np,pandas as pd
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
P=pathlib.Path(os.environ["RUNNER_TEMP"]);ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=P/"nrsa_resource_roles";OUT.mkdir(exist_ok=True)
h=runpy.run_path(str(ROOT/"analysis/20261130_nrsa_ffg_hierarchy/hierarchy.py"))
d=h["d"];q=h["q"].copy();a=h["a"].copy();panel=h["panel"];ERAS=h["ERAS"];B=h["B"];NP=h["NP"]
with h["read_zip"]("hierarchy.zip","b4c2b292d6a9795ee8cee3944ff87632e46d5783cd9fe48188f9b61e638af5b8") as z:
 old=pd.read_csv(z.open("results.csv"));new=pd.read_csv(P/"nrsa_ffg_hierarchy/results.csv")
 assert old[["cohort","era","response","status"]].equals(new[["cohort","era","response","status"]])
 for k in ["mean","beta","lo","hi","p","gain","gain_lo","gain_hi","holm_p"]:np.testing.assert_allclose(old[k],new[k],atol=1e-7,rtol=0,equal_nan=True)
 oldsup=pd.read_csv(z.open("support.csv"));newsup=pd.read_csv(P/"nrsa_ffg_hierarchy/support.csv")
 pd.testing.assert_frame_equal(oldsup,newsup,check_exact=False,atol=1e-10,rtol=0)
CODES=["CG","CF","SC","SH","PR","PA","PI"];COL={"CG","CF"}
CAT=["collector_only","scraper_only","other_single","other_multi","unknown"]
def components(n,prof):
 N=int(n.sum());assert N>=200
 f={k:0. for k in CODES+["unknown"]};s={k:0. for k in CODES+["unknown"]};g={k:0. for k in CAT}
 for k,nn in zip(prof,n):
  roles=set(k.split("+")) if k!="__UNKNOWN__" else set()
  if not roles:f["unknown"]+=nn/N;s["unknown"]+=nn/N
  else:
   assert roles<=set(CODES)
   for x in roles:f[x]+=nn/(N*len(roles))
   if len(roles)==1:s[next(iter(roles))]+=nn/N
 for k,nn in pd.Series(n).groupby(prof).sum().items():
  roles=set(k.split("+")) if k!="__UNKNOWN__" else set()
  cat="unknown" if not roles else "collector_only" if roles<=COL else "scraper_only" if roles=={"SC"} else "other_single" if len(roles)==1 else "other_multi"
  g[cat]+=nn/(200*N)+(1-1/200)*nn*(nn-1)/(N*(N-1))
 np.testing.assert_allclose(sum(f.values()),1.,atol=1e-12,rtol=0)
 # independent grouped integer counts reproduce fractional shares
 for k in CODES:
  w=np.array([(k in x.split("+"))/len(x.split("+")) if x!="__UNKNOWN__" else 0. for x in prof])
  np.testing.assert_allclose(f[k],n@w/N,atol=1e-12,rtol=0)
 out={"share_"+k:v for k,v in f.items()}
 out.update({"single_"+k:v for k,v in s.items()});out.update({"G_"+k:v for k,v in g.items()})
 for prefix in ["share_","single_"]:
  out[prefix+"collector"]=out[prefix+"CG"]+out[prefix+"CF"]
  out[prefix+"contrast"]=out[prefix+"collector"]-out[prefix+"SC"]
 out["G_total"]=sum(g.values())
 return out
unit=components(np.array([80,40,30,30,20]),np.array(["CG","CF","CG+SC","SC","__UNKNOWN__"]))
np.testing.assert_allclose([unit["share_collector"],unit["share_SC"],unit["share_unknown"]],[.675,.225,.1],atol=1e-12)
rows=[]
for (era,uid),z in a.groupby(["cycle","UID"],sort=True):
 rows.append(dict(source_cycle=era,source_UID=uid,**components(z["count"].to_numpy(int),z.profile.to_numpy(str))))
v=pd.DataFrame(rows);assert len(v)==2209
q=q.merge(v,on=["source_cycle","source_UID"],validate="one_to_one")
np.testing.assert_allclose(q.G_total,q.ffg_G,atol=1e-12,rtol=0)
q=q[q.coverage>=.8-1e-12].copy();assert len(q)==2195
assert [int(q.source_cycle.eq(k).sum()) for k in ERAS]==[475,950,770]
Y=["share_"+x for x in CODES+["unknown","collector","contrast"]]+["single_"+x for x in ["CG","CF","SC","collector","contrast"]]+["G_"+x for x in CAT+["total"]]
rows=[];loss=[]
for era in ERAS:
 te=q[q.source_cycle.eq(era)].copy();fullgroups=set(panel.loc[panel.source_cycle.eq(era),"huc8"]);tr=q[(~q.source_cycle.eq(era))&(~q.huc8.isin(fullgroups))]
 assert len(te)>=250 and te.huc8.nunique()>=150 and te.state.nunique()>=20
 predgate=len(tr)>=300 and tr.huc8.nunique()>=200 and tr.state.nunique()>=15
 beta={}
 for y in Y:
  s=d["slope"](te,y);beta[y]=s["beta"]
  r=dict(era=era,response=y,n=len(te),huc8=te.huc8.nunique(),train_n=len(tr),train_huc8=tr.huc8.nunique(),mean=float(te[y].mean()),**s)
  if predgate and y in ["share_collector","share_SC","share_contrast"]:
   b=d["fit"](tr,te,y,B);f=d["fit"](tr,te,y,B+NP);gain,ci,L=d["score"](te,y,b,f)
   r.update(gain=gain,gain_lo=ci[0],gain_hi=ci[1])
   for k,x in L.iterrows():loss.append(dict(era=era,response=y,huc8=k,base=float(x.base),full=float(x.full)))
  rows.append(r)
 np.testing.assert_allclose(sum(beta["share_"+k] for k in CODES+["unknown"]),0.,atol=1e-9)
 np.testing.assert_allclose(beta["share_contrast"],beta["share_CG"]+beta["share_CF"]-beta["share_SC"],atol=1e-9)
 np.testing.assert_allclose(beta["G_total"],sum(beta["G_"+k] for k in CAT),atol=1e-9)
r=pd.DataFrame(rows)
# The SC outcome belongs to two pre-specified multiplicity families.
# Store each correction separately, never overwrite the primary p value.
for col,names in [("holm_primary",["share_collector","share_SC","share_contrast"]),("holm_seven_roles",["share_"+k for k in CODES]),("holm_G_components",["G_"+k for k in CAT])]:
 ix=r.response.isin(names);r.loc[ix,col]=multipletests(r.loc[ix,"p"],method="holm")[1]
r.to_csv(OUT/"role_results.csv",index=False);pd.DataFrame(loss).to_csv(OUT/"role_losses.csv",index=False)
# Independent measured areal chlorophyll, not observed diet, production, or source-specific material.
sources=[("2013_14","gesui1314_independent_numeric/AUDIT_ONLY_NRSA1314_BERW_EPT_CHLA_SOURCE_PANEL.csv","logchla"),("2018_19","gesui1819_triad_numeric/AUDIT_ONLY_2018_19_EPT_Chla_PHAB_SOURCE_PANEL.csv","log_chla")]
p=[]
for era,path,col in sources:
 s=pd.read_csv(P/path,dtype={"UID":str});assert not s.UID.duplicated().any()
 z=q[q.source_cycle.eq(era)].merge(s[["UID",col]].rename(columns={"UID":"source_UID",col:"pigment"}),on="source_UID",validate="one_to_one")
 assert len(z)==int(q.source_cycle.eq(era).sum()) and np.isfinite(z.pigment).all()
 p.append(z)
p=pd.concat(p,ignore_index=True)
def adjusted(z,y,exposure,controls):
 # Exposure standardized in each era's same fixed sample; native HUC8 clustered inference.
 numeric=z[controls].to_numpy(float);sd=numeric.std(0);assert (sd>0).all()
 numeric=(numeric-numeric.mean(0))/sd
 C=np.column_stack((np.ones(len(z)),numeric,pd.get_dummies(z[["state","eco9"]],dtype=float)))
 x=z[exposure].to_numpy(float);x=(x-x.mean())/x.std()
 w=d["weights"](z);sw=np.sqrt(w);A=C*sw[:,None];xx=x*sw;yy=z[y].to_numpy()*sw
 rr=xx-A@np.linalg.lstsq(A,xx,rcond=None)[0];den=rr@rr;assert den>1e-9
 beta=float(rr@yy/den);D=np.column_stack((A,xx));b=np.linalg.lstsq(D,yy,rcond=None)[0]
 np.testing.assert_allclose(beta,b[-1],atol=1e-9)
 e=yy-D@b;g,inv=np.unique(z.huc8,return_inverse=True);rank=np.linalg.matrix_rank(D)
 u=np.bincount(inv,weights=rr*e/den,minlength=len(g))
 se=np.sqrt(u@u*len(g)/(len(g)-1)*(len(z)-1)/(len(z)-rank));crit=t.ppf(.975,len(g)-1)
 return dict(beta=beta,lo=float(beta-crit*se),hi=float(beta+crit*se),p=float(2*t.sf(abs(beta/se),len(g)-1)))
results=[];support=[];ploss=[]
for era in ["2013_14","2018_19"]:
 te=p[p.source_cycle.eq(era)].copy();fullgroups=set(panel.loc[panel.source_cycle.eq(era),"huc8"]);tr=p[(~p.source_cycle.eq(era))&(~p.huc8.isin(fullgroups))].copy()
 assert len(te)>=250 and te.huc8.nunique()>=150 and te.state.nunique()>=20
 z=te[NP].to_numpy(float);z=(z-z.mean(0))/z.std(0);te["nutrient_index"]=z.mean(1)
 support.append(dict(era=era,n=len(te),huc8=te.huc8.nunique(),train_n=len(tr),train_huc8=tr.huc8.nunique(),train_states=tr.state.nunique()))
 predgate=len(tr)>=300 and tr.huc8.nunique()>=200 and tr.state.nunique()>=15
 # Pigment vs composite nutrient and role vs pigment with measured N/P+habitat.
 results.append(dict(era=era,response="pigment",contrast="NP_after_background",**adjusted(te,"pigment","nutrient_index",B)))
 for y in ["share_collector","share_SC","share_contrast"]:
  rr=dict(era=era,response=y,contrast="pigment_after_NP",**adjusted(te,y,"pigment",B+NP))
  if predgate:
   b=d["fit"](tr,te,y,B+NP);f=d["fit"](tr,te,y,B+NP+["pigment"]);gain,ci,L=d["score"](te,y,b,f)
   rr.update(gain=gain,gain_lo=ci[0],gain_hi=ci[1])
   for k,x in L.iterrows():ploss.append(dict(era=era,response=y,huc8=k,base=float(x.base),full=float(x.full)))
  else:rr["prediction_status"]="STOP_TRAIN_SUPPORT"
  results.append(rr)
  # Same support conditional association, not mediation.
  results.append(dict(era=era,response=y,contrast="NP_after_pigment",**adjusted(te,y,"nutrient_index",B+["pigment"])))
o=pd.DataFrame(results)
for k in o.contrast.unique():
 ix=o.contrast.eq(k);o.loc[ix,"holm_p"]=multipletests(o.loc[ix,"p"],method="holm")[1]
o.to_csv(OUT/"pigment_results.csv",index=False);pd.DataFrame(support).to_csv(OUT/"pigment_support.csv",index=False)
pd.DataFrame(ploss,columns=["era","response","huc8","base","full"]).to_csv(OUT/"pigment_losses.csv",index=False)
status=dict(status="COMPLETE",prior72_and18_replayed=True,n=2195,role_rows=len(r),pigment_rows=len(o),pigment_support=support,source_traits=h["meta"]["original_EPA_trait_source_receipts"],role_results=json.loads(r.to_json(orient="records")),pigment_results=json.loads(o.to_json(orient="records")))
(OUT/"receipt.json").write_text(json.dumps(status,indent=2,allow_nan=False)+"\n")
print(r.to_string(index=False));print(o.to_string(index=False));print(json.dumps(status,allow_nan=False))
