#!/usr/bin/env python3
"""Three original EPA NRSA eras: effort-standardized richness and concentration."""
import os, pathlib, json, zipfile, hashlib
import numpy as np,pandas as pd
from scipy.stats import hypergeom,norm,t
from statsmodels.stats.multitest import multipletests
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.linear_model import Ridge

P=pathlib.Path(os.environ["RUNNER_TEMP"])
R=P/"gesui_threecycle_rarefied_taxa"
OUT=P/"nrsa_concentration";OUT.mkdir(exist_ok=True)
ERAS=["2008_09","2013_14","2018_19"]
B=["lat","lon","stream_order","season_sin","season_cos","log_cond","XEMBED","XCDENMID","XPCAN","XFC_OHV","W1_HALL","log_width"]
NP=["log_tn","log_tp"];CAT=["state","eco9"]
SEED=20261130
def receipt(name,sha):
 p=P/"replication_receipts"/name
 assert hashlib.sha256(p.read_bytes()).hexdigest()==sha,name
 with zipfile.ZipFile(p) as z:
  a=[x for x in z.namelist() if x.endswith(".json")];assert len(a)==1
  return json.loads(z.read(a[0]))
old=receipt("source.zip","de1d1a664614c20e5de504e17b08ad56b7be558eabfd723c9d172690c7bce739")
gold=receipt("model.zip","9f111def3a774488f511e0aa3bac7842a5ac1148a11263fb3ad284173a01fb6c")
new=json.loads((R/"NRSA_THREECYCLE_EPT_TAXA_SOURCE_CENSUS_PRE_EFFECT.json").read_text())
assert old["source_original_publisher_count_SHA256"]==new["source_original_publisher_count_SHA256"]
assert old["quality_gates_by_cycle"]==new["quality_gates_by_cycle"]
assert new["precommitted_m200_gate_all_3cycle_pass"]
panel=pd.read_csv(P/"gesui_threecycle_ept_transfer"/"AUDIT_ONLY_NRSA_THREE_REAL_CYCLE_EPT_NP_PHAB.csv",dtype={"source_UID":str,"huc8":str,"state":str,"eco9":str})
assert len(panel)==2648 and not panel.duplicated(["source_cycle","source_UID"]).any()
ref=pd.read_csv(R/"AUDIT_ONLY_EPA_THREECYCLE_RARE200_SAME_UID.csv",dtype={"source_UID":str,"huc8":str})
assert len(ref)==2209 and not ref.duplicated(["source_cycle","source_UID"]).any()
# Old exact same source summary/means and previously published EPT external predictions.
now=json.loads((R/"NRSA_THREECYCLE_RARE200_EPT_SHARE_RICHNESS_EXTERNAL_TRANSPORT.json").read_text())
assert now["m200_total_native_UID"]==gold["m200_total_native_UID"]==2209
for era in ERAS:
 assert now["external_whole_cycle_zero_original_HUC8"][era]["QA"]==gold["external_whole_cycle_zero_original_HUC8"][era]["QA"]
 for k,v in gold["external_whole_cycle_zero_original_HUC8"][era]["responses"].items():
  for q in ("gain_PHab_added_AFTER_NP_pct","gain_NP_added_AFTER_PHab_pct"):
   np.testing.assert_allclose(now["external_whole_cycle_zero_original_HUC8"][era]["responses"][k][q],v[q],atol=1e-7,rtol=0)

raw=pd.read_csv(R/"AUDIT_ONLY_ORIGINAL_EPA_3CYCLE_TAXON_COUNTS.csv",dtype={"cycle":str,"UID":str,"key":str,"order":str},keep_default_na=False)
assert not raw.duplicated(["cycle","UID","key"]).any()
raw["count"]=pd.to_numeric(raw["count"],errors="raise")
assert ((raw["count"]>0)&(raw["count"]==raw["count"].round())).all()
known=raw.known.astype(str).str.strip().str.lower().isin(["true","1","yes"]);raw["known"]=known
targets=set(zip(ref.source_cycle,ref.source_UID))
def metric(n,valid,m):
 N=int(n.sum());assert N>=m
 # Exact expected richness with denominator retaining unassigned organisms.
 r=hypergeom.sf(0,N,n,m)
 a=np.ones(len(n))
 for i in range(m):a*=np.maximum(0,1-n/(N-i))
 np.testing.assert_allclose(r,1-a,atol=1e-11,rtol=0)
 # Exact expected Simpson D from m drawn without replacement, treating
 # unidentified native key as one category (upper) or distinct singletons (lower).
 den=N*(N-1);pairs=n*(n-1)
 D_upper=1/m+(1-1/m)*pairs.sum()/den
 D_lower=1/m+(1-1/m)*pairs[valid].sum()/den
 # Pairwise same-label probability independent of subsample count.
 same=float(pairs.sum()/den)
 np.testing.assert_allclose(D_upper,1/m+(1-1/m)*same,atol=1e-14)
 return float(r[valid].sum()),float(D_upper),float(D_lower),same
vals=[]
for (era,uid),g in raw.groupby(["cycle","UID"],sort=True):
 if (era,uid) not in targets:continue
 n=g["count"].to_numpy(int);valid=g.key.ne("").to_numpy();N=n.sum()
 assert N>=200 and n[g.known.to_numpy()].sum()/N>=.95-1e-10
 s,d,dl,p=metric(n,valid,200);s50,d50,dl50,_=metric(n,valid,50)
 ept=g.order.isin(["EPHEMEROPTERA","PLECOPTERA","TRICHOPTERA"]).to_numpy()&valid
 non=g.known.to_numpy()&~ept&valid
 r=hypergeom.sf(0,N,n,200)
 vals.append(dict(source_cycle=era,source_UID=uid,S200=s,D200=d,D200_lower=dl,S50=s50,D50=d50,D50_lower=dl50,pair_same=p,
                  D_raw=float(np.sum((n/N)**2)),S_raw=int(valid.sum()),top_share=float(n[valid].max()/N),
                  EPT_r200=float(r[ept].sum()),nonEPT_r200=float(r[non].sum()),unknown_key_count=int(n[~valid].sum())))
v=pd.DataFrame(vals);assert len(v)==2209 and not v.duplicated(["source_cycle","source_UID"]).any()
q=panel.merge(v,on=["source_cycle","source_UID"],validate="one_to_one")
q=q.merge(ref[["source_cycle","source_UID","rarefied_200_total_taxonID","rarefied_200_EPT_taxonID","rarefied_200_nonEPT_taxonID"]],on=["source_cycle","source_UID"],validate="one_to_one")
assert len(q)==2209
for a,b in [("S200","rarefied_200_total_taxonID"),("EPT_r200","rarefied_200_EPT_taxonID"),("nonEPT_r200","rarefied_200_nonEPT_taxonID")]:
 np.testing.assert_allclose(q[a],q[b],atol=1e-8,rtol=0)
q["logS200"]=np.log1p(q.S200);q["logS50"]=np.log1p(q.S50)
# Raw label counts and concentration only; do not treat TOTAL300 as density.
for k,n in zip(ERAS,[476,957,776]):
 assert (q.source_cycle==k).sum()==n
Y=["logS200","D200","logS50","D50","D200_lower","top_share"]
def weights(d):
 w=1/d.groupby("huc8").huc8.transform("size").to_numpy(float);return w*len(w)/w.sum()
def slope(d,y):
 z=d[B+NP].to_numpy(float);sd=z.std(0);assert (sd>0).all()
 z=(z-z.mean(0))/sd;x=z[:,-2:].mean(1);x=x/x.std()
 C=np.column_stack((np.ones(len(d)),z[:,:len(B)],pd.get_dummies(d[CAT],dtype=float).to_numpy()))
 w=weights(d);sw=np.sqrt(w);A=C*sw[:,None]
 # FWL, handles overlapping state/ecoregion levels without a singular inverse.
 xx=x*sw;yy=d[y].to_numpy()*sw
 r=xx-A@np.linalg.lstsq(A,xx,rcond=None)[0]
 denom=r@r;assert denom>1e-9
 beta=float(r@yy/denom)
 coef=np.linalg.lstsq(np.column_stack((A,xx)),yy,rcond=None)[0]
 np.testing.assert_allclose(beta,coef[-1],atol=1e-9,rtol=0)
 e=yy-np.column_stack((A,xx))@coef
 g,inv=np.unique(d.huc8,return_inverse=True);rank=np.linalg.matrix_rank(np.column_stack((A,xx)))
 u=np.bincount(inv,weights=r*e/denom,minlength=len(g))
 se=np.sqrt((u@u)*len(g)/(len(g)-1)*(len(d)-1)/(len(d)-rank))
 crit=t.ppf(.975,len(g)-1);p=float(2*t.sf(abs(beta/se),len(g)-1))
 return dict(beta=beta,lo=float(beta-crit*se),hi=float(beta+crit*se),p=p,rank=int(rank))
def fit(tr,te,y,cols):
 pp=ColumnTransformer([("num",StandardScaler(),cols),("cat",OneHotEncoder(handle_unknown="ignore",sparse_output=False),CAT)],sparse_threshold=0)
 A=pp.fit_transform(tr);Z=pp.transform(te);w=weights(tr)
 yy=tr[y].to_numpy(float);pred=Ridge(alpha=10,solver="svd").fit(A,yy,sample_weight=w).predict(Z)
 D=np.column_stack((np.ones(len(A)),A));T=np.column_stack((np.ones(len(Z)),Z));sw=np.sqrt(w)
 pen=np.diag([0.]+[np.sqrt(10)]*A.shape[1])
 c=np.linalg.lstsq(np.vstack((D*sw[:,None],pen)),np.r_[yy*sw,np.zeros(len(pen))],rcond=None)[0]
 np.testing.assert_allclose(pred,T@c,atol=1e-8,rtol=0)
 return pred
def score(te,y,base,full):
 a=te.assign(base=(te[y]-base)**2,full=(te[y]-full)**2).groupby("huc8")[["base","full"]].mean()
 L=a.to_numpy();mu=L.mean(0);assert mu[0]>0
 b=L[np.random.default_rng(SEED).integers(0,len(L),(5000,len(L)))].mean(1)
 return float(100*(1-mu[1]/mu[0])),np.quantile(100*(1-b[:,1]/b[:,0]),[.025,.975]).tolist(),a
rows=[];loss=[];support={}
for era in ERAS:
 te=q[q.source_cycle.eq(era)].copy()
 fullgroups=set(panel.loc[panel.source_cycle.eq(era),"huc8"])
 tr=q[(~q.source_cycle.eq(era))&(~q.huc8.isin(fullgroups))].copy()
 assert not set(tr.huc8)&fullgroups
 support[era]=dict(n=len(te),huc8=te.huc8.nunique(),states=te.state.nunique(),train_n=len(tr),train_huc8=tr.huc8.nunique(),train_states=tr.state.nunique(),unknown_key_count=int(te.unknown_key_count.sum()))
 assert len(te)>=250 and te.huc8.nunique()>=150 and te.state.nunique()>=20
 assert len(tr)>=300 and tr.huc8.nunique()>=200 and tr.state.nunique()>=15
 for y in Y:
  s=slope(te,y);b=fit(tr,te,y,B);a=fit(tr,te,y,B+NP);gain,ci,L=score(te,y,b,a)
  rows.append(dict(era=era,response=y,mean=float(te[y].mean()),**s,gain=gain,gain_lo=ci[0],gain_hi=ci[1]))
  for k,r in L.iterrows():loss.append(dict(era=era,response=y,huc8=k,base=float(r.base),full=float(r.full)))
r=pd.DataFrame(rows);primary=r.response.isin(["logS200","D200"])
r.loc[primary,"holm_p"]=multipletests(r.loc[primary,"p"],method="holm")[1]
r.to_csv(OUT/"results.csv",index=False);pd.DataFrame(loss).to_csv(OUT/"huc8_losses.csv",index=False)
s={"status":"COMPLETE","support":support,"source_count_hashes":new["source_original_publisher_count_SHA256"],"original_EPT_transfer_replayed":True,
   "same_2209_UID_richness_replayed":True,"unknown_label_Simpson_bound":True,"no_field_abundance_inference":True,
   "primary_all_three_directions_Holm":bool(((r.loc[r.response.eq("logS200"),"beta"]<0).all() and (r.loc[r.response.eq("D200"),"beta"]>0).all()) and (r.loc[primary,"holm_p"]<.05).all()),
   "results":json.loads(r.to_json(orient="records"))}
(OUT/"receipt.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n")
print(r.to_string(index=False));print(json.dumps(s,allow_nan=False))
