#!/usr/bin/env python3
"""Disjoint native feeding-profile and order concentration hierarchy on fixed EPA counts."""
import pathlib, os, runpy, json, zipfile, hashlib, collections
import pandas as pd,numpy as np
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=pathlib.Path(os.environ["RUNNER_TEMP"])
OUT=P/"nrsa_ffg_hierarchy";OUT.mkdir(exist_ok=True)
def read_zip(name,sha):
 p=P/"replication_receipts"/name
 assert hashlib.sha256(p.read_bytes()).hexdigest()==sha,name
 return zipfile.ZipFile(p)
# Replay earlier original source analysis in the same process; do not substitute its summaries for counts.
d=runpy.run_path(str(ROOT/"analysis/20261130_nrsa_concentration/audit.py"))
q,raw,panel=d["q"],d["raw"],d["panel"];ERAS=d["ERAS"];B=d["B"];NP=d["NP"]
with read_zip("concentration.zip","c5203fd1b5e5080ea6ed36975f27753736ca4243c7c36f5b34609c907c059c92") as z:
 old=pd.read_csv(z.open("results.csv"))
 now=pd.read_csv(P/"nrsa_concentration/results.csv")
 assert old[["era","response"]].equals(now[["era","response"]])
 for c in ["mean","beta","lo","hi","p","gain","gain_lo","gain_hi","holm_p"]:
  np.testing.assert_allclose(old[c],now[c],atol=1e-7,rtol=0,equal_nan=True)
with read_zip("traits.zip","a108578a3f5afd709f58d4c8a5a4cf5495dc025387979fd8d0190713dadf2849") as z:
 names=[k for k in z.namelist() if k.endswith(".json")];assert len(names)==1
 gold=json.loads(z.read(names[0]))
tp=P/"gesui_threecycle_traits"
meta=json.loads((tp/"NRSA_THREECYCLE_REAL_EPA_TRAITS_IDENTITY_AND_COVERAGE_SOURCE_ONLY.json").read_text())
assert meta["original_EPA_trait_source_receipts"]==gold["original_EPA_trait_source_receipts"]
assert meta["original_3era_trait_EPT_count_weighted_identity_coverage"]==gold["original_3era_trait_EPT_count_weighted_identity_coverage"]
assert meta["predeclared_trait_EPT_70pct_individual_coverage_gate"]==gold["predeclared_trait_EPT_70pct_individual_coverage_gate"]
m=pd.read_csv(tp/"AUDIT_ONLY_EPA_ORIGINAL_3CYCLE_TAXA_FFG_HABIT_PTV.csv",dtype=str,keep_default_na=False).rename(columns={"source_cycle":"cycle"})
assert not m.duplicated(["cycle","key"]).any()
# Exact prior key and order match; keep mixed roles as a single documented profile,
# not independent feeding categories or guessed principal feeding role.
codes={"CF","CG","PA","PI","PR","SC","SH"}
def profile(s):
 a={x.strip() for x in s.strip().upper().split(",") if x.strip()}
 return "+".join(sorted(a)) if a and a<=codes else "__UNKNOWN__"
targets=q[["source_cycle","source_UID"]].rename(columns={"source_cycle":"cycle","source_UID":"UID"})
a=raw.merge(targets,on=["cycle","UID"],validate="many_to_one").merge(m[["cycle","key","order","FFG_norm"]],on=["cycle","key","order"],how="left",validate="many_to_one")
assert len(a)==len(raw.merge(targets,on=["cycle","UID"],validate="many_to_one"))
a["profile"]=a.FFG_norm.fillna("").map(profile)
a["ord_group"]=a.order.where(a.order.ne(""),"__UNKNOWN__")
assert a.key.ne("").all()
def hierarchy(n,lab,m=200):
 N=int(n.sum());assert N>=m
 nn=pd.Series(n).groupby(lab).sum().to_numpy(int)
 assert nn.sum()==N
 D=1/m+(1-1/m)*np.sum(n*(n-1))/(N*(N-1))
 G=1/m+(1-1/m)*np.sum(nn*(nn-1))/(N*(N-1))
 D0=np.sum((n/N)**2);G0=np.sum((nn/N)**2)
 assert D>0 and G+1e-13>=D and D0>0 and G0+1e-13>=D0
 # independently derive G-D using pair products across distinct taxa in the same group
 p=0
 for k in set(lab):
  x=n[lab==k];p+=int(x.sum()**2-np.sum(x*x))
 np.testing.assert_allclose(G-D,(1-1/m)*p/(N*(N-1)),atol=1e-12,rtol=0)
 return D,G,D/G,D0,G0,D0/G0,len(nn)
rows=[]
for (era,uid),g in a.groupby(["cycle","UID"],sort=True):
 n=g["count"].to_numpy(int);prof=g.profile.to_numpy(str);ordr=g.ord_group.to_numpy(str)
 cov=float(n[prof!="__UNKNOWN__"].sum()/n.sum());single=float(n[(prof!="__UNKNOWN__")&np.array(["+" not in x for x in prof])].sum()/n.sum())
 x=dict(source_cycle=era,source_UID=uid,coverage=cov,single_coverage=single)
 for label,lab in [("order",ordr),("ffg",prof),("ffg_unknown_separate",np.where(prof=="__UNKNOWN__",np.char.add("__UNK__",g.key.to_numpy(str)),prof))]:
  D,G,W,D0,G0,W0,K=hierarchy(n,lab)
  x.update({label+"_"+k:v for k,v in zip(["D","G","W","D_raw","G_raw","W_raw","n_groups"],[D,G,W,D0,G0,W0,K])})
 rows.append(x)
v=pd.DataFrame(rows)
assert len(v)==len(q)==2209
q=q.merge(v,on=["source_cycle","source_UID"],validate="one_to_one")
for g in ["order","ffg","ffg_unknown_separate"]:
 np.testing.assert_allclose(q[g+"_D"],q.D200,atol=1e-12,rtol=0)
 for k in ["D","G","W","D_raw","G_raw","W_raw"]:q[g+"_log"+k]=np.log(q[g+"_"+k])
 for k in ["","_raw"]:
  np.testing.assert_allclose(q[g+"_logD"+k],q[g+"_logG"+k]+q[g+"_logW"+k],atol=1e-12,rtol=0)
support=[];summ=[];loss=[];srows=[]
def desc(d):
 return dict(n=len(d),huc8=d.huc8.nunique(),states=d.state.nunique())
def gate(d):return len(d)>=250 and d.huc8.nunique()>=150 and d.state.nunique()>=20
quality=q.coverage>=.8-1e-12
for era in ERAS:
 u=q[q.source_cycle.eq(era)]
 x=u[u.coverage>=.8-1e-12];gg=gate(x)
 support.append(dict(era=era,**desc(u),ffg_quality_n=len(x),ffg_quality_huc8=x.huc8.nunique(),ffg_quality_states=x.state.nunique(),ffg_gate=gg,
    mean_coverage=float(u.coverage.mean()),median_coverage=float(u.coverage.median()),mean_single_code_coverage=float(u.single_coverage.mean())))
 # support summaries only, not results-selected groups
 h=a[a.cycle.eq(era)].groupby("profile")["count"].sum()
 for key,count in h.items():srows.append(dict(era=era,profile=key,count=int(count),share=float(count/h.sum())))
for cohort,mask,part in [
 ("full",np.ones(len(q),bool),"order"),
 ("ffg_quality",quality,"ffg"),
 ("ffg_quality_order",quality,"order"),
 ("ffg_quality_unknown_separate",quality,"ffg_unknown_separate")]:
 for era in ERAS:
  te=q[mask&q.source_cycle.eq(era)].copy()
  fullgroups=set(panel.loc[panel.source_cycle.eq(era),"huc8"])
  tr=q[mask&~q.source_cycle.eq(era)&~q.huc8.isin(fullgroups)].copy()
  if not gate(te):
   summ.append(dict(cohort=cohort,era=era,status="STOP_SUPPORT",**desc(te)));continue
  assert not set(tr.huc8)&fullgroups
  predgate=len(tr)>=300 and tr.huc8.nunique()>=200 and tr.state.nunique()>=15
  betas={}
  # Six outcomes: raw and count-standardized log hierarchy. Primary quality FFG count-standardized components.
  for k in ["D","G","W","D_raw","G_raw","W_raw"]:
   y=part+"_log"+k;s=d["slope"](te,y);betas[k]=s["beta"]
   r=dict(cohort=cohort,era=era,response=k,status="FIT",**desc(te),train_n=len(tr),train_huc8=tr.huc8.nunique(),mean=float(te[y].mean()),**s)
   if predgate and k in ["D","G","W"]:
    b=d["fit"](tr,te,y,B);f=d["fit"](tr,te,y,B+NP);gain,ci,L=d["score"](te,y,b,f)
    r.update(gain=gain,gain_lo=ci[0],gain_hi=ci[1])
    for h,j in L.iterrows():loss.append(dict(cohort=cohort,era=era,response=k,huc8=h,base=float(j.base),full=float(j.full)))
   summ.append(r)
  for suffix in ["","_raw"]:np.testing.assert_allclose(betas["D"+suffix],betas["G"+suffix]+betas["W"+suffix],atol=1e-9,rtol=0)
r=pd.DataFrame(summ)
# Holm families, do not rescue a failed era support gate.
for coh in ["full","ffg_quality","ffg_quality_order","ffg_quality_unknown_separate"]:
 mask=r.cohort.eq(coh)&r.status.eq("FIT")&r.response.isin(["G","W"])
 if mask.sum():r.loc[mask,"holm_p"]=multipletests(r.loc[mask,"p"],method="holm")[1]
r.to_csv(OUT/"results.csv",index=False);pd.DataFrame(support).to_csv(OUT/"support.csv",index=False);pd.DataFrame(srows).to_csv(OUT/"profile_support.csv",index=False);pd.DataFrame(loss).to_csv(OUT/"huc8_losses.csv",index=False)
status=dict(status="COMPLETE",prior18_replayed=True,trait_original_receipts_replayed=True,n=2209,ffg_all_eras_gate=all(x["ffg_gate"] for x in support),support=support,
            primary_definition="disjoint exact documented FFG profiles; UNKNOWN separate category, not actual diet",source_count_hashes=d["new"]["source_original_publisher_count_SHA256"],
            source_trait_receipts=meta["original_EPA_trait_source_receipts"],results=json.loads(r.to_json(orient="records")))
(OUT/"receipt.json").write_text(json.dumps(status,indent=2,allow_nan=False)+"\n");print(pd.DataFrame(support).to_string(index=False));print(r.to_string(index=False))
