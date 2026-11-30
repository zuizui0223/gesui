#!/usr/bin/env python3
"""Exact native visit DOC/TSS source check and role associations; no source attribution."""
import os,pathlib,runpy,json,zipfile,hashlib,urllib.request,time
import numpy as np,pandas as pd
from statsmodels.stats.multitest import multipletests
from scipy.stats import t
P=pathlib.Path(os.environ["RUNNER_TEMP"]);ROOT=pathlib.Path(__file__).resolve().parents[2]
OUT=P/"nrsa_doc_tss";OUT.mkdir(exist_ok=True)
h=runpy.run_path(str(ROOT/"analysis/20261201_nrsa_resource_roles/roles.py"))
d=h["d"];q=h["q"].copy();p=h["p"].copy();panel=h["panel"];ERAS=h["ERAS"];B=h["B"];NP=h["NP"]
# Same previously corrected roles and pigment outputs, no silent change of cohort.
with h["h"]["read_zip"]("roles_corrected.zip","8e0b77e6dbf1dea87223bc38c4851d068d687ddfe9b54ee9c062eba36264d398") as z:
 for file in ("role_results.csv","pigment_results.csv","pigment_support.csv"):
  old=pd.read_csv(z.open(file));new=pd.read_csv(P/"nrsa_resource_roles"/file)
  pd.testing.assert_frame_equal(old,new,check_exact=False,atol=1e-7,rtol=0)
assert len(q)==2195 and [int(q.source_cycle.eq(k).sum()) for k in ERAS]==[475,950,770]
a08=json.loads((P/"src0809/NRSA0809_EPA_ORIGINAL_SOURCE_ONLY_COUNT_AND_GRANULARITY.json").read_text())["original_data_sources"]["water"]
a13=json.loads((P/"src1314/NRSA1314_SIX_ORIGINAL_MEASUREMENT_SEMANTICS_SOURCE_ONLY.json").read_text())["original_six_source_receipts_sha256"]["water"]
SRC={
 "2008_09":(a08["url"],a08["source_SHA256"]),
 "2013_14":("https://www.epa.gov/sites/default/files/2019-04/nrsa1314_widechem_04232019.csv",a13),
 "2018_19":("https://www.epa.gov/sites/default/files/2021-04/nrsa_1819_water_chemistry_chla_-_data.csv","cb9a3349ae3708834eab533e71423d74c1778bf76aba0737f0ae1bcc8f50baa1")}
def fetch(era):
 url,sha=SRC[era]
 for i in range(3):
  try:
   with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"gesui-original-EPA-DOC-TSS-audit/20261201"}),timeout=120) as r:
    buf=r.read(30*1024*1024+1)
   assert len(buf)<=30*1024*1024 and hashlib.sha256(buf).hexdigest()==sha
   break
  except Exception:
   if i==2:raise
   time.sleep(2**i)
 import io
 df=pd.read_csv(io.BytesIO(buf),dtype=str,keep_default_na=False,encoding="latin1",low_memory=False);df.columns=df.columns.str.strip().str.upper()
 return df
def unit(x):return x.astype(str).str.strip().str.upper().str.replace(r"\s+","",regex=True)
def numeric(x):return pd.to_numeric(x,errors="coerce")
def counts(x):return {str(k):int(v) for k,v in x.value_counts(dropna=False).items()}
def desc(x):return dict(n=len(x),huc8=x.huc8.nunique(),states=x.state.nunique())
def gate(x):return len(x)>=250 and x.huc8.nunique()>=150 and x.state.nunique()>=20
def nscale(v,u,kind):
 u=unit(u);v=numeric(v)
 # N/P are existing measured source fields; check exact prior log values rather than infer units.
 m=u.isin(["MG/L","MGN/L","MGP/L"]);micro=u.isin(["UG/L","UGN/L","UGP/L"])
 assert ((m|micro)&v.gt(0)).all(),counts(u)
 return np.log10(v.where(m,v/1000))
source=[];pieces=[]
for era in ERAS:
 x=q[q.source_cycle.eq(era)].copy();w=fetch(era);rawrows=len(w)
 if era=="2008_09":
  w=w[w.SAMPLE_TYPE.str.strip().str.upper().eq("CHEMW")&w.SAMPLE_CAT.str.strip().str.upper().eq("P")]
  flds={k:(k,k+"_ALERT",None) for k in ["DOC","TSS"]}
 else:
  suffix="_RESULT_UNITS" if era=="2013_14" else "_UNITS"
  flds={k:(k+"_RESULT",k+"_NARS_FLAG",k+suffix) for k in ["DOC","TSS"]}
 w=w[w.UID.isin(set(x.source_UID))]
 assert not w.UID.duplicated().any()
 z=x.merge(w,on="source_UID" if "source_UID" in w else None,left_on=None if "source_UID" in w else "source_UID",right_on=None if "source_UID" in w else "UID",validate="one_to_one")
 assert len(z)==len(x)
 if "SITE_ID" in z:assert z.SITE_ID.str.strip().eq(z.site_id.str.strip()).all()
 if era=="2008_09":
  for k,col in [("log_tn","NTL"),("log_tp","PTL")]:np.testing.assert_allclose(z[k],np.log10(numeric(z[col])/1000),atol=1e-9,rtol=0)
 else:
  for k,col in [("log_tn","NTL"),("log_tp","PTL")]:np.testing.assert_allclose(z[k],nscale(z[col+"_RESULT"],z[col+suffix],col),atol=1e-9,rtol=0)
 info=dict(era=era,raw_rows=rawrows,matched=len(z),source_url=SRC[era][0],sha256=SRC[era][1],fields={})
 keep=np.ones(len(z),bool)
 for name,(value,flag,units) in flds.items():
  assert {value,flag}<=set(z)
  v=numeric(z[value]);fl=z[flag].str.strip().str.upper()
  u=unit(z[units]) if units is not None else pd.Series("MG/L",index=z.index)
  uok=u.isin(["MG/L","MGC/L"] if name=="DOC" else ["MG/L"])
  ok=np.isfinite(v)&v.ge(0)&fl.eq("")&uok
  info["fields"][name]=dict(result=value,flag=flag,unit_field=units,unit_counts=counts(u),flag_counts=counts(fl),numeric_nonnegative=int((np.isfinite(v)&v.ge(0)).sum()),strict_eligible=int(ok.sum()),zero_strict=int((v.eq(0)&ok).sum()))
  keep &= ok.to_numpy()
  z["log_"+name]=np.log1p(v.where(ok))
 z=z.loc[keep,x.columns.tolist()+["log_DOC","log_TSS"]].copy()
 info.update(strict_joint=desc(z),gate=gate(z));source.append(info)
 pieces.append(z)
z=pd.concat(pieces,ignore_index=True)
(OUT/"source_receipt.json").write_text(json.dumps(dict(status="SOURCE_AUDIT_COMPLETE",prior_roles_replayed=True,source=source),indent=2,allow_nan=False)+"\n")
print("SOURCE AUDIT",json.dumps(source,allow_nan=False),flush=True)
D=["log_DOC","log_TSS"];Y=["share_contrast","ffg_logG","share_collector","share_SC"]
def slope_multi(te,y,cols,exposure):
 return h["adjusted"](te,y,exposure,cols)
rows=[];loss=[];support=[]
for era in ERAS:
 te=z[z.source_cycle.eq(era)].copy()
 groups=set(panel.loc[panel.source_cycle.eq(era),"huc8"]);tr=z[(~z.source_cycle.eq(era))&(~z.huc8.isin(groups))].copy()
 s=dict(era=era,**desc(te),train_n=len(tr),train_huc8=tr.huc8.nunique(),train_states=tr.state.nunique(),fit_gate=gate(te))
 predgate=gate(te) and len(tr)>=300 and tr.huc8.nunique()>=200 and tr.state.nunique()>=15
 s["prediction_gate"]=predgate;support.append(s)
 if not gate(te):continue
 v=te[NP].to_numpy(float);v=(v-v.mean(0))/v.std(0);te["nutrient_index"]=v.mean(1)
 for y in Y:
  # Same support and same covariates. DOC and TSS mutually adjusted.
  for e in D:
   r=slope_multi(te,y,B+NP+[k for k in D if k!=e],e)
   rows.append(dict(era=era,response=y,contrast="joint_DOC_TSS",exposure=e,**r))
  for name,c in [("NP_before",B),("NP_after",B+D)]:
   rows.append(dict(era=era,response=y,contrast=name,exposure="nutrient_index",**slope_multi(te,y,c,"nutrient_index")))
  if predgate:
   fits={k:d["fit"](tr,te,y,cols) for k,cols in [("B_NP",B+NP),("DOC",B+NP+["log_DOC"]),("TSS",B+NP+["log_TSS"]),("BOTH",B+NP+D),("B_resources",B+D)]}
   for aa,bb in [("B_NP","BOTH"),("B_NP","DOC"),("B_NP","TSS"),("DOC","BOTH"),("TSS","BOTH"),("B_resources","BOTH")]:
    gain,ci,L=d["score"](te,y,fits[aa],fits[bb])
    rows.append(dict(era=era,response=y,contrast=aa+"_to_"+bb,exposure="prediction",gain=gain,gain_lo=ci[0],gain_hi=ci[1]))
    for k,x in L.iterrows():loss.append(dict(era=era,response=y,contrast=aa+"_to_"+bb,huc8=k,base=float(x.base),full=float(x.full)))
r=pd.DataFrame(rows)
if len(r):
 for name,mask in [("holm_primary",r.contrast.eq("joint_DOC_TSS")&r.response.isin(Y[:2])),("holm_secondary",r.contrast.eq("joint_DOC_TSS")&r.response.isin(Y[2:]))]:
  if mask.sum():r.loc[mask,name]=multipletests(r.loc[mask,"p"],method="holm")[1]
# Pigment conditional sensitivity, same strict resource-qualified visits with measured areal pigment (2013/18 only).
pig=z.merge(p[["source_cycle","source_UID","pigment"]],on=["source_cycle","source_UID"],validate="one_to_one")
p_rows=[]
for era in ERAS[1:]:
 te=pig[pig.source_cycle.eq(era)].copy()
 assert len(te)==int(z.source_cycle.eq(era).sum())
 if not gate(te):continue
 for y in Y:
  for e in D:
   for tag,controls in [("no_pigment",B+NP+[k for k in D if k!=e]),("with_pigment",B+NP+["pigment"]+[k for k in D if k!=e])]:
    p_rows.append(dict(era=era,response=y,exposure=e,contrast=tag,**slope_multi(te,y,controls,e)))
pp=pd.DataFrame(p_rows)
r.to_csv(OUT/"results.csv",index=False);pp.to_csv(OUT/"pigment_sensitivity.csv",index=False)
pd.DataFrame(support).to_csv(OUT/"support.csv",index=False);pd.DataFrame(loss).to_csv(OUT/"huc8_losses.csv",index=False)
status=dict(status="COMPLETE" if len(r) else "STOP_SUPPORT",prior_corrected_roles_replayed=True,all_three_fit_gate=all(s["fit_gate"] for s in support),support=support,results=json.loads(r.to_json(orient="records")),pigment_sensitivity=json.loads(pp.to_json(orient="records")),not_organic_particle_food_or_sewage_source=True)
(OUT/"receipt.json").write_text(json.dumps(status,indent=2,allow_nan=False)+"\n")
print(pd.DataFrame(support).to_string(index=False));print(r.to_string(index=False))
