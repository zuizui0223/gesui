#!/usr/bin/env python3
"""Source-gated same-sample BOD and dissolved oxygen extension; no source causality."""
import argparse,sys,pathlib,json,tempfile,zipfile,hashlib,re,collections,html
import numpy as np,pandas as pd,statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261130_chempop_family_identity"))
import audit_identity as prior
wq,src=prior.wq,prior.src
BASE,CHEM=prior.BASE,prior.CHEM
Y=["log_total","log_rare50","simpson","total","top_count","rest_count","low_count","mid_count","high_count","unscored_count"]
def digest(b):return hashlib.sha256(b).hexdigest()
def desc(d):
 return dict(samples=len(d),sites=int(d.site_region_id.nunique()),siteyears=int(d[["site_region_id","year"]].drop_duplicates().shape[0]),regions=d.groupby("region").site_region_id.nunique().to_dict())
def gate(a):return a["samples"]>=300 and a["sites"]>=100 and a["siteyears"]>=200 and sum(v>=10 for v in a["regions"].values())>=4
def main(work,out):
 out.mkdir(parents=True,exist_ok=True)
 d,ag,M,_,_,scores,orders,wrapper,hashes=prior.load(work)
 assert len(d)==1152 and len(ag)==700
 # Exact same original counts including every unscored label.
 for name,cols in [
 ("low_count",[c for c in M if c in scores and scores[c]<=4]),
 ("mid_count",[c for c in M if c in scores and 4<scores[c]<=7]),
 ("high_count",[c for c in M if c in scores and scores[c]>7]),
 ("unscored_count",[c for c in M if c not in scores])]:
  d[name]=M[cols].sum(axis=1)
 np.testing.assert_allclose(d.total,d[["low_count","mid_count","high_count","unscored_count"]].sum(axis=1),atol=1e-10)
 keys={(r.region,r.site,r.sample_date) for r in d.itertuples()}
 with tempfile.TemporaryDirectory() as tmp:
  p=pathlib.Path(tmp)/"original.zip";receipt=src.retrieve(src.EIDC_URL,p,src.SOURCE_DOWNLOAD_LIMIT)
  with zipfile.ZipFile(p) as z:
   files=z.namelist();assert len(files)==len(set(files))==326
   for k,v in hashes.items():assert digest(z.read(k))==v
   candidates=collections.defaultdict(dict)
   for name in files:
    a=re.fullmatch(r"data/cp_(\w+)_minv_(\w+)stats_[0-9]{8}-[0-9]{8}\.csv",name,re.I)
    if a:
     region,analyte=a.groups();candidates[analyte.lower()][region]=name
   # Record all original tokens. Fixed semantic rules, not association-selected.
   bod=[k for k in candidates if re.search(r"biochemicaloxygendemand|biologicaloxygendemand|^bod",k)]
   do=[k for k in candidates if re.search(r"dissolvedoxygen|oxygendissolved|^do$",k)]
   meta={}
   for name in files:
    if not name.startswith("data/") and name.lower().endswith((".html",".txt",".json",".csv",".md")):
     b=z.read(name)
     if len(b)>5_000_000:continue
     s=html.unescape(re.sub(r"<[^>]+>"," ",b.decode("utf-8","replace")))
     excerpts=[]
     for m in re.finditer(r"biochemical oxygen demand|biological oxygen demand|dissolved oxygen|\bBOD\b",s,re.I):
      excerpts.append(re.sub(r"\s+"," ",s[max(0,m.start()-100):m.end()+180]))
      if len(excerpts)>=30:break
     if excerpts:meta[name]={"sha256":digest(b),"excerpts":excerpts}
   status=dict(status="SOURCE_AUDIT",prior14_replayed=True,wrapper_sha256=receipt["SHA256"],prior_member_hashes=hashes,analyte_tokens=sorted(candidates),bod_candidates=bod,do_candidates=do,metadata=meta)
   # Prefer only unambiguous named dissolved oxygen concentration, not saturation,
   # and BOD (not COD), unambiguous source token. Do not select by coverage or outcome.
   bod_exact=[k for k in bod if k in ("bod","bod5","biochemicaloxygendemand","biologicaloxygendemand")]
   do_exact=[k for k in do if k in ("dissolvedoxygen","dissolvedoxygenconcentration","oxygendissolved","do")]
   # If ambiguous, source STOP with full candidate census; never guess semantics.
   if len(bod_exact)!=1 or len(do_exact)!=1:
    status["status"]="STOP_ANALYTE_IDENTITY"
    (out/"receipt.json").write_text(json.dumps(status,indent=2));return
   selected={"bod":bod_exact[0],"do":do_exact[0]};status["selected"]=selected
   # Explicit units in publisher metadata required before numerical model.
   # Collect headers and sample-date-level support first, even if metadata unclear.
   frames=[];qa=[]
   for target,token in selected.items():
    vals={}
    for region in src.PREFIXES:
     path=candidates[token].get(region)
     if path is None:continue
     c=collections.Counter()
     for row in src.csv_rows(z,path,["BIO_SITE_ID","BIO_SAMPLE_DATE","WQ_COUNT","WQ_MEAN_LOQ2","WQ_MEAN_LOQ1","WQ_MEAN_LOQ3","WQ_COUNT_L_LOQ"]):
      dt=prior.f.parsed_date(row["BIO_SAMPLE_DATE"])
      if dt is None:continue
      k=(region,str(row["BIO_SITE_ID"]).strip(),dt.date().isoformat())
      if k not in keys:continue
      c["matched_rows"]+=1
      count=src.finite_numeric(row["WQ_COUNT"]);v=src.finite_numeric(row["WQ_MEAN_LOQ2"])
      if count is None or count<=0 or v is None or v<0:continue
      lo=src.finite_numeric(row["WQ_MEAN_LOQ1"]);hi=src.finite_numeric(row["WQ_MEAN_LOQ3"])
      below=src.finite_numeric(row["WQ_COUNT_L_LOQ"])
      x=(v,lo,hi,below,count)
      if k in vals:assert vals[k]==x,"conflicting source same date"
      vals[k]=x;c["valid_rows"]+=1
     qa.append(dict(target=target,region=region,file=path,sha256=digest(z.read(path)),**c))
    frames.append(pd.DataFrame([dict(region=k[0],site=k[1],sample_date=k[2],**{target:v[0],target+"_lo":v[1],target+"_hi":v[2],target+"_below":v[3],target+"_n":v[4]}) for k,v in vals.items()]))
   pd.DataFrame(qa).to_csv(out/"source_members.csv",index=False)
   x=d.copy()
   for f in frames:
    if f.empty:
     status["status"]="STOP_NO_MATCHED_WATER";(out/"receipt.json").write_text(json.dumps(status,indent=2));return
    x=x.merge(f,on=["region","site","sample_date"],validate="many_to_one")
   status["source_support"]=desc(x);status["sample_gate"]=gate(status["source_support"])
   # Source census is deliberately separate: unit and method must be confirmed
   # from actual publisher documentation before approving regression.
   status["status"]="SOURCE_READY_FOR_SEMANTIC_REVIEW" if status["sample_gate"] else "STOP_SUPPORT"
   status["source_summary"]={k:dict(min=float(x[k].min()),median=float(x[k].median()),max=float(x[k].max()),n_loq_positive=int(x[k+"_below"].gt(0).sum())) for k in ["bod","do"]} if len(x) else {}
   status["source_only"]=True
   (out/"receipt.json").write_text(json.dumps(status,indent=2,allow_nan=False))
   print(json.dumps(status,allow_nan=False))
   return x,status
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--work",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.work,a.out)
