#!/usr/bin/env python3
"""Source-gated original un-ionised ammonia, pH and nutrient contrasts."""
import argparse,pathlib,sys,json,zipfile,hashlib,re,tempfile,io,collections,urllib.request
from xml.etree import ElementTree as ET
import numpy as np,pandas as pd
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261201_chempop_oxygen"))
import model as M
P=M.P;S=M.S;SRC=S.src;CHEM=M.CHEM;BASE=M.BASE;OXY=M.OXY
PRIMARY=["log_total","log_rare50","simpson"]
SECONDARY=["low_share","high_share","low_minus_high"]
Y=PRIMARY+SECONDARY+["total","top_count","rest_count"]
TAN="chem_ammoniacalnitrogen";NH="log_nh3";PH="ph"
DOCSHA="375a1f31e46ef8f77cb7ea33d273fe563cd3e3f8f05a1ae59f65f8048b76ff25"
SEED=20261201
def sha(b):return hashlib.sha256(b).hexdigest()
def signed(p,expected):
 assert sha(p.read_bytes())==expected
 return zipfile.ZipFile(p)
def read_semantics():
 url="https://data-package.ceh.ac.uk/sd/23f194b0-1e21-4f14-be9c-6eabdcc1feb7.zip"
 with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"gesui-original-ChemPop-NH3-semantics"}),timeout=120) as r:
  b=r.read(50*1024*1024+1)
 assert len(b)<=50*1024*1024
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  doc=z.read("supporting-documents/dataproductdetailmetadata.docx")
 assert sha(doc)==DOCSHA
 with zipfile.ZipFile(io.BytesIO(doc)) as z:root=ET.fromstring(z.read("word/document.xml"))
 ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
 def txt(v):return " ".join(" ".join(t.text or "" for t in v.findall(".//w:t",ns)).split())
 rows=[]
 for tr in root.findall(".//w:tr",ns):
  cells=[txt(c) for c in tr.findall("w:tc",ns)]
  if cells and cells[0] in ["0061","0075","0076","0111","0119","0085","9924"]:rows.append(cells)
 def locate(code):
  q=[x for x in rows if x[0]==code]
  return q[0] if len(q)==1 else []
 nh=locate("0119");tan=locate("0111");ph=locate("0061")
 def norm(x):return re.sub(r"[^a-z0-9]+","",x.lower())
 ok=bool(len(nh)>=4 and "ammonia" in norm(nh[1]) and "unionis" in norm(nh[1]) and "asn" in norm(nh[1]) and norm(nh[2])=="mgl" and norm(nh[3])=="ammonia" and len(tan)>=4 and "ammoniacalnitrogen" in norm(tan[1]) and "asn" in norm(tan[1]) and norm(tan[2])=="mgl" and norm(tan[3])=="ammoniacalnitrogen" and len(ph)>=4 and norm(ph[3])=="ph")
 return dict(url=url,wrapper_sha256=sha(b),doc_sha256=sha(doc),original_rows=rows,nh3_semantics_pass=ok,nh3_source_calculated_or_reported_not_direct_assay=True)
def census(work,out):
 sem=read_semantics()
 status=dict(status="STOP_SEMANTICS",semantics=sem)
 (out/"source_receipt.json").write_text(json.dumps(status,indent=2,ensure_ascii=False))
 print("SEMANTICS",json.dumps(sem,ensure_ascii=False),flush=True)
 if not sem["nh3_semantics_pass"]:return None,None,status
 d,ag,C,_,_,scores,orders,wrapper,hashes=P.load(work)
 assert (len(d),len(ag),d.site_region_id.nunique())==(1152,700,279)
 d=d.copy()
 for name,cols in [("low_count",[k for k in C if k in scores and scores[k]<=4]),("mid_count",[k for k in C if k in scores and 4<scores[k]<=7]),("high_count",[k for k in C if k in scores and scores[k]>7]),("unscored_count",[k for k in C if k not in scores])]:d[name]=C[cols].sum(axis=1)
 np.testing.assert_allclose(d.total,d[["low_count","mid_count","high_count","unscored_count"]].sum(axis=1),atol=1e-10)
 d["low_share"]=d.low_count/d.total;d["high_share"]=d.high_count/d.total;d["low_minus_high"]=d.low_share-d.high_share
 keys={(r.region,r.site,r.sample_date) for r in d.itertuples()}
 qa=[];frames={};status.update(prior14_replayed=True,source_35_hashes=hashes)
 with tempfile.TemporaryDirectory() as tmp:
  f=pathlib.Path(tmp)/"official.zip";r=SRC.retrieve(SRC.EIDC_URL,f,SRC.SOURCE_DOWNLOAD_LIMIT)
  status["source_wrapper_sha256"]=r["SHA256"]
  with zipfile.ZipFile(f) as z:
   names=z.namelist();assert len(names)==len(set(names))==326
   assert all(sha(z.read(k))==v for k,v in hashes.items())
   for dest,token in [("nh3","ammonia"),("ph","ph"),("bod","bod"),("do","oxygendissolved")]:
    vals={}
    for region in SRC.PREFIXES:
     path=P.wq.find_source(names,region,token)
     c=collections.Counter()
     for row in SRC.csv_rows(z,path,["BIO_SITE_ID","BIO_SAMPLE_DATE","WQ_COUNT","WQ_MEAN_LOQ1","WQ_MEAN_LOQ2","WQ_MEAN_LOQ3","WQ_COUNT_L_LOQ"]):
      date=P.f.parsed_date(row["BIO_SAMPLE_DATE"])
      if date is None:continue
      k=(region,str(row["BIO_SITE_ID"]).strip(),date.date().isoformat())
      if k not in keys:continue
      c["matched_rows"]+=1
      n=SRC.finite_numeric(row["WQ_COUNT"]);v=SRC.finite_numeric(row["WQ_MEAN_LOQ2"])
      if n is None or n<=0 or v is None or v<0 or (dest=="ph" and not 0<v<=14):continue
      x=(v,SRC.finite_numeric(row["WQ_MEAN_LOQ1"]),SRC.finite_numeric(row["WQ_MEAN_LOQ3"]),SRC.finite_numeric(row["WQ_COUNT_L_LOQ"]),n)
      if k in vals:assert vals[k]==x
      vals[k]=x;c["valid_rows"]+=1
     qa.append(dict(target=dest,region=region,file=path,sha256=sha(z.read(path)),**c))
    frames[dest]=pd.DataFrame([dict(region=k[0],site=k[1],sample_date=k[2],**{dest:v[0],dest+"_lo":v[1],dest+"_hi":v[2],dest+"_below":v[3],dest+"_n":v[4]}) for k,v in vals.items()],columns=["region","site","sample_date",dest,dest+"_lo",dest+"_hi",dest+"_below",dest+"_n"])
 pd.DataFrame(qa).to_csv(out/"source_members.csv",index=False)
 def join(d,ks):
  for k in ks:d=d.merge(frames[k],on=["region","site","sample_date"],validate="many_to_one")
  return d
 # Reproduce the existing oxygen support, new source hash and all 80 LOQ2 coefficients.
 with signed(work/"oxygen.zip","5b98d9edb9e04c503c4d24ecd4628317e275ce5c9d502a1a5531116e10ecdccf") as z:
  old=json.loads(z.read("receipt.json"));old_members=pd.read_csv(z.open("source_members.csv"))
 check=pd.DataFrame(qa);check=check[check.target.isin(["bod","do"])].reset_index(drop=True)
 pd.testing.assert_frame_equal(check[["target","region","file","sha256"]],old_members[["target","region","file","sha256"]])
 oxy=join(d,["bod","do"]);assert S.desc(oxy)==old["source_support"]
 oldq=M.agg(oxy,"");rr,_,ss=M.fit(oldq,"LOQ2",False);assert ss["status"]=="COMPLETE"
 with signed(work/"oxygen_model.zip","ff59963fda5d3dc8e84ffd51fec9b0822a82e58b8044e03272469f5a2f902b8a") as z:
  oldr=pd.read_csv(z.open("results.csv"));oldr=oldr[(oldr.panel=="LOQ2")&oldr.exposure.ne("prediction")]
 idx=["response","model","exposure"];oldr=oldr.set_index(idx).sort_index();new=pd.DataFrame(rr).set_index(idx).sort_index()
 assert len(new)==len(oldr)==80 and new.index.equals(oldr.index)
 for k in ["beta","lo","hi","p"]:np.testing.assert_allclose(new[k],oldr[k],atol=1e-7,rtol=0)
 full=join(d,["nh3","ph"]);ox=join(oxy,["nh3","ph"])
 status.update(status="SOURCE_AUDITED",prior80_oxygen_replayed=True,analyte_support={k:S.desc(join(d,[k])) for k in frames},full_support=S.desc(full),oxygen_support=S.desc(ox))
 for name,x in [("full",full),("oxygen",ox)]:
  status[name+"_summary"]={k:dict(min=float(x[k].min()),median=float(x[k].median()),max=float(x[k].max()),n_below_loq=int(x[k+"_below"].gt(0).sum())) for k in ["nh3","ph"]} if len(x) else {}
  status[name+"_gate"]=S.gate(status[name+"_support"])
 (out/"source_receipt.json").write_text(json.dumps(status,indent=2,allow_nan=False));print("SOURCE",json.dumps(status,allow_nan=False),flush=True)
 return full,ox,status
def agg(x,oxygen,variant):
 key=["site_region_id","site","region","year"];bc=[k for k in BASE if k!="year"]
 a=x.groupby(key,sort=True,as_index=False)[bc+Y].mean()
 cols=CHEM+["nh3"+variant,"ph"]+(["bod","do"] if oxygen else [])
 c=x.drop_duplicates(key+["sample_date"]).groupby(key,as_index=False)[cols].mean()
 c[CHEM]=np.log1p(c[CHEM])
 c[NH]=np.log1p(c["nh3"+variant]/.001)
 if oxygen:c["log_bod"]=np.log1p(c.bod)
 q=a.merge(c[key+CHEM+[NH,PH]+(OXY if oxygen else [])],on=key,validate="one_to_one")
 assert len(a)==len(q)
 return q
def vif(q,cols):
 X,_=M.design(q,cols);res={}
 for k in CHEM+[NH,PH,"edf_log1p"]+OXY:
  if k not in cols:continue
  i=cols.index(k)+1;x=X[:,i];Z=np.delete(X,i,axis=1);e=x-Z@np.linalg.lstsq(Z,x,rcond=None)[0]
  res[k]=float((x@x)/(e@e))
 return res
def fit(q,oxygen,tag,pred):
 base=BASE+[PH]+[k for k in CHEM if k!=TAN]+(OXY if oxygen else [])
 full=base+[TAN,NH]
 try:v=vif(q,full)
 except (AssertionError,np.linalg.LinAlgError):return [],[],dict(panel=tag,status="STOP_RANK")
 if max(v.values())>15:return [],[],dict(panel=tag,status="STOP_VIF",vif=v)
 rows=[];loss=[]
 for y in Y:
  for model,cols,exp in [("TAN",base+[TAN],[TAN]),("NH3",base+[NH],[NH]),("joint",full,[TAN,NH,PH])]:
   for r in M.regress(q,y,cols,exp):rows.append(dict(panel=tag,response=y,model=model,**r))
  if pred and y in PRIMARY:
   for name,c0,c1 in [("TAN_to_both",base+[TAN],full),("NH3_to_both",base+[NH],full),("base_to_TAN",base,base+[TAN]),("base_to_NH3",base,base+[NH]),("base_to_both",base,full),("TAN_to_NH3",base+[TAN],base+[NH])]:
    r,L=M.predict(q,y,c0,c1);rows.append(dict(panel=tag,response=y,model=name,exposure="prediction",**r))
    loss.extend(dict(panel=tag,response=y,model=name,**v) for v in L)
 r=pd.DataFrame(rows)
 for ys,suff in [(PRIMARY,"primary"),(SECONDARY,"secondary")]:
  mask=r.model.eq("joint")&r.response.isin(ys)&r.exposure.isin([TAN,NH])
  r.loc[mask,"holm_"+suff]=multipletests(r.loc[mask,"p"],method="holm")[1]
 for (mod,e),v in r[r.exposure.ne("prediction")].groupby(["model","exposure"]):
  b=v.set_index("response").beta
  np.testing.assert_allclose(b.low_minus_high,b.low_share-b.high_share,atol=1e-8,rtol=0)
  np.testing.assert_allclose(b.total,b.top_count+b.rest_count,atol=1e-7,rtol=0)
 return r.to_dict(orient="records"),loss,dict(panel=tag,status="COMPLETE",vif=vif(q,full),siteyears=len(q),sites=q.site_region_id.nunique())
def main(work,out):
 out.mkdir(parents=True,exist_ok=True);full,ox,status=census(work,out)
 if full is None:return
 rows=[];loss=[];models=[]
 # Full pH/NH3 support primary; nested exact oxygen support secondary. No gate relaxation.
 for name,x,oxygen in [("full",full,False),("oxygen",ox,True)]:
  if not S.gate(S.desc(x)):
   models.append(dict(panel=name,status="STOP_SUPPORT",support=S.desc(x)));continue
  for variant,tag in [("","LOQ2")]:
   r,l,s=fit(agg(x,oxygen,variant),oxygen,name+"_"+tag,True);rows.extend(r);loss.extend(l);models.append(s)
  ok=np.isfinite(x[["nh3_lo","nh3_hi"]]).all(axis=1)&x[["nh3_lo","nh3_hi"]].ge(0).all(axis=1)
  sub=x[ok]
  if S.gate(S.desc(sub)):
   for variant,tag in [("","LOQ2_common"),("_lo","LOQ1_common"),("_hi","LOQ3_common")]:
    r,l,s=fit(agg(sub,oxygen,variant),oxygen,name+"_"+tag,False);rows.extend(r);models.append(s)
  else:models.append(dict(panel=name+"_LOQ_sensitivity",status="STOP_SUPPORT",support=S.desc(sub)))
 r=pd.DataFrame(rows);r.to_csv(out/"results.csv",index=False);pd.DataFrame(loss).to_csv(out/"regional_losses.csv",index=False)
 result=dict(status="COMPLETE" if len(rows) else "STOP_NO_ELIGIBLE_MODEL",source=status,models=models,results=json.loads(r.to_json(orient="records")),not_causal_or_sewage_specific=True)
 (out/"receipt.json").write_text(json.dumps(result,indent=2,allow_nan=False));print("MODELS",json.dumps(models,allow_nan=False));print(r.to_string(index=False))
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--work",required=True,type=pathlib.Path);p.add_argument("--out",required=True,type=pathlib.Path);a=p.parse_args();main(a.work,a.out)
