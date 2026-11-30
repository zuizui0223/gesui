#!/usr/bin/env python3
import argparse,json,math,pathlib,sys,itertools,collections
import numpy as np,pandas as pd
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261201_nutnet_winner"))
import fit as p
from hashlib import sha1
SOURCE_CODE=ROOT/"analysis/20261201_nutnet_winner/fit.py"
def sha_blob(path):
 b=path.read_bytes();return sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
PAIRS=[(0,1),(0,2),(1,2)]
PAT=np.array(list(itertools.product([0,1],repeat=3)),int)
GROUPS=sorted(p.KNOWN)
def winner(a):
 assert np.all(a.sum(-1)>0)
 q=a==a.max(-1,keepdims=True);return q/q.sum(-1,keepdims=True)
def contrast(A):
 # Array axes block, arm (control=0,NPK=1), label.
 v=[]
 for i,j in PAIRS:
  cc=A[i,0]@A[j,0];nn=A[i,1]@A[j,1]
  cross=(A[i,0]@A[j,1]+A[i,1]@A[j,0])/2
  v.append((cc,nn,cross,nn-cross,cc-cross,nn-cc))
 return np.mean(v,axis=0)
NAMES=["CC","NN","cross","N_minus_cross","C_minus_cross","N_minus_C"]
def metrics(A,groups):
 W=winner(A)
 P=A/A.sum(-1,keepdims=True)
 C=np.zeros((len(groups),len(GROUPS)))
 for i,k in enumerate(groups):C[i,GROUPS.index(k)]=1
 Q=W@C;GC=A@C
 mass=C.sum(0);projection=(Q/np.where(mass>0,mass,1))@C.T
 within=W-projection
 O={}
 for name,V in [("taxon_winner",W),("winner_group",Q),("group_max",winner(GC)),("composition",P),("group_projection",projection),("within_group",within)]:
  z=contrast(V)
  O.update({name+"/"+k:float(v) for k,v in zip(NAMES,z)})
 # Exact decomposition for each of 6 metrics; direct dot product difference check.
 for k in NAMES:
  assert abs(O["taxon_winner/"+k]-O["group_projection/"+k]-O["within_group/"+k])<1e-12
 dw=W[:,1]-W[:,0]
 direct=float(np.mean([dw[i]@dw[j] for i,j in PAIRS]))
 assert abs(direct-O["taxon_winner/N_minus_cross"]-O["taxon_winner/C_minus_cross"])<1e-12
 O["taxon_winner/symmetric"]=direct
 O["group_projection/symmetric"]=O["group_projection/N_minus_cross"]+O["group_projection/C_minus_cross"]
 O["within_group/symmetric"]=O["within_group/N_minus_cross"]+O["within_group/C_minus_cross"]
 assert abs(direct-O["group_projection/symmetric"]-O["within_group/symmetric"])<1e-12
 return O
def main(path,out):
 out.mkdir(parents=True,exist_ok=True)
 assert sha_blob(SOURCE_CODE)=="b55ff2af4e19c07dad7832d285f98f51f82f423d"
 raw,m=p.load(path);_,_,replay=p.make(raw,m)
 d=raw[(raw.year_trt==4)&(raw.max_cover>0)].copy();assert len(d)==4934
 d["arm"]=d.trt.astype(str).str.strip().str.casefold()
 d["tax"]=d.standard_taxon.astype(str).str.strip()
 d["group"]=d.functional_group.fillna("UNKNOWN").astype(str).str.strip().str.upper()
 assert set(d.group)<=set(GROUPS) and set(d.arm)=={"control","npk"}
 m=m.set_index("site_code");site=[];coords=[];europe=[];counts=collections.Counter();outcomes=[];allmeta=[];qa=0.
 for s,g in d.groupby("site_code",sort=True):
  blk=sorted(g.block.unique());tax=sorted(g.tax.unique());assert len(blk)==3
  groups=[]
  for k in tax:
   vv=set(g.loc[g.tax==k,"group"]);h=next(iter(vv)) if len(vv)==1 and "UNKNOWN" not in vv else "UNKNOWN";groups.append(h);counts[h]+=1
  A=np.zeros((3,2,len(tax)))
  for i,b in enumerate(blk):
   for j,a in enumerate(["control","npk"]):
    sub=g[(g.block==b)&(g.arm==a)];n=sub["plot"].nunique();assert n>=1
    q=sub.groupby("tax").max_cover.sum()/n
    A[i,j]=q.reindex(tax,fill_value=0).to_numpy()
    assert A[i,j].max()>0
  # Test every within-site arm swap, including original pattern 000.
  v=[]
  for pat in PAT:
   x=A.copy()
   for j,k in enumerate(pat):
    if k:x[j]=x[j,::-1]
   z=metrics(x,groups)
   if not v:keys=list(z)
   assert list(z)==keys
   v.append([z[k] for k in keys])
  site.append(s);coords.append((float(m.loc[s,"Latitude"]),float(m.loc[s,"Longitude"])))
  europe.append(str(m.loc[s,"Continent"]).strip().casefold()=="europe")
  outcomes.append(v)
  allmeta.append({"labels":len(tax),"n_unknown":groups.count("UNKNOWN")})
 B=np.asarray(outcomes);assert B.shape[0]==72 and B.shape[1]==8 and len(set(coords))==70
 point=B[:,0,:].mean(0)
 # Paired exact conditional distribution, randomize independently at each site.
 rng=np.random.default_rng(20261201)
 sample=rng.integers(0,8,size=(19999,72))
 null=B[np.arange(72)[None,:],sample,:].mean(1)
 # Independent explicit site-level loop check against vectorized null.
 for j in range(20):
  q=np.stack([B[i,sample[j,i]] for i in range(72)]).mean(0);qa=max(qa,float(np.max(np.abs(q-null[j]))))
 assert qa<1e-12
 idx=rng.integers(0,72,size=(20000,72));boot=B[idx,0,:].mean(1)
 # Coordinate cluster bootstrap preserving within-coordinate site clusters, site-equal mean.
 uc=sorted(set(coords));gc=[np.flatnonzero([x==k for x in coords]) for k in uc]
 sumv=np.stack([B[ii,0,:].sum(0) for ii in gc]);size=np.array([len(ii) for ii in gc])
 ix=rng.integers(0,len(gc),size=(10000,len(gc)))
 cb=sumv[ix].sum(1)/size[ix].sum(1,keepdims=True)
 primary=["taxon_winner/N_minus_cross","taxon_winner/C_minus_cross"]
 secondary=[f"{k}/{h}" for k in ["winner_group","group_max","composition"] for h in ["N_minus_cross","C_minus_cross"]]+["taxon_winner/N_minus_C","group_projection/symmetric","within_group/symmetric"]
 results=[]
 for j,k in enumerate(keys):
  r={"metric":k,"estimate":float(point[j]),"site95":np.quantile(boot[:,j],[.025,.975]).tolist(),"coordinate95":np.quantile(cb[:,j],[.025,.975]).tolist(),"positive_sites":int((B[:,0,j]>0).sum()),"negative_sites":int((B[:,0,j]<0).sum()),"randomization_null_mean":float(null[:,j].mean())}
  if k in primary:r["p"]=float((1+(null[:,j]>=point[j]-1e-14).sum())/20000)
  if k in secondary:r["p"]=float((1+(np.abs(null[:,j])>=abs(point[j])-1e-14).sum())/20000)
  results.append(r)
 lookup={x["metric"]:x for x in results}
 for family in [primary,secondary]:
  adj=multipletests([lookup[k]["p"] for k in family],method="holm")[1]
  for k,pv in zip(family,adj):
   r=lookup[k];r["holm_p"]=float(pv)
   if k in primary:r["pass"]=bool(pv<.05 and r["site95"][0]>0 and r["coordinate95"][0]>0)
 # Nested Europe: descriptive only, no new independent evidence.
 E=np.asarray(europe,bool);assert E.sum()==18
 eu={k:float(x) for k,x in zip(keys,B[E,0,:].mean(0))}
 s={"status":"COMPLETE","source_sha":p.SOURCE_SHA,"previous_country_holdout":"STOP_SUPPORT","original_replay":replay,"sites":72,"coordinate_clusters":70,"blocks":216,"functional_group_site_label_counts":dict(counts),"primary_joint_pass":all(lookup[k]["pass"] for k in primary),"results":results,"europe18":eu,"independent_vectorization_check":qa,"interpretation":"Repeated contemporaneous randomized block arms. No temporal replacement, causal mediation, field biomass or sewage inference; within-site functional mapping uses arm-invariant union."}
 (out/"receipt.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n")
 pd.DataFrame(results).to_csv(out/"contrasts.csv",index=False)
 print("SOURCE_REPLAY",json.dumps(replay),flush=True)
 for x in results:print(json.dumps(x,separators=(",",":")),flush=True)
 print("FINAL_STATUS",s["status"],"JOINT_PASS",s["primary_joint_pass"],"QA",qa,flush=True)
if __name__=="__main__":
 p0=argparse.ArgumentParser();p0.add_argument("--source",type=pathlib.Path,required=True);p0.add_argument("--out",type=pathlib.Path,required=True);a=p0.parse_args();main(a.source,a.out)
