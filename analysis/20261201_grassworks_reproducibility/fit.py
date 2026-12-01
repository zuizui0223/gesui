#!/usr/bin/env python3
import argparse,hashlib,inspect,io,json,pathlib,sys,zipfile
import numpy as np,pandas as pd,scipy,sklearn
from sklearn.model_selection import GroupKFold
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261201_grassworks_host_composition"))
import fit as F
def sha(b):return hashlib.sha256(b).hexdigest()
def old(path,expected):
 assert sha(path.read_bytes())==expected
 with zipfile.ZipFile(path) as z:
  d=pd.read_csv(z.open("block_losses.csv"),dtype={"block":str});r=json.loads(z.read("receipt.json"))
 assert r["status"]=="COMPLETE"
 x=d[(d.split=="OD3")&(d.kind=="count")&(d.model=="B")][["block","fold"]]
 assert x.block.is_unique and len(x)==35
 return dict(zip(x.block,x.fold.astype(int))),d
def signature(x):
 if isinstance(x,np.ndarray) and x.dtype.kind in "fiu":
  return sha(np.ascontiguousarray(x).tobytes())
 return sha(json.dumps(x.tolist() if isinstance(x,np.ndarray) else x,sort_keys=True,ensure_ascii=False).encode())
def main(a):
 a.out.mkdir(parents=True,exist_ok=True)
 assert F.S.gitsha((ROOT/"analysis/20261201_grassworks_host_composition/fit.py").read_bytes())=="99c89d4c3875945d491ceec7664f95b1275dcac3"
 m0,d0=old(a.run0,"1a4a656addc677fc53a282c9f6c85c4973f9b1090c17a156a535d0f1e977710e")
 m1,d1=old(a.run1,"1447ba358183c52e4ea8f99039ca692cd07b028c56e56eb33e4725ab50fea11d")
 assert set(m0)==set(m1)
 def pairs(m):return {tuple(sorted(k for k,v in m.items() if v==i)) for i in range(5)}
 same_partition=pairs(m0)==pairs(m1)
 k=["split","kind","model","fold","block"]
 dd=d0.merge(d1,on=k,suffixes=("_0","_1"))
 macro=dd[dd.split=="macroregion"];assert len(macro)==len(d0[d0.split=="macroregion"])==len(d1[d1.split=="macroregion"])
 qa={"old_same_unlabeled_partition":same_partition,"old_identical_fold_ids":m0==m1,"old_shared_block_fold_count":sum(m0[k]==m1[k] for k in m0),"old_macroregion_max_abs_ce_difference":float(np.max(np.abs(macro.ce_0-macro.ce_1)))}
 f,N,P,Q,H,b,reg,s=F.source_replay(a.source,a.audit,a.old,a.gate,a.out/"replay")
 assert len(f)==181 and len(set(b))==35 and set(b)==set(m0)
 # Canonical greedy whole-block partition independent of hash iteration.
 counts={k:int(np.sum(b==k)) for k in sorted(set(b))}
 load=[0]*5;canonical={}
 for k,n in sorted(counts.items(),key=lambda x:(-x[1],x[0])):
  i=min(range(5),key=lambda j:(load[j],j));canonical[k]=i;load[i]+=n
 sk={}
 for i,(_,te) in enumerate(GroupKFold(n_splits=5).split(f,groups=b)):
  for k in sorted(set(b[te])):sk[k]=i
 assert set(sk)==set(canonical)
 qa.update(canonical_fold_sizes=load,canonical_same_old0=pairs(canonical)==pairs(m0),canonical_same_old1=pairs(canonical)==pairs(m1),sklearn_same_old0=pairs(sk)==pairs(m0),sklearn_same_old1=pairs(sk)==pairs(m1))
 # Restore old partitions and refit original objective, using explicit block-to-fold map.
 Y=N/N.sum(1,keepdims=True);outputs={};compare={}
 for tag,m in [("old0",m0),("old1",m1),("canonical",canonical)]:
  rows=[];pred=[];fold=np.array([m[k] for k in b])
  for i in range(5):
   tr=np.flatnonzero(fold!=i);te=np.flatnonzero(fold==i);assert len(tr)>=60 and not set(b[tr])&set(b[te])
   X,Z=F.design(f,tr,te);x,y=zip(*(F.host_scale(h,tr,te) for h in [P,Q,H]))
   for j,model in enumerate(["B","P","PQ","PQH"]):
    lp,c,gn,err=F.fit(X,Y[tr],list(x[:j]),Z,list(y[:j]))
    pred.append(signature(lp))
    ce=-(Y[te]*lp).sum(1)
    rows.extend({"fold":i,"block":b[t],"model":model,"ce":float(ce[l])} for l,t in enumerate(te))
  q=pd.DataFrame(rows).groupby(["fold","block","model"],as_index=False).ce.mean()
  t=q.pivot(index=["fold","block"],columns="model",values="ce");assert len(t)==35
  gains={u+"->"+v:float(100*(t[u].mean()-t[v].mean())/t[u].mean()) for u,v in [("B","P"),("P","PQ"),("PQ","PQH"),("B","PQH")]}
  outputs[tag]={"gains":gains,"prediction_sha":signature(pred),"loss_sha":signature(q.ce.to_numpy()),"fold_sha":signature(sorted(m.items()))}
  if tag.startswith("old"):
   oldd=d0 if tag=="old0" else d1
   t0=oldd[(oldd.split=="OD3")&(oldd.kind=="count")][["fold","block","model","ce"]]
   z=t0.merge(q,on=["fold","block","model"],suffixes=("_original","_replay"),validate="one_to_one");assert len(z)==140
   compare[tag]=float(np.max(np.abs(z.ce_original-z.ce_replay)))
  if tag=="canonical":q.to_csv(a.out/"canonical_block_losses.csv",index=False)
 inputs={"site_roster":signature(f.index.to_numpy()),"N":signature(N),"P":signature(P),"Q":signature(Q),"H":signature(H),"block":signature(b),"region":signature(reg),"covariates":sha(f.to_csv().encode())}
 info={"status":"COMPLETE","qa":qa,"old_replay_max_abs_ce":compare,"inputs":inputs,"outputs":outputs,"versions":{"numpy":np.__version__,"pandas":pd.__version__,"scipy":scipy.__version__,"sklearn":sklearn.__version__}}
 (a.out/"receipt.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
 print("REPRO_QA",json.dumps(info),flush=True)
if __name__=="__main__":
 p=argparse.ArgumentParser()
 for k in ["source","audit","old","gate","run0","run1","out"]:p.add_argument("--"+k,required=True,type=pathlib.Path)
 main(p.parse_args())
