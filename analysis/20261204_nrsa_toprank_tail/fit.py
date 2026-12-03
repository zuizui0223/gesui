#!/usr/bin/env python3
"""Original-source three-era test of the richness of non-dominant tails."""
import hashlib,json,os,pathlib,runpy
import numpy as np,pandas as pd
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261204_nrsa_dominance_removal/fit.py"
bb=P.read_bytes()
assert hashlib.sha1(b"blob "+str(len(bb)).encode()+b"\0"+bb).hexdigest()=="c2d38c0a9ec0ded2824e9352b8313f13aaedf3dd"
p=runpy.run_path(str(P))
a=p["a"];q=p["q"];panel=p["panel"];groups=p["groups"];eras=p["eras"];B=p["B"];NP=p["NP"]
assert len(groups)==len(q)==2209
for era,b,g in zip(eras,[-.2346192481091108,-.37919935755258294,-.41038828183796433],[1.9180360559799547,2.7192336602811618,2.6667099346544987]):
    x=next(r for r in p["results"] if r["mode"]=="m20" and r["era"]==era and r["endpoint"]=="remaining")
    np.testing.assert_allclose([x["beta"],x["gain"]],[b,g],atol=1e-8,rtol=0)
OUT=pathlib.Path(os.environ["RUNNER_TEMP"])/"nrsa_toprank_tail";OUT.mkdir(exist_ok=True)
SEED=20261204
KEY=["source_cycle","source_UID"]
KS=[1,3,5]
def rank(n,valid):
    ix=np.flatnonzero(valid)
    return ix[np.argsort(-n[ix],kind="stable")]
def metric(n,valid,m,rep):
    N=int(n.sum());r=rank(n,valid)
    assert len(r)>=6
    x=p["incl"](n,N,m,rep)
    F=float(x[valid].sum())
    z={"full":F}
    for k in KS:
        ix=r[:k];rem=int(N-n[ix].sum())
        assert rem>0 and (rep or rem>=m)
        nn=n.copy();nn[ix]=0
        keep=valid&(nn>0)
        C=float(p["incl"](nn,rem,m,rep)[keep].sum());L=float(x[ix].sum());P=C-(F-L)
        assert P>=-1e-10
        raw=int(keep.sum());v=nn[keep]/nn[keep].sum();D=float(v@v);floor=1/raw
        assert D>=floor-1e-12
        z.update({f"C{k}":C,f"L{k}":L,f"P{k}":P,f"raw{k}":raw,f"D{k}":D,f"floor{k}":floor,f"excess{k}":D-floor,f"removed_share{k}":float(n[ix].sum()/N),f"remain_count{k}":float(rem)})
    identity(z)
    return z
def identity(z):
    for k in KS:
        np.testing.assert_allclose(z["full"],z[f"L{k}"]+z[f"C{k}"]-z[f"P{k}"],atol=1e-8,rtol=0)
        np.testing.assert_allclose(z[f"D{k}"],z[f"floor{k}"]+z[f"excess{k}"],atol=1e-8,rtol=0)
test=np.array([80,40,30,20,10,9,8,5,3]);valid=np.array([True]*8+[False])
metric(test,valid,20,False);metric(test,valid,20,True)
def score(te,y,base,full):
    x=te.assign(base=(te[y].to_numpy()-base)**2,full=(te[y].to_numpy()-full)**2).groupby("huc8")[["base","full"]].mean()
    L=x.to_numpy();mu=L.mean(0);assert mu[0]>0
    bs=L[np.random.default_rng(SEED).integers(0,len(L),size=(10000,len(L)))].mean(1)
    gain=100*(1-bs[:,1]/bs[:,0])
    return dict(gain=float(100*(1-mu[1]/mu[0])),ci95=np.quantile(gain,[.025,.975]).tolist(),ci99_1667=np.quantile(gain,[.05/12,1-.05/12]).tolist()),x
meta=[]
for era,uid,n,valid,N,rem in groups:
    r=rank(n,valid);d=int(n[r[:5]].sum())
    meta.append(dict(source_cycle=era,source_UID=uid,named=int(valid.sum()),top5_share=d/N,remain5=N-d))
meta=pd.DataFrame(meta);allq=q.merge(meta,on=KEY,validate="one_to_one")
audit=[];results=[];loss=[]
for mode,m,rep in [("m20",20,False),("m50",50,False),("m100",100,False),("m20_replacement",20,True)]:
    vals=[]
    for era,uid,n,valid,N,rem in groups:
        r=rank(n,valid);nrem=N-int(n[r[:5]].sum())
        if len(r)<6 or nrem<(1 if rep else m):continue
        vals.append(dict(source_cycle=era,source_UID=uid,**metric(n,valid,m,rep)))
    if not vals:
        audit.append(dict(mode=mode,status="STOP_EMPTY"));continue
    z=q.merge(pd.DataFrame(vals),on=KEY,validate="one_to_one");identity(z)
    ends=[k for k in vals[0] if k not in KEY]
    for era in eras:
        te=z[z.source_cycle.eq(era)].copy()
        target=set(panel.loc[panel.source_cycle.eq(era),"huc8"])
        tr=z[(~z.source_cycle.eq(era))&(~z.huc8.isin(target))].copy()
        assert not set(tr.huc8)&target
        e=allq[allq.source_cycle.eq(era)].copy();kept=e.source_UID.isin(te.source_UID)
        C=e[NP].to_numpy(float);C=(C-C.mean(0))/C.std(0);nut=C.mean(1);nut/=nut.std()
        e["nutrient"]=nut
        profile={}
        for name,mask in [("retained",kept),("excluded",~kept)]:
            profile[name]={k:float(e.loc[mask,k].mean()) if mask.any() else None for k in ["nutrient","top5_share","named","remain5"]}
        gate=len(te)>=250 and te.huc8.nunique()>=150 and te.state.nunique()>=20 and len(tr)>=300 and tr.huc8.nunique()>=200 and tr.state.nunique()>=15
        audit.append(dict(mode=mode,era=era,eligible=len(te),excluded=int((~kept).sum()),huc8=int(te.huc8.nunique()),states=int(te.state.nunique()),train_n=len(tr),train_huc8=int(tr.huc8.nunique()),train_states=int(tr.state.nunique()),gate=bool(gate),profile=profile))
        if not gate:continue
        beta={};basepred={};fullpred={}
        for k in ends:
            if np.ptp(te[k].to_numpy())<1e-14:
                raise RuntimeError("Unexpected constant endpoint: "+k)
            s=a["slope"](te,k);b=a["fit"](tr,te,k,B);f=a["fit"](tr,te,k,B+NP)
            beta[k]=s["beta"];basepred[k]=b;fullpred[k]=f
            r,L=score(te,k,b,f)
            results.append(dict(mode=mode,era=era,endpoint=k,mean=float(te[k].mean()),**s,**r))
            for h,row in L.iterrows():loss.append(dict(mode=mode,era=era,endpoint=k,huc8=str(h),base=float(row.base),full=float(row.full)))
        identity(beta);identity(basepred);identity(fullpred)
    prim=[r for r in results if r["mode"]==mode and r["endpoint"] in ["C3","C5"]]
    if len(prim)==6:
        for r,adj in zip(prim,multipletests([r["p"] for r in prim],method="holm")[1]):
            r["holm_p"]=float(adj);r["supported"]=bool(r["beta"]<0 and adj<.05 and r["ci99_1667"][0]>0)
primary=[r for r in results if r["mode"]=="m20" and r["endpoint"] in ["C3","C5"]]
receipt=dict(status="COMPLETE" if len(primary)==6 else "STOP_SUPPORT",joint=len(primary)==6 and all(r.get("supported",False) for r in primary),source_replay=True,prior215_replay=True,source_count_hashes=a["new"]["source_original_publisher_count_SHA256"],audit=audit,results=results,limits="Fixed-count laboratory samples, common-support selected tails, rank removal is algebraic not an ecological intervention; no density, biomass or sewage causality.")
(OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
for name,x in [("results",results),("huc8_losses",loss),("support",audit)]:pd.DataFrame(x).to_csv(OUT/(name+".csv"),index=False)
print("AUDIT",json.dumps(audit,allow_nan=False),flush=True)
print("RESULTS",json.dumps([r for r in results if r["mode"]=="m20" or r["endpoint"] in ["full","C1","C3","C5","P5"]],allow_nan=False),flush=True)
print("FINAL_STATUS",receipt["status"],receipt["joint"],flush=True)
