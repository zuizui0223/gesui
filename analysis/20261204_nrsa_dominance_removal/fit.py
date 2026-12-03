#!/usr/bin/env python3
"""Independent US three-cycle replication of dominant-label removal and rarefaction."""
import hashlib,json,pathlib,runpy,os
import numpy as np,pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
PARENT=ROOT/"analysis/20261130_nrsa_concentration/audit.py"
bb=PARENT.read_bytes()
assert hashlib.sha1(b"blob "+str(len(bb)).encode()+b"\0"+bb).hexdigest()=="1298dac18439efc0ff996e042f27169f26aedaeb"
a=runpy.run_path(str(PARENT))
q=a["q"];raw=a["raw"];panel=a["panel"];eras=a["ERAS"];B=a["B"];NP=a["NP"]
assert len(q)==2209 and len(panel)==2648
OUT=pathlib.Path(os.environ["RUNNER_TEMP"])/"nrsa_dominance_removal";OUT.mkdir(exist_ok=True)
KEY=["source_cycle","source_UID"]
TARGET=set(zip(q.source_cycle,q.source_UID))
SEED=20261204
END=["full","leader","remaining","penalty","remaining_full","raw_remaining_richness","dominance"]
def incl(n,N,m,replacement):
    assert N>0 and (n>=0).all() and n.sum()<=N
    if replacement:return 1-(1-n/N)**m
    assert N>=m
    x=hypergeom.sf(0,N,n,m);y=np.ones(len(n))
    for t in range(m):y*=np.maximum(0,1-n/(N-t))
    np.testing.assert_allclose(x,1-y,atol=1e-11,rtol=0)
    return x
def metric(n,valid,m,replacement):
    N=int(n.sum());k=int(np.argmax(np.where(valid,n,-1)));d=int(n[k]);rem=N-d
    assert valid[k] and d>0 and rem>0
    x=incl(n,N,m,replacement);z=n.copy();z[k]=0
    C=float(incl(z,rem,m,replacement)[valid].sum())
    F=float(x[valid].sum());L=float(x[k]);R=F-L;P=C-R
    assert P>=-1e-10
    np.testing.assert_allclose(F,L+C-P,atol=1e-10,rtol=0)
    return dict(full=F,leader=L,remaining=C,penalty=P,remaining_full=R,raw_remaining_richness=int(valid.sum()-1),dominance=d/N)
def identities(z):
    np.testing.assert_allclose(z["full"],z["leader"]+z["remaining"]-z["penalty"],atol=1e-8,rtol=0)
    np.testing.assert_allclose(z["remaining_full"],z["remaining"]-z["penalty"],atol=1e-8,rtol=0)
def summary(te,y,base,full):
    z=te.assign(base=(te[y].to_numpy()-base)**2,full=(te[y].to_numpy()-full)**2).groupby("huc8")[["base","full"]].mean()
    L=z.to_numpy();mu=L.mean(0)
    if mu[0]<=1e-20:return dict(status="STOP_CONSTANT"),z
    # HUC8 resampling, conditional on fixed train/test source split.
    bs=L[np.random.default_rng(SEED).integers(0,len(L),size=(10000,len(L)))].mean(1)
    gain=100*(1-bs[:,1]/bs[:,0])
    return dict(status="FIT",gain=float(100*(1-mu[1]/mu[0])),ci95=np.quantile(gain,[.025,.975]).tolist(),ci98_333=np.quantile(gain,[.05/6,1-.05/6]).tolist()),z
n=np.array([80,20,10,5]);v=np.array([1,1,1,0],bool)
identities(metric(n,v,20,False));identities(metric(n,v,20,True))
groups=[]
for (era,uid),g in raw.groupby(["cycle","UID"],sort=True):
    if (era,uid) not in TARGET:continue
    g=g.sort_values("key",kind="stable");n=g["count"].to_numpy(int);valid=g.key.ne("").to_numpy()
    N=int(n.sum());d=int(n[valid].max());rem=N-d
    assert N>=200
    groups.append((era,uid,n,valid,N,rem))
assert len(groups)==2209
audit=[];results=[];loss=[]
for mode,m,replacement in [("m20",20,False),("m50",50,False),("m100",100,False),("m20_replacement",20,True)]:
    vals=[];exclusions=[]
    for era,uid,n,valid,N,rem in groups:
        if rem<(1 if replacement else m):
            exclusions.append(dict(source_cycle=era,source_UID=uid));continue
        z=metric(n,valid,m,replacement);vals.append(dict(source_cycle=era,source_UID=uid,**z))
    if not vals:
        audit.append(dict(mode=mode,status="STOP_EMPTY"));continue
    z=q.merge(pd.DataFrame(vals),on=KEY,validate="one_to_one");assert len(z)==len(vals)
    identities(z)
    for era in eras:
        te=z[z.source_cycle.eq(era)].copy()
        target_huc=set(panel.loc[panel.source_cycle.eq(era),"huc8"])
        tr=z[(~z.source_cycle.eq(era))&(~z.huc8.isin(target_huc))].copy()
        assert not set(tr.huc8)&target_huc
        s=dict(mode=mode,era=era,eligible=len(te),excluded=int((q.source_cycle==era).sum()-len(te)),huc8=int(te.huc8.nunique()),states=int(te.state.nunique()),train_n=len(tr),train_huc8=int(tr.huc8.nunique()),train_states=int(tr.state.nunique()))
        gate=len(te)>=250 and te.huc8.nunique()>=150 and te.state.nunique()>=20 and len(tr)>=300 and tr.huc8.nunique()>=200 and tr.state.nunique()>=15
        s["gate"]=bool(gate);audit.append(s)
        if not gate:continue
        estimates={};bp={};fp={}
        for k in END:
            beta=a["slope"](te,k);base=a["fit"](tr,te,k,B);full=a["fit"](tr,te,k,B+NP)
            estimates[k]=beta["beta"];bp[k]=base;fp[k]=full
            r,L=summary(te,k,base,full)
            results.append(dict(mode=mode,era=era,endpoint=k,mean=float(te[k].mean()),**beta,**r))
            for h,row in L.iterrows():loss.append(dict(mode=mode,era=era,endpoint=k,huc8=str(h),base=float(row.base),full=float(row.full)))
        identities(estimates);identities(bp);identities(fp)
    prim=[r for r in results if r["mode"]==mode and r["endpoint"]=="remaining"]
    if len(prim)==3:
        for r,adj in zip(prim,multipletests([r["p"] for r in prim],method="holm")[1]):
            r["holm_p"]=float(adj)
            r["supported"]=bool(r["beta"]<0 and adj<.05 and r["status"]=="FIT" and r["ci98_333"][0]>0)
primary=[r for r in results if r["mode"]=="m20" and r["endpoint"]=="remaining"]
rec=dict(status="COMPLETE" if len(primary)==3 else "STOP_SUPPORT",joint=len(primary)==3 and all(r.get("supported",False) for r in primary),source_replay=True,prior_2209_native_UID=True,source_count_hashes=a["new"]["source_original_publisher_count_SHA256"],audit=audit,results=results,limits="Native recorded laboratory counts, distinct taxonomic resolutions, observational nutrient gradients, no true density/biomass or causal wastewater attribution.")
(OUT/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
pd.DataFrame(results).to_csv(OUT/"results.csv",index=False)
pd.DataFrame(loss).to_csv(OUT/"huc8_losses.csv",index=False)
pd.DataFrame(audit).to_csv(OUT/"support.csv",index=False)
print("AUDIT",json.dumps(audit),flush=True)
print("RESULTS",json.dumps(results,allow_nan=False),flush=True)
print("FINAL_STATUS",rec["status"],rec["joint"],flush=True)
