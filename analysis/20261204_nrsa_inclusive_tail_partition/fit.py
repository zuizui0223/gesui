#!/usr/bin/env python3
"""All-support US river tail opportunity and finite-draw Jensen accounting."""
import hashlib,json,os,pathlib,runpy
import numpy as np,pandas as pd
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261204_nrsa_dominance_removal/fit.py"
b=P.read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="c2d38c0a9ec0ded2824e9352b8313f13aaedf3dd"
p=runpy.run_path(str(P));a=p["a"];q=p["q"];panel=p["panel"];groups=p["groups"];eras=p["eras"];BASE=p["B"];NP=p["NP"]
assert len(q)==len(groups)==2209 and len(panel)==2648
for era,b,g in zip(eras,[-.2346192481091108,-.37919935755258294,-.41038828183796433],[1.9180360559799547,2.7192336602811618,2.6667099346544987]):
    z=next(r for r in p["results"] if r["mode"]=="m20" and r["era"]==era and r["endpoint"]=="remaining")
    np.testing.assert_allclose([z["beta"],z["gain"]],[b,g],atol=1e-8,rtol=0)
OUT=pathlib.Path(os.environ["RUNNER_TEMP"])/"nrsa_inclusive_tail_partition";OUT.mkdir(exist_ok=True)
SEED=20261204
KEY=["source_cycle","source_UID"]
KS=[1,3,5]
def inc(x,m):
    x=np.asarray(x,float);assert (x>=0).all() and (x<=1+1e-12).all()
    x=np.clip(x,0,1)
    with np.errstate(divide="ignore"):
        z=-np.expm1(m*np.log1p(-x))
    np.testing.assert_allclose(z,1-(1-x)**m,atol=1e-12,rtol=0)
    return z
def ident(z):
    for k in KS:
        np.testing.assert_allclose(z["F"],z[f"L{k}"]+z[f"C{k}"]-z[f"P{k}"],atol=1e-8,rtol=0)
        np.testing.assert_allclose(z[f"C{k}"],z[f"A{k}"]-z[f"H{k}"]-z[f"E{k}"],atol=1e-8,rtol=0)
        np.testing.assert_allclose(z[f"U{k}"],z[f"A{k}"]-z[f"H{k}"]-z[f"E{k}"]-z[f"P{k}"],atol=1e-8,rtol=0)
        np.testing.assert_allclose(z[f"B{k}"],z[f"A{k}"]-z[f"H{k}"],atol=1e-8,rtol=0)
def measure(n,valid,N,m):
    assert N>0 and int(n.sum())==N and np.all(n>0)
    ix=np.flatnonzero(valid);ix=ix[np.argsort(-n[ix],kind="stable")]
    x=inc(n/N,m);F=float(x[valid].sum());z={"F":F}
    for k in KS:
        keep=ix[k:];S=len(keep);removed=int(n[ix[:k]].sum());T=N-removed
        V=int(n[keep].sum());assert T>=V>=0
        U=float(x[keep].sum());L=F-U
        C=float(inc(n[keep]/T,m).sum()) if T>0 and S else 0.
        frac=V/T if T else 0.
        A=float(S*inc(1/S,m)) if S else 0.
        B=float(S*inc(frac/S,m)) if S else 0.
        H=A-B;E=B-C;P=C-U
        assert min(H,E,P)>=-1e-10
        assert C<=B+1e-10<=A+2e-10
        z.update({f"C{k}":C,f"L{k}":L,f"P{k}":P,f"U{k}":U,f"S{k}":float(S),f"A{k}":A,f"B{k}":B,f"H{k}":H,f"E{k}":E,f"empty{k}":float(S==0),f"tail_mass{k}":T/N,f"named_tail_mass{k}":V/N})
    ident(z);return z
def test():
    v=measure(np.array([80,20,10,5]),np.array([1,1,1,0],bool),115,20)
    assert v["C3"]==0 and v["C5"]==0 and v["H1"]>0 and v["E1"]>0
    v=measure(np.array([8,8,8,8,8,8]),np.ones(6,bool),48,20)
    assert abs(v["E1"])<1e-12 and v["C5"]==1 and v["A5"]==1
    v=measure(np.array([1,2]),np.ones(2,bool),3,20)
    assert v["C3"]==0 and v["tail_mass3"]==0
test()
def score(te,y,base,full):
    x=te.assign(base=(te[y].to_numpy()-base)**2,full=(te[y].to_numpy()-full)**2).groupby("huc8")[["base","full"]].mean()
    L=x.to_numpy();mu=L.mean(0)
    if mu[0]<=1e-20:return dict(transport_status="STOP_CONSTANT"),x
    bs=L[np.random.default_rng(SEED).integers(0,len(L),size=(10000,len(L)))].mean(1)
    if (bs[:,0]<=1e-20).any():return dict(transport_status="STOP_BOOTSTRAP_ZERO_BASE",gain=float(100*(1-mu[1]/mu[0]))),x
    gain=100*(1-bs[:,1]/bs[:,0])
    return dict(transport_status="FIT",gain=float(100*(1-mu[1]/mu[0])),ci95=np.quantile(gain,[.025,.975]).tolist(),ci99_1667=np.quantile(gain,[.05/12,1-.05/12]).tolist()),x
results=[];audit=[];loss=[]
for m in [10,20,50]:
    vals=[dict(source_cycle=era,source_UID=uid,**measure(n,valid,N,m)) for era,uid,n,valid,N,_ in groups]
    z=q.merge(pd.DataFrame(vals),on=KEY,validate="one_to_one");assert len(z)==2209;ident(z)
    ends=[k for k in vals[0] if k not in KEY]
    for era in eras:
        te=z[z.source_cycle.eq(era)].copy();target=set(panel.loc[panel.source_cycle.eq(era),"huc8"])
        tr=z[(~z.source_cycle.eq(era))&(~z.huc8.isin(target))].copy()
        assert not set(tr.huc8)&target
        assert len(te)==dict(zip(eras,[476,957,776]))[era]
        gate=len(te)>=250 and te.huc8.nunique()>=150 and te.state.nunique()>=20 and len(tr)>=300 and tr.huc8.nunique()>=200 and tr.state.nunique()>=15
        audit.append(dict(m=m,era=era,eligible=len(te),excluded=0,huc8=int(te.huc8.nunique()),states=int(te.state.nunique()),train_n=len(tr),train_huc8=int(tr.huc8.nunique()),train_states=int(tr.state.nunique()),gate=bool(gate),empty={str(k):int(te[f"empty{k}"].sum()) for k in KS},mean_named_tail_mass5=float(te.named_tail_mass5.mean()),mean_tail_mass5=float(te.tail_mass5.mean())))
        if not gate:continue
        beta={};bp={};fp={}
        for k in ends:
            if np.ptp(te[k].to_numpy())<1e-14:
                # Constant outcome: exact zero slope only for the identity check, no inferential estimate.
                s=dict(slope_status="STOP_CONSTANT");beta[k]=0.
            else:
                s=a["slope"](te,k);s["slope_status"]="FIT";beta[k]=s["beta"]
            b=a["fit"](tr,te,k,BASE);f=a["fit"](tr,te,k,BASE+NP)
            bp[k]=b;fp[k]=f
            r,L=score(te,k,b,f)
            if m==20 and k=="C1":
                old=next(v for v in p["results"] if v["mode"]=="m20_replacement" and v["era"]==era and v["endpoint"]=="remaining")
                np.testing.assert_allclose([s["beta"],r["gain"]],[old["beta"],old["gain"]],atol=1e-8,rtol=0)
            results.append(dict(m=m,era=era,endpoint=k,mean=float(te[k].mean()),**s,**r))
            for h,row in L.iterrows():loss.append(dict(m=m,era=era,endpoint=k,huc8=str(h),base=float(row.base),full=float(row.full)))
        ident(beta);ident(bp);ident(fp)
    primary=[r for r in results if r["m"]==m and r["endpoint"] in ["C3","C5"]]
    if len(primary)==6 and all(r["slope_status"]=="FIT" for r in primary):
        for r,adj in zip(primary,multipletests([r["p"] for r in primary],method="holm")[1]):
            r["holm_p"]=float(adj);r["supported"]=bool(r["beta"]<0 and adj<.05 and r["transport_status"]=="FIT" and r["ci99_1667"][0]>0)
primary=[r for r in results if r["m"]==20 and r["endpoint"] in ["C3","C5"]]
rec=dict(status="COMPLETE" if len(primary)==6 else "STOP_SUPPORT",joint=len(primary)==6 and all(r.get("supported",False) for r in primary),prior215_replay=True,source_count_hashes=a["new"]["source_original_publisher_count_SHA256"],audit=audit,results=results,limits="All-support recorded lab counts; hypothetical draws and uniform-support Jensen accounting; not field abundance, causal wastewater or actual population loss.")
(OUT/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
for name,tab in [("results",results),("huc8_losses",loss),("support",audit)]:pd.DataFrame(tab).to_csv(OUT/(name+".csv"),index=False)
print("AUDIT",json.dumps(audit,allow_nan=False),flush=True)
print("RESULTS",json.dumps([r for r in results if r["m"]==20 and r["endpoint"] in ["F","C1","C3","C5","U5","P5","A5","H5","E5","S5","empty5","tail_mass5","named_tail_mass5"] or r["endpoint"] in ["C3","C5"]],allow_nan=False),flush=True)
print("FINAL_STATUS",rec["status"],rec["joint"],flush=True)
