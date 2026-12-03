#!/usr/bin/env python3
"""Outcome-blind, same-year matched common-support diagnostic."""
import argparse,hashlib,importlib.util,json,pathlib
import numpy as np,pandas as pd
from scipy.optimize import linear_sum_assignment
ROOT=pathlib.Path(__file__).resolve().parents[2]
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
P=ROOT/"analysis/20261203_chempop_edf_remaining_count/fit.py"
assert blob(P.read_bytes())=="1cc9e33017fd89e4d7a45d2b7eb9bb8bc9ef9adf"
s=importlib.util.spec_from_file_location("prior213",P);prev=importlib.util.module_from_spec(s);s.loader.exec_module(prev)
p=prev.p;KEY=p.KEY;BASE=p.BASE;CHEM=p.CHEM;SEED=20261204
Y=["named_total","current_max","current_remainder","log_named_total","log_current_max","log_current_remainder","ratio_current_remainder","rare50","top_share"]
def scale(X,w):
    mu=np.average(X,axis=0,weights=w);sd=np.sqrt(np.average((X-mu)**2,axis=0,weights=w))
    sd[sd<1e-12]=1.
    return (X-mu)/sd
def check_identity(X):
    k={v:i for i,v in enumerate(Y)}
    np.testing.assert_allclose(X[...,k["named_total"]],X[...,k["current_max"]]+X[...,k["current_remainder"]],atol=1e-8,rtol=1e-12)
    np.testing.assert_allclose(X[...,k["ratio_current_remainder"]],X[...,k["log_current_remainder"]]-X[...,k["log_named_total"]],atol=1e-9,rtol=0)
def assignment(cost):
    nh,nl=cost.shape
    if not nh or not nl:return []
    C=np.column_stack([np.where(np.isfinite(cost),cost,1e9),np.full((nh,nh),1000.)])
    i,j=linear_sum_assignment(C)
    out=[(int(a),int(b)) for a,b in zip(i,j) if b<nl and np.isfinite(cost[a,b])]
    assert len({a for a,b in out})==len({b for a,b in out})==len(out)
    assert all(cost[a,b]<=.9+1e-12 for a,b in out)
    return out
def selftest():
    c=np.array([[.1,.2],[.2,np.inf]]);assert set(assignment(c))=={(0,1),(1,0)}
    c=np.array([[np.inf,.3],[np.inf,np.inf]]);assert assignment(c)==[(0,1)]
def match(g,exposure,calipers):
    g=g.sort_values(["site","year"],kind="stable").reset_index(drop=True)
    assert not g.duplicated(["site","year"]).any()
    w=1/g.site.map(g.site.value_counts()).to_numpy(float)
    background=[k for k in BASE if k not in ["year","edf_log1p"]]+["log_samples"]
    X=scale(g[background+CHEM+["edf_log1p"]].to_numpy(float),w)
    n=len(background);chem=X[:,n:n+3];edf=X[:,-1]
    v=edf if exposure=="EDF" else scale(chem.mean(1)[:,None],w).ravel()
    K=np.column_stack([X[:,:n],chem if exposure=="EDF" else edf]);names=background+(CHEM if exposure=="EDF" else ["edf_log1p"])
    site_mean=pd.Series(v).groupby(g.site).mean()
    med=float(site_mean.median())
    hi=sorted(site_mean[site_mean>med].index);lo=sorted(site_mean[site_mean<=med].index)
    rows={k:x.index.to_numpy() for k,x in g.groupby("site",sort=True)}
    years=g.year.to_numpy();a,b,rms=calipers;cost=np.full((len(hi),len(lo)),np.inf);cand={}
    for h,sh in enumerate(hi):
        for l,sl in enumerate(lo):
            best=None
            for i in rows[sh]:
                for j in rows[sl]:
                    if years[i]!=years[j] or v[i]-v[j]<.5:continue
                    diff=K[i]-K[j]
                    dist=float(np.sqrt(np.mean(diff**2)))
                    if np.max(np.abs(diff[:n]))>b or np.max(np.abs(diff[n:]))>a or dist>rms:continue
                    item=(dist,int(years[i]),int(i),int(j))
                    if best is None or item<best:best=item
            if best is not None:cost[h,l]=best[0];cand[h,l]=best
    pairs=assignment(cost);out=[]
    for h,l in pairs:
        c,year,i,j=cand[h,l]
        row=dict(region=str(g.region.iloc[0]),year=year,high_site=str(hi[h]),low_site=str(lo[l]),distance=c,exposure_gap=float(v[i]-v[j]),
                 high_edf=float(g.edf_log1p.iloc[i]),low_edf=float(g.edf_log1p.iloc[j]))
        row.update({"balance_"+k:float(x) for k,x in zip(names,K[i]-K[j])})
        row.update({k:float(g[k].iloc[i]-g[k].iloc[j]) for k in Y});out.append(row)
    q=pd.DataFrame(out);audit=dict(region=str(g.region.iloc[0]),high_sites=len(hi),low_sites=len(lo),candidate_edges=len(cand),pairs=len(q),median_exposure=med)
    return q,audit,names
def summarize(F,names):
    regs=sorted(F.region.unique()) if len(F) else []
    counts=F.region.value_counts().to_dict() if len(F) else {}
    included=[r for r in regs if counts[r]>=5]
    D=F[F.region.isin(included)].copy() if len(F) else F
    audit=dict(matched_pairs=len(F),included_pairs=len(D),included_regions=included,counts={str(k):int(v) for k,v in counts.items()})
    if not len(D):
        audit.update(gate=False,status="STOP_MATCH_SUPPORT");return audit,[]
    cols=["balance_"+k for k in names]
    B=D.groupby("region")[cols].mean();pooled=B.mean(0)
    gate_support=len(D)>=40 and len(included)>=4
    gate_balance=float(np.max(np.abs(pooled)))<=.20 and float(np.max(np.abs(B.to_numpy())))<=.50
    audit.update(gate=bool(gate_support and gate_balance),status="FIT" if gate_support and gate_balance else "STOP_MATCH_SUPPORT" if not gate_support else "STOP_BALANCE",
         pooled_balance={k:float(v) for k,v in pooled.items()},region_balance={str(k):{a:float(b) for a,b in v.items()} for k,v in B.to_dict(orient="index").items()},
         max_abs_pooled=float(np.max(np.abs(pooled))),max_abs_region=float(np.max(np.abs(B.to_numpy()))),region_equal_gap=float(D.groupby("region").exposure_gap.mean().mean()))
    X=D[Y].to_numpy(float);check_identity(X)
    blocks=[D.loc[D.region==r,Y].to_numpy(float) for r in included]
    observed=np.array([a.mean(0) for a in blocks]);point=observed.mean(0)
    rng=np.random.default_rng(SEED)
    bs=np.array([a[rng.integers(0,len(a),(10000,len(a)))].mean(1) for a in blocks]).mean(0)
    check_identity(bs)
    rb=observed[rng.integers(0,len(observed),(10000,len(observed)))].mean(1)
    results=[]
    for j,k in enumerate(Y):
        v=dict(endpoint=k,estimate=float(point[j]),negative_regions=int((observed[:,j]<0).sum()),region_means={r:float(observed[h,j]) for h,r in enumerate(included)})
        if audit["gate"]:
            v.update(ci95=np.quantile(bs[:,j],[.025,.975]).tolist(),ci97_5=np.quantile(bs[:,j],[.0125,.9875]).tolist(),
                region_boot_ci95=np.quantile(rb[:,j],[.025,.975]).tolist(),leave_region_out=[float(np.delete(observed[:,j],h).mean()) for h in range(len(observed))])
        results.append(v)
    return audit,results
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);selftest();p.test()
    d,ag,M,raw,log,scores,orders,wrapper,hashes=p.p.p.load(work)
    assert (len(d),len(ag),ag.site_region_id.nunique())==(1152,700,279)
    mask=M.columns.to_numpy(str)!="__UNKNOWN_FAMILY_COUNT__";A=M.to_numpy(float)[:,mask];N=M.sum(1).to_numpy(float);assert A.shape[1]==153
    T=A.sum(1);mx=A.max(1);R=T-mx
    Q=p.inclusion(A,N,50).sum(1);np.testing.assert_allclose(Q,d.rare50,atol=1e-10,rtol=0)
    np.testing.assert_allclose(mx/T,d.top_share,atol=1e-12,rtol=0)
    regs=sorted(k for k,v in d.groupby("region").site_region_id.nunique().items() if v>=10);assert len(regs)==6
    ids=np.flatnonzero(d.region.isin(regs).to_numpy());assert len(ids)==1147
    z=pd.DataFrame(dict(named_total=T[ids],current_max=mx[ids],current_remainder=R[ids],
         log_named_total=np.log1p(T[ids]),log_current_max=np.log1p(mx[ids]),log_current_remainder=np.log1p(R[ids]),
         ratio_current_remainder=np.log1p(R[ids])-np.log1p(T[ids]),rare50=Q[ids],top_share=mx[ids]/T[ids]))
    check_identity(z[Y].to_numpy())
    a=p.agg(d,z,ids);assert (len(a),a.site_region_id.nunique())==(695,274)
    # Exact source-pinned PR213 all cohort, named-count gain and training signs.
    old=[]
    for r in regs:
        te=np.flatnonzero(a.region.eq(r));tr=np.flatnonzero((~a.region.eq(r)&~a.site.isin(a.site.iloc[te])).to_numpy())
        X=a[BASE].to_numpy(float);w=BASE.index("edf_log1p");B=np.column_stack([np.delete(X,w,axis=1),a[CHEM].to_numpy(float)])
        names=["log_named_total","log_current_remainder"];V=a[names].to_numpy(float);sites=a.site_region_id.to_numpy()
        u,_=p.predict(B,V,tr,te,sites);v,c=p.predict(np.column_stack([B,X[:,w]]),V,tr,te,sites)
        loss=lambda Z:pd.DataFrame(Z,columns=names).assign(site=sites[te]).groupby("site").mean().mean()
        x=loss((V[te]-u)**2);y=loss((V[te]-v)**2)
        for j,k in enumerate(names):old.append(dict(endpoint=k,region=r,base=float(x[k]),full=float(y[k]),coef=float(c[j])))
    L=pd.DataFrame(old);replay={k:p.summary(g) for k,g in L.groupby("endpoint")}
    for k,exp in [("log_named_total",2.8567867147407666),("log_current_remainder",2.793947103441985)]:
        np.testing.assert_allclose(replay[k]["gain"],exp,atol=1e-8,rtol=0);assert replay[k]["negative_regions"]==6
    counts=d.iloc[ids].groupby(KEY,sort=True).size().rename("n_samples").reset_index();a=a.merge(counts,on=KEY,validate="one_to_one");a["log_samples"]=np.log1p(a.n_samples)
    a["site"]=a.site.astype(str)
    multi=a.groupby("site").region.nunique();bad=multi[multi>1].index
    a=a[~a.site.isin(bad)].copy()
    audit=[];pairs=[];results=[]
    for exposure in ["EDF","chemistry"]:
        for mode,cal in [("strict",(.75,1.25,.75)),("relaxed",(1.,1.5,.9))]:
            F=[];support=[];names=None
            for r,g in a.groupby("region",sort=True):
                q,u,n=match(g,exposure,cal)
                if names is None:names=n
                assert names==n
                F.append(q);support.append(u)
            F=pd.concat(F,ignore_index=True)
            if len(F):assert len(set(F.high_site)|set(F.low_site))==2*len(F)
            s,res=summarize(F,names);s.update(exposure=exposure,mode=mode,regional_support=support);audit.append(s)
            if len(F):pairs.append(F.assign(exposure=exposure,mode=mode))
            for row in res:
                row.update(exposure=exposure,mode=mode,gate=s["gate"])
                if exposure=="EDF" and mode=="strict" and row["endpoint"] in ["log_named_total","log_current_remainder"]:
                    row["supported"]=bool(s["gate"] and row["estimate"]<0 and row["ci97_5"][1]<0 and row["negative_regions"]>=max(4,len(s["included_regions"])-1))
                results.append(row)
    prim=[x for x in results if "supported" in x]
    strict=next(x for x in audit if x["exposure"]=="EDF" and x["mode"]=="strict")
    rec=dict(status=strict["status"],joint=len(prim)==2 and all(x["supported"] for x in prim),prior213_replay=replay,
        excluded_multiregion_site_ids=len(bad),source_wrapper=wrapper,source_35_members=hashes,audit=audit,results=results,
        limits="Same source, conditional matched contrasts; no area-standardized density, true exposure or causal sewage attribution. Balance gates fixed.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(results).to_csv(out/"results.csv",index=False)
    # No raw source counts or original physical-site identifiers exported.
    if pairs:
        q=pd.concat(pairs,ignore_index=True).drop(columns=["high_site","low_site"])
        q.to_csv(out/"matched_differences.csv",index=False)
    print("REPLAY",json.dumps(replay),flush=True)
    print("AUDIT",json.dumps(audit,allow_nan=False),flush=True)
    print("RESULTS",json.dumps(results,allow_nan=False),flush=True)
    print("FINAL_STATUS",rec["status"],rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
