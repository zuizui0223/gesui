#!/usr/bin/env python3
"""Fixed-rank host access from source-backed GBIF records and compatibility catalogs."""
import argparse,importlib.util,json,pathlib
import numpy as np,pandas as pd
from scipy.stats import hypergeom
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261202_basin_affinity_normalization/fit.py"
sp=importlib.util.spec_from_file_location("prior208",P);v=importlib.util.module_from_spec(sp);sp.loader.exec_module(v)
p=v.p;h=v.h;q=v.q
assert p.blob(P.read_bytes())=="04ad27ad0ce139e5241a4705e10f2429b8a1e8d1"
SEED=20261204
QA={"max_library_sf_abs_error":0.0}
def inc(n,N,m):
    n=np.asarray(n,dtype=np.int64);N=np.asarray(N,dtype=np.int64)
    assert np.all(N>=m) and np.all(n>=0) and np.all(n<=N)
    # The exact product formula is the primary numerical evaluator. Use log1p/expm1
    # to avoid cancellation in rare events; compare a long-double integer-factor
    # product independently and the library SF at its empirically adequate precision.
    shape=np.broadcast_shapes(n.shape,N.shape)
    lp=np.zeros(shape,float);prod=np.ones(shape,np.longdouble)
    for i in range(m):
        den=N-i
        with np.errstate(divide="ignore"):
            lp+=np.log1p(-np.minimum(1.,n/den))
        prod*=np.maximum(0,den-n).astype(np.longdouble)/den.astype(np.longdouble)
    z=-np.expm1(lp)
    np.testing.assert_allclose(z,np.asarray(1-prod,float),atol=2e-13,rtol=0)
    sf=hypergeom.sf(0,N,n,m)
    err=float(np.max(np.abs(z-sf)))
    QA["max_library_sf_abs_error"]=max(QA["max_library_sf_abs_error"],err)
    np.testing.assert_allclose(z,sf,atol=1e-8,rtol=0)
    return z
def head(X,k):
    order=np.argsort(-X,axis=1,kind="stable")
    out=np.zeros_like(X,dtype=bool)
    ix=order[:,:k];r=np.arange(len(X))[:,None]
    out[r,ix]=X[r,ix]>0
    assert np.all(out.sum(1)==np.minimum(k,(X>0).sum(1)))
    return out
def measure(B,X,N,A,H,m,raw=False):
    # H is frozen at the early-period record rank. Host sets for each butterfly are disjoint.
    w=B/B.sum(1)[:,None];assert np.isfinite(w).all()
    hn=(X*H)@A.T;tn=(X*~H)@A.T;assert np.all(hn+tn==X@A.T)
    if raw:a,b,c=[(z>0).astype(float) for z in (hn,tn,hn+tn)]
    else:a,b,c=[inc(z,N[:,None],m) for z in (hn,tn,hn+tn)]
    hi=.5*(a+c-b);ti=.5*(b+c-a)
    for z in [hi,ti,c-a,c-b]:assert np.min(z)>=-1e-12
    np.testing.assert_allclose(hi+ti,c,atol=1e-12,rtol=0)
    wt=lambda z:(w*z).sum(1)
    z=pd.DataFrame(dict(full=wt(c),head=wt(hi),tail=wt(ti),tail_minus_head=wt(ti-hi),
      head_only=wt(a),tail_only=wt(b),tail_exclusive=wt(c-a),head_exclusive=wt(c-b),
      head_record_fraction=(X*H).sum(1)/N,tail_record_fraction=(X*~H).sum(1)/N,
      head_label_count=((X>0)*H).sum(1),tail_label_count=((X>0)*~H).sum(1),
      consumer_weight_sum=B.sum(1)))
    ident(z)
    return z
def ident(z):
    np.testing.assert_allclose(z["full"],z["head"]+z["tail"],atol=1e-11,rtol=0)
    np.testing.assert_allclose(z["tail_minus_head"],z["tail"]-z["head"],atol=1e-11,rtol=0)
    np.testing.assert_allclose(z["full"],z["head_only"]+z["tail_exclusive"],atol=1e-11,rtol=0)
    np.testing.assert_allclose(z["full"],z["tail_only"]+z["head_exclusive"],atol=1e-11,rtol=0)
def test():
    v.test()
    B=np.ones((2,2));X=np.array([[60,30,10],[60,0,40]]);A=np.array([[1,1,0],[0,0,1]])
    H=head(X,1);z=measure(B,X,np.array([100,100]),A,H,20)
    assert np.all(z["full"]<=1+1e-12)
    assert z["tail"].iloc[1]>0
    Z=measure(B,np.array([[60,0,0],[50,0,0]]),np.array([100,100]),A,H,20)
    assert np.all(Z["tail"]==0)
def summarize(D,nodes):
    z=D.assign(h6=nodes).groupby("h6").mean()
    X=z.to_numpy(float);means=X.mean(0)
    ids=np.random.default_rng(SEED).integers(0,len(X),(10000,len(X)))
    bs=X[ids].mean(1)
    ident({k:means[j] for j,k in enumerate(z.columns)})
    return [dict(endpoint=k,estimate=float(means[j]),ci95=np.quantile(bs[:,j],[.025,.975]).tolist(),ci98_75=np.quantile(bs[:,j],[.00625,.99375]).tolist(),h6=len(z)) for j,k in enumerate(z.columns)]
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test();e=p.replay(work);cap=[];old=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return old(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=old
    assert list(M)==["old","clarke","original1565"] and src["host_union"]==824 and src["common_consumers"]==94
    BR,PR=q.raw_arrays(work,e,cap);d=e["d"]
    a=d.index[d.period=="2017-2019"];b=d.index[d.period=="2020-2022"]
    ab=d.loc[a,["h"]].assign(a=a).merge(d.loc[b,["h"]].assign(b=b),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();qual=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert q0.h.equals(q1.h) and q0.h6.equals(q1.h6)
    assert (int(qual.sum()),len(set(nodes[qual])),len(set(nodes)))==(173,77,89)
    hg=sorted(set(nodes[qual]),key=lambda x:(p.hsh(x),x));gall=hg+sorted(set(nodes)-set(hg),key=lambda x:(p.hsh(x),x))
    fold=q0.h6.map({g:i%5 for i,g in enumerate(gall)}).to_numpy()
    ids=np.flatnonzero(qual);i,j,keys,Q,_=h.paired(q0,q1,ids,fold,e["K"])
    assert len(i)==5917 and len(Q)==614
    gold={"old":[-.034485537752268355,-.023013596973116755,-.0015819374087099],"clarke":[-.02737058351012562,-.03902461223135143,-.0013073085341010204]}
    for cat,(B,P,A) in zip(list(M)[:2],cap[:2]):
        z=v.four(B[early],B[late],P[early],P[late],A,i,j,True)
        G=pd.concat([keys,z],axis=1).groupby(["country","a","b"],sort=True).mean()
        np.testing.assert_allclose(G[["plant_D","plant_S","plant_sharing"]].mean(),gold[cat],atol=1e-11,rtol=0)
    NB=np.asarray(e["NB"]);NP=np.asarray(e["NP"]);assert NB.min()>=20 and NP.min()>=50
    for B,P,A in cap[:2]:
        np.testing.assert_allclose(B,inc(BR,NB[:,None],20),atol=1e-12,rtol=0)
        np.testing.assert_allclose(P,inc(PR,NP[:,None],50),atol=1e-12,rtol=0)
    X0=PR[early];X1=PR[late];results=[];losses=[];forecasts=[];tables=[]
    K=e["K"];E=h.E
    Z0=q0[[k for k in K if k!="W"]].to_numpy(float)
    Z1=q1[[k for k in K if k!="W"]].to_numpy(float)
    c0=(q0.country_holdout+"::"+q0.method.replace("","__UNKNOWN__")).to_numpy()
    c1=(q1.country_holdout+"::"+q1.method.replace("","__UNKNOWN__")).to_numpy()
    W0=q0.W.to_numpy(float);E0=q0[E].to_numpy(float);E1=q1[E].to_numpy(float)
    for mode,mb,mp,k,fixed,raw in [("primary",20,50,5,"early",False),("rare10_25",10,25,5,"early",False),("rank1",20,50,1,"early",False),("rank3",20,50,3,"early",False),("rank10",20,50,10,"early",False),("late_consumers",20,50,5,"late",False),("binary_hosts",20,50,5,"early",True)]:
        H=head(X0,k)
        bx=early if fixed=="early" else late
        B=inc(BR[bx],NB[bx,None],mb)
        assert np.all(B.sum(1)>0)
        for cat,(_,_,A) in zip(list(M)[:2],cap[:2]):
            A=A.astype(np.int64)
            a=measure(B,X0,NP[early],A,H,mp,raw);b=measure(B,X1,NP[late],A,H,mp,raw);delta=b-a;ident(delta)
            if mode=="primary":
                tables.append(pd.concat([q0[["h","h6"]],a.add_prefix("early_"),b.add_prefix("late_"),delta.add_prefix("delta_")],axis=1).assign(catalogue=cat,quality=qual))
            for cohort,mask in [("quality",qual),("all",np.ones(len(qual),bool))]:
                ii=np.flatnonzero(mask)
                for z in summarize(delta.iloc[ii].reset_index(drop=True),nodes[ii]):
                    z.update(mode=mode,catalogue=cat,cohort=cohort)
                    if mode=="primary" and cohort=="quality" and z["endpoint"] in ["tail","tail_minus_head"]:
                        z["supported"]=bool(z["ci98_75"][1]<0)
                    results.append(z)
                if mode!="primary":continue
                # Late outcome conditional on early host access and original covariate roster.
                base=np.column_stack([Z0,a[["head","tail"]].to_numpy()])
                back=np.column_stack([Z1,b[["head","tail"]].to_numpy(),q1.W.to_numpy()])
                for label,x,ex,y,cats in [("W_after_EQR",np.column_stack([base,E0]),W0,b["tail"].to_numpy(),c0),
                  ("EQR_after_W",np.column_stack([base,W0]),E0,b["tail"].to_numpy(),c0),
                  ("reverse_EQR",back,E1,a["tail"].to_numpy(),c1)]:
                    r,L=h.prev.model(y,x,ex,ii,nodes,fold,cats);r.update(mode=label,catalogue=cat,cohort=cohort,endpoint="tail");forecasts.append(r)
                    losses.append(L.assign(mode=label,catalogue=cat,cohort=cohort))
    primary=[x for x in results if "supported" in x];assert len(primary)==4
    rec=dict(status="COMPLETE",joint=all(x["supported"] for x in primary),source=src,prior208_replay=True,numeric_QA=QA,results=results,forecast=forecasts,limits="GBIF host record access on fixed documented compatibility, not ecological abundance, observed feeding, true occupancy, causal sewage or field resource depletion.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(results).to_csv(out/"results.csv",index=False)
    pd.DataFrame(forecasts).to_csv(out/"forecast.csv",index=False)
    pd.concat(losses,ignore_index=True).to_csv(out/"h6_losses.csv",index=False)
    pd.concat(tables,ignore_index=True).to_csv(out/"basin_opportunities.csv",index=False)
    print("NUMERIC_QA",json.dumps(QA),flush=True)
    print("RESULTS",json.dumps([x for x in results if x["mode"]=="primary" or x["endpoint"] in ["full","tail","tail_minus_head"]],allow_nan=False),flush=True)
    print("FORECAST",json.dumps(forecasts,allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
