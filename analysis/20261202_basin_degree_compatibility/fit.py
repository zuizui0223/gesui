#!/usr/bin/env python3
"""Exact degree-adjusted expected-link decomposition; macro scale, not feeding."""
import argparse,hashlib,importlib.util,json,pathlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
PARENT=ROOT/"analysis/20261202_basin_host_concentration/fit.py"
spec=importlib.util.spec_from_file_location("prior",PARENT);p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p)
assert p.blob(PARENT.read_bytes())=="dc75653e07a5a59df30b5afdef6f85e87d3d968b"
COMP=["butterfly_mass","plant_mass","butterfly_degree","plant_degree","alignment"]
E="EQR_original_site_equal_basin_period_mean"

def decompose(B,P,A):
    d=A.sum(1);k=A.sum(0);edges=A.sum();assert edges>0
    Q=np.outer(d,k)/edges
    np.testing.assert_allclose(Q.sum(0),k,atol=1e-12,rtol=0)
    np.testing.assert_allclose(Q.sum(1),d,atol=1e-12,rtol=0)
    sb=B.sum(1);sp=P.sum(1);bd=B@d;pdg=P@k
    L=((B@A)*P).sum(1);ref=bd*pdg/edges
    np.testing.assert_allclose(ref,((B@Q)*P).sum(1),atol=1e-10,rtol=0)
    valid=(L>0)&(ref>0)&(sb>0)&(sp>0)
    z=np.full((len(B),5),np.nan)
    z[valid]=np.column_stack([np.log(sb[valid]),np.log(sp[valid]),np.log(bd[valid]/sb[valid]),np.log(pdg[valid]/sp[valid]),np.log(L[valid]/ref[valid])])
    a=pd.DataFrame(z,columns=COMP)
    a["log_links"]=np.nan;a.loc[valid,"log_links"]=np.log(L[valid])
    a["log_reference"]=np.nan;a.loc[valid,"log_reference"]=np.log(ref[valid])
    a["equal_degree_alignment"]=a.log_links-a.butterfly_mass-a.plant_mass-np.log(edges/(A.shape[0]*A.shape[1]))
    a["links"]=L;a["reference"]=ref
    np.testing.assert_allclose(a.loc[valid,"log_links"],z[valid].sum(1)-np.log(edges),atol=1e-12,rtol=0)
    return a,dict(edges=int(edges),max_degree_reference=float(Q.max()),n_reference_entries_gt1=int((Q>1).sum()),valid=int(valid.sum()))
def test():
    A=np.array([[1.,0.],[0.,1.]])
    B=np.array([[.9,.1],[.9,.1]]);P=np.array([[.9,.1],[.1,.9]])
    a,_=decompose(B,P,A);assert a.alignment.iloc[0]>0>a.alignment.iloc[1]
    a,_=decompose(B,P,np.ones((2,2)));np.testing.assert_allclose(a.alignment,0,atol=1e-12)
    p.test()
def model(y,x,v,ids,h,fold,cats):
    losses=[];coef=[];err=[]
    assert np.isfinite(y[ids]).all() and np.isfinite(x[ids]).all() and np.isfinite(v[ids]).all()
    for f in sorted(set(fold[ids])):
        tr=ids[fold[ids]!=f];te=ids[fold[ids]==f]
        assert not set(h[tr])&set(h[te]) and len(set(h[tr]))>=15
        b,_,e0=p.predict(tr,te,y,x,cats,h);a,c,e1=p.predict(tr,te,y,np.column_stack([x,v]),cats,h)
        coef.append(c);err.extend([e0,e1])
        for g in sorted(set(h[te])):
            j=h[te]==g;losses.append((g,float(np.mean((y[te][j]-b[j])**2)),float(np.mean((y[te][j]-a[j])**2))))
    L=pd.DataFrame(losses,columns=["h6","mse0","mse1"]).sort_values("h6")
    assert not L.h6.duplicated().any()
    m=L[["mse0","mse1"]].to_numpy();a,b=m.mean(0)
    if a<1e-20:return dict(status="STOP_CONSTANT",coefs=coef),L
    idx=np.random.default_rng(20261202).integers(0,len(m),(10000,len(m)));v=m[idx].mean(1)
    gain=100*(1-v[:,1]/v[:,0])
    r=dict(status="FIT",n=len(ids),H6=len(L),gain=float(100*(1-b/a)),ci95=np.quantile(gain,[.025,.975]).tolist(),
       ci97_5=np.quantile(gain,[.0125,.9875]).tolist(),coefs=coef,negative_folds=int(sum(c<0 for c in coef)),
       max_solver_error=max(err),mse0=float(a),mse1=float(b))
    return r,L

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test();e=p.replay(work)
    capture=[];old=p.metrics
    def wrapped(B,P,A):
        capture.append((B.copy(),P.copy(),A.copy()));return old(B,P,A)
    p.metrics=wrapped
    try:M,src=p.graphs(work,e)
    finally:p.metrics=old
    assert list(M)==["old","clarke","original1565"] and len(capture)==3
    data={};info={}
    for cat,(B,P,A) in zip(M,capture):
        data[cat],info[cat]=decompose(B,P,A)
        np.testing.assert_allclose(data[cat].links,M[cat].links,atol=1e-10,rtol=0)
    assert src["host_union"]==824 and src["common_consumers"]==94
    d=e["d"];K=e["K"];a=d.index[d.period=="2017-2019"];b=d.index[d.period=="2020-2022"]
    ab=d.loc[a,["h"]].assign(a=a).merge(d.loc[b,["h"]].assign(b=b),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    h=q0.h6.to_numpy();assert q0.h.equals(q1.h) and q0.h6.equals(q1.h6)
    quality=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert (int(quality.sum()),len(set(h[quality])),len(set(h)))==(173,77,89)
    hg=sorted(set(h[quality]),key=lambda s:(p.hsh(s),s));gall=hg+sorted(set(h)-set(hg),key=lambda s:(p.hsh(s),s))
    fmap={g:i%5 for i,g in enumerate(gall)};fold=q0.h6.map(fmap).to_numpy()
    for cat in M:
        assert data[cat].iloc[np.r_[early,late]][COMP+["log_links","log_reference"]].notna().all().all()
    replay={}
    for cat,exp in [("old",[-6.090820026398869,5.339425236623985]),("clarke",[-.13489846311176557,6.777057556451416])]:
        got=[]
        for name in ["plant_amp","log_links"]:
            r,_=p.model(name,cat,"quality","forward",np.flatnonzero(quality),early,late,M[cat],q0,q1,K,fold);got.append(r["gain"])
        np.testing.assert_allclose(got,exp,atol=1e-8,rtol=0);replay[cat]=got
    results=[];losses=[];qa=[]
    Z0=q0[K].to_numpy(float);Z1=q1[K].to_numpy(float)
    e0=q0[E].to_numpy(float);e1=q1[E].to_numpy(float)
    C0=(q0.country_holdout+"::"+q0.method.replace("","__UNKNOWN__")).to_numpy()
    C1=(q1.country_holdout+"::"+q1.method.replace("","__UNKNOWN__")).to_numpy()
    for cohort,mask in [("quality",quality),("all",np.ones(len(h),bool))]:
        ids=np.flatnonzero(mask)
        for cat,z in data.items():
            x0=z.iloc[early][COMP].to_numpy();x1=z.iloc[late][COMP].to_numpy()
            for mode in ["forward","reverse","delta"]:
                if mode=="forward":X=np.column_stack([Z0,x0]);v=e0;C=C0;Y=z.iloc[late].reset_index(drop=True)
                elif mode=="reverse":X=np.column_stack([Z1,x1]);v=e1;C=C1;Y=z.iloc[early].reset_index(drop=True)
                else:X=np.column_stack([Z0,x0,Z1-Z0]);v=e1-e0;C=C0;Y=z.iloc[late].reset_index(drop=True)-z.iloc[early].reset_index(drop=True)
                by={}
                for endpoint in COMP+["log_links","log_reference","equal_degree_alignment"]:
                    r,L=model(Y[endpoint].to_numpy(float),X,v,ids,h,fold,C)
                    r.update(cohort=cohort,catalogue=cat,mode=mode,endpoint=endpoint);results.append(r);by[endpoint]=r
                    losses.append(L.assign(cohort=cohort,catalogue=cat,mode=mode,endpoint=endpoint))
                np.testing.assert_allclose(by["log_links"]["coefs"],np.sum([by[k]["coefs"] for k in COMP],0),atol=1e-10,rtol=0)
                np.testing.assert_allclose(by["log_reference"]["coefs"],np.sum([by[k]["coefs"] for k in COMP[:-1]],0),atol=1e-10,rtol=0)
                qa.append(dict(cohort=cohort,catalogue=cat,mode=mode,coefficient_identity=True))
            # Contemporaneous R, conditional on both masses and degree terms.
            j=np.r_[early[ids],late[ids]];D=d.iloc[j].reset_index(drop=True);Y=z.iloc[j].reset_index(drop=True)
            X=np.column_stack([D[K].to_numpy(float),Y[COMP[:-1]].to_numpy(),(D.period=="2020-2022").astype(float)])
            g=D.h6.to_numpy();f=D.h6.map(fmap).to_numpy();c=(D.country_holdout+"::"+D.method.replace("","__UNKNOWN__")).to_numpy()
            r,L=model(Y.alignment.to_numpy(),X,D[E].to_numpy(float),np.arange(len(D)),g,f,c)
            r.update(cohort=cohort,catalogue=cat,mode="spatial",endpoint="alignment");results.append(r);losses.append(L.assign(cohort=cohort,catalogue=cat,mode="spatial",endpoint="alignment"))
            # Same forward R endpoint; W and EQR marginal and conditional increments.
            assert "W" in K
            noW=q0[[k for k in K if k!="W"]].to_numpy(float);X=np.column_stack([noW,x0]);w=q0.W.to_numpy(float);y=x1[:,-1]
            for name,x,v in [("W",X,w),("EQR",X,e0),("EQR_after_W",np.column_stack([X,w]),e0),("W_after_EQR",np.column_stack([X,e0]),w)]:
                r,L=model(y,x,v,ids,h,fold,C0)
                r.update(cohort=cohort,catalogue=cat,mode=name,endpoint="alignment");results.append(r)
                losses.append(L.assign(cohort=cohort,catalogue=cat,mode=name,endpoint="alignment"))
    primary=[r for r in results if r["cohort"]=="quality" and r["catalogue"] in ("old","clarke") and r["mode"]=="forward" and r["endpoint"]=="alignment"]
    assert len(primary)==2
    for r in primary:r["supported"]=bool(r["status"]=="FIT" and r["ci97_5"][0]>0 and r["negative_folds"]==5)
    rec=dict(status="COMPLETE",joint=all(r["supported"] for r in primary),source=src,graph_audit=info,prior200_replay=replay,coefficient_QA=qa,results=results,
       limitations="Degree-only expected edge-multiplicity benchmark; no actual feeding, causal wastewater, or prospective prediction.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(results).to_csv(out/"results.csv",index=False)
    pd.concat(losses,ignore_index=True).to_csv(out/"losses.csv",index=False)
    for cat,z in data.items():pd.concat([d[["h","h6","period"]].reset_index(drop=True),z],axis=1).to_csv(out/(cat+"_decomposition.csv"),index=False)
    print("SOURCE",json.dumps(dict(source=src,graph_audit=info,prior200=replay)),flush=True)
    print("RESULTS",json.dumps(results,allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
