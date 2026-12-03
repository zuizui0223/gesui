#!/usr/bin/env python3
"""Dominance dilution vs richness of the remaining recorded assemblage."""
import argparse,hashlib,importlib.util,json,pathlib
import numpy as np,pandas as pd
from scipy.stats import hypergeom
from sklearn.linear_model import Ridge
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261202_chempop_nutrient_beta/fit.py"
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
assert blob(P.read_bytes())=="8f97278e0241bc8daa8840c296a6810e1b197a5f"
sp=importlib.util.spec_from_file_location("prior",P);p=importlib.util.module_from_spec(sp);sp.loader.exec_module(p)
KEY=p.KEY;BASE=p.p.BASE;CHEM=p.p.CHEM;SEED=20261203
END=["full","leader","remaining","penalty","remainder_full","nonleader_richness","log_nonleader_count","dominance"]
def inclusion(A,N,m,replace=False):
    assert (N>0).all() and (A>=0).all() and (A.sum(1)<=N).all()
    if replace:return 1-(1-A/N[:,None])**m
    assert (N>=m).all()
    q=hypergeom.sf(0,N[:,None],A,m)
    miss=np.ones_like(A,dtype=float)
    for j in range(m):miss*=np.maximum(0,1-A/(N[:,None]-j))
    np.testing.assert_allclose(q,1-miss,atol=5e-12,rtol=0)
    return q
def calc(A,N,m,replace=False):
    k=A.argmax(1);ix=np.arange(len(A));leader=A[ix,k];R=A.copy();R[ix,k]=0
    rem=N-leader;assert (rem>0).all() and (leader>0).all()
    q=inclusion(A,N,m,replace);c=inclusion(R,rem,m,replace).sum(1)
    l=q[ix,k];u=q.sum(1)-l;pen=c-u;F=q.sum(1)
    assert (pen>=-1e-10).all()
    np.testing.assert_allclose(F,l+c-pen,atol=1e-10,rtol=0)
    return pd.DataFrame(dict(full=F,leader=l,remaining=c,penalty=pen,remainder_full=u,nonleader_richness=(R>0).sum(1),
       log_nonleader_count=np.log1p(rem),dominance=leader/A.sum(1)))
def test():
    A=np.array([[60,20,10],[20,20,20]],float);N=np.array([100.,60.])
    z=calc(A,N,20);assert (z.penalty>0).all()
    np.testing.assert_allclose(z.full,z.leader+z.remaining-z.penalty,atol=1e-12)
    z=calc(A,N,20,True);assert (z.penalty>0).all()
    p.test()
def agg(d,z,idx):
    bc=[k for k in BASE if k!="year"]
    rows=pd.concat([d.iloc[idx][KEY+bc].reset_index(drop=True),z.reset_index(drop=True)],axis=1)
    ag=rows.groupby(KEY,sort=True,as_index=False)[bc+list(z.columns)].mean()
    c=d.iloc[idx].drop_duplicates(KEY+["sample_date"]).groupby(KEY,sort=True,as_index=False)[CHEM].mean();c[CHEM]=np.log1p(c[CHEM])
    a=ag.merge(c,on=KEY,validate="one_to_one")
    assert len(a)==len(ag);return a
def design(a,tr):
    C=a[CHEM].to_numpy(float);m=C[tr].mean(0);s=C[tr].std(0);assert (s>0).all()
    v=((C-m)/s).mean(1);v=v/v[tr].std()
    return v
def predict(X,Y,tr,te,sites):
    mu=X[tr].mean(0);sd=X[tr].std(0);sd[sd<1e-12]=1.;Z=(X-mu)/sd
    S=pd.Series(sites[tr]);w=1/S.map(S.value_counts()).to_numpy(float);w/=w.mean()
    model=Ridge(alpha=10,fit_intercept=True).fit(Z[tr],Y[tr],sample_weight=w);pred=model.predict(Z[te])
    D=np.column_stack([np.ones(len(Z)),Z]);pen=np.eye(D.shape[1])*10;pen[0,0]=0
    co=np.linalg.solve(D[tr].T@(w[:,None]*D[tr])+pen,D[tr].T@(w[:,None]*Y[tr]))
    np.testing.assert_allclose(pred,D[te]@co,atol=1e-8,rtol=0)
    return pred,co[-1]/sd[-1]
def identity(v,cols):
    ix={k:i for i,k in enumerate(cols)}
    for a,b,c,d in [("full","leader","remaining","penalty")]:
        np.testing.assert_allclose(v[...,ix[a]],v[...,ix[b]]+v[...,ix[c]]-v[...,ix[d]],atol=1e-8,rtol=0)
    np.testing.assert_allclose(v[...,ix["remainder_full"]],v[...,ix["remaining"]]-v[...,ix["penalty"]],atol=1e-8,rtol=0)
def summary(g):
    g=g.sort_values("region");M=g[["base","full"]].to_numpy();a,b=M.mean(0)
    if a<=1e-20:return dict(status="STOP_CONSTANT")
    v=M[np.random.default_rng(SEED).integers(0,len(M),(10000,len(M)))].mean(1);bs=100*(1-v[:,1]/v[:,0])
    return dict(status="FIT",gain=float(100*(1-b/a)),ci95=np.quantile(bs,[.025,.975]).tolist(),ci97_5=np.quantile(bs,[.0125,.9875]).tolist(),negative_regions=int((g.coef<0).sum()),positive_regions=int((g.coef>0).sum()),improved_regions=int((g.full<g.base).sum()),coefs=g.coef.tolist())
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test()
    d,ag,M,raw,log,scores,orders,wrapper,hashes=p.p.load(work)
    assert (len(d),len(ag),ag.site_region_id.nunique())==(1152,700,279)
    mask=M.columns.to_numpy(str)!="__UNKNOWN_FAMILY_COUNT__";A=M.to_numpy(float)[:,mask];N=M.sum(1).to_numpy(float)
    assert A.shape[1]==153;top=A.max(1);rem=N-top
    np.testing.assert_allclose(top/A.sum(1),d.top_share,atol=1e-12,rtol=0)
    np.testing.assert_allclose(inclusion(A,N,50).sum(1),d.rare50,atol=1e-10,rtol=0)
    regs=sorted(k for k,v in d.groupby("region").site_region_id.nunique().items() if v>=10);good=d.region.isin(regs).to_numpy()
    assert len(regs)==6 and (int(ag.region.isin(regs).sum()),ag.loc[ag.region.isin(regs),"site_region_id"].nunique())==(695,274)
    # Unconditional fixed-effort richness on entire original eligible frame, no leader-removal restriction.
    ix=np.flatnonzero(good);full=agg(d,pd.DataFrame(dict(rare20=inclusion(A[ix],N[ix],20).sum(1),rare50=inclusion(A[ix],N[ix],50).sum(1))),ix)
    orig={k:p.p.prev.regression(full,k) for k in ["rare20","rare50"]}
    audits=[];results=[];losses=[];support=[];means=[]
    for name,m,repl in [("m20",20,False),("m10",10,False),("m50",50,False),("m20_with_replacement",20,True)]:
        ok=good&(rem>0 if repl else rem>=m);ids=np.flatnonzero(ok)
        Z=calc(A[ids],N[ids],m,repl);identity(Z.to_numpy(),list(Z.columns))
        a=agg(d,Z,ids);reg=a.region.to_numpy();site=a.site_region_id.to_numpy();physical=a.site.to_numpy()
        gs=a.groupby("region").site_region_id.nunique().to_dict()
        # Quantify selection; no relaxed gates or outcome-based replacement.
        dropped=good&~ok
        audits.append(dict(mode=name,eligible_samples=int(ok.sum()),excluded_samples=int(dropped.sum()),siteyears=len(a),sites=int(a.site_region_id.nunique()),regions={str(k):int(v) for k,v in gs.items()},
           excluded_mean_dominance=float(d.loc[dropped,"top_share"].mean()) if dropped.any() else None,
           included_mean_dominance=float(d.loc[ok,"top_share"].mean()),
           excluded_logchem_mean={k:float(np.log1p(d.loc[dropped,k]).mean()) if dropped.any() else None for k in CHEM},
           included_logchem_mean={k:float(np.log1p(d.loc[ok,k]).mean()) for k in CHEM}))
        gate=len(ids)>=500 and a.site_region_id.nunique()>=150 and set(gs)==set(regs) and min(gs.values())>=10
        if not gate:continue
        Y=a[END].to_numpy(float)
        for k in END:means.append(dict(mode=name,endpoint=k,site_equal_mean=float(a.groupby("site_region_id")[k].mean().mean())))
        # Same design and covariance as the original source replay.
        fit={k:p.p.prev.regression(a,k) for k in END}
        identity(np.array([fit[k]["beta"] for k in END]),END)
        adj=multipletests([fit[k]["p"] for k in ["remaining","penalty"]],method="holm")[1]
        wls={k:dict(fit[k],holm=float(adj[["remaining","penalty"].index(k)]) if k in ["remaining","penalty"] else None) for k in END}
        for r in regs:
            te=np.flatnonzero(reg==r);tr=np.flatnonzero((reg!=r)&~np.isin(physical,physical[te]))
            assert not set(physical[tr])&set(physical[te])
            n=len(set(physical[tr]));support.append(dict(mode=name,region=r,train_sites=n,test_sites=len(set(physical[te]))))
            if n<70:continue
            v=design(a,tr);X=a[BASE].to_numpy(float);edf=BASE.index("edf_log1p")
            B=np.delete(X,edf,axis=1);W=X[:,edf]
            specs={"base":B,"chem":np.column_stack([B,v]),"edf":np.column_stack([B,W]),"both_chem_last":np.column_stack([B,W,v]),"both_edf_last":np.column_stack([B,v,W])}
            pred={};coef={}
            for key,T in specs.items():
                pred[key],coef[key]=predict(T,Y,tr,te,site);identity(pred[key],END);identity(coef[key],END)
            np.testing.assert_allclose(pred["both_chem_last"],pred["both_edf_last"],atol=1e-8,rtol=0)
            for tag,l0,l1 in [("chem_after_edf","edf","both_chem_last"),("edf_after_chem","chem","both_edf_last"),("chem_only","base","chem")]:
                x=(Y[te]-pred[l0])**2;y=(Y[te]-pred[l1])**2
                x=pd.DataFrame(x,columns=END).assign(site=site[te]).groupby("site").mean().mean()
                y=pd.DataFrame(y,columns=END).assign(site=site[te]).groupby("site").mean().mean()
                for j,k in enumerate(END):losses.append(dict(mode=name,contrast=tag,region=r,endpoint=k,base=float(x[k]),full=float(y[k]),coef=float(coef[l1][j])))
        L=pd.DataFrame([x for x in losses if x["mode"]==name])
        for (tag,ep),g in L.groupby(["contrast","endpoint"],sort=True):
            v=summary(g);v.update(mode=name,contrast=tag,endpoint=ep,regions=len(g),wls=wls[ep])
            if name=="m20" and tag=="chem_after_edf" and ep in ["remaining","penalty"]:
                direction=-1 if ep=="remaining" else 1
                v["supported"]=bool(v["status"]=="FIT" and len(g)==6 and v["ci97_5"][0]>0 and v["improved_regions"]>=5 and v["wls"]["holm"]<.05 and direction*v["wls"]["beta"]>0 and v["negative_regions" if direction<0 else "positive_regions"]==6)
            results.append(v)
    primary=[r for r in results if "supported" in r]
    rec=dict(status="COMPLETE" if len(primary)==2 else "STOP_SUPPORT",joint=len(primary)==2 and all(r["supported"] for r in primary),source_wrapper=wrapper,source_35_members=hashes,unconditional_original=orig,audits=audits,support=support,means=means,results=results,limits="Counterfactual sample removal and resampling of observed native labels; no actual population loss, density or causal wastewater.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    for k,v in [("results",results),("region_losses",losses),("support",support),("audits",audits),("means",means)]:pd.DataFrame(v).to_csv(out/(k+".csv"),index=False)
    print("AUDIT",json.dumps(audits,allow_nan=False),flush=True)
    print("ORIGINAL",json.dumps(orig,allow_nan=False),flush=True)
    print("RESULTS",json.dumps([x for x in results if x["mode"]=="m20" or x["contrast"]=="chem_after_edf"],allow_nan=False),flush=True)
    print("FINAL_STATUS",rec["status"],rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
