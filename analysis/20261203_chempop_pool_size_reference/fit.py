#!/usr/bin/env python3
"""Size-constrained sharing benchmark, source-locked river macro analysis."""
import argparse,hashlib,importlib.util,json,pathlib
import numpy as np,pandas as pd
from scipy.special import expit,logit
from scipy.stats import hypergeom
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261202_chempop_nutrient_beta/fit.py"
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
assert blob(P.read_bytes())=="8f97278e0241bc8daa8840c296a6810e1b197a5f"
sp=importlib.util.spec_from_file_location("prior",P);p=importlib.util.module_from_spec(sp);sp.loader.exec_module(p)
SEED=20261203
NAMES=["alpha_sum","shared","union","ref_shared","ref_union","sharing_excess","ratio","ref_ratio","ratio_excess"]
def calibrate(base,r,eps=1e-4):
    base=np.asarray(base,float);r=np.asarray(r,float)
    assert np.isfinite(base).all() and (base>=0).all() and (base<=1).all()
    assert (r>0).all() and (r<len(base)).all()
    b=logit((1-2*eps)*base+eps)
    lo=np.full(len(r),-80.);hi=-lo
    for _ in range(80):
        m=.5*(lo+hi);v=expit(b[None,:]+m[:,None]).sum(1)
        low=v<r;lo=np.where(low,m,lo);hi=np.where(low,hi,m)
    Q=expit(b[None,:]+.5*(lo+hi)[:,None])
    np.testing.assert_allclose(Q.sum(1),r,atol=1e-9,rtol=0)
    return Q
def reference(Q,ag,idx,mode):
    z=pd.DataFrame(Q[idx],columns=["q"+str(k) for k in range(Q.shape[1])])
    z=pd.concat([ag.iloc[idx][["region","site"]].reset_index(drop=True),z],axis=1).groupby(["region","site"],sort=True).mean()
    if mode=="uniform":return np.repeat((Q.sum(1)/Q.shape[1])[:,None],Q.shape[1],axis=1)
    if mode=="site_equal":base=z.mean(0).to_numpy()
    else:base=z.groupby(level=0).mean().mean(0).to_numpy()
    return calibrate(base,Q.sum(1),1e-3 if mode=="eps1e3" else 1e-4)
def measures(Q,R,i,j,keys,D):
    a=Q[i].sum(1)+Q[j].sum(1);s=(Q[i]*Q[j]).sum(1);u=a-s
    s0=(R[i]*R[j]).sum(1);u0=a-s0
    assert (u>0).all() and (u0>0).all()
    vals=np.column_stack([a,s,u,s0,u0,s-s0,s/u,s0/u0,s/u-s0/u0])
    z=pd.concat([keys,pd.DataFrame(vals,columns=NAMES)],axis=1).groupby(["region","a","b"],sort=True).mean()
    assert z.index.equals(pd.MultiIndex.from_frame(D[["region","a","b"]]))
    z=z.reset_index(drop=True)
    for c,ref in [("shared","shared50"),("union","union50")]:np.testing.assert_allclose(z[c],D[ref],atol=1e-10,rtol=0)
    np.testing.assert_allclose(z.alpha_sum,z.shared+z.union,atol=1e-10,rtol=0)
    np.testing.assert_allclose(z.shared,z.ref_shared+z.sharing_excess,atol=1e-10,rtol=0)
    np.testing.assert_allclose(z.union,z.ref_union-z.sharing_excess,atol=1e-10,rtol=0)
    return z
def test():
    q=calibrate([.1,.3,.7],[.5,1,2]);assert (np.diff(q,axis=0)>0).all()
    np.testing.assert_allclose(calibrate([.5,.5],[1]),[[.5,.5]],atol=1e-12)
    p.test()
def summarize(g):
    g=g.sort_values("region");x=g[["base","full"]].to_numpy();a,b=x.mean(0)
    if a<=1e-20:return dict(status="STOP_CONSTANT")
    v=x[np.random.default_rng(SEED).integers(0,len(x),(10000,len(x)))].mean(1);bs=100*(1-v[:,1]/v[:,0])
    return dict(status="FIT",gain=float(100*(1-b/a)),ci95=np.quantile(bs,[.025,.975]).tolist(),ci97_5=np.quantile(bs,[.0125,.9875]).tolist(),negative_regions=int((g.coef<0).sum()),improved_regions=int((g.full<g.base).sum()),coefs=g.coef.tolist())
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test()
    cap=[];orig=p.p.load
    def load(w):
        x=orig(w);cap.append(x);return x
    p.p.load=load
    try:d,ag,regs,i,j,keys,D,cols,wrapper,hashes=p.make(work)
    finally:p.p.load=orig
    assert len(cap)==1 and len(D)==5992 and len(regs)==6
    M=cap[0][2];mask=M.columns.to_numpy(str)!="__UNKNOWN_FAMILY_COUNT__"
    A=M.to_numpy(float)[:,mask];N=M.sum(1).to_numpy(float);assert A.shape[1]==153
    Q=hypergeom.sf(0,N[:,None],A,50)
    miss=np.ones_like(A)
    for k in range(50):miss*=np.maximum(0,1-A/(N[:,None]-k))
    np.testing.assert_allclose(Q,1-miss,atol=5e-12,rtol=0);np.testing.assert_allclose(Q.sum(1),d.rare50,atol=1e-10,rtol=0)
    z=pd.concat([d[p.KEY].reset_index(drop=True),pd.DataFrame(Q,columns=["q"+str(k) for k in range(Q.shape[1])])],axis=1).groupby(p.KEY,sort=True).mean().reset_index()
    assert z[p.KEY].equals(ag[p.KEY].reset_index(drop=True));Q=z.drop(columns=p.KEY).to_numpy()
    reg=D.region.to_numpy();a=D.a.to_numpy();b=D.b.to_numpy();Z=D[cols+["matched_years"]].to_numpy(float);wi=cols.index("mean_edf_log1p")
    w=Z[:,wi];folds=[];audit=[]
    for r in regs:
        te=np.flatnonzero(reg==r);nodes=set(a[te])|set(b[te])
        tr=np.flatnonzero((reg!=r)&~np.isin(a,list(nodes))&~np.isin(b,list(nodes)))
        trainnodes=set(a[tr])|set(b[tr]);assert not trainnodes&nodes
        gate=len(te)>=30 and len(nodes)>=10 and len(trainnodes)>=70 and len(set(reg[tr]))>=3;assert gate
        idx=np.flatnonzero(ag.region.isin(set(reg[tr])).to_numpy()&ag.site.astype(str).isin(trainnodes).to_numpy())
        E=p.exposure(ag,idx,i,j,keys,D)
        base=np.column_stack([np.delete(Z,wi,axis=1),E[:,1]])
        folds.append((r,tr,te,idx,E,base))
        audit.append(dict(region=r,train_sites=len(trainnodes),test_sites=len(nodes),train_siteyears=len(idx),test_dyads=len(te)))
    # Verify previous outputs with exact previous design and seed before reference analysis.
    for ep,expected in [("hellinger",-.32176762845987916),("rare_dissim",-.6747602855971424),("shared50",.8375575731152884),("union50",4.524389110612459)]:
        a0=[];a1=[]
        for r,tr,te,idx,E,base in folds:
            y=D[ep].to_numpy(float);B=np.column_stack([Z,E[:,1]])
            u,_=p.fit(B,y,tr,te,reg);v,c=p.fit(np.column_stack([B,E[:,0]]),y,tr,te,reg)
            a0.append(float(np.mean((y[te]-u)**2)));a1.append(float(np.mean((y[te]-v)**2)))
        np.testing.assert_allclose(100*(1-np.mean(a1)/np.mean(a0)),expected,atol=1e-8,rtol=0)
    loss=[];tables=[];refs=[]
    for mode in ["prevalence","uniform","site_equal","eps1e3"]:
        for r,tr,te,idx,E,base in folds:
            R=reference(Q,ag,idx,mode);np.testing.assert_allclose(R.sum(1),Q.sum(1),atol=1e-9,rtol=0)
            V=measures(Q,R,i,j,keys,D)
            tables.append(pd.concat([D.iloc[te][["region","a","b"]].reset_index(drop=True),V.iloc[te].reset_index(drop=True)],axis=1).assign(reference=mode))
            specs={"base":base,"chem":np.column_stack([base,E[:,0]]),"edf":np.column_stack([base,w]),"both_chem_last":np.column_stack([base,w,E[:,0]]),"both_edf_last":np.column_stack([base,E[:,0],w])}
            pred={};coef={}
            for name,X in specs.items():
                pred[name]={};coef[name]={}
                for ep in NAMES:
                    y=V[ep].to_numpy(float);v,c=p.fit(X,y,tr,te,reg);pred[name][ep]=v;coef[name][ep]=c
                for obj in [pred[name],coef[name]]:
                    np.testing.assert_allclose(obj["alpha_sum"],obj["shared"]+obj["union"],atol=1e-8,rtol=0)
                    np.testing.assert_allclose(obj["shared"],obj["ref_shared"]+obj["sharing_excess"],atol=1e-8,rtol=0)
                    np.testing.assert_allclose(obj["union"],obj["ref_union"]-obj["sharing_excess"],atol=1e-8,rtol=0)
            for ep in NAMES:np.testing.assert_allclose(pred["both_chem_last"][ep],pred["both_edf_last"][ep],atol=1e-8,rtol=0)
            for tag,l0,l1 in [("chem_after_edf","edf","both_chem_last"),("edf_after_chem","chem","both_edf_last"),("chem_only","base","chem"),("edf_only","base","edf")]:
                for ep in NAMES:
                    y=V[ep].to_numpy(float)[te];u=pred[l0][ep];v=pred[l1][ep]
                    loss.append(dict(reference=mode,region=r,endpoint=ep,mode=tag,base=float(np.mean((y-u)**2)),full=float(np.mean((y-v)**2)),coef=coef[l1][ep]))
    L=pd.DataFrame(loss);results=[]
    for (mode,tag,ep),g in L.groupby(["reference","mode","endpoint"],sort=True):
        z=summarize(g);z.update(reference=mode,mode=tag,endpoint=ep)
        if mode=="prevalence" and tag=="chem_after_edf" and ep in ["alpha_sum","ref_shared"]:
            z["supported"]=bool(z["status"]=="FIT" and z["ci97_5"][0]>0 and z["negative_regions"]==6 and z["improved_regions"]>=5)
        results.append(z)
    primary=[x for x in results if "supported" in x];assert len(primary)==2
    rec=dict(status="COMPLETE",joint=all(x["supported"] for x in primary),source_wrapper=wrapper,source_35_members=hashes,audit=audit,results=results,limits="Conditional size benchmark, not occupancy, causal attribution, actual extirpation or a binary permutation null.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    L.to_csv(out/"region_losses.csv",index=False);pd.DataFrame(results).to_csv(out/"results.csv",index=False);pd.concat(tables,ignore_index=True).to_csv(out/"heldout_dyads.csv",index=False)
    print("AUDIT",json.dumps(audit),flush=True)
    print("RESULTS",json.dumps([x for x in results if x["reference"]=="prevalence" or x["mode"]=="chem_after_edf" and x["endpoint"] in ["ref_shared","sharing_excess","ratio_excess"]],allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
