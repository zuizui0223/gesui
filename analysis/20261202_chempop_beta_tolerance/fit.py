#!/usr/bin/env python3
"""Pairwise expected pool contraction by native organic-pollution score class."""
import argparse,hashlib,importlib.util,json,pathlib
import numpy as np,pandas as pd
from scipy.stats import hypergeom
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261202_chempop_nutrient_beta/fit.py"
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
assert blob(P.read_bytes())=="8f97278e0241bc8daa8840c296a6810e1b197a5f"
sp=importlib.util.spec_from_file_location("prior",P);p=importlib.util.module_from_spec(sp);sp.loader.exec_module(p)
SEED=20261202
GROUP=["low","medium","high","unscored","nonrecurrent"]
COMP=["shared","unique","union"]
def aggregate(Z,keys,D):
    x=pd.concat([keys,pd.DataFrame(Z)],axis=1).groupby(["region","a","b"],sort=True).mean()
    assert x.index.equals(pd.MultiIndex.from_frame(D[["region","a","b"]]))
    return x.to_numpy()
def measures(Q,i,j,groups):
    a,b=Q[i],Q[j];s=a*b;u=a+b-2*s;t=s+u
    for x in [s,u,t]:assert (x>=-1e-12).all()
    out={}
    for k,V in zip(COMP,[s,u,t]):
        out[k]=V.sum(1)
        for g in GROUP:
            ix=groups==g;n=int(ix.sum());out[k+"_"+g]=V[:,ix].sum(1)
            if n:out[k+"_"+g+"_per_taxon"]=V[:,ix].mean(1)
        out[k+"_high_minus_low"]=out[k+"_high_per_taxon"]-out[k+"_low_per_taxon"]
        np.testing.assert_allclose(out[k],sum(out[k+"_"+g] for g in GROUP),atol=1e-10,rtol=0)
        out[k+"_high_fraction"]=np.divide(out[k+"_high"],out[k],out=np.zeros(len(a)),where=out[k]>0)
    np.testing.assert_allclose(out["union"],out["shared"]+out["unique"],atol=1e-10,rtol=0)
    for g in GROUP:np.testing.assert_allclose(out["union_"+g],out["shared_"+g]+out["unique_"+g],atol=1e-10,rtol=0)
    return pd.DataFrame(out)
def selftest():
    q=np.array([[1.,.5,0.],[.5,1.,1.]])
    x=measures(q,np.array([0]),np.array([1]),np.array(["low","medium","high"]))
    assert x.shared.iloc[0]==1 and x.union.iloc[0]==3 and x.unique.iloc[0]==2
    p.test()
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);selftest()
    cap=[];original=p.p.load
    def load(w):
        a=original(w);cap.append(a);return a
    p.p.load=load
    try:d,ag,regs,i,j,keys,D,cols,wrapper,hashes=p.make(work)
    finally:p.p.load=original
    assert len(cap)==1 and len(D)==5992
    _,_,M,raw,log,scores,orders,_,_=cap[0]
    named=M.columns.to_numpy(str)!="__UNKNOWN_FAMILY_COUNT__";tax=M.columns.to_numpy(str)[named];A=M.to_numpy(float)[:,named];N=M.sum(1).to_numpy(float)
    Q=hypergeom.sf(0,N[:,None],A,50)
    miss=np.ones_like(A)
    for k in range(50):miss*=np.maximum(0,1-A/(N[:,None]-k))
    np.testing.assert_allclose(Q,1-miss,atol=5e-12,rtol=0);np.testing.assert_allclose(Q.sum(1),d.rare50,atol=1e-10,rtol=0)
    qa=pd.concat([d[p.KEY].reset_index(drop=True),pd.DataFrame(Q,columns=["z"+str(k) for k in range(Q.shape[1])])],axis=1).groupby(p.KEY,sort=True).mean().reset_index()
    assert qa[p.KEY].equals(ag[p.KEY].reset_index(drop=True));Q=qa.drop(columns=p.KEY).to_numpy()
    score=np.array([float(scores[k]) if k in scores else np.nan for k in tax]);g=np.full(len(tax),"unscored",dtype="<U16")
    g[np.isfinite(score)&(score<=4)]="low";g[np.isfinite(score)&(score>4)&(score<=7)]="medium";g[np.isfinite(score)&(score>7)]="high"
    assert np.all(score[np.isfinite(score)]==np.floor(score[np.isfinite(score)]))
    inc=(M.loc[:,tax]>0).astype(int).join(d[["region","site_region_id"]]).groupby(["region","site_region_id"]).max().groupby(level=0).sum().reindex(regs)
    recurrent=((inc>=5).sum(0)>=4)&(inc.sum(0)>=20);g2=g.copy();g2[~recurrent.to_numpy()]="nonrecurrent"
    taxaudit=pd.DataFrame(dict(label=tax,score=score,group=g,recurrent=recurrent.to_numpy()))
    taxaudit.to_csv(out/"taxon_groups.csv",index=False)
    reg=D.region.to_numpy();a=D.a.to_numpy();b=D.b.to_numpy();Z=D[cols+["matched_years"]].to_numpy(float)
    folds=[];support=[]
    for r in regs:
        te=np.flatnonzero(reg==r);nodes=set(a[te])|set(b[te])
        tr=np.flatnonzero((reg!=r)&~np.isin(a,list(nodes))&~np.isin(b,list(nodes)))
        trainnodes=set(a[tr])|set(b[tr]);assert not trainnodes&nodes
        gate=len(te)>=30 and len(nodes)>=10 and len(trainnodes)>=70 and len(set(reg[tr]))>=3
        support.append(dict(region=r,test_dyads=len(te),nodes=len(nodes),gate=bool(gate)));assert gate
        idx=np.flatnonzero(ag.region.isin(set(reg[tr])).to_numpy()&ag.site.astype(str).isin(trainnodes).to_numpy())
        E=p.exposure(ag,idx,i,j,keys,D);X=np.column_stack([Z,E[:,1]])
        wi=cols.index("mean_edf_log1p");Xw=np.column_stack([np.delete(Z,wi,axis=1),E])
        folds.append((r,tr,te,X,E[:,0],Xw,Z[:,wi]))
    def calc(y,tr,te,B,v):
        x,_=p.fit(B,y,tr,te,reg);z,c=p.fit(np.column_stack([B,v]),y,tr,te,reg)
        return np.mean((y[te]-x)**2),np.mean((y[te]-z)**2),c
    def summarize(g):
        g=g.sort_values("region");m=g[["base","full"]].to_numpy();a,b=m.mean(0)
        if a<=1e-20:return dict(status="STOP_CONSTANT")
        v=m[np.random.default_rng(SEED).integers(0,len(m),(10000,len(m)))].mean(1);bs=100*(1-v[:,1]/v[:,0])
        return dict(status="FIT",gain=float(100*(1-b/a)),ci95=np.quantile(bs,[.025,.975]).tolist(),ci97_5=np.quantile(bs,[.0125,.9875]).tolist(),negative_regions=int((g.coefficient<0).sum()),improved_regions=int((g.full<g.base).sum()),coefs=g.coefficient.tolist())
    for name,exp in [("hellinger",-.32176762845987916),("rare_dissim",-.6747602855971424),("shared50",.8375575731152884),("union50",4.524389110612459)]:
        rows=[]
        for r,tr,te,X,v,_,_ in folds:
            x,y,c=calc(D[name].to_numpy(float),tr,te,X,v);rows.append(dict(region=r,base=x,full=y,coefficient=c))
        np.testing.assert_allclose(summarize(pd.DataFrame(rows))["gain"],exp,atol=1e-8,rtol=0)
    results=[];loss=[];tables=[];within=[];audit=[]
    for roster,groups in [("all_named",g),("recurrent",g2)]:
        counts={k:int((groups==k).sum()) for k in GROUP};audit.append(dict(roster=roster,counts=counts))
        if min(counts["low"],counts["high"])<5:continue
        x=measures(Q,i,j,groups)
        V=pd.DataFrame(aggregate(x.to_numpy(),keys,D),columns=x.columns)
        np.testing.assert_allclose(V.shared,D.shared50,atol=1e-10,rtol=0);np.testing.assert_allclose(V.union,D.union50,atol=1e-10,rtol=0)
        tables.append(pd.concat([D[["region","a","b"]],V],axis=1).assign(roster=roster))
        for r,tr,te,X,v,Xw,W in folds:
            for mode,B,z in [("nutrient",X,v),("EDF",Xw,W)]:
                fitted={}
                for ep in V:
                    l0,l1,c=calc(V[ep].to_numpy(float),tr,te,B,z);fitted[ep]=c
                    loss.append(dict(roster=roster,region=r,endpoint=ep,mode=mode,base=l0,full=l1,coefficient=c))
                for k in COMP:
                    np.testing.assert_allclose(fitted[k],sum(fitted[k+"_"+g] for g in GROUP),atol=1e-8,rtol=0)
                    np.testing.assert_allclose(fitted[k+"_high_minus_low"],fitted[k+"_high_per_taxon"]-fitted[k+"_low_per_taxon"],atol=1e-8,rtol=0)
                np.testing.assert_allclose(fitted["union"],fitted["shared"]+fitted["unique"],atol=1e-8,rtol=0)
        eps=["union_high_minus_low","shared_high_minus_low"]
        for r in regs:
            ix=np.flatnonzero(reg==r);nodes=sorted(set(a[ix])|set(b[ix]));n=len(nodes)
            idx=np.flatnonzero(ag.region.eq(r).to_numpy());E=p.exposure(ag,idx,i,j,keys,D)
            X=np.column_stack([Z[ix],E[ix,1],E[ix,0]]);mu=X.mean(0);sd=X.std(0);sd[sd<1e-12]=1;X=np.column_stack([np.ones(len(X)),(X-mu)/sd])
            Y=V.iloc[ix][eps].to_numpy();pen=np.eye(X.shape[1])*10;pen[0,0]=0
            coef=np.linalg.solve(X.T@X+pen,X.T@Y)[-1]/sd[-1]
            mp={x:j for j,x in enumerate(nodes)};aa=np.array([mp[x] for x in a[ix]]);bb=np.array([mp[x] for x in b[ix]])
            C=[]
            for m in np.random.default_rng(SEED).multinomial(n,np.ones(n)/n,size=2000):
                w=m[aa]*m[bb]
                if w.sum()==0:continue
                w=w*len(ix)/w.sum();C.append(np.linalg.solve(X.T@(w[:,None]*X)+pen,X.T@(w[:,None]*Y))[-1]/sd[-1])
            C=np.asarray(C);assert len(C)>1900
            for k,ep in enumerate(eps):within.append(dict(roster=roster,region=r,endpoint=ep,coefficient=float(coef[k]),node95=np.quantile(C[:,k],[.025,.975]).tolist()))
    L=pd.DataFrame(loss)
    for (roster,mode,ep),v in L.groupby(["roster","mode","endpoint"],sort=True):
        r=summarize(v);r.update(roster=roster,mode=mode,endpoint=ep)
        if roster=="all_named" and mode=="nutrient" and ep in ["union_high_minus_low","shared_high_minus_low"]:
            high=L[(L.roster==roster)&(L["mode"]==mode)&(L.endpoint==ep.replace("_high_minus_low","_high_per_taxon"))]
            r["high_negative_regions"]=int((high.coefficient<0).sum())
            r["supported"]=bool(r["status"]=="FIT" and r["ci97_5"][0]>0 and r["negative_regions"]==6 and r["improved_regions"]>=5 and r["high_negative_regions"]==6)
        results.append(r)
    primary=[r for r in results if "supported" in r]
    rec=dict(status="COMPLETE" if len(primary)==2 else "STOP_SCORE_SUPPORT",joint=len(primary)==2 and all(x["supported"] for x in primary),source_wrapper=wrapper,source_35_members=hashes,support=support,audit=audit,results=results,within=within,limits="Native recorded labels, fixed-effort expected counts, BMWP organic pollution proxy. No temporal or causal claim.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    L.to_csv(out/"region_losses.csv",index=False);pd.DataFrame(results).to_csv(out/"results.csv",index=False);pd.concat(tables,ignore_index=True).to_csv(out/"dyads.csv",index=False);pd.DataFrame(within).to_csv(out/"within_region.csv",index=False)
    print("AUDIT",json.dumps(audit),flush=True)
    print("RESULTS",json.dumps([x for x in results if x["endpoint"].endswith("high_minus_low") or x["endpoint"] in ["shared","union","unique","shared_high_per_taxon","union_high_per_taxon","shared_low_per_taxon","union_low_per_taxon"]],allow_nan=False),flush=True)
    print("WITHIN",json.dumps(within),flush=True);print("FINAL_STATUS",rec["status"],rec["joint"],flush=True)
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--work",type=pathlib.Path,required=True);a.add_argument("--out",type=pathlib.Path,required=True);v=a.parse_args();main(v.work,v.out)
