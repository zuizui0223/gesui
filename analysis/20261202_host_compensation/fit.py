#!/usr/bin/env python3
"""Algebraic host cover offset in observed paired plant contrasts; conditional graph null."""
import argparse,collections,hashlib,importlib.util,json,pathlib
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
PARENT=ROOT/"analysis/20261202_host_functional_redundancy/fit.py"
s=importlib.util.spec_from_file_location("parent",PARENT);p=importlib.util.module_from_spec(s);s.loader.exec_module(p)
b=PARENT.read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="bec6158efab293c0c79a7fcb35281d6070965987"
N=4999
SEED=20261202

def offset(D,G):
    D=np.atleast_2d(D);gross=np.abs(D)@G;net=D@G
    pos=np.maximum(D,0)@G;neg=np.maximum(-D,0)@G
    off=gross-np.abs(net)
    np.testing.assert_allclose(gross,pos+neg,atol=1e-9,rtol=0)
    np.testing.assert_allclose(net,pos-neg,atol=1e-9,rtol=0)
    np.testing.assert_allclose(off,2*np.minimum(pos,neg),atol=1e-9,rtol=0)
    assert (off>=-1e-9).all()
    g=float(gross.sum())
    return dict(gross=g,net=float(net.sum()),positive=float(pos.sum()),negative=float(neg.sum()),offset=float(off.sum()),
                cancellation=float(off.sum()/g) if g>1e-12 else None,
                candidates=int(G.shape[1]),zero_gross=int((gross.sum(0)<=1e-12).sum()),
                both_signs=int(((pos>1e-12)&(neg>1e-12)).sum()))

def strata(K,keep,mean,tax,binned):
    groups=[]
    for k in sorted(set(K.tolist())):
        ix=sorted(np.flatnonzero((K==k)&keep),key=lambda j:(mean[j],tax[j]))
        if binned and len(ix)>=4:
            groups.extend([np.array(ix[:len(ix)//2]),np.array(ix[len(ix)//2:])])
        elif ix:groups.append(np.array(ix))
    assert sorted(sum([g.tolist() for g in groups],[]))==np.flatnonzero(keep).tolist()
    return groups

def permutations(groups,nlabels,rng):
    ix=np.tile(np.arange(nlabels),(N,1))
    for g in groups:
        if len(g)>1:
            ix[:,g]=g[np.argsort(rng.random((N,len(g))),axis=1)]
    return ix

def check_permutation(G,K,keep,groups,ix):
    assert (ix[:,~keep]==np.flatnonzero(~keep)).all()
    for r in [ix[0],ix[-1]]:
        assert sorted(r.tolist())==list(range(len(K))) and np.array_equal(K[r],K)
        H=G[r]
        np.testing.assert_array_equal(H.sum(0),G.sum(0))
        np.testing.assert_array_equal(H.T@H,G.T@G)
        for g in groups:np.testing.assert_array_equal(H[g].sum(0),G[g].sum(0))

def null_cancellation(D,G,ix):
    D=np.atleast_2d(D);out=np.empty(len(ix))
    for start in range(0,len(ix),128):
        H=G[ix[start:start+128]]
        gross=np.einsum("bp,npc->nbc",np.abs(D),H).sum((1,2))
        net=np.abs(np.einsum("bp,npc->nbc",D,H)).sum((1,2))
        out[start:start+len(gross)]=np.divide(gross-net,gross,out=np.full(len(gross),np.nan),where=gross>1e-12)
    return out

def selftest():
    G=np.ones((2,1))
    assert offset([3,-3],G)["cancellation"]==1.
    assert offset([3,4],G)["cancellation"]==0.
    assert offset([0,0],G)["cancellation"] is None
    K=np.array([0,0,1]);keep=np.array([True,True,False])
    G=np.array([[1,0],[0,1],[0,0]])
    ix=np.array([[1,0,2],[0,1,2]])
    check_permutation(G,K,keep,[np.array([0,1])],ix)
    p.selftest()

def summarize(sids,groups,obs,draws,info,cover_gate):
    o=np.array([x["cancellation"] if x["cancellation"] is not None else np.nan for x in obs])
    D=np.stack(draws);finite=np.isfinite(o).all() and np.isfinite(D).all()
    movable=[s for s,flag in zip(sids,info) if flag]
    cl=[[sids.index(s) for s in g] for g in groups]
    nc=sum(bool(set(g)&set(movable)) for g in groups)
    gate=bool(cover_gate and len(movable)>=8 and nc>=6 and finite)
    r=dict(sites=len(sids),clusters=len(cl),movable_sites=len(movable),movable_clusters=nc,finite_null=bool(finite),gate=gate,
        zero_gross_observed=int((~np.isfinite(o)).sum()),zero_gross_null=int((~np.isfinite(D)).sum()))
    if not finite:return r
    mu=D.mean(1);value=float(o.mean());nd=D.mean(0);expected=float(nd.mean());diff=o-mu
    rng=np.random.default_rng(SEED)
    bi=rng.integers(0,len(sids),(20000,len(sids)));ci=rng.integers(0,len(cl),(10000,len(cl)))
    n=np.array([len(g) for g in cl]);su=np.array([diff[g].sum() for g in cl])
    cb=su[ci].sum(1)/n[ci].sum(1)
    r.update(observed=value,null_mean=expected,excess=value-expected,null95=np.quantile(nd,[.025,.975]).tolist(),
         site95=np.quantile(diff[bi].mean(1),[.025,.975]).tolist(),cluster95=np.quantile(cb,[.025,.975]).tolist(),
         loo=[float((diff.sum()-v)/(len(diff)-1)) for v in diff],
         null_sd=float(nd.std()),positive_sites=int((diff>0).sum()))
    if gate:
        up=(1+(nd>=value-1e-12).sum())/(N+1);dn=(1+(nd<=value+1e-12).sum())/(N+1)
        r["p"]=float(min(1,2*min(up,dn)))
    return r

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);selftest()
    common,graphs,mapper=p.load_graphs(work)
    q=p.module("nutnet_source",ROOT/"analysis/20261201_nutnet_winner/fit.py")
    raw,meta=q.load(work/"nutnet.zip");_,_,replay=q.make(raw,meta)
    d=raw[(raw.year_trt==4)&(raw.max_cover>0)].copy();meta=meta.set_index("site_code")
    eu=set(meta.index[meta.Continent.eq("Europe")]);d=d[d.site_code.isin(eu)].copy()
    d["arm"]=d.trt.astype(str).str.strip().str.casefold();d["tax"]=d.standard_taxon.astype(str).str.strip()
    d["group"]=d.functional_group.fillna("UNKNOWN").astype(str).str.strip().str.upper()
    assert len(eu)==18 and len(d)==1748 and d.tax.nunique()==322
    mapped={k:mapper(k) for k in sorted(d.tax.unique())};assert sum(v is not None for v in mapped.values())==269
    pools=p.load_pool(work,common,eu);coord=collections.defaultdict(list)
    for sid in sorted(eu):coord[(float(meta.loc[sid,"Latitude"]),float(meta.loc[sid,"Longitude"]))].append(sid)
    assert len(coord)==16
    pools["fixed94"]=({s:sorted(common) for s in sorted(eu)},list(coord.values()))
    sites={};nplot=nb=0
    for sid,g in d.groupby("site_code",sort=True):
        blocks=sorted(g.block.unique());tax=sorted(g.tax.unique());assert len(blocks)==3
        labels=[]
        for k in tax:
            z=set(g.loc[g.tax==k,"group"]);labels.append(next(iter(z)) if len(z)==1 and "UNKNOWN" not in z else "UNKNOWN")
        K=np.array([p.GROUPS.index(k) for k in labels]);E=np.eye(len(p.GROUPS))[K]
        A=np.zeros((3,2,len(tax)))
        for i,bl in enumerate(blocks):
            for j,arm in enumerate(["control","npk"]):
                v=g[(g.block==bl)&(g.arm==arm)];n=v["plot"].nunique();assert n>=1;nplot+=n
                A[i,j]=(v.groupby("tax").max_cover.sum()/n).reindex(tax,fill_value=0)
        nb+=3;keys=[mapped[k] for k in tax];keep=np.array([k is not None for k in keys])
        cov=A[...,keep].sum(-1)/A.sum(-1);P=A/A.sum(-1,keepdims=True)
        v=P.mean((0,1));num=E.T*v[None,:];den=num.sum(1,keepdims=True)
        Q=np.divide(num,den,out=np.zeros_like(num),where=den>0);R=P-P@E@Q
        np.testing.assert_allclose(R@E,0,atol=1e-12,rtol=0)
        diff=A[:,1]-A[:,0];rel=P[:,1]-P[:,0];res=R[:,1]-R[:,0]
        sites[sid]=dict(tax=tax,keys=keys,K=K,keep=keep,mean=A.mean((0,1)),cover=cov.mean(0),
            D={"absolute_mean":diff.mean(0),"absolute_blocks":diff,"relative_mean":rel.mean(0),"within_relative_mean":res.mean(0)},res=res)
    assert nb==54 and nplot==114
    results=[];srows=[];support=[];replay196={}
    for cohort,(pool,groups) in pools.items():
        sids=sorted(pool);cv=np.array([sites[s]["cover"] for s in sids])
        cover_gate=bool((cv.mean(0)>=.9).all() and (cv.min(1)>=.7).sum()>=10)
        prior=collections.defaultdict(list)
        datasets={}
        for sid in sids:
            t=sites[sid];cand=pool[sid]
            G={cat:np.array([[(b,k) in E for b in cand] for k in t["keys"]],float) for cat,E in graphs.items()}
            for cat,g in G.items():
                w=t["res"]@g;prior[cat].append(float(np.mean([np.mean(w[i]*w[j]) for i,j in p.PAIRS])))
            datasets[sid]=G
        replay196[cohort]={c:float(np.mean(v)) for c,v in prior.items()}
        if cohort=="local25":
            np.testing.assert_allclose([replay196[cohort][c] for c in ["old","clarke"]],[.0009818563886518832,.0012373658269168235],atol=1e-13,rtol=0)
        # All sensitivities use same site roster; retain all outputs.
        for null_mode in ["group_cover","group_only"]:
            rng=np.random.default_rng(SEED)
            perm={};inform={}
            for sid in sids:
                t=sites[sid];G=datasets[sid];st=strata(t["K"],t["keep"],t["mean"],t["tax"],null_mode=="group_cover")
                ix=permutations(st,len(t["tax"]),rng)
                for g in G.values():check_permutation(g,t["K"],t["keep"],st,ix)
                flags={cat:any(len(a)>1 and np.unique(g[a],axis=0).shape[0]>1 for a in st) for cat,g in G.items()}
                inform[sid]=all(flags.values())
                perm[sid]=ix
                support.append(dict(cohort=cohort,null_mode=null_mode,site=sid,labels=len(t["tax"]),mapped=int(t["keep"].sum()),strata=len(st),movable_labels=sum(len(g) for g in st if len(g)>1),both_graphs_movable=inform[sid],**flags))
            modes=["absolute_mean","absolute_blocks","relative_mean","within_relative_mean"] if null_mode=="group_cover" else ["absolute_mean"]
            for mode in modes:
                for cat in graphs:
                    ob=[];dr=[]
                    for sid in sids:
                        D=sites[sid]["D"][mode];G=datasets[sid][cat]
                        o=offset(D,G);z=null_cancellation(D,G,perm[sid]);ob.append(o);dr.append(z)
                        srows.append(dict(cohort=cohort,mode=mode,null_mode=null_mode,catalogue=cat,site=sid,**o,null_mean=float(z.mean()) if np.isfinite(z).all() else None))
                    r=summarize(sids,groups,ob,dr,[inform[s] for s in sids],cover_gate)
                    results.append(dict(cohort=cohort,mode=mode,null_mode=null_mode,catalogue=cat,**r))
    primary=[r for r in results if r["cohort"]=="local25" and r["mode"]=="absolute_mean" and r["null_mode"]=="group_cover"]
    assert len(primary)==2
    gate=all(r["gate"] for r in primary);joint=False
    if gate:
        for r,pv in zip(primary,multipletests([r["p"] for r in primary],method="holm")[1]):
            r["holm_p"]=float(pv);r["supported"]=bool(pv<.05 and r["excess"]>0 and r["site95"][0]>0 and r["cluster95"][0]>0)
        joint=all(r["supported"] for r in primary)
    rec=dict(status="COMPLETE" if gate else "STOP_PRIMARY_SUPPORT",primary_joint=joint,prior196=replay196,source_replay=replay,results=results,limits="Conditional documented portfolio offset, not actual consumer substitution or temporal response diversity.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    for name,rows in [("results",results),("site_offsets",srows),("support",support)]:pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False)
    print("PRIOR_REPLAY",json.dumps(replay196),flush=True)
    print("RESULTS",json.dumps(results,allow_nan=False),flush=True)
    print("PRIMARY_SITE_OFFSETS",json.dumps([r for r in srows if r["cohort"]=="local25" and r["mode"]=="absolute_mean" and r["null_mode"]=="group_cover"],allow_nan=False),flush=True)
    print("FINAL_STATUS",rec["status"],joint,flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
