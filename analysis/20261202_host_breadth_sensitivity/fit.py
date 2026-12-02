#!/usr/bin/env python3
"""Documented host breadth and treatment-coherent within-group resource changes."""
import argparse, collections, hashlib, importlib.util, json, pathlib, sys
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
PARENT=ROOT/"analysis/20261202_host_functional_redundancy/fit.py"
def module(name,path):
    sp=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);return m
p=module("parent",PARENT)
blob=PARENT.read_bytes()
assert hashlib.sha1(b"blob "+str(len(blob)).encode()+b"\0"+blob).hexdigest()=="bec6158efab293c0c79a7fcb35281d6070965987"
MODES=["primary","floor005","floor02","unscaled","marginal","local_breadth","total_profile"]

def arrays(A,K,G):
    P=A/A.sum(-1,keepdims=True)
    v=P.mean((0,1));n=K.T*v[None,:];den=n.sum(1,keepdims=True)
    Q=np.divide(n,den,out=np.zeros_like(n),where=den>0)
    C=P@K@Q;R=P-C
    np.testing.assert_allclose(R@K,0.,atol=1e-12,rtol=0)
    h=P@G;b=C@G;w=R@G
    np.testing.assert_allclose(h,b+w,atol=1e-12,rtol=0)
    d=h[:,1]-h[:,0];r=w[:,1]-w[:,0]
    return h,d,r

def residualized(x,control):
    Z=np.column_stack([np.ones(len(x)),control])
    return x-Z@np.linalg.lstsq(Z,x,rcond=None)[0]
def coefficient(x,ctrl,Y):
    X=np.column_stack([np.ones(len(x)),x,ctrl])
    if np.linalg.matrix_rank(X)<X.shape[1]:return None
    r=residualized(x,ctrl)
    if np.std(r)<.10:return None
    v=(Y@r)/(r@r)
    alt=np.linalg.lstsq(X,Y.T,rcond=None)[0][1]
    np.testing.assert_allclose(v,alt,atol=1e-10,rtol=1e-10)
    return v
def coh(d):
    return np.array([np.mean([s[i]*s[j]*d[i]*d[j] for i,j in p.PAIRS],axis=0) for s in p.PAT])

def fit(d,m,degree,local,mode):
    floor={"floor005":.005,"floor02":.02}.get(mode,.01)
    x=np.log(local if mode=="local_breadth" else degree)
    ctrl=np.log(m+.01)
    Y=coh(d if mode=="unscaled" else d/(m+floor))
    if mode=="marginal":
        Z=x-x.mean();return Y@Z/(Z@Z) if Z@Z>0 else None
    return coefficient(x,ctrl,Y)

def test():
    rng=np.random.default_rng(42)
    x=np.linspace(0,2,8);c=rng.uniform(-3,-1,8)
    y=np.stack([1-2*x+.3*c,3+x-2*c])
    np.testing.assert_allclose(coefficient(x,c,y),[-2,1],atol=1e-10)
    d=np.array([[1.,2.],[1.,2.],[1.,2.]])
    z=coh(d);np.testing.assert_allclose(z[0],[1,4])
    np.testing.assert_allclose(z.mean(0),0.,atol=1e-12)
    p.selftest()

def summarize(B,clusters,seed=20261202):
    n=len(B);assert B.shape==(n,8)
    rng=np.random.default_rng(seed)
    pi=rng.integers(0,8,(19999,n));bi=rng.integers(0,n,(20000,n));ci=rng.integers(0,len(clusters),(10000,len(clusters)))
    pt=float(B[:,0].mean());null=B[np.arange(n)[None,:],pi].mean(1);boot=B[bi,0].mean(1)
    sizes=np.array([len(g) for g in clusters]);su=np.array([B[g,0].sum() for g in clusters])
    cb=su[ci].sum(1)/sizes[ci].sum(1)
    up=(1+(null>=pt-1e-14).sum())/20000;down=(1+(null<=pt+1e-14).sum())/20000
    return dict(estimate=pt,site95=np.quantile(boot,[.025,.975]).tolist(),cluster95=np.quantile(cb,[.025,.975]).tolist(),
        p=float(min(1,2*min(up,down))),negative_sites=int((B[:,0]<0).sum()),
        loo=[float((B[:,0].sum()-v)/(n-1)) for v in B[:,0]])

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test()
    common,graphs,mapper=p.load_graphs(work)
    q=p.module("nutnet_source",ROOT/"analysis/20261201_nutnet_winner/fit.py")
    raw,meta=q.load(work/"nutnet.zip");_,_,replay=q.make(raw,meta)
    d=raw[(raw.year_trt==4)&(raw.max_cover>0)].copy()
    meta=meta.set_index("site_code");eu=set(meta.index[meta.Continent.eq("Europe")]);d=d[d.site_code.isin(eu)].copy()
    d["arm"]=d.trt.astype(str).str.strip().str.casefold();d["tax"]=d.standard_taxon.astype(str).str.strip()
    d["group"]=d.functional_group.fillna("UNKNOWN").astype(str).str.strip().str.upper()
    assert len(eu)==18 and len(d)==1748 and d.tax.nunique()==322
    mapped={k:mapper(k) for k in sorted(d.tax.unique())};assert sum(v is not None for v in mapped.values())==269
    cohorts=p.load_pool(work,common,eu)
    coords=collections.defaultdict(list)
    for sid in sorted(eu):coords[(float(meta.loc[sid,"Latitude"]),float(meta.loc[sid,"Longitude"]))].append(sid)
    assert len(coords)==16
    cohorts["fixed94"]=({s:sorted(common) for s in sorted(eu)},list(coords.values()))
    deg={c:collections.Counter(b for b,k in E) for c,E in graphs.items()}
    assert all(set(v)==common for v in deg.values())
    roster=pd.read_csv(work/"roster.csv",dtype={"butterflyKey":str})
    fam=roster.drop_duplicates("butterflyKey").set_index("butterflyKey").family.to_dict()
    sites={};coverage={};nplot=0;nb=0
    for sid,g in d.groupby("site_code",sort=True):
        blocks=sorted(g.block.unique());tax=sorted(g.tax.unique());assert len(blocks)==3
        group=[]
        for k in tax:
            s=set(g.loc[g.tax==k,"group"]);group.append(next(iter(s)) if len(s)==1 and "UNKNOWN" not in s else "UNKNOWN")
        K=np.eye(len(p.GROUPS))[[p.GROUPS.index(k) for k in group]]
        A=np.zeros((3,2,len(tax)))
        for i,b in enumerate(blocks):
            for j,arm in enumerate(["control","npk"]):
                v=g[(g.block==b)&(g.arm==arm)];n=v["plot"].nunique();assert n>=1;nplot+=n
                A[i,j]=(v.groupby("tax").max_cover.sum()/n).reindex(tax,fill_value=0)
        nb+=3;keys=[mapped[k] for k in tax];keep=np.array([k is not None for k in keys])
        cov=A[...,keep].sum(-1)/A.sum(-1);coverage[sid]=cov.mean(0)
        sites[sid]=(A,K,keys,keep)
    assert nb==54 and nplot==114
    result=[];audits=[];srows=[];diag=[];replays={}
    for cohort,(pool,groups) in cohorts.items():
        primary_site=[];data={};prior=collections.defaultdict(list)
        cv=np.array([coverage[s] for s in sorted(pool)])
        cover_gate=bool((cv.mean(0)>=.9).all() and (cv.min(1)>=.7).sum()>=10)
        for sid in sorted(pool):
            A,K,keys,keep=sites[sid];cand=pool[sid];allcat={};ok=np.ones(len(cand),bool)
            for cat,E in graphs.items():
                G=np.array([[(b,k) in E for b in cand] for k in keys],float)
                h,total,w=arrays(A,K,G);m=h.mean((0,1))
                elig=(m>=.005)&((h.max(1)>0).sum(0)>=2)
                ok&=elig
                prior[cat].append(float(coh(w)[0].mean()))
                local=np.array([len({k for k in keys if (b,k) in E}) for b in cand])
                degree=np.array([deg[cat][b] for b in cand])
                allcat[cat]=(h,total,w,m,degree,local)
            n=int(ok.sum());sel=[b for b,z in zip(cand,ok) if z]
            gate=n>=6;reasons=[]
            if not gate:reasons.append("fewer_than_6")
            rr={}
            for cat,(h,total,w,m,degree,local) in allcat.items():
                md=m[ok];bd=degree[ok];ld=local[ok]
                if n<6 or len(set(bd))<3:
                    gate=False;reasons.append(cat+"_breadth_support");continue
                assert (ld>0).all() and (bd>0).all()
                r=fit(w[:,ok],md,bd,ld,"primary")
                if r is None:gate=False;reasons.append(cat+"_collinear");continue
                rr[cat]={}
                for mode in MODES:
                    z=fit((total if mode=="total_profile" else w)[:,ok],md,bd,ld,mode)
                    if z is not None:rr[cat][mode]=z
                diag.append(dict(cohort=cohort,site=sid,catalogue=cat,n=n,median_breadth=float(np.median(bd)),median_host_fraction=float(np.median(md)),breadth_host_correlation=float(np.corrcoef(np.log(bd),np.log(md+.01))[0,1]),residual_breadth_sd=float(np.std(residualized(np.log(bd),np.log(md+.01))))))
            srows.append(dict(cohort=cohort,site=sid,candidates=len(cand),common_supported=n,lycaenidae=sum(fam.get(b)=="Lycaenidae" for b in sel),gate=gate,reason=";".join(reasons)))
            if gate:
                primary_site.append(sid);data[sid]=rr
        replays[cohort]={cat:float(np.mean(x)) for cat,x in prior.items()}
        if cohort=="local25":
            for cat,v in [("old",.0009818563886518832),("clarke",.0012373658269168235)]:
                np.testing.assert_allclose(replays[cohort][cat],v,atol=1e-13,rtol=0)
        for mode in MODES:
            sids=[s for s in primary_site if all(mode in data[s][c] for c in graphs)]
            cl=[[sids.index(s) for s in g if s in sids] for g in groups];cl=[g for g in cl if g]
            assert sorted(sum(cl,[]))==list(range(len(sids)))
            countries=len({s.rsplit(".",1)[-1] for s in sids})
            gate=cover_gate and len(sids)>=8 and countries>=3 and len(cl)>=6
            audits.append(dict(cohort=cohort,mode=mode,sites=len(sids),clusters=len(cl),countries=countries,cover_gate=cover_gate,gate=gate,supported_sites=sids))
            for cat in graphs:
                if not sids:continue
                B=np.stack([data[s][cat][mode] for s in sids])
                r=dict(cohort=cohort,mode=mode,catalogue=cat,sites=len(sids),gate=gate,estimate=float(B[:,0].mean()))
                if gate:r.update(summarize(B,cl))
                else:r["site_estimates"]=B[:,0].tolist()
                result.append(r)
    primary=[r for r in result if r["cohort"]=="local25" and r["mode"]=="primary"]
    joint=False
    if len(primary)==2 and all(r["gate"] for r in primary):
        for r,pv in zip(primary,multipletests([r["p"] for r in primary],method="holm")[1]):
            r["holm_p"]=float(pv);r["supported"]=bool(pv<.05 and r["estimate"]<0 and r["site95"][1]<0 and r["cluster95"][1]<0)
        joint=all(r["supported"] for r in primary)
    primary_gate=len(primary)==2 and all(r["gate"] for r in primary)
    rec=dict(status="COMPLETE" if primary_gate else "STOP_PRIMARY_SUPPORT",primary_joint=joint,source_replay=replay,prior196=replays,audits=audits,results=result,site_support=srows,diagnostics=diag,limits="Potential documented host profiles, not observed consumer responses or causal breadth effects")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    for n,rows in [("results",result),("support",srows),("diagnostics",diag),("audits",audits)]:pd.DataFrame(rows).to_csv(out/(n+".csv"),index=False)
    print("PRIOR_REPLAY",json.dumps(replays),flush=True)
    print("SUPPORT",json.dumps(srows,allow_nan=False),flush=True)
    print("AUDITS",json.dumps(audits,allow_nan=False),flush=True)
    print("RESULTS",json.dumps(result,allow_nan=False),flush=True)
    print("FINAL_STATUS",rec["status"],joint,flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
