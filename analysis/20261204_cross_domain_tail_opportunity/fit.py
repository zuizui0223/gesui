#!/usr/bin/env python3
"""Common mass-weighted tail opportunity, separate UK and NutNet estimands."""
import argparse,hashlib,importlib.util,itertools,json,pathlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
SEED=20261204
KS=[1,3,5]
MS=[10,20,50]
def module(name,path,sha):
    b=path.read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==sha
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def incl(p,m):
    assert np.isfinite(p).all() and (p>=0).all() and (p<=1+1e-12).all()
    p=np.clip(p,0,1)
    with np.errstate(divide="ignore"):
        v=-np.expm1(m*np.log1p(-p))
    np.testing.assert_allclose(v,1-(1-p)**m,atol=1e-12,rtol=0)
    return v
def measure(A,N,m):
    A=np.asarray(A,float);N=np.asarray(N,float)
    assert A.ndim==2 and (A>=0).all() and (N>0).all() and (A.sum(1)<=N+1e-9).all()
    order=np.argsort(-A,axis=1,kind="stable");x=incl(A/N[:,None],m);F=x.sum(1)
    z={"F":F,"raw_richness":(A>0).sum(1),"total_mass":N,"max_mass":A.max(1),"max_share":A.max(1)/N}
    rows=np.arange(len(A))[:,None]
    for k in KS:
        ix=order[:,:k];R=A.copy();R[rows,ix]=0
        removed=A[rows,ix].sum(1);M=np.maximum(0,N-removed)
        U=(x*(R>0)).sum(1);L=F-U
        prob=np.divide(R,M[:,None],out=np.zeros_like(R),where=M[:,None]>0)
        C=incl(prob,m).sum(1);P=C-U
        assert (P>=-1e-10).all()
        empty=(R.sum(1)==0)
        assert (C[empty]==0).all()
        z.update({f"C{k}":C,f"L{k}":L,f"P{k}":P,f"U{k}":U,f"empty{k}":empty.astype(float),f"tail_mass{k}":M/N,f"tail_richness{k}":(R>0).sum(1)})
    v=pd.DataFrame(z);identities(v)
    return v
def identities(v):
    for k in KS:
        np.testing.assert_allclose(v["F"],v[f"L{k}"]+v[f"C{k}"]-v[f"P{k}"],atol=1e-8,rtol=0)
        np.testing.assert_allclose(v[f"U{k}"],v[f"C{k}"]-v[f"P{k}"],atol=1e-8,rtol=0)
def test():
    a=np.array([[10.,0,0,0,0,0],[2.,2,2,2,2,2],[4.,3,2,1,0,0]])
    v=measure(a,a.sum(1),20)
    assert v.C5.iloc[0]==0 and v.C5.iloc[1]==1 and v.C5.iloc[2]==0
    assert v.empty5.tolist()==[1,0,1]
    q=measure(a,a.sum(1)+3,20)
    assert q.C5.iloc[0]==0
def boot_gain(g):
    g=g.sort_values("region");L=g[["base","full"]].to_numpy();a,b=L.mean(0)
    if a<=1e-20:return dict(status="STOP_CONSTANT")
    bs=L[np.random.default_rng(SEED).integers(0,len(L),(10000,len(L)))].mean(1)
    v=100*(1-bs[:,1]/bs[:,0])
    return dict(status="FIT",gain=float(100*(1-b/a)),ci95=np.quantile(v,[.025,.975]).tolist(),ci98_75=np.quantile(v,[.00625,.99375]).tolist(),negative_regions=int((g.coef<0).sum()),improved_regions=int((g.full<g.base).sum()),coefs=g.coef.tolist())
def river(work,out):
    p=module("uk212",ROOT/"analysis/20261203_chempop_dominance_remaining_pool/fit.py","9c0bdd008beedad24e0cb3749e69671150f0c1a0")
    p.test();d,ag,M,raw,log,scores,orders,wrapper,hashes=p.p.p.load(work)
    assert (len(d),len(ag),ag.site_region_id.nunique())==(1152,700,279)
    mask=M.columns.to_numpy(str)!="__UNKNOWN_FAMILY_COUNT__";A=M.to_numpy(float)[:,mask];N=M.sum(1).to_numpy(float);assert A.shape[1]==153
    np.testing.assert_allclose(A.max(1)/A.sum(1),d.top_share,atol=1e-12,rtol=0)
    np.testing.assert_allclose(p.inclusion(A,N,50).sum(1),d.rare50,atol=1e-10,rtol=0)
    regs=sorted(k for k,v in d.groupby("region").site_region_id.nunique().items() if v>=10)
    ids=np.flatnonzero(d.region.isin(regs));assert len(ids)==1147 and len(regs)==6
    results=[];loss=[];audit=[]
    for m in MS:
        Z=measure(A[ids],N[ids],m);a=p.agg(d,Z,ids);assert (len(a),a.site_region_id.nunique())==(695,274)
        cols=list(Z.columns);Y=a[cols].to_numpy(float);identities(a)
        # Some empty-tail endpoints are constant; do not fit them.
        active=[k for k in cols if np.ptp(a[k])>1e-12]
        wls={k:p.p.p.prev.regression(a,k) for k in active}
        if m==20:np.testing.assert_allclose(wls["C1"]["beta"],-.5939480515061278,atol=1e-8,rtol=0)
        identities({k:wls[k]["beta"] if k in wls else 0. for k in cols})
        for k in KS:
            keep=Z[f"empty{k}"].to_numpy()==0
            audit.append(dict(m=m,k=k,empty=int((~keep).sum()),retained=len(ids),nonempty_sample_mean=float(Z.loc[keep,f"C{k}"].mean()) if keep.any() else None))
        for r in regs:
            te=np.flatnonzero(a.region.eq(r));tr=np.flatnonzero((~a.region.eq(r)&~a.site.isin(a.site.iloc[te])).to_numpy())
            assert len(set(a.site.iloc[tr]))>=70 and len(set(a.site.iloc[te]))>=10
            X=a[p.BASE].to_numpy(float);w=p.BASE.index("edf_log1p");E=X[:,w];C=a[p.CHEM].to_numpy(float);V=p.design(a,tr)
            B=np.delete(X,w,axis=1)
            for mode,base,full in [("chem_after_edf",np.column_stack([B,E]),np.column_stack([B,E,V])),("edf_after_separate_chem",np.column_stack([B,C]),np.column_stack([B,C,E]))]:
                u,_=p.predict(base,Y,tr,te,a.site_region_id.to_numpy());v,c=p.predict(full,Y,tr,te,a.site_region_id.to_numpy())
                for x in [u,v,c]:identities({k:x[...,j] for j,k in enumerate(cols)})
                def ls(x):
                    return pd.DataFrame(x,columns=cols).assign(site=a.site_region_id.iloc[te].to_numpy()).groupby("site").mean().mean()
                l0=ls((Y[te]-u)**2);l1=ls((Y[te]-v)**2)
                for j,k in enumerate(cols):loss.append(dict(m=m,mode=mode,region=r,endpoint=k,base=float(l0[k]),full=float(l1[k]),coef=float(c[j])))
        df=pd.DataFrame([x for x in loss if x["m"]==m])
        for (mode,ep),g in df.groupby(["mode","endpoint"]):
            v=boot_gain(g);v.update(m=m,mode=mode,endpoint=ep,wls=wls.get(ep))
            if m==20 and mode=="chem_after_edf" and ep=="C1":
                np.testing.assert_allclose(v["gain"],6.328017642104533,atol=1e-8,rtol=0)
            if m==20 and mode=="chem_after_edf" and ep in ["C3","C5"]:
                v["supported"]=bool(v["status"]=="FIT" and wls[ep]["beta"]<0 and wls[ep]["p"]<.0125 and v["negative_regions"]==6 and v["improved_regions"]>=5 and v["ci98_75"][0]>0)
            results.append(v)
    pd.DataFrame(loss).to_csv(out/"region_losses.csv",index=False)
    return dict(status="COMPLETE",domain="UK",source_wrapper=wrapper,source_35_members=hashes,audit=audit,results=results)
def grass(source,out):
    p=module("nut188",ROOT/"analysis/20261201_nutnet_winner/fit.py","b55ff2af4e19c07dad7832d285f98f51f82f423d")
    d,meta=p.load(source);_,_,old=p.make(d,meta)
    d=d[(d.year_trt==4)&(d.max_cover>0)].copy();assert len(d)==4934
    d["tax"]=d.standard_taxon.astype(str).str.strip();d["arm"]=d.trt.astype(str).str.strip().str.casefold()
    meta=meta.set_index("site_code");A=[];coords=[];countries=[]
    for sid,g in d.groupby("site_code",sort=True):
        tx=sorted(g.tax.unique());blocks=sorted(g.block.unique());assert len(blocks)==3
        X=np.zeros((3,2,len(tx)))
        for i,b in enumerate(blocks):
            for j,arm in enumerate(["control","npk"]):
                h=g[(g.block==b)&(g.arm==arm)];n=h["plot"].nunique();assert n>=1
                X[i,j]=(h.groupby("tax").max_cover.sum()/n).reindex(tx,fill_value=0).to_numpy()
        assert (X.sum(2)>0).all()
        A.append(X);coords.append((float(meta.loc[sid,"Latitude"]),float(meta.loc[sid,"Longitude"])));countries.append(sid.rsplit(".",1)[-1].lower())
    assert len(A)==72 and len(set(coords))==70
    pats=np.array(list(itertools.product([0,1],repeat=3)),int)
    rng=np.random.default_rng(SEED);perms=rng.integers(0,8,(19999,72));boots=rng.integers(0,72,(20000,72))
    groups=[np.flatnonzero([x==c for x in coords]) for c in sorted(set(coords))]
    cb=rng.integers(0,70,(10000,70));den=np.array([len(x) for x in groups])[cb].sum(1)
    results=[];audit=[];site_rows=[]
    for m in MS:
        block=[];cond={k:[] for k in KS}
        for x in A:
            f=measure(x.reshape(6,-1),x.reshape(6,-1).sum(1),m);cols=list(f.columns);v=f.to_numpy().reshape(3,2,-1)
            diff=v[:,1]-v[:,0]
            block.append(diff)
            for k in KS:
                keep=(f[f"empty{k}"].to_numpy().reshape(3,2)==0).all(1)
                if keep.any():cond[k].append(float(diff[keep,cols.index(f"C{k}")].mean()))
                audit.append(dict(m=m,k=k,control_empty=int(f[f"empty{k}"].to_numpy()[::2].sum()),npk_empty=int(f[f"empty{k}"].to_numpy()[1::2].sum()),paired_nonempty=int(keep.sum())))
        D=np.asarray(block);assert D.shape==(72,3,len(cols))
        B=np.einsum("pb,sbk->spk",1-2*pats,D)/3
        point=B[:,0,:].mean(0);idx={k:i for i,k in enumerate(cols)}
        for k,e in [("total_mass",10.053518518518517),("max_mass",11.211805555555557),("max_share",.06329290510306836)]:np.testing.assert_allclose(point[idx[k]],e,atol=1e-10,rtol=0)
        identities({k:point[i] for i,k in enumerate(cols)})
        site_rows.extend(dict(m=m,site_index=s,**{k:float(B[s,0,i]) for i,k in enumerate(cols)}) for s in range(72))
        for i,k in enumerate(cols):
            null=B[np.arange(72)[None,:],perms,i].mean(1);boot=B[boots,0,i].mean(1)
            sums=np.array([B[g,0,i].sum() for g in groups]);cboot=sums[cb].sum(1)/den
            pval=float(min(1,2*min((1+(null>=point[i]-1e-14).sum())/20000,(1+(null<=point[i]+1e-14).sum())/20000)))
            country_equal=float(pd.DataFrame({"c":countries,"x":B[:,0,i]}).groupby("c").x.mean().mean())
            r=dict(m=m,endpoint=k,estimate=float(point[i]),p=pval,site95=np.quantile(boot,[.025,.975]).tolist(),site98_75=np.quantile(boot,[.00625,.99375]).tolist(),coord98_75=np.quantile(cboot,[.00625,.99375]).tolist(),country_equal=country_equal)
            if m==20 and k in ["C3","C5"]:r["supported"]=bool(point[i]<0 and pval<.0125 and r["site98_75"][1]<0 and r["coord98_75"][1]<0)
            results.append(r)
        for k in KS:
            audit.append(dict(m=m,k=k,conditional_nonempty_site_mean=float(np.mean(cond[k])) if cond[k] else None,conditional_nonempty_sites=len(cond[k])))
    pd.DataFrame(site_rows).to_csv(out/"site_contrasts.csv",index=False)
    return dict(status="COMPLETE",domain="NutNet",source_sha=p.SOURCE_SHA,sites=72,blocks=216,audit=audit,results=results)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--domain",choices=["river","grass"],required=True);ap.add_argument("--source",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);v=ap.parse_args();v.out.mkdir(parents=True,exist_ok=True);test()
    r=river(v.source,v.out) if v.domain=="river" else grass(v.source,v.out)
    primary=[x for x in r["results"] if "supported" in x];assert len(primary)==2
    r["joint"]=all(x["supported"] for x in primary)
    (v.out/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n");pd.DataFrame(r["results"]).to_csv(v.out/"results.csv",index=False)
    print("AUDIT",json.dumps(r["audit"] if v.domain=="river" else [x for x in r["audit"] if "conditional_nonempty_sites" in x],allow_nan=False),flush=True)
    if v.domain=="grass":
        print("EMPTY_TOTALS",json.dumps(pd.DataFrame([x for x in r["audit"] if "control_empty" in x]).groupby(["m","k"])[["control_empty","npk_empty","paired_nonempty"]].sum().reset_index().to_dict(orient="records")),flush=True)
    print("RESULTS",json.dumps([x for x in r["results"] if x["m"]==20 or x["endpoint"] in ["C1","C3","C5"]],allow_nan=False),flush=True)
    print("FINAL_STATUS",r["status"],r["joint"],flush=True)
