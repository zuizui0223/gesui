#!/usr/bin/env python3
"""Exact midpoint quantity accounting; no causal mediation or pooled effects."""
import argparse, hashlib, importlib.util, io, itertools, json, pathlib, sys
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261201_reference_rank"))
from rank_fit import rank_weights, check
SEED=20261201
PAT=np.array(list(itertools.product([0,1],repeat=3)),int)
PRIMARY=["reference_focal","reference_remainder","maximum_focal","maximum_remainder"]

def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def midpoint(x0,t0,x1,t1):
    assert t0>0 and t1>0 and -1e-12<=x0<=t0+1e-12 and -1e-12<=x1<=t1+1e-12
    p0,p1=x0/t0,x1/t1
    pbar=(p0+p1)/2;tbar=(t0+t1)/2
    a=(1-pbar)*(x1-x0)/tbar
    b=-pbar*((t1-x1)-(t0-x0))/tbar
    np.testing.assert_allclose(a+b,p1-p0,atol=2e-12,rtol=0)
    return float(a),float(b)

def match(a,w):
    v=(a==a.max()).astype(float);return float(v@w/v.sum())

def pair(c,n,w):
    t0,t1=float(c.sum()),float(n.sum());l0,l1=float(c@w),float(n@w)
    m0,m1=float(c.max()),float(n.max())
    a,b=midpoint(l0,t0,l1,t1);e,f=midpoint(m0,t0,m1,t1)
    g=(m1-l1)/t1-(m0-l0)/t0
    out=dict(reference_focal=a,reference_remainder=b,maximum_focal=e,maximum_remainder=f,
         reference_share=l1/t1-l0/t0,max_share=m1/t1-m0/t0,gap_share=g,
         total=t1-t0,reference_count=l1-l0,max_count=m1-m0,
         gap_count=(m1-l1)-(m0-l0),reference_rest=(t1-l1)-(t0-l0),
         maximum_rest=(t1-m1)-(t0-m0),leader_match=match(n,w)-match(c,w))
    np.testing.assert_allclose(out["max_share"],a+b+g,atol=2e-12,rtol=0)
    np.testing.assert_allclose(out["max_share"],e+f,atol=2e-12,rtol=0)
    np.testing.assert_allclose(out["total"],out["reference_count"]+out["reference_rest"],atol=2e-10,rtol=0)
    return out

def selftest():
    assert check()
    c=np.array([6.,3.,1.]);w=np.array([1.,0.,0.])
    q=pair(c,2*c,w);assert abs(q["max_share"])<1e-12 and q["reference_focal"]>0 and q["reference_remainder"]<0
    q=pair(c,np.array([9.,3.,1.]),w);assert q["reference_focal"]>0 and q["reference_remainder"]==0
    q=pair(c,np.array([6.,1.,1.]),w);assert q["reference_focal"]==0 and q["reference_remainder"]>0
    q=pair(c,np.array([6.,12.,1.]),w);assert q["gap_share"]>0
    rng=np.random.default_rng(91)
    for _ in range(100):
        a,b=rng.integers(0,100,size=(2,7)).astype(float);w=rank_weights(a)[0]
        x,y=pair(a,b,w),pair(b,a,w)
        np.testing.assert_allclose(list(x.values()),-np.array(list(y.values())),atol=1e-12,rtol=0)
    return True

def meanrows(rows):
    return {k:float(np.mean([r[k] for r in rows])) for k in rows[0]}

def nut_site(A):
    rows=[]
    for j in range(3):
        donor=A[[k for k in range(3) if k!=j],0,:].mean(0)
        rows.append(pair(A[j,0],A[j,1],rank_weights(donor)[0]))
    return meanrows(rows)

def nutnet(source,out):
    p=module("nutnet_source",ROOT/"analysis/20261201_nutnet_winner/fit.py")
    raw,meta=p.load(source);_,_,old=p.make(raw,meta)
    d=raw[(raw.year_trt==4)&(raw.max_cover>0)].copy();assert len(d)==4934
    d["arm"]=d.trt.astype(str).str.strip().str.casefold();d["tax"]=d.standard_taxon.astype(str).str.strip()
    meta=meta.set_index("site_code")
    B=[];coords=[];keys=None
    for sid,g in d.groupby("site_code",sort=True):
        blocks=sorted(g.block.unique());tax=sorted(g.tax.unique());assert len(blocks)==3
        A=np.zeros((3,2,len(tax)))
        for i,b in enumerate(blocks):
            for j,arm in enumerate(["control","npk"]):
                v=g[(g.block==b)&(g.arm==arm)];n=v["plot"].nunique();assert n>=1
                A[i,j]=(v.groupby("tax").max_cover.sum()/n).reindex(tax,fill_value=0)
                assert A[i,j].sum()>0
        rr=[]
        for pat in PAT:
            z=A.copy()
            for i,flag in enumerate(pat):
                if flag:z[i]=z[i,::-1]
            r=nut_site(z)
            if keys is None:keys=list(r)
            assert list(r)==keys
            rr.append(list(r.values()))
        B.append(rr);coords.append((float(meta.loc[sid,"Latitude"]),float(meta.loc[sid,"Longitude"])))
    B=np.asarray(B);assert B.shape==(72,8,len(keys)) and len(set(coords))==70
    point=B[:,0,:].mean(0);ix={k:i for i,k in enumerate(keys)}
    replay={"total":10.053518518518517,"max_count":11.211805555555557,
        "max_share":.06329290510306836,"reference_share":-.06860557044279819,
        "gap_share":.13189847554586653,"leader_match":-.15575396825396828}
    for k,v in replay.items():np.testing.assert_allclose(point[ix[k]],v,atol=1e-10,rtol=0)
    rng=np.random.default_rng(SEED);perm=rng.integers(0,8,(19999,72));boot=rng.integers(0,72,(20000,72))
    groups=[np.flatnonzero([x==c for x in coords]) for c in sorted(set(coords))]
    sizes=np.array([len(g) for g in groups]);cb=rng.integers(0,70,(10000,70));den=sizes[cb].sum(1)
    rows=[]
    for i,k in enumerate(keys):
        null=B[np.arange(72)[None,:],perm,i].mean(1)
        boots=B[boot,0,i].mean(1)
        s=np.array([B[g,0,i].sum() for g in groups]);cluster=s[cb].sum(1)/den
        lo,hi=np.quantile(boots,[.025,.975]);clo,chi=np.quantile(cluster,[.025,.975])
        r=dict(endpoint=k,estimate=float(point[i]),site95=[float(lo),float(hi)],coordinate95=[float(clo),float(chi)])
        if k in PRIMARY:
            up=(1+(null>=point[i]-1e-14).sum())/20000
            down=(1+(null<=point[i]+1e-14).sum())/20000
            r["p"]=float(min(1,2*min(up,down)))
        rows.append(r)
    by={r["endpoint"]:r for r in rows}
    for k,pv in zip(PRIMARY,multipletests([by[k]["p"] for k in PRIMARY],method="holm")[1]):
        r=by[k];r["holm_p"]=float(pv)
        sign=1 if r["estimate"]>0 else -1
        r["support"]=bool(pv<.05 and min(np.asarray(r["site95"])*sign)>0 and min(np.asarray(r["coordinate95"])*sign)>0)
    pd.DataFrame(rows).to_csv(out/"nutnet_results.csv",index=False)
    pd.DataFrame(B[:,0,:],columns=keys).to_csv(out/"nutnet_site_contrasts.csv",index=False)
    return dict(status="COMPLETE",sites=72,blocks=216,source_replay=replay,results=rows)

def china(out):
    import requests
    p=module("china_source",ROOT/"analysis/20261201_china_mesocosm_rank/fit.py")
    m=requests.get("https://api.figshare.com/v2/articles/11791287/versions/1",timeout=30);m.raise_for_status()
    j=m.json();assert j["id"]==11791287 and j["version"]==1
    f=[x for x in j["files"] if x["id"]==21519975];assert len(f)==1;f=f[0]
    assert f["computed_md5"]==p.MD5 and f["size"]==92415
    b=requests.get(f["download_url"],timeout=45);b.raise_for_status();b=b.content
    assert len(b)==92415 and hashlib.sha256(b).hexdigest()==p.SHA and hashlib.md5(b).hexdigest()==p.MD5
    d=pd.read_csv(io.BytesIO(b));assert d.shape==(576,76) and list(d.columns[:6])==p.META and not d.isna().any().any()
    t=d[d["size"]=="total"].copy().sort_values("mesocosm");assert len(t)==64 and t.mesocosm.nunique()==64
    cols=list(d.columns[6:]);leaf=[x for x in cols if x not in p.PARENTS];assert len(leaf)==62
    children=[]
    for i,a in enumerate(p.PARENTS):
        end=cols.index(p.PARENTS[i+1]) if i+1<len(p.PARENTS) else len(cols)
        v=cols[cols.index(a)+1:end]
        if a in p.EXTRA:v=list(dict.fromkeys(v+p.EXTRA[a]))
        if a=="Others":v=[x for x in v if x not in set(sum(p.EXTRA.values(),[]))]
        np.testing.assert_array_equal(t[a],t[v].sum(axis=1));children+=v
    assert sorted(children)==sorted(leaf) and len(set(children))==62
    A=t[leaf].to_numpy(float);assert (A>=0).all() and np.all(A==np.floor(A)) and A.sum()==9311 and (A.sum(1)>0).all()
    size=d[d["size"]!="total"].groupby("mesocosm")[leaf].sum().reindex(t.mesocosm)
    dif=A-size.to_numpy();assert (dif!=0).sum()==2 and np.abs(dif).max()==1
    props={k:float(t[k].sum()/9311) for k in p.KNOWN_SHARE}
    assert not all(abs(props[k]-v)<=.000500001 for k,v in p.KNOWN_SHARE.items())
    assert (t.groupby(["week"]+p.FACTORS).size()==4).all()
    old={"nutrient":(-4.96875,-4.5,-.014875191986305027),"sediment":(-32.84375,-8.625,.0476797411136978),"flow":(-14.71875,-1.,.037433785210208965)}
    rows=[];strata=[]
    for mode in ["native","merged_adult"]:
        data=t.copy();ks=leaf.copy()
        if mode=="merged_adult":
            for larva,adult in [("Elemidae","Elemidae_adult"),("Hydrophilidae","Hydrophilidae_adult")]:
                if larva in ks and adult in ks:data[larva]+=data[adult];ks.remove(adult)
        for factor in p.FACTORS:
            oth=["week"]+[x for x in p.FACTORS if x!=factor];rs=[]
            for key,g in data.groupby(oth,sort=True):
                c=g.loc[g[factor]==0,ks].to_numpy(float);n=g.loc[g[factor]==1,ks].to_numpy(float)
                assert c.shape==n.shape==(4,len(ks))
                v=[]
                for i in range(4):
                    w=rank_weights(np.delete(c,i,axis=0).mean(0))[0]
                    for x in n:v.append(pair(c[i],x,w))
                r=meanrows(v);r.update({k:int(x) for k,x in zip(oth,key)});rs.append(r)
                strata.append(dict(mode=mode,factor=factor,**r))
            assert len(rs)==8
            ends=list(v[0]);r=meanrows([{k:s[k] for k in ends} for s in rs])
            if mode=="native":
                np.testing.assert_allclose([r["total"],r["max_count"],r["max_share"]],old[factor],atol=1e-10,rtol=0)
                assert abs(r["gap_share"])<1e-12
            for k in ends:
                rows.append(dict(mode=mode,factor=factor,endpoint=k,estimate=r[k],
                    week2=float(np.mean([s[k] for s in rs if s["week"]==2])),
                    week3=float(np.mean([s[k] for s in rs if s["week"]==3]))))
    pd.DataFrame(rows).to_csv(out/"china_results.csv",index=False);pd.DataFrame(strata).to_csv(out/"china_strata.csv",index=False)
    return dict(status="COMPLETE_DESCRIPTIVE",counts=9311,strict_share_replay="FAIL_RETAINED",results=rows)

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--source",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True);assert selftest()
    r=dict(nutnet=nutnet(a.source,a.out),china=china(a.out),status="COMPLETE_EXPERIMENTS")
    (a.out/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("NUTNET",json.dumps(r["nutnet"],allow_nan=False),flush=True)
    print("CHINA",json.dumps(r["china"],allow_nan=False),flush=True)
    print("FINAL_STATUS",r["status"],flush=True)
