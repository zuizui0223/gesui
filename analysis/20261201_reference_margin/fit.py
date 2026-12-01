#!/usr/bin/env python3
"""Retrospective descriptive reference-margin moderation; exact source replays."""
import argparse, collections, hashlib, importlib.util, io, json, pathlib, sys
import numpy as np
import pandas as pd
import requests
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261201_reference_rank"))
from rank_fit import rank_weights, arm_metrics, check

def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def reference(d):
    d=np.asarray(d,float); assert d.ndim==1 and d.sum()>0
    a=np.sort(d)[::-1]
    return dict(margin=float((a[0]-(a[1] if len(a)>1 else 0))/d.sum()),
                top=float(a[0]/d.sum()), richness=int((d>0).sum()))

def summary(x):
    x=np.asarray(x,float)
    return dict(n=int(len(x)),mean=float(x.mean()),min=float(x.min()),
                q25=float(np.quantile(x,.25)),median=float(np.median(x)),
                q75=float(np.quantile(x,.75)),max=float(x.max()))

def slope(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float)
    a=x-x.mean(axis=-1,keepdims=True);b=y-y.mean(axis=-1,keepdims=True)
    return np.sum(a*b,axis=-1)/np.sum(a*a,axis=-1)*.1

def cluster_boot(x,y,groups,rng):
    # Draw coordinate clusters with replacement, retaining all their sites.
    s=np.array([[len(g),x[g].sum(),y[g].sum(),(x[g]**2).sum(),(x[g]*y[g]).sum()] for g in groups])
    ix=rng.integers(0,len(groups),size=(10000,len(groups)))
    n,xx,yy,xx2,xy=s[ix].sum(axis=1).T
    return .1*(xy-xx*yy/n)/(xx2-xx**2/n)

def adjusted(site,y,controls):
    X=np.column_stack([site.margin.to_numpy(),*[site[k].to_numpy() for k in controls]])
    sd=X.std(axis=0);assert (sd>0).all()
    Z=np.column_stack([np.ones(len(X)),(X-X.mean(0))/sd])
    b,_,rank,s=np.linalg.lstsq(Z,site[y].to_numpy(),rcond=None)
    return dict(slope_per_0_1=float(b[1]/sd[0]*.1),rank=int(rank),n_columns=int(Z.shape[1]),condition=float(s[0]/s[-1]))

def nutnet(source,out):
    p=module("nutnet_loader",ROOT/"analysis/20261201_nutnet_winner/fit.py")
    raw,meta=p.load(source);_,_,old=p.make(raw,meta)
    d=raw[(raw.year_trt==4)&(raw.max_cover>0)].copy()
    assert len(d)==4934
    d["arm"]=d.trt.astype(str).str.strip().str.casefold();d["tax"]=d.standard_taxon.astype(str).str.strip()
    meta=meta.set_index("site_code")
    site=[]; coords=[]; block_rows=[]
    for site_id,g in d.groupby("site_code",sort=True):
        blocks=sorted(g.block.unique()); taxa=sorted(g.tax.unique());assert len(blocks)==3
        A=np.zeros((3,2,len(taxa)))
        for i,b in enumerate(blocks):
            for j,arm in enumerate(["control","npk"]):
                v=g[(g.block==b)&(g.arm==arm)]
                n=v["plot"].nunique();assert n>=1
                A[i,j]=(v.groupby("tax").max_cover.sum()/n).reindex(taxa,fill_value=0)
                assert A[i,j].sum()>0
        rows=[]
        for b in range(3):
            donor=A[[i for i in range(3) if i!=b],0].mean(0); w=rank_weights(donor)
            c,n=[arm_metrics(A[b,i],w) for i in (0,1)]
            r=reference(donor);r.update({"delta_"+k:n[k]-c[k] for k in c})
            for k in ("gap_share","leader_match","leader_share","max_share"):
                r["control_"+k]=c[k];r["npk_"+k]=n[k]
            np.testing.assert_allclose(r["delta_max_share"],r["delta_leader_share"]+r["delta_gap_share"],atol=1e-12,rtol=0)
            rows.append(r);block_rows.append(dict(site_index=len(site),block_index=b,**r))
        site.append({k:float(np.mean([r[k] for r in rows])) for k in rows[0]})
        coords.append((float(meta.loc[site_id,"Latitude"]),float(meta.loc[site_id,"Longitude"])))
    q=pd.DataFrame(site); assert len(q)==72 and len(block_rows)==216 and len(set(coords))==70
    replay={"delta_total":10.053518518518517,"delta_max_cover":11.211805555555557,"delta_max_share":.06329290510306836,"delta_leader_share":-.06860557044279819,"delta_gap_share":.13189847554586653,"delta_leader_match":-.15575396825396828}
    for k,v in replay.items(): np.testing.assert_allclose(q[k].mean(),v,atol=1e-10,rtol=0)
    q["log_richness"]=np.log(q.richness)
    groups=[np.flatnonzero([c==v for c in coords]) for v in sorted(set(coords))]
    rng=np.random.default_rng(20261201)
    idx=rng.integers(0,72,size=(20000,72))
    x=q.margin.to_numpy()
    results=[]
    primary={"delta_gap_share":-1,"delta_leader_match":1}
    endpoints=list(primary)+["control_gap_share","npk_gap_share","control_leader_match","npk_leader_match","delta_leader_share","delta_max_share"]
    for k in endpoints:
        y=q[k].to_numpy();b=float(slope(x,y))
        independent=np.linalg.lstsq(np.column_stack([np.ones(len(x)),x]),y,rcond=None)[0][1]*.1
        np.testing.assert_allclose(b,independent,atol=1e-12,rtol=0)
        boot=slope(x[idx],y[idx]);cb=cluster_boot(x,y,groups,rng)
        assert np.isfinite(boot).all() and np.isfinite(cb).all()
        qs=[.0125,.9875] if k in primary else [.025,.975]
        a=np.quantile(boot,qs);c=np.quantile(cb,qs)
        loo=np.array([slope(np.delete(x,i),np.delete(y,i)) for i in range(72)])
        r=dict(endpoint=k,slope_per_0_1=b,site_interval=a.tolist(),coordinate_interval=c.tolist(),
               interval_level=97.5 if k in primary else 95,loo=[float(loo.min()),float(loo.max())])
        if k in primary:
            sign=primary[k]
            r["expected_sign_support"]=bool(min(a*sign)>0 and min(c*sign)>0)
            r["adjusted"]={"richness":adjusted(q,k,["log_richness"]),"top":adjusted(q,k,["top"]),"both":adjusted(q,k,["log_richness","top"])}
        results.append(r)
    ordered=q.sort_values("margin",kind="stable")
    tertiles=[]
    for i in range(3):
        g=ordered.iloc[24*i:24*(i+1)]
        tertiles.append(dict(tertile=i+1,margin=summary(g.margin),n_sites=24,
                   **{k:float(g[k].mean()) for k in endpoints}))
    q.insert(0,"site_index",np.arange(72));q.to_csv(out/"nutnet_sites.csv",index=False)
    pd.DataFrame(block_rows).to_csv(out/"nutnet_blocks.csv",index=False)
    return dict(source_replay=replay,margin_sites=summary(q.margin),margin_blocks=summary([r["margin"] for r in block_rows]),results=results,tertiles=tertiles)

def china(out):
    p=module("china_rank",ROOT/"analysis/20261201_china_mesocosm_rank/fit.py")
    m=requests.get("https://api.figshare.com/v2/articles/11791287/versions/1",timeout=30);m.raise_for_status()
    j=m.json();assert j["id"]==11791287 and j["version"]==1
    f=[f for f in j["files"] if f["id"]==21519975];assert len(f)==1;f=f[0]
    assert f["computed_md5"]==p.MD5 and f["size"]==92415
    b=requests.get(f["download_url"],timeout=45);b.raise_for_status();b=b.content
    assert len(b)==92415 and hashlib.sha256(b).hexdigest()==p.SHA and hashlib.md5(b).hexdigest()==p.MD5
    d=pd.read_csv(io.BytesIO(b));assert d.shape==(576,76) and list(d.columns[:6])==p.META
    assert not d.isna().any().any()
    t=d[d["size"]=="total"].copy().sort_values("mesocosm");assert len(t)==64 and t.mesocosm.nunique()==64
    cols=list(d.columns[6:]);leaf=[k for k in cols if k not in p.PARENTS];assert len(leaf)==62
    children=[]
    for i,a in enumerate(p.PARENTS):
        end=cols.index(p.PARENTS[i+1]) if i+1<len(p.PARENTS) else len(cols)
        v=cols[cols.index(a)+1:end]
        if a in p.EXTRA:v=list(dict.fromkeys(v+p.EXTRA[a]))
        if a=="Others":v=[k for k in v if k not in set(sum(p.EXTRA.values(),[]))]
        np.testing.assert_array_equal(t[a],t[v].sum(axis=1))
        children+=v
    assert sorted(children)==sorted(leaf) and len(set(children))==62
    A=t[leaf].to_numpy(float);assert (A>=0).all() and np.all(A==np.floor(A)) and A.sum()==9311 and (A.sum(1)>0).all()
    sizes=d[d["size"]!="total"].groupby("mesocosm")[leaf].sum().reindex(t.mesocosm)
    dif=A-sizes.to_numpy();assert (dif!=0).sum()==2 and np.abs(dif).max()==1
    assert len(t.groupby(["week"]+p.FACTORS))==16 and (t.groupby(["week"]+p.FACTORS).size()==4).all()
    props={k:float(t[k].sum()/9311) for k in p.KNOWN_SHARE}
    assert not all(abs(props[k]-v)<=.000500001 for k,v in p.KNOWN_SHARE.items())
    winners=collections.Counter();ties=0
    for a in A:
        idx=np.flatnonzero(a==a.max());ties+=len(idx)>1
        winners.update(leaf[i] for i in idx)
    result={}
    expected={"nutrient":(-.014875191986305027,0.),"sediment":(.0476797411136978,0.),"flow":(.037433785210208965,0.)}
    for factor in p.FACTORS:
        others=["week"]+[k for k in p.FACTORS if k!=factor]
        margins=[]; donor_leaders=collections.Counter();cvals=[];nvals=[];diff=[]
        for _,g in t.groupby(others,sort=True):
            c=g[g[factor]==0][leaf].to_numpy(float);n=g[g[factor]==1][leaf].to_numpy(float)
            assert c.shape==n.shape==(4,62)
            for i in range(4):
                donor=np.delete(c,i,axis=0).mean(0);w=rank_weights(donor)
                margins.append(reference(donor)["margin"]);donor_leaders.update(leaf[z] for z in np.flatnonzero(w[0]>0))
                cm=arm_metrics(c[i],w);cvals.append(cm)
                for a in n:
                    nm=arm_metrics(a,w);nvals.append(nm)
                    diff.append([nm["max_share"]-cm["max_share"],nm["gap_share"]-cm["gap_share"]])
        np.testing.assert_allclose(np.mean(diff,axis=0),expected[factor],atol=1e-12,rtol=0)
        assert len(margins)==len(cvals)==32 and len(nvals)==128
        def audit(v):
            return dict(n=len(v),fraction_nonzero_gap=float(np.mean([r["gap_share"]>1e-12 for r in v])),
                        fraction_nonmatching=float(np.mean([r["leader_match"]<1-1e-12 for r in v])),
                        mean_match=float(np.mean([r["leader_match"] for r in v])),
                        mean_gap=float(np.mean([r["gap_share"] for r in v])))
        result[factor]=dict(margin=summary(margins),donor_leaders=dict(donor_leaders),control=audit(cvals),code1=audit(nvals))
    return dict(count=9311,strict_published_share_replay="FAIL_RETAINED",winner_counts=dict(winners),n_tied_units=ties,results=result)

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--source",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    assert check()
    r=dict(nutnet=nutnet(a.source,a.out),china=china(a.out),
           status="COMPLETE_DESCRIPTIVE_MODERATION",interpretation="Control reference not pretreatment. No causal modifier, tank inference or pooling.")
    (a.out/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("NUTNET",json.dumps(r["nutnet"],allow_nan=False),flush=True)
    print("CHINA",json.dumps(r["china"],allow_nan=False),flush=True)
    print("FINAL_STATUS",r["status"],flush=True)
