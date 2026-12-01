#!/usr/bin/env python3
"""Functional-group decomposition of independent-reference dominance gaps."""
import argparse, importlib.util, itertools, json, pathlib, sys
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261201_reference_rank"))
from rank_fit import rank_weights,check
GROUPS=["CACTUS","FORB","GRAMINOID","GRASS","LEGUME","UNKNOWN","WOODY"]
PAT=np.array(list(itertools.product([0,1],repeat=3)),int)
PRIMARY=["signed_gap","group_gap"]
def module(name,path):
    s=importlib.util.spec_from_file_location(name,path)
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
def winner(a):
    v=(a==a.max()).astype(float);return v/v.sum()
def endpoint(a,donor,groups):
    a=np.asarray(a,float);donor=np.asarray(donor,float)
    assert a.sum()>0 and donor.sum()>0
    T=float(a.sum());m=float(a.max());w=rank_weights(donor)[0];u=winner(a)
    W=np.outer(u,w);g=W*((m-a)/T)[None,:]
    group_idx=np.array([GROUPS.index(k) for k in groups])
    K=np.eye(len(GROUPS))[group_idx]
    tab=K.T@g@K
    pair=K.T@W@K
    ui=GROUPS.index("UNKNOWN");known=np.ones((len(GROUPS),len(GROUPS)),bool);known[ui,:]=False;known[:,ui]=False
    eq=np.eye(len(GROUPS),dtype=bool)
    same=float(tab[known&eq].sum());diff=float(tab[known&~eq].sum());unknown=float(tab[~known].sum())
    gap=(m-float(a@w))/T
    np.testing.assert_allclose(same+diff+unknown,gap,atol=1e-12,rtol=0)
    np.testing.assert_allclose(tab.sum(),gap,atol=1e-12,rtol=0)
    np.testing.assert_allclose(pair.sum(),1.,atol=1e-12,rtol=0)
    G=a@K;D=donor@K;gw=rank_weights(D)[0];gu=winner(G)
    gr=float(G@gw/T);gm=float(G.max()/T)
    r=dict(total=T,max_count=m,ref_count=float(a@w),max_share=m/T,ref_share=float(a@w/T),
      gap=gap,taxon_match=float(u@w),same_gap=same,different_gap=diff,unknown_gap=unknown,signed_gap=same-diff,
      signed_unknown_as_same=same-diff+unknown,signed_unknown_as_different=same-diff-unknown,
      same_match=float(pair[known&eq].sum()),different_match=float(pair[known&~eq].sum()),unknown_match=float(pair[~known].sum()),
      group_max_share=gm,group_ref_share=gr,group_gap=gm-gr,group_match=float(gu@gw))
    for i,k in enumerate(GROUPS):
        for j,h in enumerate(GROUPS):
            r["pair:"+h+"->"+k]=float(tab[i,j])
    return r
def selftest():
    assert check()
    z=endpoint([1,3,0],[4,1,0],["GRASS","FORB","UNKNOWN"])
    np.testing.assert_allclose([z["same_gap"],z["different_gap"],z["gap"]],[0,.5,.5],atol=1e-12)
    z=endpoint([1,3,3],[4,1,0],["GRASS","GRASS","UNKNOWN"])
    np.testing.assert_allclose([z["same_gap"],z["unknown_gap"],z["gap"]],[1/7,1/7,2/7],atol=1e-12)
    return True
def site(A,g):
    rows=[]
    for b in range(3):
        D=A[[k for k in range(3) if k!=b],0].mean(0)
        c,n=[endpoint(A[b,i],D,g) for i in (0,1)]
        r={k:n[k]-c[k] for k in c}
        r["mean_gap"]=(n["gap"]+c["gap"])/2
        r["mean_unknown"]=(n["unknown_gap"]+c["unknown_gap"])/2
        for k in ["gap","same_gap","different_gap","unknown_gap","group_gap","group_match"]:
            r["control_"+k]=c[k];r["npk_"+k]=n[k]
        rows.append(r)
    return {k:float(np.mean([z[k] for z in rows])) for k in rows[0]}
def summarize(B,keys,coords,mode):
    assert B.shape==(72,8,len(keys));point=B[:,0,:].mean(0)
    by={k:i for i,k in enumerate(keys)}
    replay={"total":10.053518518518517,"max_count":11.211805555555557,
      "max_share":.06329290510306836,"ref_share":-.06860557044279819,
      "gap":.13189847554586653,"taxon_match":-.15575396825396828}
    for k,v in replay.items():np.testing.assert_allclose(point[by[k]],v,atol=1e-10,rtol=0)
    coverage=1-point[by["mean_unknown"]]/point[by["mean_gap"]]
    rng=np.random.default_rng(20261201);perm=rng.integers(0,8,(19999,72));boot=rng.integers(0,72,(20000,72))
    groups=[np.flatnonzero([q==c for q in coords]) for c in sorted(set(coords))]
    sizes=np.array([len(g) for g in groups]);cb=rng.integers(0,70,(10000,70));den=sizes[cb].sum(1)
    rows=[]
    for i,k in enumerate(keys):
        null=B[np.arange(72)[None,:],perm,i].mean(1)
        bs=B[boot,0,i].mean(1)
        su=np.array([B[g,0,i].sum() for g in groups]);cs=su[cb].sum(1)/den
        r=dict(mode=mode,endpoint=k,estimate=float(point[i]),site95=np.quantile(bs,[.025,.975]).tolist(),
          coordinate95=np.quantile(cs,[.025,.975]).tolist())
        if k in PRIMARY:
            up=(1+(null>=point[i]-1e-14).sum())/20000;down=(1+(null<=point[i]+1e-14).sum())/20000
            r["p"]=float(min(1.,2*min(up,down)))
        rows.append(r)
    m={r["endpoint"]:r for r in rows}
    for k,pv in zip(PRIMARY,multipletests([m[k]["p"] for k in PRIMARY],method="holm")[1]):
        r=m[k];r["holm_p"]=float(pv);sg=np.sign(r["estimate"])
        r["supported"]=bool(coverage>=.8 and pv<.05 and sg!=0 and min(sg*np.array(r["site95"]))>0 and min(sg*np.array(r["coordinate95"]))>0)
    return dict(mode=mode,known_gap_coverage=float(coverage),coverage_gate=bool(coverage>=.8),source_replay=replay,results=rows)
def main(source,out):
    out.mkdir(parents=True,exist_ok=True);assert selftest()
    p=module("nutnet_source",ROOT/"analysis/20261201_nutnet_winner/fit.py")
    raw,meta=p.load(source);_,_,replay=p.make(raw,meta)
    d=raw[(raw.year_trt==4)&(raw.max_cover>0)].copy();assert len(d)==4934
    d["arm"]=d.trt.astype(str).str.strip().str.casefold();d["tax"]=d.standard_taxon.astype(str).str.strip()
    d["group"]=d.functional_group.fillna("UNKNOWN").astype(str).str.strip().str.upper()
    assert set(d.group)<=set(GROUPS)
    meta=meta.set_index("site_code");coords=[];sites=[]
    for sid,g in d.groupby("site_code",sort=True):
        blocks=sorted(g.block.unique());tax=sorted(g.tax.unique());assert len(blocks)==3
        groups=[]
        for k in tax:
            vv=set(g.loc[g.tax==k,"group"]);groups.append(next(iter(vv)) if len(vv)==1 and "UNKNOWN" not in vv else "UNKNOWN")
        A=np.zeros((3,2,len(tax)))
        for i,b in enumerate(blocks):
            for j,arm in enumerate(["control","npk"]):
                v=g[(g.block==b)&(g.arm==arm)];n=v["plot"].nunique();assert n>=1
                A[i,j]=(v.groupby("tax").max_cover.sum()/n).reindex(tax,fill_value=0)
                assert A[i,j].sum()>0
        sites.append((A,groups));coords.append((float(meta.loc[sid,"Latitude"]),float(meta.loc[sid,"Longitude"])))
    assert len(sites)==72 and len(set(coords))==70
    summaries=[];allrows=[]
    for mode in ["native","merged_graminoid"]:
        B=[];keys=None
        for A,groups in sites:
            g=[("GRASS" if x=="GRAMINOID" else x) for x in groups] if mode=="merged_graminoid" else groups
            rr=[]
            for pat in PAT:
                z=A.copy()
                for i,flag in enumerate(pat):
                    if flag:z[i]=z[i,::-1]
                r=site(z,g)
                if keys is None:keys=list(r)
                assert keys==list(r)
                rr.append(list(r.values()))
            B.append(rr)
        B=np.asarray(B);s=summarize(B,keys,coords,mode);summaries.append(s);allrows.extend(s["results"])
        pd.DataFrame(B[:,0,:],columns=keys).to_csv(out/("sites_"+mode+".csv"),index=False)
        print("GROUP_GAP",json.dumps(dict(mode=mode,coverage=s["known_gap_coverage"],results=[r for r in s["results"] if not r["endpoint"].startswith("pair:")]),allow_nan=False),flush=True)
    pd.DataFrame(allrows).to_csv(out/"results.csv",index=False)
    r=dict(status="COMPLETE",source_replay=replay,sites=72,blocks=216,summaries=summaries,limits=["native broad group labels","not biological function","not temporal turnover or causal sewage"])
    (out/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("FINAL_STATUS COMPLETE",flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--source",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.source,a.out)
