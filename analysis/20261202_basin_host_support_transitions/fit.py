#!/usr/bin/env python3
"""Exact edge support-transition allocation of plant-side basin convergence."""
import argparse,importlib.util,json,pathlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
def module(name,path):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
r=module("range",ROOT/"analysis/20261202_basin_host_range_allocation/fit.py")
q=r.qmod;h=r.h;p=r.p
assert p.blob((ROOT/"analysis/20261202_basin_host_range_allocation/fit.py").read_bytes())=="60bb7c88edc48a97ff48b56c5608e85f82984769"
NAMES=["unique_to_shared","unique_to_absent","shared_to_unique","shared_to_absent","absent_to_unique","absent_to_shared","shared_stable","unique_stable","unique_switch","absent_stable"]
def labels(a,b):
    u=(a==1)|(a==2);v=(b==1)|(b==2)
    masks=[u&(b==3),u&(b==0),(a==3)&v,(a==3)&(b==0),(a==0)&v,(a==0)&(b==3),(a==3)&(b==3),u&(a==b),u&v&(a!=b),(a==0)&(b==0)]
    assert np.all(np.sum(masks,axis=0)==1)
    return masks
def step(B,P0,P1,A,i,j,G):
    bi,pi=np.nonzero(A);V0=B[:,bi]*P0[:,pi];V1=B[:,bi]*P1[:,pi]
    L0=V0.sum(1);L1=V1.sum(1);nodes=np.unique(np.r_[i,j])
    if (L0[nodes]<=0).any() or (L1[nodes]<=0).any():return None
    V0=V0/np.where(L0>0,L0,1)[:,None];V1=V1/np.where(L1>0,L1,1)[:,None]
    cols={}
    for start in range(0,len(i),256):
        sl=slice(start,start+256);a=i[sl];b=j[sl]
        U,V=V0[a],V0[b];X,Y=V1[a],V1[b]
        s0=(U>0).astype(int)+2*(V>0);s1=(X>0).astype(int)+2*(Y>0)
        d0=.5*(np.sqrt(U)-np.sqrt(V))**2;d1=.5*(np.sqrt(X)-np.sqrt(Y))**2;delta=d1-d0
        ms=labels(s0,s1);tmp={}
        for name,m in zip(NAMES,ms):
            tmp[name]=(delta*m).sum(1)
            tmp[name+"_count"]=m.sum(1)
            tmp[name+"_mass0"]=(.5*(U+V)*m).sum(1)
            tmp[name+"_mass1"]=(.5*(X+Y)*m).sum(1)
            if G is not None:
                tmp[name+"_wide"]=(delta*m*(G[pi]==3)).sum(1)
        tmp["new_minus_lost"]=tmp["unique_to_shared"]-tmp["unique_to_absent"]
        tmp["changed_support"]=sum(tmp[n] for n in NAMES[:6]+["unique_switch"])
        tmp["stable_support"]=sum(tmp[n] for n in ["shared_stable","unique_stable","absent_stable"])
        tmp["plant"]=delta.sum(1)
        tmp["shared_count_change"]=(s1==3).sum(1)-(s0==3).sum(1)
        tmp["unique_count_change"]=((s1==1)|(s1==2)).sum(1)-((s0==1)|(s0==2)).sum(1)
        np.testing.assert_allclose(sum(tmp[n] for n in NAMES),tmp["plant"],atol=1e-12,rtol=0)
        np.testing.assert_allclose(tmp["changed_support"]+tmp["stable_support"],tmp["plant"],atol=1e-12,rtol=0)
        np.testing.assert_array_equal(sum(tmp[n+"_count"] for n in NAMES),np.full(len(a),len(bi)))
        for suf in ["mass0","mass1"]:np.testing.assert_allclose(sum(tmp[n+"_"+suf] for n in NAMES),1,atol=1e-12,rtol=0)
        if G is not None:tmp["wide_total"]=sum(tmp[n+"_wide"] for n in NAMES)
        for k,v in tmp.items():cols.setdefault(k,[]).append(v)
    out=pd.DataFrame({k:np.concatenate(v) for k,v in cols.items()})
    np.testing.assert_allclose(out.plant,q.edge_distance(B,P1,A,i,j)-q.edge_distance(B,P0,A,i,j),atol=1e-11,rtol=0)
    return out
def test():
    a=np.repeat(np.arange(4),4);b=np.tile(np.arange(4),4)
    assert sum(m.sum() for m in labels(a,b))==16
    # Complete bipartite, one butterfly, a formerly unique plant becomes shared.
    B=np.ones((2,1));A=np.ones((1,2));P0=np.array([[1.,1.],[0.,1.]]);P1=np.ones((2,2))
    z=step(B,P0,P1,A,np.array([0]),np.array([1]),np.array([3,3]))
    assert z.unique_to_shared.iloc[0]<0 and z.unique_to_absent.iloc[0]==0
    q.selftest()
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test();e=p.replay(work);cap=[];orig=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return orig(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=orig
    assert list(M)==["old","clarke","original1565"] and src["host_union"]==824
    BR,PR=q.raw_arrays(work,e,cap);d=e["d"];a=d.index[d.period=="2017-2019"];b=d.index[d.period=="2020-2022"]
    ab=d.loc[a,["h"]].assign(a=a).merge(d.loc[b,["h"]].assign(b=b),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();quality=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert (int(quality.sum()),len(set(nodes[quality])),len(set(nodes)))==(173,77,89)
    hg=sorted(set(nodes[quality]),key=lambda s:(p.hsh(s),s));gall=hg+sorted(set(nodes)-set(hg),key=lambda s:(p.hsh(s),s))
    fold=q0.h6.map({g:i%5 for i,g in enumerate(gall)}).to_numpy()
    ng,pres=r.membership(PR[early],np.flatnonzero(quality),nodes);assert len(ng)==77
    G=r.groups(pres.mean(0));assert np.bincount(G,minlength=4).tolist()==[18,78,225,503]
    modes={"rare20_50":None,"raw":(BR.astype(float),PR.astype(float)),"presence":((BR>0).astype(float),(PR>0).astype(float)),"rare10_25":(e["incl"](np.asarray(e["NB"])[:,None],BR,10),e["incl"](np.asarray(e["NP"])[:,None],PR,25))}
    expected={"quality":{"old":(-.034485537752268355,.001099296554023255,-.03014174189933776),"clarke":(-.02737058351012562,-.0005017993608204206,-.0239105696725937),"original1565":(-.027397577040929457,-.004530406378497492,None)},"all":{"old":(-.033190087835534586,-.000056656200371607504,None),"clarke":(-.02684840747635246,-.0019493679880730184,None),"original1565":(-.02592436530202722,-.004807978620255494,None)}}
    results=[];audits=[];tables=[];primary=[]
    for cohort,mask in [("quality",quality),("all",np.ones(len(quality),bool))]:
        ids=np.flatnonzero(mask);i,j,keys,Q,n=h.paired(q0,q1,ids,fold,e["K"])
        assert (len(i),len(Q),len(set(Q.a)|set(Q.b)))==({"quality":(5917,614,68),"all":(10652,729,79)}[cohort])
        w=h.bootweights(Q.a.to_numpy(),Q.b.to_numpy())
        for mode in modes:
            saved={}
            for cat,(B,P,A) in zip(M,cap):
                if cat=="original1565" and mode!="rare20_50":continue
                if modes[mode] is not None:B,P=modes[mode]
                gg=G if cat!="original1565" else None
                x=step(B[early],P[early],P[late],A,i,j,gg);y=step(B[late],P[early],P[late],A,i,j,gg)
                z=None if x is None or y is None else .5*(x+y)
                saved[cat]=z
                audits.append(dict(cohort=cohort,mode=mode,catalogue=cat,status="FIT" if z is not None else "STOP_ZERO_MASS"))
            if any(saved[k] is None for k in ["old","clarke"]):continue
            for cat,z in saved.items():
                if z is None:continue
                D=pd.concat([keys,z],axis=1).groupby(["country","a","b"],sort=True).mean().reset_index()
                assert D[["country","a","b"]].equals(Q[["country","a","b"]])
                if mode=="rare20_50":
                    ep,eb,ew=expected[cohort][cat];np.testing.assert_allclose(D.plant.mean(),ep,atol=1e-12,rtol=0)
                    B,P,A=cap[list(M).index(cat)]
                    t,_=q.components(B[early],B[late],P[early],P[late],A,i,j)
                    bcheck=pd.concat([keys,pd.DataFrame({"butterfly":t[:,6]})],axis=1).groupby(["country","a","b"]).mean().butterfly.mean()
                    np.testing.assert_allclose(bcheck,eb,atol=1e-12,rtol=0)
                    if ew is not None:np.testing.assert_allclose(D.wide_total.mean(),ew,atol=1e-12,rtol=0)
                tables.append(D.assign(cohort=cohort,mode=mode,catalogue=cat))
                Y=D[z.columns].to_numpy();bs=h.bootmean(Y,w)
                for k,name in enumerate(z.columns):
                    loo=[float(D.loc[D.country!=c,name].mean()) for c in sorted(set(D.country))]
                    rec=dict(cohort=cohort,mode=mode,catalogue=cat,endpoint=name,estimate=float(Y[:,k].mean()),ci95=np.quantile(bs[:,k],[.025,.975]).tolist(),ci98_75=np.quantile(bs[:,k],[.00625,.99375]).tolist(),country_equal=float(D.groupby("country")[name].mean().mean()),leave_country_range=[min(loo),max(loo)])
                    if cohort=="quality" and mode=="rare20_50" and cat in ["old","clarke"] and name in ["unique_to_shared","new_minus_lost"]:
                        rec["supported"]=bool(rec["ci98_75"][1]<0);primary.append(rec)
                    results.append(rec)
    assert len(primary)==4
    receipt=dict(status="COMPLETE",joint=all(v["supported"] for v in primary),source=src,audits=audits,results=results,limits="Support transition accounting of record-based potential links; no actual colonization or extirpation, realized interactions or causal sewage.")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(results).to_csv(out/"results.csv",index=False);pd.concat(tables,ignore_index=True).to_csv(out/"dyads.csv",index=False)
    print("AUDITS",json.dumps(audits),flush=True)
    print("RESULTS",json.dumps([v for v in results if v["endpoint"] in NAMES+["plant","new_minus_lost","changed_support","stable_support","shared_count_change","unique_count_change","wide_total"]],allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",receipt["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
