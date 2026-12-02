#!/usr/bin/env python3
"""Exact additive overlap/normalization accounting on the fixed basin panel."""
import argparse,importlib.util,json,pathlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
def module(name,path):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
f=module("fixed_effort",ROOT/"analysis/20261202_basin_fixed_effort_sharing/fit.py")
p=f.p;h=f.h;q=f.q
assert p.blob((ROOT/"analysis/20261202_basin_fixed_effort_sharing/fit.py").read_bytes())=="8871d09657c20c077db3d30f86fd2e61d6f7a119"
NAMES=["D","J","T","R","Lmean","BCnorm","BCraw","cosine","S","union","sharing"]
def state(B,P,A,i,j,prob=True):
    bi,pi=np.nonzero(A)
    X=B[:,bi]*P[:,pi];L=X.sum(1)
    assert (L[np.unique(np.r_[i,j])]>0).all()
    a,b=X[i],X[j];la,lb=L[i],L[j]
    J=(np.sqrt(a*b)).sum(1);T=np.sqrt(la*lb);R=1/T
    D=1-J*R
    direct=.5*((np.sqrt(a/la[:,None])-np.sqrt(b/lb[:,None]))**2).sum(1)
    np.testing.assert_allclose(D,direct,atol=1e-11,rtol=0)
    np.testing.assert_allclose(D,q.edge_distance(B,P,A,i,j),atol=1e-11,rtol=0)
    bc=.5*np.abs(a/la[:,None]-b/lb[:,None]).sum(1)
    br=np.abs(a-b).sum(1)/(la+lb)
    cos=1-(a*b).sum(1)/np.sqrt((a*a).sum(1)*(b*b).sum(1))
    if prob:
        S=(a*b).sum(1);U=la+lb-S
        z=f.state(B,P,A,i,j)
        np.testing.assert_allclose(np.column_stack([S,U,S/U]),z[:,[0,2,3]],atol=1e-10,rtol=0)
        share=S/U
    else:S=np.zeros(len(i));U=S.copy();share=S.copy()
    return np.column_stack([D,J,T,R,.5*(la+lb),bc,br,cos,S,U,share])
def split(a,b):
    x=-.5*(a[:,3]+b[:,3])*(b[:,1]-a[:,1])
    y=-.5*(a[:,1]+b[:,1])*(b[:,3]-a[:,3])
    np.testing.assert_allclose(x+y,b[:,0]-a[:,0],atol=1e-11,rtol=0)
    return np.column_stack([x,y])
def four(B0,B1,P0,P1,A,i,j,prob=True):
    a,b,c,d=[state(B,P,A,i,j,prob) for B,P in [(B0,P0),(B0,P1),(B1,P0),(B1,P1)]]
    pl=.5*(b-a+d-c);bu=.5*(c-a+d-b)
    ps=.5*(split(a,b)+split(c,d));bs=.5*(split(a,c)+split(b,d))
    # Raw-count sensitivity has masses up to many millions. Check the same identity
    # on a per-element scale, not against a fixed absolute tolerance on counts.
    scale=np.maximum(1.,np.abs(a)+np.abs(b)+np.abs(c)+np.abs(d))
    np.testing.assert_allclose((pl+bu-(d-a))/scale,0.,atol=2e-15,rtol=0)
    np.testing.assert_allclose((pl+bu)[:,0],(d-a)[:,0],atol=1e-11,rtol=0)
    np.testing.assert_allclose(ps.sum(1),pl[:,0],atol=1e-11,rtol=0)
    np.testing.assert_allclose(bs.sum(1),bu[:,0],atol=1e-11,rtol=0)
    z=pd.DataFrame(np.column_stack([a,d,d-a,pl,bu,ps,bs,ps[:,1]-ps[:,0]]),columns=[s+"_"+k for s in ["early","late","delta","plant","butterfly"] for k in NAMES]+["plant_overlap","plant_normalization","butterfly_overlap","butterfly_normalization","plant_norm_minus_overlap"])
    if not prob:z=z.drop(columns=[s+"_"+k for s in ["early","late","delta","plant","butterfly"] for k in ["S","union","sharing"]])
    return z
def test():
    f.test()
    a=np.array([[.5,1,2,.5]]);b=np.array([[.2,.8,1,.8]])
    # D must equal 1-J*R; fix synthetic first columns.
    a[:,0]=1-a[:,1]*a[:,3];b[:,0]=1-b[:,1]*b[:,3]
    np.testing.assert_allclose(split(a,b).sum(1),b[:,0]-a[:,0],atol=1e-12)
    B=np.ones((2,1));A=np.ones((1,2));P=np.array([[.5,.2],[.1,.8]])
    x=four(B,B,P,P*.5,A,np.array([0]),np.array([1]))
    assert abs(x.plant_D.iloc[0])<1e-12 and x.plant_overlap.iloc[0]>0 and x.plant_normalization.iloc[0]<0
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test();e=p.replay(work);cap=[];orig=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return orig(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=orig
    assert list(M)==["old","clarke","original1565"] and src["host_union"]==824 and src["common_consumers"]==94
    BR,PR=q.raw_arrays(work,e,cap);d=e["d"];a=d.index[d.period=="2017-2019"];b=d.index[d.period=="2020-2022"]
    ab=d.loc[a,["h"]].assign(a=a).merge(d.loc[b,["h"]].assign(b=b),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();qual=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert (int(qual.sum()),len(set(nodes[qual])),len(set(nodes)))==(173,77,89)
    hg=sorted(set(nodes[qual]),key=lambda s:(p.hsh(s),s));gall=hg+sorted(set(nodes)-set(hg),key=lambda s:(p.hsh(s),s))
    fold=q0.h6.map({g:i%5 for i,g in enumerate(gall)}).to_numpy()
    NB=np.asarray(e["NB"]);NP=np.asarray(e["NP"])
    modes={"rare20_50":None,"binary":((BR>0).astype(float),(PR>0).astype(float)),"raw":(BR.astype(float),PR.astype(float)),"rare10_25":(e["incl"](NB[:,None],BR,10),e["incl"](NP[:,None],PR,25))}
    results=[];tables=[];primary=[]
    exp={"old":[-.034485537752268355,-.023013596973116755,-.0015819374087099],"clarke":[-.02737058351012562,-.03902461223135143,-.0013073085341010204]}
    for cohort,mask in [("quality",qual),("all",np.ones(len(qual),bool))]:
        ids=np.flatnonzero(mask);i,j,keys,Q,n=h.paired(q0,q1,ids,fold,e["K"])
        assert (len(i),len(Q),len(set(Q.a)|set(Q.b)))==({"quality":(5917,614,68),"all":(10652,729,79)}[cohort])
        w=h.bootweights(Q.a.to_numpy(),Q.b.to_numpy())
        for mode,override in modes.items():
            for cat,(B,P,A) in zip(M,cap):
                if cat=="original1565" and mode!="rare20_50":continue
                if override is not None:B,P=override
                z=four(B[early],B[late],P[early],P[late],A,i,j,mode!="raw")
                G=pd.concat([keys,z],axis=1).groupby(["country","a","b"],sort=True).mean().reset_index()
                assert G[["country","a","b"]].equals(Q[["country","a","b"]])
                if cohort=="quality" and mode=="rare20_50" and cat in exp:
                    np.testing.assert_allclose(G[["plant_D","plant_S","plant_sharing"]].mean(),exp[cat],atol=1e-11,rtol=0)
                tables.append(G.assign(cohort=cohort,mode=mode,catalogue=cat))
                X=G[z.columns].to_numpy();bs=h.bootmean(X,w)
                for k,name in enumerate(z.columns):
                    loo=[float(G.loc[G.country!=c,name].mean()) for c in sorted(set(G.country))]
                    rec=dict(cohort=cohort,mode=mode,catalogue=cat,endpoint=name,estimate=float(X[:,k].mean()),ci95=np.quantile(bs[:,k],[.025,.975]).tolist(),ci98_75=np.quantile(bs[:,k],[.00625,.99375]).tolist(),country_equal=float(G.groupby("country")[name].mean().mean()),leave_country_range=[min(loo),max(loo)])
                    if cohort=="quality" and mode=="rare20_50" and cat in exp and name in ["plant_normalization","plant_norm_minus_overlap"]:
                        rec["supported"]=bool(rec["ci98_75"][1]<0);primary.append(rec)
                    results.append(rec)
    assert len(primary)==4
    rec=dict(status="COMPLETE",joint=all(x["supported"] for x in primary),source=src,results=results,limits="Exact normalization accounting of recorded expected opportunity weights, not causal ecological change.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(results).to_csv(out/"results.csv",index=False);pd.concat(tables,ignore_index=True).to_csv(out/"dyads.csv",index=False)
    print("RESULTS",json.dumps([x for x in results if x["endpoint"] in ["plant_D","plant_J","plant_T","plant_Lmean","plant_overlap","plant_normalization","plant_norm_minus_overlap","plant_S","plant_sharing","plant_BCnorm","plant_BCraw","plant_cosine","butterfly_D"]],allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
