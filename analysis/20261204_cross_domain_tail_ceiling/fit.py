#!/usr/bin/env python3
"""Exact finite-draw ceiling and allocation accounting on PR217 source support."""
import argparse,hashlib,importlib.util,json,pathlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261204_cross_domain_tail_opportunity/fit.py"
b=P.read_bytes()
assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="ddb743214926479486fab40a6863a223269f24f4"
s=importlib.util.spec_from_file_location("prior217",P);p=importlib.util.module_from_spec(s);s.loader.exec_module(p)
orig_measure=p.measure;orig_id=p.identities
def identities(v):
    orig_id(v)
    if "A1" not in v:return
    for k in p.KS:
        np.testing.assert_allclose(v[f"C{k}"],v[f"A{k}"]-v[f"H{k}"]-v[f"E{k}"],atol=1e-8,rtol=0)
        np.testing.assert_allclose(v[f"U{k}"],v[f"A{k}"]-v[f"H{k}"]-v[f"E{k}"]-v[f"P{k}"],atol=1e-8,rtol=0)
        np.testing.assert_allclose(v[f"Q{k}"],v[f"A{k}"]+v[f"H{k}"]+v[f"E{k}"],atol=1e-8,rtol=0)
def measure(A,N,m):
    A=np.asarray(A,float);N=np.asarray(N,float)
    z=orig_measure(A,N,m)
    order=np.argsort(-A,axis=1,kind="stable");rows=np.arange(len(A))[:,None]
    for k in p.KS:
        ix=order[:,:k];R=A.copy();R[rows,ix]=0
        S=(R>0).sum(1);V=R.sum(1);T=np.maximum(0,N-A[rows,ix].sum(1))
        np.testing.assert_allclose(S,z[f"tail_richness{k}"],atol=0,rtol=0)
        q=np.divide(V,T,out=np.zeros_like(V),where=T>0);assert (q<=1+1e-9).all()
        q=np.clip(q,0,1)
        inv=np.divide(1.,S,out=np.zeros(len(S),float),where=S>0)
        a=S*p.incl(inv,m);b=S*p.incl(q*inv,m)
        C=z[f"C{k}"].to_numpy();H=a-b;E=b-C
        assert min(H.min(),E.min())>=-1e-9
        assert (C[S==0]==0).all()
        z[f"A{k}"]=a;z[f"H{k}"]=H;z[f"E{k}"]=E;z[f"Q{k}"]=a+H+E
        z[f"ratio{k}"]=np.divide(C,a,out=np.zeros_like(C),where=a>0)
    identities(z);return z
def test():
    p.test()
    a=np.array([[8.,8,8,8,8,8],[9.,0,0,0,0,0],[10.,8,6,4,3,1.]])
    z=measure(a,a.sum(1),20)
    assert abs(z.E1.iloc[0])<1e-12 and z.C5.iloc[0]==1
    assert z.A5.iloc[1]==0 and z.Q5.iloc[1]==0
    q=measure(a,a.sum(1)+3,20)
    assert q.H1.iloc[0]>0 and q.E1.iloc[2]>0
def boot_gain(g):
    g=g.sort_values("region");L=g[["base","full"]].to_numpy();a,b=L.mean(0)
    if a<=1e-20:return dict(status="STOP_CONSTANT")
    bs=L[np.random.default_rng(p.SEED).integers(0,len(L),(10000,len(L)))].mean(1)
    if (bs[:,0]<=1e-20).any():return dict(status="STOP_BOOTSTRAP_ZERO_BASE",gain=float(100*(1-b/a)))
    v=100*(1-bs[:,1]/bs[:,0])
    return dict(status="FIT",gain=float(100*(1-b/a)),ci95=np.quantile(v,[.025,.975]).tolist(),ci98_75=np.quantile(v,[.00625,.99375]).tolist(),negative_regions=int((g.coef<0).sum()),improved_regions=int((g.full<g.base).sum()),coefs=g.coef.tolist())
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--domain",choices=["river","grass"],required=True);ap.add_argument("--source",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);v=ap.parse_args()
    v.out.mkdir(parents=True,exist_ok=True);p.measure=measure;p.identities=identities;p.boot_gain=boot_gain;test()
    r=p.river(v.source,v.out) if v.domain=="river" else p.grass(v.source,v.out)
    old=[x for x in r["results"] if "supported" in x]
    assert len(old)==2 and all(x["supported"]==(v.domain=="grass") for x in old)
    target={"river":{"C1":(-.5939480515061283,6.328017642104555),"C3":(-.7303833756713443,8.178147611737185),"C5":(-.711116881832579,7.499705708997306),"U5":(-.4552455556715578,5.083880902567984),"tail_mass5":(-.02930773126886813,4.465080135638766)},"grass":{"C1":-.8239168471235156,"C3":-1.016856662182567,"C5":-1.098205695384672,"U5":-.6010012947263415,"tail_mass5":-.03903837732692868}}[v.domain]
    for k,expected in target.items():
        a=next(x for x in r["results"] if x["m"]==20 and x["endpoint"]==k and (v.domain=="grass" or x["mode"]=="chem_after_edf"))
        actual=[a["wls"]["beta"],a["gain"]] if v.domain=="river" else a["estimate"]
        np.testing.assert_allclose(actual,expected,atol=1e-8,rtol=0)
    for x in r["results"]:
        if x["m"]!=20 or x["endpoint"] not in ["A5","Q5"]:continue
        if v.domain=="river":
            if x["mode"]!="chem_after_edf":continue
            w=x["wls"]
            x["new_primary"]=bool(x["status"]=="FIT" and w is not None and w["beta"]<0 and w["p"]<.0125 and x["negative_regions"]==6 and x["improved_regions"]>=5 and x["ci98_75"][0]>0)
        else:x["new_primary"]=bool(x["estimate"]<0 and x["p"]<.0125 and x["site98_75"][1]<0 and x["coord98_75"][1]<0)
    primary=[x for x in r["results"] if "new_primary" in x];assert len(primary)==2
    r.update(prior217_replay=True,prior217_joint=all(x["supported"] for x in old),joint=all(x["new_primary"] for x in primary),limits="Finite-draw ceiling and signed penalty accounting on fixed observed source support; distinct count and cover estimands, no causal mechanism, true population loss, density, biomass or wastewater attribution.")
    (v.out/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(r["results"]).to_csv(v.out/"results.csv",index=False)
    print("REPLAY",json.dumps(target),flush=True)
    print("RESULTS",json.dumps([x for x in r["results"] if x["endpoint"] in ["C5","A5","H5","E5","Q5","ratio5","U5","P5","tail_mass5"]],allow_nan=False),flush=True)
    print("FINAL_STATUS",r["status"],r["joint"],flush=True)
