#!/usr/bin/env python3
"""Exact symmetric plant/consumer allocation of potential network convergence."""
import argparse,importlib.util,json,pathlib,zipfile,io
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
def module(name,path):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
h=module("homogenization",ROOT/"analysis/20261202_basin_network_homogenization/fit.py");p=h.p
assert p.blob((ROOT/"analysis/20261202_basin_network_homogenization/fit.py").read_bytes())=="420e275dd8bc0082c8c426ba395b13e712c9a236"
NAMES=["D00","D01","D10","D11","delta","plant","butterfly","contrast","plant_fixed","butterfly_fixed","interaction"]

def raw_arrays(work,e,cap):
    with zipfile.ZipFile(work/"gesui_eiv_source.zip") as z:raw=z.read("EU454_PLANT_11511_SOURCE_EIV_EXACT_CROSSWALK.csv")
    assert p.sha(raw)=="ab45f36c0dad047442bb958bcef3135b45014bafec8a70811bcafb6109a02679"
    tx=pd.read_csv(io.BytesIO(raw),dtype={"speciesKey":str})
    ok=set(tx.loc[(tx.GBIF_source_status=="OK")&(tx.gbif_rank=="SPECIES")&(tx.gbif_taxon_status=="ACCEPTED")&(tx.gbif_phylum=="Tracheophyta")&(tx.gbif_kingdom=="Plantae"),"speciesKey"])
    bm=e["bmeta"];old={(x["butterflyKey"],x["plantKey"]) for x in e["edges"] if x["plantKey"] in ok and bm[x["butterflyKey"]]["status"]=="ACCEPTED" and bm[x["butterflyKey"]]["accepted_speciesKey"]==x["butterflyKey"]}
    c=pd.read_csv(work/"clarke.csv",dtype={"butterflyKey":str,"plantKey":str});cl=set(zip(c.loc[c.status<=3,"butterflyKey"],c.loc[c.status<=3,"plantKey"]))
    rr=pd.read_csv(work/"roster.csv",dtype={"butterflyKey":str})
    common=set(rr.loc[(rr.cutoff==3)&rr.common_eligible.astype(str).str.lower().isin(["true","1"]),"butterflyKey"])
    G={n:{(i,j) for i,j in v if i in common} for n,v in [("old",old),("clarke",cl)]}
    bs=sorted(common);ps=sorted(set(j for g in G.values() for i,j in g));assert len(bs)==94 and len(ps)==824
    # original consumer count matrices and original plant facet histograms, never invert rounded weights
    BR=e["B"][:,[e["bidx"][k] for k in bs]]
    PR=np.array([[e["fac"][r.h,r.period,"Plantae"]["source_speciesKey_counts"].get(k,0) for k in ps] for r in e["d"].itertuples()],dtype=int)
    for (cat,g),(B,P,A) in zip(G.items(),cap[:2]):
        H=np.zeros_like(A);bi={k:i for i,k in enumerate(bs)};pi={k:i for i,k in enumerate(ps)}
        for a,b in g:H[bi[a],pi[b]]=1
        np.testing.assert_array_equal(A,H)
        np.testing.assert_allclose(B,e["incl"](np.asarray(e["NB"])[:,None],BR,20),atol=1e-12,rtol=0)
        np.testing.assert_allclose(P,e["incl"](np.asarray(e["NP"])[:,None],PR,50),atol=1e-12,rtol=0)
    return BR,PR
def edge_distance(B,P,A,i,j):
    L=((B@A)*P).sum(1);assert (L[np.r_[i,j]]>0).all()
    aff=((np.sqrt(B[i]*B[j])@A)*np.sqrt(P[i]*P[j])).sum(1)/np.sqrt(L[i]*L[j])
    x=1-aff
    assert (x>=-1e-10).all() and (x<=1+1e-10).all()
    bi,pi=np.nonzero(A)
    for a,b in list(zip(i,j))[:min(15,len(i))]:
        u=B[a,bi]*P[a,pi];v=B[b,bi]*P[b,pi]
        np.testing.assert_allclose(1-(np.sqrt(u*v).sum()/np.sqrt(u.sum()*v.sum())),x[np.flatnonzero((i==a)&(j==b))[0]],atol=1e-12,rtol=0)
    return x
def components(B0,B1,P0,P1,A,i,j):
    allmass=[]
    for B,P in [(B0,P0),(B0,P1),(B1,P0),(B1,P1)]:allmass.append(((B@A)*P).sum(1))
    nodes=np.unique(np.r_[i,j])
    counts=[int((L[nodes]<=0).sum()) for L in allmass]
    if any(counts):return None,counts
    a,b,c,d=[edge_distance(B,P,A,i,j) for B,P in [(B0,P0),(B0,P1),(B1,P0),(B1,P1)]]
    pf=b-a;bf=c-a;interaction=d-b-c+a
    plant=pf+interaction/2;butterfly=bf+interaction/2
    delta=d-a
    np.testing.assert_allclose(plant+butterfly,delta,atol=1e-12,rtol=0)
    np.testing.assert_allclose(pf+bf+interaction,delta,atol=1e-12,rtol=0)
    return np.column_stack([a,b,c,d,delta,plant,butterfly,plant-butterfly,pf,bf,interaction]),counts
def selftest():
    h.selftest()
    B=np.array([[.8,.2],[.2,.8]]);P=B.copy();P1=np.ones_like(P)
    x,_=components(B,B,P,P1,np.ones((2,2)),np.array([0]),np.array([1]))
    assert x[0,5]<0 and abs(x[0,6])<1e-12
    np.testing.assert_allclose(x[0,4],x[0,5],atol=1e-12)
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);selftest();e=p.replay(work);cap=[];orig=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return orig(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=orig
    assert list(M)==["old","clarke","original1565"] and src["host_union"]==824 and src["common_consumers"]==94
    BR,PR=raw_arrays(work,e,cap)
    d=e["d"];a=d.index[d.period=="2017-2019"];b=d.index[d.period=="2020-2022"]
    ab=d.loc[a,["h"]].assign(a=a).merge(d.loc[b,["h"]].assign(b=b),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();quality=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert (int(quality.sum()),len(set(nodes[quality])),len(set(nodes)))==(173,77,89)
    hg=sorted(set(nodes[quality]),key=lambda s:(p.hsh(s),s));gall=hg+sorted(set(nodes)-set(hg),key=lambda s:(p.hsh(s),s))
    fold=q0.h6.map({g:i%5 for i,g in enumerate(gall)}).to_numpy()
    modes={"raw":(BR.astype(float),PR.astype(float)),"presence":((BR>0).astype(float),(PR>0).astype(float)),
       "rare10_25":(e["incl"](np.asarray(e["NB"])[:,None],BR,10),e["incl"](np.asarray(e["NP"])[:,None],PR,25))}
    results=[];audits=[];tables=[];primary=[]
    expected={"quality":{"old":(.3039161799555754,.27052993875733033),"clarke":(.36699525700465224,.3391228741337063)},
              "all":{"old":(.2957453860406784,.26249864200477224),"clarke":(.35657542101933076,.32777764555490524)}}
    for cohort,mask in [("quality",quality),("all",np.ones(len(nodes),bool))]:
        ids=np.flatnonzero(mask);i,j,keys,q,retained=h.paired(q0,q1,ids,fold,e["K"])
        assert (len(i),len(q),len(set(q.a)|set(q.b)))==({"quality":(5917,614,68),"all":(10652,729,79)}[cohort])
        w=h.bootweights(q.a.to_numpy(),q.b.to_numpy());countries=sorted(set(q.country))
        for mode in ["rare20_50","raw","presence","rare10_25"]:
            # joint gate for both catalogues before interpreting either
            saved={}
            for cat,(B,P,A) in zip(M,cap):
                if cat=="original1565" and mode!="rare20_50":continue
                if mode!="rare20_50":B,P=modes[mode]
                X,zeros=components(B[early],B[late],P[early],P[late],A,i,j)
                saved[cat]=(X,zeros)
                audits.append(dict(cohort=cohort,mode=mode,catalogue=cat,zeros=zeros,status="FIT" if X is not None else "STOP_ZERO_MASS"))
            joint=all(saved[c][0] is not None for c in ["old","clarke"])
            if not joint:continue
            for cat,(X,zeros) in saved.items():
                if X is None:continue
                g=pd.concat([keys,pd.DataFrame(X,columns=NAMES)],axis=1).groupby(["country","a","b"],sort=True).mean().reset_index()
                assert g[["country","a","b"]].equals(q[["country","a","b"]])
                Z=g[NAMES].to_numpy();m=Z.mean(0);bs=h.bootmean(Z,w)
                if mode=="rare20_50" and cat in ["old","clarke"]:
                    np.testing.assert_allclose(m[[0,3]],expected[cohort][cat],atol=1e-12,rtol=0)
                tables.append(g.assign(cohort=cohort,catalogue=cat,mode=mode))
                for k,name in enumerate(NAMES):
                    ce=float(g.groupby("country")[name].mean().mean())
                    loo=[float(g.loc[g.country!=c,name].mean()) for c in countries]
                    r=dict(cohort=cohort,catalogue=cat,mode=mode,endpoint=name,estimate=float(m[k]),ci95=np.quantile(bs[:,k],[.025,.975]).tolist(),
                           ci98_75=np.quantile(bs[:,k],[.00625,.99375]).tolist(),country_equal=ce,leave_country_range=[min(loo),max(loo)])
                    if cohort=="quality" and mode=="rare20_50" and cat in ["old","clarke"] and name in ["plant","contrast"]:
                        r["supported"]=bool(r["ci98_75"][1]<0);primary.append(r)
                    results.append(r)
    assert len(primary)==4
    rec=dict(status="COMPLETE",joint=all(r["supported"] for r in primary),source=src,audits=audits,results=results,
             limitations="Retrospective algebraic allocation of record-based potential network dissimilarity, not actual ecological interaction or causal transfer.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(results).to_csv(out/"results.csv",index=False)
    pd.concat(tables,ignore_index=True).to_csv(out/"dyads.csv",index=False)
    print("AUDITS",json.dumps(audits),flush=True)
    print("RESULTS",json.dumps([r for r in results if r["endpoint"] in ["delta","plant","butterfly","contrast","interaction"]],allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
