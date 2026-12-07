#!/usr/bin/env python3
"""Actual repeated river TP and matched basin-period terrestrial affinities."""
import argparse,importlib.util,io,json,pathlib,zipfile
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261207_spatial_temporal_nutrient_decoupling/fit.py"
sp=importlib.util.spec_from_file_location("prior231",P);u=importlib.util.module_from_spec(sp);sp.loader.exec_module(u)
s=u.s;v=s.v;p=s.p;q=s.q
assert v.blob(P.read_bytes())=="37d3007cb95ff8f644e7d30d8930078bb9539c88"
SEED=20261207
END=["aquatic_impairment","plant","butterfly_old","butterfly_clarke"]
NAMES=END+["aquatic_minus_plant","aquatic_minus_butterfly_old","aquatic_minus_butterfly_clarke"]
def weighted_sd(x,w):
    z=np.asarray(x,float);mu=np.average(z,axis=0,weights=w)
    return np.sqrt(np.average((z-mu)**2,axis=0,weights=w))
def slope(G):
    # Nuisance, predictor, 4 responses. Schur complement shares same predictor across outcomes.
    G=np.asarray(G,float);k=G.shape[-1]-5
    inv=np.linalg.pinv(G[...,:k,:k],rcond=1e-11,hermitian=True)
    V=G[...,:k,k:]
    C=G[...,k:,k:]-np.swapaxes(V,-1,-2)@inv@V
    xx=C[...,0,0];xy=C[...,0,1:]
    ok=(xx>1e-10)&np.isfinite(xx)&np.isfinite(xy).all(-1)
    z=np.divide(xy,xx[...,None],out=np.full_like(xy,np.nan),where=ok[...,None])
    return z,ok,xx
def contrast(z):return np.concatenate([z,z[...,:1]-z[...,1:]],axis=-1)
def fit(x,y,X,h,seed=SEED):
    w=u.weight(h,np.repeat("FR",len(h)));groups=sorted(set(h))
    X=np.column_stack([np.ones(len(h)),u.scale(X)])
    D=np.column_stack([X,x])
    rank=np.linalg.matrix_rank(D*np.sqrt(w)[:,None])
    if rank!=D.shape[1]:return dict(status="STOP_RANK",rank=int(rank),columns=int(D.shape[1])),None
    Z=np.column_stack([X,x,y])
    G=np.stack([Z[h==g].T@(w[h==g,None]*Z[h==g]) for g in groups])
    beta,ok,xx=slope(G.sum(0))
    if not ok:return dict(status="STOP_RESIDUAL_VARIATION"),None
    ref=np.linalg.lstsq(D*np.sqrt(w)[:,None],y*np.sqrt(w)[:,None],rcond=None)[0][-1]
    np.testing.assert_allclose(beta,ref,atol=1e-8,rtol=0)
    counts=np.random.default_rng(seed).multinomial(len(groups),np.ones(len(groups))/len(groups),size=10000)
    GG=(counts@G.reshape(len(G),-1)).reshape(-1,*G.shape[1:])
    z,keep,_=slope(GG)
    if keep.sum()<9900:return dict(status="STOP_BOOTSTRAP",valid=int(keep.sum())),None
    obs=contrast(beta);bs=contrast(z[keep])
    lo=[]
    for k in range(len(groups)):
        r,valid,_=slope(G.sum(0)-G[k])
        if valid:lo.append(contrast(r))
    loo=np.array(lo)
    eig=np.linalg.eigvalsh(GG[:,:X.shape[1],:X.shape[1]])
    nr=int(np.sum((eig>np.maximum(eig[:,-1:],1e-20)*1e-11).sum(1)<X.shape[1]))
    audit=dict(status="FIT",n=len(h),h6=len(groups),valid_bootstrap=int(keep.sum()),nuisance_rank_deficient=nr,design_columns=int(D.shape[1]),residual_predictor_sd=float(np.sqrt(xx/w.sum())),loo_valid=len(loo))
    rows=[dict(endpoint=k,estimate=float(obs[i]),ci95=np.quantile(bs[:,i],[.025,.975]).tolist(),ci98_75=np.quantile(bs[:,i],[.00625,.99375]).tolist(),leave_H6_range=[float(loo[:,i].min()),float(loo[:,i].max())] if len(loo) else None) for i,k in enumerate(NAMES)]
    return audit,rows
def selftest():
    rng=np.random.default_rng(123);n=60;h=np.array([str(i//2) for i in range(n)])
    x=rng.normal(size=n);X=rng.normal(size=(n,3));y=x[:,None]*np.array([1.,.2,.3,.4])+X@rng.normal(size=(3,4))
    au,r=fit(x,y,X,h);assert au["status"]=="FIT"
    np.testing.assert_allclose([z["estimate"] for z in r],[1.,.2,.3,.4,.8,.7,.6],atol=1e-9)
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);selftest();fammap,metadata=v.source(work);e=p.replay(work);cap=[];orig=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return orig(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=orig
    BR,PR=q.raw_arrays(work,e,cap);assert src["common_consumers"]==94 and src["host_union"]==824
    roster=pd.read_csv(work/"roster.csv",dtype={"butterflyKey":str})
    keys=sorted(set(roster.loc[(roster.cutoff==3)&roster.common_eligible.astype(str).str.lower().isin(["true","1"]),"butterflyKey"]))
    assert len(keys)==94;np.testing.assert_array_equal(BR,e["B"][:,[e["bidx"][k] for k in keys]])
    plants=sorted(fammap);assert len(plants)==824;union=set(plants)
    d=e["d"];check=np.array([[e["fac"][r.h,r.period,"Plantae"]["source_speciesKey_counts"].get(k,0) for k in plants] for r in d.itertuples()],np.int64)
    np.testing.assert_array_equal(PR,check)
    file=work/"FR73_original_14013312711.zip";assert v.sha(file.read_bytes())=="7c3b9f1976e410526e396fabdfbd527319bdde5047ca4819ee6c29588443e5e2"
    with zipfile.ZipFile(file) as z:raw=z.read("FR73_HYBAS7_NATIVE_2018_2022_REAL_TP_I2M2_EQR_AND_GBIF_INDEX_DELTA.csv")
    assert v.sha(raw)=="f2ff4e56f245e1aa8f84f5ac099d68ec1c7e27a786c1067439db388b186dd90b"
    fr=pd.read_csv(io.BytesIO(raw),dtype={"HYBAS_ID_L07":str,"HYBAS_ID_L06":str}).rename(columns={"HYBAS_ID_L07":"h","HYBAS_ID_L06":"h6"})
    assert len(fr)==73 and fr.h.nunique()==73 and fr.h6.nunique()==24
    fr=fr.sort_values("h").reset_index(drop=True);hs=fr.h.to_numpy();h=fr.h6.to_numpy()
    ids=[d.loc[d.period==time].reset_index().set_index("h").loc[hs,"index"].to_numpy() for time in ["2017-2019","2020-2022"]]
    for ix in ids:
        assert np.array_equal(d.iloc[ix].h.to_numpy(),hs) and np.array_equal(d.iloc[ix].h6.to_numpy(),h)
    q0,q1=[d.iloc[ix].reset_index(drop=True) for ix in ids]
    quality=(q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)
    stations=fr.original_same_physical_EEA_I2M2_and_WQ_TP_station_n.to_numpy(float)
    assert np.all(stations>=1) and stations.sum()==263
    tp=np.stack([fr[f"mean_original_{yr}_logTP"].to_numpy(float) for yr in [2018,2022]])
    aq=-np.stack([fr[f"mean_original_{yr}_EQR"].to_numpy(float) for yr in [2018,2022]])
    assert np.isfinite(tp).all() and np.isfinite(aq).all()
    NB=np.asarray(e["NB"]);NP=np.asarray(e["NP"])
    scored=s.trait_source(work);score=np.array([scored.get(k,np.nan) for k in plants]);K=np.isfinite(score);assert K.sum()==596
    scores={};eligible=np.ones(94,bool)
    for cat,(_,_,A) in zip(list(M)[:2],cap[:2]):
        degree=A.sum(1);n=A[:,K].sum(1);assert (degree>0).all()
        scores[cat]=s.ratio(A[:,K]@score[K],n);eligible&=(n>=1)&(n/degree>=.5)
    assert eligible.sum()==94
    file=work/"prior230.zip";assert v.sha(file.read_bytes())=="f43504284b35a2f76a45224d809701c6854e5e24c724dfb58833f4f9e12f64ad"
    with zipfile.ZipFile(file) as z:
        saved=pd.read_csv(io.BytesIO(v.member(z,"basin_period_traits.csv")),dtype={"h":str,"h6":str})
    saved=saved[saved["mode"]=="primary"].set_index(["catalogue","period","h"])
    eff=np.stack([np.column_stack([np.log1p(NB[ix]),np.log1p(NP[ix])]) for ix in ids])
    static=q0[["crop","urban","W"]].to_numpy(float)
    results=[];audits=[];tables=[];rawmeans=[];replays=0
    for mode,mb,mp in [("primary",20,50),("include_union",20,50),("uniform",20,50),("rare10_25",10,25)]:
        pl=[];bf={}
        for k,ix in enumerate(ids):
            rows=[]
            for j,r in enumerate(d.iloc[ix].itertuples()):
                hist=e["fac"][r.h,r.period,"Plantae"]["source_speciesKey_counts"]
                rows.append(s.plant(hist,NP[ix[j]],scored,union,mp,mode))
            pl.append(np.array(rows))
        pl=np.array(pl)
        for cat in scores:bf[cat]=np.stack([np.column_stack(s.butterfly(BR[ix],NB[ix],scores[cat],eligible,mb,mode)) for ix in ids])
        if mode=="primary":
            for k,time in enumerate(["2017-2019","2020-2022"]):
                for cat in scores:
                    for j,hh in enumerate(hs):
                        key=(cat,time,hh)
                        if key not in saved.index:continue
                        r=saved.loc[key]
                        np.testing.assert_allclose([pl[k,j,0],pl[k,j,1],bf[cat][k,j,0],bf[cat][k,j,1]],[r.plant_nutri,r.plant_coverage,r.butterfly_HNS,r.butterfly_coverage],atol=1e-11,rtol=0,equal_nan=True)
                        replays+=1
            assert replays>0
        y=np.stack([aq,pl[:,:,0],bf["old"][:,:,0],bf["clarke"][:,:,0]],axis=2)
        positive=np.all(np.isfinite(y),axis=(0,2))&np.all(pl[:,:,2]>0,axis=0)
        valid=positive&np.all(pl[:,:,1]>=.5,axis=0)
        for z in bf.values():
            positive&=np.all(z[:,:,2]>0,axis=0);valid&=np.all((z[:,:,1]>=.5)&(z[:,:,2]>0),axis=0)
        for cohort,keep in [("common",valid),("quality",valid&quality.to_numpy()),("positive_mass",positive)] if mode=="primary" else [("common",valid)]:
            ii=np.flatnonzero(keep);ns=len(set(h[ii]));gate=len(ii)>=50 and ns>=18
            au=dict(mode=mode,cohort=cohort,n=len(ii),h6=ns,excluded=73-len(ii),stations=int(stations[ii].sum()),gate=bool(gate),
                median_plant_coverage=[float(np.nanmedian(z[:,1])) for z in pl],prior230_replay_rows=replays)
            audits.append(au);print("SUPPORT",json.dumps(au,allow_nan=False),flush=True)
            if not gate:continue
            w=u.weight(h[ii],np.repeat("FR",len(ii)));x=tp[:,ii];Y=y[:,ii,:];ee=eff[:,ii];cc=pl[:,ii,1];st=static[ii]
            sx=float(weighted_sd(x[0],w));sy=weighted_sd(Y[0],w);assert sx>1e-12 and np.all(sy>1e-12)
            x=x/sx;Ystd=Y/sy
            base=np.column_stack([x[0],np.log1p(stations[ii]),ee[1]-ee[0],cc[1]-cc[0],st[:,:2]])
            between=np.column_stack([np.log1p(stations[ii]),ee.mean(0),cc.mean(0),st])
            for estimand,pred,resp,X in [("temporal",x[1]-x[0],Ystd[1]-Ystd[0],base),("between",x.mean(0),Ystd.mean(0),between)]:
                variants=[("base",X),("unadjusted",np.empty((len(ii),0)))]
                if estimand=="temporal":variants.append(("baseline_outcomes",np.column_stack([X,Ystd[0]])))
                for variant,V in variants:
                    r,rows=fit(pred,resp,V,h[ii])
                    r.update(mode=mode,cohort=cohort,estimand=estimand,variant=variant,TP_baseline_sd=sx,outcome_baseline_sd=dict(zip(END,sy.tolist())))
                    if rows is None:
                        results.append(r);continue
                    for z in rows:
                        z.update(r)
                        if mode=="primary" and cohort=="common" and estimand=="temporal" and variant=="base" and z["endpoint"] in [NAMES[0]]+NAMES[4:]:
                            z["supported"]=bool(z["ci98_75"][0]>0)
                        results.append(z)
            for k,name in enumerate(END):
                rawmeans.append(dict(mode=mode,cohort=cohort,endpoint=name,baseline=float(np.average(Y[0,:,k],weights=w)),late=float(np.average(Y[1,:,k],weights=w)),change=float(np.average(Y[1,:,k]-Y[0,:,k],weights=w))))
            if mode=="primary" and cohort=="common":
                for k,time in enumerate(["2017-2019","2020-2022"]):
                    tables.append(pd.DataFrame(dict(h=hs[ii],h6=h[ii],period=time,logTP=tp[k,ii],I2M2_EQR=-aq[k,ii],plant_nutri=Y[k,:,1],HNS_old=Y[k,:,2],HNS_clarke=Y[k,:,3],plant_coverage=cc[k],stations=stations[ii])))
    primary=[z for z in results if "supported" in z];joint=len(primary)==4 and all(z["supported"] for z in primary)
    receipt=dict(status="COMPLETE" if len(primary)==4 else "STOP_PRIMARY_SUPPORT",joint=joint,source=src,metadata=metadata,prior230_replay_rows=replays,audits=audits,results=results,rawmeans=rawmeans,limits="Actual ambient river TP, not source-specific sewage. Basin-level GBIF windows not local colocated samples. Standardized slopes and paired H6 bootstrap descriptive, no causal effect or abundance.")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    for name,z in [("results",results),("support",audits),("rawmeans",rawmeans)]:pd.DataFrame(z).to_csv(out/(name+".csv"),index=False)
    if tables:pd.concat(tables,ignore_index=True).to_csv(out/"basin_period.csv",index=False)
    print("RESULTS",json.dumps([z for z in results if z["mode"]=="primary" and z["cohort"]=="common"],allow_nan=False),flush=True)
    print("FINAL_STATUS",receipt["status"],joint,flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);x=ap.parse_args();main(x.work,x.out)
