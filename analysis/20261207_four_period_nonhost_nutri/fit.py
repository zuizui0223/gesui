#!/usr/bin/env python3
"""Four-period association from disjoint plant and butterfly record sources."""
import argparse,importlib.util,io,json,pathlib,zipfile
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261204_basin_host_four_period/fit.py"
sp=importlib.util.spec_from_file_location("prior228",P);f=importlib.util.module_from_spec(sp);sp.loader.exec_module(f)
t=f.t;b=f.b;s=f.s;v=f.v;a=f.a;p=f.p;q=f.q;l=f.l
assert v.blob(P.read_bytes())=="dbac632c860e5e58ccd04e3929180883e4edbf27"
TIMES=f.TIMES

def archived_facets(work,art,prefix,period):
    ans={}
    for ident,digest in art.items():
        file=work/(str(ident)+".zip")
        assert v.sha(file.read_bytes())==digest
        with zipfile.ZipFile(file) as z:
            for name in z.namelist():
                if pathlib.PurePosixPath(name).name not in [f"{prefix}_full_{i}.json" for i in range(4)]:continue
                for r in json.loads(z.read(name)):
                    k=(str(r["HYBAS_ID_L07"]),r["period"],r["group"])
                    assert k not in ans and r["period"]==period;ans[k]=r
    assert len(ans)==1332
    return ans

def trait_source(work):
    with zipfile.ZipFile(work/"gesui_eiv_source.zip") as z:
        raw=z.read("EU454_PLANT_11511_SOURCE_EIV_EXACT_CROSSWALK.csv")
    assert v.sha(raw)=="ab45f36c0dad047442bb958bcef3135b45014bafec8a70811bcafb6109a02679"
    d=pd.read_csv(io.BytesIO(raw),dtype={"speciesKey":str})
    assert len(d)==11511 and d.speciesKey.nunique()==11511 and d.EIV_NUTRI_exact.notna().sum()==4011
    ok=(d.GBIF_source_status=="OK")&(d.gbif_rank=="SPECIES")&(d.gbif_taxon_status=="ACCEPTED")&(d.gbif_phylum=="Tracheophyta")&(d.gbif_kingdom=="Plantae")&d.EIV_NUTRI_exact.notna()
    return dict(zip(d.loc[ok,"speciesKey"],d.loc[ok,"EIV_NUTRI_exact"].astype(float)))

def ratio(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float)
    return np.divide(x,y,out=np.full_like(x,np.nan),where=y>0)

def plant(hist,N,scored,union,m,mode):
    keys=np.array(list(hist),dtype=str);counts=np.array([hist[k] for k in keys],np.int64)
    assert counts.sum()==N and N>=m
    inc=(counts>0).astype(float) if mode=="uniform" else stable_inclusion(N,counts,m)
    mask=np.ones(len(keys),bool) if mode=="include_union" else np.array([k not in union for k in keys])
    score=np.array([scored.get(k,np.nan) for k in keys])
    known=mask&np.isfinite(score)
    return (float(ratio(np.sum(inc[known]*score[known]),inc[known].sum())),
            float(ratio(inc[known].sum(),inc[mask].sum())),float(inc[known].sum()),float(inc[mask].sum()))

def stable_inclusion(N,C,m):
    N=np.asarray(N,float);C=np.asarray(C,float)
    assert np.all(N>=m) and np.all(C>=0) and np.all(C<=N)
    z=np.ones(np.broadcast_shapes(N.shape,C.shape))
    for i in range(m):z*=np.maximum(0,1-C/(N-i))
    return 1-z

def butterfly(B,NB,scores,eligible,m,mode):
    w=(B>0).astype(float) if mode=="uniform" else stable_inclusion(NB[:,None],B,m)
    den=w[:,eligible].sum(1)
    value=ratio(w[:,eligible]@scores[eligible],den)
    return value,ratio(den,w.sum(1)),den

def selftest():
    z=plant({"1":7,"2":3},10,{"1":8.,"2":2.},{"1"},4,"primary")
    assert abs(z[0]-2)<1e-12 and abs(z[1]-1)<1e-12
    z=butterfly(np.array([[6,3,1],[0,0,10]]),np.array([10,10]),np.array([3.,9.,np.nan]),np.array([True,True,False]),4,"primary")
    assert 3<z[0][0]<9 and np.isnan(z[0][1]) and z[1][1]==0

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);selftest();b.test();fammap,metadata=v.source(work);a.test()
    e=p.replay(work);cap=[];orig=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return orig(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=orig
    BR,PR=q.raw_arrays(work,e,cap);assert src["common_consumers"]==94 and src["host_union"]==824
    roster=pd.read_csv(work/"roster.csv",dtype={"butterflyKey":str})
    keys=sorted(set(roster.loc[(roster.cutoff==3)&roster.common_eligible.astype(str).str.lower().isin(["true","1"]),"butterflyKey"]))
    assert len(keys)==94;np.testing.assert_array_equal(BR,e["B"][:,[e["bidx"][k] for k in keys]])
    plants=sorted(fammap);assert len(plants)==824;union=set(plants)
    check=np.array([[e["fac"][r.h,r.period,"Plantae"]["source_speciesKey_counts"].get(k,0) for k in plants] for r in e["d"].itertuples()],np.int64)
    np.testing.assert_array_equal(PR,check)
    fam=np.array([e["bmeta"][k]["family"] for k in keys]);assert (fam=="Lycaenidae").sum()==24
    d=e["d"];x=d.index[d.period=="2017-2019"];y=d.index[d.period=="2020-2022"]
    ab=d.loc[x,["h"]].assign(a=x).merge(d.loc[y,["h"]].assign(b=y),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();qual=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert q0.h.equals(q1.h) and q0.h6.equals(q1.h6) and (int(qual.sum()),len(set(nodes[qual])),len(set(nodes)))==(173,77,89)
    NB=np.asarray(e["NB"]);NP=np.asarray(e["NP"])
    I,Q,B2,P2,NB2,NP2,c2=t.third(work,q0,qual,keys,plants,e["bmeta"])
    J,Qm,Bm,Pm,NBm,NPm,cm,gate=f.earlier(work,q0,qual,keys,plants,e["bmeta"])
    common=np.intersect1d(I,J);i=np.searchsorted(I,common);j=np.searchsorted(J,common)
    assert np.array_equal(I[i],J[j]);quality=Q[i]&Qm[j];H=nodes[common]
    countries=q0.country_holdout.to_numpy()[common]
    assert gate["source_only"] and set(gate["eligible_ids"])==set(q0.h.iloc[common]) and set(gate["quality_ids"])==set(q0.h.iloc[common[quality]])
    assert (len(common),len(set(H)),int(quality.sum()),len(set(H[quality])))==(202,79,116,57)
    bb=[Bm[j],BR[early[common]],BR[late[common]],B2[i]];pp=[Pm[j],PR[early[common]],PR[late[common]],P2[i]]
    nb=[NBm[j],NB[early[common]],NB[late[common]],NB2[i]];np_=[NPm[j],NP[early[common]],NP[late[common]],NP2[i]]
    gold={"old":[-.019276065920877584,-.024140074644298123],"clarke":[-.026951999279718437,-.03691404022897076]}
    for cat,(_,_,A) in zip(list(M)[:2],cap[:2]):
        w=a.inc(bb[1],nb[1][:,None],20);wl,wr,keep,cov=l.weights(w,fam,A,"record");assert keep[quality].all()
        states=[s.probs(A,X,N,50) for X,N in zip(pp,np_)]
        L=[b.group(z,wl) for z in states];R=[b.group(z,wr) for z in states]
        g=[x.M-y.M for x,y in zip(L,R)]
        u=pd.DataFrame(dict(earliest=g[2]-g[0],latest=g[2]-g[3]))
        np.testing.assert_allclose(f.mean_h6(u.loc[quality],H[quality]),gold[cat],atol=1e-10,rtol=0)
    # Independent plant and butterfly occurrence records, no host-union keys in the primary plant numerator.
    fac=dict(e["fac"]);fac.update(archived_facets(work,f.ART,"earlier",TIMES[0]));fac.update(archived_facets(work,t.ART,"third",TIMES[3]))
    scored=trait_source(work);score=np.array([scored.get(k,np.nan) for k in plants])
    assert np.isfinite(score).sum()==596
    K=np.isfinite(score);hscores={};eligible=np.ones(len(keys),bool);traitrows=[]
    for cat,(_,_,A) in zip(list(M)[:2],cap[:2]):
        degree=A.sum(1);n=A[:,K].sum(1);assert np.all(degree>0)
        hns=ratio(A[:,K]@score[K],n);hscores[cat]=hns
        good=(n>=1)&(n/degree>=.5);eligible&=good
        traitrows.append(pd.DataFrame(dict(catalogue=cat,butterflyKey=keys,family=fam,degree=degree,scored_hosts=n,HNS=hns,eligible_in_catalogue=good)))
    traits=pd.concat(traitrows,ignore_index=True);traits["common_eligible"]=np.tile(eligible,2);traits.to_csv(out/"butterfly_traits.csv",index=False)
    print("TRAIT_ROSTER",json.dumps(dict(n=int(eligible.sum()),family=pd.Series(fam[eligible]).value_counts().to_dict(),scored_host_union=int(K.sum()),scored_outside_union=len(set(scored)-union))),flush=True)
    hg=sorted(set(nodes[qual]),key=lambda x:(p.hsh(x),x));gall=hg+sorted(set(nodes)-set(hg),key=lambda x:(p.hsh(x),x))
    fold=q0.h6.map({g:i%5 for i,g in enumerate(gall)}).to_numpy()[common]
    static=q0.iloc[common][["area","naturalout","crop","urban"]].to_numpy(float)
    W=q0.W.to_numpy(float)[common];eff=np.stack([np.column_stack([np.log1p(n),np.log1p(m)]) for n,m in zip(nb,np_)])
    results=[];audits=[];tables=[];losses=[];desc=[]
    for mode,mb,mp in [("primary",20,50),("uniform",20,50),("include_union",20,50),("rare10_25",10,25)]:
        Pvals=[]
        for k,time in enumerate(TIMES):
            rows=[]
            for ix,h in enumerate(q0.h.iloc[common]):
                r=fac[h,time,"Plantae"];assert r["source_status"]=="ok"
                hist=r["source_speciesKey_counts"];assert sum(hist.values())==np_[k][ix]
                rows.append(plant(hist,np_[k][ix],scored,union,mp,mode))
            Pvals.append(np.array(rows))
        Pvals=np.array(Pvals)
        Bvals={cat:np.stack([np.column_stack(butterfly(x,n,hscores[cat],eligible,mb,mode)) for x,n in zip(bb,nb)]) for cat in hscores}
        valid=np.all(np.isfinite(Pvals[:,:,0])&(Pvals[:,:,1]>=.5)&(Pvals[:,:,2]>0),axis=0)
        for z in Bvals.values():valid&=np.all(np.isfinite(z[:,:,0])&(z[:,:,1]>=.5)&(z[:,:,2]>0),axis=0)
        for k,time in enumerate(TIMES):
            for cat,z in Bvals.items():
                tables.append(pd.DataFrame(dict(h=q0.h.iloc[common].to_numpy(),h6=H,period=time,catalogue=cat,mode=mode,quality=quality,eligible=valid,
                    plant_nutri=Pvals[k,:,0],plant_coverage=Pvals[k,:,1],plant_scored_mass=Pvals[k,:,2],plant_total_mass=Pvals[k,:,3],butterfly_HNS=z[k,:,0],butterfly_coverage=z[k,:,1],butterfly_scored_mass=z[k,:,2])))
        for cohort,mask in [("quality",quality),("all",np.ones(len(common),bool))]:
            ii=np.flatnonzero(mask&valid);hs=len(set(H[ii]));nc=len(set(countries[ii]))
            gate=bool(eligible.sum()>=50 and len(ii)>=80 and hs>=40 and nc>=8 and len(set(fold[ii]))==5)
            au=dict(mode=mode,cohort=cohort,n=len(ii),h6=hs,countries=nc,excluded=int(mask.sum()-len(ii)),gate=gate,eligible_butterflies=int(eligible.sum()),
                    plant_median_coverage=[float(np.nanmedian(z[mask,1])) for z in Pvals],
                    butterfly_median_coverage={cat:[float(np.nanmedian(z[mask,1])) for z in zs] for cat,zs in Bvals.items()})
            audits.append(au);print("SUPPORT",json.dumps(au,allow_nan=False),flush=True)
            if not len(ii):continue
            for cat,z in Bvals.items():
                for window,k,jj in [("early_disjoint",0,1),("late_disjoint",2,3),("middle_adjacent",1,2)]:
                    x=Pvals[jj,:,0]-Pvals[k,:,0];y=z[jj,:,0]-z[k,:,0]
                    # Restrict every operation to fixed complete-case support, keeping original folds.
                    Z=pd.DataFrame(dict(plant_change=x[ii],butterfly_change=y[ii]))
                    for rec in l.describe(Z,H[ii]):
                        rec.update(mode=mode,cohort=cohort,catalogue=cat,window=window);desc.append(rec)
                    cc=f.corr(x[ii],y[ii],H[ii]);cc.update(mode=mode,cohort=cohort,catalogue=cat,window=window,endpoint="change_correlation");desc.append(cc)
                    if not gate:continue
                    cov0=np.column_stack([Pvals[k,:,1],z[k,:,1]])
                    cov1=np.column_stack([Pvals[jj,:,1],z[jj,:,1]])
                    base=np.column_stack([z[k,:,0],Pvals[k,:,0],static,eff[k],eff[jj]-eff[k],cov0,cov1-cov0])
                    # Model only sees complete-case arrays. All training/test groups and scales are original fixed parent folds.
                    idx=np.arange(len(ii))
                    for label,X,ex in [("plant_change_after_W",np.column_stack([base,W]),x),("W_after_plant_change",np.column_stack([base,x]),W)]:
                        r,T=l.forecast(y[ii],X[ii],ex[ii],idx,H[ii],fold[ii],countries[ii])
                        r.update(mode=mode,cohort=cohort,catalogue=cat,window=window,contrast=label)
                        if mode=="primary" and cohort=="quality" and window in ["early_disjoint","late_disjoint"] and label=="plant_change_after_W":
                            r["supported"]=bool(r["status"]=="FIT" and r["ci98_75"][0]>0 and all(c>0 for c in r["coefs"]))
                        results.append(r);losses.append(T.assign(mode=mode,cohort=cohort,catalogue=cat,window=window,contrast=label))
    primary=[r for r in results if "supported" in r]
    rec=dict(status="COMPLETE" if len(primary)==4 else "STOP_TRAIT_SUPPORT",joint=len(primary)==4 and all(r["supported"] for r in primary),prior228_replay=True,source=src,metadata_source=metadata,audits=audits,results=results,descriptive=desc,limits="Retrospective disjoint-period recorded composition association; outside fixed union is not confirmed non-host; static W not actual effluent, no abundance, causal nutrient transfer or feeding.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    for name,z in [("results",results),("descriptive",desc),("support",audits)]:pd.DataFrame(z).to_csv(out/(name+".csv"),index=False)
    pd.concat(tables,ignore_index=True).to_csv(out/"basin_period_traits.csv",index=False)
    if losses:pd.concat(losses,ignore_index=True).to_csv(out/"h6_losses.csv",index=False)
    print("DESCRIPTIVE",json.dumps([r for r in desc if r["mode"]=="primary" and r["cohort"]=="quality"],allow_nan=False),flush=True)
    print("RESULTS",json.dumps(results,allow_nan=False),flush=True)
    print("FINAL_STATUS",rec["status"],rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);x=ap.parse_args();main(x.work,x.out)
