#!/usr/bin/env python3
"""Basin host degree: family/frequency, within-family nutrient affinity and identity."""
import argparse,importlib.util,json,pathlib,zipfile,io,collections
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
def module(name,path):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
prev=module("degree",ROOT/"analysis/20261202_basin_degree_compatibility/fit.py");p=prev.p
assert p.blob((ROOT/"analysis/20261202_basin_degree_compatibility/fit.py").read_bytes())=="f8cb277e08181ced8e6d6fabf4b0aebe33437cf8"
E=prev.E;COMP=["family_frequency","nutrient","identity"]
END=COMP+["degree","nutri_mean","coverage"]
def project(k,fam,score,freq,adjust=True):
    known=np.isfinite(score)&(fam!="UNKNOWN")
    s=np.zeros(len(k))
    for f in sorted(set(fam[known])):
        j=known&(fam==f);s[j]=score[j]-score[j].mean()
    grp=np.array([str(f)+"::"+str(bool(v)) for f,v in zip(fam,np.isfinite(score))])
    groups=sorted(set(grp))
    X=np.column_stack([np.ones(len(k))]+[(grp==g).astype(float) for g in groups[1:]]+([np.log1p(freq)] if adjust else []))
    if np.linalg.matrix_rank(X)!=X.shape[1]:raise ValueError("base design not full rank")
    a=X@np.linalg.lstsq(X,k,rcond=None)[0]
    r=s-X@np.linalg.lstsq(X,s,rcond=None)[0]
    if r@r<=1e-12:raise ValueError("no residual nutrient variation")
    beta=float(r@k/(r@r));n=beta*r;z=k-a-n
    alt=np.linalg.lstsq(np.column_stack([X,s]),k,rcond=None)[0]
    np.testing.assert_allclose(beta,alt[-1],atol=1e-9,rtol=1e-9)
    np.testing.assert_allclose(a+n,np.column_stack([X,s])@alt,atol=1e-9,rtol=1e-9)
    np.testing.assert_allclose(a+n+z,k,atol=1e-12,rtol=0)
    return np.stack([a,n,z],axis=1),beta,float(np.std(r)),int(np.linalg.matrix_rank(X))
def tests():
    fam=np.array(["A"]*4+["B"]*4);s=np.array([1,2,3,4,1,2,3,4.])
    freq=np.array([1,3,4,2,6,2,1,4])
    k=3*s+np.where(fam=="A",2.,5.)+2*np.log1p(freq)
    d,b,_,_=project(k,fam,s,freq);assert abs(b-3)<1e-9
    np.testing.assert_allclose(d[:,2],0,atol=1e-9)
    prev.test()
def load(work):
    e=p.replay(work);cap=[];old=p.metrics
    def wrapped(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return old(B,P,A)
    p.metrics=wrapped
    try:M,src=p.graphs(work,e)
    finally:p.metrics=old
    assert list(M)==["old","clarke","original1565"] and len(cap)==3
    with zipfile.ZipFile(work/"gesui_eiv_source.zip") as z:
        raw=z.read("EU454_PLANT_11511_SOURCE_EIV_EXACT_CROSSWALK.csv")
    assert p.sha(raw)=="ab45f36c0dad047442bb958bcef3135b45014bafec8a70811bcafb6109a02679"
    t=pd.read_csv(io.BytesIO(raw),dtype={"speciesKey":str})
    assert len(t)==11511 and t.EIV_NUTRI_exact.notna().sum()==4011
    ok=set(t.loc[(t.GBIF_source_status=="OK")&(t.gbif_rank=="SPECIES")&(t.gbif_taxon_status=="ACCEPTED")&(t.gbif_phylum=="Tracheophyta")&(t.gbif_kingdom=="Plantae"),"speciesKey"])
    bm=e["bmeta"];old={(x["butterflyKey"],x["plantKey"]) for x in e["edges"] if x["plantKey"] in ok and bm[x["butterflyKey"]]["status"]=="ACCEPTED" and bm[x["butterflyKey"]]["accepted_speciesKey"]==x["butterflyKey"]}
    c=pd.read_csv(work/"clarke.csv",dtype={"butterflyKey":str,"plantKey":str});cl=set(zip(c.loc[c.status<=3,"butterflyKey"],c.loc[c.status<=3,"plantKey"]))
    rr=pd.read_csv(work/"roster.csv",dtype={"butterflyKey":str})
    common=set(rr.loc[(rr.cutoff==3)&rr.common_eligible.astype(str).str.lower().isin(["true","1"]),"butterflyKey"])
    G={n:{(i,j) for i,j in v if i in common} for n,v in [("old",old),("clarke",cl)]}
    bs=sorted(common);ps=sorted(set(j for g in G.values() for i,j in g));assert len(ps)==824 and len(bs)==94
    for cat,(B,P,A) in zip(G,cap[:2]):
        bidx={k:i for i,k in enumerate(bs)};pidx={k:i for i,k in enumerate(ps)}
        H=np.zeros_like(A)
        for i,j in G[cat]:H[bidx[i],pidx[j]]=1.
        np.testing.assert_array_equal(A,H)
        np.testing.assert_allclose(B,e["PB"][:,[e["bidx"][k] for k in bs]],atol=1e-12,rtol=0)
        for i,r in enumerate(e["d"].itertuples()):
            h=e["fac"][r.h,r.period,"Plantae"]["source_speciesKey_counts"]
            counts=np.array([h.get(k,0) for k in ps])
            np.testing.assert_allclose(P[i],e["incl"](e["NP"][i],counts,50),atol=1e-12,rtol=0)
    cols=[x for x in t if x.casefold() in ("gbif_family","family")]
    if "gbif_family" in cols:col="gbif_family"
    elif len(cols)==1:col=cols[0]
    else:return e,cap,src,None,dict(status="STOP_SCHEMA",columns=list(t))
    z=t.set_index("speciesKey").loc[ps]
    fam=z[col].fillna("UNKNOWN").astype(str).str.strip().replace("","UNKNOWN").to_numpy()
    s=z.EIV_NUTRI_exact.to_numpy(float)
    return e,cap,src,(ps,fam,s),dict(family_column=col,columns=list(t))
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);tests();e,cap,src,traits,meta=load(work)
    def stop(status,details):
        rec=dict(status=status,source=src,details=details)
        (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
        print("SOURCE_STOP",json.dumps(rec),flush=True);print("FINAL_STATUS",status,False,flush=True)
    if traits is None:return stop("STOP_SCHEMA",meta)
    ps,fam,s=traits;known=np.isfinite(s);eligible=[f for f in sorted(set(fam[known])) if f!="UNKNOWN" and sum((fam==f)&known)>=5 and len(set(s[(fam==f)&known]))>=2]
    d=e["d"];a=d.index[d.period=="2017-2019"];b=d.index[d.period=="2020-2022"]
    ab=d.loc[a,["h"]].assign(a=a).merge(d.loc[b,["h"]].assign(b=b),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    h=q0.h6.to_numpy();assert q0.h.equals(q1.h) and q0.h6.equals(q1.h6)
    qual=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert (int(qual.sum()),len(set(h[qual])),len(set(h)))==(173,77,89)
    hg=sorted(set(h[qual]),key=lambda s:(p.hsh(s),s));gall=hg+sorted(set(h)-set(hg),key=lambda s:(p.hsh(s),s))
    fold=q0.h6.map({g:i%5 for i,g in enumerate(gall)}).to_numpy()
    P=cap[0][1];np.testing.assert_array_equal(P,cap[1][1]);mass=P.sum(1);assert (mass>0).all()
    w=P/mass[:,None];coverage=w[:,known].sum(1)
    sn=np.divide(w[:,known]@s[known],coverage,out=np.full(len(w),np.nan),where=coverage>0)
    cov=[float(np.median(coverage[x[qual]])) for x in [early,late]]
    meta.update(scored=int(known.sum()),families=int(len(set(fam))),eligible_families=eligible,median_scored_mass=cov,quality_pairs=173,H6=77,unknown_family=int((fam=="UNKNOWN").sum()))
    print("TRAIT_SUPPORT",json.dumps(meta,allow_nan=False),flush=True)
    if not (known.sum()>=100 and len(eligible)>=5 and min(cov)>=.5):return stop("STOP_TRAIT_SUPPORT",meta)
    K=e["K"];Z0=q0[K].to_numpy(float);Z1=q1[K].to_numpy(float)
    e0=q0[E].to_numpy(float);e1=q1[E].to_numpy(float)
    C0=(q0.country_holdout+"::"+q0.method.replace("","__UNKNOWN__")).to_numpy()
    C1=(q1.country_holdout+"::"+q1.method.replace("","__UNKNOWN__")).to_numpy()
    results=[];losses=[];refs=[];species=[];predrows=[];replay={}
    for cat,(B,PP,A) in zip(["old","clarke"],cap[:2]):
        old,info=prev.decompose(B,PP,A);x0=old.iloc[early][prev.COMP].to_numpy();x1=old.iloc[late][prev.COMP].to_numpy()
        r,_=prev.model(x1[:,-1],np.column_stack([Z0,x0]),e0,np.flatnonzero(qual),h,fold,C0)
        expected={"old":-.1985223419563198,"clarke":2.9130551031681162}[cat]
        np.testing.assert_allclose(r["gain"],expected,atol=1e-8,rtol=0);replay[cat]=r["gain"]
        k=A.sum(0);byfold={}
        for cohort,mask in [("quality",qual),("all",np.ones(len(h),bool))]:
            ids=np.flatnonzero(mask);byfold={}
            for f in range(5):
                tr=ids[fold[ids]!=f];te=ids[fold[ids]==f]
                assert not set(h[tr])&set(h[te])
                ix=early[tr];freq=np.sum([(P[ix[h[tr]==g]]>0).any(0) for g in sorted(set(h[tr]))],axis=0)
                v,beta,sd,rank=project(k,fam,s,freq,True)
                _,b0,_,_=project(k,fam,s,freq,False)
                z=w@v;degree=w@k
                np.testing.assert_allclose(z.sum(1),degree,atol=1e-10,rtol=0)
                Y=np.column_stack([z,degree,sn,coverage]);byfold[f]=(Y,beta)
                refs.append(dict(cohort=cohort,catalogue=cat,fold=f,train_H6=len(set(h[tr])),test_H6=len(set(h[te])),beta=beta,beta_no_frequency=b0,nutrient_residual_sd=sd,rank=rank))
                for j,plant in enumerate(ps):
                    species.append(dict(cohort=cohort,catalogue=cat,fold=f,plantKey=plant,family=fam[j],nutri=float(s[j]) if known[j] else None,degree=float(k[j]),frequency=int(freq[j]),family_frequency=float(v[j,0]),nutrient=float(v[j,1]),identity=float(v[j,2])))
            for mode in ["forward","reverse","delta","W","EQR_no_W","W_after_EQR"]:
                eps=END if mode in ["forward","reverse","delta"] else ["nutrient"]
                records=collections.defaultdict(list);coefs=collections.defaultdict(list);errors=collections.defaultdict(list)
                for f in range(5):
                    tr=ids[fold[ids]!=f];te=ids[fold[ids]==f];Y,beta=byfold[f]
                    y0=Y[early];y1=Y[late]
                    if mode=="forward":X=np.column_stack([Z0,x0,y0[:,:3]]);v=e0;C=C0;y=y1
                    elif mode=="reverse":X=np.column_stack([Z1,x1,y1[:,:3]]);v=e1;C=C1;y=y0
                    elif mode=="delta":X=np.column_stack([Z0,x0,y0[:,:3],Z1-Z0]);v=e1-e0;C=C0;y=y1-y0
                    else:
                        X=np.column_stack([q0[[x for x in K if x!="W"]].to_numpy(float),x0,y0[:,:3]])
                        C=C0;y=y1
                        if mode=="W":v=q0.W.to_numpy(float)
                        elif mode=="EQR_no_W":v=e0
                        else:X=np.column_stack([X,e0]);v=q0.W.to_numpy(float)
                    pred={};basepred={}
                    for ep in eps:
                        j=END.index(ep);yy=y[:,j]
                        if not np.isfinite(yy[ids]).all():continue
                        b,_,err=p.predict(tr,te,yy,X,C,h)
                        a,c,er=p.predict(tr,te,yy,np.column_stack([X,v]),C,h)
                        pred[ep]=a;basepred[ep]=b;coefs[ep].append(c);errors[ep].extend([err,er])
                        for g in sorted(set(h[te])):
                            u=h[te]==g;records[ep].append(dict(h6=g,mse0=float(np.mean((yy[te][u]-b[u])**2)),mse1=float(np.mean((yy[te][u]-a[u])**2))))
                        if mode=="forward":
                            for i,jj in enumerate(te):predrows.append(dict(cohort=cohort,catalogue=cat,fold=f,h=q0.h.iloc[jj],h6=h[jj],endpoint=ep,actual=float(yy[jj]),pred0=float(b[i]),pred1=float(a[i])))
                    if "degree" in pred:
                        np.testing.assert_allclose(pred["degree"],sum(pred[k] for k in COMP),atol=1e-9,rtol=0)
                        np.testing.assert_allclose(basepred["degree"],sum(basepred[k] for k in COMP),atol=1e-9,rtol=0)
                if "degree" in coefs:np.testing.assert_allclose(coefs["degree"],np.sum([coefs[k] for k in COMP],axis=0),atol=1e-9,rtol=0)
                for ep in eps:
                    if len(coefs[ep])!=5:
                        results.append(dict(cohort=cohort,catalogue=cat,mode=mode,endpoint=ep,status="STOP_INCOMPLETE"));continue
                    L=pd.DataFrame(records[ep]).sort_values("h6");assert not L.h6.duplicated().any()
                    m=L[["mse0","mse1"]].to_numpy();a,b=m.mean(0)
                    if a<1e-20:
                        results.append(dict(cohort=cohort,catalogue=cat,mode=mode,endpoint=ep,status="STOP_CONSTANT"));continue
                    v=m[np.random.default_rng(20261202).integers(0,len(m),(10000,len(m)))].mean(1);g=100*(1-v[:,1]/v[:,0])
                    rec=dict(cohort=cohort,catalogue=cat,mode=mode,endpoint=ep,status="FIT",H7=len(ids),H6=len(L),gain=float(100*(1-b/a)),ci95=np.quantile(g,[.025,.975]).tolist(),ci97_5=np.quantile(g,[.0125,.9875]).tolist(),coefs=coefs[ep],negative_folds=int(sum(c<0 for c in coefs[ep])),solver_error=max(errors[ep]))
                    if cohort=="quality" and mode=="forward" and ep=="nutrient":rec["supported"]=bool(rec["ci97_5"][0]>0 and rec["negative_folds"]==5 and all(byfold[f][1]>0 for f in range(5)))
                    results.append(rec);losses.append(L.assign(cohort=cohort,catalogue=cat,mode=mode,endpoint=ep))
    primary=[r for r in results if r["cohort"]=="quality" and r["mode"]=="forward" and r["endpoint"]=="nutrient"]
    assert len(primary)==2;joint=all(r.get("supported",False) for r in primary)
    rec=dict(status="COMPLETE",joint=joint,source=src,trait_support=meta,prior201_replay=replay,references=refs,results=results,limits="Static documented host degree and observational record inclusion; no causal sewage or actual feeding.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    for name,rows in [("results",results),("references",refs),("species_components",species),("heldout_predictions",predrows)]:pd.DataFrame(rows).to_csv(out/(name+".csv"),index=False)
    if losses:pd.concat(losses,ignore_index=True).to_csv(out/"losses.csv",index=False)
    print("REFERENCES",json.dumps(refs,allow_nan=False),flush=True)
    print("RESULTS",json.dumps(results,allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",joint,flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
