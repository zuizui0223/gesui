#!/usr/bin/env python3
"""Third-period source replay and fixed-weight multiple-host opportunity."""
import argparse,collections,hashlib,importlib.util,json,pathlib,zipfile
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261204_basin_host_multiplicity_bounds/fit.py"
sp=importlib.util.spec_from_file_location("prior226",P);b=importlib.util.module_from_spec(sp);sp.loader.exec_module(b)
s=b.s;v=b.v;a=b.a;p=b.p;q=b.q;l=b.l
assert v.blob(P.read_bytes())=="7c00b69d684afc54cae128c5d887a91150264168"
FAMS=["Lycaenidae","Nymphalidae","Pieridae","Papilionidae","Hesperiidae"]
ART={14920155684:"e2ca04325990c56d99b48e31575aac88c7405edc847e84dbb2a9fe50acabc716",14919656805:"68daa9432ceba3838cbfc67227353e9dd85bc7e73a1da52873c2e528a6f5d063",14918314876:"900ea8dd5c402639ef15d0fd0bd1b8dc369f0d081e74cd72bb79cf4d1a4db491",14918788978:"b7a810f903455fd094f37a1f1e92a3f964131af1b75a7082ce66a4e9030d22bc",14918709231:"e7e1af64bca6071a0ea8a6168c726a6967850d3ea71ad5acb69021d76c629419"}
def third(work,q0,qual,keys,plants,bmeta):
    members={}
    for ident,sha in ART.items():
        f=work/(str(ident)+".zip");assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
        with zipfile.ZipFile(f) as z:
            for name in z.namelist():
                stem=pathlib.PurePosixPath(name).name
                if stem in [f"third_full_{k}.json" for k in range(4)]+["third_period_support.json"]:
                    assert stem not in members;members[stem]=json.loads(z.read(name))
    assert len(members)==5
    gate={str(r["h"]):r for r in members["third_period_support.json"]};assert len(gate)==222
    fac={}
    for k in range(4):
        for r in members[f"third_full_{k}.json"]:
            key=(str(r["HYBAS_ID_L07"]),r["group"])
            assert key not in fac and r["period"]=="2023-2025";fac[key]=r
    assert len(fac)==1332 and set(gate)==set(q0.h)
    assert sum(r["source_status"]=="ok" for r in fac.values())==1331
    X=[];Y=[];NB=[];NP=[];idx=[];quality=[];coverage=[];newkeys=set();newrecords=0
    for i,row in enumerate(q0.itertuples()):
        h=str(row.h);g=gate[h];assert str(g["h6"])==row.h6 and bool(g["prior_quality"])==bool(qual[i])
        rs=[fac[h,f] for f in FAMS];z=fac[h,"Plantae"];complete=all(r["source_status"]=="ok" for r in rs+[z])
        assert complete==g["complete"]
        if complete:
            nP=z["source_facetted_occurrence_count"];nB=sum(r["source_facetted_occurrence_count"] for r in rs)
            cv=min(r["source_facet_coverage"] or 0 for r in rs+[z])
            assert nP==g["plant_facetted_n"] and nB==g["butterfly_facetted_n"] and abs(cv-g["minimum_coverage"])<1e-12
            good=nP>=50 and nB>=20
        else:good=False;cv=0
        assert good==g["rarefaction_support"] and bool(good and cv>=.8 and qual[i])==g["three_period_quality"]
        if not good:continue
        bc=collections.Counter()
        for family,r in zip(FAMS,rs):
            c=r["source_speciesKey_counts"]
            for k,n in c.items():
                k=str(k)
                if k in bmeta:assert bmeta[k]["family"]==family
                else:newkeys.add(k);newrecords+=n
                bc[k]+=n
        pc={str(k):n for k,n in z["source_speciesKey_counts"].items()}
        assert sum(bc.values())==nB and sum(pc.values())==nP
        B=np.array([bc.get(k,0) for k in keys],np.int64)
        C=np.array([pc.get(k,0) for k in plants],np.int64)
        idx.append(i);quality.append(g["three_period_quality"]);X.append(B);Y.append(C);NB.append(nB);NP.append(nP)
        coverage.append(dict(h=h,h6=row.h6,quality=bool(g["three_period_quality"]),common94_fraction=float(B.sum()/nB),prior_key_fraction=float(sum(n for k,n in bc.items() if k in bmeta)/nB),plant_union_fraction=float(C.sum()/nP)))
    I=np.array(idx);Q=np.array(quality,bool);nodes=q0.h6.to_numpy()[I]
    assert (len(I),len(set(nodes)),int(Q.sum()),len(set(nodes[Q])))==(217,88,143,70)
    print("THIRD_SOURCE",json.dumps(dict(eligible=len(I),quality=int(Q.sum()),new_butterfly_keys=len(newkeys),new_key_records=int(newrecords),min_prior_key_fraction=min(x["prior_key_fraction"] for x in coverage),median_common94_fraction=float(np.median([x["common94_fraction"] for x in coverage])))),flush=True)
    return I,Q,np.array(X),np.array(Y),np.array(NB),np.array(NP),pd.DataFrame(coverage)

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);b.test();fammap,metadata=v.source(work);a.test()
    e=p.replay(work);cap=[];orig=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return orig(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=orig
    BR,PR=q.raw_arrays(work,e,cap);assert src["common_consumers"]==94 and src["host_union"]==824
    roster=pd.read_csv(work/"roster.csv",dtype={"butterflyKey":str})
    keys=sorted(set(roster.loc[(roster.cutoff==3)&roster.common_eligible.astype(str).str.lower().isin(["true","1"]),"butterflyKey"]))
    assert len(keys)==94
    np.testing.assert_array_equal(BR,e["B"][:,[e["bidx"][k] for k in keys]])
    plants=sorted(fammap);assert len(plants)==824
    # Independently confirm exact original plant count order against source facets.
    check=np.array([[e["fac"][r.h,r.period,"Plantae"]["source_speciesKey_counts"].get(k,0) for k in plants] for r in e["d"].itertuples()],np.int64)
    np.testing.assert_array_equal(PR,check)
    fam=np.array([e["bmeta"][k]["family"] for k in keys]);assert (fam=="Lycaenidae").sum()==24
    d=e["d"];x=d.index[d.period=="2017-2019"];y=d.index[d.period=="2020-2022"]
    ab=d.loc[x,["h"]].assign(a=x).merge(d.loc[y,["h"]].assign(b=y),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();qual=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert q0.h.equals(q1.h) and q0.h6.equals(q1.h6) and (int(qual.sum()),len(set(nodes[qual])),len(set(nodes)))==(173,77,89)
    NB=np.asarray(e["NB"]);NP=np.asarray(e["NP"]);X=PR[early];Y=PR[late]
    gold={"old":[-.032603407172683535,-.015500733198191428,-.011819347486233445,-.012037166537156254,-.011334307242664573,-.0108492669990957],
          "clarke":[-.03535427864760933,-.027767348361511818,-.024111727684689225,-.025763238853671055,-.024011726073228382,-.02391172446176754]}
    oldstates={}
    B=a.inc(BR[early],NB[early,None],20)
    for cat,(_,_,A) in zip(list(M)[:2],cap[:2]):
        z0,z1=s.probs(A,X,NP[early],50),s.probs(A,Y,NP[late],50);oldstates[cat]=(z0,z1)
        wl,wr,keep,cov=l.weights(B,fam,A,"record")
        D=b.diff(b.bounds(b.group(z0,wl),b.group(z1,wl)),b.bounds(b.group(z0,wr),b.group(z1,wr)))
        cols=["F","Q","M","A_lo","A_hi","D_hi"]
        z=D.loc[qual,cols].assign(h6=nodes[qual]).groupby("h6").mean().mean().to_numpy()
        np.testing.assert_allclose(z,gold[cat],atol=1e-10,rtol=0)
    I,Q,B2,P2,NB2,NP2,cover=third(work,q0,qual,keys,plants,e["bmeta"])
    cover.to_csv(out/"third_source_coverage.csv",index=False)
    H=nodes[I];countries=q0.country.to_numpy()[I]
    results=[];audits=[];tables=[]
    for cat,(_,_,A) in zip(list(M)[:2],cap[:2]):
        states={50:tuple({k:x[I] for k,x in z.items()} for z in oldstates[cat])+(s.probs(A,P2,NP2,50),)}
        for mode,mb,mp,wt,start in [("primary",20,50,"record",0),("uniform",20,50,"uniform",0),("degree",20,50,"degree",0),("family_equal",20,50,"family_equal",0),("rare10_25",10,25,"record",0),("rolling",20,50,"record",1)]:
            if mp not in states:states[mp]=(s.probs(A,X[I],NP[early[I]],mp),s.probs(A,Y[I],NP[late[I]],mp),s.probs(A,P2,NP2,mp))
            bb=early[I] if start==0 else late[I];B=a.inc(BR[bb],NB[bb,None],mb)
            wl,wr,keep,cov=l.weights(B,fam,A,wt)
            L=[b.group(z,wl) for z in states[mp]];R=[b.group(z,wr) for z in states[mp]]
            D={}
            for t,i,j in [("historical",0,1),("later",1,2),("cumulative",0,2)]:
                if mode=="rolling" and t!="later":continue
                D[t]=b.diff(b.bounds(L[i],L[j]),b.bounds(R[i],R[j]))
            if mode!="rolling":
                for k in ["F","Q","M"]:np.testing.assert_allclose(D["historical"][k]+D["later"][k],D["cumulative"][k],atol=1e-11,rtol=0)
            for cohort,mask in [("quality",Q),("all",np.ones(len(I),bool))]:
                ii=np.flatnonzero(mask&keep)
                if not len(ii):continue
                hs=len(set(H[ii]));nc=len(set(countries[ii]))
                gate=len(ii)>=100 and hs>=50 and nc>=8
                if mode=="primary":gate=gate and len(ii)==int(mask.sum())
                audits.append(dict(catalogue=cat,mode=mode,cohort=cohort,n=len(ii),h6=hs,countries=nc,excluded=int(mask.sum()-len(ii)),mean_weight_coverage=float(cov[ii].mean()),zero_Q_ly=[int(z.zero_Q.iloc[ii].sum()) for z in L],zero_Q_other=[int(z.zero_Q.iloc[ii].sum()) for z in R],gate=bool(gate)))
                for t,z in D.items():
                    for rec in l.describe(z.iloc[ii].reset_index(drop=True),H[ii]):
                        rec.update(catalogue=cat,mode=mode,cohort=cohort,window=t,gate=bool(gate))
                        if mode=="primary" and cohort=="quality" and t=="later" and rec["endpoint"] in ["M","D_hi"]:
                            rec["supported"]=bool(gate and rec["ci98_75"][1]<0)
                        results.append(rec)
                    if mode=="primary":
                        tables.append(pd.concat([q0.iloc[I[ii]][["h","h6"]].reset_index(drop=True),z.iloc[ii].reset_index(drop=True)],axis=1).assign(catalogue=cat,cohort=cohort,window=t))
                if mode!="rolling":
                    zz=(D["later"][["F","Q","M"]]-D["historical"][["F","Q","M"]]).iloc[ii].reset_index(drop=True)
                    for rec in l.describe(zz,H[ii]):
                        rec.update(catalogue=cat,mode=mode,cohort=cohort,window="later_minus_historical",gate=bool(gate));results.append(rec)
    primary=[r for r in results if "supported" in r];assert len(primary)==4
    receipt=dict(status="COMPLETE" if all(r["gate"] for r in primary) else "STOP_SUPPORT",joint=all(r["supported"] for r in primary),prior226_replay=True,prior225_STOP_retained=True,source=src,third_artifacts=ART,metadata=metadata,audits=audits,results=results,limits="Retrospective third-period temporal extension of recorded host opportunity; same basins and source system, not independent field replication, feeding, abundance or causal sewage.")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(results).to_csv(out/"results.csv",index=False);pd.DataFrame(audits).to_csv(out/"support.csv",index=False)
    pd.concat(tables,ignore_index=True).to_csv(out/"basin_contrasts.csv",index=False)
    print("AUDIT",json.dumps(audits,allow_nan=False),flush=True)
    print("RESULTS",json.dumps([r for r in results if r["cohort"]=="quality" and r["endpoint"] in ["F","Q","M","A_lo","A_hi","C_lo","C_hi","D_hi"] and (r["mode"]=="primary" or r["endpoint"] in ["M","D_hi"])],allow_nan=False),flush=True)
    print("FINAL_STATUS",receipt["status"],receipt["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);x=ap.parse_args();main(x.work,x.out)
