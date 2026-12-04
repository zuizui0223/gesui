#!/usr/bin/env python3
"""Source-locked four-period common-support trough diagnostic."""
import argparse,collections,hashlib,importlib.util,json,pathlib,zipfile
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261204_basin_host_multiplicity_third_period/fit.py"
sp=importlib.util.spec_from_file_location("prior227",P);t=importlib.util.module_from_spec(sp);sp.loader.exec_module(t)
b=t.b;s=t.s;v=t.v;a=t.a;p=t.p;q=t.q;l=t.l
assert v.blob(P.read_bytes())=="8071def5bf7f07dc8c7e7c7911c89979f350d383"
SEED=20261204
ART={14926535848:"4e255d800a1e7aa0888d0b9f12f76dcdd87e0b6e193c414b47cb16e0d0948e81",14926561547:"4b896a3843b6b53a47bd1f25cbede2cf209fb64a005c52a48c955f68d92b7b9d",14925978010:"cb47dbfed5b343fe2b548ce30a02d994bea7c9f7a64ab7cc27c9d79ec20db10d",14926772317:"a6618c414e8787ba405cfb0a3425e062bf52f6a36ce0a202957497319bf183f5",14925558672:"2a3fff62ef2aff381ae2c500e9bf0a3bb34ee77f535b9450ba706b33a0dc8186"}
TIMES=["2014-2016","2017-2019","2020-2022","2023-2025"]
def earlier(work,q0,qual,keys,plants,bmeta):
    members={}
    wanted=[f"earlier_full_{k}.json" for k in range(4)]+["earlier_period_support.json","four_window_support.json"]
    for ident,digest in ART.items():
        f=work/(str(ident)+".zip");assert hashlib.sha256(f.read_bytes()).hexdigest()==digest
        with zipfile.ZipFile(f) as z:
            for name in z.namelist():
                stem=pathlib.PurePosixPath(name).name
                if stem in wanted:
                    assert stem not in members;members[stem]=json.loads(z.read(name))
    assert set(members)==set(wanted)
    gate={str(r["h"]):r for r in members["earlier_period_support.json"]}
    assert len(gate)==222 and set(gate)==set(q0.h)
    fac={}
    for k in range(4):
        for r in members[f"earlier_full_{k}.json"]:
            key=(str(r["HYBAS_ID_L07"]),r["group"])
            assert key not in fac and r["period"]=="2014-2016";fac[key]=r
    assert len(fac)==1332 and all(r["source_status"]=="ok" for r in fac.values())
    X=[];Y=[];NB=[];NP=[];idx=[];quality=[];coverage=[];newkeys=set();newrecords=0
    for i,row in enumerate(q0.itertuples()):
        h=str(row.h);g=gate[h];assert str(g["h6"])==row.h6 and bool(g["prior_quality"])==bool(qual[i])
        rs=[fac[h,f] for f in t.FAMS];z=fac[h,"Plantae"];complete=all(r["source_status"]=="ok" for r in rs+[z])
        assert complete==g["complete"] and complete
        nP=z["source_facetted_occurrence_count"];nB=sum(r["source_facetted_occurrence_count"] for r in rs)
        cv=min(r["source_facet_coverage"] or 0 for r in rs+[z])
        assert nP==g["plant_facetted_n"] and nB==g["butterfly_facetted_n"] and abs(cv-g["minimum_coverage"])<1e-12
        good=nP>=50 and nB>=20
        assert good==g["rarefaction_support"] and bool(good and cv>=.8 and qual[i])==g["historical_three_period_quality"]
        if not good:continue
        bc=collections.Counter()
        for family,r in zip(t.FAMS,rs):
            for k,n in r["source_speciesKey_counts"].items():
                k=str(k)
                if k in bmeta:assert bmeta[k]["family"]==family
                else:newkeys.add(k);newrecords+=n
                bc[k]+=n
        pc={str(k):n for k,n in z["source_speciesKey_counts"].items()}
        assert sum(bc.values())==nB and sum(pc.values())==nP
        B=np.array([bc.get(k,0) for k in keys],np.int64);C=np.array([pc.get(k,0) for k in plants],np.int64)
        idx.append(i);quality.append(g["historical_three_period_quality"]);X.append(B);Y.append(C);NB.append(nB);NP.append(nP)
        coverage.append(dict(h=h,h6=row.h6,quality=bool(g["historical_three_period_quality"]),common94_fraction=float(B.sum()/nB),prior_key_fraction=float(sum(n for k,n in bc.items() if k in bmeta)/nB),plant_union_fraction=float(C.sum()/nP)))
    I=np.array(idx);Q=np.array(quality,bool);nodes=q0.h6.to_numpy()[I]
    assert (len(I),len(set(nodes)),int(Q.sum()),len(set(nodes[Q])))==(207,80,145,64)
    print("EARLIER_SOURCE",json.dumps(dict(eligible=len(I),quality=int(Q.sum()),new_butterfly_keys=len(newkeys),new_key_records=int(newrecords),min_prior_key_fraction=min(x["prior_key_fraction"] for x in coverage),median_common94_fraction=float(np.median([x["common94_fraction"] for x in coverage])))),flush=True)
    return I,Q,np.array(X),np.array(Y),np.array(NB),np.array(NP),pd.DataFrame(coverage),members["four_window_support.json"]

def mean_h6(X,nodes):
    return X.assign(h6=nodes).groupby("h6").mean().mean()

def corr(x,y,nodes):
    z=pd.DataFrame(dict(x=x,y=y,h6=nodes)).groupby("h6").mean().to_numpy()
    if np.min(z.std(0))<1e-14:return dict(status="STOP_CONSTANT")
    ids=np.random.default_rng(SEED).integers(0,len(z),(10000,len(z)));w=z[ids];w-=w.mean(1,keepdims=True)
    den=np.sqrt((w[:,:,0]**2).sum(1)*(w[:,:,1]**2).sum(1));ok=den>0
    if not ok.any():return dict(status="STOP_CONSTANT")
    cs=(w[:,:,0]*w[:,:,1]).sum(1)[ok]/den[ok]
    return dict(status="FIT",estimate=float(np.corrcoef(z.T)[0,1]),ci95=np.quantile(cs,[.025,.975]).tolist(),h6=len(z),n_boot=int(ok.sum()))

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
    assert len(keys)==94;np.testing.assert_array_equal(BR,e["B"][:,[e["bidx"][k] for k in keys]])
    plants=sorted(fammap);assert len(plants)==824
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
    I,Q,B2,P2,NB2,NP2,c2=t.third(work,q0,qual,keys,plants,e["bmeta"])
    # Replay PR227 on exact three-period source roster before opening earlier counts.
    gold={"old":[[-.030155361025512445,-.015073947370589149,-.011057323092154433,-.011228876168147814],[.059146020474167026,.03459871418702094,.026757643503927293,.02901887369378458]],
          "clarke":[[-.035140546374948775,-.028106329378417633,-.0238278676890203,-.024652496413358527],[.06652165622126424,.042402843124523255,.034674437127587,.03881985345060637]]}
    oldstates={}
    for cat,(_,_,A) in zip(list(M)[:2],cap[:2]):
        states=[s.probs(A,X[I],NP[early[I]],50),s.probs(A,Y[I],NP[late[I]],50),s.probs(A,P2,NP2,50)];oldstates[cat]=states
        B=a.inc(BR[early[I]],NB[early[I],None],20);wl,wr,keep,cov=l.weights(B,fam,A,"record");assert keep[Q].all()
        L=[b.group(z,wl) for z in states];R=[b.group(z,wr) for z in states]
        for j in range(2):
            D=b.diff(b.bounds(L[j],L[j+1]),b.bounds(R[j],R[j+1]))
            np.testing.assert_allclose(mean_h6(D.loc[Q,["F","Q","M","D_hi"]],nodes[I][Q]),gold[cat][j],atol=1e-10,rtol=0)
    J,Qm,Bm,Pm,NBm,NPm,cm,gate=earlier(work,q0,qual,keys,plants,e["bmeta"])
    common=np.intersect1d(I,J);i=np.searchsorted(I,common);j=np.searchsorted(J,common)
    assert np.array_equal(I[i],J[j]);quality=Q[i]&Qm[j];H=nodes[common];countries=q0.country.to_numpy()[common]
    assert gate["source_only"] and set(gate["eligible_ids"])==set(q0.h.iloc[common]) and set(gate["quality_ids"])==set(q0.h.iloc[common[quality]])
    assert (len(common),len(set(H)),int(quality.sum()),len(set(H[quality])))==(202,79,116,57)
    cm.assign(period=TIMES[0]).to_csv(out/"earlier_source_coverage.csv",index=False);c2.assign(period=TIMES[3]).to_csv(out/"later_source_coverage.csv",index=False)
    records=[];audits=[];correlations=[];tables=[]
    for cat,(_,_,A) in zip(list(M)[:2],cap[:2]):
        def ss(z):return {k:x[i] for k,x in z.items()}
        states={50:[s.probs(A,Pm[j],NPm[j],50)]+[ss(z) for z in oldstates[cat]]}
        for mode,mb,mp,wt,anchor in [("primary",20,50,"record",1),("earliest_anchor",20,50,"record",0),("uniform",20,50,"uniform",1),("degree",20,50,"degree",1),("family_equal",20,50,"family_equal",1),("rare10_25",10,25,"record",1)]:
            if mp not in states:states[mp]=[s.probs(A,Pm[j],NPm[j],mp),s.probs(A,X[common],NP[early[common]],mp),s.probs(A,Y[common],NP[late[common]],mp),s.probs(A,P2[i],NP2[i],mp)]
            B=a.inc(Bm[j],NBm[j,None],mb) if anchor==0 else a.inc(BR[early[common]],NB[early[common],None],mb)
            wl,wr,keep,cov=l.weights(B,fam,A,wt)
            L=[b.group(z,wl) for z in states[mp]];R=[b.group(z,wr) for z in states[mp]]
            G=[x[["F","Q","M"]]-y[["F","Q","M"]] for x,y in zip(L,R)]
            D={}
            for tag,k,n in [("early",0,1),("middle",1,2),("late",2,3),("cumulative",0,3),("middle_vs_earliest",0,2),("middle_vs_latest",3,2)]:
                D[tag]=b.diff(b.bounds(L[k],L[n]),b.bounds(R[k],R[n]))
                np.testing.assert_allclose(D[tag][["F","Q","M"]],G[n]-G[k],atol=1e-11,rtol=0)
            for col in ["F","Q","M"]:np.testing.assert_allclose(D["early"][col]+D["middle"][col]+D["late"][col],D["cumulative"][col],atol=1e-11,rtol=0)
            for cohort,mask in [("quality",quality),("all",np.ones(len(common),bool))]:
                ii=np.flatnonzero(mask&keep)
                if not len(ii):continue
                hs=len(set(H[ii]));nc=len(set(countries[ii]));ok=len(ii)>=100 and hs>=50 and nc>=8
                if mode=="primary":ok=ok and len(ii)==int(mask.sum())
                audits.append(dict(catalogue=cat,mode=mode,cohort=cohort,n=len(ii),h6=hs,countries=nc,excluded=int(mask.sum()-len(ii)),gate=bool(ok),mean_weight_coverage=float(cov[ii].mean()),zero_Q_ly=[int(z.zero_Q.iloc[ii].sum()) for z in L],zero_Q_other=[int(z.zero_Q.iloc[ii].sum()) for z in R]))
                items=[("gap_"+time,z) for time,z in zip(TIMES,G)]+list(D.items())
                for time,Lx,Rx in zip(TIMES,L,R):items.extend([("ly_"+time,Lx[["F","Q","M"]]),("other_"+time,Rx[["F","Q","M"]])])
                for tag,z in items:
                    U=z.iloc[ii].reset_index(drop=True)
                    for rec in l.describe(U,H[ii]):
                        rec.update(catalogue=cat,mode=mode,cohort=cohort,contrast=tag,gate=bool(ok))
                        ep=rec["endpoint"]
                        if mode=="primary" and ep in ["F","Q","M","A_lo","A_hi","C_lo","C_hi","D_hi"]:
                            df=pd.DataFrame(dict(value=U[ep],h6=H[ii],country=countries[ii]))
                            rec["country_equal"]=float(df.groupby(["country","h6"]).value.mean().groupby("country").mean().mean())
                            loo=[float(df.loc[df.country!=cc].groupby("h6").value.mean().mean()) for cc in sorted(set(countries[ii]))]
                            rec["leave_country_range"]=[min(loo),max(loo)]
                        if mode=="primary" and cohort=="quality" and tag in ["middle_vs_earliest","middle_vs_latest"] and ep=="M":rec["supported"]=bool(ok and rec["ci98_75"][1]<0)
                        records.append(rec)
                    if mode=="primary":
                        tables.append(pd.concat([q0.iloc[common[ii]][["h","h6"]].reset_index(drop=True),U],axis=1).assign(catalogue=cat,cohort=cohort,contrast=tag))
                for left,right,tag in [("early","late","disjoint"),("middle","late","adjacent_shared_middle")]:
                    rec=corr(D[left].M.to_numpy()[ii],D[right].M.to_numpy()[ii],H[ii]);rec.update(catalogue=cat,mode=mode,cohort=cohort,comparison=tag);correlations.append(rec)
    primary=[r for r in records if "supported" in r];assert len(primary)==4
    receipt=dict(status="COMPLETE" if all(r["gate"] for r in primary) else "STOP_SUPPORT",joint=all(r["supported"] for r in primary),prior227_replay=True,prior227_directional_fail_retained=True,source=src,earlier_artifacts=ART,metadata=metadata,audits=audits,results=records,correlations=correlations,limits="Four-period retrospective recorded opportunity, same basin source, common support, shared endpoints. No causal recovery, actual feeding, true abundance, or wastewater attribution.")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    for name,z in [("results",records),("support",audits),("correlations",correlations)]:pd.DataFrame(z).to_csv(out/(name+".csv"),index=False)
    pd.concat(tables,ignore_index=True).to_csv(out/"basin_contrasts.csv",index=False)
    print("AUDIT",json.dumps(audits,allow_nan=False),flush=True)
    print("RESULTS",json.dumps([r for r in records if r["cohort"]=="quality" and r["endpoint"] in ["M","F","A_lo","A_hi","C_lo","C_hi","D_hi"] and (r["mode"]=="primary" or r["endpoint"]=="M" and r["contrast"] in ["middle_vs_earliest","middle_vs_latest"])],allow_nan=False),flush=True)
    print("CORRELATIONS",json.dumps([r for r in correlations if r["mode"]=="primary"],allow_nan=False),flush=True)
    print("FINAL_STATUS",receipt["status"],receipt["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);x=ap.parse_args();main(x.work,x.out)
