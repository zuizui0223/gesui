#!/usr/bin/env python3
"""Exact nested host-family contributions to fixed-rank recorded host access."""
import argparse,importlib.util,itertools,json,pathlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261204_basin_lycaenidae_tail/fit.py"
sp=importlib.util.spec_from_file_location("prior221",P);l=importlib.util.module_from_spec(sp);sp.loader.exec_module(l)
a=l.a;p=l.p;h=l.h;q=l.q
assert p.blob(P.read_bytes())=="6cd6644c8eed6ffc800255c060fb72d0733d8abc"
NAMES=["fab","nonfab","unknown"]
SEED=20261204

def family_map(cross,keys):
    candidate={k:set() for k in keys};reasons={}
    for x in cross:
        k=str(x.get("accepted_speciesKey"))
        if k not in candidate:continue
        m=x.get("match") or {}
        if not isinstance(m,dict):continue
        fam=m.get("family")
        if k not in {str(m.get("usageKey")),str(m.get("speciesKey"))}:continue
        if str(m.get("rank","SPECIES")).upper()!="SPECIES":continue
        if not isinstance(fam,str) or not fam.strip() or fam.strip().upper()=="UNKNOWN":continue
        candidate[k].add(fam.strip())
    ans={}
    for k,v in candidate.items():
        ans[k]=next(iter(v)) if len(v)==1 else "UNKNOWN"
        reasons[k]="exact_key" if len(v)==1 else "conflict" if v else "unresolved"
    return ans,reasons

def state(X,N,A,H,cat,mp):
    hd=(X*H)@A.T
    count=[(X*~H*(cat==j))@A.T for j in range(3)]
    tt=sum(count);assert np.array_equal(hd+tt,X@A.T)
    prob={}
    for context in [0,1]:
        for mask in range(8):
            n=hd*context+sum([count[j] for j in range(3) if mask&(1<<j)],np.zeros_like(hd))
            prob[context,mask]=a.inc(n,N[:,None],mp)
    return prob,count

def allocate(prob,groups):
    # Groups are bitmasks of disjoint primitive categories; 3-way exact, or
    # 2-way sensitivity with every unknown assigned to one known category.
    assert sum(groups)==7 and all(x&y==0 for x,y in itertools.combinations(groups,2))
    out=[np.zeros_like(prob[0,0]) for _ in groups]
    n=len(groups)
    orders=list(itertools.permutations(range(n)))
    for ctx in [0,1]:
        for order in orders:
            mask=0
            for j in order:
                new=mask|groups[j]
                out[j]+=(prob[ctx,new]-prob[ctx,mask])/(2*len(orders))
                mask=new
    T=.5*(prob[0,7]+prob[1,7]-prob[1,0]);F=prob[1,7]
    np.testing.assert_allclose(sum(out),T,atol=1e-11,rtol=0)
    assert min(x.min() for x in out)>=-1e-12
    if n==2:out.append(np.zeros_like(T))
    return dict(fab=out[0],nonfab=out[1],unknown=out[2],tail=T,full=F,head=F-T,tail_minus_head=2*T-F,fab_minus_nonfab=out[0]-out[1])

def identities(z):
    np.testing.assert_allclose(z["fab"]+z["nonfab"]+z["unknown"],z["tail"],atol=1e-11,rtol=0)
    np.testing.assert_allclose(z["head"]+z["tail"],z["full"],atol=1e-11,rtol=0)
    np.testing.assert_allclose(z["tail"]-z["head"],z["tail_minus_head"],atol=1e-11,rtol=0)
    np.testing.assert_allclose(z["fab"]-z["nonfab"],z["fab_minus_nonfab"],atol=1e-11,rtol=0)

def group(z,w):
    out=pd.DataFrame({k:(v*w).sum(1) for k,v in z.items()})
    identities(out);return out

def mean_h6(x,nodes):
    return pd.DataFrame({"value":x,"h6":nodes}).groupby("h6").value.mean().mean()

def coverage(count,w,ii,nodes):
    f,n,u=[(x*w).sum(1) for x in count]
    den=mean_h6((f+n+u)[ii],nodes[ii])
    return float(mean_h6((f+n)[ii],nodes[ii])/den) if den>0 else 0.

def test():
    X=np.array([[60,30,10],[40,40,20]],dtype=int)
    N=X.sum(1);A=np.ones((1,3),int);H=np.array([[True,False,False],[True,False,False]])
    pr,_=state(X,N,A,H,np.array([0,1,2]),10)
    z=allocate(pr,[1,2,4]);assert np.all(z["fab"]==0)
    for gs in [[1,2,4],[5,2],[1,6]]:
        zz=allocate(pr,gs);identities(zz)
    d,r=family_map([{"accepted_speciesKey":1,"match":{"usageKey":1,"rank":"SPECIES","family":"Fabaceae"}},
                    {"accepted_speciesKey":2,"match":{"usageKey":9,"family":"Fabaceae"}}],["1","2"])
    assert d=={"1":"Fabaceae","2":"UNKNOWN"}

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test();a.test();e=p.replay(work);cap=[];orig=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return orig(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=orig
    BR,PR=q.raw_arrays(work,e,cap)
    roster=pd.read_csv(work/"roster.csv",dtype={"butterflyKey":str})
    keys=sorted(set(roster.loc[(roster.cutoff==3)&roster.common_eligible.astype(str).str.lower().isin(["true","1"]),"butterflyKey"]))
    assert len(keys)==94
    np.testing.assert_array_equal(BR,e["B"][:,[e["bidx"][k] for k in keys]])
    fam=np.array([e["bmeta"][k]["family"] for k in keys]);assert sum(fam=="Lycaenidae")==24
    # Recover exact plant column order independently of the captured array.
    import zipfile,io
    with zipfile.ZipFile(work/"gesui_eiv_source.zip") as f:
        tx=pd.read_csv(io.BytesIO(f.read("EU454_PLANT_11511_SOURCE_EIV_EXACT_CROSSWALK.csv")),dtype={"speciesKey":str})
    ok=set(tx.loc[(tx.GBIF_source_status=="OK")&(tx.gbif_rank=="SPECIES")&(tx.gbif_taxon_status=="ACCEPTED")&(tx.gbif_phylum=="Tracheophyta")&(tx.gbif_kingdom=="Plantae"),"speciesKey"])
    bm=e["bmeta"]
    old={(x["butterflyKey"],x["plantKey"]) for x in e["edges"] if x["butterflyKey"] in keys and x["plantKey"] in ok and bm[x["butterflyKey"]]["status"]=="ACCEPTED" and bm[x["butterflyKey"]]["accepted_speciesKey"]==x["butterflyKey"]}
    c=pd.read_csv(work/"clarke.csv",dtype={"butterflyKey":str,"plantKey":str})
    cl={(x.butterflyKey,x.plantKey) for x in c.loc[c.status<=3].itertuples() if x.butterflyKey in keys}
    ps=sorted(set(j for i,j in old|cl));assert len(ps)==824
    for edges,(_,_,A) in zip([old,cl],cap[:2]):
        np.testing.assert_array_equal(A,np.array([[(i,j) in edges for j in ps] for i in keys],int))
    FM,reasons=family_map(e["cross"],ps)
    cat=np.array([0 if FM[k]=="Fabaceae" else 2 if FM[k]=="UNKNOWN" else 1 for k in ps])
    pd.DataFrame({"plantKey":ps,"family":[FM[k] for k in ps],"family_status":[reasons[k] for k in ps]}).to_csv(out/"host_family_source.csv",index=False)
    d=e["d"];x=d.index[d.period=="2017-2019"];y=d.index[d.period=="2020-2022"]
    ab=d.loc[x,["h"]].assign(a=x).merge(d.loc[y,["h"]].assign(b=y),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();qual=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert (int(qual.sum()),len(set(nodes[qual])),len(set(nodes)))==(173,77,89)
    NB=np.asarray(e["NB"]);NP=np.asarray(e["NP"]);X0=PR[early];X1=PR[late]
    results=[];audits=[];basins=[]
    gold={"old":[-.02146305666117241,.020467409315747757,-.04193046597692019,-.05125752478115678],
          "clarke":[-.017104421379110328,.016309024053194704,-.03341344543230503,-.03147261221700067]}
    for name,(_,_,A) in zip(list(M)[:2],cap[:2]):
        A=A.astype(np.int64)
        edge_coverage=float(A[:,cat!=2].sum()/A.sum())
        label_coverage=float(np.sum((A.sum(0)>0)&(cat!=2))/np.sum(A.sum(0)>0))
        print("SOURCE_FAMILY",json.dumps(dict(catalogue=name,known_label_fraction=label_coverage,known_edge_fraction=edge_coverage,labels=int((A.sum(0)>0).sum()),fab_edges=int(A[:,cat==0].sum()),nonfab_edges=int(A[:,cat==1].sum()),unknown_edges=int(A[:,cat==2].sum()))),flush=True)
        for scenario,mb,mp,k in [("main",20,50,5),("rare10_25",10,25,5),("rank3",20,50,3),("rank10",20,50,10)]:
            B=a.inc(BR[early],NB[early,None],mb);H=a.head(X0,k)
            p0,c0=state(X0,NP[early],A,H,cat,mp);p1,c1=state(X1,NP[late],A,H,cat,mp)
            variants=[("primary","record",[1,2,4])] if scenario=="main" else [(scenario,"record",[1,2,4])]
            if scenario=="main":variants += [("uniform","uniform",[1,2,4]),("degree","degree",[1,2,4]),("pieridae","pieridae",[1,2,4]),("unknown_to_fab","record",[5,2]),("unknown_to_nonfab","record",[1,6])]
            for mode,weight,gs in variants:
                if weight=="pieridae":
                    L=l.norm(B*(fam=="Lycaenidae"));R=l.norm(B*(fam=="Pieridae"));keep=(L.sum(1)>0)&(R.sum(1)>0);wc=np.ones(len(B))
                else:L,R,keep,wc=l.weights(B,fam,A,weight)
                z0=allocate(p0,gs);z1=allocate(p1,gs)
                l0,l1=group(z0,L),group(z1,L);r0,r1=group(z0,R),group(z1,R)
                dl=l1-l0;dr=r1-r0;D=dl-dr
                for z in [dl,dr,D]:identities(z)
                for cohort,mask in [("quality",qual),("all",np.ones(len(qual),bool))]:
                    ii=np.flatnonzero(mask&keep)
                    if len(ii)==0:continue
                    cov=[coverage(c,w,ii,nodes) for c in [c0,c1] for w in [L,R]]
                    hs=len(set(nodes[ii]));country=len(set(q0.country.to_numpy()[ii]))
                    gate=len(ii)>=100 and hs>=50 and country>=8 and edge_coverage>=.8 and min(cov)>=.8
                    audits.append(dict(catalogue=name,mode=mode,cohort=cohort,n=len(ii),h6=hs,countries=country,edge_coverage=edge_coverage,label_coverage=label_coverage,weighted_tail_known_early_ly=cov[0],weighted_tail_known_early_other=cov[1],weighted_tail_known_late_ly=cov[2],weighted_tail_known_late_other=cov[3],mean_weight_coverage=float(wc[ii].mean()),gate=bool(gate)))
                    if mode=="primary" and cohort=="quality":
                        actual=[mean_h6(dl["tail"].to_numpy()[ii],nodes[ii]),mean_h6(dr["tail"].to_numpy()[ii],nodes[ii]),mean_h6(D["tail"].to_numpy()[ii],nodes[ii]),mean_h6(D["tail_minus_head"].to_numpy()[ii],nodes[ii])]
                        np.testing.assert_allclose(actual,gold[name],atol=1e-10,rtol=0)
                        basins.append(pd.concat([q0.iloc[ii][["h","h6"]].reset_index(drop=True),D.iloc[ii].reset_index(drop=True)],axis=1).assign(catalogue=name))
                    for groupname,z in [("lycaenidae",dl),("other",dr),("difference",D)]:
                        for r in l.describe(z.iloc[ii].reset_index(drop=True),nodes[ii]):
                            r.update(catalogue=name,mode=mode,cohort=cohort,group=groupname,gate=bool(gate))
                            if mode=="primary" and cohort=="quality" and groupname=="difference" and r["endpoint"] in ["fab","fab_minus_nonfab"]:
                                r["supported"]=bool(gate and r["ci98_75"][1]<0)
                            results.append(r)
    primary=[r for r in results if "supported" in r];assert len(primary)==4
    rec=dict(status="COMPLETE" if all(r["gate"] for r in primary) else "STOP_FAMILY_SOURCE_COVERAGE",joint=all(r["supported"] for r in primary),source=src,prior221_replay=True,audits=audits,results=results,limits="Record opportunity accounting, family metadata missingness retained, no observed feeding, abundance, causal sewage or resource depletion.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(results).to_csv(out/"results.csv",index=False);pd.DataFrame(audits).to_csv(out/"support.csv",index=False)
    pd.concat(basins,ignore_index=True).to_csv(out/"basin_contrasts.csv",index=False)
    print("AUDIT",json.dumps(audits,allow_nan=False),flush=True)
    print("RESULTS",json.dumps([r for r in results if r["cohort"]=="quality" and r["group"]=="difference" and r["endpoint"] in ["fab","nonfab","unknown","tail","fab_minus_nonfab"]],allow_nan=False),flush=True)
    print("FINAL_STATUS",rec["status"],rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);x=ap.parse_args();main(x.work,x.out)
