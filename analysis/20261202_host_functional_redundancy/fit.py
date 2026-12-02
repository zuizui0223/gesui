#!/usr/bin/env python3
"""Treatment-coherent host-profile residual beyond broad plant functional groups."""
import argparse, collections, hashlib, importlib.util, io, itertools, json, pathlib, re, zipfile
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

ROOT=pathlib.Path(__file__).resolve().parents[2]
SHA={
 "nutnet.zip":"23dfc003ad8fe09399d52e24cc3b3e27c6a3fe853b1ac87a1a847bcfdf6f64da",
 "host.zip":"1cf6ed4ee41282a7f1be2e5cc7e1542a186b4fef5e1a46adf5861543c0ebbd94",
 "eiv.zip":"1d3051d4c527421bec3ec3ba917422a9162afb81cc7f38db0d8130287174a14c",
 "pool.zip":"d83254006499bd562cb31f75f7e42febe107d655bfa79217aa42720d9d8e44a3",
 "clarke.csv":"62439bb6f224aecb9ac6dd9fe0830e82fa623042b1b08cda2bb066f9f4d943e3",
 "roster.csv":"f367b9f5774a34a8d4ed56bb4a1c380da2303459ddd51da0dd8fcaf37edf04bb"}
GROUPS=["CACTUS","FORB","GRAMINOID","GRASS","LEGUME","UNKNOWN","WOODY"]
PAT=np.array(list(itertools.product([1,-1],repeat=3)),float)
PAIRS=[(0,1),(0,2),(1,2)]

def sha(b):return hashlib.sha256(b).hexdigest()
def key(x):return str(x) if x is not None else ""
def norm(x):return " ".join(str(x).casefold().split())
def binom(x):return re.fullmatch("[a-z][a-z-]+ [a-z][a-z-]+",x) is not None
def truth(x):return str(x).casefold() in ("true","1")
def module(name,path):
    sp=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);return m
def member(z,name):
    paths=[p for p in z.namelist() if pathlib.PurePosixPath(p).name==name]
    assert len(paths)==1,(name,paths)
    return z.read(paths[0])

def load_graphs(work):
    for name,digest in SHA.items():assert sha((work/name).read_bytes())==digest,name
    with zipfile.ZipFile(work/"eiv.zip") as z:
        b=member(z,"EU454_PLANT_11511_SOURCE_EIV_EXACT_CROSSWALK.csv")
    assert sha(b)=="ab45f36c0dad047442bb958bcef3135b45014bafec8a70811bcafb6109a02679"
    tx=pd.read_csv(io.BytesIO(b),dtype={"speciesKey":str})
    assert len(tx)==11511 and tx.speciesKey.nunique()==11511
    meta=tx.set_index("speciesKey").to_dict("index")
    def accepted(k):
        v=meta.get(k,{})
        return v.get("GBIF_source_status")=="OK" and v.get("gbif_rank")=="SPECIES" and v.get("gbif_taxon_status")=="ACCEPTED" and v.get("gbif_phylum")=="Tracheophyta" and v.get("gbif_kingdom")=="Plantae"
    with zipfile.ZipFile(work/"host.zip") as z:
        old=json.loads(member(z,"verified_candidate_host_edges.json"))
        bm=json.loads(member(z,"butterfly_usage_aliases.json"))
        pm=json.loads(member(z,"plant_name_crosswalk.json"))
    assert len(old)==1565 and len(bm)==303
    bm={key(x["original_speciesKey"]):x for x in bm}
    old={(key(x["butterflyKey"]),key(x["plantKey"])) for x in old
         if accepted(key(x["plantKey"])) and bm[key(x["butterflyKey"])]["status"]=="ACCEPTED"
         and key(bm[key(x["butterflyKey"])]["accepted_speciesKey"])==key(x["butterflyKey"])}
    c=pd.read_csv(work/"clarke.csv",dtype={"butterflyKey":str,"plantKey":str})
    clarke=set(zip(c.loc[c.status<=3,"butterflyKey"],c.loc[c.status<=3,"plantKey"]))
    assert len(old)==1025 and len(clarke)==1974,(len(old),len(clarke))
    roster=pd.read_csv(work/"roster.csv",dtype={"butterflyKey":str})
    common=set(roster.loc[(roster.cutoff==3)&roster.common_eligible.map(truth),"butterflyKey"])
    assert len(common)==94
    graphs={n:{(b,p) for b,p in e if b in common} for n,e in [("old",old),("clarke",clarke)]}
    assert [len(graphs[x]) for x in ["old","clarke"]]==[653,1250]
    canonical=collections.defaultdict(set);alias=collections.defaultdict(set)
    for r in tx.itertuples(index=False):
        n=norm(r.gbif_canonical_name)
        if binom(n):canonical[n].add(r.speciesKey)
    for r in pm:
        k=key(r.get("accepted_speciesKey"));m=r["match"]
        if not accepted(k) or not r.get("api_success") or m.get("rank")!="SPECIES" or m.get("matchType")!="EXACT" or m.get("confidence")!=100 or m.get("status") not in ("ACCEPTED","SYNONYM"):continue
        for n in [norm(r["source_name"]),norm(m.get("canonicalName",""))]:
            if binom(n):alias[n].add(k)
    def mapper(x):
        n=norm(x)
        if not binom(n):return None
        c,a=canonical[n],alias[n]
        if a and c and a!=c:return None
        s=a|c
        if len(s)!=1:return None
        k=next(iter(s))
        return k if accepted(k) else None
    return common,graphs,mapper

def load_pool(work,common,site_codes):
    with zipfile.ZipFile(work/"pool.zip") as z:
        receipt=json.loads(member(z,"receipt.json"));rows=json.loads(member(z,"facets.json"))
        support=pd.read_csv(io.BytesIO(member(z,"support.csv")))
    assert receipt["status"]=="SOURCE_COMPLETE" and receipt["pilot_pass"] and set(map(str,receipt["common94"]))==common
    assert receipt["n_unique_queries"]==receipt["n_success"]==32 and len(rows)==32 and len(support)==36
    pools={25:{},50:{}}
    for r in rows:
        rad=int(r["radius_km"]);assert rad in pools and r["status"]=="OK"
        counts={str(k):int(v) for k,v in r["counts"].items()}
        cand=sorted(k for k in common if counts.get(k,0)>=2)
        good=r["total"]>=20 and r["coverage"] is not None and r["coverage"]>=.95 and len(cand)>=5
        for sid in r["sites"]:
            assert sid in site_codes and sid not in pools[rad]
            q=support[(support.site_code==sid)&(support.radius_km==rad)]
            assert len(q)==1 and truth(q.quality.iloc[0])==good and int(q.common94_at_least2.iloc[0])==len(cand)
            pools[rad][sid]=cand if good else None
    cohorts={}
    for rad,nc in [(25,10),(50,9)]:
        s={k:v for k,v in pools[rad].items() if v is not None}
        groups=receipt["summary"][str(rad)]["overlap_clusters"]
        assert len(s)==12 and len(groups)==nc and sorted(sum(groups,[]))==sorted(s)
        cohorts["local"+str(rad)]=(s,groups)
    return cohorts

def coherence(x,y,sign):
    return float(np.mean([sign[i]*sign[j]*(x[i]@y[j]+y[i]@x[j])/2/x.shape[1] for i,j in PAIRS]))

def project(A,K,G,keep,mapped_only):
    X=A.copy()
    if mapped_only:X[...,~keep]=0.
    assert (X.sum(-1)>0).all()
    P=X/X.sum(-1,keepdims=True)
    v=P.mean(axis=(0,1));numer=K.T*v[None,:];den=numer.sum(1,keepdims=True)
    Q=np.divide(numer,den,out=np.zeros_like(numer),where=den>0)
    Q[np.abs(Q)<1e-16]=0
    assert (Q>=0).all()
    C=P@K@Q;R=P-C
    np.testing.assert_allclose(C@K,P@K,atol=1e-12,rtol=0)
    np.testing.assert_allclose(R@K,0,atol=1e-12,rtol=0)
    total=P@G;between=C@G;within=R@G
    np.testing.assert_allclose(total,between+within,atol=1e-12,rtol=0)
    d=total[:,1]-total[:,0];b=between[:,1]-between[:,0];w=within[:,1]-within[:,0]
    np.testing.assert_allclose(d,b+w,atol=1e-12,rtol=0)
    v=[]
    for s in PAT:
        t=coherence(d,d,s);u=coherence(b,b,s);z=coherence(w,w,s);i=2*coherence(b,w,s)
        np.testing.assert_allclose(t,u+z+i,atol=1e-12,rtol=0)
        v.append([t,u,z,i,float((d*s[:,None]).mean()),float((b*s[:,None]).mean()),float((w*s[:,None]).mean()),
                  float(np.abs(d).mean()),float(np.abs(b).mean()),float(np.abs(w).mean())])
    return np.array(v),float(np.abs(R).sum(-1).mean()/2)

def selftest():
    # Group masses unchanged; within-group exchange moves one documented host.
    A=np.tile(np.array([[8.,2.,2.],[2.,8.,2.]])[None,:,:],(3,1,1))
    K=np.array([[1,0],[1,0],[0,1]],float);G=np.array([[1,0],[0,1],[0,0]],float)
    z,_=project(A,K,G,np.ones(3,bool),False)
    assert z[0,2]>0 and abs(z[0,1])<1e-14
    # Identical host profiles within each functional group eliminate within component.
    z,_=project(A,K,np.array([[1,0],[1,0],[0,1]],float),np.ones(3,bool),False)
    assert abs(z[0,2])<1e-14 and abs(z[0,0])<1e-14

def summarize(B,clusters,seed=20261202):
    n=len(B);assert B.shape==(n,8,10)
    rng=np.random.default_rng(seed)
    pi=rng.integers(0,8,(19999,n));bi=rng.integers(0,n,(20000,n))
    ci=rng.integers(0,len(clusters),(10000,len(clusters)))
    sizes=np.array([len(x) for x in clusters]);den=sizes[ci].sum(1)
    names=["total_coherence","between_coherence","within_coherence","cross_coherence",
           "mean_shift","between_mean_shift","within_mean_shift","abs_shift","between_abs_shift","within_abs_shift"]
    rows=[]
    for k,name in enumerate(names):
        value=float(B[:,0,k].mean())
        null=B[np.arange(n)[None,:],pi,k].mean(1)
        boot=B[bi,0,k].mean(1)
        sums=np.array([B[g,0,k].sum() for g in clusters]);cb=sums[ci].sum(1)/den
        up=(1+(null>=value-1e-14).sum())/20000;down=(1+(null<=value+1e-14).sum())/20000
        r=dict(endpoint=name,estimate=value,site95=np.quantile(boot,[.025,.975]).tolist(),cluster95=np.quantile(cb,[.025,.975]).tolist())
        if name=="within_coherence":r["p"]=float(min(1,2*min(up,down)))
        rows.append(r)
    return rows

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);selftest()
    common,graphs,mapper=load_graphs(work)
    p=module("nutnet_source",ROOT/"analysis/20261201_nutnet_winner/fit.py")
    raw,meta=p.load(work/"nutnet.zip");_,_,replay=p.make(raw,meta)
    d=raw[(raw.year_trt==4)&(raw.max_cover>0)].copy()
    meta=meta.set_index("site_code")
    eu=set(meta.index[meta.Continent.eq("Europe")])
    d=d[d.site_code.isin(eu)].copy()
    d["arm"]=d.trt.astype(str).str.strip().str.casefold();d["tax"]=d.standard_taxon.astype(str).str.strip()
    d["group"]=d.functional_group.fillna("UNKNOWN").astype(str).str.strip().str.upper()
    assert len(eu)==18 and len(d)==1748 and d.tax.nunique()==322 and set(d.group)<=set(GROUPS)
    mapped={k:mapper(k) for k in sorted(d.tax.unique())}
    cohorts=load_pool(work,common,eu)
    coords=collections.defaultdict(list)
    for sid in sorted(eu):coords[(float(meta.loc[sid,"Latitude"]),float(meta.loc[sid,"Longitude"]))].append(sid)
    assert len(coords)==16
    cohorts["fixed94"]=({s:sorted(common) for s in sorted(eu)},list(coords.values()))
    sites={};cover=[];nplot=0;nb=0
    for sid,g in d.groupby("site_code",sort=True):
        blocks=sorted(g.block.unique());tax=sorted(g.tax.unique());assert len(blocks)==3
        group=[]
        for k in tax:
            s=set(g.loc[g.tax==k,"group"]);group.append(next(iter(s)) if len(s)==1 and "UNKNOWN" not in s else "UNKNOWN")
        K=np.eye(len(GROUPS))[[GROUPS.index(k) for k in group]]
        A=np.zeros((3,2,len(tax)))
        for i,b in enumerate(blocks):
            for j,arm in enumerate(["control","npk"]):
                v=g[(g.block==b)&(g.arm==arm)];n=v["plot"].nunique();assert n>=1;nplot+=n
                A[i,j]=(v.groupby("tax").max_cover.sum()/n).reindex(tax,fill_value=0)
        nb+=len(blocks)
        keep=np.array([mapped[k] is not None for k in tax],bool)
        cov=A[...,keep].sum(-1)/A.sum(-1)
        cover.append(dict(site=sid,control=float(cov[:,0].mean()),npk=float(cov[:,1].mean()),minimum=float(cov.min())))
        sites[sid]=(A,K,keep,[mapped[k] for k in tax])
    assert nb==54 and nplot==114 and len(sites)==18
    coverage=pd.DataFrame(cover).set_index("site")
    rows=[];audits=[];site_rows=[]
    for cohort,(pool,group) in cohorts.items():
        sids=sorted(pool);n=len(sids);cl=[[sids.index(k) for k in g] for g in group]
        assert sorted(sum(cl,[]))==list(range(n))
        cov=coverage.loc[sids]
        gate=bool(cov.control.mean()>=.9 and cov.npk.mean()>=.9 and ((cov.control>=.7)&(cov.npk>=.7)).sum()>=10)
        for mode in ["all_cover","mapped_only"]:
            if mode=="mapped_only" and any((sites[s][0][...,sites[s][2]].sum(-1)<=0).any() for s in sids):
                audits.append(dict(cohort=cohort,mode=mode,status="STOP_EMPTY_MAPPED_ARM"));continue
            for cat,edges in graphs.items():
                B=[];turn=[]
                for sid in sids:
                    A,K,keep,tax=sites[sid];cand=pool[sid];assert len(cand)>=5
                    G=np.array([[(b,k) in edges for b in cand] for k in tax],float)
                    z,drift=project(A,K,G,keep,mode=="mapped_only")
                    B.append(z);turn.append(drift)
                    site_rows.append(dict(cohort=cohort,mode=mode,catalogue=cat,site=sid,candidates=len(cand),mapped_control=float(cov.loc[sid,"control"]),mapped_npk=float(cov.loc[sid,"npk"]),total_coherence=float(z[0,0]),between_coherence=float(z[0,1]),within_coherence=float(z[0,2]),cross_coherence=float(z[0,3])))
                for r in summarize(np.stack(B),cl):
                    rows.append(dict(cohort=cohort,mode=mode,catalogue=cat,coverage_gate=gate,sites=n,**r))
                audits.append(dict(cohort=cohort,mode=mode,catalogue=cat,sites=n,clusters=len(cl),mean_candidates=float(np.mean([len(pool[s]) for s in sids])),mapped_control=float(cov.control.mean()),mapped_npk=float(cov.npk.mean()),both70=int(((cov.control>=.7)&(cov.npk>=.7)).sum()),gate=gate,mean_composition_residual=float(np.mean(turn))))
    primary=[r for r in rows if r["cohort"]=="local25" and r["mode"]=="all_cover" and r["endpoint"]=="within_coherence"]
    assert len(primary)==2
    for r,pv in zip(primary,multipletests([r["p"] for r in primary],method="holm")[1]):
        r["holm_p"]=float(pv);r["supported"]=bool(r["coverage_gate"] and pv<.05 and r["site95"][0]>0 and r["cluster95"][0]>0)
    receipt=dict(status="COMPLETE",source_hashes=SHA,source_replay=replay,native_labels=322,mapped_labels=sum(v is not None for v in mapped.values()),mapped_unique_keys=len(set(v for v in mapped.values() if v is not None)),primary_joint=all(r["supported"] for r in primary),audits=audits,results=rows,limits="Potential documented host profiles only; no feeding, abundance, causal trophic transmission or sewage.")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(rows).to_csv(out/"results.csv",index=False);pd.DataFrame(site_rows).to_csv(out/"site_contrasts.csv",index=False);coverage.to_csv(out/"mapping_coverage.csv")
    print("SOURCE_MAPPING",receipt["mapped_labels"],receipt["mapped_unique_keys"],flush=True)
    print("AUDIT",json.dumps(audits,allow_nan=False),flush=True)
    print("RESULT",json.dumps(rows,allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",receipt["primary_joint"],flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
