#!/usr/bin/env python3
"""Conditional, fixed-effort host identity reference on the original basin panel."""
import argparse,hashlib,importlib.util,io,json,pathlib,zipfile
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
from sklearn.cluster import KMeans
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261204_basin_host_family_recovery/fit.py"
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
assert blob(P.read_bytes())=="9a8319d04f86ee5b33450adba36d54185db9833b"
sp=importlib.util.spec_from_file_location("prior223",P);r=importlib.util.module_from_spec(sp);sp.loader.exec_module(r)
sp=importlib.util.spec_from_file_location("prior222",r.P);f=importlib.util.module_from_spec(sp);sp.loader.exec_module(f)
a=f.a;p=f.p;q=f.q;l=f.l
SEED=20261204
END=["full","tail","tail_minus_head"]

def member(z,name):
    keys=[k for k in z.namelist() if pathlib.PurePosixPath(k).name==name]
    assert len(keys)==1,(name,keys)
    return z.read(keys[0])

def source(work):
    old,tx=r.inputs(work)
    src=work/"family223_source.zip";fit=work/"family223_fit.zip"
    assert sha(src.read_bytes())=="976ea197a5f62e3f87b3859824394a765a7267968e740b1bd7f602f851ab02ff"
    assert sha(fit.read_bytes())=="a2ea893145f1e86e89528d2eb83536fd706ecff7f88e6a3bd8f73f925c32d32b"
    with zipfile.ZipFile(src) as z:
        receipt=json.loads(member(z,"source_receipt.json"));raw=member(z,"raw_responses.jsonl");csv=member(z,"recovered.csv")
    assert sha(raw)==receipt["raw_sha256"]=="4186a284b18025c4599befab43806948fa8c9827bdb715f7ac1ca9ba2478cf5e"
    assert sha(csv)==receipt["recovered_sha256"]
    records=[json.loads(x) for x in raw.decode().splitlines()];assert len(records)==402
    canonical=tx.set_index("speciesKey").gbif_canonical_name.to_dict()
    recovered={}
    for x in records:
        k=x["plantKey"];assert sha(x["body_text"].encode())==x["body_sha256"]
        assert json.loads(x["body_text"])==x["raw_json"]
        assert r.validate(k,canonical[k],x["raw_json"])==("accepted",x["family"])
        recovered[k]=x["family"]
    assert len(recovered)==402 and set(recovered)==set(old.loc[old.family=="UNKNOWN","plantKey"])
    fam=dict(zip(old.plantKey,old.family));fam.update(recovered)
    with zipfile.ZipFile(fit) as z:df=pd.read_csv(io.BytesIO(member(z,"host_family_source.csv")),dtype=str,keep_default_na=False)
    assert len(df)==824 and df.plantKey.nunique()==824 and fam==dict(zip(df.plantKey,df.family))
    assert "UNKNOWN" not in fam.values()
    return fam,receipt

class LUT:
    def __init__(self,N,X,m):
        self.N=np.asarray(N,dtype=np.int64);self.m=m
        maxima=X.sum(1).astype(np.int64)
        assert np.all(maxima<=self.N) and np.all(self.N>=m)
        self.offset=np.r_[0,np.cumsum(maxima+1)[:-1]]
        self.maximum=maxima
        total=int(np.sum(maxima+1))
        assert total<=50_000_000,"STOP_LUT_MEMORY"
        self.val=np.empty(total,float)
        for i,(n,j,lim) in enumerate(zip(self.N,self.offset,maxima)):
            v=np.ones(lim+1);v[0]=0
            k=min(lim,n-m)
            if k:
                # P(no hit | n successes) / P(no hit | n-1 successes)
                # = (N-(n-1)-m)/(N-(n-1)).
                v[1:k+1]=-np.expm1(np.cumsum(np.log1p(-m/(n-np.arange(k,dtype=float)))))
            self.val[j:j+lim+1]=v
        self.error=0.
    def get(self,C,check=False):
        assert C.shape[0]==len(self.N)
        assert np.issubdtype(C.dtype,np.integer) and C.min()>=0 and np.all(C<=self.maximum[:,None])
        z=self.val[self.offset[:,None]+C]
        if check:
            b=a.inc(C,self.N[:,None],self.m)
            self.error=max(self.error,float(np.max(np.abs(z-b))))
            np.testing.assert_allclose(z,b,atol=2e-12,rtol=0)
        return z

def endpoints(A,Xh,Xt,lut,check=False):
    Z=csr_matrix(A)
    H=(Z@Xh.T).T;T=(Z@Xt.T).T
    h=lut.get(H,check);t=lut.get(T,check);g=lut.get(H+T,check)
    tail=(t+g-h)/2
    assert np.min(tail)>=-1e-12 and np.max(tail-g)<=1e-12
    return np.stack([g,tail,2*tail-g],axis=2)

def contrast(A,Xh,Xt,Yh,Yt,lut0,lut1,W,check=False):
    D=endpoints(A,Yh,Yt,lut1,check)-endpoints(A,Xh,Xt,lut0,check)
    return np.stack([np.einsum("ij,ijk->ik",w,D) for w in W])

def strata(F,pre,geo,active,mode):
    groups={}
    for i in np.flatnonzero(active):
        key=(str(F[i]),) if mode=="family_only" else (str(F[i]),int(pre[i])) if mode=="family_prevalence" else (str(F[i]),int(pre[i]),int(geo[i]))
        groups.setdefault(key,[]).append(int(i))
    return [np.array(groups[k],dtype=int) for k in sorted(groups)]
def coverage(A,groups,ly):
    moving=np.zeros(A.shape[1],bool)
    for j in groups:
        if len(j)>1 and np.any(A[:,j]!=A[:,j[:1]]):moving[j]=True
    return [float(A[g][:,moving].sum()/A[g].sum()) for g in (np.ones(len(ly),bool),ly,~ly)]

def h6matrix(nodes,mask):
    idx=np.flatnonzero(mask);n=np.array(sorted(set(nodes[idx])))
    P=np.zeros((len(n),len(nodes)),float)
    for k,h in enumerate(n):
        i=idx[nodes[idx]==h];P[k,i]=1/len(i)
    assert np.allclose(P.sum(1),1)
    return P,n

def stat(obs,ref,H,n,permstats):
    x=H@obs;y=H@ref;d=x-y;estimate=float(x.mean());null=float(y.mean())
    I=np.random.default_rng(SEED).integers(0,len(n),size=(10000,len(n)))
    bs=d[I].mean(1)
    ns=np.asarray(permstats)
    np.testing.assert_allclose(ns.mean(),null,atol=1e-10,rtol=0)
    return dict(observed=estimate,null_mean=null,null_sd=float(ns.std(ddof=1)),null_q95=np.quantile(ns,[.025,.975]).tolist(),p_lower=float((1+np.sum(ns<=estimate+1e-14))/(1+len(ns))),observed_minus_null=float(d.mean()),ci95=np.quantile(bs,[.025,.975]).tolist(),ci98_75=np.quantile(bs,[.00625,.99375]).tolist(),h6=len(n))

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);fammap,source_receipt=source(work)
    a.test();e=p.replay(work);cap=[];orig=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return orig(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=orig
    BR,PR=q.raw_arrays(work,e,cap)
    roster=pd.read_csv(work/"roster.csv",dtype={"butterflyKey":str})
    keys=sorted(set(roster.loc[(roster.cutoff==3)&roster.common_eligible.astype(str).str.lower().isin(["true","1"]),"butterflyKey"]))
    assert len(keys)==94
    np.testing.assert_array_equal(BR,e["B"][:,[e["bidx"][k] for k in keys]])
    ly=np.array([e["bmeta"][k]["family"]=="Lycaenidae" for k in keys]);assert ly.sum()==24
    with zipfile.ZipFile(work/"gesui_eiv_source.zip") as z:tx=pd.read_csv(io.BytesIO(z.read(r.EIV_MEMBER)),dtype={"speciesKey":str})
    ok=set(tx.loc[(tx.GBIF_source_status=="OK")&(tx.gbif_rank=="SPECIES")&(tx.gbif_taxon_status=="ACCEPTED")&(tx.gbif_phylum=="Tracheophyta")&(tx.gbif_kingdom=="Plantae"),"speciesKey"])
    bm=e["bmeta"];old={(x["butterflyKey"],x["plantKey"]) for x in e["edges"] if x["butterflyKey"] in keys and x["plantKey"] in ok and bm[x["butterflyKey"]]["status"]=="ACCEPTED" and bm[x["butterflyKey"]]["accepted_speciesKey"]==x["butterflyKey"]}
    c=pd.read_csv(work/"clarke.csv",dtype={"butterflyKey":str,"plantKey":str})
    cl={(x.butterflyKey,x.plantKey) for x in c.loc[c.status<=3].itertuples() if x.butterflyKey in keys}
    ps=sorted(set(j for i,j in old|cl));assert len(ps)==824 and set(ps)==set(fammap)
    F=np.array([fammap[k] for k in ps])
    for edges,(_,_,A) in zip([old,cl],cap[:2]):
        np.testing.assert_array_equal(A,np.array([[(i,j) in edges for j in ps] for i in keys],int))
    d=e["d"];x=d.index[d.period=="2017-2019"];y=d.index[d.period=="2020-2022"]
    ab=d.loc[x,["h"]].assign(a=x).merge(d.loc[y,["h"]].assign(b=y),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();qual=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert (int(qual.sum()),len(set(nodes[qual])),len(set(nodes)))==(173,77,89)
    NB=np.asarray(e["NB"]);NP=np.asarray(e["NP"]);X=PR[early].astype(np.int64);Y=PR[late].astype(np.int64)
    B=a.inc(BR[early],NB[early,None],20);H=a.head(X,5)
    L=l.norm(B*ly);R=l.norm(B*~ly)
    U=l.norm((B>0)*ly);V=l.norm((B>0)*~ly)
    assert np.all(L.sum(1)>0) and np.all(R.sum(1)>0)
    W=[L-R,U-V]
    Hq,nq=h6matrix(nodes,qual);Ha,na=h6matrix(nodes,np.ones(len(nodes),bool))
    Xh=X*H;Xt=X*~H;Yh=Y*H;Yt=Y*~H
    lut0=LUT(NP[early],X,50);lut1=LUT(NP[late],Y,50)
    # Freeze source-only geography and prevalence from early quality H6 incidence.
    incidence=np.array([(X[qual&(nodes==i)]>0).any(0) for i in nq]).T.astype(float)
    prevalence=incidence.sum(1)
    pre=np.digitize(prevalence,[1,6,21,51])
    norm=np.linalg.norm(incidence,axis=1);geo=np.full(len(ps),-1,int)
    geo[norm>0]=KMeans(n_clusters=4,random_state=SEED,n_init=10).fit_predict(incidence[norm>0]/norm[norm>0,None])
    rows=[];audits=[];nulls=[]
    gold={"old":[-.03260340717268354,-.04193046597692019,-.05125752478115678],"clarke":[-.03535427864760937,-.03341344543230503,-.03147261221700067]}
    for name,(_,_,A) in zip(list(M)[:2],cap[:2]):
        A=A.astype(np.int64)
        observed=contrast(A,Xh,Xt,Yh,Yt,lut0,lut1,W,True)
        np.testing.assert_allclose((Hq@observed[0]).mean(0),gold[name],atol=1e-10,rtol=0)
        for mode,Nperm in [("family_prevalence",999),("family_only",499),("family_prevalence_geo",499)]:
            G=strata(F,pre,geo,A.sum(0)>0,mode)
            cov=coverage(A,G,ly)
            au=dict(catalogue=name,mode=mode,permutations=Nperm,strata=len(G),singleton_strata=int(sum(len(j)==1 for j in G)),edge_exchangeable=cov[0],ly_edge_exchangeable=cov[1],other_edge_exchangeable=cov[2])
            if min(cov)<.4:
                au.update(status="STOP_EDGE_SUPPORT",gate=False);audits.append(au);continue
            rng=np.random.default_rng(SEED)
            sums=np.zeros_like(observed);stats=[];seen=set()
            # fixed groups preserve butterfly degree in each stratum exactly
            for i in range(Nperm):
                perm=np.arange(A.shape[1])
                for j in G:perm[j]=rng.permutation(j)
                Q=A[:,perm]
                assert np.array_equal(Q.sum(1),A.sum(1))
                if i in [0,1,Nperm-1]:
                    for j in G:
                        np.testing.assert_array_equal(Q[:,j].sum(1),A[:,j].sum(1))
                seen.add(hashlib.sha256(Q.tobytes()).digest())
                z=contrast(Q,Xh,Xt,Yh,Yt,lut0,lut1,W,check=i in [0,Nperm-1])
                sums+=z
                ss=np.stack([(Hq@z[0]).mean(0),(Ha@z[0]).mean(0),(Hq@z[1]).mean(0)])
                stats.append(ss)
            stats=np.array(stats);ref=sums/Nperm
            gate=len(seen)>=100
            au.update(status="FIT" if gate else "STOP_DISTINCT_GRAPHS",gate=gate,distinct_graphs=len(seen),max_probability_error=max(lut0.error,lut1.error))
            audits.append(au)
            for k,(cohort,weight,HH,nn,ix) in enumerate([("quality","record",Hq,nq,0),("all","record",Ha,na,0),("quality","uniform",Hq,nq,1)]):
                for j,end in enumerate(END):
                    z=stat(observed[ix,:,j],ref[ix,:,j],HH,nn,stats[:,k,j])
                    z.update(catalogue=name,mode=mode,cohort=cohort,weight=weight,endpoint=end,gate=gate)
                    if mode=="family_prevalence" and k==0 and end in ["tail","tail_minus_head"]:z["supported"]=bool(gate and z["observed_minus_null"]<0 and z["p_lower"]<=.0125 and z["ci98_75"][1]<0)
                    rows.append(z)
            nulls.extend(dict(catalogue=name,mode=mode,iteration=i,quality_tail=float(v[0,1]),quality_tail_minus_head=float(v[0,2]),quality_full=float(v[0,0])) for i,v in enumerate(stats))
            print("NULL_AUDIT",json.dumps(au,allow_nan=False),flush=True)
    primary=[z for z in rows if "supported" in z]
    status="COMPLETE" if len(primary)==4 and all(z["gate"] for z in primary) else "STOP_NULL_SUPPORT"
    rec=dict(status=status,joint=len(primary)==4 and all(z["supported"] for z in primary),prior223_replay=True,source=src,metadata_source=source_receipt,audits=audits,results=rows,limits="Conditional graph-label permutation; not actual feeding, abundance, causal sewage, or independent field replication.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(rows).to_csv(out/"results.csv",index=False);pd.DataFrame(audits).to_csv(out/"support.csv",index=False);pd.DataFrame(nulls).to_csv(out/"null_draws.csv",index=False)
    print("RESULTS",json.dumps(rows,allow_nan=False),flush=True)
    print("FINAL_STATUS",rec["status"],rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);x=ap.parse_args();main(x.work,x.out)
