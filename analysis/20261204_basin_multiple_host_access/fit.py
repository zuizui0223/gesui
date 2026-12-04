#!/usr/bin/env python3
"""Rank-independent multiple-host record opportunity and conditional accounting."""
import argparse,importlib.util,itertools,json,pathlib
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261204_basin_host_identity_null/fit.py"
sp=importlib.util.spec_from_file_location("prior224",P);v=importlib.util.module_from_spec(sp);sp.loader.exec_module(v)
assert v.blob(P.read_bytes())=="72c1ac1044f0dc2cc656972452658289e28c7278"
a=v.a;p=v.p;q=v.q;l=v.l;h=l.h
SEED=20261204
def probs(A,X,N,m):
    A=A.astype(np.int64);X=X.astype(np.int64);N=np.asarray(N,np.int64)
    T=(csr_matrix(A)@X.T).T
    lut=v.LUT(N,X,m)
    F=lut.get(T,True)
    bi,pi=np.nonzero(A);count=X[:,pi]
    # Exactly one distinct host label: sum of disjoint events where that label
    # is observed and all other compatible labels are absent.
    one=F[:,bi]-lut.get(T[:,bi]-count,True)
    assert one.min()>=-1e-12
    S=np.zeros_like(F);np.add.at(S.T,bi,one.T)
    P1=m*T/N[:,None]*(1-a.inc(np.maximum(T-1,0),(N-1)[:,None],m-1))
    Q=F-P1;M=F-S;J=Q-M
    for z in [P1,Q,M,J,S]:assert z.min()>=-2e-12 and z.max()<=1+2e-12
    np.testing.assert_allclose(F,P1+J+M,atol=1e-12,rtol=0)
    Q=np.maximum(0,Q);M=np.clip(M,0,Q);P1=F-Q;J=Q-M
    assert np.all(M<=Q+1e-12) and np.all(Q<=F+1e-12)
    return dict(F=F,Q=Q,M=M,J=J,P1=P1,observed_host_labels=(csr_matrix(A)@(X>0).astype(np.int64).T).T,compatible_records=T)
def identity(z):
    np.testing.assert_allclose(z["F"],z["P1"]+z["J"]+z["M"],atol=1e-11,rtol=0)
    np.testing.assert_allclose(z["Q"],z["J"]+z["M"],atol=1e-11,rtol=0)
def test():
    X=np.array([[3,2,1,3],[6,0,0,3],[0,0,0,9]],np.int64);A=np.array([[1,1,1,0],[0,1,0,0]],np.int64)
    m=4;N=X.sum(1);z=probs(A,X,N,m)
    for i in range(len(X)):
        lab=np.repeat(np.arange(X.shape[1]),X[i])
        for j in range(len(A)):
            rows=[]
            for ix in itertools.combinations(range(N[i]),m):
                hits=[k for k in lab[list(ix)] if A[j,k]]
                rows.append([len(hits)>0,len(hits)>=2,len(set(hits))>=2,len(hits)>=2 and len(set(hits))==1,len(hits)==1])
            np.testing.assert_allclose([z[k][i,j] for k in ["F","Q","M","J","P1"]],np.mean(rows,axis=0),atol=1e-12,rtol=0)
def group(z,w):
    y=pd.DataFrame({k:np.einsum("ij,ij->i",w,x) for k,x in z.items()})
    identity(y)
    y["zero_Q"]=(y.Q<=1e-14).astype(float)
    y["R"]=np.divide(y.M,y.Q,out=np.zeros(len(y)),where=y.Q>1e-14)
    y["M_minus_F"]=y.M-y.F
    np.testing.assert_allclose(y.M,y.Q*y.R,atol=1e-12,rtol=0)
    return y
def change(x,y):
    z=y-x
    z["mass_component"]=.5*(x.R+y.R)*(y.Q-x.Q)
    z["conditional_component"]=.5*(x.Q+y.Q)*(y.R-x.R)
    identity(z)
    np.testing.assert_allclose(z.M,z.mass_component+z.conditional_component,atol=1e-11,rtol=0)
    return z
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test();fammap,source_receipt=v.source(work);a.test()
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
    fam=np.array([e["bmeta"][k]["family"] for k in keys]);ly=fam=="Lycaenidae";assert ly.sum()==24
    d=e["d"];x=d.index[d.period=="2017-2019"];y=d.index[d.period=="2020-2022"]
    ab=d.loc[x,["h"]].assign(a=x).merge(d.loc[y,["h"]].assign(b=y),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();qual=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert q0.h.equals(q1.h) and q0.h6.equals(q1.h6)
    assert (int(qual.sum()),len(set(nodes[qual])),len(set(nodes)))==(173,77,89)
    hg=sorted(set(nodes[qual]),key=lambda x:(p.hsh(x),x));gall=hg+sorted(set(nodes)-set(hg),key=lambda x:(p.hsh(x),x))
    fold=q0.h6.map({g:i%5 for i,g in enumerate(gall)}).to_numpy()
    NB=np.asarray(e["NB"]);NP=np.asarray(e["NP"]);X=PR[early];Y=PR[late]
    B=a.inc(BR[early],NB[early,None],20);H=a.head(X,5);Hq,nq=v.h6matrix(nodes,qual)
    L=l.norm(B*ly);R=l.norm(B*~ly)
    assert np.all(L.sum(1)>0) and np.all(R.sum(1)>0)
    K=e["K"];E=h.E
    W0=q0.W.to_numpy(float);W1=q1.W.to_numpy(float);E0=q0[E].to_numpy(float);E1=q1[E].to_numpy(float)
    Z0=q0[[k for k in K if k!="W"]].to_numpy(float);Z1=q1[[k for k in K if k!="W"]].to_numpy(float)
    C0=(q0.country_holdout+"::"+q0.method.replace("","__UNKNOWN__")).to_numpy();C1=(q1.country_holdout+"::"+q1.method.replace("","__UNKNOWN__")).to_numpy()
    gold={"old":[-.03260340717268354,-.04193046597692019,-.05125752478115678],"clarke":[-.03535427864760937,-.03341344543230503,-.03147261221700067]}
    lut0=v.LUT(NP[early],X,50);lut1=v.LUT(NP[late],Y,50)
    results=[];audits=[];models=[];losses=[];tables=[]
    for cat,(_,_,A) in zip(list(M)[:2],cap[:2]):
        A=A.astype(np.int64)
        obs=v.contrast(A,X*H,X*~H,Y*H,Y*~H,lut0,lut1,[L-R],True)[0]
        np.testing.assert_allclose((Hq@obs).mean(0),gold[cat],atol=1e-10,rtol=0)
        states={}
        for mode,mb,mp,wt in [("primary",20,50,"record"),("uniform",20,50,"uniform"),("degree",20,50,"degree"),("family_equal",20,50,"family_equal"),("rare10_25",10,25,"record")]:
            if mp not in states:states[mp]=(probs(A,X,NP[early],mp),probs(A,Y,NP[late],mp))
            z0,z1=states[mp];Bb=a.inc(BR[early],NB[early,None],mb)
            wl,wr,keep,cov=l.weights(Bb,fam,A,wt)
            l0,l1=group(z0,wl),group(z1,wl);r0,r1=group(z0,wr),group(z1,wr)
            dl,dr=change(l0,l1),change(r0,r1);D=dl-dr
            identity(D);np.testing.assert_allclose(D.M,D.mass_component+D.conditional_component,atol=1e-11,rtol=0)
            if mode=="primary":np.testing.assert_allclose((Hq@D.F.to_numpy()).mean(),gold[cat][0],atol=1e-10,rtol=0)
            for cohort,mask in [("quality",qual),("all",np.ones(len(qual),bool))]:
                ii=np.flatnonzero(mask&keep)
                if len(ii)==0:continue
                zero=[int(z.zero_Q.iloc[ii].sum()) for z in [l0,l1,r0,r1]]
                hs=len(set(nodes[ii]));country=len(set(q0.country.to_numpy()[ii]))
                gate=len(ii)>=100 and hs>=50 and country>=8 and sum(zero)==0
                if mode=="primary" and cohort=="quality":gate=gate and len(ii)==173
                audits.append(dict(catalogue=cat,mode=mode,cohort=cohort,n=len(ii),h6=hs,countries=country,zero_Q=zero,excluded=int(mask.sum()-len(ii)),mean_weight_coverage=float(cov[ii].mean()),gate=bool(gate)))
                for tag,z in [("lycaenidae",dl),("other",dr),("difference",D),("ly_early",l0),("ly_late",l1),("other_early",r0),("other_late",r1)]:
                    for s in l.describe(z.iloc[ii].reset_index(drop=True),nodes[ii]):
                        s.update(catalogue=cat,mode=mode,cohort=cohort,group=tag,gate=bool(gate))
                        if mode=="primary" and cohort=="quality" and tag=="difference" and s["endpoint"] in ["M","conditional_component"]:
                            s["supported"]=bool(gate and s["ci98_75"][1]<0)
                        results.append(s)
                if mode!="primary":continue
                tables.append(pd.concat([q0.iloc[ii][["h","h6"]].reset_index(drop=True),D.iloc[ii].reset_index(drop=True)],axis=1).assign(catalogue=cat,cohort=cohort))
                if not gate:continue
                base=np.column_stack([Z0,l0[["F","Q","M"]],r0[["F","Q","M"]]])
                back=np.column_stack([Z1,l1[["F","Q","M"]],r1[["F","Q","M"]],W1])
                for tag,x,ex,y,cats in [("W_after_EQR",np.column_stack([base,E0]),W0,(l1.M-r1.M).to_numpy(),C0),("EQR_after_W",np.column_stack([base,W0]),E0,(l1.M-r1.M).to_numpy(),C0),("reverse_EQR",back,E1,(l0.M-r0.M).to_numpy(),C1)]:
                    s,T=l.forecast(y,x,ex,ii,nodes,fold,cats);s.update(catalogue=cat,cohort=cohort,contrast=tag)
                    models.append(s);losses.append(T.assign(catalogue=cat,cohort=cohort,contrast=tag))
    primary=[s for s in results if "supported" in s];assert len(primary)==4
    rec=dict(status="COMPLETE" if all(s["gate"] for s in primary) else "STOP_CONDITIONAL_SUPPORT",joint=all(s["supported"] for s in primary),prior224_replay=True,source=src,metadata_source=source_receipt,audits=audits,results=results,models=models,limits="Hypothetical record draw, conditional multiplicity includes hit distribution and consumer mixture; not pure evenness, actual feeding, ecological substitution or causal sewage.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    for name,z in [("results",results),("support",audits),("forecast",models)]:pd.DataFrame(z).to_csv(out/(name+".csv"),index=False)
    if tables:pd.concat(tables,ignore_index=True).to_csv(out/"basin_contrasts.csv",index=False)
    if losses:pd.concat(losses,ignore_index=True).to_csv(out/"h6_losses.csv",index=False)
    print("AUDIT",json.dumps(audits,allow_nan=False),flush=True)
    print("RESULTS",json.dumps([s for s in results if s["cohort"]=="quality" and s["group"] in ["difference","lycaenidae","other"] and s["endpoint"] in ["F","Q","M","R","M_minus_F","mass_component","conditional_component"]],allow_nan=False),flush=True)
    print("FORECAST",json.dumps(models,allow_nan=False),flush=True)
    print("FINAL_STATUS",rec["status"],rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);x=ap.parse_args();main(x.work,x.out)
