#!/usr/bin/env python3
"""Exact bounds on an arithmetic partition at structural zero, same basin source."""
import argparse,importlib.util,json,pathlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261204_basin_multiple_host_access/fit.py"
sp=importlib.util.spec_from_file_location("prior225",P);s=importlib.util.module_from_spec(sp);sp.loader.exec_module(s)
v=s.v;a=s.a;p=s.p;q=s.q;l=s.l;h=s.h
assert v.blob(P.read_bytes())=="38303491207cf71bafad82d95a39abf6fb87b929"

def group(z,w):
    g=s.group(z,w)
    structural=~np.any((w>0)&(z["compatible_records"]>=2),axis=1)
    active=w.sum(1)>0
    assert np.array_equal(structural,g.zero_Q.to_numpy(dtype=bool))
    np.testing.assert_allclose(g.loc[structural,["Q","M"]],0,atol=1e-14,rtol=0)
    g.loc[structural,["Q","M","J","R"]]=0.
    g.loc[structural,"P1"]=g.loc[structural,"F"]
    g["M_minus_F"]=g.M-g.F
    s.identity(g)
    return g

def bounds(x,y):
    D=s.change(x,y)
    q0=x.Q.to_numpy();q1=y.Q.to_numpy();m0=x.M.to_numpy();m1=y.M.to_numpy()
    r0=x.R.to_numpy();r1=y.R.to_numpy()
    u0=np.where(q0==0,1.,r0);u1=np.where(q1==0,1.,r1)
    assert np.all((r0>=-1e-12)&(r0<=1+1e-12)&(r1>=-1e-12)&(r1<=1+1e-12))
    corner=np.stack([.5*(z0+z1)*(q1-q0) for z0 in [r0,u0] for z1 in [r1,u1]])
    # Check each extension gives the identical observed change in M.
    for z0 in [r0,u0]:
        for z1 in [r1,u1]:
            np.testing.assert_allclose(.5*(z0+z1)*(q1-q0)+.5*(q0+q1)*(z1-z0),m1-m0,atol=1e-11,rtol=0)
    D["A_lo"]=corner.min(0);D["A_hi"]=corner.max(0)
    D["C_lo"]=D.M-D.A_hi;D["C_hi"]=D.M-D.A_lo
    assert (D.A_lo<=D.mass_component+1e-12).all() and (D.mass_component<=D.A_hi+1e-12).all()
    return D

def diff(L,R):
    D=L-R
    for k in ["A","C"]:
        D[k+"_lo"]=L[k+"_lo"]-R[k+"_hi"]
        D[k+"_hi"]=L[k+"_hi"]-R[k+"_lo"]
    D["D_lo"]=2*D.A_lo-D.M;D["D_hi"]=2*D.A_hi-D.M
    np.testing.assert_allclose(D.C_lo,D.M-D.A_hi,atol=1e-11,rtol=0)
    np.testing.assert_allclose(D.C_hi,D.M-D.A_lo,atol=1e-11,rtol=0)
    assert (D.D_lo<=D.D_hi+1e-12).all()
    s.identity(D)
    return D

def test():
    s.test()
    z=pd.DataFrame(dict(F=[0.,.7,.8],Q=[0.,.5,.6],M=[0.,.2,.3],J=[0.,.3,.3],P1=[0.,.2,.2],R=[0.,.4,.5]))
    w=pd.DataFrame(dict(F=[.7,0.,.7],Q=[.5,0.,.5],M=[.2,0.,.3],J=[.3,0.,.2],P1=[.2,0.,.2],R=[.4,0.,.6]))
    B=bounds(z,w);np.testing.assert_allclose(B.A_lo,[.1,-.35,-.055],atol=1e-12)
    np.testing.assert_allclose(B.A_hi,[.35,-.1,-.055],atol=1e-12)
    D=diff(B,B);assert np.allclose(D.M,0) and D.D_lo.iloc[0]<0<D.D_hi.iloc[0]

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
    fam=np.array([e["bmeta"][k]["family"] for k in keys]);assert (fam=="Lycaenidae").sum()==24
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
    Hq,nq=v.h6matrix(nodes,qual);K=e["K"];E=h.E
    W0=q0.W.to_numpy(float);W1=q1.W.to_numpy(float);E0=q0[E].to_numpy(float);E1=q1[E].to_numpy(float)
    Z0=q0[[k for k in K if k!="W"]].to_numpy(float);Z1=q1[[k for k in K if k!="W"]].to_numpy(float)
    C0=(q0.country_holdout+"::"+q0.method.replace("","__UNKNOWN__")).to_numpy();C1=(q1.country_holdout+"::"+q1.method.replace("","__UNKNOWN__")).to_numpy()
    gold={"old":[-.03260340717268353,-.015500733198191428,-.011819347486233426,-.012037166537156257,.00021781905092282773],"clarke":[-.03535427864760933,-.027767348361511828,-.02411172768468925,-.025763238853671048,.0016515111689817843]}
    results=[];audits=[];models=[];losses=[];tables=[]
    for cat,(_,_,A) in zip(list(M)[:2],cap[:2]):
        A=A.astype(np.int64);states={}
        for mode,mb,mp,wt in [("primary",20,50,"record"),("uniform",20,50,"uniform"),("degree",20,50,"degree"),("family_equal",20,50,"family_equal"),("rare10_25",10,25,"record")]:
            if mp not in states:states[mp]=(s.probs(A,X,NP[early],mp),s.probs(A,Y,NP[late],mp))
            z0,z1=states[mp];B=a.inc(BR[early],NB[early,None],mb)
            wl,wr,keep,cov=l.weights(B,fam,A,wt)
            l0,l1=group(z0,wl),group(z1,wl);r0,r1=group(z0,wr),group(z1,wr)
            dl,dr=bounds(l0,l1),bounds(r0,r1);D=diff(dl,dr)
            if mode=="primary":
                cols=["F","Q","M","mass_component","conditional_component"]
                np.testing.assert_allclose((Hq@D[cols].to_numpy()).mean(0),gold[cat],atol=1e-10,rtol=0)
                assert [int(z.zero_Q.loc[qual].sum()) for z in [l0,l1,r0,r1]]==([2,0,0,0] if cat=="old" else [1,0,0,0])
            for cohort,mask in [("quality",qual),("all",np.ones(len(qual),bool))]:
                ii=np.flatnonzero(mask&keep)
                if not len(ii):continue
                hs=len(set(nodes[ii]));country=len(set(q0.country.to_numpy()[ii]))
                gate=len(ii)>=100 and hs>=50 and country>=8
                if mode=="primary" and cohort=="quality":gate=gate and len(ii)==173
                audits.append(dict(catalogue=cat,mode=mode,cohort=cohort,n=len(ii),h6=hs,countries=country,zero_Q=[int(z.zero_Q.iloc[ii].sum()) for z in [l0,l1,r0,r1]],excluded=int(mask.sum()-len(ii)),mean_weight_coverage=float(cov[ii].mean()),gate=bool(gate)))
                for tag,z in [("lycaenidae",dl),("other",dr),("difference",D)]:
                    for rec in l.describe(z.iloc[ii].reset_index(drop=True),nodes[ii]):
                        rec.update(catalogue=cat,mode=mode,cohort=cohort,group=tag,gate=bool(gate))
                        if mode=="primary" and cohort=="quality" and tag=="difference" and rec["endpoint"] in ["M","D_hi"]:
                            rec["supported"]=bool(gate and rec["ci98_75"][1]<0)
                        results.append(rec)
                if mode!="primary":continue
                tables.append(pd.concat([q0.iloc[ii][["h","h6"]].reset_index(drop=True),D.iloc[ii].reset_index(drop=True)],axis=1).assign(catalogue=cat,cohort=cohort))
                if not gate:continue
                base=np.column_stack([Z0,l0[["F","Q","M"]],r0[["F","Q","M"]]])
                back=np.column_stack([Z1,l1[["F","Q","M"]],r1[["F","Q","M"]],W1])
                for tag,x,ex,y,cats in [("W_after_EQR",np.column_stack([base,E0]),W0,(l1.M-r1.M).to_numpy(),C0),("EQR_after_W",np.column_stack([base,W0]),E0,(l1.M-r1.M).to_numpy(),C0),("reverse_EQR",back,E1,(l0.M-r0.M).to_numpy(),C1)]:
                    r,T=l.forecast(y,x,ex,ii,nodes,fold,cats);r.update(catalogue=cat,cohort=cohort,contrast=tag)
                    models.append(r);losses.append(T.assign(catalogue=cat,cohort=cohort,contrast=tag))
    primary=[r for r in results if "supported" in r];assert len(primary)==4
    rec=dict(status="COMPLETE" if all(r["gate"] for r in primary) else "STOP_SUPPORT",joint=all(r["supported"] for r in primary),prior225_replay=True,prior225_STOP_retained=True,source=src,metadata_source=source_receipt,audits=audits,results=results,models=models,limits="Arithmetic partial identification under arbitrary extensions at structural zero. No biological mechanism, causal sewage, abundance, actual feeding or host switching; same observed data.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    for name,z in [("results",results),("support",audits),("forecast",models)]:pd.DataFrame(z).to_csv(out/(name+".csv"),index=False)
    if tables:pd.concat(tables,ignore_index=True).to_csv(out/"basin_contrasts.csv",index=False)
    if losses:pd.concat(losses,ignore_index=True).to_csv(out/"h6_losses.csv",index=False)
    print("AUDIT",json.dumps(audits,allow_nan=False),flush=True)
    print("RESULTS",json.dumps([r for r in results if r["cohort"]=="quality" and r["group"]=="difference" and r["endpoint"] in ["F","Q","M","A_lo","A_hi","C_lo","C_hi","D_lo","D_hi"]],allow_nan=False),flush=True)
    print("FORECAST",json.dumps(models,allow_nan=False),flush=True)
    print("FINAL_STATUS",rec["status"],rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);x=ap.parse_args();main(x.work,x.out)
