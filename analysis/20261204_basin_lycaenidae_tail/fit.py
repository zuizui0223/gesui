#!/usr/bin/env python3
"""Source-locked family contrasts in fixed-effort any-host opportunity."""
import argparse,importlib.util,json,pathlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261204_basin_host_tail_access/fit.py"
sp=importlib.util.spec_from_file_location("prior220",P);a=importlib.util.module_from_spec(sp);sp.loader.exec_module(a)
p=a.p;h=a.h;q=a.q
assert p.blob(P.read_bytes())=="3f5a359f503e7713a1e3b2d657ad7c4c9bb3da2a"
SEED=20261204
ENDS=["full","head","tail","tail_minus_head","tail_exclusive","head_exclusive","head_only","tail_only"]
def norm(B):
    s=B.sum(1)
    return np.divide(B,s[:,None],out=np.zeros_like(B,dtype=float),where=s[:,None]>0)
def weights(B,fam,A,mode):
    ly=fam=="Lycaenidae";other=~ly
    if mode=="uniform":B=(B>0).astype(float)
    L=norm(B*ly);R=norm(B*other)
    if mode=="family_equal":
        O=[norm(B*(fam==k)) for k in sorted(set(fam[other]))]
        valid=np.logical_and.reduce([x.sum(1)>0 for x in O])
        R=np.mean(O,axis=0);R[~valid]=0
    if mode=="degree":
        n=A.sum(1);bins=np.digitize(n,[3,11])
        L=np.zeros_like(B);R=np.zeros_like(B);pooled=np.zeros(len(B));both=B.sum(1)
        for b in range(3):
            x=B*(ly&(bins==b));y=B*(other&(bins==b))
            keep=(x.sum(1)>0)&(y.sum(1)>0)
            z=(x+y).sum(1)*keep
            L+=norm(x)*z[:,None];R+=norm(y)*z[:,None];pooled+=z
        L=norm(L);R=norm(R)
        coverage=np.divide(pooled,both,out=np.zeros_like(pooled),where=both>0)
    else:coverage=np.ones(len(B))
    keep=(L.sum(1)>0)&(R.sum(1)>0)
    np.testing.assert_allclose(L[keep].sum(1),1,atol=1e-12)
    np.testing.assert_allclose(R[keep].sum(1),1,atol=1e-12)
    return L,R,keep,coverage
def describe(D,nodes):
    z=D.assign(h6=nodes).groupby("h6").mean();X=z.to_numpy(float);m=X.mean(0)
    I=np.random.default_rng(SEED).integers(0,len(X),(10000,len(X)));bs=X[I].mean(1)
    return [dict(endpoint=k,estimate=float(m[j]),ci95=np.quantile(bs[:,j],[.025,.975]).tolist(),ci98_75=np.quantile(bs[:,j],[.00625,.99375]).tolist(),h6=len(z)) for j,k in enumerate(z.columns)]
def forecast(y,x,ex,ii,nodes,fold,cats):
    r,L=h.prev.model(y,x,ex,ii,nodes,fold,cats)
    if r["status"]=="FIT":
        V=L[["mse0","mse1"]].to_numpy(float)
        I=np.random.default_rng(20261202).integers(0,len(V),(10000,len(V)));v=V[I].mean(1)
        g=100*(1-v[:,1]/v[:,0])
        np.testing.assert_allclose(np.quantile(g,[.0125,.9875]),r["ci97_5"],atol=1e-9,rtol=0)
        r["ci98_75"]=np.quantile(g,[.00625,.99375]).tolist()
        r["same_sign"]=bool(all(t>0 for t in r["coefs"]) or all(t<0 for t in r["coefs"]))
    return r,L
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);a.test();e=p.replay(work);cap=[];orig=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return orig(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=orig
    assert list(M)==["old","clarke","original1565"] and src["host_union"]==824 and src["common_consumers"]==94
    BR,PR=q.raw_arrays(work,e,cap)
    roster=pd.read_csv(work/"roster.csv",dtype={"butterflyKey":str})
    keys=sorted(set(roster.loc[(roster.cutoff==3)&roster.common_eligible.astype(str).str.lower().isin(["true","1"]),"butterflyKey"]))
    assert len(keys)==94
    np.testing.assert_array_equal(BR,e["B"][:,[e["bidx"][k] for k in keys]])
    fam=np.array([e["bmeta"][k]["family"] for k in keys]);assert len(set(fam))==5 and "Lycaenidae" in fam
    print("FAMILIES",json.dumps(pd.Series(fam).value_counts().to_dict()),flush=True)
    d=e["d"];x=d.index[d.period=="2017-2019"];y=d.index[d.period=="2020-2022"]
    ab=d.loc[x,["h"]].assign(a=x).merge(d.loc[y,["h"]].assign(b=y),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();qual=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert q0.h.equals(q1.h) and q0.h6.equals(q1.h6)
    assert (int(qual.sum()),len(set(nodes[qual])),len(set(nodes)))==(173,77,89)
    hg=sorted(set(nodes[qual]),key=lambda x:(p.hsh(x),x));gall=hg+sorted(set(nodes)-set(hg),key=lambda x:(p.hsh(x),x))
    fold=q0.h6.map({g:i%5 for i,g in enumerate(gall)}).to_numpy()
    NB=np.asarray(e["NB"]);NP=np.asarray(e["NP"]);X0=PR[early];X1=PR[late]
    B0=a.inc(BR[early],NB[early,None],20);H=a.head(X0,5)
    K=e["K"];E=h.E;W0=q0.W.to_numpy(float);W1=q1.W.to_numpy(float);E0=q0[E].to_numpy(float);E1=q1[E].to_numpy(float)
    Z0=q0[[k for k in K if k!="W"]].to_numpy(float);Z1=q1[[k for k in K if k!="W"]].to_numpy(float)
    C0=(q0.country_holdout+"::"+q0.method.replace("","__UNKNOWN__")).to_numpy()
    C1=(q1.country_holdout+"::"+q1.method.replace("","__UNKNOWN__")).to_numpy()
    # Reproduce both parent primary estimands and W gains before new family tests.
    gold={"old":[-.008430048380132827,-.020138166789910365,.011708118409777538,.0318462851996879,5.571525600540895],
          "clarke":[-.015120876914778168,-.02500323344426526,.009882356529487098,.03488558997375236,9.537942450853276]}
    for cat,(_,_,A) in zip(list(M)[:2],cap[:2]):
        A=A.astype(np.int64);z0=a.measure(B0,X0,NP[early],A,H,50);z1=a.measure(B0,X1,NP[late],A,H,50)
        s=(z1-z0).loc[qual,["full","head","tail","tail_minus_head"]].assign(h6=nodes[qual]).groupby("h6").mean().mean().to_numpy()
        r,_=h.prev.model(z1["tail"].to_numpy(),np.column_stack([Z0,z0[["head","tail"]].to_numpy(),E0]),W0,np.flatnonzero(qual),nodes,fold,C0)
        np.testing.assert_allclose(np.r_[s,r["gain"]],gold[cat],atol=1e-9,rtol=0)
    results=[];models=[];audits=[];losses=[];tables=[]
    modes=[("primary",20,50,5,"record"),("uniform",20,50,5,"uniform"),("family_equal",20,50,5,"family_equal"),("degree",20,50,5,"degree"),("rare10_25",10,25,5,"record"),("rank3",20,50,3,"record"),("rank10",20,50,10,"record")]
    for mode,mb,mp,k,weight in modes:
        B=a.inc(BR[early],NB[early,None],mb);H=a.head(X0,k)
        for cat,(_,_,A) in zip(list(M)[:2],cap[:2]):
            A=A.astype(np.int64)
            L,R,keep,coverage=weights(B,fam,A,weight)
            # Use both families' common source support only. No zero-host inference from unrecorded butterflies.
            J=np.flatnonzero(keep)
            def group(w):
                z0=a.measure(w[J],X0[J],NP[early[J]],A,H[J],mp)[ENDS];z1=a.measure(w[J],X1[J],NP[late[J]],A,H[J],mp)[ENDS]
                z0.index=J;z1.index=J
                return z0,z1
            l0,l1=group(L);r0,r1=group(R);d0=l0-r0;d1=l1-r1
            for z in [l0,l1,r0,r1,d0,d1,d1-d0]:a.ident(z)
            for cohort,mask in [("quality",qual),("all",np.ones(len(qual),bool))]:
                ii=np.flatnonzero(mask&keep)
                if len(ii)==0:
                    audits.append(dict(mode=mode,catalogue=cat,cohort=cohort,status="STOP_EMPTY"));continue
                hs=len(set(nodes[ii]));countries=len(set(q0.country.to_numpy()[ii]));fcounts=[len(set(nodes[ii][fold[ii]==f])) for f in range(5)]
                gate=len(ii)>=100 and hs>=50 and countries>=8 and min(fcounts)>=8
                audits.append(dict(mode=mode,catalogue=cat,cohort=cohort,n=len(ii),excluded=int(mask.sum()-len(ii)),h6=hs,countries=countries,fold_h6=fcounts,mean_weight_coverage=float(coverage[ii].mean()),gate=bool(gate)))
                for tag,z in [("lycaenidae",l1-l0),("other",r1-r0),("difference",d1-d0)]:
                    for s in describe(z.loc[ii].reset_index(drop=True),nodes[ii]):
                        s.update(mode=mode,catalogue=cat,cohort=cohort,group=tag,gate=bool(gate))
                        if mode=="primary" and cohort=="quality" and tag=="difference" and s["endpoint"]=="tail_minus_head":
                            s["supported"]=bool(gate and (s["ci98_75"][0]>0 or s["ci98_75"][1]<0))
                        results.append(s)
                if mode=="primary":
                    tables.append(pd.concat([q0.loc[ii,["h","h6"]],l0.loc[ii].add_prefix("ly_early_"),l1.loc[ii].add_prefix("ly_late_"),r0.loc[ii].add_prefix("other_early_"),r1.loc[ii].add_prefix("other_late_")],axis=1).assign(catalogue=cat,cohort=cohort))
                if not gate or mode not in ["primary","degree","uniform","family_equal"]:continue
                def padded(z):
                    arr=np.zeros((222,z.shape[1]));arr[J]=z.to_numpy();return arr
                base=np.column_stack([Z0,padded(l0[["head","tail"]]),padded(r0[["head","tail"]]),padded(d0[["tail"]])])
                back=np.column_stack([Z1,padded(l1[["head","tail"]]),padded(r1[["head","tail"]]),padded(d1[["tail"]]),W1])
                yy=padded(d1[["tail"]]).ravel();yb=padded(d0[["tail"]]).ravel()
                for tag,x,ex,y,cats in [("W_after_EQR",np.column_stack([base,E0]),W0,yy,C0),("EQR_after_W",np.column_stack([base,W0]),E0,yy,C0),("reverse_EQR",back,E1,yb,C1)]:
                    s,T=forecast(y,x,ex,ii,nodes,fold,cats);s.update(mode=mode,catalogue=cat,cohort=cohort,contrast=tag)
                    if mode=="primary" and cohort=="quality" and tag=="W_after_EQR":
                        s["supported"]=bool(s["status"]=="FIT" and s["same_sign"] and s["ci98_75"][0]>0)
                    models.append(s);losses.append(T.assign(mode=mode,catalogue=cat,cohort=cohort,contrast=tag))
            # Separate other-family comparisons, diagnostic only on each paired support.
            if mode=="primary":
                for f in sorted(set(fam)-{"Lycaenidae"}):
                    L=norm(B*(fam=="Lycaenidae"));R=norm(B*(fam==f));J=np.flatnonzero((L.sum(1)>0)&(R.sum(1)>0)&qual)
                    if len(J)==0:continue
                    l0,l1=group(L);r0,r1=group(R)
                    for s in describe(((l1-l0)-(r1-r0)).reset_index(drop=True),nodes[J]):
                        s.update(mode="single_family",catalogue=cat,cohort="quality",group="Lycaenidae_minus_"+f,n=len(J));results.append(s)
    primary=[x for x in results+models if "supported" in x]
    rec=dict(status="COMPLETE" if len(primary)==4 else "STOP_SUPPORT",joint=len(primary)==4 and all(x["supported"] for x in primary),source=src,prior220_replay=True,families=pd.Series(fam).value_counts().to_dict(),audits=audits,results=results,models=models,limits="Record-weighted documented host opportunities, family comparisons on common support, no actual feeding, causal sewage, population abundance or realized trophic change.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    for name,z in [("results",results),("forecasts",models),("support",audits)]:pd.DataFrame(z).to_csv(out/(name+".csv"),index=False)
    if tables:pd.concat(tables,ignore_index=True).to_csv(out/"basin_opportunities.csv",index=False)
    if losses:pd.concat(losses,ignore_index=True).to_csv(out/"h6_losses.csv",index=False)
    print("AUDIT",json.dumps(audits,allow_nan=False),flush=True)
    print("RESULTS",json.dumps([z for z in results if z["endpoint"] in ["full","tail","tail_minus_head"]],allow_nan=False),flush=True)
    print("FORECAST",json.dumps(models,allow_nan=False),flush=True)
    print("FINAL_STATUS",rec["status"],rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);x=ap.parse_args();main(x.work,x.out)
