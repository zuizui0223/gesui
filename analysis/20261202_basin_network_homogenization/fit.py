#!/usr/bin/env python3
"""Paired-basin changes in potential host opportunity beta diversity."""
import argparse,importlib.util,json,pathlib,collections
import numpy as np,pandas as pd
from sklearn.linear_model import Ridge
ROOT=pathlib.Path(__file__).resolve().parents[2]
def module(name,path):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
prev=module("degree",ROOT/"analysis/20261202_basin_degree_compatibility/fit.py")
p=prev.p
assert p.blob((ROOT/"analysis/20261202_basin_degree_compatibility/fit.py").read_bytes())=="f8cb277e08181ced8e6d6fabf4b0aebe33437cf8"
E=prev.E
NAMES=["edge","plant","butterfly","degree","node_product","beyond_degree","beyond_node_product"]
SEED=20261202

def norm(X):
    z=X.sum(1);assert (z>0).all()
    return X/z[:,None]
def dist(X,i,j):
    Z=norm(X)
    return 1-np.sqrt(Z[i]*Z[j]).sum(1)
def network(B,P,A,i,j):
    H=(B@A)*P;V=(P@A.T)*B;L=H.sum(1)
    assert (L>0).all()
    np.testing.assert_allclose(L,V.sum(1),atol=1e-10,rtol=0)
    affinity=((np.sqrt(B[i]*B[j])@A)*np.sqrt(P[i]*P[j])).sum(1)/np.sqrt(L[i]*L[j])
    edge=1-affinity
    d=A.sum(1);k=A.sum(0)
    degree=1-(1-dist(B*d,i,j))*(1-dist(P*k,i,j))
    node=1-(1-dist(H,i,j))*(1-dist(V,i,j))
    plant=dist(P,i,j);butterfly=dist(B,i,j)
    for x in [edge,degree,node,plant,butterfly]:assert (x>=-1e-10).all() and (x<=1+1e-10).all()
    ii,jj=np.nonzero(A)
    for a,b in list(zip(i,j))[:min(25,len(i))]:
        v=B[a,ii]*P[a,jj];u=B[b,ii]*P[b,jj]
        actual=1-np.sqrt(v*u).sum()/np.sqrt(v.sum()*u.sum())
        expect=1-((np.sqrt(B[a]*B[b])@A)*np.sqrt(P[a]*P[b])).sum()/np.sqrt(L[a]*L[b])
        np.testing.assert_allclose(actual,expect,atol=1e-12,rtol=0)
    return np.column_stack([edge,plant,butterfly,degree,node,edge-degree,edge-node])
def selftest():
    B=np.array([[.8,.2],[.2,.8],[.8,.2]])
    P=np.array([[.8,.2],[.2,.8],[.8,.2]])
    i=np.array([0,0]);j=np.array([1,2])
    x=network(B,P,np.ones((2,2)),i,j)
    np.testing.assert_allclose(x[:,0],x[:,3],atol=1e-12)
    np.testing.assert_allclose(x[:,0],x[:,4],atol=1e-12)
    np.testing.assert_allclose(x[1],0.,atol=1e-12)
    prev.test()

def bootweights(a,b,n=10000):
    nodes=sorted(set(a)|set(b));idx={k:i for i,k in enumerate(nodes)}
    x=np.array([idx[k] for k in a]);y=np.array([idx[k] for k in b]);assert (x!=y).all()
    m=np.random.default_rng(SEED).multinomial(len(nodes),np.ones(len(nodes))/len(nodes),size=n)
    w=m[:,x]*m[:,y];keep=w.sum(1)>0
    assert keep.mean()>.99
    return w[keep].astype(float)
def bootmean(X,w):
    return w@X/w.sum(1)[:,None]
def predict(tr,te,y,x,c):
    mu=x[tr].mean(0);sd=x[tr].std(0);sd[sd<1e-12]=1.
    C=np.column_stack([c==k for k in sorted(set(c[tr]))]).astype(float)
    X=np.column_stack([np.ones(len(x)),(x-mu)/sd,C])
    pen=np.eye(X.shape[1])*10;pen[0,0]=0
    b=np.linalg.solve(X[tr].T@X[tr]+pen,X[tr].T@y[tr])
    pred=X[te]@b
    alt=Ridge(alpha=10,fit_intercept=True).fit(X[tr,1:],y[tr]).predict(X[te,1:])
    np.testing.assert_allclose(pred,alt,atol=1e-9,rtol=0)
    return pred,float(b[x.shape[1]]/sd[-1]),float(np.max(np.abs(pred-alt)))
def paired(q0,q1,ids,fold,K):
    keep=ids[(q0.country.to_numpy()[ids]==q1.country.to_numpy()[ids])]
    h=q0.h6.to_numpy();c=q0.country.to_numpy()
    ii,jj=np.triu_indices(len(keep),1);i=keep[ii];j=keep[jj]
    ok=(h[i]!=h[j])&(c[i]==c[j]);i=i[ok];j=j[ok]
    assert len(i)>0
    a=np.minimum(h[i],h[j]);b=np.maximum(h[i],h[j])
    keys=pd.DataFrame(dict(country=c[i],a=a,b=b))
    z0=q0[K].to_numpy(float);z1=q1[K].to_numpy(float)
    e0=q0[E].to_numpy(float);e1=q1[E].to_numpy(float)
    x={}
    for lab,Z,eq in [("early",z0,e0),("late",z1,e1)]:
        X=np.column_stack([(Z[i]+Z[j])/2,np.abs(Z[i]-Z[j]),np.abs(eq[i]-eq[j]),(eq[i]+eq[j])/2])
        for k in range(X.shape[1]):x[lab+"_"+str(k)]=X[:,k]
    x=pd.concat([keys,pd.DataFrame(x)],axis=1)
    base=x.groupby(["country","a","b"],sort=True).mean().reset_index()
    base["n_pairs"]=x.groupby(["country","a","b"],sort=True).size().to_numpy()
    fmap={k:int(v) for k,v in zip(h,fold)}
    base["fa"]=base.a.map(fmap);base["fb"]=base.b.map(fmap)
    assert base[["fa","fb"]].notna().all().all()
    return i,j,keys,base,len(keep)
def model(q,y,x,v):
    losses=[];cs=[];errors=[];held=[]
    c=q.country.to_numpy();fa=q.fa.to_numpy();fb=q.fb.to_numpy()
    a=q.a.to_numpy();b=q.b.to_numpy()
    for f in range(5):
        tr=np.flatnonzero((fa!=f)&(fb!=f));te=np.flatnonzero((fa==f)&(fb==f))
        train=set(a[tr])|set(b[tr]);test=set(a[te])|set(b[te])
        assert not train&test
        base,_,e0=predict(tr,te,y,x,c);pred,beta,e1=predict(tr,te,y,np.column_stack([x,v]),c)
        cs.append(beta);errors.extend([e0,e1]);held.extend(te.tolist())
        for n,k in enumerate(te):losses.append(dict(country=c[k],a=a[k],b=b[k],fold=f,mse0=float((y[k]-base[n])**2),mse1=float((y[k]-pred[n])**2)))
    L=pd.DataFrame(losses).sort_values(["country","a","b"]).reset_index(drop=True)
    assert len(held)==len(set(held))==len(L)
    M=L[["mse0","mse1"]].to_numpy();point=M.mean(0)
    if point[0]<1e-20:return dict(status="STOP_CONSTANT"),L
    w=bootweights(L.a,L.b);bs=bootmean(M,w);valid=bs[:,0]>1e-20
    g=100*(1-bs[valid,1]/bs[valid,0]);assert len(g)>9900
    return dict(status="FIT",gain=float(100*(1-point[1]/point[0])),ci95=np.quantile(g,[.025,.975]).tolist(),
      ci97_5=np.quantile(g,[.0125,.9875]).tolist(),coefs=cs,positive_folds=int(sum(k>0 for k in cs)),
      solver_error=max(errors),test_dyads=len(L),test_nodes=len(set(L.a)|set(L.b))),L

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);selftest();e=p.replay(work);cap=[];old=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return old(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=old
    assert list(M)==["old","clarke","original1565"] and src["host_union"]==824 and src["common_consumers"]==94
    d=e["d"];K=e["K"];a=d.index[d.period=="2017-2019"];b=d.index[d.period=="2020-2022"]
    ab=d.loc[a,["h"]].assign(a=a).merge(d.loc[b,["h"]].assign(b=b),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    h=q0.h6.to_numpy();assert q0.h.equals(q1.h) and q0.h6.equals(q1.h6)
    quality=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert (int(quality.sum()),len(set(h[quality])),len(set(h)))==(173,77,89)
    hg=sorted(set(h[quality]),key=lambda s:(p.hsh(s),s));gall=hg+sorted(set(h)-set(hg),key=lambda s:(p.hsh(s),s))
    fold=q0.h6.map({g:i%5 for i,g in enumerate(gall)}).to_numpy()
    # Prior primary log-alignment forecast replay.
    for cat,(B,P,A) in zip(M,cap):
        z,_=prev.decompose(B,P,A);np.testing.assert_allclose(z.links,M[cat].links,atol=1e-10,rtol=0)
        if cat in ["old","clarke"]:
            X=np.column_stack([q0[K].to_numpy(float),z.iloc[early][prev.COMP].to_numpy()])
            y=z.iloc[late].alignment.to_numpy();C=(q0.country_holdout+"::"+q0.method.replace("","__UNKNOWN__")).to_numpy()
            r,_=prev.model(y,X,q0[E].to_numpy(float),np.flatnonzero(quality),h,fold,C)
            np.testing.assert_allclose(r["gain"],{"old":-.1985223419563198,"clarke":2.9130551031681162}[cat],atol=1e-8,rtol=0)
    audits=[];results=[];desc=[];losses=[];tables=[]
    for cohort,mask in [("quality",quality),("all",np.ones(len(h),bool))]:
        ids=np.flatnonzero(mask);i,j,keys,q,retained=paired(q0,q1,ids,fold,K)
        fa=q.fa.to_numpy();fb=q.fb.to_numpy();aa=q.a.to_numpy();bb=q.b.to_numpy()
        folds=[]
        for f in range(5):
            tr=(fa!=f)&(fb!=f);te=(fa==f)&(fb==f)
            folds.append(dict(fold=f,train_dyads=int(tr.sum()),test_dyads=int(te.sum()),
                train_nodes=len(set(aa[tr])|set(bb[tr])),test_nodes=len(set(aa[te])|set(bb[te]))))
        te=fa==fb
        gate=all(x["train_dyads"]>=30 and x["train_nodes"]>=20 and x["test_dyads"]>=10 and x["test_nodes"]>=6 for x in folds) and te.sum()>=50 and len(set(aa[te])|set(bb[te]))>=30
        audit=dict(cohort=cohort,input_H7=len(ids),same_country_H7=retained,H7_pairs=len(i),dyads=len(q),nodes=len(set(aa)|set(bb)),
            countries=int(q.country.nunique()),test_dyads=int(te.sum()),test_nodes=len(set(aa[te])|set(bb[te])),gate=bool(gate),folds=folds)
        audits.append(audit);print("AUDIT",json.dumps(audit),flush=True)
        w=bootweights(aa,bb)
        for cat,(B,P,A) in zip(M,cap):
            D0=network(B,P,A,early[i],early[j]);D1=network(B,P,A,late[i],late[j])
            v=pd.concat([keys,pd.DataFrame(np.column_stack([D0,D1]),columns=[t+"_"+n for t in ["early","late"] for n in NAMES])],axis=1)
            g=v.groupby(["country","a","b"],sort=True).mean().reset_index()
            assert g[["country","a","b"]].equals(q[["country","a","b"]])
            tab=pd.concat([q,g.drop(columns=["country","a","b"])],axis=1)
            tables.append(tab.assign(cohort=cohort,catalogue=cat))
            ncol=2*len(K)+2;X0=q[[f"early_{k}" for k in range(ncol-1)]].to_numpy();X1=q[[f"late_{k}" for k in range(ncol-1)]].to_numpy()
            e0=q[f"early_{ncol-1}"].to_numpy();e1=q[f"late_{ncol-1}"].to_numpy()
            for name in NAMES:
                y0=tab["early_"+name].to_numpy();y1=tab["late_"+name].to_numpy()
                delta=y1-y0;ci=np.quantile(bootmean(delta[:,None],w).ravel(),[.025,.975]).tolist()
                desc.append(dict(cohort=cohort,catalogue=cat,endpoint=name,early=float(y0.mean()),late=float(y1.mean()),delta=float(delta.mean()),ci95=ci))
                if not gate:continue
                for mode in ["forward","reverse","delta","W"]:
                    if mode=="forward":y=y1;x=np.column_stack([X0,y0]);v=e0
                    elif mode=="reverse":y=y0;x=np.column_stack([X1,y1]);v=e1
                    elif mode=="delta":y=delta;x=np.column_stack([X0,y0,X1[:,:-1]-X0[:,:-1],X1[:,-1]-X0[:,-1]]);v=e1-e0
                    else:
                        wi=K.index("W");x=np.column_stack([np.delete(X0,wi,axis=1),y0,e0]);v=X0[:,wi]
                    r,L=model(q,y,x,v);r.update(cohort=cohort,catalogue=cat,endpoint=name,mode=mode)
                    results.append(r);losses.append(L.assign(cohort=cohort,catalogue=cat,endpoint=name,mode=mode))
    primary=[r for r in results if r["cohort"]=="quality" and r["catalogue"] in ["old","clarke"] and r["endpoint"]=="edge" and r["mode"]=="forward"]
    for r in primary:r["supported"]=bool(r["status"]=="FIT" and r["ci97_5"][0]>0 and r["positive_folds"]==5)
    joint=len(primary)==2 and all(r["supported"] for r in primary)
    rec=dict(status="COMPLETE" if audits[0]["gate"] else "STOP_PAIR_SUPPORT",joint=joint,source=src,audits=audits,descriptive=desc,results=results,
      limitations="Potential recorded host opportunities, no actual interactions; no distance matrix, no causal sewage; dyadic node bootstrap conditional on fixed losses.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(desc).to_csv(out/"descriptive.csv",index=False)
    pd.DataFrame(results).to_csv(out/"results.csv",index=False)
    if losses:pd.concat(losses,ignore_index=True).to_csv(out/"losses.csv",index=False)
    pd.concat(tables,ignore_index=True).to_csv(out/"dyads.csv",index=False)
    print("DESCRIPTIVE",json.dumps(desc,allow_nan=False),flush=True)
    print("RESULTS",json.dumps(results,allow_nan=False),flush=True)
    print("FINAL_STATUS",rec["status"],joint,flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
