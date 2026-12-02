#!/usr/bin/env python3
"""Between-site composition vs measured nutrient pressure; spatial, not temporal."""
import argparse,hashlib,json,pathlib,sys
import numpy as np,pandas as pd
from sklearn.linear_model import Ridge
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261130_chempop_family_identity/audit_identity.py"
b=P.read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="724d456c912a4a6291c44e5df0d681017f4d3c3c"
sys.path.insert(0,str(P.parent));import audit_identity as p
KEY=["site_region_id","site","region","year"]
SEED=20261202
Y=["hellinger","rare_dissim","shared50","union50","raw_BC","log_count_mean","simpson_mean","rich50_mean"]
def distances(P,Q,X,i,j):
    D=.5*((np.sqrt(P[i])-np.sqrt(P[j]))**2).sum(1)
    np.testing.assert_allclose(D,1-(np.sqrt(P[i]*P[j])).sum(1),atol=1e-12,rtol=0)
    S=(Q[i]*Q[j]).sum(1);U=Q[i].sum(1)+Q[j].sum(1)-S;assert (U>0).all()
    R=1-S/U
    BC=np.abs(X[i]-X[j]).sum(1)/(X[i]+X[j]).sum(1)
    for z in [D,R,BC]:assert (z>=-1e-10).all() and (z<=1+1e-10).all()
    return np.column_stack([D,R,S,U,BC,.5*(np.log1p(X[i].sum(1))+np.log1p(X[j].sum(1))),.5*((P[i]**2).sum(1)+(P[j]**2).sum(1)),.5*(Q[i].sum(1)+Q[j].sum(1))])
def test():
    P=np.array([[.5,.5],[.5,.5],[1.,0.]]);Q=np.array([[1.,1.],[1.,1.],[1.,0.]])
    z=distances(P,Q,P*100,np.array([0,0]),np.array([1,2]))
    assert z[0,0]==0 and z[0,1]==0 and z[1,1]==.5
def make(work):
    d,ag,M,raw,log,scores,orders,wrapper,hashes=p.load(work)
    assert (len(d),len(ag),ag.site_region_id.nunique())==(1152,700,279)
    mask=M.columns.to_numpy(str)!="__UNKNOWN_FAMILY_COUNT__";A=M.to_numpy(float)[:,mask];N=M.sum(1).to_numpy(float);P=A/A.sum(1)[:,None]
    miss=np.ones_like(A)
    for k in range(50):miss*=np.maximum(0,1-A/(N[:,None]-k))
    Q=1-miss;np.testing.assert_allclose(Q.sum(1),d.rare50,atol=1e-10,rtol=0)
    def agg(Z):
        a=pd.concat([d[KEY].reset_index(drop=True),pd.DataFrame(Z,columns=["z_"+str(i) for i in range(Z.shape[1])])],axis=1).groupby(KEY,sort=True).mean().reset_index()
        assert a[KEY].equals(ag[KEY].reset_index(drop=True));return a.drop(columns=KEY).to_numpy()
    P,Q,A=map(agg,[P,Q,A]);np.testing.assert_allclose(P.sum(1),1,atol=1e-12)
    samples=d.groupby(KEY,sort=True).size().to_numpy()
    regs=sorted(k for k,v in d.groupby("region").site_region_id.nunique().items() if v>=10);good=ag.region.isin(regs)
    assert len(regs)==6 and (int(good.sum()),ag.loc[good,"site_region_id"].nunique())==(695,274)
    i=[];j=[]
    for _,g in ag[good].groupby(["region","year"],sort=True):
        ix=g.index.to_numpy();a,b=np.triu_indices(len(ix),1);a,b=ix[a],ix[b]
        ok=ag.site.iloc[a].to_numpy()!=ag.site.iloc[b].to_numpy();i.extend(a[ok]);j.extend(b[ok])
    i=np.array(i);j=np.array(j);a=ag.site.iloc[i].astype(str).to_numpy();b=ag.site.iloc[j].astype(str).to_numpy()
    keys=pd.DataFrame(dict(region=ag.region.iloc[i].to_numpy(),a=np.minimum(a,b),b=np.maximum(a,b)))
    Z=np.column_stack([ag[p.BASE].to_numpy(float),np.log1p(samples)])
    names=p.BASE+["log_samples"];X=np.column_stack([.5*(Z[i]+Z[j]),np.abs(Z[i]-Z[j])])
    cols=["mean_"+k for k in names]+["diff_"+k for k in names]
    T=pd.concat([keys,pd.DataFrame(X,columns=cols),pd.DataFrame(distances(P,Q,A,i,j),columns=Y)],axis=1)
    D=T.groupby(["region","a","b"],sort=True).mean().reset_index();D["matched_years"]=T.groupby(["region","a","b"],sort=True).size().to_numpy()
    return d,ag,regs,i,j,keys,D,cols,wrapper,hashes
def exposure(ag,idx,i,j,keys,D):
    X=ag[p.CHEM].to_numpy(float);mu=X[idx].mean(0);sd=X[idx].std(0);assert (sd>0).all()
    v=((X-mu)/sd).mean(1);v=v/v[idx].std()
    E=pd.concat([keys,pd.DataFrame(dict(nutrient_mean=.5*(v[i]+v[j]),nutrient_diff=np.abs(v[i]-v[j])))],axis=1).groupby(["region","a","b"],sort=True).mean().reset_index()
    assert E[["region","a","b"]].equals(D[["region","a","b"]]);return E[["nutrient_mean","nutrient_diff"]].to_numpy()
def fit(X,Y,tr,te,reg):
    mu=X[tr].mean(0);sd=X[tr].std(0);sd[sd<1e-12]=1;Z=(X-mu)/sd
    w=1/pd.Series(reg[tr]).map(pd.Series(reg[tr]).value_counts()).to_numpy(float);w/=w.mean()
    model=Ridge(alpha=10,fit_intercept=True).fit(Z[tr],Y[tr],sample_weight=w);pred=model.predict(Z[te])
    A=np.column_stack([np.ones(len(Z)),Z]);pen=np.eye(A.shape[1])*10;pen[0,0]=0
    co=np.linalg.solve(A[tr].T@(w[:,None]*A[tr])+pen,A[tr].T@(w*Y[tr]))
    np.testing.assert_allclose(pred,A[te]@co,atol=1e-8,rtol=0)
    return pred,float(co[-1]/sd[-1])
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test();d,ag,regs,i,j,keys,D,cols,wrapper,hashes=make(work)
    reg=D.region.to_numpy();a=D.a.to_numpy();b=D.b.to_numpy();Z=D[cols+["matched_years"]].to_numpy(float)
    details=[];loss=[];support=[]
    for r in regs:
        te=np.flatnonzero(reg==r);nodes=set(a[te])|set(b[te])
        tr=np.flatnonzero((reg!=r)&~np.isin(a,list(nodes))&~np.isin(b,list(nodes)))
        trainnodes=set(a[tr])|set(b[tr]);assert not trainnodes&nodes
        rec=dict(region=r,test_dyads=len(te),test_nodes=len(nodes),train_nodes=len(trainnodes),train_regions=len(set(reg[tr])))
        gate=len(te)>=30 and len(nodes)>=10 and len(trainnodes)>=70 and len(set(reg[tr]))>=3;rec["gate"]=bool(gate);support.append(rec)
        if not gate:continue
        idx=np.flatnonzero(ag.region.isin(set(reg[tr])).to_numpy()&ag.site.astype(str).isin(trainnodes).to_numpy())
        E=exposure(ag,idx,i,j,keys,D)
        X=np.column_stack([Z,E[:,1]])
        Widx=cols.index("mean_edf_log1p");Xw=np.column_stack([np.delete(Z,Widx,axis=1),E])
        for name in Y[:5]:
            y=D[name].to_numpy(float)
            for mode,B,v in [("nutrient",X,E[:,0]),("EDF",Xw,Z[:,Widx])]:
                u,_=fit(B,y,tr,te,reg);vhat,c=fit(np.column_stack([B,v]),y,tr,te,reg)
                loss.append(dict(region=r,endpoint=name,mode=mode,base=float(np.mean((y[te]-u)**2)),full=float(np.mean((y[te]-vhat)**2)),coefficient=c))
    L=pd.DataFrame(loss);results=[]
    for (mode,ep),g in L.groupby(["mode","endpoint"],sort=True):
        g=g.sort_values("region");X=g[["base","full"]].to_numpy();m=X.mean(0)
        bs=X[np.random.default_rng(SEED).integers(0,len(X),(10000,len(X)))].mean(1)
        B=100*(1-bs[:,1]/bs[:,0]);r=dict(mode=mode,endpoint=ep,regions=len(g),gain=float(100*(1-m[1]/m[0])),ci95=np.quantile(B,[.025,.975]).tolist(),ci97_5=np.quantile(B,[.0125,.9875]).tolist(),negative_regions=int((g.coefficient<0).sum()),improved_regions=int((g.full<g.base).sum()))
        if mode=="nutrient" and ep in Y[:2]:r["supported"]=bool(len(g)>=4 and r["ci97_5"][0]>0 and r["negative_regions"]==len(g) and r["improved_regions"]>=len(g)-1)
        results.append(r)
    # Descriptive within-region conditional ridge with physical-node bootstrap.
    # Refit weighted ridge on each node-bootstrap draw with fixed region scaling.
    for r in regs:
        ix=np.flatnonzero(reg==r);N=sorted(set(a[ix])|set(b[ix]));n=len(N)
        if n<10 or len(ix)<30:continue
        idx=np.flatnonzero(ag.region.eq(r).to_numpy());E=exposure(ag,idx,i,j,keys,D)
        X=np.column_stack([Z[ix],E[ix,1],E[ix,0]]);mu=X.mean(0);sd=X.std(0);sd[sd<1e-12]=1;X=np.column_stack([np.ones(len(X)),(X-mu)/sd])
        T=D.iloc[ix][Y[:2]].to_numpy();pen=np.eye(X.shape[1])*10;pen[0,0]=0
        # Scale penalty and sample weights to preserve total dyad weight.
        c=np.linalg.solve(X.T@X+pen,X.T@T)[-1]/sd[-1]
        mp={x:j for j,x in enumerate(N)};aa=np.array([mp[x] for x in a[ix]]);bb=np.array([mp[x] for x in b[ix]])
        counts=np.random.default_rng(SEED).multinomial(n,np.ones(n)/n,size=2000);C=[]
        for m in counts:
            w=m[aa]*m[bb]
            if w.sum()==0:continue
            w=w*len(ix)/w.sum()
            C.append(np.linalg.solve(X.T@(w[:,None]*X)+pen,X.T@(w[:,None]*T))[-1]/sd[-1])
        C=np.asarray(C);assert len(C)>1900
        for k,ep in enumerate(Y[:2]):details.append(dict(region=r,endpoint=ep,nodes=n,dyads=len(ix),coefficient=float(c[k]),node95=np.quantile(C[:,k],[.025,.975]).tolist()))
    prim=[x for x in results if "supported" in x]
    rec=dict(status="COMPLETE" if len(prim)==2 else "STOP_REGION_SUPPORT",joint=len(prim)==2 and all(x["supported"] for x in prim),samples=len(d),siteyears=695,sites=274,matched_siteyear_pairs=len(i),dyads=len(D),support=support,results=results,within_region=details,source_wrapper=wrapper,source_35_members=hashes,limits="Contemporaneous spatial dissimilarity, no geographic distance, no temporal homogenization or causal source attribution.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    for name,x in [("region_losses",L),("results",pd.DataFrame(results)),("within_region",pd.DataFrame(details)),("dyads",D)]:x.to_csv(out/(name+".csv"),index=False)
    print("SUPPORT",json.dumps(support),flush=True);print("RESULTS",json.dumps(results),flush=True);print("WITHIN_REGION",json.dumps(details),flush=True);print("FINAL_STATUS",rec["status"],rec["joint"],flush=True)
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--work",type=pathlib.Path,required=True);a.add_argument("--out",type=pathlib.Path,required=True);v=a.parse_args();main(v.work,v.out)
