#!/usr/bin/env python3
"""Same-panel spatial versus temporal trait associations, cluster refits."""
import argparse,importlib.util,io,json,pathlib,zipfile
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261207_four_period_nonhost_nutri/fit.py"
sp=importlib.util.spec_from_file_location("prior230",P);s=importlib.util.module_from_spec(sp);sp.loader.exec_module(s)
f=s.f;t=s.t;v=s.v;p=s.p
assert v.blob(P.read_bytes())=="5c7f090ea69ea1299c20322048b421b411dfa27f"
SEED=20261207
TIMES=s.TIMES

def dummy(z):
    z=np.asarray(z);return np.column_stack([(z==g).astype(float) for g in sorted(set(z))[1:]]) if len(set(z))>1 else np.empty((len(z),0))

def scale(z):
    z=np.asarray(z,float)
    if z.shape[1]==0:return z
    mu=z.mean(0);sd=z.std(0);keep=sd>1e-12
    return (z[:,keep]-mu[keep])/sd[keep]

def weight(h,c,country_equal=False):
    if country_equal:
        k=list(zip(c,h));pairs=set(k)
        n={g:sum(x==g for x in k) for g in pairs}
        m={g:len({x[1] for x in pairs if x[0]==g}) for g in set(c)}
        return np.array([1/(m[g]*n[(g,j)]) for g,j in k],float)
    return np.array([1/np.sum(h==j) for j in h],float)

def cross(X,x,y,w,h,groups):
    # Column order: nuisance, predictor, response. Use fixed scale for nuisance only.
    Z=np.column_stack([X,x,y])
    assert np.isfinite(Z).all() and np.isfinite(w).all()
    return np.stack([Z[h==g].T@(w[h==g,None]*Z[h==g]) for g in groups])

def stats(G):
    G=np.asarray(G,float)
    nuisance=G[...,:-2,:-2]
    inv=np.linalg.pinv(nuisance,rcond=1e-11,hermitian=True)
    V=G[...,:-2,-2:]
    cov=G[...,-2:,-2:]-np.swapaxes(V,-1,-2)@inv@V
    xx=cov[...,0,0];yy=cov[...,1,1];xy=cov[...,0,1]
    valid=(xx>1e-10)&(yy>1e-10)&np.isfinite(xx)&np.isfinite(yy)&np.isfinite(xy)
    beta=np.divide(xy,xx,out=np.full_like(xy,np.nan),where=valid)
    rho=np.divide(xy,np.sqrt(np.maximum(0,xx*yy)),out=np.full_like(xy,np.nan),where=valid)
    return beta,rho,xx,yy,valid

def fit(x,y,Z,eff,pc,h,c,country_equal=False,country_period=False,omit_w=False):
    # x,y: four periods x basin. Time-varying controls: four x basin x covariate.
    n=len(h);m=4;assert x.shape==y.shape==(m,n) and eff.shape==(m,n,2) and pc.shape==(m,n)
    w=weight(h,c,country_equal);groups=sorted(set(h))
    C=np.column_stack([Z[:,1:] if omit_w else Z,eff.mean(0),pc.mean(0),dummy(c)])
    Xb=np.column_stack([np.ones(n),scale(C)])
    xb=x.mean(0);yb=y.mean(0)
    def demean(z):return z-z.mean(0,keepdims=True)
    per=np.broadcast_to(np.eye(m)[:,None,:-1],(m,n,m-1)).copy()
    if country_period:
        per=np.concatenate([per*(c==g)[None,:,None] for g in sorted(set(c))],axis=2)
    tw=np.concatenate([demean(eff),demean(pc[:,:,None]),demean(per)],axis=2).reshape(m*n,-1)
    # Columns already within-basin centered; scale without reintroducing intercept.
    Xt=scale(tw);xt=demean(x).ravel();yt=demean(y).ravel()
    ht=np.tile(h,m);wt=np.tile(w/m,m)
    # No intercept for within regression because all variables were demeaned.
    G0=cross(Xb,xb,yb,w,h,groups);G1=cross(Xt,xt,yt,wt,ht,groups)
    for U,z,r,ww in [(Xb,xb,yb,w),(Xt,xt,yt,wt)]:
        D=np.column_stack([U,z]);rank=np.linalg.matrix_rank(D*np.sqrt(ww)[:,None])
        if rank!=D.shape[1]:
            return dict(status="STOP_RANK",rank=int(rank),columns=int(D.shape[1]))
    obs0=stats(G0.sum(0));obs1=stats(G1.sum(0))
    if not (obs0[-1] and obs1[-1]):return dict(status="STOP_RESIDUAL_VARIATION")
    for result,U,z,r,ww in [(obs0,Xb,xb,yb,w),(obs1,Xt,xt,yt,wt)]:
        ref=np.linalg.lstsq(np.column_stack([U,z])*np.sqrt(ww)[:,None],r*np.sqrt(ww),rcond=None)[0][-1]
        np.testing.assert_allclose(result[0],ref,atol=1e-8,rtol=0)
    counts=np.random.default_rng(SEED).multinomial(len(groups),np.ones(len(groups))/len(groups),size=10000)
    def boot(G):
        A=(counts@G.reshape(len(G),-1)).reshape(-1,*G.shape[1:])
        res=stats(A)
        ev=np.linalg.eigvalsh(A[:,:-2,:-2])
        rank=(ev>np.maximum(ev[:,-1:],1e-20)*1e-11).sum(1)
        return res,int(np.sum(rank<A.shape[1]-2))
    o,rd0=boot(G0);u,rd1=boot(G1)
    ok=o[-1]&u[-1];valid=int(ok.sum())
    if valid<9900:return dict(status="STOP_BOOTSTRAP",valid=valid,nuisance_rank_deficient=[rd0,rd1])
    B=float(obs0[0]);T=float(obs1[0]);D=B-T
    vals=[o[0][ok],u[0][ok],(o[0]-u[0])[ok]]
    result=dict(status="FIT",n=len(h),h6=len(groups),countries=len(set(c)),B=B,T=T,D=D,
        residual_corr_B=float(obs0[1]),residual_corr_T=float(obs1[1]),
        residual_sd_x_B=float(np.sqrt(obs0[2]/w.sum())),residual_sd_x_T=float(np.sqrt(obs1[2]/w.sum())),
        valid_bootstrap=valid,nuisance_rank_deficient=[rd0,rd1],design_columns=[Xb.shape[1]+1,Xt.shape[1]+1])
    for k,z in zip(["B","T","D"],vals):
        result[k+"_ci95"]=np.quantile(z,[.025,.975]).tolist();result[k+"_ci98_75"]=np.quantile(z,[.00625,.99375]).tolist()
    return result

def static_w(x,Z,eff,pc,h,c):
    # W coefficient on four-period mean trait, other geography and effort fixed.
    w=weight(h,c);groups=sorted(set(h))
    X=np.column_stack([np.ones(len(h)),scale(np.column_stack([Z[:,1:],eff.mean(0),pc.mean(0),dummy(c)]))])
    G=cross(X,Z[:,0],x.mean(0),w,h,groups)
    obs=stats(G.sum(0))
    if not obs[-1]:return dict(status="STOP_RESIDUAL_VARIATION")
    count=np.random.default_rng(SEED).multinomial(len(groups),np.ones(len(groups))/len(groups),size=10000)
    zz=stats((count@G.reshape(len(G),-1)).reshape(-1,*G.shape[1:]))
    ok=zz[-1]
    if ok.sum()<9900:return dict(status="STOP_BOOTSTRAP",valid=int(ok.sum()))
    return dict(status="FIT",beta=float(obs[0]),ci95=np.quantile(zz[0][ok],[.025,.975]).tolist(),ci98_75=np.quantile(zz[0][ok],[.00625,.99375]).tolist())

def selftest():
    rng=np.random.default_rng(4);n=80
    h=np.array([str(i//2) for i in range(n)]);c=np.array(["A"]*40+["B"]*40)
    Z=rng.normal(size=(n,5));eff=rng.normal(size=(4,n,2));pc=rng.uniform(.5,1,size=(4,n))
    B=rng.normal(size=n);T=rng.normal(size=(4,n));T-=T.mean(0)
    x=B+T;y=2*B+.5*T+Z[:,1]+(np.arange(4)[:,None]*.1)
    r=fit(x,y,Z,eff,pc,h,c);assert r["status"]=="FIT"
    np.testing.assert_allclose([r["B"],r["T"],r["D"]],[2,.5,1.5],atol=1e-9)

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);selftest();fammap,meta=v.source(work);e=p.replay(work)
    file=work/"prior230.zip";assert v.sha(file.read_bytes())=="f43504284b35a2f76a45224d809701c6854e5e24c724dfb58833f4f9e12f64ad"
    with zipfile.ZipFile(file) as z:
        rec=json.loads(v.member(z,"receipt.json"));tab=pd.read_csv(io.BytesIO(v.member(z,"basin_period_traits.csv")),dtype={"h":str,"h6":str})
    assert rec["status"]=="COMPLETE" and not rec["joint"] and rec["prior228_replay"]
    assert len(tab)==202*4*2*4 and not tab.duplicated(["h","period","catalogue","mode"]).any()
    d=e["d"];i0=d.index[d.period=="2017-2019"];i1=d.index[d.period=="2020-2022"]
    ab=d.loc[i0,["h"]].assign(a=i0).merge(d.loc[i1,["h"]].assign(b=i1),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();qual=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert q0.h.equals(q1.h) and q0.h6.equals(q1.h6) and (int(qual.sum()),len(set(nodes[qual])),len(set(nodes)))==(173,77,89)
    roster=pd.read_csv(work/"roster.csv",dtype={"butterflyKey":str})
    keys=sorted(set(roster.loc[(roster.cutoff==3)&roster.common_eligible.astype(str).str.lower().isin(["true","1"]),"butterflyKey"]))
    plants=sorted(fammap);assert len(keys)==94 and len(plants)==824
    I,Q,B2,P2,NB2,NP2,_=t.third(work,q0,qual,keys,plants,e["bmeta"])
    J,Qm,Bm,Pm,NBm,NPm,_,gate=f.earlier(work,q0,qual,keys,plants,e["bmeta"])
    common=np.intersect1d(I,J);i=np.searchsorted(I,common);j=np.searchsorted(J,common)
    quality=Q[i]&Qm[j];H=nodes[common];c=q0.country_holdout.to_numpy()[common];hs=q0.h.to_numpy()[common]
    assert gate["source_only"] and set(gate["eligible_ids"])==set(hs) and set(gate["quality_ids"])==set(hs[quality])
    assert (len(common),len(set(H)),int(quality.sum()),len(set(H[quality])))==(202,79,116,57)
    NB=np.asarray(e["NB"]);NP=np.asarray(e["NP"])
    eff=np.stack([np.column_stack([np.log1p(n),np.log1p(m)]) for n,m in zip([NBm[j],NB[early[common]],NB[late[common]],NB2[i]],[NPm[j],NP[early[common]],NP[late[common]],NP2[i]])])
    static=q0.iloc[common][["W","area","naturalout","crop","urban"]].to_numpy(float)
    results=[];audit=[];sec=[]
    for mode in ["primary","uniform","include_union","rare10_25"]:
        g=tab[tab["mode"]==mode]
        A={}
        for cat in ["old","clarke"]:
            r=g[g.catalogue==cat].set_index(["period","h"]).loc[pd.MultiIndex.from_product([TIMES,hs])].reset_index()
            assert np.array_equal(r.h6.to_numpy(),np.tile(H,4))
            assert np.array_equal(r.quality.to_numpy(dtype=bool),np.tile(quality,4))
            A[cat]={k:r[k].to_numpy().reshape(4,202) for k in ["plant_nutri","plant_coverage","butterfly_HNS","eligible"]}
        np.testing.assert_allclose(A["old"]["plant_nutri"],A["clarke"]["plant_nutri"],equal_nan=True)
        np.testing.assert_allclose(A["old"]["plant_coverage"],A["clarke"]["plant_coverage"],equal_nan=True)
        assert np.array_equal(A["old"]["eligible"],A["clarke"]["eligible"])
        keep=A["old"]["eligible"][0].astype(bool);assert np.all(A["old"]["eligible"]==keep)
        x=A["old"]["plant_nutri"];pc=A["old"]["plant_coverage"]
        for cohort,mask in [("quality",quality),("all",np.ones(202,bool))]:
            ii=np.flatnonzero(mask&keep);ok=len(ii)>=80 and len(set(H[ii]))>=40 and len(set(c[ii]))>=8
            prior=next(z for z in rec["audits"] if z["mode"]==mode and z["cohort"]==cohort)
            assert (len(ii),len(set(H[ii])),len(set(c[ii])),bool(ok))==(prior["n"],prior["h6"],prior["countries"],prior["gate"])
            audit.append(dict(mode=mode,cohort=cohort,n=len(ii),h6=len(set(H[ii])),countries=len(set(c[ii])),gate=bool(ok)))
            for cat in A:
                y=A[cat]["butterfly_HNS"]
                if mode=="primary" and cohort=="quality":
                    for name,k,jj in [("early_disjoint",0,1),("late_disjoint",2,3),("middle_adjacent",1,2)]:
                        xp=x[jj,ii]-x[k,ii];yp=y[jj,ii]-y[k,ii]
                        for end,val in [("plant_change",xp),("butterfly_change",yp)]:
                            z=pd.DataFrame({"val":val,"h6":H[ii]}).groupby("h6").val.mean().mean()
                            old=next(z for z in rec["descriptive"] if z["mode"]==mode and z["cohort"]==cohort and z["catalogue"]==cat and z["window"]==name and z["endpoint"]==end)
                            np.testing.assert_allclose(z,old["estimate"],atol=1e-11,rtol=0)
                        rho=f.corr(xp,yp,H[ii])
                        old=next(z for z in rec["descriptive"] if z["mode"]==mode and z["cohort"]==cohort and z["catalogue"]==cat and z["window"]==name and z["endpoint"]=="change_correlation")
                        np.testing.assert_allclose(rho["estimate"],old["estimate"],atol=1e-11,rtol=0)
                if not ok:continue
                for variant,kw in [("base",{}),("country_equal",dict(country_equal=True)),("country_period",dict(country_period=True)),("omit_W",dict(omit_w=True))] if mode=="primary" else [("base",{})]:
                    res=fit(x[:,ii],y[:,ii],static[ii],eff[:,ii],pc[:,ii],H[ii],c[ii],**kw)
                    res.update(mode=mode,cohort=cohort,catalogue=cat,variant=variant)
                    if mode=="primary" and cohort=="quality" and variant=="base":
                        res["B_supported"]=bool(res["status"]=="FIT" and res["B_ci98_75"][0]>0)
                        res["D_supported"]=bool(res["status"]=="FIT" and res["D_ci98_75"][0]>0)
                    results.append(res)
                if mode=="primary":
                    for end,val in [("mean_plant",x),("mean_butterfly",y)]:
                        if end=="mean_plant" and cat=="clarke":continue
                        z=static_w(val[:,ii],static[ii],eff[:,ii],pc[:,ii],H[ii],c[ii])
                        z.update(mode=mode,cohort=cohort,catalogue=cat,endpoint=end);sec.append(z)
    primary=[r for r in results if "B_supported" in r];assert len(primary)==2
    joint=all(r["B_supported"] and r["D_supported"] for r in primary)
    result=dict(status="COMPLETE" if all(r["status"]=="FIT" for r in primary) else "STOP_MODEL_SUPPORT",joint=joint,prior230_replay=True,prior230_failure_retained=True,audits=audit,results=results,secondary=sec,limits="Same-support descriptive between/within slopes, not proof of zero temporal effect, causality, actual interactions or abundance. Static W is modeled geography.")
    (out/"receipt.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for name,z in [("results",results),("support",audit),("static_W",sec)]:pd.DataFrame(z).to_csv(out/(name+".csv"),index=False)
    print("AUDIT",json.dumps(audit,allow_nan=False),flush=True)
    print("RESULTS",json.dumps(results,allow_nan=False),flush=True)
    print("SECONDARY",json.dumps(sec,allow_nan=False),flush=True)
    print("FINAL_STATUS",result["status"],joint,flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);x=ap.parse_args();main(x.work,x.out)
