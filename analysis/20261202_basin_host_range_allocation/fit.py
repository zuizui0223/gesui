#!/usr/bin/env python3
"""Geographic commonness of host plant contributions to macro convergence."""
import argparse,collections,importlib.util,json,pathlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
qmod=module("allocation",ROOT/"analysis/20261202_basin_convergence_allocation/fit.py")
h=qmod.h;p=h.p;E=h.E
assert p.blob((ROOT/"analysis/20261202_basin_convergence_allocation/fit.py").read_bytes())=="33a0009deb4a60c5fa6c45768273faab0e9b0a2b"
GROUPS=["unrecorded","restricted","intermediate","widespread"]

def groups(freq,lo=.05,hi=.25):
    return np.where(freq==0,0,np.where(freq<lo,1,np.where(freq<hi,2,3)))
def membership(P,idx,nodes):
    keys=sorted(set(nodes[idx]));return keys,np.array([(P[idx[nodes[idx]==g]]>0).any(0) for g in keys],int)
def state(B,P,A,i,j,G):
    H=(B@A)*P;L=H.sum(1);assert (L[np.r_[i,j]]>0).all()
    H=H/np.where(L>0,L,1)[:,None]
    out=np.empty((len(i),4,3));means=np.empty((len(i),4))
    for start in range(0,len(i),256):
        sl=slice(start,start+256);a=i[sl];b=j[sl]
        ga=G if G.ndim==1 else G[sl]
        aff=(np.sqrt(B[a]*B[b])@A)*np.sqrt(P[a]*P[b])/np.sqrt(L[a]*L[b])[:,None]
        D=.5*(H[a]+H[b])-aff
        assert D.min()>=-1e-10
        np.testing.assert_allclose(D.sum(1),1-aff.sum(1),atol=1e-12,rtol=0)
        for k in range(4):
            m=ga==k
            x=(H[a]*m).sum(1);y=(H[b]*m).sum(1)
            tot=(D*m).sum(1);mass=.5*(np.sqrt(x)-np.sqrt(y))**2
            inside=tot-mass
            assert inside.min()>=-1e-10
            out[sl,k,:]=np.column_stack([tot,mass,inside]);means[sl,k]=.5*(x+y)
    np.testing.assert_allclose(out[:,:,0],out[:,:,1]+out[:,:,2],atol=1e-12,rtol=0)
    np.testing.assert_allclose(means.sum(1),1,atol=1e-12,rtol=0)
    expected=qmod.edge_distance(B,P,A,i,j)
    np.testing.assert_allclose(out[:,:,0].sum(1),expected,atol=1e-11,rtol=0)
    # Independent explicit edge-level partition on a fixed subset.
    bi,pi=np.nonzero(A)
    for k in range(min(15,len(i))):
        a,b=i[k],j[k];u=B[a,bi]*P[a,pi];v=B[b,bi]*P[b,pi]
        z=.5*(np.sqrt(u/u.sum())-np.sqrt(v/v.sum()))**2
        ga=G if G.ndim==1 else G[k]
        np.testing.assert_allclose(np.bincount(ga[pi],weights=z,minlength=4),out[k,:,0],atol=1e-12,rtol=0)
    return out,means

def allocation(B0,B1,P0,P1,A,i,j,G):
    zz=[];mm=[]
    for B,P in [(B0,P0),(B0,P1),(B1,P0),(B1,P1)]:
        L=((B@A)*P).sum(1)
        if (L[np.unique(np.r_[i,j])]<=0).any():return None
        z,m=state(B,P,A,i,j,G);zz.append(z);mm.append(m)
    a,b,c,d=zz
    plant=.5*(b-a+d-c);but=.5*(c-a+d-b);total=d-a
    np.testing.assert_allclose(plant+but,total,atol=1e-12,rtol=0)
    np.testing.assert_allclose(plant[:,:,0],plant[:,:,1]+plant[:,:,2],atol=1e-12,rtol=0)
    names=[];cols=[]
    for k,g in enumerate(GROUPS):
        for name,v in [("plant",plant[:,k,0]),("butterfly",but[:,k,0]),("total",total[:,k,0]),("mass",plant[:,k,1]),("within",plant[:,k,2]),("early_distance",a[:,k,0]),("early_mass",mm[0][:,k]),("late_mass",mm[3][:,k])]:
            names.append(g+"_"+name);cols.append(v)
    names+=["plant","butterfly","delta","widespread_contrast","widespread_mass_change"]
    cols += [plant[:,:,0].sum(1),but[:,:,0].sum(1),total[:,:,0].sum(1),plant[:,3,0]-plant[:,:3,0].sum(1),mm[3][:,3]-mm[0][:,3]]
    return pd.DataFrame(np.column_stack(cols),columns=names)
def test():
    B=np.array([[.8,.2],[.2,.8]]);P=B.copy();A=np.ones((2,2));G=np.array([1,3]);i=np.array([0]);j=np.array([1])
    x=allocation(B,B,P,np.ones_like(P),A,i,j,G)
    assert x.plant.iloc[0]<0 and abs(x.butterfly.iloc[0])<1e-12
    qmod.selftest()

def exposure(P,raw,q0,q1,early,late,fold,K,mask,mode,fr=None):
    nodes=q0.h6.to_numpy();ids=np.flatnonzero(mask);cn=(q0.country_holdout+"::"+q0.method.replace("","__UNKNOWN__")).to_numpy();cn1=(q1.country_holdout+"::"+q1.method.replace("","__UNKNOWN__")).to_numpy()
    if len(ids)<40 or len(set(nodes[ids]))<20:return dict(status="STOP_SUPPORT",n=len(ids),H6=len(set(nodes[ids]))),None
    losses=[];coefs=[];aud=[]
    for f in range(5):
        tr=ids[fold[ids]!=f];te=ids[fold[ids]==f];assert not set(nodes[tr])&set(nodes[te])
        if len(set(nodes[te]))<3 or len(set(nodes[tr]))<15:return dict(status="STOP_FOLD",n=len(ids),H6=len(set(nodes[ids])),fold=f),None
        _,pres=membership(raw[early],tr,nodes);ref=pres.mean(0)
        W=P/P.sum(1)[:,None];y0=W[early]@ref;y1=W[late]@ref
        Z0=q0[K].to_numpy(float);Z1=q1[K].to_numpy(float)
        ee0=q0[E].to_numpy(float);ee1=q1[E].to_numpy(float)
        if mode=="EQR":X=np.column_stack([Z0,y0]);v=ee0;y=y1;cat=cn
        elif mode=="reverse":X=np.column_stack([Z1,y1]);v=ee1;y=y0;cat=cn1
        elif mode=="delta":X=np.column_stack([Z0,y0,Z1-Z0]);v=ee1-ee0;y=y1-y0;cat=cn
        elif mode in ["W","W_after_EQR"]:
            X=np.column_stack([q0[[k for k in K if k!="W"]].to_numpy(float),y0]);v=q0.W.to_numpy(float);y=y1;cat=cn
            if mode=="W_after_EQR":X=np.column_stack([X,ee0])
        elif mode=="TP":
            assert fr is not None
            X=np.column_stack([Z0,y0,fr["mean_original_2018_EQR"].to_numpy(float),np.log1p(fr["original_same_physical_EEA_I2M2_and_WQ_TP_station_n"].to_numpy(float))]);v=fr["mean_original_2018_logTP"].to_numpy(float);y=y1;cat=cn
        else:raise ValueError(mode)
        # Parent solver assumes arrays finite in training/testing; replace outside selected roster only.
        for x in [X,v,y]:
            assert np.isfinite(x[ids]).all()
            x[~np.isfinite(x)]=0
        b,_,e0=p.predict(tr,te,y,X,cat,nodes);a,c,e1=p.predict(tr,te,y,np.column_stack([X,v]),cat,nodes)
        coefs.append(c);aud.append(dict(fold=f,train_H6=len(set(nodes[tr])),test_H6=len(set(nodes[te])),solver_error=max(e0,e1)))
        for g in sorted(set(nodes[te])):
            u=nodes[te]==g;losses.append(dict(h6=g,mse0=float(np.mean((y[te][u]-b[u])**2)),mse1=float(np.mean((y[te][u]-a[u])**2))))
    L=pd.DataFrame(losses).sort_values("h6");assert not L.h6.duplicated().any()
    M=L[["mse0","mse1"]].to_numpy();v=M[np.random.default_rng(20261202).integers(0,len(M),(10000,len(M)))].mean(1)
    a,b=M.mean(0);assert a>1e-20
    G=100*(1-v[:,1]/v[:,0]);return dict(status="FIT",n=len(ids),H6=len(L),gain=float(100*(1-b/a)),ci95=np.quantile(G,[.025,.975]).tolist(),ci97_5=np.quantile(G,[.0125,.9875]).tolist(),coefs=coefs,folds=aud),L

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test();e=p.replay(work);cap=[];orig=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return orig(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=orig
    assert list(M)==["old","clarke","original1565"] and src["host_union"]==824
    BR,PR=qmod.raw_arrays(work,e,cap);d=e["d"];a=d.index[d.period=="2017-2019"];b=d.index[d.period=="2020-2022"]
    ab=d.loc[a,["h"]].assign(a=a).merge(d.loc[b,["h"]].assign(b=b),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();qual=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert (int(qual.sum()),len(set(nodes[qual])),len(set(nodes)))==(173,77,89)
    hg=sorted(set(nodes[qual]),key=lambda s:(p.hsh(s),s));gall=hg+sorted(set(nodes)-set(hg),key=lambda s:(p.hsh(s),s))
    fold=q0.h6.map({g:i%5 for i,g in enumerate(gall)}).to_numpy()
    ng,pres=membership(PR[early],np.flatnonzero(qual),nodes);assert len(ng)==77
    freq=pres.mean(0);G=groups(freq);counts=np.bincount(G,minlength=4).tolist();print("GROUPS",json.dumps(counts),flush=True)
    lookup={g:pres[j] for j,g in enumerate(ng)};zero=np.zeros(824,int)
    modes={"rare20_50":None,"raw":(BR.astype(float),PR.astype(float)),"presence":((BR>0).astype(float),(PR>0).astype(float)),"rare10_25":(e["incl"](np.asarray(e["NB"])[:,None],BR,10),e["incl"](np.asarray(e["NP"])[:,None],PR,25))}
    results=[];tables=[];audits=[];primary=[]
    expected={"quality":{"old":(-.034485537752268355,.001099296554023255),"clarke":(-.02737058351012562,-.0005017993608204206)},"all":{"old":(-.033190087835534586,-.000056656200371607504),"clarke":(-.02684840747635246,-.0019493679880730184)}}
    for cohort,mask in [("quality",qual),("all",np.ones(len(qual),bool))]:
        ids=np.flatnonzero(mask);i,j,keys,Q,n=h.paired(q0,q1,ids,fold,e["K"])
        assert (len(i),len(Q))==({"quality":(5917,614),"all":(10652,729)}[cohort])
        w=h.bootweights(Q.a.to_numpy(),Q.b.to_numpy())
        # Exclude both focal parent nodes from the early reference; if outside quality ref no subtraction.
        num=pres.sum(0)-np.array([lookup.get(nodes[k],zero) for k in i])-np.array([lookup.get(nodes[k],zero) for k in j])
        den=77-np.array([int(nodes[k] in lookup) for k in i])-np.array([int(nodes[k] in lookup) for k in j])
        Gleave=groups(num/den[:,None]);assert (num>=0).all()
        for mode,ref,gg in [("rare20_50","fixed",G),("rare20_50","leave_pair_parents",Gleave),("rare20_50","alt_cutoffs",groups(freq,.10,.33)),("raw","fixed",G),("presence","fixed",G),("rare10_25","fixed",G)]:
            saved={}
            for cat,(B,P,A) in zip(["old","clarke"],cap[:2]):
                if modes[mode] is not None:B,P=modes[mode]
                z=allocation(B[early],B[late],P[early],P[late],A,i,j,gg)
                saved[cat]=z
                audits.append(dict(cohort=cohort,mode=mode,reference=ref,catalogue=cat,status="FIT" if z is not None else "STOP_ZERO_MASS"))
            if any(v is None for v in saved.values()):continue
            for cat,z in saved.items():
                D=pd.concat([keys,z],axis=1).groupby(["country","a","b"],sort=True).mean().reset_index()
                assert D[["country","a","b"]].equals(Q[["country","a","b"]])
                if mode=="rare20_50":
                    np.testing.assert_allclose(D[["plant","butterfly"]].mean().to_numpy(),expected[cohort][cat],atol=1e-12,rtol=0)
                tables.append(D.assign(cohort=cohort,mode=mode,reference=ref,catalogue=cat))
                Y=D[z.columns].to_numpy();bs=h.bootmean(Y,w)
                for k,name in enumerate(z.columns):
                    loo=[float(D.loc[D.country!=c,name].mean()) for c in sorted(set(D.country))]
                    r=dict(cohort=cohort,mode=mode,reference=ref,catalogue=cat,endpoint=name,estimate=float(Y[:,k].mean()),ci95=np.quantile(bs[:,k],[.025,.975]).tolist(),ci98_75=np.quantile(bs[:,k],[.00625,.99375]).tolist(),country_equal=float(D.groupby("country")[name].mean().mean()),leave_country_range=[min(loo),max(loo)])
                    if cohort=="quality" and mode=="rare20_50" and ref=="fixed" and name in ["widespread_plant","widespread_contrast"]:
                        r["supported"]=bool(r["ci98_75"][1]<0);primary.append(r)
                    results.append(r)
    assert len(primary)==4
    K=e["K"];P=cap[0][1];np.testing.assert_array_equal(P,cap[1][1]);exposures=[];loss=[]
    for cohort,mask in [("quality",qual),("all",np.ones(len(qual),bool))]:
        for mode in ["EQR","reverse","delta","W","W_after_EQR"]:
            r,L=exposure(P,PR,q0,q1,early,late,fold,K,mask,mode);r.update(cohort=cohort,mode=mode);exposures.append(r)
            if L is not None:loss.append(L.assign(cohort=cohort,mode=mode))
    import io
    member="FR73_HYBAS7_NATIVE_2018_2022_REAL_TP_I2M2_EQR_AND_GBIF_INDEX_DELTA.csv"
    bb=e["Z"]["FR73_original_14013312711.zip"].read(member);assert p.sha(bb)=="f2ff4e56f245e1aa8f84f5ac099d68ec1c7e27a786c1067439db388b186dd90b"
    fr=pd.read_csv(io.BytesIO(bb),dtype={"HYBAS_ID_L07":str,"HYBAS_ID_L06":str})
    assert len(fr)==73 and fr.HYBAS_ID_L06.nunique()==24 and fr.original_same_physical_EEA_I2M2_and_WQ_TP_station_n.sum()==263
    fr=fr.set_index("HYBAS_ID_L07").reindex(q0.h)
    m=fr.HYBAS_ID_L06.notna().to_numpy();assert m.sum()==73 and (fr.loc[m,"HYBAS_ID_L06"].to_numpy()==nodes[m]).all()
    for cohort,mask in [("France_quality",m&qual),("France_all",m)]:
        r,L=exposure(P,PR,q0,q1,early,late,fold,K,mask,"TP",fr=fr);r.update(cohort=cohort,mode="TP");exposures.append(r)
        if L is not None:loss.append(L.assign(cohort=cohort,mode="TP"))
    rec=dict(status="COMPLETE",joint=all(r["supported"] for r in primary),source=src,group_sizes=counts,audits=audits,results=results,exposures=exposures,limits="Recorded commonness within selected H6, not geographic range or realized interaction; compositional accounting not causality.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(results).to_csv(out/"results.csv",index=False);pd.concat(tables,ignore_index=True).to_csv(out/"dyads.csv",index=False)
    pd.DataFrame(exposures).to_csv(out/"exposure.csv",index=False)
    if loss:pd.concat(loss,ignore_index=True).to_csv(out/"exposure_losses.csv",index=False)
    print("RESULTS",json.dumps([r for r in results if r["endpoint"] in ["plant","unrecorded_plant","restricted_plant","intermediate_plant","widespread_plant","widespread_mass","widespread_within","widespread_contrast","widespread_mass_change"]],allow_nan=False),flush=True)
    print("EXPOSURES",json.dumps(exposures,allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
