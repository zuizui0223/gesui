#!/usr/bin/env python3
"""Source-locked conditional EDF and recorded remaining count comparison."""
import argparse,hashlib,importlib.util,json,pathlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def module(name,path,expected):
    assert blob(path.read_bytes())==expected
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
p=module("prior212",ROOT/"analysis/20261203_chempop_dominance_remaining_pool/fit.py","9c0bdd008beedad24e0cb3749e69671150f0c1a0")
rank=module("rank",ROOT/"analysis/20261201_reference_rank/rank_fit.py","88b689a49e0daa22aa4e2941f280b9e085289a2e")
KEY=p.KEY;BASE=p.BASE;CHEM=p.CHEM
def make(A,N,w):
    T=A.sum(1);d=A.max(1);f=A@w[0];f3=A@w[:2].sum(0);gap=d-f
    unknown=N-T;rem=T-d;ref=T-f
    assert (rem>=0).all() and (gap>=-1e-9).all() and (unknown>=0).all()
    out=dict(named_total=T,current_max=d,anchor=f,anchor3=f3,gap=gap,current_remainder=rem,anchor_remainder=ref,anchor3_remainder=T-f3,unknown=unknown,total=N,full_current_remainder=N-d)
    for k in list(out):out["log_"+k]=np.log1p(out[k])
    for k in ["current_remainder","anchor_remainder","anchor3_remainder"]:
        out["ratio_"+k]=out["log_"+k]-out["log_named_total"]
    return pd.DataFrame(out)
def identities(X,cols):
    c={k:i for i,k in enumerate(cols)}
    for k,x,y in [("named_total","current_max","current_remainder"),("named_total","anchor","anchor_remainder"),("anchor_remainder","current_remainder","gap"),("named_total","anchor3","anchor3_remainder"),("total","named_total","unknown"),("full_current_remainder","current_remainder","unknown")]:
        np.testing.assert_allclose(X[...,c[k]],X[...,c[x]]+X[...,c[y]],atol=1e-7,rtol=1e-12)
    for k in ["current_remainder","anchor_remainder","anchor3_remainder"]:
        np.testing.assert_allclose(X[...,c["ratio_"+k]],X[...,c["log_"+k]]-X[...,c["log_named_total"]],atol=1e-9,rtol=0)
def anchor(d,A,ids,ag,tr,mode):
    # All samples contributing to the selected training site-years, no target region data.
    sk=pd.MultiIndex.from_frame(ag.iloc[tr][KEY]);sel=d.iloc[ids][KEY]
    ii=ids[pd.MultiIndex.from_frame(sel).isin(sk)]
    assert len(ii)>0 and set(d.iloc[ii].region)==set(ag.iloc[tr].region)
    P=A[ii]/A[ii].sum(1)[:,None]
    cols=["tax_"+str(i) for i in range(A.shape[1])]
    z=pd.concat([d.iloc[ii][KEY].reset_index(drop=True),pd.DataFrame(P,columns=cols)],axis=1).groupby(KEY,sort=True).mean().reset_index()
    assert pd.MultiIndex.from_frame(z[KEY]).equals(pd.MultiIndex.from_frame(ag.iloc[tr][KEY]).sort_values())
    v=p.design(ag,tr)[tr]
    chem=ag.iloc[tr][KEY].copy();chem["nutrient"]=v
    z=z.merge(chem,on=KEY,validate="one_to_one")
    s=z.groupby(["region","site"],sort=True)[cols+["nutrient"]].mean().reset_index()
    donors=[];audit=[]
    for reg,g in s.groupby("region",sort=True):
        g=g.assign(site_sort=g.site.astype(str)).sort_values(["nutrient","site_sort"],kind="stable")
        if mode=="low":g=g.iloc[:len(g)//2]
        assert len(g)>=4
        donors.append(g[cols].mean().to_numpy(float))
        audit.append(dict(region=str(reg),n=len(g)))
    v=np.mean(donors,axis=0);np.testing.assert_allclose(v.sum(),1,atol=1e-12,rtol=0)
    return rank.rank_weights(v),audit
def losses_for(a,cols,tr,te,mode):
    X=a[BASE].to_numpy(float);wi=BASE.index("edf_log1p");B=np.delete(X,wi,axis=1)
    C=a[CHEM].to_numpy(float);W=X[:,wi]
    if mode=="composite":C=p.design(a,tr)[:,None]
    elif mode=="quadratic":
        mu=C[tr].mean(0);sd=C[tr].std(0);assert (sd>0).all()
        C=(C-mu)/sd;C=np.column_stack([C]+[C[:,i]*C[:,j] for i in range(3) for j in range(i,3)])
    elif mode!="separate":raise ValueError(mode)
    Y=a[cols].to_numpy(float);sites=a.site_region_id.to_numpy()
    assert not set(a.site.iloc[tr])&set(a.site.iloc[te])
    baseline=np.column_stack([B,C])
    u,_=p.predict(baseline,Y,tr,te,sites);v,coef=p.predict(np.column_stack([baseline,W]),Y,tr,te,sites)
    identities(u,cols);identities(v,cols);identities(coef,cols)
    loss=lambda z:pd.DataFrame(z,columns=cols).assign(site=sites[te]).groupby("site").mean().mean()
    l0=loss((Y[te]-u)**2);l1=loss((Y[te]-v)**2)
    return [dict(endpoint=k,base=float(l0[k]),full=float(l1[k]),coef=float(coef[j])) for j,k in enumerate(cols)]
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);p.test();assert rank.check()
    d,ag,M,raw,log,scores,orders,wrapper,hashes=p.p.p.load(work)
    assert (len(d),len(ag),ag.site_region_id.nunique())==(1152,700,279)
    labels=M.columns.to_numpy(str);named=labels!="__UNKNOWN_FAMILY_COUNT__";labels=labels[named];A=M.to_numpy(float)[:,named];N=M.sum(1).to_numpy(float)
    assert A.shape[1]==153
    np.testing.assert_allclose(A.max(1)/A.sum(1),d.top_share,atol=1e-12,rtol=0)
    np.testing.assert_allclose(p.inclusion(A,N,50).sum(1),d.rare50,atol=1e-10,rtol=0)
    regs=sorted(k for k,v in d.groupby("region").site_region_id.nunique().items() if v>=10)
    good=d.region.isin(regs).to_numpy();rem=N-A.max(1);assert int(good.sum())==1147 and len(regs)==6
    losses=[];refs=[];support=[]
    for cohort,mask in [("m20",good&(rem>=20)),("all",good),("m50",good&(rem>=50))]:
        ids=np.flatnonzero(mask);basic=p.agg(d,pd.DataFrame({"count":N[ids]}),ids)
        assert (len(ids),len(basic),basic.site_region_id.nunique())=={"m20":(1146,694,273),"all":(1147,695,274),"m50":(1140,692,271)}[cohort]
        for r in regs:
            te=np.flatnonzero(basic.region.eq(r));tr=np.flatnonzero((~basic.region.eq(r)&~basic.site.isin(basic.site.iloc[te])).to_numpy())
            n=len(set(basic.site.iloc[tr]));assert n>=70 and len(set(basic.site.iloc[te]))>=10
            support.append(dict(cohort=cohort,region=r,train_sites=n,test_sites=len(set(basic.site.iloc[te]))))
            for donor in ["low","all"]:
                w,audit=anchor(d,A,ids,basic,tr,donor)
                for j,k in enumerate(labels):
                    if w[0,j]>0 or w[1,j]>0:refs.append(dict(cohort=cohort,region=r,donor=donor,label=k,top1=float(w[0,j]),rank2_3=float(w[1,j]),donor_support=audit))
                z=make(A[ids],N[ids],w);cols=list(z.columns);identities(z.to_numpy(),cols)
                a=p.agg(d,z,ids);assert a[KEY].equals(basic[KEY])
                identities(a[cols].to_numpy(),cols)
                for mode in ["composite","separate","quadratic"]:
                    for row in losses_for(a,cols,tr,te,mode):
                        losses.append(dict(cohort=cohort,region=r,donor=donor,chemistry=mode,**row))
    L=pd.DataFrame(losses);results=[]
    prior=[.0]*6
    gold=L[(L.cohort=="m20")&(L.donor=="low")&(L.chemistry=="composite")&(L.endpoint=="log_full_current_remainder")].sort_values("region")
    g=p.summary(gold);np.testing.assert_allclose(g["gain"],3.5035244454711734,atol=1e-8,rtol=0)
    np.testing.assert_allclose(g["coefs"],[-.15851898584432936,-.09180307208321548,-.10361738314636196,-.10757066937403113,-.11412657824882677,-.06262127574001201],atol=1e-8,rtol=0)
    for (cohort,donor,mode,ep),g in L.groupby(["cohort","donor","chemistry","endpoint"],sort=True):
        v=p.summary(g);v.update(cohort=cohort,donor=donor,chemistry=mode,endpoint=ep,regions=len(g))
        if cohort=="m20" and donor=="low" and mode=="separate" and ep in ["log_current_remainder","log_anchor_remainder"]:
            v["supported"]=bool(v["status"]=="FIT" and len(g)==6 and v["ci97_5"][0]>0 and v["negative_regions"]==6 and v["improved_regions"]>=5)
        results.append(v)
    prim=[x for x in results if "supported" in x];assert len(prim)==2
    rec=dict(status="COMPLETE",joint=all(x["supported"] for x in prim),prior212_replay=p.summary(gold),source_wrapper=wrapper,source_35_members=hashes,support=support,results=results,limits="Native recorded counts, constructed training anchor, modeled EDF conditional association; no causal sewage, density or temporal replacement.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    for k,v in [("results",results),("region_losses",losses),("donor_anchors",refs),("support",support)]:pd.DataFrame(v).to_csv(out/(k+".csv"),index=False)
    print("REPLAY",json.dumps(rec["prior212_replay"]),flush=True)
    print("RESULTS",json.dumps([x for x in results if x["endpoint"] in ["log_current_remainder","log_anchor_remainder","log_named_total","log_current_max","log_anchor","log_full_current_remainder","ratio_current_remainder","ratio_anchor_remainder","log_unknown","log_anchor3_remainder"]],allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
