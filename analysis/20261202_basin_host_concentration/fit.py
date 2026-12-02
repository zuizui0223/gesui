#!/usr/bin/env python3
"""Macro basin-scale host opportunity concentration, exact source replay."""
import argparse,hashlib,io,json,pathlib,sys,zipfile,collections
import numpy as np,pandas as pd
from sklearn.linear_model import Ridge
ROOT=pathlib.Path(__file__).resolve().parents[2]
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def replay(work):
    p=work/"gesui_fab_resource_consumer.py"
    assert blob(p.read_bytes())=="715dbe4510e9a04b837f138309957abe3b7f9e94"
    assert blob((work/"gesui_rebuilt_network.csv").read_bytes())=="3646cebf16691b81aca3d80ab5d2613d47d189fa"
    s=p.read_text();marker="# All catalogue-mapped Lycaenidae"
    assert s.count(marker)==1
    env={"__name__":"__main__"};old=sys.argv;sys.argv=[str(p),str(work)]
    try:exec(compile(s.split(marker)[0],str(p),"exec"),env)
    finally:sys.argv=old
    return env

def D(x):
    s=x.sum(1);p=np.divide(x,s[:,None],out=np.zeros_like(x),where=s[:,None]>0)
    d=np.sum(p*p,axis=1);d[s<=0]=np.nan
    return d

def metrics(B,P,A):
    assert B.shape[1]==A.shape[0] and P.shape[1]==A.shape[1]
    h=(B@A)*P;v=(P@A.T)*B;tot=h.sum(1)
    np.testing.assert_allclose(tot,v.sum(1),atol=1e-10,rtol=0)
    out={"links":tot,"log_links":np.log1p(tot)}
    for tag,avail,degree,actual in [("plant",P,P*A.sum(0),h),("consumer",B,B*A.sum(1),v)]:
        da,dd,dx=map(D,[avail,degree,actual]);n=(actual>0).sum(1)
        floor=np.divide(1.,n,out=np.full(len(n),np.nan),where=n>0)
        out.update({tag+"_avail":da,tag+"_degree":dd,tag+"_actual":dx,tag+"_static":dd-da,tag+"_amp":dx-dd,
          tag+"_floor":floor,tag+"_excess":dx-floor,tag+"_N2":1/dx,tag+"_rich":n.astype(float)})
        np.testing.assert_allclose(dx,da+(dd-da)+(dx-dd),atol=1e-12,rtol=0,equal_nan=True)
        np.testing.assert_allclose(dx,floor+(dx-floor),atol=1e-12,rtol=0,equal_nan=True)
    return pd.DataFrame(out)

def test():
    A=np.array([[1.,1.,0.],[0.,1.,1.]])
    P=np.array([[.2,.4,.9]]);B=np.ones((1,2))
    m=metrics(B,P,A);assert abs(m.plant_amp.iloc[0])<1e-12
    B=np.array([[.7,.1]])
    m=metrics(B,P,A);np.testing.assert_allclose(m.plant_actual,m.plant_avail+m.plant_static+m.plant_amp,atol=1e-12)

def graphs(work,e):
    ep=work/"gesui_eiv_source.zip";assert sha(ep.read_bytes())=="1d3051d4c527421bec3ec3ba917422a9162afb81cc7f38db0d8130287174a14c"
    with zipfile.ZipFile(ep) as z:b=z.read("EU454_PLANT_11511_SOURCE_EIV_EXACT_CROSSWALK.csv")
    assert sha(b)=="ab45f36c0dad047442bb958bcef3135b45014bafec8a70811bcafb6109a02679"
    tx=pd.read_csv(io.BytesIO(b),dtype={"speciesKey":str});assert len(tx)==11511 and tx.speciesKey.nunique()==11511
    ok=set(tx.loc[(tx.GBIF_source_status=="OK")&(tx.gbif_rank=="SPECIES")&(tx.gbif_taxon_status=="ACCEPTED")&(tx.gbif_phylum=="Tracheophyta")&(tx.gbif_kingdom=="Plantae"),"speciesKey"])
    bm=e["bmeta"];old={(x["butterflyKey"],x["plantKey"]) for x in e["edges"] if x["plantKey"] in ok and bm[x["butterflyKey"]]["status"]=="ACCEPTED" and bm[x["butterflyKey"]]["accepted_speciesKey"]==x["butterflyKey"]}
    assert len(old)==1025
    c=work/"clarke.csv";r=work/"roster.csv"
    assert blob(c.read_bytes())=="1be721502c730e33a0249ef67b01265682550cf8" and blob(r.read_bytes())=="1529afe532132a88f3c5931fbb3d4c99524e6e1d"
    cd=pd.read_csv(c,dtype={"butterflyKey":str,"plantKey":str})
    clarke=set(zip(cd.loc[cd.status<=3,"butterflyKey"],cd.loc[cd.status<=3,"plantKey"]));assert len(clarke)==1974
    rr=pd.read_csv(r,dtype={"butterflyKey":str})
    common=set(rr.loc[(rr.cutoff==3)&rr.common_eligible.astype(str).str.lower().isin(["true","1"]),"butterflyKey"]);assert len(common)==94
    G={k:{(i,j) for i,j in v if i in common} for k,v in [("old",old),("clarke",clarke)]}
    assert [len(G[k]) for k in G]==[653,1250]
    bs=sorted(common);ps=sorted(set(j for g in G.values() for i,j in g));assert set(ps)<=ok
    B=e["PB"][:,[e["bidx"][k] for k in bs]]
    pidx={k:i for i,k in enumerate(ps)};bidx={k:i for i,k in enumerate(bs)}
    raw=np.zeros((454,len(ps)),int)
    for i,r in enumerate(e["d"].itertuples()):
        hist=e["fac"][r.h,r.period,"Plantae"]["source_speciesKey_counts"]
        for k,n in hist.items():
            if k in pidx:raw[i,pidx[k]]=n
    P=e["incl"](np.asarray(e["NP"])[:,None],raw,50)
    # Verify common plants exactly equal previous rarefied values.
    v=[k for k in ps if k in e["pidx"]]
    np.testing.assert_allclose(P[:,[pidx[k] for k in v]],e["PP"][:,[e["pidx"][k] for k in v]],atol=1e-12)
    out={}
    for cat,g in G.items():
        A=np.zeros((len(bs),len(ps)))
        for i,j in g:A[bidx[i],pidx[j]]=1
        out[cat]=metrics(B,P,A)
    out["original1565"]=metrics(e["PB"],e["PP"],e["A"])
    np.testing.assert_allclose(out["original1565"].links,e["prev"]["all_all0_obs"],atol=1e-8,rtol=0)
    return out,dict(common_consumers=len(bs),host_union=len(ps),old_edges=653,clarke_edges=1250)

def predict(train,test,y,x,cats,h6):
    mu=x[train].mean(0);sd=x[train].std(0);sd[sd<1e-12]=1
    C=np.column_stack([cats==k for k in sorted(set(cats[train]))]).astype(float)
    X=np.column_stack([np.ones(len(x)),(x-mu)/sd,C])
    ct=collections.Counter(h6[train]);w=np.array([1/ct[h] for h in h6[train]]);w/=w.mean()
    pen=np.eye(X.shape[1])*10.;pen[0,0]=0.
    b=np.linalg.solve(X[train].T@(w[:,None]*X[train])+pen,X[train].T@(w*y[train]))
    pred=X[test]@b;alt=Ridge(alpha=10.,fit_intercept=True).fit(X[train,1:],y[train],sample_weight=w).predict(X[test,1:])
    np.testing.assert_allclose(pred,alt,atol=1e-8,rtol=0)
    return pred,float(b[x.shape[1]]/sd[-1]),float(np.max(np.abs(pred-alt)))

def hsh(s):
    h=2166136261
    for c in str(s):h=((h^ord(c))*16777619)&0xffffffff
    return h

def model(name,cat,cohort,mode,ids,early,late,M,q0,q1,K,fold):
    h6=q0.h6.to_numpy();E="EQR_original_site_equal_basin_period_mean";y0=M[name].to_numpy()[early];y1=M[name].to_numpy()[late]
    z0=q0[K].to_numpy(float);z1=q1[K].to_numpy(float)
    lk0=M.log_links.to_numpy()[early];lk1=M.log_links.to_numpy()[late]
    side="plant" if name.startswith("plant_") else "consumer" if name.startswith("consumer_") else None
    extra0=M[side+"_degree"].to_numpy()[early] if side and name.endswith("_amp") else None
    extra1=M[side+"_degree"].to_numpy()[late] if side and name.endswith("_amp") else None
    if mode=="forward":
        y=y1;x=np.column_stack([z0,y0]+([lk0] if name!="log_links" else [])+([extra0] if extra0 is not None else []));v=q0[E].to_numpy(float);q=q0
    elif mode=="reverse":
        y=y0;x=np.column_stack([z1,y1]+([lk1] if name!="log_links" else [])+([extra1] if extra1 is not None else []));v=q1[E].to_numpy(float);q=q1
    else:
        y=y1-y0;x=np.column_stack([z0,y0,z1-z0]+([lk0,lk1-lk0] if name!="log_links" else [])+([extra0,extra1-extra0] if extra0 is not None else []));v=q1[E].to_numpy(float)-q0[E].to_numpy(float);q=q0
    assert np.isfinite(y[ids]).all() and np.isfinite(x[ids]).all() and np.isfinite(v[ids]).all()
    cats=(q.country_holdout+"::"+q.method.replace("","__UNKNOWN__")).to_numpy()
    losses=[];coefs=[];errs=[]
    for f in sorted(set(fold[ids])):
        tr=ids[fold[ids]!=f];te=ids[fold[ids]==f]
        assert not set(h6[tr])&set(h6[te]) and len(set(h6[tr]))>=15
        b,_,err=predict(tr,te,y,x,cats,h6);p,c,e=predict(tr,te,y,np.column_stack([x,v]),cats,h6)
        coefs.append(c);errs.extend([err,e])
        for g in sorted(set(h6[te])):
            u=h6[te]==g;losses.append((g,float(np.mean((y[te][u]-b[u])**2)),float(np.mean((y[te][u]-p[u])**2))))
    L=pd.DataFrame(losses,columns=["h6","mse0","mse1"]).sort_values("h6");assert not L.h6.duplicated().any()
    m=L[["mse0","mse1"]].to_numpy();a,b=m.mean(0)
    if a<1e-20:return dict(endpoint=name,catalogue=cat,cohort=cohort,mode=mode,status="STOP_CONSTANT"),L
    rng=np.random.default_rng(20261202);bs=m[rng.integers(0,len(m),(10000,len(m)))].mean(1)
    v=100*(1-bs[:,1]/bs[:,0])
    r=dict(endpoint=name,catalogue=cat,cohort=cohort,mode=mode,status="FIT",H7=len(ids),H6=len(L),gain=float(100*(1-b/a)),
      ci95=np.quantile(v,[.025,.975]).tolist(),ci97_5=np.quantile(v,[.0125,.9875]).tolist(),
      coef_min=min(coefs),coef_max=max(coefs),negative_folds=int(sum(c<0 for c in coefs)),max_solver_error=max(errs),mean_endpoint=float(y[ids].mean()),mse0=float(a),mse1=float(b))
    return r,L

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test();e=replay(work);M,info=graphs(work,e)
    d=e["d"];K=e["K"]
    # Exact prior paired basin and H6 fold roster (quality before new denominators).
    a=d.index[d.period=="2017-2019"];b=d.index[d.period=="2020-2022"]
    ab=d.loc[a,["h"]].assign(a=a).merge(d.loc[b,["h"]].assign(b=b),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    assert q0.h.equals(q1.h) and q0.h6.equals(q1.h6)
    qual=(q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)
    assert (int(qual.sum()),q0.loc[qual,"h6"].nunique(),q0.h6.nunique())==(173,77,89)
    h=q0.h6.to_numpy();hg=sorted(set(h[qual]),key=lambda s:(hsh(s),s));gall=hg+sorted(set(h)-set(hg),key=lambda s:(hsh(s),s))
    fold=q0.h6.map({g:i%5 for i,g in enumerate(gall)}).to_numpy()
    positive=np.ones(len(early),bool)
    for cat in ["old","clarke"]:
        positive&=(M[cat].links.to_numpy()[early]>0)&(M[cat].links.to_numpy()[late]>0)
    audits=[];results=[];loss=[]
    endpoints=["plant_amp","consumer_amp","plant_actual","plant_degree","plant_avail","plant_static","plant_floor","plant_excess",
      "consumer_actual","consumer_degree","consumer_avail","consumer_static","consumer_floor","consumer_excess","log_links"]
    for cohort,base in [("quality",qual.to_numpy()),("all",np.ones(len(early),bool))]:
        ids=np.flatnonzero(base&positive)
        gate=len(ids)>=100 and len(set(h[ids]))>=50 and len(set(fold[ids]))==5
        audits.append(dict(cohort=cohort,original=int(base.sum()),retained=len(ids),H6=len(set(h[ids])),folds=len(set(fold[ids])),gate=bool(gate)))
        if not gate:continue
        for cat in ["old","clarke","original1565"]:
            z=M[cat]
            for name in endpoints:
                modes=["forward","reverse","delta"] if name in ("plant_amp","consumer_amp","log_links") else ["forward"]
                for mode in modes:
                    r,L=model(name,cat,cohort,mode,ids,early,late,z,q0,q1,K,fold);results.append(r)
                    L=L.assign(endpoint=name,catalogue=cat,cohort=cohort,mode=mode);loss.append(L)
    primary=[r for r in results if r["cohort"]=="quality" and r["mode"]=="forward" and r["endpoint"]=="plant_amp" and r["catalogue"] in ["old","clarke"]]
    for r in primary:r["supported"]=bool(r["status"]=="FIT" and r["ci97_5"][0]>0 and r["negative_folds"]==5)
    joint=len(primary)==2 and all(r["supported"] for r in primary)
    rec=dict(status="COMPLETE" if audits[0]["gate"] else "STOP_PRIMARY_SUPPORT",joint=joint,source=info,audits=audits,results=results,
      limitations="Documented expected record-inclusion pair opportunities; no actual interaction/abundance, causal sewage or prospective forecast.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(results).to_csv(out/"results.csv",index=False)
    if loss:pd.concat(loss,ignore_index=True).to_csv(out/"losses.csv",index=False)
    for cat,z in M.items():pd.concat([d[["h","h6","period"]].reset_index(drop=True),z],axis=1).to_csv(out/(cat+"_metrics.csv"),index=False)
    print("SOURCE",json.dumps(info),flush=True)
    print("AUDIT",json.dumps(audits),flush=True)
    print("RESULTS",json.dumps(results,allow_nan=False),flush=True)
    print("FINAL_STATUS",rec["status"],joint,flush=True)
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--work",type=pathlib.Path,required=True);a.add_argument("--out",type=pathlib.Path,required=True);p=a.parse_args();main(p.work,p.out)
