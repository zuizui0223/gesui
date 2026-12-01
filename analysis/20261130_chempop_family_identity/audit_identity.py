#!/usr/bin/env python3
"""Retrospective native-family identity and nutrient-response transfer.
All exact original PR181 valid actual-count analyses, no raw data exported."""
import argparse, collections, json, pathlib, tempfile, zipfile, sys
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.linear_model import Ridge
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261129_chempop_concentration"))
import audit as prev
p0=prev.prior
f,src,wq=prev.f,prev.src,prev.wq
BASE,CHEM=prev.BASE,prev.CHEM
SEED=20261130
def load(work):
    prior=p0.receipt(work/"chemistry.zip","18c764318c2143a40565b8d58be350d91c7b8e3b371c9705038401db8730ff43")
    order=p0.receipt(work/"order.zip","785d977b8eb81a80d51f13b870d5c8ce0a399c20debc02af5283a5824922a03a")
    path=work/"concentration.zip"
    assert p0.digest(path.read_bytes())=="a1905ac1c223c9a380730c3908ae1ad3acfff8ec2fbdf43aa838f34036e32f98"
    with zipfile.ZipFile(path) as z:
        gold=json.loads(z.read("receipt.json"));goldcoef=pd.read_csv(z.open("results.csv")).set_index("response")
    assert gold["status"]=="COMPLETE" and gold["prior_5_models_replayed"]
    with tempfile.TemporaryDirectory() as tmp:
        p=pathlib.Path(tmp)
        retrieval=src.retrieve(src.EIDC_URL,p/"original.zip",src.SOURCE_DOWNLOAD_LIMIT)
        scores,srec=src.score_reference(p)
        assert srec["SHA256"]==wq.EXPECTED_SCORE_SHA and len(scores)==92
        with zipfile.ZipFile(p/"original.zip") as z:
            names=z.namelist();assert len(names)==len(set(names))==326
            expected=dict(order["original_14_critical_member_SHA256"])
            for v in prior["original_wq_source_files"].values():expected[v["original_file"]]=v["source_member_SHA256"]
            assert len(expected)==35 and all(p0.digest(z.read(k))==v for k,v in expected.items())
            raw,ww,orders,qa=prev.augment_parser()(z,names,scores)
            assert len(raw)==7836 and qa["source_gate"]["eligible_site_n"]==707
            chem,_=wq.chemical_summaries(z,names,{(r["region"],r["site"],r["sample_date"]) for r in raw})
        joint,gate=wq.source_join_raw(raw,ww,chem)
        assert gate==prior["matched_source_gate"]
        old,joined=wq.site_year_matched(joint,scores)
        assert joined==prior["matched_siteyear_source"]
        assert (len(joint),len(old),old.site_region_id.nunique(),old.region.nunique())==(5000,2624,591,7)
    rows=[];counts=[]
    for r,w,c in joint:
        if r["method"]!=prev.METHOD:continue
        v,reason=prev.metrics(w)
        if reason:continue
        for k,n in w["numeric_count"].items():assert w["all_counts"][k]==n
        assert "__UNKNOWN_FAMILY_COUNT__" not in w["all_counts"]
        rows.append({**r,**v,**{k:float(c[k[5:]]["primary"]) for k in CHEM}})
        counts.append({**w["all_counts"],"__UNKNOWN_FAMILY_COUNT__":w["unknown_count"]})
    d=pd.DataFrame(rows);M=pd.DataFrame(counts).fillna(0).sort_index(axis=1)
    assert len(d)==len(M)==1152 and d.site_region_id.nunique()==279
    np.testing.assert_allclose(M.sum(axis=1),d.total,atol=1e-10)
    d["month_sin"]=np.sin(2*np.pi*(d.month-1)/12);d["month_cos"]=np.cos(2*np.pi*(d.month-1)/12);d["edf_log1p"]=np.log1p(d.edf_pct)
    for k in ("total","rare50","richness","top_count","rest_count"):d["log_"+k]=np.log1p(d[k])
    Y=list(goldcoef.index);key=["site_region_id","site","region","year"];bc=[k for k in BASE if k!="year"]
    ag=d.groupby(key,sort=True,as_index=False)[bc+Y].mean()
    cd=d.drop_duplicates(key+["sample_date"]).groupby(key,as_index=False)[CHEM].mean()
    cd[CHEM]=np.log1p(cd[CHEM]);ag=ag.merge(cd,on=key,validate="one_to_one")
    assert len(ag)==700
    # Entire prior coefficient table must replay before new model results.
    for y in Y:
        z=prev.regression(ag,y)
        for k in ("beta","lo","hi"):np.testing.assert_allclose(z[k],goldcoef.loc[y,k],atol=1e-8,rtol=0)
    def aggregate(M):
        k=d[key].copy()
        # prefix data columns to avoid ambiguous family names colliding with metadata
        x=pd.concat([k,M.add_prefix("family__")],axis=1).groupby(key,sort=True).mean()
        assert x.index.equals(pd.MultiIndex.from_frame(ag[key]))
        return x.to_numpy(float)
    return d,ag,M,aggregate(M),aggregate(np.log1p(M)),scores,orders,retrieval["SHA256"],expected
def design(d):
    x=d[BASE+CHEM].astype(float);sd=x.std(ddof=0);assert (sd>0).all()
    x=(x-x.mean())/sd;x["nutrient_index"]=x[CHEM].mean(axis=1);x["nutrient_index"]/=x.nutrient_index.std(ddof=0)
    r=pd.get_dummies(d.region,drop_first=True,dtype=float)
    X=np.column_stack((np.ones(len(d)),x[BASE+["nutrient_index"]],r))
    w=1/d.groupby("site_region_id").site_region_id.transform("size").to_numpy(float);assert np.linalg.matrix_rank(X)==X.shape[1]
    return X,w,1+len(BASE)
def slopes(d,M):
    X,w,k=design(d);sw=np.sqrt(w);A=X*sw[:,None]
    coef=np.linalg.lstsq(A,M*sw[:,None],rcond=None)[0]
    # Independent WLS normal-equation solution and cluster sandwich for the one common exposure coefficient.
    Q=np.linalg.inv(A.T@A);check=Q@A.T@(M*sw[:,None]);np.testing.assert_allclose(coef,check,atol=1e-7,rtol=0)
    e=M-X@coef;influence=(w*(X@Q[:,k]))[:,None]*e
    ids,inv=np.unique(d.site_region_id,return_inverse=True);T=np.zeros((len(ids),M.shape[1]));np.add.at(T,inv,influence)
    V=(T*T).sum(0)*len(ids)/(len(ids)-1)*(len(d)-1)/(len(d)-X.shape[1])
    return coef[k],np.sqrt(V)
def pred(tr,te,Y,cols,w):
    p=ColumnTransformer([("num",StandardScaler(),cols),("cat",OneHotEncoder(handle_unknown="ignore",sparse_output=False),["region"])],sparse_threshold=0)
    X=p.fit_transform(tr);Z=p.transform(te);fit=Ridge(alpha=10,solver="svd").fit(X,Y,sample_weight=w)
    out=fit.predict(Z);A=np.column_stack((np.ones(len(X)),X));B=np.column_stack((np.ones(len(Z)),Z))
    pen=np.diag([0.]+[np.sqrt(10.)]*X.shape[1]);sw=np.sqrt(w);coef=np.linalg.lstsq(np.vstack((A*sw[:,None],pen)),np.vstack((Y*sw[:,None],np.zeros((len(pen),Y.shape[1])))),rcond=None)[0]
    np.testing.assert_allclose(out,B@coef,atol=1e-8,rtol=0)
    return out
def contrast(L,base,alt):
    a=L[[base,alt]].to_numpy();rng=np.random.default_rng(SEED);m=a.mean(0);B=a[rng.integers(0,len(a),(5000,len(a)))].mean(1)
    return {"gain":float(100*(1-m[1]/m[0])),"interval":np.quantile(100*(1-B[:,1]/B[:,0]),[.025,.975]).tolist(),"regions_improved":int((a[:,1]<a[:,0]).sum())}
def main(work,out):
    out.mkdir(parents=True,exist_ok=True)
    d,ag,M,raw,log,scores,orders,wrapper,hashes=load(work)
    fam=M.columns.to_numpy(str);allraw,se=slopes(ag,raw);alllog,lse=slopes(ag,log)
    np.testing.assert_allclose(allraw.sum(),prev.regression(ag,"total")["beta"],atol=1e-7)
    # fixed native-region support gate, not selected on treatment/nutrient coefficient
    regs=sorted(k for k,v in d.groupby("region").site_region_id.nunique().items() if v>=10);assert len(regs)==6
    incidence=(M>0).astype(int).join(d[["region","site_region_id"]]).groupby(["region","site_region_id"]).max().groupby(level=0).sum().reindex(regs)
    eligible=np.array([(k in scores and (incidence[k]>=5).sum()>=4 and incidence[k].sum()>=20) for k in fam])
    rows=[]
    for j,k in enumerate(fam):
        rows.append(dict(family=k,mean_count=float(raw[:,j].mean()),native_BMWP=scores.get(k),region_support=int((incidence[k]>=5).sum()),count_beta=float(allraw[j]),count_lo=float(allraw[j]-1.95996398454*se[j]),count_hi=float(allraw[j]+1.95996398454*se[j]),log_count_beta=float(alllog[j]),log_lo=float(alllog[j]-1.95996398454*lse[j]),log_hi=float(alllog[j]+1.95996398454*lse[j]),eligible=bool(eligible[j])))
    pd.DataFrame(rows).to_csv(out/"family_slopes.csv",index=False)
    status={"status":"STOP_IDENTITY_SUPPORT","prior14_coefficient_replay":True,"samples":len(d),"siteyears":len(ag),"sites":d.site_region_id.nunique(),"native_family_labels_including_unknown":len(fam),"eligible_families":int(eligible.sum()),"regions":regs,"source_35_members":hashes,"source_wrapper":wrapper,"actual_counts_not_density":True}
    if eligible.sum()<15:
        (out/"receipt.json").write_text(json.dumps(status,indent=2)+"\n");return
    names=fam[eligible];Y=log[:,eligible];v=np.array([scores[k] for k in names]);cls=np.where(v<=4,"low",np.where(v<=7,"medium","high"));groups={g:np.flatnonzero(cls==g) for g in np.unique(cls)}
    status["tolerance_group_counts"]={g:len(j) for g,j in groups.items()}
    if len(groups)<3 or min(map(len,groups.values()))<3:
        status["status"]="STOP_SCORE_GROUP_SUPPORT";(out/"receipt.json").write_text(json.dumps(status,indent=2)+"\n");return
    losses=[];by=[]
    for reg in regs:
        te=ag.region.eq(reg).to_numpy();tr=(~ag.region.eq(reg)&~ag.site.isin(ag.loc[te,"site"])).to_numpy()
        assert ag.loc[tr,"site"].nunique()>=70 and not set(ag.loc[tr,"site"])&set(ag.loc[te,"site"])
        a,b=ag.loc[tr],ag.loc[te];w=1/a.groupby("site_region_id").site_region_id.transform("size").to_numpy(float);w*=len(a)/w.sum()
        B=pred(a,b,Y[tr],BASE,w);F=pred(a,b,Y[tr],BASE+CHEM,w);inc=F-B
        shared=B+inc.mean(1)[:,None];grp=B.copy()
        for _,ix in groups.items():grp[:,ix]+=inc[:,ix].mean(1)[:,None]
        results={}
        for tag,p in [("base",B),("shared",shared),("score_group",grp),("family",F)]:
            E=(Y[te]-p)**2;ll=pd.DataFrame(E,columns=names).assign(site=b.site_region_id.to_numpy()).groupby("site").mean()
            results[tag]=float(ll.to_numpy().mean())
            for tax in names:by.append(dict(region=reg,family=tax,model=tag,loss=float(ll[tax].mean())))
        losses.append(dict(region=reg,**results))
    L=pd.DataFrame(losses);L.to_csv(out/"region_losses.csv",index=False);pd.DataFrame(by).to_csv(out/"family_region_losses.csv",index=False)
    pairs=[("base","shared"),("shared","score_group"),("score_group","family"),("base","family")]
    status["transfer"]={a+"_to_"+b:contrast(L,a,b) for a,b in pairs}
    # Descriptive cross-family score association with an order-preserving label null.
    # Same family slopes may covary. The label null preserves each source order,
    # unknown/multiorder and singleton groups are not shuffled.
    gr=collections.defaultdict(list)
    for j,k in enumerate(names):
        o=orders.get(k,{})
        gr[next(iter(o)) if len(o)==1 else "__singleton_"+k].append(j)
    exch=[np.array(a) for a in gr.values() if len(a)>1];status["exchangeable_families"]=sum(map(len,exch));status["exchangeable_orders"]=len(exch)
    if len(exch)>=3 and sum(map(len,exch))>=15:
        from scipy.stats import rankdata
        r=rankdata(alllog[eligible]);r-=r.mean();norm=np.linalg.norm(r)
        q=rankdata(v);q-=q.mean();qn=np.linalg.norm(q)
        assert norm>0 and qn>0
        obs=float(r@q/(norm*qn));rng=np.random.default_rng(SEED);null=[]
        for i in range(4999):
            z=q.copy()
            for a in exch:z[a]=rng.permutation(z[a])
            null.append(float(r@z/(norm*qn)))
        status["score_label_test"]={"spearman":obs,"two_sided_centered_p":float((1+np.sum(np.abs(np.array(null)-np.mean(null))>=abs(obs-np.mean(null))-1e-14))/5000),"null95":np.quantile(null,[.025,.975]).tolist()}
        pd.DataFrame({"rho":null}).to_csv(out/"score_label_null.csv",index=False)
    else:status["score_label_test"]={"status":"STOP_ORDER_SUPPORT"}
    status["status"]="COMPLETE";(out/"receipt.json").write_text(json.dumps(status,indent=2,allow_nan=False)+"\n");print(json.dumps(status,allow_nan=False))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--work",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.work,a.out)
