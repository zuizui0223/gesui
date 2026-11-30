#!/usr/bin/env python3
"""Source-replayed native-label winner prediction, regional donor calibration."""
import argparse,hashlib,json,pathlib,sys
import numpy as np,pandas as pd
from scipy.special import logsumexp
from scipy.stats import rankdata
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261130_chempop_family_identity"))
import audit_identity as p
def balanced_weights(df):
    w=1/df.groupby("site_region_id").site_region_id.transform("size").to_numpy(float)
    return w/w.sum()
def softlog(z):return z-logsumexp(z,axis=1,keepdims=True)
def loss(Y,R,Z):
    # R is actual nonnegative raw site-year mean reported counts, Y log-count.
    assert (R.sum(1)>0).all()
    true=R==R.max(1,keepdims=True);T=true/true.sum(1,keepdims=True)
    lp=softlog(Z);ranks=np.array([rankdata(-x,method="average") for x in Z])
    predicted=Z==Z.max(1,keepdims=True);P=predicted/predicted.sum(1,keepdims=True)
    return {"winner_nll":-(T*lp).sum(1),"top1":(T*P).sum(1),"mrr":(T/ranks).sum(1),
            "composition_ce":-((R/R.sum(1,keepdims=True))*lp).sum(1),
            "logcount_mse":np.mean((Y-Z)**2,axis=1)}
def fold(site):return int(hashlib.sha256(("winner-v1|"+str(site)).encode()).hexdigest()[:16],16)%5
def main(work,out):
    out.mkdir(parents=True,exist_ok=True)
    d,ag,M,raw,log,scores,orders,wrapper,hashes=p.load(work)
    assert (len(d),len(ag),ag.site_region_id.nunique())==(1152,700,279)
    fam=M.columns.to_numpy(str);regs=sorted(k for k,v in d.groupby("region").site_region_id.nunique().items() if v>=10)
    assert len(regs)==6
    inc=(M>0).astype(int).join(d[["region","site_region_id"]]).groupby(["region","site_region_id"]).max().groupby(level=0).sum().reindex(regs)
    sel=np.array([(k in scores and (inc[k]>=5).sum()>=4 and inc[k].sum()>=20) for k in fam])
    names=fam[sel];assert len(names)==50
    score=np.array([scores[k] for k in names]);cls=np.where(score<=4,0,np.where(score<=7,1,2));assert np.bincount(cls).tolist()==[15,20,15]
    Y=log[:,sel];R=raw[:,sel]
    named=fam!="__UNKNOWN_FAMILY_COUNT__";assert named.sum()==len(fam)-1
    fullmax=raw[:,named].max(1)
    cover=(R.max(1)==fullmax)&(R.max(1)>0)
    positive=R.sum(1)>0
    use=ag.region.isin(regs).to_numpy()&positive
    eligibility={"all_siteyears":len(ag),"all_sites":ag.site_region_id.nunique(),"evaluated_siteyears":int(use.sum()),"evaluated_sites":int(ag.loc[use,"site_region_id"].nunique()),"excluded_no_eligible_counts":int((ag.region.isin(regs).to_numpy()&~positive).sum()),"full_named_max_covered_fraction":float(cover[use].mean())}
    # Freeze all eligible site-years in evaluated regions; regional donor calibration
    # uses only disjoint physical sites and never held-fold responses.
    rows=[];support=[];global_loss=[];qa=0.;base_train_fold_qa=[]
    for reg in regs:
        re=ag.region.eq(reg).to_numpy()
        te=np.flatnonzero(re&positive)
        tr=np.flatnonzero(~re&~ag.site.isin(ag.loc[re,"site"]).to_numpy())
        train=ag.iloc[tr];test=ag.iloc[te]
        assert train.site.nunique()>=70 and not set(train.site)&set(test.site)
        w=balanced_weights(train)*len(train)
        B=p.pred(train,test,Y[tr],p.BASE,w);F=p.pred(train,test,Y[tr],p.BASE+p.CHEM,w)
        I=F-B;G=np.empty_like(I)
        for g in range(3):
            ix=cls==g;G[:,ix]=I[:,ix].mean(1,keepdims=True)
        fds=np.array([fold(s) for s in test.site])
        for j in range(5):
            tar=fds==j;don=~tar
            if not tar.any():continue
            ntest=test.loc[tar,"site"].nunique();ndon=test.loc[don,"site"].nunique()
            support.append({"region":reg,"fold":j,"train_sites":int(train.site.nunique()),"donor_sites":int(ndon),"target_sites":int(ntest),"target_siteyears":int(tar.sum())})
            if ndon<8:raise RuntimeError("STOP_DONOR_SUPPORT")
            assert not set(test.loc[don,"site"])&set(test.loc[tar,"site"])
            wd=balanced_weights(test.loc[don])
            off=wd@(Y[te[don]]-B[don])
            local=B[tar]+off
            gc=G[tar]-wd@G[don];ic=I[tar]-wd@I[don]
            common=I.mean(1,keepdims=True)
            shared=local+common[tar]-wd@common[don]
            qa=max(qa,float(np.max(np.abs(softlog(shared)-softlog(local)))))
            assert qa<1e-10
            predictions={"remote":B[tar],"local":local,"local_group":local+gc,"local_identity":local+ic,"remote_group":B[tar]+G[tar],"remote_identity":F[tar]}
            for model,Z in predictions.items():
                val=loss(Y[te[tar]],R[te[tar]],Z)
                for k,site in enumerate(test.loc[tar,"site_region_id"]):
                    rows.append({"region":reg,"site":site,"model":model,**{m:float(v[k]) for m,v in val.items()}})
    df=pd.DataFrame(rows)
    assert len(df)==6*int(use.sum()) and not df.isna().any().any()
    region=df.groupby(["region","site","model"]).mean(numeric_only=True).groupby(["region","model"]).mean().reset_index()
    region.to_csv(out/"regional_losses.csv",index=False)
    pd.DataFrame(support).to_csv(out/"support.csv",index=False)
    # All uncertainty conditional on fixed fitted predictions; region bootstrap.
    rng=np.random.default_rng(20261201);ind=rng.integers(0,len(regs),(9999,len(regs)))
    transitions=[("remote","local"),("local","local_group"),("local_group","local_identity"),("remote","remote_group"),("remote_group","remote_identity")]
    results=[]
    for metric in ["winner_nll","mrr","top1","composition_ce","logcount_mse"]:
        tab=region.pivot(index="region",columns="model",values=metric).reindex(regs)
        for a,b in transitions:
            x=tab[a].to_numpy();y=tab[b].to_numpy()
            if metric in ("top1","mrr"):x,y=-x,-y
            delta=x-y
            bv=delta[ind].mean(1)
            row={"metric":metric,"base":a,"alternative":b,"improvement":float(delta.mean()),"ci95":np.quantile(bv,[.025,.975]).tolist(),"ci98_333":np.quantile(bv,[1/120,119/120]).tolist(),"positive_regions":int((delta>0).sum()),"loo":[float(np.delete(delta,j).mean()) for j in range(len(delta))]}
            if metric not in ("top1","mrr"):
                row["relative_gain_pct"]=float(100*delta.mean()/x.mean())
                row["relative_gain95"]=np.quantile(100*bv/x[ind].mean(1),[.025,.975]).tolist()
            if metric=="winner_nll" and (a,b) in transitions[:3]:
                row["primary_pass"]=bool(row["ci98_333"][0]>0 and min(row["loo"])>0)
            results.append(row)
    info={"status":"COMPLETE","source_wrapper":wrapper,"source_35_members":hashes,"prior14_replay":True,"eligible":eligibility,"prior_50_labels":len(names),"shared_increment_softmax_error":qa,"region_model_means":region.groupby("model").mean(numeric_only=True).to_dict(orient="index"),"results":results,"limits":["winner restricted to 50 recurring scored native labels","donor calibration not a measured local available species pool","posthoc source support","no causal nutrients, density or field replication","fixed-loss region bootstrap"]}
    (out/"receipt.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
    print("WINNER_SUPPORT",json.dumps(eligibility),flush=True)
    print("MEANS",json.dumps(info["region_model_means"]),flush=True)
    for z in results:print(json.dumps(z,separators=(",",":")),flush=True)
    print("FINAL_STATUS",info["status"],"SHARED_QA",qa,flush=True)
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("--work",type=pathlib.Path,required=True);a.add_argument("--out",type=pathlib.Path,required=True);q=a.parse_args();main(q.work,q.out)
