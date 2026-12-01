#!/usr/bin/env python3
"""Spatial reference-leader decomposition; not a temporal or treatment contrast."""
import argparse, hashlib, json, pathlib, sys
import numpy as np, pandas as pd
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261130_chempop_family_identity"))
import audit_identity as p
sys.path.insert(0,str(ROOT/"analysis/20261201_reference_rank"))
from rank_fit import rank_weights, arm_metrics, check

KEY=["site_region_id","site","region","year"]
EPS=1e-12

def fold(site):
    return int(hashlib.sha256(("winner-v1|"+str(site)).encode()).hexdigest()[:16],16)%5

def main(work,out):
    out.mkdir(parents=True,exist_ok=True)
    assert check()
    d,ag,M,raw,log,scores,orders,wrapper,hashes=p.load(work)
    assert (len(d),len(ag),ag.site_region_id.nunique())==(1152,700,279)
    labels=M.columns.to_numpy(str);named=labels!="__UNKNOWN_FAMILY_COUNT__"
    labels=labels[named];A=M.to_numpy(float)[:,named]
    assert np.isfinite(A).all() and (A>=0).all() and (A.sum(1)>0).all()
    P=A/A.sum(1,keepdims=True)
    np.testing.assert_allclose(P.max(1),d.top_share,atol=1e-12,rtol=0)
    np.testing.assert_allclose(A.max(1),d.top_count,atol=1e-10,rtol=0)
    np.testing.assert_allclose(M.sum(1),d.total,atol=1e-10,rtol=0)
    q=pd.concat([d[KEY].reset_index(drop=True),pd.DataFrame(P,columns=labels).add_prefix("p__")],axis=1)
    q=q.groupby(KEY,sort=True).mean().reset_index()
    assert q[KEY].equals(ag[KEY].reset_index(drop=True))
    regs=sorted(k for k,v in d.groupby("region").site_region_id.nunique().items() if v>=10)
    assert len(regs)==6
    good=ag.region.isin(regs)
    assert (int(good.sum()),ag.loc[good,"site_region_id"].nunique())==(695,274)
    chem=ag.loc[good,p.CHEM].astype(float)
    assert (chem.std(ddof=0)>0).all()
    score=((chem-chem.mean())/chem.std(ddof=0)).mean(axis=1)
    q["nutrient_score"]=np.nan;q.loc[good,"nutrient_score"]=score.to_numpy()
    compcols=["p__"+x for x in labels]
    ss=q.loc[good].groupby(["region","site"],sort=True)[compcols+["nutrient_score"]].mean().reset_index()
    assert len(ss)==274
    ss["fold"]=ss.site.map(fold)
    outcomes=[];support=[];refs=[]
    for reg in regs:
        s=ss[ss.region==reg].copy()
        for f in range(5):
            tar=s[s.fold==f];don=s[s.fold!=f].copy()
            if tar.empty: continue
            assert not set(tar.site)&set(don.site)
            assert len(don)>=8
            don["site_sort"]=don.site.astype(str)
            lo=don.sort_values(["nutrient_score","site_sort"],kind="stable").iloc[:len(don)//2]
            assert len(lo)>=4
            ix=np.flatnonzero((d.region.eq(reg)&d.site.isin(tar.site)).to_numpy())
            assert len(ix)>0
            support.append(dict(region=str(reg),fold=f,target_sites=len(tar),donor_sites=len(don),low_sites=len(lo),target_samples=len(ix)))
            for typ,D in [("low",lo),("all",don)]:
                v=D[compcols].mean().to_numpy(float)
                np.testing.assert_allclose(v.sum(),1.,atol=1e-10,rtol=0)
                w=rank_weights(v)
                leader=np.flatnonzero(w[0]>0)
                vord=np.sort(v)[::-1]
                refs.append(dict(region=str(reg),fold=f,reference=typ,n_sites=len(D),
                    leaders=";".join(labels[leader]),margin=float(vord[0]-vord[1]),top_share=float(vord[0])))
                for i in ix:
                    x=arm_metrics(A[i],w)
                    # arm_metrics calls original raw mass 'cover'; here it is a sample count.
                    y={"max_share":x["max_share"],"ref_share":x["leader_share"],"gap_share":x["gap_share"],
                       "leader_match":x["leader_match"],"max_count":x["max_cover"],
                       "ref_count":x["leader_cover"],"gap_count":x["gap_cover"]}
                    np.testing.assert_allclose(y["max_share"],y["ref_share"]+y["gap_share"],atol=1e-12,rtol=0)
                    np.testing.assert_allclose(y["max_count"],y["ref_count"]+y["gap_count"],atol=1e-9,rtol=0)
                    outcomes.append(dict(sample=int(i),reference=typ,**y))
    z=pd.DataFrame(outcomes)
    assert len(z)==2*int(d.region.isin(regs).sum()) and not z.duplicated(["sample","reference"]).any()
    results=[];years=[]
    for typ in ["low","all"]:
        a=z[z.reference==typ].sort_values("sample")
        a=pd.concat([d.iloc[a["sample"].to_numpy()][KEY].reset_index(drop=True),a.drop(columns=["sample","reference"]).reset_index(drop=True)],axis=1)
        a=a.groupby(KEY,sort=True).mean().reset_index()
        base=ag.loc[good].reset_index(drop=True)
        assert a[KEY].equals(base[KEY])
        np.testing.assert_allclose(a.max_share,base.top_share,atol=1e-12,rtol=0)
        np.testing.assert_allclose(a.max_count,base.top_count,atol=1e-9,rtol=0)
        full=pd.concat([base,a.drop(columns=KEY)],axis=1)
        names=["max_share","ref_share","gap_share","leader_match","max_count","ref_count","gap_count"]
        fit={k:p.prev.regression(full,k) for k in names}
        np.testing.assert_allclose(fit["max_share"]["beta"],fit["ref_share"]["beta"]+fit["gap_share"]["beta"],atol=1e-9,rtol=0)
        np.testing.assert_allclose(fit["max_count"]["beta"],fit["ref_count"]["beta"]+fit["gap_count"]["beta"],atol=1e-7,rtol=0)
        # Obtain the exact two-sided normal p values from the reported cluster intervals.
        from scipy.stats import norm
        prim=["ref_share","gap_share"]
        pp=[]
        for k in prim:
            r=fit[k];se=(r["hi"]-r["lo"])/(2*norm.ppf(.975))
            assert se>0
            pp.append(float(2*norm.sf(abs(r["beta"]/se))))
        adj=multipletests(pp,method="holm")[1]
        for k in names:
            r=dict(reference=typ,endpoint=k,**{h:float(fit[k][h]) for h in ["beta","lo","hi"]})
            if k in prim:r.update(p=pp[prim.index(k)],holm_p=float(adj[prim.index(k)]))
            loo=[]
            for reg in regs:
                sub=full[full.region!=reg].reset_index(drop=True)
                try:
                    b=p.prev.regression(sub,k)["beta"]
                    loo.append(dict(region_omitted=reg,beta=float(b)))
                except (AssertionError,ValueError,np.linalg.LinAlgError) as exc:
                    loo.append(dict(region_omitted=reg,status="STOP_RANK_OR_SUPPORT"))
            r["leave_region_out"]=loo
            results.append(r)
        for reg in regs:
            v=full[full.region==reg]
            if v.site_region_id.nunique()<20: continue
            for k in prim:
                try:
                    r=p.prev.regression(v.reset_index(drop=True),k)
                    years.append(dict(reference=typ,region=reg,endpoint=k,beta=float(r["beta"]),n_sites=int(v.site_region_id.nunique())))
                except (AssertionError,ValueError,np.linalg.LinAlgError):
                    years.append(dict(reference=typ,region=reg,endpoint=k,status="STOP_RANK_OR_SUPPORT"))
    primary=[r for r in results if r["reference"]=="low" and r["endpoint"] in ["ref_share","gap_share"]]
    joint=all(r["holm_p"]<.05 and r["beta"]*(-1 if r["endpoint"]=="ref_share" else 1)>0 for r in primary)
    pd.DataFrame(support).to_csv(out/"support.csv",index=False)
    pd.DataFrame(refs).to_csv(out/"references.csv",index=False)
    receipt=dict(status="COMPLETE",source_wrapper=wrapper,source_35_members=hashes,prior14_replay=True,
                 sample_count=len(d),analysis_samples=int(d.region.isin(regs).sum()),siteyears=695,sites=274,
                 named_labels=len(labels),joint_primary_pass=bool(joint),results=results,region_points=years,
                 limits=["spatial contemporaneous donor references, not pretreatment","conditional reference uncertainty","not a new source replication","no density, biomass or causal wastewater"])
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print("SUPPORT",json.dumps(support),flush=True)
    print("REFERENCES",json.dumps(refs),flush=True)
    print("RESULTS",json.dumps(results,allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE joint_primary_pass",joint,flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
