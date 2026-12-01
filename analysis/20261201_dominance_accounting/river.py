#!/usr/bin/env python3
"""Conditional spatial accounting; constructed donor reference, not historical control."""
import argparse,hashlib,json,pathlib,sys
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261130_chempop_family_identity"))
import audit_identity as p
sys.path.insert(0,str(ROOT/"analysis/20261201_reference_rank"))
from rank_fit import rank_weights
from experiments import midpoint,selftest
KEY=["site_region_id","site","region","year"]

def fold(site):
    return int(hashlib.sha256(("winner-v1|"+str(site)).encode()).hexdigest()[:16],16)%5

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);assert selftest()
    d,ag,M,raw,log,scores,orders,wrapper,hashes=p.load(work)
    assert (len(d),len(ag),ag.site_region_id.nunique())==(1152,700,279)
    mask=M.columns.to_numpy(str)!="__UNKNOWN_FAMILY_COUNT__"
    labels=M.columns.to_numpy(str)[mask];A=M.to_numpy(float)[:,mask]
    T=A.sum(1);assert (T>0).all()
    P=A/T[:,None]
    np.testing.assert_allclose(P.max(1),d.top_share,atol=1e-12,rtol=0)
    np.testing.assert_allclose(A.max(1),d.top_count,atol=1e-10,rtol=0)
    np.testing.assert_allclose(M.sum(1),d.total,atol=1e-10,rtol=0)
    pc=["p__"+k for k in labels];rc=["r__"+k for k in labels]
    q=pd.concat([d[KEY].reset_index(drop=True),pd.DataFrame(P,columns=pc),pd.DataFrame(A,columns=rc)],axis=1)
    q=q.groupby(KEY,sort=True).mean().reset_index()
    assert q[KEY].equals(ag[KEY].reset_index(drop=True))
    regs=sorted(k for k,v in d.groupby("region").site_region_id.nunique().items() if v>=10)
    assert len(regs)==6
    good=ag.region.isin(regs)
    assert (int(good.sum()),ag.loc[good,"site_region_id"].nunique())==(695,274)
    chem=ag.loc[good,p.CHEM].astype(float);assert (chem.std(ddof=0)>0).all()
    q["nutrient_score"]=np.nan;q.loc[good,"nutrient_score"]=((chem-chem.mean())/chem.std(ddof=0)).mean(1).to_numpy()
    ss=q.loc[good].groupby(["region","site"],sort=True)[pc+rc+["nutrient_score"]].mean().reset_index()
    assert len(ss)==274;ss["fold"]=ss.site.map(fold)
    rows=[];support=[];refrows=[]
    for reg in regs:
        s=ss[ss.region==reg].copy()
        for f in range(5):
            tar=s[s.fold==f];don=s[s.fold!=f].copy()
            if tar.empty:continue
            assert len(don)>=8 and not set(tar.site)&set(don.site)
            don["site_sort"]=don.site.astype(str)
            lo=don.sort_values(["nutrient_score","site_sort"],kind="stable").iloc[:len(don)//2]
            assert len(lo)>=4
            idx=np.flatnonzero((d.region.eq(reg)&d.site.isin(tar.site)).to_numpy())
            assert len(idx)>0
            support.append(dict(region=reg,fold=f,donor_sites=len(don),low_sites=len(lo),target_sites=len(tar),target_samples=len(idx)))
            for typ,D in [("low",lo),("all",don)]:
                v=D[pc].mean().to_numpy(float);u=D[rc].mean().to_numpy(float)
                np.testing.assert_allclose(v.sum(),1,atol=1e-10,rtol=0)
                w=rank_weights(v)[0];t0=float(u.sum());assert t0>0
                leaders=";".join(labels[w>0])
                for baseline,l0 in [("composition",t0*float(v@w)),("count",float(u@w))]:
                    refrows.append(dict(region=reg,fold=f,reference=typ,baseline=baseline,leaders=leaders,reference_share=l0/t0,reference_total=t0))
                    for i in idx:
                        t1=float(T[i]);l1=float(A[i]@w);m1=float(A[i].max())
                        a,b=midpoint(l0,t0,l1,t1)
                        g=(m1-l1)/t1
                        r=dict(reference_baseline=l0/t0,reference_focal=a,reference_remainder=b,
                               gap_share=g,ref_share=l1/t1,max_share=m1/t1,
                               named_total=t1,ref_count=l1,max_count=m1,gap_count=m1-l1,
                               ref_rest=t1-l1,max_rest=t1-m1)
                        np.testing.assert_allclose(r["max_share"],r["reference_baseline"]+a+b+g,atol=2e-12,rtol=0)
                        rows.append(dict(sample=int(i),reference=typ,baseline=baseline,**r))
    z=pd.DataFrame(rows)
    assert len(z)==4*int(d.region.isin(regs).sum()) and not z.duplicated(["sample","reference","baseline"]).any()
    old={"low":(.03413847644584594,-.01641768358979026,.0505561600356362,142.96320466668064,22.53376120917403,120.42944345750652),
         "all":(.03413847644584594,.007187371205372433,.02695110524047352,142.96320466668064,73.146459001097,69.81674566558367)}
    results=[]
    for (typ,baseline),g in z.groupby(["reference","baseline"],sort=True):
        g=g.sort_values("sample")
        a=pd.concat([d.iloc[g["sample"].to_numpy()][KEY].reset_index(drop=True),g.drop(columns=["sample","reference","baseline"]).reset_index(drop=True)],axis=1).groupby(KEY,sort=True).mean().reset_index()
        base=ag.loc[good].reset_index(drop=True);assert a[KEY].equals(base[KEY])
        np.testing.assert_allclose(a.max_share,base.top_share,atol=1e-12,rtol=0)
        np.testing.assert_allclose(a.max_count,base.top_count,atol=1e-9,rtol=0)
        full=pd.concat([base,a.drop(columns=KEY)],axis=1)
        # p.prev.regression also checks independent least squares for the same fit.
        names=list(a.drop(columns=KEY))
        fit={k:p.prev.regression(full,k) for k in names}
        b=lambda k:float(fit[k]["beta"])
        np.testing.assert_allclose([b(k) for k in ["max_share","ref_share","gap_share","max_count","ref_count","gap_count"]],old[typ],atol=1e-7,rtol=0)
        np.testing.assert_allclose(b("max_share"),sum(b(k) for k in ["reference_baseline","reference_focal","reference_remainder","gap_share"]),atol=1e-9,rtol=0)
        np.testing.assert_allclose(b("named_total"),b("ref_count")+b("ref_rest"),atol=1e-7,rtol=0)
        np.testing.assert_allclose(b("named_total"),b("max_count")+b("max_rest"),atol=1e-7,rtol=0)
        for k in names:results.append(dict(reference=typ,baseline=baseline,endpoint=k,**{h:float(fit[k][h]) for h in ["beta","lo","hi"]}))
    pd.DataFrame(results).to_csv(out/"river_results.csv",index=False)
    pd.DataFrame(support).to_csv(out/"support.csv",index=False)
    pd.DataFrame(refrows).to_csv(out/"reference_summary.csv",index=False)
    r=dict(status="COMPLETE_CONDITIONAL_ACCOUNTING",siteyears=695,sites=274,prior14_replay=True,source_wrapper=wrapper,source_35_members=hashes,results=results,
           limitations=["synthetic regional reference","conditional intervals","raw named counts not biomass or density","no causal wastewater or longitudinal replacement"])
    (out/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("RIVER",json.dumps(results,allow_nan=False),flush=True)
    print("FINAL_STATUS",r["status"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
