#!/usr/bin/env python3
"""Exact native-label gap partition by BMWP score. No causal nutrient trait claim."""
import argparse,hashlib,json,pathlib,sys
import numpy as np,pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261130_chempop_family_identity"))
import audit_identity as p
sys.path.insert(0,str(ROOT/"analysis/20261201_reference_rank"))
from rank_fit import rank_weights,check
KEY=["site_region_id","site","region","year"]
CLASSES=["lower","equal","higher","unknown"]

def fold(site):return int(hashlib.sha256(("winner-v1|"+str(site)).encode()).hexdigest()[:16],16)%5

def partition(a,w,score):
    a=np.asarray(a,float); w=np.asarray(w,float); score=np.asarray(score,float)
    total=a.sum(); mx=a.max()
    assert total>0 and w.min()>=0
    np.testing.assert_allclose(w.sum(),1.,atol=1e-12)
    i=np.flatnonzero(a==mx); j=np.flatnonzero(w>0)
    g=(mx-a[j])/total
    W=np.broadcast_to(w[j][None,:]/len(i),(len(i),len(j)))
    diff=score[i,None]-score[None,j]
    mass=W*g[None,:]
    known=np.isfinite(diff)
    cats=[known&(diff<0),known&(diff==0),known&(diff>0),~known]
    ans={k:float(mass[m].sum()) for k,m in zip(CLASSES,cats)}
    gap=(mx-a@w)/total
    np.testing.assert_allclose(sum(ans.values()),gap,atol=1e-12,rtol=0)
    np.testing.assert_allclose(sum(W[m].sum() for m in cats),1.,atol=1e-12)
    np.testing.assert_allclose(sum(ans.values()),sum(w[k]*(mx-a[k])/total for k in j),atol=1e-12)
    ans.update(max_share=float(mx/total),ref_share=float(a@w/total),gap_share=float(gap),
               score_diff=float((W*diff).sum()) if known.all() else np.nan,
               scored=float(known.all()),winner_scored=float(np.isfinite(score[i]).all()),
               reference_scored=float(np.isfinite(score[j]).all()))
    ans["signed_gap"]=ans["lower"]-ans["higher"]
    ans["signed_unknown_as_lower"]=ans["signed_gap"]+ans["unknown"]
    ans["signed_unknown_as_higher"]=ans["signed_gap"]-ans["unknown"]
    return ans

def selftest():
    assert check()
    a=np.array([4.,8.,8.,0.]); w=np.array([.5,0,0,.5]); s=np.array([8.,3.,9.,np.nan])
    z=partition(a,w,s)
    np.testing.assert_allclose([z[k] for k in CLASSES],[.05,0,.05,.20],atol=1e-12)
    assert not z["scored"]
    z=partition([2,4],[1,0],[7,3])
    np.testing.assert_allclose([z["lower"],z["score_diff"]],[1/3,-4],atol=1e-12)
    return True

def result(d,k):
    r=p.prev.regression(d,k)
    se=(r["hi"]-r["lo"])/(2*norm.ppf(.975))
    # An identically zero response is an exact zero rather than a t test.
    if se<=1e-14:
        return dict(endpoint=k,beta=float(r["beta"]),lo=float(r["lo"]),hi=float(r["hi"]),p=1. if abs(r["beta"])<=1e-14 else None)
    return dict(endpoint=k,beta=float(r["beta"]),lo=float(r["lo"]),hi=float(r["hi"]),p=float(2*norm.sf(abs(r["beta"]/se))))

def main(work,out):
    out.mkdir(parents=True,exist_ok=True);assert selftest()
    d,ag,M,raw,log,scores,orders,wrapper,hashes=p.load(work)
    assert (len(d),len(ag),ag.site_region_id.nunique())==(1152,700,279)
    names=M.columns.to_numpy(str);mask=names!="__UNKNOWN_FAMILY_COUNT__";names=names[mask]
    A=M.to_numpy(float)[:,mask];T=A.sum(1);assert (T>0).all()
    P=A/T[:,None];score=np.array([float(scores[k]) if k in scores else np.nan for k in names])
    assert np.isfinite(score).any()
    np.testing.assert_allclose(P.max(1),d.top_share,atol=1e-12,rtol=0)
    np.testing.assert_allclose(M.sum(1),d.total,atol=1e-10,rtol=0)
    pc=["p__"+k for k in names]
    q=pd.concat([d[KEY].reset_index(drop=True),pd.DataFrame(P,columns=pc)],axis=1).groupby(KEY,sort=True).mean().reset_index()
    assert q[KEY].equals(ag[KEY].reset_index(drop=True))
    regs=sorted(k for k,v in d.groupby("region").site_region_id.nunique().items() if v>=10)
    assert len(regs)==6
    good=ag.region.isin(regs);assert (int(good.sum()),ag.loc[good,"site_region_id"].nunique())==(695,274)
    chem=ag.loc[good,p.CHEM].astype(float);assert (chem.std(ddof=0)>0).all()
    q["nutrient_score"]=np.nan
    q.loc[good,"nutrient_score"]=((chem-chem.mean())/chem.std(ddof=0)).mean(1).to_numpy()
    ss=q.loc[good].groupby(["region","site"],sort=True)[pc+["nutrient_score"]].mean().reset_index()
    assert len(ss)==274;ss["fold"]=ss.site.map(fold)
    rows=[];refs=[]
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
            for typ,D in [("low",lo),("all",don)]:
                v=D[pc].mean().to_numpy(float)
                np.testing.assert_allclose(v.sum(),1,atol=1e-10,rtol=0)
                w=rank_weights(v)[0]
                refs.append(dict(region=reg,fold=f,reference=typ,leader=";".join(names[w>0]),n_sites=len(D),scored=bool(np.isfinite(score[w>0]).all())))
                for i in idx:rows.append(dict(sample=int(i),reference=typ,**partition(A[i],w,score)))
    z=pd.DataFrame(rows);assert len(z)==2*int(d.region.isin(regs).sum()) and not z.duplicated(["sample","reference"]).any()
    old={"low":(.03413847644584594,-.01641768358979026,.0505561600356362),"all":(.03413847644584594,.007187371205372433,.02695110524047352)}
    results=[];coverage=[];regions=[];decisions={}
    for typ,g in z.groupby("reference",sort=True):
        g=g.sort_values("sample")
        a=pd.concat([d.iloc[g["sample"].to_numpy()][KEY].reset_index(drop=True),g.drop(columns=["sample","reference"]).reset_index(drop=True)],axis=1)
        sy=a.groupby(KEY,sort=True).mean().reset_index()
        base=ag.loc[good].reset_index(drop=True);assert sy[KEY].equals(base[KEY])
        np.testing.assert_allclose(sy.max_share,base.top_share,atol=1e-12,rtol=0)
        full=pd.concat([base,sy.drop(columns=KEY)],axis=1)
        site=sy.groupby("site_region_id").mean(numeric_only=True)
        gapcov=float(1-site.unknown.mean()/site.gap_share.mean());scov=float(site.scored.mean())
        complete=full[full.score_diff.notna()].reset_index(drop=True)
        cc=complete.groupby("region").site_region_id.nunique()
        gate1=gapcov>=.8 and sum(full.groupby("region").site_region_id.nunique()>=10)>=4
        gate2=scov>=.8 and complete.site_region_id.nunique()>=100 and sum(cc>=10)>=4
        coverage.append(dict(reference=typ,gap_mass_coverage=gapcov,site_equal_sample_coverage=scov,
            winner_scored=float(site.winner_scored.mean()),reference_scored=float(site.reference_scored.mean()),
            score_sites=int(complete.site_region_id.nunique()),score_siteyears=len(complete),gate_gap=bool(gate1),gate_score=bool(gate2)))
        for reg,r in sy.groupby("region"):
            m=r.groupby("site_region_id").mean(numeric_only=True)
            regions.append(dict(reference=typ,region=reg,sites=len(m),gap=float(m.gap_share.mean()),
                unknown=float(m.unknown.mean()),sample_coverage=float(m.scored.mean())))
        keys=["max_share","ref_share","gap_share"]+CLASSES+["signed_gap","signed_unknown_as_lower","signed_unknown_as_higher","scored"]
        fit={k:result(full,k) for k in keys}
        np.testing.assert_allclose([fit[k]["beta"] for k in keys[:3]],old[typ],atol=1e-8,rtol=0)
        np.testing.assert_allclose(fit["gap_share"]["beta"],sum(fit[k]["beta"] for k in CLASSES),atol=1e-9,rtol=0)
        np.testing.assert_allclose(fit["signed_gap"]["beta"],fit["lower"]["beta"]-fit["higher"]["beta"],atol=1e-9,rtol=0)
        for k in keys:
            r=fit[k];r.update(reference=typ,support="all")
            if k in ["signed_gap","gap_share"]:
                loo=[]
                for reg in regs:
                    try:loo.append(dict(region_omitted=reg,beta=result(full[full.region!=reg].reset_index(drop=True),k)["beta"]))
                    except (AssertionError,ValueError,np.linalg.LinAlgError):loo.append(dict(region_omitted=reg,status="STOP_RANK"))
                r["leave_region_out"]=loo
            results.append(r)
        rr=None
        if gate2:
            try:
                for k in ["score_diff","gap_share","max_share","signed_gap"]:
                    r=result(complete,k);r.update(reference=typ,support="fully_scored_siteyear")
                    results.append(r)
                    if k=="score_diff":rr=r
            except (AssertionError,ValueError,np.linalg.LinAlgError):
                gate2=False;coverage[-1]["gate_score"]=False
        tests=[fit["signed_gap"]["p"] if gate1 else 1.,rr["p"] if gate2 and rr is not None else 1.]
        adj=multipletests(tests,method="holm")[1]
        fit["signed_gap"]["holm_p"]=float(adj[0])
        if rr is not None:rr["holm_p"]=float(adj[1])
        decisions[typ]=dict(gap_gate=bool(gate1),score_gate=bool(gate2),joint=bool(gate1 and gate2 and rr is not None and all(adj<.05) and fit["signed_gap"]["beta"]>0 and rr["beta"]<0))
    pd.DataFrame(results).to_csv(out/"results.csv",index=False)
    pd.DataFrame(refs).to_csv(out/"reference_summary.csv",index=False)
    pd.DataFrame(regions).to_csv(out/"region_coverage.csv",index=False)
    r=dict(status="COMPLETE",prior14_replay=True,source_wrapper=wrapper,source_35_members=hashes,
           coverage=coverage,decisions=decisions,results=results,region_coverage=regions,
           limits=["conditional reference","BMWP not nutrient-specific tolerance","score missingness","no causal sewage or temporal transition"])
    (out/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("TOLERANCE",json.dumps({k:r[k] for k in ["coverage","decisions","results","region_coverage"]},allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
