#!/usr/bin/env python3
"""Separate plot-level compensation vs published consumer stability, not an annual trophic test."""
import collections as C,csv,hashlib,io,json,math,pathlib,sys,urllib.request
import numpy as np
PINS={"plant":(63675693,103719,"c064bf1edd81efa65b1548209b9b746b","c5c00bd2ab26687242b81bb323cccda679bb3ae476bb9a5d4c0dfd9a8fe7a229",["year","plot","species","dry_weight"],3053),
"summary":(63675690,35308,"828b0d5898e62426692df121bac14e9f","6a33629ea89da8052dc8ba03a2b5aa647870debe46065efe0c336e1efa52292b",["plot","block","remove","method","rawANPPstability","rawMultitrophicStability","rawHerStability","rawPreStability","PlantSPstability","HerSPstability","PreSPstability","PlantRichness","HerbivorRichness","PredatorRichness","PlantAsynchrony","HerbivorAsynchrony","PredatorAsynchrony","PlantFDis","PlantCWM.PCoA1","PlantCWM.PCoA2","HerFDis","HerCWM.PCoA1","HerCWM.PCoA2","PreFDis","PreCWM.PCoA1","PreCWM.PCoA2"],128)}
YEARS=(2017,2018,2019)
def need(ok,msg):
    if not ok:raise ValueError(msg)
def read(k):
    i,n,md,sha,h,num=PINS[k]
    url=f"https://ndownloader.figshare.com/files/{i}"
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"academic source replay/1.0","Accept-Encoding":"identity"}),timeout=90) as r:b=r.read(n+1)
    need(len(b)==n and hashlib.md5(b).hexdigest()==md and hashlib.sha256(b).hexdigest()==sha,"pinned source mismatch")
    rd=csv.DictReader(io.StringIO(b.decode("utf-8-sig")));need(rd.fieldnames==h,"literal source header")
    rows=list(rd);need(len(rows)==num,"literal source row count");return rows
def key(s):
    need(s and s==s.strip(),"invalid native key");return s
def number(s):
    try:x=float(s)
    except (ValueError,TypeError):return float("nan")
    return x if math.isfinite(x) else float("nan")
def cancellation(a):
    d=np.diff(a,axis=0);amp=np.abs(d).sum();net=np.abs(d.sum(1)).sum()
    m=2*np.minimum(np.maximum(d,0).sum(1),np.maximum(-d,0).sum(1)).sum()
    need(abs(amp-net-m)<1e-10*max(1.,amp),"signed compensation identity")
    return (m/amp if amp>0 else 0.),amp
def build():
    raw=read("plant");summary=read("summary")
    plots={}
    for r in summary:
        p=key(r["plot"]);need(p not in plots,"duplicate summary plot");plots[p]=r
    groups=C.defaultdict(dict)
    for r in raw:
        p=key(r["plot"]);y=int(r["year"]);s=key(r["species"]);v=number(r["dry_weight"])
        need(p in plots and y in YEARS and math.isfinite(v) and v>=0,"invalid annual biomass row")
        need(s not in groups[p,y],"duplicate plot-year-species biomass")
        groups[p,y][s]=v
    need(set(groups)=={(p,y) for p in plots for y in YEARS},"complete 128x3 harvest support")
    blocks=sorted({key(r["block"]) for r in summary})
    treatments=sorted({(key(r["remove"]),key(r["method"])) for r in summary})
    need(len(blocks)==4 and len(treatments)==32,"original block-treatment support")
    need(C.Counter((r["block"],r["remove"],r["method"]) for r in summary)==C.Counter({(b,*t):1 for b in blocks for t in treatments}),"not one plot per block-treatment")
    records=[];audit=[];nzero=0;common_cov=[]
    for p,r in sorted(plots.items()):
        labels=sorted(set().union(*(groups[p,y] for y in YEARS)))
        # Original paper explicitly reports all above-ground plant material in one
        # quadrat annually, sorted and weighed by species. Zero is the *sampled*
        # quadrat mass when a label is absent; not plot-level extirpation.
        a=np.array([[groups[p,y].get(s,0.) for s in labels] for y in YEARS]);nzero+=sum(s not in groups[p,y] for y in YEARS for s in labels)
        tot=a.sum(1);need(min(tot)>0,"nonpositive complete harvest total")
        sd=np.std(tot,ddof=1);need(sd>0,"zero annual variation")
        stab=tot.mean()/sd;asyn=1-sd**2/np.std(a,axis=0,ddof=1).sum()**2
        richness=(a>0).sum(1).mean()
        ref=np.array([number(r[k]) for k in ("rawANPPstability","PlantAsynchrony","PlantRichness")])
        val=np.array([stab,asyn,richness])
        # Richness and plant stability are separate source-semantic replays.
        audit.append((val,ref))
        q,amp=cancellation(a)
        common=set.intersection(*(set(groups[p,y]) for y in YEARS));m=np.array([s in common for s in labels])
        cov=float(np.min(a[:,m].sum(1)/tot));common_cov.append(cov)
        cq,ca=cancellation(a[:,m]) if m.any() else (0.,0.)
        records.append({"plot":p,"block":r["block"],"treatment":treatments.index((r["remove"],r["method"])),"q":q,"cq":cq,"common_coverage":cov,"common_labels":int(m.sum()),"common_amp":ca,"amp":amp,"mean":float(tot.mean()),"stab":float(stab),"asyn":float(asyn),"richness":float(richness),"herb":number(r["rawHerStability"]),"pred":number(r["rawPreStability"])})
    A=np.stack([x for x,y in audit]);R=np.stack([y for x,y in audit]);names=["rawANPPstability","PlantAsynchrony","PlantRichness"]
    ok=np.isfinite(R)
    err=np.abs(A-R)/np.maximum(1.,abs(R))
    replay={n:{"finite":int(ok[:,i].sum()),"max_scaled_abs_error":float(np.max(err[ok[:,i],i])) if ok[:,i].any() else None,"matched_1e_5":int(np.sum(ok[:,i]&(err[:,i]<=1e-5)))} for i,n in enumerate(names)}
    info={"plant_rows":len(raw),"plots":len(plots),"plot_years":len(groups),"blocks":blocks,"treatment_combinations":len(treatments),"sampled_quadrat_implicit_zeros":nzero,"replay":replay,"common_label_coverage_min_median_max":np.quantile(common_cov,[0,.5,1]).tolist()}
    # Do not interpret offsets if source semantics fail. The raw author stability
    # and asynchrony must both replay; richness is an additional diagnostic.
    passed=all(replay[n]["matched_1e_5"]==128 for n in names[:2])
    return records,info,passed
def stats(rows,metric):
    x=np.array([r[metric] for r in rows]);return {"mean":float(x.mean()),"median":float(np.median(x)),"range":[float(x.min()),float(x.max())],"n_positive":int((x>1e-12).sum())}
def fit(rows,target,common=False):
    rows=[r for r in rows if math.isfinite(r[target]) and r[target]>0 and (not common or (r["common_coverage"]>=.7 and r["common_labels"]>=2 and r["common_amp"]>0))]
    blocks=sorted(set(r["block"] for r in rows));counts=C.Counter(r["block"] for r in rows)
    sup={"plots":len(rows),"blocks":dict(counts),"treatments":len(set(r["treatment"] for r in rows))}
    if len(rows)<64 or len(blocks)!=4 or min(counts.values())<10 or sup["treatments"]<16:return {"status":"SUPPORT_HOLD","support":sup}
    X=np.array([[math.log(r["mean"]),math.log(r["stab"]),r["asyn"],r["richness"],r["cq" if common else "q"]] for r in rows])
    T=np.array([r["treatment"] for r in rows]);S=np.array([r["block"] for r in rows]);Y=np.log(np.array([r[target] for r in rows]))
    pred=np.full((len(rows),2),np.nan);coef=[]
    for b in blocks:
        tr=S!=b;te=~tr
        if not set(T[te])<=set(T[tr]):return {"status":"TREATMENT_TRAINING_HOLD","support":sup}
        wt=np.array([1/sum(S[tr]==s) for s in S[tr]]);wt/=wt.mean()
        mu=np.average(X[tr],axis=0,weights=wt);sd=np.sqrt(np.average((X[tr]-mu)**2,axis=0,weights=wt))
        if np.any(sd<=1e-12):return {"status":"CONSTANT_PREDICTOR_HOLD","support":sup}
        Z=(X-mu)/sd;one=np.eye(32)[T]
        for j,ix in enumerate((range(4),range(5))):
            D=np.column_stack([np.ones(len(rows)),one,Z[:,list(ix)]]);P=np.eye(D.shape[1]);P[0,0]=0
            a=D[tr]*np.sqrt(wt)[:,None];y=Y[tr]*np.sqrt(wt)
            beta=np.linalg.solve(a.T@a+P,a.T@y)
            alt=np.linalg.lstsq(np.vstack([a,P]),np.r_[y,np.zeros(len(P))],rcond=None)[0]
            need(np.max(abs(beta-alt))<1e-8,"independent ridge replay")
            pred[te,j]=D[te]@beta
            if j==1:coef.append(float(beta[-1]))
    need(np.isfinite(pred).all(),"held block rows")
    losses=np.array([((Y[S==b,None]-pred[S==b])**2).mean(0) for b in blocks]);m=losses.mean(0)
    need(m[0]>0 and (losses[:,0]>0).all(),"zero baseline MSE")
    gain=1-m[1]/m[0];bg=(1-losses[:,1]/losses[:,0]).tolist()
    return {"status":"COMPLETE","support":sup,"MSE":m.tolist(),"held_block_gain":float(gain),"block_gains":dict(zip(blocks,bg)),"positive_blocks":sum(x>0 for x in bg),"coefficient_range":np.quantile(coef,[0,.5,1]).tolist(),"predeclared_consistent_positive":bool(gain>0 and min(bg)>0 and min(coef)>0),"inference":"Four blocks in one field. Descriptive held-block scores, no population CI or p-value."}
def main():
    a=np.array([[2.,1.],[1.,2.],[0.,3.]])
    need(abs(cancellation(a)[0]-1)<1e-12,"compensation fixture")
    rows,info,passed=build()
    if not passed:return {"status":"SEMANTIC_REPLAY_HOLD","source":info,"model_fitted":False}
    return {"status":"COMPLETE","source":info,"plant_compensation":stats(rows,"q"),"herbivore_primary":fit(rows,"herb"),"predator_secondary":fit(rows,"pred"),"common_label_herbivore_sensitivity":fit(rows,"herb",True),"common_label_predator_sensitivity":fit(rows,"pred",True),"limits":"Signed biomass cancellation across two annual sampled-quadrat transitions; separate derived three-year consumer stability, not annual consumer response or a measured host graph. No true local extinction, flux, causal trophic transfer, nutrient enrichment, or independent site replication. Historical treatments and contemporaneous summaries are controls, not forecasts. Original authors already examined asynchrony, so only incremental held-block information beyond their stability/asynchrony/richness and treatment history is new. Prior annual trophic source HOLD unchanged."}
if __name__=="__main__":
    out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    try:j=main()
    except Exception as e:j={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (out/"imgre_compensation.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("IMGRE_COMPENSATION",json.dumps(j,allow_nan=False),flush=True)
