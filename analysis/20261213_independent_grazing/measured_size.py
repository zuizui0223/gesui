#!/usr/bin/env python3
"""Pre-exposure size/dominance and initial grazer addition, exact parent replay.
Single Ringsjon 2012 experiment; no experimental replicate invented."""
import collections as C, hashlib, itertools as I, json, math, pathlib, sys
import numpy as np
import ringsjon as rg
# Manually transcribed from CC BY Table 1, DOI 10.1371/journal.pone.0153032.t001.
# PLOS printable page 6: measured initial maximum linear dimensions, means and SD,
# 30 individuals per species/month. The workbook spelling "Aph. klebanhii"
# is retained as its native key; the paper table spells Aphanizomenon klebahnii.
# No individual size observations or uncertainty correlations supplied.
TABLE={
"Aph. gracile":("Aphanizomenon","straight",[(63,40),(116,72),(148,55)]),
"Aph. klebanhii":("Aphanizomenon","straight",[(95,35),(103,43),(107,46)]),
"D. crassum":("Dolichospermum","spiral",[(62,25),(77,45),(70,24)]),
"D. flos-aquae":("Dolichospermum","spiral",[(53,27),(39,16),(36,19)]),
"D. lemmermanii":("Dolichospermum","spiral",[(52,21),(41,13),(37,13)]),
"M. botrys":("Microcystis","colony",[(113,38),(103,51),(98,34)]),
"M. viridis":("Microcystis","colony",[(108,57),(101,60),(94,41)]),
"M. wesenbergii":("Microcystis","colony",[(87,41),(92,49),(71,46)]),
"P. agardhii":("Planktothrix","straight",[(212,93),(326,162),(297,145)])
}
DOSE=np.array([.25,.5,1,2,4,6.])
AXES=("added_gradient","log_added_gradient","final_grazer_biomass")
def need(x,m):rg.need(x,m)
def close(a,b,m):
    need(np.allclose(a,b,rtol=1e-9,atol=1e-10),m)
def standard(x):
    need(np.std(x)>1e-12,"constant gradient")
    return (x-np.mean(x))/np.std(x)
def source():
    panels,receipt=rg.read()
    p=pathlib.Path(__file__).resolve().parents[2]/"results/ringsjon_grazing_morphology_20261213_v0_1.json"
    ref=json.loads(p.read_text())["result"]
    need(ref["source_sha256"]==rg.PIN,"parent source identity")
    need(set(TABLE)==set(rg.SPECIES),"table/native roster")
    rows=[];months={}
    for i,m in enumerate(rg.MONTHS):
        d,fields=panels[m];parent=rg.one(m,d,fields)
        q=ref["months"][m]
        for k,v in parent["slopes_per_SD_grazer"].items():
            close(v,q["slopes_per_SD_grazer"][k],"PR257 final grazer slopes")
        for g in ("filament","colonial"):
            a=parent["groups"][g];b=q["groups"][g]
            close(a["mean_observed_biomass_cancellation"],b["mean_observed_biomass_cancellation"],"PR257 compensation replay")
            close(a["aggregate_subset_slope"],b["aggregate_subset_slope"],"PR257 subset slope replay")
        labels=sorted(TABLE);arr=np.stack([fields[k] for k in labels],axis=1)
        need(arr.shape==(6,9,3) and (arr[:,:,:2]>0).all(),"complete 9 species")
        means=arr[:,:,0].mean(0);shares=means/means.sum()
        X={key:standard(v) for key,v in zip(AXES,(DOSE,np.log(DOSE),d))}
        ms={}
        for axis,x in X.items():
            # Difference in biomass slopes is exact. Normalize all taxa by one
            # mean starting biomass of the 9-species roster within this month.
            den=float(means.sum());delta=(arr[:,:,1]-arr[:,:,0])/den
            def part(ii):
                bb=np.array([rg.slope(x[ii],delta[ii,j]) for j in range(9)])
                pre=np.array([rg.slope(x[ii],arr[ii,j,0]/den) for j in range(9)])
                end=np.array([rg.slope(x[ii],arr[ii,j,1]/den) for j in range(9)])
                close(bb,end-pre,"initial/final slope identity")
                close(bb.sum(),rg.slope(x[ii],delta[ii].sum(1)),"whole slope closure")
                group=np.array([sum(bb[j] for j,k in enumerate(labels) if rg.SPECIES[k]==g) for g in ("filament","colonial")])
                A=np.abs(bb).sum();W=A-np.abs(group).sum();B=np.abs(group).sum()-abs(bb.sum())
                need(min(W,B)>=-1e-10,"compensation nonnegative")
                close(W+B,A-abs(bb.sum()),"within between closure")
                if A<=1e-12:return None
                return {"total_cancellation":float((W+B)/A),"within_morphology":float(W/A),"between_morphology":float(B/A),"net_slope":float(bb.sum()),"initial_slope":float(pre.sum()),"final_slope":float(end.sum()),"species_change_slopes":dict(zip(labels,bb.tolist())),"group_change_slopes":dict(zip(("filament","colonial"),group.tolist()))}
            full=part(np.arange(6));need(full is not None,"all-zero slope")
            subs=[part(np.delete(np.arange(6),i)) for i in range(6)]
            need(all(v is not None for v in subs),"all-zero sensitivity")
            full["leave_one_enclosure_total_range"]=[float(min(v["total_cancellation"] for v in subs)),float(max(v["total_cancellation"] for v in subs))]
            full["leave_one_enclosure_net_range"]=[float(min(v["net_slope"] for v in subs)),float(max(v["net_slope"] for v in subs))]
            ms[axis]=full
        months[m]={"grazer_dose_multiplier":DOSE.tolist(),"final_grazer_biomass":d.tolist(),"dose_final_correlation":float(np.corrcoef(DOSE,d)[0,1]),"biomass_gradient_accounting":ms}
        for j,k in enumerate(labels):
            genus,shape,sz=TABLE[k];size,sd=sz[i];need(size>0 and sd>0,"positive table size")
            ys={}
            for axis,x in X.items():
                a=arr[:,j,2];b=rg.slope(x,a)
                loo=[rg.slope(np.delete(x,h),np.delete(a,h)) for h in range(6)]
                ys[axis]={"slope":b,"leave_one_range":[min(loo),max(loo)],"stable_sign":bool(min(loo)>0 or max(loo)<0)}
            rows.append({"month":m,"species":k,"genus":genus,"shape":shape,"length_um":size,"size_sd_um":sd,"initial_mean_mg_L":float(means[j]),"initial_nine_species_share":float(shares[j]),"slopes":ys})
    need(len(rows)==27,"27 species-month means")
    return rows,months,receipt
def fit_association(rows,axis):
    # Descriptive equal-weight regression. Between and within contrasts are
    # distinct; do not interpret a species-month as a new enclosure.
    X=np.array([[math.log(r["length_um"]),math.log(r["initial_nine_species_share"])] for r in rows])
    y=np.array([r["slopes"][axis]["slope"] for r in rows])
    n=len(y);mon=sorted(set(r["month"] for r in rows));sp=sorted(set(r["species"] for r in rows))
    out={}
    for name,fe in (("month_only",["month"]),("species_and_month",["species","month"])):
        B=[np.ones(n)]
        for field in fe:
            lev=sorted(set(r[field] for r in rows))
            B.extend(np.array([float(r[field]==q) for r in rows]) for q in lev[1:])
        D=np.column_stack(B)
        Xr=X-D@np.linalg.lstsq(D,X,rcond=None)[0]
        yr=y-D@np.linalg.lstsq(D,y,rcond=None)[0]
        s=Xr.std(0);need((s>1e-10).all(),"no within support")
        V=Xr/s;bet,_,rank,_=np.linalg.lstsq(V,yr,rcond=1e-10)
        need(rank==2,"rank deficient residual design")
        alt=np.linalg.solve(V.T@V,V.T@yr)
        close(bet,alt,"independent regression solver")
        yhat=V@bet;ss=float(np.dot(yr,yr))
        out[name]={"residual_df":int(n-np.linalg.matrix_rank(D)-2),"size_coefficient_per_residual_SD":float(bet[0]),"initial_share_coefficient_per_residual_SD":float(bet[1]),"conditional_R2":float(1-np.dot(yr-yhat,yr-yhat)/ss),"correlations_residualized":np.corrcoef(np.column_stack([V,yr]).T).tolist()}
    return out
def heldout(rows,axis,scheme):
    X=np.array([[math.log(r["length_um"]),math.log(r["initial_nine_species_share"])] for r in rows])
    y=np.array([r["slopes"][axis]["slope"] for r in rows]);G=np.array([r["genus"] for r in rows]);M=np.array([r["month"] for r in rows])
    models={"intercept":[],"size":[0],"initial_share":[1],"size_and_share":[0,1]}
    if scheme=="held_genus":
        folds=[(g,G!=g,G==g) for g in sorted(set(G))]
    elif scheme=="held_month":
        folds=[(m,M!=m,M==m) for m in sorted(set(M))]
    else:
        folds=[(g+"/"+m,(G!=g)&(M!=m),(G==g)&(M==m)) for g in sorted(set(G)) for m in sorted(set(M))]
    pred=np.full((len(y),len(models)),np.nan);seen=np.zeros(len(y),int);loss=[];support=[]
    for name,tr,te in folds:
        if tr.sum()<6 or not te.any():return {"status":"SUPPORT_HOLD","fold":name,"train":int(tr.sum()),"test":int(te.sum())}
        seen[te]+=1
        # Fixed alpha=1 with training-only scaling. All feature sets use the
        # same held-out rows, no selection on predictive performance.
        for j,cols in enumerate(models.values()):
            Z=X[:,cols];mu=Z[tr].mean(0);sd=Z[tr].std(0)
            if np.any(sd<=1e-12):return {"status":"CONSTANT_HOLD","fold":name}
            D=np.column_stack([np.ones(len(y)),(Z-mu)/sd]);P=np.eye(D.shape[1]);P[0,0]=0
            a=D[tr];b=y[tr];beta=np.linalg.solve(a.T@a+P,a.T@b)
            alt=np.linalg.lstsq(np.vstack([a,P]),np.r_[b,np.zeros(len(P))],rcond=None)[0]
            close(beta,alt,"held-out ridge replay")
            pred[te,j]=D[te]@beta
        v=((y[te,None]-pred[te])**2).mean(0);loss.append(v)
        support.append({"held":name,"n_train":int(tr.sum()),"n_test":int(te.sum()),"MSE":dict(zip(models,v.tolist()))})
    need((seen==1).all() and np.isfinite(pred).all(),"one OOF prediction per case")
    loss=np.stack(loss);mu=loss.mean(0);need((mu>1e-14).all(),"zero MSE")
    out={}
    for name,i,j in (("size_over_intercept",1,0),("share_over_intercept",2,0),("size_over_share",3,2),("share_over_size",3,1)):
        out[name]={"gain":float(1-mu[i]/mu[j]),"improved_folds":int((loss[:,i]<loss[:,j]).sum())}
    return {"status":"COMPLETE","folds":support,"MSE":dict(zip(models,mu.tolist())),"contrasts":out}
def main():
    rows,months,receipt=source();out={}
    for key,rr in (("filament_only",[r for r in rows if r["shape"]!="colony"]),("all_nine",rows)):
        comparisons={}
        for axis in AXES:
            comparisons[axis]={"association":fit_association(rr,axis),"held_genus":heldout(rr,axis,"held_genus"),"held_month":heldout(rr,axis,"held_month"),"held_genus_and_month":heldout(rr,axis,"held_both")}
        a=np.array([r["slopes"][AXES[0]]["slope"] for r in rr]);b=np.array([r["slopes"][AXES[2]]["slope"] for r in rr]);c=np.array([r["slopes"][AXES[1]]["slope"] for r in rr])
        primary=comparisons[AXES[0]]
        # Frozen demanding descriptive criterion, not a significance test.
        criterion=all(primary[k]["status"]=="COMPLETE" and primary[k]["contrasts"]["size_over_share"]["gain"]>0 and primary[k]["contrasts"]["size_over_share"]["improved_folds"]==len(primary[k]["folds"]) for k in ("held_genus","held_month"))
        out[key]={"n":len(rr),"dose_final_sign_agreement":int((a*b>0).sum()),"raw_log_dose_sign_agreement":int((a*c>0).sum()),"raw_final_slope_correlation":float(np.corrcoef(a,b)[0,1]),"size_increment_consistent":bool(criterion),"axes":comparisons}
    agg={a:{k:float(np.mean([v["biomass_gradient_accounting"][a][k] for v in months.values()])) for k in ("total_cancellation","within_morphology","between_morphology")} for a in AXES}
    return {"status":"COMPLETE","source_DOI":"10.1371/journal.pone.0153032.s001","source_sha256":rg.PIN,"size_table_DOI":"10.1371/journal.pone.0153032.t001","size_table_source":"Published Table 1 manually transcribed (means/SD), confirmed from indexed publisher PDF page 6; not individual measurements. Source XML access prior HOLD unchanged.","receipt":receipt,"rows":rows,"months":months,"mean_dose_response_cancellation":agg,"panels":out,"limits":"One lake, three months, one enclosure at each positive dose. Initial nominal addition gradient from source Methods (0.25..6 times reference abundance); random placement not documented, no zero-dose or true ingestion. Final Daphnia biomass is post-exposure sensitivity. Table 1 lengths/diameters measured at T0 (n=30), rounded means, no individual raw morphology. Initial nine-species share computed from T0 before treatment; dominance not experimentally manipulated. Slopes are shared-enclosure estimates and seasonal/taxon observations dependent. No inferential CI or population inference. Fixed-penalty held genus/month diagnostics do not validate across independent lakes or consumers. Dose-associated signed biomass change cancellation additive, distinct from prior within-enclosure changes; includes growth, recycling, competition. No causal nutrient/wastewater or actual dietary assimilation inference."}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:
        import traceback;traceback.print_exc()
        r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (o/"measured_size.json").write_text(json.dumps(r,indent=2,allow_nan=False,ensure_ascii=True)+"\n")
    if r["status"]=="COMPLETE":
        # Full per-fold results and source table in the uploaded artifact.
        q={**r,"panels":{k:{**v,"axes":{a:{"association":z["association"],**{h:{**{s:x for s,x in z[h].items() if s!="folds"},"n_folds":len(z[h].get("folds",[]))} for h in ("held_genus","held_month","held_genus_and_month")}} for a,z in v["axes"].items()}} for k,v in r["panels"].items()}}
    else:q=r
    print("MEASURED_SIZE",json.dumps(q,ensure_ascii=True,allow_nan=False),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
