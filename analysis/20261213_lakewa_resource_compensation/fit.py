#!/usr/bin/env python3
"""Lake Washington native quantity contrasts and strictly time-heldout Daphnia prediction.
Taxonomic-group proxy, not measured diet, biomass or sewage causal effect. Source-schema correction before any outcomes: use native Unicells and Other.algae, no equivalence to picoplankton or Oscillatoria.
"""
import csv, json, math, pathlib, re, sys, collections as C
import numpy as np
SEED=20261213
B=10000
def need(ok,msg):
    if not ok:raise ValueError(msg)
def norm(s):return re.sub(r"[^a-z0-9]","",s.lower())
# Aliases fixed before opening values; never infer a group by column position.
ALIASES={
 "year":{"year","yr"},"month":{"month","mon"},"temp":{"temp","temperature","tempc","watertemperature"},
 "tp":{"tp","totalphosphorus","totalphosphorous","phosphorus","phosphorous"},
 "daphnia":{"daphnia","daph"},
 "diatom":{"diatoms","diatom","bacillariophyceae"},
 "green":{"green","greens","greenalgae","chlorophytes","chlorophyta"},
 "crypto":{"cryptomonas","cryptomonads","cryptomonad","cryptophytes","cryptophyta","crypto"},
 "unicells":{"unicells"},
 "other_algae":{"otheralgae"},
 "cyano":{"bluegreens"}}
def parse(path):
    with open(path,newline="") as f:
        rd=csv.DictReader(f);h=rd.fieldnames;rr=list(rd)
    need(len(rr)==396 and len(h)==len(set(h)),"source shape")
    found={k:[v for v in h if norm(v) in names] for k,names in ALIASES.items()}
    print("MAPPING",json.dumps({"header":h,"matches":found}),flush=True)
    need(all(len(v)==1 for v in found.values()),"literal column identities not uniquely resolved")
    cols={k:v[0] for k,v in found.items()}
    def num(v):
        if v.strip().lower() in ("","na","nan","null"):return np.nan
        z=float(v);need(np.isfinite(z),"invalid nonfinite source value");return z
    x={k:np.array([num(r[v]) for r in rr]) for k,v in cols.items()}
    idx=np.lexsort((x["month"],x["year"]))
    x={k:v[idx] for k,v in x.items()}
    need(np.array_equal(x["year"],np.repeat(np.arange(1962,1995),12)) and np.array_equal(x["month"],np.tile(np.arange(1,13),33)),"complete calendar grid")
    for k in ("tp","daphnia","diatom","green","crypto","unicells","other_algae","cyano"):
        z=x[k][np.isfinite(x[k])];need((z>=0).all(),"negative native quantity: "+k)
    return x,{"columns":cols,"header":h,"months":len(rr),"missing":{k:int((~np.isfinite(v)).sum()) for k,v in x.items()},"recorded_zeros":{k:int((v==0).sum()) for k,v in x.items()}}
def quantities(x,food):
    allnames=["diatom","green","crypto","unicells","other_algae","cyano"]
    A=np.stack([x[k] for k in allnames],1)
    use=np.array([k in food for k in allnames])
    T=A.sum(1);F=A[:,use].sum(1)
    # Native nonnegative quantity; no missing-to-zero. RData zero is a recorded zero.
    return A,T,F,use
def accounting(A,use,x,lag):
    d=A[lag:]-A[:-lag]
    a=np.abs(d).sum(1);f=d[:,use].sum(1);o=d[:,~use].sum(1)
    overall=a-np.abs(f+o);within=a-np.abs(f)-np.abs(o);cross=np.abs(f)+np.abs(o)-np.abs(f+o)
    valid=np.isfinite(a)&(a>0)
    need(np.allclose(overall[valid],within[valid]+cross[valid]) and np.min(cross[valid])>=-1e-8*max(1.,np.max(a[valid])),"exact signed cancellation partition")
    y=x["year"][lag:]
    # Same calendar-month annual comparisons primary; use both endpoints in the same era.
    eras={"all":np.ones(len(y),bool),"diversion_1962_1968":(x["year"][:-lag]>=1962)&(y<=1968),"transition_1969_1975":(x["year"][:-lag]>=1969)&(y<=1975),"later_1976_1994":(x["year"][:-lag]>=1976)}
    out={}
    for k,z in eras.items():
        z=z&valid
        if not z.any():out[k]={"n":0};continue
        v=np.column_stack([overall[z]/a[z],within[z]/a[z],cross[z]/a[z]])
        yrs=y[z];groups=sorted(set(yrs));means=np.array([v[yrs==u].mean(0) for u in groups])
        summ=means.mean(0)
        b=means[np.random.default_rng(SEED).integers(0,len(means),(B,len(means)))].mean(1)
        tot0=A[:-lag][z].sum(1);food0=A[:-lag][z][:,use].sum(1);dtotal=f[z]+o[z]
        oppose=((dtotal>0)&(f[z]<0))|((dtotal<0)&(f[z]>0))
        out[k]={"n":int(z.sum()),"years":len(groups),"year_equal_mean":dict(zip(("total","within_food_class","between_food_classes"),summ.tolist())),"year_bootstrap95_descriptive":dict(zip(("total","within_food_class","between_food_classes"),np.quantile(b,[.025,.975],axis=0).T.tolist())),"food_and_total_opposite_n":int(oppose.sum()),"food_decline_total_gain_n":int(((dtotal>0)&(f[z]<0)).sum())}
    return out
def state_summary(x,T,F):
    out={}
    for name,m in {"diversion_1962_1968":x["year"]<=1968,"transition_1969_1975":(x["year"]>=1969)&(x["year"]<=1975),"later_1976_1994":x["year"]>=1976}.items():
        ok=m&np.isfinite(T)&np.isfinite(F)&(T>0)&np.isfinite(x["tp"])&np.isfinite(x["daphnia"])
        if not ok.any():continue
        out[name]={"months":int(ok.sum()),"median_tp_native":float(np.median(x["tp"][ok])),"median_algal_quantity_native":float(np.median(T[ok])),"median_food_fraction":float(np.median(F[ok]/T[ok])),"median_daphnia_native":float(np.median(x["daphnia"][ok]))}
    return out
def forecast(x,A,T,F,use,lag=1):
    # Outcome next-month (or fixed +3 month sensitivity) Daphnia. Only observations
    # at or before origin used. Fixed annual-change covariates remove seasonal drift.
    ii=np.arange(12,len(T)-lag);jj=ii+lag
    year=x["year"][jj];month=x["month"][ii]
    ta=np.arcsinh(T);fa=np.arcsinh(F)
    foodshare=np.divide(F,T,out=np.full(len(T),np.nan),where=T>0)
    base=np.column_stack([np.arcsinh(x["daphnia"][ii]),x["temp"][ii],np.log1p(x["tp"][ii]),
        np.sin(2*np.pi*month/12),np.cos(2*np.pi*month/12),(x["year"][ii]-1962)/33])
    # First pair: total quantity + prior-year change vs adding food composition and change.
    total=np.column_stack([ta[ii],ta[ii]-ta[ii-12]])
    specific=np.column_stack([foodshare[ii],fa[ii]-fa[ii-12]])
    X=np.column_stack([base,total,specific])
    Y=np.arcsinh(x["daphnia"][jj])
    good=np.isfinite(X).all(1)&np.isfinite(Y)
    X,Y,year,ii,jj=X[good],Y[good],year[good],ii[good],jj[good]
    # Expanding strictly earlier calendar-year training, no post-target transform.
    models={"base":list(range(6)),"total":list(range(8)),"food":list(range(10))}
    pred=np.full((len(Y),3),np.nan);folds=[]
    for lo,hi in ((1980,1984),(1985,1989),(1990,1994)):
        tr=year<lo;te=(year>=lo)&(year<=hi)
        if tr.sum()<60 or te.sum()<30:return {"status":"TIME_SUPPORT_HOLD","fold":lo,"train":int(tr.sum()),"test":int(te.sum()),"eligible":len(Y)}
        need(np.max(jj[tr])<np.min(jj[te]),"time leakage")
        # Purge overlapping last forecast origin when horizon > 1.
        tr=tr&(jj<=np.min(ii[te]))
        if tr.sum()<60:return {"status":"PURGED_TRAIN_HOLD","fold":lo}
        for j,ix in enumerate(models.values()):
            Z=X[:,ix];mu=Z[tr].mean(0);sd=Z[tr].std(0)
            if (sd<1e-12).any():return {"status":"CONSTANT_TRAIN_HOLD","fold":lo,"model":j}
            Z=np.column_stack([np.ones(len(Y)),(Z-mu)/sd]);pen=np.eye(Z.shape[1]);pen[0,0]=0
            a=Z[tr];b=Y[tr];beta=np.linalg.solve(a.T@a+pen,a.T@b)
            alt=np.linalg.lstsq(np.vstack([a,pen]),np.r_[b,np.zeros(len(pen))],rcond=None)[0]
            need(np.max(abs(beta-alt))<1e-8,"independent ridge replay")
            pred[te,j]=Z[te]@beta
        loss=((Y[te,None]-pred[te])**2).mean(0)
        folds.append({"years":[lo,hi],"n":int(te.sum()),"train":int(tr.sum()),"MSE":loss.tolist(),"food_over_total":float(1-loss[2]/loss[1])})
    ok=np.isfinite(pred).all(1);loss=(Y[ok,None]-pred[ok])**2;ys=year[ok]
    annual=np.stack([loss[ys==y].mean(0) for y in sorted(set(ys))]);mu=annual.mean(0)
    need(np.all(mu>1e-12),"zero loss reference")
    # contiguous 3-year moving block bootstrap on held annual losses, descriptive only.
    rng=np.random.default_rng(SEED);n=len(annual);starts=rng.integers(0,n-2,(B,math.ceil(n/3)))
    inds=(starts[:,:,None]+np.arange(3)).reshape(B,-1)[:,:n]
    bs=annual[inds].mean(1)
    out={}
    for key,i,j in (("total_over_base",1,0),("food_over_total",2,1)):
        z=1-bs[:,i]/bs[:,j]
        out[key]={"gain":float(1-mu[i]/mu[j]),"block_bootstrap95_descriptive":np.quantile(z,[.025,.975]).tolist(),"years_improved":int((annual[:,i]<annual[:,j]).sum())}
    return {"status":"COMPLETE","held_months":int(ok.sum()),"held_years":n,"MSE":dict(zip(models,mu.tolist())),"folds":folds,"contrasts":out,"primary_consistent_positive":bool(out["food_over_total"]["gain"]>0 and all(f["food_over_total"]>0 for f in folds))}
def main(path):
    x,receipt=parse(path);out={}
    for k,food in (("strict_diatom_green",{"diatom","green"}),("broader_plus_cryptomonads",{"diatom","green","crypto"})):
        A,T,F,use=quantities(x,food)
        out[k]={"native_food_groups":sorted(food),"state_summary":state_summary(x,T,F),"annual_same_month_accounting":accounting(A,use,x,12),"adjacent_month_accounting":accounting(A,use,x,1),"next_month":forecast(x,A,T,F,use,1),"three_month_sensitivity":forecast(x,A,T,F,use,3)}
    return {"status":"COMPLETE","source":receipt,"panels":out,"limits":"One lake, native quantitative phytoplankton categories in package documentation; original literature describes biovolume while package documentation says counts, so use native common-unit composition ratios only and do not label biomass/cells. Strict food proxy follows Francis et al. 2014 DG; broader includes cryptomonads per Hampton et al. 2006. Not measured ingestion or exact host graph; native Bluegreens, Unicells and Other.algae retained separately, not asserted inedible or relabelled as particular taxa. Calendar-era summaries descriptive, no before-diversion counterfactual, no sewage causal effect. Forecast association may reflect autocorrelation, seasonal feedbacks and omitted covariates. Prior terrestrial gates unchanged."}
if __name__=="__main__":
    out=pathlib.Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
    try:r=main(sys.argv[1])
    except Exception as e:r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (out/"lakewa_compensation.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("LAKEWA_COMPENSATION",json.dumps(r,allow_nan=False),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
