#!/usr/bin/env python3
"""Held-site contrast of link topology vs floral amounts, conditional on target-year observations."""
import collections as C, json, pathlib, sys
import numpy as np
import visitor_response as parent
SEED=20261211
B=20000
def need(ok,msg):
    if not ok: raise ValueError(msg)
def prepare(rows,endpoint,full_coverage=False):
    # Same site-year grain as PR239, no singleton response cells.
    by=C.defaultdict(list)
    for r in rows:
        if not full_coverage or r["coverage"]>=1-1e-12:by[r["site"],r["year"]].append(r)
    by={k:v for k,v in by.items() if len(v)>=2}
    ncell=C.Counter(s for s,y in by)
    X=[];Y=[];weights=[];site=[];year=[];cons=[]
    for (s,y),rr in sorted(by.items()):
        x=np.array([r["x"] for r in rr]);z=np.array([r[endpoint] for r in rr])
        X.extend(x-x.mean(0));Y.extend(z-z.mean())
        weights.extend([1/(len(rr)*ncell[s])]*len(rr));site.extend([s]*len(rr));year.extend([y]*len(rr));cons.extend(r["consumer"] for r in rr)
    return np.array(X),np.array(Y),np.array(weights),np.array(site),np.array(year),np.array(cons)
def model(X,Y,w,tr,te,ix):
    a=X[np.ix_(tr,ix)];z=X[np.ix_(te,ix)]
    wt=w[tr]/w[tr].mean()
    sd=np.sqrt(np.average(a*a,axis=0,weights=wt))
    # Only a priori constant full-coverage control is removed before model fitting.
    if np.any(sd<=1e-10):return None
    A=a/sd;Z=z/sd
    P=np.eye(len(ix))
    lhs=A.T@(A*wt[:,None])+P;rhs=A.T@(Y[tr]*wt)
    beta=np.linalg.solve(lhs,rhs)
    check=np.linalg.lstsq(np.vstack([A*np.sqrt(wt)[:,None],P]),np.r_[Y[tr]*np.sqrt(wt),np.zeros(len(ix))],rcond=None)[0]
    need(np.max(abs(check-beta))<1e-8,"independent ridge solver mismatch")
    return Z@beta
def run(rows,endpoint="y",full_coverage=False,earlier=False):
    X,Y,w,S,T,Cs=prepare(rows,endpoint,full_coverage)
    support={"rows":len(Y),"sites":len(set(S)),"cells":len(set(zip(S,T))),"consumer_labels":len(set(Cs))}
    if support["rows"]<100 or support["sites"]<8 or support["cells"]<24 or support["consumer_labels"]<20:
        return {"status":"SUPPORT_HOLD","support":support}
    base=[0,1,2,3,4,5]
    if full_coverage:
        need(np.max(abs(X[:,4]))<1e-10,"coverage not constant")
        base.remove(4)
    topo=[6,7];quantity=[8,9,10]
    models={"base":base,"topology":base+topo,"quantity":base+quantity,"both":base+topo+quantity}
    pred=np.full((len(Y),4),np.nan);folds=[];seen=np.zeros(len(Y),int)
    for s in sorted(set(S)):
        periods=range(2019,2023) if earlier else (None,)
        for t in periods:
            tr=np.flatnonzero((S!=s)&((T<t) if earlier else True));te=np.flatnonzero((S==s)&((T==t) if earlier else True))
            if not len(te):continue
            if len(tr)<60 or len(set(S[tr]))<6:continue
            tmp=[model(X,Y,w,tr,te,ix) for ix in models.values()]
            if any(v is None for v in tmp):continue
            pred[te]=np.column_stack(tmp);seen[te]+=1;folds.append((str(s),int(t) if t else None))
    need(seen.max()<=1,"duplicate held-out row")
    valid=np.flatnonzero(seen==1);target={"rows":len(valid),"sites":len(set(S[valid])),"cells":len(set(zip(S[valid],T[valid])))}
    if target["rows"]<100 or target["sites"]<8 or target["cells"]<24:
        return {"status":"OOF_SUPPORT_HOLD","support":support,"target":target}
    if not earlier:need(len(valid)==len(Y),"missing primary held-site rows")
    cells=C.defaultdict(list)
    for i in valid:cells[S[i],T[i]].append((Y[i]-pred[i])**2)
    site=C.defaultdict(list)
    for (s,t),rr in sorted(cells.items()):site[s].append(np.mean(rr,axis=0))
    loss=np.array([np.mean(v,axis=0) for s,v in sorted(site.items())]);mu=loss.mean(0)
    need((mu>1e-12).all(),"zero reference MSE")
    bs=loss[np.random.default_rng(SEED+2).integers(0,len(loss),(B,len(loss)))].mean(1)
    pairs={"topology_over_base":(1,0),"quantity_over_base":(2,0),"quantity_over_topology":(3,1),"topology_over_quantity":(3,2),"topology_model_vs_quantity_model":(1,2)}
    out={}
    for k,(i,j) in pairs.items():
        b=bs[:,j]>1e-12
        need(b.mean()>=.99,"invalid bootstrap reference")
        g=1-mu[i]/mu[j];ci=1-bs[b,i]/bs[b,j]
        out[k]={"gain":float(g),"site_bootstrap95":np.quantile(ci,[.025,.975]).tolist(),"site_bootstrap97_5":np.quantile(ci,[.0125,.9875]).tolist(),"sites_improved":int((loss[:,i]<loss[:,j]).sum())}
    # Two simultaneous directional primary contrasts; intervals conservative via Bonferroni.
    test={k:bool(out[k]["site_bootstrap97_5"][0]>0 and out[k]["sites_improved"]>=8) for k in ("topology_over_base","quantity_over_topology")}
    # Validate the held-out loss assembly independently using the fixed per-site/year row weights.
    for i,s in enumerate(sorted(site)):
        rr=valid[S[valid]==s]
        yy=set(T[rr]);a=np.mean([((Y[rr[T[rr]==t],None]-pred[rr[T[rr]==t]])**2).mean(0) for t in sorted(yy)],axis=0)
        need(np.max(abs(a-loss[i]))<1e-12,"held-site aggregation replay")
    return {"status":"COMPLETE","support":support,"target":target,"folds":len(folds),"MSE":dict(zip(models,mu.tolist())),"contrasts":out,"primary_tests":test,"conditional_fixed_OOF_site_intervals":True}
def main():
    rows,receipt=parent.build()
    desc=parent.rw.summarize(rows,["fixed_loss","observed_fraction","decline","y"])
    need(len(rows)==213 and abs(desc["site_equal_means"]["y"]-.017520606607948897)<1e-12,"PR239 exact cohort/outcome replay")
    return {"status":"COMPLETE","replay":receipt,"primary":run(rows),"symmetric_sensitivity":run(rows,"symmetric_y"),"full_coverage_sensitivity":run(rows,full_coverage=True),"earlier_year_sensitivity":run(rows,earlier=True),"limits":"Prediction of within-site-year deviations conditional on observed target-year community and target cell mean; not prospective forecasts or absolute abundance prediction. Contemporary interaction degree and visitor counts share detection and observation effort. Held sites, not necessarily held consumer labels. No causal quantity effect, population persistence, biological rewiring or wastewater attribution. Prior PR237/238/239 gates unchanged."}
if __name__=="__main__":
    out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (out/"quantity_topology.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("QUANTITY_TOPOLOGY",json.dumps(r,allow_nan=False),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
