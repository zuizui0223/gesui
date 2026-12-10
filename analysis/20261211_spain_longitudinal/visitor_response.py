#!/usr/bin/env python3
"""Retrospective matched visitor-response test; distinct from the prior forecast HOLD."""
import collections as C, json, math, pathlib, sys
import numpy as np
import compensation as cp
import rewiring_offset as rw
SEED=20261211
BOOT=10000
NAMES=["baseline_log_visits","baseline_log_phenology","baseline_log_flowers",
       "fixed_relative_loss","minimum_link_coverage","baseline_log_degree",
       "log_degree_ratio","log_new_link_count","log_extra_loss","log_surplus",
       "offset_per_tenth_initial_resource"]
def need(x,msg):
    if not x:raise ValueError(msg)
def support(rows):
    return rw.support(rows)
def build():
    raw=cp.retrieve();_,acc,receipt=cp.build(raw);old=cp.describe(acc)
    need(receipt["statuses"]["primary_eligible"]==128 and abs(old["site_equal_mean"]["gap"]-.14405765008971902)<1e-12,"PR237 replay")
    p=cp.table(raw,"Abn_Pheno_P.csv","Plant_gen_sp","AbundanceP","PhenologyP")
    v=cp.table(raw,"Abn_Pheno.csv","Pol_gen_sp","Abundance","Phenology")
    obs=C.defaultdict(set)
    for q in raw["Ilist_byyear.csv"]:
        k=(cp.key(q["Site_ID"]),int(q["Year"]),cp.key(q["Pollinator_gen_sp"]));t=cp.key(q["Plant_gen_sp"])
        need(t not in obs[k],"duplicate native link")
        obs[k].add(t)
    allrows=[];rows=[];st=C.Counter();common_cache={}
    for s,y,c in sorted(obs):
        if y==2022:continue
        st["baseline_keys"]+=1
        before=obs[s,y,c];after=obs.get((s,y+1,c))
        if not after:st["not_redetected"]+=1;continue
        if (s,y) not in common_cache:common_cache[s,y]={k for ss,yy,k in p if (ss,yy)==(s,y) and (s,y+1,k) in p}
        core=common_cache[s,y];B=before&core;F=after&core
        if not B or not F:st["no_scored_link"]+=1;continue
        cover=min(len(B)/len(before),len(F)/len(after))
        if cover<.7:st["link_coverage_HOLD"]+=1;continue
        R0=sum(p[s,y,k][0] for k in B);R1=sum(p[s,y+1,k][0] for k in B);R2=sum(p[s,y+1,k][0] for k in F)
        if R0<=0:st["zero_initial_flowers"]+=1;continue
        L=R0-R1
        if L<=1e-12*max(1.,R0):st["no_fixed_link_loss"]+=1;continue
        N=sum(p[s,y+1,k][0] for k in F-B)-sum(p[s,y+1,k][0] for k in B-F)
        need(abs(R2-R0+L-N)<1e-10*max(1.,R0,R1,R2),"net resource identity")
        M=min(max(0.,N),L);W=max(0.,-N);E=max(0.,N-L)
        need(abs(N-(M-W+E))<1e-10*max(1.,abs(N),L),"bounded matched resource identity")
        row={"site":s,"year":y+1,"consumer":c,"observed_fraction":M/L,"full_offset":float(N>=L-1e-12*max(1.,L)),"fixed_loss":L/R0,"new_count":len(F-B),"drop_count":len(B-F),"coverage":cover}
        allrows.append(row)
        if (s,y,c) not in v or (s,y+1,c) not in v:st["missing_visitor_amount"]+=1;continue
        V0,H0=v[s,y,c];V1,H1=v[s,y+1,c]
        if min(V0,V1)<=0:st["nonpositive_visitor_amount"]+=1;continue
        ylog=math.log(V1/V0)
        X=[math.log(V0),math.log1p(H0),math.log(R0),L/R0,cover,math.log1p(len(before)),
           math.log((1+len(after))/(1+len(before))),math.log1p(len(F-B)),math.log1p(W/R0),math.log1p(E/R0),10*M/R0]
        need(np.isfinite(X+[ylog]).all(),"nonfinite matched predictor/outcome")
        rows.append({**row,"x":X,"y":ylog,"symmetric_y":(V1-V0)/(V1+V0),
                    "decline":float(V1<V0),"V0":V0,"V1":V1,"H_change":math.log1p(H1)-math.log1p(H0),
                    "relative_matched_amount":M/R0,"relative_extra_loss":W/R0,"relative_surplus":E/R0,
                    "degree_unchanged":len(before)==len(after)})
    prev=rw.summarize(allrows,["fixed_loss","observed_fraction","full_offset"])
    need(len(allrows)==213 and abs(prev["site_equal_means"]["observed_fraction"]-.32618097114256256)<1e-12,"PR238 accounting replay")
    need(len(rows)+st["missing_visitor_amount"]+st["nonpositive_visitor_amount"]==213,"matched visitor disposition")
    return rows,{"source":receipt,"statuses":dict(st),"previous_213_replayed":True}
def cancellation(rows):
    by=C.defaultdict(list)
    for r in rows:by[r["site"],r["year"]].append(r)
    rr=[]
    for (s,y),v in sorted(by.items()):
        d=np.array([r["V1"]-r["V0"] for r in v])
        A=np.abs(d).sum()
        if A<=1e-12:continue
        L=np.maximum(-d,0).sum();G=np.maximum(d,0).sum()
        q=2*min(L,G)/A
        need(abs(q-(1-abs(d.sum())/A))<1e-12,"visitor cancellation replay")
        rr.append({"site":s,"year":y,"consumer":"cell","visitor_cancellation":q,"visitor_net_change_over_baseline":d.sum()/sum(r["V0"] for r in v),"visitor_loss_fraction":L/sum(r["V0"] for r in v)})
    return rw.summarize(rr,["visitor_cancellation","visitor_net_change_over_baseline","visitor_loss_fraction"])
def prepare(rows,indices,endpoint,pheno=False):
    by=C.defaultdict(list)
    for r in rows:by[r["site"],r["year"]].append(r)
    by={k:rr for k,rr in by.items() if len(rr)>=2}
    sites=C.Counter(s for s,y in by)
    xx=[];yy=[];ww=[];ss=[];cc=[];cellids=[];kept=[]
    for (s,y),rr in sorted(by.items()):
        X=np.array([[r["x"][k] for k in indices]+([r["H_change"]] if pheno else []) for r in rr])
        # Keep the compensation column last, even for the phenology sensitivity.
        if pheno:X=X[:,list(range(X.shape[1]-2))+[X.shape[1]-1,X.shape[1]-2]]
        Y=np.array([r[endpoint] for r in rr])
        xx.append(X-X.mean(0));yy.append(Y-Y.mean());ww.extend([1/(sites[s]*len(rr))]*len(rr))
        ss.extend([s]*len(rr));cc.extend(r["consumer"] for r in rr);cellids.extend([(s,y)]*len(rr));kept.extend(rr)
    if not xx:return None
    return np.vstack(xx),np.concatenate(yy),np.array(ww),np.array(ss),np.array(cc),cellids,kept
def fit(rows,indices,endpoint="y",pheno=False,primary=False):
    d=prepare(rows,indices,endpoint,pheno)
    if d is None:return {"status":"NO_WITHIN_CELL_SUPPORT"}
    X,Y,w,S,Cs,cells,kept=d
    count=support(kept);n=len(Y);nc=len(set(cells));p=X.shape[1]
    scale=np.sqrt(np.average(X*X,axis=0,weights=w))
    active=scale>1e-10
    variable_cells=sum(np.ptp(X[np.array([k==c for k in cells]),-1])>1e-10 for c in set(cells))
    variable_sites=len(set(S[np.abs(X[:,-1])>1e-10]))
    stats={**count,"within_cell_df":n-nc,"variable_offset_cells":int(variable_cells),"variable_offset_sites":variable_sites,"parameters":p,"constant_columns":np.flatnonzero(~active).tolist()}
    # Same-cell association is a distinct estimand, not a relaxed version of the earlier forecasting gate.
    if n<100 or count["sites"]<8 or nc<24 or count["consumer_labels"]<20 or n-nc<p+30 or variable_cells<20 or variable_sites<8 or not active[-1]:
        return {"status":"WITHIN_CELL_SUPPORT_HOLD","support":stats}
    if not active.all():return {"status":"CONSTANT_CONTROL_HOLD","support":stats}
    Z=X/scale
    def solve(weights,check=False):
        A=Z*np.sqrt(weights)[:,None];b=Y*np.sqrt(weights)
        beta,_,rank,sv=np.linalg.lstsq(A,b,rcond=1e-10)
        if rank!=p or sv[-1]<=0 or sv[0]/sv[-1]>1e6:return None
        if check:
            alt=np.linalg.solve(A.T@A,A.T@b)
            need(np.max(np.abs(alt-beta))<1e-7,"independent weighted solver mismatch")
        return beta/scale
    beta=solve(w,True)
    if beta is None:return {"status":"DESIGN_RANK_HOLD","support":stats}
    # Pigeonhole sensitivity with resampled consumer and site labels, re-center the
    # within-cell design under the sampled consumer weights rather than reusing fixed means.
    uniq=np.unique(S);rng=np.random.default_rng(SEED+1);ix=np.searchsorted(uniq,S)
    b=[]
    for draw in rng.integers(0,len(uniq),(BOOT,len(uniq))):
        mult=np.bincount(draw,minlength=len(uniq))
        z=solve(w*mult[ix])
        if z is not None:b.append(z[-1])
    if len(b)<.95*BOOT:return {"status":"BOOTSTRAP_RANK_HOLD","support":stats,"valid_bootstrap":len(b)}
    ci=np.quantile(b,[.025,.975])
    leave_site=[]
    for s in uniq:
        z=solve(w*(S!=s))
        if z is not None:leave_site.append(float(z[-1]))
    # Recompute cell centering and equal-site/year weights after deleting each consumer.
    lc=[]
    for c in np.unique(Cs):
        q=prepare([r for r in rows if r["consumer"]!=c],indices,endpoint,pheno)
        if q is None:continue
        A,b0,w0,*_=q;sd=np.sqrt(np.average(A*A,axis=0,weights=w0))
        if np.any(sd<=1e-10):continue
        z,_,rank,sv=np.linalg.lstsq(A/sd*np.sqrt(w0)[:,None],b0*np.sqrt(w0),rcond=1e-10)
        if rank==p and sv[-1]>0 and sv[0]/sv[-1]<=1e6:lc.append(float(z[-1]/sd[-1]))
    result={"status":"COMPLETE","support":stats,"offset_coefficient":float(beta[-1]),"site_bootstrap95":ci.tolist(),"valid_bootstrap":len(b),
            "leave_site_range":([min(leave_site),max(leave_site)] if leave_site else None),"leave_site_valid":len(leave_site),
            "leave_consumer_range":([min(lc),max(lc)] if lc else None),"leave_consumer_valid":len(lc),
            "all_coefficients":dict(zip([NAMES[i] for i in indices] if not pheno else [NAMES[i] for i in indices[:-1]]+["target_phenology_change",NAMES[indices[-1]]],beta.tolist())),
            "primary_positive":bool(primary and ci[0]>0 and len(leave_site)==len(uniq) and min(leave_site)>0)}
    return result
def main():
    rows,receipt=build()
    desc=rw.summarize(rows,["fixed_loss","observed_fraction","full_offset","decline","y","relative_matched_amount"])
    cats={}
    for label,sel in [("no_positive_offset",lambda r:r["observed_fraction"]<=1e-12),("partial_offset",lambda r:1e-12<r["observed_fraction"]<1-1e-12),("full_offset",lambda r:r["observed_fraction"]>=1-1e-12)]:
        cats[label]=rw.summarize([r for r in rows if sel(r)],["decline","y","fixed_loss","relative_matched_amount"])
    inds=list(range(len(NAMES)))
    return {"status":"COMPLETE","replay":receipt,"matched_descriptives":desc,"visitor_change_by_offset":cats,"visitor_signed_accounting":cancellation(rows),
            "primary_within_site_year":fit(rows,inds,primary=True),
            "secondary_symmetric_visit_change":fit(rows,inds,endpoint="symmetric_y"),
            "secondary_no_contemporary_degree_controls":fit(rows,[i for i in inds if i not in (6,7)]),
            "secondary_full_link_coverage":fit([r for r in rows if r["coverage"]>=1-1e-12],inds),
            "secondary_target_phenology_control":fit(rows,inds,pheno=True),
            "limits":"Retrospective conditional association among both-year recorded consumers losing fixed-link exposure. Abundance is effort-normalized recorded visitors; not population density or persistence. Target-year links and visitor records share detection/effort; adjusting link counts cannot identify causality. Within-cell comparisons are not forecasts; previous PR237 OOF HOLD and PR238 choice-reference FAIL unchanged. Site bootstrap conditional on species roster and one regional programme; species deletion sensitivity not independent species inference. No measured resource flux, causal nutrients, adaptive rewiring, or population rescue."}
if __name__=="__main__":
    out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    try:j=main()
    except Exception as e:j={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (out/"visitor_response.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("VISITOR_RESPONSE",json.dumps(j,allow_nan=False),flush=True)
    if j["status"]!="COMPLETE":raise SystemExit(1)
