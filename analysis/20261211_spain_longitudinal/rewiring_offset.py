#!/usr/bin/env python3
"""Separate fixed-link flower loss from observed link-state change; conditional choice reference."""
import collections as C,itertools as I,math,json,pathlib,sys
import numpy as np
import compensation as cp
SEED=20261211
def need(x,msg):
    if not x:raise ValueError(msg)
def support(rows):
    return {"rows":len(rows),"sites":len({r["site"] for r in rows}),"site_years":len({(r["site"],r["year"]) for r in rows}),"consumer_labels":len({r["consumer"] for r in rows})}
def summarize(rows,names):
    if not rows:return {"support":support(rows),"status":"NO_SUPPORT"}
    cells=C.defaultdict(list)
    for r in rows:cells[r["site"],r["year"]].append([r[k] for k in names])
    sites=C.defaultdict(list)
    for (s,y),v in sorted(cells.items()):sites[s].append(np.mean(v,axis=0))
    x=np.array([np.mean(v,axis=0) for s,v in sorted(sites.items())])
    boot=x[np.random.default_rng(SEED).integers(0,len(x),(20000,len(x)))].mean(axis=1)
    return {"support":support(rows),"site_equal_means":dict(zip(names,x.mean(0).tolist())),"site_bootstrap95":dict(zip(names,np.quantile(boot,[.025,.975],axis=0).T.tolist())),"positive_sites":dict(zip(names,(x>1e-12).sum(0).tolist()))}
def frac(net,loss):
    return min(1.,max(0.,net/loss))
def degree_bin(n):
    return 0 if n==0 else 1 if n==1 else 2 if n<=3 else 3
def refs(candidates,new,values,drop,loss,otherdeg):
    cand=sorted(candidates);new=sorted(new);g=len(new)
    need(set(new)<=set(cand) and 0<g<len(cand),"invalid reference support")
    ncomb=math.comb(len(cand),g);need(ncomb<=100000,"reference enumeration exceeds fixed bound")
    observed=sum(values[k] for k in new)
    sig=C.Counter(degree_bin(otherdeg[k]) for k in new)
    z=[];zs=[];amount=[]
    for sel in I.combinations(cand,g):
        mass=sum(values[k] for k in sel);v=frac(mass-drop,loss)
        z.append(v);amount.append(mass)
        if C.Counter(degree_bin(otherdeg[k]) for k in sel)==sig:zs.append(v)
    need(len(z)==ncomb and len(zs)>=1,"reference enumeration identity")
    mean=float(np.mean(z))
    need(abs(np.mean(amount)-g*np.mean([values[k] for k in cand]))<1e-10*max(1.,observed),"independent expected sum identity")
    return {"ref":mean,"excess":frac(observed-drop,loss)-mean,"ref_stratified":float(np.mean(zs)),"excess_stratified":frac(observed-drop,loss)-float(np.mean(zs)),"ncomb":ncomb,"nstrat":len(zs),"ref_span":max(z)-min(z),"strat_span":max(zs)-min(zs),"mass_gain_excess":(observed-np.mean(amount))/sum(values[k] for k in cand)}
def main():
    cp.MEMBERS["Overlap_matrices.csv"]="f8476b5e7cbb3e22b29df3be2c197f5206d9be58ef42c093e0321f2fc39a4492"
    cp.EXPECTED["Overlap_matrices.csv"]=(["Site_ID","Year","Plant_gen_sp","Pollinator_gen_sp"],9901)
    raw=cp.retrieve();old,acc,receipt=cp.build(raw);replay=cp.describe(acc)
    need(receipt["site_years"]==96 and receipt["statuses"]["primary_eligible"]==128 and abs(replay["site_equal_mean"]["gap"]-.14405765008971902)<1e-12,"prior replay mismatch")
    p=cp.table(raw,"Abn_Pheno_P.csv","Plant_gen_sp","AbundanceP","PhenologyP")
    v=cp.table(raw,"Abn_Pheno.csv","Pol_gen_sp","Abundance","Phenology")
    obs=C.defaultdict(set);overlap=C.defaultdict(set);seen=set()
    for name,D in [("Ilist_byyear.csv",obs),("Overlap_matrices.csv",overlap)]:
        seen.clear()
        for r in raw[name]:
            k=(cp.key(r["Site_ID"]),int(r["Year"]),cp.key(r["Pollinator_gen_sp"]));t=cp.key(r["Plant_gen_sp"])
            need(k[1] in cp.YEARS and k+(t,) not in seen,"source edge key drift")
            seen.add(k+(t,));D[k].add(t)
    deg=C.Counter((s,y,t) for (s,y,c),plants in obs.items() for t in plants)
    ss=set(s for s,y,c in obs);sy={(s,y) for s in ss for y in cp.YEARS}
    need({(s,y) for s,y,c in overlap}==sy,"overlap site-year coverage")
    st=C.Counter();rows=[];primary=[];secondary=[]
    for (s,y,c),before in sorted(obs.items()):
        if y>=2022:continue
        st["baseline_consumer_keys"]+=1
        after=obs.get((s,y+1,c))
        if not after:st["not_recorded_next_year"]+=1;continue
        st["observed_both_years"]+=1
        common={t for a,b,t in p if (a,b)==(s,y) and (s,y+1,t) in p}
        values0={t:p[s,y,t][0] for t in common};values={t:p[s,y+1,t][0] for t in common}
        B=before&common;F=after&common
        cover0=len(B)/len(before);cover1=len(F)/len(after)
        if not B or not F:st["no_scored_link_in_either_year"]+=1;continue
        if min(cover0,cover1)<.7:st["link_coverage_HOLD"]+=1;continue
        R0=sum(values0[t] for t in B);R1=sum(values[t] for t in B);R2=sum(values[t] for t in F)
        if R0<=0:st["zero_baseline_flower"]+=1;continue
        loss=R0-R1
        if loss<=1e-12*max(R0,1.):st["no_net_fixed_link_loss"]+=1;continue
        new=F-B;drop=B-F
        newmass=sum(values[t] for t in new);dropmass=sum(values[t] for t in drop);net=newmass-dropmass
        need(abs(R2-R0-(-loss+net))<1e-10*max(1.,R0,R1,R2),"link-state identity")
        r={"site":s,"year":y+1,"consumer":c,"fixed_loss":loss/R0,"link_state_delta":net/R0,"observed_fraction":frac(net,loss),"gain_only_fraction":frac(newmass,loss),"any_offset":float(net>0),"full_offset":float(net>=loss-1e-12*max(1.,loss)),"new_count":len(new),"drop_count":len(drop),"coverage":min(cover0,cover1),"permanent_visitor":(s,y,c) in v and (s,y+1,c) in v}
        rows.append(r);st["loss_accounting_rows"]+=1
        if not new:st["no_new_scored_link"]+=1;continue
        # All feasible new links must be observed floral labels with independent both-year counts.
        # Source overlap is the author's phenological-coexistence reference, not confirmed feeding.
        pool={t for t in common-B if values[t]>0 and deg[s,y+1,t]>0}
        if not new<=pool:st["new_link_outside_positive_pool"]+=1;continue
        otherdeg={t:deg[s,y+1,t]-int(t in F) for t in pool}
        # Secondary unrestricted observed plant pool, not a replacement for phenology support.
        if len(pool)>len(new):
            q=dict(r);q.update(refs(pool,new,values,dropmass,loss,otherdeg));secondary.append(q)
        feasible=pool&overlap.get((s,y+1,c),set())
        if not new<=feasible:st["new_link_outside_source_overlap"]+=1;continue
        if len(feasible)<=len(new):st["no_overlap_choice_alternative"]+=1;continue
        q=dict(r);q.update(refs(feasible,new,values,dropmass,loss,otherdeg))
        primary.append(q);st["eligible_reference_rows"]+=1
    # Explicit pre-fixed minimums for empirical reference contrast. Null is conditional,
    # not a randomization p-value or evidence that link changes were adaptive.
    metrics=["observed_fraction","ref","excess","ref_stratified","excess_stratified","mass_gain_excess"]
    prim=summarize(primary,metrics);info=sum(r["ref_span"]>1e-12 for r in primary)
    prim["informative_rows"]=info;prim["stratified_informative_rows"]=sum(r["strat_span"]>1e-12 for r in primary)
    g=prim["support"];passed=g["rows"]>=40 and g["sites"]>=8 and g["site_years"]>=24 and g["consumer_labels"]>=20 and info>=20
    prim["status"]="REFERENCE_COMPLETE" if passed else "REFERENCE_SUPPORT_HOLD"
    prim["primary_supported"]=bool(passed and prim.get("site_bootstrap95",{}).get("excess",[-1])[0]>0)
    account=summarize(rows,["fixed_loss","link_state_delta","observed_fraction","gain_only_fraction","any_offset","full_offset"])
    account["n_with_any_new_link"]=sum(r["new_count"]>0 for r in rows);account["n_equal_new_dropped"]=sum(r["new_count"]==r["drop_count"] and r["new_count"]>0 for r in rows)
    return {"status":"COMPLETE","prior_accounting_replayed":True,"source":receipt,"statuses":dict(st),"accounting":account,"primary_overlap_choice":prim,"secondary_observed_plant_choice":summarize(secondary,metrics),"secondary_full_link_coverage":summarize([r for r in primary if r["coverage"]>=1-1e-12],metrics),"secondary_equal_link_degree":summarize([r for r in primary if r["new_count"]==r["drop_count"]],metrics),"secondary_permanent_visitors":summarize([r for r in primary if r["permanent_visitor"]],metrics),"limits":"Effort-normalized flower counts for permanent species, observed link changes in consumers detected in both years. Annual presence is not true ecological rewiring; quantity is unweighted potential flower exposure not nectar, flux, abundance or population persistence. Reference fixes observed lost links and gain count; conditional on target-year observations, not prospective choice or causal inference. Site bootstrap descriptive conditional on single regional study. Prior OOF HOLD preserved."}
if __name__=="__main__":
    # Known truth: lost 4 units; observed new 6 versus alternative 2, fixed dropped 1.
    z=refs({"a","b"},{"a"},{"a":6.,"b":2.},1.,4.,{"a":1,"b":1})
    need(abs(z["ref"]-.625)<1e-12 and abs(z["excess"]-.375)<1e-12,"synthetic reference failure")
    out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (out/"rewiring_offset.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n");print("REWIRING_OFFSET",json.dumps(r,allow_nan=False),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
