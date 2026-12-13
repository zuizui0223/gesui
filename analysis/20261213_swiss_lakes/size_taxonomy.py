#!/usr/bin/env python3
"""Fixed parent cohort: attribute size-composition attenuation to phylum-level shifts.
Centered midpoint allocation; not a causal removal or measured ingestion model."""
import collections as C,itertools as I,json,math,pathlib,sys
import numpy as np
import paired_size as ps
import compensation as cp
import semantics as sem
def need(b,m):
    if not b:raise ValueError(m)
def close(a,b,m):ps.close(a,b,m)
def class_parts(a,b,ph,mask,P):
    # Exact hierarchical midpoint decomposition of abundance-weighted mean size.
    # A group that is not recorded at one endpoint has zero weight; its observed
    # size at the other endpoint is used solely for allocating the composition term.
    n0=a[0,mask].sum();n1=b[0,mask].sum()
    v0=a[1,mask].sum();v1=b[1,mask].sum()
    if min(n0,n1,v0,v1)<=0:return None
    m0=float(v0/n0);m1=float(v1/n1);lm=ps.logmean(m0,m1)
    center=(m0+m1)/2
    z=np.zeros((P,3))
    share_change=np.zeros(P)
    for i in range(P):
        g=mask&(ph==i)
        x0=a[0,g].sum();x1=b[0,g].sum()
        if x0+x1<=0:continue
        p0=x0/n0;p1=x1/n1;share_change[i]=p1-p0
        s0=float(a[1,g].sum()/x0) if x0>0 else float(b[1,g].sum()/x1)
        s1=float(b[1,g].sum()/x1) if x1>0 else s0
        z[i,0]=(p1-p0)*((s0+s1)/2-center)/lm
        if min(x0,x1)>0:
            f=ps.sizeparts(a,b,g);need(f is not None,"group size support")
            close(f[2],s0,"group mean 0");close(f[3],s1,"group mean 1")
            lmg=ps.logmean(s0,s1)
            z[i,1:]=np.array(f[:2])*lmg*(p0+p1)/(2*lm)
        close(z[i,1]+z[i,2],(p0+p1)/2*(s1-s0)/lm,"within-phylum closure")
    close(share_change.sum(),0,"class relative shares close")
    close(z.sum(),math.log(m1/m0),"nested mean-size identity")
    return z,math.log(m1/m0),share_change
def shapley_multiplier(start,parts,index):
    # Exact divided difference of Shapley contribution for a given component,
    # with continuous derivative limit at zero; avoids division by tiny effects.
    h=parts[index];s=0.
    for order in I.permutations(range(len(parts))):
        z=start+sum(parts[j] for j in order[:order.index(index)])
        p=ps.logistic(z)
        if abs(h)<1e-6:
            s+=p*(1-p)*(math.expm1(h)/h if h!=0 else 1.)/(1+p*math.expm1(h))
        else:s+=(ps.logistic(z+h)-p)/h
    return s/math.factorial(len(parts))
def allpairs(monthly,ph,phyla,food,chem,lake,ref):
    tm=np.array([phyla[i] in food for i in ph]);cy=ph==phyla.index("cyanobacteria");P=len(phyla)
    ar,pr,st=ps.pairs(monthly,ph,phyla,food,chem,lake);base=ps.regress(pr)
    rref=ref["association"]
    need(base["status"]==rref["status"]=="COMPLETE" and base["pairs"]==rref["pairs"],"PR248 support replay")
    close(list(base["coefficients_per_SD_phosphate_change"].values()),[rref["coefficients_per_SD_phosphate_change"][k] for k in ps.NAMES],"PR248 coefficients replay")
    ac=ps.agg(ar);need(ac["pairs"]==ref["accounting"]["pairs"],"PR248 pair count")
    for k in ("count","volume","difference"):close(list(ac[k].values()),[ref["accounting"][k][q] for q in ac[k]],"PR248 accounting replay")
    rr=[]
    for r in pr:
        m=r["m"];a=monthly[m-12];b=monthly[m]
        f=class_parts(a,b,ph,tm,P);o=class_parts(a,b,ph,~tm,P)
        need(f is not None and o is not None,"parent positive class support")
        contrib=f[0]-o[0];dc,dv,sr,sc,sw=r["Y"][:5]
        close(contrib.sum(),sr,"relative-size total closure")
        close(contrib[:,:2].sum(),sc,"relative-size sorting closure")
        close(contrib[:,2].sum(),sw,"within label closure")
        v0=math.log(a[1,tm].sum()/a[1,~tm].sum())
        mult=100*shapley_multiplier(v0,[dc,sc,sw],1)
        pp=contrib[:,:2].sum(1)*mult
        close(pp.sum(),r["Y"][9],"grouped Shapley allocation closure")
        # A secondary identical-row contrast, redefining the other class to
        # exclude cyanobacteria. Do not call it a removal intervention.
        nc=~tm&~cy
        fo=ps.sizeparts(a,b,nc);ff=ps.sizeparts(a,b,tm)
        alt=None if fo is None or ff is None else ff[0]+ff[1]-fo[0]-fo[1]
        cyshare=100*(b[0,cy].sum()/b[0,~tm].sum()-a[0,cy].sum()/a[0,~tm].sum())
        allsize=math.log((b[1].sum()/b[0].sum())/(a[1].sum()/a[0].sum()))
        rr.append({**r,"contrib":contrib,"pp":pp,"food_mean_log":f[1],"other_mean_log":o[1],"all_mean_log":allsize,"cyano_share_pp":cyshare,"exclude_cyano_size":alt})
    return rr
def coefficients(rr,phyla):
    P=len(phyla);sup={"pairs":len(rr),"years":len({r["year"] for r in rr})}
    if sup["pairs"]<40 or sup["years"]<8:return {"status":"SUPPORT_HOLD",**sup}
    X=np.array([r["X"] for r in rr])
    Y=np.column_stack([np.array([r["Y"][:5] for r in rr]),np.array([r["contrib"].reshape(-1) for r in rr]),np.array([r["pp"] for r in rr]),np.array([[r[k] for k in ("food_mean_log","other_mean_log","all_mean_log","cyano_share_pp")] for r in rr])])
    freq=C.Counter(r["year"] for r in rr);w=np.array([1/freq[r["year"]] for r in rr])
    mu=np.average(X,axis=0,weights=w);sd=np.sqrt(np.average((X-mu)**2,axis=0,weights=w))
    need((sd>1e-12).all(),"constant source control")
    D=np.column_stack([np.ones(len(X)),(X-mu)/sd]);A=D*np.sqrt(w)[:,None];B=Y*np.sqrt(w)[:,None]
    beta,_,rank,_=np.linalg.lstsq(A,B,rcond=1e-10);need(rank==D.shape[1],"rank failure")
    close(beta,np.linalg.solve(A.T@A,A.T@B),"independent weighted solver")
    z=beta[1];g=z[5:5+3*P].reshape(P,3);pp=z[5+3*P:5+4*P];extra=z[-4:]
    close(g.sum(),z[2],"coefficient relative size closure")
    close(g[:,:2].sum(),z[3],"coefficient sorting closure")
    close(g[:,2].sum(),z[4],"coefficient within-ID closure")
    close(extra[0]-extra[1],z[2],"class means contrast")
    q=ps.regress(rr);need(q["status"]=="COMPLETE","parent regression")
    close(pp.sum(),q["coefficients_per_SD_phosphate_change"]["volume_share_sorting_component_pp"],"Shapley coefficient closure")
    keys=("between_phylum_sorting","within_phylum_native_label_sorting","within_native_label_size")
    out={"status":"COMPLETE",**sup,"relative_size_logratio":float(z[2]),"sorting_pp":float(pp.sum()),"class_size_and_cyano_share":dict(zip(("food_mean_log","other_mean_log","all_mean_log","cyano_share_pp"),extra.tolist())),"phylum_contributions":{p:{**dict(zip(keys,g[i].tolist())),"total_logratio":float(g[i].sum()),"sorting_pp":float(pp[i])} for i,p in enumerate(phyla)}}
    alt=[r for r in rr if r["exclude_cyano_size"] is not None]
    if len(alt)>=40 and len({r["year"] for r in alt})>=8:
        xx=np.array([r["X"] for r in alt]);f=C.Counter(r["year"] for r in alt);ww=np.array([1/f[r["year"]] for r in alt])
        mm=np.average(xx,axis=0,weights=ww);ss=np.sqrt(np.average((xx-mm)**2,axis=0,weights=ww))
        if (ss>1e-12).all():
            aa=np.column_stack([np.ones(len(xx)),(xx-mm)/ss])*np.sqrt(ww)[:,None]
            bb=np.array([[r["Y"][2],r["exclude_cyano_size"]] for r in alt])*np.sqrt(ww)[:,None]
            zz,_,rank,_=np.linalg.lstsq(aa,bb,rcond=1e-10)
            if rank==aa.shape[1]:out["exclude_cyano_same_rows"]={"status":"COMPLETE","pairs":len(alt),"full_relative_size":float(zz[1,0]),"without_cyano_relative_size":float(zz[1,1]),"difference":float(zz[1,1]-zz[1,0])}
    if "exclude_cyano_same_rows" not in out:out["exclude_cyano_same_rows"]={"status":"SUPPORT_HOLD","pairs":len(alt)}
    return out
def pooled(by,phyla):
    vals=[v for v in by.values() if v["status"]=="COMPLETE"]
    need(len(vals)==6,"six lake comparison")
    g={}
    for p in phyla:
        row={}
        for k in vals[0]["phylum_contributions"][p]:
            x=np.array([v["phylum_contributions"][p][k] for v in vals])
            row[k]=float(x.mean())
            if k in ("sorting_pp","total_logratio"):
                row[k+"_negative_lakes"]=int((x<-1e-12).sum())
                row[k+"_leave_one_lake_range"]=[float(min((x.sum()-x)/5)),float(max((x.sum()-x)/5))]
        g[p]=row
    totals={k:float(np.mean([v["class_size_and_cyano_share"][k] for v in vals])) for k in vals[0]["class_size_and_cyano_share"]}
    pp=sum(g[p]["sorting_pp"] for p in phyla)
    close(pp,np.mean([v["sorting_pp"] for v in vals]),"equal lake closure")
    gross=sum(max(-g[p]["sorting_pp"],0) for p in phyla);cy=g["cyanobacteria"]
    share=max(0.,-cy["sorting_pp"])/gross if gross>0 else 0.
    dominance=cy["sorting_pp_negative_lakes"]>=5 and share>=.5 and cy["sorting_pp"]<0
    alt=[v["exclude_cyano_same_rows"] for v in vals]
    return {"equal_lake_phyla":g,"total_sorting_pp":float(pp),"gross_negative_mean_contributions_pp":float(gross),"cyanobacteria_share_of_gross_negative_mean":float(share),"cyanobacteria_dominance_criterion":bool(dominance),"equal_lake_relative_size_logratio":float(np.mean([v["relative_size_logratio"] for v in vals])),"equal_lake_between_phyla_logratio":sum(g[p]["between_phylum_sorting"] for p in phyla),"equal_lake_within_phylum_sorting_logratio":sum(g[p]["within_phylum_native_label_sorting"] for p in phyla),"equal_lake_within_native_label_logratio":sum(g[p]["within_native_label_size"] for p in phyla),"class_size_and_cyano_share":totals,"class_size_signs":{k:sum(v["class_size_and_cyano_share"][k]>0 for v in vals) for k in totals},"exclude_cyano":{k:float(np.mean([v[k] for v in alt])) for k in ("full_relative_size","without_cyano_relative_size","difference")} if all(v["status"]=="COMPLETE" for v in alt) else None}
def metadata_audit(lakes):
    z=sem.retrieve();rows=cp.read(z,*cp.META,sep=";")
    ids=set(t for monthly,taxa,ph in lakes.values() for t in taxa)
    r=[x for x in rows if x["id_CH"] in ids]
    keys=sorted(rows[0].keys())
    def coverage(k):return sum(bool(cp.usable(x[k])) for x in r)
    # Unit sizes in original records checked directly, not inferred from regression.
    variable={}
    for l,(name,h,field,n) in cp.PINS.items():
        a=C.defaultdict(set)
        for x in cp.read(z,name,h,n):
            if x["taxon"] in ids:a[x["taxon"]].add(cp.num(x["biov"]))
        variable[l]={"native_labels":len(a),"labels_with_multiple_recorded_unit_volumes":sum(len(v)>1 for v in a.values())}
    return {"metadata_columns":keys,"matched_native_ids":len(ids),"matched_metadata_rows":len(r),"size_field_nonmissing_rows":coverage("size"),"size_field_literals":dict(C.Counter(x["size"] for x in r if cp.usable(x["size"]))),"potentiallyToxic_nonmissing_rows":coverage("potentiallyToxic"),"potentiallyToxic_literals":dict(C.Counter(x["potentiallyToxic"] for x in r if cp.usable(x["potentiallyToxic"]))),"colony_or_filament_named_fields":[k for k in keys if any(t in k.lower() for t in ("colony","colonial","filament","chain"))],"native_unit_volume_variation":variable,"colony_size_source_gate":"HOLD: original article explicitly uses individual cell volume, no measured colony size; toxicity flag not a feeding measure."}
def main():
    a=np.array([[3.,1.,0.,2.],[6.,10.,0.,4.]])
    b=np.array([[1.,1.,2.,2.],[2.,10.,20.,4.]])
    f=class_parts(a,b,np.array([0,0,1,2]),np.ones(4,bool),3)
    close(f[0].sum(),f[1],"synthetic hierarchy")
    close(f[0][:,2],np.zeros(3),"synthetic fixed sizes")
    lakes,phyla,chem,receipt=ps.native()
    ref=json.loads((pathlib.Path(__file__).resolve().parents[2]/"results/swiss_paired_size_20261213_v0_1.json").read_text())["result"]
    output={}
    for key,food in ps.FOOD.items():
        by={}
        for l,(monthly,taxa,ph) in sorted(lakes.items()):
            rr=allpairs(monthly,ph,phyla,food,chem,l,ref["panels"][key]["lakes"][l])
            by[l]=coefficients(rr,phyla)
        output[key]={"lakes":by,"summary":pooled(by,phyla)}
    return {"status":"COMPLETE","parent_247_248_replayed":True,"source_receipt":receipt,"traits_audit":metadata_audit(lakes),"panels":output,"limits":"Same six lake post-result diagnostic. Centered symmetric phylum composition allocation relative to midpoint class mean; individual contributions depend on allocation convention, sum exact. Shapley sorting term allocated proportionally to signed component on logodds scale (continuous derivative limit). Cyanobacteria dominance defined before fitting as >=5/6 negative and >=50% of gross negative mean phylum contributions; descriptive, not causal. Excluding cyanobacteria changes definition on same rows; not intervention. Native label fixed reference volume, no individual plasticity, colony size, feeding efficiency or causal nutrient/effluent claim. Prior Daphnid forecast FAIL unchanged."}
if __name__=="__main__":
    out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:
        import traceback;traceback.print_exc()
        r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:350]}
    (out/"size_taxonomy.json").write_text(json.dumps(r,indent=2,allow_nan=False,ensure_ascii=True)+"\n")
    print("SIZE_TAXONOMY",json.dumps(r,allow_nan=False,ensure_ascii=True),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
