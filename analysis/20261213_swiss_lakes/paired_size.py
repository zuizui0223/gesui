#!/usr/bin/env python3
"""Matched date/count/volume decomposition; no consumer forecast refit."""
import collections as C, itertools as I, json, math, pathlib, sys
import numpy as np
import compensation as parent
import semantics as sem
def need(b,msg):
    if not b:raise ValueError(msg)
FOOD={"strict":{"bacillariophyta","chlorophyta"},"broad":{"bacillariophyta","chlorophyta","cryptophyta"}}
def close(a,b,msg):
    need(np.allclose(a,b,rtol=1e-9,atol=1e-10),msg)
def native():
    panels,phyla,chem,zoo,audit=parent.source()
    ref=json.loads((pathlib.Path(__file__).resolve().parents[2]/"results/swiss_lakes_compensation_20261213_v0_1.json").read_text())["result"]
    # Replay all previous lake × definition × quantity accounting and phosphate slopes.
    for scale,lab in [(0,"cell_density"),(1,"derived_cell_biovolume")]:
        for key,food in FOOD.items():
            mask=np.array([p in food for p in phyla])
            for l,s in panels.items():
                rows,p=parent.account(parent.aggregate(s,scale),mask,chem,l)
                a=parent.summary(rows);b=ref["panels"][lab+"_"+key]["by_lake"][l]
                need(a["pairs"]==b["accounting"]["pairs"],"parent pairs")
                close(list(a["year_equal_means"].values()),[b["accounting"]["year_equal_means"][k] for k in a["year_equal_means"]],"parent accounting")
                q=parent.p_association(p);v=b["phosphate_association"]
                need(q["status"]==v["status"],"parent PO4 gate")
                if q["status"]=="COMPLETE":close(q["food_share_pp_per_SD_delta_log1p_phosphate"],v["food_share_pp_per_SD_delta_log1p_phosphate"],"parent PO4 coefficient")
    z=sem.retrieve();meta=parent.read(z,*parent.META,sep=";")
    mm=C.defaultdict(set)
    for r in meta:
        if parent.usable(r["id_CH"]) and parent.usable(r["phylum"]):mm[r["id_CH"]].add(r["phylum"].strip().casefold())
    lookup={k:next(iter(v)) for k,v in mm.items() if len(v)==1}
    lakes={};receipts={}
    for l,(name,h,field,n) in parent.PINS.items():
        need(l in panels,"parent native replay gate")
        rows=parent.read(z,name,h,n)
        taxa=sorted({r["taxon"] for r in rows if r["taxon"] in lookup})
        ix={t:i for i,t in enumerate(taxa)}
        mat=C.defaultdict(lambda:np.zeros((2,len(taxa))))
        ph=np.array([phyla.index(lookup[t]) for t in taxa])
        for r in rows:
            if r["taxon"] not in ix:continue
            d=parent.date(r["date"]);a=parent.num(r[field]);v=parent.num(r["biov"])
            need(a>0 and v>0 and np.isfinite(a*v),"source amounts")
            mat[d][:,ix[r["taxon"]]]+=np.array([a,a*v])
        ndate=C.Counter(parent.month(d) for d in panels[l]);group=C.defaultdict(list)
        n_joint=0
        for d,x in panels[l].items():
            if np.any(x[:,:-1].sum(1)/x.sum(1)<.9):continue
            n_joint+=1
            a=mat[d]
            for s in (0,1):
                close(np.bincount(ph,weights=a[s],minlength=len(phyla)),x[s,:-1],"native exact aggregation")
            group[parent.month(d)].append(a)
        monthly={m:np.mean(v,axis=0) for m,v in group.items() if len(v)==ndate[m]}
        a0=parent.aggregate(panels[l],0);a1=parent.aggregate(panels[l],1)
        need(set(monthly)==set(a0)&set(a1),"joint month support differs")
        for m,a in monthly.items():
            for s,v in enumerate((a0[m],a1[m])):
                close(np.bincount(ph,weights=a[s],minlength=len(phyla)),v,"joint monthly phylum identity")
        lakes[l]=(monthly,taxa,ph)
        receipts[l]={"native_dates":len(panels[l]),"joint_qualified_dates":n_joint,"joint_months":len(monthly),"count_months":len(a0),"volume_months":len(a1),"native_id_labels":len(taxa)}
    return lakes,phyla,chem,receipts
def partition(a,b,mask):
    d=b-a;A=float(abs(d).sum())
    if A<=0:return None
    f=float(d[mask].sum());o=float(d[~mask].sum());n=f+o
    w=A-abs(f)-abs(o);q=abs(f)+abs(o)-abs(n)
    need(min(w,q)>=-1e-9*max(A,1),"negative cancellation")
    need(abs(w+q-(A-abs(n)))<=1e-10*max(A,1),"signed identity scaled to absolute total change")
    return np.array([(w+q)/A,max(w,0)/A,max(q,0)/A,float(f*n<0),float(f<0 and n>0)])
def logmean(a,b):
    if abs(b-a)<=1e-10*max(a,b):return (a+b)/2
    return (b-a)/(math.log(b)-math.log(a))
def sizeparts(a,b,mask):
    """Changes in log mean recorded unit volume within one resource class.
    At an endpoint where a native label is unrecorded its weight is zero;
    use the other endpoint's observed size only for the algebraic split.
    Thus arrival/departure is compositional, not an invented size change.
    """
    n0,n1=a[0,mask],b[0,mask];v0,v1=a[1,mask],b[1,mask]
    if min(n0.sum(),n1.sum(),v0.sum(),v1.sum())<=0:return None
    u=(n0+n1)>0
    n0,n1,v0,v1=n0[u],n1[u],v0[u],v1[u]
    s0=np.divide(v0,n0,out=np.zeros_like(v0),where=n0>0)
    s1=np.divide(v1,n1,out=np.zeros_like(v1),where=n1>0)
    s0[n0==0]=s1[n0==0];s1[n1==0]=s0[n1==0]
    p0=n0/n0.sum();p1=n1/n1.sum()
    m0=float(np.dot(p0,s0));m1=float(np.dot(p1,s1))
    comp=float(np.dot(p1-p0,(s0+s1)/2))
    within=float(np.dot((p0+p1)/2,s1-s0))
    close(comp+within,m1-m0,"midpoint native-label decomposition")
    lm=logmean(m0,m1);c=comp/lm;w=within/lm
    close(c+w,math.log(m1/m0),"log mean size identity")
    return c,w,m0,m1
def logistic(x):
    return 1/(1+math.exp(-x)) if x>=0 else math.exp(x)/(1+math.exp(x))
def shapley(start,parts):
    s=np.zeros(len(parts))
    for order in I.permutations(range(len(parts))):
        x=start
        for i in order:
            s[i]+=logistic(x+parts[i])-logistic(x);x+=parts[i]
    s/=math.factorial(len(parts));close(s.sum(),logistic(start+sum(parts))-logistic(start),"Shapley closure")
    return s
NAMES=["count_logodds","volume_logodds","relative_size_logratio","sorting_logratio","within_label_logratio","count_share_pp","volume_share_pp","share_difference_pp","volume_share_count_component_pp","volume_share_sorting_component_pp","volume_share_within_label_component_pp"]
def pairs(monthly,ph,phyla,food,chem,lake):
    tm=np.array([phyla[i] in food for i in ph]);pm=np.array([p in food for p in phyla])
    acc=[];rr=[];st=C.Counter()
    for m,b in sorted(monthly.items()):
        if m-12 not in monthly:continue
        a=monthly[m-12];st["joint_annual_month_pairs"]+=1
        A=np.stack([np.bincount(ph,weights=x,minlength=len(phyla)) for x in a]);B=np.stack([np.bincount(ph,weights=x,minlength=len(phyla)) for x in b])
        ca=partition(A[0],B[0],pm);va=partition(A[1],B[1],pm)
        if ca is not None and va is not None:
            acc.append({"year":m//12,"count":ca,"volume":va,"difference":va-ca})
        f=sizeparts(a,b,tm);o=sizeparts(a,b,~tm)
        if f is None or o is None:st["zero_resource_class_endpoint"]+=1;continue
        c0=math.log(a[0,tm].sum()/a[0,~tm].sum());c1=math.log(b[0,tm].sum()/b[0,~tm].sum())
        v0=math.log(a[1,tm].sum()/a[1,~tm].sum());v1=math.log(b[1,tm].sum()/b[1,~tm].sum())
        dc=c1-c0;dv=v1-v0
        sc=f[0]-o[0];sw=f[1]-o[1];sr=sc+sw
        close(dv,dc+sr,"food volume logodds identity")
        close(v0-c0,math.log(f[2]/o[2]),"initial relative size identity")
        cn=100*(logistic(c1)-logistic(c0));vn=100*(logistic(v1)-logistic(v0))
        sh=100*shapley(v0,[dc,sc,sw])
        close(vn,sh.sum(),"volume share closure")
        st["positive_both_resource_classes"]+=1
        if (lake,m) not in chem or (lake,m-12) not in chem:st["missing_paired_chemistry"]+=1;continue
        p,t=chem[lake,m];p0,t0=chem[lake,m-12]
        if min(p,p0)<0:st["negative_phosphate"]+=1;continue
        rr.append({"year":m//12,"m":m,"X":[math.log1p(p)-math.log1p(p0),t-t0,math.log1p(p0),c0,v0-c0,math.sin(2*math.pi*(m%12)/12),math.cos(2*math.pi*(m%12)/12)],"Y":[dc,dv,sr,sc,sw,cn,vn,vn-cn,*sh]})
    return acc,rr,dict(st)
def agg(rows):
    if not rows:return {"pairs":0}
    years=sorted(set(r["year"] for r in rows));out={"pairs":len(rows),"years":len(years)}
    for k in ["count","volume","difference"]:
        x=np.array([np.mean([r[k] for r in rows if r["year"]==y],axis=0) for y in years]).mean(0)
        out[k]=dict(zip(["total","within","between","opposite","food_decline_total_gain"],x.tolist()))
    return out
def regress(rr):
    years=sorted(set(r["year"] for r in rr));sup={"pairs":len(rr),"years":len(years)}
    if len(rr)<40 or len(years)<8:return {"status":"SUPPORT_HOLD",**sup}
    X=np.array([r["X"] for r in rr]);Y=np.array([r["Y"] for r in rr])
    freq=C.Counter(r["year"] for r in rr);w=np.array([1/freq[r["year"]] for r in rr]);w/=w.mean()
    mu=np.average(X,axis=0,weights=w);sd=np.sqrt(np.average((X-mu)**2,axis=0,weights=w))
    if (sd<=1e-12).any():return {"status":"CONSTANT_CONTROL_HOLD",**sup}
    D=np.column_stack([np.ones(len(X)),(X-mu)/sd]);A=D*np.sqrt(w)[:,None];B=Y*np.sqrt(w)[:,None]
    beta,_,rank,_=np.linalg.lstsq(A,B,rcond=1e-10)
    if rank!=D.shape[1]:return {"status":"RANK_HOLD",**sup}
    close(beta,np.linalg.solve(A.T@A,A.T@B),"independent weighted solver")
    z=beta[1]
    close(z[1],z[0]+z[2],"regression logodds closure");close(z[2],z[3]+z[4],"regression size closure")
    close(z[7],z[6]-z[5],"regression share contrast closure");close(z[6],z[8:11].sum(),"regression Shapley closure")
    return {"status":"COMPLETE",**sup,"coefficients_per_SD_phosphate_change":dict(zip(NAMES,z.tolist()))}
def main():
    # Synthetic: identical taxon sizes across endpoints imply zero within-label term.
    a=np.array([[3.,1.,0.],[6.,10.,0.]]);b=np.array([[1.,1.,2.],[2.,10.,20.]])
    f=sizeparts(a,b,np.array([1,1,1],bool))
    close(f[1],0.,"synthetic pure turnover");close(f[0],math.log(f[3]/f[2]),"synthetic closure")
    lakes,phyla,chem,receipt=native();res={}
    for key,food in FOOD.items():
        rr={};c=[];s=[]
        for lake,(monthly,taxa,ph) in sorted(lakes.items()):
            ar,pr,st=pairs(monthly,ph,phyla,food,chem,lake)
            ac=agg(ar);fit=regress(pr);rr[lake]={"accounting":ac,"association":fit,"support":st}
            if ac["pairs"]>=40 and ac["years"]>=8:c.append(ac)
            if fit["status"]=="COMPLETE":s.append(fit["coefficients_per_SD_phosphate_change"])
        eq={k:{q:float(np.mean([r[k][q] for r in c])) for q in c[0][k]} for k in ("count","volume","difference")} if len(c)>=4 else None
        assoc={k:float(np.mean([r[k] for r in s])) for k in NAMES} if len(s)==6 else None
        signs={k:{"positive":sum(r[k]>1e-12 for r in s),"negative":sum(r[k]<-1e-12 for r in s)} for k in NAMES}
        atten=sum(r["count_logodds"]>0 and r["relative_size_logratio"]<0 for r in s)
        res[key]={"lakes":rr,"accounting_lakes":len(c),"association_lakes":len(s),"equal_lake_accounting":eq,"equal_lake_coefficients":assoc,"coefficient_signs":signs,"count_positive_size_negative_lakes":atten,"descriptive_attenuation_consistent":bool(len(s)==6 and atten>=5 and assoc["relative_size_logratio"]<0)}
    return {"status":"COMPLETE","source_receipt":receipt,"parent_accounting_and_phosphate_replayed":True,"panels":res,"limits":"Post-result diagnostic on same six lakes; both measures exactly same dates, known-phylum native ID roster and >=90% coverage by both weights. Counts times reported unit biovolume is a derived quantity; within-ID size variation is not individual plasticity, native IDs not always species. Recorded non-occurrence in an existing sample not true absence. Food taxonomy proxy not measured diet. Exact arithmetic decomposition, association not causal mediation; six descriptive lakes, no population CI, no new forecast. Same outcome-blind chemistry quarantine as parent; prior forecast FAIL remains."}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (o/"paired_size.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("PAIRED_SIZE",json.dumps(r,allow_nan=False),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
