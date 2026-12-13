#!/usr/bin/env python3
"""Six native-ID Swiss lake panels. Original count replay, resource partition, held-lake/time diagnostics."""
import collections as C,csv,datetime as dt,io,json,math,pathlib,sys
import numpy as np
import semantics as sem
SEED=20261213
PINS={
"LU":("3.LU_phytoplankton_data.csv","87a1a57f4097312ee2f9913e464044fd0da149c903824fb0491f5e3b7e52eba9","value",28594),
"LZ":("4.LZ_phytoplankton_data.csv","ec2f4eb8fb6236effeae4197823f5c027bc6c30ba658869dc91cfec77676eea1","abundance",26095),
"SE":("5.SE_phytoplankton_data.csv","021673a0b0281f7580f4bf86987e988e2d0da383861134a0ea37159e4b7d04d0","value",12041),
"HA":("6.HA_phytoplankton_data.csv","b7409b57006ff8da30da8369e880475642d609af52759fcf09a47f772e1e4444","value",13793),
"BA":("7.BA_phytoplankton_data.csv","fcc81210074c67725bfb637f4278d0044acf6f0b5d2c549a5c29100a5cb3b0e9","value",12158),
"GR":("8.GR_phytoplankton_data.csv","7af7344aacd3d5ec3d937419105bd1987867aa9a0521b6771875fcdc51d53b39","value",22647)}
META=("0.phytoplankton_meta_database.csv","071786abee7265d45875aa5147d34d5ce895096a0dabeec0118965154e9754b0",1157)
RF=("11.RF_input_data_table.csv","5c78a81318026afa0ba66fa38cb348c6dc1fa3018c36ccd8f164c50026912944",1774)
CHEM=("9.summary_table_lake_chemistry.csv","cb610be2d86819bc632b7c077e0ebad659ce195d4a5d958ef0f48f34fa6644c6",2346)
ZOO=("10.summary_table_lake_zooplankton.csv","96992bcab4d1fd63baa4d4e9cf4e6dceb94a8173f59b4714a0cf4c1457c39d46",3273)
def need(x,msg):
    if not x:raise ValueError(msg)
def read(z,name,h,n,sep=","):
    b=z.read(name);need(sem.a.sha(b)==h,"member hash "+name)
    t,encoding=sem.decode(b);rd=csv.DictReader(io.StringIO(t),delimiter=sep)
    need(len(rd.fieldnames)==len(set(rd.fieldnames)),"duplicate header")
    rr=list(rd);need(len(rr)==n and all(None not in r for r in rr),"source row count/schema "+name)
    return rr
def num(v):
    try:f=float(v)
    except (TypeError,ValueError):return np.nan
    return f if np.isfinite(f) else np.nan
def date(s):return dt.date.fromisoformat(s)
def month(d):return d.year*12+d.month-1
def year(m):return m//12
def usable(s):return s and s.strip().lower() not in {"na","nan","none","unknown","unidentified"} and not any(0xdc80<=ord(x)<=0xdcff for x in s)
def source():
    z=sem.retrieve()
    meta=read(z,*META,sep=";")
    # Exact native id_CH. Conflicting phylum mappings excluded, not fuzzy corrected.
    mm=C.defaultdict(set)
    for r in meta:
        k=r["id_CH"];p=r["phylum"]
        if usable(k) and usable(p):mm[k].add(p.strip().casefold())
    lookup={k:next(iter(v)) for k,v in mm.items() if len(v)==1}
    phyla=sorted(set(lookup.values()))
    need({"bacillariophyta","chlorophyta","cryptophyta"}<=set(phyla),"fixed source phylum identity HOLD")
    rf=read(z,*RF)
    rfd=C.defaultdict(list)
    for r in rf:rfd[(r["lake"],date(r["date"]))].append(num(r["tot.ab"]))
    # Treat every raw positive row as part of original date total, as validated
    # against original total. No attempt to infer absent taxa or use unobserved dates.
    panels={};audit={}
    for lake,(name,h,field,n) in PINS.items():
        raw=read(z,name,h,n);samples=C.defaultdict(lambda:np.zeros((2,len(phyla)+1)))
        keys=C.Counter();missing=C.Counter();lab=C.Counter()
        for r in raw:
            d=date(r["date"]);t=r["taxon"];a=num(r[field]);v=num(r["biov"])
            need(np.isfinite(a) and np.isfinite(v) and a>0 and v>0,"nonpositive original taxon row")
            keys[d,t]+=1;p=lookup.get(t)
            i=phyla.index(p) if p in phyla else len(phyla)
            samples[d][:,i]+=[a,a*v]
            if p is None:missing[t]+=1
            lab[p or "UNKNOWN"]+=1
        # Date-level original count consistency against RF tot.ab, no outcome selection.
        errors=[]
        for d,x in samples.items():
            r=rfd.get((lake,d),[])
            if len(r)==1 and np.isfinite(r[0]) and r[0]>0:
                errors.append(abs(x[0].sum()-r[0])/r[0])
        gate=len(errors)>=50 and np.mean(np.array(errors)<=1e-5)>=.95
        coverage=np.array([1-x[:,-1]/x.sum(1) for x in samples.values()])
        audit[lake]={"raw_rows":len(raw),"dates":len(samples),"duplicated_date_taxon_extra_rows":sum(v-1 for v in keys.values()),"RF_exact_date_matches":len(errors),"RF_count_relative_error_quantiles":np.quantile(errors,[0,.5,.95,1]).tolist() if errors else None,"RF_replay_fraction_1e_5":float(np.mean(np.array(errors)<=1e-5)) if errors else None,"unit_replay_gate":bool(gate),"mapped_phylum_rows":int(len(raw)-sum(missing.values())),"unknown_native_taxon_labels":len(missing),"native_phylum_rows":dict(lab),"count_coverage_median":float(np.median(coverage[:,0])),"derived_volume_coverage_median":float(np.median(coverage[:,1]))}
        if gate:panels[lake]=samples
    print("NATIVE_REPLAY",json.dumps(audit,ensure_ascii=True),flush=True)
    chem=read(z,*CHEM);zoo=read(z,*ZOO)
    # Source measured tables are independently aggregated by calendar month.
    # Do not use author RF's nearest-date assignments or interpolate.
    def env(rows,cols):
        by=C.defaultdict(list)
        for r in rows:
            k=(r["lake"],date(r["date"]));by[k].append(tuple(r[c] for c in cols))
        out=C.defaultdict(list);bad=set();duplicates=conflicts=0
        for (lake,d),rr in sorted(by.items()):
            duplicates+=len(rr)-1
            if len(set(rr))>1:
                conflicts+=1;bad.add((lake,month(d)));continue
            x=[num(v) for v in rr[0]]
            if np.isfinite(x).all():out[lake,month(d)].append(x)
        audit_key="environment_"+cols[0]
        audit[audit_key]={"extra_duplicate_rows":duplicates,"conflicting_date_keys":conflicts,"quarantined_months":len(bad),"available_months":len(set(out)-bad)}
        return {k:np.mean(v,axis=0) for k,v in out.items() if k not in bad}
    for r in zoo:
        d,c,t=(num(r[x]) for x in ("ab.daph","ab.cope","total.ab"))
        need(min(d,c)>0 and abs(d+c-t)<=1e-6*max(1,t),"zoo independent total replay")
    return panels,phyla,env(chem,["mean.po4","mean.t"]),env(zoo,["ab.daph","ab.cope"]),audit
def aggregate(samples,scale,coverage=.9):
    mm=C.defaultdict(list);allmonth=C.defaultdict(int)
    for d,v in samples.items():
        x=v[scale];allmonth[month(d)]+=1
        if x[:-1].sum()/x.sum()>=coverage: mm[month(d)].append(x[:-1])
    # Keep a calendar month only when every available native date meets the coverage gate.
    return {m:np.mean(v,axis=0) for m,v in mm.items() if len(v)==allmonth[m]}
def account(months,mask,env,lake):
    out=[];ph=[]
    for m,x in sorted(months.items()):
        if m-12 not in months:continue
        a=months[m-12];d=x-a;A=float(np.abs(d).sum())
        if A<=0 or min(x.sum(),a.sum())<=0:continue
        f=float(d[mask].sum());o=float(d[~mask].sum());net=f+o
        c=A-abs(net);within=A-abs(f)-abs(o);between=abs(f)+abs(o)-abs(net)
        need(abs(c-within-between)<1e-9*max(A,1) and min(within,between)>=-1e-9*max(A,1),"signed identity")
        row={"month":m,"total":c/A,"within":max(0.,within)/A,"between":max(0.,between)/A,"two_class":between/(abs(f)+abs(o)) if abs(f)+abs(o)>0 else 0.,"opposite":float(f*net<0),"food_decline_total_gain":float(f<0 and net>0),"share_change":float(x[mask].sum()/x.sum()-a[mask].sum()/a.sum())}
        out.append(row)
        if (lake,m) in env and (lake,m-12) in env:
            p,t=env[lake,m];p0,t0=env[lake,m-12]
            if min(p,p0)>=0:
                ph.append({**row,"dp":float(np.log1p(p)-np.log1p(p0)),"dt":float(t-t0),"p0":float(np.log1p(p0)),"f0":float(a[mask].sum()/a.sum())})
    return out,ph
def summary(rows):
    if not rows:return {"pairs":0}
    yy=sorted({year(r["month"]) for r in rows})
    cols=["total","within","between","two_class","opposite","food_decline_total_gain","share_change"]
    x=np.array([[np.mean([r[k] for r in rows if year(r["month"])==y]) for k in cols] for y in yy])
    return {"pairs":len(rows),"years":len(yy),"year_equal_means":dict(zip(cols,x.mean(0).tolist())),"opposite_count":int(sum(r["opposite"] for r in rows)),"food_decline_total_gain_count":int(sum(r["food_decline_total_gain"] for r in rows))}
def p_association(rows):
    # Same-month year-on-year *conditional association*, not causal load or sewage.
    years=sorted({year(r["month"]) for r in rows})
    if len(rows)<40 or len(years)<8:return {"status":"PHOSPHATE_SUPPORT_HOLD","rows":len(rows),"years":len(years)}
    X=np.array([[r["dp"],r["dt"],r["p0"],r["f0"],math.sin(2*math.pi*(r["month"]%12)/12),math.cos(2*math.pi*(r["month"]%12)/12)] for r in rows])
    Y=np.array([r["share_change"] for r in rows])
    w=np.array([1/sum(year(v["month"])==year(r["month"]) for v in rows) for r in rows]);w/=w.mean()
    sd=np.sqrt(np.average((X-np.average(X,axis=0,weights=w))**2,axis=0,weights=w))
    if np.any(sd<=1e-12) or np.std(Y)<=1e-12:return {"status":"CONSTANT_HOLD","rows":len(rows)}
    X=(X-np.average(X,axis=0,weights=w))/sd
    D=np.column_stack([np.ones(len(Y)),X]);a=D*np.sqrt(w)[:,None];b=Y*np.sqrt(w)
    z,_,rank,_=np.linalg.lstsq(a,b,rcond=1e-10)
    if rank!=D.shape[1]:return {"status":"RANK_HOLD","rows":len(rows)}
    check=np.linalg.solve(a.T@a,a.T@b);need(np.max(abs(check-z))<1e-7,"conditional regression replay")
    return {"status":"COMPLETE","rows":len(rows),"years":len(years),"food_share_pp_per_SD_delta_log1p_phosphate":float(100*z[1]),"descriptive_no_independent_lake_ci":True}
def features(months,mask,chem,zoo,lake,lag):
    out=[]
    for m,x in sorted(months.items()):
        if m-12 not in months or (lake,m) not in chem or (lake,m) not in zoo or (lake,m+lag) not in zoo:continue
        a=months[m-12];p,t=chem[lake,m];d,c=zoo[lake,m];d1=zoo[lake,m+lag][0]
        T=x.sum();F=x[mask].sum();T0=a.sum();F0=a[mask].sum()
        if min(T,T0,d,c,d1)<=0 or p<0:continue
        X=[math.log(d),math.log(c),float(t),math.log1p(p),math.sin(2*math.pi*(m%12)/12),math.cos(2*math.pi*(m%12)/12),(year(m)-1980)/40,math.log1p(T),math.log1p(T)-math.log1p(T0),F/T,math.log1p(F)-math.log1p(F0)]
        out.append({"lake":lake,"origin":m,"target":m+lag,"x":X,"y":math.log(d1/d)})
    return out
def forecast(rows):
    if not rows:return {"status":"NO_SUPPORT"}
    X=np.array([r["x"] for r in rows]);Y=np.array([r["y"] for r in rows]);L=np.array([r["lake"] for r in rows]);O=np.array([r["origin"] for r in rows]);T=np.array([r["target"] for r in rows])
    pred=np.full((len(Y),3),np.nan);seen=np.zeros(len(Y),int);folds=[]
    for lake in sorted(set(L)):
        for lo,hi in ((1995,1999),(2000,2004),(2005,2009),(2010,2014)):
            te=np.flatnonzero((L==lake)&(T>=lo*12)&(T<(hi+1)*12))
            if len(te)<10:continue
            tr=np.flatnonzero((L!=lake)&(T<lo*12)&(T<=O[te].min()))
            if len(tr)<100 or len(set(L[tr]))<3:continue
            w=np.array([1/sum(L[tr]==v) for v in L[tr]]);w/=w.mean()
            tmp=[]
            for ix in (list(range(7)),list(range(9)),list(range(11))):
                a=X[np.ix_(tr,ix)];b=X[np.ix_(te,ix)];mu=np.average(a,axis=0,weights=w)
                sd=np.sqrt(np.average((a-mu)**2,axis=0,weights=w))
                if (sd<1e-12).any():break
                a=np.column_stack([np.ones(len(a)),(a-mu)/sd]);b=np.column_stack([np.ones(len(b)),(b-mu)/sd]);P=np.eye(a.shape[1]);P[0,0]=0
                A=a*np.sqrt(w)[:,None];B=Y[tr]*np.sqrt(w)
                beta=np.linalg.solve(A.T@A+P,A.T@B);alt=np.linalg.lstsq(np.vstack([A,P]),np.r_[B,np.zeros(len(P))],rcond=None)[0]
                need(np.max(abs(beta-alt))<1e-8,"independent ridge replay")
                tmp.append(b@beta)
            if len(tmp)!=3:continue
            pred[te]=np.column_stack(tmp);seen[te]+=1
            folds.append({"lake":lake,"years":[lo,hi],"train":len(tr),"test":len(te)})
    need(seen.max()<=1,"duplicate OOF")
    ii=np.flatnonzero(seen==1);counts=C.Counter(L[ii]);good={k for k,v in counts.items() if v>=20};ii=ii[np.isin(L[ii],list(good))]
    sup={"all_rows":len(rows),"held_rows":len(ii),"held_by_lake":dict(C.Counter(L[ii])),"folds":folds}
    if len(ii)<150 or len(good)<4:return {"status":"TIME_LAKE_SUPPORT_HOLD","support":sup}
    loss=[]
    for lake in sorted(good):
        sel=ii[L[ii]==lake];ys=sorted(set(T[sel]//12))
        v=np.array([((Y[sel[T[sel]//12==y],None]-pred[sel[T[sel]//12==y]])**2).mean(0) for y in ys])
        loss.append(v.mean(0))
    loss=np.array(loss);mu=loss.mean(0);need((mu>1e-12).all() and (loss[:,0:2]>1e-12).all(),"MSE reference")
    results={}
    for name,i,j in (("total_over_base",1,0),("food_over_total",2,1),("food_over_base",2,0)):
        g=1-loss[:,i]/loss[:,j]
        results[name]={"equal_lake_gain":float(1-mu[i]/mu[j]),"lake_gains":dict(zip(sorted(good),g.tolist())),"positive_lakes":int((g>0).sum())}
    return {"status":"COMPLETE","support":sup,"MSE":dict(zip(("baseline","total","food"),mu.tolist())),"contrasts":results,"primary_consistent_positive":bool(results["food_over_total"]["positive_lakes"]==len(good) and results["food_over_base"]["positive_lakes"]==len(good)),"descriptive_few_lakes_no_population_CI":True}
def run():
    panels,phyla,chem,zoo,audit=source()
    result={}
    for scale,label in ((0,"cell_density"),(1,"derived_cell_biovolume")):
        months={l:aggregate(v,scale) for l,v in panels.items()}
        for key,names in (("strict",{"bacillariophyta","chlorophyta"}),("broad",{"bacillariophyta","chlorophyta","cryptophyta"})):
            mask=np.array([p in names for p in phyla]);rec={};rs=[]
            for lake,mm in months.items():
                r,p=account(mm,mask,chem,lake);s=summary(r);rec[lake]={"qualified_months":len(mm),"accounting":s,"phosphate_association":p_association(p)}
                if s["pairs"]>=40 and s["years"]>=8:rs.append(s["year_equal_means"])
            f1=[r for lake,mm in months.items() for r in features(mm,mask,chem,zoo,lake,1)]
            f3=[r for lake,mm in months.items() for r in features(mm,mask,chem,zoo,lake,3)]
            result[label+"_"+key]={"by_lake":rec,"qualified_lakes":len(rs),"equal_lake_accounting":{k:float(np.mean([r[k] for r in rs])) for k in rs[0]} if len(rs)>=4 else None,"next_month":forecast(f1),"three_month_sensitivity":forecast(f3)}
    return {"status":"COMPLETE","source_audit":audit,"native_phyla":phyla,"panels":result,"limits":"Six ID-coded lakes only, two name-coded WA/UZ held. Primary cell density on original total-replayed lakes and >=90% known-phylum coverage each source date; derived individual-cell volume density sensitivity, not measured edible biomass or colony size. Within-date source positive counts and matched months only, no missing sample zeros. Food proxy broad taxonomic classes not observed diets. Within-group denominator is phylum-level, not taxon-level; not identical to Washington or NutNet. PO4 association retrospective, no total P or causal sewage. Daphnid density positive conditional sample, not true absence; monthly aggregation of independent measurements, held-lake and earlier-year models, few lakes descriptive. No causal nutrient effects or population persistence."}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    try:r=run()
    except Exception as e:r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (o/"compensation.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n");print("SWISS_COMPENSATION",json.dumps(r,allow_nan=False),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
