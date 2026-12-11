#!/usr/bin/env python3
"""Independent event-count reference for observation-driven degree--count association.
No ecological outcome is used for choosing source panels or thresholds.
"""
import collections as C,csv,datetime as dt,gzip,hashlib,io,json,math,pathlib,re,sys,urllib.request
import numpy as np
PIN="31716d21d5aad8c27c1d91dd0620149ef42e8836"
BASE=f"https://raw.githubusercontent.com/joseblanuza/EuPPollNet/{PIN}/Data/3_Final_data/"
PINS={"Interaction_data.csv.gz":(2373239,"876db2c6fc2aec465be0b69f735922800f202bb2","6e4e5399338d530462d8683b53a5e564d48e287e423be420c07d8046815ef38a"),
"Metadata.csv":(28483,"f9708e2f2b142ab2437a8be9d16e33aaefdef0ed","adb396f31e7e7e3257425872b92d56c1051ca05849c6228a39675a71364d4833")}
METHODS={"transect","plot","random_census"}
M=10;B=199;SEED=20261211
def need(x,msg):
    if not x:raise ValueError(msg)
def read(name):
    n,g,h=PINS[name];req=urllib.request.Request(BASE+name,headers={"User-Agent":"academic observation reference audit/1.0"})
    with urllib.request.urlopen(req,timeout=90) as r:b=r.read(n+1)
    need(len(b)==n and hashlib.sha1(b"blob "+str(n).encode()+b"\0"+b).hexdigest()==g and hashlib.sha256(b).hexdigest()==h,"source bytes drift "+name)
    s=(gzip.decompress(b) if name.endswith(".gz") else b).decode("utf-8-sig",errors="surrogateescape")
    return csv.DictReader(io.StringIO(s)),sum(0xDC80<=ord(c)<=0xDCFF for c in s)
def corrupted(r):return any(0xDC80<=ord(c)<=0xDCFF for x in r.values() for c in str(x or ""))
def valid(x):return bool(x and x.strip().casefold() not in {"na","nan","null","none","unknown"})
def tokens(s):
    s=s.strip().lower()
    z=set(re.findall(r"10\.\d{4,9}/[^\s;]+",s))
    z|={x.rstrip("/") for x in re.findall(r"https?://(?:zenodo\.org/records/\d+|hdl\.handle\.net/[^\s;]+)",s)}
    return z
def source():
    md,err=read("Metadata.csv");need(err==0,"metadata encoding")
    src=C.defaultdict(set);methods=C.defaultdict(set)
    for r in md:
        s=r["Study_id"];src[s]|=tokens(r["DOI"]);methods[s,int(r["Year"])].add(r["Sampling_method"].strip().casefold())
    need(len(src)==54,"metadata study count")
    # Components group shared published identifiers; unresolvable provenance excluded.
    parts={s:{s} for s,t in src.items() if t}
    for s in sorted(parts):
        for t in sorted(parts):
            if src[s]&src[t]:
                z=parts[s]|parts[t]
                for q in z:parts[q]=z
    groups={s:min(v) for s,v in parts.items()}
    reader,err=read("Interaction_data.csv.gz")
    required={"Study_id","Network_id","Latitude","Longitude","Date","Sampling_method","Interaction","Plant_accepted_name","Plant_rank","Pollinator_accepted_name","Pollinator_rank"}
    need(required<=set(reader.fieldnames),"source columns")
    st=C.Counter();quarantine=set();by=C.defaultdict(lambda:C.defaultdict(lambda:[0,C.Counter()]))
    allmethods=C.defaultdict(set);rankhist=C.Counter()
    for r in reader:
        st["raw_rows"]+=1;s=r["Study_id"]
        if corrupted(r):
            need(valid(s) and not corrupted({"s":s}),"corrupted study key")
            quarantine.add(s);st["corrupt_rows"]+=1;continue
        if s not in groups:st["unresolved_source"]+=1;continue
        try:d=dt.date.fromisoformat(r["Date"][:10]);lat=float(r["Latitude"]);lon=float(r["Longitude"])
        except (ValueError,TypeError):st["bad_date_or_coord"]+=1;continue
        if not(-90<=lat<=90 and -180<=lon<=180) or not valid(r["Network_id"]):st["bad_date_or_coord"]+=1;continue
        # Author code imputes absent month/day as 1: conservatively exclude every first-of-month date.
        if d.day==1:st["first_day_excluded"]+=1;continue
        m=r["Sampling_method"].strip().casefold();site=(s,r["Network_id"],lat,lon)
        allmethods[site,d.year].add(m)
        if m not in METHODS or methods[s,d.year]!={m}:st["method_excluded"]+=1;continue
        need(float(r["Interaction"])==1.,"not one-record-expanded unit")
        a=by[site,m,d.year][d];a[0]+=1
        pr=r["Plant_rank"].strip().casefold();vr=r["Pollinator_rank"].strip().casefold()
        rankhist[pr,vr]+=1
        p=r["Plant_accepted_name"];v=r["Pollinator_accepted_name"]
        if pr!="species" or vr!="species" or not valid(p) or not valid(v):st["not_species_pair"]+=1;continue
        a[1][v,p]+=1;st["species_pair_rows"]+=1
    need(st["raw_rows"]==623476,"row count drift")
    kept={k:v for k,v in by.items() if k[0][0] not in quarantine and allmethods[k[0],k[2]]=={k[1]}}
    return kept,groups,{"source_pins":PINS,"source_counts":dict(st),"invalid_utf8_bytes":err,"quarantined_studies":sorted(quarantine),"rank_pairs":dict(("|".join(k),v) for k,v in rankhist.items()),"candidate_site_years":len(kept),"published_identifier_groups":len(set(groups.values()))}
def combine(data,dates):
    out=C.defaultdict(lambda:C.defaultdict(C.Counter));n=0;r=0
    for d in dates:
        a,cc=data[d];n+=a;r+=sum(cc.values())
        for (v,p),k in cc.items():out[v][d.month][p]+=k
    return out,n,r
def get_cases(data,groups,panel):
    info=C.Counter();rows=[]
    for (site,method,y),A in sorted(data.items()):
        if panel=="annual":
            Q=data.get((site,method,y+1))
            if Q is None:continue
            months={d.month for d in A}&{d.month for d in Q}
            if len(months)<2:info["fewer_than_two_common_months"]+=1;continue
            a=sorted(d for d in A if d.month in months);b=sorted(d for d in Q if d.month in months)
            Bdata=Q
        else:
            a=[];b=[]
            for month in sorted({d.month for d in A}):
                dd=sorted(d for d in A if d.month==month)
                if len(dd)<2:continue
                if month%2:a.extend(dd[::2]);b.extend(dd[1::2])
                else:b.extend(dd[::2]);a.extend(dd[1::2])
            Bdata=A
        info["candidate_pairs"]+=1
        if min(len(a),len(b))<3:info["fewer_than_three_observed_dates_each"]+=1;continue
        u,n0,r0=combine(A,a);v,n1,r1=combine(Bdata,b)
        if min(n0,n1)==0 or min(r0/n0,r1/n1)<.8:info["taxon_coverage_HOLD"]+=1;continue
        cell=(site,method,y);tmp=[]
        for c in sorted(set(u)&set(v)):
            z0,z1=u[c],v[c];N0=sum(sum(z.values()) for z in z0.values());N1=sum(sum(z.values()) for z in z1.values())
            if min(N0,N1)<M:info["consumer_below_fixed_draw"]+=1;continue
            plants=sorted({p for z in list(z0.values())+list(z1.values()) for p in z})
            if len(plants)<2:info["single_pooled_partner"]+=1;continue
            ms=sorted(set(z0)|set(z1));X=np.array([[z0[m][p] for p in plants] for m in ms],dtype=np.int64);Y=np.array([[z1[m][p] for p in plants] for m in ms],dtype=np.int64)
            need(X.sum()==N0 and Y.sum()==N1,"count assembly identity")
            tmp.append({"group":groups[site[0]],"site":site,"cell":cell,"consumer":c,"X":X,"Y":Y,"informative":any(x.sum()>0 and z.sum()>0 and np.count_nonzero(x+z)>1 for x,z in zip(X,Y))})
        if len(tmp)<2:info["pair_below_two_consumers"]+=1;continue
        rows.extend(tmp);info["qualified_pairs"]+=1
    return rows,dict(info)
def absence(counts,n):
    # Exact no-hit probability under m draws without replacement.
    need(n>=M,"fixed-draw support")
    a=np.ones_like(counts,dtype=float)
    for j in range(M):a*=np.maximum(n-counts-j,0)/(n-j)
    return a
def feature(a,b):
    n0=int(a[0].sum());n1=int(b[0].sum())
    need((a.sum(1)==n0).all() and (b.sum(1)==n1).all(),"reference count changed")
    d0=(a>0).sum(1);d1=(b>0).sum(1)
    new=((a==0)&(b>0)).sum(1)
    u=absence(a,n0);v=absence(b,n1)
    e0=(1-u).sum(1);e1=(1-v).sum(1);enew=(u*(1-v)).sum(1)
    need((e0<=M+1e-9).all() and (e1<=M+1e-9).all(),"fixed draw expectation")
    return np.column_stack([np.full(len(a),math.log(n0)),np.log1p(d0),np.log1p(e0),np.log((1+d1)/(1+d0)),np.log1p(new),np.log((1+e1)/(1+e0)),np.log1p(enew)])
def build_features(rows):
    rng=np.random.default_rng(SEED);out=[];y=[]
    for r in rows:
        x,z=r["X"],r["Y"];p=x.shape[1]
        aa=np.zeros((B+1,p),dtype=np.int64);bb=aa.copy()
        aa[0]=x.sum(0);bb[0]=z.sum(0)
        for a,b in zip(x,z):
            total=a+b;n=int(a.sum());nt=int(total.sum())
            if n==0:bb[1:]+=total
            elif n==nt:aa[1:]+=total
            else:
                sim=rng.multivariate_hypergeometric(total,n,size=B)
                aa[1:]+=sim;bb[1:]+=total-sim
        out.append(feature(aa,bb));y.append(math.log(bb[0].sum()/aa[0].sum()))
    return np.stack(out,axis=1),np.array(y)
def fit(rows):
    sites=sorted({r["site"] for r in rows});groups=sorted({r["group"] for r in rows});cells=sorted({r["cell"] for r in rows})
    coord={r["site"][2:] for r in rows}
    support={"rows":len(rows),"source_groups":len(groups),"sites":len(sites),"coordinate_pairs":len(coord),"cells":len(cells),"consumer_labels":len({r["consumer"] for r in rows}),"informative_rows":sum(r["informative"] for r in rows),"rows_by_group":dict(C.Counter(r["group"] for r in rows))}
    if len(rows)<100 or len(groups)<5 or len(coord)<12 or len(cells)<20 or support["informative_rows"]<30:return {"status":"SOURCE_SUPPORT_HOLD","support":support}
    group=np.array([r["group"] for r in rows]);site=np.array([sites.index(r["site"]) for r in rows]);cell=np.array([cells.index(r["cell"]) for r in rows])
    coords=[r["site"][2:] for r in rows]
    folds=[]
    for g in groups:
        te=np.flatnonzero(group==g);co={coords[i] for i in te}
        tr=np.array([i for i in range(len(rows)) if group[i]!=g and coords[i] not in co],int)
        if len(tr)<60 or len(set(group[tr]))<4:return {"status":"TRAINING_SUPPORT_HOLD","support":support,"held_group":g}
        folds.append((tr,te))
    X,Y=build_features(rows)
    w=np.zeros(len(rows))
    for g in groups:
        i=np.flatnonzero(group==g);sset=set(site[i])
        for s in sset:
            j=i[site[i]==s];cs=set(cell[j])
            for k in cs:
                ii=j[cell[j]==k];w[ii]=1/(len(sset)*len(cs)*len(ii))
    for k in range(len(cells)):
        ii=np.flatnonzero(cell==k);X[:,ii]-=X[:,ii].mean(1,keepdims=True);Y[ii]-=Y[ii].mean()
    need(all(abs(w[group==g].sum()-1)<1e-10 for g in groups),"hierarchical weights")
    mods=[[0,1,2],[0,1,2,3,4],[0,1,2,5,6]]
    pred=np.full((B+1,len(rows),3),np.nan)
    for tr,te in folds:
        # Equal weights over retained training source groups after coordinate purge.
        wt=w[tr].copy()
        for g in set(group[tr]):wt[group[tr]==g]/=wt[group[tr]==g].sum()
        wt/=wt.mean()
        for j,ix in enumerate(mods):
            a=X[:,tr][:,:,ix];z=X[:,te][:,:,ix]
            scale=np.sqrt(np.einsum("bni,n->bi",a*a,wt)/wt.sum());scale[scale<1e-12]=1
            a=a/scale[:,None,:];z=z/scale[:,None,:]
            lhs=np.einsum("bni,n,bnj->bij",a,wt,a)+np.eye(len(ix))[None]
            rhs=np.einsum("bni,n,n->bi",a,wt,Y[tr])
            beta=np.linalg.solve(lhs,rhs[:,:,None])[:,:,0]
            check=np.linalg.lstsq(np.vstack([a[0]*np.sqrt(wt)[:,None],np.eye(len(ix))]),np.r_[Y[tr]*np.sqrt(wt),np.zeros(len(ix))],rcond=None)[0]
            need(np.max(abs(check-beta[0]))<1e-8,"independent ridge solver")
            pred[:,te,j]=np.einsum("bni,bi->bn",z,beta)
    need(np.isfinite(pred).all(),"unscored holdout")
    losses=(pred-Y[None,:,None])**2
    gl=np.stack([np.einsum("bni,n->bi",losses[:,group==g],w[group==g]) for g in groups],axis=1)
    mu=gl.mean(1);need((mu[:,0]>1e-12).all(),"zero reference loss")
    gain=1-mu[:,1:]/mu[:,0,None]
    boot=gl[0][np.random.default_rng(SEED+1).integers(0,len(groups),(20000,len(groups)))].mean(1)
    good=boot[:,0]>1e-12;bg=1-boot[good,1:]/boot[good,0,None]
    need(good.mean()>.99,"bootstrap denominator")
    result={}
    for j,name in enumerate(("raw_link_count","fixed_10_visit_link_expectation")):
        q=gain[1:,j]
        result[name]={"observed_gain":float(gain[0,j]),"observed_group_bootstrap95":np.quantile(bg[:,j],[.025,.975]).tolist(),"reference_gain_median":float(np.median(q)),"reference_gain_95_range":np.quantile(q,[.025,.975]).tolist(),"reference_fraction_at_or_above_observed":float(np.mean(q>=gain[0,j])),"observed_minus_reference_median":float(gain[0,j]-np.median(q)),"observed_groups_improved":int((gl[0,:,j+1]<gl[0,:,0]).sum())}
    return {"status":"COMPLETE","support":support,"observed_MSE":mu[0].tolist(),"contrasts":result,"raw_minus_fixed_observed_gain":float(gain[0,0]-gain[0,1]),"raw_minus_fixed_group_bootstrap95":np.quantile(bg[:,0]-bg[:,1],[.025,.975]).tolist(),"reference_draws":B,"reference_is_conditional_not_p_value":True}
def main():
    a=absence(np.array([[10,0],[5,5]]),10)
    need(np.allclose(a,[[0,1],[0,0]]),"exact rarefaction fixture")
    data,groups,receipt=source();panels={}
    for panel in ("annual","within_year_interleaved"):
        rows,st=get_cases(data,groups,panel);panels[panel]={"source_gate_counts":st,"result":fit(rows)}
    return {"status":"COMPLETE","receipt":receipt,"panels":panels,"limits":"Conditional recorded visit-count variation, not effort-adjusted population abundance. Reference preserves every consumer/month period count and pooled monthly plant profile, so it can reproduce sampling coupling with no changed within-month partner distribution. Not an exchangeability test, causal fraction or an exact Spain null. Fixed-m expectation uses all recorded events to estimate rarefied diversity; not independently measured traits. Source identifiers may not certify field independence. Same-cell response means are part of target definition. No nutrient, adaptive choice or persistence inference. Prior long-term resource gate and all Spain results unchanged."}
if __name__=="__main__":
    out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (out/"observation_coupling.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("OBSERVATION_COUPLING",json.dumps(r,allow_nan=False),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
