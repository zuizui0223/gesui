#!/usr/bin/env python3
"""Frozen retrospective permanent-species annual compensation test; no absence imputation."""
import collections as C,csv,hashlib,io,json,math,pathlib,sys,zipfile
import numpy as np
import audit as a
PIN="42a0c2dc732e91506f7d23c28ab70dfea67d48c99b610a9b1f0bb7e2ab7623f2"
MEMBERS={"Abn_Pheno_P.csv":"7cfdc26b7af07c10509aa9fd323ca2c3b5048139a295e4ae1cc0f17449f544ca","Abn_Pheno.csv":"5c283dce4e624fb330a133ffb955c73c0b7113e5bfff811b7ffa33a988c8cd50","Ilist_byyear.csv":"6b7485e6fc380bfb6b2579e681c95971b08d58dc5b2403b9c5d698832db23542"}
EXPECTED={"Abn_Pheno_P.csv":(["Site_ID","Year","Plant_gen_sp","AbundanceP","PhenologyP"],605),"Abn_Pheno.csv":(["","Site_ID","Year","Pol_gen_sp","Abundance","Phenology"],1058),"Ilist_byyear.csv":(["","Site_ID","Year","Pollinator_gen_sp","Plant_gen_sp"],3285)}
YEARS=range(2015,2023);SEED=20261211
def need(ok,msg):
    if not ok:raise ValueError(msg)
def retrieve():
    raw=a.get("https://zenodo.org/api/records/17362189",2*1024**2);j=json.loads(raw)
    need(j["id"]==a.RECORD and j["doi"]==a.DOI and j["metadata"]["access_right"]=="open","source identity/access")
    f=[x for x in j["files"] if x["key"]==a.KEY]
    need(len(f)==1 and f[0]["size"]==a.SIZE and f[0]["checksum"]=="md5:"+a.MD5,"file metadata")
    b=a.get(f[0]["links"]["self"],a.SIZE)
    need(len(b)==a.SIZE and a.sha(b)==PIN,"archive checksum changed")
    out={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        r=z.read("Sup_CODE/Readme")
        need(a.sha(r)=="7c580e8e02d5a069dfdf0df4f825f2b89e370ff9d3532854739ec31c172e10b8","README drift")
        for name,digest in MEMBERS.items():
            d=z.read("Sup_CODE/Data/"+name);need(a.sha(d)==digest,"member drift")
            rd=csv.DictReader(io.StringIO(d.decode("utf-8-sig")));h,n=EXPECTED[name]
            need(rd.fieldnames==h,"literal source header mismatch")
            out[name]=list(rd);need(len(out[name])==n,"literal source row count")
    return out
def key(s):
    need(isinstance(s,str) and s and s==s.strip(),"missing/whitespace native identifier")
    return s
def number(v):
    x=float(v);need(np.isfinite(x) and x>=0,"invalid normalized source value");return x
def table(raw,name,species,abn,ph):
    z={}
    for r in raw[name]:
        k=(key(r["Site_ID"]),int(r["Year"]),key(r[species]))
        need(k[1] in YEARS and k not in z,"duplicate or invalid annual species key")
        z[k]=(number(r[abn]),number(r[ph]))
    return z
def build(raw):
    p=table(raw,"Abn_Pheno_P.csv","Plant_gen_sp","AbundanceP","PhenologyP")
    v=table(raw,"Abn_Pheno.csv","Pol_gen_sp","Abundance","Phenology")
    edges=C.defaultdict(set);all_edges=set()
    for r in raw["Ilist_byyear.csv"]:
        k=(key(r["Site_ID"]),int(r["Year"]),key(r["Pollinator_gen_sp"]));t=key(r["Plant_gen_sp"])
        need(k[1] in YEARS and k+(t,) not in all_edges,"duplicate or invalid link")
        all_edges.add(k+(t,));edges[k].add(t)
    sites=sorted(set(s for s,y,c in edges))
    need(len(sites)==12,"site support")
    sy={(s,y) for s in sites for y in YEARS}
    need(set((s,y) for s,y,k in p)==set((s,y) for s,y,k in v)==set((s,y) for s,y,k in edges)==sy,"complete site-year mismatch")
    # Source keys are used exactly, never inferred from current or other sites.
    pmiss=sum(k not in p for s,y,c,t in all_edges for k in [(s,y,t)])
    vmiss=sum(k not in v for k in edges)
    status=C.Counter();cases=[];all_account=[]
    for s in sites:
        for y in range(2015,2022):
            pp=sorted(k for ss,yy,k in p if ss==s and yy==y and (s,y+1,k) in p)
            total0=sum(p[s,y,k][0] for k in pp);total1=sum(p[s,y+1,k][0] for k in pp)
            for ss,yy,c in sorted(edges):
                if (ss,yy)!=(s,y):continue
                t0=edges[s,y,c];t=sorted(k for k in t0 if (s,y,k) in p and (s,y+1,k) in p)
                status["baseline_consumer_rows"]+=1
                if not t:status["no_both_year_scored_plant"]+=1;continue
                x=np.array([p[s,y,k][0] for k in t]);z=np.array([p[s,y+1,k][0] for k in t])
                r0=float(x.sum());r1=float(z.sum())
                if r0<=0:status["zero_baseline_flower"]+=1;continue
                d=z-x;L=float(np.maximum(-d,0).sum());G=float(np.maximum(d,0).sum());M=min(L,G);E=max(G-L,0);A=L+G
                need(abs((G-L)-(r1-r0))<=1e-10*max(r0,r1,1),"signed resource replay")
                need(abs(A-abs(G-L)-2*M)<=1e-10*max(A,1),"cancellation identity")
                # Arithmetic pooled link accounting, all scored baseline links; target consumer values unopened.
                all_account.append({"site":s,"year":y+1,"L":L,"G":G,"M":M,"A":A,"coverage":len(t)/len(t0)})
                if len(t)<2 or len(t)/len(t0)<.7:status["scored_degree_or_coverage_HOLD"]+=1;continue
                if L<=0:status["no_loss"]+=1;continue
                if (s,y,c) not in v or (s,y+1,c) not in v:status["consumer_not_scored_both_years"]+=1;continue
                a0,h0=v[s,y,c];a1,h1=v[s,y+1,c]
                if min(a0,a1,total0,total1)<=0:status["nonpositive_consumer_or_core_total"]+=1;continue
                status["primary_eligible"]+=1
                # Outcome is normalized *recorded visitor abundance* change within both-year scored consumers.
                # Only current plant data, never current consumer links or phenology, enters predictors.
                cov=len(t)/len(t0)
                X=[math.log(a0),math.log1p(h0),math.log1p(len(t0)),math.log1p(len(t)),cov,math.log(r0),math.log(total1/total0),math.log1p(L/r0),math.log1p(E/r0),(y-2015)/7]
                cases.append({"site":s,"year":y+1,"consumer":c,"x":X,"m":math.log1p(M/r0),"outcome":math.log(a1/a0),"L":L,"G":G,"M":M,"coverage":cov,"degree":len(t)})
    need(sum(x for k,x in status.items() if k!="baseline_consumer_rows")==status["baseline_consumer_rows"],"unaccounted source eligibility")
    return cases,all_account,{"sites":len(sites),"site_years":len(sy),"edge_rows":len(all_edges),"baseline_annual_consumer_keys":len(edges),"plant_records":len(p),"visitor_records":len(v),"link_rows_missing_current_plant_abundance":pmiss,"consumer_keys_missing_current_abundance":vmiss,"statuses":dict(status)}
def describe(rows):
    if not rows:return {"status":"NO_ACCOUNTING_SUPPORT"}
    groups=C.defaultdict(list)
    for r in rows:groups[r["site"],r["year"]].append(r)
    site=C.defaultdict(list);valid=0
    for (s,y),rr in groups.items():
        L=sum(r["L"] for r in rr);G=sum(r["G"] for r in rr);M=sum(r["M"] for r in rr);A=L+G
        if A<=0:continue
        T=min(L,G)
        need(-1e-10<=M<=T+1e-8,"within vs pooled inequality")
        site[s].append([2*T/A,2*M/A,2*(T-M)/A]);valid+=1
    x=np.array([np.mean(v,axis=0) for _,v in sorted(site.items())])
    if len(x)==0:return {"status":"NO_POSITIVE_CHANGE"}
    rng=np.random.default_rng(SEED);ii=rng.integers(0,len(x),(20000,len(x)));bs=x[ii].mean(1)
    return {"site_count":len(x),"site_year_count":valid,"site_equal_mean":dict(zip(("pooled","consumer","gap"),x.mean(0).tolist())),"site_bootstrap95":dict(zip(("pooled","consumer","gap"),np.quantile(bs,[.025,.975],axis=0).T.tolist())),"site_positive_gap":int(np.sum(x[:,2]>1e-12))}
def matrices(rows):
    X=np.array([r["x"] for r in rows]);m=np.array([r["m"] for r in rows]);Y=np.array([r["outcome"] for r in rows]);return X,m,Y
def design(X,tr,te):
    mu=X[tr].mean(0);sd=X[tr].std(0);sd[sd<1e-12]=1.
    return np.column_stack([np.ones(len(tr)),(X[tr]-mu)/sd]),np.column_stack([np.ones(len(te)),(X[te]-mu)/sd])
def solve(A,Y,w,pen=1.):
    D=np.eye(A.shape[1])*pen;D[0,0]=0
    b=np.linalg.solve(A.T@(A*w[:,None])+D,A.T@(Y*w))
    B=np.vstack([np.sqrt(w)[:,None]*A,np.diag(np.sqrt(D.diagonal()))]);c=np.r_[np.sqrt(w)*Y,np.zeros(A.shape[1])]
    check=np.linalg.lstsq(B,c,rcond=None)[0]
    need(np.max(abs(b-check))<1e-7,"independent solver mismatch");return b
def fit(rows):
    support={"rows":len(rows),"sites":len(set(r["site"] for r in rows)),"site_years":len(set((r["site"],r["year"]) for r in rows)),"species_labels":len(set(r["consumer"] for r in rows))}
    if support["rows"]<120 or support["sites"]<8 or support["site_years"]<30:return {"status":"PRIMARY_SUPPORT_HOLD","support":support}
    X,m,Y=matrices(rows);X1=np.column_stack([X,m])
    s=np.array([r["site"] for r in rows]);y=np.array([r["year"] for r in rows])
    folds=[]
    # Strictly earlier target years and held site. Train/test consumer species may overlap.
    for year in range(2019,2023):
        for site in sorted(set(s)):
            tr=np.flatnonzero((y<year)&(s!=site));te=np.flatnonzero((y==year)&(s==site))
            if not len(te):continue
            if len(tr)<60 or len(set(s[tr]))<6:continue
            if np.std(m[tr])<1e-10:continue
            folds.append((tr,te))
    alltest=np.concatenate([te for tr,te in folds]) if folds else np.array([],int)
    need(len(set(alltest))==len(alltest),"duplicate test case")
    targets={"rows":len(alltest),"sites":len(set(s[alltest])),"site_years":len(set(zip(s[alltest],y[alltest])))}
    if targets["rows"]<80 or targets["sites"]<8 or targets["site_years"]<24:return {"status":"OOF_SUPPORT_HOLD","support":support,"target_support":targets}
    pred=np.full((len(rows),2),np.nan);coef=[]
    for tr,te in folds:
        cnt=C.Counter(zip(s[tr],y[tr]));w=np.array([1/cnt[k] for k in zip(s[tr],y[tr])])
        w=w/w.mean()
        for j,D in enumerate((X,X1)):
            a,b=design(D,tr,te);beta=solve(a,Y[tr],w);pred[te,j]=b@beta
            if j==1:coef.append(float(beta[-1]))
    need(np.isfinite(pred[alltest]).all(),"missing OOF values")
    grouped=C.defaultdict(list)
    for i in alltest:grouped[s[i],y[i]].append((pred[i]-Y[i])**2)
    site=C.defaultdict(list)
    for (ss,yy),loss in grouped.items():site[ss].append(np.mean(loss,axis=0))
    loss=np.array([np.mean(v,axis=0) for _,v in sorted(site.items())]);mu=loss.mean(0)
    need(mu[0]>1e-12,"zero baseline error")
    rng=np.random.default_rng(SEED+1);b=loss[rng.integers(0,len(loss),(20000,len(loss)))].mean(1);ok=b[:,0]>1e-12
    gain=1-mu[1]/mu[0];ci=np.quantile(1-b[ok,1]/b[ok,0],[.025,.975])
    return {"status":"COMPLETE","support":support,"target_support":targets,"n_folds":len(folds),"MSE":mu.tolist(),"gain":float(gain),"fixed_OOF_site_bootstrap95":ci.tolist(),"positive_compensation_coefficient_folds":int(np.sum(np.array(coef)>0)),"coefficient_min_median_max":np.quantile(coef,[0,.5,1]).tolist(),"improved_sites":int(np.sum(loss[:,1]<loss[:,0])),"primary_supported":bool(ci[0]>0 and np.median(coef)>0)}
def main():
    rows,acc,receipt=build(retrieve())
    return {"status":"COMPLETE","source":receipt,"signed_accounting":describe(acc),"primary":fit(rows),"full_coverage_sensitivity":fit([r for r in rows if r["coverage"]>=1-1e-12]),"limits":"Published permanent-species annual effort-normalized records, incomplete floral support, fixed earlier observed binary links. Same target-year plant abundance is used; this is not prospective prediction. Conditional on both-year recorded consumers, not population persistence, causal or rewiring mediation. No missing-resource zeros; no actual flux. Retrospective single regional programme."}
if __name__=="__main__":
    out=pathlib.Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    try:j=main()
    except Exception as e:j={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e).split("?")[0][:300]}
    (out/"compensation.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n");print("COMPENSATION_RESULT",json.dumps(j,allow_nan=False),flush=True)
    if j["status"]!="COMPLETE":raise SystemExit(1)
