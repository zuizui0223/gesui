#!/usr/bin/env python3
"""Independent published feeding/growth table diagnostic and original Ringsjon workbook audit.
No synthetic replicates or assumption that grazing = assimilation.
"""
import collections as C, hashlib, io, itertools, json, math, pathlib, sys, urllib.request, urllib.parse
import numpy as np
import openpyxl
# Transcribed published rounded means, Tables 1–3, Mandal et al. (2018).
# Algal label, native phylum, genus grouping, cell volume, C:N, C:P, FA %
# dry mass, FA molecular chain length (NOT morphological chain size),
# unsaturation, reported grazing, reported growth.
ROWS=[
("BLO 902","Cyanophyta","BLO902",7.3,2.7,281.8,1.05,16.98,1.11,-.04,.07),
("BLO 910","Chlorophyta","BLO910",12.4,13.,920.,.13,16.23,0.,1.69,.04),
("Chlorella minutissima","Chlorophyta","Chlorella",21.9,7.6,421.8,.87,17.24,1.13,.40,.06),
("Chlorococcoum sp.","Chlorophyta","Chlorococcoum",781.7,8.1,605.3,1.33,17.30,1.53,.63,.10),
("Chlamydomonas reinhardtii","Chlorophyta","Chlamydomonas",299.8,7.6,475.2,.26,16.43,1.18,.40,.09),
("Chlorella vulgaris","Chlorophyta","Chlorella",42.2,5.2,242.8,.66,16.84,1.13,.15,.09),
("Nannochloropsis oculata","Heterokontophyta","Nannochloropsis",16.4,3.8,301.4,.43,15.93,.87,.10,.12),
("Navicula sp.","Bacillariophyta","Navicula",49.3,3.3,368.9,.86,16.20,.70,.15,.07),
("Neochloris oleoabundans","Chlorophyta","Neochloris",77.3,5.9,96.9,1.09,17.35,1.36,.16,.09),
("Scenedesmus dimorphus","Chlorophyta","Scenedesmus",140.5,7.9,759.3,5.86,17.39,1.16,.52,.07),
("Scenedesmus obliquus","Chlorophyta","Scenedesmus",110.1,8.5,346.1,14.30,17.52,1.33,.18,.06),
("Synechococcus elongatus","Cyanophyta","Synechococcus",2.6,2.5,159.8,.48,15.95,.41,.30,.05),
("Synechocystis sp.","Cyanophyta","Synechocystis",4.1,2.8,438.8,.46,16.37,.32,.20,.04),
("Tetraselmis sp.","Chlorophyta","Tetraselmis",89.7,4.2,173.1,.50,16.76,.70,.15,.09)]
DOI="10.1002/ecs2.2537"
PLOS="https://journals.plos.org/plosone/article/file?id=10.1371%2Fjournal.pone.0153032.s001&type=supplementary"
def need(b,m):
    if not b:raise ValueError(m)
def pair_counts(rows):
    out={}
    for label,keep in (("all",lambda a,b:True),("within_published_group",lambda a,b:a[1]==b[1]),("between_published_groups",lambda a,b:a[1]!=b[1])):
        c=C.Counter();examples=[]
        for a,b in itertools.combinations(rows,2):
            if not keep(a,b):continue
            x=a[-2]-b[-2];y=a[-1]-b[-1];c["pairs"]+=1
            if abs(x)<1e-12 or abs(y)<1e-12:c["ties"]+=1
            elif x*y<0:
                c["discordant"]+=1
                u,v=(a,b) if x<0 else (b,a)
                examples.append({"from_lower_grazing":u[0],"to_higher_grazing":v[0],"grazing_difference_native":v[-2]-u[-2],"growth_difference_mm_day":v[-1]-u[-1]})
            else:c["concordant"]+=1
        n=c["discordant"]+c["concordant"]
        out[label]={k:c[k] for k in ("pairs","ties","discordant","concordant")}
        out[label]["discordant_fraction_strict"]=c["discordant"]/n if n else None
        out[label]["largest_growth_loss_examples"]=sorted(examples,key=lambda r:r["growth_difference_mm_day"])[:3]
    return out
def rank(x):
    a=np.array(x);order=np.argsort(a);r=np.zeros(len(a));i=0
    while i<len(a):
        j=i+1
        while j<len(a) and a[order[j]]==a[order[i]]:j+=1
        r[order[i:j]]=(i+j-1)/2+1;i=j
    return r
def model(rows,group_key):
    # Fixed feature sets; no variable selection or claim of generalization beyond
    # this 14-label single-consumer experiment. Group held-out by genus or phylum.
    X=np.array([[math.log(a[3]),a[-2],a[8],a[7]] for a in rows])
    y=np.array([a[-1] for a in rows]);group=np.array([a[group_key] for a in rows])
    folds=sorted(set(group));out={};models={"intercept":[],"volume":[0],"volume_plus_grazing":[0,1],"volume_plus_FA":[0,2,3],"volume_plus_grazing_and_FA":[0,1,2,3]}
    pred=np.full((len(y),len(models)),np.nan)
    for g in folds:
        tr=group!=g;te=~tr
        if tr.sum()<5:return {"status":"TRAINING_SUPPORT_HOLD","held_group":g,"training_rows":int(tr.sum())}
        for j,(name,cols) in enumerate(models.items()):
            v=X[:,cols];mu=v[tr].mean(0);sd=v[tr].std(0)
            if np.any(sd<=1e-12):return {"status":"CONSTANT_CONTROL_HOLD","held_group":g,"model":name}
            D=np.column_stack([np.ones(len(y)),(v-mu)/sd]);P=np.eye(D.shape[1]);P[0,0]=0
            a=D[tr];b=y[tr]
            beta=np.linalg.solve(a.T@a+P,a.T@b)
            alt=np.linalg.lstsq(np.vstack([a,P]),np.r_[b,np.zeros(len(P))],rcond=None)[0]
            need(np.max(abs(beta-alt))<1e-9,"independent ridge solver")
            pred[te,j]=D[te]@beta
    need(np.isfinite(pred).all(),"unscored heldout")
    ls=np.stack([((y[group==g,None]-pred[group==g])**2).mean(0) for g in folds]);m=ls.mean(0)
    for i,name in enumerate(models):
        out[name]={"equal_group_MSE":float(m[i]),"gain_over_intercept":float(1-m[i]/m[0]),"improved_groups_over_intercept":int((ls[:,i]<ls[:,0]).sum())}
    out["FA_over_volume"]={"gain":float(1-m[3]/m[1]),"improved_groups":int((ls[:,3]<ls[:,1]).sum())}
    out["grazing_over_volume"]={"gain":float(1-m[2]/m[1]),"improved_groups":int((ls[:,2]<ls[:,1]).sum())}
    return {"status":"COMPLETE","groups":len(folds),"models":out}
def diagnostic():
    need(len(ROWS)==14 and len({r[0] for r in ROWS})==14,"published 14 labels")
    out={}
    for name,rows in (("all_published_means",ROWS),("exclude_negative_reported_grazing",[a for a in ROWS if a[-2]>=0]),("exclude_BLO910",[a for a in ROWS if a[0]!="BLO 910"])):
        a=np.array([[r[-2],r[-1]] for r in rows])
        out[name]={"n":len(rows),"pearson":float(np.corrcoef(a.T)[0,1]),"spearman":float(np.corrcoef(rank(a[:,0]),rank(a[:,1]))[0,1]),"pairs":pair_counts(rows),"held_genus":model(rows,2),"held_phylum":model(rows,1)}
    return {"source_DOI":DOI,"status":"COMPLETE_PUBLISHED_SUMMARY_DIAGNOSTIC","n":14,"source_grain":"Published rounded treatment means, not replicates; table3 grazing includes negative value and is retained. Table1 chain length describes fatty acids.","panels":out,"limits":"One D. pulex clone, fixed lab conditions, no independence of pairwise contrasts; rank discordance describes single-food treatment means, not equal biomass mixture predictions, grazing flux or uncertainty. Source paper reports lack of grazing-growth correlation; new diagnostic measures strict pair rank reversals and fixed held-label predictive comparison, not novel proof of the known trade-off. Neither phylum morphology nor trophic transfer to Swiss lakes inferred."}
def audit_ringsjon():
    try:
        req=urllib.request.Request(PLOS,headers={"User-Agent":"academic source audit/1.0","Accept-Encoding":"identity"})
        with urllib.request.urlopen(req,timeout=45) as r:
            b=r.read(5*1024**2+1);typ=r.headers.get("Content-Type","");url=r.geturl()
        need(len(b)<=5*1024**2 and b[:2]==b"PK","publisher did not return original XLSX")
        wb=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        sheets=[]
        for s in wb:
            rr=list(s.values)
            top=[]
            for i,row in enumerate(rr[:10]):
                top.append({"row":i+1,"cells":[[j+1,str(v)[:120]] for j,v in enumerate(row) if v is not None][:35]})
            sheets.append({"sheet":s.title,"rows":s.max_row,"columns":s.max_column,"top_rows":top})
        wb.close()
        return {"status":"SOURCE_SCHEMA_AUDIT_COMPLETE","source_DOI":"10.1371/journal.pone.0153032.s001","license":"CC BY (publisher article)","source_url":PLOS,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"sheets":sheets,"model_fitted":False,"limits":"2012 June/July/August six-enclosure gradients; source endpoint algal net growth includes nutrient recycling and grazing. Not direct ingestion. Further source-specific reconstruction and measured morphology table join required."}
    except Exception as e:
        return {"status":"SOURCE_HOLD","source_DOI":"10.1371/journal.pone.0153032.s001","type":type(e).__name__,"reason":str(e)[:300]}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    r={"status":"COMPLETE","mandal":diagnostic(),"ringsjon":audit_ringsjon()}
    (o/"grazing_audit.json").write_text(json.dumps(r,indent=2,allow_nan=False,ensure_ascii=True)+"\n")
    print("GRAZING_AUDIT",json.dumps(r,ensure_ascii=True,allow_nan=False),flush=True)
