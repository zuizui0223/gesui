#!/usr/bin/env python3
"""Original Ringsjon three-month common-enclosure response contrast.
Net growth is not direct ingestion; one field experiment, no independent study inference."""
import collections as C,hashlib,io,itertools,json,math,pathlib,re,sys,urllib.request,xml.etree.ElementTree as ET
import numpy as np
import openpyxl
from audit import PLOS
PIN="a959a4fac5a7162fad3a80ad8934c978979e56bacfc3d69fce143124aa21a069"
SPECIES={"Aph. gracile":"filament","Aph. klebanhii":"filament","D. crassum":"filament","D. flos-aquae":"filament","D. lemmermanii":"filament","M. viridis":"colonial","M. wesenbergii":"colonial","M. botrys":"colonial","P. agardhii":"filament"}
MONTHS=("June","July","August")
def need(ok,msg):
    if not ok:raise ValueError(msg)
def get(url,n):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"academic source replay/1.0","Accept-Encoding":"identity"}),timeout=45) as r:b=r.read(n+1)
    need(len(b)<=n,"byte cap")
    return b
def read():
    b=get(PLOS,91124);need(len(b)==91124 and hashlib.sha256(b).hexdigest()==PIN,"source identity")
    wb=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    s=wb["Experimental data"];need((s.max_row,s.max_column)==(33,47),"source shape")
    a=list(s.values);wb.close()
    panels={};receipt={}
    for month in MONTHS:
        hit=[i for i,r in enumerate(a) if str(r[0] or "").strip().casefold()==(month+" experiment").casefold()]
        need(len(hit)==1,"month title "+month)
        i=hit[0];h=a[i+1];k=a[i+2];rr=a[i+3:i+9]
        need(len(rr)==6 and h[0]=="Gradient" and "Daphnia biomass" in str(h[1]) and k[1]=="T1","source header")
        gd=np.array([float(r[0]) for r in rr]);d=np.array([float(r[1]) for r in rr])
        need(np.array_equal(gd,[.25,.5,1,2,4,6]) and np.all(np.isfinite(d)) and np.all(d>0),"six gradients")
        fields={};exclusions={};replay=[];known=set()
        for j in range(2,47,3):
            label=str(h[j] or "").strip()
            need(label and str(k[j]).strip()=="T0" and str(k[j+1]).strip()=="T1" and "day-1" in str(k[j+2]),"triplet header "+month+" "+str(j))
            name=re.sub(r"\s*\([^()]*\)\s*$","",label)
            if name not in SPECIES and name not in {"Chlorophyll-a","Total Cyano","Aphanizomenon","Dolichospermum","Microcystis","Planktothrix"}:
                raise ValueError("native taxon header not identified: "+name)
            need(name not in known,"duplicate triplet");known.add(name)
            raw=[[r[j],r[j+1],r[j+2]] for r in rr]
            good=[];vals=[]
            for u,v,w in raw:
                try:
                    u,v,w=float(u),float(v),float(w)
                    ok=np.isfinite([u,v,w]).all() and min(u,v)>0
                except (ValueError,TypeError):ok=False
                if ok:
                    y=math.log(v/u)/3
                    need(abs(y-w)<1e-8,"source net growth replay "+month+" "+name)
                    good.append(True);vals.append([u,v,y]);replay.append(abs(y-w))
                else:good.append(False);vals.append([np.nan]*3)
            if all(good):fields[name]=np.array(vals)
            else:exclusions[name]={"eligible_enclosures":sum(good),"reason":"missing/nonpositive T0 or T1 or missing reported r; no imputation"}
        need(set(SPECIES)<=known,"species roster")
        panels[month]=(d,fields)
        receipt[month]={"source_header_row":i+2,"enclosure_count":6,"complete_native_series":sorted(fields),"excluded_series":exclusions,"replayed_positive_cells":len(replay),"max_replay_error":max(replay) if replay else None}
    return panels,receipt
def slope(x,y):
    D=np.column_stack([np.ones(len(x)),x])
    b=np.linalg.lstsq(D,y,rcond=None)[0]
    return float(b[1])
def one(month,d,fields):
    x=(d-d.mean())/d.std();need(d.std()>0,"grazer variation")
    slopes={k:slope(x,a[:,2]) for k,a in fields.items()}
    loo={k:[slope(x[np.arange(6)!=i],a[np.arange(6)!=i,2]) for i in range(6)] for k,a in fields.items()}
    pairs=[]
    for a,b in itertools.combinations(sorted(set(fields)&set(SPECIES)),2):
        if SPECIES[a]!=SPECIES[b]:continue
        z=slope(x,fields[a][:,2]-fields[b][:,2]);need(abs(z-(slopes[a]-slopes[b]))<1e-10,"paired enclosure identity")
        pairs.append({"a":a,"b":b,"morphology":SPECIES[a],"opposite_sign":slopes[a]*slopes[b]<0,"slope_difference":z})
    comp={}
    for group in ("filament","colonial"):
        labels=[k for k in SPECIES if SPECIES[k]==group and k in fields]
        if len(labels)<2:comp[group]={"status":"SUPPORT_HOLD","labels":labels};continue
        a=np.stack([fields[k] for k in labels],axis=1)
        # Same 6 enclosures and fixed species roster per month.
        # Signed observed biomass changes over 3 d, not grazing-only flux.
        delta=a[:,:,1]-a[:,:,0];amp=np.abs(delta).sum(1)
        net=np.abs(delta.sum(1))
        need((net<=amp+1e-10).all(),"triangle identity")
        q=np.divide(amp-net,amp,out=np.zeros_like(amp),where=amp>0)
        growth=np.log(a[:,:,1].sum(1)/a[:,:,0].sum(1))/3
        weights=a[:,:,0]/a[:,:,0].sum(1)[:,None]
        need(np.allclose(np.exp(3*growth),(weights*np.exp(3*a[:,:,2])).sum(1)),"aggregate growth identity")
        g=slope(x,growth)
        comp[group]={"status":"COMPLETE","labels":labels,"species_slopes_per_SD_grazer":{k:slopes[k] for k in labels},"aggregate_subset_slope":g,"min_species_slope":min(slopes[k] for k in labels),"max_species_slope":max(slopes[k] for k in labels),"mean_observed_biomass_cancellation":float(q.mean()),"six_enclosure_cancellation":q.tolist(),"opposite_pair_count":sum(p["opposite_sign"] for p in pairs if p["morphology"]==group),"all_pairs":sum(p["morphology"]==group for p in pairs)}
    return {"Daphnia_biomass_ug_L":[float(t) for t in d],"slopes_per_SD_grazer":slopes,"leave_one_enclosure_slope_range":{k:[min(v),max(v)] for k,v in loo.items()},"groups":comp,"same_morphology_pairs":pairs}
def table1_audit():
    # Machine-readable original table only if available; no image digitization.
    u="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4820120/fullTextXML"
    try:
        b=get(u,3*1024**2);root=ET.fromstring(b)
        ids=[x.text for x in root.findall(".//article-id") if x.get("pub-id-type")=="doi"]
        need("10.1371/journal.pone.0153032" in ids,"article DOI")
        ts=[x for x in root.findall(".//table-wrap") if "".join(x.find("label").itertext()).strip()=="Table 1"]
        need(len(ts)==1,"Table 1 identity")
        t=ts[0];rows=[[" ".join("".join(c.itertext()).split()) for c in r if c.tag in {"td","th"}] for r in t.findall(".//tr")]
        return {"status":"SOURCE_TABLE_ACQUIRED","source_url":u,"xml_sha256":hashlib.sha256(b).hexdigest(),"table_rows":rows,"model_fitted":False}
    except Exception as e:return {"status":"MORPHOLOGY_TABLE_HOLD","type":type(e).__name__,"reason":str(e)[:200]}
def main():
    panels,receipt=read();res={m:one(m,*panels[m]) for m in MONTHS}
    groups={}
    for g in ("filament","colonial"):
        use=[v["groups"][g] for v in res.values() if v["groups"][g]["status"]=="COMPLETE"]
        groups[g]={"eligible_months":len(use),"opposite_slope_pairs":sum(v["opposite_pair_count"] for v in use),"pairs":sum(v["all_pairs"] for v in use),"month_equal_mean_cancellation":float(np.mean([v["mean_observed_biomass_cancellation"] for v in use])) if use else None}
    return {"status":"COMPLETE","source_DOI":"10.1371/journal.pone.0153032.s001","source_sha256":PIN,"receipt":receipt,"months":res,"group_summary":groups,"table1_audit":table1_audit(),"limits":"Original experimental net growth T0/T1 over 3 days, standardized on final measured Daphnia biomass within month, not independent randomized zero-grazer treatment or direct ingestion; six enclosures per month, one lake, pair and taxon dependence. Only complete positive native species series, no genus imputation. Species subsets vary by month; signed biomass compensation is descriptive and contains growth/recycling. Morphology categories are original paper species-level filament/colonial descriptions, not measured lengths in fitted models. No causal wastewater, phosphate, field transport or general edible-biomass inference. Prior Swiss results unchanged."}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:
        import traceback;traceback.print_exc()
        r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (o/"ringsjon.json").write_text(json.dumps(r,indent=2,allow_nan=False,ensure_ascii=True)+"\n")
    print("RINGSJON",json.dumps(r,ensure_ascii=True,allow_nan=False),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
