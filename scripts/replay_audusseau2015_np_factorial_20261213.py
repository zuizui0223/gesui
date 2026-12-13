#!/usr/bin/env python3
"""Audusseau 2015 N/P factorial: family/clutch-equal contrasts; source-specific.
Primary estimand: paired family/clutch rates or survivor means, not independent
individuals or whole assigned cohort. Descriptive family bootstrap; shared
controls and multiple endpoints are dependent. Source family 0 sensitivity.
"""
import argparse,csv,hashlib,io,itertools,json,math,random,statistics as st,zipfile
from collections import defaultdict,Counter
from pathlib import Path
PINS={
"body_content_HA.csv":"90734c8c2f83387462be8cdb6224df4b0506cbaa6bf5349b74a9587f127b35a3",
"performance_data_HA.csv":"2ac8e5897dbff2c82d8fd9a961db4fb906f4757b7c2ee79cd052586157228305",
"PlantNP.csv":"62ef5dfad85b23e4fd612f598cf28a2f1c37f0a8758c284563e956407eeebda5",
"survival_HA.csv":"3dfc0f06503d30ae874da4e8d5c6aad5b5ea755029c2c818278a909bcaa410ae"}
TR=("Control","N","P","N+P")
SP=("Aglais.urticae","Aglais.io","P.c_album")
CONTRASTS={"N_at_no_added_P":("N","Control"),"P_at_no_added_N":("P","Control"),"N_at_added_P":("N+P","P"),"P_at_added_N":("N+P","N")}
def source(path):
    out={}
    with zipfile.ZipFile(path) as z:
        for name,sha in PINS.items():
            matches=[n for n in z.namelist() if Path(n).name==name and not n.endswith("/")]
            if len(matches)!=1:raise ValueError(name)
            raw=z.read(matches[0])
            if hashlib.sha256(raw).hexdigest()!=sha:raise ValueError("SHA "+name)
            out[name]=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    return out
def num(v):
    if v is None or v.strip().lower() in {"","na","nan","null","."}:return None
    x=float(v)
    if not math.isfinite(x):raise ValueError("nonfinite")
    return x
def boot(vals,seed=20261213):
    n=len(vals)
    if not n:return {"n_family":0,"status":"HOLD_NO_MATCHED_FAMILY"}
    o={"n_family":n,"estimate":st.mean(vals),"observed_family_range":[min(vals),max(vals)],"positive":sum(x>0 for x in vals),"negative":sum(x<0 for x in vals),"zero":sum(x==0 for x in vals)}
    if n>=5:
        rng=random.Random(seed); draws=sorted(st.mean(rng.choices(vals,k=n)) for _ in range(4999))
        o["family_bootstrap_descriptive_95"]=[draws[124],draws[4874]]
    else:o["status"]="DESCRIPTIVE_ONLY_LT5_FAMILIES"
    return o
def contrasts(cells,sp,metric,log=False,exclude0=False):
    f=sorted({k[1] for k in cells if k[0]==sp and (not exclude0 or k[1]!="0")})
    vals={};details={}
    for label,(a,b) in CONTRASTS.items():
        d={}
        for family in f:
            A=cells.get((sp,family,a),{}).get(metric);B=cells.get((sp,family,b),{}).get(metric)
            if A is None or B is None or (log and min(A,B)<=0):continue
            d[family]=math.log(A/B) if log else A-B
        vals[label]=boot(list(d.values()));details[label]=d
    d={}
    for family in f:
        v=[cells.get((sp,family,t),{}).get(metric) for t in TR]
        if any(x is None for x in v) or (log and min(v)<=0):continue
        if log:v=list(map(math.log,v))
        d[family]=v[3]-v[2]-v[1]+v[0]
    vals["N_by_P_interaction"]=boot(list(d.values()));details["N_by_P_interaction"]=d
    return {"contrasts":vals,"family_values":details}
def main():
    p=argparse.ArgumentParser();p.add_argument("--zip",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    src=source(a.zip); surv=src["survival_HA.csv"]; perf=src["performance_data_HA.csv"]; plant=src["PlantNP.csv"]
    if (len(surv),len(perf),len(plant))!=(107,954,78):raise ValueError("source rows changed")
    c={}; counts=Counter(); pa=defaultdict(list); chemistry=defaultdict(list)
    for r in surv:
        k=(r["species"],r["family"],r["fertilizer"])
        if k[0] not in SP or k[2] not in TR or k in c:raise ValueError("survival key")
        f,s=num(r["ind_failed"]),num(r["ind_succeed"])
        if f is None or s is None or min(f,s)<0 or f%1 or s%1 or f+s<=0:raise ValueError("survival count "+str(r))
        c[k]={"failed":int(f),"succeed":int(s),"n":int(f+s),"survival":s/(f+s)}
    for r in perf:
        k=(r["species"],r["family"],r["fertilizer"])
        if k[0] not in SP or k[2] not in TR:raise ValueError("performance key")
        m,t=num(r["Mass_pupae"]),num(r["Pupal_time"])
        counts[(r["Failed_Succeed"],"mass_present" if m is not None else "mass_missing","time_present" if t is not None else "time_missing")]+=1
        if m is not None and m<=0:raise ValueError("nonpositive pupa mass")
        if t is not None and t<=0:raise ValueError("nonpositive pupal time")
        pa[k].append({"mass":m,"time":t,"status":r["Failed_Succeed"],"id":r["ind"],"sex":r["sex"]})
    # Determine a success code only if all positive mass observations carry one
    # unique literal code. It is still checked against source survival counts.
    codes={r["status"] for rows in pa.values() for r in rows if r["mass"] is not None}
    success_code=next(iter(codes)) if len(codes)==1 else None
    audit=[]; cells={k:dict(v) for k,v in c.items()}
    for k,rows in sorted(pa.items()):
        z=cells.setdefault(k,{})
        measured=[r for r in rows if r["mass"] is not None and (success_code is None or r["status"]==success_code)]
        timed=[r for r in rows if r["time"] is not None and (success_code is None or r["status"]==success_code)]
        if measured:z["mass"]=st.mean(r["mass"] for r in measured)
        if timed:z["duration"]=st.mean(r["time"] for r in timed)
        n_success=sum(r["status"]==success_code for r in rows) if success_code is not None else None
        full=(success_code is not None and "n" in z and len(rows)==z["n"] and n_success==z["succeed"]==len(measured) and len({r["id"] for r in rows})==len(rows))
        if full:z["cohort_mass_per_source_denominator"]=sum(r["mass"] for r in measured)/z["n"]
        audit.append({"key":list(k),"performance_n":len(rows),"unique_ind":len({r["id"] for r in rows}),"mass_n":len(measured),"duration_n":len(timed),"performance_success":n_success,"survival_n":z.get("n"),"survival_success":z.get("succeed"),"exact_cohort_mass_eligible":full})
    for r in plant:
        N,P=num(r["N (% dry mass basis)"]),num(r["P (% dry mass basis)"])
        if N is not None and P is not None and min(N,P)>0:chemistry[r["Fertilizer"]].append((N,P,N/P))
    result={"source":"10.5061/dryad.cc3jg","pins":PINS,"source_row_counts":[len(surv),len(perf),len(plant)],"source_reported_assigned_larvae":{"Aglais.urticae":629,"Aglais.io":441,"P.c_album":476},
      "performance_status_counts":[{"status":list(k),"n":v} for k,v in counts.items()],"positive_mass_single_status":success_code,
      "plant_chemistry":{k:{"n":len(v),"N_percent_mean":st.mean(x[0] for x in v),"P_percent_mean":st.mean(x[1] for x in v),"NP_mass_ratio_mean":st.mean(x[2] for x in v)} for k,v in chemistry.items()},
      "cell_audit":audit,"n_exact_cohort_cells":sum(x["exact_cohort_mass_eligible"] for x in audit),"species":{}}
    for sp in SP:
        cellsummary={}
        for tr in TR:
            rr=[v for k,v in c.items() if k[0]==sp and k[2]==tr]
            cellsummary[tr]={"n":sum(v["n"] for v in rr),"succeed":sum(v["succeed"] for v in rr),"families":len(rr)}
        out={"survival_source_counts":cellsummary,"survival_source_denominator":sum(v["n"] for v in cellsummary.values())}
        for metric,lg in (("survival",False),("mass",True),("duration",True),("cohort_mass_per_source_denominator",False)):
            if metric in {"mass","duration"} and success_code is None:
                out[metric]={"status":"HOLD_MASS_SUCCESS_CODE_AMBIGUOUS"};continue
            out[metric]={"all_families":contrasts(cells,sp,metric,lg),"excluding_label_0":contrasts(cells,sp,metric,lg,True)}
        # Joint family support: signs across matched treatment-family pairs
        # are descriptive, not independent observations.
        j={}
        for lab in CONTRASTS:
            su=out["survival"]["all_families"]["family_values"][lab]
            ma=out["mass"].get("all_families",{}).get("family_values",{}).get(lab,{})
            shared=sorted(set(su)&set(ma))
            j[lab]={"n":len(shared),"mass_up_survival_not_up":sum(ma[f]>0 and su[f]<=0 for f in shared),"mass_up_survival_down":sum(ma[f]>0 and su[f]<0 for f in shared)}
        out["paired_sign_diagnostic"]=j
        result["species"][sp]=out
    result["boundary"]=["Original 2015 published experiment reanalysis; not independent new experiment.","Source survival denominators may not cover all assigned larvae; purposeful body chemistry subsampling; no original assigned cohort mass output inferred.","Family/clutch equal and observed-survivor conditional means; sex/date not adjusted, shared plants/cages and related clutches may reduce independence.","Log response ratios for mass/duration, differences for survival; do not pool endpoints.","No direct food consumption or wastewater exposure."]
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2)+"\n")
    print("AUDUSSEAU_FACTORIAL_REPLAY",json.dumps(result))
if __name__=="__main__":main()
