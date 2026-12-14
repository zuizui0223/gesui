#!/usr/bin/env python3
"""Post-replay audit: complete assigned cohort of L. tityrus, split-brood comparisons.
No extrapolation of final-instar nutrition subset to dead/diapausing larvae.
"""
import argparse,hashlib,json,math,random,statistics as st,zipfile
from collections import defaultdict,Counter
from pathlib import Path
from replay_lycaenid_conversion_20261213 import TITYRUS,read_csv,num,absent,quant
DOSES=("Low N","Medium N","High N")
CELLS={(t,d) for t in ("18","25") for d in DOSES}
def load(root):
    with zipfile.ZipFile(root/"tityrus2021/source.zip") as z:
        raw={}
        for name in ("1_Butterfly_Species_performance.csv","2_Butterfly_nutritional_indices.csv","5_Survival_data.csv"):
            rr=z.read(next(n for n in z.namelist() if Path(n).name==name))
            if hashlib.sha256(rr).hexdigest()!=TITYRUS[name]:raise ValueError("digest")
            raw[name]=read_csv(rr)
    return list(raw.values())
def bootstrap(v):
    if len(v)<5:return None
    rng=random.Random(20261213);return quant([st.mean(rng.choices(v,k=len(v))) for _ in range(4999)])
def main():
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    rows,nut,surv=load(a.root)
    if len(rows)!=660 or len(nut)!=60 or len({r["Sample"] for r in rows})!=660:raise ValueError("cohort")
    # Independently reconcile the three survival sections, with exact date endpoints.
    expected={};section=None
    for r in surv:
        if r["Life stage"] in ("Larval survival","pupal survival","Total survival rate") and not r["Plant T"]:section=r["Life stage"]
        if r["Plant T"] and r["Plant N"]:
            k=(r["Plant T"],r["Plant N"]);expected.setdefault(k,{})[section]=int(r["Alive"])
    by=defaultdict(list);lookup={}
    for r in rows:
        k=(r["Plant.temperature"],r["Plant.nitrogen"])
        pup=not absent(r["Day.of.pupation"]);adult=not absent(r["Day.of.adult.eclosion"])
        larval_death=not absent(r["Day.of.larval.death"]);pupal_death=not absent(r["Day.of.pupal.death"]);diapause=not absent(r["Day.of.diapause"])
        m=num(r["Adult.mass_mg"])
        if adult and not pup or (m is not None and (m<=0 or not adult)):raise ValueError("stage/mass mismatch "+r["Sample"])
        if sum((larval_death,diapause,pup))!=1 or (pup and sum((adult,pupal_death))!=1):raise ValueError("incomplete/multiple fate "+r["Sample"])
        v={"sample":r["Sample"],"family":r["Family"],"sex":r["Sexes"],"pupation":int(pup),"eclosion":int(adult),"adult_mass":m,"recorded_output":m if m is not None else 0.0,"unweighed_adult":int(adult and m is None),"diapause":int(diapause),"cell":k}
        by[k].append(v);lookup[v["sample"]]=v
    if set(by)!=CELLS or set(expected)!=CELLS or any(len(v)!=110 for v in by.values()):raise ValueError("cell shape")
    # Non-eclosed = zero adult output *within observed experimental period*.
    # Missing adult masses are zero only for an explicitly labelled recorded-output lower bound.
    def metrics(v):
        total=len(v);e=sum(x["eclosion"] for x in v);p=sum(x["pupation"] for x in v);mm=[x["adult_mass"] for x in v if x["adult_mass"] is not None]
        return {"n":total,"pupation":p/total,"eclosion":e/total,"n_eclosed":e,"diapause":sum(x["diapause"] for x in v)/total,"adult_mass_n":len(mm),"mean_measured_adult_mass":st.mean(mm) if mm else None,"unweighed_adults":sum(x["unweighed_adult"] for x in v),"recorded_adult_mass_per_assigned":sum(mm)/total,"complete_adult_output":len(mm)==e}
    cells={}
    for k,v in by.items():
        z=metrics(v);ex=expected[k]
        if sum(x["pupation"] for x in v)!=ex["Larval survival"] or z["n_eclosed"]!=ex["pupal survival"] or z["n_eclosed"]!=ex["Total survival rate"]:raise ValueError("source survival reconciliation "+str(k))
        cells[str(k)]=z
    f=defaultdict(list)
    for k,v in by.items():
        for x in v:f[k+(x["family"],)].append(x)
    comparisons={}
    for t in ("18","25"):
        for d1,d0 in ((DOSES[1],DOSES[0]),(DOSES[2],DOSES[1]),(DOSES[2],DOSES[0])):
            A=by[(t,d1)];B=by[(t,d0)];ma,mb=metrics(A),metrics(B);key=f"{t}:{d1}-{d0}"
            families=sorted({x["family"] for x in A}&{x["family"] for x in B})
            z={"cell_differences":{m:ma[m]-mb[m] for m in ("pupation","eclosion","recorded_adult_mass_per_assigned","mean_measured_adult_mass")},"recorded_output_logRR":math.log(ma["recorded_adult_mass_per_assigned"]/mb["recorded_adult_mass_per_assigned"]),"unweighed_adults":[ma["unweighed_adults"],mb["unweighed_adults"]],"family_comparisons":{}}
            for m in ("pupation","eclosion","recorded_adult_mass_per_assigned","mean_measured_adult_mass"):
                deltas=[]
                for fam in families:
                    u,v=metrics(f[(t,d1,fam)]),metrics(f[(t,d0,fam)])
                    if m=="recorded_adult_mass_per_assigned" and (not u["complete_adult_output"] or not v["complete_adult_output"]):continue
                    if u[m] is None or v[m] is None:continue
                    deltas.append(u[m]-v[m])
                z["family_comparisons"][m]={"n_families":len(deltas),"family_equal_mean_difference":st.mean(deltas) if deltas else None,"descriptive_family_bootstrap_95":bootstrap(deltas)}
            comparisons[key]=z
    # Only literal ID/label consistency can be audited. The biological join is
    # unresolved: never attach main-cohort family, survival or mass outcomes.
    ds={"low":"Low N","mid":"Medium N","high":"High N"}
    identity_discordance=[];identity=[];link_counts=Counter()
    for r in nut:
        x=lookup[r["Larvae.sample.number"]]
        link_counts["literal_id_match"]+=1
        k=(r["Plant.temperature"],ds[r["Plant.nitrogen"]])
        link_counts["treatment_match" if k==x["cell"] else "treatment_mismatch"]+=1
        nsx,csx=r["Sexes"].strip().lower(),x["sex"].strip().lower()
        link_counts["cohort_sex_missing" if absent(csx) else "sex_agreement" if nsx==csx else "observed_sex_disagreement"]+=1
        if k!=x["cell"] or r["Sexes"].strip().lower()!=x["sex"].strip().lower():identity_discordance.append({"id":x["sample"],"nutrition_cell":k,"cohort_cell":x["cell"],"nutrition_sex":r["Sexes"],"cohort_sex":x["sex"]})
        gi,co,ad,eci,ecd=[num(r[m]) for m in ("GrowthIncr","CON","ApproxDigest","ECI","ECD")]
        if all(v is not None and v>0 for v in (gi,co,ad,eci,ecd)):
            identity.append({"id":x["sample"],"ECI_times_CON_over_GI":eci*co/gi,"ECD_times_CON_times_AD_over_GI":ecd*co*ad/gi})
    result={"status":"SOURCE_SURVIVAL_RECONCILED","cells":cells,"comparisons":comparisons,"nutrition_link":{"status":"HOLD_BIOLOGICAL_INDIVIDUAL_LINKAGE","n":len(nut),"literal_counts":dict(link_counts),"literal_discordance":identity_discordance,"prohibited_use":"No nutrition-cohort joint outcomes, selected-sample fates or family assignment; literal string equality is insufficient."},"index_scale_audit":{"n":len(identity),"median_ECI_times_CON_over_GI":st.median(x["ECI_times_CON_over_GI"] for x in identity),"median_ECD_times_CON_times_AD_over_GI":st.median(x["ECD_times_CON_times_AD_over_GI"] for x in identity),"ECI_deviation_gt5pct_from_0p1":[x for x in identity if abs(x["ECI_times_CON_over_GI"]/.1-1)>.05],"ECD_deviation_gt5pct_from_0p1":[x for x in identity if abs(x["ECD_times_CON_times_AD_over_GI"]/.1-1)>.05]},"boundary":["Raw treatment labels retained: butterfly 18/25 versus host plant 18/20 discrepancy.","Adult output is fresh measured adult mass within observed study per initially assigned larva, not lifetime reproductive output; diapause not death.","One unweighed eclosed adult makes recorded mass a lower bound in affected cell, family output comparison excludes affected family pair.","Split-brood family-equal contrasts; descriptive bootstrap conditional on realized host treatments, not confirmatory adjustment.","ECI/ECD formula inconsistency occurs in article and README; units unresolved. Source indices are fresh-mass equivalent, not dry-mass efficiency.","Article describes a nutrition subset; a separately added cohort is not established. Nutrition-to-cohort biological linkage remains unresolved."]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2)+"\n");print("LYCAENA_COHORT_REPLAY",json.dumps(result))
if __name__=="__main__":main()

