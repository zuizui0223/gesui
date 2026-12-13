#!/usr/bin/env python3
"""Independent follow-up to the preserved first raw replay HOLD.

Literal author treatment/stage labels. No outcome-based recoding of adult
survival. Match raw N:P means to published treatment contrasts as a diagnostic,
not a substitute for an explicit author codebook.
"""
import argparse
import hashlib
import itertools
import json
import math
import statistics as st
from collections import defaultdict, Counter
from pathlib import Path
from replay_larval_np_stage_conversion_20261213 import load,read_rows,field,species,temp,stage,number,cid,COUNTS

LABELS=("control","ratio","high")
CELLS=set(itertools.product((21,24),LABELS))

def label(x):
    x=x.strip()
    if x not in LABELS:raise ValueError("Unknown literal label "+repr(x))
    return x

def summarize(rows,metrics):
    g=defaultdict(list)
    for r in rows:g[(r["temp"],r["label"])].append(r)
    out={}
    for m in metrics:
        means={f"{t}_{l}":st.mean(r[m] for r in v if r.get(m) is not None) for (t,l),v in g.items() if any(r.get(m) is not None for r in v)}
        contrasts={}
        for t in (21,24):
            for a,b in (("ratio","control"),("high","control"),("high","ratio")):
                av=[r[m] for r in g.get((t,a),[]) if r.get(m) is not None]
                bv=[r[m] for r in g.get((t,b),[]) if r.get(m) is not None]
                if len(av)!=2 or len(bv)!=2:continue
                ds=[x-y for x,y in itertools.product(av,bv)]
                contrasts[f"{t}_{a}_minus_{b}"]={"delta":st.mean(av)-st.mean(bv),"single_container_each_range":[min(ds),max(ds)]}
        out[m]={"means":means,"contrasts":contrasts}
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument("--zip",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    src=load(a.zip)
    _,sur=read_rows(src["survival_data_Alevana.csv"])
    sh,_=read_rows(src["survival_data_Alevana.csv"])
    sc=field(sh,"Container"); ss=field(sh,"Species"); stemp=field(sh,"rearing_temperature"); sl=field(sh,"plant_treatment"); sn=field(sh,"survived"); sg=field(sh,"stage")
    cells=defaultdict(list); result={}
    raw_levana=[row for row in sur if species(row[ss])=="A. levana"]
    print("RAW_LEVANA_SURVIVAL_ROWS",json.dumps(raw_levana),flush=True)
    result["raw_levana_survival_rows"]=raw_levana
    for row in sur:
        if species(row[ss])!="A. levana":continue
        t,l,c=temp(row[stemp]),label(row[sl]),cid(row[sc])
        n=number(row[sn])
        valid=0<=n<=15 and n==int(n) and stage(row[sg])=="pupa"
        cells[(t,l)].append({"temp":t,"label":l,"container":c,"pupae":int(n) if valid else None,"source_survived_numeric":n,"pupae_per_initial":n/15 if valid else None,"raw_stage":row[sg],"count_valid_under_15_assigned":valid})
    if set(cells)!=CELLS or any(len(v)!=2 for v in cells.values()):raise ValueError("Source cell allocation changed")
    rows=[r for v in cells.values() for r in v]
    if len({r["container"] for r in rows})!=12:raise ValueError("Container identity mismatch")
    result["literal_pupa_counts"]={"status":"PUPA_LABEL_ONLY_ADULT_ENDPOINT_NOT_IDENTIFIED" if all(r["count_valid_under_15_assigned"] for r in rows) else "HOLD_PUPA_COUNT_DENOMINATOR_MISMATCH","rows":rows,"summary":summarize(rows,["pupae_per_initial"]) if all(r["count_valid_under_15_assigned"] for r in rows) else None}
    totals={f"{t}_{l}":sum(x["pupae"] for x in v) if all(x["pupae"] is not None for x in v) else None for (t,l),v in cells.items()}
    result["raw_pupa_totals"]=totals
    # Published Table 1 uses adult outcome; numerical agreement is not stage equivalence.
    matches=[]
    for perm in itertools.permutations(("np","Np","NP")):
        m=dict(zip(LABELS,perm))
        if all(totals[f"{t}_{l}"]==COUNTS[t][m[l]] for t,l in CELLS):matches.append(m)
    result["table1_count_agreement_only"]={"matching_label_permutations":matches,"warning":"Outcome agreement cannot independently prove treatment mapping or pupation=adult emergence."}
    # Separate leaf stoichiometry evidence. Published NP-np=3.896, Np-np=3.025.
    nh,nr=read_rows(src["N_P_mol_calculated.csv"])
    print("RAW_LEAF_SCHEMA",json.dumps(nh),flush=True)
    nlabel=field(nh,"treatment"); nval=field(nh,"N_P_mol")
    ndata=defaultdict(list)
    for row in nr:
        if not str(row[nval] or "").strip() or str(row[nval]).strip().casefold() in {"na","nan"}:continue
        ndata[row[nlabel].strip()].append(number(row[nval]))
    nmeans={k:st.mean(v) for k,v in ndata.items()}
    nmatches=[]
    if set(nmeans)==set(LABELS):
        for perm in itertools.permutations(("np","Np","NP")):
            m=dict(zip(LABELS,perm)); im={v:k for k,v in m.items()}
            d1=nmeans[im["NP"]]-nmeans[im["np"]];d2=nmeans[im["Np"]]-nmeans[im["np"]]
            nmatches.append({"map":m,"NP_minus_np":d1,"Np_minus_np":d2,"max_abs_error_to_published":max(abs(d1-3.896),abs(d2-3.025))})
    result["independent_leaf_NP_diagnostic"]={"sample_n":{k:len(v) for k,v in ndata.items()},"means":nmeans,"candidate_mappings":sorted(nmatches,key=lambda x:x["max_abs_error_to_published"])}
    # Literal stage counts and common-age larval growth, independent of the
    # missing adult-denominator data and conditional treatment correspondence.
    h,w=read_rows(src["CaterpillarWeights_Alevana.csv"])
    c=field(h,"Container#");s=field(h,"Species");t=field(h,"Rearing_temperature");l=field(h,"Plant_treatment");g=field(h,"stage");age=field(h,"Age (days)");mass=field(h,"Weight")
    support=defaultdict(Counter); stage_mass=defaultdict(list); days=defaultdict(lambda:defaultdict(list));missing=Counter()
    keys={(x["temp"],x["label"],x["container"]) for x in rows}
    for row in w:
        if species(row[s])!="A. levana":continue
        key=(temp(row[t]),label(row[l]),cid(row[c]));stg=stage(row[g])
        support[key][stg]+=1
        value=str(row[mass] or "").strip(); av=str(row[age] or "").strip()
        if not value or value.casefold() in {"na","nan"}:missing[stg+"_weight"]+=1;continue
        m=number(value)
        if m<=0:missing[stg+"_nonpositive_weight"]+=1;continue
        stage_mass[(key,stg)].append(m)
        if stg=="larva" and av and av.casefold() not in {"na","nan"} and number(av)>=5:
            days[key][number(av)].append(m)
    result["weight_source_support"]={"by_container":[{"key":list(k),"stage_rows":dict(v),"positive_weight_n":{s:len(stage_mass[(k,s)]) for s in ("larva","pupa","adult")}} for k,v in sorted(support.items())],"excluded_nonpositive_missing":dict(missing),"extra_weight_keys":[list(k) for k in sorted(set(support)-keys)]}
    # Reconstruct age-specific means only for exactly matched containers.
    growth=[]; age_support={}
    for t in (21,24):
        ks=sorted(k for k in keys if k[0]==t)
        common=sorted(set.intersection(*(set(days[k]) for k in ks)))
        age_support[str(t)]={"common_ages":common,"per_container_ages":{k[2]:sorted(days[k]) for k in ks}}
        if len(common)<2:continue
        first,last=common[0],common[-1]
        for k in ks:
            d=days[k]; a0,a1=st.mean(d[first]),st.mean(d[last])
            growth.append({"temp":k[0],"label":k[1],"container":k[2],"start_age":first,"end_age":last,"start_g":a0,"end_g":a1,"delta_g_per_day":(a1-a0)/(last-first),"log_growth_per_day":math.log(a1/a0)/(last-first)})
    result["common_age_growth"]={"support":age_support,"rows":growth,"summary":summarize(growth,["start_g","end_g","delta_g_per_day","log_growth_per_day"])}
    # Post-result diagnostic: use the same chronological ages in both thermal
    # regimes to separate already attained mass and subsequent relative growth.
    common_all=sorted(set.intersection(*(set(days[k]) for k in sorted(keys))))
    aligned=[]
    if len(common_all)>=2:
        first,last=common_all[0],common_all[-1]
        for k in sorted(keys):
            a0=st.mean(days[k][first]); a1=st.mean(days[k][last])
            aligned.append({"temp":k[0],"label":k[1],"container":k[2],
                            "start_age":first,"end_age":last,"start_g":a0,"end_g":a1,
                            "delta_g_per_day":(a1-a0)/(last-first),"log_growth_per_day":math.log(a1/a0)/(last-first)})
    result["posthoc_same_age_both_temperatures"]={"common_ages":common_all,"rows":aligned,
        "summary":summarize(aligned,["start_g","end_g","delta_g_per_day","log_growth_per_day"]),
        "boundary":"Post-result chronological-age alignment, not equal instar, paired individual trajectories or independent replicated temperature effects."}
    # Preserve, do not fix, conflicting count and reported-percentage fields.
    result["crosswalk_diagnostic_only"]={"candidate_from_literal_names":{"control":"np","ratio":"Np","high":"NP"},
       "table1_valid_cell_agreement":sum(totals[f"{t}_{l}"]==COUNTS[t][{"control":"np","ratio":"Np","high":"NP"}[l]] for t,l in CELLS),
       "raw_survived_totals_unvalidated":{f"{t}_{l}":sum(x["source_survived_numeric"] for x in v) for (t,l),v in cells.items()},
       "leaf_C_R_H_means":{k:nmeans.get(k) for k in ("C","R","H")},
       "leaf_R_minus_C":nmeans["R"]-nmeans["C"] if {"R","C"}<=set(nmeans) else None,
       "leaf_H_minus_C":nmeans["H"]-nmeans["C"] if {"H","C"}<=set(nmeans) else None,
       "boundary":"Partial numerical agreement does not independently establish raw-label crosswalk; retain unresolved H contrast and T source sample."}
    massrows=[]
    for x in rows:
        k=(x["temp"],x["label"],x["container"]); m=stage_mass[(k,"pupa")]
        # Only claim a complete pupal cohort biomass if row count reconciles.
        massrows.append({**{f:x[f] for f in ("temp","label","container")},"pupa_count":x["pupae"],"positive_pupa_weights":len(m),"mean_recorded_pupa_g":st.mean(m) if m else None,"pupal_g_per_initial_if_count_matches":sum(m)/15 if x["pupae"] is not None and len(m)==x["pupae"] else None})
    result["pupa_mass"]={"rows":massrows,"summary":summarize(massrows,["mean_recorded_pupa_g","pupal_g_per_initial_if_count_matches"]),"warning":"Count agreement is necessary but not sufficient to establish every weight is from a unique pupa. No individual IDs; source methods state pupae were weighed once."}
    result["status"]="LITERAL_LABEL_WEIGHT_REPLAY_NO_ADULT_TRANSITION"
    result["source"]={"doi":"10.5061/dryad.jsxksn0r1","archive_sha256":hashlib.sha256(a.zip.read_bytes()).hexdigest()}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2)+"\n")
    print("LITERAL_STAGE_REPLAY",json.dumps(result))

if __name__=="__main__":main()
