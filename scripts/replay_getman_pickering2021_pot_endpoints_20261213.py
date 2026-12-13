#!/usr/bin/env python3
"""Source-locked Getman-Pickering et al. 2021 pot-level endpoint contrasts.

Two tables share some of the same high-fertilizer plants. Never treat these
tables as independent experiments. Atesome=0 is death before visible feeding,
not known biological mortality; log_cat/logs lack an original codebook entry.
"""
import argparse,hashlib,io,json,math,random,statistics as st,zipfile
from collections import Counter,defaultdict
from pathlib import Path
from openpyxl import load_workbook
PINS={"Fertilizer_Experiment_1.xlsx":"5b6e5608fd8e7b2365f5ed52145300543ef2b8a28fd4c95271fd96d29b1a76f6","Fertilizer_Experiment_2.xlsx":"4367b71df7d4ba438e392376c2c82cb2fe84f142d82702cff9f0c47200b7b43b"}
NAMES={"Fertilizer_Experiment_1.xlsx":"Fertilizer Experiment 1","Fertilizer_Experiment_2.xlsx":"HFF1.2"}
TREATMENTS={"Fertilizer_Experiment_1.xlsx":{"Low","Medium","High"},"Fertilizer_Experiment_2.xlsx":{"High","Fox Farm","Fish Emulsion"}}
MYCO={"Mycorrhizae","No Mycorrhizae"}
SHARED=["Myco","Fertilizer","Biomass","N_Percent1","C_Percent2","S_Percent3","CNRatio","damage..mm2."]
def number(v):
    if v is None or isinstance(v,str) and v.strip().lower() in {"","na","nan","null"}:return None
    x=float(v)
    if not math.isfinite(x):raise ValueError("Nonfinite")
    return x
def read(path):
    out={}; identity_audit={}
    with zipfile.ZipFile(path) as z:
        for name,sha in PINS.items():
            raw=z.read(next(n for n in z.namelist() if Path(n).name==name))
            if hashlib.sha256(raw).hexdigest()!=sha:raise ValueError("source digest")
            w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
            r=[list(row) for row in w[NAMES[name]].iter_rows(values_only=True) if any(v is not None for v in row)]
            h=r.pop(0)
            if len(set(h))!=len(h):raise ValueError("duplicate column")
            records=[dict(zip(h,row)) for row in r]
            if len(records)!=(137 if "1.xlsx" in name else 81):raise ValueError("row count")
            # Do not assume duplicate IDs represent independent experimental pots.
            byid=defaultdict(list)
            for row in records:byid[row["Number.1"]].append(row)
            dup={str(k):{"n":len(v),"rows":v} for k,v in byid.items() if len(v)>1 or k is None}
            unique=[v[0] for k,v in byid.items() if k is not None and len(v)==1]
            identity_audit[name]={"raw_n":len(records),"duplicate_or_missing_id_groups":dup,"unique_nonmissing_id_rows":len(unique),
                "excluded_n":len(records)-len(unique),"selection":"post-HOLD strict singleton IDs only; no arbitrary de-duplication"}
            print("POT_IDENTITY_AUDIT",name,json.dumps(identity_audit[name],default=str),flush=True)
            records=unique
            if {x["Myco"] for x in records}!=MYCO or {x["Fertilizer"] for x in records}!=TREATMENTS[name]:raise ValueError("design")
            out[name]=records
    return out,identity_audit
def q(x):
    y=sorted(x);return [y[int(.025*(len(y)-1))],y[int(.975*(len(y)-1))]]
def contrast(a,b,seed=20261213):
    if min(len(a),len(b))<3:return {"status":"HOLD_LT3","n":[len(a),len(b)]}
    A,B=st.mean(a),st.mean(b)
    rng=random.Random(seed)
    dif=[];ln=[]
    for _ in range(3999):
        x=st.mean(rng.choices(a,k=len(a)));y=st.mean(rng.choices(b,k=len(b)))
        dif.append(x-y)
        if min(x,y)>0:ln.append(math.log(x/y))
    o={"n":[len(a),len(b)],"means":[A,B],"difference":A-B,"pot_bootstrap_descriptive_95":q(dif)}
    if min(A,B)>0 and len(ln)==len(dif):o.update(log_response_ratio=math.log(A/B),logRR_bootstrap_descriptive_95=q(ln))
    return o
def summary(rows,name):
    cols={"plant_biomass":"Biomass","leaf_N_percent":"N_Percent1","leaf_CN":"CNRatio","recorded_damage":"damage..mm2."}
    cols["protease_inhibition"]="Percent.Inhibition2" if "1.xlsx" in name else "Percent.Inhibition"
    if "1.xlsx" in name:cols.update(recorded_feeding_indicator="Atesome",zero_filled_damage_sensitivity="damage2")
    g=defaultdict(dict);audit={}
    for k,col in cols.items():
        for my in sorted(MYCO):
            for tr in sorted(TREATMENTS[name]):
                v=[x for x in rows if x["Myco"]==my and x["Fertilizer"]==tr]
                z=[number(x[col]) for x in v];ok=[a for a in z if a is not None]
                if k=="recorded_feeding_indicator" and any(a not in (0,1) for a in ok):raise ValueError("indicator")
                g[(my,tr)][k]=ok
                audit.setdefault(my+"|"+tr,{})[k]={"n_total":len(v),"n_observed":len(ok),"n_missing":len(v)-len(ok),"mean":st.mean(ok) if ok else None}
    results={}
    for k in cols:
        results[k]={"myco_vs_no_myco":{t:contrast(g[("Mycorrhizae",t)][k],g[("No Mycorrhizae",t)][k]) for t in sorted(TREATMENTS[name])},
            "fertilizer_vs_high_within_myco":{m:{t:contrast(g[(m,t)][k],g[(m,"High")][k]) for t in sorted(TREATMENTS[name]-{"High"})} for m in sorted(MYCO)}}
    # No mortality estimate; compare record inclusion and known feeding field.
    return {"cell_summary":audit,"contrasts":results}
def main():
    p=argparse.ArgumentParser();p.add_argument("--zip",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    data,identity_audit=read(a.zip);names=list(PINS)
    x,y=({r["Number.1"]:r for r in data[k]} for k in names)
    overlap=sorted(set(x)&set(y))
    matches=[];conflicts=[]
    for k in overlap:
        if all(x[k][f]==y[k][f] for f in SHARED):matches.append(k)
        else:conflicts.append({"pot":k,"different_fields":[f for f in SHARED if x[k][f]!=y[k][f]]})
    result={"source":"10.5061/dryad.6djh9w10m","article":"10.1111/1365-2664.13833","pins":PINS,
      "identity_audit":identity_audit,"status":"POST_HOLD_SINGLETON_ID_SENSITIVITY_NOT_FULL_COHORT","overlap":{"shared_pot_ids":len(overlap),"exact_shared_field_matches":len(matches),"matching_ids":matches,"conflicts":conflicts,"total_unique_id_labels":len(set(x)|set(y))},
      "tables":{k:summary(data[k],k) for k in names},
      "unresolved_fields":["log_cat/logs lack original codebook definition; no weight back-transformation or larval growth inference","Atesome denotes visible feeding, or death before visible feeding; handling mortality cannot be separated","damage2 zero fill is source-coded sensitivity, not confirmed zero consumption","No individual survival counts per dish; cannot calculate survival or unconditional larval biomass"],
      "boundary":["Original pot experimental unit, two caterpillars on one excised leaf","Separate tables, no cross-table pooling or independence claim","Conditional recorded damage with missingness; contrast intervals are descriptive pot resamples, not multiplicity-adjusted or blocked original analyses","Fertilizer quantity simultaneously changes N P K; no isolated N causal contrast","Plant biomass is not measured food available to each assay larva; no conversion efficiency or wastewater exposure"]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2)+"\n")
    print("MYCORRHIZA_POT_REPLAY",json.dumps(result))
if __name__=="__main__":main()
