#!/usr/bin/env python3
"""Source-locked container-level stage and growth replay of Meulepas et al. 2026.

No independent temperature-replicate inference, individual larval trajectories,
or wastewater causation. Descriptive contrasts at the container grain.
"""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import re
import statistics as st
import zipfile
from collections import defaultdict, Counter
from pathlib import Path

PINS = {
 "CaterpillarWeights_Alevana.csv":"d79f29de85036c4facb7fffd05c52d39e563a46c035160f22f47b25ca7d82ad5",
 "Determining_abdomenweight_Alevana.csv":"e6de885ae938bd1792ee632b3481dfc1409d9e93a7b7c2ece2c9cf837bae0dbe",
 "Fresh_and_dryweigth_Alevana.csv":"3dfd05403bd4345dbde7d293ee36ac560b164b9b6916756cb0930b39f803afa9",
 "Heattolerance_file_ALevana.csv":"518db907c4d5e2c319aaaf9d256b9761730bafe2b6a416879e7ea0b17807ecd3",
 "N_P_mol_calculated.csv":"571b573efd7a672e596d9cc1a78ca067e8f4ad83ba84acc569aba3cdfa4b099b",
 "README.md":"2cb4c9de65895b00443ba99f357fdc89d45c0124a64a16fbe648eaac2de98e35",
 "survival_data_Alevana.csv":"486604adf316c668145a110e38ef325eba35a0f1152b594f16a8da9c03c329af"}
COUNTS={21:{"np":24,"Np":26,"NP":27},24:{"np":23,"Np":29,"NP":28}}
CELLS=set(itertools.product((21,24),("np","Np","NP")))

def norm(s):
    return re.sub(r"[^a-z0-9]+","",str(s).casefold())
def read_rows(raw):
    s=raw.decode("utf-8-sig")
    # These are author CSVs; detect delimiters rather than substituting missing fields.
    dialect=csv.Sniffer().sniff(s[:8192],delimiters=",;\t")
    reader=csv.DictReader(io.StringIO(s),dialect=dialect)
    header=reader.fieldnames
    if not header or len(set(header))!=len(header):
        raise ValueError("Missing or duplicate headers")
    rows=[r for r in reader if any(str(v or "").strip() for v in r.values())]
    if any(None in r for r in rows):
        raise ValueError("Malformed row with excess fields")
    return header,rows

def field(header,*aliases):
    match=[x for x in header if norm(x) in {norm(a) for a in aliases}]
    if len(match)!=1:
        raise ValueError("Field ambiguous/missing "+str(aliases)+"; header="+str(header))
    return match[0]
def species(s):
    k=norm(s)
    if k in {"araschnialevana","alevana","levana"}:return "A. levana"
    if k in {"aglaisio","aio","io","inachisio"}:return "A. io"
    raise ValueError("Unrecognized species label "+repr(s))
def temp(s):
    k=norm(s)
    m={"21":21,"210":21,"21c":21,"21d12n":21,"21d14n":21,"24":24,"240":24,"24c":24,"24d16n":24}
    if k not in m:raise ValueError("Unrecognized temperature "+repr(s))
    return m[k]
def trt(s):
    x=s.strip()
    if x not in {"np","Np","NP"}:raise ValueError("Unknown exact treatment "+repr(s))
    return x
def stage(s):
    k=norm(s)
    m={"caterpillar":"larva","caterpillars":"larva","larva":"larva","larvae":"larva","pupa":"pupa","pupae":"pupa","adult":"adult","adults":"adult","butterfly":"adult","butterflies":"adult"}
    if k not in m:raise ValueError("Unknown stage "+repr(s))
    return m[k]
def number(s):
    x=float(s.strip().replace(",","."))
    if not math.isfinite(x):raise ValueError("Nonfinite numeric value")
    return x
def cid(s):
    x=str(s).strip()
    if not x:raise ValueError("Missing container")
    if re.fullmatch(r"\d+\.0+",x):x=x.split(".")[0]
    return x
def load(archive):
    result={}
    with zipfile.ZipFile(archive) as z:
        for name,h in PINS.items():
            paths=[p for p in z.namelist() if Path(p).name==name and not p.endswith("/")]
            if len(paths)!=1:raise ValueError("Missing/duplicate exact source "+name)
            raw=z.read(paths[0])
            if hashlib.sha256(raw).hexdigest()!=h:raise ValueError("Publisher hash mismatch "+name)
            result[name]=raw
    return result

def contrasts(rows,metrics):
    groups=defaultdict(list)
    for r in rows:groups[(r["temp"],r["treatment"])].append(r)
    if set(groups)!=CELLS or any(len(v)!=2 for v in groups.values()):
        raise ValueError("Expected six cells, two independent containers per cell")
    out={}
    for metric in metrics:
        means={k:st.mean(r[metric] for r in v) for k,v in groups.items()}
        ds={}
        for t in (21,24):
            for label,a,b in (("N_at_low_P","Np","np"),("P_at_high_N","NP","Np")):
                arows=groups[(t,a)]; brows=groups[(t,b)]
                diffs=[x[metric]-y[metric] for x,y in itertools.product(arows,brows)]
                ds[f"{label}_{t}"]={"mean_difference":means[(t,a)]-means[(t,b)],"retain_one_container_each_min_max":[min(diffs),max(diffs)]}
        out[metric]={"cell_means":{f"{t}_{tr}":m for (t,tr),m in means.items()},"contrasts":ds}
    return out

def analyze_survival(header,rows):
    c=field(header,"Container","Container#"); s=field(header,"Species"); t=field(header,"rearing_temperature")
    tr=field(header,"plant_treatment"); g=field(header,"stage"); n=field(header,"survived")
    p=field(header,"survival_percentage")
    data=defaultdict(dict)
    for r in rows:
        if species(r[s])!="A. levana":continue
        key=(temp(r[t]),trt(r[tr]),cid(r[c])); stg=stage(r[g])
        val=number(r[n])
        if val!=int(val) or not 0<=val<=15:raise ValueError("Invalid stage count "+str(r))
        if stg in data[key]:raise ValueError("Duplicate stage count "+str(key))
        data[key][stg]=(int(val),number(r[p]))
    # Some source files may use percentage for survival from prior stage rather
    # than from initial assignment. Preserve the original numbers; derive new rates from counts.
    if len(data)!=12:raise ValueError("Expected 12 A. levana containers; found "+str(len(data)))
    if len({key[2] for key in data})!=12:raise ValueError("Container ID not unique across treatment cells")
    out=[]
    for (t,tr,c),v in sorted(data.items()):
        if not {"pupa","adult"}<=set(v):raise ValueError("Missing stage "+str((t,tr,c,v)))
        pup,adu=v["pupa"][0],v["adult"][0]
        if adu>pup or ("larva" in v and v["larva"][0]<pup):
            raise ValueError("Stage order inconsistent "+str((t,tr,c,v)))
        out.append({"temp":t,"treatment":tr,"container":c,"stage_counts":{k:x[0] for k,x in v.items()},
                    "source_percentages":{k:x[1] for k,x in v.items()},
                    "pupae_per_initial":pup/15,"adults_per_initial":adu/15,
                    "adult_per_pupa":adu/pup if pup else None,
                    "pre_pupation_loss_per_initial":(15-pup)/15,
                    "post_pupation_loss_per_initial":(pup-adu)/15})
    for (t,tr) in CELLS:
        a=sum(r["stage_counts"]["adult"] for r in out if (r["temp"],r["treatment"])==(t,tr))
        if a!=COUNTS[t][tr]:raise ValueError("Published adult count mismatch "+str((t,tr,a,COUNTS[t][tr])))
    metrics=["pupae_per_initial","adults_per_initial","pre_pupation_loss_per_initial","post_pupation_loss_per_initial"]
    if all(r["adult_per_pupa"] is not None for r in out):metrics+=["adult_per_pupa"]
    return {"status":"RAW_STAGE_COUNTS_RECONCILED_WITH_TABLE1","containers":out,"summary":contrasts(out,metrics)}

def analyze_growth(header,rows,survival):
    c=field(header,"Container#","Container"); s=field(header,"Species"); t=field(header,"Rearing_temperature")
    tr=field(header,"Plant_treatment"); g=field(header,"stage"); age=field(header,"Age (days)"); w=field(header,"Weight")
    data=defaultdict(lambda:defaultdict(list))
    missing=Counter()
    for r in rows:
        if species(r[s])!="A. levana":continue
        stg=stage(r[g])
        if stg!="larva":continue
        if not str(r[w] or "").strip() or str(r[w]).strip().casefold() in {"na","nan"}:
            missing["weight"]+=1;continue
        if not str(r[age] or "").strip() or str(r[age]).strip().casefold() in {"na","nan"}:
            missing["age"]+=1;continue
        key=(temp(r[t]),trt(r[tr]),cid(r[c]))
        day=number(r[age]); mass=number(r[w])
        if mass<=0 or day<0:raise ValueError("Invalid mass or age")
        data[key][day].append(mass)
    expected={(r["temp"],r["treatment"],r["container"]) for r in survival["containers"]}
    if set(data)!=expected:raise ValueError("Growth versus survival container identity mismatch")
    common=sorted(set.intersection(*(set(d) for d in data.values())))
    result={"status":"DESCRIPTIVE_CONTAINER_GROWTH_COMMON_AGE","common_ages":common,"missing":dict(missing),
            "per_container_age_support":[{"key":list(k),"ages":sorted(v),"n_measurements_per_age":{str(a):len(x) for a,x in v.items()}} for k,v in sorted(data.items())]}
    if len(common)<2:
        result["status"]="HOLD_NO_TWO_COMMON_AGES"
        return result
    out=[]
    for (t,tr,c),d in sorted(data.items()):
        means={age:st.mean(d[age]) for age in common}
        first,last=common[0],common[-1]
        out.append({"temp":t,"treatment":tr,"container":c,"means_g":means,
                    "start_g":means[first],"end_g":means[last],
                    "mean_g_per_day":(means[last]-means[first])/(last-first),
                    "log_growth_per_day":math.log(means[last]/means[first])/(last-first)})
    result.update({"containers":out,"summary":contrasts(out,["start_g","end_g","mean_g_per_day","log_growth_per_day"])})
    return result

def inspect(header,rows):
    out={"columns":header,"n_rows":len(rows)}
    for name in header:
        if norm(name) in {"species","stage","planttreatment","rearingtemperature","container","groupid","age","agedays"}:
            out[name]=dict(Counter(str(r[name]) for r in rows))
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--zip",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.parent.mkdir(parents=True,exist_ok=True)
    source=load(a.zip)
    result={"source_doi":"10.5061/dryad.jsxksn0r1","source_version":438198,"archive_sha256":hashlib.sha256(a.zip.read_bytes()).hexdigest(),"verified_file_sha256":PINS}
    h1,r1=read_rows(source["survival_data_Alevana.csv"])
    h2,r2=read_rows(source["CaterpillarWeights_Alevana.csv"])
    result["schema"]={"survival":inspect(h1,r1),"growth":inspect(h2,r2)}
    try:
        survival=analyze_survival(h1,r1)
        result["survival"]=survival
    except (ValueError,KeyError,TypeError) as e:
        result["survival"]={"status":"HOLD_SOURCE_SCHEMA_OR_COUNT_MISMATCH","error":str(e)}
    if result["survival"]["status"]=="RAW_STAGE_COUNTS_RECONCILED_WITH_TABLE1":
        try:result["growth"]=analyze_growth(h2,r2,survival)
        except (ValueError,KeyError,TypeError) as e:result["growth"]={"status":"HOLD_GROWTH_SCHEMA","error":str(e)}
    else:result["growth"]={"status":"HOLD_STAGE_IDENTITY_FIRST"}
    result["boundary"]=["Two containers per cell; treatment/chamber rotation reduces fixed chamber bias, not independent temperature replication.","No low-N/high-P cell.","Growth is an unpaired container mean over common ages, not individual longitudinal growth.","Adult output from assigned larvae, not population recruitment or wastewater response.","Raw stage schema and counts must reconcile before claiming biological results."]
    a.out.write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n")
    print("SOURCE_VERIFIED_STAGE_REPLAY",json.dumps(result,ensure_ascii=False))

if __name__=="__main__":main()
