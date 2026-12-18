#!/usr/bin/env python3
"""Original Lycaena data, fixed hashes. Compare dose steps, not a pooled meta-effect.

Tityrus: source nutrition subset; algebraic decomposition of mean gain into
reported intake and gain/intake. Cohort dates are separate record endpoints.
Helle: source pupation and max larval mass; repeated feeding measurements
summarized at individual level. No inferred ECD under unresolved frass units.
"""
import argparse,csv,hashlib,io,json,math,random,statistics as st,zipfile
from collections import defaultdict,Counter
from pathlib import Path
import xml.etree.ElementTree as ET
TITYRUS={
"0_Read_me.docx":"1b3f9e4556b15a7556dec85cd6f3038e5d6bb6be4e1543b2abbcaa3e2202bde9",
"1_Butterfly_Species_performance.csv":"9b298e8b95a661cdd5d9b0d80cd5a1a92ecbacca638d8ff55cf8cd45b9dae3f7",
"2_Butterfly_nutritional_indices.csv":"17eae8bfa22f9d62d07df4343ed3c4e8e942490779a389244194777267c34e3f",
"3_Plant_data.csv":"e39cd41352351d2085614708de6259ae45f1a7459be1a557c00acf095d930dc1",
"5_Survival_data.csv":"ad239370996643a195ed8d2f9fbaa604ee85f17ac21b1202b641d8572999a131"}
HELLE={888417:"5f74c4ca71f5b2fc572f42bb41280c5e4b266326553bf782795af2ce1688db62",
888418:"2e58b1385d8ee39e0f4b41d3f408d4f726671ba5daada7288be8874a6e44c866",
888420:"ae752fd8843bba4bf353575c7ca3b96fb7a33e068425b19551564cab235bebc8"}
def read_csv(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
def num(v):
    if v is None or str(v).strip().lower() in {"","na","nan","null","."}:return None
    x=float(v)
    if not math.isfinite(x):raise ValueError("Nonfinite value")
    return x
def absent(v):return v is None or str(v).strip().lower() in {"","na","nan","null","."}
def mean(x):return st.mean(x) if x else None
def quant(x):
    a=sorted(x);return [a[int(.025*(len(a)-1))],a[int(.975*(len(a)-1))]]
def diff(a,b,seed=20261213):
    if not a or not b:return {"status":"HOLD_NO_SUPPORT"}
    ma,mb=st.mean(a),st.mean(b)
    r=random.Random(seed);d=[st.mean(r.choices(a,k=len(a)))-st.mean(r.choices(b,k=len(b))) for _ in range(1999)]
    return {"n":[len(a),len(b)],"means":[ma,mb],"difference":ma-mb,"bootstrap_descriptive_95":quant(d),"logRR":math.log(ma/mb) if min(ma,mb)>0 else None}
def groupstats(rows,keys,metrics):
    gs=defaultdict(list)
    for row in rows:gs[keys(row)].append(row)
    return gs,{str(k):{m:{"n":sum(r.get(m) is not None for r in v),"mean":mean([r[m] for r in v if r.get(m) is not None])} for m in metrics} for k,v in gs.items()}
def decomp(a,b,seed=20261213):
    aa=[(r["GrowthIncr"],r["CON"]) for r in a if r["GrowthIncr"] is not None and r["CON"] is not None and r["CON"]>0]
    bb=[(r["GrowthIncr"],r["CON"]) for r in b if r["GrowthIncr"] is not None and r["CON"] is not None and r["CON"]>0]
    def parts(x,y):
        ga,ia=map(st.mean,zip(*x));gb,ib=map(st.mean,zip(*y))
        if min(ga,ia,gb,ib)<=0:return None
        g=math.log(ga/gb);i=math.log(ia/ib);e=math.log((ga/ia)/(gb/ib))
        assert abs(g-i-e)<1e-10
        return [g,i,e]
    if min(len(aa),len(bb))<3:return {"status":"HOLD_LT3","n":[len(aa),len(bb)]}
    v=parts(aa,bb)
    if v is None:return {"status":"HOLD_NONPOSITIVE_GROUP_GAIN"}
    rng=random.Random(seed);boot=[]
    for _ in range(3999):
        y=parts(rng.choices(aa,k=len(aa)),rng.choices(bb,k=len(bb)))
        if y is not None:boot.append(y)
    return {"n":[len(aa),len(bb)],"logRR":{"gain":v[0],"intake":v[1],"aggregate_gain_per_intake":v[2]},"bootstrap_descriptive_95":{k:quant([x[i] for x in boot]) for i,k in enumerate(("gain","intake","aggregate_gain_per_intake"))} if len(boot)>100 else None,"bootstrap_valid":len(boot)}
def tityrus(root):
    zpath=root/"tityrus2021/source.zip"
    raw={}
    with zipfile.ZipFile(zpath) as z:
        for name,sha in TITYRUS.items():
            matches=[n for n in z.namelist() if Path(n).name==name]
            if len(matches)!=1:raise ValueError("Member "+name)
            raw[name]=z.read(matches[0])
            if hashlib.sha256(raw[name]).hexdigest()!=sha:raise ValueError("SHA "+name)
    with zipfile.ZipFile(io.BytesIO(raw["0_Read_me.docx"])) as z:
        doc=ET.fromstring(z.read("word/document.xml"))
    w="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    codebook=["".join(t.text or "" for t in p.iter(w+"t")) for p in doc.iter(w+"p")]
    p=read_csv(raw["1_Butterfly_Species_performance.csv"]);n=read_csv(raw["2_Butterfly_nutritional_indices.csv"]);s=read_csv(raw["5_Survival_data.csv"]);plant=read_csv(raw["3_Plant_data.csv"])
    if (len(p),len(n),len(plant),len(s))!=(660,60,480,25):raise ValueError("Source shape")
    if len({r["Sample"] for r in p})!=660:raise ValueError("Main individual IDs")
    if len({r["Larvae.sample.number"] for r in n})!=60:raise ValueError("Nutrition individual IDs")
    metric=("GrowthIncr","CON","ApproxDigest","ECD","ECI","DGR","DCON")
    nr=[{"temp":r["Plant.temperature"],"dose":r["Plant.nitrogen"],"sex":r["Sexes"],"id":r["Larvae.sample.number"],**{m:num(r[m]) for m in metric}} for r in n]
    g,summary=groupstats(nr,lambda r:(r["temp"],r["dose"]),metric)
    if set(g)!={(t,d) for t in ("18","25") for d in ("low","mid","high")}:raise ValueError("Nutrition design")
    comparisons={}
    for t in ("18","25"):
        for a,b in (("mid","low"),("high","mid"),("high","low")):
            key=f"{t}:{a}-{b}";A,B=g[(t,a)],g[(t,b)]
            comparisons[key]={"decomposition":decomp(A,B),"metrics":{m:diff([r[m] for r in A if r[m] is not None],[r[m] for r in B if r[m] is not None]) for m in metric},
            "sex_specific_decomposition":{sex:decomp([r for r in A if r["sex"]==sex],[r for r in B if r["sex"]==sex]) for sex in sorted({r["sex"] for r in A+B})}}
    # Source ECI identity audit: compare ratios without assuming scaling.
    v=[r["ECI"]*r["CON"]/r["GrowthIncr"] for r in nr if all(r[k] is not None and r[k]>0 for k in ("ECI","CON","GrowthIncr"))]
    pg=defaultdict(list)
    for r in p:pg[(r["Plant.temperature"],r["Plant.nitrogen"])].append(r)
    cohort={}
    for k,rr in pg.items():
        if len(rr)!=110:raise ValueError("Expected 110 per cohort cell")
        cohort[str(k)]={"assigned_rows":len(rr),"pupation_date_present":sum(not absent(r["Day.of.pupation"]) for r in rr),"eclosion_date_present":sum(not absent(r["Day.of.adult.eclosion"]) for r in rr),"larval_death_date_present":sum(not absent(r["Day.of.larval.death"]) for r in rr),"pupal_death_date_present":sum(not absent(r["Day.of.pupal.death"]) for r in rr),"diapause_date_present":sum(not absent(r["Day.of.diapause"]) for r in rr),"adult_mass_present":sum(not absent(r["Adult.mass_mg"]) for r in rr)}
    return {"status":"EXECUTED_SOURCE_INDEX_COMPARISON","codebook":codebook,"source_rows":[660,60,480,25],"nutrition_cells":summary,"contrasts":comparisons,"ECI_TIMES_CON_OVER_GrowthIncr_identity_scale":{"n":len(v),"median":st.median(v) if v else None,"range":[min(v),max(v)] if v else None},"source_nutrition_sex_counts":dict(Counter(r["sex"] for r in nr)),"cohort_date_fields":cohort,"source_survival_rows":s,
     "nutrition_id_overlap_main_literal":len(set(r["id"] for r in nr)&{r["Sample"] for r in p}),
     "boundary":["Source temperature labels 18/25 in butterfly files versus plant file 18/20 and original article 18/20; no temperature causal contrast or relabeling.","Nutrition subset of final instar; no whole-cohort efficiency, no multiplication by unmatched cohort survival.","Bootstrap resamples observed subset individuals, not family or plant blocks; exploratory only. Separate sex sensitivity; no formal causal model.","Mean gain = mean intake times ratio of means; decomposition is arithmetic, not independent mechanism or mediation."]}
def read_tab(root,i):
    raw=(root/f"helle2018/{i}.tab").read_bytes()
    if hashlib.sha256(raw).hexdigest()!=HELLE[i]:raise ValueError("PANGAEA SHA "+str(i))
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig").split("*/",1)[1].lstrip("\r\n")),delimiter="\t"))
def helle(root):
    r1,r2,r3=[read_tab(root,i) for i in (888417,888418,888420)]
    if (len(r1),len(r2),len(r3))!=(531,173,42):raise ValueError("Helle source shape")
    if len({r["Sample ID"] for r in r3})!=42:raise ValueError("Duplicate cohort ID")
    cohort={r["Sample ID"]:r for r in r3}
    rows=[]
    for r in r3:
        y=num(r["Survival"])
        if y not in (0,1):raise ValueError("Survival coding")
        rows.append({"id":r["Sample ID"],"treatment":r["Treat"],"pupation":y,"max_mass":num(r["Mass max [mg]"]),"development_days":num(r["Time d [days]"])})
    groups,summary=groupstats(rows,lambda r:r["treatment"],("pupation","max_mass","development_days"))
    contrasts={}
    for a,b in (("T1","C"),("T2","T1"),("T2","C")):
        if a not in groups or b not in groups:continue
        A,B=groups[a],groups[b]
        contrasts[f"{a}-{b}"]={m:diff([r[m] for r in A if r[m] is not None],[r[m] for r in B if r[m] is not None]) for m in ("pupation","max_mass","development_days")}
    # Crosswalk via identity, not treatment name guesses.
    raw_treat=defaultdict(set);per=defaultdict(list)
    for r in r2:
        i=r["Sample ID"]
        if i not in cohort:raise ValueError("Unmatched feeding individual")
        raw_treat[r["Treat"]].add(cohort[i]["Treat"])
        per[i].append({"measurement":num(r["No (measurement)"]),"food":num(r["Food m [mg] (food intake)"]),"frass_source_value":num(r["Fecal pel [#]"]),"mass":num(r["Mass [mg] (caterpillar body mass)"])})
    if any(len(v)!=1 for v in raw_treat.values()):raise ValueError("Inconsistent treatment crosswalk")
    for i,v in per.items():
        if len({r["measurement"] for r in v})!=len(v):raise ValueError("Duplicate individual measurement")
    # Mean per observed visit, then equal weight per individual. No total intake
    # or efficiency from uneven observed visits, unresolved frass units, or
    # undocumented alignment of food intake with body mass intervals.
    fr=[]
    for i,v in per.items():
        fr.append({"id":i,"treatment":cohort[i]["Treat"],"observed_visits":len(v),**{m:mean([r[m] for r in v if r[m] is not None]) for m in ("food","frass_source_value","mass")}})
    fg,fs=groupstats(fr,lambda r:r["treatment"],("observed_visits","food","frass_source_value","mass"))
    fc={}
    for a,b in (("T1","C"),("T2","T1"),("T2","C")):
        if a in fg and b in fg:fc[f"{a}-{b}"]={m:diff([r[m] for r in fg[a] if r[m] is not None],[r[m] for r in fg[b] if r[m] is not None]) for m in ("food","frass_source_value","mass")}
    return {"status":"EXECUTED_COHORT_AND_REPEATED_FEEDING_DESCRIPTIVE","cohort":summary,"cohort_contrasts":contrasts,"treatment_crosswalk":{k:sorted(v) for k,v in raw_treat.items()},"feeding_per_individual":fs,"feeding_contrasts":fc,"feeding_n_individuals":len(per),"all_treatment_labels":sorted(groups),"boundary":["PANGAEA survival=survived to pupation; not adult emergence.","Maximum observed mass is not final pupal biomass or growth efficiency.","Feeding table contains uneven repeated measures; each individual contributes observed-visit mean. PANGAEA labels frass counts, while the article describes dried/weighed mass; unresolved source metadata, no ECD estimate."]}
def main():
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    out={}
    for k,f in (("tityrus",tityrus),("helle",helle)):
        try:out[k]=f(a.root)
        except Exception as e:out[k]={"status":"HOLD_SOURCE_OR_SCHEMA","error":repr(e)}
        print("LYCAENA_REPLAY",k,json.dumps(out[k],ensure_ascii=False),flush=True)
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,ensure_ascii=False)+"\n")
    if any(result["status"].startswith("HOLD_") for result in out.values()):
        raise SystemExit("Source or schema audit failed; inspect written HOLD receipt")
if __name__=="__main__":main()

