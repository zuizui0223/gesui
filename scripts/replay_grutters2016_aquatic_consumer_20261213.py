#!/usr/bin/env python3
"""Grutters et al. 2016 / Dryad 2017: host-species level feeding vs final mass.
Not a nutrient-addition experiment; no individual growth or conversion efficiency.
"""
import argparse,csv,hashlib,io,json,math,random,statistics as st,zipfile
from collections import defaultdict,Counter
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
PINS={"caterpillar.txt":"d694a1f10fb238c95104c499b5d7756634578abac268e2faf29f117a611a4652","plantCNP.txt":"d73ffb86fc64d418312897ee5cc39250d71f958867c64e57513c33c097e34f89"}
def num(v):
    if v is None or v.strip().lower() in {"","na","nan","null","."}:return None
    x=float(v.replace(",","."))
    if not math.isfinite(x):raise ValueError("Nonfinite")
    return x
def read(z,name):
    raw=z.read(next(n for n in z.namelist() if Path(n).name==name))
    if hashlib.sha256(raw).hexdigest()!=PINS[name]:raise ValueError("SHA mismatch")
    s=raw.decode("utf-8-sig")
    dialect=csv.Sniffer().sniff(s[:8192],delimiters=",;\t")
    reader=csv.reader(io.StringIO(s),dialect=dialect)
    h=next(reader); rr=[row for row in reader if any(row)]
    if any(len(row)!=len(h) for row in rr):raise ValueError("Nonrectangular "+name)
    print("SOURCE_SCHEMA",name,len(rr),repr(h),flush=True)
    return [dict(zip(h,row)) for row in rr]
def corr(x,y):
    return float(spearmanr(x,y).statistic)
def stat(rows,a,b):
    x=np.array([r[a] for r in rows]);y=np.array([r[b] for r in rows]);v=corr(x,y)
    loo=[corr(np.delete(x,i),np.delete(y,i)) for i in range(len(x))]
    # Permute only the independent host-species level labels; descriptive.
    return {"rho":v,"n_hosts":len(x),"leave_one_host_out_range":[min(loo),max(loo)]}
def prediction(rows):
    """Host-level, fixed leave-one-host-out OLS; all scaling train-only."""
    y=np.array([r["final_consumer_dry_mass"] for r in rows])
    specs={"intercept":[],"consumption":["net_plant_fresh_mass_removed"],"N":["N"],"P":["P"],"consumption_N":["net_plant_fresh_mass_removed","N"],"consumption_P":["net_plant_fresh_mass_removed","P"]}
    out={}
    for name,cols in specs.items():
        X=np.array([[r[k] for k in cols] for r in rows],float)
        pred=[]
        for i in range(len(y)):
            tr=np.arange(len(y))!=i
            if not cols:pred.append(float(y[tr].mean()));continue
            mu=X[tr].mean(axis=0);sd=X[tr].std(axis=0)
            if np.any(sd==0):raise ValueError("zero training variation")
            A=np.column_stack((np.ones(sum(tr)),(X[tr]-mu)/sd))
            beta=np.linalg.lstsq(A,y[tr],rcond=None)[0]
            pred.append(float(np.r_[1,(X[i]-mu)/sd]@beta))
        out[name]={"LOHO_MSE":float(np.mean((np.array(pred)-y)**2)),"predictions":pred}
    base=out["consumption"]["LOHO_MSE"]
    for r in out.values():r["gain_vs_consumption"]=1-r["LOHO_MSE"]/base
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument("--zip",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    with zipfile.ZipFile(a.zip) as z:r=read(z,"caterpillar.txt");p=read(z,"plantCNP.txt")
    if (len(r),len(p))!=(92,33):raise ValueError("source row counts "+str((len(r),len(p))))
    C=defaultdict(list);T=defaultdict(list); chemistry_issues=[]
    for x in p:
        vals=[num(x[k]) for k in ("N%","P%","C%")]
        if any(v is None or v<=0 for v in vals):
            chemistry_issues.append({"species":x["speciesName"],"replicate":x["Replicate"],"raw_NPC":[x[k] for k in ("N%","P%","C%")]})
        C[x["speciesName"]].append(vals)
    print("CHEMISTRY_ISSUES",json.dumps(chemistry_issues),flush=True)
    for x in r:
        if x["species"]=="tap water":continue
        k=(x["species"],x["treatment"])
        T[k].append(x)
    if len(C)!=11 or any(len(v)!=3 for v in C.values()) or set(T)!={(s,t) for s in C for t in ("herbivore","control")} or any(len(v)!=4 for v in T.values()):raise ValueError("source design")
    def mean(rows,field):
        xs=[num(r[field]) for r in rows];xs=[v for v in xs if v is not None]
        return (st.mean(xs),len(xs)) if xs else (None,0)
    out=[]
    for s in sorted(C):
        h=T[(s,"herbivore")];c=T[(s,"control")]
        # Signed fresh mass difference, subtract background mass change.
        a0,na=mean(h,"FWeaten (g)");a1,nb=mean(c,"FWeaten (g)")
        m,nm=mean(h,"caterpillar.DM")
        if None in (a0,a1,m):raise ValueError("missing entire host endpoint")
        complete=[v for v in C[s] if all(x is not None and x>0 for x in v)]
        if len(complete)<2:
            print("HOST_CHEMISTRY_HOLD",s,len(complete),flush=True)
            continue
        n,pctP,cc=map(st.mean,zip(*complete))
        out.append({"host":s,"N":n,"P":pctP,"C":cc,"NP_mass_ratio":n/pctP,"CN_mass_ratio":cc/n,"CP_mass_ratio":cc/pctP,
                    "net_plant_fresh_mass_removed":a0-a1,"final_consumer_dry_mass":m,
                    "chemistry_complete_reps":len(complete),"herbivore_n_mass":nm,"herbivore_n_food":na,"control_n_food":nb})
    if len(out)<8:raise ValueError("Too few hosts with at least two complete chemistry samples")
    stats={}
    for a0 in ("N","P","NP_mass_ratio","CN_mass_ratio","CP_mass_ratio","net_plant_fresh_mass_removed"):
        for b in ("net_plant_fresh_mass_removed","final_consumer_dry_mass"):
            if a0!=b:stats[a0+"__"+b]=stat(out,a0,b)
    result={"source":"10.5061/dryad.8ct25","source_paper":"10.1007/s10750-015-2448-1","pins":PINS,"hosts":out,"chemistry_issues":chemistry_issues,"n_hosts_retained":len(out),"correlations":stats,"prediction":prediction(out),
      "boundary":["Four herbivore and four control trays per host; three caterpillars pooled per herbivore tray.","Independent baseline chemistry from three host samples per species; no randomized N/P dose.","Final pooled consumer dry mass without initial dry mass; net fresh plant mass removed is not measured dry ingestion or efficiency.","Eleven host species, not 44 independent nutrient gradients. LOHO diagnostic not generalizable proof.","Original paper already reported nutrient–final mass association; this is host-level conditional predictive reanalysis."]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2)+"\n");print("GRUTTERS_HOST_REPLAY",json.dumps(result))
if __name__=="__main__":main()
