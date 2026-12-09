#!/usr/bin/env python3
"""Independent source-fixed LEDA bridge: pooled plant trait geometry vs documented host profiles."""
import argparse, collections as C, csv, hashlib, io, json, math, pathlib, statistics, urllib.request
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
ROOT=pathlib.Path(__file__).resolve().parents[2]
BASE="https://uol.de/f/5/inst/biologie/ag/landeco/download/LEDA/Data_files/"
FILES={
"height":("canopy_height.txt","cbf5e761390d78a843512dfc1139acfc1154d46d6c1995a827354840a9f78a92","mean CH [m]","single value [m]"),
"sla":("SLA_und_geo_neu2.txt","d44bbbb91212610b885453dbd885431d0cf6ee0026c31ea33ca7077df2ac98d1","mean SLA [mm^2/mg]","single value [mm^2/mg]")}
MISSING={"","na","n/a","null","none","-","(null)"}
SEED=20261209
B=19999
def norm(x):return " ".join(str(x or "").casefold().split())
def require(x,msg):
    if not x:raise ValueError(msg)
def nonempty(x):return norm(x) not in MISSING
def positive(x):
    try:v=float(x)
    except (ValueError,TypeError):return None
    return v if math.isfinite(v) and v>0 else None
def traits(axis,names):
    file,sha,mean,single=FILES[axis]
    req=urllib.request.Request(BASE+file,headers={"User-Agent":"gesui-turnover-reference-trait-bridge/0.1"})
    with urllib.request.urlopen(req,timeout=60) as f:raw=f.read(5000001)
    require(len(raw)<=5000000 and hashlib.sha256(raw).hexdigest()==sha,"LEDA source bytes changed")
    reader=csv.DictReader(io.StringIO("\n".join(raw.decode("cp1252").splitlines()[4:])),delimiter=";")
    require({"SBS name","general method","valid","reference","original reference",mean,single}<=set(reader.fieldnames or []),"LEDA header")
    refs={mode:C.defaultdict(lambda:C.defaultdict(set)) for mode in ("mean","single","valid1_mean")}
    matched=set()
    for r in reader:
        nm=norm(r.get("SBS name"))
        if nm not in names:continue
        matched.add(nm);flag=(r.get("valid") or "").strip()
        ref=(r.get("original reference") or "").strip()
        if not nonempty(ref):ref=(r.get("reference") or "").strip()
        method=(r.get("general method") or "").strip()
        if not nonempty(ref) or not nonempty(method):continue
        for mode in refs:
            if flag not in ({"1"} if mode=="valid1_mean" else {"1","-2"}):continue
            val=positive(r.get(single if mode=="single" else mean))
            if val is not None:refs[mode][nm][ref].add(val)
    result={mode:{n:statistics.median(statistics.median(v) for v in z.values()) for n,z in m.items()} for mode,m in refs.items()}
    return result,{"sha256":sha,"matched_exact_names":len(matched),"eligible":{k:len(v) for k,v in result.items()}}
def jaccard(a):
    inter=a@a.T;union=a.sum(1)[:,None]+a.sum(1)[None,:]-inter
    require((union>0).all(),"empty profile")
    d=1-inter/union
    require(np.allclose(d,d.T) and np.allclose(d.diagonal(),0),"Jaccard identity")
    for i in range(len(a)):
        for j in range(i+1,len(a)):
            x=set(np.flatnonzero(a[i]));y=set(np.flatnonzero(a[j]))
            require(abs(d[i,j]-(1-len(x&y)/len(x|y)))<1e-12,"Jaccard replay")
    return d
def geometry(keys,names,G,gen,A,axis_maps,seed):
    ii=np.array([i for i,k in enumerate(keys) if all(names[k] in v for v in axis_maps)],int)
    k=[keys[i] for i in ii];g=G[ii];gn=gen[ii];a=A[:,ii,:];degree=a.sum(-1).T
    bins=C.defaultdict(list)
    for i in range(len(ii)):bins[(str(g[i]),*map(int,degree[i]))].append(i)
    movable=sum(len(v) for v in bins.values() if len(v)>1)
    I,J=np.triu_indices(len(ii),1);sel=(g[I]==g[J])&(gn[I]!=gn[J]);I,J=I[sel],J[sel]
    support={"species":len(ii),"genera":len(set(gn)),"groups":dict(C.Counter(g.tolist())),"within_group_distinct_genus_pairs":len(I),"movable_species":movable,"strata":len(bins)}
    # Source-only gate frozen before distance outcome access.
    if len(ii)<30 or len(set(gn))<15 or len(I)<100 or movable<15 or len(set(g))<3:
        return {"status":"SOURCE_SUPPORT_HOLD","support":support},set(k)
    z=np.array([[math.log(v[names[x]]) for x in k] for v in axis_maps],float).T
    span=np.ptp(z,axis=0)
    if (span<=1e-12).any():return {"status":"CONSTANT_TRAIT_HOLD","support":support},set(k)
    z=(z-z.min(0))/span;x=np.abs(z[I]-z[J]).mean(1);grp=g[I]
    def center(v):
        v=v.copy()
        for q in set(grp):v[...,grp==q]-=v[...,grp==q].mean(axis=-1,keepdims=True)
        return v
    xc=center(x)
    if np.linalg.norm(xc)<=1e-12:return {"status":"CONSTANT_WITHIN_GROUP_HOLD","support":support},set(k)
    D=np.array([jaccard(v) for v in a])
    def stat(p):
        y=center(D[:,p[I],p[J]]);den=np.linalg.norm(y,axis=1)*np.linalg.norm(xc)
        return np.divide(y@xc,den,out=np.zeros(2),where=den>1e-12)
    base=np.arange(len(ii));obs=stat(base);rng=np.random.default_rng(seed)
    null=[]
    for _ in range(B):
        p=base.copy()
        for v in bins.values():
            if len(v)>1:p[v]=rng.permutation(v)
        null.append(stat(p))
    null=np.array(null)
    upper=(1+(null>=obs-1e-12).sum(0))/(B+1);lower=(1+(null<=obs+1e-12).sum(0))/(B+1)
    p=np.minimum(1,2*np.minimum(upper,lower))
    rows=[{"catalogue":c,"rho_group_centered":float(obs[i]),"conditional_null_mean":float(null[:,i].mean()),"null95":np.quantile(null[:,i],[.025,.975]).tolist(),"p":float(p[i]),"null_sd":float(null[:,i].std())} for i,c in enumerate(("old","clarke"))]
    return {"status":"COMPLETE","support":support,"rows":rows},set(k)
def run(work):
    import importlib.util
    def load(name,path):
        sp=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);return m
    prior=load("host_parent",ROOT/"analysis/20261202_host_functional_redundancy/fit.py")
    common,graphs,mapper=prior.load_graphs(work)
    p=prior.module("nutnet_parent",ROOT/"analysis/20261201_nutnet_winner/fit.py")
    raw,meta=p.load(work/"nutnet.zip");_,_,replay=p.make(raw,meta)
    d=raw[(raw.year_trt==4)&(raw.max_cover>0)].copy()
    eu=set(meta.loc[meta.Continent.eq("Europe"),"site_code"])
    d=d[d.site_code.isin(eu)].copy();require(len(d)==1748 and len(eu)==18,"source cohort")
    d["tax"]=d.standard_taxon.astype(str).str.strip();d["group"]=d.functional_group.fillna("UNKNOWN").astype(str).str.strip().str.upper().replace({"GRASS":"GRAMINOID"})
    mapped={k:mapper(k) for k in sorted(d.tax.unique())};require(sum(v is not None for v in mapped.values())==269,"mapping replay")
    d["key"]=d.tax.map(mapped)
    import zipfile
    with zipfile.ZipFile(work/"eiv.zip") as z:
        tx=pd.read_csv(io.BytesIO(prior.member(z,"EU454_PLANT_11511_SOURCE_EIV_EXACT_CROSSWALK.csv")),dtype={"speciesKey":str})
    nm=dict(zip(tx.speciesKey,tx.gbif_canonical_name))
    sg={k:set(g.group) for k,g in d.dropna(subset=["key"]).groupby("key")}
    active={v for b,v in graphs["old"]}&{v for b,v in graphs["clarke"]}&set(sg)
    keys=sorted(k for k in active if len(sg[k])==1 and "UNKNOWN" not in sg[k])
    require(len(keys)==66,"fixed pooled roster replay")
    names={k:norm(nm[k]) for k in keys};require(len(set(names.values()))==66,"accepted-name collision")
    G=np.array([next(iter(sg[k])) for k in keys]);gen=np.array([names[k].split()[0] for k in keys]);cand=sorted(common)
    A=np.array([[[(b,k) in graphs[c] for b in cand] for k in keys] for c in ("old","clarke")],int)
    require(A.shape==(2,66,94) and (A.sum(-1)>0).all(),"graph support")
    h,ha=traits("height",set(names.values()));s,sa=traits("sla",set(names.values()))
    print("LEDA_SOURCE_AUDIT",json.dumps({"height":ha,"sla":sa}),flush=True)
    panels={"joint_mean":(h["mean"],s["mean"]),"sla_mean":(s["mean"],),"height_single_sla_mean":(h["single"],s["mean"])}
    # Primary uses mean heights AND mean SLA, two catalogues. Other panels secondary only.
    out={};rosters={}
    for i,(name,axes) in enumerate(panels.items()):
        out[name],rosters[name]=geometry(keys,names,G,gen,A,axes,SEED+i)
    for panels_in_family in [("joint_mean",),("sla_mean","height_single_sla_mean")]:
        tests=[r for q in panels_in_family for r in out[q].get("rows",[])]
        if tests:
            # Unopened HOLD tests are p=1, not silently removed from multiplicity family.
            adj=multipletests([r["p"] for r in tests]+[1.]*(2*len(panels_in_family)-len(tests)),method="holm")[1]
            for r,pv in zip(tests,adj):r["holm"]=float(pv);r["supported"]=bool(pv<.05 and r["rho_group_centered"]>0 and r["rho_group_centered"]>r["conditional_null_mean"])
    # Same original local25 fixed candidates and exact plot denominators. Coverage audit only:
    # a trait+two-catalogue-positive common roster may be highly unrepresentative.
    pools=prior.load_pool(work,common,eu)["local25"][0]
    cover={}
    for name,roster in rosters.items():
        rows=[]
        for sid,cons in sorted(pools.items()):
            a={v for b,v in graphs["old"] if b in cons}&{v for b,v in graphs["clarke"] if b in cons}&roster
            for (block,plot),v in d[d.site_code==sid].groupby(["block","plot"]):
                rows.append({"site":sid,"block":str(block),"plot":str(plot),"arm":str(v.trt.iloc[0]).strip().casefold(),"covered_fraction":float(v.loc[v.key.isin(a),"max_cover"].sum()/v.max_cover.sum())})
        r=pd.DataFrame(rows);require(len(r)==72,"local25 plot support")
        site=r.groupby(["site","block","arm"]).covered_fraction.mean().groupby(["site","arm"]).mean().unstack()
        cover[name]={"arm_mean":site.mean().to_dict(),"sites_both_70pct":int((site.min(axis=1)>=.7).sum()),"plot_count":len(r),"community_FD_gate":"PASS" if (site.min(axis=1)>=.7).sum()>=10 and site.mean().min()>=.9 else "HOLD"}
    return {"status":"SOURCE_FIXED_GEOMETRY_COMPLETE","source":{"height":ha,"sla":sa},"pooled_species":66,"panels":out,"local25_coverage":cover,"primary_joint":bool(out["joint_mean"]["status"]=="COMPLETE" and all(r["supported"] for r in out["joint_mean"]["rows"])),"limits":"Retrospective pooled documented profile geometry, not field feeding, physiological equivalence, biomass, or causal sewage; no independent field replication; no plot-level FD fitted."}
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    try:j=run(a.work)
    except Exception as e:j={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:350]}
    (a.out/"result.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n");print(json.dumps(j,allow_nan=False),flush=True)
    if j["status"]=="SOURCE_OR_IMPLEMENTATION_HOLD":raise SystemExit(1)
