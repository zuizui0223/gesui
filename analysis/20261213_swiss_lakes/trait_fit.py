#!/usr/bin/env python3
"""External morphological traits: exact identity, common-support accounting, no trait imputation."""
import collections as C, io, json, math, pathlib, re, sys, unicodedata
import numpy as np
import openpyxl
import trait_audit as ta
import paired_size as ps
import compensation as cp
import semantics as sem
PIN="0b4beb318130d4f2a40e2842819692b3e55e5ff315e393928d6aa085b85e82b7"
def need(x,m):
    if not x:raise ValueError(m)
def norm(x):
    return " ".join(unicodedata.normalize("NFC",str(x or "")).strip().casefold().split())
def blank(x):
    return norm(x) in {"","na","n/a","nan","none","unknown","-"}
def species(g,s):
    return re.fullmatch(r"[A-Za-z]+",str(g or "")) and re.fullmatch(r"[a-z][a-z-]+",str(s or "")) and norm(s) not in {"sp","spp","cf","aff","indet"}
def genus_label(g,s):
    return re.fullmatch(r"[A-Za-z]+",str(g or "")) and norm(s) in {"sp","sp.","spp","spp."}
def boolval(v):
    return int(v) if v in (0,1,"0","1") else None
def read_traits():
    b,rec=ta.retrieve();need(rec["sha256"]==PIN,"trait source SHA drift")
    wb=openpyxl.load_workbook(io.BytesIO(b),data_only=True,read_only=True)
    tab=list(wb["Phytoplankton traits database"].values)
    h=list(tab[0]);fields=["Genus + species name","Phylum","Genus","Species","Kind of infraspecific level: var./f./ssp.","Infraspecific name","Determination uncertainty level","Nano/microphytoplankton","Colonial","Filament","Mixotrophic","Autotrophic","Heterotrophic","Maximal length of the algal object","Reference biovolume"]
    need(all(h.count(k)==1 for k in fields),"trait schema drift")
    rows=[dict(zip(h,r)) for r in tab[1:] if not blank(r[0])]
    dic=C.defaultdict(list);audit=C.Counter();classes=C.Counter()
    for r in rows:
        g=r["Genus"];s=r["Species"];kind=r["Kind of infraspecific level: var./f./ssp."];infra=r["Infraspecific name"];unc=r["Determination uncertainty level"]
        if not blank(kind) or not blank(infra) or not blank(unc):audit["infraspecific_or_uncertain"]+=1;continue
        issp=bool(species(g,s));isgen=bool(genus_label(g,s))
        if not (issp or isgen):audit["nonliteral_rank"]+=1;continue
        # Explicit source genus label only. No species inheriting genus traits.
        k=(norm(r["Phylum"]),norm(g),norm(s) if issp else "sp")
        if norm(r["Genus + species name"]).rstrip(".")!= (norm(g)+" "+norm(s)).rstrip("."):
            audit["name_field_inconsistent"]+=1;continue
        n=norm(r["Nano/microphytoplankton"])
        classes[n]+=1
        flags=[boolval(r[k]) for k in ("Colonial","Filament","Mixotrophic","Autotrophic","Heterotrophic")]
        if n not in {"nanophytoplankton","microphytoplankton"} or any(v is None for v in flags):audit["missing_trait_fields"]+=1;continue
        dic[k].append((int(n=="nanophytoplankton"),*flags))
    # Exclude duplicate keys even when trait profiles agree: one native taxon to one original reference row.
    lookup={k:v[0] for k,v in dic.items() if len(v)==1}
    audit["duplicate_trait_keys"]=sum(len(v)>1 for v in dic.values())
    codebook={}
    for r in wb["read me 1"].values:
        if r and r[0] in fields:codebook[r[0]]=[str(x or "") for x in r[1:]]
    wb.close()
    return lookup,{"source":rec,"nonblank_named_rows":len(rows),"literal_unique_complete_trait_keys":len(lookup),"exclusions":dict(audit),"nano_micro_literals":dict(classes),"codebook":codebook}
def native_map(lakes,lookup):
    z=sem.retrieve();rows=cp.read(z,*cp.META,sep=";")
    ids={t for _,taxa,_ in lakes.values() for t in taxa}
    rr=C.defaultdict(list)
    for r in rows:
        if r["id_CH"] in ids:rr[r["id_CH"]].append(r)
    mapping={};rank={};st=C.Counter();phmap=C.Counter()
    for t in sorted(ids):
        if len(rr[t])!=1:st["nonunique_native_metadata"]+=1;continue
        r=rr[t][0];g=r["genus"];s=r["species"];p=norm(r["phylum"])
        if not blank(r["size"]):st["native_size_qualifier"]+=1;continue
        sp=bool(species(g,s));ge=bool(genus_label(g,s))
        if not(sp or ge):st["nonliteral_native_rank"]+=1;continue
        k=(p,norm(g),norm(s) if sp else "sp")
        if k not in lookup:st["no_unique_same_phylum_literal_trait"]+=1;continue
        # No synonym or phylum harmonization, no unverified taxonomic transfer.
        mapping[t]=lookup[k];rank[t]="species" if sp else "direct_genus_label"
        st["mapped_"+rank[t]]+=1;phmap[p]+=1
    return mapping,rank,{"total_ids":len(ids),"mapping_status":dict(st),"mapped_phyla":dict(phmap)}
TRAITS=("nano","colonial","filament","mixotrophic","autotrophic","heterotrophic")
def summary_by_year(rows,keys):
    yrs=sorted({r["year"] for r in rows})
    if not yrs:return {}
    return {k:float(np.mean([np.mean([r[k] for r in rows if r["year"]==y]) for y in yrs])) for k in keys}
def fit(rr):
    if len(rr)<40 or len({r["year"] for r in rr})<8:return {"status":"SUPPORT_HOLD","pairs":len(rr),"years":len({r["year"] for r in rr})}
    X=np.array([r["X"] for r in rr]);Y=np.array([r["Y"] for r in rr])
    cnt=C.Counter(r["year"] for r in rr);w=np.array([1/cnt[r["year"]] for r in rr])
    mu=np.average(X,axis=0,weights=w);sd=np.sqrt(np.average((X-mu)**2,axis=0,weights=w))
    if (sd<1e-12).any():return {"status":"CONSTANT_CONTROL_HOLD","pairs":len(rr)}
    D=np.column_stack([np.ones(len(X)),(X-mu)/sd]);A=D*np.sqrt(w)[:,None];B=Y*np.sqrt(w)[:,None]
    beta,_,rank,_=np.linalg.lstsq(A,B,rcond=1e-10)
    if rank!=D.shape[1]:return {"status":"RANK_HOLD","pairs":len(rr)}
    ps.close(beta,np.linalg.solve(A.T@A,A.T@B),"independent trait regression")
    z=beta[1]
    names=[k+"_"+s+"_share_pp" for k in TRAITS+("broad_phylum",) for s in ("count","volume")]
    return {"status":"COMPLETE","pairs":len(rr),"years":len(cnt),"coefficients":dict(zip(names,z.tolist()))}
def one(l,monthly,taxa,ph,phyla,mapping,rank,chem,allow_genus):
    keep=np.array([t in mapping and (allow_genus or rank[t]=="species") for t in taxa])
    n=len(taxa);sup={"matched_labels":int(keep.sum()),"native_labels":n,"months_before":len(monthly)}
    if not keep.any():return {**sup,"status":"NO_MATCH"}
    F=np.array([mapping[t] for t in taxa if t in mapping and (allow_genus or rank[t]=="species")],dtype=float)
    need(F.shape==(keep.sum(),len(TRAITS)),"matched trait dimensions")
    masks=np.column_stack([F,np.array([phyla[i] in ps.FOOD["broad"] for i in ph[keep]],float)])
    q={}
    cvr=[]
    for m,a in monthly.items():
        cov=a[:,keep].sum(1)/a.sum(1);cvr.append(cov)
        # fixed ≥70% mapped abundance AND derived volume of already known-phylum roster.
        if min(cov)>=.7:q[m]=a[:,keep]
    sup["median_coverage_count_volume"]=np.median(cvr,axis=0).tolist()
    sup["qualified_months"]=len(q)
    raw=[];rr=[]
    for m,b in sorted(q.items()):
        if m-12 not in q:continue
        a=q[m-12]
        if min(a.sum(1).min(),b.sum(1).min())<=0:continue
        s0=(a@masks)/a.sum(1)[:,None];s1=(b@masks)/b.sum(1)[:,None]
        # Nonexclusive binary trait classes; shares not compositional across traits.
        row={"year":m//12}
        for j,k in enumerate(TRAITS+("broad_phylum",)):
            for i,scale in enumerate(("count","volume")):
                d=b[i]-a[i];amp=np.abs(d).sum()
                mask=masks[:,j]==1
                if amp>0:
                    f=d[mask].sum();o=d[~mask].sum()
                    row[k+"_"+scale+"_between"]=(abs(f)+abs(o)-abs(f+o))/amp
                else:row[k+"_"+scale+"_between"]=0.
        raw.append(row)
        if (l,m) not in chem or (l,m-12) not in chem:continue
        p,t=chem[l,m];p0,t0=chem[l,m-12]
        if min(p,p0)<0:continue
        # Same design and same rows for all trait responses; baseline broad shares
        # + baseline nano shares on both scales, temperature and season.
        rr.append({"year":m//12,"X":[math.log1p(p)-math.log1p(p0),t-t0,math.log1p(p0),*s0[:,0],*s0[:,-1],math.sin(2*math.pi*(m%12)/12),math.cos(2*math.pi*(m%12)/12)],"Y":(100*(s1-s0)).T.reshape(-1)})
    sup["paired_months"]=len(raw);sup["paired_years"]=len({r["year"] for r in raw})
    if len(raw)<40 or sup["paired_years"]<8:return {**sup,"status":"TRAIT_PANEL_SUPPORT_HOLD","chemistry_pairs":len(rr)}
    return {**sup,"status":"ACCOUNTING_COMPLETE","accounting":summary_by_year(raw,[k for k in raw[0] if k!="year"]),"association":fit(rr)}
def main():
    lookup,receipt=read_traits()
    lakes,phyla,chem,_=ps.native()
    mp,rank,audit=native_map(lakes,lookup)
    out={}
    for label,allow in (("primary_literal_species",False),("secondary_direct_genus_label",True)):
        by={l:one(l,*v,phyla,mp,rank,chem,allow) for l,v in sorted(lakes.items())}
        ac=[v for v in by.values() if v["status"]=="ACCOUNTING_COMPLETE"]
        f=[v["association"]["coefficients"] for v in ac if v["association"]["status"]=="COMPLETE"]
        # Four lake support required. No population CI; no promotion of secondary.
        out[label]={"by_lake":by,"accounting_lakes":len(ac),"association_lakes":len(f),"cross_lake_status":"COMPLETE" if len(f)>=4 else "CROSS_LAKE_SUPPORT_HOLD",
            "equal_lake_accounting":{k:float(np.mean([v["accounting"][k] for v in ac])) for k in ac[0]["accounting"]} if len(ac)>=4 else None,
            "equal_lake_coefficients":{k:float(np.mean([v[k] for v in f])) for k in f[0]} if len(f)>=4 else None,
            "positive_lakes":{k:sum(v[k]>0 for v in f) for k in f[0]} if len(f)>=4 else None}
    return {"status":"COMPLETE","trait_receipt":receipt,"mapping":audit,"panels":out,"limits":"External literature-based reference traits, possibly shared literature, not independent field experiment or actual ingestion. Nano/micro defined by object dimensions and reference volume; no actual colony length, toxin or mixotrophic feeding measured. Conservative exact same-phylum literal matching, no synonyms, no rank inheritance or missing→zero. Secondary only exact explicit genus-level labels. Primary common ≥70% count and volume coverage within parent mapped roster, ≥40 annual pairs and ≥8 years per lake, ≥4 fitted lakes. Trait shares conditional to matched roster; no whole-community extrapolation, no causal nutrient or sewage, no new grazer forecast. Prior FAIL preserved."}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    try:j=main()
    except Exception as e:
        import traceback;traceback.print_exc()
        j={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (o/"trait_fit.json").write_text(json.dumps(j,indent=2,ensure_ascii=True,allow_nan=False)+"\n")
    print("TRAIT_FIT",json.dumps(j,ensure_ascii=True,allow_nan=False),flush=True)
    if j["status"]!="COMPLETE":raise SystemExit(1)
