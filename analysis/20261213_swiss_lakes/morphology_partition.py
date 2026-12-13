#!/usr/bin/env python3
"""Taxon-constrained reference morphology partition on the frozen six-lake panel."""
import collections as C,csv,hashlib,io,json,pathlib,sys
import numpy as np
import partial_id as pi
import priority_morphology as pm
import french_trait_fit as fr
import trait_fit as tf
import paired_size as ps
import compensation as cp
import harmonization as hz
import semantics as sem
def need(b,m):pi.need(b,m)
def close(a,b,m):pi.close(a,b,m)
def tri_or(a,b):
    return 1 if a==1 or b==1 else 0 if a==0 and b==0 else None
def tri_and(a,b):
    return 0 if a==0 or b==0 else 1 if a==1 and b==1 else None
def french_fields():
    rec=hz.french()
    need(rec["status"]=="FRENCH_SOURCE_VERIFIED" and rec["sha256"]==fr.FRENCH_SHA and rec["file_id"]==102951,"pinned French source")
    b=hz.get(f"https://{rec['host']}/api/access/datafile/{rec['file_id']}?format=original",rec["bytes"])
    need(hashlib.sha256(b).hexdigest()==fr.FRENCH_SHA,"French bytes")
    rr=list(csv.DictReader(io.StringIO(b.decode(rec["encoding"])),delimiter=";"))
    need(len(rr)==636,"French rows")
    dic=C.defaultdict(list)
    for r in rr:
        name=fr.binomial(r["Taxa_Name"])
        if not name or fr.binomial(r["Species"])!=name or tf.norm(r["Genus"])!=name[0]:continue
        p=tf.norm(r["Phylum"]);cl=tf.norm(r["Class"])
        bridge=p=="miozoa" and cl=="dinophyceae" and r["Phytoplankton_Group"]=="Dinophytes"
        p="dinophyta" if bridge else p
        forms={r["Life_Form"],r["Life_Form2"]}
        valid=forms<={"Cel.","Col.","Fil.","None"} and r["Life_Form"]!="None"
        # Do not require numerical size or nutrition for independent morphology.
        f=int("Fil." in forms) if valid else None
        c=int("Col." in forms) if valid else None
        m=int(r["Mucilage"]) if r["Mucilage"] in {"0","1"} else None
        v=(f,c,tri_or(f,c),m,tri_and(c,m))
        dic[(p,*name)].append((v,bridge,cl))
    return {k:v[0] for k,v in dic.items() if len(v)==1}
def combine(ids,r,f,j,k,mode,priority):
    a=np.full(len(ids),-1,dtype=int);status=C.Counter()
    for i,t in enumerate(ids):
        x=r[t][j] if t in r else None;y=f[t][k] if t in f else None
        z=priority.get(t) if mode=="reference_plus_morphology" else None
        observed=[v for v in (x,y,z) if v is not None]
        if not observed:status["unknown"]+=1;continue
        if len(set(observed))>1:status["conflict"]+=1;continue
        if mode=="both_references_only" and (x is None or y is None):
            status["single_source_held"]+=1;continue
        a[i]=observed[0];status["known"]+=1
    return a,dict(status)
def masked(a,mask):
    return np.where(mask,a,0)
def complement(a,mask):
    return np.where(mask,np.where(a<0,-1,1-a),0)
def summary(coeff,mass,state,mask,ids,meta):
    # Taxonomic structural zeros excluded from within-domain coverage.
    avg=np.stack([coeff[l] for l in sorted(coeff)]).mean(0)
    mm=np.stack([mass[l] for l in sorted(mass)]).mean(0)
    known=(state>=0)&mask
    b=pm.summarize(coeff,state,ids)
    denom=mm[:,mask].sum(1)
    cover=np.divide(mm[:,known].sum(1),denom,out=np.zeros(2),where=denom>0)
    result={"domain_labels":int(mask.sum()),"known_domain_labels":int(known.sum()),"positive_domain_labels":int(((state==1)&mask).sum()),"unknown_domain_labels":int(((state<0)&mask).sum()),"domain_mean_count_volume_share":denom.tolist(),"within_domain_known_mass_fraction":cover.tolist(),"scales":b}
    for k,s in enumerate(pi.SCALES):
        unknown=np.flatnonzero(state<0)
        ii=sorted(unknown,key=lambda i:(-abs(avg[k,i]),ids[i]))[:5]
        b[s]["remaining_priorities"]=[{"id":ids[i],"name":meta[ids[i]]["affiliation"],"width_pp":float(abs(avg[k,i])),"coefficient_if_positive":float(avg[k,i])} for i in ii]
    return result
def main():
    parent,oldsize=pi.get_parent()
    oldfr,_=fr.flookup();rl,_=tf.read_traits();lakes,phyla,chem,_=ps.native()
    old,rk,_=tf.native_map(lakes,rl);r,f,_=fr.matches(lakes,old,rk,rl,oldfr)
    _,agr=fr.agreement(r,f);need(agr==parent["agreement"],"PR253 agreement replay")
    ff=french_fields()
    r2,f2,ma=fr.matches(lakes,old,rk,rl,ff)
    need(r2==r,"Rimet parent mapping")
    for t,v in f.items():
        need(t in f2 and f2[t][:2]==(v[2],v[1]),"French old morphology replay")
    # Same native labels, exact parent support.
    ids=sorted({t for _,taxa,_ in lakes.values() for t in taxa});need(len(ids)==551,"native ID count")
    ix={t:i for i,t in enumerate(ids)}
    z=sem.retrieve();meta={x["id_CH"]:x for x in cp.read(z,*cp.META,sep=";") if x["id_CH"] in ix}
    coeff,mass,support=pi.build(lakes,phyla,chem,ids,oldsize)
    ref=json.loads((pathlib.Path(__file__).resolve().parents[2]/"results/swiss_priority_morphology_20261213_v0_1.json").read_text())["result"]
    base,_=pi.trait_state(ids,r,f,tf.TRAITS.index("filament"),"allow_single")
    priority={}
    for tr,t,value,name,why,urls in pm.EVIDENCE:
        if tr!="filament":continue
        need(meta[t]["affiliation"]==name and base[ix[t]]<0,"priority evidence identity")
        priority[t]=value;base[ix[t]]=value
    old_b=pm.summarize(coeff,base,ids)
    for s in pi.SCALES:
        q=ref["panels"]["filament"]["scenarios"]["morphology_evidence"][s]
        close([old_b[s]["lower"],old_b[s]["upper"]],[q["lower"],q["upper"]],"PR255 priority endpoint replay")
    # Organized morphology is the OR of source colonial and filament flags,
    # not automatically true for all members of a phylum.
    rm={t:(v[2],v[1],tri_or(v[2],v[1])) for t,v in r.items()}
    chain=pm.CHAIN[1];need(meta[chain]["affiliation"]==pm.CHAIN[2],"chain evidence identity")
    org_priority={t:1 for t,v in priority.items() if v==1};org_priority[chain]=1
    cy=np.array([tf.norm(meta[t]["phylum"])=="cyanobacteria" for t in ids])
    di=np.array([tf.norm(meta[t]["phylum"])=="bacillariophyta" for t in ids])
    rest=~(cy|di);allmask=np.ones(len(ids),bool)
    avg=np.stack([coeff[l] for l in sorted(coeff)]).mean(0)
    panels={}
    for mode in ("reference_only","reference_plus_morphology","both_references_only"):
        fil,fs=combine(ids,rm,f2,0,0,mode,priority)
        org,os=combine(ids,rm,f2,2,2,mode,org_priority)
        groups={
          "cyano_filament":(masked(fil,cy),cy),
          "cyano_not_filament":(complement(fil,cy),cy),
          "diatom_colonial_or_filament":(masked(org,di),di),
          "diatom_neither":(complement(org,di),di),
          "other_colonial_or_filament":(masked(org,rest),rest),
          "other_neither":(complement(org,rest),rest)}
        # Each admissible assignment partitions the three taxonomic domains
        # into two complementary states. No double counting or unconstrained
        # opposing choices when summing a domain's two members.
        for a,b,mask in (("cyano_filament","cyano_not_filament",cy),("diatom_colonial_or_filament","diatom_neither",di),("other_colonial_or_filament","other_neither",rest)):
            u=groups[a][0];v=groups[b][0]
            need(np.array_equal(u<0,v<0),"complement unknown mismatch")
            for k,s in enumerate(pi.SCALES):
                p=pi.bounds(avg[k],u)[0];q=pi.bounds(avg[k],v)[0];total=float(avg[k]@mask)
                close([p["lower"]+q["upper"],p["upper"]+q["lower"]],[total,total],"joint complement endpoints")
        g={k:summary(coeff,mass,s,m,ids,meta) for k,(s,m) in groups.items()}
        # Disjoint domains => sharp contrast by separately attaining endpoints.
        contrast={}
        for scale in pi.SCALES:
            a=g["cyano_filament"]["scales"][scale];b=g["diatom_colonial_or_filament"]["scales"][scale]
            lo=a["lower"]-b["upper"];hi=a["upper"]-b["lower"]
            contrast[scale]={"lower":lo,"upper":hi,"direction":"negative" if hi< -1e-10 else "positive" if lo>1e-10 else "unidentified"}
        panels[mode]={"source_disposition":{"filament":fs,"organized":os},"groups":g,"cyano_filament_minus_diatom_organized":contrast}
    # Explicit French Mucilage binary column, separate nonexclusive trait;
    # no morphological inheritance or assertion that absence of a source is zero.
    for j,name in ((3,"mucilage"),(4,"mucilage_and_colonial")):
        st=np.array([f2[t][j] if t in f2 and f2[t][j] is not None else -1 for t in ids])
        panels[name+"_french_only"]=summary(coeff,mass,st,allmask,ids,meta)
    totals={k:{s:float(avg[i]@m) for i,s in enumerate(pi.SCALES)} for k,m in (("cyanobacteria",cy),("diatoms",di),("other",rest))}
    for s in pi.SCALES:close(sum(v[s] for v in totals.values()),0.,"taxonomic whole-share closure")
    return {"status":"COMPLETE","support":support,"parent_255_replayed":True,"french_field_specific":{"native_mapped_rows":len(f2),"previous_complete_profiles":len(f),"mapping":ma["french_matches"],"morphology_defined":sum(v[0] is not None for v in f2.values()),"mucilage_defined":sum(v[3] is not None for v in f2.values())},"exact_phylum_share_coefficients":totals,"panels":panels,"limits":"Same 997-pair parent cohort, finite-sample identification conditional on fixed reference flags. Taxonomy constrains group membership; six exhaustive categories use filament for cyanobacteria, colonial OR filament for diatoms and others. The latter are not strict chain or actual solitary measurements. French field-specific extension uses pinned original file; morphology and mucilage can be known without all six parent traits. Single reference and literature scenarios conditional; both-reference sensitivity excludes those. Conflicts remain unknown. Complement intervals linked, not summed as independent. Mucilage separate overlapping trait. No observed ingestion, actual colony dimensions, nutrient causal effect, wastewater attribution, new grazer fit, or statistical CI."}
def compact(r):
    if r["status"]!="COMPLETE":return r
    def slim(v):
        return {**{k:x for k,x in v.items() if k!="scales"},"scales":{s:{k:x for k,x in b.items() if k in ("lower","upper","width","direction","known_contribution","positive_lakes_robust","negative_lakes_robust","remaining_priorities")} for s,b in v["scales"].items()}}
    panels={}
    for k,v in r["panels"].items():
        panels[k]={**{q:x for q,x in v.items() if q!="groups"},"groups":{g:slim(x) for g,x in v["groups"].items()}} if "groups" in v else slim(v)
    # Full lake intervals and priority lists are archived in the CI artifact.
    for v in panels.values():
        if "groups" in v:
            for g in v["groups"].values():
                for b in g["scales"].values():b.pop("remaining_priorities",None)
        else:
            for b in v["scales"].values():b.pop("remaining_priorities",None)
    return {**r,"panels":panels}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:
        import traceback;traceback.print_exc()
        r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (o/"morphology_partition.json").write_text(json.dumps(r,indent=2,ensure_ascii=True,allow_nan=False)+"\n")
    print("MORPHOLOGY_PARTITION",json.dumps(compact(r),ensure_ascii=True,allow_nan=False),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
