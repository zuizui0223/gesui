#!/usr/bin/env python3
"""Targeted morphology evidence scenarios on the frozen PR254 full cohort.
Not a replacement for published reference flags. No imputation beyond listed IDs."""
import json, pathlib, sys, collections as C
import numpy as np
import partial_id as pi
import french_trait_fit as fr
import trait_fit as tf
import paired_size as ps
import compensation as cp
import semantics as sem
# Fixed before recalculating effects. Scope: recorded morphotypes, not actual
# in-situ cell/colony sizes or every life-history stage.
EVIDENCE=[
("filament","332",1,"Oscillatoria/Limnothrix/Planktothrix sp","All three candidate genera have trichomes",["https://dornsife.usc.edu/cyanobacteria-guide/oscillatoria/","https://pmc.ncbi.nlm.nih.gov/articles/PMC6256058/","https://pmc.ncbi.nlm.nih.gov/articles/PMC4892429/"]),
("filament","2021",0,"Rhodomonas sp","Genus diagnosis biflagellate unicells",["https://cfb.unh.edu/phycokey/Choices/Cryptophyceae/Photosynthetic%20Cryptomonads/RHODOMONAS/Rhodomonas_key.htm"]),
("filament","2022",0,"Rhodomonas lens","Species morphology, single spindle-shaped flagellate; genus diagnosis",["https://www.nies.go.jp/chiiki1/protoz/morpho/flagella/rhodomon.htm","https://cfb.unh.edu/phycokey/Choices/Cryptophyceae/Photosynthetic%20Cryptomonads/RHODOMONAS/Rhodomonas_key.htm"]),
("filament","2097",0,"Cryptomonas sp","Genus diagnosis biflagellate unicells",["https://cfb.unh.edu/phycokey/Choices/Cryptophyceae/Photosynthetic%20Cryptomonads/CRYPTOMONAS/Cryptomonas_key.html"]),
("filament","2001",0,"Cryptomonas sp","Genus diagnosis biflagellate unicells",["https://cfb.unh.edu/phycokey/Choices/Cryptophyceae/Photosynthetic%20Cryptomonads/CRYPTOMONAS/Cryptomonas_key.html"]),
("filament","118",0,"Gomphosphaeria aponina","Spherical colonies of separated cells on radial mucilage stalks, not cellular trichomes",["https://www.ebr.or.kr/journal/article.php?Array=&code=95553","https://cfb.unh.edu/phycokey/Choices/Cyanobacteria/cyano_colonies/GOMPHOSPHAERIA/Gomphosphaeria_key.html"]),
("filament","113",0,"Coelosphaerium minutissimum","Spherical peripheral cell colonies; no filamentous internal structure",["https://www.kahaku.go.jp/research/db/botany/microalgae/aoko/database/0-2-10010.html"]),
("filament","111",0,"Coelosphaerium sp","Genus description spherical mucilaginous colony without internal filaments",["https://www.kahaku.go.jp/research/db/botany/microalgae/dam/taxa/cy1-1.html"]),
("filament","614",0,"Uroglena sp","Taxonomic revision: spherical colonies of peripheral cells, connected by non-cellular threads",["https://www.tandfonline.com/doi/full/10.1080/09670262.2021.1892196"]),
("nano","341",0,"Planktothrix rubescens","Lake Zurich filament lengths normally far exceed 20 um; object-level reference size scenario, not every fragment",["https://nph.onlinelibrary.wiley.com/doi/10.1111/j.1469-8137.2005.01508.x","https://pressto.amu.edu.pl/index.php/biorc/article/view/v10119-012-0029-y"])
]
CHAIN=("filament","1307","Aulacoseira granulata","Filamentous chain colonies; retain both coding conventions",["https://diatoms.org/species/45256/aulacoseira_granulata","https://www.nature.com/articles/s41597-026-07836-6"])
HELD={"1003":"Cyclotella genus includes solitary and filamentous colonies; do not force a flag","612":"Erkenia sp: exact native species unknown; single culture synonym is insufficient","199":"unresolved native label","500":"unresolved native label","1706":"not included in frozen evidence subset","1726":"not included in frozen evidence subset","3441":"Staurastrum usually solitary but not universal","341_colonial":"filaments versus colonies convention not resolved"}
def need(x,m):pi.need(x,m)
def close(a,b,m):pi.close(a,b,m)
def summarize(coeff,state,ids):
    C0=np.stack([coeff[l] for l in sorted(coeff)]);avg=C0.mean(0)
    out={}
    for k,s in enumerate(pi.SCALES):
        b,lo,hi=pi.bounds(avg[k],state)
        close(np.mean(C0[:,k]@lo),b["lower"],"shared lower witness");close(np.mean(C0[:,k]@hi),b["upper"],"shared upper witness")
        b["by_lake"]={l:pi.bounds(coeff[l][k],state)[0] for l in sorted(coeff)}
        b["positive_lakes_robust"]=sum(v["direction"]=="positive" for v in b["by_lake"].values())
        b["negative_lakes_robust"]=sum(v["direction"]=="negative" for v in b["by_lake"].values())
        # Minimum further determinations that could make either sign identified,
        # in the most favorable case. This is a lower bound, NOT a guarantee.
        u=state<0
        def minimum(x,target):
            if target< -1e-10:return 0
            v=sorted(abs(x),reverse=True);c=0
            for i,a in enumerate(v,1):
                c+=a
                if c>target+1e-10:return i
            return None
        b["best_case_more_labels_for_negative"]=minimum(avg[k,u],b["upper"])
        b["best_case_more_labels_for_positive"]=minimum(avg[k,u],-b["lower"])
        out[s]=b
    return out
def main():
    prior,oldsize=pi.get_parent()
    fl,_=fr.flookup();rl,_=tf.read_traits();lakes,phyla,chem,_=ps.native()
    old,rk,_=tf.native_map(lakes,rl)
    r,f,_=fr.matches(lakes,old,rk,rl,fl);_,agreement=fr.agreement(r,f)
    need(agreement==prior["agreement"],"PR253 agreement replay")
    ids=sorted({t for _,taxa,_ in lakes.values() for t in taxa});ix={t:i for i,t in enumerate(ids)}
    z=sem.retrieve();meta={x["id_CH"]:x for x in cp.read(z,*cp.META,sep=";") if x["id_CH"] in ix}
    coeff,mass,support=pi.build(lakes,phyla,chem,ids,oldsize)
    parent_path=pathlib.Path(__file__).resolve().parents[2]/"results/swiss_partial_id_20261213_v0_1.json"
    parent=json.loads(parent_path.read_text())["result"]
    avg=np.stack(list(coeff.values())).mean(0)
    M=np.stack(list(mass.values())).mean(0)
    panels={}
    for trait in ("filament","nano"):
        j=tf.TRAITS.index(trait);base,_=pi.trait_state(ids,r,f,j,"allow_single")
        orig=summarize(coeff,base,ids)
        for s,b in orig.items():
            q=parent["panels"]["allow_single"][trait]["scales"][s]
            close([b["lower"],b["upper"]],[q["lower"],q["upper"]],"PR254 exact endpoints")
        ext=base.copy();ledger=[]
        for tr,t,value,name,why,urls in EVIDENCE:
            if tr!=trait:continue
            need(t in ix and meta[t]["affiliation"]==name,"native name mismatch "+t)
            i=ix[t];need(ext[i]==-1,"attempt overwrite established trait "+t)
            ext[i]=value
            ledger.append({"id":t,"name":name,"reference_flag":value,"reason":why,"urls":urls,"coefficients_pp":dict(zip(pi.SCALES,avg[:,i].tolist())),"mean_count_volume_share":M[:,i].tolist()})
        sc={"parent":orig,"morphology_evidence":summarize(coeff,ext,ids)}
        if trait=="filament":
            t=CHAIN[1];i=ix[t];need(meta[t]["affiliation"]==CHAIN[2] and ext[i]==-1,"chain identity")
            for v in (0,1):
                a=ext.copy();a[i]=v;sc["chain_excluded" if v==0 else "chain_included"]=summarize(coeff,a,ids)
            # Conditional union of chain codings equals leaving its flag unknown.
            for s in pi.SCALES:
                a,b=sc["chain_excluded"][s],sc["chain_included"][s]
                close([min(a["lower"],b["lower"]),max(a["upper"],b["upper"])],[sc["morphology_evidence"][s]["lower"],sc["morphology_evidence"][s]["upper"]],"chain union")
        panels[trait]={"new_flags":ledger,"parent_known_ids":int((base>=0).sum()),"scenario_known_ids":int((ext>=0).sum()),"scenarios":sc}
    return {"status":"COMPLETE","support":support,"parent_254_endpoints_replayed":True,"panels":panels,"chain_evidence":CHAIN,"held":HELD,"limits":"Post-result priority evidence sensitivity, not source replacement. Fixed binary reference morphotype conditional on published genus/species diagnosis; not measured in-situ phenotype or diet. Native ambiguous groups resolved only when named alternatives share gross morphology. Chain convention remains uncertain; original Rimet/French disagreement not declared an error. All bounds marginal and finite-sample; prior matched-coverage HOLD preserved. No causal phosphate, wastewater or consumer effect. Best-case additional-label counts assume favorable outcomes, not actual information."}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:
        import traceback;traceback.print_exc()
        r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (o/"priority_morphology.json").write_text(json.dumps(r,indent=2,ensure_ascii=True,allow_nan=False)+"\n")
    if r["status"]=="COMPLETE":
        q={**r,"panels":{k:{**p,"scenarios":{s:{v:{a:b for a,b in x.items() if a!="by_lake"} for v,x in g.items()} for s,g in p["scenarios"].items()}} for k,p in r["panels"].items()}}
    else:q=r
    print("PRIORITY_MORPHOLOGY",json.dumps(q,ensure_ascii=True,allow_nan=False),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
