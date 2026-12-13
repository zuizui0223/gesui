#!/usr/bin/env python3
"""French reference coverage and conservative two-reference agreement panel.
Fixed parent support gates; no genus inheritance or inferred measured diet."""
import collections as C,csv,hashlib,io,json,pathlib,re,sys
import numpy as np
import harmonization as hz
import trait_fit as tf
import paired_size as ps
import compensation as cp
import semantics as sem
FRENCH_SHA="8c620d351b4a840961060e924dcaf9fd5d3c2679f9173365571616acbafed6b9"
def need(b,m):
    if not b:raise ValueError(m)
def binomial(s):
    m=re.fullmatch(r"([A-Z][A-Za-z]+)\s+([a-z][a-z-]+)",str(s or "").strip())
    return (tf.norm(m[1]),tf.norm(m[2])) if m and tf.species(*m.groups()) else None
def flookup():
    rec=hz.french()
    need(rec["status"]=="FRENCH_SOURCE_VERIFIED" and rec["sha256"]==FRENCH_SHA and rec["file_id"]==102951,"French version receipt")
    b=hz.get(f"https://{rec['host']}/api/access/datafile/{rec['file_id']}?format=original",rec["bytes"])
    need(hashlib.sha256(b).hexdigest()==FRENCH_SHA,"French exact bytes")
    rr=list(csv.DictReader(io.StringIO(b.decode(rec["encoding"])),delimiter=";"));need(len(rr)==636,"French rows")
    dic=C.defaultdict(list);st=C.Counter()
    for r in rr:
        name=binomial(r["Taxa_Name"])
        if not name or binomial(r["Species"])!=name or tf.norm(r["Genus"])!=name[0]:
            st["not_literal_species"]+=1;continue
        p=tf.norm(r["Phylum"]);cl=tf.norm(r["Class"])
        # Two sources use Dinophyta vs Miozoa; only explicit common class and
        # exact binomial may enter this narrowly scoped cross-phylum match.
        bridge=p=="miozoa" and cl=="dinophyceae" and r["Phytoplankton_Group"]=="Dinophytes"
        p="dinophyta" if bridge else p
        forms={r["Life_Form"],r["Life_Form2"]}
        if not forms<={"Cel.","Col.","Fil.","None"} or r["Life_Form"]=="None":st["life_form_hold"]+=1;continue
        leng=cp.num(r["max_Lenght"]);vol=cp.num(r["Ind_Biovolume"]);nut=r["Nutrition"]
        if not(np.isfinite(leng) and np.isfinite(vol) and leng>0 and vol>0 and nut in {"Autotrophic","Mixotrophic","Heterotrophic"}):
            st["trait_missing"]+=1;continue
        if leng==20 or vol==10000:st["threshold_boundary_hold"]+=1;continue
        profile=(int(leng<20 and vol<10000),int("Col." in forms),int("Fil." in forms),int(nut=="Mixotrophic"),int(nut=="Autotrophic"),int(nut=="Heterotrophic"))
        dic[(p,*name)].append((profile,bridge,cl))
    lookup={k:v[0] for k,v in dic.items() if len(v)==1}
    st["duplicate_keys_held"]=sum(len(v)>1 for v in dic.values())
    return lookup,{"native_rows":len(rr),"unique_complete_species_keys":len(lookup),"exclusions":dict(st),"data_sha256":FRENCH_SHA,"definitions":"French derived nano proxy uses max_Lenght and Ind_Biovolume under Rimet thresholds; life form 1 or 2 denotes presence; nutrition is main mode. These are reference classifications, not identical measurement protocols."}
def matches(lakes,old,rk,rimet,fr):
    ids={t for _,taxa,_ in lakes.values() for t in taxa}
    z=sem.retrieve();meta=cp.read(z,*cp.META,sep=";")
    rr={r["id_CH"]:r for r in meta if r["id_CH"] in ids};need(len(rr)==551,"parent native IDs")
    owners=C.defaultdict(set);names={}
    for t,r in rr.items():
        p=tf.norm(r["phylum"]);direct=binomial((r["genus"]+" "+r["species"]).strip())
        syn={v for x in re.split(r"[,;|\n]",r["synonyms"] or "") if (v:=binomial(x))}
        names[t]=(p,direct,syn)
        if direct:
            for v in syn|{direct}:owners[(p,*v)].add(direct)
    rmap={t:v for t,v in old.items() if rk[t]=="species"};fmap={};logs=[];st=C.Counter()
    for t,(p,direct,syn) in sorted(names.items()):
        r=rr[t]
        if not tf.blank(r["size"]) or direct is None:continue
        if t not in old:
            c=[(p,*v) for v in sorted(syn) if (p,*v) in rimet and len(owners[p,*v])==1 and direct in owners[p,*v]]
            if len(c)==1:rmap[t]=rimet[c[0]]
        # Direct exact match takes priority; author-recorded literal synonym is
        # admitted only if no direct match and exactly one unique owner.
        direct_key=(p,*direct)
        cand=[direct_key] if direct_key in fr else [(p,*v) for v in sorted(syn) if (p,*v) in fr and len(owners[p,*v])==1 and direct in owners[p,*v]]
        if len(cand)!=1:continue
        k=cand[0];profile,bridge,cl=fr[k]
        if bridge and tf.norm(r["class"])!="dinophyceae":st["cross_phylum_class_hold"]+=1;continue
        fmap[t]=profile
        typ="direct" if k==direct_key else "source_synonym"
        st[typ]+=1;st["explicit_dinophyceae_bridge"]+=int(bridge)
        logs.append({"native_id":t,"source_name":" ".join(direct),"French_name":" ".join(k[1:]),"method":typ,"class_bridge":bool(bridge)})
    need(len(rmap)==136,"PR253 Rimet synonym count replay")
    return rmap,fmap,{"french_matches":dict(st),"french_match_log":logs}
def agreement(r,f):
    both=set(r)&set(f);overlap={k:{"agree":sum(r[t][i]==f[t][i] for t in both),"disagree":sum(r[t][i]!=f[t][i] for t in both)} for i,k in enumerate(tf.TRAITS)}
    union={t:(r[t] if t in r else f[t]) for t in set(r)|set(f) if t not in both or r[t]==f[t]}
    return union,{"Rimet":len(r),"French":len(f),"both":len(both),"complete_profile_agree":sum(r[t]==f[t] for t in both),"complete_profile_conflict_held":sum(r[t]!=f[t] for t in both),"conservative_union":len(union),"trait_agreement":overlap}
def panel(lakes,phyla,chem,mp):
    rank={t:"species" for t in mp}
    by={l:tf.one(l,*v,phyla,mp,rank,chem,False) for l,v in sorted(lakes.items())}
    ac=[v for v in by.values() if v["status"]=="ACCOUNTING_COMPLETE"]
    fits=[v["association"]["coefficients"] for v in ac if v["association"]["status"]=="COMPLETE"]
    return {"by_lake":by,"accounting_lakes":len(ac),"association_lakes":len(fits),"cross_lake_status":"COMPLETE" if len(fits)>=4 else "CROSS_LAKE_SUPPORT_HOLD","equal_lake_coefficients":{k:float(np.mean([v[k] for v in fits])) for k in fits[0]} if len(fits)>=4 else None}
def main():
    fr,receipt=flookup();rimet,_=tf.read_traits();lakes,phyla,chem,_=ps.native()
    old,rk,_=tf.native_map(lakes,rimet);need(len(old)==126 and sum(v=="species" for v in rk.values())==125,"parent roster")
    r,f,audit=matches(lakes,old,rk,rimet,fr);u,agr=agreement(r,f)
    return {"status":"COMPLETE","french_receipt":receipt,"mapping":audit,"agreement":agr,"panels":{"rimet_author_synonyms":panel(lakes,phyla,chem,r),"french_reference":panel(lakes,phyla,chem,f),"conservative_agreement_union":panel(lakes,phyla,chem,u)},"limits":"Post-result coverage extension; French life form (primary or alternate) and main nutrition differ from Rimet trait definitions, and nano proxy is rederived on French max individual length and reference individual volume. Not experimental ingestion. Exact source-author synonym evidence, no independently verified live accepted-name authority. Dinophyta/Miozoa bridge requires exact binomial and explicit common Dinophyceae class. Conflicting complete profiles excluded from union; no rank inheritance or missing-as-zero. Same PR252 >=70% both-scale coverage, 40 pairs, 8 years, four fitted lakes. No effect rescue or causal nutrient inference."}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:
        import traceback;traceback.print_exc()
        r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (o/"french_trait_fit.json").write_text(json.dumps(r,indent=2,ensure_ascii=True,allow_nan=False)+"\n")
    print("FRENCH_TRAIT_FIT",json.dumps(r,ensure_ascii=True,allow_nan=False),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
