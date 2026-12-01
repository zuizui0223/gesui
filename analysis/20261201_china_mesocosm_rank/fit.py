#!/usr/bin/env python3
"""Source-gated China ExStream rank analysis; descriptive, no block inference."""
import hashlib, io, itertools, json, pathlib, sys
import numpy as np
import pandas as pd
import requests
ROOT=pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"analysis/20261201_reference_rank"))
from rank_fit import rank_weights, arm_metrics, check, BINS

META=["nutrient","sediment","flow","week","mesocosm","size"]
FACTORS=["nutrient","sediment","flow"]
PARENTS=["Ephemeroptera","Diptera","Trichoptera","Coleoptera","Plecoptera","Odonata","Megaloptera","Others"]
EXTRA={
 "Ephemeroptera":["mayfly nymph"],
 "Diptera":["Diptera?","Nymphomyiidae"],
 "Trichoptera":["Limnephilidae","Brachycentridae","Molannidae","Stenopsychidae","Odotonceridae"],
 "Plecoptera":["Taeniopterigidae","Styloperlidae","Peltoperlidae"]
}
KNOWN_SHARE={"Chironomidae":.481,"Baetidae":.211,"Ephemerillidae":.043}
SHA="6bb2fbea2e4b57a496714b98383537ef6e3d983e1a2cee1b3ca4a61c530d7ce3"
MD5="cf7594fb12e96912c60542b9ee3385dc"

def metrics(v,w):
    m=arm_metrics(v,w)
    p=v/v.sum()
    m["positive_label_richness"]=float((v>0).sum())
    m["simpson"]=float(p@p)
    m["normalized_hill2"]=float(1/(m["simpson"]*m["positive_label_richness"]))
    return m

def contrasts(d,labels,factor):
    other=["week"]+[x for x in FACTORS if x!=factor]
    rows=[]
    for key,g in d.groupby(other,sort=True):
        c=g.loc[g[factor]==0,labels].to_numpy(float)
        n=g.loc[g[factor]==1,labels].to_numpy(float)
        assert c.shape==n.shape==(4,len(labels))
        per=[]
        for i in range(4):
            donor=np.delete(c,i,axis=0).mean(0)
            w=rank_weights(donor)
            base=metrics(c[i],w)
            for t in n:
                mm=metrics(t,w)
                z={k:mm[k]-base[k] for k in mm}
                np.testing.assert_allclose(z["leader_share"]+z["gap_share"],z["max_share"],atol=1e-12,rtol=0)
                np.testing.assert_allclose(sum(z["cover_"+k] for k in BINS),z["total"],atol=1e-9,rtol=0)
                per.append(z)
        rr={k:float(np.mean([v[k] for v in per])) for k in per[0]}
        rr.update({k:int(v) for k,v in zip(other,key)})
        rr["factor"]=factor
        rows.append(rr)
    assert len(rows)==8
    return pd.DataFrame(rows)

def summarize(tab):
    metrics_cols=[k for k in tab if k not in ["week","factor","nutrient","sediment","flow"]]
    out=[]
    for f,g in tab.groupby("factor"):
        for k in metrics_cols:
            x=g[k].to_numpy(float)
            out.append(dict(factor=f,endpoint=k,estimate=float(x.mean()),
                week2=float(g.loc[g.week==2,k].mean()),week3=float(g.loc[g.week==3,k].mean()),
                positive_strata=int((x>0).sum()),negative_strata=int((x<0).sum()),
                loo_min=float((x.sum()-x).min()/7),loo_max=float((x.sum()-x).max()/7)))
    return out

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    r={"status":"SOURCE_STOP","no_inferential_tests":True,"source_sha":SHA}
    try:
        assert check()
        meta=requests.get("https://api.figshare.com/v2/articles/11791287/versions/1",timeout=30)
        meta.raise_for_status()
        j=meta.json()
        assert j["id"]==11791287 and j["version"]==1
        f=[v for v in j["files"] if v["id"]==21519975]
        assert len(f)==1;f=f[0]
        assert f["name"]=="treatment_master_matrix.csv" and f["size"]==92415 and f["computed_md5"]==MD5
        a=requests.get(f["download_url"],timeout=45);a.raise_for_status();b=a.content
        assert len(b)==92415 and hashlib.sha256(b).hexdigest()==SHA and hashlib.md5(b).hexdigest()==MD5
        r["metadata_description"]=j.get("description","")
        print("SOURCE_DESCRIPTION",str(r["metadata_description"])[:16000],flush=True)
        d=pd.read_csv(io.BytesIO(b))
        assert d.shape==(576,76) and list(d.columns[:6])==META and not d.isna().any().any()
        labels=list(d.columns[6:]);x=d[labels].to_numpy(float)
        assert np.isfinite(x).all() and (x>=0).all() and np.all(x==np.floor(x))
        assert d.mesocosm.nunique()==64
        sizes={"size"+str(i) for i in range(1,9)}|{"total"}
        for _,g in d.groupby("mesocosm"):
            assert len(g)==9 and set(g["size"])==sizes
            assert all(g[k].nunique()==1 for k in FACTORS+["week"])
        t=d[d["size"]=="total"].copy().sort_values("mesocosm")
        s=d[d["size"]!="total"].groupby("mesocosm")[labels].sum().reindex(t.mesocosm)
        dif=t[labels].to_numpy()-s.to_numpy()
        r["size_total_qa"]={"unequal_cells":int((dif!=0).sum()),"max_abs":float(np.abs(dif).max()),"sum_difference":float(dif.sum())}
        assert set(t.week)=={2,3} and all(set(t[k])=={0,1} for k in FACTORS)
        assert (t.groupby(["week"]+FACTORS).size()==4).all() and len(t.groupby(["week"]+FACTORS))==16
        # Check algebraic group summaries independent of outcomes or treatments.
        verified=[];parent_checks=[];assignments={}
        for i,p in enumerate(PARENTS):
            end=labels.index(PARENTS[i+1]) if i+1<len(PARENTS) else len(labels)
            contiguous=labels[labels.index(p)+1:end]
            opts=[("contiguous",contiguous)]
            if p in EXTRA: opts.append(("with_appended",list(dict.fromkeys(contiguous+EXTRA[p]))))
            if p=="Others":
                exclude=set(sum(EXTRA.values(),[]))
                opts.append(("without_other_orders",[k for k in contiguous if k not in exclude]))
            exact_sets=set()
            for mode,sub in opts:
                if not sub:continue
                z=d[p]-d[sub].sum(axis=1)
                zt=t[p]-t[sub].sum(axis=1)
                exact=bool((zt==0).all())
                if exact:exact_sets.add(tuple(sub))
                parent_checks.append(dict(parent=p,mode=mode,n_children=len(sub),exact_rows=int((z==0).sum()),n_rows=len(z),max_abs=int(z.abs().max()),exact_total_rows=int((zt==0).sum()),max_abs_total=int(zt.abs().max()),grand_parent=int(t[p].sum()),grand_children=int(t[sub].sum().sum())))
            if len(exact_sets)==1:
                verified.append(p);assignments[p]=list(next(iter(exact_sets)))
        r["parent_checks"]=parent_checks;r["verified_aggregates"]=verified;r["assignments"]=assignments
        ks=[k for k in labels if k not in PARENTS]
        children=[k for p in PARENTS for k in assignments.get(p,[])]
        partition_ok=len(children)==len(set(children))==len(ks)==62 and set(children)==set(ks)
        total=int(t[ks].sum().sum())
        props={k:float(t[k].sum()/total) for k in KNOWN_SHARE}
        scale=4 if total*4==37244 else None
        strict=scale is not None and all(abs(props[k]-v)<=.000500001 for k,v in KNOWN_SHARE.items())
        leaf_dif=t[ks].to_numpy()-s[ks].to_numpy()
        r["leaf_size_qa"]={"unequal_cells":int((leaf_dif!=0).sum()),"max_abs":float(np.abs(leaf_dif).max()),"sum_difference":float(leaf_dif.sum())}
        r["candidate_qa"]={"full_total":int(t[labels].sum().sum()),"leaf_total":total,"paper_scale":scale,
             "props":props,"published_share_gate":strict,"partition_ok":partition_ok}
        print("COUNT_QA",json.dumps({k:r[k] for k in ["size_total_qa","leaf_size_qa","parent_checks","verified_aggregates","candidate_qa"]}),flush=True)
        if len(verified)!=8 or not partition_ok or scale is None:
            r["status"]="STOP_UNRESOLVED_TOTAL_COUNT_SEMANTICS";return
        # This is a new descriptive source-native analysis, NOT rescue of the strict published-statistics replay.
        r["prior_strict_published_statistics_gate"]="PASS" if strict else "FAIL_RETAINED"
        r["source_semantics_gate"]="PASS_EXACT_TOTAL_ROW_IDENTITIES"
        if (t[ks].sum(axis=1)<=0).any():
            r["status"]="STOP_EMPTY_COUNT_UNIT";return
        r["source_count_scale_to_paper"]=scale;r["native_count_labels"]=ks
        # Only consistency check, not provenance for experimental block IDs.
        ids=t.mesocosm.to_numpy(int)
        if set(ids)==set(range(1,65)):
            groups=[]
            for a,g in t.assign(provisional_id_group=(t.mesocosm-1)//16).groupby("provisional_id_group"):
                groups.append(dict(id_group=int(a),week_levels=sorted(map(int,g.week.unique())),cell_counts=[int(x) for x in g.groupby(FACTORS).size()]))
            r["unverified_contiguous_id_group_check"]=groups
        tab=pd.concat([contrasts(t,ks,f) for f in FACTORS],ignore_index=True)
        result=summarize(tab)
        td=t.copy();merged=ks.copy()
        for larva,adult in [("Elemidae","Elemidae_adult"),("Hydrophilidae","Hydrophilidae_adult")]:
            if larva in merged and adult in merged:
                td[larva]+=td[adult];merged.remove(adult)
        sen=summarize(pd.concat([contrasts(td,merged,f) for f in FACTORS],ignore_index=True))
        tab.to_csv(out/"stratum_contrasts.csv",index=False)
        pd.DataFrame(result).to_csv(out/"contrasts.csv",index=False)
        pd.DataFrame(sen).to_csv(out/"merged_adult_sensitivity.csv",index=False)
        r.update(status="COMPLETE_DESCRIPTIVE",results=result,merged_adult_sensitivity=sen,
                 interpretation="Code 1 minus 0; same-stream experiment, unknown tank IDs; no p or CI.")
        for z in result:print("RESULT",json.dumps(z,allow_nan=False),flush=True)
        for z in sen:
            if z["endpoint"] in ("max_share","leader_share","gap_share","leader_match"):
                print("SENSITIVITY",json.dumps(z,allow_nan=False),flush=True)
        print("BLOCK_QA",json.dumps(r.get("unverified_contiguous_id_group_check",None)),flush=True)
    finally:
        (out/"receipt.json").write_text(json.dumps(r,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
        print("FINAL_STATUS",r["status"],flush=True)
if __name__=="__main__":main(pathlib.Path(sys.argv[1]))
