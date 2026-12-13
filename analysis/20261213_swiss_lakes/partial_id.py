#!/usr/bin/env python3
"""Sharp finite-sample binary reference-trait bounds on a fixed six-lake panel.
Unknown native-ID labels are free but constant across all dates and lakes.
"""
import collections as C,json,math,pathlib,sys
import numpy as np
import french_trait_fit as fr
import trait_fit as tf
import paired_size as ps
import compensation as cp
import semantics as sem
SCALES=("count","volume","volume_minus_count")
def need(b,m):
    if not b:raise ValueError(m)
def close(a,b,m):ps.close(a,b,m)
def get_parent():
    root=pathlib.Path(__file__).resolve().parents[2]
    return json.loads((root/"results/swiss_trait_harmonization_20261213_v0_1.json").read_text())["result"],json.loads((root/"results/swiss_paired_size_20261213_v0_1.json").read_text())["result"]
def wls_weights(rr):
    X=np.array([r["X"] for r in rr]);freq=C.Counter(r["year"] for r in rr)
    w=np.array([1/freq[r["year"]] for r in rr]);w=w/w.sum()
    mu=np.average(X,axis=0,weights=w);sd=np.sqrt(np.average((X-mu)**2,axis=0,weights=w))
    need((sd>1e-12).all(),"constant parent controls")
    D=np.column_stack([np.ones(len(X)),(X-mu)/sd])
    A=D*np.sqrt(w)[:,None]
    need(np.linalg.matrix_rank(A)==D.shape[1],"parent design rank")
    e=np.eye(D.shape[1])[1]
    # coefficient of standardized phosphate change, linear in any outcome vector.
    h=w*(D@np.linalg.solve(D.T@(D*w[:,None]),e))
    close(h@D,e,"linear contrast weights")
    return D,w,h
def build(lakes,phyla,chem,ids,prior):
    ix={t:i for i,t in enumerate(ids)}
    coeff={};mass={};support={}
    for l,(monthly,taxa,ph) in sorted(lakes.items()):
        ar,rr,st=ps.pairs(monthly,ph,phyla,ps.FOOD["broad"],chem,l)
        q=ps.regress(rr);ref=prior["panels"]["broad"]["lakes"][l]["association"]
        need(q["status"]==ref["status"]=="COMPLETE" and q["pairs"]==ref["pairs"],"PR248 fixed support replay")
        close([q["coefficients_per_SD_phosphate_change"][k] for k in ps.NAMES],[ref["coefficients_per_SD_phosphate_change"][k] for k in ps.NAMES],"PR248 coefficient replay")
        need(len(rr)>=40 and len({r["year"] for r in rr})>=8,"fixed chemistry support")
        D,w,h=wls_weights(rr)
        allcoef=np.zeros((3,len(ids)));allmass=np.zeros((2,len(ids)))
        changes=[];masses=[]
        for r in rr:
            m=r["m"];a=monthly[m-12];b=monthly[m]
            p=a/a.sum(1)[:,None];q=b/b.sum(1)[:,None]
            changes.append(100*(q-p));masses.append((p+q)/2)
        changes=np.stack(changes);masses=np.stack(masses)
        a=np.einsum("r,rsi->si",h,changes);v=np.einsum("r,rsi->si",w,masses)
        loc=[ix[t] for t in taxa];allcoef[:2,loc]=a;allcoef[2]=allcoef[1]-allcoef[0];allmass[:,loc]=v
        close(allcoef.sum(1),0,"whole community coefficient identity")
        close(allmass.sum(1),np.ones(2),"mass denominator")
        mask=np.array([phyla[i] in ps.FOOD["broad"] for i in ph])
        close(a@mask,[ref["coefficients_per_SD_phosphate_change"]["count_share_pp"],ref["coefficients_per_SD_phosphate_change"]["volume_share_pp"]],"known broad-trait replay")
        # Independent direct fit for arbitrary coherent synthetic binary traits.
        z=np.array([int(int(t)%2==0) for t in taxa])
        b=100*np.array([(monthly[r["m"]]/monthly[r["m"]].sum(1)[:,None]-monthly[r["m"]-12]/monthly[r["m"]-12].sum(1)[:,None])@z for r in rr])
        beta=np.linalg.lstsq(D*np.sqrt(w)[:,None],b*np.sqrt(w)[:,None],rcond=1e-10)[0][1]
        close(beta,a@z,"synthetic native trait direct weighted fit")
        coeff[l]=allcoef;mass[l]=allmass;support[l]={"pairs":len(rr),"years":len({r["year"] for r in rr}),"joint_months":len(monthly)}
    need(sum(v["pairs"] for v in support.values())==997,"fixed parent broad chemistry pair total")
    return coeff,mass,support
def trait_state(ids,r,f,j,mode):
    x=np.full(len(ids),-1,dtype=int);reason=[]
    for i,t in enumerate(ids):
        a=r[t][j] if t in r else None;b=f[t][j] if t in f else None
        if a is not None and b is not None:
            why="agreement" if a==b else "disagreement"
            if a==b:x[i]=a
        elif a is not None or b is not None:
            why="single_reference"
            if mode=="allow_single":x[i]=a if a is not None else b
        else:why="no_reference"
        reason.append(why)
    return x,np.array(reason)
def bounds(c,state):
    k=state>=0;u=~k
    fixed=float(c[k]@state[k])
    lo=fixed+float(np.minimum(c[u],0).sum());hi=fixed+float(np.maximum(c[u],0).sum())
    l=state.copy();h=state.copy();l[u]=(c[u]<0).astype(int);h[u]=(c[u]>0).astype(int)
    close([c@l,c@h],[lo,hi],"sharp endpoint witness")
    # Unconstrained binary assignment of all unknowns, coherent over the six lakes.
    return {"lower":lo,"upper":hi,"width":hi-lo,"known_contribution":fixed,"direction":"positive" if lo>1e-10 else "negative" if hi< -1e-10 else "unidentified"},l,h
def panel(ids,coeff,mass,r,f,meta,mode):
    L=sorted(coeff);C0=np.stack([coeff[l] for l in L]);M=np.stack([mass[l] for l in L]);c=C0.mean(0);m=M.mean(0);out={}
    for j,trait in enumerate(tf.TRAITS):
        st,why=trait_state(ids,r,f,j,mode);known=st>=0
        rows={}
        for k,scale in enumerate(SCALES):
            b,lo,hi=bounds(c[k],st)
            lake={}
            for z,l in enumerate(L):
                lake[l]=bounds(C0[z,k],st)[0]
            close(np.mean(C0[:,k]@lo),b["lower"],"shared lower assignment replay")
            close(np.mean(C0[:,k]@hi),b["upper"],"shared upper assignment replay")
            width=np.abs(c[k]);unknown=np.flatnonzero(~known)
            order=sorted(unknown,key=lambda i:(-width[i],ids[i]))
            total=width[unknown].sum();close(total,b["width"],"width identity")
            categories={q:float(width[(~known)&(why==q)].sum()) for q in sorted(set(why))}
            top=[]
            for i in order[:10]:
                t=ids[i];a=meta[t]
                top.append({"id":t,"name":a["affiliation"],"phylum":a["phylum"],"reason":why[i],"width_pp":float(width[i]),"coefficient_if_trait_1":float(c[k,i]),"mean_count_volume_share":m[:,i].tolist()})
            b.update({"by_lake":lake,"positive_lakes_robust":sum(v["direction"]=="positive" for v in lake.values()),"negative_lakes_robust":sum(v["direction"]=="negative" for v in lake.values()),"unknown_width_by_reason":categories,"top10_unknown_width_share":float(sum(width[i] for i in order[:10])/total) if total>0 else 0.,"top10_priorities":top,"remaining_width_if_top10_known":float(total-sum(width[i] for i in order[:10]))})
            rows[scale]=b
        cov={q:{"ids":int(np.sum(why==q)),"mean_count_volume_share":m[:,why==q].sum(1).tolist()} for q in sorted(set(why))}
        out[trait]={"known_ids":int(known.sum()),"positive_known_ids":int((st==1).sum()),"unknown_ids":int((~known).sum()),"known_mean_count_volume_share":m[:,known].sum(1).tolist(),"disposition":cov,"scales":rows}
    return out
def main():
    prior,oldsize=get_parent()
    fl,_=fr.flookup();rl,_=tf.read_traits();lakes,phyla,chem,receipt=ps.native()
    old,rk,_=tf.native_map(lakes,rl);need(len(old)==126 and sum(v=="species" for v in rk.values())==125,"PR252 literal mapping")
    r,f,audit=fr.matches(lakes,old,rk,rl,fl);u,agreement=fr.agreement(r,f)
    need(agreement==prior["agreement"],"PR253 exact agreement replay")
    ids=sorted({t for _,taxa,_ in lakes.values() for t in taxa});need(len(ids)==551,"551 native IDs")
    z=sem.retrieve();meta={x["id_CH"]:x for x in cp.read(z,*cp.META,sep=";") if x["id_CH"] in ids};need(len(meta)==551,"native metadata")
    coeff,mass,support=build(lakes,phyla,chem,ids,oldsize)
    fixture=np.array([1.,-2.,3.,-4.]);b,_,_=bounds(fixture,np.array([1,-1,-1,0]));close([b["lower"],b["upper"]],[-1,4],"synthetic sharp interval")
    out={mode:panel(ids,coeff,mass,r,f,meta,mode) for mode in ("allow_single","both_agree_only")}
    return {"status":"COMPLETE","source_replay":{"PR247":True,"PR248":True,"PR252_mapping":True,"PR253_agreement":True},"support":support,"agreement":agreement,"panels":out,"limits":"Partial identification of finite-sample standardized phosphate-change WLS coefficient of annual difference in binary reference-trait share on the parent known-phylum community, not actual diet or field trait measurement. Same 997 broad-parent chemistry pairs and fixed parent broad share/relative-size controls, not PR252's trait-conditioned regression; no trait-dependent row exclusion. Unknown native-ID assignments binary and invariant over all lakes and dates, coherent shared assignments achieve exact endpoints. Single-source assignments treated as known only conditionally; both-agree-only sensitivity. No cross-trait coherence imposed; each trait/scale interval marginal. Unknown taxon labels can be mixtures, so constant binary reference assignment is an assumption, not a universal bound for realized phenotypes. Intervals are identification sets, not confidence intervals. Parent >=90% count and volume phylum coverage; denominator excludes unclassified residual. No causal effects or prior HOLD rescue."}
if __name__=="__main__":
    o=pathlib.Path(sys.argv[1]);o.mkdir(parents=True,exist_ok=True)
    try:r=main()
    except Exception as e:
        import traceback;traceback.print_exc()
        r={"status":"SOURCE_OR_IMPLEMENTATION_HOLD","type":type(e).__name__,"reason":str(e)[:300]}
    (o/"partial_id.json").write_text(json.dumps(r,indent=2,ensure_ascii=True,allow_nan=False)+"\n")
    # Aggregate console receipt; full lake-level intervals and priorities in artifact.
    if r["status"]=="COMPLETE":
        q={"status":r["status"],"support":r["support"],"agreement":r["agreement"],"panels":{mode:{t:{"known_ids":v["known_ids"],"known_mean_count_volume_share":v["known_mean_count_volume_share"],"scales":{s:{k:x[k] for k in ("lower","upper","width","known_contribution","direction","positive_lakes_robust","negative_lakes_robust","unknown_width_by_reason","top10_unknown_width_share")} for s,x in v["scales"].items()},"top_volume_priorities":v["scales"]["volume"]["top10_priorities"][:3]} for t,v in p.items()} for mode,p in r["panels"].items()}}
    else:q=r
    print("PARTIAL_ID",json.dumps(q,ensure_ascii=True,allow_nan=False),flush=True)
    if r["status"]!="COMPLETE":raise SystemExit(1)
