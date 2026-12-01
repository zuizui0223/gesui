#!/usr/bin/env python3
"""Reference-anchored cover allocation. Retrospective, source-locked."""
import argparse, hashlib, itertools, json, pathlib, sys
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

ROOT = pathlib.Path(__file__).resolve().parents[2]
PARENT = ROOT / "analysis/20261201_nutnet_winner"
BINS = ["r1", "r2_3", "r4_10", "r11plus", "outside_donor"]
PATTERNS = np.array(list(itertools.product([0,1], repeat=3)), dtype=int)
PRIMARY = ["leader_share", "gap_share"]
SEED = 20261201

def rank_weights(donor):
    donor = np.asarray(donor, float)
    assert donor.ndim == 1 and np.isfinite(donor).all() and (donor >= 0).all() and donor.sum() > 0
    w = np.zeros((5, len(donor)))
    start = 0
    bounds = [(0,1),(1,3),(3,10),(10,np.inf)]
    for val in np.unique(donor[donor > 0])[::-1]:
        mask = donor == val
        n = int(mask.sum())
        stop = start + n
        for i,(a,b) in enumerate(bounds):
            overlap = max(0, min(stop,b)-max(start,a))
            w[i,mask] = overlap/n
        start = stop
    w[4, donor == 0] = 1.
    np.testing.assert_allclose(w.sum(0),1.,atol=1e-12,rtol=0)
    np.testing.assert_allclose(w[0].sum(),1.,atol=1e-12,rtol=0)
    return w

def arm_metrics(a,w):
    a = np.asarray(a,float)
    assert a.ndim == 1 and np.isfinite(a).all() and (a >= 0).all() and a.sum() > 0
    total = float(a.sum())
    mx = float(a.max())
    rank = w @ a
    leader = float(rank[0])
    gap = mx-leader
    assert gap >= -1e-10
    winner = (a == mx).astype(float)
    winner /= winner.sum()
    d = dict(total=total,max_cover=mx,leader_cover=leader,gap_cover=gap,
             max_share=mx/total,leader_share=leader/total,gap_share=gap/total,
             leader_match=float(w[0]@winner))
    d.update({"cover_"+k:float(v) for k,v in zip(BINS,rank)})
    d.update({"share_"+k:float(v/total) for k,v in zip(BINS,rank)})
    np.testing.assert_allclose(rank.sum(),total,atol=1e-10,rtol=0)
    np.testing.assert_allclose(d["leader_share"]+d["gap_share"],d["max_share"],atol=1e-12,rtol=0)
    return d

def check():
    donor = np.array([60.,30.,10.])
    w = rank_weights(donor)
    c = arm_metrics(donor,w)
    q = arm_metrics(donor*1.5,w)
    for k in PRIMARY:
        np.testing.assert_allclose(q[k]-c[k],0.,atol=1e-12,rtol=0)
    inc = arm_metrics([100,30,10],w)
    chal = arm_metrics([60,100,10],w)
    assert inc["leader_share"] > c["leader_share"] and inc["gap_share"] == 0
    assert chal["leader_share"] < c["leader_share"] and chal["gap_share"] > 0
    tie = rank_weights([5,5,1,0])
    np.testing.assert_allclose(tie[0],[.5,.5,0,0],atol=1e-12,rtol=0)
    np.testing.assert_allclose(tie[1],[.5,.5,1,0],atol=1e-12,rtol=0)
    assert tie[4,3] == 1
    return True

def site_metrics(A):
    values = []
    for b in range(3):
        others = [i for i in range(3) if i != b]
        w = rank_weights(A[others,0,:].mean(0))
        c,n = [arm_metrics(A[b,i,:],w) for i in (0,1)]
        v = {k:n[k]-c[k] for k in c}
        np.testing.assert_allclose(v["leader_cover"]+v["gap_cover"],v["max_cover"],atol=1e-10,rtol=0)
        np.testing.assert_allclose(v["leader_share"]+v["gap_share"],v["max_share"],atol=1e-12,rtol=0)
        np.testing.assert_allclose(sum(v["cover_"+k] for k in BINS),v["total"],atol=1e-10,rtol=0)
        np.testing.assert_allclose(sum(v["share_"+k] for k in BINS),0.,atol=1e-12,rtol=0)
        values.append(v)
    return {k:float(np.mean([v[k] for v in values])) for k in values[0]}

def main(source,out):
    out.mkdir(parents=True,exist_ok=True)
    assert check()
    blob = (PARENT/"fit.py").read_bytes()
    assert hashlib.sha1(b"blob "+str(len(blob)).encode()+b"\0"+blob).hexdigest() == "b55ff2af4e19c07dad7832d285f98f51f82f423d"
    sys.path.insert(0,str(PARENT))
    import fit as p
    raw,meta = p.load(source)
    _,_,replay = p.make(raw,meta)
    d = raw[(raw.year_trt==4)&(raw.max_cover>0)].copy()
    assert len(d)==4934
    d["arm"]=d.trt.astype(str).str.strip().str.casefold()
    d["tax"]=d.standard_taxon.astype(str).str.strip()
    meta=meta.set_index("site_code")
    allv=[];coords=[];keys=None
    for s,g in d.groupby("site_code",sort=True):
        blocks=sorted(g.block.unique());tax=sorted(g.tax.unique())
        assert len(blocks)==3
        A=np.zeros((3,2,len(tax)))
        for i,b in enumerate(blocks):
            for j,a in enumerate(["control","npk"]):
                sub=g[(g.block==b)&(g.arm==a)]
                n=sub["plot"].nunique()
                assert n>=1
                A[i,j]=(sub.groupby("tax").max_cover.sum()/n).reindex(tax,fill_value=0).to_numpy()
                assert A[i,j].sum()>0
        v=[]
        for pat in PATTERNS:
            x=A.copy()
            for i,flag in enumerate(pat):
                if flag: x[i]=x[i,::-1]
            z=site_metrics(x)
            if keys is None: keys=list(z)
            assert list(z)==keys
            v.append([z[k] for k in keys])
        allv.append(v)
        coords.append((float(meta.loc[s,"Latitude"]),float(meta.loc[s,"Longitude"])))
    B=np.asarray(allv,float)
    assert B.shape==(72,8,len(keys)) and len(set(coords))==70
    point=B[:,0,:].mean(0)
    j={k:i for i,k in enumerate(keys)}
    np.testing.assert_allclose(point[j["total"]],replay["total_delta"],atol=1e-10,rtol=0)
    np.testing.assert_allclose(point[j["max_cover"]],replay["max_delta"],atol=1e-10,rtol=0)
    rng=np.random.default_rng(SEED)
    patterns=rng.integers(0,8,size=(19999,72))
    boot=rng.integers(0,72,size=(20000,72))
    clusters=sorted(set(coords))
    groups=[np.flatnonzero([v==k for v in coords]) for k in clusters]
    sizes=np.array([len(g) for g in groups])
    cboot=rng.integers(0,70,size=(10000,70))
    denominators=sizes[cboot].sum(1)
    rows=[]
    for k,i in j.items():
        null=B[np.arange(72)[None,:],patterns,i].mean(1)
        bs=B[boot,0,i].mean(1)
        sums=np.array([B[g,0,i].sum() for g in groups])
        cs=sums[cboot].sum(1)/denominators
        # Check the first twenty permutation draws by explicit loop.
        for t in range(20):
            np.testing.assert_allclose(null[t],np.mean([B[s,patterns[t,s],i] for s in range(72)]),atol=1e-12,rtol=0)
        lo,hi=np.quantile(bs,[.025,.975])
        clo,chi=np.quantile(cs,[.025,.975])
        row=dict(endpoint=k,estimate=float(point[i]),lo=float(lo),hi=float(hi),
                 cluster_lo=float(clo),cluster_hi=float(chi),
                 n_positive=int((B[:,0,i]>0).sum()),n_negative=int((B[:,0,i]<0).sum()),
                 null_mean=float(null.mean()))
        if k in PRIMARY:
            upper=(1+(null>=point[i]-1e-14).sum())/20000
            lower=(1+(null<=point[i]+1e-14).sum())/20000
            row["p"]=float(min(1.,2*min(upper,lower)))
        rows.append(row)
    by={r["endpoint"]:r for r in rows}
    for k,adj in zip(PRIMARY,multipletests([by[k]["p"] for k in PRIMARY],method="holm")[1]):
        row=by[k]
        row["holm_p"]=float(adj)
        pos=row["lo"]>0 and row["cluster_lo"]>0
        neg=row["hi"]<0 and row["cluster_hi"]<0
        row["supported_sign"]=("positive" if pos else "negative" if neg else "none") if adj<.05 else "none"
    # Anonymous site-level derived contrasts only, not third-party raw records or coordinates.
    site=pd.DataFrame(B[:,0,:],columns=keys)
    site.insert(0,"site_index",np.arange(72))
    cids={k:i for i,k in enumerate(clusters)}
    site.insert(1,"cluster_index",[cids[c] for c in coords])
    site.to_csv(out/"site_contrasts.csv",index=False)
    pd.DataFrame(rows).to_csv(out/"contrasts.csv",index=False)
    receipt=dict(status="COMPLETE",source_sha=p.SOURCE_SHA,previous_replay=replay,
                 sites=72,coordinate_clusters=70,blocks=216,synthetic_QA=True,
                 primary=PRIMARY,results=rows,
                 interpretation="Contemporaneous cross-block reference; no temporal replacement, biomass or causal wastewater claims.")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print("SOURCE_REPLAY",json.dumps(replay),flush=True)
    for r in rows: print(json.dumps(r,allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--source",type=pathlib.Path)
    ap.add_argument("--out",type=pathlib.Path)
    ap.add_argument("--self-test",action="store_true")
    args=ap.parse_args()
    if args.self_test:
        assert check()
        print("SYNTHETIC_QA PASS")
    else:
        assert args.source is not None and args.out is not None
        main(args.source,args.out)
