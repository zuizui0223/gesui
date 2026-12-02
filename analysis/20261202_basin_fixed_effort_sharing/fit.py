#!/usr/bin/env python3
"""Fixed-effort expected sharing and support transitions in recorded potential networks."""
import argparse,importlib.util,json,pathlib
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[2]
def module(name,path):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
t=module("transitions",ROOT/"analysis/20261202_basin_host_support_transitions/fit.py")
p=t.p;h=t.h;q=t.q
assert p.blob((ROOT/"analysis/20261202_basin_host_support_transitions/fit.py").read_bytes())=="33b239edad0c8915fc86bd7431142fb7b381f42d"
NAMES=["shared","unique","union","sharing"]
def state(B,P,A,i,j):
    T=((B@A)*P).sum(1)
    S=((B[i]*B[j]@A)*P[i]*P[j]).sum(1)
    U=T[i]+T[j]-S;Q=U-S
    assert (U>0).all() and (S>=-1e-12).all() and (Q>=-1e-12).all()
    return np.column_stack([S,Q,U,S/U])
def four(B0,B1,P0,P1,A,i,j):
    a,b,c,d=[state(B,P,A,i,j) for B,P in [(B0,P0),(B0,P1),(B1,P0),(B1,P1)]]
    pl=.5*(b-a+d-c);bu=.5*(c-a+d-b)
    np.testing.assert_allclose(pl+bu,d-a,atol=1e-10,rtol=0)
    return a,d,pl,bu
def probs(a,b):
    return np.stack([(1-a)*(1-b),a*(1-b),(1-a)*b,a*b],axis=-1)
def trans(B,P0,P1,A,i,j):
    bi,pi=np.nonzero(A);rows=[]
    for start in range(0,len(i),128):
        a=i[start:start+128];b=j[start:start+128]
        ca=B[a][:,bi];cb=B[b][:,bi]
        pa=P0[a][:,pi];pb=P0[b][:,pi];qa=P1[a][:,pi];qb=P1[b][:,pi]
        C=probs(ca,cb);R=np.zeros((len(a),4,4))
        for st in range(4):
            x=probs(pa if st&1 else np.zeros_like(pa),pb if st&2 else np.zeros_like(pb))
            y=probs(qa if st&1 else np.zeros_like(qa),qb if st&2 else np.zeros_like(qb))
            R+=np.einsum("ne,nei,nej->nij",C[:,:,st],x,y,optimize=True)
        np.testing.assert_allclose(R.sum((1,2)),len(bi),atol=1e-8,rtol=0)
        x=state(B,P0,A,a,b);y=state(B,P1,A,a,b)
        for k,Z in [(2,R.sum(1)),(1,R.sum(2))]:
            D=y if k==2 else x
            np.testing.assert_allclose(Z[:,3],D[:,0],atol=1e-8,rtol=0)
            np.testing.assert_allclose(Z[:,1]+Z[:,2],D[:,1],atol=1e-8,rtol=0)
            np.testing.assert_allclose(Z[:,1:].sum(1),D[:,2],atol=1e-8,rtol=0)
        rows.append(R)
    return np.concatenate(rows)
def test():
    B=np.ones((2,1));A=np.ones((1,2));P0=np.array([[1.,1.],[0.,1.]]);P1=np.ones((2,2));i=np.array([0]);j=np.array([1])
    R=trans(B,P0,P1,A,i,j)
    assert R[0,1,3]==1 and R[0,3,3]==1
    z=np.array([[.1,.8],[.7,.4]]);v=np.array([[.2],[.9]])
    R=trans(v,z,z,A,i,j)
    np.testing.assert_allclose(R,R.transpose(0,2,1),atol=1e-12,rtol=0)
    t.test()
def main(work,out):
    out.mkdir(parents=True,exist_ok=True);test();e=p.replay(work);cap=[];orig=p.metrics
    def wrap(B,P,A):cap.append((B.copy(),P.copy(),A.copy()));return orig(B,P,A)
    p.metrics=wrap
    try:M,src=p.graphs(work,e)
    finally:p.metrics=orig
    assert list(M)==["old","clarke","original1565"] and src["host_union"]==824
    BR,PR=q.raw_arrays(work,e,cap);d=e["d"];a=d.index[d.period=="2017-2019"];b=d.index[d.period=="2020-2022"]
    ab=d.loc[a,["h"]].assign(a=a).merge(d.loc[b,["h"]].assign(b=b),on="h",validate="one_to_one")
    early=ab.a.to_numpy();late=ab.b.to_numpy();assert len(early)==222
    q0=d.iloc[early].reset_index(drop=True);q1=d.iloc[late].reset_index(drop=True)
    nodes=q0.h6.to_numpy();qual=((q0.minimum_species_coverage>=.8)&(q1.minimum_species_coverage>=.8)).to_numpy()
    assert (int(qual.sum()),len(set(nodes[qual])),len(set(nodes)))==(173,77,89)
    hg=sorted(set(nodes[qual]),key=lambda s:(p.hsh(s),s));gall=hg+sorted(set(nodes)-set(hg),key=lambda s:(p.hsh(s),s))
    fold=q0.h6.map({g:i%5 for i,g in enumerate(gall)}).to_numpy()
    NB=np.asarray(e["NB"]);NP=np.asarray(e["NP"])
    modes={"rare20_50":None,"binary":((BR>0).astype(float),(PR>0).astype(float)),
          "rare10_25":(e["incl"](NB[:,None],BR,10),e["incl"](NP[:,None],PR,25))}
    if NB.min()>=40 and NP.min()>=100:modes["rare40_100"]=(e["incl"](NB[:,None],BR,40),e["incl"](NP[:,None],PR,100))
    aud=dict(min_butterfly_records=int(NB.min()),min_plant_records=int(NP.min()),rare40_100="FIT" if "rare40_100" in modes else "STOP_MIN_RECORDS")
    print("EFFORT_GATE",json.dumps(aud),flush=True)
    results=[];tables=[];primary=[];effort=[]
    for cohort,mask in [("quality",qual),("all",np.ones(len(qual),bool))]:
        ids=np.flatnonzero(mask);i,j,keys,Q,n=h.paired(q0,q1,ids,fold,e["K"])
        assert (len(i),len(Q),len(set(Q.a)|set(Q.b)))==({"quality":(5917,614,68),"all":(10652,729,79)}[cohort])
        w=h.bootweights(Q.a.to_numpy(),Q.b.to_numpy())
        for lab,V in [("plant",NP),("butterfly",NB)]:
            x=V[early[ids]];y=V[late[ids]]
            effort.append(dict(cohort=cohort,group=lab,median_early=float(np.median(x)),median_late=float(np.median(y)),median_ratio=float(np.median(y/x)),increased=int((y>x).sum())))
        for mode,override in modes.items():
            for cat,(B,P,A) in zip(M,cap):
                if cat=="original1565" and mode!="rare20_50":continue
                if override is not None:B,P=override
                B0,B1=B[early],B[late];P0,P1=P[early],P[late]
                a,b,pl,bu=four(B0,B1,P0,P1,A,i,j)
                R=.5*(trans(B0,P0,P1,A,i,j)+trans(B1,P0,P1,A,i,j))
                new=R[:,1:3,3].sum(1);lost=R[:,1:3,0].sum(1);rev=R[:,3,1:3].sum(1)
                shared_net=R[:,:,3].sum(1)-R[:,3,:].sum(1)
                np.testing.assert_allclose(shared_net,pl[:,0],atol=1e-8,rtol=0)
                z=pd.DataFrame(np.column_stack([a,b,b-a,pl,bu,new,lost,rev,new-rev,new-lost,shared_net,R.reshape(-1,16)]),
                   columns=[s+"_"+k for s in ["early","late","delta","plant","butterfly"] for k in NAMES]+["new_shared","lost_unique","shared_to_unique","new_minus_reverse","new_minus_lost","shared_net"]+[f"transition_{x}_{y}" for x in range(4) for y in range(4)])
                G=pd.concat([keys,z],axis=1).groupby(["country","a","b"],sort=True).mean().reset_index()
                assert G[["country","a","b"]].equals(Q[["country","a","b"]])
                if cohort=="quality" and mode=="binary" and cat in ["old","clarke"]:
                    np.testing.assert_allclose(G.plant_shared.mean(),{"old":27.141547481581604,"clarke":38.07903910641347}[cat],atol=1e-10,rtol=0)
                if cohort=="quality" and mode=="rare20_50" and cat in ["old","clarke"]:
                    C,_=q.components(B0,B1,P0,P1,A,i,j)
                    tmp=pd.concat([keys,pd.DataFrame({"plant":C[:,5]})],axis=1).groupby(["country","a","b"]).mean().plant.mean()
                    np.testing.assert_allclose(tmp,{"old":-.034485537752268355,"clarke":-.02737058351012562}[cat],atol=1e-12,rtol=0)
                tables.append(G.assign(cohort=cohort,mode=mode,catalogue=cat))
                X=G[z.columns].to_numpy();bs=h.bootmean(X,w)
                for k,name in enumerate(z.columns):
                    loo=[float(G.loc[G.country!=c,name].mean()) for c in sorted(set(G.country))]
                    rec=dict(cohort=cohort,mode=mode,catalogue=cat,endpoint=name,estimate=float(X[:,k].mean()),ci95=np.quantile(bs[:,k],[.025,.975]).tolist(),ci98_75=np.quantile(bs[:,k],[.00625,.99375]).tolist(),country_equal=float(G.groupby("country")[name].mean().mean()),leave_country_range=[min(loo),max(loo)])
                    if cohort=="quality" and mode=="rare20_50" and cat in ["old","clarke"] and name in ["plant_shared","plant_sharing"]:
                        rec["supported"]=bool(rec["ci98_75"][0]>0);primary.append(rec)
                    results.append(rec)
    assert len(primary)==4
    rec=dict(status="COMPLETE",joint=all(x["supported"] for x in primary),source=src,effort_gate=aud,effort=effort,results=results,limits="Expected recorded support at fixed sample sizes, ratio of expectations not expected Jaccard; no true occupancy, realized links or causal sewage.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    pd.DataFrame(results).to_csv(out/"results.csv",index=False);pd.concat(tables,ignore_index=True).to_csv(out/"dyads.csv",index=False)
    print("EFFORT",json.dumps(effort),flush=True)
    print("RESULTS",json.dumps([x for x in results if x["endpoint"] in ["early_shared","late_shared","plant_shared","plant_sharing","plant_unique","plant_union","butterfly_shared","delta_shared","delta_sharing","new_shared","lost_unique","new_minus_reverse","new_minus_lost"]],allow_nan=False),flush=True)
    print("FINAL_STATUS COMPLETE",rec["joint"],flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
