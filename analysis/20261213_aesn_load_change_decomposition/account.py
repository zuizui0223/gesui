#!/usr/bin/env python3
"""Paired AESN source accounting. No ecological outcome or geography."""
import argparse,collections,csv,decimal,hashlib,io,json,pathlib,zipfile
from decimal import Decimal as D
decimal.getcontext().prec=60
YEAR=["2018","2022"];REQ={"A3_1551","A3_1350","A4_1551","A4_1350","A4_1552"};OPT={"A5_1551","A5_1350"}
def sha(b):return hashlib.sha256(b).hexdigest()
def member(z,n):
    names=[x for x in z.namelist() if pathlib.PurePosixPath(x).name==n];assert len(names)==1
    return z.read(names[0])
def close(a,b):
    assert abs(a-b)<=D("1e-35")*max(D(1),abs(a),abs(b)),(a,b)
def flag(x):assert x in ("True","False");return x=="True"
def partition(l0,l1,v0,v1):
    if min(v0,v1)<=0:return None
    c0,c1=l0/v0,l1/v1
    a=(v0+v1)*(c1-c0)/2;b=(c0+c1)*(v1-v0)/2
    close(a+b,l1-l0)
    return a,b
def csvread(b):return list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
def load(path):
    raw=path.read_bytes();assert sha(raw)=="28d5194f96c336936b6f86f1c25a6a03daf7357cc79754dc383d2dcf1b9d79e0"
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        receipt=json.loads(member(z,"receipt.json"));rr=member(z,"source_roster.json")
        assert sha(rr)=="26a739991881e0a58e182fabe2370215f325e162e70fa353a0a14b9941104d8b"
        roster=json.loads(rr)["eligible"];annual=csvread(member(z,"paired_annual_source.csv"));monthly=csvread(member(z,"qualified_monthly_source.csv"))
    assert receipt["status"]=="SOURCE_PANEL_READY" and not receipt["biology_outcomes_read"]
    assert len(annual)==len(roster)==594 and {r["station"] for r in annual}==set(roster)
    months=collections.defaultdict(dict)
    for r in monthly:
        k=r["point"]+"_"+r["parameter"];y=r["year"];sid=r["station"];m=int(r["month"]);v=D(r["value"])
        assert y in YEAR and 1<=m<=12 and v.is_finite() and v>=0 and k in REQ|OPT and r["unit"]==("m3" if k=="A4_1552" else "kg")
        assert m not in months[sid,y,k];months[sid,y,k][m]=v
    sums={};precision_audit=[]
    for key,vals in months.items():
        assert set(vals)==set(range(1,13))
        # PR233 used Python's default Decimal context (28 significant digits,
        # ROUND_HALF_EVEN) and added months explicitly in calendar order.
        with decimal.localcontext() as ctx:
            ctx.prec=28;ctx.rounding=decimal.ROUND_HALF_EVEN
            sums[key]=sum((vals[m] for m in range(1,13)),D(0))
        high=sum((vals[m] for m in range(1,13)),D(0))
        if sums[key]!=high:
            precision_audit.append(dict(station=key[0],year=key[1],series=key[2],
                original_decimal28=str(sums[key]),decimal60=str(high),difference=str(high-sums[key])))
    print("PRECISION_REPLAY",json.dumps(dict(n=len(precision_audit),examples=precision_audit[:8])),flush=True)
    for r in annual:
        i=r["station"]
        for y in YEAR:
            for k in sorted(REQ|OPT):
                val=r.get(k+"_"+y,"")
                if k in REQ:assert val
                if val:
                    assert D(val)==sums[i,y,k],(i,y,k)
                else:assert (i,y,k) not in sums
            # Optional completeness must agree with the independently frozen source census.
            optional={tuple(x) for x in roster[i]["optional_complete"][y]}
            assert {tuple(k.split("_")) for k in OPT if r.get(k+"_"+y,"")}==optional
    return annual,dict(monthly_rows=len(monthly),annual_rows=len(annual),monthly_series=len(months),original_decimal28_replay=True,precision_difference_count=len(precision_audit),precision_differences=precision_audit)
def val(r,k,y):return D(r[k+"_"+y])
def pair(r,param):
    i=[val(r,"A3_"+param,y) for y in YEAR];l=[val(r,"A4_"+param,y) for y in YEAR];v=[val(r,"A4_1552",y) for y in YEAR]
    stable=i[0]>0 and D(".8")*i[0]<=i[1]<=D("1.2")*i[0]
    cand=stable and l[0]>0 and l[1]<=D(".7")*l[0]
    assert stable==flag(r["stable_inlet_"+param]) and cand==flag(r["candidate_"+param])
    cv=partition(*l,*v);ri=partition(*l,*i)
    a5=[r.get("A5_"+param+"_"+y,"") for y in YEAR]
    complete=all(r.get(k+"_"+y,"") for k in OPT for y in YEAR)
    bypass=[D(x) for x in a5] if complete else None
    return dict(station=r["station"],param=param,stable=stable,candidate=cand,I0=i[0],I1=i[1],L0=l[0],L1=l[1],V0=v[0],V1=v[1],delta=l[1]-l[0],
        concentration0=l[0]/v[0] if v[0]>0 else None,concentration1=l[1]/v[1] if v[1]>0 else None,
        ratio0=l[0]/i[0] if i[0]>0 else None,ratio1=l[1]/i[1] if i[1]>0 else None,
        concentration_component=cv[0] if cv else None,volume_component=cv[1] if cv else None,
        ratio_component=ri[0] if ri else None,inflow_component=ri[1] if ri else None,
        A5_complete=complete,B0=bypass[0] if bypass else None,B1=bypass[1] if bypass else None)
def total(rows,k):return sum((r[k] for r in rows),D(0))
def median(xs):
    xs=sorted(xs);n=len(xs)
    return (xs[(n-1)//2]+xs[n//2])/2 if n else None
def summarize(rows):
    n=len(rows);assert n
    out=dict(n=n,negative_load=sum(r["delta"]<0 for r in rows),positive_load=sum(r["delta"]>0 for r in rows),median_delta_kg=median([r["delta"] for r in rows]))
    for k in ["I0","I1","L0","L1","V0","V1","delta"]:out[k]=total(rows,k)
    out["mass_change_pct"]=100*out["delta"]/out["L0"] if out["L0"]>0 else None
    out["concentration_mgL_2018"]=1000*out["L0"]/out["V0"] if out["V0"]>0 else None
    out["concentration_mgL_2022"]=1000*out["L1"]/out["V1"] if out["V1"]>0 else None
    out["ratio_2018"]=out["L0"]/out["I0"] if out["I0"]>0 else None
    out["ratio_2022"]=out["L1"]/out["I1"] if out["I1"]>0 else None
    for k,j in [("concentration_component","volume_component"),("ratio_component","inflow_component")]:
        a=[r for r in rows if r[k] is not None];b=[r for r in rows if r[k] is None]
        assert all(r[j] is not None for r in a)
        d=total(a,"delta");x=total(a,k);y=total(a,j);close(d,x+y)
        out[k]=x;out[j]=y;out[k+"_support"]=len(a);out[k+"_excluded_delta"]=total(b,"delta")
        out[k+"_negative"]=sum(r[k]<0 for r in a)
        out[k+"_dominant_reductions"]=sum(r["delta"]<0 and r[k]<r[j] for r in a)
        out[k+"_reduction_support"]=sum(r["delta"]<0 for r in a)
    red=sorted([-r["delta"] for r in rows if r["delta"]<0],reverse=True);gross=sum(red,D(0))
    out["gross_reduction_kg"]=gross;out["gross_increase_kg"]=total([r for r in rows if r["delta"]>0],"delta")
    close(out["delta"],out["gross_increase_kg"]-gross)
    out["top1_gross_reduction_share"]=sum(red[:1],D(0))/gross if gross else None
    out["top10_gross_reduction_share"]=sum(red[:10],D(0))/gross if gross else None
    if all(r["A5_complete"] for r in rows):
        out["bypass_change_kg"]=total(rows,"B1")-total(rows,"B0");out["A4_plus_A5_change_kg"]=out["delta"]+out["bypass_change_kg"]
        out["candidate_A4_reduced_but_A4plusA5_not_reduced"]=sum(r["candidate"] and r["L1"]+r["B1"]>=r["L0"]+r["B0"] for r in rows)
        out["candidate_A4_and_A4plusA5_reduced30pct"]=sum(r["candidate"] and r["L0"]+r["B0"]>0 and r["L1"]+r["B1"]<=D(".7")*(r["L0"]+r["B0"]) for r in rows)
    return out
def conv(x):
    if isinstance(x,D):return float(x)
    if isinstance(x,dict):return {k:conv(v) for k,v in x.items()}
    if isinstance(x,list):return [conv(v) for v in x]
    return x
def write_csv(path,rows):
    cols=sorted(set().union(*(r.keys() for r in rows)))
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(rows)
def main(path,out):
    out.mkdir(parents=True,exist_ok=True)
    assert partition(D(100),D(60),D(10),D(10))==(D(-40),D(0))
    assert partition(D(100),D(50),D(10),D(5))==(D(0),D(-50))
    assert partition(D(0),D(0),D(0),D(1)) is None
    annual,audit=load(path)
    rows={param:[pair(r,param) for r in annual] for param in ["1551","1350"]}
    N,P=[{r["station"] for r in rows[param] if r["candidate"]} for param in rows]
    assert (len(N),len(P),len(N|P),len(N&P))==(138,105,200,43)
    assert sum(r["A5_complete"] for r in rows["1551"])==sum(r["A5_complete"] for r in rows["1350"])==59
    results=[]
    for param,z in rows.items():
        largest=max(z,key=lambda r:r["I0"])["station"]
        subsets={"all594":z,"candidate":[r for r in z if r["candidate"]],"stable_inlet":[r for r in z if r["stable"]],"noncandidate":[r for r in z if not r["candidate"]],"A5_complete":[r for r in z if r["A5_complete"]],"omit_largest_inlet":[r for r in z if r["station"]!=largest]}
        for label,a in subsets.items():
            rec=summarize(a);rec.update(nutrient=param,subset=label,largest_inlet_station=largest);results.append(rec)
    write_csv(out/"facility_components.csv",[r for z in rows.values() for r in z]);write_csv(out/"summary.csv",results)
    rec=dict(status="COMPLETE_SOURCE_ACCOUNTING",biology_outcomes_read=False,source_replay=audit,results=conv(results),limits="Arithmetic of paired source indicator sums. No measured receiver concentration, confirmed upgrade, complete emissions, causal mechanism or inference beyond fixed source panel.")
    (out/"receipt.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
    print("SOURCE_ACCOUNTING",json.dumps(rec,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.source,a.out)
