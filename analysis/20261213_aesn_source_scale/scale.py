#!/usr/bin/env python3
"""Fixed paired-facility source scale audit, not receiving-water exposure."""
import argparse,collections,csv,hashlib,io,json,pathlib,zipfile
from decimal import Decimal as D
import decimal
decimal.getcontext().prec=60
def sha(b):return hashlib.sha256(b).hexdigest()
def member(z,n):
    k=[s for s in z.namelist() if pathlib.PurePosixPath(s).name==n];assert len(k)==1,(n,k);return z.read(k[0])
def load(path,digest):
    b=path.read_bytes();assert sha(b)==digest;return zipfile.ZipFile(io.BytesIO(b))
def read(z,n):return list(csv.DictReader(io.StringIO(member(z,n).decode("utf-8-sig"))))
def write(p,x):p.write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
def med(x):
    s=sorted(x);n=len(s);return (s[(n-1)//2]+s[n//2])/2
def summary(z):
    delta=[r[1] for r in z];grossplus=sum((d for d in delta if d>0),D(0));grossminus=-sum((d for d in delta if d<0),D(0));net=sum(delta,D(0))
    assert net==grossplus-grossminus
    return dict(n=len(z),declining=sum(d<0 for d in delta),increasing=sum(d>0 for d in delta),unchanged=sum(d==0 for d in delta),gross_increase_kg=float(grossplus),gross_decrease_kg=float(grossminus),net_kg=float(net),median_change_kg=float(med(delta)),offset_fraction=float(grossminus/grossplus) if grossplus>0 else None)
def main(work,out):
    out.mkdir(parents=True,exist_ok=True)
    with load(work/"prior233.zip","28d5194f96c336936b6f86f1c25a6a03daf7357cc79754dc383d2dcf1b9d79e0") as z:
        ar=read(z,"paired_annual_source.csv");ro=member(z,"source_roster.json");assert sha(ro)=="26a739991881e0a58e182fabe2370215f325e162e70fa353a0a14b9941104d8b"
        roster=json.loads(ro)["eligible"];assert json.loads(member(z,"receipt.json"))["status"]=="SOURCE_PANEL_READY"
    with load(work/"prior246.zip","33e07fb8dfb50e867405a46514067122e20abfd039f31b0c07fcdc69adb30b94") as z:
        prior=json.loads(member(z,"receipt.json"));assert prior["status"]=="COMPLETE_SOURCE_ACCOUNTING"
    assert len(ar)==len(roster)==594 and set(r["station"] for r in ar)==set(roster)
    assert sum(r["candidate_1551"]=="True" for r in ar)==138 and sum(r["candidate_1350"]=="True" for r in ar)==105
    assert sum(r["candidate_1551"]=="True" or r["candidate_1350"]=="True" for r in ar)==200
    ans=[];grids=[]
    for param in ["1551","1350"]:
        rows=[]
        for r in ar:
            s=r["station"];x,y=[D(str(v)) for v in roster[s]["coordinates_2018"]]
            assert x.is_finite() and y.is_finite() and x==D(r["x2018"]) and y==D(r["y2018"])
            i=D(r["A3_"+param+"_2018"]);l0=D(r["A4_"+param+"_2018"]);l1=D(r["A4_"+param+"_2022"])
            rows.append(dict(station=s,x=x,y=y,I=i,V=D(r["A4_1552_2018"]),L=l0,d=l1-l0))
        full=summary([(r["station"],r["d"]) for r in rows]);p=next(r for r in prior["results"] if r["nutrient"]==param and r["subset"]=="all594")
        for a,b in [("net_kg","delta"),("gross_increase_kg","gross_increase_kg"),("gross_decrease_kg","gross_reduction_kg")]:
            assert abs(full[a]-p[b])<1e-6
        ans.append(dict(nutrient=param,mode="all594",**full))
        for key in ["I","V"]:
            ranked=sorted(rows,key=lambda r:(r[key],r["station"]))
            for k in range(5):
                zz=ranked[k*len(rows)//5:(k+1)*len(rows)//5]
                ans.append(dict(nutrient=param,mode="baseline_"+key+"_quintile",quintile=k+1,
                  baseline_A3_share=float(sum(r["I"] for r in zz)/sum(r["I"] for r in rows)),
                  baseline_A4_share=float(sum(r["L"] for r in zz)/sum(r["L"] for r in rows)),
                  **summary([(r["station"],r["d"]) for r in zz])))
        for population,zz in [("all594",rows),("omit_largest_inlet",[r for r in rows if r["station"]!=max(rows,key=lambda r:(r["I"],r["station"]))["station"]])]:
            base=summary([(r["station"],r["d"]) for r in zz]);net=sum(r["d"] for r in zz);grossminus=-sum((r["d"] for r in zz if r["d"]<0),D(0))
            for km in [10,25,50]:
                width=D(km*1000)
                for ox,oy in [(0,0),(1,0),(0,1),(1,1)]:
                    cells=collections.defaultdict(lambda:D(0));members=collections.Counter()
                    for r in zz:
                        cell=(int(((r["x"]-width*ox/2)/width).to_integral_value(rounding=decimal.ROUND_FLOOR)),int(((r["y"]-width*oy/2)/width).to_integral_value(rounding=decimal.ROUND_FLOOR)))
                        cells[cell]+=r["d"];members[cell]+=1
                    assert sum(cells.values(),D(0))==net
                    red=-sum((v for v in cells.values() if v<0),D(0));assert red<=grossminus
                    rec=summary(list(cells.items()))
                    rec.update(nutrient=param,population=population,grid_km=km,origin_half_shift=[ox,oy],cancellation_fraction=float(1-red/grossminus) if grossminus else None,source_facilities=len(zz),median_facilities_per_cell=float(med(list(members.values()))))
                    grids.append(rec)
    receipt=dict(status="COMPLETE_SOURCE_SCALE",biology_outcomes_read=False,source_summary=ans,grid_summary=grids,limits="Facility location grouping only, not discharge point, hydrological connectivity, receiving-water exposure, or biological response.")
    write(out/"receipt.json",receipt);print("SOURCE_SCALE",json.dumps(receipt,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--work",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.work,a.out)
