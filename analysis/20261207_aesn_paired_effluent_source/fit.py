#!/usr/bin/env python3
"""Regional paired-year actual effluent source census; no ecology outcomes."""
import argparse,collections,csv,hashlib,importlib.util,json,math,pathlib,re
from decimal import Decimal
from urllib.parse import urlparse
ROOT=pathlib.Path(__file__).resolve().parent
P=ROOT/"original_downloader.py"
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
sp=importlib.util.spec_from_file_location("original",P);o=importlib.util.module_from_spec(sp);sp.loader.exec_module(o)
assert blob(P.read_bytes())=="b0656bbab350702fc5aa2253ce8af6fddda353e3"
REQ={("A3","1551"),("A3","1350"),("A4","1551"),("A4","1350"),("A4","1552")}
OPT={("A5","1551"),("A5","1350")}
ALL=REQ|OPT
YEARS=["2018","2022"]
def normalize_station(x):
    z=str(x or "").strip().upper()
    if z.startswith("FR"):z=z[2:]
    return z if re.fullmatch(r"[0-9]{12}",z) else None
def norm(x):return " ".join(str(x or "").split()).upper()
def decimal(x):
    z=Decimal(str(x or "").strip().replace(" ","").replace("\u00a0","").replace(",","."))
    assert z.is_finite() and 0<=z<=Decimal("1e12")
    return z
def number(x):
    try:
        v=float(str(x or "").strip().replace(",","."))
        return v if math.isfinite(v) else None
    except ValueError:return None
def resource(c,year):
    name=f"stepcol-indicateurs-mensuels-{year}.csv"
    rows=[x for x in c["resources"] if name in (x.get("title"),x.get("filename")) or str(x.get("url") or "").endswith("/"+name)]
    assert len(rows)==1,(year,[(x.get("title"),x.get("filename")) for x in c["resources"]])
    x=rows[0];url=x["url"];u=urlparse(url);size=int(x["filesize"])
    assert u.scheme=="https" and u.netloc=="static.data.gouv.fr" and u.path.endswith("/"+name) and 30_000_000<=size<=90_000_000
    return dict(year=year,url=url,bytes=size,resource_id=x.get("id"),title=x.get("title"),last_modified=x.get("last_modified"))
def key(row,year):
    sid=normalize_station(row["Station_Code SANDRE"]);mo=str(row["Mois"]).strip()
    point=norm(row["Point_Prelevement_Code"]);param=str(row["Parametre_Code SANDRE"]).strip()
    if not sid or str(row["Annee"]).strip()!=year or not mo.isdigit() or not 1<=int(mo)<=12:return None
    return sid,point,param,int(mo)
def validunit(row,param):
    unit=str(row["Resultat_Unite_Symbole"]).strip().lower().replace("³","3")
    return (str(row["Resultat_Unite_Code"]).strip(),unit)==(("115","m3") if param=="1552" else ("67","kg")) and norm(row["Etat_calcul"])=="VALIDE"
def census(path,year):
    stations={};counts=collections.Counter();meta=collections.Counter()
    with path.open(encoding="utf-8-sig",newline="") as f:
        rd=csv.DictReader(f,delimiter=";")
        assert tuple(rd.fieldnames or ())==o.EXPECTED_COLS,rd.fieldnames
        for row in rd:
            counts["rows"]+=1;k=key(row,year)
            if k is None:counts["invalid_id_year_month"]+=1;continue
            sid,point,param,mo=k
            z=stations.setdefault(sid,dict(names=set(),coords=set(),types=set(),rows=collections.Counter(),valid=collections.Counter()))
            z["names"].add(norm(row["Station_Nom"]));z["types"].add(norm(row["Station_Type"]))
            x,y=number(row["XL93"]),number(row["YL93"])
            if x is not None and y is not None:z["coords"].add((x,y))
            if (point,param) not in ALL:continue
            z["rows"][point,param,mo]+=1
            v=validunit(row,param);z["valid"][point,param,mo]+=int(v)
            meta[point,param,str(row["Resultat_Unite_Code"]),norm(row["Resultat_Unite_Symbole"]),norm(row["Etat_calcul"])]+=1
            # Deliberately no read of Resultat_Valeur.
    def complete(z,p):
        return all(z["rows"][*p,m]==1 and z["valid"][*p,m]==1 for m in range(1,13))
    out={}
    for sid,z in sorted(stations.items()):
        req=sorted(p for p in REQ if complete(z,p));opt=sorted(p for p in OPT if complete(z,p))
        goodmeta=len(z["names"])==1 and "" not in z["names"] and len(z["coords"])==1
        out[sid]=dict(names=sorted(z["names"]),coords=sorted(z["coords"]),types=sorted(z["types"]),
            complete_required=[list(p) for p in req],complete_optional=[list(p) for p in opt],eligible=len(req)==len(REQ) and goodmeta,
            duplicate_months=int(sum(v>1 for v in z["rows"].values())),invalid_rows=int(sum(z["rows"].values())-sum(z["valid"].values())))
    return out,dict(counts=dict(counts),station_count=len(out),eligible=sum(z["eligible"] for z in out.values()),
        metadata_counts=[dict(point=p,param=k,unit_code=uc,unit_symbol=us,state=st,n=n) for (p,k,uc,us,st),n in sorted(meta.items())])
def pair(c):
    ans={};rejected=collections.Counter()
    for sid in sorted(set(c["2018"])|set(c["2022"])):
        z=[c[y].get(sid) for y in YEARS]
        if any(x is None for x in z):reason="missing_year"
        elif not all(x["eligible"] for x in z):reason="monthly_or_identity_support"
        elif z[0]["names"]!=z[1]["names"]:reason="name_changed"
        elif math.dist(z[0]["coords"][0],z[1]["coords"][0])>1000:reason="coordinate_shift"
        else:
            ans[sid]={"name":z[0]["names"][0],"coordinates_2018":z[0]["coords"][0],"coordinates_2022":z[1]["coords"][0],
                      "optional_complete":{y:x["complete_optional"] for y,x in zip(YEARS,z)}};continue
        rejected[reason]+=1
    return ans,dict(rejected)
def values(path,year,selected,census):
    out={sid:{} for sid in selected};rows=[]
    # 2022 Seine Aval independently audited even if absent from paired support.
    for sid,z in census.items():
        if year=="2022" and sid=="037800501000" and z["eligible"]:out.setdefault(sid,{})
    with path.open(encoding="utf-8-sig",newline="") as f:
        rd=csv.DictReader(f,delimiter=";");assert tuple(rd.fieldnames or ())==o.EXPECTED_COLS
        for row in rd:
            k=key(row,year)
            if k is None:continue
            sid,point,param,mo=k
            if sid not in out or (point,param) not in REQ|{tuple(x) for x in census[sid]["complete_optional"]}:continue
            assert validunit(row,param) and (point,param,mo) not in out[sid]
            v=decimal(row["Resultat_Valeur"]);out[sid][point,param,mo]=v
            rows.append(dict(year=year,station=sid,point=point,parameter=param,month=mo,value=str(v),unit="m3" if param=="1552" else "kg"))
    annual={}
    for sid,z in out.items():
        q=REQ|{tuple(x) for x in census[sid]["complete_optional"]}
        assert set(z)=={(p,k,m) for p,k in q for m in range(1,13)}
        annual[sid]={f"{p}_{k}":sum((z[p,k,m] for m in range(1,13)),Decimal(0)) for p,k in q}
    return annual,rows
def write_csv(p,rows):
    if not rows:return
    fields=sorted(set().union(*(x.keys() for x in rows)))
    with p.open("w",newline="",encoding="utf-8") as f:
        wr=csv.DictWriter(f,fieldnames=fields);wr.writeheader();wr.writerows(rows)
def write_json(p,z):
    p.write_text(json.dumps(z,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf-8")
def main(work,out):
    work.mkdir(parents=True,exist_ok=True);out.mkdir(parents=True,exist_ok=True)
    receipt=dict(status="SOURCE_ACCESS_STOP",biology_outcomes_read=False,numeric_exposure_values_read=False,source_catalog=o.CATALOG,downloads={})
    try:
        # Fetch exact catalog bytes separately, retaining original payload.
        from urllib.request import Request,urlopen
        req=Request(o.CATALOG,headers={"Accept":"application/json","User-Agent":"gesui-paired-source-audit/1.0"})
        with urlopen(req,timeout=40) as r:
            raw=r.read(o.MAX_CATALOG+1);assert r.status==200 and len(raw)<=o.MAX_CATALOG
        (out/"catalog_original.json").write_bytes(raw);receipt["catalog_sha256"]=sha(raw);cat=json.loads(raw)
        files={}
        for y in YEARS:
            res=resource(cat,y);dest=work/(y+".csv")
            d=o.download_ranges(res["url"],res["bytes"],dest);receipt["downloads"][y]=dict(resource=res,receipt=d)
            if y=="2022":assert d["original_SHA256"]=="5fbed27273b0c2c1d4590e9286fa52e724578b5cb19e68369fd1fb8e77347af7" and res["bytes"]==55938440
            files[y]=dest
            print("SOURCE_DOWNLOAD",y,d["original_SHA256"],res["bytes"],flush=True)
        c={};summary={}
        for y in YEARS:c[y],summary[y]=census(files[y],y)
        selected,rejected=pair(c);roster=dict(eligible=selected,rejected=rejected,counts=summary,numeric_values_read=False)
        write_json(out/"source_roster.json",roster);receipt["roster_sha256"]=sha((out/"source_roster.json").read_bytes())
        write_json(out/"station_support.json",c)
        receipt["paired_stations"]=len(selected);receipt["source_support"]=summary;receipt["rejected"]=rejected
        print("SOURCE_ROSTER",json.dumps(dict(paired=len(selected),rejected=rejected,annual={y:{k:v for k,v in z.items() if k!="metadata_counts"} for y,z in summary.items()})),flush=True)
        if len(selected)<100:receipt["status"]="STOP_PAIRED_STATION_SUPPORT";return
        receipt["numeric_exposure_values_read"]=True
        annual={};rows=[]
        for y in YEARS:
            annual[y],z=values(files[y],y,selected,c[y]);rows.extend(z)
        r=annual["2022"]["037800501000"]
        assert r["A4_1551"]==Decimal("10553523.52") and r["A4_1350"]==Decimal("562488.24") and r["A4_1552"]==Decimal("460734000")
        receipt["seine_aval_replay"]=True
        results=[];counts=collections.Counter()
        for sid,z in selected.items():
            row=dict(station=sid,name=z["name"],x2018=z["coordinates_2018"][0],y2018=z["coordinates_2018"][1],x2022=z["coordinates_2022"][0],y2022=z["coordinates_2022"][1])
            aa=[annual[y][sid] for y in YEARS]
            for y,x in zip(YEARS,aa):
                row.update({k+"_"+y:str(v) for k,v in x.items()})
            for param in ["1551","1350"]:
                before,after=aa[0]["A3_"+param],aa[1]["A3_"+param]
                out0,out1=aa[0]["A4_"+param],aa[1]["A4_"+param]
                stable=before>0 and Decimal(".8")*before<=after<=Decimal("1.2")*before
                reduced=out0>0 and out1<=Decimal(".7")*out0
                row["stable_inlet_"+param]=bool(stable);row["reduced_outlet_"+param]=bool(reduced)
                row["candidate_"+param]=bool(stable and reduced);counts["candidate_"+param]+=int(stable and reduced)
                row["outlet_change_"+param]=str(out1-out0);row["inlet_change_"+param]=str(after-before)
            counts["candidate_either"]+=int(row["candidate_1551"] or row["candidate_1350"])
            counts["both_year_A5_complete"]+=int(all("A5_1551" in a and "A5_1350" in a for a in aa))
            results.append(row)
        write_csv(out/"qualified_monthly_source.csv",rows);write_csv(out/"paired_annual_source.csv",results)
        receipt["candidate_counts"]=dict(counts);receipt["status"]="SOURCE_PANEL_READY" if counts["candidate_either"]>=20 else "STOP_CHANGE_SUPPORT"
        receipt["limits"]="Source-only validated monthly calculated indicator sums. Not confirmed treatment upgrades, discharge-point positions, river exposure, ecological outcomes or causal effects."
    except Exception as ex:
        receipt["status"]="SOURCE_ERROR_STOP";receipt["error"]=type(ex).__name__+": "+str(ex)[:900]
    finally:
        write_json(out/"receipt.json",receipt)
        print("FINAL_STATUS",json.dumps({k:v for k,v in receipt.items() if k not in ["downloads","source_support"]},ensure_ascii=False),flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",required=True,type=pathlib.Path);ap.add_argument("--out",required=True,type=pathlib.Path);x=ap.parse_args();main(x.work,x.out)
