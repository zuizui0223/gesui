#!/usr/bin/env python3
"""Source-only exact historical EEA discharge-point identity gate."""
import argparse,collections,hashlib,io,json,math,pathlib,re,zipfile
import pandas as pd,requests
YEARS=["2018","2022"]
BASE="https://water.discomap.eea.europa.eu/arcgis/rest/services/WISE_UWWTD/"
ARCHIVE="https://sdi.eea.europa.eu/datashare/s/mGmXg3zcEqKQLTG/download"
ROOT="eea_t_uwwtd-waterbase_p_2017-2018_v07_r01/Waterbase_UWWTD_v8_csv/"
S=requests.Session();S.headers["User-Agent"]="gesui-university-exact-outlet-source-audit/1.0"
def sha(x):return hashlib.sha256(x).hexdigest()
def member(z,name):
    p=[x for x in z.namelist() if pathlib.PurePosixPath(x).name==name]
    assert len(p)==1,(name,p)
    return z.read(p[0])
def load(path,digest):
    b=path.read_bytes();assert sha(b)==digest
    return zipfile.ZipFile(io.BytesIO(b))
def write(path,x):path.write_text(json.dumps(x,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
def sid(s):
    s=str(s or "").strip().upper()
    if s.startswith("FR"):s=s[2:]
    return s if re.fullmatch("[0-9]{12}",s) else None
def textval(x):
    return "" if x is None or pd.isna(x) else str(x).strip()
def french(rep,row):
    a=rep.upper()
    if re.match(r"^FR(?:$|[_-]|[0-9])",a) or a in ["FRANCE","FRANCE_UWWTD_2022"]:return True
    for k,v in row.items():
        if k.lower() in ["rptmstatekey","countrycode","country","memberstate"] and textval(v).upper() in ["FR","FRANCE"]:return True
    return False
def dist(a,b):
    x,y,x2,y2=map(math.radians,[a[0],a[1],b[0],b[1]])
    h=math.sin((x2-x)/2)**2+math.cos(x)*math.cos(x2)*math.sin((y2-y)/2)**2
    return 2*6371008.8*math.asin(min(1,math.sqrt(h)))
def index(rows,roster):
    z=collections.defaultdict(list)
    for r in rows:
        r={k.lower():v for k,v in r.items()}
        code=textval(r.get("uwwcode"));rep=textval(r.get("repcode"));i=sid(code)
        if i in roster and rep and french(rep,r):z[i].append(r)
    return z
def classify(plants,points,roster,year):
    P=index(plants,roster);D=index(points,roster);result={}
    for i in sorted(roster):
        p=P.get(i,[]);d=D.get(i,[])
        if len(p)!=1:why="no_plant" if not p else "ambiguous_plant"
        else:
            r=p[0];d=[a for a in d if (textval(a.get("repcode")),textval(a.get("uwwcode")))==(textval(r.get("repcode")),textval(r.get("uwwcode")))]
            if len(d)!=1:why="no_exact_outlet" if not d else "multiple_exact_outlets"
            else:
                o=d[0];code=textval(o.get("dcpcode"));typ=textval(o.get("dcpwaterbodytype")).upper()
                try:
                    lat=float(o["dcplatitude"]);lon=float(o["dcplongitude"]);finite=math.isfinite(lat) and math.isfinite(lon) and 41<=lat<=52 and -6<=lon<=10
                except (ValueError,TypeError,KeyError):finite=False
                if typ!="FW":why="not_Fw"
                elif not code:why="missing_discharge_code"
                elif not finite:why="coordinate_missing_or_outside"
                else:
                    result[i]=dict(status="unique_FW_registered",year=year,repCode=textval(r.get("repcode")),uwwCode=textval(r.get("uwwcode")),dcpCode=code,lat=lat,lon=lon,water_type=typ,plant_state=textval(r.get("uwwstate")),surface_water=textval(o.get("dcpsurfacewaters")))
                    continue
        result[i]=dict(status=why,year=year,plant_matches=len(p),exact_outlet_matches=len(d))
    return result
def earlier(work,out,roster):
    with load(work/"inventory.zip","4e379a760c7a7f93dad266a1dda752a579602cff7dcba6431e36ef8744c601d5") as z:inv=json.loads(member(z,"SOURCE_2018_ORIGINAL_INVENTORY.json"))
    with load(work/"qc2018.zip","c6267eea6f79083fcbf0989d8c3cb2cf53e0ae0b239add77a700532683454705") as z:qc=json.loads(member(z,"2018_NP_MEASURED_SOURCE_QC.json"))["source_QC"]
    assert inv["source_version"]=="eea_t_uwwtd-waterbase_p_2017-2018_v07_r01"
    meta={x["relative_path"]:(int(x["bytes_uncompressed"]),str(x["source_member_CRC32"])) for x in inv["all_public_original_archive_members"]}
    assert len(meta)==23
    path=work/"2018_original.zip";total=0
    with S.get(ARCHIVE,stream=True,timeout=(20,40)) as r:
        r.raise_for_status();assert r.url.startswith("https://sdi.eea.europa.eu/")
        with path.open("wb") as f:
            for chunk in r.iter_content(1024*1024):
                total+=len(chunk);assert total<=150_000_000;f.write(chunk)
    tables={};hashes={}
    with zipfile.ZipFile(path) as z:
        current={x.filename:(int(x.file_size),format(x.CRC,"08x")) for x in z.infolist() if not x.is_dir()};assert current==meta
        for name in ["UWWTPS.csv","DischargePoints.csv","ReportPeriod.csv"]:
            raw=z.read(ROOT+name);digest=sha(raw);assert digest==qc["source_table_original_SHA256"][name]["source_uncompressed_SHA256"]
            hashes[name]=digest;tables[name]=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False,low_memory=False)
    per=tables["ReportPeriod.csv"];assert not per.repCode.duplicated().any()
    valid=per.loc[per.repReportedPeriod.str.strip().eq("2018")&per.repSituationAt.str.contains("2018",regex=False)]
    assert len(valid)==30
    allowed=set(valid.repCode.str.strip())
    P=tables["UWWTPS.csv"];D=tables["DischargePoints.csv"]
    P=P.loc[P.repCode.str.strip().isin(allowed)&P.uwwCode.map(sid).isin(roster)]
    D=D.loc[D.repCode.str.strip().isin(allowed)&D.uwwCode.map(sid).isin(roster)]
    required=["repCode","uwwCode","dcpCode","dcpLatitude","dcpLongitude","dcpWaterBodyType"]
    assert set(required)<=set(D.columns),(required,list(D.columns))
    # Save only identity and geometry fields from the archived source.
    P=P[[k for k in ["repCode","uwwCode","uwwState","rptMStateKey","countryCode"] if k in P]]
    D=D[[k for k in required+["dcpSurfaceWaters","rptMStateKey","countryCode"] if k in D]]
    P.to_csv(out/"2018_matched_plant_registry.csv",index=False);D.to_csv(out/"2018_matched_discharge_registry.csv",index=False)
    write(out/"2018_source_receipt.json",dict(original_table_sha256=hashes,outer_sha256=sha(path.read_bytes()),bytes=total,reporters=len(allowed),plant_rows=len(P),outlet_rows=len(D)))
    return classify(P.to_dict("records"),D.to_dict("records"),roster,"2018")
def api(url,params,path):
    r=S.get(url,params=params,timeout=(20,45));r.raise_for_status();assert r.url.startswith(BASE)
    b=r.content;assert len(b)<30_000_000;path.write_bytes(b)
    z=json.loads(b);assert "error" not in z,z.get("error")
    return z,dict(url=r.url,sha256=sha(b),bytes=len(b))
def later(out,roster):
    raw=out/"2022_api";raw.mkdir(exist_ok=True);receipts=[];allrows={}
    for name,req in [("TreatmentPlants",["repCode","uwwCode"]),("DischargePoints",["repCode","uwwCode","dcpCode","dcpLatitude","dcpLongitude","dcpWaterBodyType"])]:
        url=BASE+name+"_2022/MapServer/0"
        meta,r=api(url,{"f":"json"},raw/(name+"_schema.json"));receipts.append(r)
        fields={x["name"].lower():x["name"] for x in meta["fields"]};assert all(k.lower() in fields for k in req),(name,fields)
        take=req+(["uwwState","rptMStateKey","countryCode"] if name=="TreatmentPlants" else ["dcpSurfaceWaters","rptMStateKey","countryCode"])
        selected=[fields[k.lower()] for k in take if k.lower() in fields]
        codes=sorted(roster|{"FR"+k for k in roster});rows=[]
        for j in range(0,len(codes),70):
            clause=fields["uwwcode"]+" IN ("+",".join("'"+k+"'" for k in codes[j:j+70])+")"
            count,r=api(url+"/query",{"f":"json","where":clause,"returnCountOnly":"true"},raw/(name+f"_{j}_count.json"));receipts.append(r)
            ids,r=api(url+"/query",{"f":"json","where":clause,"returnIdsOnly":"true"},raw/(name+f"_{j}_ids.json"));receipts.append(r)
            oid=ids.get("objectIds") or [];assert len(oid)==count["count"] and len(set(oid))==len(oid)
            for k in range(0,len(oid),300):
                q,r=api(url+"/query",{"f":"json","objectIds":",".join(map(str,oid[k:k+300])),"outFields":",".join(selected),"returnGeometry":"false"},raw/(name+f"_{j}_{k}.json"));receipts.append(r)
                assert len(q["features"])==len(oid[k:k+300]) and not q.get("exceededTransferLimit",False)
                rows.extend(x["attributes"] for x in q["features"])
        allrows[name]=rows
        pd.DataFrame(rows,columns=selected).to_csv(out/("2022_"+name+"_matches.csv"),index=False)
    write(out/"2022_source_receipt.json",dict(requests=receipts,plant_rows=len(allrows["TreatmentPlants"]),outlet_rows=len(allrows["DischargePoints"]),year_layer="2022"))
    return classify(allrows["TreatmentPlants"],allrows["DischargePoints"],roster,"2022")
def wfs(out):
    # Discovery only, never a dated replacement.
    url="https://services.sandre.eaufrance.fr/geo/odp"
    try:
        r=S.get(url,params={"service":"WFS","request":"GetCapabilities"},timeout=(15,25));r.raise_for_status()
        raw=r.content;assert len(raw)<10_000_000
        (out/"sandre_current_WFS_capabilities.xml").write_bytes(raw)
        from xml.etree import ElementTree as ET
        root=ET.fromstring(raw)
        types=[x.text for z in root.iter() if z.tag.split("}")[-1]=="FeatureType" for x in z if x.tag.split("}")[-1]=="Name"]
        return dict(status="DISCOVERY_ONLY",sha256=sha(raw),feature_types=types)
    except Exception as ex:return dict(status="ACCESS_STOP",error=type(ex).__name__+": "+str(ex)[:400])
def main(work,out):
    out.mkdir(parents=True,exist_ok=True)
    with load(work/"prior233.zip","28d5194f96c336936b6f86f1c25a6a03daf7357cc79754dc383d2dcf1b9d79e0") as z:
        rec=json.loads(member(z,"receipt.json"));rosterraw=member(z,"source_roster.json")
        assert sha(rosterraw)=="26a739991881e0a58e182fabe2370215f325e162e70fa353a0a14b9941104d8b"
        roster=set(json.loads(rosterraw)["eligible"])
        annual=pd.read_csv(io.BytesIO(member(z,"paired_annual_source.csv")),dtype={"station":str})
    assert rec["status"]=="SOURCE_PANEL_READY" and len(roster)==594 and annual.station.nunique()==len(annual)==594 and set(annual.station)==roster
    a=annual.set_index("station")
    assert int(a.candidate_1551.sum())==138 and int(a.candidate_1350.sum())==105 and int((a.candidate_1551|a.candidate_1350).sum())==200
    result=dict(status="SOURCE_ACCESS_STOP",biology_outcomes_read=False,roster=594,source_years={},limits="Registered EEA freshwater point identity only; not A4-specific proof, directed river exposure, treatment upgrade or ecological response.")
    sets={}
    for y,fn in [("2022",lambda:later(out,roster)),("2018",lambda:earlier(work,out,roster))]:
        try:
            sets[y]=fn();write(out/(y+"_station_match_audit.json"),sets[y])
            result["source_years"][y]=dict(status="COMPLETE",counts=dict(collections.Counter(x["status"] for x in sets[y].values())))
        except Exception as ex:
            result["source_years"][y]=dict(status="SOURCE_STOP",error=type(ex).__name__+": "+str(ex)[:700])
        print("YEAR_SOURCE",y,json.dumps(result["source_years"][y]),flush=True)
    if len(sets)==2:
        rows=[];reasons=collections.Counter()
        for i in sorted(roster):
            x,y=[sets[k][i] for k in YEARS]
            if any(z["status"]!="unique_FW_registered" for z in [x,y]):reasons["not_both_unique_FW"]+=1;continue
            if x["dcpCode"]!=y["dcpCode"]:reasons["discharge_code_changed"]+=1;continue
            d=dist((x["lat"],x["lon"]),(y["lat"],y["lon"]))
            if d>500:reasons["displacement_gt500m"]+=1;continue
            rows.append(dict(station=i,dcpCode=x["dcpCode"],lat2018=x["lat"],lon2018=x["lon"],lat2022=y["lat"],lon2022=y["lon"],displacement_m=d,candidate_N=bool(a.loc[i,"candidate_1551"]),candidate_P=bool(a.loc[i,"candidate_1350"])))
        df=pd.DataFrame(rows,columns=["station","dcpCode","lat2018","lon2018","lat2022","lon2022","displacement_m","candidate_N","candidate_P"])
        df.to_csv(out/"paired_registered_FW_outfalls.csv",index=False)
        counts=dict(paired=len(df),candidate_N=int(df.candidate_N.sum()),candidate_P=int(df.candidate_P.sum()),candidate_either=int((df.candidate_N|df.candidate_P).sum()),rejected=dict(reasons))
        result["paired_support"]=counts;result["status"]="REGISTERED_OUTFALL_PANEL_READY" if counts["paired"]>=100 and counts["candidate_either"]>=20 else "STOP_PAIRED_OUTFALL_SUPPORT"
    result["sandre_current_discovery"]=wfs(out)
    write(out/"receipt.json",result);print("FINAL_STATUS",json.dumps(result,ensure_ascii=False),flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
