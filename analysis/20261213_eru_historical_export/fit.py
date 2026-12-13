#!/usr/bin/env python3
"""Official ROSEAU/ERU native export discovery and bounded dated source gate."""
import argparse,collections,csv,hashlib,io,json,math,pathlib,re,unicodedata,zipfile
from urllib.parse import urljoin,urlparse
import requests
from bs4 import BeautifulSoup
PORTAL="https://assainissement.developpement-durable.gouv.fr/pages/data/basededonneesteu.php"
DICTIONARY="https://www2.assainissement.developpement-durable.gouv.fr/pages/data/dictionnaire_donnees_export.php"
HOSTS={"assainissement.developpement-durable.gouv.fr","www.assainissement.developpement-durable.gouv.fr","www2.assainissement.developpement-durable.gouv.fr"}
S=requests.Session();S.headers["User-Agent"]="gesui-public-ERU-source-audit/1.0"
def sha(b):return hashlib.sha256(b).hexdigest()
def norm(x):return re.sub(r"[^a-z0-9]+","",unicodedata.normalize("NFKD",str(x).lower()).encode("ascii","ignore").decode())
def write(p,z):p.write_text(json.dumps(z,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
def member(z,n):
    q=[k for k in z.namelist() if pathlib.PurePosixPath(k).name==n];assert len(q)==1;return z.read(q[0])
def capture(out,name,url,method="GET",data=None,limit=40_000_000):
    assert urlparse(url).scheme=="https" and urlparse(url).hostname in HOSTS
    with S.request(method,url,params=data if method=="GET" else None,data=data if method=="POST" else None,timeout=(20,90),stream=True) as r:
        assert urlparse(r.url).scheme=="https" and urlparse(r.url).hostname in HOSTS
        rec=dict(url=r.url,method=method,status=r.status_code,content_type=r.headers.get("Content-Type",""),content_disposition=r.headers.get("Content-Disposition",""))
        b=bytearray()
        for q in r.iter_content(65536):
            b.extend(q);assert len(b)<=limit
        b=bytes(b);(out/name).write_bytes(b);rec.update(bytes=len(b),sha256=sha(b))
        return b,rec
def controls(soup,form):
    fields=[]
    for el in form.find_all(["input","select","textarea","button"]):
        ident=el.get("id");lab=soup.find("label",attrs={"for":ident}) if ident else None
        fields.append(dict(tag=el.name,name=el.get("name"),id=ident,label=lab.get_text(" ",strip=True) if lab else "",type=el.get("type"),value=el.get("value"),checked=el.has_attr("checked"),disabled=el.has_attr("disabled"),multiple=el.has_attr("multiple"),text=el.get_text(" ",strip=True) if el.name=="button" else "",
            options=[dict(value=o.get("value",o.get_text(strip=True)),label=o.get_text(" ",strip=True),selected=o.has_attr("selected"),disabled=o.has_attr("disabled")) for o in el.find_all("option")]))
    return fields
def form_candidates(soup,url):
    result=[]
    for f in soup.find_all("form"):
        action=urljoin(url,f.get("action") or url)
        result.append(dict(action=action,method=(f.get("method") or "get").upper(),onsubmit=f.get("onsubmit"),id=f.get("id"),fields=controls(soup,f)))
    return result
def choose(form,year):
    # Every enabled select must have an explicitly unambiguous scope.
    # No guessed defaults/values, JavaScript endpoint, or non-download submit.
    assert not form["onsubmit"] and form["method"] in ["GET","POST"]
    assert urlparse(form["action"]).scheme=="https" and urlparse(form["action"]).hostname in HOSTS
    data=[];used={"year":0,"basin":0,"format":0,"submit":0};selected=[]
    for f in form["fields"]:
        if f["disabled"]:continue
        if f["tag"]=="select":
            assert f["name"] and not f["multiple"]
            opts=[o for o in f["options"] if not o["disabled"]]
            labels={norm(o["label"]) for o in opts}
            if {"2018","2022"}<=labels:
                matches=[o for o in opts if norm(o["label"])==year];kind="year";used[kind]+=1
            elif "seinenormandie" in labels:
                matches=[o for o in opts if norm(o["label"])=="seinenormandie"];kind="basin";used[kind]+=1
            elif "csv" in labels:
                matches=[o for o in opts if norm(o["label"])=="csv"];kind="format";used[kind]+=1
            else:
                matches=[o for o in opts if norm(o["label"]) in {"tous","toutes","tout","touslesstatuts","touteslesregions","touslesdepartements","touteslestranches","touteslesvaleurs","sansfiltre","indifferent","indifferente"}]
                kind="all"
            assert len(matches)==1,(f["name"],kind,opts)
            data.append((f["name"],matches[0]["value"]));selected.append(dict(field=f["name"],kind=kind,label=matches[0]["label"],value=matches[0]["value"]))
        elif f["tag"]=="input" and f["type"]=="hidden":
            assert f["name"];data.append((f["name"],f["value"] or ""))
        elif f["tag"] in {"button","input"} and (f["type"]=="submit" or f["tag"]=="button" and not f["type"]):
            if norm(f["text"] or f["value"] or "") in {"telecharger","exporter","telechargerlesdonnees","exportercsv"}:
                used["submit"]+=1
                if f["name"]:data.append((f["name"],f["value"] or ""))
        else:
            # Only simple native forms with explicit controls qualify.
            raise ValueError("Unresolved form control "+str(f["name"] or f["tag"]))
    assert used=={"year":1,"basin":1,"format":1,"submit":1},used
    return data,selected
def check_csv(raw,year,roster,out):
    try:txt=raw.decode("utf-8-sig")
    except UnicodeDecodeError:txt=raw.decode("cp1252")
    reader=csv.DictReader(io.StringIO(txt),delimiter="|")
    hdr=reader.fieldnames or [];assert len(hdr)>=20 and len(hdr)==len(set(hdr)),hdr[:30]
    fields={norm(k):k for k in hdr};assert len(fields)==len(hdr)
    req={"id":"CodeduSTEU","lat":"LatitudedurejetWGS84","lon":"LongitudedurejetWGS84","medium":"Typedumilieudurejet","name":"Nomdumilieuderejet","basin":"Libelledubassin"}
    actual={k:fields.get(norm(v)) for k,v in req.items()};assert all(actual.values()),actual
    year_fields=[k for k in hdr if norm(k) in {"annee","anneedereference","anneedesdonnees","anneedereporting","millesime","anneeexport","anneedexport"}]
    outlet_fields=[k for k in hdr if norm(k) in {"codedurejet","codesandredurejet","codedupointderejet","codesandrepointderejet"}]
    rows=collections.defaultdict(list);bad=collections.Counter();n=0;years=collections.Counter()
    for row in reader:
        n+=1;assert None not in row and all(v is not None for v in row.values())
        assert norm(row[actual["basin"]])=="seinenormandie",row[actual["basin"]]
        for k in year_fields:years[row[k]]+=1
        sid=row[actual["id"]].strip().upper()
        if sid.startswith("FR"):sid=sid[2:]
        if not re.fullmatch(r"[0-9]{12}",sid) or sid not in roster:continue
        rows[sid].append(row)
    if year_fields:assert len(year_fields)==1 and set(years)=={year},dict(years)
    matched=[];medium=collections.Counter()
    for sid,rr in sorted(rows.items()):
        if len(rr)!=1:bad["duplicate_rows"]+=1;continue
        r=rr[0];label=r[actual["medium"]].strip();medium[label]+=1
        if norm(label)!="eaudoucedesurface":bad["not_explicit_fresh_surface_water"]+=1;continue
        try:
            lat=float(r[actual["lat"]].replace(",","."));lon=float(r[actual["lon"]].replace(",","."))
            assert math.isfinite(lat) and math.isfinite(lon) and 41<=lat<=52 and -6<=lon<=10
        except (ValueError,AssertionError):bad["invalid_discharge_coord"]+=1;continue
        if not r[actual["name"]].strip():bad["missing_receiving_name"]+=1;continue
        matched.append(dict(station=sid,lat=lat,lon=lon,receiving_name=r[actual["name"]],medium=label,outlet_code=r[outlet_fields[0]] if len(outlet_fields)==1 else None,year_verified=bool(year_fields)))
    write(out/(year+"_matched_explicit_discharge_fields.json"),matched)
    return dict(n_rows=n,header=hdr,field_crosswalk=actual,year_fields=year_fields,outlet_fields=outlet_fields,matched_ids=len(rows),unique_fresh_surface_coordinates=len(matched),medium_counts=dict(medium),rejections=dict(bad),year_verified=bool(year_fields),matched=matched)
def main(work,out):
    out.mkdir(parents=True,exist_ok=True)
    raw=(work/"prior233.zip").read_bytes();assert sha(raw)=="28d5194f96c336936b6f86f1c25a6a03daf7357cc79754dc383d2dcf1b9d79e0"
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        r=member(z,"source_roster.json");assert sha(r)=="26a739991881e0a58e182fabe2370215f325e162e70fa353a0a14b9941104d8b"
        roster=set(json.loads(r)["eligible"]);assert len(roster)==594
        annual=list(csv.DictReader(io.StringIO(member(z,"paired_annual_source.csv").decode("utf-8-sig"))))
    flags={r["station"]:(r["candidate_1551"]=="True",r["candidate_1350"]=="True") for r in annual}
    assert set(flags)==roster and sum(x[0] or x[1] for x in flags.values())==200
    result=dict(status="SOURCE_ACCESS_STOP",biology_outcomes_read=False,hydrologic_linkage_allowed=False,requests={},years={})
    try:
        raw,r=capture(out,"dictionary.html",DICTIONARY,limit=4_000_000);result["requests"]["dictionary"]=r
        if r["status"]==200:
            d=BeautifulSoup(raw,"html.parser")
            result["dictionary_literal_rows"]=[tr.get_text(" ",strip=True) for tr in d.find_all("tr") if any(k in norm(tr.get_text(" ",strip=True)) for k in ["latitudedurejet","longitudedurejet","typedumilieudurejet","codedust eu".replace(" ","")])]
    except Exception as ex:result["dictionary_error"]=type(ex).__name__+": "+str(ex)[:500]
    try:
        raw,r=capture(out,"portal.html",PORTAL,limit=4_000_000);result["requests"]["portal"]=r
        if r["status"]!=200:raise ValueError("Official export page HTTP "+str(r["status"]))
        soup=BeautifulSoup(raw,"html.parser")
        forms=form_candidates(soup,r["url"]);write(out/"form_schema.json",forms)
        result["forms_found"]=len(forms)
        result["linked_scripts"]=[urljoin(r["url"],x["src"]) for x in soup.find_all("script",src=True)]
        candidates=[];reject=[]
        for f in forms:
            try:candidates.append((f,[choose(f,y) for y in ["2018","2022"]]))
            except Exception as ex:reject.append(str(ex)[:500])
        result["form_rejections"]=reject
        if len(candidates)!=1:
            result["status"]="STOP_NATIVE_EXPORT_SCHEMA"
        else:
            f,choices=candidates[0];result["status"]="EXPORT_SOURCE_INCOMPLETE"
            for y,(data,selected) in zip(["2018","2022"],choices):
                try:
                    b,rr=capture(out,y+"_export.csv",f["action"],f["method"],data)
                    rr["explicit_selections"]=selected;result["requests"][y]=rr
                    assert rr["status"]==200 and b
                    result["years"][y]=check_csv(b,y,roster,out)
                except Exception as ex:result["years"][y]=dict(status="STOP_EXPORT",error=type(ex).__name__+": "+str(ex)[:900])
            if all("matched" in result["years"].get(y,{}) for y in ["2018","2022"]):
                idx=[{r["station"]:r for r in result["years"][y]["matched"]} for y in ["2018","2022"]]
                both=[]
                for i in sorted(set(idx[0])&set(idx[1])):
                    a,b=idx[0][i],idx[1][i]
                    z=math.sin(math.radians(b["lat"]-a["lat"])/2)**2+math.cos(math.radians(a["lat"]))*math.cos(math.radians(b["lat"]))*math.sin(math.radians(b["lon"]-a["lon"])/2)**2
                    meters=2*6371008.8*math.asin(min(1,math.sqrt(z)))
                    both.append(dict(station=i,displacement_m=meters,same_receiving_name=norm(a["receiving_name"])==norm(b["receiving_name"]),same_explicit_outlet_code=bool(a["outlet_code"] and a["outlet_code"]==b["outlet_code"]),year_verified=a["year_verified"] and b["year_verified"],candidate_N=flags[i][0],candidate_P=flags[i][1]))
                write(out/"paired_discharge_coordinate_audit.json",both)
                result["paired_coordinate_rows"]=len(both);result["paired_candidates"]=sum(x["candidate_N"] or x["candidate_P"] for x in both)
                result["status"]="EXPLICIT_COORDINATE_AUDIT_ONLY_HISTORICAL_PROVENANCE_HOLD"
    except Exception as ex:result["portal_error"]=type(ex).__name__+": "+str(ex)[:900]
    result["limits"]="Exported outlet coordinates not proof of date-specific A4 outlet identity or directed receiving river. No biological response or causal inference."
    write(out/"receipt.json",result)
    print("FINAL_STATUS",json.dumps({k:v for k,v in result.items() if k not in ["dictionary_literal_rows","linked_scripts","years"]},ensure_ascii=False),flush=True)
    for y,v in result["years"].items():print("YEAR_SOURCE",y,json.dumps({k:v for k,v in v.items() if k not in ["matched","header"]},ensure_ascii=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--work",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.work,a.out)
