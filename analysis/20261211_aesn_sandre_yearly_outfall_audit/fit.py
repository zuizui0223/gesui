#!/usr/bin/env python3
"""Dated Sandre WFS schema and exact identity audit; not an outfall assignment."""
import argparse,collections,hashlib,io,json,pathlib,re,time,zipfile
from xml.etree import ElementTree as ET
import requests
URL="https://services.sandre.eaufrance.fr/geo/odp"
S=requests.Session();S.headers["User-Agent"]="gesui-historical-public-registry-audit/1.0"
ID_NAMES={"cdsteu","codesteu","codesandre","cdsandre","cdsys traitement eaux usees".replace(" ",""),"cdsystraitementeauxusees","codesystraitementeauxusees","cdstation","codestation","cduwwtp","uwwcode"}
YEARS=["2018","2022"]
def sha(b):return hashlib.sha256(b).hexdigest()
def member(z,name):
    n=[x for x in z.namelist() if pathlib.PurePosixPath(x).name==name]
    assert len(n)==1,(name,n)
    return z.read(n[0])
def load(path,h):
    b=path.read_bytes();assert sha(b)==h;return zipfile.ZipFile(io.BytesIO(b))
def write(path,obj):path.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
def local(x):return x.split("}")[-1].split(":")[-1]
def norm(x):return re.sub(r"[^a-z0-9]","",str(x).lower())
def sid(x):
    z=str(x or "").strip().upper()
    if z.startswith("FR"):z=z[2:]
    return z if re.fullmatch(r"[0-9]{12}",z) else None
def request(out,name,params,limit=25_000_000):
    for attempt in range(3):
        try:
            r=S.get(URL,params=params,timeout=(15,50),stream=True)
            r.raise_for_status();assert r.url.startswith(URL)
            b=bytearray()
            for c in r.iter_content(65536):
                b.extend(c);assert len(b)<=limit
            b=bytes(b);(out/name).write_bytes(b)
            return b,dict(url=r.url,status=r.status_code,sha256=sha(b),bytes=len(b),content_type=r.headers.get("Content-Type",""))
        except (requests.RequestException,AssertionError) as ex:
            if attempt==2:raise
            time.sleep(2**attempt)
def xml(raw):
    root=ET.fromstring(raw);assert local(root.tag) not in {"ExceptionReport","ServiceExceptionReport"}
    return root
def features(raw):
    z=json.loads(raw);assert z["type"]=="FeatureCollection" and isinstance(z["features"],list)
    return z
def filter_xml(field,values):
    ns="http://www.opengis.net/fes/2.0";ET.register_namespace("fes",ns)
    root=ET.Element("{"+ns+"}Filter");Or=ET.SubElement(root,"{"+ns+"}Or")
    for val in values:
        q=ET.SubElement(Or,"{"+ns+"}PropertyIsEqualTo")
        ET.SubElement(q,"{"+ns+"}ValueReference").text=field;ET.SubElement(q,"{"+ns+"}Literal").text=val
    return ET.tostring(root,encoding="unicode")
def audit_year(out,y,roster,formats):
    folder=out/y;folder.mkdir(exist_ok=True);receipts=[]
    layer="sa:SysTraitementEauxUsees_"+y
    params=dict(service="WFS",version="2.0.0",typeNames=layer)
    raw,r=request(folder,"schema.xsd",dict(params,request="DescribeFeatureType"));receipts.append(r)
    root=xml(raw)
    fields=[]
    for el in root.iter():
        if local(el.tag)=="element" and "name" in el.attrib:
            fields.append(dict(name=el.attrib["name"],type=el.attrib.get("type"),minOccurs=el.attrib.get("minOccurs"),documentation=[" ".join(x.itertext()).strip() for x in el.iter() if local(x.tag)=="documentation"]))
    write(folder/"schema_fields.json",fields)
    raw,r=request(folder,"sample.gml",dict(params,request="GetFeature",count=5));receipts.append(r);gml=xml(raw)
    sample_elements=sorted({local(e.tag) for e in gml.iter()})
    info=dict(layer=layer,fields=fields,sample_elements=sample_elements,explicit_outlet_fields=[f for f in fields if any(k in norm(f["name"]) for k in ["rejet","exutoire","recepteur"])],source_receipts=receipts)
    json_formats=[x for x in formats if "json" in x.lower()]
    if not json_formats:
        info.update(status="STOP_JSON_NOT_ADVERTISED");write(folder/"receipt.json",info);return info
    fmt=next((x for x in json_formats if x.lower()=="application/json"),json_formats[0])
    raw,r=request(folder,"sample.json",dict(params,request="GetFeature",count=5,outputFormat=fmt));receipts.append(r)
    sample=features(raw)["features"]
    props=set().union(*(x.get("properties",{}).keys() for x in sample)) if sample else set()
    info["sample_property_names"]=sorted(props);info["sample_geometry_types"]=sorted({str((x.get("geometry") or {}).get("type")) for x in sample})
    ids=sorted({f["name"] for f in fields if norm(f["name"]) in ID_NAMES and f["name"] in props})
    info["explicit_code_fields"]=ids
    if len(ids)!=1:
        info.update(status="STOP_CODE_SCHEMA");write(folder/"receipt.json",info);return info
    field=ids[0];all_rows=[];codevalues=sorted(roster|{"FR"+k for k in roster})
    for j in range(0,len(codevalues),40):
        batch=codevalues[j:j+40];filter_=filter_xml(field,batch)
        arg=dict(params,request="GetFeature",filter=filter_)
        raw,r=request(folder,f"hits_{j}.xml",dict(arg,resultType="hits"));receipts.append(r)
        count=xml(raw).attrib.get("numberMatched");assert count is not None and count.isdigit(),count
        count=int(count)
        if count==0:continue
        assert count<=1000
        raw,r=request(folder,f"exact_{j}.json",dict(arg,count=count,outputFormat=fmt));receipts.append(r)
        z=features(raw);rows=z["features"];assert len(rows)==count
        if "numberMatched" in z:assert int(z["numberMatched"])==count
        for feat in rows:
            code=str(feat["properties"].get(field,"")).strip().upper()
            assert code in batch and sid(code) in roster,(field,code)
        all_rows.extend(rows)
    idx=collections.defaultdict(list)
    for feat in all_rows:idx[sid(feat["properties"][field])].append(feat)
    geometry_types=collections.Counter(str((x.get("geometry") or {}).get("type")) for x in all_rows)
    explicit=[k for k in sorted(set().union(*(x["properties"].keys() for x in all_rows))) if any(w in norm(k) for w in ["rejet","exutoire","recepteur"])] if all_rows else []
    summaries={}
    for k in explicit:
        vals=[str(x["properties"][k]) for x in all_rows if x["properties"].get(k) not in (None,"")]
        summaries[k]=dict(nonempty=len(vals),distinct=len(set(vals)),examples=sorted(set(vals))[:12])
    write(folder/"matched_features.json",dict(type="FeatureCollection",features=all_rows))
    info.update(status="IDENTITY_AUDIT_COMPLETE",code_field=field,matched_rows=len(all_rows),matched_ids=len(idx),unique_ids=sum(len(x)==1 for x in idx.values()),duplicate_ids=sum(len(x)>1 for x in idx.values()),exact_ids=sorted(idx),unique_exact_ids=sorted(i for i,x in idx.items() if len(x)==1),geometry_types=dict(geometry_types),literal_outlet_property_summary=summaries,limits="Geometry belongs to treatment-system feature until explicit discharge-point semantics verified.")
    write(folder/"receipt.json",info);return info
def main(work,out):
    out.mkdir(parents=True,exist_ok=True)
    with load(work/"prior233.zip","28d5194f96c336936b6f86f1c25a6a03daf7357cc79754dc383d2dcf1b9d79e0") as z:
        raw=member(z,"source_roster.json");assert sha(raw)=="26a739991881e0a58e182fabe2370215f325e162e70fa353a0a14b9941104d8b"
        roster=set(json.loads(raw)["eligible"]);assert len(roster)==594
        assert json.loads(member(z,"receipt.json"))["status"]=="SOURCE_PANEL_READY"
    with load(work/"prior234.zip","0194c7aa58b4355bbf92586699a2ee5cc87b3ea5a25621db4cf3bb4510f0987c") as z:
        assert json.loads(member(z,"receipt.json"))["status"]=="SOURCE_ACCESS_STOP"
        assert sha(member(z,"sandre_current_WFS_capabilities.xml"))=="bed001602566801d7b9e95a733918b19c7b7c124061c552f86d1cfdc666448d8"
    result=dict(status="SOURCE_ACCESS_STOP",biology_outcomes_read=False,roster=len(roster),years={},hydrologic_linkage_allowed=False)
    try:
        raw,r=request(out,"capabilities.xml",dict(service="WFS",version="2.0.0",request="GetCapabilities"));root=xml(raw);result["capabilities"]=r
        layers=[n.text for x in root.iter() if local(x.tag)=="FeatureType" for n in x if local(n.tag)=="Name"]
        assert all("sa:SysTraitementEauxUsees_"+y in layers for y in YEARS)
        formats=[]
        for el in root.iter():
            if local(el.tag)=="Operation" and el.attrib.get("name")=="GetFeature":
                for p in el.iter():
                    if local(p.tag)=="Parameter" and p.attrib.get("name")=="outputFormat":
                        formats.extend(x.text for x in p.iter() if local(x.tag)=="Value" and x.text)
        result["advertised_formats"]=formats
        for y in YEARS:
            try:
                a=audit_year(out,y,roster,formats)
                result["years"][y]=a
            except Exception as ex:
                result["years"][y]=dict(status="SOURCE_STOP",error=type(ex).__name__+": "+str(ex)[:900])
            print("YEAR_AUDIT",y,json.dumps({k:v for k,v in result["years"][y].items() if k not in ["source_receipts","exact_ids","unique_exact_ids","fields"]},ensure_ascii=False),flush=True)
        if all(x.get("status")=="IDENTITY_AUDIT_COMPLETE" for x in result["years"].values()):
            ids=set(result["years"]["2018"]["unique_exact_ids"])&set(result["years"]["2022"]["unique_exact_ids"])
            result["both_year_unique_treatment_systems"]=len(ids);result["status"]="IDENTITY_ONLY_OUTFALL_SEMANTICS_HOLD"
        else:result["status"]="DATED_SCHEMA_AUDIT_INCOMPLETE"
    except Exception as ex:result["error"]=type(ex).__name__+": "+str(ex)[:900]
    result["limits"]="No discharge-point identity or receiving-water linkage inferred. Main geometry not an outfall by assumption."
    write(out/"receipt.json",result)
    print("FINAL_STATUS",json.dumps({k:v for k,v in result.items() if k!="years"},ensure_ascii=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--work",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.work,a.out)
