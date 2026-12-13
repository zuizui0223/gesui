#!/usr/bin/env python3
"""Official field repair and bounded source discovery, not outfall inference."""
import argparse,hashlib,importlib.util,io,json,pathlib,re,time,zipfile
from html.parser import HTMLParser
from urllib.parse import urljoin,urlparse
import requests
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261211_aesn_sandre_yearly_outfall_audit/fit.py"
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
assert blob(P.read_bytes())=="95bc0f0be07b5639eff0fb23e3ef47d588cdb757"
sp=importlib.util.spec_from_file_location("prior244",P);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
BASE="https://assainissement.developpement-durable.gouv.fr/pages/data/"
DICT="https://www.sandre.eaufrance.fr/definition/ODP/1.2/CdOuvrageDepollution"
class Page(HTMLParser):
    def __init__(self):super().__init__();self.scripts=[];self.active=False;self.buf=[]
    def handle_starttag(self,tag,attrs):
        if tag=="script":
            self.active=True;self.buf=[];self.scripts.append(dict(src=dict(attrs).get("src"),inline=""))
    def handle_data(self,data):
        if self.active:self.buf.append(data)
    def handle_endtag(self,tag):
        if tag=="script" and self.active:
            self.scripts[-1]["inline"]="".join(self.buf);self.active=False
def capture(url,dest,host,limit=4_000_000):
    with requests.get(url,headers={"User-Agent":"gesui-public-source-audit/1.0"},timeout=(15,40),stream=True) as r:
        r.raise_for_status();assert urlparse(r.url).scheme=="https" and urlparse(r.url).hostname==host
        raw=bytearray()
        for x in r.iter_content(65536):
            raw.extend(x);assert len(raw)<=limit
        raw=bytes(raw);dest.write_bytes(raw)
        return raw,dict(url=r.url,sha256=sha(raw),bytes=len(raw),status=r.status_code)
def probe(work,out,roster):
    folder=out/"fiche_discovery";folder.mkdir(parents=True,exist_ok=True)
    ids=["037800501000"]+sorted(roster-{"037800501000"},key=lambda i:sha(("fiche-source-pilot-20261213|"+i).encode()))[:7]
    receipts=[]
    for sid in ids:
        url=BASE+"fiche-"+sid
        try:
            raw,r=capture(url,folder/(sid+".html"),urlparse(BASE).hostname)
            txt=raw.decode("utf-8",errors="replace");p=Page();p.feed(txt)
            snippets=[]
            for i,x in enumerate(p.scripts):
                for hit in list(re.finditer(r"rejet|exutoire|recepteur|récepteur",x["inline"],re.I))[:20]:
                    a=max(0,hit.start()-140);b=min(len(x["inline"]),hit.end()+200)
                    snippets.append(dict(script=i,fragment=x["inline"][a:b]))
            r.update(station=sid,requested_id_literal=sid in txt,external_scripts=[urljoin(url,x["src"]) for x in p.scripts if x["src"]],
                     literal_script_fragments=snippets[:60],status="DISCOVERY_ONLY")
            receipts.append(r)
        except Exception as ex:receipts.append(dict(station=sid,status="ACCESS_STOP",error=type(ex).__name__+": "+str(ex)[:400]))
        time.sleep(.5)
    m.write(folder/"receipt.json",dict(pilot=receipts,historical_outlet_verified=False,limits="Current public page and literal source fragments only; no year, A4, or receiver geometry inferred."))
    print("FICHE_PILOT",json.dumps([dict(station=x["station"],status=x["status"],script_fragments=len(x.get("literal_script_fragments",[])),external_scripts=len(x.get("external_scripts",[]))) for x in receipts]),flush=True)
def main(work,out):
    out.mkdir(parents=True,exist_ok=True)
    with m.load(work/"prior244_sandre.zip","143c3ff3d0ba24694692e8f5a57f28ad1d11b918e6606090d5bb6aafabd9b5d2") as z:
        old=json.loads(z.read("receipt.json"))
        assert old["status"]=="DATED_SCHEMA_AUDIT_INCOMPLETE"
        for y in ["2018","2022"]:
            r=old["years"][y];assert r["status"]=="STOP_CODE_SCHEMA" and "CdOuvrageDepollution" in r["sample_property_names"]
            assert not r["explicit_outlet_fields"]
    with m.load(work/"prior244_eea.zip","25f730e4e3754599be1f045e16363da29e26f86c61f3953bce7bd31a828a32fe") as z:
        assert json.loads(m.member(z,"receipt.json"))["status"]=="SOURCE_ACCESS_STOP"
    with m.load(work/"prior233.zip","28d5194f96c336936b6f86f1c25a6a03daf7357cc79754dc383d2dcf1b9d79e0") as z:
        raw=m.member(z,"source_roster.json");assert sha(raw)=="26a739991881e0a58e182fabe2370215f325e162e70fa353a0a14b9941104d8b";roster=set(json.loads(raw)["eligible"])
    assert len(roster)==594
    try:
        raw,r=capture(DICT,out/"official_identifier_definition.html",urlparse(DICT).hostname)
        m.write(out/"identifier_definition_receipt.json",r)
    except Exception as ex:m.write(out/"identifier_definition_receipt.json",dict(status="ACCESS_STOP",error=str(ex)[:400],source=DICT))
    probe(work,out,roster)
    m.ID_NAMES.add(m.norm("CdOuvrageDepollution"))
    m.main(work,out/"dated_identity")
    r=json.loads((out/"dated_identity"/"receipt.json").read_text())
    r.update(prior244_STOP_retained=True,identifier_repair="CdOuvrageDepollution",hydrologic_linkage_allowed=False)
    m.write(out/"receipt.json",r)
    print("REPAIRED_STATUS",r["status"],r.get("both_year_unique_treatment_systems"),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--work",type=pathlib.Path,required=True);p.add_argument("--out",type=pathlib.Path,required=True);a=p.parse_args();main(a.work,a.out)
