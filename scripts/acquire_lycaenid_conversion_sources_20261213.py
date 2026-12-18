#!/usr/bin/env python3
"""Fixed two-study Lycaena nutrient conversion panel, source acquisition only."""
import argparse,csv,hashlib,io,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from acquire_consumer_nutrient_cross_study_20261213 import audit,fetch
IDS=(888417,888418,888420)
def pangaea(n,out):
    url=f"https://doi.pangaea.de/10.1594/PANGAEA.{n}?format=textfile"
    r={"doi":f"10.1594/PANGAEA.{n}","url":url,"status":"HOLD"}
    try:
        raw=fetch(url); s=raw.decode("utf-8-sig")
        if not s.lstrip().startswith("/*") or "*/" not in s or f"PANGAEA.{n}" not in s:
            raise ValueError("Expected PANGAEA metadata header with exact DOI")
        meta,data=s.split("*/",1)
        rows=[x for x in csv.reader(io.StringIO(data.lstrip("\r\n")),delimiter="\t") if any(x)]
        if len(rows)<2 or len(rows[0])<2 or any(len(x)!=len(rows[0]) for x in rows[1:]):raise ValueError("Invalid data schema")
        p=out/"helle2018";p.mkdir(exist_ok=True,parents=True);(p/f"{n}.tab").write_bytes(raw)
        r.update(status="SOURCE_DOI_METADATA_AND_SHA256_RECORDED",sha256=hashlib.sha256(raw).hexdigest(),n_rows=len(rows)-1,header=rows[0],metadata=meta[:22000],examples=rows[1:4])
    except Exception as e:r["error"]=str(e)
    print("HELLE_SOURCE",json.dumps(r,ensure_ascii=False),flush=True)
    return r
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(max_workers=4) as ex:
        t=ex.submit(audit,"tityrus2021",{"doi":"10.5061/dryad.7m0cfxpvs","paper":"10.1002/ecs2.3891","design":"Three nitrogen doses, two host-plant growing temperatures, Lycaena tityrus; nutrition-index subset described in article; biological link to cohort unresolved."},a.out)
        h=list(ex.map(lambda n:pangaea(n,a.out),IDS))
        d=t.result()
    (a.out/"receipt.json").write_text(json.dumps({"tityrus":d,"helle":h},ensure_ascii=False,indent=2)+"\n")
if __name__=="__main__":main()

