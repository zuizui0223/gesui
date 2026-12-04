#!/usr/bin/env python3
"""Exact-key metadata completion of previously source-stopped PR202."""
import argparse,importlib.util,json,pathlib,types
ROOT=pathlib.Path(__file__).resolve().parents[2]
P=ROOT/"analysis/20261202_basin_host_nutrient_trait/fit.py"
Q=ROOT/"analysis/20261204_basin_host_identity_null/fit.py"
sp=importlib.util.spec_from_file_location("prior224",Q);v=importlib.util.module_from_spec(sp);sp.loader.exec_module(v)
assert v.blob(Q.read_bytes())=="72c1ac1044f0dc2cc656972452658289e28c7278"
assert v.blob(P.read_bytes())=="fa73810a3dc454f9f605a4dcd195950f6cf49a30"
ANCHOR='    cols=[x for x in t if x.casefold() in ("gbif_family","family")]'
INJECT='''    assert not any(x.casefold() in ("gbif_family","family") for x in t)
    assert set(ps)==set(VERIFIED_FAMILY) and len(VERIFIED_FAMILY)==824
    t["gbif_family"]=t.speciesKey.map(VERIFIED_FAMILY)
    assert t.set_index("speciesKey").loc[ps,"gbif_family"].notna().all()
'''
def main(work,out):
    fam,metadata=v.source(work)
    assert len(fam)==824 and "UNKNOWN" not in fam.values()
    source=P.read_text();assert source.count(ANCHOR)==1
    module=types.ModuleType("restored202");module.__file__=str(P);module.VERIFIED_FAMILY=fam
    exec(compile(source.replace(ANCHOR,INJECT+ANCHOR),str(P),"exec"),module.__dict__)
    module.main(work,out)
    path=out/"receipt.json";r=json.loads(path.read_text())
    r["prior202_STOP_SCHEMA_retained"]=True;r["prior202_blob"]="fa73810a3dc454f9f605a4dcd195950f6cf49a30"
    r["metadata_source"]=metadata;r["exact_key_families"]=len(fam);r["change"]="Only add verified exact-key family column to original EIV table in memory."
    path.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("RESTORED_FINAL_STATUS",r["status"],r.get("joint",False),flush=True)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--work",type=pathlib.Path,required=True);ap.add_argument("--out",type=pathlib.Path,required=True);a=ap.parse_args();main(a.work,a.out)
