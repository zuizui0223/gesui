#!/usr/bin/env python3
"""Reproduce published Table 1 contrasts and audit the original Dryad source.

Meulepas et al. 2026, Functional Ecology, doi:10.1111/1365-2435.70347.
This is a descriptive prior-art calibration, NOT a new experiment.
"""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen
from urllib.error import URLError, HTTPError
import itertools
import io
import zipfile

DOI = "10.5061/dryad.jsxksn0r1"
API = "https://datadryad.org/api/v2/datasets/" + quote("doi:" + DOI, safe="")
COUNTS = {21: {"np": 24, "Np": 26, "NP": 27},
          24: {"np": 23, "Np": 29, "NP": 28}}
DENOM = 30
VERSION_ID = 438198
VERSION_NUMBER = 3
# Table 1 reports an unlabeled +/- term in the survival column.
TABLE_SPREAD_PP = {21: {"np": 6.67, "Np": 0.0, "NP": 3.33},
                   24: {"np": 16.67, "Np": 3.33, "NP": 0.0}}

def container_sensitivity():
    """Exact integer allocation bounds; SE reconstruction strictly conditional."""
    def allocations(total):
        return [(a,total-a) for a in range(16) if a <= total-a <= 15]
    rows = {}
    for t, cells in COUNTS.items():
        all_sets = {k: allocations(v) for k,v in cells.items()}
        # For two equal-sized containers, SE of the mean equals half the gap.
        se_sets = {k:[x for x in all_sets[k] if abs(abs(x[1]-x[0])*100/30-TABLE_SPREAD_PP[t][k])<0.011] for k in cells}
        out = {"all_integer_allocations":all_sets,"conditional_if_reported_spread_is_SE":se_sets}
        for name, sets in (("total_only", all_sets),("conditional_SE",se_sets)):
            out[name] = {}
            for key, a, b in (("N_fixed_low_P","Np","np"),("P_fixed_high_N","NP","Np")):
                diffs = [(x-y)/15 for A,B in itertools.product(sets[a],sets[b]) for x,y in itertools.product(A,B)]
                out[name][key] = {"single_retained_container_each_min_max":[min(diffs),max(diffs)]} if diffs else {"status":"NO_FEASIBLE_ALLOCATION"}
        rows[t]=out
    return {"status":"DESCRIPTIVE_PARTIAL_IDENTIFICATION_NOT_RAW_CONTAINER_DATA", "rows":rows}

EXPECTED = {"CaterpillarWeights_Alevana.csv", "Determining_abdomenweight_Alevana.csv",
            "Fresh_and_dryweigth_Alevana.csv", "Heattolerance_file_ALevana.csv",
            "N_P_mol_calculated.csv", "README.md", "survival_data_Alevana.csv"}

def contrasts():
    # Contrast treatments only at a fixed level of the other fertilizer.
    n = {t: (c["Np"] - c["np"])/DENOM for t,c in COUNTS.items()}
    p = {t: (c["NP"] - c["Np"])/DENOM for t,c in COUNTS.items()}
    return {
        "status": "PUBLISHED_TABLE_DESCRIPTIVE_RECALCULATION",
        "article": "https://doi.org/10.1111/1365-2435.70347",
        "data_doi": DOI, "assigned_larvae": 180,
        "published_adult_eclosion_counts": COUNTS, "container_sensitivity": container_sensitivity(), "assigned_per_cell": DENOM,
        "fertilizer_kg_ha_yr": {"np": [50,20], "Np": [300,20], "NP": [300,80]},
        "N_at_low_P_risk_difference": n, "P_at_high_N_risk_difference": p,
        "N_at_low_P_warm_minus_control_difference_in_differences": n[24]-n[21],
        "P_at_high_N_warm_minus_control_difference_in_differences": p[24]-p[21],
        "limitations": [
          "Published counts, not independent raw data replay.",
          "15 larvae shared a rearing container; no individual-level binomial tests.",
          "Two climate chambers rotated treatments twice; no independently replicated temperature regimes established.",
          "No low-N/high-P cell; cannot identify full N x P factorial interaction.",
          "The methods and Table 1 disagree on the control night-temperature label; retain daytime labels.",
          "Original methods define Table 1 survival as initially assigned larvae producing adults, not larval-only survival or population growth."
        ]}
def request_json(url, path):
    req = Request(url,headers={"Accept":"application/json","User-Agent":"gesui-source-audit/1.0"})
    with urlopen(req,timeout=45) as response:
        raw = response.read()
    obj = json.loads(raw)
    path.write_bytes(raw)
    return obj, hashlib.sha256(raw).hexdigest()

def audit_source(out):
    # Public metadata only. Never bypass authentication for file downloads.
    receipt = {"status":"HOLD_METADATA_UNVERIFIED"}
    try:
        dataset,digest = request_json(API,out/"dryad_dataset.json")
        receipt["dataset_metadata_sha256"] = digest
        identifier = str(dataset.get("identifier","")).lower()
        if DOI not in identifier:
            raise ValueError("Dataset DOI does not match")
        versions,digest = request_json(API+"/versions",out/"dryad_versions.json")
        receipt["versions_metadata_sha256"] = digest
        rows = versions.get("_embedded",{}).get("stash:versions",[])
        receipt["versions"] = rows
        if not rows:
            raise ValueError("No versions in documented embedded key")
        # Pin published v3 (metadata update 2026-04-23), identified in run 49087676443.
        candidates = [v for v in rows if v.get("versionNumber")==VERSION_NUMBER and v.get("_links",{}).get("self",{}).get("href","").endswith("/versions/"+str(VERSION_ID)) and v.get("visibility")=="public" and v.get("curationStatus")=="Published"]
        if len(candidates)!=1:
            receipt["status"]="HOLD_VERSION_REQUIRES_MANUAL_PIN"
            return receipt
        v = candidates[0]
        vid = v.get("versionNumber")  # human-readable number, NOT API ID
        href = v.get("_links",{}).get("self",{}).get("href","")
        import re
        m = re.fullmatch(r"(?:https://datadryad.org)?/api/v2/versions/(\d+)",href)
        if not m:
            raise ValueError("Version self-link missing or unexpected")
        files,digest = request_json("https://datadryad.org/api/v2/versions/"+m.group(1)+"/files?per_page=100",out/"dryad_files.json")
        receipt["files_metadata_sha256"] = digest
        records = files.get("_embedded",{}).get("stash:files",[])
        names = {Path(str(f.get("path",""))).name for f in records}
        receipt.update({"version_api_id":m.group(1),"version_number":vid,
                        "files":records,"missing_expected_files":sorted(EXPECTED-names)})
        receipt["status"] = "METADATA_ONLY_RAW_FILES_NOT_ACQUIRED" if EXPECTED <= names else "HOLD_FILE_SCHEMA"
        if EXPECTED <= names:
            # Official documented version download. Respect any 401/403.
            url = "https://datadryad.org/api/v2/versions/"+str(VERSION_ID)+"/download"
            req = Request(url, headers={"User-Agent":"gesui-source-audit/1.0","Accept":"application/zip"})
            try:
                with urlopen(req,timeout=60) as response:
                    payload=response.read(2_000_001)
                if len(payload)>2_000_000:
                    raise ValueError("Archive exceeds guard")
                with zipfile.ZipFile(io.BytesIO(payload)) as z:
                    found={Path(n).name for n in z.namelist() if not n.endswith("/")}
                    if not EXPECTED <= found:
                        raise ValueError("Downloaded archive missing expected files")
                    manifest=[]
                    for rec in records:
                        name=Path(str(rec.get("path",""))).name
                        matches=[n for n in z.namelist() if Path(n).name==name and not n.endswith("/")]
                        if len(matches)!=1:
                            raise ValueError("Nonunique file: "+name)
                        if z.getinfo(matches[0]).file_size>1_000_000:
                            raise ValueError("File exceeds guard")
                        b=z.read(matches[0])
                        if rec.get("size") is not None and int(rec["size"])!=len(b):
                            raise ValueError("Publisher size mismatch: "+name)
                        digest=rec.get("digest"); algorithm=str(rec.get("digestType","")).lower().replace("-","")
                        verified=bool(digest and algorithm in {"md5","sha1","sha256"})
                        if verified and hashlib.new(algorithm,b).hexdigest().lower()!=str(digest).lower():
                            raise ValueError("Publisher checksum mismatch: "+name)
                        manifest.append({"name":name,"size":len(b),"sha256":hashlib.sha256(b).hexdigest(),"publisher_digest_verified":verified})
                    (out/"source.zip").write_bytes(payload)
                    receipt.update({"status":"RAW_ARCHIVE_ACQUIRED_SCHEMA_ANALYSIS_PENDING","archive_sha256":hashlib.sha256(payload).hexdigest(),"local_files":manifest})
            except HTTPError as exc:
                receipt.update({"status":"HOLD_RAW_DOWNLOAD_HTTP_"+str(exc.code),"download_http_status":exc.code})
            except (URLError,TimeoutError,ValueError,zipfile.BadZipFile) as exc:
                receipt.update({"status":"HOLD_RAW_DOWNLOAD_OR_VALIDATION","download_error":str(exc)})
    except (URLError,TimeoutError,ValueError,KeyError,TypeError) as exc:
        receipt.update({"status":"HOLD_SOURCE_ACCESS_OR_SCHEMA","error":str(exc)})
    return receipt

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--metadata",action="store_true")
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    result=contrasts()
    assert abs(result["N_at_low_P_risk_difference"][24]-.2)<1e-12
    assert all(len(v)==1 for t in result["container_sensitivity"]["rows"].values() for v in t["conditional_if_reported_spread_is_SE"].values())
    assert abs(result["N_at_low_P_warm_minus_control_difference_in_differences"]-2/15)<1e-12
    if args.metadata:
        result["dryad_source"]=audit_source(args.out)
    (args.out/"published_table_contrasts.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    main()
