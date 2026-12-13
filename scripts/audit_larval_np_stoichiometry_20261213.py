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
from urllib.error import URLError

DOI = "10.5061/dryad.jsxksn0r1"
API = "https://datadryad.org/api/v2/datasets/" + quote("doi:" + DOI, safe="")
COUNTS = {21: {"np": 24, "Np": 26, "NP": 27},
          24: {"np": 23, "Np": 29, "NP": 28}}
DENOM = 30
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
        "published_surviving_counts": COUNTS, "assigned_per_cell": DENOM,
        "fertilizer_kg_ha_yr": {"np": [50,20], "Np": [300,20], "NP": [300,80]},
        "N_at_low_P_risk_difference": n, "P_at_high_N_risk_difference": p,
        "N_at_low_P_warm_minus_control_difference_in_differences": n[24]-n[21],
        "P_at_high_N_warm_minus_control_difference_in_differences": p[24]-p[21],
        "limitations": [
          "Published counts, not independent raw data replay.",
          "15 larvae shared a rearing container; no individual-level binomial tests.",
          "Two climate chambers, one per stated regime; no independent chamber replication established.",
          "No low-N/high-P cell; cannot identify full N x P factorial interaction.",
          "The methods and Table 1 disagree on the control night-temperature label; retain daytime labels.",
          "Larval survival is not adult eclosion or realized population growth."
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
        # Match the publisher's April 2026 release only when uniquely identifiable.
        candidates = [v for v in rows if str(v.get("publicationDate","")).startswith("2026-04-16")]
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
    assert abs(result["N_at_low_P_warm_minus_control_difference_in_differences"]-2/15)<1e-12
    if args.metadata:
        result["dryad_source"]=audit_source(args.out)
    (args.out/"published_table_contrasts.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    main()
