#!/usr/bin/env python3
"""Audit recorded nutrition identities and dose contrasts without repairing data.

The literal ID overlap with the main cohort is a failed linkage audit, not a
biological join. All nutrition calculations use this table alone. Candidate
scales are numerical consistency checks, not verified source units. Sensitivity
exclusions were chosen from the earlier >5% identity audit, before this replay.
No dry-mass efficiency, causal mediation, or whole-cohort efficiency is inferred.
"""
import argparse
import hashlib
import json
import math
import random
import statistics as st
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

from replay_lycaenid_conversion_20261213 import TITYRUS, read_csv, absent

BOOTSTRAPS = 4999
SEED = 20261214
THRESHOLD = 0.05
DOSES = ("low", "mid", "high")
METRICS = ("GrowthIncr", "CON", "ApproxDigest", "ECD", "ECI", "DGR", "DCON")
DOSE_MAP = {"low": "Low N", "mid": "Medium N", "high": "High N"}


def q95(values):
    values = sorted(values)
    return [values[int(.025 * (len(values)-1))], values[int(.975 * (len(values)-1))]]


def load_source(root):
    raw = {}
    with zipfile.ZipFile(root / "tityrus2021/source.zip") as archive:
        for name in ("1_Butterfly_Species_performance.csv", "2_Butterfly_nutritional_indices.csv"):
            names = [n for n in archive.namelist() if Path(n).name == name]
            if len(names) != 1:
                raise ValueError("Missing or duplicate source member " + name)
            data = archive.read(names[0])
            if hashlib.sha256(data).hexdigest() != TITYRUS[name]:
                raise ValueError("Source SHA256 mismatch " + name)
            raw[name] = read_csv(data)
    cohort = raw["1_Butterfly_Species_performance.csv"]
    nutrition = raw["2_Butterfly_nutritional_indices.csv"]
    if len(cohort) != 660 or len(nutrition) != 60:
        raise ValueError("Unexpected source row counts")
    if len({r["Sample"] for r in cohort}) != 660 or len({r["Larvae.sample.number"] for r in nutrition}) != 60:
        raise ValueError("Duplicate literal ID")
    normalized = []
    for row in nutrition:
        v = {"id": row["Larvae.sample.number"], "temp": row["Plant.temperature"],
             "dose": row["Plant.nitrogen"], "sex": row["Sexes"].strip().lower(),
             **{k: float(row[k]) for k in METRICS}}
        if any(not math.isfinite(v[k]) or v[k] <= 0 for k in METRICS):
            raise ValueError("Nonpositive/nonfinite nutrition measurement")
        if v["sex"] not in {"m", "f"} or not 0 < v["ApproxDigest"] <= 1:
            raise ValueError("Invalid sex/digestibility value")
        normalized.append(v)
    return cohort, normalized


def identity_audit(rows):
    result = []
    for r in rows:
        gi, con, ad, eci, ecd, dgr, dcon = [r[k] for k in ("GrowthIncr", "CON", "ApproxDigest", "ECI", "ECD", "DGR", "DCON")]
        # 0.1 and 1000 are candidate empirical scales, never source corrections.
        eci_scale = eci * con / gi
        ecd_scale = ecd * con * ad / gi
        daily_scale = dcon * gi / (dgr * con)
        errors = {"ECI": eci_scale / .1 - 1,
                  "ECD": ecd_scale / .1 - 1,
                  "daily_consumption": daily_scale / 1000 - 1}
        result.append({"id": r["id"], "cell": [r["temp"], r["dose"]],
                       "ECI_CON_over_GI": eci_scale,
                       "ECD_CON_AD_over_GI": ecd_scale,
                       "DCON_GI_over_DGR_CON": daily_scale,
                       "duration_from_GI_over_DGR": gi / dgr,
                       "duration_candidate_from_1000CON_over_DCON": 1000 * con / dcon,
                       "relative_errors": errors,
                       "flags_gt_5pct": [k for k, v in errors.items() if abs(v) > THRESHOLD]})
    return result


def failed_linkage_audit(cohort, nutrition):
    lookup = {r["Sample"]: r for r in cohort}
    counts = Counter()
    discordances = []
    for r in nutrition:
        match = lookup.get(r["id"])
        if match is None:
            counts["literal_id_absent"] += 1
            discordances.append({"id": r["id"], "reason": "literal_id_absent"})
            continue
        counts["literal_id_match"] += 1
        same_cell = ((r["temp"], DOSE_MAP[r["dose"]]) ==
                     (match["Plant.temperature"], match["Plant.nitrogen"]))
        counts["treatment_match" if same_cell else "treatment_mismatch"] += 1
        source_sex = match["Sexes"].strip().lower()
        category = ("cohort_sex_missing" if absent(source_sex) else
                    "sex_agreement" if r["sex"] == source_sex else "observed_sex_disagreement")
        counts[category] += 1
        if category != "sex_agreement" or not same_cell:
            discordances.append({"id": r["id"], "nutrition_sex": r["sex"],
                                 "cohort_literal_sex": source_sex, "same_literal_treatment": same_cell,
                                 "reason": category})
    return {"status": "HOLD_BIOLOGICAL_INDIVIDUAL_LINKAGE", "counts": dict(counts),
            "discordances": discordances,
            "permitted_use": "Literal ID/treatment/sex consistency only; no cohort outcomes or family attached to nutrition rows.",
            "article_subset_description": "Initially 12 larvae per treatment; a separately added cohort is not established."}


def moments(rows, equal_sex=False):
    if equal_sex:
        groups = [[r for r in rows if r["sex"] == sex] for sex in ("m", "f")]
        if any(not g for g in groups):
            raise ValueError("Equal-sex sensitivity lacks support")
        mean = lambda k: sum(sum(r[k] for r in g) / len(g) for g in groups) / 2
        individual_ratio = sum(sum(r["GrowthIncr"] / r["CON"] for r in g) / len(g) for g in groups) / 2
    else:
        mean = lambda k: sum(r[k] for r in rows) / len(rows)
        individual_ratio = sum(r["GrowthIncr"] / r["CON"] for r in rows) / len(rows)
    gain, intake = mean("GrowthIncr"), mean("CON")
    return {"gain": gain, "intake": intake, "ratio_of_means": gain / intake,
            "mean_individual_ratio": individual_ratio}


def contrast(a, b, equal_sex=False):
    ma, mb = moments(a, equal_sex), moments(b, equal_sex)
    logrr = {k: math.log(ma[k] / mb[k]) for k in ma}
    if abs(logrr["gain"]-logrr["intake"]-logrr["ratio_of_means"]) > 1e-12:
        raise AssertionError("Arithmetic decomposition failed")
    return logrr


def replay_contrast(a, b, equal_sex=False):
    point = contrast(a, b, equal_sex)
    rng = random.Random(SEED)
    estimates = {k: [] for k in point}
    def sample(rows):
        if not equal_sex:
            return rng.choices(rows, k=len(rows))
        out = []
        for sex in ("m", "f"):
            block = [r for r in rows if r["sex"] == sex]
            out.extend(rng.choices(block, k=len(block)))
        return out
    for _ in range(BOOTSTRAPS):
        values = contrast(sample(a), sample(b), equal_sex)
        for k, v in values.items():
            estimates[k].append(v)
    loo = []
    for side, group in (("a", a), ("b", b)):
        for i, row in enumerate(group):
            trimmed = group[:i] + group[i+1:]
            if equal_sex and {r["sex"] for r in trimmed} != {"m", "f"}:
                continue
            values = contrast(trimmed, b, equal_sex) if side == "a" else contrast(a, trimmed, equal_sex)
            loo.append({"omitted_id": row["id"], "ratio_of_means_pct": 100 * math.expm1(values["ratio_of_means"])})
    return {"n": [len(a), len(b)],
            "sex_counts": [dict(Counter(r["sex"] for r in rows)) for rows in (a, b)],
            "means": [moments(a, equal_sex), moments(b, equal_sex)],
            "logRR": point,
            "percent_change": {k: 100 * math.expm1(v) for k, v in point.items()},
            "conditional_individual_bootstrap_95_pct": {k: [100*math.expm1(v) for v in q95(vals)] for k, vals in estimates.items()},
            "leave_one_record_out_ratio_pct_range": [min(x["ratio_of_means_pct"] for x in loo), max(x["ratio_of_means_pct"] for x in loo)],
            "leave_one_record_out_note": "Finite observed sensitivity range, not confidence interval.",
            "bootstrap_basis": "Independent recorded rows; sex-stratified only for equal-sex sensitivity; not family/plant-level uncertainty."}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    cohort, nutrition = load_source(args.root)
    identities = identity_audit(nutrition)
    by_id = {r["id"]: r for r in identities}
    policies = {"all_recorded_rows": lambda r: True,
                "exclude_ECI_identity_gt5pct": lambda r: "ECI" not in by_id[r["id"]]["flags_gt_5pct"],
                "exclude_any_index_identity_gt5pct": lambda r: not by_id[r["id"]]["flags_gt_5pct"]}
    scenarios = {}
    expected = {(t, d) for t in ("18", "25") for d in DOSES}
    for name, keep in policies.items():
        selected = [r for r in nutrition if keep(r)]
        cells = defaultdict(list)
        for r in selected:
            cells[(r["temp"], r["dose"])].append(r)
        if set(cells) != expected or min(map(len, cells.values())) < 3:
            raise ValueError("Unexpected sensitivity support")
        contrasts = {}
        for temp in ("18", "25"):
            for higher, lower in (("mid", "low"), ("high", "mid"), ("high", "low")):
                a, b = cells[(temp, higher)], cells[(temp, lower)]
                contrasts[f"{temp}:{higher}-{lower}"] = {
                    "record_equal": replay_contrast(a, b),
                    "equal_sex_source_labels": replay_contrast(a, b, equal_sex=True)}
        scenarios[name] = {"excluded_ids": sorted(r["id"] for r in nutrition if not keep(r)),
                           "n": len(selected), "contrasts": contrasts}
    result = {"status": "EXECUTED_FIXED_SOURCE_IDENTITY_AND_SENSITIVITY_AUDIT",
              "source": {"doi": "10.5061/dryad.7m0cfxpvs", "version": 3,
                         "member_sha256": {k: v for k, v in TITYRUS.items() if k in ("1_Butterfly_Species_performance.csv", "2_Butterfly_nutritional_indices.csv")}},
              "bootstrap_replicates": BOOTSTRAPS, "seed": SEED, "flag_relative_threshold": THRESHOLD,
              "literal_linkage": failed_linkage_audit(cohort, nutrition),
              "identity_summary": {"n": len(identities),
                                   "median_ECI_scale": st.median(r["ECI_CON_over_GI"] for r in identities),
                                   "median_ECD_scale": st.median(r["ECD_CON_AD_over_GI"] for r in identities),
                                   "median_daily_scale": st.median(r["DCON_GI_over_DGR_CON"] for r in identities),
                                   "maximum_daily_relative_discrepancy": max(abs(r["relative_errors"]["daily_consumption"]) for r in identities),
                                   "flags": {k: [r["id"] for r in identities if k in r["flags_gt_5pct"]] for k in ("ECI", "ECD", "daily_consumption")}},
              "row_identity_audit": identities, "sensitivity": scenarios,
              "interpretation_limits": [
                  "Source CON unit says mg, candidate scales suggest a 1000-fold difference relative to GI and DCON. No value or source unit is repaired.",
                  "Paper and README reverse ECI/ECD denominator definitions; observed identities are not a new absolute efficiency measurement.",
                  "The paper bases all nutritional indices on fresh-equivalent masses, not common dry masses.",
                  "Identity-flag exclusions are sensitivity scenarios, not proof other columns in those rows are invalid; no anomaly is silently dropped.",
                  "Equal-sex sensitivity uses only the nutrition table's own labels. Small sex cells remain; initial-instar mass is unavailable.",
                  "Intervals describe conditional row-resampling uncertainty; family and plant dependence cannot be estimated from this table.",
                  "Literal temperature groups 18 and 25 are retained; the paper labels plant regimes 18/20. No temperature contrast or relabeling.",
                  "Mid-dose conversion pattern was discussed by original authors; this is a reproducibility and robustness analysis, not an independent experiment.",
                  "Arithmetic gain/intake decomposition cannot identify causal mediation or whole-cohort conversion."]}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    console = {"status": result["status"], "literal_linkage": result["literal_linkage"]["counts"],
               "identity_summary": result["identity_summary"],
               "ratio_sensitivity": {name: {k: {basis: r[basis]["percent_change"]["ratio_of_means"] for basis in r}
                                             for k, r in v["contrasts"].items()} for name, v in scenarios.items()}}
    print("TITYRUS_NUTRITION_AUDIT", json.dumps(console))


if __name__ == "__main__":
    main()
