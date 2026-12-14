#!/usr/bin/env python3
"""Audit and describe adult compartments in the pinned L. tityrus cohort.

Keep the deposited source unchanged. Raw summaries retain implausible tuples;
a separately labelled sensitivity omits complete-phenotype adult rows with
predefined mass-balance flags. Elemental-composition flags do not select the
phenotype sample. All compared endpoints use the same adult individuals.

Paired maternal-family contrasts concern measured adult phenotypes conditional
on eclosion. A 50:50 female/male sensitivity uses families with both sexes in
both dose cells. No mass is imputed, no missing adult is assigned zero, and
no reproductive fitness, flight performance, or whole-cohort fat efficiency
is inferred. Nutritional-index IDs are never joined to this cohort.
"""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path
import platform
import zipfile

import numpy as np

from replay_lycaenid_conversion_20261213 import TITYRUS, absent, num, read_csv


TEMPERATURES = ("18", "25")
DOSES = ("Low N", "Medium N", "High N")
DOSE_CONTRASTS = (("Medium N", "Low N"), ("High N", "Medium N"), ("High N", "Low N"))
CORE = {
    "adult_fresh_mass": "Adult.mass_mg",
    "abdomen_fresh_mass": "Ab.fresh.mass_mg",
    "abdomen_dry_mass": "Ab.dry.mass_mg",
    "abdomen_fat_free_dry_mass": "Ab.dry.mass.fat.free_mg",
    "thorax_fresh_mass": "Th.fresh.mass_mg",
    "source_abdominal_fat_mass": "Fat.content_mg",
}
DERIVED = ("abdominal_fat_fraction_pct", "abdomen_fresh_share_pct", "thorax_fresh_share_pct")
METRICS = tuple(CORE) + DERIVED
ESTIMANDS = ("all_measured_adults", "female", "male", "sex_equal_within_family")
MG_TOLERANCE = 0.15
PCT_TOLERANCE = 0.02
EPS = 1e-9
B = 4999
SEED = 20261214


def q95(values):
    return [float(v) for v in np.quantile(values, (0.025, 0.975), method="linear")]


def source_identity(row):
    return {"id": row["Sample"], "family": row["Family"],
            "literal_temperature_group": row["Plant.temperature"], "dose": row["Plant.nitrogen"],
            "eclosion_recorded": not absent(row["Day.of.adult.eclosion"])}


def load_source(root):
    archive = root / "tityrus2021/source.zip"
    payloads = {}
    with zipfile.ZipFile(archive) as z:
        for filename in ("1_Butterfly_Species_performance.csv", "0_Read_me.docx"):
            matches = [n for n in z.namelist() if Path(n).name == filename]
            if len(matches) != 1:
                raise ValueError("Missing or ambiguous source member: " + filename)
            raw = z.read(matches[0])
            if hashlib.sha256(raw).hexdigest() != TITYRUS[filename]:
                raise ValueError("Source digest mismatch: " + filename)
            payloads[filename] = raw
    rows = read_csv(payloads["1_Butterfly_Species_performance.csv"])
    if len(rows) != 660 or len({r["Sample"] for r in rows}) != 660:
        raise ValueError("Expected 660 unique assigned source individuals")
    cells = Counter((r["Plant.temperature"], r["Plant.nitrogen"]) for r in rows)
    if set(cells) != {(t, d) for t in TEMPERATURES for d in DOSES} or set(cells.values()) != {110}:
        raise ValueError("Unexpected assigned treatment cells")
    return rows, {"archive_sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
                  "member_sha256": {n: TITYRUS[n] for n in payloads},
                  "dryad_doi": "10.5061/dryad.7m0cfxpvs", "dryad_version": 3,
                  "article_doi": "10.1002/ecs2.3891"}


def audit_and_prepare(rows):
    physical_flags = defaultdict(list)
    chemistry_flags = []
    chemistry_without_eclosion = []
    zero_fat_audit = []
    incomplete_adults = []
    recorded_fat_without_inputs = []
    fat_percentage_mismatches = []
    nonadult_mass_records = []
    core_adults = []
    def flag(code, row, values):
        physical_flags[code].append({**source_identity(row), "values": values})
    for row in rows:
        v = {name: num(row[column]) for name, column in CORE.items()}
        adult = not absent(row["Day.of.adult.eclosion"])
        for name, value in v.items():
            if value is not None and not adult:
                nonadult_mass_records.append({**source_identity(row), "field": CORE[name], "value": value})
            if value is not None and (value < 0 or (value == 0 and name != "source_abdominal_fat_mass")):
                flag("nonpositive_anatomical_mass_or_negative_fat", row, {name: value})
        whole, fresh, dry, fatfree, thorax, fat = [v[k] for k in CORE]
        if all(x is not None for x in (whole, fresh, thorax)) and fresh + thorax > whole + MG_TOLERANCE + EPS:
            flag("fresh_abdomen_plus_thorax_exceeds_whole", row, {"whole": whole, "abdomen": fresh, "thorax": thorax, "excess": fresh + thorax - whole})
        if all(x is not None for x in (fresh, dry)) and dry > fresh + MG_TOLERANCE + EPS:
            flag("dry_abdomen_exceeds_fresh", row, {"fresh": fresh, "dry": dry})
        if all(x is not None for x in (dry, fatfree)):
            if fatfree > dry + MG_TOLERANCE + EPS:
                flag("fat_free_dry_abdomen_exceeds_initial_dry", row, {"dry": dry, "fat_free": fatfree})
            if fat is not None and abs(fat - (dry - fatfree)) > MG_TOLERANCE + EPS:
                flag("recorded_fat_disagrees_with_dry_mass_loss", row, {"source_fat": fat, "dry_minus_fat_free": dry - fatfree})
        if fat is not None and (dry is None or fatfree is None):
            recorded_fat_without_inputs.append({**source_identity(row), "source_fat": fat, "dry": dry, "fat_free": fatfree})
        if fat == 0:
            status = ("missing_input_mass" if dry is None or fatfree is None else
                      "equal_recorded_input_masses" if abs(dry - fatfree) < EPS else "input_masses_disagree")
            zero_fat_audit.append({**source_identity(row), "status": status, "dry": dry, "fat_free": fatfree})
        fp = num(row["Fat.content.."])
        if fp is not None and dry is not None and dry > 0 and fat is not None:
            if abs(fp - 100.0 * fat / dry) > 0.0001 + EPS:
                fat_percentage_mismatches.append({**source_identity(row), "source_percent": fp, "computed_percent": 100.0 * fat / dry})
        nc, cc = num(row["Nitrogen.content.."]), num(row["Carbon.content.."])
        if nc is not None or cc is not None:
            if not adult:
                chemistry_without_eclosion.append({**source_identity(row), "nitrogen_percent": nc, "carbon_percent": cc})
            codes = []
            if nc is not None and (nc < 0 or nc > 100.0 + PCT_TOLERANCE):
                codes.append("nitrogen_outside_percent_range")
            if cc is not None and (cc < 0 or cc > 100.0 + PCT_TOLERANCE):
                codes.append("carbon_outside_percent_range")
            if nc is not None and cc is not None and nc + cc > 100.0 + PCT_TOLERANCE:
                codes.append("carbon_plus_nitrogen_exceeds_100_percent")
            if codes:
                chemistry_flags.append({**source_identity(row), "codes": codes, "nitrogen_percent": nc, "carbon_percent": cc})
        if adult:
            missing = [CORE[k] for k, value in v.items() if value is None]
            if missing:
                incomplete_adults.append({**source_identity(row), "missing_core_fields": missing})
            else:
                if row["Sexes"] not in {"F", "M"}:
                    raise ValueError("Complete adult phenotype has unknown sex")
                if min(whole, dry) <= 0:
                    raise ValueError("Cannot derive fractions with nonpositive denominator")
                prepared = {"id": row["Sample"], "family": row["Family"], "temp": row["Plant.temperature"],
                            "dose": row["Plant.nitrogen"], "sex": row["Sexes"], **v,
                            "abdominal_fat_fraction_pct": 100.0 * fat / dry,
                            "abdomen_fresh_share_pct": 100.0 * fresh / whole,
                            "thorax_fresh_share_pct": 100.0 * thorax / whole}
                core_adults.append(prepared)
    if nonadult_mass_records:
        raise ValueError("Mass-based adult phenotypes exist on a record without adult eclosion")
    flagged_ids = {r["id"] for records in physical_flags.values() for r in records}
    complete_ids = {r["id"] for r in core_adults}
    audited = [r for r in core_adults if r["id"] not in flagged_ids]
    if len(core_adults) != 515 or len(audited) != 503:
        raise ValueError("Pinned complete-case/physical-sensitivity sample changed")
    # Only mass/compartment flags enter this selection; chemistry is audit-only.
    physical_counts = {k: len(v) for k, v in physical_flags.items()}
    coverage = {}
    for name, column in CORE.items():
        values = [num(row[column]) for row in rows]
        observed = [v for v in values if v is not None]
        coverage[name] = {"source_field": column, "nonmissing": len(observed), "minimum": min(observed),
                          "maximum": max(observed), "zero_values": sum(v == 0 for v in observed)}
    result = {"source_rows": len(rows), "recorded_eclosions": sum(not absent(r["Day.of.adult.eclosion"]) for r in rows),
              "core_field_coverage": coverage, "core_complete_adults": len(core_adults),
              "incomplete_core_adults": incomplete_adults,
              "physical_rule": {"mass_tolerance_mg": MG_TOLERANCE,
                                "rationale": "Conservative 0.15 mg allowance for quantities deposited to 0.1 mg; fixed rules chosen without treatment-effect signs",
                                "rules": ["All anatomical masses positive; fat mass nonnegative", "Fresh abdomen + fresh thorax <= whole adult + tolerance",
                                          "Dry abdomen <= fresh abdomen + tolerance", "Fat-free dry abdomen <= initial dry abdomen + tolerance",
                                          "Recorded fat equals initial dry minus fat-free dry within tolerance"],
                                "status": "Joint tuple plausibility only; no offending field identified and no value corrected"},
              "physical_flags": dict(physical_flags), "physical_flag_counts": physical_counts,
              "physical_flagged_ids_all_source": sorted(flagged_ids, key=int),
              "physical_flagged_ids_in_complete_sample": sorted(flagged_ids & complete_ids, key=int),
              "logical_sensitivity_retained_adults": len(audited),
              "fat_zero_records": zero_fat_audit,
              "fat_zero_status_counts": dict(Counter(r["status"] for r in zero_fat_audit)),
              "fat_recorded_without_input_masses": recorded_fat_without_inputs,
              "fat_percentage_formula_mismatches": fat_percentage_mismatches,
              "chemistry_audit_only": {"percent_tolerance": PCT_TOLERANCE,
                                       "flagged_records": chemistry_flags,
                                       "flagged_all_records": len(chemistry_flags),
                                       "flagged_eclosed_records": sum(r["eclosion_recorded"] for r in chemistry_flags),
                                       "records_without_adult_eclosion": chemistry_without_eclosion,
                                       "status": "HOLD; impossible percentages, nonadult records and no thorax dry-mass field; chemistry does not filter compartment analysis"}}
    return {"raw_recorded_audit": core_adults, "logical_plausibility_sensitivity": audited}, result


def metric_vector(rows):
    if not rows:
        return None
    return np.mean([[r[m] for m in METRICS] for r in rows], axis=0)


def cells_summary(rows):
    output = {}
    for t in TEMPERATURES:
        for dose in DOSES:
            rr = [r for r in rows if r["temp"] == t and r["dose"] == dose]
            overall = metric_vector(rr)
            output[t + ":" + dose] = {
                "n_complete_phenotype_adults": len(rr), "sex_counts": dict(Counter(r["sex"] for r in rr)),
                "n_families": len({r["family"] for r in rr}),
                "individual_equal_means": dict(zip(METRICS, map(float, overall))),
                "sex_specific_individual_equal_means": {sex: dict(zip(METRICS, map(float, metric_vector([r for r in rr if r["sex"] == sex])))) for sex in ("F", "M")},
                "dry_mass_balance_max_abs_error_mg": max(abs(r["abdomen_dry_mass"] - r["abdomen_fat_free_dry_mass"] - r["source_abdominal_fat_mass"]) for r in rr)}
    return output


def paired_family(rows, temp, a, b, estimand, seed):
    by = defaultdict(list)
    for row in rows:
        if row["temp"] == temp and row["dose"] in (a, b):
            by[(row["dose"], row["family"])].append(row)
    candidate = sorted({f for d, f in by if d == a} & {f for d, f in by if d == b}, key=int)
    retained, values_a, values_b = [], [], []
    contributing_counts = []
    for family in candidate:
        left, right = by[(a, family)], by[(b, family)]
        if estimand in {"female", "male"}:
            sex = "F" if estimand == "female" else "M"
            left, right = [r for r in left if r["sex"] == sex], [r for r in right if r["sex"] == sex]
            if not left or not right:
                continue
            av, bv = metric_vector(left), metric_vector(right)
        elif estimand == "sex_equal_within_family":
            sex_cells = [[r for r in group if r["sex"] == sex] for group in (left, right) for sex in ("F", "M")]
            if any(not group for group in sex_cells):
                continue
            av = 0.5 * (metric_vector(sex_cells[0]) + metric_vector(sex_cells[1]))
            bv = 0.5 * (metric_vector(sex_cells[2]) + metric_vector(sex_cells[3]))
        elif estimand == "all_measured_adults":
            av, bv = metric_vector(left), metric_vector(right)
        else:
            raise ValueError("Unknown estimand")
        retained.append(family)
        values_a.append(av)
        values_b.append(bv)
        contributing_counts.append({"family": family, "dose_a_n": len(left), "dose_b_n": len(right)})
    if len(retained) < 5:
        return {"status": "HOLD_LT5_PAIRED_FAMILIES", "n_families": len(retained), "family_ids": retained}
    aa, bb = np.array(values_a), np.array(values_b)
    ma, mb = np.mean(aa, axis=0), np.mean(bb, axis=0)
    rng = np.random.default_rng(seed)
    indices = rng.integers(0, len(retained), size=(B, len(retained)))
    boot_a, boot_b = np.mean(aa[indices], axis=1), np.mean(bb[indices], axis=1)
    boot_delta = boot_a - boot_b
    endpoint = {}
    for j, metric in enumerate(METRICS):
        ratio = float(ma[j] / mb[j]) if mb[j] > 0 else None
        ratio_boot = boot_a[:, j] / boot_b[:, j] if np.all(boot_b[:, j] > 0) else None
        endpoint[metric] = {
            "dose_a_family_equal_mean": float(ma[j]), "dose_b_family_equal_mean": float(mb[j]),
            "paired_family_equal_difference": float(ma[j] - mb[j]),
            "difference_family_bootstrap_95": q95(boot_delta[:, j]),
            "difference_unit": "percentage_points" if metric in DERIVED else "mg",
            "ratio_of_family_equal_means": ratio,
            "ratio_family_bootstrap_95": q95(ratio_boot) if ratio_boot is not None else None,
            "relative_percent_change": 100.0 * (ratio - 1.0) if ratio is not None else None,
            "n_positive_family_differences": int(np.sum(aa[:, j] > bb[:, j] + EPS)),
            "n_negative_family_differences": int(np.sum(aa[:, j] < bb[:, j] - EPS))}
    idry, ifree, ifat = [METRICS.index(k) for k in ("abdomen_dry_mass", "abdomen_fat_free_dry_mass", "source_abdominal_fat_mass")]
    residual_a = aa[:, idry] - aa[:, ifree] - aa[:, ifat]
    residual_b = bb[:, idry] - bb[:, ifree] - bb[:, ifat]
    return {"status": "EXECUTED_CONDITIONAL_ADULT_FAMILY_CONTRAST", "n_families": len(retained),
            "family_ids": retained, "contributing_complete_adult_counts": contributing_counts,
            "sex_standardization": "Each maternal family contributes 50% female mean + 50% male mean, requiring both sexes in both doses" if estimand == "sex_equal_within_family" else estimand,
            "endpoints": endpoint,
            "matched_dry_mass_balance": {
                "dose_a_max_abs_family_residual_mg": float(np.max(np.abs(residual_a))),
                "dose_b_max_abs_family_residual_mg": float(np.max(np.abs(residual_b))),
                "difference_dry_minus_fat_free_minus_recorded_fat_mg": float(np.mean(residual_a) - np.mean(residual_b)),
                "note": "An algebraic check on the same endpoint rows and family weights, not independent physiological mediation. Raw source fails for ID169; no value is repaired."}}


def analyze_scenario(rows, scenario_index):
    comparisons = {}
    serial = 0
    for t in TEMPERATURES:
        for a, b in DOSE_CONTRASTS:
            key = t + ":" + a + "-" + b
            comparisons[key] = {}
            for estimand in ESTIMANDS:
                comparisons[key][estimand] = paired_family(rows, t, a, b, estimand, SEED + 1000 * scenario_index + serial)
                serial += 1
    return {"n_complete_adults": len(rows), "retained_ids": sorted((r["id"] for r in rows), key=int),
            "cell_summary": cells_summary(rows), "dose_comparisons": comparisons}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    source, provenance = load_source(args.root)
    samples, audit = audit_and_prepare(source)
    analyzed = {key: analyze_scenario(rows, j) for j, (key, rows) in enumerate(samples.items())}
    output = {
        "status": "EXECUTED_COMPARTMENT_SOURCE_AUDIT_AND_CONDITIONAL_SENSITIVITY",
        "analysis_date": "2026-12-14", "source": provenance,
        "specification_status": "Post-result exploratory follow-up; raw flags and matching policy specified before dose-effect fitting, not preregistered",
        "software": {"python": platform.python_version(), "numpy": np.__version__},
        "source_audit": audit,
        "endpoint_units": {m: "percent" if m in DERIVED else "source-recorded mg" for m in METRICS},
        "bootstrap": {"replicates": B, "base_seed": SEED, "unit": "Paired maternal family, jointly for all matched endpoints and both dose cells", "quantile_method": "linear 2.5th/97.5th percentiles", "scope": "Conditional on observed experimental plants, survivors and measured families; no plant/greenhouse-block resampling"},
        "estimands": {
            "all_measured_adults": "Within-family observed-adult means, then equal weight across families present in both dose cells",
            "female": "Within-family observed female means, equal weight over families with females in both dose cells",
            "male": "Within-family observed male means, equal weight over families with males in both dose cells",
            "sex_equal_within_family": "Within-family 50:50 female/male means, equal weight over families with both sexes in both dose cells"},
        "scenarios": analyzed,
        "boundary": [
            "The raw-recorded scenario retains implausible compartment tuples as an audit, not as validated physiological measurements. The separate logical-plausibility scenario does not identify which source field is erroneous.",
            "Six mass endpoints and derived fractions use identical complete-phenotype adult individuals. Five otherwise weighed adults plus the unweighed adult are outside that complete-core sample; no missing adult mass is replaced with zero.",
            "All endpoints concern measured survivors conditional on eclosion, not adult production per assigned larva, lifetime ingestion, population growth or reproductive fitness.",
            "Complete-core and logical-flag exclusions can change survivor composition. Raw and sensitivity results, sample sizes, and paired-family supports are all reported.",
            "Sex-specific and 50:50 analyses use smaller family subsets; sex standardization among adults cannot remove treatment-dependent survival selection.",
            "Source fat is abdominal dry-mass loss after extraction. Internally consistent zeros remain zero at recorded resolution; no generalized truncation rule, lipid absence, or negative-fat correction is inferred.",
            "Fat-free abdominal mass is not a direct measure of eggs, reproductive investment, protein, or muscle. Thorax fresh mass is not flight capacity or measured flight-muscle mass.",
            "Elemental percentages are audit-only: impossible values, records without adult eclosion and absence of matching thorax dry mass prevent elemental-output inference. These flags do not select mass-analysis rows.",
            "Literal plant-treatment groups 18/25 are retained; no temperature relabeling or causal temperature contrast. Family bootstrap cannot resolve host-plant or greenhouse replication limitations.",
            "All six dose contrasts are descriptive, without multiple-comparison confirmatory claims. The original paper already reports compartment effects and no main nitrogen effect on fat fraction; this is a source-audited reanalysis.",
            "No linkage to the separate nutritional-index table, formal cross-study meta-effect, legume-host generalization or wastewater causal effect is established."
        ]
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    digest = {}
    for scenario, result in analyzed.items():
        digest[scenario] = {"n_adults": result["n_complete_adults"], "mid_low": {}}
        for t in TEMPERATURES:
            key = t + ":Medium N-Low N"
            digest[scenario]["mid_low"][t] = {}
            for estimand in ("all_measured_adults", "sex_equal_within_family"):
                comp = result["dose_comparisons"][key][estimand]
                digest[scenario]["mid_low"][t][estimand] = {"n_families": comp["n_families"],
                    "endpoints": {m: {"difference": comp["endpoints"][m]["paired_family_equal_difference"],
                                       "bootstrap95": comp["endpoints"][m]["difference_family_bootstrap_95"]}
                                  for m in ("abdomen_dry_mass", "abdomen_fat_free_dry_mass", "source_abdominal_fat_mass", "abdominal_fat_fraction_pct", "thorax_fresh_mass")}}
    print("TITYRUS_ADULT_COMPARTMENTS", json.dumps({"status": output["status"], "out": str(args.out), "results": digest}, allow_nan=False))


if __name__ == "__main__":
    main()
