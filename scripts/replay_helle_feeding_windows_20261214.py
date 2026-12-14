#!/usr/bin/env python3
"""Post-result L. helle feeding-window sensitivity, fixed PANGAEA source hashes.

The only ordinal feeding visit observed for all 40 measured larvae is 9.
Compare that visit and every prelisted adjacent complete-record window. Never
resample repeated observations as independent larvae. Body-mass adjustment is
a descriptive conditional association; current mass is post-treatment.

Both source files label body mass in mg, but every matched growth-table value
is ten times its feeding-table value. Keep the feeding table's recorded scale;
do not derive cross-file growth rates or absolute conversion efficiency.
"""
import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import platform

import numpy as np

from replay_lycaenid_conversion_20261213 import HELLE, num, read_tab


GROUPS = ("C", "T1", "T2")
CONTRASTS = (("T1", "C"), ("T2", "T1"), ("T2", "C"))
WINDOWS = ((9,), (8, 9), (9, 10), (8, 9, 10))
SEED = 20261214
B = 4999
FOOD = "Food m [mg] (food intake)"
BODY = "Mass [mg] (caterpillar body mass)"
VISIT = "No (measurement)"


def percentile95(values):
    return [float(x) for x in np.quantile(values, (0.025, 0.975), method="linear")]


def integer(value, label):
    number = num(value)
    if number is None or int(number) != number:
        raise ValueError("Noninteger " + label)
    return int(number)


def load_and_audit(root):
    growth, feeding, cohort_rows = [read_tab(root, k) for k in (888417, 888418, 888420)]
    if tuple(map(len, (growth, feeding, cohort_rows))) != (531, 173, 42):
        raise ValueError("Unexpected pinned source row counts")
    cohort = {r["Sample ID"]: r for r in cohort_rows}
    if len(cohort) != 42 or set(r["Treat"] for r in cohort_rows) != set(GROUPS):
        raise ValueError("Invalid cohort IDs or treatment labels")
    growth_lookup = {}
    for row in growth:
        key = (row["Sample ID"], integer(row[VISIT], "growth visit"))
        if key in growth_lookup or key[0] not in cohort:
            raise ValueError("Duplicate or unmatched growth ID and visit")
        growth_lookup[key] = row
    per_id = defaultdict(dict)
    label_mapping = defaultdict(set)
    mass_ratios = []
    scaling_rows = []
    for row in feeding:
        i, visit = row["Sample ID"], integer(row[VISIT], "feeding visit")
        if i not in cohort or visit in per_id[i]:
            raise ValueError("Duplicate or unmatched feeding ID and visit")
        matched = growth_lookup.get((i, visit))
        if matched is None or matched["Treat"] != row["Treat"]:
            raise ValueError("Growth/feeding ordinal-visit label mismatch")
        if num(matched["l [mm]"]) != num(row["l [mm]"]):
            raise ValueError("Growth/feeding length mismatch")
        food, mass, growth_mass = num(row[FOOD]), num(row[BODY]), num(matched["Mass [mg]"])
        if food is None or food < 0 or any(v is None or v <= 0 for v in (mass, growth_mass)):
            raise ValueError("Missing/invalid food or nonpositive observed body mass")
        ratio = growth_mass / mass
        mass_ratios.append(ratio)
        scaling_rows.append({"id": i, "ordinal_visit": visit, "growth_mass_recorded": growth_mass,
                             "feeding_mass_recorded": mass, "growth_over_feeding": ratio})
        label_mapping[row["Treat"]].add(cohort[i]["Treat"])
        per_id[i][visit] = {"food": food, "body_mass": mass}
    if len(per_id) != 40 or any(len(s) != 1 for s in label_mapping.values()):
        raise ValueError("Feeding panel or treatment crosswalk mismatch")
    # An exact, pervasive source-scale discrepancy is recorded, not repaired.
    if any(not math.isclose(r, 10.0, rel_tol=1e-12, abs_tol=1e-12) for r in mass_ratios):
        raise ValueError("Source scaling pattern changed")
    crosswalk = {raw: next(iter(targets)) for raw, targets in label_mapping.items()}
    if crosswalk != {"Contr": "C", "Treat1": "T1", "Treat2": "T2"}:
        raise ValueError("Unexpected source crosswalk")
    common = sorted(set.intersection(*(set(v) for v in per_id.values())))
    if common != [9]:
        raise ValueError("Expected unique all-individual common ordinal visit 9")
    unavailable = []
    for i, row in cohort.items():
        if i not in per_id:
            unavailable.append({"id": i, "treatment": row["Treat"], "source_survival": num(row["Survival"])})
        elif num(row["Survival"]) != 1:
            raise ValueError("Feeding cohort survival description changed")
    # Compare observed maxima across source tables without assigning a corrected
    # mass unit. This is a source consistency audit, not an alternate endpoint.
    max_discordance = []
    for i in sorted(per_id, key=int):
        gm = [num(row["Mass [mg]"]) for (j, _), row in growth_lookup.items() if j == i]
        gm = [v for v in gm if v is not None]
        empirical_scaled_max = max(gm) / 10.0
        published_max = num(cohort[i]["Mass max [mg]"])
        if published_max is None or not math.isclose(empirical_scaled_max, published_max, abs_tol=1e-9):
            max_discordance.append({"id": i, "growth_max_divided_by_empirical_scale_10": empirical_scaled_max,
                                   "cohort_table_max_recorded": published_max})
    coverage = {}
    for group in GROUPS:
        ids = [i for i in per_id if cohort[i]["Treat"] == group]
        coverage[group] = {"assigned": sum(row["Treat"] == group for row in cohort_rows),
                           "measured_individuals": len(ids),
                           "rows": sum(len(per_id[i]) for i in ids),
                           "ordinal_visit_counts": dict(sorted(Counter(v for i in ids for v in per_id[i]).items()))}
    audit = {
        "source_sha256": {str(k): v for k, v in HELLE.items()},
        "source_dois": ["10.1594/PANGAEA." + str(k) for k in (888417, 888418, 888420)],
        "source_rows": [531, 173, 42], "feeding_individuals": 40,
        "all_measured_individuals_survived_to_pupation": True,
        "assigned_individuals_without_feeding_records": unavailable,
        "treatment_crosswalk": crosswalk, "coverage_by_treatment": coverage,
        "common_ordinal_visits_all_measured_individuals": common,
        "zero_intake_records_retained": [{"id": i, "ordinal_visit": v} for i, visits in per_id.items() for v, record in visits.items() if record["food"] == 0],
        "growth_feeding_matches_by_id_visit_treatment_length": len(feeding),
        "body_mass_scale_conflict": {
            "both_headers_claim_mg": True, "all_matched_growth_over_feeding": 10.0,
            "matching_rows": scaling_rows,
            "resolution": "HOLD_ABSOLUTE_SCALE; retain feeding-table values, no source repair or cross-file growth-rate calculation"},
        "cohort_maximum_discordance": max_discordance,
        "frass_unit_conflict": "PANGAEA labels Fecal pel [#]; article methods describe dried and weighed frass. No frass conversion or assimilation analysis here."
    }
    return cohort, per_id, audit


def raw_window(cohort, per_id, window):
    groups = {g: [] for g in GROUPS}
    retained, excluded = {}, {}
    for group in GROUPS:
        eligible = sorted((i for i in per_id if cohort[i]["Treat"] == group), key=int)
        retained[group] = [i for i in eligible if set(window) <= set(per_id[i])]
        excluded[group] = [i for i in eligible if i not in retained[group]]
        for i in retained[group]:
            means = {m: float(np.mean([per_id[i][v][m] for v in window])) for m in ("food", "body_mass")}
            groups[group].append({"id": i, **means})
    if any(len(v) < 3 for v in groups.values()):
        raise ValueError("Insufficient complete-window individual support")
    rng = np.random.default_rng(SEED + sum(window) + len(window) * 100)
    bootstrap_means = {}
    summary = {}
    for group, rows in groups.items():
        values = np.array([[r[m] for m in ("food", "body_mass")] for r in rows])
        sampled_indices = rng.integers(0, len(rows), size=(B, len(rows)))
        bootstrap_means[group] = np.mean(values[sampled_indices], axis=1)
        summary[group] = {"n_individuals": len(rows), "n_records": len(rows) * len(window),
                          "mean_food_per_record_recorded_mg": float(np.mean(values[:, 0])),
                          "mean_body_mass_recorded_mg": float(np.mean(values[:, 1]))}
    contrasts = {}
    for a, b in CONTRASTS:
        estimates = {}
        for j, metric in enumerate(("food", "body_mass")):
            av, bv = np.mean([r[metric] for r in groups[a]]), np.mean([r[metric] for r in groups[b]])
            ba, bb = bootstrap_means[a][:, j], bootstrap_means[b][:, j]
            estimates[metric] = {
                "arithmetic_mean_difference": float(av - bv),
                "difference_individual_bootstrap_95": percentile95(ba - bb),
                "arithmetic_mean_ratio": float(av / bv),
                "ratio_individual_bootstrap_95": percentile95(ba / bb),
                "percent_change": float(100.0 * (av / bv - 1.0)),
                "percent_change_individual_bootstrap_95": percentile95(100.0 * (ba / bb - 1.0))}
        contrasts[a + "-" + b] = estimates
    return {"ordinal_visits": list(window), "summary": summary,
            "retained_ids": retained, "excluded_measured_ids": excluded,
            "contrasts": contrasts,
            "estimand": "Arithmetic mean of each retained individual's mean over the same listed ordinal visits; observed feeding survivors only",
            "support": "Complete-record window; exclusions are not treated as zero intake; no lifetime-intake estimate"}, groups


def mass_adjustment(groups):
    # This model concerns conditional geometric means, not the arithmetic-mean
    # ratio used above. There is no causal direct-effect or mediation estimand.
    rows = [(g, r) for g in GROUPS for r in groups[g]]
    if any(r["food"] <= 0 for _, r in rows):
        raise ValueError("The prespecified common-visit log model requires positive observed intake")
    log_mass_reference = float(np.mean([math.log(r["body_mass"]) for _, r in rows]))
    design = np.array([[1.0, math.log(r["body_mass"]) - log_mass_reference,
                        float(g == "T1"), float(g == "T2")] for g, r in rows])
    outcome = np.array([math.log(r["food"]) for _, r in rows])
    fit, _, rank, _ = np.linalg.lstsq(design, outcome, rcond=None)
    if rank != 4:
        raise ValueError("Rank-deficient body-mass sensitivity")
    fitted = design @ fit
    group_indices = {g: np.array([j for j, (t, _) in enumerate(rows) if t == g]) for g in GROUPS}
    rng = np.random.default_rng(SEED + 999)
    boot = []
    for _ in range(B):
        index = np.concatenate([rng.choice(ix, size=len(ix), replace=True) for ix in group_indices.values()])
        beta, _, brank, _ = np.linalg.lstsq(design[index], outcome[index], rcond=None)
        if brank != 4:
            raise ValueError("Rank-deficient individual bootstrap replicate")
        boot.append(beta)
    boot = np.array(boot)
    vectors = {"T1-C": np.array([0., 0., 1., 0.]),
               "T2-T1": np.array([0., 0., -1., 1.]),
               "T2-C": np.array([0., 0., 0., 1.])}
    contrasts = {}
    for label, vector in vectors.items():
        estimate = float(fit @ vector)
        samples = boot @ vector
        contrasts[label] = {"log_conditional_geometric_mean_ratio": estimate,
                            "log_ratio_individual_bootstrap_95": percentile95(samples),
                            "conditional_geometric_mean_ratio": math.exp(estimate),
                            "ratio_individual_bootstrap_95": percentile95(np.exp(samples)),
                            "percent_change": 100.0 * math.expm1(estimate),
                            "percent_change_individual_bootstrap_95": percentile95(100.0 * np.expm1(samples))}
    ranges = {g: [min(r["body_mass"] for r in groups[g]), max(r["body_mass"] for r in groups[g])] for g in GROUPS}
    overlap = [max(v[0] for v in ranges.values()), min(v[1] for v in ranges.values())]
    if overlap[1] <= overlap[0]:
        raise ValueError("No cross-treatment recorded body-mass overlap")
    return {"formula": "log(recorded food intake) ~ treatment + log(recorded current body mass)",
            "observation": "One record at ordinal visit 9 for each of 40 observed feeding individuals",
            "n": len(rows), "design_rank": int(rank),
            "coefficients": {k: float(v) for k, v in zip(("intercept_at_center", "log_body_mass", "T1_vs_C", "T2_vs_C"), fit)},
            "log_body_mass_slope_individual_bootstrap_95": percentile95(boot[:, 1]),
            "descriptive_R_squared": float(1.0 - np.sum((outcome - fitted) ** 2) / np.sum((outcome - np.mean(outcome)) ** 2)),
            "log_body_mass_center": log_mass_reference,
            "body_mass_ranges_recorded_scale": ranges,
            "common_body_mass_range_recorded_scale": overlap,
            "contrasts": contrasts,
            "boundary": ["Current mass is a post-treatment variable; conditional coefficients do not identify direct effects or mediation.",
                         "An additive common log-body-mass slope is a modeling assumption; conditional contrasts are geometric, unlike the raw arithmetic ratios.",
                         "Shared plant trays and unknown plant-source/family blocks are not represented by individual resampling.",
                         "A common multiplicative mass scale affects the intercept, not these dimensionless treatment contrasts."]}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    cohort, per_id, audit = load_and_audit(args.root)
    windows = {}
    primary_groups = None
    for window in WINDOWS:
        label = "visit_" + "_".join(map(str, window))
        result, groups = raw_window(cohort, per_id, window)
        windows[label] = result
        if window == (9,):
            primary_groups = groups
    output = {
        "status": "EXECUTED_OBSERVED_COMMON_VISIT_SENSITIVITY",
        "analysis_date": "2026-12-14",
        "specification_status": "Post-result exploratory follow-up, not preregistered",
        "software": {"python": platform.python_version(), "numpy": np.__version__},
        "bootstrap": {"replicates": B, "base_seed": SEED, "unit": "Individual within treatment; window records remain together", "quantiles": "numpy linear 2.5th/97.5th percentiles"},
        "source_audit": audit,
        "window_rule": "Main window is the unique ordinal visit common to every measured larva, selected by coverage rather than response. All three fixed neighboring complete-record windows are reported.",
        "windows": windows,
        "visit_9_body_mass_conditional_sensitivity": mass_adjustment(primary_groups),
        "boundary": [
            "Only 40 larvae with feeding records are represented; two assigned larvae that did not reach pupation have no feeding records and are not assigned zero consumption.",
            "Ordinal measurement numbers align across source tables; they are not converted to exact ages. The article describes measurements every three days.",
            "Food intake is the source recorded fresh-leaf estimate; neither cumulative lifetime intake nor assimilated dry mass.",
            "Body mass and frass have unresolved source metadata conflicts; no corrected absolute mass, per-mass physiological rate, or ECI/ECD is inferred.",
            "The treatment used NPK fertilizer on shared host-plant trays; these conditional individual summaries cannot isolate pure nitrogen effects or independent plant-tray replication.",
            "Bootstrap intervals summarize observed individual variation conditional on this experiment and do not account for plant tray or unavailable family blocks.",
            "A size-adjusted association is not an explanation of the treatment's causal pathway; current body mass is itself affected by treatment and development.",
            "Prior-art reanalysis, not a new independent experimental replication, pooled meta-effect, host-family comparison, or wastewater causal test."
        ]
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    print("HELLE_FEEDING_WINDOWS", json.dumps({
        "status": output["status"], "output": str(args.out),
        "primary_summary": windows["visit_9"]["summary"],
        "primary_food_contrasts": {k: v["food"] for k, v in windows["visit_9"]["contrasts"].items()},
        "body_mass_conditional_contrasts": output["visit_9_body_mass_conditional_sensitivity"]["contrasts"],
        "cohort_maximum_discordance": audit["cohort_maximum_discordance"]}, allow_nan=False))


if __name__ == "__main__":
    main()
