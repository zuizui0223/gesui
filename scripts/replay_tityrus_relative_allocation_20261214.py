#!/usr/bin/env python3
"""Fresh adult proportions and conditional allometry in pinned L. tityrus data.

This new panel requires only positive fresh whole/abdomen/thorax measurements,
eclosion and known sex. Dry, extracted-fat and chemical measurements do not
select the sample. Keep raw recorded tuples, and separately omit fresh parts
whose sum exceeds whole mass by >0.15 mg. No numerical source correction.

Sex-specific adjacent-dose contrasts are primary; pooled panels and high-low
contrasts are descriptive secondary results. A direct female-minus-male
contrast uses the same families with both sexes in both doses. Conditional
allometric models use abdomen, never whole-body mass, as the size covariate.
Current compartment size is post-treatment; neither ratios nor size-adjusted
coefficients identify causal allocation, flight or reproductive performance.
"""
import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import platform

import numpy as np

from replay_lycaenid_conversion_20261213 import absent, num
from replay_tityrus_adult_compartments_20261214 import load_source, audit_and_prepare


TEMPS = ("18", "25")
DOSES = ("Low N", "Medium N", "High N")
CONTRASTS = (("Medium N", "Low N"), ("High N", "Medium N"), ("High N", "Low N"))
SEX_PANELS = ("F", "M", "pooled")
METRICS = ("log_thorax_abdomen_ratio", "thorax_share_of_thorax_plus_abdomen_pct",
           "thorax_share_of_whole_pct", "abdomen_share_of_whole_pct")
MASS_TOLERANCE = 0.15
EPS = 1e-9
B = 4999
SEED = 20261214


def q95(values):
    return [float(x) for x in np.quantile(values, (0.025, 0.975), method="linear")]


def make_panels(source_rows):
    _, old_audit = audit_and_prepare(source_rows)
    previous_fresh_flags = {r["id"] for r in old_audit["physical_flags"]["fresh_abdomen_plus_thorax_exceeds_whole"]}
    prepared, unavailable, fresh_flags, source_ratio_mismatches = [], [], [], []
    for row in source_rows:
        if absent(row["Day.of.adult.eclosion"]):
            continue
        whole, abdomen, thorax = [num(row[k]) for k in ("Adult.mass_mg", "Ab.fresh.mass_mg", "Th.fresh.mass_mg")]
        if any(v is None for v in (whole, abdomen, thorax)) or row["Sexes"] not in ("F", "M"):
            unavailable.append({"id": row["Sample"], "family": row["Family"], "temp": row["Plant.temperature"],
                                "dose": row["Plant.nitrogen"], "sex": row["Sexes"],
                                "whole": whole, "abdomen": abdomen, "thorax": thorax})
            continue
        if min(whole, abdomen, thorax) <= 0:
            raise ValueError("Nonpositive fresh phenotype; source panel must be re-audited")
        if abdomen + thorax > whole + MASS_TOLERANCE + EPS:
            fresh_flags.append({"id": row["Sample"], "family": row["Family"], "temp": row["Plant.temperature"],
                                "dose": row["Plant.nitrogen"], "sex": row["Sexes"],
                                "whole": whole, "abdomen": abdomen, "thorax": thorax,
                                "parts_minus_whole_mg": abdomen + thorax - whole})
        ratio = num(row["Th.Ab"])
        if ratio is None or abs(ratio - thorax / abdomen) > 0.0001 + EPS:
            source_ratio_mismatches.append({"id": row["Sample"], "source_ratio": ratio, "computed_ratio": thorax / abdomen})
        share = thorax / (thorax + abdomen)
        logratio = math.log(thorax) - math.log(abdomen)
        if not math.isclose(math.log(share / (1.0 - share)), logratio, abs_tol=1e-12):
            raise ValueError("Ratio and two-part-share identity failed")
        prepared.append({"id": row["Sample"], "family": row["Family"], "temp": row["Plant.temperature"],
                         "dose": row["Plant.nitrogen"], "sex": row["Sexes"],
                         "whole": whole, "abdomen": abdomen, "thorax": thorax,
                         "log_thorax_abdomen_ratio": logratio,
                         "thorax_share_of_thorax_plus_abdomen_pct": 100.0 * share,
                         "thorax_share_of_whole_pct": 100.0 * thorax / whole,
                         "abdomen_share_of_whole_pct": 100.0 * abdomen / whole})
    ids = {r["id"] for r in fresh_flags}
    if ids != previous_fresh_flags or len(prepared) != 520 or len(ids) != 10:
        raise ValueError("Fresh-panel counts or flags do not reproduce the pinned audit")
    logical = [r for r in prepared if r["id"] not in ids]
    if len(logical) != 510:
        raise ValueError("Unexpected logical fresh-only sample")
    ignored_flag_ids = {r["id"] for code, flags in old_audit["physical_flags"].items()
                        if code != "fresh_abdomen_plus_thorax_exceeds_whole" for r in flags}
    audit = {"assigned_individuals": len(source_rows),
             "recorded_eclosions": old_audit["recorded_eclosions"],
             "fresh_only_positive_complete_adults": len(prepared),
             "fresh_only_logical_sensitivity_adults": len(logical),
             "eclosed_records_without_fresh_panel": unavailable,
             "fresh_sum_flag_tolerance_mg": MASS_TOLERANCE,
             "fresh_sum_flags": fresh_flags,
             "fresh_sum_flagged_ids": sorted(ids, key=int),
             "source_Th_Ab_formula_mismatches": source_ratio_mismatches,
             "previous_six_mass_endpoint_complete_counts": {"raw": old_audit["core_complete_adults"], "logical": old_audit["logical_sensitivity_retained_adults"]},
             "previous_physical_flag_counts": old_audit["physical_flag_counts"],
             "dry_or_fat_flagged_ids_not_used_to_select_this_panel": sorted(ignored_flag_ids, key=int),
             "chemistry_flags_audit_only": {"all_records": old_audit["chemistry_audit_only"]["flagged_all_records"],
                                             "eclosed_records": old_audit["chemistry_audit_only"]["flagged_eclosed_records"]},
             "selection_note": "This fresh-only 520/510 panel differs deliberately from the older six-mass 515/503 panel. Dry, fat and chemistry fields never select these relative-allocation observations.",
             "source_status": "Raw tuples retained as an audit; fresh-sum flags identify inconsistent tuples without identifying the erroneous column or validating the remaining tuples"}
    return {"raw_recorded_audit": prepared, "logical_plausibility_sensitivity": logical}, audit


def vec(rows):
    return np.mean([[r[m] for m in METRICS] for r in rows], axis=0)


def primary_kind(a, b):
    return "secondary_high_low" if (a, b) == ("High N", "Low N") else "primary_adjacent_dose"


def relative_family_contrast(rows, temp, a, b, sex, seed):
    by = defaultdict(list)
    for r in rows:
        if r["temp"] == temp and r["dose"] in (a, b) and (sex == "pooled" or r["sex"] == sex):
            by[(r["family"], r["dose"])].append(r)
    families = sorted({f for f, d in by if d == a} & {f for f, d in by if d == b}, key=int)
    if len(families) < 5:
        return {"status": "HOLD_LT5_PAIRED_FAMILIES", "n_families": len(families), "family_ids": families}
    av = np.array([vec(by[(f, a)]) for f in families])
    bv = np.array([vec(by[(f, b)]) for f in families])
    delta = av - bv
    rng = np.random.default_rng(seed)
    sample = rng.integers(0, len(families), size=(B, len(families)))
    boots = np.mean(delta[sample], axis=1)
    ma, mb, md = np.mean(av, axis=0), np.mean(bv, axis=0), np.mean(delta, axis=0)
    endpoints = {}
    for j, m in enumerate(METRICS):
        value = {"dose_a_family_equal_mean": float(ma[j]), "dose_b_family_equal_mean": float(mb[j]),
                 "paired_family_equal_difference": float(md[j]),
                 "difference_family_bootstrap_95": q95(boots[:, j]),
                 "difference_unit": "natural_log_units" if j == 0 else "percentage_points"}
        if j == 0:
            value.update(ratio_of_family_weighted_geometric_Th_Ab_ratios=float(math.exp(md[j])),
                         geometric_ratio_family_bootstrap_95=q95(np.exp(boots[:, j])),
                         geometric_ratio_relative_percent_change=float(100.0 * math.expm1(md[j])))
        endpoints[m] = value
    return {"status": "EXECUTED_PAIRED_FAMILY_RATIO_CONTRAST", "contrast_role": primary_kind(a, b),
            "panel_role": "descriptive_pooled" if sex == "pooled" else "primary_sex_specific",
            "n_families": len(families), "family_ids": families,
            "n_individuals_dose_a": sum(len(by[(f, a)]) for f in families),
            "n_individuals_dose_b": sum(len(by[(f, b)]) for f in families),
            "endpoints": endpoints,
            "estimand": "Mean of paired family differences of within-family adult endpoint means; all endpoints use the same individuals and same family bootstrap draws"}


def direct_sex_contrast(rows, temp, a, b, seed):
    by = defaultdict(list)
    for r in rows:
        if r["temp"] == temp and r["dose"] in (a, b):
            by[(r["family"], r["dose"], r["sex"])].append(r)
    families = sorted({r["family"] for r in rows if r["temp"] == temp}, key=int)
    families = [f for f in families if all((f, d, s) in by for d in (a, b) for s in ("F", "M"))]
    if len(families) < 5:
        return {"status": "HOLD_LT5_MATCHED_FAMILIES", "n_families": len(families), "family_ids": families}
    deltas = np.array([[float(np.mean([r[METRICS[0]] for r in by[(f, a, s)]])) -
                        float(np.mean([r[METRICS[0]] for r in by[(f, b, s)]])) for s in ("F", "M")] for f in families])
    rng = np.random.default_rng(seed)
    ix = rng.integers(0, len(families), size=(B, len(families)))
    boot_sexes = np.mean(deltas[ix], axis=1)
    boot = boot_sexes[:, 0] - boot_sexes[:, 1]
    means = np.mean(deltas, axis=0)
    estimate = float(means[0] - means[1])
    return {"status": "EXECUTED_DIRECT_MATCHED_FAMILY_SEX_DIFFERENCE", "contrast_role": primary_kind(a, b),
            "n_families": len(families), "family_ids": families,
            "endpoint": "log_thorax_abdomen_ratio",
            "female_dose_log_ratio_difference_same_families": float(means[0]),
            "male_dose_log_ratio_difference_same_families": float(means[1]),
            "female_minus_male_dose_log_ratio_difference": estimate,
            "difference_family_bootstrap_95": q95(boot),
            "female_to_male_ratio_of_geometric_dose_ratios": math.exp(estimate),
            "ratio_family_bootstrap_95": q95(np.exp(boot)),
            "support": "Both sexes present in both dose cells of every included family; differences across separate sex-panel confidence intervals are not used as an interaction test"}


def group_summary(rows):
    result = {}
    for temp in TEMPS:
        for dose in DOSES:
            for sex in SEX_PANELS:
                rr = [r for r in rows if r["temp"] == temp and r["dose"] == dose and (sex == "pooled" or r["sex"] == sex)]
                result[temp + ":" + dose + ":" + sex] = {
                    "n_individuals": len(rr), "n_families": len({r["family"] for r in rr}),
                    "individual_equal_means": {**dict(zip(METRICS, map(float, vec(rr)))),
                                               **{k + "_recorded_mg": float(np.mean([r[k] for r in rr])) for k in ("whole", "abdomen", "thorax")}}}
    return result


def overlap(rr, doses):
    by = {dose: [math.log(r["abdomen"]) for r in rr if r["dose"] == dose] for dose in doses}
    ranges = {d: [min(v), max(v)] for d, v in by.items()}
    lower, upper = max(v[0] for v in ranges.values()), min(v[1] for v in ranges.values())
    common = [lower, upper] if lower <= upper else None
    return {"log_abdomen_range_by_dose": ranges, "common_log_abdomen_range": common,
            "common_abdomen_recorded_mg_range": [math.exp(lower), math.exp(upper)] if common else None,
            "individuals_per_dose_in_common_range": {d: sum(lower - EPS <= v <= upper + EPS for v in vs) for d, vs in by.items()} if common else {d: 0 for d in doses},
            "common_support_status": "OBSERVED_RANGE_OVERLAP" if common else "HOLD_NO_OBSERVED_RANGE_OVERLAP"}


def allometric_model(rows, temp, sex, seed):
    rr = [r for r in rows if r["temp"] == temp and r["sex"] == sex]
    by = defaultdict(list)
    for row in rr:
        by[row["family"]].append(row)
    families = sorted(by, key=int)
    if len(families) < 5 or {r["dose"] for r in rr} != set(DOSES):
        return {"status": "HOLD_ALLOMETRIC_SUPPORT", "n_individuals": len(rr), "n_families": len(families)}
    # Family-constant weights imply ordinary within-family centering. Give
    # every family unit total weight; duplicated bootstrap families get their
    # own equivalent intercept and another unit of total weight.
    blocks, ys, active = [], [], []
    for family in families:
        group = by[family]
        x = np.array([[math.log(r["abdomen"]), float(r["dose"] == "Medium N"), float(r["dose"] == "High N")] for r in group])
        y = np.array([math.log(r["thorax"]) for r in group])
        x = (x - np.mean(x, axis=0)) / math.sqrt(len(group))
        y = (y - np.mean(y)) / math.sqrt(len(group))
        blocks.append(x)
        ys.append(y)
        if float(np.linalg.norm(x)) > EPS:
            active.append(family)
    design, outcome = np.vstack(blocks), np.concatenate(ys)
    beta, _, rank, singular = np.linalg.lstsq(design, outcome, rcond=None)
    if rank != 3:
        return {"status": "HOLD_RANK_DEFICIENT_ALLOMETRY", "design_rank": int(rank), "n_families": len(families), "n_individuals": len(rr)}
    rng = np.random.default_rng(seed)
    selected = rng.integers(0, len(families), size=(B, len(families)))
    bootstrap, failures = [], Counter()
    for sample in selected:
        xb = np.vstack([blocks[i] for i in sample])
        yb = np.concatenate([ys[i] for i in sample])
        fitted, _, brank, _ = np.linalg.lstsq(xb, yb, rcond=None)
        if brank != 3:
            failures["rank_deficient"] += 1
        elif not np.all(np.isfinite(fitted)):
            failures["nonfinite_fit"] += 1
        else:
            bootstrap.append(fitted)
    bootstrap = np.array(bootstrap)
    valid = len(bootstrap)
    usable = valid >= math.ceil(0.95 * B)
    terms = {"Medium N-Low N": np.array([0., 1., 0.]), "High N-Medium N": np.array([0., -1., 1.]), "High N-Low N": np.array([0., 0., 1.])}
    comparisons = {}
    for a, b in CONTRASTS:
        label = a + "-" + b
        vector = terms[label]
        estimate = float(beta @ vector)
        supports = overlap(rr, (a, b))
        can_interpret = usable and supports["common_log_abdomen_range"] is not None
        bs = bootstrap @ vector if usable else None
        comparisons[label] = {
            "status": "EXECUTED_CONDITIONAL_ALLOMETRIC_CONTRAST" if can_interpret else "HOLD_BOOTSTRAP_OR_SIZE_SUPPORT",
            "contrast_role": primary_kind(a, b), "log_conditional_thorax_ratio": estimate,
            "log_ratio_family_bootstrap_95": q95(bs) if usable else None,
            "conditional_geometric_thorax_ratio": math.exp(estimate),
            "ratio_family_bootstrap_95": q95(np.exp(bs)) if usable else None,
            "size_overlap": supports,
            "families_with_adults_in_both_doses": sum(any(r["dose"] == a for r in group) and any(r["dose"] == b for r in group) for group in by.values())}
    return {"status": "EXECUTED_SEX_GROUP_CONDITIONAL_ALLOMETRY" if usable else "HOLD_BOOTSTRAP_VALIDITY",
            "formula": "log(thorax fresh mass) = family fixed intercept + b*log(abdomen fresh mass) + medium-N indicator + high-N indicator",
            "n_individuals": len(rr), "n_families": len(families), "family_ids": families,
            "n_families_with_nonzero_within_family_design": len(active),
            "n_by_dose": dict(Counter(r["dose"] for r in rr)),
            "weighting": "Equal total weight per family; individuals within each family receive 1/n_family",
            "family_intercept_method": "Within-family centering; bootstrap resamples whole family blocks including all doses",
            "design_rank_after_family_centering": int(rank),
            "design_condition_number": float(singular[0] / singular[-1]),
            "slope_log_thorax_on_log_abdomen": float(beta[0]),
            "slope_family_bootstrap_95": q95(bootstrap[:, 0]) if usable else None,
            "coefficients": {k: float(v) for k, v in zip(("log_abdomen", "medium_vs_low", "high_vs_low"), beta)},
            "bootstrap_requested": B, "bootstrap_valid": valid, "bootstrap_failures": dict(failures),
            "bootstrap_validity_rule": "At least 95% full-rank finite resamples required for descriptive intervals; no failed fit is replaced or assigned zero",
            "all_dose_size_overlap": overlap(rr, DOSES), "dose_comparisons": comparisons,
            "boundary": ["Slope is estimated separately for this literal source group and sex, but a common log-abdomen slope across all three doses within this panel is assumed.",
                         "Models fit the full observed size range; conditional dose contrasts refer to overlapping observed abdomen sizes under the common-slope assumption, not total dose effects.",
                         "No whole-body covariate is used. Abdomen size is nevertheless post-treatment, so conditional coefficients are not direct causal effects, mediation estimates or evidence of resource competition.",
                         "Allometric model support includes all measured families with observations in this sex/group; it differs from the paired-family support of each ratio contrast."]}


def analyze(rows, scenario_index):
    relative, direct, models = {}, {}, {}
    index = 0
    for temp in TEMPS:
        for a, b in CONTRASTS:
            key = temp + ":" + a + "-" + b
            relative[key] = {}
            for sex in SEX_PANELS:
                relative[key][sex] = relative_family_contrast(rows, temp, a, b, sex, SEED + scenario_index * 1000 + index)
                index += 1
            direct[key] = direct_sex_contrast(rows, temp, a, b, SEED + scenario_index * 1000 + 100 + index)
        for sex in ("F", "M"):
            models[temp + ":" + sex] = allometric_model(rows, temp, sex, SEED + scenario_index * 1000 + 500 + index)
            index += 1
    return {"n_adults": len(rows), "retained_ids": sorted((r["id"] for r in rows), key=int),
            "cell_summary": group_summary(rows), "relative_panels": relative,
            "sex_interaction_panels": direct, "allometric_panels": models}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    source, provenance = load_source(args.root)
    panels, audit = make_panels(source)
    results = {scenario: analyze(rows, j) for j, (scenario, rows) in enumerate(panels.items())}
    output = {
        "status": "EXECUTED_FRESH_RELATIVE_ALLOCATION_AND_CONDITIONAL_ALLOMETRY",
        "analysis_date": "2026-12-14", "source": provenance, "source_audit": audit,
        "specification_status": "Exploratory follow-up; fresh-only sample, all adjacent contrasts, source-consistency sensitivity, sex panels, direct matched-family sex contrast and allometry specified before inspecting new effect directions",
        "software": {"python": platform.python_version(), "numpy": np.__version__},
        "endpoint_definitions": {
            "log_thorax_abdomen_ratio": "Natural log of source fresh thorax mass / source fresh abdomen mass",
            "thorax_share_of_thorax_plus_abdomen_pct": "100 * fresh thorax / (fresh thorax + fresh abdomen)",
            "thorax_share_of_whole_pct": "100 * fresh thorax / source whole-adult mass",
            "abdomen_share_of_whole_pct": "100 * fresh abdomen / source whole-adult mass"},
        "bootstrap": {"replicates": B, "base_seed": SEED, "quantiles": "NumPy linear 2.5th and 97.5th percentiles",
                      "relative_panels": "Paired maternal families, jointly for all four endpoints",
                      "direct_sex_contrast": "Matched maternal families, jointly for female and male dose differences",
                      "allometry": "Maternal-family blocks across all three doses; refit within-family centered model; rank-deficient/nonfinite resamples counted"},
        "scenarios": results,
        "boundary": [
            "The analysis uses measured eclosed adults, not initially assigned larvae. One eclosed adult has no complete fresh phenotype; absent values are never assigned zero.",
            "The raw scenario retains all source fresh tuples as an audit. The logical sensitivity excludes fresh whole/part inconsistencies without identifying which field is wrong or validating the remaining values.",
            "Only fresh phenotype fields determine inclusion. The older 515/503 six-mass panel is not reused; dry, fat and elemental anomalies do not remove adults from this 520/510 panel.",
            "All endpoints are calculated on the same individuals within a scenario. Log thorax/abdomen and the two-part thorax share are mathematically linked transformations, not independent corroborating measurements.",
            "Whole-adult shares use a different denominator from the two dissected compartments; whole adults also include other parts and handling differences are unresolved.",
            "Sex-specific adjacent dose contrasts are primary; pooled-sex results and high-low contrasts are secondary descriptive summaries. Direct sex differences use the same families for both sexes, avoiding a comparison of significance labels.",
            "Allometry uses a separate slope per source group and sex, assumes parallel slopes across doses within that panel, and conditions on a post-treatment phenotype. It cannot establish causal allocation, mediation or a physiological trade-off.",
            "Family resampling is conditional on this experimental realization and does not reproduce host-plant or greenhouse replication. Sex-specific survivor selection remains.",
            "Literal groups 18/25 are preserved. No temperature relabeling, causal temperature effect, flight capacity, muscle measurement, fecundity, fitness, nutritional-table linkage or wastewater mechanism is inferred.",
            "The original article already reports a nitrogen-by-sex interaction for thorax/abdomen ratio. These are source-audited descriptive reanalyses with new estimands, not a new independent experiment or a confirmatory multiple-comparison test."
        ]
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    compact = {}
    for scenario, result in results.items():
        compact[scenario] = {"n_adults": result["n_adults"], "adjacent": {}}
        for key, sex_panels in result["relative_panels"].items():
            if key.endswith("High N-Low N"):
                continue
            compact[scenario]["adjacent"][key] = {sex: {"n_families": sex_panels[sex]["n_families"],
                "two_part_share": sex_panels[sex]["endpoints"]["thorax_share_of_thorax_plus_abdomen_pct"],
                "log_ratio": sex_panels[sex]["endpoints"]["log_thorax_abdomen_ratio"]} for sex in ("F", "M")}
        compact[scenario]["allometric_slopes"] = {k: {"slope": v.get("slope_log_thorax_on_log_abdomen"),
                                                     "interval": v.get("slope_family_bootstrap_95"),
                                                     "valid_bootstrap": v.get("bootstrap_valid"),
                                                     "failures": v.get("bootstrap_failures")} for k, v in result["allometric_panels"].items()}
    print("TITYRUS_RELATIVE_ALLOCATION", json.dumps({"status": output["status"], "output": str(args.out), "summary": compact}, allow_nan=False))


if __name__ == "__main__":
    main()
