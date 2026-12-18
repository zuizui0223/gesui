#!/usr/bin/env python3
"""Source-recorded adult mass within sex and accounting for sex composition.

Only the 660-row main cohort is analyzed. No nutritional-table joins, inferred
sex of non-eclosed larvae, or imputed masses are used. Primary within-sex
contrasts use equally weighted paired families that
have measured adults of that sex in both treatments. Family-specific means
are undefined when the sex is absent, rather than set to zero.

A separate diagnostic omits both arms of a family if a source whole/part
fresh-mass contradiction occurs in either compared cell. Compartment masses
only define these flags; they never repair or replace the adult-mass endpoint.

Equal-sex pooled standardization is a separate, explicitly labelled estimand.
It pools counts and sums over the same complete family panel in both arms;
the cluster bootstrap resamples whole paired families, preserving treatment,
sex, and mass together. Pooled composition accounting is an identity, not
causal mediation or a sex-specific survival analysis.
"""
import argparse
import json
import math
import random
from collections import defaultdict
from pathlib import Path

from replay_tityrus_output_components_20261214 import (
    ARCHIVE_SHA256, SOURCE_SHA256, DOSES, TEMPERATURE_LABELS, EXPECTED_CELLS,
    absent, number, percentile_interval, prepare_rows, read_sources, reconcile_survival,
    summarize,
)

SEED = 20261214
BOOTSTRAP_REPLICATES = 4999
SEXES = ("F", "M")
MASS_FLAG_TOLERANCE_MG = 0.15
RAW_COLUMNS_USED = (
    "Sample", "Family", "Plant.temperature", "Plant.nitrogen", "Sexes",
    "Adult.mass_mg", "Day.of.pupation", "Day.of.adult.eclosion",
    "Day.of.larval.death", "Day.of.pupal.death", "Day.of.diapause",
)


def whole_part_family_flags(raw_rows):
    """Match the independent whole/part audit without dropping single larvae."""
    by_cell = defaultdict(set)
    flagged = []
    for row in raw_rows:
        if absent(row["Day.of.adult.eclosion"]):
            continue
        whole, abdomen, thorax = [number(row[key]) for key in ("Adult.mass_mg", "Ab.fresh.mass_mg", "Th.fresh.mass_mg")]
        if None in (whole, abdomen, thorax):
            continue
        excess = abdomen + thorax - whole
        if excess > MASS_FLAG_TOLERANCE_MG + 1e-10:
            cell = (row["Plant.temperature"], row["Plant.nitrogen"])
            by_cell[cell].add(row["Family"])
            flagged.append({"id": row["Sample"], "family": row["Family"], "cell": list(cell), "parts_minus_whole_mg": excess})
    return by_cell, flagged


def sex_summary(records):
    adults = [row for row in records if row["eclosed"]]
    unresolved = [row["id"] for row in adults if row["sex"] is None or row["adult_mass"] is None]
    complete = not unresolved
    result = {
        "assigned_all_sexes": len(records), "eclosed_all_sexes": len(adults),
        "unknown_adult_sex_or_mass_ids": unresolved,
        "adult_sex_and_mass_complete": complete,
        "sexes": {},
    }
    for sex in SEXES:
        members = [row for row in adults if row["sex"] == sex]
        measured = [row for row in members if row["adult_mass"] is not None]
        total_mass = math.fsum(row["adult_mass"] for row in measured)
        result["sexes"][sex] = {
            "known_eclosed_n": len(members), "measured_adult_n": len(measured),
            "families_with_measured_adults": len({row["family"] for row in measured}),
            "recorded_mass_sum_mg": total_mass,
            "mean_recorded_adult_mass_mg": total_mass / len(measured) if measured else None,
            "known_eclosed_per_initial_larva_all_sexes": len(members) / len(records),
            "recorded_adult_mass_per_initial_larva_all_sexes_mg": total_mass / len(records),
            "count_and_output_are_partial_if_unknown_sex_or_mass_present": not complete,
        }
    known_n = sum(result["sexes"][sex]["known_eclosed_n"] for sex in SEXES)
    result["female_fraction_among_known_sex_adults"] = result["sexes"]["F"]["known_eclosed_n"] / known_n if known_n else None
    if all(result["sexes"][sex]["measured_adult_n"] > 0 for sex in SEXES):
        result["equal_sex_mean_recorded_adult_mass_mg"] = sum(result["sexes"][sex]["mean_recorded_adult_mass_mg"] for sex in SEXES) / 2
    else:
        result["equal_sex_mean_recorded_adult_mass_mg"] = None
    if complete:
        if known_n != len(adults):
            raise ValueError("Complete sex counts do not sum to the adult count")
        full_mass = math.fsum(row["adult_mass"] for row in adults)
        if abs(full_mass - sum(result["sexes"][sex]["recorded_mass_sum_mg"] for sex in SEXES)) > 1e-10:
            raise ValueError("Sex-specific masses do not reconcile with adult mass")
    return result


def paired_vector_bootstrap(rows, keys):
    """Resample each paired family as one vector, not each sex separately."""
    n = len(rows)
    if not n:
        return {"status": "HOLD_NO_PAIRED_FAMILY_SUPPORT", "n_families": 0}
    vectors = [[row[key] for key in keys] for row in rows]
    estimates = [math.fsum(row[j] for row in vectors) / n for j in range(len(keys))]
    bootstraps = []
    if n >= 5:
        rng = random.Random(SEED)
        for _ in range(BOOTSTRAP_REPLICATES):
            draw = rng.choices(vectors, k=n)
            bootstraps.append([math.fsum(row[j] for row in draw) / n for j in range(len(keys))])
    metrics = {}
    for j, key in enumerate(keys):
        loo = [(n * estimates[j] - row[j]) / (n - 1) for row in vectors] if n > 1 else []
        metrics[key] = {
            "family_equal_mean": estimates[j],
            "descriptive_paired_family_bootstrap_95": percentile_interval([row[j] for row in bootstraps]) if bootstraps else None,
            "leave_one_family_out_range": [min(loo), max(loo)] if loo else None,
            "observed_family_pair_positive_n": sum(row[j] > 0 for row in vectors),
            "observed_family_pair_negative_n": sum(row[j] < 0 for row in vectors),
            "observed_family_pair_zero_n": sum(row[j] == 0 for row in vectors),
        }
    return {
        "status": "EXECUTED_PAIRED_FAMILY_CONTRAST" if n >= 5 else "DESCRIPTIVE_POINT_ONLY_FEWER_THAN_FIVE_FAMILIES",
        "n_families": n, "metrics": metrics,
    }


def within_sex_contrasts(targets, references, family_ids):
    results = {}
    for sex in SEXES:
        pairs, exclusions = [], []
        for family in family_ids:
            target, reference = targets[family], references[family]
            if not target["adult_sex_and_mass_complete"] or not reference["adult_sex_and_mass_complete"]:
                exclusions.append({
                    "family": family, "reason": "UNRESOLVED_ECLOSED_ADULT_SEX_OR_MASS",
                    "ids": target["unknown_adult_sex_or_mass_ids"] + reference["unknown_adult_sex_or_mass_ids"],
                })
                continue
            a, b = target["sexes"][sex], reference["sexes"][sex]
            if not a["measured_adult_n"] or not b["measured_adult_n"]:
                exclusions.append({
                    "family": family, "reason": "NO_MEASURED_ADULT_OF_THIS_SEX_IN_ONE_OR_BOTH_ARMS",
                    "target_measured_adults": a["measured_adult_n"],
                    "reference_measured_adults": b["measured_adult_n"],
                })
                continue
            pairs.append({
                "family": family, "target_measured_adults": a["measured_adult_n"],
                "reference_measured_adults": b["measured_adult_n"],
                "target_family_mean_adult_mass_mg": a["mean_recorded_adult_mass_mg"],
                "reference_family_mean_adult_mass_mg": b["mean_recorded_adult_mass_mg"],
                "conditional_adult_mass_difference_mg": a["mean_recorded_adult_mass_mg"] - b["mean_recorded_adult_mass_mg"],
            })
        results[sex] = {
            "original_source_family_count": 23,
            "candidate_family_panel_count_before_sex_support": len(family_ids),
            "support": "Complete paired families with at least one measured eclosed adult of this sex in both doses. Eligibility is conditioned on realized surviving adults.",
            "paired_family_result": paired_vector_bootstrap(pairs, ("conditional_adult_mass_difference_mg",)),
            "family_ids_used": [row["family"] for row in pairs],
            "target_measured_adult_count_on_paired_support": sum(row["target_measured_adults"] for row in pairs),
            "reference_measured_adult_count_on_paired_support": sum(row["reference_measured_adults"] for row in pairs),
            "family_pairs": pairs, "excluded_families": exclusions,
        }
    return results


def sex_output_contrasts(targets, references, families):
    """Sex-specific output per all-sex assigned larvae; zeros are real counts."""
    pairs, exclusions = [], []
    keys = (
        "female_mass_output_difference_mg_per_all_sex_assigned",
        "male_mass_output_difference_mg_per_all_sex_assigned",
        "total_mass_output_difference_mg_per_all_sex_assigned",
        "female_eclosed_count_difference_per_all_sex_assigned",
        "male_eclosed_count_difference_per_all_sex_assigned",
        "total_eclosed_count_difference_per_all_sex_assigned",
    )
    for family in families:
        a, b = targets[family], references[family]
        if not a["adult_sex_and_mass_complete"] or not b["adult_sex_and_mass_complete"]:
            exclusions.append({"family": family, "reason": "UNRESOLVED_ECLOSED_ADULT_SEX_OR_MASS",
                               "ids": a["unknown_adult_sex_or_mass_ids"] + b["unknown_adult_sex_or_mass_ids"]})
            continue
        values = {"family": family}
        for sex, label in (("F", "female"), ("M", "male")):
            values[label + "_mass_output_difference_mg_per_all_sex_assigned"] = (
                a["sexes"][sex]["recorded_adult_mass_per_initial_larva_all_sexes_mg"]
                - b["sexes"][sex]["recorded_adult_mass_per_initial_larva_all_sexes_mg"])
            values[label + "_eclosed_count_difference_per_all_sex_assigned"] = (
                a["sexes"][sex]["known_eclosed_per_initial_larva_all_sexes"]
                - b["sexes"][sex]["known_eclosed_per_initial_larva_all_sexes"])
        values[keys[2]] = values[keys[0]] + values[keys[1]]
        values[keys[5]] = values[keys[3]] + values[keys[4]]
        if abs(values[keys[5]] - (a["eclosed_all_sexes"] / a["assigned_all_sexes"] - b["eclosed_all_sexes"] / b["assigned_all_sexes"])) > 1e-12:
            raise ValueError("Sex-specific eclosion counts fail to sum to total")
        pairs.append(values)
    return {
        "denominator": "All initially assigned larvae, including all unknown-sex non-eclosed individuals. These are female/male eclosed outputs, not sex-specific survival probabilities.",
        "zero_rule": "Zero output when a completely observed family-cell has no eclosed adult of a sex is observed absence, not an imputed conditional adult mass.",
        "paired_family_result": paired_vector_bootstrap(pairs, keys),
        "family_ids_used": [row["family"] for row in pairs], "family_pairs": pairs,
        "excluded_families": exclusions,
    }


def pooled_sex_metrics(family_pairs):
    """Pool observed sex counts and mass sums; undefined sex means stay absent."""
    arms = {}
    for arm in ("target", "reference"):
        counts = {sex: sum(row[arm]["sexes"][sex]["measured_adult_n"] for row in family_pairs) for sex in SEXES}
        if any(counts[sex] == 0 for sex in SEXES):
            return None
        sums = {sex: math.fsum(row[arm]["sexes"][sex]["recorded_mass_sum_mg"] for row in family_pairs) for sex in SEXES}
        means = {sex: sums[sex] / counts[sex] for sex in SEXES}
        total_count = sum(counts.values())
        arms[arm] = {
            "female_n": counts["F"], "male_n": counts["M"],
            "female_mean_mass_mg": means["F"], "male_mean_mass_mg": means["M"],
            "female_fraction": counts["F"] / total_count,
            "pooled_mean_adult_mass_mg": math.fsum(sums.values()) / total_count,
            "equal_sex_mean_adult_mass_mg": (means["F"] + means["M"]) / 2,
        }
    a, b = arms["target"], arms["reference"]
    delta_f = a["female_mean_mass_mg"] - b["female_mean_mass_mg"]
    delta_m = a["male_mean_mass_mg"] - b["male_mean_mass_mg"]
    delta_p = a["female_fraction"] - b["female_fraction"]
    average_p = (a["female_fraction"] + b["female_fraction"]) / 2
    average_sex_gap = (a["female_mean_mass_mg"] - a["male_mean_mass_mg"]
                       + b["female_mean_mass_mg"] - b["male_mean_mass_mg"]) / 2
    within_sex = average_p * delta_f + (1 - average_p) * delta_m
    composition = delta_p * average_sex_gap
    delta_pooled = a["pooled_mean_adult_mass_mg"] - b["pooled_mean_adult_mass_mg"]
    error = abs(delta_pooled - within_sex - composition)
    if error > 1e-10:
        raise ValueError("Pooled sex composition accounting identity failed")
    return {
        "arms": arms,
        "metrics": {
            "pooled_mean_adult_mass_difference_mg": delta_pooled,
            "equal_sex_standardized_mean_mass_difference_mg": (delta_f + delta_m) / 2,
            "female_pooled_mean_mass_difference_mg": delta_f,
            "male_pooled_mean_mass_difference_mg": delta_m,
            "female_fraction_difference": delta_p,
            "within_sex_mass_component_mg": within_sex,
            "sex_composition_component_mg": composition,
        },
        "identity_error_mg": error,
    }


def pooled_standardization(targets, references, families):
    pairs, exclusions = [], []
    for family in families:
        a, b = targets[family], references[family]
        if not a["adult_sex_and_mass_complete"] or not b["adult_sex_and_mass_complete"]:
            exclusions.append({"family": family, "reason": "UNRESOLVED_ECLOSED_ADULT_SEX_OR_MASS"})
            continue
        pairs.append({"family": family, "target": a, "reference": b})
    estimate = pooled_sex_metrics(pairs)
    if estimate is None:
        return {"status": "HOLD_ONE_SEX_ABSENT_FROM_POOLED_PANEL", "n_families": len(pairs)}
    rng = random.Random(SEED)
    draws = []
    for _ in range(BOOTSTRAP_REPLICATES):
        draw = pooled_sex_metrics(rng.choices(pairs, k=len(pairs)))
        if draw is not None:
            draws.append(draw)
    if len(draws) < 0.95 * BOOTSTRAP_REPLICATES:
        raise ValueError("Too many cluster bootstrap samples lack one sex")
    metrics = {key: {
        "pooled_estimate": value,
        "descriptive_paired_family_cluster_bootstrap_95": percentile_interval([row["metrics"][key] for row in draws]),
    } for key, value in estimate["metrics"].items()}
    return {
        "status": "EXECUTED_POOLED_STANDARDIZATION_WITH_PAIRED_FAMILY_RESAMPLING",
        "estimand": "Counts and mass sums pooled within sex over the same complete maternal-family panel in both doses; each observed adult contributes to its sex-specific pooled mean. Equal-sex standardization sets weights to 0.5/0.5. This is distinct from the primary equal-family within-sex contrast.",
        "composition_identity": "Delta mean mass = average(p_F)*Delta mu_F + (1-average(p_F))*Delta mu_M + Delta p_F * average(mu_F-mu_M). This accounting does not establish a causal sex-composition pathway.",
        "no_absent_sex_mean_imputation": "Family cells with no adult of a sex contribute zero count and zero mass sum to the pooled totals; no conditional mass is assigned to them.",
        "n_families": len(pairs), "family_ids_used": [row["family"] for row in pairs],
        "excluded_families": exclusions, "arms": estimate["arms"], "metrics": metrics,
        "bootstrap_valid": len(draws), "bootstrap_missing_sex_rejected": BOOTSTRAP_REPLICATES - len(draws),
        "max_identity_error_mg": max([estimate["identity_error_mg"]] + [row["identity_error_mg"] for row in draws]),
    }


def analyze(root):
    tables = read_sources(root)
    raw = tables["1_Butterfly_Species_performance.csv"]
    if not raw or not set(RAW_COLUMNS_USED).issubset(raw[0]):
        raise ValueError("Missing required main-cohort source columns")
    if not {"Ab.fresh.mass_mg", "Th.fresh.mass_mg"}.issubset(raw[0]):
        raise ValueError("Missing columns required for the separate whole/part flag sensitivity")
    records = prepare_rows(tables)
    source_by_id = {row["Sample"]: row for row in raw}
    for record in records:
        label = source_by_id[record["id"]]["Sexes"]
        sex = None if absent(label) else label.strip().upper()
        if sex not in (None, *SEXES):
            raise ValueError("Unknown source sex code")
        if not record["eclosed"] and sex is not None:
            raise ValueError("Expected source non-eclosed sex to be unknown")
        record["sex"] = sex
    adults = [record for record in records if record["eclosed"]]
    known = [record for record in adults if record["sex"] in SEXES and record["adult_mass"] is not None]
    unresolved = [record for record in adults if record["sex"] is None or record["adult_mass"] is None]
    if len(adults) != 521 or len(known) != 520 or [record["id"] for record in unresolved] != ["475"]:
        raise ValueError("Unexpected adult sex/mass schema")
    by_cell, by_family = defaultdict(list), defaultdict(list)
    for record in records:
        by_cell[record["cell"]].append(record)
        by_family[record["cell"] + (record["family"],)].append(record)
    if set(by_cell) != EXPECTED_CELLS or any(len(values) != 110 for values in by_cell.values()):
        raise ValueError("Expected six complete assignment cells")
    families = sorted({record["family"] for record in records})
    if len(families) != 23 or set(by_family) != {(t, d, f) for t, d in EXPECTED_CELLS for f in families}:
        raise ValueError("Unexpected maternal-family support")
    reconcile_survival(tables, {key: summarize(values) for key, values in by_cell.items()})
    cells = {key: sex_summary(values) for key, values in by_cell.items()}
    family_cells = {key: sex_summary(values) for key, values in by_family.items()}
    flagged_by_cell, flagged_rows = whole_part_family_flags(raw)
    contrasts = {}
    for temperature in TEMPERATURE_LABELS:
        for target, reference in ((DOSES[1], DOSES[0]), (DOSES[2], DOSES[1]), (DOSES[2], DOSES[0])):
            key = f"{temperature}:{target}-{reference}"
            a = {family: family_cells[(temperature, target, family)] for family in families}
            b = {family: family_cells[(temperature, reference, family)] for family in families}
            flagged_families = flagged_by_cell[(temperature, target)] | flagged_by_cell[(temperature, reference)]
            retained = [family for family in families if family not in flagged_families]
            contrasts[key] = {
                "literal_temperature_group": temperature, "target_dose": target, "reference_dose": reference,
                "within_sex_paired_families": within_sex_contrasts(a, b, families),
                "sex_specific_adult_output_per_all_sex_assigned": sex_output_contrasts(a, b, families),
                "pooled_equal_sex_standardization_and_composition": pooled_standardization(a, b, families),
                "paired_cell_mass_flag_family_omission_sensitivity": {
                    "status": "DIAGNOSTIC_SENSITIVITY_NOT_REPAIRED_SOURCE_DATA",
                    "original_source_family_count": len(families),
                    "families_omitted_for_whole_part_flag_in_either_compared_cell": sorted(flagged_families),
                    "candidate_retained_family_count_before_missing_sex_or_mass_and_sex_support": len(retained),
                    "within_sex_paired_families": within_sex_contrasts(a, b, retained),
                    "pooled_equal_sex_standardization_and_composition": pooled_standardization(a, b, retained),
                },
            }
    return {
        "status": "SOURCE_RECORDED_SEX_STRATIFIED_ADULT_MASS_ANALYSIS_EXECUTED",
        "source": {"paper_doi": "10.1002/ecs2.3891", "data_doi": "10.5061/dryad.7m0cfxpvs",
                   "dryad_version": 3, "dryad_api_version": 146617, "source_run": 49098480776,
                   "archive_sha256": ARCHIVE_SHA256, "member_sha256": SOURCE_SHA256,
                   "primary_cohort_columns_used": list(RAW_COLUMNS_USED),
                   "additional_columns_used_only_for_diagnostic_family_flags": ["Ab.fresh.mass_mg", "Th.fresh.mass_mg"]},
        "design": {"assigned_larvae_all_sexes": len(records), "eclosed_adults": len(adults),
                   "adults_with_known_sex_and_recorded_mass": len(known),
                   "unknown_sex_or_mass_adults": [{"id": row["id"], "family": row["family"], "cell": list(row["cell"])} for row in unresolved],
                   "maternal_families": len(families), "initial_sex_unknown_for_non_eclosed_larvae": True,
                   "source_survival_tables_reconciled": True},
        "mass_consistency_flag_sensitivity": {
            "flag_rule": "Ab.fresh.mass_mg + Th.fresh.mass_mg - Adult.mass_mg > 0.15 mg, allowing1e-10 numerical tolerance",
            "rounding_allowance_mg": MASS_FLAG_TOLERANCE_MG,
            "flagged_eclosed_individual_n": len(flagged_rows), "flagged_rows": flagged_rows,
            "rule_scope": "For each dose comparison, omit the entire family in both arms if either compared cell contains a flagged adult; preserve assigned counts in retained families. No global or chemical-composition exclusion is applied here.",
        },
        "bootstrap": {"paired_family_resampling": True, "replicates": BOOTSTRAP_REPLICATES, "seed": SEED,
                      "interpretation": "Each within-sex contrast resamples its eligible paired families. Pooled standardization and sex-specific output resample whole paired families jointly, retaining the sex counts and masses together. No individual-level resampling within families. All intervals are descriptive and conditional on observed support and the realized plant/greenhouse experiment."},
        "cells_all_source_recorded_adults": {str(key): value for key, value in cells.items()},
        "contrasts": contrasts,
        "boundary": [
            "Within-sex adult mass is conditioned on eclosion, and the paired-family analysis additionally requires at least one observed adult of that sex in each dose. F/M panels may use different family support; every panel reports it explicitly.",
            "Separate female and male estimates or intervals do not test a sex-by-dose interaction, especially because the primary paired-sex panels can have different eligible families.",
            "The sex of non-eclosed larvae is unobserved, so female or male eclosed counts divided by all assigned larvae are output counts, not sex-specific survival probabilities.",
            "Unknown sex and adult mass of sample475 are not imputed. Paired analyses exclude its family37 from comparisons involving18/Low N. Raw cell summaries retain the incomplete-sex/output label.",
            "A family with no eclosed adult of a sex has zero observed sex-specific output but undefined conditional adult mass. Only the output or pooled-count calculation uses zero; the within-sex family mean is never zero-filled.",
            "Equal-sex standardization is an arithmetic comparison at hypothetical50:50 weights among eclosed adults, not a counterfactual survival intervention or proof of direct nitrogen effects.",
            "Whole-body adult mass is retained as recorded. Source whole/part conservation errors identify incompatible tuples but not the erroneous field. The separate paired-cell family-omission sensitivity changes the retained family population, and does not repair or certify source measurements.",
            "Abdominal and thoracic masses enter only the diagnostic whole/part flag. No nutrition-table IDs, ECI/ECD, chemical composition, inferred initial sex ratios, reproductive fitness, or wastewater exposures enter the primary calculations.",
            "Literal butterfly-file temperature labels18/25 are preserved despite paper/plant-file18/20 discrepancy. No temperature effect is inferred.",
            "Maternal-family resampling does not propagate uncertainty in source plants or greenhouse implementations. All intervals are exploratory and lack multiplicity adjustment.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = analyze(args.root)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    compact = {}
    for key, values in result["contrasts"].items():
        compact[key] = {
            "within_sex": {sex: block["paired_family_result"] for sex, block in values["within_sex_paired_families"].items()},
            "standardized_pooled": values["pooled_equal_sex_standardization_and_composition"]["metrics"],
            "paired_cell_mass_flag_omission": {
                "within_sex": {sex: block["paired_family_result"] for sex, block in values["paired_cell_mass_flag_family_omission_sensitivity"]["within_sex_paired_families"].items()},
                "equal_sex_standardized": values["paired_cell_mass_flag_family_omission_sensitivity"]["pooled_equal_sex_standardization_and_composition"]["metrics"]["equal_sex_standardized_mean_mass_difference_mg"],
            },
        }
    print("TITYRUS_SEX_COMPOSITION", json.dumps({"status": result["status"], "contrasts": compact}, allow_nan=False))


if __name__ == "__main__":
    main()
