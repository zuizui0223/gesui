#!/usr/bin/env python3
"""Joint development-interval and adult-size contrasts in L. tityrus.

The primary comparison is between dose groups within maternal family and sex,
among eclosed adults. Every arm's mass and duration means use the exact same
individuals. Whole paired-family vectors are bootstrapped jointly, preserving
mass/time covariance. Heavier-and-shorter bootstrap fractions describe
resampling stability; they are not posterior probabilities or joint-test p
values. No mass/day ratio, generation time, or population-growth estimate is
calculated.

Larval.time starts at treatment allocation, after the initial four-day rearing
period described by the paper. Pupal.time starts at pupation. Their sum is the
allocation-to-eclosion interval, not hatch-to-adult age. All source durations
must match the explicitly parsed calendar dates. The mass endpoint is measured
on the day after adult eclosion according to the source README.
"""
import argparse
import hashlib
import json
import math
import platform
import random
import zipfile
from collections import defaultdict
from datetime import datetime
from pathlib import Path

from replay_tityrus_output_components_20261214 import (
    ARCHIVE_SHA256, SOURCE_SHA256, DOSES, EXPECTED_CELLS, TEMPERATURE_LABELS,
    absent, number, percentile_interval, prepare_rows, read_sources,
    reconcile_survival, summarize,
)
from replay_tityrus_sex_composition_20261214 import (
    MASS_FLAG_TOLERANCE_MG, whole_part_family_flags,
)

README_SHA256 = "1b3f9e4556b15a7556dec85cd6f3038e5d6bb6be4e1543b2abbcaa3e2202bde9"
SEED = 20261214
BOOTSTRAP_REPLICATES = 4999
QUADRANT_ZERO_TOLERANCE = 1e-12
DATE_FORMAT = "%m/%d/%Y"
DATE_COLUMNS = ("Day.of.allocation.to.treatment", "Day.of.pupation", "Day.of.adult.eclosion")
METRICS = (
    "adult_mass_mg", "post_allocation_larval_days", "pupal_days",
    "allocation_to_eclosion_days",
)
TIME_METRICS = METRICS[1:]
REQUIRED_COLUMNS = {
    "Sample", "Family", "Plant.temperature", "Plant.nitrogen", "Sexes",
    "Adult.mass_mg", "Larval.time", "Pupal.time", *DATE_COLUMNS,
    "Day.of.larval.death", "Day.of.pupal.death", "Day.of.diapause",
    "Ab.fresh.mass_mg", "Th.fresh.mass_mg",
}


def parse_date(value):
    if absent(value):
        return None
    return datetime.strptime(value, DATE_FORMAT).date()


def verify_readme(root):
    archive = root / "tityrus2021" / "source.zip"
    with zipfile.ZipFile(archive) as zf:
        members = [name for name in zf.namelist() if Path(name).name == "0_Read_me.docx"]
        if len(members) != 1:
            raise ValueError("Missing or duplicate source README")
        if hashlib.sha256(zf.read(members[0])).hexdigest() != README_SHA256:
            raise ValueError("Source README SHA256 mismatch")


def inspect_duration_records(tables):
    raw_rows = tables["1_Butterfly_Species_performance.csv"]
    if not raw_rows or not REQUIRED_COLUMNS.issubset(raw_rows[0]):
        raise ValueError("Missing required source column")
    records = prepare_rows(tables)
    lookup = {row["Sample"]: row for row in raw_rows}
    durations = defaultdict(list)
    allocation_dates = []
    adult_records, exclusions = [], []
    for record in records:
        raw = lookup[record["id"]]
        allocation, pupation, eclosion = [parse_date(raw[column]) for column in DATE_COLUMNS]
        if allocation is None:
            raise ValueError("Unknown treatment-allocation date; no time origin assumed")
        allocation_dates.append(allocation)
        larval, pupal = [number(raw[column]) for column in ("Larval.time", "Pupal.time")]
        if pupation is not None:
            if larval is None or larval != (pupation - allocation).days or larval <= 0:
                raise ValueError("Reported larval time disagrees with observed dates: " + record["id"])
            durations["post_allocation_larval_days"].append(larval)
        elif larval is not None:
            raise ValueError("Larval duration without pupation date: " + record["id"])
        if eclosion is not None:
            if pupation is None or pupal is None or pupal != (eclosion - pupation).days or pupal <= 0:
                raise ValueError("Reported pupal time disagrees with observed dates: " + record["id"])
            total = (eclosion - allocation).days
            if total <= 0 or abs(total - larval - pupal) > 1e-12:
                raise ValueError("Allocation-to-eclosion interval identity failed: " + record["id"])
            durations["pupal_days"].append(pupal)
            durations["allocation_to_eclosion_days"].append(total)
        else:
            if pupal is not None:
                raise ValueError("Pupal duration without eclosion date: " + record["id"])
            total = None
        sex_raw = raw["Sexes"]
        sex = None if absent(sex_raw) else sex_raw.strip().upper()
        if sex not in (None, "F", "M"):
            raise ValueError("Unexpected source sex code")
        if sex is not None and not record["eclosed"]:
            raise ValueError("Expected unknown sex for source non-eclosed larvae")
        record["sex"] = sex
        record["adult_mass_mg"] = record["adult_mass"]
        record["allocation_date"] = allocation.isoformat()
        record["pupation_date"] = pupation.isoformat() if pupation else None
        record["eclosion_date"] = eclosion.isoformat() if eclosion else None
        record["post_allocation_larval_days"] = larval
        record["pupal_days"] = pupal
        record["allocation_to_eclosion_days"] = total
        if record["eclosed"]:
            reasons = []
            if record["sex"] is None:
                reasons.append("UNKNOWN_ADULT_SEX")
            for metric in METRICS:
                if record[metric] is None:
                    reasons.append("MISSING_" + metric.upper())
            record["joint_panel_exclusion_reasons"] = reasons
            if reasons:
                exclusions.append({"id": record["id"], "family": record["family"], "cell": list(record["cell"]), "reasons": reasons})
            else:
                adult_records.append(record)
    if len(durations["post_allocation_larval_days"]) != 537 or len(durations["pupal_days"]) != 521:
        raise ValueError("Unexpected duration availability")
    if len(adult_records) != 520 or [row["id"] for row in exclusions] != ["475"]:
        raise ValueError("Unexpected joint adult mass/sex/time support")
    audit = {
        "date_format": DATE_FORMAT,
        "date_unit": "Calendar-day differences from explicit dates; no time-of-day or timezone adjustment.",
        "allocation_dates_present_n": len(allocation_dates),
        "allocation_date_range": [min(allocation_dates).isoformat(), max(allocation_dates).isoformat()],
        "reported_duration_matches": {
            "Larval.time_equals_pupation_minus_allocation_n": len(durations["post_allocation_larval_days"]),
            "Pupal.time_equals_eclosion_minus_pupation_n": len(durations["pupal_days"]),
            "reported_duration_mismatches_n": 0,
            "derived_total_matches_sum_of_reported_stages_n": len(durations["allocation_to_eclosion_days"]),
        },
        "all_available_duration_ranges_days": {key: [min(values), max(values)] for key, values in durations.items()},
        "primary_joint_panel_n": len(adult_records),
        "eclosed_records_excluded_from_joint_panel": exclusions,
    }
    return records, adult_records, audit


def mean_metrics(records):
    if not records:
        return None
    if any(row[metric] is None for row in records for metric in METRICS):
        raise ValueError("Attempted endpoint means on unmatched individual support")
    means = {metric: math.fsum(row[metric] for row in records) / len(records) for metric in METRICS}
    if abs(means["allocation_to_eclosion_days"] - means["post_allocation_larval_days"] - means["pupal_days"]) > 1e-10:
        raise ValueError("Mean development intervals do not add")
    return means


def quadrant_counts(vectors, time_index):
    counts = {
        "heavier_and_shorter": 0,
        "heavier_and_longer": 0,
        "lighter_and_shorter": 0,
        "lighter_and_longer": 0,
        "zero_mass_or_zero_time_difference": 0,
    }
    for vector in vectors:
        mass_delta, time_delta = vector[0], vector[time_index]
        if mass_delta > QUADRANT_ZERO_TOLERANCE and time_delta < -QUADRANT_ZERO_TOLERANCE:
            counts["heavier_and_shorter"] += 1
        elif mass_delta > QUADRANT_ZERO_TOLERANCE and time_delta > QUADRANT_ZERO_TOLERANCE:
            counts["heavier_and_longer"] += 1
        elif mass_delta < -QUADRANT_ZERO_TOLERANCE and time_delta < -QUADRANT_ZERO_TOLERANCE:
            counts["lighter_and_shorter"] += 1
        elif mass_delta < -QUADRANT_ZERO_TOLERANCE and time_delta > QUADRANT_ZERO_TOLERANCE:
            counts["lighter_and_longer"] += 1
        else:
            counts["zero_mass_or_zero_time_difference"] += 1
    if sum(counts.values()) != len(vectors):
        raise ValueError("Joint mass/time quadrants do not reconcile")
    return counts


def paired_joint_summary(pairs):
    n = len(pairs)
    if n < 5:
        return {"status": "HOLD_FEWER_THAN_FIVE_SUPPORTED_PAIRED_FAMILIES", "n_families": n}
    vectors = [[row["difference"][metric] for metric in METRICS] for row in pairs]
    means = [math.fsum(row[j] for row in vectors) / n for j in range(len(METRICS))]
    rng = random.Random(SEED)
    draws = []
    for _ in range(BOOTSTRAP_REPLICATES):
        selected = rng.choices(vectors, k=n)
        draws.append([math.fsum(row[j] for row in selected) / n for j in range(len(METRICS))])
    max_time_error = max(abs(row[3] - row[1] - row[2]) for row in [means, *vectors, *draws])
    if max_time_error > 1e-10:
        raise ValueError("Joint family bootstrap broke stage-interval identity")
    estimates = {}
    for j, metric in enumerate(METRICS):
        estimates[metric] = {
            "family_equal_difference": means[j],
            "descriptive_joint_family_bootstrap_95": percentile_interval([row[j] for row in draws]),
            "family_equal_target_mean": math.fsum(row["target_means"][metric] for row in pairs) / n,
            "family_equal_reference_mean": math.fsum(row["reference_means"][metric] for row in pairs) / n,
        }
    joint = {}
    for time_index, metric in enumerate(TIME_METRICS, start=1):
        boot_counts = quadrant_counts(draws, time_index)
        joint[metric] = {
            "bootstrap_mean_quadrant_counts": boot_counts,
            "bootstrap_mean_quadrant_fractions": {key: count / len(draws) for key, count in boot_counts.items()},
            "observed_family_difference_quadrant_counts": quadrant_counts(vectors, time_index),
        }
    return {
        "status": "EXECUTED_SAME_INDIVIDUAL_ENDPOINTS_PAIRED_FAMILY_JOINT_BOOTSTRAP",
        "n_families": n,
        "target_adults_on_joint_panel": sum(row["target_n"] for row in pairs),
        "reference_adults_on_joint_panel": sum(row["reference_n"] for row in pairs),
        "metrics": estimates,
        "mass_vs_time_joint_resampling": joint,
        "bootstrap_draws": len(draws),
        "max_stage_sum_identity_error_days": max_time_error,
    }


def comparison_panel(temperature, target, reference, sex, families, by_family, joint_by_family, omitted_flagged):
    pairs, exclusions = [], []
    for family in families:
        target_records = by_family[(temperature, target, family)]
        reference_records = by_family[(temperature, reference, family)]
        reasons = []
        if family in omitted_flagged:
            reasons.append("FAMILY_FLAGGED_FOR_WHOLE_PART_MASS_IN_ONE_OR_BOTH_COMPARED_CELLS")
        incomplete = [row["id"] for row in target_records + reference_records
                      if row["eclosed"] and row["joint_panel_exclusion_reasons"]]
        if incomplete:
            reasons.append("FAMILY_HAS_ECLOSED_ADULT_WITH_INCOMPLETE_JOINT_SEX_MASS_TIME")
        a = joint_by_family[(temperature, target, family)]
        b = joint_by_family[(temperature, reference, family)]
        if sex != "ALL_SEXES_SECONDARY":
            a = [row for row in a if row["sex"] == sex]
            b = [row for row in b if row["sex"] == sex]
        if not a or not b:
            reasons.append("NO_JOINT_PANEL_ADULT_OF_THIS_SEX_IN_ONE_OR_BOTH_COMPARED_CELLS")
        if reasons:
            exclusions.append({"family": family, "reasons": reasons,
                               "incomplete_adult_ids": incomplete, "target_joint_adults": len(a), "reference_joint_adults": len(b)})
            continue
        ma, mb = mean_metrics(a), mean_metrics(b)
        difference = {metric: ma[metric] - mb[metric] for metric in METRICS}
        if abs(difference["allocation_to_eclosion_days"] - difference["post_allocation_larval_days"] - difference["pupal_days"]) > 1e-10:
            raise ValueError("Paired family stage interval identity failed")
        pairs.append({
            "family": family, "target_n": len(a), "reference_n": len(b),
            "target_joint_individual_ids": [row["id"] for row in a],
            "reference_joint_individual_ids": [row["id"] for row in b],
            "target_means": ma, "reference_means": mb, "difference": difference,
        })
    return {
        "stratum": sex,
        "role": "secondary mixture of sexes" if sex == "ALL_SEXES_SECONDARY" else "primary within-sex contrast",
        "original_maternal_family_count": len(families),
        "family_ids_used": [row["family"] for row in pairs],
        "excluded_families": exclusions,
        "paired_family_joint_result": paired_joint_summary(pairs),
        "family_pairs": pairs,
    }


def analyze(root):
    tables = read_sources(root)
    verify_readme(root)
    records, joint_adults, duration_audit = inspect_duration_records(tables)
    by_cell, by_family, joint_by_cell, joint_by_family = (defaultdict(list) for _ in range(4))
    for row in records:
        by_cell[row["cell"]].append(row)
        by_family[row["cell"] + (row["family"],)].append(row)
    for row in joint_adults:
        joint_by_cell[row["cell"]].append(row)
        joint_by_family[row["cell"] + (row["family"],)].append(row)
    if set(by_cell) != EXPECTED_CELLS or any(len(values) != 110 for values in by_cell.values()):
        raise ValueError("Expected six cells with110 assigned larvae")
    families = sorted({row["family"] for row in records})
    if len(families) != 23 or set(by_family) != {(t, d, f) for t, d in EXPECTED_CELLS for f in families}:
        raise ValueError("Unexpected source maternal-family support")
    reconcile_survival(tables, {key: summarize(values) for key, values in by_cell.items()})
    flagged_by_cell, flagged_rows = whole_part_family_flags(tables["1_Butterfly_Species_performance.csv"])
    cells = {}
    for cell, values in by_cell.items():
        panels = {}
        for sex in ("F", "M", "ALL_SEXES_SECONDARY"):
            joint = joint_by_cell[cell]
            if sex != "ALL_SEXES_SECONDARY":
                joint = [row for row in joint if row["sex"] == sex]
            panels[sex] = {"joint_adult_n": len(joint), "individual_ids": [row["id"] for row in joint],
                           "source_recorded_same_individual_means": mean_metrics(joint)}
        cells[str(cell)] = {
            "assigned_all_sexes": len(values), "eclosed_adults": sum(row["eclosed"] for row in values),
            "joint_panels": panels,
            "incomplete_joint_adult_ids": [row["id"] for row in values if row["eclosed"] and row["joint_panel_exclusion_reasons"]],
        }
    contrasts = {}
    for temperature in TEMPERATURE_LABELS:
        for target, reference in ((DOSES[1], DOSES[0]), (DOSES[2], DOSES[1])):
            flags = flagged_by_cell[(temperature, target)] | flagged_by_cell[(temperature, reference)]
            scenarios = {}
            for label, omitted in (("all_recorded_complete_family_pairs", set()),
                                   ("omit_families_flagged_in_compared_cells", flags)):
                scenarios[label] = {
                    "omitted_flagged_families": sorted(omitted),
                    "strata": {sex: comparison_panel(temperature, target, reference, sex, families,
                                                     by_family, joint_by_family, omitted)
                               for sex in ("F", "M", "ALL_SEXES_SECONDARY")},
                }
            contrasts[f"{temperature}:{target}-{reference}"] = {
                "literal_temperature_group": temperature, "target_dose": target, "reference_dose": reference,
                "scenarios": scenarios,
            }
    return {
        "status": "SOURCE_RECORDED_DEVELOPMENT_SIZE_JOINT_ANALYSIS_EXECUTED",
        "source": {
            "paper_doi": "10.1002/ecs2.3891", "data_doi": "10.5061/dryad.7m0cfxpvs",
            "dryad_version": 3, "dryad_api_version": 146617, "source_acquisition_run": 49098480776,
            "archive_sha256": ARCHIVE_SHA256,
            "member_sha256": {**SOURCE_SHA256, "0_Read_me.docx": README_SHA256},
        },
        "source_endpoint_definitions": {
            "post_allocation_larval_days": {"reported_column": "Larval.time", "verified_calendar_difference": "Day.of.pupation - Day.of.allocation.to.treatment", "units": "days"},
            "pupal_days": {"reported_column": "Pupal.time", "verified_calendar_difference": "Day.of.adult.eclosion - Day.of.pupation", "units": "days"},
            "allocation_to_eclosion_days": {"reported_column": None, "derived_calendar_difference": "Day.of.adult.eclosion - Day.of.allocation.to.treatment", "independent_identity_check": "Larval.time + Pupal.time", "units": "days"},
            "adult_mass_mg": {"reported_column": "Adult.mass_mg", "measurement_timing": "Source README specifies body mass on the day after adult eclosion.", "units": "mg fresh adult mass"},
            "time_origin_limit": "The paper describes four initial days before treatment allocation, but there is no individual hatch-date column. No four-day offset is added; the estimand is the observed post-allocation interval, not hatch-to-adult age or generation time.",
            "growth_rate_column_not_used": "The README defines Growth.rate using log(pupal mass)/Larval.time; no initial individual mass is supplied for that rate. It is not used as mass gain per day or as a relative growth-rate endpoint.",
        },
        "design": {
            "assigned_larvae": len(records), "assigned_per_source_cell": 110,
            "eclosed_adults": sum(row["eclosed"] for row in records), "joint_mass_sex_time_adults": len(joint_adults),
            "maternal_families": len(families), "source_survival_tables_reconciled": True,
            "primary": "Dose contrasts within maternal family and observed adult sex. All endpoints within an arm use the same measured individuals, and each eligible family receives equal weight.",
            "secondary": "All-sex adult panels are reported separately and can be influenced by survivor sex composition.",
        },
        "duration_audit": duration_audit,
        "whole_part_diagnostic_sensitivity": {
            "flag_rule": "Ab.fresh.mass_mg + Th.fresh.mass_mg - Adult.mass_mg >0.15mg with1e-10 numerical tolerance",
            "rounding_allowance_mg": MASS_FLAG_TOLERANCE_MG,
            "flagged_adult_n": len(flagged_rows), "flagged_rows": flagged_rows,
            "scope": "Omit the complete paired family in both compared dose cells; never repair a measurement or remove one individual from its assignment denominator. Flags do not establish which whole/part entry is wrong.",
        },
        "bootstrap": {
            "draws": BOOTSTRAP_REPLICATES, "seed": SEED, "unit": "paired maternal family",
            "joint_preservation": "The same resampled family vector supplies mass, larval interval, pupal interval, and allocation-to-eclosion interval in every draw.",
            "intervals": "Descriptive unadjusted percentile intervals using the existing floor-order-statistic convention.",
            "quadrant_fraction_interpretation": "Fraction of bootstrap means in a sign quadrant; descriptive resampling stability, not posterior probability, a p value, or a causal probability.",
            "quadrant_numerical_zero_tolerance_in_metric_units": QUADRANT_ZERO_TOLERANCE,
        },
        "software": {"python": platform.python_version(), "dependencies": "Python standard library and local pinned-source replay helpers", "random_generator": "random.Random"},
        "cells_same_individual_joint_panels": cells,
        "contrasts": contrasts,
        "boundary": [
            "This source-audited replay and refined endpoint analysis is not an independent experiment; the paper already discusses larger size and shorter development under fertilization.",
            "The primary larval duration is post-allocation, not complete larval age. Total time is allocation-to-eclosion, not egg-to-adult age, generation time, or time to first reproduction.",
            "Adult fresh mass is measured the day after eclosion, while the development interval ends at eclosion. No ratio of adult mass to days is treated as production speed or physiological conversion efficiency.",
            "Only eclosed adults with observed sex, mass, and duration endpoints enter joint panels. Non-eclosed and diapausing larvae are not assigned zero time. These are survivor-conditioned contrasts, not developmental timing for every assigned larva.",
            "Sample475 has observed dates but unknown adult sex and mass; its family37 is omitted from paired analyses involving18/Low N. No date-only extra individual is used to change the time denominator relative to the mass denominator.",
            "Female and male family panels can differ because a sex may have no eclosed adult in one arm. No conditional mass or duration is imputed for such absence, and separate intervals do not test a sex-by-dose interaction.",
            "No individual nutritional-table ID join, compartment-based mass correction, chemical-composition exclusion, inferred initial sex, sex-specific survival, fecundity, population-growth, lifetime-fitness, or wastewater causal claim is made.",
            "The whole/part flag omission is a diagnostic sensitivity on a different retained family panel, not a validated replacement dataset. Whole-adult mass remains recorded as supplied.",
            "Maternal-family bootstrap intervals are conditional on the observed plants and greenhouse implementation and do not represent independent replication of plant-treatment environments; no multiplicity correction is applied.",
            "Literal source groups18/25 are preserved despite the documented paper/plant-file18/20 discrepancy; this analysis compares doses within groups and does not estimate a temperature effect.",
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
    for contrast, values in result["contrasts"].items():
        compact[contrast] = {}
        for scenario, data in values["scenarios"].items():
            compact[contrast][scenario] = {}
            for sex, panel in data["strata"].items():
                replay = panel["paired_family_joint_result"]
                compact[contrast][scenario][sex] = {
                    "n_families": replay["n_families"], "metrics": replay.get("metrics"),
                    "total_time_heavier_shorter_bootstrap_fraction": replay.get("mass_vs_time_joint_resampling", {}).get("allocation_to_eclosion_days", {}).get("bootstrap_mean_quadrant_fractions", {}).get("heavier_and_shorter"),
                }
    print("TITYRUS_DEVELOPMENT_SIZE", json.dumps({"status": result["status"], "contrasts": compact}, allow_nan=False))


if __name__ == "__main__":
    main()
