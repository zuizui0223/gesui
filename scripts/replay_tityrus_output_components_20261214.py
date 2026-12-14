#!/usr/bin/env python3
"""Exact, paired-family accounting of Lycaena tityrus adult mass output.

The source is pinned, and no nutritional-table IDs are joined. All quantities
below describe the observation period, conditional on the source plant and
greenhouse treatment realization. This is an arithmetic decomposition, not a
causal mediation analysis or an estimate of lifetime reproductive fitness.

For a complete family/treatment cell, Y = s * mu, where s is eclosion/assigned
and mu is the mean fresh adult mass among eclosed individuals. Within a pair:
  delta Y = mean(mu_A, mu_B) * delta s + mean(s_A, s_B) * delta mu.
The family-pair components are averaged only after the identity is checked.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import random
import statistics
import zipfile
from collections import defaultdict
from pathlib import Path

ARCHIVE_SHA256 = "d871ff0aa2092ca205665c0254aa61bb047a3da8cf53819bb96ed9f44f25eb2a"
SOURCE_SHA256 = {
    "1_Butterfly_Species_performance.csv": "9b298e8b95a661cdd5d9b0d80cd5a1a92ecbacca638d8ff55cf8cd45b9dae3f7",
    "5_Survival_data.csv": "ad239370996643a195ed8d2f9fbaa604ee85f17ac21b1202b641d8572999a131",
}
DOSES = ("Low N", "Medium N", "High N")
TEMPERATURE_LABELS = ("18", "25")
EXPECTED_CELLS = {(t, d) for t in TEMPERATURE_LABELS for d in DOSES}
BOOTSTRAP_REPLICATES = 4999
SEED = 20261214
COMPONENT_KEYS = (
    "output_difference_mg_per_assigned",
    "eclosion_component_mg_per_assigned",
    "conditional_mass_component_mg_per_assigned",
    "eclosion_probability_difference",
    "conditional_adult_mass_difference_mg",
)


def absent(value):
    return value is None or str(value).strip().lower() in {"", "na", "nan", "null", "."}


def number(value):
    if absent(value):
        return None
    parsed = float(value)
    if not math.isfinite(parsed):
        raise ValueError("Nonfinite source value")
    return parsed


def percentile_interval(values):
    ordered = sorted(values)
    return [ordered[int(0.025 * (len(ordered) - 1))], ordered[int(0.975 * (len(ordered) - 1))]]


def read_sources(root):
    archive = root / "tityrus2021" / "source.zip"
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE_SHA256:
        raise ValueError("Source archive SHA256 mismatch")
    tables = {}
    with zipfile.ZipFile(archive) as zf:
        for name, digest in SOURCE_SHA256.items():
            members = [member for member in zf.namelist() if Path(member).name == name]
            if len(members) != 1:
                raise ValueError("Missing or duplicate source member: " + name)
            raw = zf.read(members[0])
            if hashlib.sha256(raw).hexdigest() != digest:
                raise ValueError("Source member SHA256 mismatch: " + name)
            tables[name] = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    return tables


def prepare_rows(tables):
    rows = tables["1_Butterfly_Species_performance.csv"]
    if len(rows) != 660 or len({row["Sample"] for row in rows}) != 660:
        raise ValueError("Expected 660 uniquely identified assigned individuals")
    records = []
    for row in rows:
        pupated = not absent(row["Day.of.pupation"])
        eclosed = not absent(row["Day.of.adult.eclosion"])
        larval_death = not absent(row["Day.of.larval.death"])
        pupal_death = not absent(row["Day.of.pupal.death"])
        diapause = not absent(row["Day.of.diapause"])
        mass = number(row["Adult.mass_mg"])
        if absent(row["Family"]):
            raise ValueError("Missing maternal family")
        if eclosed and not pupated:
            raise ValueError("Eclosion without pupation")
        if mass is not None and (mass <= 0 or not eclosed):
            raise ValueError("Adult mass/stage discrepancy")
        if sum((pupated, larval_death, diapause)) != 1:
            raise ValueError("Nonexclusive or unrecorded larval fate")
        if pupated and sum((eclosed, pupal_death)) != 1:
            raise ValueError("Nonexclusive or unrecorded pupal fate")
        records.append({
            "id": row["Sample"], "family": row["Family"],
            "cell": (row["Plant.temperature"], row["Plant.nitrogen"]),
            "eclosed": int(eclosed), "pupated": int(pupated),
            "diapause": int(diapause), "adult_mass": mass,
        })
    return records


def summarize(records):
    assigned = len(records)
    adults = sum(record["eclosed"] for record in records)
    masses = [record["adult_mass"] for record in records if record["adult_mass"] is not None]
    missing = [record["id"] for record in records if record["eclosed"] and record["adult_mass"] is None]
    complete = not missing
    total = math.fsum(masses)
    return {
        "assigned": assigned, "pupated": sum(record["pupated"] for record in records),
        "eclosed": adults, "diapause": sum(record["diapause"] for record in records),
        "measured_adults": len(masses), "unweighed_adult_ids": missing,
        "complete_output": complete,
        "eclosion_probability": adults / assigned,
        "recorded_adult_mass_sum_mg": total,
        "recorded_output_lower_bound_mg_per_assigned": total / assigned,
        "adult_output_mg_per_assigned": total / assigned if complete else None,
        "conditional_adult_mean_mass_mg": total / adults if complete and adults else None,
    }


def reconcile_survival(tables, cells):
    expected = {}
    section = None
    stages = ("Larval survival", "pupal survival", "Total survival rate")
    for row in tables["5_Survival_data.csv"]:
        if row["Life stage"] in stages and absent(row["Plant T"]):
            section = row["Life stage"]
        if not absent(row["Plant T"]) and not absent(row["Plant N"]):
            if section is None:
                raise ValueError("Unknown survival section")
            key = (row["Plant T"], row["Plant N"])
            if section in expected.setdefault(key, {}):
                raise ValueError("Duplicate survival cell")
            expected[key][section] = int(row["Alive"])
    if set(expected) != EXPECTED_CELLS:
        raise ValueError("Unexpected published survival cells")
    for key, metrics in cells.items():
        if set(expected[key]) != set(stages):
            raise ValueError("Missing survival section")
        actual = {
            "Larval survival": metrics["pupated"],
            "pupal survival": metrics["eclosed"],
            "Total survival rate": metrics["eclosed"],
        }
        if actual != expected[key]:
            raise ValueError("Individual stage counts do not reconcile: " + str(key))


def components(target, reference):
    if not target["complete_output"] or not reference["complete_output"]:
        raise ValueError("Cannot decompose an incomplete adult output")
    sa, sb = target["eclosion_probability"], reference["eclosion_probability"]
    ma, mb = target["conditional_adult_mean_mass_mg"], reference["conditional_adult_mean_mass_mg"]
    if ma is None or mb is None:
        raise ValueError("Conditional adult mass is undefined when no adult ecloses")
    ya, yb = target["adult_output_mg_per_assigned"], reference["adult_output_mg_per_assigned"]
    values = {
        "output_difference_mg_per_assigned": ya - yb,
        "eclosion_component_mg_per_assigned": (ma + mb) / 2 * (sa - sb),
        "conditional_mass_component_mg_per_assigned": (sa + sb) / 2 * (ma - mb),
        "eclosion_probability_difference": sa - sb,
        "conditional_adult_mass_difference_mg": ma - mb,
    }
    errors = [abs(ya - sa * ma), abs(yb - sb * mb),
              abs(values[COMPONENT_KEYS[0]] - values[COMPONENT_KEYS[1]] - values[COMPONENT_KEYS[2]])]
    if max(errors) > 1e-10:
        raise ValueError("Exact output accounting identity failed")
    values["identity_error_mg_per_assigned"] = max(errors)
    return values


def summarize_paired_components(family_components):
    n = len(family_components)
    if n < 2:
        return {"status": "HOLD_FEWER_THAN_TWO_COMPLETE_FAMILY_PAIRS", "n_families": n}
    vectors = [[row[key] for key in COMPONENT_KEYS] for row in family_components]
    means = [math.fsum(vector[j] for vector in vectors) / n for j in range(len(COMPONENT_KEYS))]
    rng = random.Random(SEED)
    bootstraps = []
    for _ in range(BOOTSTRAP_REPLICATES):
        draw = rng.choices(vectors, k=n)
        bootstraps.append([math.fsum(vector[j] for vector in draw) / n for j in range(len(COMPONENT_KEYS))])
    bootstrap_error = max(abs(values[0] - values[1] - values[2]) for values in bootstraps)
    if bootstrap_error > 1e-10:
        raise ValueError("Joint family bootstrap broke accounting identity")
    summaries = {}
    for j, key in enumerate(COMPONENT_KEYS):
        loo = [(n * means[j] - vector[j]) / (n - 1) for vector in vectors]
        summaries[key] = {
            "family_equal_mean": means[j],
            "descriptive_paired_family_bootstrap_95": percentile_interval([row[j] for row in bootstraps]),
            "leave_one_family_out_range": [min(loo), max(loo)],
            "leave_one_family_out_positive_n": sum(value > 0 for value in loo),
            "leave_one_family_out_negative_n": sum(value < 0 for value in loo),
            "observed_family_pair_positive_n": sum(vector[j] > 0 for vector in vectors),
            "observed_family_pair_negative_n": sum(vector[j] < 0 for vector in vectors),
            "observed_family_pair_zero_n": sum(vector[j] == 0 for vector in vectors),
        }
    return {
        "status": "EXECUTED_EXACT_PAIRED_FAMILY_ACCOUNTING", "n_families": n,
        "metrics": summaries, "max_bootstrap_identity_error_mg_per_assigned": bootstrap_error,
        "max_observed_family_identity_error_mg_per_assigned": max(row["identity_error_mg_per_assigned"] for row in family_components),
    }


def missing_mass_sensitivity(targets, references, observed_mass_range):
    """Affine all-family output contrast as a function of the one unknown mass.

    No missing measurement is filled in the input or primary complete-pair
    analysis. Observed minimum/maximum are sensitivity scenarios, not bounds
    on the missing adult's actual mass.
    """
    missing_ids = sorted({identifier for records in (targets, references)
                          for values in records.values() for identifier in values["unweighed_adult_ids"]})
    if not missing_ids:
        return {"status": "NOT_NEEDED_COMPLETE_OUTPUT"}
    if len(missing_ids) != 1:
        return {"status": "HOLD_MORE_THAN_ONE_UNKNOWN_MASS", "missing_ids": missing_ids}
    if set(targets) != set(references):
        raise ValueError("Missing-mass sensitivity requires the same family support")
    terms = []
    for family in sorted(targets):
        a, b = targets[family], references[family]
        intercept = a["recorded_adult_mass_sum_mg"] / a["assigned"] - b["recorded_adult_mass_sum_mg"] / b["assigned"]
        slope = len(a["unweighed_adult_ids"]) / a["assigned"] - len(b["unweighed_adult_ids"]) / b["assigned"]
        terms.append((intercept, slope))
    n = len(terms)
    intercept = math.fsum(term[0] for term in terms) / n
    slope = math.fsum(term[1] for term in terms) / n
    rng = random.Random(SEED)
    draws = []
    for _ in range(BOOTSTRAP_REPLICATES):
        draw = rng.choices(terms, k=n)
        draws.append((math.fsum(term[0] for term in draw) / n,
                      math.fsum(term[1] for term in draw) / n))
    scenarios = []
    for assumed_mass in observed_mass_range:
        scenarios.append({
            "assumed_missing_mass_mg": assumed_mass,
            "all_family_mean_output_difference_mg_per_assigned": intercept + slope * assumed_mass,
            "descriptive_paired_family_bootstrap_95": percentile_interval([a + b * assumed_mass for a, b in draws]),
        })
    return {
        "status": "SCENARIO_ANALYSIS_NOT_AN_IDENTIFIED_FULL_COHORT_ESTIMATE",
        "unknown_adult_id": missing_ids[0], "n_families": n,
        "affine_output_difference_intercept_mg_per_assigned_at_unknown_mass_zero": intercept,
        "affine_output_difference_slope_per_mg_unknown_mass": slope,
        "mass_mg_at_which_mean_contrast_is_zero": -intercept / slope if slope else None,
        "observed_adult_mass_range_used_only_for_scenarios_mg": list(observed_mass_range),
        "scenarios": scenarios,
        "boundary": "The observed mass range is not a bound on the missing value; no finite upper bound is assumed. Primary decomposition omits the incomplete family pair.",
    }


def analyze(root):
    tables = read_sources(root)
    records = prepare_rows(tables)
    by_cell = defaultdict(list)
    by_family = defaultdict(list)
    for record in records:
        by_cell[record["cell"]].append(record)
        by_family[record["cell"] + (record["family"],)].append(record)
    if set(by_cell) != EXPECTED_CELLS or any(len(values) != 110 for values in by_cell.values()):
        raise ValueError("Expected six cells of 110 assigned larvae")
    families = sorted({record["family"] for record in records})
    if len(families) != 23:
        raise ValueError("Expected 23 maternal families")
    cells = {key: summarize(values) for key, values in by_cell.items()}
    family_cells = {key: summarize(values) for key, values in by_family.items()}
    if set(family_cells) != {(t, d, f) for t, d in EXPECTED_CELLS for f in families}:
        raise ValueError("Not all maternal families occur in every source treatment")
    reconcile_survival(tables, cells)
    masses = [record["adult_mass"] for record in records if record["adult_mass"] is not None]
    mass_range = (min(masses), max(masses))
    contrasts = {}
    for temperature in TEMPERATURE_LABELS:
        for target_dose, reference_dose in ((DOSES[1], DOSES[0]), (DOSES[2], DOSES[1]), (DOSES[2], DOSES[0])):
            key = f"{temperature}:{target_dose}-{reference_dose}"
            target_cell, reference_cell = cells[(temperature, target_dose)], cells[(temperature, reference_dose)]
            target_families = {family: family_cells[(temperature, target_dose, family)] for family in families}
            reference_families = {family: family_cells[(temperature, reference_dose, family)] for family in families}
            pairs, exclusions = [], []
            for family in families:
                a, b = target_families[family], reference_families[family]
                if not a["complete_output"] or not b["complete_output"]:
                    exclusions.append({"family": family, "reason": "UNWEIGHED_ECLOSED_ADULT",
                                       "ids": a["unweighed_adult_ids"] + b["unweighed_adult_ids"]})
                    continue
                if a["conditional_adult_mean_mass_mg"] is None or b["conditional_adult_mean_mass_mg"] is None:
                    exclusions.append({"family": family, "reason": "CONDITIONAL_MASS_UNDEFINED_NO_ECLOSED_ADULT"})
                    continue
                pairs.append({"family": family, "target_assigned": a["assigned"], "reference_assigned": b["assigned"],
                              "target_eclosed": a["eclosed"], "reference_eclosed": b["eclosed"], **components(a, b)})
            pooled = components(target_cell, reference_cell) if target_cell["complete_output"] and reference_cell["complete_output"] else {
                "status": "HOLD_UNWEIGHED_ECLOSED_ADULT", "unweighed_ids": target_cell["unweighed_adult_ids"] + reference_cell["unweighed_adult_ids"]}
            contrasts[key] = {
                "literal_temperature_group": temperature, "target_dose": target_dose, "reference_dose": reference_dose,
                "paired_family_accounting": summarize_paired_components(pairs),
                "excluded_family_pairs": exclusions, "family_components": pairs,
                "pooled_assigned_individual_accounting": pooled,
                "missing_mass_sensitivity": missing_mass_sensitivity(target_families, reference_families, mass_range),
            }
    missing_records = [{"id": record["id"], "family": record["family"], "cell": list(record["cell"])}
                       for record in records if record["eclosed"] and record["adult_mass"] is None]
    return {
        "status": "SOURCE_RECONCILED_EXACT_OUTPUT_COMPONENTS_VERIFIED",
        "source": {"paper_doi": "10.1002/ecs2.3891", "data_doi": "10.5061/dryad.7m0cfxpvs",
                   "dryad_version": 3, "dryad_api_version": 146617, "source_run": 49098480776,
                   "archive_sha256": ARCHIVE_SHA256, "member_sha256": SOURCE_SHA256},
        "design": {"assigned_larvae": 660, "assigned_per_cell": 110, "maternal_families": len(families),
                   "family_ids": families, "source_survival_tables_reconciled": True,
                   "unweighed_adults": missing_records,
                   "family_cell_assigned_count_range": [min(len(values) for values in by_family.values()), max(len(values) for values in by_family.values())],
                   "family_counts_balanced_across_six_cells": all(len({family_cells[(t, d, f)]["assigned"] for t, d in EXPECTED_CELLS}) == 1 for f in families)},
        "estimand": {
            "primary": "Equal-weight mean of within-maternal-family dose differences in adult fresh mass per assigned larva, using complete same-family pairs only.",
            "identity": "Delta Y_f = ((mu_Af+mu_Bf)/2)*(s_Af-s_Bf) + ((s_Af+s_Bf)/2)*(mu_Af-mu_Bf)",
            "definitions": "s = eclosed / assigned; mu = mean measured fresh adult mass among eclosed; Y = total fresh adult mass / assigned. Non-eclosed adults contribute zero within the observed period; diapause is not death.",
            "bootstrap": "Resample paired maternal families; use each same bootstrap draw for every component. Percentile intervals are descriptive, conditional on the realized plant and greenhouse treatment settings.",
            "bootstrap_replicates": BOOTSTRAP_REPLICATES, "random_seed": SEED,
        },
        "cells": {str(key): values for key, values in cells.items()},
        "contrasts": contrasts,
        "boundary": [
            "This post-result decomposition is an exact accounting identity, not independent evidence of a causal survival or body-size pathway.",
            "Conditional adult mass is measured among survivors and includes any survivor-selection or sex-composition changes.",
            "No nutritional-table ID join is used. The 60-row nutrition sample and 660-row cohort remain separate endpoints pending biological linkage validation.",
            "Literal butterfly-source temperature labels 18/25 are preserved; paper/plant-file labels 18/20 conflict. No temperature causal contrast or relabeling.",
            "The missing adult's unknown mass is not set to zero in the primary output or decomposition. Recorded sums are explicitly lower bounds; incomplete family pairs are omitted.",
            "The primary family-equal estimand differs from pooled assigned-larva output. Averaging family-level factors separately generally does not preserve their product; components are computed before averaging.",
            "Maternal-family resampling does not include uncertainty in host plants, fertilizer/greenhouse implementations, or independent experiments; no population-level meta-effect or wastewater causality.",
            "Unadjusted exploratory intervals are not multiplicity-adjusted confirmatory tests or proof of an optimal nitrogen dose.",
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True, help="Acquired lycaenid source directory")
    parser.add_argument("--out", type=Path, required=True, help="JSON result path")
    args = parser.parse_args()
    result = analyze(args.root)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    compact = {key: {"n_families": values["paired_family_accounting"]["n_families"],
                     "metrics": values["paired_family_accounting"]["metrics"]}
               for key, values in result["contrasts"].items()}
    print("TITYRUS_OUTPUT_COMPONENTS", json.dumps({"status": result["status"], "contrasts": compact}, allow_nan=False))


if __name__ == "__main__":
    main()
