#!/usr/bin/env python3
"""Whole-adult output sensitivity to contradictory whole/part fresh masses.

The contradictory tuple does not identify which field is wrong. Preserve the
all-recorded analysis and omit complete paired families only as diagnostics.
Never remove an adult from the initial-cohort denominator or guess a decimal.
"""
import argparse
import json
from collections import defaultdict
from pathlib import Path

from replay_tityrus_output_components_20261214 import (
    ARCHIVE_SHA256, SOURCE_SHA256, DOSES, TEMPERATURE_LABELS, EXPECTED_CELLS,
    number, read_sources, prepare_rows, summarize, reconcile_survival,
    components, summarize_paired_components,
)

TOLERANCE_MG = 0.15


def analyze(root):
    tables = read_sources(root)
    raw_rows = tables["1_Butterfly_Species_performance.csv"]
    records = prepare_rows(tables)
    raw_lookup = {r["Sample"]: r for r in raw_rows}
    by_cell, by_family = defaultdict(list), defaultdict(list)
    bad_families_by_cell = defaultdict(set)
    flagged = []
    for r in records:
        by_cell[r["cell"]].append(r)
        by_family[r["cell"] + (r["family"],)].append(r)
        if not r["eclosed"]:
            continue
        raw = raw_lookup[r["id"]]
        whole, abdomen, thorax = [number(raw[k]) for k in ("Adult.mass_mg", "Ab.fresh.mass_mg", "Th.fresh.mass_mg")]
        if None in (whole, abdomen, thorax):
            continue
        excess = abdomen + thorax - whole
        if excess > TOLERANCE_MG + 1e-10:
            flagged.append({"id": r["id"], "family": r["family"], "cell": list(r["cell"]),
                            "whole_fresh_mg": whole, "abdomen_fresh_mg": abdomen,
                            "thorax_fresh_mg": thorax, "parts_minus_whole_mg": excess})
            bad_families_by_cell[r["cell"]].add(r["family"])
    if set(by_cell) != EXPECTED_CELLS or any(len(v) != 110 for v in by_cell.values()):
        raise ValueError("Unexpected assigned cohort cells")
    cells = {k: summarize(v) for k, v in by_cell.items()}
    reconcile_survival(tables, cells)
    families = sorted({r["family"] for r in records})
    global_flagged_families = set().union(*bad_families_by_cell.values())
    f_cells = {k: summarize(v) for k, v in by_family.items()}
    if len(families) != 23 or set(f_cells) != {(t, d, f) for t, d in EXPECTED_CELLS for f in families}:
        raise ValueError("Unexpected family support")
    contrasts = {}
    for t in TEMPERATURE_LABELS:
        for a, b in ((DOSES[1], DOSES[0]), (DOSES[2], DOSES[1]), (DOSES[2], DOSES[0])):
            pair_flags = bad_families_by_cell[(t, a)] | bad_families_by_cell[(t, b)]
            complete_pairs, incomplete = [], []
            for family in families:
                target, ref = f_cells[(t, a, family)], f_cells[(t, b, family)]
                if not target["complete_output"] or not ref["complete_output"]:
                    incomplete.append({"family": family, "ids": target["unweighed_adult_ids"] + ref["unweighed_adult_ids"]})
                    continue
                complete_pairs.append({"family": family, **components(target, ref)})
            scenarios = {}
            for label, excluded in (("all_recorded_complete_pairs", set()),
                                    ("omit_families_flagged_in_compared_cells", pair_flags),
                                    ("omit_families_flagged_in_any_of_six_cells", global_flagged_families)):
                kept = [p for p in complete_pairs if p["family"] not in excluded]
                scenarios[label] = {"excluded_flagged_families": sorted({p["family"] for p in complete_pairs} & excluded),
                                    "retained_families": [p["family"] for p in kept],
                                    "paired_family_accounting": summarize_paired_components(kept)}
            contrasts[f"{t}:{a}-{b}"] = {"literal_group": t, "target": a, "reference": b,
                                          "unweighed_adult_family_exclusions": incomplete,
                                          "scenarios": scenarios}
    return {
        "status": "EXECUTED_WHOLE_PART_MASS_FAMILY_OMISSION_SENSITIVITY",
        "source": {"doi": "10.5061/dryad.7m0cfxpvs", "version": 3, "archive_sha256": ARCHIVE_SHA256,
                   "member_sha256": SOURCE_SHA256},
        "audit": {"assigned_larvae": len(records), "eclosed": sum(r["eclosed"] for r in records),
                  "maternal_families": len(families), "survival_tables_reconciled": True,
                  "flag_rule": "abdomen fresh mass + thorax fresh mass exceeds whole-adult fresh mass by more than 0.15 mg",
                  "rounding_allowance_mg": TOLERANCE_MG,
                  "rounding_note": "Three masses recorded to one decimal allow at most 3*0.05 mg discrepancy from rounding alone; observed minimum excess is 1.9 mg.",
                  "flagged_eclosed_rows": flagged,
                  "flagged_individual_n": len(flagged), "flagged_families": sorted(global_flagged_families),
                  "flagged_families_by_cell": {str(k): sorted(v) for k, v in bad_families_by_cell.items()}},
        "contrasts": contrasts,
        "boundary": [
            "A whole/part inconsistency identifies an incompatible tuple, not which measurement is wrong. These omissions are diagnostic sensitivities, not repaired or validated data.",
            "All-recorded results are retained. Removal operates on both cells of a maternal-family contrast; assigned denominators within retained cells are unchanged.",
            "Incomplete adult-mass family pairs remain excluded independently of the source inconsistency flags. No unweighed adult is assigned zero mass.",
            "The six-cell omission scenario fixes a common family set across contrasts. It is more restrictive and changes the sampled family population.",
            "Chemical percent errors are not used to exclude unrelated body-mass outcomes; this sensitivity is specific to whole/part fresh-mass inconsistencies.",
            "Intervals are descriptive paired-family bootstraps conditional on the observed host-plant/greenhouse realization, not independent treatment replication or multiplicity-adjusted tests.",
            "Accounting components are not causal mediation; conditional adult mass can include survivor and sex composition.",
            "Literal 18/25 source groups are unchanged; no absolute temperature contrast, individual nutrition join, fecundity, lifetime fitness, or wastewater causal claim."]}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    result = analyze(args.root)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    summary = {k: {label: {"n_families": s["paired_family_accounting"]["n_families"],
                           **s["paired_family_accounting"]["metrics"]["output_difference_mg_per_assigned"]}
                   for label, s in v["scenarios"].items()} for k, v in result["contrasts"].items()}
    print("TITYRUS_MASS_CONSISTENCY", json.dumps({"status": result["status"],
          "flagged_individual_n": result["audit"]["flagged_individual_n"], "contrasts": summary}, allow_nan=False))


if __name__ == "__main__":
    main()
