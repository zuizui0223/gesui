#!/usr/bin/env python3
"""Publication-style descriptive figure from the three pinned replay receipts."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def error_point(ax, value, interval, y, color, marker="o", label=None):
    ax.errorbar(value, y, xerr=[[value-interval[0]], [interval[1]-value]],
                fmt=marker, color=color, markersize=6, capsize=2.5,
                elinewidth=1.5, label=label)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True, help="Output stem without extension")
    args = p.parse_args()
    read = lambda name: json.loads((args.root / name).read_text())
    adult = read("TITYRUS_OUTPUT_COMPONENTS_VERIFIED.json")
    nutrition = read("TITYRUS_NUTRITION_IDENTITY_VERIFIED.json")
    helle = read("HELLE_FEEDING_WINDOWS_VERIFIED.json")
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.titlesize": 12, "axes.titleweight": "bold",
                         "axes.spines.top": False, "axes.spines.right": False,
                         "svg.hashsalt": "gesui-lycaena-20261214"})
    fig = plt.figure(figsize=(12, 10.2), facecolor="white")
    grid = fig.add_gridspec(2, 2, height_ratios=[1.12, 1], wspace=.42, hspace=.59)
    ax = fig.add_subplot(grid[0, :])
    labels = ["Group 18: Medium - Low (22 families)",
              "Group 25: Medium - Low (23 families)",
              "Group 18: High - Medium (23 families)",
              "Group 25: High - Medium (23 families)"]
    keys = ["18:Medium N-Low N", "25:Medium N-Low N", "18:High N-Medium N", "25:High N-Medium N"]
    components = [("output_difference_mg_per_assigned", "Total output", "#323c46", "D", .22),
                  ("eclosion_component_mg_per_assigned", "Eclosion component", "#167c92", "o", 0),
                  ("conditional_mass_component_mg_per_assigned", "Adult mass component", "#c88124", "s", -.22)]
    for i, key in enumerate(keys):
        metrics = adult["contrasts"][key]["paired_family_accounting"]["metrics"]
        for metric, label, color, marker, offset in components:
            m = metrics[metric]
            error_point(ax, m["family_equal_mean"], m["descriptive_paired_family_bootstrap_95"],
                        3-i+offset, color, marker, label if i == 0 else None)
    ax.axvline(0, color="#b9c0c7", lw=1)
    ax.set_yticks(range(4), labels[::-1])
    ax.set_xlabel("Change in adult fresh mass per assigned larva (mg)")
    ax.set_title("A   Adult output: exact accounting within maternal families", loc="left", pad=18)
    ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(.57, 1.03), fontsize=9)
    ax.set_ylim(-.65, 3.75)
    ax.grid(axis="x", color="#e9edf1", zorder=0)

    ax = fig.add_subplot(grid[1, 0])
    keys = ["18:mid-low", "18:high-mid", "25:mid-low", "25:high-mid"]
    labels = ["18: Medium - Low", "18: High - Medium", "25: Medium - Low", "25: High - Medium"]
    scenarios = [("all_recorded_rows", "record_equal", "All records", "#303d4b", "o", .22),
                 ("all_recorded_rows", "equal_sex_source_labels", "Equal sex weights", "#9b4a7b", "s", 0),
                 ("exclude_any_index_identity_gt5pct", "record_equal", "Exclude flagged rows", "#4a8e65", "^", -.22)]
    for i, key in enumerate(keys):
        for scenario, basis, label, color, marker, offset in scenarios:
            result = nutrition["sensitivity"][scenario]["contrasts"][key][basis]
            error_point(ax, result["percent_change"]["ratio_of_means"], result["conditional_individual_bootstrap_95_pct"]["ratio_of_means"],
                        3-i+offset, color, marker, label if i == 0 else None)
    ax.axvline(0, color="#b9c0c7", lw=1)
    ax.set_yticks(range(4), labels[::-1])
    ax.set_xlabel("Change in mean gain / mean intake (%)")
    ax.set_title("B   Recorded gain/intake sensitivity", loc="left", pad=18)
    ax.legend(frameon=False, fontsize=8.7, loc="upper center", bbox_to_anchor=(.5, -0.20), ncol=1)
    ax.set_ylim(-.55, 3.55)
    ax.grid(axis="x", color="#e9edf1", zorder=0)

    ax = fig.add_subplot(grid[1, 1])
    for i, key in enumerate(("T1-C", "T2-T1")):
        raw = helle["windows"]["visit_9"]["contrasts"][key]["food"]
        adj = helle["visit_9_body_mass_conditional_sensitivity"]["contrasts"][key]
        error_point(ax, raw["percent_change"], raw["percent_change_individual_bootstrap_95"], 1-i+.14,
                    "#167c92", "o", "Raw arithmetic means" if i == 0 else None)
        error_point(ax, adj["percent_change"], adj["percent_change_individual_bootstrap_95"], 1-i-.14,
                    "#9b4a7b", "s", "Mass-conditional geometric means" if i == 0 else None)
    ax.axvline(0, color="#b9c0c7", lw=1)
    ax.set_yticks([0, 1], ["T2 - T1", "T1 - Control"])
    ax.set_xlabel("Difference in food intake (%)")
    ax.set_title("C   Helle: common ordinal visit 9", loc="left", pad=18)
    ax.legend(frameon=False, fontsize=8.7, loc="upper center", bbox_to_anchor=(.5, -.20))
    ax.set_ylim(-.6, 1.6)
    ax.grid(axis="x", color="#e9edf1", zorder=0)
    fig.suptitle("Nutrient response depends on the measured endpoint", fontsize=17, fontweight="bold", x=.04, ha="left", y=.988)
    fig.text(.04, .948, "Lycaena source reanalysis | fixed deposited data | descriptive 95% bootstrap intervals", fontsize=10, color="#46515b")
    fig.text(.04, .022, "A: arithmetic components, not causal mediation. B: source-relative fresh-equivalent quantities, not dry conversion efficiency.\n"
                          "C: current mass is post-treatment; raw and conditional ratios have different estimands.\n"
                          "Groups 18/25 retain disputed source labels; intervals do not represent independent plant-tray or greenhouse replication.",
             fontsize=8.6, color="#46515b", va="bottom")
    fig.subplots_adjust(left=.25, right=.97, top=.88, bottom=.20)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out.with_suffix(".svg"), metadata={"Date": None}, bbox_inches="tight")
    fig.savefig(args.out.with_suffix(".png"), dpi=180, metadata={"Software": "Matplotlib"}, bbox_inches="tight")
    plt.close(fig)
    print("FIGURE", str(args.out.with_suffix(".svg")))


if __name__ == "__main__":
    main()
