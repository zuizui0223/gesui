#!/usr/bin/env python3
"""Plot source-audited adult responses; retain distinct estimands and support."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def point(ax, x, ci, y, color, marker, label=None):
    ax.errorbar(x, y, xerr=[[x-ci[0]], [ci[1]-x]], fmt=marker, color=color,
                markersize=6, capsize=3, elinewidth=1.4, label=label)


def format_axis(ax):
    ax.axvline(0, color="#aab4bf", lw=1)
    ax.grid(axis="x", color="#e7ebef", lw=.8)
    ax.spines[["top", "right"]].set_visible(False)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    read = lambda n: json.loads((args.root/n).read_text())
    sex = read("TITYRUS_SEX_COMPOSITION_VERIFIED.json")
    compartments = read("TITYRUS_ADULT_COMPARTMENTS_VERIFIED.json")
    quality = read("TITYRUS_MASS_CONSISTENCY_VERIFIED.json")
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.titleweight": "bold", "axes.titlesize": 12,
                         "svg.hashsalt": "tityrus-adult-allocation-20261214"})
    fig = plt.figure(figsize=(12.7, 10.8), facecolor="white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.12], wspace=.45, hspace=.65)
    ax = fig.add_subplot(gs[0, :])
    labels = []
    for i, (group, sx) in enumerate((("18", "F"), ("18", "M"), ("25", "F"), ("25", "M"))):
        c = sex["contrasts"][group+":Medium N-Low N"]
        a = c["within_sex_paired_families"][sx]["paired_family_result"]
        b = c["paired_cell_mass_flag_family_omission_sensitivity"]["within_sex_paired_families"][sx]["paired_family_result"]
        labels.append(f"Group {group}, {'female' if sx == 'F' else 'male'}  ({a['n_families']}/{b['n_families']} families)")
        for v, offset, color, marker, label in ((a, .12, "#34536b", "o", "All complete recorded pairs"),
                                                (b, -.12, "#c17a2d", "s", "Affected paired families omitted")):
            m = v["metrics"]["conditional_adult_mass_difference_mg"]
            point(ax, m["family_equal_mean"], m["descriptive_paired_family_bootstrap_95"], 3-i+offset,
                  color, marker, label if i == 0 else None)
    format_axis(ax)
    ax.set_yticks(range(4), labels[::-1])
    ax.set_ylim(-.55, 3.7)
    ax.set_xlabel("Medium - Low N: mean adult fresh-mass difference (mg)")
    ax.set_title("A   Heavier surviving adults within each recorded sex", loc="left", pad=20)
    ax.legend(frameon=False, fontsize=9, ncol=2, loc="upper center", bbox_to_anchor=(.55, 1.02))

    ax = fig.add_subplot(gs[1, 0])
    body = compartments["scenarios"]["logical_plausibility_sensitivity"]["dose_comparisons"]
    labels = []
    styles = (("abdomen_dry_mass", "Dry abdomen", "#34536b", "D", .23),
              ("abdomen_fat_free_dry_mass", "Mass after extraction", "#2e8b80", "s", 0),
              ("source_abdominal_fat_mass", "Extracted mass", "#c17a2d", "o", -.23))
    for i, group in enumerate(("18", "25")):
        block = body[group+":Medium N-Low N"]["sex_equal_within_family"]
        labels.append(f"Group {group}\n{block['n_families']} families")
        for metric, label, color, marker, offset in styles:
            m = block["endpoints"][metric]
            point(ax, m["paired_family_equal_difference"], m["difference_family_bootstrap_95"], 1-i+offset,
                  color, marker, label if i == 0 else None)
    format_axis(ax)
    ax.set_yticks([0, 1], labels[::-1])
    ax.set_ylim(-.6, 1.6)
    ax.set_xlabel("Medium - Low N: abdominal mass difference (mg)")
    ax.set_title("B   Matched abdomen measurements", loc="left", pad=20)
    ax.legend(frameon=False, fontsize=9, loc="upper center", bbox_to_anchor=(.5, -.18))
    ax.text(.5, 1.01, "50:50 sex weighting within supported families", transform=ax.transAxes,
            ha="center", fontsize=8.7, color="#485866")

    ax = fig.add_subplot(gs[1, 1])
    keys = ["18:Medium N-Low N", "25:Medium N-Low N", "18:High N-Medium N", "25:High N-Medium N"]
    labels = ["18: Medium - Low", "25: Medium - Low", "18: High - Medium", "25: High - Medium"]
    styles = (("all_recorded_complete_pairs", "All recorded pairs", "#34536b", "o", .22),
              ("omit_families_flagged_in_compared_cells", "Flags in compared cells", "#c17a2d", "s", 0),
              ("omit_families_flagged_in_any_of_six_cells", "Flags in any of six cells", "#9070a2", "^", -.22))
    for i, key in enumerate(keys):
        for scenario, label, color, marker, offset in styles:
            m = quality["contrasts"][key]["scenarios"][scenario]["paired_family_accounting"]["metrics"]["output_difference_mg_per_assigned"]
            point(ax, m["family_equal_mean"], m["descriptive_paired_family_bootstrap_95"], 3-i+offset,
                  color, marker, label if i == 0 else None)
    format_axis(ax)
    ax.set_yticks(range(4), labels[::-1])
    ax.set_ylim(-.6, 3.6)
    ax.set_xlabel("Adult fresh-mass output difference (mg / assigned larva)")
    ax.set_title("C   Output under source-quality sensitivity", loc="left", pad=20)
    ax.legend(frameon=False, fontsize=9, loc="upper center", bbox_to_anchor=(.5, -.18))

    fig.suptitle("The low-to-medium dose benefit survives the adult-trait audit", fontsize=17,
                 fontweight="bold", x=.035, ha="left", y=.988)
    fig.text(.035, .95, "Lycaena tityrus | source data retained | descriptive 95% family-bootstrap intervals", fontsize=10, color="#46515b")
    fig.text(.035, .025,
             "A: sex-specific family panels concern measured surviving adults. B: smaller family subset with both sexes in both doses;\n"
             "group 25's 23-family dry-abdomen contrast remains uncertain. Extraction loss is a fat proxy, not fecundity or energy flux.\n"
             "C: initial-cohort denominators stay intact within retained paired families. Literal 18/25 labels are not recoded temperatures.\n"
             "Intervals are conditional on the realized host-plant/greenhouse experiment; source inconsistencies are not repaired.",
             fontsize=8.7, color="#46515b", va="bottom")
    fig.subplots_adjust(left=.235, right=.97, top=.88, bottom=.22)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out.with_suffix(".svg"), bbox_inches="tight", metadata={"Date": None})
    fig.savefig(args.out.with_suffix(".png"), bbox_inches="tight", dpi=180, metadata={"Software": "Matplotlib"})
    plt.close(fig)
    print("FIGURE", str(args.out.with_suffix(".svg")))


if __name__ == "__main__":
    main()
