#!/usr/bin/env python3
"""Render paired-family size/time and fresh-proportion contrasts from receipts."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np


STRATA = (("18", "F"), ("18", "M"), ("25", "F"), ("25", "M"))
COLORS = ("#315571", "#2b8c82", "#b56f24", "#8c6ca6")
RAW_COLOR = "#315571"
LOGICAL_COLOR = "#c47a26"
TIME_SCENARIO = "omit_families_flagged_in_compared_cells"
PROPORTION_SCENARIOS = ("raw_recorded_audit", "logical_plausibility_sensitivity")


def delta_and_ci(metric):
    return metric["family_equal_difference"], metric["descriptive_joint_family_bootstrap_95"]


def draw_size_time(ax, data, contrast, heading):
    points = []
    for (group, sex), color in zip(STRATA, COLORS):
        panel = data["contrasts"][f"{group}:{contrast}"]["scenarios"][TIME_SCENARIO]["strata"][sex]["paired_family_joint_result"]
        mass, mass_ci = delta_and_ci(panel["metrics"]["adult_mass_mg"])
        time, time_ci = delta_and_ci(panel["metrics"]["allocation_to_eclosion_days"])
        points.append((group, sex, panel["n_families"], time, time_ci, mass, mass_ci, color))
    xlo = min(0, *(p[4][0] for p in points))
    xhi = max(0, *(p[4][1] for p in points))
    ylo = min(0, *(p[6][0] for p in points))
    yhi = max(0, *(p[6][1] for p in points))
    xp = max(0.35, (xhi - xlo) * 0.15)
    yp = max(0.45, (yhi - ylo) * 0.12)
    ax.set_xlim(xlo - xp, xhi + xp)
    ax.set_ylim(ylo - yp, yhi + yp)
    xmin, xmax = ax.get_xlim()
    ymin, ymax = ax.get_ylim()
    ax.add_patch(Rectangle((xmin, 0), -xmin, ymax, facecolor="#eef5f3", edgecolor="none", zorder=0))
    ax.axvline(0, color="#aab4c0", lw=1)
    ax.axhline(0, color="#aab4c0", lw=1)
    ax.grid(color="#e4e8ee", lw=0.6, zorder=1)
    offsets = ((8, 13), (8, -20), (-8, 14), (-8, -21))
    for point, offset in zip(points, offsets):
        group, sex, n, time, time_ci, mass, mass_ci, color = point
        ax.errorbar(time, mass,
                    xerr=np.array([[time - time_ci[0]], [time_ci[1] - time]]),
                    yerr=np.array([[mass - mass_ci[0]], [mass_ci[1] - mass]]),
                    fmt="o", color=color, markersize=7, capsize=3, lw=1.3, zorder=3)
        ax.annotate(f"{group} {sex} (n={n})", (time, mass), xytext=offset,
                    textcoords="offset points", ha="left" if offset[0] > 0 else "right",
                    fontsize=10, color=color, zorder=10,
                    bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.82, "pad": 1.3})
    ax.set_title(heading, loc="left", fontweight="bold", fontsize=14, pad=14)
    ax.set_xlabel("Allocation-to-eclosion time difference (days)")
    ax.set_ylabel("Adult fresh-mass difference (mg)")
    ax.text(0.015, 0.985, "Shaded: heavier and shorter observed development", transform=ax.transAxes,
            va="top", fontsize=9, color="#52616b")
    ax.spines[["right", "top"]].set_visible(False)


def draw_proportions(ax, data):
    labels = []
    row = 0
    metric = "thorax_share_of_thorax_plus_abdomen_pct"
    for contrast, short in (("Medium N-Low N", "Medium - Low"), ("High N-Medium N", "High - Medium")):
        for group, sex in STRATA:
            counts = []
            for j, scenario in enumerate(PROPORTION_SCENARIOS):
                panel = data["scenarios"][scenario]["relative_panels"][f"{group}:{contrast}"][sex]
                value = panel["endpoints"][metric]
                delta = value["paired_family_equal_difference"]
                ci = value["difference_family_bootstrap_95"]
                y = row + (-0.12 if j == 0 else 0.12)
                ax.errorbar(delta, y, xerr=np.array([[delta-ci[0]], [ci[1]-delta]]),
                            fmt="o" if j == 0 else "s", color=RAW_COLOR if j == 0 else LOGICAL_COLOR,
                            markersize=6, capsize=3, lw=1.35,
                            label=("All recorded fresh tuples" if j == 0 else "Fresh-mass-consistent tuples") if row == 0 else None)
                counts.append(panel["n_families"])
            labels.append(f"{short}  |  {group} {sex}  ({counts[0]}/{counts[1]} families)")
            row += 1
    ax.set_yticks(range(len(labels)), labels)
    ax.set_ylim(len(labels)-0.45, -0.65)
    ax.axvline(0, color="#aab4c0", lw=1.3)
    ax.axhline(3.5, color="#ccd4dd", lw=0.8)
    ax.grid(axis="x", color="#e4e8ee", lw=0.7)
    ax.set_axisbelow(True)
    ax.set_xlabel("Change in thorax / (thorax + abdomen) fresh-mass fraction (percentage points)")
    ax.set_title("C   Relative thorax fraction within each sex", loc="left", fontweight="bold", fontsize=14, pad=14)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.29), ncol=2, frameon=False, fontsize=11)
    ax.spines[["right", "top"]].set_visible(False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    timing = json.loads((args.root / "TITYRUS_DEVELOPMENT_SIZE_VERIFIED.json").read_text())
    proportions = json.loads((args.root / "TITYRUS_RELATIVE_ALLOCATION_VERIFIED.json").read_text())
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "svg.hashsalt": "tityrus-size-time-allocation-20261214"})
    fig = plt.figure(figsize=(15.2, 13.8))
    upper = fig.add_gridspec(1, 2, left=0.08, right=0.975, top=0.88, bottom=0.59, wspace=0.25)
    lower = fig.add_gridspec(1, 1, left=0.31, right=0.975, top=0.44, bottom=0.19)
    draw_size_time(fig.add_subplot(upper[0, 0]), timing, "Medium N-Low N", "A   Medium minus low nitrogen")
    draw_size_time(fig.add_subplot(upper[0, 1]), timing, "High N-Medium N", "B   High minus medium nitrogen")
    draw_proportions(fig.add_subplot(lower[0, 0]), proportions)
    fig.suptitle("Adult proportions and developmental timing", x=0.025, y=0.982, ha="left", fontsize=22, fontweight="bold")
    fig.text(0.025, 0.946, "Lycaena tityrus | host-plant nitrogen treatments | descriptive 95% family-bootstrap intervals", fontsize=13, color="#4e5b66")
    fig.text(0.025, 0.018,
             "A-B: same measured adults for mass and time; families implicated by whole/part fresh-mass conflicts omitted from both arms.\n"
             "C: only fresh-mass completeness is required (520 recorded / 510 consistent adults); families are weighted equally.\n"
             "F/M denote recorded female/male adults. Literal groups 18/25 are not recoded temperatures.\n"
             "Observed survivors and treatment realization only; timing begins at treatment allocation. No flight, fecundity, or causal allocation inference.",
             fontsize=9.5, color="#4e5b66", va="bottom")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out.with_suffix(".png"), dpi=160, bbox_inches="tight")
    fig.savefig(args.out.with_suffix(".svg"), bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)
    print("FIGURE", args.out.with_suffix(".svg"))


if __name__ == "__main__":
    main()
