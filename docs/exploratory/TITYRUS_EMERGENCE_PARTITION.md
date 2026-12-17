# Timing and amount of recorded adult emergence

[Previous curves](TITYRUS_EMERGENCE_20261215.md) · [Estimates and pointwise intervals](../../results/tityrus_emergence/partition.csv) · [Published data](https://doi.org/10.5061/dryad.7m0cfxpvs)

Medium N brought adult mass forward by about two to three days relative to low N. Both earlier appearance and greater final output contributed to the difference after four weeks. The data leave their relative importance uncertain.

## Timing over the entire experiment

For each arm, average the family curves of cumulative mass per assigned larva with equal family weights. Divide by the last recorded total to obtain the fraction F(t). The centroid is the average day weighted by the increments of F. This estimates when the observed mass emerged, relative to assignment. It gives heavier adults more weight and includes differences in the composition of survivors. The count version weights eclosions by inverse family cell size. Neither assigns hypothetical emergence dates to larvae without recorded eclosion.

| Higher minus lower dose | Group | Mass centroid shift in days | Count centroid shift in days |
|---|---|---:|---:|
| Medium minus low | 18 | −3.37 [−5.09, −1.97] | −3.11 [−4.41, −1.89] |
| Medium minus low | 25 | −1.97 [−2.81, −1.12] | −2.65 [−3.67, −1.72] |
| High minus medium | 18 | +1.22 [0.46, 2.08] | +1.03 [0.27, 1.86] |
| High minus medium | 25 | −0.20 [−1.20, 0.83] | −0.15 [−0.96, 0.68] |

Counts use all 23 families. Mass uses paired screening as in the prior analysis, with 20/19 families for medium minus low and 21/19 for high minus medium in groups 18/25. Omit families with unweighed adults or inconsistent whole/part masses in either arm. Medium minus low remains earlier on the common 16-family mass panel (−2.91 and −2.08 days), which also excludes the family with the last event at day 59. The direct group 18 minus 25 difference in shifts on those families is −0.83 [−2.68, 0.83] days for medium minus low and +0.87 [−0.52, 2.36] for high minus medium. This post hoc check uses identical resamples across groups. The apparent high-dose delay in group 18 gives insufficient evidence of a difference between groups. Source labels remain literal.

## Four-week difference

Write B(t) = Q F(t), with Q the final recorded mass per assigned larva. For each treatment pair the timing component equals mean(Q) × difference in F(t). The amount component equals mean(F(t)) × difference in Q. These arithmetic means across arms split the product interaction equally. The components sum exactly to the observed contrast. Timing includes associations between mass and eclosion date. Final quantity reflects both numbers and adult size.

| Group | Day | Difference in mg per assigned larva | Timing | Amount |
|---|---:|---:|---:|---:|
| 18 | 28 | 7.25 | 4.34 [0.67, 7.81] | 2.91 [1.01, 4.87] |
| 25 | 28 | 7.57 | 5.30 [1.59, 9.18] | 2.27 [0.36, 4.21] |
| 18 | 35 | 8.35 | 3.88 [2.06, 5.71] | 4.48 [1.57, 7.30] |
| 25 | 35 | 5.23 | 0.99 [−0.74, 2.95] | 4.24 [0.70, 7.57] |

At day 28 timing minus amount is +1.43 [−3.19, 5.88] and +3.03 [−1.54, 7.78] mg. The point estimates of timing shares (60% and 70%) therefore do not establish dominance.

## Scope and replay

Exploratory reanalysis of the same cohort. Landmarks follow the earlier curves. Intervals are pointwise percentile intervals from 4,999 paired family resamples recomputing all normalizations, conditional on the observed experimental setting. They do not adjust for multiple comparisons. These summaries describe recorded output through day 59. Individual follow-up length, standing biomass, causal pathways, wastewater transfer and consumer demand cannot be inferred.

Run `python scripts/tityrus_emergence.py work/tityrus2021/source.zip replay` with the [original artifact](https://github.com/zuizui0223/gesui/actions/runs/49098480776). The script checks the decomposition and independently calculates each centroid from daily increments and the summed remaining fractions. Fraction fields range from zero to one. Day fields are in days. Other fields use mg per assigned larva or percentage points as indicated by measure.
