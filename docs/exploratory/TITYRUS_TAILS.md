# Faster pupation and greater variation in pupal mass

In source group 18, 84 of 110 medium-N larvae pupated by day 21 compared with 67 of 110 low-N larvae. Only six versus 25 pupated later (−17.27 percentage points, 95% interval −27.53 to −8.18). The remaining outcomes were 15 versus 16 larval deaths and five versus two diapauses. By day 28 both arms reached 90 pupations. Final totals were 90 versus 92. The primary change was timing. Group 25 also had fewer late pupations (11 versus 28). Day 21 is an illustrative three-week cut, selected during exploration.

## Distribution of completed larval durations

| Group 18 | Low | Medium | Difference | Mother-adjusted difference |
|---|---:|---:|---:|---:|
|10th percentile|15|14|−1|−1|
|Median|18|16|−2|−2|
|90th percentile|26|21|−5|−3|

The central 80% span fell from 11 to 7 days (change −4, interval −6 to −1), unchanged on excluding family 48. After maternal fixed effects, the upper versus lower quantile contrast was −2 days (−5 to +1). The marginal distribution contracted, but individual catch-up cannot be inferred from different larvae. At high N the span was 10 days. In group 25 it changed from 9 to 8 days under medium versus low (−5 to +2 for the change).

## Timing and mass

Among 21 mothers with at least two pupators per dose (87 individuals each), mean absolute sibling differences changed as follows.

| Variable | Low | Medium | Change (95% interval) |
|---|---:|---:|---:|
|Larval duration (days)|4.77|2.90|−1.87 (−3.42, −0.50)|
|Pupal mass (mg)|12.90|17.73|+4.84 (+1.77, +8.16)|
|Reported growth rate|0.0525|0.0472|−0.0053 (−0.0183, +0.0076)|

Relative to each family-by-dose mean, mass gaps increased 2.88 percentage points and time gaps decreased 5.86 points. Their paired divergence was +8.74 points (+2.03 to +15.50). With sex matched within 17 mothers among sexed adults the mass gap change was +3.62 mg (−3.08 to +10.46). Group 25 showed no comparable increase (−3.93 mg, −9.16 to +1.22). Growth rate equals log pupal mass divided by duration to rounding for all 537 pupators. It cannot provide independent evidence for a growth mechanism. Observed pupal mass cannot establish a physiological size threshold.

## Reproduction

Run `python scripts/tityrus_tails.py work/tityrus2021/source.zip replay` with the [experiment archive](https://doi.org/10.5061/dryad.7m0cfxpvs). [Results](../../results/tityrus_emergence/tails.csv) retain all assignments for cumulative incidence and distinguish death and diapause. Pupation includes subsequent pupal deaths. Individual durations end at pupation. The unobserved duration of larvae lost earlier remains unidentified.

Marginal quantiles invert the empirical CDF. For fixed-effect quantile regression, profile out one intercept per mother at each candidate day shift, taking the midpoint of the minimizing interval on the integer breakpoint grid. The family_qr rows compare zero with the slope, except the last compares lower and upper slopes. Small family sizes limit conditional estimates. Random-intercept Gaussian models profile ML over a variance ratio grid for mean duration and mass. Refit fixed effects with that ratio held fixed in resamples. Within-family gaps weight mothers equally, averaging eligible sexes first in sex_matched. Differences are higher minus lower dose. Pointwise percentile intervals use 4,999 paired maternal resamples, unadjusted for multiple comparisons. These are exploratory descriptions of host nitrogen treatments.
