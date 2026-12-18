# Developmental timing, pupal mass and female overlap

Medium versus low plant nitrogen increased mean female adult mass in both source groups. In group 18 this coincided with greater modeled access to males. In group 25 mass increased without a clear increase in coverage. Neither group establishes a gain per initial larva.

## Bivariate comparison

Use the 19 mothers with two or more pupators in every group-by-dose cell. The narrower selection changes the estimates relative to the [group-specific analysis](TITYRUS_TAILS.md).

| Within-mother statistic | Group 18 low → medium | Group 25 low → medium | Difference of changes, 18 minus 25 (95% interval) |
|---|---:|---:|---:|
| Mean absolute duration gap (days) | 4.50 → 2.84 | 3.61 → 3.29 | −1.33 (−3.69, 1.03) |
| Mean absolute mass gap (mg) | 13.21 → 18.28 | 18.47 → 16.01 | +7.52 (1.93, 13.11) |
| Within-mother log trait correlation | .061 → −.054 | .062 → −.073 | +.020 (−.775, .814) |

Log mass variance also showed a positive interaction (+.0151, .0019 to .0282). Log covariance showed little change. The wider mass gaps cannot be attributed to a change in the duration–mass correlation. Omitting mother 48 gave +8.69 mg for the gap interaction. Restricting to the 11 mothers with replicated same-sex records in all cells gave +6.63 mg (−1.94 to 15.21) pooling all pupators, then +1.39 mg (−14.73 to 17.51) using only matched sex strata. Sex, survival to eclosion and limited replication complicate interpretation.

## Female mass and modeled availability

| Medium minus low | Group 18 | Group 25 |
|---|---:|---:|
| Female pupal mass (mg) | +12.52 | +10.11 |
| Adult mass (mg) | +6.30 | +4.82 |
| Dry abdomen (mg) | +1.55 | +0.77 |
| Overlap probability (points) | +11.99 | −3.14 |
| Overlap-weighted adult mass (mg) | +6.04 (2.07, 10.00) | +6.13 (2.38, 9.88) |
| Overlap-weighted dry abdomen (mg) | +1.45 (0.55, 2.34) | +0.97 (0.12, 1.82) |

Group 18 dry abdomen mass rose from 4.88 to 6.43 mg. Weighting by temporal overlap changed this contrast by −0.11 mg (−0.48 to 0.26). Larger females gaining preferential access is unproven. The adult-to-pupal mass ratio rose 2.39 points in group 18, while the within-mother slope change was uncertain. These are associations among recorded females. Dry abdomen includes non-reproductive tissues.

## Methods and checks

Run `python scripts/tityrus_joint.py work/tityrus2021/source.zip replay` on the [experiment archive](https://doi.org/10.5061/dryad.7m0cfxpvs). [Results](../../results/tityrus_emergence/joint.csv) include adjacent dose comparisons. Average within-mother sample covariance matrices of log days and log mg with equal mother weights. Compute correlation and mass-on-time slope from the average matrix. Relative divergence subtracts the mean-scaled duration gap from the mean-scaled mass gap in percentage points. Matched sex strata average eligible sexes first. Female summaries use all recorded females in each arm. Slopes center both masses within mother. Fractions are means of individual ratios to pupal mass.

Use the [six-larva and four-day scenario](TITYRUS_OVERLAP.md). For female i let p be the probability of a different-mother male eclosing within three days in five draws without replacement from the remaining assignments. Covered means weight each mass by p and divide by total p. Sorting subtracts the unweighted mean. Per-assigned sums observed p times mass divided by all initial assignments. Missing dry weights for samples 374 and 383 are omitted. Substituting the arm minimum or maximum gives group 18 per-assigned gains of 0.30 to 0.32 mg with both intervals crossing zero. The clean sensitivity removes females whose fresh abdominal plus thoracic mass exceeds adult mass by over 0.15 mg. Samples 14 and 413 have fresh abdominal mass greater than adult mass. No decimal correction was assumed.

Columns a and b are lower and higher dose values, or changes in 25 and 18 for interaction rows. Delete each of 23 mothers jointly across arms and recompute including overlap probabilities. Intervals use jackknife SE with t(22), exploratory and unadjusted. No realized mating, egg production or wastewater exposure was measured.
