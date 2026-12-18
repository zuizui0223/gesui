# Do smaller cohorts benefit more from temporal overlap?

In group 18 with six assigned larvae and four days of adult life, the estimated probability that a recorded female overlaps a male from a different mother rose from 53.43% to 65.42% with medium versus low plant N. High N gave 54.96%. The medium minus low difference was +11.99 percentage points (pointwise 95% interval +0.09 to +23.88). At 50 larvae it was +3.36 points. The difference between these effects was +8.63 points (−4.55 to +21.81). Evidence for a stronger benefit in smaller cohorts remains inconclusive.

| Assigned larvae | Group 18 low | Group 18 medium | Change (pp) | Group 25 change (pp) |
|---:|---:|---:|---:|---:|
|2|15.07%|19.87%|+4.80|−0.48|
|4|37.77%|47.85%|+10.08|−1.78|
|6|53.43%|65.42%|+11.99|−3.14|
|10|72.27%|83.91%|+11.64|−5.21|
|20|89.66%|96.91%|+7.25|−5.99|
|50|96.61%|99.97%|+3.36|−1.66|

At six larvae, group 18 changes were +6.03, +6.59, +11.99, +11.89 and +6.42 points at 1, 2, 4, 7 and 14 days. Four days connects to the previous three-day eclosion gap. These windows are scenarios. At four days group 25 changed by −3.14 points (−18.56 to +12.27). The contrast between groups was +15.13 points (−5.74 to +36.00).

## Checks on interpretation

- Holding availability at one female and two eligible adult males gave +10.98 points in group 18 (+0.99 to +20.96). Calendar distributions can account for much of the pattern. Selective emergence and family composition remain possible explanations.
- Aligning allocation dates gave +13.09 points at six larvae (−1.85 to +28.02). Treating unknown sample 475 as male gave +11.16 points (−0.21 to +22.53). The marginal interval exclusion of zero is fragile.
- In group 18 with six larvae, the chance that a randomly chosen assigned larva yields a female with an overlapping male rose only from 16.03% to 17.25% (change +1.22 points, −4.11 to +6.54). The observed female count fell from 33 to 29 per 110. Simulated probability of any qualifying pair in the cohort rose from 66.32% to 69.71%.

## Methods and results key

Run `python scripts/tityrus_overlap.py work/tityrus2021/source.zip replay` using the [archived experiment](https://doi.org/10.5061/dryad.7m0cfxpvs). [Output](../../results/tityrus_emergence/overlap.csv) uses literal source groups 18 and 25. Each of six arms supplies 110 assignments. Sample without replacement within arm. Adult life lasts D whole calendar days including eclosion, equally for both sexes. Overlap requires an absolute date difference less than D. Only different mothers qualify. Missing dates and unknown sex never generate a match in the main scenario.

- **female** averages over recorded females. Given one such female in a cohort of n, draw n−1 from the other 109 larvae. With r compatible males in a pool of P and k draws, exact probability is 1 − C(P−r,k)/C(P,k).
- **per_larva** multiplies this by the observed female fraction of all assignments.
- **fixed_males** draws k from all recorded males of other mothers for each female. Here size is k, independent of initial cohort size.
- **any_pair** uses 50,000 independent permutations per arm (seed 20261218), with nested subset sizes. At size two use the exact all-pairs probability after a simulation check. Monte Carlo SE is at most 0.224 points per arm. No sampling intervals are given for this simulation.
- **small_minus_large** compares 6 versus 50 assignments or 2 versus 20 fixed males. Aligned rows replace calendar dates with elapsed development days. For 18-minus-25 rows lower and higher hold the changes in groups 25 and 18 respectively.
- For exact measures, delete one of 23 mothers jointly across arms, recompute denominators, and use the paired jackknife SE with t(22) for exploratory pointwise 95% intervals. Multiple scenarios share individuals. No multiplicity adjustment was made.

Cohort size is a proxy for mate availability under unrestricted mixing. Area, migration, mate search, measured adult longevity, mating, reproduction and wastewater exposure are unobserved in this analysis. No field density threshold or demographic Allee effect follows from these estimates.
