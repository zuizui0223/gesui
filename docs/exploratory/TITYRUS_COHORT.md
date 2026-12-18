# Eclosion and calendar proximity per assigned cohort

All 660 larvae enter six arms of 110. For each arm, 5,776 unordered pairs had different mothers. A pair qualifies if both individuals eclosed, were recorded as opposite sexes and emerged at most three days apart. Counts of unique adults with at least one such counterpart avoid counting an individual repeatedly.

| Group | Plant N | Eclosed | Unique qualifying adults | Qualifying pairs | Share of assigned pairs |
|---|---|---:|---:|---:|---:|
|18|Low|88|86|542|9.38%|
|18|Medium|86|86|628|10.87%|
|18|High|87|87|627|10.86%|
|25|Low|82|82|519|8.99%|
|25|Medium|84|84|567|9.82%|
|25|High|94|94|677|11.72%|

Medium minus low increased the share by 1.49 percentage points in group 18 (95% interval −1.43 to 4.84) and 0.83 in group 25 (−2.80 to 4.10). Both estimates stayed positive after deleting each mother in turn. At least one counterpart was already available for almost every sexed adult under the three-day definition. The number of possible pairings can rise without more individuals qualifying.

## Accounting for changes

The joint share equals the share with two recorded eclosions times the fraction of those with known opposite sex times the fraction of those within the window. Average each factor's contribution across all six orders of replacing lower-dose factors with higher-dose values. This is descriptive accounting. Selective disappearance before eclosion may also alter the observed timing distribution.

| Contrast | Both eclose (pp) | Known opposite (pp) | Timing (pp) | Total (pp) |
|---|---:|---:|---:|---:|
|18 medium minus low|−0.50|−0.35|+2.33|+1.49|
|25 medium minus low|+0.48|+0.08|+0.27|+0.83|
|25 high minus medium|+2.43|−0.56|+0.04|+1.90|

In group 25 high versus medium, recorded individual eclosion rose 9.09 points (1.75 to 16.96). Among known opposite-sex pairs the conditional three-day fraction changed only 0.11 points (−8.37 to 9.56). In group 18 medium versus low that fraction rose 8.16 points (0.12 to 16.35). These exploratory intervals are pointwise across multiple comparisons.

## Reproduce

Run `python scripts/tityrus_cohort.py work/tityrus2021/source.zip replay` with the same [data](https://doi.org/10.5061/dryad.7m0cfxpvs) as the [calendar analysis](TITYRUS_SEX_CALENDAR.md). [CSV](../../results/tityrus_emergence/cohort.csv) includes same-day, one-, three- and seven-day windows chosen for sensitivity. Retain source group labels. Sample 475 counts as eclosed with unknown sex in the main comparison. Assigning either sex leaves the group 18 three-day joint change positive (+1.28 or +1.33 points).

Weight individual pairs equally, unlike the previous equal-family-pair analysis. Resample 23 mothers jointly across treatments 4,999 times with seed 20261218. Weight pairs by the product of the two mothers' multiplicities, excluding pairs from the same original mother. Report percentile intervals for changes in percentages and component contributions. Raw counts are descriptive only. Missing eclosion does not establish death. Dates alone cannot identify adult lifespan, encounters, reproduction or field effects of wastewater.
