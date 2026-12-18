# Female and male eclosion dates in Lycaena tityrus

In group 25 the female delay fell from 4.91 to 2.15 days in ten families with both sexes present under both low and medium host-plant nitrogen. The 3.425-day reduction in female minus male development time was partly offset by a 0.667-day change in allocation dates. The resulting calendar change was −2.76 days (95% interval −5.33 to −0.27).

## Does this extend across maternal families?

Mean absolute differences in eclosion dates, in days. Changes compare medium with low nitrogen.

| Source group | Comparison | Mothers | Low | Medium | Change (95% interval) |
|---|---|---:|---:|---:|---:|
|25|Within family|10|5.31|3.00|−2.31 (−4.51 to −0.39)|
|25|Between families in the same subset|10|8.66|5.65|−3.02 (−5.57 to −0.70)|
|25|Between families matched by sex across doses|22|7.38|6.03|−1.35 (−3.53 to 0.67)|
|18|Between families matched by sex across doses|22|6.88|5.86|−1.01 (−2.19 to 0.06)|

For group 25 the share within three days rose by 34.58 percentage points within families, 7.55 points between the same ten families and 4.16 points in the broader matched comparison (−4.05 to 13.21). Mean signed lags are identical by construction for the first two comparisons because the marginal weights are identical. Absolute gaps can differ. In the broader comparison the absolute gap decreased after every single-family omission in both groups, but uncertainty across families remains substantial. High versus medium nitrogen gave no further consistent narrowing (+0.13 days in group 25 and +0.73 in group 18). Eligible families can change between contrasts.

## Reproduction and limits

Run `python scripts/tityrus_sex_calendar.py work/tityrus2021/source.zip replay` with the pinned [Dryad archive](https://doi.org/10.5061/dryad.7m0cfxpvs) from the [experiment](https://doi.org/10.1002/ecs2.3891). Keep 18 and 25 as source labels. Of 660 assigned larvae, 521 eclosed and 520 had recorded sex (exclude sample 475). Allocation date plus larval and pupal durations was checked against every included date.

[Full results](../../results/tityrus_emergence/sex_calendar.csv) average individual combinations within each ordered female-family and male-family pair, then weight pairs equally. The same panel uses diagonal pairs only. The cross_same_panel comparison uses distinct families from that subset. The broader cross_paired comparison requires each pair in both doses with the same sex roles (242 pairs in group 25 and 294 in group 18 for medium versus low). The cross_all sensitivity allows the pair set to change by dose. Different mothers need not be unrelated.

Resample mothers jointly across arms and sexes 4,999 times with seed 20261218. Weight distinct pairs by the product of maternal multiplicities and within-family observations by one multiplicity. Pairs are dependent. Intervals are exploratory pointwise percentile intervals. The 0, 1, 3 and 7 day windows are illustrative. These survivor-conditioned dates cannot establish adult coexistence, mating, recruitment or a field response to wastewater.
