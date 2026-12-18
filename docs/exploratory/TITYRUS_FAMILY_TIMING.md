# Family structure of emergence timing

[Earlier distribution analysis](TITYRUS_EMERGENCE_SHAPE.md) · [Estimates](../../results/tityrus_emergence/families.csv) · [Source experiment](https://doi.org/10.5061/dryad.7m0cfxpvs)

In group 18, earlier emergence under medium versus low host-plant N came with closer eclosion dates among offspring of the same mother. A reduction in dispersion among family mean dates remains uncertain. Group 25 has a separate exploratory signal for the female–male lag in a small subset.

## Distinct offspring

Within each maternal family and dose we averaged absolute day gaps across all distinct pairs of recorded adults. Families with eligible pairs in both arms receive equal weight. Days begin at individual treatment assignment, so the comparisons describe developmental durations. Within 21 of 23 families, assignments spanned multiple calendar dates across the experiment. We therefore checked actual calendar eclosion dates for the same distinct pairs in a follow-up sensitivity. The table below uses durations.

| Medium minus low | Families | Low gap | Medium gap | Change in days [95%] |
|---|---:|---:|---:|---:|
| 18 | 21 | 4.88 | 3.04 | −1.84 [−3.31, −0.51] |
| 18 excluding family 48 with day 59 event | 20 | 4.44 | 3.02 | −1.41 [−2.61, −0.27] |
| 25 | 20 | 4.31 | 3.33 | −0.98 [−2.56, 0.59] |
| 25 excluding family 37 with day 44 event | 19 | 3.96 | 3.44 | −0.52 [−1.94, 0.18] |

In group 18 every leave-one-family-out estimate falls between −2.11 and −1.41 days. High minus medium yields +0.43 [−0.64, 1.64] and −0.64 [−1.93, 0.55] days in groups 18 and 25 respectively.

## Calendar check

Mean absolute differences between recorded eclosion dates fell from 5.12 to 3.42 days in group 18 (−1.70 [−3.12, −0.50]). Omitting family 48 leaves −1.22 [−2.19, −0.27]. Group 25 changed from 4.35 to 3.78 days (−0.57 [−2.13, 0.97]). The calendar_minus_duration_gap rows compare the two absolute-gap metrics on identical families. Sex-specific analyses below use post-assignment durations. Calendar proximity alone cannot identify actual adult encounters.

## Separating spread within and between families

We reconstructed the previous mean absolute gap D from two independent draws with replacement. For family f, let Ff be the empirical date CDF and wf the family share of output after dividing counts or mass by initial assignments. Then F is their weighted mixture. Summing over integer days gives

- D = 2 Σ F(1−F)
- Within = Σ wf Df
- Between = 2 Σ Var_w(Ff)

The script verifies D = Within + Between for all resamples. Between captures any distributional differences. We separately decomposed variance using weighted family means to isolate differences in location. Small families yield noisy means. A singleton has zero empirical within-family spread, motivating the distinct-pair check above.

| Group 18 change, days | Total gap | Within | Between distributions |
|---|---:|---:|---:|
| Counts, 23 families | −1.59 | −1.21 [−2.18, −0.33] | −0.38 [−1.06, 0.35] |
| Screened mass, 20 | −2.18 | −1.47 [−2.73, −0.45] | −0.71 [−1.68, 0.30] |
| Common mass panel, 16 | −1.42 | −1.31 [−2.12, −0.48] | −0.11 [−0.80, 0.69] |

The count-weighted SD of family mean dates changed from 3.09 to 2.15 days (−0.94 [−2.23, 0.27]). Changing family shares can affect the decomposition. Distinct pairs give a complementary equal-family comparison. Group 25 within-family components include zero for counts and screened mass. Comparing separate intervals gives no direct test of component dominance or group differences.

## Sex composition and timing

We held pair types fixed by retaining only female–female, male–male and female–male types observed in both arms within a family, averaging first within type and then equally over eligible types and families. The group 18 change is −1.57 [−2.96, −0.30] days (19 families). For same-sex types alone it is −1.37 [−2.98, 0.07] (17). Group 25 gives −1.00 [−2.39, 0.19] (18) and +0.08 [−0.83, 1.02] (16).

Among 10 group 25 families with both sexes at both doses, mean female minus male duration fell from 5.48 to 2.05 days (−3.43 [−6.11, −0.86]). The absolute mixed-pair gap fell by 3.04 days. Group 18 signed lag changed by −1.66 [−3.81, 0.17] in 14 families. The group 25 subset includes family 37. This post hoc endpoint cannot establish mating synchrony, population sex effects or a difference between groups.

## Replay

Run `python scripts/tityrus_family_timing.py work/tityrus2021/source.zip replay` using the [pinned artifact](https://github.com/zuizui0223/gesui/actions/runs/49098480776). The CSV includes family IDs, leave-one-out extrema, and pointwise percentile intervals from 4,999 paired maternal-family resamples. No multiplicity adjustment. Variances are in days squared. Other measures are days. Screened panels omit whole families for missing adult mass or fresh abdomen plus thorax exceeding whole mass by over 0.15 mg in either arm. Common16 uses all six cells for screening. The latest-family sensitivity drops the lower arm's latest family from both arms, breaking date ties by largest family ID. Same-sex pooled pairs can change sex types across treatments. Matched panels hold types fixed. Results describe measured survivors in one experiment. Maternal family membership captures shared background and rearing conditions. Genetic effects, actual wastewater exposure, and ecological interactions remain unresolved.
