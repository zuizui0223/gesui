# How did the timing distribution change?

[Original study data](https://doi.org/10.5061/dryad.7m0cfxpvs) · [Earlier centroid analysis](TITYRUS_EMERGENCE_PARTITION.md) · [Results](../../results/tityrus_emergence/shape.csv)

Both groups showed earlier emergence under medium versus low nitrogen. Group 18 also showed a disproportionately early shift in the last third of recorded adult mass. Evidence that the two groups differ in compression depends on family selection.

## Which part moved?

We used the previous equal-family cumulative mass curves per assigned larva, divided by their respective final totals. We split each normalized distribution into thirds by cumulative mass, dividing tied days fractionally at the cutoffs. The mean day within each third describes a portion of recorded mass. These are separate distributions across treatments. The records cannot track an individual moving between ranks.

| Group | Third | Low mean day | Medium mean day | Medium minus low, days [95% interval] |
|---|---|---:|---:|---:|
| 18 | First | 26.01 | 24.17 | −1.84 [−2.63, −1.13] |
| 18 | Middle | 28.93 | 26.55 | −2.38 [−4.37, −1.01] |
| 18 | Last | 36.63 | 30.74 | −5.89 [−9.45, −2.82] |
| 25 | First | 26.88 | 24.77 | −2.11 [−3.09, −1.31] |
| 25 | Middle | 29.48 | 27.74 | −1.74 [−2.84, −0.77] |
| 25 | Last | 34.55 | 32.49 | −2.06 [−3.57, −0.38] |

The change in last-minus-first separation was −4.04 [−7.54, −1.08] days for group 18 and +0.05 [−1.53, +1.93] for group 25. Each treatment pair excludes families with a missing adult mass or an inconsistent fresh whole/part tuple in either arm (20 and 19 retained families). The average of the three shifts recovers the previously estimated centroid shift exactly before rounding.

As a cutoff-free check, the expected absolute time gap between two independent draws from each normalized distribution is twice the sum of F(t)(1−F(t)) over days. This fell from 5.56 to 3.38 days in group 18 (change −2.18 [−4.17, −0.54]) and changed from 3.91 to 4.02 in group 25 (+0.11 [−0.67, +0.99]). A discrete alternative, the 90th minus 10th percentile day, changed by −4 [−7, 0] and −1 [−2, 4] days. Thus support varies with the spread measure.

## What depends on the families?

Group 18 minus group 25 in the medium-minus-low change in last-minus-first separation, in days. Both groups use the same families and identical bootstrap weights in each row.

| Support | Mass | Counts |
|---|---:|---:|
| 16 families free of whole/part flags across six cells | −3.15 [−6.17, −0.31] | −3.42 [−6.50, −0.36] |
| 22 families with complete adult mass across six cells | −2.32 [−6.36, 1.35] | −2.07 [−5.53, 1.39] |
| All 23 families | Unavailable | −1.57 [−5.18, 1.86] |

Changing from mass to counts on the same families gives a similar pattern. Broader panels weaken evidence for a group difference. In group 18 alone the all-family count separation still shrinks by 2.98 days [0.68, 5.47]. The common 16 exclude the latest event's family. Raw counts after day 35 (low, medium, high) are 12, 0, 4 in group 18 and 13, 5, 6 in group 25. These are recorded eclosions per 110 assigned, with no inference about diapause outcomes.

High versus medium in group 18 gives +1.49 [0.002, 3.09] days for the screened mass separation, but the common 16 give +1.13 [−0.53, 2.90] and all-family counts +0.99 [−0.55, 2.66]. A consistent high-dose widening remains unresolved.

## Reproduction and limits

Run the [existing script](../../scripts/tityrus_emergence.py) as documented in the [cohort analysis](TITYRUS_EMERGENCE_20261215.md). The CSV includes both adjacent contrasts. For group-difference rows the lower_arm and higher_arm fields hold the dose contrasts in groups 25 and 18 respectively. after35 uses mg per assigned larva or percentage points of assigned larvae. share_after35 uses percent of final recorded output. All other endpoints use days from assignment or differences in days. Quantile days use the first day reaching each cutoff.

This exploratory follow-up uses 4,999 paired family bootstrap draws with pointwise percentile intervals and no multiple-comparison adjustment. The thirds and matched-panel checks were chosen for this analysis. The broader matched checks followed inspection of the first group comparisons. These summaries concern the same published experiment, conditional on recorded emergence and realized treatments. Temperature labels remain unresolved. Effects on wastewater-exposed populations, adult persistence and interactions with predators or pollinators remain unmeasured.
