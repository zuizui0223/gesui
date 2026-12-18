# When does calendar dispersion narrow?

Group 18 shows a smaller within-mother spread in larval duration by pupation. This precedes pupal deaths. The female-only comparison is sparse and cannot isolate a female-specific mechanism. All comparisons below are medium versus low host nitrogen.

## Stage and family

Female calendar SD fell from 7.54 to 3.95 days (33 and 29 adults). Larval SD fell from 5.90 to 2.50 days while pupal SD rose from 0.95 to 1.26 days. Of the −41.25 days² change in calendar variance, larval variance contributed −28.61, pupal variance +0.67, twice their covariance +0.52 and allocation variance plus its covariance terms −13.83. Excluding family 48 reduces the larval SD contrast to 3.67 versus 2.50 days. Its only low-N female spent 48 days as a larva and 11 as a pupa. No medium-N female was recorded in this family.

Mean absolute gap in days between distinct individuals within a mother, weighting mothers equally and requiring at least two observations per dose.

| Panel | Stage | Mothers | Low | Medium | Change (95% interval) | Paired swap p |
|---|---|---:|---:|---:|---:|---:|
|Females|Larva|6|2.89|1.94|−0.94 (−3.17, 1.22)|.531|
|Females|Pupa|6|0.94|0.39|−0.56 (−1.22, 0.17)|.313|
|All pupators|Larva|21|4.77|2.90|−1.87 (−3.39, −0.52)|.020|
|Pupators excluding 48|Larva|20|4.33|2.94|−1.39 (−2.65, −0.28)|.036|
|Matched sex within mother|Larva|17|3.71|2.22|−1.49 (−3.13, 0.00)|.095|
|Matched sex within mother|Pupa|17|0.88|0.83|−0.05 (−0.45, 0.34)|.836|

For the 14 mothers with at least one female per dose, SD across mean female larval times fell from 3.42 to 2.45 days (p=.338). Among the six replicated mothers it rose from 1.47 to 1.90. Among all 23 pupating families, between-mother SD fell from 3.29 to 2.16 (bootstrap difference −2.47 to −0.03, swap p=.167). The two diagnostics disagree and the interval includes zero after removing family 48. Group 25 showed a weaker within-mother larval gap change among pupators (−0.84, p=.326).

## Selective loss

Among 110 assignments per arm there were 16 versus 15 larval deaths, 2 versus 5 diapauses, 4 versus 4 pupal deaths and 88 versus 86 eclosions. Each dead pupa's completed larval duration was centered on all pupators of its family and dose. Average delays were +0.44 and +3.76 days. Exact enumeration preserving deaths per mother gives two-sided p=.693 and .033. The difference of +3.32 days has p=.093 under joint random loss. The adult-only within-mother gap contrast is −2.18 days compared with −1.87 at pupation. Selective pupal loss could amplify the pattern.

Non-eclosed individuals lack sex. Larvae dying or entering diapause lack completed larval durations. High-N family mean larval time as a proxy for slow development predicted a medium-minus-low change in larval mortality slope of +0.75 percentage points per day (−1.97 to +3.54). Adding diapause gave +1.44 (−1.62 to +4.89). These proxies cannot exclude individual filtering before pupation.

## Reproduction and definitions

Run `python scripts/tityrus_stages.py work/tityrus2021/source.zip replay` using the [archived experiment](https://doi.org/10.5061/dryad.7m0cfxpvs). [Full table](../../results/tityrus_emergence/stages.csv) includes both groups and adjacent contrasts. Raw SD uses population denominators. Within variance averages sample variances. Between SD uses family means with at least one or two observations. Corrected variance subtracts average sampling variance of means and can be negative. Matched-sex gaps average eligible sexes within mother. Third-dose slopes weight families equally. Assigned percentages use fixed 110 denominators. Raw panel IDs list the union. For individual death tests n_a denotes assigned and n_b deaths.

Percentile intervals resample matched families 4,999 times. Two-sided swaps exchange treatment summaries within mothers, enumerated through 16 mothers, otherwise 19,999 draws with plus-one correction. Exchangeability is approximate with unequal counts. Results are exploratory and unadjusted. Different subsets answer different questions. The within-family comparison does not identify intrinsic developmental stability.
