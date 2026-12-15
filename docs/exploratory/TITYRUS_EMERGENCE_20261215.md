# Earlier emergence and cumulative adult mass in Lycaena tityrus

15 December 2026 · [Published experiment](https://doi.org/10.1002/ecs2.3891) · [Dryad v3](https://doi.org/10.5061/dryad.7m0cfxpvs) · [Earlier matched survivor analysis](TITYRUS_SIZE_TIME_ALLOCATION_20261214.md)

By week four, medium N had 17 and 22 more recorded eclosions than low N in groups 18 and 25. By the last recorded event these gaps were −2 and +2. The clearest shared result is earlier appearance of adult biomass. Final counts alone obscure the difference in timing.

![Cumulative differences](../../results/tityrus_emergence/emergence.png)

## Recorded eclosions

Each cell began with 110 assigned larvae. The numbers below are raw cumulative totals, including the unweighed adult when it emerged.

| Group | Day | Low | Medium | High |
|---|---:|---:|---:|---:|
| 18 | 28 | 41 | 58 | 53 |
| 18 | 59 | 88 | 86 | 87 |
| 25 | 28 | 32 | 54 | 67 |
| 25 | 59 | 82 | 84 | 94 |

With equal weights across 23 maternal families, medium minus low at day 28 was +14.64 and +20.94 percentage points. Only group 25 excludes zero at this day using the across-day band. By day 59 differences were −2.32 and +2.32 points. The paired day-28 minus final contrasts were +16.96 [4.13, 29.42] and +18.62 [5.00, 31.23] points (pointwise bootstrap). This documents catch-up in recorded counts. Equivalence of final probabilities remains untested.

## Mass associated with eclosions through each day

Sum recorded adult fresh masses for individuals eclosed by the deadline and divide by all assigned larvae within each retained family and treatment. Weight families equally. The recorded mass is credited to eclosion day even though weighing occurred separately. This cumulative measure does not track living biomass present on a date, carbon flux or reproduction.

| Medium minus low, mg per assigned larva | Group 18, 20 families | Group 25, 19 families |
|---|---:|---:|
| Day 28, band across days | +7.25 [2.09, 12.40] | +7.57 [2.89, 12.25] |
| Day 35, band across days | +8.35 [3.20, 13.51] | +5.23 [0.56, 9.91] |
| Last event, pointwise interval | +4.86 [1.70, 7.95] | +4.67 [0.79, 8.29] |
| Day 28 difference minus final difference, pointwise | +2.39 [−1.76, 6.33] | +2.90 [−2.06, 7.85] |

The final mass contrasts reproduce the [previous estimates](TITYRUS_ADULT_ALLOCATION_20261214.md) with a new bootstrap. Their across-day bands include zero. A decline in the mass gap from day 28 to the final event remains uncertain. Across both groups and all three family selections the medium-minus-low mass band excluded zero on days 25–35 inclusive. This interval was identified after inspecting the curves. It does not define a biological threshold.

High minus medium gave a positive final eclosion difference in group 25 (+8.48 points, pointwise 95% interval +1.01 to +16.38). The across-day band includes zero there. Screened final mass differences were +1.48 and +2.50 mg with both pointwise intervals spanning zero.

## Design and reproducibility

- [Counts](../../results/tityrus_emergence/counts.csv) and [family comparisons](../../results/tityrus_emergence/curves.csv) cover integer days 0–59 after treatment assignment. Day 59 is the last recorded eclosion (sample 529, 48 larval plus 11 pupal days). The graph starts at day 20. The data record observed events, with no assumption about future emergence after diapause. Follow-up to day 59 for every individual is undocumented.
- The recorded panel uses all families for counts. For mass, the family containing unweighed adult 475 is omitted from both arms whenever affected, for all days. The pair_screen sensitivity also omits families in which thorax plus abdomen exceeds whole mass by over 0.15 mg in either arm. The common16 panel excludes flagged families across all six cells. Count sensitivities use the same flag rules without requiring observed mass. Family selection changes the target sample. Group labels follow the butterfly file, with no temperature recoding.
- Each of 4,999 bootstrap draws samples paired families with replacement, retaining complete daily histories. Pointwise intervals use percentile limits. The approximate 95% band adds and subtracts the 95th percentile of the maximum absolute bootstrap deviation over all 60 days within each curve. It provides no adjustment across panels, metrics or contrasts. Gap columns subtract the last contrast within the same draw. Weekly landmarks are exploratory. Plant and greenhouse replication uncertainty remains outside these intervals.
- This published plant fertilization experiment informs the timing of a consumer response. Actual wastewater exposure and ecosystem services were unmeasured. The cohorts overlap previous analyses.
- Run `python scripts/tityrus_emergence.py work/tityrus2021/source.zip replay` with the pinned [source artifact](https://github.com/zuizui0223/gesui/actions/runs/49098480776). The script checks archive identity, stage dates and all six final counts.
