# Lycaena: adult-output accounting, nutrition sensitivity, and matched feeding visits

Date: 2026-12-14. Continuation of [draft PR #261](https://github.com/zuizui0223/gesui/pull/261), based on the original source artifact from [run 49098480776](https://github.com/zuizui0223/gesui/actions/runs/49098480776). Post-result exploratory reanalysis; no new experimental replication or pooled meta-effect.

**Later 2026-12-14 update:** [Current development-time and body-proportion analysis](TITYRUS_SIZE_TIME_ALLOCATION_20261214.md) adds a matched heavier/shorter-development pattern and qualifies relative allocation. [Adult size, allocation, and source-consistency sensitivity](TITYRUS_ADULT_ALLOCATION_20261214.md) retains the low-to-medium benefit within both sexes but weakens the extra group-25 high-dose output result after whole/part-mass flagged-family omissions. The original all-recorded accounting below remains numerically reproducible; its high-dose interpretation is provisional.

## What the additional analysis establishes

1. In the 660-larva **L. tityrus** cohort, the low-to-medium dose increase in adult mass per assigned larva is accounted for chiefly by heavier eclosed adults. The further medium-to-high increase in literal group 25 is accounted for chiefly by a greater fraction eclosing. These are exact, matched-family accounting components, not causal mediation.
2. The medium-dose maximum in the recorded final-instar gain/intake ratio is stable in literal group 18 under identity-flag and sex-composition sensitivities. It is **not stable in group 25**. An optimum common to both source groups is not established.
3. In **L. helle**, the positive moderate-treatment intake difference persists when every measured larva is compared at the same ordinal visit. A separate current-body-mass conditional model does not establish an intake difference. These comparisons have different estimands, and current mass is post-treatment.

![Endpoint audit](../../figures/lycaenid_nutrient_conversion_20261214/lycaena_endpoint_audit.png)

The figure's intervals summarize the observed family or individual variation conditional on the realized experiment. Shared host-plant/tray and greenhouse variation is not represented.

## 1. Adult mass output: exactly comparable family components

[Verified receipt](../../results/lycaenid_nutrient_conversion_20261214/TITYRUS_OUTPUT_COMPONENTS_VERIFIED.json) · [script](../../scripts/replay_tityrus_output_components_20261214.py).

All 660 assigned individuals, 110 per cell and 23 maternal families, reconcile to the deposited survival summaries. Family assignment counts are balanced across the six cells. Let s be eclosed/assigned, mu the mean fresh mass of eclosed adults, and Y the sum of adult fresh masses/assigned. For each complete family pair:

`Delta Y = mean(mu_target, mu_reference) * Delta s + mean(s_target, s_reference) * Delta mu`.

Components are calculated within each family and then averaged with equal family weights. The same 4,999 paired-family bootstrap draws are used for all components. This avoids multiplying averages drawn from different family support or weighting schemes.

| Literal group | Dose contrast | Complete family pairs | Total output difference | Eclosion component | Conditional adult-mass component |
|---|---|---:|---:|---:|---:|
| 18 | Medium − Low | 22 | +4.743 [1.812, 7.699] | −0.446 [−3.197, 2.297] | +5.189 [3.858, 6.726] |
| 25 | Medium − Low | 23 | +5.320 [1.629, 9.053] | +1.038 [−2.356, 4.479] | +4.282 [2.605, 6.064] |
| 18 | High − Medium | 23 | +1.611 [−2.045, 5.409] | +0.862 [−2.538, 4.316] | +0.749 [−1.179, 2.512] |
| 25 | High − Medium | 23 | +3.514 [0.371, 6.596] | +3.002 [0.353, 5.627] | +0.513 [−1.391, 2.551] |

Units: mg fresh adult mass per initially assigned larva. Brackets: descriptive 95% paired-family bootstrap intervals, seed 20261214. The displayed component point estimates add to the total before rounding; interval endpoints need not add. Maximum numerical identity discrepancy is below 1e-10 mg.

The high-minus-medium contrast in group 18 remains uncertain. All six output point estimates retain a positive sign when omitting any one eligible family, which is a finite sensitivity result and does not turn an interval crossing zero into a clear effect. Conditional adult mass can include survivor selection and sex-composition differences.

### The unweighed adult

Adult 475, family 37, literal group 18/Low N, has no recorded mass. Primary mass comparisons involving that cell omit this family pair; the main 18 Medium−Low decomposition consequently uses 22 families for every component. Its eclosion difference is −0.606 percentage points on those same families. The earlier eclosion-only contrast used all 23 families and should not be substituted into this decomposition.

No missing adult is assigned zero mass. Non-eclosed individuals contribute zero adult output only within the observed experimental period; diapause is not labelled death. The pooled sum of recorded masses for the affected low-N cell remains a lower bound.

An additional analytic scenario asks how all 23 families would compare if the unknown mass lay at the observed minimum or maximum, 12.2 or 57.6 mg:

| Group 18 contrast | Assumed missing mass 12.2 mg | Assumed missing mass 57.6 mg |
|---|---:|---:|
| Medium − Low | +4.132 [1.091, 7.197] | +3.737 [0.227, 7.087] |
| High − Low | +5.743 [2.561, 8.793] | +5.348 [2.270, 8.262] |

The observed range supplies sensitivity scenarios, not identified bounds on the missing value. Source measurements remain unchanged.

## 2. Nutrition identities and dose-step sensitivity

[Verified receipt](../../results/lycaenid_nutrient_conversion_20261214/TITYRUS_NUTRITION_IDENTITY_VERIFIED.json) · [script](../../scripts/audit_tityrus_nutrition_identity_20261214.py).

The 60 nutrition ID strings all match main-cohort strings and treatment labels. Of the sex comparisons, 26 agree, 20 disagree despite both being observed, and 14 have missing main-cohort sex. Biological individual linkage remains unresolved. The corrected prior cohort script and receipt now retain only this consistency audit: purported nutrition-linked family, fate, and mass summaries have been removed.

The article describes an initial 12-per-treatment nutritional **subset**, without establishing a separately added cohort. Its nutritional indices use fresh-mass-equivalent quantities. The original article already discusses a medium-dose maximum under the cooler plant treatment; reproducing that pattern is not a newly discovered independent experiment. [Primary methods audit](LYCAENA_SOURCE_METHODS_AUDIT_20261214.md).

### Numerical identity audit

- The median `ECI * CON / GI` is 0.0999953. One row, ID 645, differs by more than 5% from the empirical 0.1 scale.
- The median `ECD * CON * AD / GI` is 0.0999925. Nine rows exceed the same relative-discrepancy threshold: 607, 619, 631, 643, 667, 614, 645, 629, and 642.
- Every row is consistent to within 0.101% with the candidate `DCON * GI / (DGR * CON) = 1000` scaling. This supports a common numerical scale discrepancy between recorded CON and the daily/mass quantities. It does not resolve the documented units or authorize source repair.

The threshold follows the earlier audit and is independent of the direction of the treatment contrast. Original data are the primary scenario. Removing the one ECI-flagged row and removing any of the nine index-flagged rows are separately reported sensitivities; an index inconsistency does not establish which source column is wrong.

### Recorded mean gain / recorded mean intake

Relative percent changes in the ratio of group means, not mean individual efficiency and not an absolute dry-mass conversion index:

| Literal group and contrast | All recorded rows | Equal male/female weights | Exclude all index-flagged rows | Exclude flagged rows + equal sex weights |
|---|---:|---:|---:|---:|
| 18: Medium − Low | +88.56% | +88.91% | +93.54% | +88.20% |
| 18: High − Medium | −28.47% | −29.79% | −28.95% | −30.20% |
| 25: Medium − Low | +37.35% | +28.78% | +32.93% | +27.14% |
| 25: High − Medium | −5.56% | +5.87% | +4.51% | +19.02% |

For group 18 High−Medium, all these conditional row-bootstrap intervals stay below zero. For group 25 High−Medium, all span zero and even the point direction changes. The low-to-medium increase remains positive in both groups in these analyses. The one-ECI-row exclusion alone gives −28.35% for group 18 High−Medium and leaves the group 25 comparisons unchanged.

Sex standardization uses the nutrition table's own labels. Some sex cells are very small, including two males at group 25/Medium N. Initial instar mass and verified family/plant blocks are unavailable for this table. Accordingly these sensitivities do not reproduce the original covariate-adjusted models or estimate independent plant-level treatment uncertainty.

## 3. Helle: matching observation occasions

[Verified receipt](../../results/lycaenid_nutrient_conversion_20261214/HELLE_FEEDING_WINDOWS_VERIFIED.json) · [script](../../scripts/replay_helle_feeding_windows_20261214.py).

Of 42 assigned larvae, 40 have 173 feeding records. The only ordinal visit observed for every measured larva is visit 9. It was selected by coverage, not by the response. The two assigned larvae without feeding records are not assigned zero intake. Ordinal visits are not converted to exact chronological ages.

| Treatment | Measured individuals | Mean recorded intake at visit 9 |
|---|---:|---:|
| C | 11 | 8.496 mg |
| T1 | 15 | 12.843 mg |
| T2 | 14 | 10.320 mg |

T1−C intake is +4.346 recorded mg [1.638, 7.023], or an arithmetic-mean ratio of 1.512 [1.165, 1.984]. T2−T1 is −2.523 [−6.331, 1.297]. All three prelisted neighboring complete-record windows, 8–9, 9–10, and 8–9–10, retain a positive T1−C interval and an uncertain T2−T1 difference. They retain 38, 37, and 35 individuals respectively; repeated observations remain together during individual resampling.

A separate descriptive model at visit 9, `log(food) ~ treatment + log(current body mass)`, gives conditional geometric-mean ratios of 0.960 [0.732, 1.205] for T1/C and 0.886 [0.654, 1.162] for T2/T1. Current mass is post-treatment. This is neither a direct causal effect nor evidence that body size mediates the fertilizer response. It addresses a different estimand from the raw arithmetic-mean comparison.

### Source consistency and actual treatment unit

All 173 feeding records match the growth table by ID, ordinal visit, treatment, and body length. Yet each matched growth-table mass is exactly ten times the feeding-table mass despite both headers saying mg. Cohort individual 9 also has a reported maximum of 90.1 versus a source-series maximum of 94.0 on the feeding-table scale. These conflicts are recorded without altering source values or calculating cross-file growth rates.

The original methods describe NPK 6-5-5 and two host-plant trays per treatment. They describe dried and weighed frass, whereas deposited metadata label the frass field as a count. Therefore a pure-N causal comparison, independent tray-level uncertainty, and absolute assimilation/conversion estimates remain unavailable. The matched-visit analysis uses the food observations and keeps current mass on the feeding table's recorded scale. [Source evidence](LYCAENA_SOURCE_METHODS_AUDIT_20261214.md).

## Relation to the gesui basin analyses

The basin host-matching measures address potential resource availability. These experiments address responses while consuming an assigned host resource. This follow-up makes feeding, larval gain/intake, conditional adult size, and adult output separately measurable rather than treating them as interchangeable consumer benefits. It provides a disciplined framework for comparing endpoints; it does not identify a nutrient flow from basin EQR to terrestrial larvae. Both Lycaena studies concern Polygonaceae hosts, so they do not test the proposed legume versus non-legume contrast.

## Reproduction and verification

Use the source artifact named `lycaenid-conversion-sources` from run 49098480776 as `work/lycaenid_conversion_sources`. Original member hashes are checked by each analysis. The source archive and data are not duplicated into the repository.

```bash
python scripts/audit_tityrus_nutrition_identity_20261214.py --root work/lycaenid_conversion_sources --out work/lycaena_endpoint_audit/TITYRUS_NUTRITION_IDENTITY_VERIFIED.json
python scripts/replay_tityrus_output_components_20261214.py --root work/lycaenid_conversion_sources --out work/lycaena_endpoint_audit/TITYRUS_OUTPUT_COMPONENTS_VERIFIED.json
python scripts/replay_helle_feeding_windows_20261214.py --root work/lycaenid_conversion_sources --out work/lycaena_endpoint_audit/HELLE_FEEDING_WINDOWS_VERIFIED.json
python scripts/plot_lycaena_endpoint_audit_20261214.py --root work/lycaena_endpoint_audit --out work/lycaena_endpoint_audit/lycaena_endpoint_audit
```

Python 3.12, NumPy 2.3.5, Matplotlib 3.10.8. The new workflow repeats the analyses and checks every numerical receipt field against the committed results within 1e-10 absolute/relative tolerance; software-version metadata are recorded but excluded from numerical matching. All new component means, nutrition scenarios, and Helle common-visit means/model coefficients were independently recalculated from the original tables during review. No material algorithmic disagreement was found.

The older cohort numerical results are preserved to floating-point precision (largest checked difference 1.43e-14); only unsupported joined summaries and source descriptions were removed or corrected. The older Helle output now names the frass field `frass_source_value` because its physical interpretation is unresolved. Prior workflow artifacts are historical; the current scripts, receipts and this report supersede their invalid biological-join summaries.
