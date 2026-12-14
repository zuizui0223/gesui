# Tityrus adult size, sex composition, and body allocation

Date: 2026-12-14. Further analysis on draft gesui PR #261, using the same pinned Dryad main-cohort file. This report updates the interpretation of the earlier adult-output accounting; it does not modify source measurements or merge the branch.

**Further analysis:** [Matched development time and relative body proportions](TITYRUS_SIZE_TIME_ALLOCATION_20261214.md) finds heavier adults after shorter post-allocation development at low-to-medium dose. Relative thorax proportions do not increase uniformly; direct common-family sex-response contrasts remain uncertain. The absolute-mass and high-dose-output qualifications below still apply.

## Current conclusion

The low-to-medium nitrogen contrast remains positive for recorded adult size **within both sexes**, including after omitting families implicated by incompatible whole/part mass tuples. Thorax fresh mass increases within both sexes and both literal source groups. A clear low-to-medium increase in abdominal fat fraction is not established.

The previously reported additional high-dose output gain in literal group 25 is **sensitive to source-quality exclusions**: the point estimate remains positive, but its descriptive interval crosses zero. It should remain provisional. The stronger retained result concerns improvement from low to medium nitrogen, not a monotonic benefit of increasing fertilizer.

This is a source-audited reanalysis of published experiments. The original paper already reports larger compartments with fertilization; reproductive performance, flight performance, and actual wastewater exposure were not measured.

![Adult allocation audit](../../figures/lycaenid_nutrient_conversion_20261214/tityrus_adult_allocation.png)

## 1. Adult size within sex

[Sex analysis receipt](../../results/lycaenid_nutrient_conversion_20261214/TITYRUS_SEX_COMPOSITION_VERIFIED.json) · [script](../../scripts/replay_tityrus_sex_composition_20261214.py).

There are 660 assigned larvae, 521 eclosed adults, and 520 adults with both sex and whole-adult mass. The unweighed adult 475 also lacks sex; it remains unknown. All non-eclosed individuals have unobserved sex, so sex-specific survival is not estimable. Female/male output counts per initially assigned **all-sex** larvae are provided separately and never labelled sex-specific survival.

Primary estimates compare adult mass within a maternal family and recorded sex, then give equal weight to eligible families. A family must have at least one measured adult of that sex in both compared doses. A missing sex-specific mean is never set to zero. Therefore F/M panels have different family support and concern realized surviving adults.

### Medium minus low N, mg per measured adult

| Literal group | Sex | Recorded families | Recorded mean difference [95% interval] | Families after tuple-flag omission | Difference after omission [95% interval] |
|---|---|---:|---:|---:|---:|
| 18 | Female | 14 | +6.467 [3.356, 9.618] | 12 | +6.857 [3.058, 10.350] |
| 18 | Male | 22 | +7.451 [5.842, 9.116] | 20 | +7.501 [5.749, 9.264] |
| 25 | Female | 14 | +5.814 [1.246, 10.547] | 11 | +6.263 [2.872, 9.588] |
| 25 | Male | 18 | +5.687 [3.725, 7.719] | 14 | +5.181 [2.862, 7.581] |

Intervals are descriptive paired-family bootstrap percentiles, 4,999 draws. Source-quality omission removes an entire family from **both** comparison arms if either arm contains a whole/part mass contradiction. It is a diagnostic sensitivity, not a correction identifying the erroneous field. The increase is not explained solely by changing the proportion of females and males.

A separate pooled 50:50-sex standardization on complete same-family panels gives Medium−Low differences of +6.005 [4.183, 7.912] mg in group 18 and +5.573 [3.476, 7.862] mg in group 25. After tuple-flag family omission, these are +6.168 [3.890, 8.291] and +5.023 [3.259, 6.810] mg. This pools adults within sex and then fixes sex weights; it differs from the primary equal-family within-sex estimand.

### Higher doses and sex composition

For group 25, the fraction female among eclosed adults changes from 42/84 (50%) at medium N to 37/94 (39.36%) at high N. The recorded pooled adult-mass difference, −0.228 mg, can be accounted for as +0.677 mg within-sex mass change plus −0.906 mg sex-composition change. Both component intervals span zero. This identity is not causal mediation, and different significance patterns between female and male subsets do not establish a sex-by-dose interaction.

## 2. The same measured individuals across body endpoints

[Compartment receipt](../../results/lycaenid_nutrient_conversion_20261214/TITYRUS_ADULT_COMPARTMENTS_VERIFIED.json) · [script](../../scripts/replay_tityrus_adult_compartments_20261214.py).

Whole mass, abdomen fresh/dry/fat-free dry masses, thorax fresh mass, and source fat mass are jointly available for 515 eclosed adults. The raw audit retains all 515 tuples. The separately labelled logical-plausibility sensitivity retains 503 after excluding 12 complete tuples with predefined mass inconsistencies. These selections are applied jointly to all compared mass endpoints; chemical-percentage errors do not filter the mass sample.

Unlike output per initially assigned larva, this section describes compartment measurements **among observed surviving adults**. Missing or flagged measurements do not become zero production.

### Medium minus low N: logical-plausibility sensitivity

Each comparison has 23 contributing maternal families, using their measured-adult means and equal family weights. The same measured individuals contribute to all endpoints within each scenario.

| Endpoint | Group 18 difference [95% interval] | Group 25 difference [95% interval] |
|---|---:|---:|
| Thorax fresh mass, mg | +3.782 [3.023, 4.605] | +2.656 [1.467, 3.892] |
| Abdomen fresh mass, mg | +1.813 [0.754, 2.841] | +1.390 [−0.549, 2.980] |
| Abdomen dry mass, mg | +0.710 [0.208, 1.221] | +0.385 [−0.386, 1.053] |
| Fat-free abdomen dry mass, mg | +0.552 [0.109, 0.992] | +0.380 [−0.420, 1.070] |
| Source extracted-fat mass, mg | +0.158 [−0.012, 0.340] | +0.005 [−0.245, 0.269] |
| Abdominal fat fraction, percentage points | +3.405 [−1.259, 8.641] | −3.265 [−9.028, 2.644] |

The thorax result also persists in the raw audit (+3.722 and +2.546 mg), and within females and males separately. In the logical sensitivity, female differences are +2.819 [1.618, 4.048] mg and +2.971 [1.030, 4.945]; male differences are +4.905 [3.987, 5.848] and +3.482 [2.313, 4.691]. This is a fresh-mass result, not an estimate of flight muscles or flight ability.

The fat intervals allow both positive and negative changes; they do not establish equivalence or absence of a biological effect. No minimum biologically important fat change was specified, so a null-effect conclusion is unwarranted.

### Same-family, 50:50-sex abdominal accounting

Families with both sexes observed in both doses permit a further sensitivity in which each family's female and male mean receive equal weight. The exact matched dry-mass relationship then separates extracted mass from the mass remaining after extraction.

| Medium−Low endpoint | Group 18, 14 families | Group 25, 9 families |
|---|---:|---:|
| Abdomen dry mass, mg | +1.162 [0.838, 1.481] | +0.981 [0.402, 1.613] |
| Dry mass remaining after extraction, mg | +1.079 [0.812, 1.359] | +0.891 [0.419, 1.401] |
| Extracted mass, mg | +0.082 [−0.115, 0.312] | +0.090 [−0.239, 0.450] |
| Fat fraction, percentage points | −0.015 [−5.476, 6.238] | −0.690 [−6.493, 4.551] |

The increase in dry abdomen on this restricted panel is principally represented by mass remaining after extraction. It does not measure eggs, reproductive investment, protein synthesis, or fitness.

**Support changes matter:** group 25's positive dry-abdomen result above concerns nine families, while its all-adult 23-family result is uncertain. Both sex weights and family membership change. It would be incorrect to say that sex adjustment alone establishes a general group-25 dry-mass benefit.

### Secondary high-dose pattern

All six dose contrasts are retained in the JSON, rather than selecting only low-to-medium positives. High−Medium thorax mass is uncertain in both 23-family comparisons. High−Medium fat fraction is also uncertain in those comparisons: +0.572 [−3.741, 4.518] percentage points in group 18 and +2.581 [−2.701, 7.827] in group 25.

Group 18's 50:50-sex subset of 15 families has a positive High−Medium fat-fraction contrast (+4.423 [0.900, 8.297] percentage points) and extracted mass (+0.246 [0.012, 0.535] mg). This depends on the subset/weighting and is one of many exploratory endpoint contrasts. It is not a general dose effect or independent replication, and prevents a blanket statement that fat never responds to dose.

## 3. Revising the prior adult-output interpretation

[Whole/part sensitivity receipt](../../results/lycaenid_nutrient_conversion_20261214/TITYRUS_MASS_CONSISTENCY_VERIFIED.json) · [script](../../scripts/replay_tityrus_mass_consistency_sensitivity_20261214.py).

Ten eclosed individuals have abdomen plus thorax fresh mass exceeding whole-adult fresh mass by more than 0.15 mg. Seven maternal families are implicated. The 0.15 mg allowance exceeds rounding differences from three measurements stored to 0.1 mg; the smallest observed excess is 1.9 mg. This identifies incompatible tuples, not which measurement is wrong.

For output per assigned larva, excluding only an adult would alter the cohort denominator or misclassify that adult's unknown output. Instead, two whole-family sensitivities were used:

- Omit a family from both arms if either compared cell has a flagged tuple.
- Omit every family flagged in any of the six cells, leaving a common 16-family panel.

The original complete-family analysis remains alongside these diagnostics. The one unweighed adult is still handled separately; its mass is not imputed.

### Adult fresh mass per initially assigned larva, mg

| Literal group and contrast | All recorded complete pairs | Omit flagged families in compared cells | Common 16-family panel without flags in any cell |
|---|---:|---:|---:|
| 18: Medium − Low | +4.743 [1.812, 7.699], n22 | +4.861 [1.641, 7.991], n20 | +4.645 [1.331, 7.804] |
| 25: Medium − Low | +5.320 [1.629, 9.053], n23 | +4.671 [0.806, 8.326], n19 | +4.585 [0.192, 8.775] |
| 18: High − Medium | +1.611 [−2.045, 5.409], n23 | +1.485 [−2.333, 5.703], n21 | +1.442 [−2.321, 5.498] |
| 25: High − Medium | +3.514 [0.371, 6.596], n23 | +2.500 [−0.899, 5.810], n19 | +2.870 [−1.220, 6.839] |

The low-to-medium adult-output contrast remains positive under both omissions in both groups. The group-25 additional high-dose effect loses a wholly positive interval. Its eclosion accounting component also becomes uncertain after paired-cell omissions: +1.964 [−0.566, 4.311] mg per assigned larva. The former all-recorded +3.002 [0.353, 5.627] component remains a valid arithmetic calculation on that recorded panel, but is not a source-quality-robust conclusion.

These exclusions change the family population and reduce information. They do not prove that the original adult masses were wrong, or that the extra high-dose effect is absent. The appropriate revision is weaker support, not a reversed or null biological conclusion.

## 4. Source integrity and interpretation boundaries

[Adult-trait source audit](TITYRUS_ADULT_TRAIT_SOURCE_AUDIT_20261214.md) documents the primary methods, exact IDs and source hashes. The important findings are:

| Issue | Action |
|---|---|
| 10 whole/part fresh-mass contradictions; 2 fresh/dry contradictions | Preserve raw audit; report trait-specific logical and family-omission sensitivities |
| ID 169: fat-free mass exceeds initial dry mass, source fat zero | Flag the inconsistent extraction tuple; do not clamp or repair |
| ID 536: zero fat recorded without either dry input | Exclude from matched complete-phenotype analysis; no inferred measurement |
| 21 additional fat zeros with equal recorded dry masses | Retain zeros; these indicate no measured loss at recorded precision, not demonstrated absence of lipid |
| 47 impossible C+N percentage tuples overall, 46 among eclosed records | Hold chemical-output inference; do not filter unrelated mass endpoints |
| 3 chemistry records without adult eclosion; no matching thorax dry mass | Do not multiply fresh thorax mass by dry-basis percentages to infer nitrogen/carbon production |

Algebraically consistent derived ratios cannot validate an inconsistent underlying tuple. No automatic decimal correction, author contact, nutrition-table join, or 25-to-20 temperature relabeling was performed. Source labels 18/25 remain literal identifiers.

Maternal-family intervals condition on observed survivors, available measurements, and the realized host-plant/greenhouse environment. They are descriptive, unadjusted for multiple comparisons, and do not quantify independent plant/chamber replication. No adult fecundity, flight performance, elemental flux, population growth, or wastewater causal effect is estimated.

## 5. Meaning for the gesui comparison

The retained consumer response is improvement in measured adult size, particularly thorax fresh mass, and in adult fresh-mass output per assigned larva when moving from low to medium nutrient supply. Its persistence within sex helps separate size changes from adult sex composition. The tissue and fat-proxy measurements make explicit which aspect of consumer biomass was measured, while leaving reproduction and ecosystem services unresolved.

This strengthens endpoint interpretation for comparison with potential host matching in basin analyses. It does not connect the laboratory dose directly to basin EQR or demonstrate transfer of wastewater nutrients through the terrestrial food web. Both current Lycaena sources concern Polygonaceae hosts; a legume/non-legume guild comparison remains outside the available experiments.

## Reproduction and verification

Pinned source: `lycaenid-conversion-sources` artifact from [run 49098480776](https://github.com/zuizui0223/gesui/actions/runs/49098480776), Dryad v3/API 146617. Each script checks original source hashes.

```bash
python scripts/replay_tityrus_sex_composition_20261214.py --root work/lycaenid_conversion_sources --out work/tityrus_adult_allocation/TITYRUS_SEX_COMPOSITION_VERIFIED.json
python scripts/replay_tityrus_adult_compartments_20261214.py --root work/lycaenid_conversion_sources --out work/tityrus_adult_allocation/TITYRUS_ADULT_COMPARTMENTS_VERIFIED.json
python scripts/replay_tityrus_mass_consistency_sensitivity_20261214.py --root work/lycaenid_conversion_sources --out work/tityrus_adult_allocation/TITYRUS_MASS_CONSISTENCY_VERIFIED.json
python scripts/plot_tityrus_adult_allocation_20261214.py --root work/tityrus_adult_allocation --out work/tityrus_adult_allocation/tityrus_adult_allocation
```

Python 3.12, NumPy 2.3.5, Matplotlib 3.10.8. Independent raw-table review matched all mass-omission scenarios and intervals, all within-sex and pooled-standardized means/panels, and all 48 compartment family panels/432 endpoint differences. Maximum reviewed point-estimate discrepancy was 3.1e-14. The new workflow repeats the analyses and checks all numerical receipt fields against committed outputs within 1e-10, excluding software-version metadata, before rendering the figure. The verified run is linked in PR #261.
