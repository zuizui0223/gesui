# Tityrus: body proportions and developmental timing

Date: 2026-12-14. Continuation of [draft gesui PR #261](https://github.com/zuizui0223/gesui/pull/261), using the same pinned Dryad main-cohort file. These are exploratory reanalyses of a published experiment, not new independent experimental evidence.

## Current conclusion

Low-to-medium host-plant nitrogen treatment is associated with **heavier observed adults and shorter development after treatment allocation**, within each recorded sex and both literal source groups. Both directions persist when families implicated by whole/part mass inconsistencies are omitted from both comparison arms. The shortening is mainly in the post-allocation larval interval.

The retained absolute thorax-mass increase does **not** imply a uniform increase in relative thorax size. Group-18 females have a lower thorax fraction of thorax plus abdomen at medium versus low dose. Direct female-minus-male response contrasts remain uncertain on common-family panels. Supplementary abdomen-conditioned models retain positive medium/low thorax contrasts in males, but they condition on a post-treatment trait and do not identify causal allocation.

Higher dose does not establish further shortening within either sex. Group-25 females do retain additional adult-mass gain, so a blanket statement that the high dose has no effect would be incorrect. This survivor phenotype is distinct from the previously qualified high-dose output per initially assigned larva.

![Size, time and proportions](../../figures/lycaenid_nutrient_conversion_20261214/tityrus_size_time_allocation.png)

## 1. Observation clocks and matched support

[Development/size receipt](../../results/lycaenid_nutrient_conversion_20261214/TITYRUS_DEVELOPMENT_SIZE_VERIFIED.json) · [replay script](../../scripts/replay_tityrus_development_size_20261214.py) · [source definitions](TITYRUS_RELATIVE_ALLOCATION_TIME_SOURCE_NOTE_20261214.md).

All 537 recorded larval durations equal the calendar difference between pupation and treatment allocation. All 521 pupal durations equal eclosion minus pupation; the two intervals sum to allocation-to-eclosion time. Dates are explicitly parsed as month/day/year. The clock begins at allocation, not hatching. No four-day offset is added and no generation time is inferred.

The joint phenotype panel contains 520 observed adults with known sex, adult mass and both intervals. Sample 475 has dates but lacks mass and sex, and is not assigned either. Every mass/time contrast uses the same individuals within each family, sex and treatment cell. Eclosion failures and diapause are not zero-duration observations.

The README describes adult mass on the day after eclosion; the article describes later weighing of frozen adults. This preservation/timing discrepancy is retained. The analysis uses the deposited adult phenotype label and does not infer a mass trajectory or growth increment.

Eligible maternal families must have a measured adult of the relevant sex in both doses. Cell means are computed first, then family differences receive equal weight. Each bootstrap draw resamples the whole family vector of mass, larval, pupal and total-time differences. The 4,999 draws preserve mass/time correspondence and the larval+pupal=total identity.

### Medium minus low: all recorded paired families

| Group | Sex | Families | Adult fresh mass, mg | Allocation-to-eclosion days |
|---|---|---:|---:|---:|
| 18 | Female | 14 | +6.467 [3.356, 9.618] | -3.131 [-5.083, -1.405] |
| 18 | Male | 22 | +7.451 [5.842, 9.116] | -1.909 [-3.264, -0.303] |
| 25 | Female | 14 | +5.814 [1.246, 10.547] | -3.702 [-6.321, -1.333] |
| 25 | Male | 18 | +5.687 [3.725, 7.719] | -2.616 [-3.704, -1.537] |

### Medium minus low: source-consistency sensitivity

The existing whole/part-mass rule flags ten individuals across seven families. For this size/time sensitivity, a family is omitted from both arms when either compared treatment cell has such a flag. No measurement is repaired and no individual unknown mass becomes zero.

| Group | Sex | Families | Adult fresh mass, mg | Allocation-to-eclosion days |
|---|---|---:|---:|---:|
| 18 | Female | 12 | +6.857 [3.058, 10.350] | -3.569 [-5.736, -1.611] |
| 18 | Male | 20 | +7.501 [5.749, 9.264] | -2.021 [-3.500, -0.343] |
| 25 | Female | 11 | +6.263 [2.872, 9.588] | -1.576 [-3.083, -0.242] |
| 25 | Male | 14 | +5.182 [2.862, 7.581] | -2.565 [-3.589, -1.512] |

These comparisons establish the two directional contrasts on the stated survivor panels. They do not show that every individual becomes heavier and faster, or that greater mass causes a change in developmental time. A treatment-associated difference and an individual physiological tradeoff are different estimands.

The fractions of jointly resampled means in the heavier-and-shorter quadrant are 0.9998, 0.9910, 0.9910 and 1.0000 in the order above. These values describe resampling stability; they are not posterior probabilities, p-values or proportions of larvae benefiting.

### Which stage accounts for the time difference?

Same sensitivity panels and same individuals as above:

| Group | Sex | Post-allocation larval days | Pupal days |
|---|---|---:|---:|
| 18 | Female | -3.083 [-5.194, -1.194] | -0.486 [-1.153, 0.167] |
| 18 | Male | -1.598 [-2.978, -0.014] | -0.423 [-0.750, -0.103] |
| 25 | Female | -1.502 [-2.948, -0.242] | -0.074 [-0.559, 0.492] |
| 25 | Male | -2.595 [-3.560, -1.524] | +0.030 [-0.696, 0.827] |

The post-allocation larval interval accounts for most of the shorter total interval. Most pupal contrasts remain uncertain, although the group-18 male pupal interval is shorter. Durations are reported alongside attained mass; no adult-mass/day or log-mass/day index is introduced as measured biomass production.

### High minus medium: source-consistency sensitivity

| Group | Sex | Families | Adult fresh mass, mg | Allocation-to-eclosion days |
|---|---|---:|---:|---:|
| 18 | Female | 13 | +1.135 [-2.405, 4.532] | +0.436 [-0.744, 1.782] |
| 18 | Male | 21 | -0.667 [-3.348, 1.808] | +0.913 [-0.008, 1.925] |
| 25 | Female | 14 | +3.933 [0.899, 7.183] | -0.268 [-1.571, 0.964] |
| 25 | Male | 16 | +1.707 [-0.218, 3.823] | +0.016 [-1.432, 1.411] |

All total-time intervals include zero, as do the corresponding recorded-source within-sex comparisons. Additional time shortening is not established. Group-25 females nevertheless have positive mass differences both before omission (+3.173 [0.330, 6.164] mg, 16 families) and after it. This is conditional adult mass, not output per initially assigned larva or a sex-specific survival effect.

The secondary all-sex group-18 comparison has a longer high-versus-medium interval, but the separate within-sex panels do not establish general slowing. It remains a secondary result in the receipt. Neither lack of further shortening nor uncertain high-dose cohort output establishes a universal medium-dose optimum.

## 2. Fresh body proportions

[Relative-allocation receipt](../../results/lycaenid_nutrient_conversion_20261214/TITYRUS_RELATIVE_ALLOCATION_VERIFIED.json) · [replay script](../../scripts/replay_tityrus_relative_allocation_20261214.py).

This panel requires only eclosion, known sex and positive whole-adult, abdomen and thorax fresh masses: 520 raw records, 510 after the fresh whole/part consistency check. It intentionally differs from the prior six-endpoint dry/fat panel of 515/503. Unrelated dry-mass, extraction or chemistry issues do not filter these fresh-only comparisons.

Let T, A and M denote thorax, abdomen and whole adult fresh mass. The endpoints are log(T/A), 100T/(T+A), 100T/M and 100A/M. The two dissected compartments do not include every whole-adult part, so T/(T+A) must not be called the thorax fraction of the entire adult. Ratios and absolute masses answer different questions.

### Medium minus low: thorax fraction of thorax plus abdomen

| Group | Sex | Raw difference, percentage points | Consistency sensitivity | Families raw / sensitivity |
|---|---|---:|---:|---:|
| 18 | Female | -4.546 [-7.990, -1.418] | -3.277 [-5.325, -1.197] | 14 / 14 |
| 18 | Male | +0.596 [-0.948, 2.221] | +0.596 [-0.912, 2.179] | 22 / 22 |
| 25 | Female | -1.724 [-5.798, 1.203] | -0.185 [-1.776, 1.466] | 14 / 14 |
| 25 | Male | +0.365 [-2.980, 3.861] | +0.115 [-1.204, 1.378] | 18 / 17 |

Group-18 female log(T/A) changes by −0.13310 [−0.21618, −0.04839] in the consistency sensitivity, corresponding to a 12.46% lower family-weighted geometric ratio. Their two-compartment thorax fraction changes from 58.033% to 54.756%. This occurs alongside the previously retained absolute thorax-mass increase.

Whole-body fractions clarify this pattern: group-18 females have an abdomen/whole change of +4.098 [2.525, 5.602] percentage points, whereas thorax/whole is −0.690 [−2.715, 1.271]. Group-18 males have thorax/whole +2.369 [0.899, 3.874] points and an uncertain abdomen/whole change. These are fresh-mass composition measures; they do not establish allocation to eggs, muscles, flight capacity or reproduction.

### High minus medium: thorax fraction of thorax plus abdomen

| Group | Sex | Raw difference, percentage points | Consistency sensitivity | Families raw / sensitivity |
|---|---|---:|---:|---:|
| 18 | Female | -1.062 [-3.738, 1.523] | -0.671 [-2.500, 1.239] | 15 / 15 |
| 18 | Male | +0.379 [-0.874, 1.624] | +0.379 [-0.915, 1.603] | 23 / 23 |
| 25 | Female | -0.189 [-3.569, 3.733] | -0.607 [-2.198, 1.089] | 16 / 16 |
| 25 | Male | +2.443 [-0.635, 6.396] | +1.578 [-0.951, 5.004] | 20 / 20 |

All within-sex high-minus-medium fraction intervals include zero. The JSON retains the secondary high-minus-low contrasts and pooled-sex summaries as well; the primary comparison is not selected by its sign.

### Direct comparison of female and male responses

The planned direct contrast uses only families with both sexes present in both doses. It averages, within each family, female dose change minus male dose change in log(T/A). It does not compare significance labels from separate sex panels.

| Group | Contrast | Families | Female minus male log-ratio response [95% interval] |
|---|---|---:|---:|
| 18 | Medium N-Low N | 14 | -0.1134 [-0.2314, 0.0017] |
| 18 | High N-Medium N | 15 | -0.0364 [-0.1392, 0.0744] |
| 25 | Medium N-Low N | 9 | -0.0110 [-0.1745, 0.1662] |
| 25 | High N-Medium N | 13 | -0.1504 [-0.3239, 0.0053] |

All four intervals include zero. The supported group-18 female result does not by itself establish a differential response between sexes in this reanalysis. The original article reported a nitrogen-by-sex term in a different full-factorial model; the restricted, adjacent-dose common-family comparisons here are different estimands and do not overturn that analysis.

## 3. Supplementary conditional allometry

Within each sex and source group, fit:

```text
log(thorax fresh mass) = maternal-family intercept
                        + slope * log(abdomen fresh mass)
                        + medium-dose indicator + high-dose indicator
```

Slopes are estimated separately for each sex/group but assumed common across doses within a model. Each family receives unit total weight, divided among its observed adults. Within-family centering removes family intercepts. The bootstrap resamples complete families with all their recorded doses, preserving this weighting.

### Conditional geometric thorax ratio, medium versus low

| Group | Sex | Raw conditional medium/low ratio | Fresh-consistency sensitivity | Log-abdomen slope, sensitivity |
|---|---|---:|---:|---:|
| 18 | Female | 1.129 [1.009, 1.220] | 1.042 [0.972, 1.126] | 0.465 |
| 18 | Male | 1.173 [1.104, 1.242] | 1.173 [1.101, 1.241] | 0.471 |
| 25 | Female | 1.101 [1.010, 1.194] | 1.033 [0.971, 1.093] | 0.689 |
| 25 | Male | 1.137 [1.030, 1.229] | 1.109 [1.015, 1.191] | 0.399 |

Male conditional ratios remain above one in both source scenarios. Female estimates depend on source consistency: their raw intervals are wholly above one but include one after fresh-mass exclusions. Consequently the original raw female conditional contrast is not a source-quality-robust inference.

Every logical panel has observed abdomen-size overlap among the three doses: 7.8–17.2 mg (18F), 4.0–11.0 mg (18M), 9.2–21.9 mg (25F), and 3.7–13.4 mg (25M). These are pooled observed-range checks. Models fit the full ranges and all available families; they are **not** re-fitted only within common ranges or restricted to the paired families used in each ratio contrast. Overlap checks do not verify parallel slopes or within-family positivity.

Because abdomen size is affected after treatment, conditional model ratios are descriptive associations under the stated model. They are not total treatment effects, direct causal effects, causal mediation or measured resource allocation. No direct allometric sex-interaction test was fitted; different signs of interval exclusion between sex panels do not establish such an interaction. All corresponding high-minus-medium conditional-ratio intervals include one.

## 4. Meaning for the gesui evidence chain

The retained consumer response now has a time dimension: low-to-medium treatment yields heavier observed adults after a shorter post-allocation development interval. Its persistence within sex and under mass-flag family omissions strengthens the interpretation of the measured response. It does not resolve unmeasured reproductive output or selection into the adult sample.

Absolute thorax growth, relative compartment composition and abdomen-conditioned thorax size are separate endpoints. Their differences prevent the absolute-mass result from being automatically described as increased flight investment. The current data support reporting attained size and developmental timing, with body proportions as qualified secondary information.

The original publication already reported increased size, shorter development and sex-dependent ratios. The contribution here is transparent endpoint definition, same-individual/family support, source-consistency sensitivities and explicit limits on adjusted comparisons. No new experimental replication, pooled meta-effect, actual wastewater exposure, elemental flux or ecosystem-service response is established. Low/medium/high refer to the study's plant-fertilizer treatments, not general environmental thresholds.

## 5. Reproduction and verification

Source: pinned Dryad v3/API 146617, archived in the `lycaenid-conversion-sources` artifact from [run 49098480776](https://github.com/zuizui0223/gesui/actions/runs/49098480776). Both analyses verify source members; archive and README hashes are recorded. Literal source groups 18/25 are preserved because the article/plant-file 18/20 discrepancy remains unresolved.

```bash
python scripts/replay_tityrus_relative_allocation_20261214.py --root work/lycaenid_conversion_sources --out work/tityrus_size_time_allocation/TITYRUS_RELATIVE_ALLOCATION_VERIFIED.json
python scripts/replay_tityrus_development_size_20261214.py --root work/lycaenid_conversion_sources --out work/tityrus_size_time_allocation/TITYRUS_DEVELOPMENT_SIZE_VERIFIED.json
python scripts/plot_tityrus_size_time_allocation_20261214.py --root work/tityrus_size_time_allocation --out work/tityrus_size_time_allocation/tityrus_size_time_allocation
```

All time-analysis mass estimates, family counts and intervals match the existing sex analysis across 16 sex/contrast/scenario panels. Stage-time identities hold through resampling to 5.33e−15 days. All eight allometric models completed 4,999 finite full-rank bootstrap refits each. Explicit-family-dummy weighted least squares independently reproduced centered-model coefficients to 4.61e−15.

A separate original-CSV review reproduced the four logical low-to-medium proportion panels, exact family support and direct sex-response contrasts (maximum discrepancy 1.68e−15); all four family-omitted mass/time contrasts reproduced exactly. The logical allometric models also matched independent full-dummy fits to 2.44e−15. No blocking issue was found.

Intervals are descriptive, unadjusted for multiple comparisons and conditional on available survivors and the realized host-plant/greenhouse experiment. Python 3.12, NumPy 2.3.5 and Matplotlib 3.10.8 are recorded. The new workflow repeats both analyses, compares every numerical receipt field within 1e−10 while excluding software metadata, renders the figure and archives outputs. Its execution status is linked in PR #261.
