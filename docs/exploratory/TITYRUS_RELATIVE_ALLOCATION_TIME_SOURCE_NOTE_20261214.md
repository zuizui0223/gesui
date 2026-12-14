# L. tityrus relative allocation and development time: source note — 2026-12-14

Scope: primary-source definitions and interpretation boundaries for the follow-up to the adult-allocation reanalysis. This note does not change source values, fit additional models, or establish a new experiment. Numerical results belong in the companion replay outputs and analysis report.

## Primary evidence and reproducible source identity

- [Raharivololoniaina, Berweiler & Fischer (2021), Ecosphere, doi:10.1002/ecs2.3891](https://esajournals.onlinelibrary.wiley.com/doi/10.1002/ecs2.3891): Methods, Table 2, Results, and Discussion. Publisher full text was verified on 2026-12-14. Direct opening became intermittent; an official-page search retrieval remained accessible.
- [Dryad dataset, doi:10.5061/dryad.7m0cfxpvs](https://doi.org/10.5061/dryad.7m0cfxpvs), pinned version 3 / [API version 146617](https://datadryad.org/api/v2/versions/146617). The acquired archive supplies the README and main cohort file; no live replacement is substituted.
- [Deposited README download](https://datadryad.org/api/v2/files/1123426/download), `0_Read_me.docx`, SHA256 `1b3f9e4556b15a7556dec85cd6f3038e5d6bb6be4e1543b2abbcaa3e2202bde9`.
- [Main cohort CSV download](https://datadryad.org/api/v2/files/1123427/download), `1_Butterfly_Species_performance.csv`, SHA256 `9b298e8b95a661cdd5d9b0d80cd5a1a92ecbacca638d8ff55cf8cd45b9dae3f7`.

## Experimental conditions and results already published

The paper reports mean plant temperatures of 18.6/20.8°C, abbreviated 18/20; every larval group shared 25/18°C day/night. Hatchlings received field leaves for four days before assignment. The split-brood experiment used 110 larvae and 60 plants per cell, with leaves selected randomly within treatment. Replicated greenhouses and individual feeder-plant identities are undocumented.

The reported NH4NO3 fertilizer contained approximately 18% N. Five applications occurred approximately weekly during larval feeding:

| Study treatment | Fertilizer volume per application | Total volume per plant |
|---|---:|---:|
| Low | Pure water; base soil N only | No added fertilizer |
| Medium | 0.125 ml in 100 ml water | 0.625 ml |
| High | 0.245 ml in 100 ml water | 1.225 ml |

The article already reports faster larval/pupal development and greater pupal, thoracic, and abdominal mass with fertilization. Table 2 reports nitrogen-by-sex effects on pupal mass, abdomen mass, and thorax/abdomen ratio; the ratio has nitrogen main-effect P = 0.6552 and interaction P = 0.0007. The discussion attributes the female ratio decline to a stronger abdominal response. Frozen adults were weighed before removing head, wings, and legs and weighing thorax/abdomen. Compartments were functional proxies; flight and reproduction were not measured.

These fertilizer volumes are the study's reported formulation amounts, not measured nitrogen intake by larvae or elemental nitrogen mass. No density or concentration-basis conversion is justified here. Low/medium/high remain study-relative treatment names, not general agronomic thresholds or wastewater doses.

## Deposited development clocks and dates

The README defines the following endpoints, consistently with the main CSV fields:

| Endpoint | Definition used in the reanalysis | Meaning and limitation |
|---|---|---|
| `Larval.time` | Pupation date minus treatment-allocation date | Days of larval development **after allocation**, not since hatching |
| `Pupal.time` | Adult-eclosion date minus pupation date | Days from pupation to eclosion, observed only when eclosion occurs |
| Sum of these durations | Eclosion date minus allocation date | Total development **after allocation**, not egg-to-adult development |
| `Growth.rate` | `ln(pupal.mass_mg) / Larval.time` | Deposited size/time index; no initial larval mass enters the formula |
| `Adult.mass_mg` | Adult body mass on the day after eclosion, per README | An attained adult phenotype, not mass increment during the recorded larval interval |

Dates use month/day/year. For example, Sample 1 has allocation `5/28/2020`, pupation `6/13/2020`, and eclosion `6/25/2020`, with durations 16 and 12 days. Parse dates explicitly as `%m/%d/%Y`; a locale-dependent day/month parser would be incorrect. The development replay's direct reconciliation found that all 537 recorded larval durations and all 521 recorded pupal durations equal their respective date differences. This source note records that companion verification without rerunning it.

There is no deposited hatch-date field. The common four-day preallocation feeding phase does not supply individual observed hatch dates or justify relabelling the recorded clock as hatch-to-adult. Analyses of joint duration and adult size must use the same observed adults for both endpoints. A duration analysis on all pupated larvae answers a different question and must report its separate support.

Although the README describes `Growth.rate` as mean daily gain, its formula lacks an initial mass subtraction or log-mass difference. It is not an observed mg/day increment or a directly measured relative growth rate. Changing the mass unit changes its numerical value. Report development duration and attained size separately; do not introduce a new adult-mass/day or log-mass/day performance endpoint as though an initial-mass trajectory were available. The separate final-instar nutrition table cannot fill that gap because its individual linkage remains unresolved.

## Relative compartments: definitions and panel boundaries

Let `T`, `A`, and `M` denote fresh thorax, fresh abdomen, and whole adult mass from the same record.

| Quantity | Definition | What it describes |
|---|---|---|
| Absolute thorax mass | `T` | Observed thoracic mass |
| Thorax fraction of adult | `T/M` | Thorax as a fraction of the measured whole adult |
| Abdomen fraction of adult | `A/M` | Abdomen as a fraction of the measured whole adult |
| Source `Th.Ab` | `T/A` | Relative thorax and abdomen masses; not a whole-body fraction |
| Thorax fraction of these two compartments | `T/(T+A)` | Composition within the two measured compartments only |

Whole adult mass includes parts removed before compartment weighing. Consequently, `T/M + A/M` is not expected to equal one, and `T/M` must not be renamed `T/(T+A)`. An arithmetic match of source `Th.Ab` to `T/A` does not validate an otherwise inconsistent fresh-mass tuple; the previous audit found such matches even in grossly inconsistent records.

The fresh-only analysis has 520 complete adult/sex/fresh-compartment records and 510 after the existing whole/part consistency rule. This intentionally differs from the previous dry/fat matched panel of 515 complete records and 503 logically consistent records. Dry-fat availability or chemistry flags should not silently determine the fresh-ratio panel. Preserve phenotype-specific flags and distinguish recorded-source from consistency sensitivities. No source field is declared to be the erroneous member of an inconsistent tuple.

## Statistical and biological interpretation

These are analysis decisions, not additional claims made by the experimental paper:

1. **Separate mass from fraction.** Thorax mass can rise while its whole-body fraction stays stable or falls if other compartments grow more. A ratio shift describes composition, not measured resource flux or changed flight performance. A female abdominal response is not observed egg production.
2. **Treat body-size conditioning as descriptive.** The implemented supplementary model uses `log(T) ~ log(A) + dose + maternal-family intercept`, separately within each sex and literal source group. Abdomen size is post-treatment. The fitted dose term describes the conditional association under the specified common-slope model and observed size overlap; it does not identify a direct treatment effect or a causal allocation mechanism. General adjustment for an intermediate variable requires a defined causal estimand and additional assumptions; see [Schisterman, Cole & Platt (2009), doi:10.1097/EDE.0b013e3181a819a1](https://pubmed.ncbi.nlm.nih.gov/19525685/) (primary methodological article).
3. **Keep comparisons on common support.** A comparison before and after allometric or sex standardization must identify whether records, families, sex support, weights, or size overlap changed. A restricted-support result cannot be attributed solely to adjustment. Group-specific size slopes or poor overlap further limit a single adjusted contrast.
4. **Condition adult analyses on observed survival.** The size/time and compartment panels contain eclosed adults with the required measurements. Sex is unavailable for non-eclosed larvae, so the same data do not identify sex-specific survival. Random treatment allocation does not make a survivor-only contrast a population-wide adult-phenotype effect without selection assumptions. Family intervals remain descriptive for the realized plants/greenhouse treatments.
5. **Do not equate a treatment contrast with an individual tradeoff.** Larger adults after fewer postallocation days would establish a joint treatment-associated pattern among measured survivors. It would not demonstrate that an individual size–time tradeoff is absent or that shortened development caused greater size. Within-treatment associations and treatment contrasts are different estimands.
6. **Describe the contribution as reanalysis.** Faster development, larger bodies, and sex-dependent thorax/abdomen responses were reported originally. The present contribution can be explicit clock validation, matched-record relative fractions, paired-family comparisons, and sensitivity to source inconsistencies and survivor support. It does not demonstrate a newly discovered mechanism or actual wastewater performance.

## Wording to use once the new contrasts are verified

If supported on the specified common panels: **Within observed surviving adults, low-to-medium plant fertilization was associated with greater attained size and shorter development after treatment allocation. Relative-compartment comparisons show whether the thorax gain exceeded, matched, or lagged whole-body enlargement, with sex and source-consistency sensitivities reported separately.**

Choose only the relative direction supported by the completed contrasts. Do not predeclare a thorax-fraction increase, interpret conditional allometry as causal allocation, or infer flight ability, fecundity, fitness, nitrogen retention, or a benefit from actual wastewater exposure. Preserve the main CSV's literal 18/25 plant-treatment labels: the paper/plant-file 18/20 versus butterfly-file 18/25 discrepancy remains unresolved, so neither a silent recode nor a numeric temperature-response slope is warranted.
