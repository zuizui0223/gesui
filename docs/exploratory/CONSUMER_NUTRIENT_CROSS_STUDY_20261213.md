# Consumer nutrient response: independent-study source panel (2026-12-13)

Continuation of gesui #258, not chocho. The existing Meulepas source results, all discrepancy HOLDs, aquatic results, and original author conclusions remain intact. This is a targeted, not systematic, study panel; no pooled meta-analysis is claimed before independent sources and comparable effect definitions pass.

## Scientific question

Can resource quality enrichment increase herbivore growth while failing to improve survival or cohort production? Does the direction vary with host type, nutrient balance, developmental stage, or temperature? Separate plant fertilizer dose, actual leaf chemistry, consumed resource amount, and consumer output. A response of mean surviving larva size is not food conversion efficiency (requires consumed resource), nor cohort production (requires survival and starting denominator).

## Initial source panel, fixed before opening new payloads

| Source | Data DOI | Design | Eligible outcome |
|---|---|---|---|
| Audusseau et al. 2015, PLOS ONE, 10.1371/journal.pone.0124616 | 10.5061/dryad.cc3jg | N × P nettle fertilization, Aglais urticae, Polygonia c-album, Aglais io | Pupation, mass and development, survival only with denominator and source experimental unit |
| Grutters et al. 2017 | 10.5061/dryad.8ct25 | Parapoynx stratiotata on 11 aquatic macrophyte species | Consumed fresh plant biomass, final consumer mass, plant CNP; not a randomized nutrient dose |
| Fertilizer quantity/type and mycorrhiza study | 10.5061/dryad.6djh9w10m | Trichoplusia ni leaf bioassays | Plant growth, consumption, larval mass/survival; fertilizer formulations not isolated N contrasts |
| Meulepas et al. 2026 | 10.5061/dryad.jsxksn0r1 | A. levana, three N/P diets, two temperatures | Existing literal-label container-level growth/pupal mass; cohort survival HOLD |
| Kurze et al. 2017, Acta Oecologica, 10.1016/j.actao.2017.11.005 | raw source not identified | Two nettle feeders | Published positive direction, not numerical pooling yet |
| Kurze et al. 2018, Oecologia, 10.1007/s00442-018-4266-4 | raw source not identified | Six grass/sorrel feeders, N enrichment | Published negative survival direction, not numerical pooling yet |

The two Kurze reports may represent related experimental programs; do not assume independence without original methods. Three-study public payload screen is intentionally limited, not a representative sample. No treatment labels inferred from favorable outcomes.

## Analysis gates

1. Pin publisher version/size/digest for each source; keep source-level HOLDs. Recover study unit and shared controls, treatment chemistry, stage and denominator from methods/codebook before fitting.
2. For factorial experiments estimate N vs control at fixed P, P vs control at fixed N, and N×P contrast only where all four cells exist. Compute log mean response ratios for strictly positive mass/duration and risk differences for survival with valid denominators; retain signs as outcome-specific (shorter time not higher survival). Model uncertainty at randomized unit, not raw repeated rows. Shared controls and multiple species within a study are dependent.
3. Report paired same-cohort outcomes where valid; unconditional pupal/adult output per initially assigned larva = stage survival × conditional mass, with explicit missing weights and group-level denominators. Do not multiply separate nonmatching cohorts. Efficiency requires measured ingestion/assimilation; fresh host biomass removed and final consumer mass are not dry-mass conversion efficiency.
4. Cross-host feeding experiments test diet quality/consumption associations, not causal nutrient enrichment; analyze separately at actual plant species and trial unit. Never pool with pure N-addition contrasts. Select moderator hypotheses from independently measured host baseline nutrition, life history, and treatment chemistry, not host winners/losers after result inspection.
5. Formal pooled effects only after enough independent experiments with comparable endpoint and variance; study-level sensitivity and prediction intervals, random study effects where estimable. Pilot results must retain null and negative directions. No direct wastewater exposure in these experiments.

Current status: source acquisition and schema screen implemented. No new experimental effects or pooled estimate yet.

## Source acquisition and executed factorial reanalysis (13 Dec 2026)

All three publisher archives acquired and each listed file digest and size verified: [source audit run 49089460449](https://github.com/zuizui0223/gesui/actions/runs/49089460449). Audusseau 2015 v1/12749, four files; Grutters 2016 (data published 2017) v1/17641, two files; fertilizer/mycorrhiza v3/98555, two XLSX files. Raw archive SHA256 respectively 3eb42d6f217fb7a2aa5769b40d9a4c52b9c051b040fb08102be9942271892348, 5d58ee0d303925852bdf090c183dd36cdb8bde1989de4f0c4ea92b9bc902b6bd, b87ab0f150cebfa5fd883c851c1b2aee748340a71cd6fcdfeb7357ee41a6f9. The mycorrhiza workbooks are source-verified only, not yet parsed for experimental outcomes.

[Audusseau 2015 factorial run 49089561607](https://github.com/zuizui0223/gesui/actions/runs/49089561607) SUCCESS. [Verified numeric receipt](../../results/consumer_nutrient_cross_study_20261213/AUDUSSEAU2015_FAMILY_REPLAY_VERIFIED.json). 107 survival family-treatment cells, 954 performance rows, 78 plant chemistry samples; 637 positive pupal mass values. All performance rows have status S, so status does not discriminate outcomes; analyses are of recorded mass and duration, not proof of a complete survivor cohort. Survival denominators 396/345/227 for A. urticae/A. io/P. c-album total 968, below 1546 originally assigned larvae. Purposeful chemistry sampling noted in source; exact missing-cohort identity not established. Only one family-treatment cell passed the complete-cohort mass arithmetic check and no paired treatment comparisons did. Unconditional cohort mass remains HOLD. Family/clutch equal comparisons, observed mass log response ratios, separate source survival risk differences, descriptive family bootstrap, not an exact reproduction of original covariate-adjusted models.

| N vs control | Mass log RR | Days log RR | Survival risk difference |
|---|---:|---:|---:|
| A. urticae | .090636 (11) | -.126467 (11) | .072278 (12) |
| P. c-album | .064839 (7) | -.029804 (7) | .039569 (7) |
| A. io | -.037053 (3) | .034968 (3) | -.063856 (7) |

Numbers in parentheses are matched family/clutch counts. A. urticae, N vs control: 11 matched families with both measured mass and source survival; 6 heavier but not higher survival, 4 heavier but lower survival. P. c-album, P vs control: 7/7 positive mass responses, 4/7 heavier but lower survival. Adding P at high N: source survival declines in all 7 P. c-album families, mean -0.193424, descriptive bootstrap [-0.271542,-0.114512]; this is a post-hoc contrast, not general toxicity or independent multi-study evidence. Original authors reported no overall fertilization survival effect. Plant N concentrations: control 4.067%, N 7.338%, P 3.537%, N+P 7.084%; leaf P: .747%, .506%, .964%, .702%. Treatment chemistry is not a same-individual diet measurement. Report full factorial and family-0 exclusion sensitivities in receipt. No claims of independently replicated species effects across studies or formal pooled meta-analysis.

## Verified aquatic feeding reanalysis (13 Dec 2026)
[Source-locked replay 49089736749](https://github.com/zuizui0223/gesui/actions/runs/49089736749) SUCCESS after preserving original parser and chemistry-gate failures. All three independent chemistry samples for Myriophyllum aquaticum contain NA in N/P/C; no imputation; 10 of 11 host species retained. Four herbivore trays plus four controls per retained host, three larvae pooled in each herbivore tray per source methods. Rank association of control-adjusted fresh plant mass removal with final pooled consumer dry mass: rho .818182, leave-one-host-out range [.766667,.85]. N concentration with final mass rho .478788 [.30,.75]; P .103030 [-.05,.35]; N:P .454545 [.25,.65]. Leave-one-host-out MSE of consumption-proxy only = 3.956826; adding N = 4.131798 (-4.42% gain), P = 5.124408 (-29.51%). This is a post-result descriptive prediction diagnostic, not a causal test of nutrient quality. Removal and final mass can covary through survival or larval size; fresh plant loss is not dry-mass ingestion. Initial consumer dry mass absent, so no growth or conversion efficiency calculated. [Verified host-level receipt](../../results/consumer_nutrient_cross_study_20261213/GRUTTERS2016_AQUATIC_HOST_REPLAY_VERIFIED.json).

## Fertilizer–mycorrhiza source gate
[Getman-Pickering et al. 2021 original methods](https://doi.org/10.1111/1365-2664.13833) and [Dryad](https://doi.org/10.5061/dryad.6djh9w10m). [Schema run 49090904441](https://github.com/zuizui0223/gesui/actions/runs/49090904441) checked both pinned workbook digests. Original tables include 137 and 81 rows with shared high-fertilizer pot IDs and matching source fields in examples. Codebook defines recorded damage, biomass, foliar chemistry, protease inhibition and Atesome (visible feeding vs death before visible feeding); no unambiguous codebook for log_cat/logs. Do not reconstruct mass or individual survival from those fields. A new pot-level replay [49090974617](https://github.com/zuizui0223/gesui/actions/runs/49090974617) checks exact table overlap and tests source endpoints separately, including original zero-filled damage field only as a sensitivity. No pooling two tables as independent experimental studies.

## Verified fertilizer–mycorrhiza pot reanalysis (13 Dec 2026)

[Original singleton-ID sensitivity run 49091031541](https://github.com/zuizui0223/gesui/actions/runs/49091031541), biological computation succeeded. [Verified receipt](../../results/consumer_nutrient_cross_study_20261213/GETMAN_PICKERING2021_POT_REPLAY_VERIFIED.json). Original strict all-row run 49090974617 failed on duplicated pot 148 in workbook 1: identical biomass and damage, conflicting measured N/C/S and C:N values. The post-HOLD sensitivity excludes both rows rather than choosing one; 135/137 and 81/81 rows retained respectively. 48 pot IDs shared across tables; 44 exact shared-field matches, three biomass-only differences and pot 171 has conflicting fertilizer/chemistry/damage. The article explicitly says high inorganic plants are shared. No cross-table pooling or independence assumption; 168 unique retained ID labels do not establish independent replicates. 

Mycorrhiza versus no mycorrhiza, within original inorganic fertilizer levels (unadjusted pot means, descriptive resampling):

| Fertilizer level | Plant biomass, g (myco vs control) | Recorded visible feeding fraction | Recorded leaf damage among observed rows (mm2) |
|---|---|---|---|
| Low | .409616 vs .219871 (+86.3%) | .380952 vs .772727 (RD -.391775; descriptive 95% [-.670996,-.112554]) | 2.6875 vs 3.264706 (8 vs 17 observed) |
| Medium | .576937 vs .589394 (-2.1%) | .458333 vs .619048 | 1.5 vs 5.5 (-72.7%; 11 vs 13 observed; difference interval [-7.79021,-1.06294]) |
| High | .686901 vs .932099 (-26.3%) | .541667 vs .695652 | 2.884615 vs 4.875 |

At low fertilizer the biomass mean increases yet visible feeding records decrease. This is a descriptive within-level endpoint dissociation in the same source, not a claim that more biomass directly reduced feeding. Atesome=0 is death before visible feeding; handling losses and individual survival are not identifiable. At medium fertilizer the original zero-filled damage field also decreases (0.6875 vs 3.404762; -79.8%); zero filling is not treated as verified consumption. In the second table Fox Farm mycorrhizal plants had lower leaf N (1.931740 vs 3.265819%, n=9/8; difference -1.334079, descriptive interval [-2.1660,-.3867]), and lower recorded damage (3.75 vs 16.333333, n=4/6; difference -12.583333, interval [-19.25,-5.08333]). Conditional observed-row damage is selection-sensitive. High inorganic plants shared with table 1; no independent replication. The original authors already reported fertilizer-dependent biomass/resistance patterns; these diagnostics quantify their separate endpoints and data issues, not new treatment effects. Undefined log_cat/logs and individual survival denominators remain HOLD.

## Evidence-tier decision
Three distinct source designs now independently acquired and reanalyzed, plus the Meulepas parent. Do not combine estimates as a formal meta-analysis: factorial fertilizer manipulations (N/P or NPK), cross-host chemistry, and mycorrhiza treatment are different exposures; recorded damage, final dry mass, mean pupal mass, source survival and growth are different outcomes. Preserve both positive and null/negative results. Next primary target is an independent open experiment with known initial cohort size, observed intake and complete final outcomes, to test the resource-to-consumer conversion explicitly. No direct wastewater effect has been identified by these experiments. No main merge.
