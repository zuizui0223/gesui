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
