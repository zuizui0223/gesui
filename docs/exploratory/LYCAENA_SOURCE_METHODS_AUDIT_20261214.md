# Lycaena source-methods audit — 2026-12-14

Read-only primary-source review supporting the follow-up to gesui PR #261. This note corrects source descriptions; it does not repair deposited measurements or establish individual linkage.

## L. tityrus: publisher article

Source: [Raharivololoniaina, Berweiler & Fischer (2021), Ecosphere, doi:10.1002/ecs2.3891](https://esajournals.onlinelibrary.wiley.com/doi/10.1002/ecs2.3891), Methods and Discussion, accessed 2026-12-14.

- Nutritional assays used an initial 12 larvae per treatment **subset**. The paper does not establish an additional, independent 72-larva cohort. Remove the earlier assertion that these were separate from the 110 larvae per treatment.
- There were 60 plants per treatment and six treatments. Larvae were allocated randomly within a split-brood design, reared individually, and supplied daily with leaves from randomly chosen plants within their assigned treatment. Plant-to-larva identifiers are not described.
- Mean plant-growing regimes were 18.6 and 20.8 degrees C, abbreviated 18/20. All larval groups shared day/night 25/18 degrees C. Replicated greenhouses are not documented.
- Nitrogen came from NH4NO3: control water, medium/high total fertilizer volumes 0.625/1.225 ml per plant over five applications.
- Nutritional quantities were converted to fresh-mass equivalents using treatment-specific leaf calibrations. The printed ECD/ECI equations themselves have reversed denominators relative to their names.
- Nutrition Table 3 uses GLMs including initial instar mass; that covariate is absent from the nutrition deposit. The article already reports a medium-dose efficiency maximum at the cooler plant treatment. This pattern is prior-art replication.

## L. tityrus: deposited README and schema

Source: [Dryad doi:10.5061/dryad.7m0cfxpvs](https://doi.org/10.5061/dryad.7m0cfxpvs), version 3 / API 146617. Read `0_Read_me.docx` and the CSV headers directly from the acquired, hash-verified `source.zip`.

README declares GI and CON in mg, DGR in mg/day, but DCON is labelled mg despite being defined as consumption divided by instar duration. It repeats the paper's index-denominator inconsistency. Nutrition lacks family, initial instar mass, and duration columns. The main file identifies family and plant temperature. README states missing values generally reflect death or unavailable measurements. No README rule resolves the nutrition-to-main identifier conflict or the 18/25 versus 18/20 plant-temperature labels.

**Analysis consequence:** preserve both files' raw labels; keep nutrition and main-cohort outcomes separate until biological correspondence is established. Consistency of a common numerical scaling can support relative sensitivity analyses, but it cannot supply undocumented source units, individual identities, or omitted covariates.

## L. helle: primary article and experimental design

Sources: [Lebigre et al. (2018), doi:10.1111/een.12525](https://resjournals.onlinelibrary.wiley.com/doi/10.1111/een.12525); [full article uploaded by author Christophe Lebigre](https://www.researchgate.net/publication/324609987_Host_plant_nitrogen_enrichment_has_both_positive_and_negative_effects_on_the_larval_growth_of_a_specialist_butterfly), Methods pp. 3–5, accessed 2026-12-14. Publisher abstract accessible; full methods verified using the author-uploaded article.

- Fertilization used NPK 6-5-5, not an isolated nitrogen addition. Six approximately 1-square-metre plant trays were allocated two per treatment. Initially C received no fertilizer, T1/T2 received 5/10 ml in five litres every three days; later all trays received common maintenance fertilization. Plant-tray identity is unavailable in the public caterpillar tables.
- Forty-two hatched larvae were randomly allocated and individually reared at day/night 18/10 degrees C. Dishes were repositioned randomly after measurement.
- Leaves were replaced every three days. Body measurements began at 5 mm length; frass collection at 10 mm. Fresh-food intake equals consumed area fraction multiplied by initial fresh leaf mass. Frass was air-dried three days and **weighed**.
- Observation stopped at pupation. Caterpillar dry mass was not measured.
- The paper reports greater maximum mass in T1 than C, no clear T1–T2 difference, and no overall treatment effect on food intake in its mixed model. Its process analysis uses food and residual-frass covariates.

## L. helle: deposited metadata conflict

Source: [PANGAEA.888418, parameter table](https://doi.pangaea.de/10.1594/PANGAEA.888418), accessed 2026-12-14. PANGAEA labels food and caterpillar mass as mg, but labels `Fecal pel` with unit `#`; its derived fields are named `Frass_scaled` and `Residual_Frass`. The paper's measured-frass description and the repository's count-unit label conflict. Neither should be silently selected as verified truth.

**Analysis consequence:** replace the earlier categorical claim that only pellet counts were measured with an explicit mass-versus-count metadata conflict. Do not infer absolute dry conversion efficiency: caterpillar dry mass is unavailable regardless of the frass clarification. Comparisons of repeated observations should use common ordinal windows and report changes in coverage. Uncertainty from individual resampling does not represent independent source-plant/tray or greenhouse replication.

## Decision record

Correct the independent-subset assertion, preserve source unit/label conflicts, distinguish reanalysis from prior-art discovery, and condition all inferential language on the actual experimental units. These corrections leave the previously reconciled 660-larva cohort stage counts intact. They do not authorize a temperature recode, source-data repair, causal wastewater claim, or author contact.
