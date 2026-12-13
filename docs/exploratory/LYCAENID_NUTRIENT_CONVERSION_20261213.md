# Lycaenidae: nutrient dose, ingestion, and conversion (2026-12-13)

Continuation of gesui PR #259; motivated by the author's plant--consumer matching analyses, not a claim that basin EQR transfers nutrients into terrestrial larvae. The existing basin result is an association in potential host records, not observed diet, and the catalogue legume-only versus mixed/non-legume comparison is not a randomized nutrition experiment.

## Locked source panel

- Raharivololoniaina, Berweiler & Fischer (2021), Ecosphere e03891, doi:10.1002/ecs2.3891, Dryad doi:10.5061/dryad.7m0cfxpvs. L. tityrus on Rumex acetosa; three N doses and two *plant-growing* temperatures, common larval temperature. Split-brood individually reared larvae; nutritional-index subset initially 12 per cell, separate from 110 per cell main cohort.
- Lebigre, Vanderbeken, Turlure & Schtickzelle (2018), Ecological Entomology, doi:10.1111/een.12525; PANGAEA publication series 888421, children 888417, 888418, 888420. L. helle; three levels spanning average natural leaf N, highest field-recorded leaf N, and above observed field levels. Growth, ingestion and assimilation processes. License CC BY 3.0.
- Context only: Fischer & Fiedler (2000), doi:10.1007/s004420000365, L. tityrus increased early growth but worse later survival/size; Raharivololoniaina et al. (2025), doi:10.1007/s00442-025-05690-8, negative N response in some altitude/temperature conditions (original data on request). These do not count as additional raw-data analyses.
- No confirmed independent legume-feeding dataset yet; do not generalize to all Lycaenidae or infer nutrient moderation by host family from these two Polygonaceae feeders.

## Prospective scope

1. Acquire Dryad exact version and file SHA256/size; PANGAEA exact DOI metadata and locally computed SHA256. Preserve HOLDs.
2. Identify actual intake, initial/final larval mass, frass, ECI/ECD, source units, repeated individual IDs and family/plant treatment blocks before fitting. ECI requires compatible dry intake and mass gain, ECD compatible assimilated intake; otherwise retain only source-defined indices. Avoid reinterpreting relative growth as efficiency.
3. Compare the middle dose vs low and high vs middle separately, within plant-growing temperature and other design strata. Avoid fitting one linear slope across the three doses. Explicitly distinguish plant temperature from larval temperature.
4. For paired observations decompose mass output differences into intake and source-defined conversion components. Check identity on the same samples; no assumed zero for absent/failed individuals. The final-instar subset cannot establish whole-cohort efficiency or survival. Where source records and denominators permit, calculate stage-specific survival separately; never multiply unrelated subset means.
5. Report source-specific uncertainty and leave-family or individual sensitivity as permitted by design. Separate repeated-day within-individual data and shared host/clutch. No formal pooled meta-effect unless comparable endpoints and independent study replicates are identified. Both articles already discuss nutritional mechanisms; new analysis must be explicitly distinguished from prior-art replication.
6. Keep prior gesui water/land network results and positive/negative experimental results unchanged; no main merge or manuscript claims.

Status: acquisition code and reproducible workflow registered; raw data modeling awaits schema and integrity audit.
