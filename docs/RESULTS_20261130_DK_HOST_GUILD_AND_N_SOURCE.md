# Denmark functional versus taxonomic dominance: signed original run and atmospheric N source stop
## Original 2025 site-level analysis
Run 46314075241, head 3264b022fc5223d4a680c6d3dbcd6e758c39b7b0, job 141506813867, artifact 15331730088 digest sha256:3b18c97a1fc1a63912e85c97c83cceadd85bfdcd03cbdfb3636c6f95bc3c203c. Replayed licensed original source; 139 sites, six geographical regions, region fixed effects + log survey days + original 500m WorldCover. Whole-region bootstrap 3000. Nominal, posthoc, no causal sewage/nutrient claim. Original 286-site pooled counts 28,433, grass 11 species, other known 44, unknown 8. Primary strict cutoff 2.
| Endpoint | Near minus remote [nominal 95%] |
|---|---|
| grass share | .20433 [.09463,.27407] |
| grass rate/linked day | 3.23569 [.05593,5.65940] |
| other-known rate | -1.09479 [-3.98518,1.11202] |
| grass minus other rate | 4.33048 [2.49964,6.67226] |
| total rate | 2.03315 [-3.85757,6.14660] |
| top share | .00254 [-.06275,.06651] |
| top-minus-rest rate | .01711 [-2.30509,1.68058] |
| species richness | .12986 [-1.90459,1.77363] |
| D | -.01212 [-.08543,.05630] |
| D-1/S | .02590 [-.01562,.05490] |
| N2/S | -.06573 [-.13306,.05491] |
Sensitivities retrieved from original artifact in run 46315741192, job 141512095695.
| Sensitivity | Grass share | Grass minus other rate |
|---|---|---|
| all Event days | .20512 [.10474,.27797] | 4.03758 [2.52654,6.45431] |
| top two removed, linked | .12696 [.02700,.24749] | 1.94223 [.36622,4.49742] |
| top two removed, Event | .12934 [.03411,.24127] | 1.66789 [-.10962,4.90718] |
| Nymphalidae, linked | .17390 [.07571,.23005] | 3.14184 [1.56932,4.80890] |
| Nymphalidae, Event | .17597 [.05535,.25031] | 3.01628 [1.69840,4.75559] |
Crop fraction (286 sites): grass share 2.27010 [-.11266,4.87934] per unit fraction; grass minus other rate 43.40451 [-4.29516,96.49413]. Crop is neither a measured N gradient nor direct host availability. All nominal sensitivity intervals, not independent replication. Species-rank dominance and richness not supported. Prior family-level concentration result is a different taxonomic resolution; no claim of more unequal species distribution.
## Atmospheric N source support (STOP retained)
Run 46315826612, head 14fab3ab762eb1c598caed490f658a423851c4ce, job 141512351814, artifact 15331806863 digest sha256:d8f4ac4faec351bdd890f608a089a358b70363f205488d815e34afb8caa390ef. Third-party archived DCE NOVANA DEHM modeled 2022–24 N deposition; 4406 valid multipolygon records, EPSG:25832, 3.97–17.5 kg N/ha/year across source. Original parquet sha256 49babb5e1a260fbb743416eb5997c3b23c19c2141b9e49e3183e2cc2469ed00c. First run unit parser STOP on literal Danish text (not bad data); exact label and source hash pinned before spatial support. All 286 sites uniquely matched, 256 supported sites in eight regions, but only 68 distinct deposition polygons vs fixed 80. No ecology model fit. No original government byte-equivalence verified. Expansion to previously excluded 80 documented old107 sites is a separate retrospective source-only design, not lowering gate. All prior hydrologic/exposure failures, observational and publication completeness limitations retained.
