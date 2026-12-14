# L. tityrus adult-trait source audit — 2026-12-14

Scope: definitions, integrity, and permissible interpretation of adult compartments in the existing 660-larva source. No measurements are repaired; no nutrition-table join, fecundity estimate, or new independent experiment is implied.

## Source and published methods

Primary article: [Raharivololoniaina, Berweiler & Fischer (2021), Ecosphere, doi:10.1002/ecs2.3891](https://esajournals.onlinelibrary.wiley.com/doi/10.1002/ecs2.3891), Methods, Table 2, Results, and Study limitations; accessed 2026-12-14.

After adult eclosion, sex was determined and butterflies were frozen. Whole adults were weighed later; head, wings, and legs were removed before thorax and abdomen were separated and weighed. Abdomens were dried at 60 degrees C for 24 hours, weighed, solvent-extracted twice using dichloromethane, dried again, and reweighed. Reported fat is the loss of dry abdominal mass, expressed relative to initial abdominal dry mass. Thoracic C/N analyses used dried samples. Adult reproduction was not measured.

The original article already reports larger thorax and abdomen masses with fertilization. Nitrogen's main effect on fat fraction was unsupported (Table 2, P = 0.5106), while the thorax–abdomen ratio showed a nitrogen-by-sex interaction. The authors interpret compartments as allocation proxies, not measured reproductive or flight performance. These findings establish prior art; a different family-weighted or cohort-output estimand is a reanalysis.

## Deposited definitions and availability

Dataset: [Dryad doi:10.5061/dryad.7m0cfxpvs](https://doi.org/10.5061/dryad.7m0cfxpvs), version 3 / API 146617. Read `0_Read_me.docx` and `1_Butterfly_Species_performance.csv` from the acquired archive. The CSV SHA256 was rechecked:

`9b298e8b95a661cdd5d9b0d80cd5a1a92ecbacca638d8ff55cf8cd45b9dae3f7`

The README describes adult mass on the day after eclosion; the paper describes weighing after freezing. Neither provides enough preservation detail to reconcile inconsistent mass tuples. Keep the original measurement labels.

| Source field | Deposited definition / denominator | Nonmissing records |
|---|---|---:|
| `Adult.mass_mg` | Whole adult mass, mg | 520 |
| `Ab.fresh.mass_mg` | Fresh abdominal mass, mg | 520 |
| `Ab.dry.mass_mg` | Initial dry abdominal mass, mg | 517 |
| `Ab.dry.mass.fat.free_mg` | Dry abdominal mass after extraction, mg | 515 |
| `Th.fresh.mass_mg` | Fresh thoracic mass, mg | 520 |
| `Th.Ab` | Thorax fresh mass / abdomen fresh mass | 520 |
| `Fat.content_mg` | Initial dry abdomen minus extracted dry abdomen | 516 |
| `Fat.content..` | Fat mass / initial abdominal dry mass, percent | 516 |
| `Nitrogen.content..`, `Carbon.content..` | Thorax composition, percent of dry mass | 497 each |
| `CN.ratio` | Deposited C/N ratio | 497 |

## Direct source checks

The following are logical or algebraic checks, independent of the sign of any treatment contrast. Counts below cover the entire deposited file unless explicitly restricted. A 0.15 mg allowance was used for fresh whole/part and fresh/dry discrepancies; every listed whole/part excess is at least 1.9 mg. Chemistry uses a 100.02-percent allowance. These are sensitivity rules, not evidence identifying which source column is erroneous.

| Check | Result and affected IDs |
|---|---|
| Abdomen fresh mass exceeds whole adult mass | 7: 14, 15, 17, 21, 42, 413, 510 |
| Abdomen + thorax fresh mass exceeds whole adult mass | 10: the seven above plus 125, 205, 586 |
| Abdominal dry mass exceeds fresh mass | 2: 297 (6.9 vs 4.0 mg), 349 (6.2 vs 5.1 mg) |
| Extracted dry mass exceeds initial dry mass | 169: 6.7 vs 2.5 mg; recorded fat is zero instead of the recorded mass difference of -4.2 mg |
| Fat recorded without either input mass | 536: fat mg and percent both zero, both abdominal dry masses missing |
| Recorded fat zeros | 23; 21 have equal recorded dry masses, while 169 and 536 have the conflicts above |
| Carbon or nitrogen exceeds 100.02 percent | Carbon: 34 records; nitrogen: 1 record (579) |
| C + N exceeds 100.02 percent | 47 of 497 chemical records; 46 among the 494 with recorded adult eclosion |
| Chemistry on records without adult eclosion | 384 and 421 have pupal-death dates; 619 has a larval-death date |

Every deposited thorax/abdomen ratio matches its component fields within 0.0001, including grossly inconsistent tuples. Every C/N ratio similarly matches C divided by N within 0.0001, including impossible percentages. Thus, algebraic agreement of derived ratios cannot validate the underlying measurements. Except for 169, the available fat-mass differences agree; available fat percentages agree with fat/dry-abdomen calculations within 0.0001 percentage points. Such agreement likewise cannot validate the fresh/dry conflicts.

## Decisions for the adult-allocation analysis

1. Use phenotype-specific flags and report both recorded-source and logical-consistency sensitivities. A whole/part discrepancy identifies an inconsistent tuple; it does not establish that the adult-mass field or any particular compartment field is wrong. Do not silently divide a value by ten, clamp a negative mass difference, or replace missing measurements with zero.
2. Retain the 21 internally consistent fat zeros when an analysis supports zero values. They mean no measured mass loss at the deposited resolution, not demonstrated absence of all lipid. Treat 169/536 as unresolved for fat endpoints; further compartment checks may exclude otherwise algebraically consistent rows.
3. Describe fresh compartments as body-mass allocation and extracted abdominal mass as the source-defined fat proxy. Thorax mass is not measured flight capacity, and abdominal mass is not egg number, fecundity, or lifetime reproduction. Sex composition and survivor selection can change compartment averages.
4. Hold absolute thoracic nitrogen/carbon output. Fresh thorax mass cannot be multiplied by dry-basis elemental percentages to obtain elemental mass, because corresponding thorax dry mass is unavailable. Impossible percentages and chemistry on non-eclosed records also require source clarification. A ratio remaining numerically plausible does not resolve those conflicts.
5. For output per assigned larva, non-eclosion can contribute zero only to adult output within the observed study period. An eclosed adult with missing or flagged phenotype remains unresolved for that endpoint. Complete-family exclusions and any range scenarios must be explicit; observed ranges are not proven bounds on missing values.
6. Preserve the source's literal 18/25 treatment labels, the earlier nutrition linkage hold, and plant/greenhouse replication limits. Family-resampling uncertainty is conditional on this experimental realization. No source correction or author contact is performed by this audit.
