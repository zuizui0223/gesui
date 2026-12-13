# Larval nutrient quality vs resource availability (2026-12-13)

Author-directed scope: all nitrogen/ phosphorus/ fertilizer and consumer-performance tests belong in **gesui**, not chocho. Keep the earlier chocho resource redistribution results and existing gesui aquatic and terrestrial analyses unchanged.

## Source and estimand

Meulepas et al. (2026), Functional Ecology, [paper](https://doi.org/10.1111/1365-2435.70347), [Dryad](https://doi.org/10.5061/dryad.jsxksn0r1), public dataset version displayed 2026-04-16. Three Urtica dioica fertilizer treatments (N/P kg ha-1 yr-1): np 50/20, Np 300/20, NP 300/80. Two daytime temperatures, 21 and 24 C. 180 A. levana larvae, 30 per cell, 15 sharing a container. Methods say control night 12 C; Table 1 caption says 14 C. Keep daytime labels until discrepancy resolved. Family identities were pooled; two climate chambers are described. Do not assert chamber-level replication.

## Executed published-table calculation, no new biological claim

- N contrast at fixed low P: 21 C +6.67 pp, 24 C +20 pp; descriptive difference-in-differences +13.33 pp.
- P contrast at fixed high N: 21 C +3.33 pp, 24 C -3.33 pp.
- No low-N/high-P cell; no full N by P interaction can be identified. No individual-level Fisher test, because larvae share containers. The published authors already report higher survival with N addition.
- This is prior-art calibration, not new data or proof of wastewater-induced herbivore benefits.

## Next raw-data gate

1. Obtain official Dryad metadata and exact version manifest; verify downloaded files against publisher hashes if available, store local hashes. API authentication errors are HOLD, not authorization to bypass.
2. Inspect survival_data_Alevana.csv and CaterpillarWeights_Alevana.csv: case-sensitive fertilizer labels, species, stage, container/group, counts, age, units, repeated measurements and whether individual identity is persistent. Filter A. levana only; never invent individual trajectories from group labels. Reconcile larval counts against published Table 1 and record mismatches.
3. Report container-level survival and, only with source-confirmed denominators, transitions to pupation and eclosion; growth/development at the actually identifiable unit. Distinguish unconditional final output per originally assigned larva from survivor-only size and timing. Np vs np and NP vs Np are primary contrasts; temperature interactions are descriptive given chamber confounding.
4. Leaf N:P measurements are treatment-level samples, not individually matched diet exposures. Do not impute plant N or leaf chemistry per larva. No direct wastewater exposure in this experiment.
5. Subsequent independent datasets should test whether increased food quantity and nutrient balance predict consumer conversion to later stages across taxa. This is a distinct evidence layer, not a causal bridge from static wastewater geography.

Status: published table contrasts encoded; raw data not downloaded or modeled in this turn. No main merge or manuscript edits.
