# Larval nutrient quality vs resource availability (2026-12-13)

Author-directed scope: all nitrogen/ phosphorus/ fertilizer and consumer-performance tests belong in **gesui**, not chocho. Keep the earlier chocho resource redistribution results and existing gesui aquatic and terrestrial analyses unchanged.

## Source and estimand

Meulepas et al. (2026), Functional Ecology, [paper](https://doi.org/10.1111/1365-2435.70347), [Dryad](https://doi.org/10.5061/dryad.jsxksn0r1), public dataset version displayed 2026-04-16. Three Urtica dioica fertilizer treatments (N/P kg ha-1 yr-1): np 50/20, Np 300/20, NP 300/80. Two daytime temperatures, 21 and 24 C. 180 A. levana larvae, 30 per cell, 15 sharing a container. Methods say control night 12 C; Table 1 caption says 14 C. Keep daytime labels until discrepancy resolved. Split-brood treatment allocation; family identities were not modeled. The two chambers exchanged treatment settings and larvae twice, and containers were moved daily within chambers. This mitigates fixed chamber bias but does not independently replicate the temperature regimes.

## Executed published-table calculation, no new biological claim

- N contrast at fixed low P: 21 C +6.67 pp, 24 C +20 pp; descriptive difference-in-differences +13.33 pp.
- P contrast at fixed high N: 21 C +3.33 pp, 24 C -3.33 pp.
- No low-N/high-P cell; no full N by P interaction can be identified. No individual-level Fisher test, because larvae share containers. The published authors already report higher survival with N addition. **Important endpoint correction:** their methods define survival as the fraction of originally assigned larvae that produced adults (not larval-only survival). Growth observations were means of five larvae per container at each time; no individual larval trajectories can be reconstructed from them.
- This is prior-art calibration, not new data or proof of wastewater-induced herbivore benefits.

## Next raw-data gate

1. Obtain official Dryad metadata and exact version manifest; verify downloaded files against publisher hashes if available, store local hashes. API authentication errors are HOLD, not authorization to bypass.
2. Inspect survival_data_Alevana.csv and CaterpillarWeights_Alevana.csv: case-sensitive fertilizer labels, species, stage, container/group, counts, age, units, repeated measurements and whether individual identity is persistent. Filter A. levana only; never invent individual trajectories from group labels. Reconcile larval counts against published Table 1 and record mismatches.
3. Report container-level survival and, only with source-confirmed denominators, transitions to pupation and eclosion; growth/development at the actually identifiable unit. Distinguish unconditional final output per originally assigned larva from survivor-only size and timing. Np vs np and NP vs Np are primary contrasts; temperature interactions are descriptive given chamber confounding.
4. Leaf N:P measurements are treatment-level samples, not individually matched diet exposures. Do not impute plant N or leaf chemistry per larva. No direct wastewater exposure in this experiment.
5. Subsequent independent datasets should test whether increased food quantity and nutrient balance predict consumer conversion to later stages across taxa. This is a distinct evidence layer, not a causal bridge from static wastewater geography.



## Version pin and additional exact aggregate diagnostic

The first successful workflow [49087676443](https://github.com/zuizui0223/gesui/actions/runs/49087676443) returned two published versions sharing 2026-04-16: v2 API ID 436820 (files changed) and v3 API ID 438198 (metadata changed 2026-04-23). Date-only selection correctly held. The revised script pins v3 and checks the seven official filenames and attempts the documented version-download API without bypassing access controls. A green CI alone is not raw-data success.

Two containers of 15 larvae per treatment: the exact integer allocations compatible with the published adult counts give bounds for the contrast after retaining just one container from each treatment. At low P, high minus low N ranges **−26.67 to +40.00 pp** at 21 C and **−6.67 to +46.67 pp** at 24 C when only totals are used. These are finite allocation bounds, not confidence intervals. The reported unlabeled +/- figures are consistent with a unique split if interpreted as standard errors across the two containers: np (11,13)/(9,14); Np (13,13)/(14,15); NP (13,14)/(14,14) at 21/24 C. Under that additional assumption, N contrast ranges 0 to +13.33 pp and 0 to +40.00 pp, respectively. This is conditional arithmetic, not recovered observed container identities or values. No inference based on assumed SE coding is promoted. P contrasts are similarly reported in the JSON. No full N:P factorial or wastewater causal inference.

Source: original HTML methods and Table 1 (doi:10.1111/1365-2435.70347), publisher Dryad README (doi:10.5061/dryad.jsxksn0r1). The survival file contains container, species, rearing temperature, plant treatment, surviving count, percentage, stage; weights file contains container, age, stage, weight but no persistent individual identity. No raw stage rows have been observed as of the first workflow. No main merge or manuscript edits.
