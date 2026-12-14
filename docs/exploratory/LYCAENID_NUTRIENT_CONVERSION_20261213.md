# Lycaenidae: nutrient dose, ingestion, and conversion (2026-12-13)

**Updated 2026-12-14:** [Current body-proportion and development-time report](TITYRUS_SIZE_TIME_ALLOCATION_20261214.md); [adult sex/allocation and source-consistency report](TITYRUS_ADULT_ALLOCATION_20261214.md); [earlier endpoint accounting](LYCAENA_ENDPOINT_ACCOUNTING_20261214.md). Low-to-medium adult output and within-sex size increases persist, and matched surviving adults have shorter post-allocation development. Relative thorax proportions show no uniform increase. The extra group-25 high-dose output gain becomes uncertain under whole/part-mass flagged-family omissions. Source-method corrections below supersede the initial descriptions.

Continuation of gesui PR #259; motivated by the author's plant--consumer matching analyses, not a claim that basin EQR transfers nutrients into terrestrial larvae. The existing basin result is an association in potential host records, not observed diet, and the catalogue legume-only versus mixed/non-legume comparison is not a randomized nutrition experiment.

## Locked source panel

- Raharivololoniaina, Berweiler & Fischer (2021), Ecosphere e03891, doi:10.1002/ecs2.3891, Dryad doi:10.5061/dryad.7m0cfxpvs. L. tityrus on Rumex acetosa; three N doses and two *plant-growing* temperatures, common larval temperature. Split-brood individually reared larvae; nutritional-index subset initially 12 per cell; the paper does not establish a separately added cohort, and biological linkage to the 110-per-cell main table remains unresolved.
- Lebigre, Vanderbeken, Turlure & Schtickzelle (2018), Ecological Entomology, doi:10.1111/een.12525; PANGAEA publication series 888421, children 888417, 888418, 888420. L. helle; three levels spanning average natural leaf N, highest field-recorded leaf N, and above observed field levels. Growth and ingestion records. Actual intervention was NPK fertilizer with two host-plant trays per treatment; frass mass-versus-count metadata are inconsistent. License CC BY 3.0.
- Context only: Fischer & Fiedler (2000), doi:10.1007/s004420000365, L. tityrus increased early growth but worse later survival/size; Raharivololoniaina et al. (2025), doi:10.1007/s00442-025-05690-8, negative N response in some altitude/temperature conditions (original data on request). These do not count as additional raw-data analyses.
- No confirmed independent legume-feeding dataset yet; do not generalize to all Lycaenidae or infer nutrient moderation by host family from these two Polygonaceae feeders.

## Prospective scope

1. Acquire Dryad exact version and file SHA256/size; PANGAEA exact DOI metadata and locally computed SHA256. Preserve HOLDs.
2. Identify actual intake, initial/final larval mass, frass, ECI/ECD, source units, repeated individual IDs and family/plant treatment blocks before fitting. ECI requires compatible dry intake and mass gain, ECD compatible assimilated intake; otherwise retain only source-defined indices. Avoid reinterpreting relative growth as efficiency.
3. Compare the middle dose vs low and high vs middle separately, within plant-growing temperature and other design strata. Avoid fitting one linear slope across the three doses. Explicitly distinguish plant temperature from larval temperature.
4. For paired observations decompose mass output differences into intake and source-defined conversion components. Check identity on the same samples; no assumed zero for absent/failed individuals. The final-instar subset cannot establish whole-cohort efficiency or survival. Where source records and denominators permit, calculate stage-specific survival separately; never multiply unrelated subset means.
5. Report source-specific uncertainty and leave-family or individual sensitivity as permitted by design. Separate repeated-day within-individual data and shared host/clutch. No formal pooled meta-effect unless comparable endpoints and independent study replicates are identified. Both articles already discuss nutritional mechanisms; new analysis must be explicitly distinguished from prior-art replication.
6. Keep prior gesui water/land network results and positive/negative experimental results unchanged; no main merge or manuscript claims.

Status: source acquisition and both initial replays completed; the 2026-12-14 follow-up adds matched-family output accounting, nutrition identity sensitivity, and common-visit feeding comparisons.

## Verified source replays (2026-12-13)

- [Acquisition 49098480776](https://github.com/zuizui0223/gesui/actions/runs/49098480776): Dryad version 3/API 146617, all six publisher SHA256/size verified; PANGAEA three exact-DOI text responses pinned by locally calculated SHA256. [Intake and cohort replay 49098757887](https://github.com/zuizui0223/gesui/actions/runs/49098757887) SUCCESS, both studies executed. [Numeric receipt](../../results/lycaenid_nutrient_conversion_20261213/LYCAENA_CONVERSION_REPLAY_VERIFIED.json).
- Tityrus: 60 final-instar nutrition rows. Within literal temperature group 18, mid vs low N mean GI +11.2479%, CON -41.0011%, ratio of means GI/CON +88.5593% (descriptive row bootstrap [61.1831,116.6889]%). High vs mid GI -6.2149%, CON +31.1126%, GI/CON -28.4698% ([-37.9338,-16.9553]%). Within literal group 25, corresponding mid-low +12.5985%, -18.0217%, +37.3516% ([9.4533,73.8595]%); high-mid -0.1095%, +5.7697%, -5.5585% ([-29.1461,28.1966]%). These are arithmetic relative changes of recorded mass gain and food intake, not causal mediation. No dry-mass conversion claim. Original authors already reported N effects and compensatory feeding. Raw plant-growing temperature labels 18/25 conflict with plant file and paper 18/20; not relabeled.
- Both the article and README reverse the printed ECI/ECD denominator definitions; README states CON in mg; raw median ECI*CON/GI is 0.099995, ECD*CON*AD/GI 0.099992. One and nine rows respectively deviate >5% from the empirical 0.1 scaling. No repaired source values or inferred absolute efficiency. Source indices preserved; relative GI/CON unaffected by a constant scaling within source.
- Helle: 42 source individuals, 40 with 173 repeated feeding records; all source treatment crosswalks by ID consistent. C/T1/T2: survived to pupation 11/12, 15/15, 14/15; recorded maximum larval mass mean 87.2545,98.44,95.85 mg (n11/15/14); individual-equal mean food per observed measurement 8.2431,10.4675,9.6385 mg. T1-C maximum mass +11.1855 mg, descriptive bootstrap [4.5794,17.9764]; T2-T1 -2.59 mg [-9.7643,4.8529]. No robust high-dose reduction established by this contrast. Food timing differs between individuals. The article describes dried/weighed frass, while deposited metadata label it as counts; no conversion efficiency is derived under this conflict. The follow-up also records a tenfold mass-scale discrepancy between growth and feeding tables and a one-individual maximum-mass conflict. This reproduces direction of original moderate-dose finding without claiming independent new experiment.

## All-assigned cohort output — post-result follow-up

[49099017290](https://github.com/zuizui0223/gesui/actions/runs/49099017290) SUCCESS. [Receipt](../../results/lycaenid_nutrient_conversion_20261213/TITYRUS_COHORT_OUTPUT_VERIFIED.json). All 660 assigned individuals (110/cell, 23 maternal families) reconcile individual pupation/eclosion dates and published survival tables. No eclosed masses on non-eclosed individuals. One adult mass missing in 18 low N. Non-eclosed output zero *within study period*, not necessarily death (diapause). Sum of recorded adult fresh masses / assigned larvae; affected low-N cell is a lower bound. For family-output contrasts, the one incomplete family pair is excluded.

| Literal group | N | Eclosion/assigned | Recorded adult fresh mass per assigned larva, mg |
|---|---|---:|---:|
|18|low|88/110|22.3691 (lower bound)|
|18|medium|86/110|26.5500|
|18|high|87/110|27.8091|
|25|low|82/110|23.4527|
|25|medium|84/110|28.5955|
|25|high|94/110|31.8045|

Family-equal mid-low output difference +4.7428 mg [1.7758,7.5786], n22 families, group 18; +5.3198 [1.6764,8.9286], n23, group 25. High-mid output difference +1.6106 [-1.9412,5.5414] and +3.5143 [0.2788,6.5846], n23 each. Group 25 high-mid eclosion family difference +8.4783 pp [1.2319,16.0870]. Adult fresh mass output can improve even if final-instar GI/CON does not; these are distinct endpoint scales, not a demonstrated individual-level link.

**Individual linkage HOLD:** all 60 nutrition ID strings match cohort records and literal treatment labels, but 20 observed sex comparisons disagree and another 14 main-cohort sex entries are missing (26 agree). The ID mapping is not validated for biological individual-level joint outcome; do not infer individual nutrition-to-adult conversion, or use cohort-linked nutritional sex/family adjustment. Nutrition table's within-table results and independently reconciled cohort summaries remain separate. Need author clarification of IDs, sex, temperature, and index units/formula. No formal meta-analysis, population growth, legume-specific comparison, or wastewater causality. The independently reconciled main-cohort numerical results are preserved. Unsupported nutrition-linked outcome/family summaries were removed from the current script and receipt; original run artifacts are historical. The 2026-12-14 report narrows the group-25 medium-dose-maximum interpretation. Existing spatial observations unchanged. No main merge.

