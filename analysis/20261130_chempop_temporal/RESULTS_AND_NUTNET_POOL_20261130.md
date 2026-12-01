# Temporal source STOP and NutNet shared/exclusive cover partition (2026-11-30)

## ChemPop exact temporal source gate
Run [46314126584](https://github.com/zuizui0223/gesui/actions/runs/46314126584) completed successfully as a source audit, NOT a successful model fit. Signed artifact 15331206217 SHA256 b3eb70f404d48454f39e4685dbe8ba5953a8405b48177b9f743d4f37aa0026bd, receipt status STOP_SUPPORT. All 35 source-member hashes independently matched preceding concentration artifact 15315851131 SHA256 a1905ac1c223c9a380730c3908ae1ad3acfff8ec2fbdf43aa838f34036e32f98. Previous 14 coefficients replayed remotely. Fixed adjacent observed years at gaps <=2: 348 pairs/114 distinct sites (mi56/ne34/nw19/so2/sw3); only three regions with >=10 sites versus minimum four. Minimum total pairs and sites pass; regional support fails. No new temporal model and no inference of null temporal effects. Do not relax gate. Prior spatial results retained.

## New, retrospective randomized-arm cover accounting
Chen et al. 2025, DOI 10.1038/s41467-025-59166-7; original Figshare v4 DOI 10.6084/m9.figshare.26412295.v4 CC BY 4.0, artifact 15085929755 SHA256 23dfc003ad8fe09399d52e24cc3b3e27c6a3fe853b1ac87a1a847bcfdf6f64da. All 9 size/MD5/SHA256 checked. Year4: 72 sites/70 coordinate clusters, 444 plots, 216 paired blocks. Year14: 14 same sites, 84 exact repeated plots/42 blocks. Retrospective endpoint after aggregate and rank results. Mean native-label cover across plots in each block arm, equal block/site weights; shared vs exclusive positive-record membership is a post-treatment partition, not a biological transition. Sum delta cover exactly: shared net + NPK-only cover - control-only cover. 20000 site, 10000 coordinate-cluster bootstrap draws; 19999 conditional whole-block arm-label swaps; Holm across two global primary components.

| Global72 year4 endpoint | NPK minus control [site95] |
|---|---|
| total | +10.053519 [4.934661,15.170704] |
| shared-label net | +15.890394 [10.271973,21.521389] |
| shared positive differences | +41.417940 [36.175639,46.754878] |
| shared negative differences | -25.527546 [-29.844039,-21.475920] |
| NPK-only cover | +20.089537 [15.669286,24.813662] |
| control-only cover with negative sign | -25.926412 [-31.453432,-20.597381] |
| exclusive-label net | -5.836875 [-10.137700,-1.578394] |
| shared minus exclusive | +21.727269 [13.179185,30.322231] |

Primary Holm p=.00010/.00590. Coordinate cluster intervals shared [10.296666,21.698420], exclusive [-10.276878,-1.569885]. Shared and exclusive are treatment-defined and cannot identify mediation, individual growth, immigration or extirpation. Same contemporaneous site and block arms, not untreated baseline.

Independent cross-block reference pool (union of other two control blocks, held arm outcomes excluded): reference-present +8.216944 [3.086429,13.362060], absent +1.836574 [-.944705,4.811372]; paired contrast +6.380370 [-.319920,12.979541], nominal p=.0934 with donor pool recomputed under swaps. Thus the direct reference-pool preference contrast is uncertain. 84.7994% [79.6296,89.6605] of NPK block-arm maximum labels also recorded in held control, 88.6574% [84.1049,92.8241] in other control blocks; 93.2870% in at least one control block (tie fractions). Only 6.7130% neither. Control maximum donor membership 91.3690%; NPK minus control -2.7116 points [-7.5187,2.0723], uncertain. Local observed pool is not entire available species pool.

Secondary functional group partition specified after viewing overall results; assign native functional_group only when all site-year-label records agree and nonmissing, otherwise UNKNOWN. All seven groups retained. Global shared GRASS +9.885185 [4.625926,15.286123], FORB +6.799560 [3.063093,10.927201], LEGUME -.944213 [-2.600694,.525926]; Holm .00015/.00015/.1964. FORB exclusive -3.754144 [-6.481453,-1.137446] nominal, leaving total +3.045417 uncertain. GRASS exclusive -1.338935 uncertain. GRASS shared +16.001852 [7.957315,25.287269] nested Europe18; FORB shared uncertain. No general named-taxon response or consumer inference.
Matched14 year4 shared +10.913690 [-1.546086,24.828705], exclusive -12.957500 [-22.417086,-5.013735]; year14 shared +14.232619 [2.233077,24.994720], exclusive -11.144048 [-17.871488,-4.190268]. Paired late-minus-early changes uncertain. Not independent replication.

All 140 partition summaries and 42 group summaries retained. 528 plot totals/richness/maxima replayed and 72 prior site totals matched; 516 independent grouped block component checks (max error 1.42e-14); all group sums reconstruct block partition (max error 2.85e-14). Local ZIP gesui_20261130_turnover.zip SHA256 c5906c21989e6d626da1399a145dcf687bce6f4d8648e9d82bb3a822a93700cf includes two scripts, protocol, all aggregate tables, source receipts, references and QA. No raw third-party rehosting, no remote numerical replay of NutNet extension, no main merge. Cover not biomass; NPK experiment not sewage-specific. Preserve all host-resource and temporal source STOPs. New source distinction: independent aquatic monitoring richness/concentration under standardized count effort, not total field abundance. Do not treat fixed-count EPA NRSA subsample as density.
