# Atmospheric N inverse species dominance — fixed-count falsifier joint FAIL
Run 46438876094, head 4259f1d9f577ca2a3a5cb02c713d134d41ba942c, job 141918177876, artifact 15389036544 digest sha256:fb46633bc723522fd3ecd090b7011d6ade8b36c4159378b84116a59a23db6b62. All original site/count/landcover source checks and previous 3 coefficients replayed. Controls include log nearest-source distance, linked survey-date mean and SD day-of-year, all original covariates. Equal N-cell weight; 9999 regional resamples. N slope per kg N/ha/year.
| Endpoint | n sites/cells | beta [95%] | Bonferroni 97.5% | region-centered gain |
|---|---|---|---|---|
| Pair collision (exact finite-count adjustment) | 349/85 | -.024549 [-.048817,-.002672] | [-.054855,-.000388] | +10.254% |
| Observed maximum share | 349/85 | -.022426 [-.046487,-.001723] | [-.052812,.000698] | +7.262% |
| Pair collision on >=10 count support | 299/82 | -.013900 [-.033540,.012677] | [-.037149,.016747] | +.652% |
| Observed maximum share on >=10 | 299/82 | -.014293 [-.033815,.012097] | [-.037632,.016755] | +.811% |
| Rarefied maximum share m10 | 299/82 | -.013022 [-.030131,.011180] | [-.033402,.014972] | +.802% |
| Rarefied D m10 | 299/82 | -.012510 [-.030186,.011410] | [-.033434,.015072] | +.652% |
| Rarefied S m10 | 299/82 | .114108 [-.080107,.243214] | [-.107873,.266313] | +1.331% |
| Rarefied excess m10 | 299/82 | -.004065 [-.009046,.005545] | [-.009843,.007309] | -.269% |
| Rarefied N2/S m10 | 299/82 | .003708 [-.004505,.009392] | [-.005688,.010158] | -1.743% |
m20 STOP: 251 eligible sites /74 cells/10 regions (<80). No m20 coefficient fit. Exact hypergeometric richness and D matched Monte Carlo diagnostic; max rare top MC SE .00229121. Pair collision primary passes; rare max primary fails, joint FAIL. All directionally negative leave-region-out pair/rare maximum estimates do not alter decision. On identical 299-site support the expected rarefied D slope is .9 of pair collision slope by exact identity, so not an independent confirmation. Attenuation occurs largely when restricting to >=10 individuals before rarefying; this is descriptive, not yet a paired decomposition or proof of detection bias. New locked follow-up separates 3-cell loss, 50-low-site exclusion within common support, and covariate reaggregation. No causal dose, true abundance/detection, or independent replication claim. Preserve all grass-guild primary nulls. No main merge.
