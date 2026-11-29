# Rank dominance in nutrient-associated assemblages: completed extension (2026-11-29)
Exact signed ChemPop result run 46274565932 success at 7a663adc555178aa3c8f6a8800269808fcd891c8, artifact 15315851131 SHA256 a1905ac1c223c9a380730c3908ae1ad3acfff8ec2fbdf43aa838f34036e32f98. Original 35 member hashes, 1152 actual-count samples/700 site-years/279 sites, all five prior models replayed. Independent local replay all 14 six-region gains and intervals max error 1.17e-11; Holm p values verified; no local raw river refit. Same site-cluster WLS and nutrient index as PR181. 

| River response | beta per SD [nominal95] |
|---|---|
| D | +.032878 [.013929,.051827] |
| 1/S | +.007267 [.003656,.010877] |
| D-1/S | +.025611 [.008351,.042871] |
| Hill N2/S | -.000266 [-.011596,.011064] |
| raw total | +177.41592 [23.84635,330.98549] |
| largest named family count | +140.28387 [34.99834,245.56940] |
| remaining reported count | +37.13205 [-27.37828,101.64239] |

Excess Holm p=.007267; N2/S Holm p=.963281. Algebraic slope identities checked. Maximum family's point coefficient is 79.07% of total; excess is 77.90% of D coefficient. Neither ratio is a causal fraction. Posthoc covariance recovery from additive cluster variances (Var(total)=Var(top)+Var(rest)+2Cov) under identical design/correction gives top-rest +103.151815 [20.027569,186.276060], p=.015008 nominal; excess-floor +.018344 [.002133,.034555], p=.026561 nominal. These contrasts are not direct refits, not multiplicity-adjusted confirmation. Both new primary regional gain intervals include zero. No density, biomass, causal nutrient or sewage attribution.

## Independent measurement domain, NutNet rank contrast
Original Figshare v4 artifact 15085929755 SHA256 23dfc003ad8fe09399d52e24cc3b3e27c6a3fe853b1ac87a1a847bcfdf6f64da, all 9 original size/MD5/SHA256 verified. 444 year4 plots, 216 blocks, 72 sites/70 coordinate clusters. All prior plot metrics replay max 2.85e-14. New max native taxon cover by plot, rest=total-max, equal arms/blocks/sites. 20k site bootstrap, 10k coordinate-cluster bootstrap, 19999 conditional block-arm swaps. Global top-rest and log normalized evenness Holm p=.00010/.8055 respectively. 
| year4 global72 | NPK minus control [site95] |
|---|---|
| total cover | +10.05352 [4.98550,15.20376] |
| maximum taxon cover | +11.14236 [7.18515,15.08869] |
| remaining cover | -1.08884 [-5.15853,2.95104] |
| top-rest | +12.23120 [5.93392,18.39557] |
| log Hill N2 | -.18366 [-.26039,-.10643] |
| log S | -.19217 [-.25373,-.13117] |
| log N2/S | +.00850 [-.06318,.08050] |

Coordinate cluster top-rest interval [6.13018,18.37104]. Europe18 top-rest +8.80926 [1.14796,16.60375], Holm p=.1316 (nested, not independent). Log N2 = log S + log N2/S exact. Both domains show concentration associated with richness decline; no reliable normalized evenness change. Rank max does not identify same taxon across treatments/samples; prior fixed GRASS result distinct. No pooled effect across native family counts vs plant cover.

## Matched long-term 14 sites
All 14 year14 sites across four country-code suffixes meet exact year4/14 plot, treatment and three-block support. Same sites, not independent validation.
| Endpoint | year4 contrast | year14 contrast | year14 minus year4 [nominal95] |
|---|---|---|---|
| total cover | -2.04381 | +3.08857 | +5.13238 [-6.85576,16.64126] |
| top cover | +5.76310 | +10.61905 | +4.85595 [-5.58458,16.41667] |
| rest cover | -7.80690 | -7.53048 | +.27643 [-10.12379,11.43501] |
| D | +.05097 | +.11975 | +.06878 [-.01376,.15025] |
| label richness | -1.76190 | -2.38095 | -.61905 [-1.92857,.59524] |

Year14 D [.02765,.21319], top share +.10565 [.01755,.19906], rest cover [-14.89720,-.36379], richness [-3.42857,-1.40476]. Total and top increases uncertain at year14; no evidence of strengthening via direct temporal contrast. Original untreated baseline absent. Retain all prior host-resource quality and causal attribution STOP. Source-specific response directions only. Local ZIP gesui_20261129_dominance.zip SHA256 b7619db05af42ec17cf0f0193d6a6ad6b13f77070bcae702997f4e39307d97ff includes code, protocol, 50 plant results and 14 audited river results, 2 posthoc direct contrasts, support/plot/block/site and losses. No remote numeric NutNet replay, no raw redistribution, no main merge.
