# Regional composition dominates winner predictability in English benthos
Run 46452935609, head 2b1588d31030f7a573f7e21184d5d22a387f55b2, job 141968067400, artifact 15395230954 digest sha256:c81de2fdf0b9eccd02ac3ff953d345c3b72b7f2ea5b0194d7e6eafb9fdf72443. Exact prior 1152 raw samples/700 site-years/279 sites, 14 previous coefficients replayed, fixed 50 recurrent scored native labels. Six eligible held regions, 695 evaluated site-years/274 sites, no zero eligible total. Restricted winner agrees with full named-label max in 98.8489% site-years; ties fractionally scored. Region-disjoint training, five hash folds of disjoint site-level donors in held region, all years kept together. Donor calibration is contemporaneous observed community proxy, not pre-treatment or true pool. Primary conditional fixed-loss whole-region bootstrap and Bonferroni 3.
| Transition | winner NLL reduction | nominal95 | adjusted98.333 | relative gain % [95] | regions improved |
|---|---|---|---|---|---|
| remote -> local | .161579 [.113585,.210598] | [.113585,.210598] | [.104936,.220908] | 6.272 [4.483,8.043] | 6 |
| local -> group | .004349 | [-.004072,.012686] | [-.004653,.013511] | .180 [-.174,.526] | 5 |
| group -> identity | -.000363 | [-.033492,.024519] | [-.040157,.027826] | -.015 [-1.425,.996] | 3 |
Only local calibration meets primary gate; all six LOO positive. Shared nutrient increment mathematically cannot alter softmax ranking (error 1.78e-15). Secondary remote group improvement .329% [.123,.564], remote identity .497% [-.810,1.888]. Winner probabilities are ranking scores, not calibrated multinomial likelihood. 
| model | NLL | top1 | MRR | composition CE | log-count MSE |
|---|---|---|---|---|---|
| remote | 2.576158 | .279452 | .459637 | 2.949066 | 1.297962 |
| local | 2.414579 | .310295 | .492347 | 2.891951 | 1.220974 |
| local_group | 2.410230 | .295058 | .486034 | 2.886969 | 1.219341 |
| local_identity | 2.410593 | .300782 | .492016 | 2.881981 | 1.211615 |
Local reference dominates measured incremental winner prediction under this frozen design; no claim of superiority over all alternative optimized models, causal ranking mechanism, true biological species pool or universal ecological law. No direct comparison with other data designs. NutNet country-heldout candidate-pool complement added before its fit. Initial run 46453900839 stopped at fixed >=40 training-site gate; do not weaken threshold. Revised workflow audits all folds before fits, requires >=50 eligible target sites and >=8 countries, reports STOP if insufficient. All earlier nulls retained; no main merge.
