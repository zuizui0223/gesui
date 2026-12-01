# Modeled effluent percentage, measured chemistry and dominance: exact-source results
2026-12-01. Final run 46595319986 at 000ca816b74ef7ae849dc8d5655e6ff6501b473d, artifact 15460868203 SHA256 458fcf38bc87f68981fe387c920fd7b97c0c44b5741787ac24d92c727c7d6371. Replayed original 35 source-member hashes and 14 coefficients and all three original chemistry-after-EDF heldout gains. 1152 actual-count samples, 700 site-years, 279 sites, 7 regions; 6 eligible heldout regions. EDF site constant, range 0–86.499%. VIF maximum 7.18914; 4999 stratified paired site bootstrap draws. Omitted-variable identity maximum residual 1.42e-14. EDF standardized log1p modeled effluent percentage, not measured nutrient mass.
| Response | EDF before chemistry | EDF after chemistry [nominal95] | Shared component [Bonferroni99.167%] |
|---|---|---|---|
| log1p rare50 | -.066867 | -.013100 [-.050680,.021778] | -.053768 [-.089635,-.018382] |
| Simpson D | .031433 | .010363 [-.009111,.030865] | .021070 [.003424,.040790] |
| log1p total count | -.026777 | -.123953 [-.251352,.010343] | .097176 [-.016861,.225099] |
Primary conditional EDF coefficients all corrected intervals include zero. Shared rare50 and D components pass corrected interval and all-region deletion signs. Point accounting fractions .8041 and .6703, not causal mediated fraction. Raw total conditional EDF -93.38 [-235.33,53.38], top -10.17 [-93.18,76.30], rest -83.21 [-160.00,1.80]. Low-minus-high BMWP share EDF .056953 [.010629,.109954] nominal; not a primary corrected claim.
| Rare50 heldout comparison | Gain % [95] |
|---|---|
| EDF after background | .440 [-8.377,8.558] |
| measured chemistry after background | 11.092 [2.405,17.813] |
| chemistry after EDF | 8.353 [1.465,13.307] |
| EDF after chemistry | -2.627 [-6.585,.239] |
| joint | 8.756 [.136,16.004] |
| Shapley EDF (common denominator) | -.948 [-5.965,4.116] |
| Shapley chemistry (common denominator) | 9.704 [3.064,15.010] |
EDF after background predicts actual chemistry: orthophosphate +30.380% [22.046,37.374], nitrate +34.491% [3.084,51.285], ammoniacal N +8.078% [.018,13.533]. Standardized auxiliary slopes .562265/.397888/.424893, all nominal95 positive. These are associations conditional on background, not source apportionment. Simpson chemistry after EDF +3.496% [-1.767,8.112]. EDF after chemistry log total +2.708% [1.952,3.742] in all 6 regions but joint vs background -2.675% [-10.188,3.099]; do not infer strong overall count prediction. Low-minus-high share chemistry after EDF +5.303% [1.595,8.433], EDF after chemistry .916% [-8.797,6.975]. All prediction intervals fixed heldout loss, not multiplicity-corrected. No actual biomass, true abundance, time-varying EDF, direct source delivery or causal mediation. Next separate all-observed-year within-site estimand retains prior adjacent-year STOP, tests whether associations persist after time-invariant site effects. No main merge.
