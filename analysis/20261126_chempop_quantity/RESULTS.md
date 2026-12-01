# Quantity–diversity–concentration: verified ChemPop result and new NutNet comparison (2026-11-29)

## Source replay: PR181
Actual successful Actions run 45758136100 at cbaf6c67d6082d8b1d4f3aab2ec203ef08ef7535; artifact 15087709684 SHA256 464bba0fe4df2ce733b18d80c8531bbdd4aef9981259c768702aff872a0cfe45 downloaded and verified locally. The workflow reconstructed all 35 original member hashes, the original 5000 analyses/2624 site-years/591 sites and three chemistry summary joins. 3821 estimated log-abundance, 24 locally defined estimates, 1155 actual abundance analyses; only 3 actual samples failed N>=50. Final 1152 actual analyses, 700 site-years, 279 sites, 7 regions (5/92/70/40/18/26/28). Median reported total 835.5; median family count coverage 1.0. Regional prediction evaluated six regions (an n=5 excluded as specified). Site-equal WLS with site-cluster 95% intervals, composite of standardized log1p orthophosphate, nitrate, ammoniacal N, then standardized again; static EDF, landscape, stream width, altitude, silt-clay, year, season, region covariates.

| Endpoint | beta [nominal95] | primary Holm p | region-heldout MSE gain [fixed-region95] |
|---|---|---|---|
| log1p reported total | +.129409 [.006236,.252582] | .039476 | -2.3532 [-8.8308,3.2119] |
| log1p rare50 native family richness | -.097586 [-.128080,-.067092] | 1.067918e-9 | +8.3526 [1.4653,13.4380] |
| Simpson concentration of labeled counts | +.032878 [.013929,.051827] | .00134436 | +3.4957 [-1.9766,8.1124] |
| largest family proportion | +.033416 [.013585,.053246] | secondary | +2.3047 [-2.6574,7.9172] |
| log1p raw positive family richness | -.096449 [-.135266,-.057633] | secondary | +4.0333 [-3.7001,11.0976] |

Locally verified all five gains and intervals from saved six-region losses, maximum error 4.87e-13; Holm replay exact to 1e-12. Not a new raw-data refit. Only rare50 gains have positive interval. Counts are reported sample totals, not field density or biomass. Methods may still differ in effort. No causal wastewater or nutrient mediation claim.

## New land endpoint, identical Simpson definition applied to cover
NutNet Chen et al. 2025, DOI 10.1038/s41467-025-59166-7, Figshare v4 DOI 10.6084/m9.figshare.26412295.v4 CC BY 4.0. Source artifact 15085929755, SHA256 23dfc003ad8fe09399d52e24cc3b3e27c6a3fe853b1ac87a1a847bcfdf6f64da, all nine original file sizes/MD5/SHA256 confirmed. Exact PR180 year4 4934 positive rows, 444 plots, 216 paired blocks, 72 sites/70 coordinate clusters. Include all native taxon labels, not scored subset. Simpson D=sum(p^2) with p=cover/summed cover; D=1/S+(D-1/S) algebraic decomposition, not causal or fully richness-independent evenness. Plot arm means -> equal blocks -> equal sites. 20000 site and coordinate-cluster bootstrap draws, 19999 conditional block arm swaps, Holm across D and excess D-1/S. Retrospective new endpoint, previous cover/richness outcomes known.

| Global72 | Control | NPK | paired difference [site95] |
|---|---:|---:|---|
| summed cover |93.045787|103.099306|+10.053519 [4.985505,15.203760]|
| taxon-label richness |12.238426|10.129630|-2.108796 [-2.965278,-1.361111]|
| D |.329257|.390124|+.060867 [.032666,.088701]|
| 1/S |.122644|.149318|+.026674 [.012978,.041128]|
| D-1/S |.206613|.240806|+.034193 [.008339,.060689]|
| top share |.458712|.521094|+.062382 [.031774,.092358]|
| Hill N2 |4.247983|3.484510|-.763473 [-1.123204,-.422053]|
| Hill N2/S |.387471|.388803|+.001332 [-.026076,.028620]|

D: 50/72 positive; Holm p=.00010; excess Holm p=.00635. Coordinate cluster D interval [.033076,.088833], excess [.009031,.060814]. The floor term accounts for 43.8% of point D difference, additive arithmetic not causal mediation; normalized evenness N2/S does not show a decline. Do not say richness-independent evenness universally decreased. Nested Europe18 D +.037001 [.002880,.076383], excess +.025679 [-.006052,.063374]; both Holm p=.145/.2035. Independent grouped raw cover-square check 2.78e-16 and prior 90 global/Europe site cover/richness effects replay 2.84e-14. Same definition across systems, different abundance/cover, native taxonomic resolution, experimental vs observational design. No pooled causal effect, no independent field replication or sewage mechanism. Local archive contains full code, 16 results, site and block metrics and source receipt. Previous host and temporal nulls unchanged.

## Next frozen comparison
On the exact ChemPop 1152 actual samples, reproduce all prior estimates before new outcomes. Separate D into 1/S and D-1/S and report Hill N2/S; then partition reported total count into maximum named-family count and all remaining recorded counts, retaining unknowns. Concentration may rise with richness decline even if relative evenness does not change. Raw count partition only accounting; no particular family assumed to be the winner, no field density or actual biomass. Source-specific and descriptive, no cross-system pooling.
