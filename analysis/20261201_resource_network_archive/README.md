# Resource-network analysis checkpoint — 2026-12-01

This directory preserves eight original locally generated analysis archives, including code, protocol, output tables, support gates, null/STOP results, and numerical QA. It is a retrospective checkpoint, not a new confirmatory experiment. Related source work: #153, #180, #181, #185. Original source archives are not rehosted; each package retains source identifiers, receipts or references, and replay requirements. Derived tables are included. Historical README/log statements such as "No GitHub write" are preserved verbatim as statements about the original local run.

| Archive suffix | Scope / interpretation |
|---|---|
| grassworks_dominance | 159 matched sites; soil, plant and butterfly concentration. Primary transmission gate unsupported. |
| grassworks_host | Documented host matching and host breadth; primary joint gate unsupported; retrospective predictive associations only. |
| grassworks_guild | Within-family legume/grass resource contrasts and nested host models; primary joint gate unsupported. |
| host_redundancy | Grassworks and NutNet; NutNet effective-host number reduction supported individually, joint gate failed. |
| selective_host_loss | 12 NutNet sites; observed access change -3.33 percentage points; no selective loss established beyond fixed-gain turnover null (Holm p=0.6658). |
| network_vulnerability | NutNet conditional graph variance ratio 1.313; hypothetical same-marginal benchmark, not consumer population loss. |
| basin_vulnerability | 156 paired H7 / 70 H6 / 312 rows; fixed-count 20% removal variance ratios 1.461 and 1.417 across two catalogue graphs. Water-gradient joint gate failed. |
| response_diversity | Direct cohost response STOP (4 local / 7 fixed sites vs minimum 10); country transfer unsupported. At assumed within-score-class correlation 0.5, simulated variance ratios 3.484 and 2.579; disjoint-host covariance 67.2% and 53.9% of excess variance. Hypothetical correlations, not empirical nutrient effects. |

## Restore and verify

From a checkout of this branch, run:

```sh
python analysis/20261201_resource_network_archive/restore_and_verify.py --verify-only
python analysis/20261201_resource_network_archive/restore_and_verify.py
```

Seven ZIPs are stored intact; the selective-host-loss ZIP is stored in thirteen ordered binary parts because of transfer limits. The script reconstructs all eight originals under `restored/` (or `--out PATH`), checks every stored part and ZIP against original SHA256, Git blob SHA1, byte count and ZIP CRC/member count, and refuses to replace a nonmatching existing output. All original ZIPs passed local ZIP integrity checks and all stored blob IDs matched original bytes before this checkpoint. `MANIFEST.json` is the machine-readable inventory. The script verifies archives, not scientific results. Source data required by the archived analysis scripts must be obtained separately via the referenced artifacts and published datasets.

## Claim boundary

The ecological interpretation is conditional structural resource risk, including shared-host dependence and hypothetical environmentally correlated loss. No observed butterfly coextinction, causal sewage-to-land transfer, or empirical cohost response correlation is established by these analyses. Preserve unsupported primary tests and insufficient-support STOPs when drafting manuscripts. Do not treat the two catalogues as independent field validation. No remote numerical model replay was performed in this archival operation.
