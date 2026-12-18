# Why did female temporal coverage change?

At six assigned larvae and four active days for each sex, group 18 coverage rose by 11.99 percentage points from low to medium plant nitrogen. Both a smaller average delay of females and tighter eclosion dates contributed in this model. Their relative importance depends on a late family and on how long males can wait.

| Group 18 | Female minus male mean (days) | Female SD | Male SD | Female coverage |
|---|---:|---:|---:|---:|
| Low | 3.35 | 7.54 | 5.96 | 53.43% |
| Medium | 0.74 | 3.95 | 5.24 | 65.42% |
| High | 1.12 | 5.47 | 5.87 | 54.96% |

| Group and contrast | Mean lag | Female SD | Male SD | Remaining | Total (pp) |
|---|---:|---:|---:|---:|---:|
|18 medium minus low|+5.85|+5.22|+2.74|−1.81|+11.99|
|18 high minus medium|−1.17|−2.73|−2.91|−3.65|−10.46|
|25 medium minus low|−2.36|+0.04|+3.27|−4.08|−3.14|
|25 high minus medium|−0.61|−0.21|−0.22|+10.06|+9.02|

Contributions are rounded. For group 18 medium minus low, the lag contribution has a pointwise 95% interval of −0.66 to +12.35 and the combined SD contribution −3.58 to +19.49. Dropping family 48, which includes the August 1 female (sample 529), leaves the total at +11.66 but moves the SD contribution from +7.95 to +4.05 and the lag contribution from +5.85 to +6.13. The data cannot rank the two mechanisms reliably. The high versus medium decline also has a wide interval (−24.68 to +3.76).

## Asymmetric windows

With one active female day and seven male days, the same medium versus low contrast in group 18 is +10.56 points. The lag component is −2.23 and the SD component +15.42. With seven female days and two male days, the contrast is +12.08, with +8.15 from lag and +3.73 from SD. Earlier male emergence may be compatible with a short female window when males remain available. These windows are assumptions. All eight point estimates are positive, with several intervals crossing zero.

## Calculation

Run `python scripts/tityrus_mechanisms.py work/tityrus2021/source.zip replay` with the [experiment archive](https://doi.org/10.5061/dryad.7m0cfxpvs). [All rows](../../results/tityrus_emergence/mechanisms.csv) use recorded sex and calendar dates. The means and population SDs weight each recorded adult equally. Female coverage follows the [previous analysis](TITYRUS_OVERLAP.md) for six assignments or a fixed two eligible males. In both cases exclude same-mother matches.

Construct 16 combinations of four inputs from the lower and higher doses. The signed date gap is mean lag plus female SD times her standardized date minus male SD times his standardized date. The fourth input retains standardized dates, family membership and availability together. Consequently the remainder can include distribution shape, sex composition, selection and family effects. Average marginal changes across all 24 switching orders. This accounting identity cannot identify causal pathways.

With F and M active days starting at eclosion, integer female minus male gaps from 1−F through M−1 qualify. For fractional synthetic gaps average over 21 evenly spaced midpoint offsets between zero and one before flooring, shared across pairs per offset. Nearest-day rounding provides a sensitivity check. Observed endpoints agree under both methods. Intervals use paired deletion of each of 23 mothers, recomputing the decomposition with the jackknife SE and t(22). They are exploratory and unadjusted for multiple comparisons. No field density, mate encounters, reproduction or wastewater effects are measured.
