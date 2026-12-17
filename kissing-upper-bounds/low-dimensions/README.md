# What remains open in dimensions 5, 6 and 7

**17 December 2026** · [Unrestricted bounds](../) · [Run the checks](../verify-low.sh)

| Dimension | Current interval used here | To prove the lower endpoint exact, exclude |
| ---: | ---: | ---: |
| 5 | 40–43 | 41 points |
| 6 | 72–75 | 73 points |
| 7 | 126–130 | 127 points |

These are necessary conditions on hypothetical configurations. The checks below do not close any of the three intervals.

## Dimension 5

Join two points when their inner product is strictly below −1/2. The [block argument](notes/D5ClippedBlocks43.md) excludes all 23 profiles left under the small-block restriction. Those 23 were part of an earlier list of 43. In the broader calculation at **43 points**, nine profiles drop out, leaving **34**. A single connected component of order 43 survives. A profile lists component sizes and does not prove that a corresponding arrangement exists.

The [survivor list](results/survivors.txt), [nine removals](results/eliminated.txt) and [order summary](results/order-summary.txt) record the transfer. It uses earlier eleven-vertex and ring exclusions described in the [mathematical notes](notes/). The earlier large exhaustive certificate sets are outside this package. The output explicitly reports `full_replay=0`. This list is conditional on those earlier computations.

## Dimensions 6 and 7

The [quartic argument](notes/QuarticKissing.md) limits any 73-point code in dimension 6 to **25 exact antipodal pairs** and any 127-point code in dimension 7 to **51**. At equality the remaining 23 or 25 points have a matching covering all but one point, respectively 11 or 12 disjoint edges. This still leaves configurations to examine.

## Replay

From the repository root run `sh kissing-upper-bounds/verify-low.sh`. The script builds the two C11 programs, reads six angular certificates in order, checks the quartic results and compares the 34 surviving rows. The order program’s expected exit status is 3. A successful script exits 0. See [block output](results/blocks.txt), [edge checks](results/edge-checks.txt) and [paired lines](results/paired-lines.txt).

The [notes](notes/) reproduce the mathematical sections of the working papers. Earlier census counts there refer to the assumptions at that step. For the status after the clipped block calculation use the table and survivor list above. The [six-pair coefficients](src/tools/math-discovery/packing/d5_six_pairs_data.inc) adapt Uchral Nyam-Osor’s [certificate A](https://doi.org/10.5281/zenodo.24298324) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [rounding and transformation](notes/D5SixPairs.md) are documented separately.
