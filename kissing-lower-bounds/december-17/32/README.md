# A 353,024 point kissing configuration in dimension 32

On December 16, 2026 [Cohn's table](https://cohn.mit.edu/kissing-numbers/)
listed 352,992. Three witnesses improve that count by 32. Each witness
is a separate construction. Take any one. We make no optimality claim.

## Replay

Run `sha256sum -c SHA256SUMS` in the unpacked directory and then
`gawk -v target=353024 -f verify.awk a104 a200 a0`. The control
`gawk -v target=352992 -f verify.awk old` checks the previous size
using the same dense family. Indices begin at zero with the low bit.
The logs in this archive correspond to a104, a200, a0 and old, in
that order.

## Construction

All points have squared norm 32. Divide by the square root of 32 to
get unit vectors. All distinct pairs have ordinary dot product at most
16. The four disjoint types contribute the following counts.

* Use all 1,984 points with two nonzero entries, independently ±4.
* Use 131,072 sign vectors with entries ±1. The negative positions run
  over a binary linear code with the following 17 generator masks.
  Put Bⱼ = 256ʲ, 0 ≤ j ≤ 3. Take the four masks 255 Bⱼ. Take all
  nine masks u (1 + Bⱼ) with u in {169,156,135} and 1 ≤ j ≤ 3.
  Finally, for W = (204,170,240,150) take Wⱼ (16843009 − Bⱼ).
  These are the four-block generators in the sign construction of
  [Park](https://doi.org/10.5281/zenodo.25262138). The checker proves
  independence and enumerates all nonzero words to verify minimum
  weight eight. Therefore every pair of sign vectors differs in at
  least eight entries.
* A line with one hexadecimal mask means every even-parity signing
  by ±2 on those eight axes. This gives 1,705 × 128 = 218,240 points.
  Different signs on one support differ in at least two positions.
* A line `X s p` means one point on the eight axes of s, with −2 on
  the bits of p and +2 on the rest. This gives 27 × 64 = 1,728 points.
  No sign symmetry is assumed.

Two distinct roots with the same support differ in sign and roots on
different supports share at most one axis. A root contributes at most
16 against either sparse type and at most eight against a dense sign
vector. A dense sign vector gives at most 16 against an octad. The
checker marks every five-subset of each full octad and checks that
no other full or explicit support contains it. Thus at most four
common axes contribute. For explicit points it checks every pair.
If there are t shared axes and h disagreements on them the dot
product is 4(t − 2h). A large negative dot product is allowed.

## Provenance and search

The 1,704 full supports and the explicit control rows come from
[A. Kravatskiy's fixed-body certificate](https://github.com/alexlegeartis/KissingNumbers/tree/503be7909b8fbc948c4c4d1db8b5f3afd015ee9c/verifications/improved/dim32-35-signed-layers/nonantipodal32).
Its source JSON has SHA-256
`ab06963895d074d8dd6162bea2298796391dc876330ae997a5324adfb6638c5e`.
The new witnesses retain the full parity family on 0008b48202 and
replace the other explicit points. The alternative dense code above
has the same size as the public dense layer.

For each remaining chosen support, solve for two independent binary
checks whose union covers all eight positions. Their right hand sides
select 64 signings. For two supports sharing five or six axes we
require a common nonzero check on their intersection with opposite
right hand sides. This forces a sign disagreement. The search omits
pairs sharing seven axes. Its restrictions are unnecessary for
verification. In the CHECKS logs the five fields after the tag give
s, the first check, its right hand side, the second check and its
right hand side. The expanded integer rows are authoritative.

