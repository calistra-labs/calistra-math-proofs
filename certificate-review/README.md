# December 9, 2026 certificate review

This revision addresses the follow-up review of the sphere-packing, stealth-radius, Grassmannian, and harmonic-energy certificates at `12a2bb6d1cf0`. The linked ledgers give conservative decimal values for table entries, the exact binary endpoints, and hashes identifying the witnesses.

| Claim | Correction and replay |
| --- | --- |
| Sphere-packing density | Both C11 verifiers and the packing calculation used by the stealth verifier now round the cyclic cosine cap and subnormal exponential scaling outward. The dimension-11 density upper bound is **0.10655615310453395**. The revised verifier accepted all 37 proposals and the two controls and rejected all 234 altered inputs. The first verifier passed all 35 files in its supported format. [Density and center-density ledger](../sphere-packing-upper-bounds/replay_endpoints.tsv) |
| Stealth radii | Each supplied packing dependency must verify in the same dimension before its center-density bound can be used. All 23 Matérn-II files, ten controls, and 44 restricted three-point certificates passed, including 19 explicit packing checks. All 462 altered inputs were rejected. Eight unrestricted improvements have an independent replay with established packing bounds. Eleven more, in dimensions 11–15 and 17–22, use the stronger packing certificates in this release. The 44 three-point results apply to lattices and processes with positive bispectrum. [Radius ledger with scope and dependencies](../stealth-radii/replay_endpoints.tsv) |
| Grassmannian optimality | The revised proof constructs the complement to the fixed polar frame, bounds mixed derivatives directly, and checks contraction on the full inflated radius. All four simplex-attainment witnesses passed and all 16 altered inputs were rejected. Exact rational arithmetic recovered all 13 dual-rank optima and their gaps from the simplex bound. Existing constructions retain their original credits. [Proof and reproduction commands](../grassmannian-codes/PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md) · [Four witness results](../grassmannian-codes/kant_c11_verification_receipt.txt) |
| Harmonic energy | A separate 512-bit FLINT/Arb calculation normalized the original hexadecimal coordinates. It verified upper bounds of **35.1472867038** for 120 points in dimension 20 and **4.6450723547** for 64 points in dimension 21. Both coordinate files also passed the standalone C11 energy verifier. [Harmonic-energy results](../harmonic-energy/README.md) |

## Reproducing the checks

Run the following from the repository root. The packing command checks all 37 proposals and both controls, including the arithmetic self-tests and six mutations per file. The stealth script supplies the required packing witnesses.

```sh
set -e
out=$(mktemp -d)
cc -std=c11 -O2 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off \
  sphere-packing-upper-bounds/verify_sp3_v2.c -lm -o "$out/verify-sp3"
for witness in sphere-packing-upper-bounds/certs/*.cert.json sphere-packing-upper-bounds/controls/*.cert.json
do
  "$out/verify-sp3" "$witness" --tamper-test
done
sh stealth-radii/verify_stealth.sh
```

The independent checks below use Perl with `Math::BigRat` and the FLINT 3 development package. The Arb program also checks the original `16/39` and `exp(-720)` counterexamples against the adjacent binary64 values.

```sh
perl certificate-review/rank.pl \
  grassmannian-codes/PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md \
  grassmannian-codes/upper-bounds/dual_rank_13_exact_closures.txt \
  grassmannian-codes/submission/upper_bounds_1305_table_updates.csv
cc -std=c11 -O2 certificate-review/arb-check.c -lflint -lm -o "$out/arb-check"
"$out/arb-check" harmonic-energy/certificates/harmonic_n20_N120.hev1.txt \
  harmonic-energy/certificates/harmonic_n21_N64.hev1.txt
```

The two packing verifiers, the stealth verifier, the Grassmannian simplex verifier, and the harmonic-energy verifier compiled with Apple Clang 21 under `-Werror` and `-ffp-contract=off`. The reviewer's original compiler was Apple Clang 17.

Run `sha256sum -c SHA256SUMS` from the root. Each subdirectory manifest uses paths relative to its own directory.
