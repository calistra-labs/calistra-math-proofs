# Calistra Spherical Codes & Projective Codes Proof Pack

Zero-trust, 106-bit Double-Double Interval (`DDI`) certified strict improvements over live public records at [spherical-codes.org](https://spherical-codes.org) (maintained by Henry Cohn et al.), plus certified 3-point semidefinite programming (`BV3-CLR`) upper bounds on $M(n, \theta)$.

## Summary

- **3,671 / 3,671 certified strict spherical code world records** across **all 30 dimensions (`n = 3..32`)**, covering up to **`N = 1024` points** and **`95,378` active contact edges** (`n = 25, N = 974`).
- **100.0% full-site sweep (`15,461 / 15,461` open rows across `n = 3..32, N <= 1024`):** Every single non-proven-optimal listed row on `spherical-codes.org` (`15,494` total listed rows minus `29` proven optimal `*` in range and `4` out-of-range `*` entries = `15,461` open rows) was swept across **`157` persistent zero-copy `SCPK1` multi-H100 shards** (`53` initial `n = 12..32, N = 500..1024` shards + `104` shards covering `n = 3..11, N = 500..1024`, all `n = 3..32, N = 3..499`, and the `102` algebraic `<math>` rows; `0` permanent failures, **`4.80 billion` GPU FIRE valley-steps** on NVIDIA H100 80GB HBM3 GPUs + automatic top-down `N+1 -> N` `delete-k` cascade overlapped with asynchronous `maxEdges = 40960` dual-simplex minimax SQP + 106-bit Double-Double polishing). Merging strictly lowest upper bounds yields **`3,671` unique certified records** (`+1,609` net new records over `spherical-codes-2062-v1`, zero regressions).
- **Improvement magnitude tiers (every record satisfies `Δ = upper - table_baseline ≤ -1.0e-11`, ≥ 10× the 12-decimal table rounding quantum):**

| Minimum Strict Improvement | Certified Records | Notes |
|---|---:|---|
| `|Δ| ≥ 1e-3` | **116** | Largest new basins / multi-point cascades (peak `-4.233e-03` at `n = 13, N = 318`; `-3.968e-03` at `n = 13, N = 319`; `-3.153e-03` at `n = 10, N = 562`; `-3.115e-03` at `n = 27, N = 618`) |
| `|Δ| ≥ 5e-4` | **233** | Major basin shifts and plateau collapses across `n = 6..32` |
| `|Δ| ≥ 1e-4` | **601** | Large new packings (all **601** individually Ed25519+BLAKE3 sealed in discovery archive) |
| `|Δ| ≥ 1e-5` | **862** | Structural improvements |
| `|Δ| ≥ 1e-6` | **906** | Multi-digit structural improvements (all **906** exported in lightweight CSV pack) |
| `|Δ| ≥ 1e-7` | **2,110** | High-dimensional convergence & active-set improvements |
| `|Δ| ≥ 1e-9` | **2,901** | Strict multi-digit improvements well beyond table rounding |
| `|Δ| ≥ 1e-11` (Total) | **3,671** | **100% independently verified** by strict ISO C11 verifier (`0` failures) |

- **Live baseline verification:** All **50 / 50** top headline records were independently re-fetched live against `https://spherical-codes.org/code/<n>/<N>` on 2026-12-09 UTC with **0 mismatches**.
- **Repository contents:**
  - [`all_certified_ledger.tsv`](all_certified_ledger.tsv): Complete machine-readable ledger of all **3,671** verified records sorted by strict `Δ`.
  - [`c11_verification_receipt.txt`](c11_verification_receipt.txt): Complete verbatim output of `spherical_code_c11_verifier` across `3/3` soundness controls, `4/4` active tamper-rejection checks, and **all `3,671 / 3,671` `.csc1` certificates** (`VERDICT: PASS (0 failures)`).
  - `certs/`: **118 inline `.csc1` hex-float Double-Double certificates** (top flagship `|Δ| ≥ 1e-3` drops including `n = 13, N = 318..322`, `n = 10, N = 555..575`, `n = 8, N = 267..269`, `n = 9, N = 951`, `n = 27, N = 615..620`, `n = 31, N = 285`, plus featured records spanning `n = 4..32`, upgraded wherever strictly deepened; zero prior certificates removed).
  - **Full downloadable archives ([Release `spherical-codes-3671-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/spherical-codes-3671-v2)):**
    - [`spherical_codes_906_ge1e-6_csv.tar.gz`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/spherical-codes-3671-v2/spherical_codes_906_ge1e-6_csv.tar.gz) (`67.8 MiB`) — all **906** codes with `|Δ| ≥ 1e-6` as plain `<n>/<N>.csv` matching `spherical-codes.org/coordinates/<n>/<N>`.
    - [`spherical_codes_3671_all_csv.tar.gz`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/spherical-codes-3671-v2/spherical_codes_3671_all_csv.tar.gz) (`469.4 MiB`) — all **3,671** certified codes (`|Δ| ≥ 1e-11`) as plain `<n>/<N>.csv` (round-trip verified `3,671/3,671`, `max_drift = 1.060e-14`).
    - [`spherical_codes_3671_all_csc1.tar.gz`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/spherical-codes-3671-v2/spherical_codes_3671_all_csc1.tar.gz) (`1,017.6 MiB`) — all **3,671** full 106-bit DD hex-float `.csc1` certificates with [`RELEASE_SHA256SUMS.txt`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/spherical-codes-3671-v2/RELEASE_SHA256SUMS.txt).
    - *(Supersedes prior partial-band release [`spherical-codes-2062-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/spherical-codes-2062-v1), which remains archived with zero regressions.)*
  - [`bv3_upper_bounds.txt`](bv3_upper_bounds.txt): 6 certified `BV3-CLR` 3-point SDP upper bounds (`deg = 10`): $M(4,\pi/3)\le 24$, $M(5,\pi/3)\le 45$, $M(6,\pi/3)\le 78$, $M(8,\pi/3)\le 240$, $M(4,\arccos(1/3))\le 15$, $M(5,\arccos(1/3))\le 23$.
  - [`spherical_code_c11_verifier.c`](spherical_code_c11_verifier.c): Standalone strict ISO C11 verifier (`-std=c11 -pedantic-errors -Wall -Wextra -Werror`, zero `-lm`, zero `strtod`, zero `fesetround`, zero FMA assumptions).

## Per-Dimension Breakdown (All 30 Dimensions `n = 3..32`, 3,671 Total)

| Dim `n` | Total Records | `|Δ| ≥ 1e-6` | `|Δ| ≥ 1e-4` | `|Δ| ≥ 1e-3` | Best Strict `Δ` |
|---:|---:|---:|---:|---:|---:|
| 3 | 18 | 4 | 0 | 0 | `-6.515e-06` (`N = 646`) |
| 4 | 26 | 3 | 0 | 0 | `-3.573e-05` (`N = 400`) |
| 5 | 27 | 6 | 0 | 0 | `-6.813e-05` (`N = 433`) |
| 6 | 73 | 58 | 42 | 0 | `-8.969e-04` (`N = 500`) |
| 7 | 113 | 66 | 39 | 8 | `-1.507e-03` (`N = 312`) |
| 8 | 79 | 29 | 20 | 9 | `-2.901e-03` (`N = 268`) |
| 9 | 132 | 99 | 91 | 40 | `-1.894e-03` (`N = 951`) |
| 10 | 84 | 49 | 40 | 22 | `-3.153e-03` (`N = 562`) |
| 11 | 96 | 56 | 28 | 0 | `-4.213e-04` (`N = 261`) |
| 12 | 103 | 43 | 23 | 0 | `-5.708e-04` (`N = 299`) |
| 13 | 122 | 88 | 72 | 12 | `-4.233e-03` (`N = 318`) |
| 14 | 113 | 50 | 38 | 1 | `-1.084e-03` (`N = 1022`) |
| 15 | 83 | 47 | 39 | 1 | `-1.560e-03` (`N = 1003`) |
| 16 | 129 | 28 | 20 | 5 | `-1.112e-03` (`N = 879`) |
| 17 | 82 | 21 | 11 | 0 | `-5.067e-04` (`N = 770`) |
| 18 | 47 | 16 | 8 | 4 | `-1.895e-03` (`N = 804`) |
| 19 | 101 | 18 | 8 | 1 | `-2.018e-03` (`N = 208`) |
| 20 | 51 | 12 | 5 | 0 | `-4.845e-04` (`N = 457`) |
| 21 | 91 | 17 | 11 | 0 | `-6.934e-04` (`N = 647`) |
| 22 | 29 | 3 | 2 | 0 | `-2.829e-04` (`N = 574`) |
| 23 | 22 | 1 | 0 | 0 | `-2.411e-06` (`N = 898`) |
| 24 | 59 | 2 | 1 | 0 | `-2.395e-04` (`N = 558`) |
| 25 | 92 | 4 | 2 | 0 | `-9.227e-04` (`N = 205`) |
| 26 | 186 | 19 | 11 | 1 | `-1.117e-03` (`N = 605`) |
| 27 | 209 | 22 | 14 | 6 | `-3.115e-03` (`N = 618`) |
| 28 | 260 | 16 | 7 | 0 | `-9.680e-04` (`N = 82`) |
| 29 | 417 | 40 | 21 | 0 | `-4.398e-04` (`N = 292`) |
| 30 | 361 | 18 | 12 | 0 | `-5.222e-04` (`N = 206`) |
| 31 | 226 | 39 | 22 | 6 | `-1.862e-03` (`N = 285`) |
| 32 | 240 | 32 | 14 | 0 | `-6.064e-04` (`N = 397`) |

## Independent Verification (ISO C11, Zero Dependencies)

Compile [`spherical_code_c11_verifier.c`](spherical_code_c11_verifier.c) with any conforming ISO C11 compiler (`-std=c11 -O2 -pedantic-errors -Wall -Wextra -Werror`, no `-lm` required), then execute:

```sh
./spherical_code_c11_verifier --soundness-test --tamper-test --require-beat certs/*.csc1
sha256sum -c SHA256SUMS
```

Expected final line: `VERDICT: PASS (0 failures)`. See [`c11_verification_receipt.txt`](c11_verification_receipt.txt) for the full 3,671-certificate receipt.

## Top 50 Certified Spherical Code World Records (out of 3,671)

Full 3,671-row table is in [`all_certified_ledger.tsv`](all_certified_ledger.tsv).

| # | Dim `n` | Points `N` | Certified Upper (`max <x_i, x_j>`) | Live Table Baseline | Strict `Δ` | Active Edges | Cert |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 13 | 318 | `0.38171450073811625` | `0.385947132444` | `-4.233e-03` | 1 | [`spherical_code_n13_N318.csc1`](certs/spherical_code_n13_N318.csc1) |
| 2 | 13 | 319 | `0.38286578302861884` | `0.386833871713` | `-3.968e-03` | 1 | [`spherical_code_n13_N319.csc1`](certs/spherical_code_n13_N319.csc1) |
| 3 | 13 | 320 | `0.38359565638746124` | `0.387038543333` | `-3.443e-03` | 1 | [`spherical_code_n13_N320.csc1`](certs/spherical_code_n13_N320.csc1) |
| 4 | 10 | 562 | `0.54839260119627675` | `0.551546005379` | `-3.153e-03` | 1 | [`spherical_code_n10_N562.csc1`](certs/spherical_code_n10_N562.csc1) |
| 5 | 27 | 618 | `0.22931040866217492` | `0.232425437756` | `-3.115e-03` | 1 | [`spherical_code_n27_N618.csc1`](certs/spherical_code_n27_N618.csc1) |
| 6 | 13 | 317 | `0.38083680350781335` | `0.383950632493` | `-3.114e-03` | 1 | [`spherical_code_n13_N317.csc1`](certs/spherical_code_n13_N317.csc1) |
| 7 | 10 | 564 | `0.54866192682658577` | `0.551712372948` | `-3.050e-03` | 2 | [`spherical_code_n10_N564.csc1`](certs/spherical_code_n10_N564.csc1) |
| 8 | 27 | 619 | `0.22989755519102298` | `0.232827678684` | `-2.930e-03` | 1 | [`spherical_code_n27_N619.csc1`](certs/spherical_code_n27_N619.csc1) |
| 9 | 8 | 268 | `0.56743593311602192` | `0.570336928487` | `-2.901e-03` | 2 | [`spherical_code_n8_N268.csc1`](certs/spherical_code_n8_N268.csc1) |
| 10 | 8 | 267 | `0.56727416710843159` | `0.570169362546` | `-2.895e-03` | 1 | [`spherical_code_n8_N267.csc1`](certs/spherical_code_n8_N267.csc1) |
| 11 | 10 | 566 | `0.54950329524125296` | `0.552325670006` | `-2.822e-03` | 7 | [`spherical_code_n10_N566.csc1`](certs/spherical_code_n10_N566.csc1) |
| 12 | 13 | 321 | `0.38436948237215174` | `0.387171742603` | `-2.802e-03` | 2 | [`spherical_code_n13_N321.csc1`](certs/spherical_code_n13_N321.csc1) |
| 13 | 8 | 269 | `0.56754443792220965` | `0.570337023592` | `-2.793e-03` | 1 | [`spherical_code_n8_N269.csc1`](certs/spherical_code_n8_N269.csc1) |
| 14 | 10 | 565 | `0.54913163019730582` | `0.551778891922` | `-2.647e-03` | 3535 | [`spherical_code_n10_N565.csc1`](certs/spherical_code_n10_N565.csc1) |
| 15 | 10 | 559 | `0.54813593004787586` | `0.550774376211` | `-2.638e-03` | 1 | [`spherical_code_n10_N559.csc1`](certs/spherical_code_n10_N559.csc1) |
| 16 | 10 | 567 | `0.54987366720403663` | `0.552491978874` | `-2.618e-03` | 1 | [`spherical_code_n10_N567.csc1`](certs/spherical_code_n10_N567.csc1) |
| 17 | 27 | 615 | `0.22734319678109158` | `0.229925806875` | `-2.583e-03` | 1 | [`spherical_code_n27_N615.csc1`](certs/spherical_code_n27_N615.csc1) |
| 18 | 10 | 572 | `0.55156320368833744` | `0.554103596813` | `-2.540e-03` | 4 | [`spherical_code_n10_N572.csc1`](certs/spherical_code_n10_N572.csc1) |
| 19 | 10 | 571 | `0.55111818131192269` | `0.553637170767` | `-2.519e-03` | 1 | [`spherical_code_n10_N571.csc1`](certs/spherical_code_n10_N571.csc1) |
| 20 | 27 | 620 | `0.23059544076609603` | `0.233105343977` | `-2.510e-03` | 1 | [`spherical_code_n27_N620.csc1`](certs/spherical_code_n27_N620.csc1) |
| 21 | 10 | 569 | `0.55069406403811294` | `0.553159100790` | `-2.465e-03` | 1 | [`spherical_code_n10_N569.csc1`](certs/spherical_code_n10_N569.csc1) |
| 22 | 13 | 322 | `0.38515191279522432` | `0.387543844297` | `-2.392e-03` | 1 | [`spherical_code_n13_N322.csc1`](certs/spherical_code_n13_N322.csc1) |
| 23 | 27 | 617 | `0.22900411347432867` | `0.231346595480` | `-2.342e-03` | 2 | [`spherical_code_n27_N617.csc1`](certs/spherical_code_n27_N617.csc1) |
| 24 | 8 | 299 | `0.58254792887104934` | `0.584863960803` | `-2.316e-03` | 1 | [`spherical_code_n8_N299.csc1`](certs/spherical_code_n8_N299.csc1) |
| 25 | 10 | 573 | `0.55196901870407422` | `0.554282205913` | `-2.313e-03` | 1 | [`spherical_code_n10_N573.csc1`](certs/spherical_code_n10_N573.csc1) |
| 26 | 10 | 568 | `0.55028164638712662` | `0.552587064297` | `-2.305e-03` | 1 | [`spherical_code_n10_N568.csc1`](certs/spherical_code_n10_N568.csc1) |
| 27 | 10 | 575 | `0.55309523671632421` | `0.555373530188` | `-2.278e-03` | 3532 | [`spherical_code_n10_N575.csc1`](certs/spherical_code_n10_N575.csc1) |
| 28 | 27 | 616 | `0.22846370061898832` | `0.230652353570` | `-2.189e-03` | 1 | [`spherical_code_n27_N616.csc1`](certs/spherical_code_n27_N616.csc1) |
| 29 | 10 | 555 | `0.54770335573530704` | `0.549885745938` | `-2.182e-03` | 1 | [`spherical_code_n10_N555.csc1`](certs/spherical_code_n10_N555.csc1) |
| 30 | 10 | 556 | `0.54785610830598164` | `0.550029262024` | `-2.173e-03` | 1 | [`spherical_code_n10_N556.csc1`](certs/spherical_code_n10_N556.csc1) |
| 31 | 10 | 554 | `0.54767432745560507` | `0.549844734753` | `-2.170e-03` | 2 | `spherical_code_n10_N554.csc1` (archive) |
| 32 | 10 | 574 | `0.55244432993752035` | `0.554571781252` | `-2.127e-03` | 1 | `spherical_code_n10_N574.csc1` (archive) |
| 33 | 8 | 266 | `0.56712438862497327` | `0.569251143080` | `-2.127e-03` | 1255 | `spherical_code_n8_N266.csc1` (archive) |
| 34 | 13 | 323 | `0.38620006865889583` | `0.388240719794` | `-2.041e-03` | 1 | `spherical_code_n13_N323.csc1` (archive) |
| 35 | 19 | 208 | `0.2111321793890211` | `0.213150215670` | `-2.018e-03` | 8160 | [`spherical_code_n19_N208.csc1`](certs/spherical_code_n19_N208.csc1) |
| 36 | 13 | 315 | `0.37895553187452408` | `0.380964470998` | `-2.009e-03` | 1 | `spherical_code_n13_N315.csc1` (archive) |
| 37 | 18 | 804 | `0.35373695448678549` | `0.355631862396` | `-1.895e-03` | 1 | [`spherical_code_n18_N804.csc1`](certs/spherical_code_n18_N804.csc1) |
| 38 | 9 | 951 | `0.65861694570222318` | `0.660510657648` | `-1.894e-03` | 2 | [`spherical_code_n9_N951.csc1`](certs/spherical_code_n9_N951.csc1) |
| 39 | 31 | 285 | `0.1581673275479884` | `0.160029352083` | `-1.862e-03` | 1 | [`spherical_code_n31_N285.csc1`](certs/spherical_code_n31_N285.csc1) |
| 40 | 9 | 957 | `0.65974693098273041` | `0.661608426539` | `-1.861e-03` | 1 | `spherical_code_n9_N957.csc1` (archive) |
| 41 | 9 | 950 | `0.65855198689744743` | `0.660412624046` | `-1.861e-03` | 1 | `spherical_code_n9_N950.csc1` (archive) |
| 42 | 31 | 284 | `0.15763061335043155` | `0.159471671695` | `-1.841e-03` | 1 | `spherical_code_n31_N284.csc1` (archive) |
| 43 | 9 | 948 | `0.65848958252915302` | `0.660324847313` | `-1.835e-03` | 1 | `spherical_code_n9_N948.csc1` (archive) |
| 44 | 9 | 952 | `0.65876709866621075` | `0.660556117147` | `-1.789e-03` | 1 | `spherical_code_n9_N952.csc1` (archive) |
| 45 | 10 | 553 | `0.54761814579282031` | `0.549391156506` | `-1.773e-03` | 2800 | `spherical_code_n10_N553.csc1` (archive) |
| 46 | 8 | 265 | `0.56700079742626641` | `0.568748146134` | `-1.747e-03` | 8 | `spherical_code_n8_N265.csc1` (archive) |
| 47 | 31 | 282 | `0.1570325197008163` | `0.158770483572` | `-1.738e-03` | 1 | `spherical_code_n31_N282.csc1` (archive) |
| 48 | 13 | 316 | `0.37981275961709859` | `0.381541101549` | `-1.728e-03` | 1 | `spherical_code_n13_N316.csc1` (archive) |
| 49 | 9 | 953 | `0.65913763917064527` | `0.660832518598` | `-1.695e-03` | 2 | `spherical_code_n9_N953.csc1` (archive) |
| 50 | 9 | 956 | `0.6595625672035681` | `0.661231037351` | `-1.668e-03` | 1 | `spherical_code_n9_N956.csc1` (archive) |
