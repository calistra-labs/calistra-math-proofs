# Calistra Spherical Codes & Projective Codes Proof Pack

Zero-trust, 106-bit Double-Double Interval (`DDI`) certified strict improvements over live public records at [spherical-codes.org](https://spherical-codes.org) (maintained by Henry Cohn et al.), plus certified 3-point semidefinite programming (`BV3-CLR`) upper bounds on $M(n, \theta)$.

## Summary

- **2,062 / 2,062 certified strict spherical code world records** across **25 dimensions** (`n = 4, 7, 8, 9`, and all **21 consecutive dimensions `n = 12..32`**), covering up to **`N = 1024` points** and **`95,378` active contact edges** (`n = 25, N = 974`).
- **Full high-dimensional band sweep (`n = 12..32, N = 500..1024`):** Swept **`3,371 / 3,371`** (`100%`) live modern numerical entries across `53` binary `SCPK1` shards (`0` shard failures, **`244.4M` GPU FIRE valley-steps** on NVIDIA H100 80GB HBM3 GPUs + automatic top-down `N+1 -> N` `delete-k` cascading overlapped with asynchronous multi-threaded `maxEdges = 40960` dual-simplex minimax SQP), breaking **`2,043 / 3,371` (60.6%)** and yielding **`2,062`** unique verified records after merging strictly lowest upper bounds with prior certified entries.
- **Improvement magnitude tiers (every record satisfies `Δ = upper - table_baseline ≤ -1.0e-11`, ≥ 10× the 12-decimal table rounding quantum):**

| Minimum Strict Improvement | Certified Records | Notes |
|---|---:|---|
| `|Δ| ≥ 1e-3` | **18** | Largest new basins / multi-point cascades (peak `-3.115e-03` at `n = 27, N = 618`; `n = 27, N = 619` strictly beats live `N = 615` — 4 free points); **all 18 included inline in `certs/`** |
| `|Δ| ≥ 5e-4` | **59** | Major basin shifts and plateau collapses |
| `|Δ| ≥ 1e-4` | **165** | Large new packings (all **165** individually Ed25519+BLAKE3 sealed in discovery archive) |
| `|Δ| ≥ 1e-5` | **225** | Structural improvements |
| `|Δ| ≥ 1e-6` | **249** | Multi-digit structural improvements |
| `|Δ| ≥ 1e-7` | **1,296** | High-dimensional convergence & active-set improvements |
| `|Δ| ≥ 1e-9` | **1,820** | Strict multi-digit improvements well beyond table rounding |
| `|Δ| ≥ 1e-11` (Total) | **2,062** | **100% independently verified** by strict ISO C11 verifier (`0` failures) |

- **Live baseline verification:** All **45 / 45** top headline records (including all 18 `|Δ| ≥ 1e-3` drops) were independently re-fetched live against `https://spherical-codes.org/code/<n>/<N>` on 2026-12-09 UTC with **0 mismatches**.
- **Repository contents:**
  - [`all_certified_ledger.tsv`](all_certified_ledger.tsv): Complete machine-readable ledger of all **2,062** verified records sorted by strict `Δ`.
  - [`c11_verification_receipt.txt`](c11_verification_receipt.txt): Complete verbatim output of `spherical_code_c11_verifier` across `3/3` soundness controls, `4/4` active tamper-rejection checks, and **all `2,062 / 2,062` `.csc1` certificates** (`VERDICT: PASS (0 failures)`).
  - `certs/`: **90 inline `.csc1` hex-float Double-Double certificates** (all **18** flagship `|Δ| ≥ 1e-3` records plus **74** featured records spanning all 25 dimensions, upgraded wherever strictly deepened).
  - **Full downloadable archives ([Release `spherical-codes-2062-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/spherical-codes-2062-v1)):**
    - [`spherical_codes_249_ge1e-6_csv.tar.gz`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/spherical-codes-2062-v1/spherical_codes_249_ge1e-6_csv.tar.gz) (`28.6 MiB`) — all **249** codes with `|Δ| ≥ 1e-6` as plain `<n>/<N>.csv` matching `spherical-codes.org/coordinates/<n>/<N>`.
    - [`spherical_codes_2062_all_csv.tar.gz`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/spherical-codes-2062-v1/spherical_codes_2062_all_csv.tar.gz) (`342.4 MiB`) — all **2,062** certified codes (`|Δ| ≥ 1e-11`) as plain `<n>/<N>.csv` (round-trip verified `2,062/2,062`).
    - [`spherical_codes_2062_all_csc1.tar.gz`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/spherical-codes-2062-v1/spherical_codes_2062_all_csc1.tar.gz) (`793.2 MiB`) — all **2,062** full 106-bit DD hex-float `.csc1` certificates with [`RELEASE_SHA256SUMS.txt`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/spherical-codes-2062-v1/RELEASE_SHA256SUMS.txt).
  - [`bv3_upper_bounds.txt`](bv3_upper_bounds.txt): 6 certified `BV3-CLR` 3-point SDP upper bounds (`deg = 10`): $M(4,\pi/3)\le 24$, $M(5,\pi/3)\le 45$, $M(6,\pi/3)\le 78$, $M(8,\pi/3)\le 240$, $M(4,\arccos(1/3))\le 15$, $M(5,\arccos(1/3))\le 23$.
  - [`spherical_code_c11_verifier.c`](spherical_code_c11_verifier.c): Standalone strict ISO C11 verifier (`-std=c11 -pedantic-errors -Wall -Wextra -Werror`, zero `-lm`, zero `strtod`, zero `fesetround`, zero FMA assumptions).

## Per-Dimension Breakdown (25 Dimensions, 2,062 Total)

| Dim `n` | Total Records | `|Δ| ≥ 1e-6` | `|Δ| ≥ 1e-4` | Best Strict `Δ` |
|---:|---:|---:|---:|---:|
| 4 | 1 | 1 | 0 | `-2.041e-06` |
| 7 | 3 | 0 | 0 | `-1.356e-07` |
| 8 | 1 | 0 | 0 | `-2.331e-10` |
| 9 | 1 | 0 | 0 | `-8.539e-11` |
| 12 | 69 | 10 | 1 | `-3.827e-04` |
| 13 | 73 | 45 | 33 | `-7.314e-04` |
| 14 | 80 | 37 | 29 | `-1.084e-03` |
| 15 | 65 | 42 | 39 | `-1.560e-03` |
| 16 | 121 | 26 | 20 | `-1.112e-03` |
| 17 | 36 | 3 | 1 | `-5.067e-04` |
| 18 | 20 | 6 | 6 | `-1.895e-03` |
| 19 | 80 | 14 | 5 | `-1.941e-04` |
| 20 | 32 | 6 | 3 | `-1.872e-04` |
| 21 | 88 | 16 | 11 | `-6.934e-04` |
| 22 | 11 | 3 | 2 | `-2.829e-04` |
| 23 | 13 | 1 | 0 | `-2.411e-06` |
| 24 | 37 | 2 | 1 | `-2.395e-04` |
| 25 | 60 | 2 | 0 | `-2.350e-06` |
| 26 | 129 | 5 | 3 | `-1.117e-03` |
| 27 | 148 | 14 | 11 | `-3.115e-03` |
| 28 | 188 | 3 | 0 | `-5.251e-05` |
| 29 | 317 | 9 | 0 | `-8.492e-05` |
| 30 | 269 | 2 | 0 | `-2.192e-06` |
| 31 | 98 | 0 | 0 | `-4.979e-07` |
| 32 | 122 | 2 | 0 | `-1.933e-06` |

## Independent Verification (ISO C11, Zero Dependencies)

Compile [`spherical_code_c11_verifier.c`](spherical_code_c11_verifier.c) with any conforming ISO C11 compiler (`-std=c11 -O2 -pedantic-errors -Wall -Wextra -Werror`, no `-lm` required), then execute:

```sh
./spherical_code_c11_verifier --soundness-test --tamper-test --require-beat certs/*.csc1
sha256sum -c SHA256SUMS
```

Expected final line: `VERDICT: PASS (0 failures)`. See [`c11_verification_receipt.txt`](c11_verification_receipt.txt) for the full 2,062-certificate receipt.

## Top 50 Certified Spherical Code World Records (out of 2,062)

Full 2,062-row table is in [`all_certified_ledger.tsv`](all_certified_ledger.tsv).

| # | Dim `n` | Points `N` | Certified Upper (`max <x_i, x_j>`) | Live Table Baseline | Strict `Δ` | Active Edges | Cert |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 27 | 618 | `0.22931040866217492` | `0.232425437756` | `-3.115e-03` | 1 | [`spherical_code_n27_N618.csc1`](certs/spherical_code_n27_N618.csc1) |
| 2 | 27 | 619 | `0.22989755519102298` | `0.232827678684` | `-2.930e-03` | 1 | [`spherical_code_n27_N619.csc1`](certs/spherical_code_n27_N619.csc1) |
| 3 | 27 | 615 | `0.22734319678109158` | `0.229925806875` | `-2.583e-03` | 1 | [`spherical_code_n27_N615.csc1`](certs/spherical_code_n27_N615.csc1) |
| 4 | 27 | 620 | `0.23059544076609603` | `0.233105343977` | `-2.510e-03` | 1 | [`spherical_code_n27_N620.csc1`](certs/spherical_code_n27_N620.csc1) |
| 5 | 27 | 617 | `0.22900411347432867` | `0.231346595480` | `-2.342e-03` | 2 | [`spherical_code_n27_N617.csc1`](certs/spherical_code_n27_N617.csc1) |
| 6 | 27 | 616 | `0.22846370061898832` | `0.230652353570` | `-2.189e-03` | 1 | [`spherical_code_n27_N616.csc1`](certs/spherical_code_n27_N616.csc1) |
| 7 | 18 | 804 | `0.35373695448678549` | `0.355631862396` | `-1.895e-03` | 1 | [`spherical_code_n18_N804.csc1`](certs/spherical_code_n18_N804.csc1) |
| 8 | 18 | 803 | `0.35329758125380434` | `0.354939776114` | `-1.642e-03` | 1 | [`spherical_code_n18_N803.csc1`](certs/spherical_code_n18_N803.csc1) |
| 9 | 15 | 1003 | `0.44861513733963898` | `0.450175634782` | `-1.560e-03` | 5124 | [`spherical_code_n15_N1003.csc1`](certs/spherical_code_n15_N1003.csc1) |
| 10 | 18 | 805 | `0.35500621668969395` | `0.356482583088` | `-1.476e-03` | 1 | [`spherical_code_n18_N805.csc1`](certs/spherical_code_n18_N805.csc1) |
| 11 | 18 | 801 | `0.3528895770716039` | `0.354264278245` | `-1.375e-03` | 6 | [`spherical_code_n18_N801.csc1`](certs/spherical_code_n18_N801.csc1) |
| 12 | 26 | 605 | `0.23240696473071654` | `0.233524431521` | `-1.117e-03` | 1 | [`spherical_code_n26_N605.csc1`](certs/spherical_code_n26_N605.csc1) |
| 13 | 16 | 879 | `0.41931992621849734` | `0.420431613874` | `-1.112e-03` | 1 | [`spherical_code_n16_N879.csc1`](certs/spherical_code_n16_N879.csc1) |
| 14 | 16 | 878 | `0.41917691561277526` | `0.420264107540` | `-1.087e-03` | 1 | [`spherical_code_n16_N878.csc1`](certs/spherical_code_n16_N878.csc1) |
| 15 | 14 | 1022 | `0.45579825870629154` | `0.456882614962` | `-1.084e-03` | 27367 | [`spherical_code_n14_N1022.csc1`](certs/spherical_code_n14_N1022.csc1) |
| 16 | 16 | 740 | `0.39671027842445816` | `0.397783245160` | `-1.073e-03` | 1 | [`spherical_code_n16_N740.csc1`](certs/spherical_code_n16_N740.csc1) |
| 17 | 16 | 887 | `0.42104711388056254` | `0.422108103793` | `-1.061e-03` | 1 | [`spherical_code_n16_N887.csc1`](certs/spherical_code_n16_N887.csc1) |
| 18 | 16 | 886 | `0.42083740393206592` | `0.421860899379` | `-1.023e-03` | 1 | [`spherical_code_n16_N886.csc1`](certs/spherical_code_n16_N886.csc1) |
| 19 | 16 | 880 | `0.41949679297973225` | `0.420481807882` | `-9.850e-04` | 1 | `spherical_code_n16_N880.csc1` (archive) |
| 20 | 14 | 589 | `0.426329200221153` | `0.427290826014` | `-9.616e-04` | 1 | `spherical_code_n14_N589.csc1` (archive) |
| 21 | 14 | 664 | `0.44126242635508556` | `0.442215925827` | `-9.535e-04` | 1 | [`spherical_code_n14_N664.csc1`](certs/spherical_code_n14_N664.csc1) |
| 22 | 16 | 877 | `0.41910066478891045` | `0.420026982515` | `-9.263e-04` | 1 | `spherical_code_n16_N877.csc1` (archive) |
| 23 | 16 | 888 | `0.4214603506539083` | `0.422368854531` | `-9.085e-04` | 1 | `spherical_code_n16_N888.csc1` (archive) |
| 24 | 16 | 741 | `0.3969373219144654` | `0.397820015361` | `-8.827e-04` | 1 | `spherical_code_n16_N741.csc1` (archive) |
| 25 | 27 | 621 | `0.23224657098247989` | `0.233128875281` | `-8.823e-04` | 1 | `spherical_code_n27_N621.csc1` (archive) |
| 26 | 16 | 889 | `0.42198698762130232` | `0.422829867460` | `-8.429e-04` | 1 | `spherical_code_n16_N889.csc1` (archive) |
| 27 | 16 | 883 | `0.42046675807215184` | `0.421284055587` | `-8.173e-04` | 1 | `spherical_code_n16_N883.csc1` (archive) |
| 28 | 15 | 1004 | `0.44938396487691268` | `0.450175634782` | `-7.917e-04` | 12 | [`spherical_code_n15_N1004.csc1`](certs/spherical_code_n15_N1004.csc1) |
| 29 | 16 | 881 | `0.41970147992967471` | `0.420486502965` | `-7.850e-04` | 1 | `spherical_code_n16_N881.csc1` (archive) |
| 30 | 15 | 1008 | `0.45045999857704799` | `0.451228670210` | `-7.687e-04` | 7373 | [`spherical_code_n15_N1008.csc1`](certs/spherical_code_n15_N1008.csc1) |
| 31 | 14 | 670 | `0.44291981968756017` | `0.443684150702` | `-7.643e-04` | 3 | `spherical_code_n14_N670.csc1` (archive) |
| 32 | 13 | 705 | `0.47590704050930821` | `0.476638412561` | `-7.314e-04` | 5725 | `spherical_code_n13_N705.csc1` (archive) |
| 33 | 13 | 704 | `0.47588617009799883` | `0.476615438995` | `-7.293e-04` | 1 | `spherical_code_n13_N704.csc1` (archive) |
| 34 | 16 | 884 | `0.42061121964532255` | `0.421339524720` | `-7.283e-04` | 1 | `spherical_code_n16_N884.csc1` (archive) |
| 35 | 13 | 858 | `0.48556708593631026` | `0.486271984179` | `-7.049e-04` | 120 | `spherical_code_n13_N858.csc1` (archive) |
| 36 | 21 | 647 | `0.26315247118159835` | `0.263845834329` | `-6.934e-04` | 2 | `spherical_code_n21_N647.csc1` (archive) |
| 37 | 13 | 703 | `0.47585840935467794` | `0.476545961122` | `-6.876e-04` | 1 | `spherical_code_n13_N703.csc1` (archive) |
| 38 | 16 | 875 | `0.41903483370990141` | `0.419717323924` | `-6.825e-04` | 2 | `spherical_code_n16_N875.csc1` (archive) |
| 39 | 13 | 702 | `0.47584414755851245` | `0.476514327715` | `-6.702e-04` | 2 | `spherical_code_n13_N702.csc1` (archive) |
| 40 | 21 | 646 | `0.26315498570413537` | `0.263795313456` | `-6.403e-04` | 2 | `spherical_code_n21_N646.csc1` (archive) |
| 41 | 13 | 706 | `0.4760391519384663` | `0.476672336074` | `-6.332e-04` | 1 | `spherical_code_n13_N706.csc1` (archive) |
| 42 | 13 | 701 | `0.47584367578092424` | `0.476476407008` | `-6.327e-04` | 1 | `spherical_code_n13_N701.csc1` (archive) |
| 43 | 15 | 1013 | `0.45241144273765227` | `0.453043314282` | `-6.319e-04` | 1 | [`spherical_code_n15_N1013.csc1`](certs/spherical_code_n15_N1013.csc1) |
| 44 | 13 | 700 | `0.47583229856559706` | `0.476455927551` | `-6.236e-04` | 1 | `spherical_code_n13_N700.csc1` (archive) |
| 45 | 14 | 679 | `0.445481435475718` | `0.446066582459` | `-5.851e-04` | 2 | `spherical_code_n14_N679.csc1` (archive) |
| 46 | 13 | 699 | `0.47580120850554158` | `0.476375782962` | `-5.746e-04` | 1 | `spherical_code_n13_N699.csc1` (archive) |
| 47 | 14 | 669 | `0.44270596137266516` | `0.443273869023` | `-5.679e-04` | 1 | `spherical_code_n14_N669.csc1` (archive) |
| 48 | 15 | 743 | `0.42694739343745108` | `0.427507802848` | `-5.604e-04` | 2 | `spherical_code_n15_N743.csc1` (archive) |
| 49 | 26 | 603 | `0.2309576219916816` | `0.231511089726` | `-5.535e-04` | 4 | `spherical_code_n26_N603.csc1` (archive) |
| 50 | 15 | 744 | `0.42698997489364193` | `0.427541791211` | `-5.518e-04` | 1 | `spherical_code_n15_N744.csc1` (archive) |
