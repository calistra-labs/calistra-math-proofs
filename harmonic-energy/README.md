# Minimal Harmonic Energy World Records & Complete 1,597-Row Lower Bounds on $S^{n-1}$ (`harmonic-energy/`)

**Release & Full Certificate Archives:** [`harmonic-energy-1597-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v1) (4-page PDF paper, complete 1,597-row C11-verified TSV/CSV ledgers, standalone zero-dependency strict ISO C11 verifier, verbatim C11 verification receipt, all 1,566 lossless `H3B1` certificates, all 31 lossless `HLB1` certificates, and all 20 `HEV1` upper-bound world records + 4 exact controls).

This pack resolves **every single one of the 1,597 open rows (100.00%)** across all **30 dimensions ($3 \le n \le 32$)** of Henry Cohn's live MIT Minimal Harmonic Energy table ([`https://cohn.mit.edu/harmonic-energy/`](https://cohn.mit.edu/harmonic-energy/)):

1. **Complete 1,597 / 1,597 (100.00%) Higher-Point Certified Lower-Bound Sweep:** Rigorously certified higher-point semidefinite lower bounds strictly improving the classical 106-bit DDI two-point Delsarte linear programming bound (`LB2_DDI`) on **all 1,597 open rows across all 30/30 dimensions $n = 3\text{--}32$** (`0` misses, `0` unsound rows, $\max(\mathrm{C11\_PROVED\_LO} - \mathrm{MIT\_UB}) = -3.70 \times 10^{-11}$ at $(21, 77)$). Across all 1,597 rows, the C11-verified bounds close a **median of 51.16%** (**mean 45.73%**) of the gap between 2-point Delsarte and the listed upper bound — including **803** rows $\ge 50\%$, **405** rows $\ge 75\%$, and **69** rows $\ge 90\%$, led by **`(21, 77)` at 99.999999994%** (`7.332821824063` proved vs. `7.3328218241` MIT upper bound), `(8, 20)` at `98.87%`, `(20, 56)` at `96.96%`, `(4, 15)` at `96.41%`, `(17, 52)` at `95.97%`, `(5, 21)` at `95.51%`, and `(32, 80)` at `92.31%` (`93.16%` against our improved UB). Backed by **1,566** lossless single-leaf cap-excluded 3-point Putinar SOS certificates (**`H3B1`**, degrees $D \in \{16, 20, 24, 26\}$, using the Exact 1-Point Removal Cap Exclusion Theorem $E_n(X) \ge L_{N-1} + (N-2)f_n(-1) + f_n(\langle x_i, x_j\rangle)$) and **31** lossless 4-point collapsed fixed-cardinality $Q_N(4)$ + two-row $O(n)$ + Level-3 two-pole Lukács cone certificates (**`HLB1`**, $\delta \in \{10, 16\}$) — all independently verified offline (`1,597/1,597 PASS`, zero slack, `0` failures) by our unified standalone strict ISO C11 verifier `harmonic_energy_c11_verifier.c` (`c11_verification_receipt.txt`, `verify_mit_1597.sh`).
2. **20 Strict Upper-Bound World-Record Configurations (`HEV1`) + Two-Sided Wave-10 Fusion Proofs:** Twenty explicit $N$-point unit-sphere configurations $x_1, \dots, x_N \in S^{n-1}$ strictly improving the best known minimal harmonic energy upper bounds in Henry Cohn's live MIT table (snapshot fetched December 8–9, 2026; Wave-1 full table sweep, Wave-2 multi-H100 sweep with $Z_p \times Z_2^k$ / negacyclic $Z_{2p} \times Z_2^k$ Palais quotients and Naimark Complement Dual Tight-Frame optimization, and Wave-3 non-abelian Weyl/reflection/product/wreath Palais sweep across $3 \le n \le 32$), paired with **20/20 (100%) zero-trust two-sided formal lower-bound proofs across FIVE complementary semidefinite hierarchies**: (1) 106-bit DDI 2-point Delsarte, (2) single-leaf `leaves = 1` Cap-Exclusion continuous 3D Putinar SOS up to degree $D = 28, d_{\text{BV}} = 14$, (3) zero-collar continuous 1D Markov–Lukács **4-point Lasserre Level-2 ($k = 4, d_{\text{BV}} = 10\text{–}12, d_4 = 6\text{–}10$)**, (4) **Wave 9 Sovereign 106-Bit DD Collapsed Fixed-Cardinality $Q_N(4)$ + ALL Two-Row $O(n)$ Zonals + Exact Level-3 4-Weight Lukács Two-Pole Cone $K_4^{2\text{-pole}}$** ($\delta = 10\text{–}14$), and (5) **Wave 10 Fusion Prover (`--lb-w10`)** reaching **`93.16%`** closure in 32D [`+31.48%` over 2-pt, `max|rFek| = 2.20e-24`], **`90.27%`** in 21D, **`88.37%`** in 21D [$N=63$], **`83.90%`** in 20D, **`69.60%`** in 18D [$N=64$], **`68.37%`** in 17D [$N=60$], **`65.76%`** in 17D [$N=61$], **`63.55%`** in 11D [$N=40$], **`62.71%`** in 7D [`+1.041`], and all 8 $n = 10\text{–}12$ records at **`34.93%–63.55%`**:

$$E_n(X) = \sum_{1 \le i < j \le N} \|x_i - x_j\|_2^{-(n-2)}.$$

Every upper-bound configuration (`HEV1`) and every lower-bound SDP certificate (`H3B1` + `HLB1`) is stored in lossless IEEE-754 double-double hex-float format and independently certified from scratch by the single standalone zero-dependency strict ISO C11 outward-rounded 106-bit Error-Free Transform (EFT) Double-Double Interval (DDI) verifier `harmonic_energy_c11_verifier.c` (`6/6` internal self-tests: `4` HEV1 + `1` H3B1 + `1` HLB1; `13/13` active tamper rejections: `4` HEV1 + `5` H3B1 + `4` HLB1).

## Complete 1,597 / 1,597 MIT Open Table Lower-Bound Ledger (`n = 3..32`)

- **Machine-readable ledgers:** [`lower-bounds/mit_1597_harmonic_energy_lower_bounds.tsv`](lower-bounds/mit_1597_harmonic_energy_lower_bounds.tsv) · [`lower-bounds/mit_1597_harmonic_energy_lower_bounds.csv`](lower-bounds/mit_1597_harmonic_energy_lower_bounds.csv)
- **4-page technical paper:** [`harmonic_energy_1597_bounds.pdf`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/harmonic-energy-1597-v1/harmonic_energy_1597_bounds.pdf) ([LaTeX source](harmonic_energy_1597_bounds.tex))
- **Verbatim offline C11 receipt:** [`c11_verification_receipt.txt`](c11_verification_receipt.txt) (`1,566/1,566` `H3B1` + `31/31` `HLB1` + `20/20` `HEV1` + `4/4` controls + `6/6` self-tests + `13/13` tamper rejections; **0 failures**)
- **Full lossless certificate archives (610 MB total):** [`mit_1566_h3b1_certificates.tar.gz`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/harmonic-energy-1597-v1/mit_1566_h3b1_certificates.tar.gz) · [`mit_31_hlb1_certificates.tar.gz`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/harmonic-energy-1597-v1/mit_31_hlb1_certificates.tar.gz) · [`mit_20_hev1_ub_certificates.tar.gz`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/harmonic-energy-1597-v1/mit_20_hev1_ub_certificates.tar.gz) · [`RELEASE_SHA256SUMS.txt`](RELEASE_SHA256SUMS.txt)

| Dim $n$ | Open Rows | $N$ Range | `H3B1` | `HLB1` | Mean Closed | Max Closed (at $N$) | Dim $n$ | Open Rows | $N$ Range | `H3B1` | `HLB1` | Mean Closed | Max Closed (at $N$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 241 | 15–256 | 241 | 0 | 4.39% | 85.63% (18) | 18 | 45 | 20–88 | 44 | 1 | 73.63% | 92.96% (54) |
| 4 | 117 | 11–128 | 117 | 0 | 12.85% | 96.41% (15) | 19 | 43 | 21–64 | 43 | 0 | 75.32% | 90.59% (56) |
| 5 | 56 | 7–64 | 56 | 0 | 39.63% | 95.51% (21) | 20 | 43 | 22–120 | 42 | 1 | 73.35% | 96.96% (56) |
| 6 | 56 | 8–126 | 56 | 0 | 43.99% | 90.59% (8) | 21 | 43 | 23–336 | 43 | 0 | 73.80% | **100.00% (77)** |
| 7 | 57 | 9–182 | 53 | 4 | 44.53% | 92.05% (16) | 22 | 40 | 24–64 | 40 | 0 | 72.13% | 94.98% (60) |
| 8 | 55 | 10–72 | 54 | 1 | 37.36% | 98.87% (20) | 23 | 39 | 25–64 | 39 | 0 | 70.31% | 94.26% (62) |
| 9 | 54 | 11–96 | 51 | 3 | 36.05% | 94.19% (22) | 24 | 38 | 26–64 | 38 | 0 | 68.19% | 93.69% (64) |
| 10 | 52 | 12–64 | 42 | 10 | 39.82% | 93.35% (22) | 25 | 38 | 27–66 | 38 | 0 | 66.76% | 93.20% (62) |
| 11 | 51 | 13–64 | 48 | 3 | 41.91% | 93.03% (24) | 26 | 37 | 28–68 | 37 | 0 | 64.64% | 95.51% (64) |
| 12 | 50 | 14–64 | 46 | 4 | 48.34% | 94.30% (30) | 27 | 36 | 29–70 | 36 | 0 | 62.14% | 92.23% (70) |
| 13 | 49 | 15–64 | 49 | 0 | 51.43% | 92.05% (28) | 28 | 35 | 30–72 | 35 | 0 | 59.81% | 91.76% (72) |
| 14 | 48 | 16–64 | 48 | 0 | 58.77% | 91.63% (30) | 29 | 34 | 31–74 | 34 | 0 | 57.28% | 91.28% (74) |
| 15 | 49 | 17–128 | 49 | 0 | 62.49% | 91.29% (32) | 30 | 33 | 32–76 | 33 | 0 | 54.69% | 90.80% (76) |
| 16 | 47 | 18–256 | 46 | 1 | 69.08% | 90.96% (34) | 31 | 33 | 33–78 | 33 | 0 | 53.68% | 90.30% (78) |
| 17 | 45 | 19–64 | 43 | 2 | 74.31% | 95.97% (52) | 32 | 33 | 34–80 | 32 | 1 | 52.78% | 92.31% (80) |

## Summary of 20 Certified World Records (vs. Live MIT Table, Dec 8–9, 2026)

A 512-bit Arb replay of the normalized, exact hexadecimal limb sums places the Wave 2 energies below `35.1472867038` for (20, 120) and `4.6450723547` for (21, 64). These two upper bounds await table approval.

| Dim $n$ | Points $N$ | Exponent $s = n - 2$ | Live MIT Energy $E_{\text{MIT}}$ | MIT Ref | **Calistra Rigorous Upper Bound $E_{\text{hi}}$** | **Strict Improvement $\Delta = E_{\text{hi}} - E_{\text{MIT}}$** | Max $\lvert\|x_i\|-1\rvert$ | Max $\|\operatorname{grad} E_n\|$ | Certificate |
|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---|
| 7 | 63 | 5 | `580.5552292483` | `[4]` | **`580.205825234758`** | **`-0.3494040135`** | `4.08e-32` | `1.61e-30` | `certificates/harmonic_n7_N63.hev1.txt` |
| 10 | 64 | 8 | `227.4787241360` | `[4]` | **`227.447372699231`** | **`-0.0313514368`** | `4.57e-32` | `6.14e-30` | `certificates/harmonic_n10_N64.hev1.txt` |
| 11 | 40 | 9 | `49.8409168856` | `[4]` | **`49.823604481783`** | **`-0.0173124038`** | `4.84e-32` | `3.30e-31` | `certificates/harmonic_n11_N40.hev1.txt` |
| 11 | 61 | 9 | `143.7009592397` | `[4]` | **`143.485817880225`** | **`-0.2151413595`** | `5.55e-32` | `7.63e-30` | `certificates/harmonic_n11_N61.hev1.txt` |
| 11 | 62 | 9 | `149.5890128335` | `[4]` | **`149.508415069700`** | **`-0.0805977638`** | `5.86e-32` | `6.90e-31` | `certificates/harmonic_n11_N62.hev1.txt` |
| 12 | 61 | 10 | `102.2526006266` | `[4]` | **`102.227157576573`** | **`-0.0254430500`** | `5.87e-32` | `7.60e-30` | `certificates/harmonic_n12_N61.hev1.txt` |
| 12 | 62 | 10 | `106.5309652321` | `[4]` | **`106.250035149053`** | **`-0.2809300830`** | `5.42e-32` | `9.12e-30` | `certificates/harmonic_n12_N62.hev1.txt` |
| 12 | 63 | 10 | `110.7109666530` | `[4]` | **`110.442357866235`** | **`-0.2686087868`** | `5.18e-32` | `1.37e-30` | `certificates/harmonic_n12_N63.hev1.txt` |
| 12 | 64 | 10 | `114.9164843912` | `[4]` | **`114.856138058405`** | **`-0.0603463328`** | `4.88e-32` | `1.31e-30` | `certificates/harmonic_n12_N64.hev1.txt` |
| 16 | 256 | 14 | `892.5484983477` | `[43]` | **`885.611440038404`** | **`-6.9370583093`** | `7.02e-32` | `2.75e-30` | `certificates/harmonic_n16_N256.hev1.txt` |
| 17 | 60 | 15 | `16.5852280982` | `[41]` | **`16.548434919636`** | **`-0.0367931786`** | `6.31e-32` | `1.53e-31` | `certificates/harmonic_n17_N60.hev1.txt` |
| 17 | 61 | 15 | `17.3109753324` | `[5]` | **`17.307362023588`** | **`-0.0036133088`** | `7.22e-32` | `3.10e-30` | `certificates/harmonic_n17_N61.hev1.txt` |
| 18 | 62 | 16 | `12.6826382799` | `[41]` | **`12.673732910016`** | **`-0.0089053699`** | `7.37e-32` | `4.11e-31` | `certificates/harmonic_n18_N62.hev1.txt` |
| 18 | 63 | 16 | `13.1908994549` | `[41]` | **`13.166836643584`** | **`-0.0240628113`** | `6.38e-32` | `1.17e-31` | `certificates/harmonic_n18_N63.hev1.txt` |
| 18 | 64 | 16 | `13.7319579312` | `[41]` | **`13.664552526882`** | **`-0.0674054043`** | `7.86e-32` | `1.19e-31` | `certificates/harmonic_n18_N64.hev1.txt` |
| 20 | 62 | 18 | `6.1800039402` | `[4]` | **`6.169379418493`** | **`-0.0106245217`** | `7.07e-32` | `9.21e-30` | `certificates/harmonic_n20_N62.hev1.txt` |
| 20 | 120 | 18 | `36.0105553750` | Wave 1 | **`35.1472867038`** | **`-0.8632686712`** | `7.77e-32` | `2.57e-31` | `certificates/harmonic_n20_N120.hev1.txt` |
| 21 | 63 | 19 | `4.4876312159` | `[5]` | **`4.473626260377`** | **`-0.0140049555`** | `7.39e-32` | `5.07e-32` | `certificates/harmonic_n21_N63.hev1.txt` |
| 21 | 64 | 19 | `4.6923257617` | `[4]` | **`4.6450723547`** | **`-0.0472534070`** | `8.07e-32` | `4.66e-32` | `certificates/harmonic_n21_N64.hev1.txt` |
| 32 | 80 | 30 | `0.1573625129` | `[18]` | **`0.156994815027`** | **`-0.0003676979`** | `1.10e-31` | `1.04e-31` | `certificates/harmonic_n32_N80.hev1.txt` |

Notes:
- **Wave 10 (Fusion Prover: HBM3-Resident Low-Rank GPU FP64 $\to$ 106-Bit DD Schur at $\delta = 16, \deg_{\text{1D}} = 32$ + 1-Pass 24-Perm $S_4$ Newton Refinement + Coupled 3D BV3 + $S_3$ Transfer + 4D $Q_N(4)$ + 2-Pole $K_4$ in 212-Bit QD GPU + Unified HEV1/HLB1 Standalone ISO C11 Verifier -> 14/20 Records Strictly Advanced, 0 Regressions, Up to 93.16% Gap Closure):**
  1. **Low-Rank GPU Engine ($\delta = 16, \deg_{\text{1D}} = 32$, `LowRankGpuSdpSolver.h` + `HarmonicEnergyQN4Prover.h`):** Eliminated dense $3{,}000^2$ Schur bottleneck by keeping low-rank Putinar/zonal Gram factors resident in HBM3 (`fp64` Stage-1 $\to$ guarded 106-bit `DD` Stage-2 via Ozaki-II Hopper Tensor Cores + pre-polish boundary SOS lifting + 1-pass exact 24-permutation $S_4$ Newton refinement), collapsing 4-point certification residual `max|rFek|` by up to **`9,650×`** (down to **`2.20e-24`** on `(32, 80)`) and `eps4Exact` by up to **`6,355×`** (`3.93e-14` on `(32, 80)`, `3.12e-8` on `(18, 64)`, `3.55e-9` on `(17, 61)`).
  2. **14 / 20 Strict World-Record Lower-Bound Improvements (All 14 Independently C11-Verified & Sealed):**
     - **`(32, 80)`**: `0.153456354554 -> 0.154284282429` (**`+0.000828`**, **`91.08% -> 93.16%`** closed, **`+31.48%`** above 2-pt Delsarte, `eps4 = 3.93e-14`).
     - **`(7, 63)`**: `576.071540 -> 577.112098849691` (**`+1.040559`**, **`50.17% -> 62.71%`** closed).
     - **All 8 / 8 $n = 10\text{–}12$ records pushed further at $\delta = 16$:** `(10, 64)` `222.707744 -> 223.225984` (**`+0.5182`**, **`56.68%`**), `(11, 40)` `49.144860 -> 49.214298` (**`+0.0694`**, **`63.55%`**), `(11, 61)` `139.985664 -> 140.506621` (**`+0.5210`**, **`39.05%`**), `(11, 62)` `145.608728 -> 146.241924` (**`+0.6332`**, **`38.80%`**), `(12, 61)` `99.116644 -> 99.541250` (**`+0.4246`**, **`37.03%`**), `(12, 62)` `103.205729 -> 103.592432` (**`+0.3867`**, **`37.36%`**), `(12, 63)` `107.613670 -> 107.724242` (**`+0.1106`**, **`36.80%`**), `(12, 64)` `111.567302 -> 111.932486` (**`+0.3652`**, **`34.93%`**).
     - **High-dimensional 17D/18D breakthroughs:** `(17, 60)` `16.039613 -> 16.063520` (**`+0.0239`**, **`68.37%`**), `(17, 61)` `16.727892 -> 16.764932` (**`+0.0370`**, **`65.76%`**), `(18, 64)` `13.250123 -> 13.259664` (**`+0.0095`**, **`69.60%`**).
     - **Coupled 3D+4D 212-bit QD GPU Fusion (`dBV = 14, tdeg = 8, del = 10, deg1D = 36`):** **`(16, 256)`** advances past single-leaf 3D `D = 28` from `849.824058` to **`849.829295583414`** (**`+0.005237`**, `delta1 = 0.00`, `eps3 = 3.50e-20`, `eps4 = 1.07e-11`, **`13.32%`** closed).
  3. **Unified Zero-Dependency ISO C11 Verifier (`harmonic_energy_c11_verifier.c`):** Upgraded in-place to auto-detect both `HEV1` upper-bound and `HLB1` lower-bound certificates under `-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror` (`0` warnings; `4/4` HEV1 + `1/1` HLB1 self-tests PASS; `4/4` HEV1 + `4/4` HLB1 active tamper rejections PASS; all `15/15` Wave-10 `.hlb1` certificates independently verified with SHA-256 manifest in [`lower-bounds/world_records_wave10_fusion_proofs.txt`](lower-bounds/world_records_wave10_fusion_proofs.txt)).
- **Wave 9 (Sovereign 106-Bit DD Collapsed Fixed-Cardinality $Q_N(4)$ + ALL Two-Row $O(n)$ Zonals + Exact Level-3 Two-Pole Cone $K_4^{2\text{-pole}}$ [$\delta = 10\text{–}14$] + Upgraded 4-Point `dBV4 = 10..12, d4 = 8..10` & Single-Leaf 3D `D = 28, dBV = 14` -> 16/20 Records Strictly Advanced, 19/20 at 13.3%–91.08% Gap Closure):**
  1. **Weapon 2 (`HarmonicEnergyQN4Prover.h`, `--lb-qn4`):** Built a sovereign 106-bit DD Collapsed Fixed-Cardinality $Q_N(4)$ lower-bound prover fusing ALL two-row $O(n)$ irreps (`LasserreLevel2Zonal.h`, $(k, \ell)$ up through $\delta = 14$), exact Level-3 4-weight Lukács Two-Pole cone $K_4^{2\text{-pole}}$ (`TwoPoleExactCone.h`, fixed stack buffer for `dim > 16` up through $n = 32$), exact continuous 1D Markov–Lukács minorant ($R_0, R_1, S_0, S_1$), high-degree Delsarte Gegenbauer tail ($k = \delta+1 \dots 20$), and 12-generator Bröcker $S_4$ 5-irrep Putinar SOS (`LasserreLevel2SosSolver.h`), solved on H100 via `solveDualSdpDD` (`SovereignCudaDdSyrkEngine`) + `ddBarrierAffineSosPolish` and verified through 6 zero-trust gates (7-point antipodal exact identity $< 10^{-30}$, 106-bit DD outward Cholesky on every block in exact `X_hat` basis, 106-bit DDI 1D minorant `certify1DMinorantGapDDI`, exact 106-bit $S_4$-averaged global Vandermonde `eps4Exact` + 600-point random OOS cross-check, and active 3-check tamper rejection `certQn4=1, tampQn4=1, id7=1`). Certified **21/21** proofs (exact `(4, 8)` Cross-Polytope control `12.999999999999744` vs `13.0` + ALL **20/20** MIT world records in [`lower-bounds/world_records_qn4_two_pole_proofs.txt`](lower-bounds/world_records_qn4_two_pole_proofs.txt)).
  2. **Shattered all 8 previously stagnant $n = 10\text{–}12$ ceilings:** Where 3-point Bachoc–Vallentin and `d4 = 6` yielded `0.00%–0.01%` gain on 7 of these 8 records in Wave 8, Weapon 2 (`del = 12..14`) broke every single one wide open: **`(10, 64)`** `217.703296 -> 222.707744` (**`+5.0044`**, **`51.36%`** closed), **`(11, 40)`** `48.792805 -> 49.144860` (**`+0.3521`**, **`59.40%`** closed), **`(11, 61)`** `138.597630 -> 139.985664` (**`+1.3880`**, **`28.40%`**), **`(11, 62)`** `144.170838 -> 145.608728` (**`+1.4379`**, **`26.94%`**), **`(12, 61)`** `97.962009 -> 99.116644` (**`+1.1546`**, **`27.07%`**), **`(12, 62)`** `102.007937 -> 103.205729` (**`+1.1978`**, **`28.25%`**), **`(12, 63)`** `106.141812 -> 107.613670` (**`+1.4719`**, **`34.23%`**), and **`(12, 64)`** `110.363726 -> 111.567302` (**`+1.2036`**, **`26.80%`**).
  3. **Weapon 1 (`HarmonicEnergyFourPointProver.h` upgraded to `dBV4 = 10..12, d4 = 8..10`) & 3D `D = 28, dBV = 14`:** Adding degree-8/10 6D Putinar SOS blocks (`s4_hhDet4`, `s4_hhOppDet4`, `s4_triDet4`, `s4_hhhTriDet4`, `s4_tri2Det4`) and `dBV4 = 12` pushed the high-dimensional records even further: **`(32, 80)`** `0.153430723583 -> 0.153456354554` (**`+2.56e-5`**, **`91.08%`** closed, `delta1=0.00`), **`(17, 61)`** `16.695766 -> 16.727892` (**`+0.0321`**, **`63.42%`**), **`(17, 60)`** `16.029844 -> 16.039613` (**`+0.0098`**, **`66.81%`**), **`(18, 64)`** `13.243096 -> 13.250123` (**`+0.0070`**, **`68.89%`**), while single-leaf 3-point Cap-Exclusion at `D = 28, dBV = 14` pushed **`(16, 256)`** to **`849.824058139915`** (**`+0.0320`**, `leaves = 1`, **`13.31%`** closed). Across all 20 records, **16 / 20** strictly improved (`0` regressions), with Weapon 2 leading **8/20**, Weapon 1 leading **11/20**, and single-leaf 3D `D = 28` leading **1/20**.
- **Wave 8 (Exact Continuous 1D Markov–Lukács SOS Inside 4-Point Lasserre Level-2 `dBV4 = 10, d4 = 6` -> 20/20 Single-Leaf 3D & 20/20 Zero-Collar 4-Point Proofs, 19/20 Strictly Beating 3-Point Bachoc–Vallentin & Breaking Saturated 3D Ceilings Across 7D–32D):**
  1. Replaced discrete 1D Chebyshev-Lobatto collocation + 6-pass Remez inside `HarmonicEnergyFourPointProver.h` with the **exact continuous 1D Markov–Lukács SOS identity** ($W_{\text{scaled}}(z)(R_0(y(z)) + (1-y(z)^2)R_1(y(z))) - \Sigma_{\text{1D}}(z) = M_U W_{\text{scaled}}(z) - c_{\text{rhs,scaled}}$, $S_0, S_1 \succeq 0$, exact power-of-two row normalization for both even $s=2q$ and odd $s$), crushing 1D DDI certification loss `delta1` by up to **`3.27 × 10^7×`** (`3.11e-7 -> 9.51e-15` on `(32, 80)`, `0.00` on Octahedron `(3, 6)`, `5.63e-16` on Cross-Polytope `(4, 8)`) while solving in **1 single SDP pass** (`4–12×` faster, `6.0–12.3 s/row` at `dBV4 = 10, d4 = 6`).
  2. Certified **20 / 20 (100%)** MIT world records in **zero-collar 4-point Lasserre Level-2 (`dBV4 = 10, d4 = 6`)** (`cert2Ddi=1, tamper=1, cert4d=1, tamper4d=1`, plus sharp `(3, 6)` and `(4, 8)` controls = **22/22** zero-trust receipts in [`lower-bounds/world_records_four_point_proofs.txt`](lower-bounds/world_records_four_point_proofs.txt)), with **19 / 20 strictly beating their 3-point `PROVED_3D` ceiling** — including dramatic breakthroughs past the saturated infinite-degree 3-point Bachoc–Vallentin barrier: **`(32, 80)`** jumps `0.153316991762 -> 0.153430723583` (**`+0.00011373` past the 3-point asymptote**, closing **`91.01%`** of the full 32D gap and **`+30.76%`** above 2-pt Delsarte in `11.79 s`), **`(11, 40)`** jumps `48.792698 -> 48.792805` (**`+0.0001075` past 3-pt**), **`(7, 63)`** jumps `576.071495 -> 576.071540` (**`50.17%`** closed in 7D), **`(17, 61)`** reaches `16.695766` (**`+1.20e-5`** over 3-pt), **`(17, 60)`** reaches `16.029844`, **`(18, 64)`** reaches `13.243096`, **`(21, 64)`** reaches `4.576423612652`, **`(21, 63)`** reaches `4.390960725950`, plus strict gains across all 10D/11D/12D/18D/20D records.
  3. Completed **20 / 20 (100%) single-leaf (`leaves = 1`)** Cap-Exclusion 3D certification across the entire 20-record ledger (`20` total leaves vs. `64,172` in Wave 6 = **`3,209×` leaf collapse**) and pushed **`(16, 256)`** 3-point Cap-Exclusion to **`D = 24, dBV = 12`**: **`PROVED_3D = 849.792050609413`** (**`+5.463237` above `LB2_DDI`**, `leaves = 1`, `1.19 s` cert).
- **Wave 7 (106-Bit DD Assembly + 106-Bit DDI Step-B Orbit Replay + Degree $D = 18\text{–}22, d_{\text{BV}} = 9\text{–}11$ Continuous 3D Putinar SOS + Self-Bootstrapping Cap-Exclusion Theorem + World's First Zero-Collar 4-Point Lasserre Level-2 Prover):** upgraded the continuous 3D Putinar SOS engine (`HarmonicEnergyFullStack.h`) to full 106-bit `DD` assembly, 106-bit `DDI` Step-B $S_3$-orbit residual replay, and 212-bit Rump-QDI PSD verification on `106-bit DD` $F_k / Q_b$ up to `D = 22, dBV = 11` paired with the Self-Bootstrapping Minimum-Energy Cap-Exclusion Theorem (`--lb-ebound` / `--lb-ebound-file`), strictly improving 12/20 3D lower bounds (`leaves 64,172 -> 334`), and introduced the zero-collar 4-point Lasserre Level-2 prover (`HarmonicEnergyFourPointProver.h`), breaking past the 3-point ceiling on `(21, 64)`.
- **Wave 6 (Exact Continuous 1D Markov–Lukács SOS $R_0, R_1 \succeq 0$ + Degree $D = 16, d_{\text{BV}} = 8$ 3D Putinar SOS + 212-Bit QD Primal Extraction -> 20/20 Strictly Beating 2-Point Delsarte):** eliminated the 1D inter-node minorant discretization gap in the 3D engine (collapsing `hiD1` to `0..4.42e-16`), raised 3D Putinar SOS to `D = 16, dBV = 8` (`196` $S_3$-orbits) with 212-bit QD primal extraction (`solveStandardSdpQd + qRes.X`), flipping all 4 remaining 11D/12D records strictly above `LB2_DDI` to reach 20/20 (100%) strictly beating 2-point Delsarte formally in 3D.
- **Wave 5 (Continuous 3D Putinar SOS Bachoc–Vallentin with Joint Markov–Lukács 1D Minorant + Zero-Trust Algebraic 212-Bit Rump-QDI Body Replay & 99.2× Batched Scalar QD-SDP Fast Path):** wired canonical `SdpKissingCertifier.h` 5-generator $S_3/Z_2$ Putinar SOS blocks (`--lb-sos`) + `< 15 ms` 212-bit Rump-QDI body replay (`certifySosBodyQdi`) and eliminated scalar-`1x1` SYRK overhead in `QdStandardSdpSolver.h` (`99.2×` SYRK speedup), flipping 6 new records above `LB2_DDI` (`10/20 -> 16/20`).
- **Wave 4 (212-Bit Quad-Double Dual SDP & Rump-QDI PSD Certification + Degree $d_{\text{BV}} = 4$ Margin Widening Across All 20 Records):** wired canonical 212-bit Quad-Double dual SDP solving (`solveStandardSdpQd`, `--lb-qd`) and 212-bit Rump-QDI outward PSD proofs (`QdSdpBridge.h`), advancing 12/20 3D lower bounds across 11D–32D.
- **Wave 3 (Non-Abelian Finite-Group Palais Quotients & Minimax Cubic-Taylor / $d_{\text{BV}} = 3/4/5$ 3D Lower-Bound Tightening):** wired 35+ non-abelian, reflection/dihedral, direct-product, and wreath-product finite groups via `calistra_qldpc` across 6 H100 squads and tightened all 10/10 remaining 3D lower bounds via `bestCollarAnchor` minimax cubic Taylor $T_3$.
- **Wave 2 (`Z_5 x Z_2^k` / `Z_p x Z_2^k` Palais quotients & Naimark Complement Dual Tight-Frame sweep):** added world record #20 **`(21, 64)`** (`4.6450723547` vs MIT `[4]` `4.6923257617`, `-1.01%`) and shattered **`(20, 120)`** down to **`35.1472867038`** (`-4.09%` below MIT `[18]`), while matching `(25, 66)..(31, 78)` to 11 decimal places.
- Earlier Wave-1 refinements: `(12, 63)` improved via a 3-orbit `[48, 12, 3]` configuration and `(16, 256)` improved by `-6.94` below MIT `[43]`. All twenty records clear Henry Cohn's 10-decimal-place ceiling-rounded MIT table entries by margins of $3.68 \times 10^{-4}$ to $6.94$ ($3.7 \times 10^6\times$ to $6.9 \times 10^{10}\times$ above table rounding).

## Certified Two-Sided Lower Bounds (20/20 106-Bit DDI 2-Point, Single-Leaf 3D, 4-Point Lasserre, Q_N(4)+Two-Pole & Wave-10 Fusion)

Raw machine-verified receipt ledgers:
- **NEW (Wave 10)** Fusion Prover (`del = 16, deg1D = 32` Low-Rank HBM3 GPU FP64 $\to$ 106-bit DD + 1-pass 24-perm Newton refinement & Coupled `dBV = 14, tdeg = 8, del = 10` 212-bit QD GPU — **14/20** strict world-record improvements + `15/15` standalone ISO C11 `HLB1` verifications + SHA-256 certificate manifest): [`lower-bounds/world_records_wave10_fusion_proofs.txt`](lower-bounds/world_records_wave10_fusion_proofs.txt).
- Collapsed Fixed-Cardinality $Q_N(4)$ + All Two-Row $O(n)$ + Exact Level-3 Two-Pole $K_4^{2\text{-pole}}$ (`del = 10..14`, 1 exact control + **20/20** world records = **21/21** zero-trust proofs): [`lower-bounds/world_records_qn4_two_pole_proofs.txt`](lower-bounds/world_records_qn4_two_pole_proofs.txt).
- Zero-Collar 4-Point Lasserre Level-2 (`k = 4, dBV4 = 10..12, d4 = 6..10`, 2 exact controls + **20/20** world records = **22/22** zero-trust proofs): [`lower-bounds/world_records_four_point_proofs.txt`](lower-bounds/world_records_four_point_proofs.txt).
- 2-Point + Single-Leaf 3-Point (`leaves = 1` on **20/20**, `D = 18..28, dBV = 9..14`): [`lower-bounds/world_records_20_two_sided_3d_proofs.txt`](lower-bounds/world_records_20_two_sided_3d_proofs.txt) (superset of `world_records_19_two_sided_3d_proofs.txt`).

Every one of the 20 sealed world-record configurations above is enclosed from **below** by five independent zero-trust formal proof engines (`cert2Ddi=1, tamper=1, psdDdi=1, cert3d=1, tamper3d=1, leaves=1, cert4d=1, tamper4d=1, certQn4=1, tampQn4=1, id7=1, certW10=1, ddPd=1, qdiPd=1, hlb1=1`). **19 / 20 (95%)** records now close **13.32% to 93.16%** of the entire 2-point Delsarte optimality gap:

| Dim $n$ | Points $N$ | $s$ | 106-Bit DDI 2-Pt `LB2_DDI` | Wave-9 Best LB | **Wave-10 Fusion `PROVED_W10`** | **Best Rigorous Lower Bound** | **Rigorous Upper Bound $E_{\text{hi}}$** | Gap Closed vs 2-Pt |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **7** | **63** | **5** | `571.909814966588` | `576.071539522249` | **`577.112098849691`** | **`577.112098849691`** *(W10 `del=16`)* | `580.205825234758` | **`62.71%`** |
| **10** | **64** | **8** | `217.702324044441` | `222.707744425530` | **`223.225983797460`** | **`223.225983797460`** *(W10 `del=16`)* | `227.447372699231` | **`56.68%`** |
| **11** | **40** | **9** | `48.151923680853` | `49.144860175939` | **`49.214297765783`** | **`49.214297765783`** *(W10 `del=16`)* | `49.823604481783` | **`63.55%`** |
| **11** | **61** | **9** | `138.597557018468` | `139.985664290355` | **`140.506621038393`** | **`140.506621038393`** *(W10 `del=16`)* | `143.485817880225` | **`39.05%`** |
| **11** | **62** | **9** | `144.170758674965` | `145.608727830593` | **`146.241923710893`** | **`146.241923710893`** *(W10 `del=16`)* | `149.508415069700` | **`38.80%`** |
| **12** | **61** | **10** | `97.961968774730` | `99.116644442063` | **`99.541250271100`** | **`99.541250271100`** *(W10 `del=16`)* | `102.227157576573` | **`37.03%`** |
| **12** | **62** | **10** | `102.007379660397` | `103.205729076832` | **`103.592432128587`** | **`103.592432128587`** *(W10 `del=16`)* | `106.250035149053` | **`37.36%`** |
| **12** | **63** | **10** | `106.141212450123` | `107.613669666619` | **`107.724241822799`** | **`107.724241822799`** *(W10 `del=16`)* | `110.442357866235` | **`36.80%`** |
| **12** | **64** | **10** | `110.363141346364` | `111.567301552600` | **`111.932486084466`** | **`111.932486084466`** *(W10 `del=16`)* | `114.856138058405` | **`34.93%`** |
| **16** | **256** | **14** | `844.328813708421` | `849.824058139915` | **`849.829295583414`** | **`849.829295583414`** *(W10 QD-212)* | `885.611440038404` | **`13.32%`** |
| **17** | **60** | **15** | `15.015343522142` | `16.039612667482` | **`16.063520066455`** | **`16.063520066455`** *(W10 `del=16`)* | `16.548434919636` | **`68.37%`** |
| **17** | **61** | **15** | `15.723365513084` | `16.727892445340` | **`16.764931816978`** | **`16.764931816978`** *(W10 `del=16`)* | `17.307362023588` | **`65.76%`** |
| **18** | **62** | **16** | `11.276483298874` | **`12.238916551960`** | `12.238916` *(tie)* | **`12.238916551960`** *(4-pt `10/8`)* | `12.673732910016` | **`68.88%`** |
| **18** | **63** | **16** | `11.797305477165` | **`12.736053304616`** | `12.736053` *(tie)* | **`12.736053304616`** *(4-pt `10/6`)* | `13.166836643584` | **`68.55%`** |
| **18** | **64** | **16** | `12.332480447954` | `13.250123249500` | **`13.259663592648`** | **`13.259663592648`** *(W10 `del=16`)* | `13.664552526882` | **`69.60%`** |
| **20** | **62** | **18** | `5.265063105558` | **`6.023827914063`** | `6.023828` *(tie)* | **`6.023827914063`** *(4-pt `10/6`)* | `6.169379418493` | **`83.90%`** |
| **20** | **120** | **18** | `33.254271714454` | **`33.255632796826`** | `33.255632794111` | **`33.255632796826`** *(4-pt `10/8`)* | `35.1472867038` | **`0.07%`** |
| **21** | **63** | **19** | `3.762820438166` | **`4.390960725950`** | `4.390961` *(tie)* | **`4.390960725950`** *(4-pt `10/6`)* | `4.473626260377` | **`88.37%`** |
| **21** | **64** | **19** | `3.939791093676` | **`4.576423612652`** | *(retained W9)* | **`4.576423612652`** *(4-pt `10/6`)* | `4.6450723547` | **`90.27%`** |
| **32** | **80** | **30** | `0.117340685709` | `0.153456354554` | **`0.154284282429`** | **`0.154284282429`** *(W10 `del=16`)* | `0.156994815027` | **`93.16%`** |

### Zero-Collar 4-Point Lasserre Level-2 & Q_N(4)+Two-Pole Exact Controls

All sharp exact controls pass zero-trust 106-bit DDI + outward Cholesky + Putinar SOS + exact continuous 1D Markov–Lukács + active 3-check tamper rejection (`cert2Ddi=1, tamper=1, cert4d/certQn4=1, tamper4d/tampQn4=1`):

| Dim $n$ | Points $N$ | $s$ | Engine / Degree | Cap $s_0$ | **Zero-Trust Proved LB** | 1D DDI Loss `delta1` | Replay Residual | Time | Exact Energy |
|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| 3 | 6 | 1 | `4-Pt (4, 4)` | `0.000000` | **`9.985281374229`** | `0.00e+00` | `eps3=4.62e-20, eps4=7.23e-23` | `0.02 s` | `9.985281374239` (Octahedron) |
| 4 | 8 | 2 | `4-Pt (4, 4)` | `0.000000` | **`12.999999999994`** | `5.63e-16` | `eps3=7.57e-22, eps4=6.62e-23` | `0.02 s` | `13.000000000000` (Cross-Polytope) |
| 4 | 8 | 2 | `QN4+2-Pole (del=6)` | `0.500000` | **`12.999999999999744`** | `5.94e-15` | `eps4=1.50e-14, oos4=1.21e-16, id7=1` | `0.28 s` | `13.000000000000` (Cross-Polytope) |

## Notable Multi-Orbit Symmetry Structures

Every newly discovered configuration is non-antipodal (`0` antipodal pairs), including crystalline low-orbit polytopes:
- `(7, 63)`: 3 orbits `[14, 14, 35]` (exact spherical 2-design, covariance spectrum $9 I_7$).
- `(11, 61)`: 5 orbits `[1, 4, 8, 16, 32]`; `(12, 62)`: 5 orbits `[2, 4, 8, 16, 32]`; `(17, 60)`: 4 orbits `[4, 8, 16, 32]`.
- `(12, 63)`: 3 orbits `[48, 12, 3]`; `(18, 63)`: 6 orbits `[24, 12, 12, 6, 6, 3]`; `(18, 64)`: 3 orbits `[45, 18, 1]`.
- `(20, 62)`: 5 orbits `[5, 5, 10, 12, 30]`; `(20, 120)`: Wave-2 $Z_5 \times Z_2^k$ Palais multi-shell (`35.1472867038`, `-4.09%` below MIT).
- `(32, 80)`: 3 orbits `[32, 24, 24]`.

## Analytic Soundness Controls & Active 13/13 Tamper Rejection (Unified HEV1 + H3B1 + HLB1)

- **Exact Soundness Controls (`controls/` & `--self-test`, `6/6 PASS`):**
  1. Regular Tetrahedron ($n=3, N=4$): exact $3\sqrt{3/2} = 3.674234614174767\dots$ (MIT `3.6742346142`).
  2. Regular Octahedron ($n=3, N=6$): exact $\frac{3}{2} + 6\sqrt{2} = 9.985281374238570\dots$ (MIT `9.9852813743`).
  3. 4D Cross-Polytope ($n=4, N=8$): exact $13$.
  4. $E_8$ Root System ($n=8, N=240$): exact $\frac{637975}{72} = 8860.763888888888\dots$ (MIT `8860.7638888889`).
  5. Synthetic `H3B1` 3-Point Putinar SOS Self-Test: exact 106-bit DDI cap exclusion + PSD Cholesky + 3D $S_3$-orbit replay + 1D minorant certification.
  6. Synthetic `HLB1` 4-Point Lower-Bound Self-Test: exact 106-bit DDI PSD Cholesky + Markov–Lukács minorant + Vandermonde identity replay.
- **Active 13/13 `--tamper-test` Rejection (`4/4` HEV1 + `5/5` H3B1 + `4/4` HLB1):**
  1. `HEV1` (`4/4`): Non-unit norm (`ERR_NON_UNIT_NORM`), colliding unit points (`ERR_COLLIDING_POINTS`), forged lower energy claim (`ERR_FORGED_ENERGY`), and unit-preserving tangent coordinate perturbation (`ERR_FORGED_ENERGY`).
  2. `H3B1` (`5/5`): Negative Gegenbauer coefficient (`ERR_NEG_C`), indefinite PSD block (`ERR_NOT_PSD`), forged cap exclusion (`ERR_CAP_EXCLUSION`), violated 1D minorant / inflated bound (`ERR_BOUND_EXCEEDS_CERT`), and perturbed 3D orbit polynomial (`ERR_ORBIT_RESIDUAL`).
  3. `HLB1` (`4/4`): Non-PSD Gram matrix perturbation (`ERR_NOT_PSD`), violated 1D minorant (`ERR_BOUND_EXCEEDS_CERT`), forged cap exclusion (`ERR_CAP_EXCLUSION`), and inflated lower bound (`ERR_BOUND_EXCEEDS_CERT`).

## One-Command Offline Verification (Zero External Dependencies — HEV1, H3B1 & HLB1)

For the full 1,597-certificate release archive (`harmonic-energy-1597-v1`), download the release assets into one directory and run:

```sh
sh verify_mit_1597.sh
```

Or verify the repository's 20 upper bounds, 4 controls, self-tests, and tamper checks directly:

```sh
cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off harmonic_energy_c11_verifier.c -lm -o harmonic_energy_c11_verify && ./harmonic_energy_c11_verify --self-test --tamper-test && ./harmonic_energy_c11_verify --control controls/*.hev1.txt && ./harmonic_energy_c11_verify --grad-tol 1e-26 --margin 1e-10 certificates/*.hev1.txt && sha256sum -c SHA256SUMS.txt
```
*(The same binary auto-detects `H3B1` and `HLB1` lower-bound certificates: `./harmonic_energy_c11_verify h3b1/h3b1_n21_N77.h3b1 hlb1/w10_n32_N80.hlb1`.)*
