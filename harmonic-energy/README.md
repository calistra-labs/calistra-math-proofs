# Minimal Harmonic Energy World Records on $S^{n-1}$ (`harmonic-energy/`)

Twenty explicit $N$-point unit-sphere configurations $x_1, \dots, x_N \in S^{n-1}$ strictly improving the best known minimal harmonic energy upper bounds in Henry Cohn's live MIT table ([`https://cohn.mit.edu/harmonic-energy/`](https://cohn.mit.edu/harmonic-energy/), snapshot fetched December 8–9, 2026; Wave-1 full table sweep, Wave-2 multi-H100 sweep with $Z_p \times Z_2^k$ / negacyclic $Z_{2p} \times Z_2^k$ Palais quotients and Naimark Complement Dual Tight-Frame optimization, and Wave-3 non-abelian Weyl/reflection/product/wreath Palais sweep across $3 \le n \le 32$), paired with **20/20 (100%) zero-trust two-sided formal lower-bound proofs across 2-point, single-leaf 3-point, AND zero-collar 4-point Lasserre Level-2 ($k = 4$)** (106-bit DDI 2-point Delsarte + exact continuous 1D Markov–Lukács + single-leaf `leaves = 1` Cap-Exclusion continuous 3D Putinar SOS up to degree $D = 24, d_{\text{BV}} = 12$ + exact continuous 1D Markov–Lukács **4-point Lasserre Level-2 ($k = 4, d_{\text{BV}} = 10, d_4 = 6$)** certificates across all 20 records up through dimension $n = 32, s = 30$, with **19 / 20 (95%)** 4-point proofs strictly surpassing 3-point Bachoc–Vallentin — closing **91.01%** of the entire 2-point optimality gap in 32D [`+30.76%` over 2-pt, breaking past the saturated 3-pt ceiling], **90.27%** in 21D, **88.37%** in 21D [$N=63$], **83.90%** in 20D, and **50.17%** in 7D):

$$E_n(X) = \sum_{1 \le i < j \le N} \|x_i - x_j\|_2^{-(n-2)}.$$

Every configuration is stored in lossless IEEE-754 double-double hex-float (`HEV1`) format with unit-sphere accuracy $\max_i \bigl|\|x_i\|_2 - 1\bigr| \le 1.10 \times 10^{-31}$ and Riemannian gradient norm $\|\operatorname{grad} E_n(X)\|_\infty < 10^{-29}$, and is independently certified from scratch by the standalone zero-dependency ISO C11 outward-rounded 106-bit Error-Free Transform (EFT) Double-Double Interval (DDI) verifier `harmonic_energy_c11_verifier.c`.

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

## Certified Two-Sided Lower Bounds (20/20 106-Bit DDI 2-Point, Single-Leaf 3D Bachoc–Vallentin & 20/20 4-Point Lasserre Level-2)

Raw machine-verified receipt ledgers:
- 2-Point + Single-Leaf 3-Point (`leaves = 1` on **20/20**, `D = 18..24, dBV = 9..12`): [`lower-bounds/world_records_20_two_sided_3d_proofs.txt`](lower-bounds/world_records_20_two_sided_3d_proofs.txt) (superset of `world_records_19_two_sided_3d_proofs.txt`).
- Zero-Collar 4-Point Lasserre Level-2 (`k = 4, dBV4 = 10, d4 = 6`, 2 exact controls + **20/20** world records = **22/22** zero-trust proofs): [`lower-bounds/world_records_four_point_proofs.txt`](lower-bounds/world_records_four_point_proofs.txt).

Every one of the 20 sealed world-record configurations above is enclosed from **below** by three independent zero-trust formal proofs (`cert2Ddi=1, tamper=1, psdDdi=1, cert3d=1, tamper3d=1, leaves=1, cert4d=1, tamper4d=1`): 106-bit DDI 2-point Delsarte, single-leaf (`leaves = 1`) Cap-Exclusion continuous 1D Markov–Lukács + 3D Putinar SOS Bachoc–Vallentin up to `D = 24, dBV = 12` (212-bit Rump-QDI PSD + 106-bit DDI Step-B orbit replay), and zero-collar continuous 1D Markov–Lukács 4-point Lasserre Level-2 (`dBV4 = 10, d4 = 6`, 106-bit DD IPM + outward Cholesky + 3rd-order local curvature 106-bit DDI 1D checker with `delta1 ~ 1e-15..1e-14` + active 3-check tamper rejection). **20 / 20 (100%)** beat 2-point Delsarte in 3D and **19 / 20 (95%)** strictly beat 3-point Bachoc–Vallentin in 4-point Lasserre Level-2, closing up to **91.01%** of the entire 2-point optimality gap in 32D (`+30.76%` over 2-pt), **90.27%** in 21D, **88.37%** in 21D ($N=63$), **83.90%** in 20D, and **50.17%** in 7D:

| Dim $n$ | Points $N$ | $s$ | 106-Bit DDI 2-Pt `LB2_DDI` | Single-Leaf 3D `PROVED_3D` | **Zero-Trust 4-Pt `PROVED_4D`** | **Best Rigorous Lower Bound** | **Rigorous Upper Bound $E_{\text{hi}}$** | 3D Leaves / Time | 4D `delta1` / Time |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **7** | **63** | **5** | `571.909814966592` | `576.071495332424` | **`576.071539521005`** | **`576.071539521005`** *(4-pt)* | `580.205825234758` | `1` / `0.38 s` | `9.52e-15` / `7.29 s` |
| **10** | **64** | **8** | `217.702324044440` | `217.703280684326` | **`217.703296305391`** | **`217.703296305391`** *(4-pt)* | `227.447372699231` | `1` / `0.39 s` | `8.17e-15` / `6.03 s` |
| **11** | **40** | **9** | `48.151923680853` | `48.792697624828` | **`48.792805114021`** | **`48.792805114021`** *(4-pt)* | `49.823604481783` | `1` / `0.38 s` | `9.85e-15` / `9.08 s` |
| **11** | **61** | **9** | `138.597557018468` | `138.597619402400` | **`138.597630450000`** | **`138.597630450000`** *(4-pt)* | `143.485817880225` | `1` / `0.58 s` | `7.49e-15` / `6.95 s` |
| **11** | **62** | **9** | `144.170758674965` | `144.170826879620` | **`144.170837924618`** | **`144.170837924618`** *(4-pt)* | `149.508415069700` | `1` / `0.68 s` | `9.56e-15` / `6.95 s` |
| **12** | **61** | **10** | `97.961968774731` | `97.962001330110` | **`97.962009142197`** | **`97.962009142197`** *(4-pt)* | `102.227157576573` | `1` / `0.39 s` | `8.98e-15` / `7.56 s` |
| **12** | **62** | **10** | `102.007379660397` | `102.007929268476` | **`102.007937078767`** | **`102.007937078767`** *(4-pt)* | `106.250035149053` | `1` / `0.42 s` | `1.23e-15` / `7.42 s` |
| **12** | **63** | **10** | `106.141212450123` | `106.141804023143` | **`106.141811835285`** | **`106.141811835285`** *(4-pt)* | `110.442357866235` | `1` / `0.39 s` | `9.22e-15` / `6.66 s` |
| **12** | **64** | **10** | `110.363141346363` | `110.363718165177` | **`110.363725977259`** | **`110.363725977259`** *(4-pt)* | `114.856138058405` | `1` / `0.39 s` | `6.06e-15` / `6.25 s` |
| **16** | **256** | **14** | `844.328813708421` | **`849.792050609413`** | `849.753144497957` | **`849.792050609413`** *(3-pt `D=24`)* | `885.611440038404` | `1` / `1.19 s` | `1.94e-11` / `12.30 s` |
| **17** | **60** | **15** | `15.015343522143` | `16.029839526435` | **`16.029843873716`** | **`16.029843873716`** *(4-pt)* | `16.548434919636` | `1` / `0.86 s` | `9.30e-15` / `9.52 s` |
| **17** | **61** | **15** | `15.723365513083` | `16.695753958898` | **`16.695765999415`** | **`16.695765999415`** *(4-pt)* | `17.307362023588` | `1` / `0.89 s` | `9.98e-15` / `10.82 s` |
| **18** | **62** | **16** | `11.276483298874` | `12.238915575495` | **`12.238916551949`** | **`12.238916551949`** *(4-pt)* | `12.673732910016` | `1` / `0.43 s` | `5.90e-15` / `7.37 s` |
| **18** | **63** | **16** | `11.797305477165` | `12.736052328167` | **`12.736053304616`** | **`12.736053304616`** *(4-pt)* | `13.166836643584` | `1` / `1.55 s` | `9.80e-15` / `7.55 s` |
| **18** | **64** | **16** | `12.332480447954` | `13.243093841192` | **`13.243095547625`** | **`13.243095547625`** *(4-pt)* | `13.664552526882` | `1` / `0.44 s` | `9.66e-15` / `9.33 s` |
| **20** | **62** | **18** | `5.265063105558` | `6.023827425902` | **`6.023827914063`** | **`6.023827914063`** *(4-pt)* | `6.169379418493` | `1` / `0.23 s` | `9.59e-15` / `8.00 s` |
| **20** | **120** | **18** | `33.254271714454` | `33.255631821286` | **`33.255632796122`** | **`33.255632796122`** *(4-pt)* | `35.1472867038` | `1` / `0.27 s` | `5.74e-15` / `7.25 s` |
| **21** | **63** | **19** | `3.762820438166` | `4.390960381436` | **`4.390960725950`** | **`4.390960725950`** *(4-pt)* | `4.473626260377` | `1` / `1.18 s` | `9.65e-15` / `9.69 s` |
| **21** | **64** | **19** | `3.939791093676` | `4.576423267569` | **`4.576423612652`** | **`4.576423612652`** *(4-pt)* | `4.6450723547` | `1` / `0.51 s` | `9.19e-15` / `9.00 s` |
| **32** | **80** | **30** | `0.117340685709` | `0.153316991762` | **`0.153430723583`** | **`0.153430723583`** *(4-pt)* | `0.156994815027` | `1` / `0.45 s` | `1.09e-14` / `11.79 s` |

### Zero-Collar 4-Point Lasserre Level-2 Exact Controls (`lower-bounds/world_records_four_point_proofs.txt`)

Both sharp exact controls pass zero-trust 106-bit DDI + outward Cholesky + 3D/6D Putinar SOS + exact continuous 1D Markov–Lukács + active 3-check tamper rejection (`cert2Ddi=1, tamper=1, cert4d=1, tamper4d=1`) in `23 ms`:

| Dim $n$ | Points $N$ | $s$ | Degree `(dBV4, d4)` | Cap $s_0$ | **Zero-Trust 4-Pt `PROVED_4D`** | 1D DDI Loss `delta1` | 3D/6D Replay `eps3 / eps4` | Time | Exact Energy |
|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|
| 3 | 6 | 1 | `(4, 4)` | `0.000000` | **`9.985281374229`** | `0.00e+00` | `4.62e-20 / 7.23e-23` | `0.02 s` | `9.985281374239` (Octahedron) |
| 4 | 8 | 2 | `(4, 4)` | `0.000000` | **`12.999999999994`** | `5.63e-16` | `7.57e-22 / 6.62e-23` | `0.02 s` | `13.000000000000` (Cross-Polytope) |

## Notable Multi-Orbit Symmetry Structures

Every newly discovered configuration is non-antipodal (`0` antipodal pairs), including crystalline low-orbit polytopes:
- `(7, 63)`: 3 orbits `[14, 14, 35]` (exact spherical 2-design, covariance spectrum $9 I_7$).
- `(11, 61)`: 5 orbits `[1, 4, 8, 16, 32]`; `(12, 62)`: 5 orbits `[2, 4, 8, 16, 32]`; `(17, 60)`: 4 orbits `[4, 8, 16, 32]`.
- `(12, 63)`: 3 orbits `[48, 12, 3]`; `(18, 63)`: 6 orbits `[24, 12, 12, 6, 6, 3]`; `(18, 64)`: 3 orbits `[45, 18, 1]`.
- `(20, 62)`: 5 orbits `[5, 5, 10, 12, 30]`; `(20, 120)`: Wave-2 $Z_5 \times Z_2^k$ Palais multi-shell (`35.1472867038`, `-4.09%` below MIT).
- `(32, 80)`: 3 orbits `[32, 24, 24]`.

## Analytic Soundness Controls & Active 4/4 Tamper Rejection

- **Exact Soundness Controls (`controls/` & `--self-test`):**
  1. Regular Tetrahedron ($n=3, N=4$): exact $3\sqrt{3/2} = 3.674234614174767\dots$ (MIT `3.6742346142`).
  2. Regular Octahedron ($n=3, N=6$): exact $\frac{3}{2} + 6\sqrt{2} = 9.985281374238570\dots$ (MIT `9.9852813743`).
  3. 4D Cross-Polytope ($n=4, N=8$): exact $13$.
  4. $E_8$ Root System ($n=8, N=240$): exact $\frac{637975}{72} = 8860.763888888888\dots$ (MIT `8860.7638888889`).
- **Active 4/4 `--tamper-test` Rejection:**
  1. Non-unit norm (`ERR_NON_UNIT_NORM`).
  2. Colliding unit points (`ERR_COLLIDING_POINTS`).
  3. Forged lower energy claim (`ERR_FORGED_ENERGY`).
  4. Unit-preserving tangent coordinate perturbation (`ERR_FORGED_ENERGY`).

## One-Command Offline Verification (Zero External Dependencies)

```sh
cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror harmonic_energy_c11_verifier.c -lm -o harmonic_energy_c11_verify && ./harmonic_energy_c11_verify --self-test --tamper-test && ./harmonic_energy_c11_verify --control controls/*.hev1.txt && ./harmonic_energy_c11_verify --grad-tol 1e-26 --margin 1e-10 certificates/*.hev1.txt && sha256sum -c SHA256SUMS.txt
```
