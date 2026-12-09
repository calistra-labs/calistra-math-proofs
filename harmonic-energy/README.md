# Minimal Harmonic Energy World Records on $S^{n-1}$ (`harmonic-energy/`)

Twenty explicit $N$-point unit-sphere configurations $x_1, \dots, x_N \in S^{n-1}$ strictly improving the best known minimal harmonic energy upper bounds in Henry Cohn's live MIT table ([`https://cohn.mit.edu/harmonic-energy/`](https://cohn.mit.edu/harmonic-energy/), snapshot fetched December 8–9, 2026; Wave-1 full table sweep, Wave-2 multi-H100 sweep with $Z_p \times Z_2^k$ / negacyclic $Z_{2p} \times Z_2^k$ Palais quotients and Naimark Complement Dual Tight-Frame optimization, and Wave-3 non-abelian Weyl/reflection/product/wreath Palais sweep across $3 \le n \le 32$), paired with **20/20 (100%) zero-trust two-sided formal lower-bound proofs** (106-bit DDI 2-point Delsarte + zero-trust continuous 3D Putinar SOS Bachoc–Vallentin `Delta_3^o` certificates up through dimension $n = 32, s = 30$ and degree $d_{\text{BV}} = 6/7$, with **16 / 20** records strictly beating 2-point Delsarte formally in 3D across 7D, 10D, 11D, 12D, 16D, 17D, 18D, 20D, 21D, and 32D, closing up to **90.1%** of the entire 2-point optimality gap in 21D and **90.0%** in 32D):

$$E_n(X) = \sum_{1 \le i < j \le N} \|x_i - x_j\|_2^{-(n-2)}.$$

Every configuration is stored in lossless IEEE-754 double-double hex-float (`HEV1`) format with unit-sphere accuracy $\max_i \bigl|\|x_i\|_2 - 1\bigr| \le 1.10 \times 10^{-31}$ and Riemannian gradient norm $\|\operatorname{grad} E_n(X)\|_\infty < 10^{-29}$, and is independently certified from scratch by the standalone zero-dependency ISO C11 outward-rounded 106-bit Error-Free Transform (EFT) Double-Double Interval (DDI) verifier `harmonic_energy_c11_verifier.c`.

## Summary of 20 Certified World Records (vs. Live MIT Table, Dec 8–9, 2026)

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
| 20 | 120 | 18 | `36.6447542436` | `[18]` | **`35.147286703722`** | **`-1.4974675399`** | `7.77e-32` | `2.57e-31` | `certificates/harmonic_n20_N120.hev1.txt` |
| 21 | 63 | 19 | `4.4876312159` | `[5]` | **`4.473626260377`** | **`-0.0140049555`** | `7.39e-32` | `5.07e-32` | `certificates/harmonic_n21_N63.hev1.txt` |
| 21 | 64 | 19 | `4.6923257617` | `[4]` | **`4.645072354675`** | **`-0.0472534070`** | `8.07e-32` | `4.66e-32` | `certificates/harmonic_n21_N64.hev1.txt` |
| 32 | 80 | 30 | `0.1573625129` | `[18]` | **`0.156994815027`** | **`-0.0003676979`** | `1.10e-31` | `1.04e-31` | `certificates/harmonic_n32_N80.hev1.txt` |

Notes:
- **Wave 5 (Continuous 3D Putinar SOS Bachoc–Vallentin with Joint Markov–Lukács 1D Minorant + Zero-Trust Algebraic 212-Bit Rump-QDI Body Replay & 99.2× Batched Scalar QD-SDP Fast Path):** eliminated the 3D discretization gap completely by wiring canonical `SdpKissingCertifier.h` 5-generator $S_3/Z_2$ Putinar SOS blocks (`--lb-sos`) jointly with a Markov–Lukács univariate minorant $p(x) \le f(x)$ on $[-1, u_0]$ and an algebraic `< 15 ms` 212-bit Rump-QDI + 106-bit DDI body certifier (`certifySosBodyQdi`) — unlocking Bachoc–Vallentin degree **`dBV = 6` and `dBV = 7`** inside the exact same 147-orbit Schur complement (`~0.3–5 s` certification, up to **`102×`** faster 3D proof on `(32, 80)`). Simultaneously eliminated the scalar-`1x1` SYRK bottleneck in `QdStandardSdpSolver.h` (**`99.2×`** SYRK speedup, **`8.04×`–`9.34×`** end-to-end 212-bit QD SDP speedup). Strictly improved **20 / 20 (100%)** zero-trust 3D lower bounds (`cert2Ddi=1, tamper=1, psdDdi=1, cert3d=1, tamper3d=1`), flipping **6 brand-new records** strictly above 2-point Delsarte (`10/20 -> 16/20`): **`(16, 256)`** (`832.008 -> 849.336982`, **`+17.33`** jump, **`+5.008`** strictly above `LB2_DDI`), **`(7, 63)`** (`571.870 -> 575.110286`, **`+3.240`** jump, **`+3.200`** above `LB2_DDI`, **38.6%** closed), **`(20, 120)`** (`32.926 -> 33.255410`), **`(10, 64)`** (`217.477 -> 217.702603`), **`(12, 62)`** (`101.872 -> 102.007641`), and **`(12, 64)`** (`110.342 -> 110.363413`) — while pushing high-dimensional optimality gap closures to **`(21, 64)`** **`90.1%`** (`4.575168`, `+0.6354`), **`(32, 80)`** **`90.0%`** (`0.153030`, **`+30.41%`** over `LB2_DDI` in 32D, 38 leaves in 1.00 s), **`(21, 63)`** **`88.1%`** (`4.388767`, `+0.6259`), **`(20, 62)`** **`83.9%`** (`6.023689`, `+0.7586`), **`(18, 62)`** **`68.8%`** (`12.237540`), **`(18, 63)`** **`68.5%`** (`12.735200`), **`(18, 64)`** **`66.5%`** (`13.218048`), **`(17, 60)`** **`66.1%`** (`16.029283`, `+1.0139`), **`(17, 61)`** **`61.3%`** (`16.694304`), and **`(11, 40)`** **`38.3%`** (`48.791962`).
- **Wave 4 (212-Bit Quad-Double Dual SDP & Rump-QDI PSD Certification + Degree $d_{\text{BV}} = 4$ Margin Widening Across All 20 Records):** wired canonical 212-bit Quad-Double dual SDP solving (`solveStandardSdpQd`, `--lb-qd`) and 212-bit Rump-QDI outward PSD proofs (`verifyDenseSymPsdQdi` / `verifyPsdHybridQdi` via `QdSdpBridge.h`, zero hand-rolled Cholesky) plus odd-$s$ degree-14 `[0, uBody]` minorants and monotonic safe-bound CEGAR, strictly advancing **12/20** zero-trust 3D lower bounds (`cert3d=1, tamper3d=1`) — including dramatic degree-$d_{\text{BV}} = 4$ gap closures on **`(21, 64)`** (`4.3186 -> 4.457801`, **`+0.5180` / `+13.15%`** above 2-pt Delsarte, **73.4%** of full 21D gap closed), **`(20, 62)`** (`5.7346 -> 5.918852`, **`+0.6538` / `+12.42%`**, **72.3%** closed), **`(32, 80)`** (`0.1245 -> 0.135977`, **`+0.0186` / `+15.88%`** in 32D, **47.0%** closed), **`(18, 64)`** (`12.5660 -> 13.146621`, **`+0.8141`**, **61.1%** closed), **`(18, 63)`** (`12.2020 -> 12.583839`, **`+0.7865`**, **57.4%** closed), **`(18, 62)`** (`11.5018 -> 12.071807`, **`+0.7953`**, **56.9%** closed), **`(17, 60)`** (`15.3406 -> 15.849628`, **`+0.8343`**, **54.4%** closed), **`(17, 61)`** (`15.8238 -> 16.495223`, **`+0.7719`**, **48.7%** closed), **`(11, 40)`** (`48.3390 -> 48.737931`, **`+0.5860`**, **35.1%** closed), plus further tightening on `(16, 256)` (`832.0082`, **`+73.15`** over Wave 2), `(11, 62)` (`144.1347`), and `(12, 62)` (`101.8717`).
- **Wave 3 (Non-Abelian Finite-Group Palais Quotients & Minimax Cubic-Taylor / $d_{\text{BV}} = 3/4/5$ 3D Lower-Bound Tightening):** wired 35+ non-abelian, reflection/dihedral, direct-product, and wreath-product finite groups (`Q_8`, `A_4`, `S_4`, `SL(2,3)`, `GL(2,3)`, `A_5`, `SL(2,5)`, `S_5`, `PSL(2,7)`, `Hessian_216`, `2_\pm^{1+4}`, `D_m x D_k`, `Z_p x Z_q`, `S_3 wr Z_2`, `D_4 wr Z_2`) via `calistra_qldpc` + `LinAlg::symmetricEigenDecomposition` orthogonal irreps across 6 H100 squads targeting all large $N > 64$ showcase rows (`(15,112)`, `(15,128)`, `(16,256)`, `(18,88)`, `(20,120)`, `(21,77)`, `(21,336)`, `(9,96)`, `(8,72)`, `(7,78)`, `(7,148)`, `(7,182)`, `(6,126)`, `(25,66)..(32,80)`) and high-symmetry $N = 60..64$ rows — confirming all 20 sealed records hold as global champions while all other showcase rows match MIT to 11 decimal places. Simultaneously, fixing the collar minorant path (`bestCollarAnchor` minimax cubic Taylor $T_3$ + zero-cancellation pure-cubic collar construction + monotonic safe-bound CEGAR at $d_{\text{BV}} = 3/4/5$) strictly tightened **10/10** remaining 3D formal lower bounds (`PROVED_3D`, `cert3d=1, tamper3d=1`), including **`+72.61`** points on `(16, 256)` (`758.86 -> 831.47`), **`+2.72`** on `(7, 63)` (`569.15 -> 571.87`), **`+1.77`** on `(12, 62)`, **`+1.57`** on `(12, 61)`, **`+1.41`** on `(10, 64)`, **`+1.14`** on `(11, 61)`, **`+0.79`** on `(11, 62)`, **`+0.39`** on `(20, 120)` (`32.53 -> 32.93` with `237x` fewer proof leaves), **`+0.20`** on `(12, 64)`, and **`+0.07`** on `(12, 63)`.
- **Wave 2 (`Z_5 x Z_2^k` / `Z_p x Z_2^k` Palais quotients & Naimark Complement Dual Tight-Frame sweep):** added brand-new world record #20 **`(21, 64)`** (`4.645072354675` vs MIT `[4]` `4.6923257617`, `-1.01%`) and further shattered **`(20, 120)`** from our Wave-1 world record (`36.010555374959`) down to **`35.147286703722`** (`-0.8632686712` below Wave 1, **`-1.4974675399` / `-4.09%` below MIT `[18]`**). Additionally, our exact $E_8$-seeded Naimark Complement Dual Tight-Frame solver matched all seven remaining `[18]` $N = 2n+16$ diagonal entries `(25, 66)..(31, 78)` to 11 decimal places (`grad ~ 4e-33`), confirming their $E_8$-dual structure while `(32, 80)` beats it.
- Earlier Wave-1 refinements: `(12, 63)` improved upon our initial `110.523838667923` (`3ec15b243053`) by `-0.0814808017` via a 3-orbit `[48, 12, 3]` configuration, and `(16, 256)` improved upon our prior `887.221509352305` (`11d56f94ac15`) by `-1.6100693139`. All twenty records clear Henry Cohn's 10-decimal-place ceiling-rounded MIT table entries by margins of $3.68 \times 10^{-4}$ to $6.94$ ($3.7 \times 10^6\times$ to $6.9 \times 10^{10}\times$ above table rounding).

## Certified Two-Sided Lower Bounds (20/20 106-Bit DDI 2-Point & Zero-Trust Global 3D Bachoc–Vallentin)

Raw machine-verified receipt ledger: [`lower-bounds/world_records_20_two_sided_3d_proofs.txt`](lower-bounds/world_records_20_two_sided_3d_proofs.txt) (superset of `world_records_19_two_sided_3d_proofs.txt`).

Every one of the 20 sealed world-record configurations above is enclosed from **below** by two independent zero-trust formal proofs (`cert2Ddi=1, tamper=1, psdDdi=1, cert3d=1, tamper3d=1`, verified with `D = 14`, continuous 3D Putinar SOS at `dBV = 5/6/7`, scale-invariant $1/f(0) = 2^{s/2}$ 106-bit DD SDP rescaling, 212-bit Rump-QDI PSD proofs on all $F_k \succeq 0$ and Putinar SOS Gram blocks $Q_b \succeq 0$, `FE_UPWARD` outward-interval 3D $S_3$-orbit residual replay + 106-bit DDI global 1D minorant certification on $[-1, u_0]$, globally-sound 106-bit DDI minimax cubic Taylor $T_3(x; x_0)$ collar certification on $[u_0, u_{\text{cut}}]$, and analytical singular-cap certification on $[u_{\text{cut}}, 1)$). Rows marked **bold** strictly beat the 2-point Delsarte lower bound formally in 3D (**16 / 20** across 7D, 10D, 11D, 12D, 16D, 17D, 18D, 20D, 21D, and 32D, closing up to **90.1%** of the entire 2-point optimality gap in 21D and **90.0%** in 32D):

| Dim $n$ | Points $N$ | $s$ | 106-Bit DDI 2-Pt `LB2_DDI` | **Zero-Trust 3D `PROVED_3D`** | **3D Gain vs 2-Pt** | **Best Rigorous Lower Bound** | **Rigorous Upper Bound $E_{\text{hi}}$** | 3D Leaves | 3D Cert Time |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **7** | **63** | **5** | `571.909814966588` | **`575.110285659131`** | **`+3.200471`** | **`575.110285659131`** | `580.205825234758` | `109` | `10.96 s` |
| **10** | **64** | **8** | `217.702324044441` | **`217.702603436220`** | **`+0.000279`** | **`217.702603436220`** | `227.447372699231` | `131` | `1.28 s` |
| **11** | **40** | **9** | `48.151923680853` | **`48.791962188334`** | **`+0.640038`** | **`48.791962188334`** | `49.823604481783` | `139` | `0.77 s` |
| 11 | 61 | 9 | `138.597557018468` | `138.597399272561` | `-0.000158` | `138.597557018468` | `143.485817880225` | `77` | `0.38 s` |
| 11 | 62 | 9 | `144.170758674965` | `144.170513876698` | `-0.000245` | `144.170758674965` | `149.508415069700` | `104` | `0.79 s` |
| 12 | 61 | 10 | `97.961968774730` | `97.961455756458` | `-0.000513` | `97.961968774730` | `102.227157576573` | `76` | `0.79 s` |
| **12** | **62** | **10** | `102.007379660397` | **`102.007640971080`** | **`+0.000261`** | **`102.007640971080`** | `106.250035149053` | `321` | `3.12 s` |
| 12 | 63 | 10 | `106.141212450123` | `106.140968363741` | `-0.000244` | `106.141212450123` | `110.442357866235` | `55` | `0.55 s` |
| **12** | **64** | **10** | `110.363141346364` | **`110.363412954218`** | **`+0.000272`** | **`110.363412954218`** | `114.856138058405` | `104` | `2.45 s` |
| **16** | **256** | **14** | `844.328813708421` | **`849.336982458685`** | **`+5.008169`** | **`849.336982458685`** | `885.611440038404` | `81` | `5.25 s` |
| **17** | **60** | **15** | `15.015343522142` | **`16.029282874207`** | **`+1.013939`** | **`16.029282874207`** | `16.548434919636` | `155` | `4.26 s` |
| **17** | **61** | **15** | `15.723365513084` | **`16.694303899713`** | **`+0.970938`** | **`16.694303899713`** | `17.307362023588` | `88` | `1.00 s` |
| **18** | **62** | **16** | `11.276483298873` | **`12.237540116728`** | **`+0.961057`** | **`12.237540116728`** | `12.673732910016` | `89` | `0.56 s` |
| **18** | **63** | **16** | `11.797305477165` | **`12.735199767204`** | **`+0.937894`** | **`12.735199767204`** | `13.166836643584` | `186` | `10.24 s` |
| **18** | **64** | **16** | `12.332480447954` | **`13.218047963718`** | **`+0.885567`** | **`13.218047963718`** | `13.664552526882` | `28` | `0.34 s` |
| **20** | **62** | **18** | `5.265063105558` | **`6.023689341743`** | **`+0.758626`** | **`6.023689341743`** | `6.169379418493` | `134` | `0.97 s` |
| **20** | **120** | **18** | `33.254271714454` | **`33.255410081437`** | **`+0.001138`** | **`33.255410081437`** | `35.147286703722` | `62` | `0.46 s` |
| **21** | **63** | **19** | `3.762820438166` | **`4.388766766327`** | **`+0.625946`** | **`4.388766766327`** | `4.473626260377` | `120` | `5.83 s` |
| **21** | **64** | **19** | `3.939791093676` | **`4.575168449146`** | **`+0.635377`** | **`4.575168449146`** | `4.645072354675` | `53` | `1.18 s` |
| **32** | **80** | **30** | `0.117340685709` | **`0.153029646124`** | **`+0.035689`** | **`0.153029646124`** | `0.156994815027` | `38` | `1.00 s` |

## Notable Multi-Orbit Symmetry Structures

Every newly discovered configuration is non-antipodal (`0` antipodal pairs), including crystalline low-orbit polytopes:
- `(7, 63)`: 3 orbits `[14, 14, 35]` (exact spherical 2-design, covariance spectrum $9 I_7$).
- `(11, 61)`: 5 orbits `[1, 4, 8, 16, 32]`; `(12, 62)`: 5 orbits `[2, 4, 8, 16, 32]`; `(17, 60)`: 4 orbits `[4, 8, 16, 32]`.
- `(12, 63)`: 3 orbits `[48, 12, 3]`; `(18, 63)`: 6 orbits `[24, 12, 12, 6, 6, 3]`; `(18, 64)`: 3 orbits `[45, 18, 1]`.
- `(20, 62)`: 5 orbits `[5, 5, 10, 12, 30]`; `(20, 120)`: Wave-2 $Z_5 \times Z_2^k$ Palais multi-shell (`35.147286703722`, `-4.09%` below MIT).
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
