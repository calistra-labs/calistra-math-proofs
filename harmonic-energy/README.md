# Minimal Harmonic Energy World Records on $S^{n-1}$ (`harmonic-energy/`)

Twenty explicit $N$-point unit-sphere configurations $x_1, \dots, x_N \in S^{n-1}$ strictly improving the best known minimal harmonic energy upper bounds in Henry Cohn's live MIT table ([`https://cohn.mit.edu/harmonic-energy/`](https://cohn.mit.edu/harmonic-energy/), snapshot fetched December 8–9, 2026; Wave-1 full table sweep, Wave-2 multi-H100 sweep with $Z_p \times Z_2^k$ / negacyclic $Z_{2p} \times Z_2^k$ Palais quotients and Naimark Complement Dual Tight-Frame optimization, and Wave-3 non-abelian Weyl/reflection/product/wreath Palais sweep across $3 \le n \le 32$), paired with **20/20 (100%) zero-trust two-sided formal lower-bound proofs** (106-bit DDI 2-point Delsarte + zero-trust global 3D Bachoc–Vallentin `Delta_3^o` certificates up through dimension $n = 32, s = 30$, with **10** high-dimensional records strictly beating 2-point Delsarte formally in 3D across 11D, 17D, 18D, 20D, 21D, and 32D, and all 10 remaining records tightened in Wave 3 via minimax cubic-Taylor collar minorants and degree $d_{\text{BV}} = 3/4/5$ CEGAR):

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
- **Wave 4 (212-Bit Quad-Double Dual SDP & Rump-QDI PSD Certification + Degree $d_{\text{BV}} = 4$ Margin Widening Across All 20 Records):** wired canonical 212-bit Quad-Double dual SDP solving (`solveStandardSdpQd`, `--lb-qd`) and 212-bit Rump-QDI outward PSD proofs (`verifyDenseSymPsdQdi` / `verifyPsdHybridQdi` via `QdSdpBridge.h`, zero hand-rolled Cholesky) plus odd-$s$ degree-14 `[0, uBody]` minorants and monotonic safe-bound CEGAR, strictly advancing **12/20** zero-trust 3D lower bounds (`cert3d=1, tamper3d=1`) — including dramatic degree-$d_{\text{BV}} = 4$ gap closures on **`(21, 64)`** (`4.3186 -> 4.457801`, **`+0.5180` / `+13.15%`** above 2-pt Delsarte, **73.4%** of full 21D gap closed), **`(20, 62)`** (`5.7346 -> 5.918852`, **`+0.6538` / `+12.42%`**, **72.3%** closed), **`(32, 80)`** (`0.1245 -> 0.135977`, **`+0.0186` / `+15.88%`** in 32D, **47.0%** closed), **`(18, 64)`** (`12.5660 -> 13.146621`, **`+0.8141`**, **61.1%** closed), **`(18, 63)`** (`12.2020 -> 12.583839`, **`+0.7865`**, **57.4%** closed), **`(18, 62)`** (`11.5018 -> 12.071807`, **`+0.7953`**, **56.9%** closed), **`(17, 60)`** (`15.3406 -> 15.849628`, **`+0.8343`**, **54.4%** closed), **`(17, 61)`** (`15.8238 -> 16.495223`, **`+0.7719`**, **48.7%** closed), **`(11, 40)`** (`48.3390 -> 48.737931`, **`+0.5860`**, **35.1%** closed), plus further tightening on `(16, 256)` (`832.0082`, **`+73.15`** over Wave 2), `(11, 62)` (`144.1347`), and `(12, 62)` (`101.8717`).
- **Wave 3 (Non-Abelian Finite-Group Palais Quotients & Minimax Cubic-Taylor / $d_{\text{BV}} = 3/4/5$ 3D Lower-Bound Tightening):** wired 35+ non-abelian, reflection/dihedral, direct-product, and wreath-product finite groups (`Q_8`, `A_4`, `S_4`, `SL(2,3)`, `GL(2,3)`, `A_5`, `SL(2,5)`, `S_5`, `PSL(2,7)`, `Hessian_216`, `2_\pm^{1+4}`, `D_m x D_k`, `Z_p x Z_q`, `S_3 wr Z_2`, `D_4 wr Z_2`) via `calistra_qldpc` + `LinAlg::symmetricEigenDecomposition` orthogonal irreps across 6 H100 squads targeting all large $N > 64$ showcase rows (`(15,112)`, `(15,128)`, `(16,256)`, `(18,88)`, `(20,120)`, `(21,77)`, `(21,336)`, `(9,96)`, `(8,72)`, `(7,78)`, `(7,148)`, `(7,182)`, `(6,126)`, `(25,66)..(32,80)`) and high-symmetry $N = 60..64$ rows — confirming all 20 sealed records hold as global champions while all other showcase rows match MIT to 11 decimal places. Simultaneously, fixing the collar minorant path (`bestCollarAnchor` minimax cubic Taylor $T_3$ + zero-cancellation pure-cubic collar construction + monotonic safe-bound CEGAR at $d_{\text{BV}} = 3/4/5$) strictly tightened **10/10** remaining 3D formal lower bounds (`PROVED_3D`, `cert3d=1, tamper3d=1`), including **`+72.61`** points on `(16, 256)` (`758.86 -> 831.47`), **`+2.72`** on `(7, 63)` (`569.15 -> 571.87`), **`+1.77`** on `(12, 62)`, **`+1.57`** on `(12, 61)`, **`+1.41`** on `(10, 64)`, **`+1.14`** on `(11, 61)`, **`+0.79`** on `(11, 62)`, **`+0.39`** on `(20, 120)` (`32.53 -> 32.93` with `237x` fewer proof leaves), **`+0.20`** on `(12, 64)`, and **`+0.07`** on `(12, 63)`.
- **Wave 2 (`Z_5 x Z_2^k` / `Z_p x Z_2^k` Palais quotients & Naimark Complement Dual Tight-Frame sweep):** added brand-new world record #20 **`(21, 64)`** (`4.645072354675` vs MIT `[4]` `4.6923257617`, `-1.01%`) and further shattered **`(20, 120)`** from our Wave-1 world record (`36.010555374959`) down to **`35.147286703722`** (`-0.8632686712` below Wave 1, **`-1.4974675399` / `-4.09%` below MIT `[18]`**). Additionally, our exact $E_8$-seeded Naimark Complement Dual Tight-Frame solver matched all seven remaining `[18]` $N = 2n+16$ diagonal entries `(25, 66)..(31, 78)` to 11 decimal places (`grad ~ 4e-33`), confirming their $E_8$-dual structure while `(32, 80)` beats it.
- Earlier Wave-1 refinements: `(12, 63)` improved upon our initial `110.523838667923` (`3ec15b243053`) by `-0.0814808017` via a 3-orbit `[48, 12, 3]` configuration, and `(16, 256)` improved upon our prior `887.221509352305` (`11d56f94ac15`) by `-1.6100693139`. All twenty records clear Henry Cohn's 10-decimal-place ceiling-rounded MIT table entries by margins of $3.68 \times 10^{-4}$ to $6.94$ ($3.7 \times 10^6\times$ to $6.9 \times 10^{10}\times$ above table rounding).

## Certified Two-Sided Lower Bounds (20/20 106-Bit DDI 2-Point & Zero-Trust Global 3D Bachoc–Vallentin)

Raw machine-verified receipt ledger: [`lower-bounds/world_records_20_two_sided_3d_proofs.txt`](lower-bounds/world_records_20_two_sided_3d_proofs.txt) (superset of `world_records_19_two_sided_3d_proofs.txt`).

Every one of the 20 sealed world-record configurations above is enclosed from **below** by two independent zero-trust formal proofs (`cert2Ddi=1, tamper=1, psdDdi=1, cert3d=1, tamper3d=1`, verified with `D = 14`, `dBV = 3` or `4`, scale-invariant $1/f(0) = 2^{s/2}$ 106-bit DD / 212-bit QD dual SDP rescaling, 212-bit Rump-QDI PSD proofs $F_k \succeq 0$, 106-bit DDI Chebyshev-to-Bernstein minorants + 4-octant per-axis $[-1,0]/[0,u_{\text{body}}]$ decomposition, globally-sound 106-bit DDI minimax cubic Taylor $T_3(x; x_0)$ collar minorants, and zero-trust 3D Bernstein tensor replay over all of $\Delta_3^\circ$). Rows marked **bold** strictly beat the 2-point Delsarte lower bound formally in 3D (**10 / 20** across 11D, 17D, 18D, 20D, 21D, and 32D, closing up to **73.4%** of the entire 2-point optimality gap at $d_{\text{BV}} = 4$):

| Dim $n$ | Points $N$ | $s$ | 106-Bit DDI 2-Pt `LB2_DDI` | **Zero-Trust 3D `PROVED_3D`** | **3D Gain vs 2-Pt** | **Best Rigorous Lower Bound** | **Rigorous Upper Bound $E_{\text{hi}}$** | 3D Leaves | 3D Cert Time |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 63 | 5 | `571.909814966588` | `571.869829422331` | `-0.039986` | `571.909814966588` | `580.205825234758` | `1,226` | `20.99 s` |
| 10 | 64 | 8 | `217.702324044441` | `217.477420867998` | `-0.224903` | `217.702324044441` | `227.447372699231` | `106` | `4.91 s` |
| **11** | **40** | **9** | `48.151923680853` | **`48.737931349464`** | **`+0.586008`** | **`48.737931349464`** | `49.823604481783` | `212` | `12.89 s` |
| 11 | 61 | 9 | `138.597557018468` | `138.573617077328` | `-0.023940` | `138.597557018468` | `143.485817880225` | `177` | `13.56 s` |
| 11 | 62 | 9 | `144.170758674965` | `144.134715421010` | `-0.036043` | `144.170758674965` | `149.508415069700` | `200` | `15.02 s` |
| 12 | 61 | 10 | `97.961968774730` | `97.882615475030` | `-0.079353` | `97.961968774730` | `102.227157576573` | `181` | `7.26 s` |
| 12 | 62 | 10 | `102.007379660397` | `101.871703727800` | `-0.135676` | `102.007379660397` | `106.250035149053` | `80` | `5.60 s` |
| 12 | 63 | 10 | `106.141212450123` | `105.778271788750` | `-0.362941` | `106.141212450123` | `110.442357866235` | `93` | `4.41 s` |
| 12 | 64 | 10 | `110.363141346364` | `110.342256659697` | `-0.020885` | `110.363141346364` | `114.856138058405` | `306` | `14.37 s` |
| 16 | 256 | 14 | `844.328813708421` | `832.008230487047` | `-12.320583` | `844.328813708421` | `885.611440038404` | `1,759` | `26.17 s` |
| **17** | **60** | **15** | `15.015343522142` | **`15.849628064296`** | **`+0.834285`** | **`15.849628064296`** | `16.548434919636` | `161` | `11.37 s` |
| **17** | **61** | **15** | `15.723365513084` | **`16.495223200982`** | **`+0.771858`** | **`16.495223200982`** | `17.307362023588` | `161` | `13.12 s` |
| **18** | **62** | **16** | `11.276483298873` | **`12.071806886845`** | **`+0.795324`** | **`12.071806886845`** | `12.673732910016` | `145` | `8.33 s` |
| **18** | **63** | **16** | `11.797305477165` | **`12.583839207439`** | **`+0.786534`** | **`12.583839207439`** | `13.166836643584` | `136` | `12.27 s` |
| **18** | **64** | **16** | `12.332480447954` | **`13.146620530906`** | **`+0.814140`** | **`13.146620530906`** | `13.664552526882` | `218` | `16.64 s` |
| **20** | **62** | **18** | `5.265063105558` | **`5.918852318813`** | **`+0.653789`** | **`5.918852318813`** | `6.169379418493` | `169` | `15.26 s` |
| 20 | 120 | 18 | `33.254271714454` | `32.925545087769` | `-0.328727` | `33.254271714454` | `35.147286703722` | `187` | `14.61 s` |
| **21** | **63** | **19** | `3.762820438166` | **`4.119847876998`** | **`+0.357027`** | **`4.119847876998`** | `4.473626260377` | `184` | `2.31 s` |
| **21** | **64** | **19** | `3.939791093676` | **`4.457801395482`** | **`+0.518010`** | **`4.457801395482`** | `4.645072354675` | `132` | `16.33 s` |
| **32** | **80** | **30** | `0.117340685709` | **`0.135977181326`** | **`+0.018637`** | **`0.135977181326`** | `0.156994815027` | `110` | `15.46 s` |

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
