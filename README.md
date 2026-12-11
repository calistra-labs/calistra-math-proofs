# Calistra Labs — Independently Verified Mathematical Proof Certificates

Standalone, zero-dependency strict ISO C11 (`-std=c11 -pedantic-errors -Wall -Wextra -Werror`) proof certificates across **six live Henry Cohn MIT / `spherical-codes.org` geometry tables** — **Kissing Numbers** (23 of 34 open upper-bound dims in $d=14\text{--}48$ + 4 constructive lower-bound records in $d=29, 35, 43, 45$), **Sphere Packing Density** (37 of 39 open dims + $E_8$/Leech controls), **Spherical Codes** (3,671 certified records across all 30 dims $n=3\text{--}32$), **Minimal Harmonic Energy** (**1,597/1,597 (100.00%)** open MIT table rows strictly beating 2-point Delsarte across all 30 dims $n=3\text{--}32$, **62 exact global optimality closures (`>= 99.99%`)** — all `28/28` `N = n + 2` bipyramids, all `28/28` `N = 2n - 1` configurations, `4` higher orthogonal direct sums, `(8, 20) = 2627/100`, and `(21, 77)` Steiner design — mean `50.57%` / median `53.21%` gap closure, all offline C11-verified + 20 UB world records; Release `harmonic-energy-1597-v2`, superseding `harmonic-energy-1597-v1`), **Grassmannian Codes** (1,322 submitted entries incl. 17 lower-bound records, 4 exact simplex closures, 13 dual-rank closures, 411 listed upper-bound improvements, and 881/881 blank-bound certifications), and **Stealth Radii** (20 unconditional Matérn-II + Turán certificates across 19 of 20 non-exact dims below Leech $\Lambda_{24}$ + 44 restricted-scope positive-bispectrum/lattice bounds) — alongside **44 certified Brouwer constant-weight code upper bounds** (`-1,139` codewords across $d = 6\text{--}14$, `constant-weight-codes/`) and an inviscid 1D gCLM study (`inviscid-gclm-blowup/`).

External peer review is pending. Every verifier checks its certificates from raw mathematical coefficients or coordinates without relying on any external solver, multiprecision library, or internal codebase.

[December 9 certificate review, corrected table values, and replay instructions](certificate-review/README.md)

## At-a-Glance Index (All Certified Proof Packs)

| Proof Pack | Target Table | Certified Headline | Standalone C11 Verifier |
|---|---|---|---|
| [`kissing-upper-bounds/`](kissing-upper-bounds/) | [MIT Kissing Numbers](https://cohn.mit.edu/kissing-numbers/) (UB) | **23/34** open dims improved in $d=14\text{--}48$ (Waves 1–3, `-247,108` vs. Dec 8) | `verify_bv3.c`, `wave2/verify_bv3_v2.c`, `wave3/verify_bv3_v3.c` |
| [`kissing-lower-bounds/`](kissing-lower-bounds/) | [MIT Kissing Numbers](https://cohn.mit.edu/kissing-numbers/) (LB) | **4** new constructive records: $d=29$ (`+26`), $d=35$ (`+1`), $d=43$ (`+2`), $d=45$ (`+353`) | `kissing_lb_c11_verify.c` (`20/20` tamper rejection) |
| [`sphere-packing-upper-bounds/`](sphere-packing-upper-bounds/) | [MIT Sphere Packing](https://cohn.mit.edu/sphere-packing/) (UB) | **37/39** open dims improved ($d=10\text{--}15, 17\text{--}23, 25\text{--}48$, incl. $d=10$ $m_r=2$) + $E_8$/Leech | `verify_sp3.c`, `verify_sp3_v2.c` (`6/6` tamper rejection) |
| [`spherical-codes/`](spherical-codes/) | [`spherical-codes.org`](https://spherical-codes.org/) | **3,671** strict records across all 30 dims $n=3\text{--}32$, $N \le 1024$ (`100%` 15,461-row sweep; [Release `spherical-codes-3671-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/spherical-codes-3671-v2)) | `spherical_code_c11_verifier.c` (`3,671/3,671`, `4/4` tamper) |
| [`harmonic-energy/`](harmonic-energy/) | [MIT Harmonic Energy](https://cohn.mit.edu/harmonic-energy/) | **1,597/1,597 (100%)** open MIT lower bounds across all 30 dims $n=3\text{--}32$: **62 exact optimality closures** (`28/28` `N=n+2`, `28/28` `N=2n-1`, `(8,20)`, `(21,77)`, +4 direct sums), mean `50.57%` / median `53.21%` closed + **20** UB world records ([Release `harmonic-energy-1597-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v2)) | `harmonic_energy_c11_verifier.c` (unified `HEV1`+`H3B1`+`H4B1`+`HLB1`, `1,597/1,597`, `7/7` self-tests, `18/18` tamper) |
| [`grassmannian-codes/`](grassmannian-codes/) | [MIT Grassmannian Codes](https://cohn.mit.edu/grassmannian/) | **1,322** submitted entries: **17** LB records (**4** exact simplex closures), **13** dual-rank closures, **411** listed UB beats, **881/881** blank bounds (**33** 11-block 3-pt SDP beats on $\mathrm{Gr}(2,4)$) | `verify_grassmannian.c` + `verify_grassmannian_kant.c` |
| [`stealth-radii/`](stealth-radii/) | [MIT Stealth Radii](https://cohn.mit.edu/stealth/) | **20** unconditional Matérn-II + Turán bounds across **19/20** non-exact dims below $\Lambda_{24}$ ($d=3\text{--}7, 9\text{--}22$) + **44** restricted-scope positive-bispectrum/lattice bounds ($d=3\text{--}48$) | `stealth_c11_verifier.c` (`verify_stealth.sh`, `6/6` tamper) |
| [`constant-weight-codes/`](constant-weight-codes/) | [Brouwer `Andw.html`](https://aeb.win.tue.nl/codes/Andw.html) | **44** strict world records across $d = 6\text{--}14$ (**-1,139** codewords; 39 direct 212-bit QDI SDP + 5 chained Johnson; [Release `constant-weight-codes-44-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/constant-weight-codes-44-v1)) | `classical_codes_c11_verifier.c` (`verify_cw44.sh`, `4/4` + `3/3` tamper) + `verify_cw.c` |
| [`ramsey-lower-bounds/`](ramsey-lower-bounds/) | Classical Ramsey numbers | **22 constructive lower bounds**, including R(4,4,6) ≥ 207 and R(6,15) ≥ 403. Independent record-priority review is pending. [Version 1.1](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/ramsey-lower-bounds-22-v1.1) | [Standalone C11 verifier](ramsey-lower-bounds/supplement/verification/verify_ramsey_standalone.c) |
| [`inviscid-gclm-blowup/`](inviscid-gclm-blowup/) | Inviscid 1D gCLM PDE | 12-digit enclosure $a_c \in (0.689066533700, 0.689066533702)$ + 492-patch continuous branch | `verify_cblw1.c` |

---

## Results

1. **Kissing-Number Upper Bounds — Wave 1 (`kissing-upper-bounds/`)** —
   Sixteen exact lossless dyadic Bachoc–Vallentin 3-point SDP certificates
   (`bv3_exact_certificate_v1`, Theorem 4.2 of Bachoc & Vallentin, *J. Amer. Math. Soc.*
   21, 2008) covering $d = 12\text{--}23,\, 25\text{--}27,\, 29$ (`d_BV = 22..26`). Against Henry Cohn’s December 8, 2026 MIT table (which already incorporated our Dec 6 commit `ffaa8b06804a964c54fee3acef3be049177bd57b` for $d = 15\text{--}18$), thirteen dimensions were strictly lowered (`d = 14, 16..23, 25..27, 29`, combined new reduction of **4,977**; cumulative **5,002** across 14 dimensions vs. the pre-Dec 6 baseline). [MIT table](https://cohn.mit.edu/kissing-numbers/) · [Cai et al. certificates](https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/tree/521f79881183fc4852e0b096de0bebd6321d596d) · [Hashimoto certificates](https://doi.org/10.5281/zenodo.24815979)
2. **Kissing-Number Upper Bounds — Wave 2 & Wave 3 (`kissing-upper-bounds/wave2/`, `kissing-upper-bounds/wave3/`)** —
   Nine Wave 2 exact dyadic Bachoc–Vallentin 3-point SDP certificates (`d_BV = 26` for $d = 15$, `d_BV = 24` for $d = 27, 29, 30, 32..36$; combined **-87,199**) plus three Wave 3 exact dyadic certificates (`d_BV = 24` for $d = 28, 31, 38$; combined **-154,932**: `tau(28) <= 749,409`, `tau(31) <= 2,211,182`, `tau(38) <= 26,346,940`), bringing total strict kissing-number improvements across Waves 1–3 to **23 of 34 open dimensions** (`67.6%`) in $d = 14\text{--}48$. All Wave 2 and Wave 3 certificates independently pass `kissing-upper-bounds/wave2/verify_bv3_v2.c` (`e1 = 0`, 6/6 tamper rejection), and all Wave 3 certificates additionally pass the upgraded 384-bit `FixIv` pre-split verifier `kissing-upper-bounds/wave3/verify_bv3_v3.c` (`maxErr <= 2.15e-17`).
3. **Sphere Packing Density Upper Bounds (`sphere-packing-upper-bounds/`)** —
   **37 exact 106-bit Double-Double Cohn–de Laat–Salmon 3-point SDP certificates** (`calistra-sp3-cds-v1`, Theorem 2.4 of Cohn, de Laat & Salmon, *Three-point bounds for sphere packing*, 2022) strictly improving **37 of the 39 open dimensions** (`94.9%`, and **33 of 34 = `97.1%`** in $d = 14\text{--}48$) on Henry Cohn’s live December 8, 2026 MIT sphere packing table (`https://cohn.mit.edu/sphere-packing/`, previously held by A. Kravatskiy, 2026) across $d = 10\text{--}15,\, 17\text{--}23,\, 25\text{--}48$ — including **24 consecutive dimensions $d = 25\text{--}48$** and the first multi-shell ($m_r = 2$) 3-point world-record certificate at $d = 10$ — accompanied by both exact lattice soundness controls **$E_8$ ($d = 8$)** and **Leech ($\Lambda_{24}$, $d = 24$)**. Every certificate passes zero-trust offline verification with exact arbitrary-precision BigInt Bareiss PD, exact Error-Free-Transform (`twoSum`/`twoProd`) 106-bit DDI Laguerre + scaled Möbius–Bernstein tail proofs, exact triangle proofs, and 6/6 active tamper rejection in `sphere-packing-upper-bounds/verify_sp3.c` ($m_r = 1$) and `sphere-packing-upper-bounds/verify_sp3_v2.c` ($m_r \ge 1$, 35× faster on $d \ge 45$).
4. **Pure-Inviscid 1D gCLM Self-Similar PDE Blowup (`inviscid-gclm-blowup/`)** —
   Outward-rounded weighted-$H^1$ radii-polynomial proof bundles (`.cblw1`) for the pure inviscid ($\nu = 0$) generalized Constantin–Lax–Majda equation $\omega_t + a u \omega_x = \omega u_x$, $u_x = \mathcal{H}(\omega)$. Assuming local well-posedness in the weighted space, the endpoint signs and continuous bridge enclose at least one zero of $\beta^*$ in $(0.689066533700,\,0.689066533702)$. The verifier checks 492 patches and 491 junctions on $[0.58,0.70]$. The Lean export covers the final scalar contraction inequalities.
5. **Constant-Weight Code Upper Bounds — 44 Certified Brouwer World Records (`constant-weight-codes/`, Release [`constant-weight-codes-44-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/constant-weight-codes-44-v1))** —
   **44 strictly improved open `A(n, d, w)` upper bounds** (**-1,139 codewords** removed across $d \in \{6, 8, 10, 12, 14\}$) against Prof. Andries E. Brouwer’s live constant-weight table ([`Andw.html`](https://aeb.win.tue.nl/codes/Andw.html), verified Dec 9–10, 2026): **39** direct outward-rounded 212-bit Quad-Double (Rump-QDI) SDP certificates (Gijswijt/Polak $A_4$ height-2/3 + Polak $B_4^+$ + Schrijver $M_0$ + Dual-Hahn) plus **5** chained Johnson cascade certificates (`johnson/*.cjhn1`), accompanied by **12** live Brouwer soundness/match anchors. Beats **17** Polak (2019), **1** Chang (2026), **1** Rodriguez (2026), **1** Kim & Toan (2013, sharpening $A(25, 12, 10)$ from `<= 36` and our Dec 8 preview `<= 35` down to **`<= 30`**), **2** Kang–Kim–Toan (2011), **3** Mounits–Etzion–Litsyn (2007), **1** Delsarte (1973 LP, $A(30, 12, 10): 159 \to 156$), and **18** Johnson/derived live bounds. Verified offline from raw `(n, d, w, a4_height)` with from-scratch 212-bit QD constraint regeneration and active tamper rejection (`4/4` `.csdp1`, `3/3` `.cjhn1`) by `constant-weight-codes/classical_codes_c11_verifier.c` (`sh constant-weight-codes/verify_cw44.sh`).
6. **Kissing-Number Lower Bounds (`kissing-lower-bounds/`)** —
   **4 certified constructive kissing-number lower-bound world records** strictly improving Henry Cohn's live MIT table (`https://cohn.mit.edu/kissing-numbers/`): **`d = 29`: `232,298 > 232,272` (`+26`)**, **`d = 35`: `415,374 > 415,373` (`+1`, antipodal)**, **`d = 43`: `2,921,076 > 2,921,074` (`+2`)**, and **`d = 45`: `7,655,602 > 7,655,249` (`+353`)**, independently verified by `kissing-lower-bounds/kissing_lb_c11_verify.c` (`D4/E8/Leech24` controls + `20/20` tamper rejection).
7. **Spherical Codes (`spherical-codes/`, Release [`spherical-codes-3671-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/spherical-codes-3671-v2))** —
   **3,671 certified strict world records** across **all 30 dimensions (`n = 3..32`, `N <= 1024`)** from a `100.0%` full-site sweep (`15,461 / 15,461` open rows) of [`spherical-codes.org`](https://spherical-codes.org/), with `116` records at $|\Delta| \ge 10^{-3}$ (peak `-4.233e-03` at `n=13, N=318`) and `906` at $|\Delta| \ge 10^{-6}$, all independently certified `3,671/3,671 PASS` by `spherical-codes/spherical_code_c11_verifier.c` and exported as ready-to-ingest plain `<n>/<N>.csv` archives.
8. **Minimal Harmonic Energy on $S^{n-1}$ (`harmonic-energy/`, Wave-11 Release [`harmonic-energy-1597-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v2), superseding [`harmonic-energy-1597-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v1))** —
   **1,597 / 1,597 (100.00%) certified higher-point lower bounds** strictly improving 106-bit DDI two-point Delsarte across **all 30 dimensions ($3 \le n \le 32$)** of Henry Cohn's live MIT table (`980` single-leaf cap-excluded 3-point Putinar SOS `H3B1` + `586` lossless 4-point Lasserre Level-2 `H4B1` [`502` at `d4 = 6`, `84` at `d4 = 8`] + `31` 4-point $Q_N(4)$ + two-pole `HLB1`; mean `50.57%` / median `53.21%` gap closure; **`62` exact global optimality closures `>= 99.99%`** — all `28/28` `N = n + 2` bipyramids, all `28/28` `N = 2n - 1` configurations, `4` orthogonal direct sums `(5,8), (6,9), (7,10), (6,10)`, `(8, 20) = 2627/100`, and `(21, 77)` Steiner design; `155` ≥ 99%, `191` ≥ 98%, `246` ≥ 95%, `320` ≥ 90%, `586` ≥ 75%, `829` ≥ 50%; `0` misses, `0` unsound, `max(C11_PROVED_LO - MIT_UB) = 0.000e+00` at `(6, 9)`), paired with **20 certified upper-bound world-record configurations** (`HEV1`, peak `-6.937` at `(16, 256)`). All `1,597` lower bounds, `20` upper bounds, `4` controls, `7/7` self-tests, and `18/18` tamper rejections pass offline zero-slack verification in `harmonic-energy/harmonic_energy_c11_verifier.c` (`sh harmonic-energy/verify_mit_1597_wave11.sh`).
9. **Grassmannian Codes (`grassmannian-codes/`)** —
   **1,322 entries submitted for comparison** with Henry Cohn's MIT Grassmannian Codes table (`https://cohn.mit.edu/grassmannian/`): **17** strict lower-bound packings (`cohn-txt/*.txt`, `verify_grassmannian.c`) incl. **4 exact 100% simplex-bound closures** ($\mathrm{Gr}(3,6)\,N{=}17$, $\mathrm{Gr}(3,7)\,N{=}23$, $\mathrm{Gr}(2,10)\,N{=}28$, $\mathrm{Gr}(2,16)\,N{=}49$, `verify_grassmannian_kant.c`), **13** exact dual-rank closures, **411** strict improvements over listed upper bounds ($n=1..4$), and **881/881 (`100%`)** blank-bound certifications incl. **33** $\mathrm{Gr}(2,4)$ rows sharpened beyond 2-point Bachoc LP by our 11-block $\mathrm{O}(2)\times\mathrm{O}(m-2)$ 3-point SDP.
10. **Stealth Radii Upper Bounds (`stealth-radii/`)** —
    **20 unconditional Matérn-II + Turán certificates across 19 of 20 non-exact dimensions below Leech $\Lambda_{24}$** ($d = 3\text{--}7,\, 9\text{--}22$, scope `all_stationary_l2_point_processes`, zero lattice or positive-bispectrum assumption) strictly beating Henry Cohn's live MIT Stealth Radii table (`https://cohn.mit.edu/stealth/`) + **3** exact controls ($d=1, 2, 8$), alongside **44/44** restricted-scope Fourier-dual 3-point CDS bounds ($d = 3\text{--}7,\, 9\text{--}23,\, 25\text{--}48$, explicitly scoped `lattices_and_positive_bispectrum`) + **10** universal controls — all 77 certificates verified offline by `stealth-radii/verify_stealth.sh` (`stealth_c11_verifier.c`, `6/6` tamper rejection).

---

## One-Command Offline Verification (Zero External Dependencies)

Every certificate and tamper-rejection test is verified offline with strict ISO C11 flags (`-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror`):

```sh
sh verify_all.sh              # Wave 1 Kissing (16 dims) + gCLM (492 patches) + A(25,12,10)
sh verify_wave2_and_sp3.sh    # Wave 2 Kissing (9 dims) + SP3-CDS Controls (E_8, Leech) + Sphere Packing (33 dims)
sh verify_wave3.sh            # Wave 3 Kissing (d = 28, 31, 38) + SP3-CDS Controls + Sphere Packing (d = 10, 45, 47, 48)
sh stealth-radii/verify_stealth.sh     # 77 Stealth Radii certificates (10 controls + 23 unconditional Matern-II + 44 CDS3)
sh constant-weight-codes/verify_cw44.sh  # 51 .csdp1 (39 WR + 12 anchors) + 5 Johnson .cjhn1 (after unpacking Release constant-weight-codes-44-v1)
sha256sum -c SHA256SUMS
```
*(See `kissing-lower-bounds/README.md`, `spherical-codes/README.md`, `harmonic-energy/README.md`, and `grassmannian-codes/README.md` for their self-contained C11 verification commands and per-directory `SHA256SUMS.txt` manifests.)*

---

## 1a. Kissing-Number Upper Bounds — Wave 1 (`kissing-upper-bounds/`)
Comparison against Henry Cohn's public table of kissing-number bounds
(`https://cohn.mit.edu/kissing-numbers/`, live snapshot verified December 8, 2026;
compiling Bachoc–Vallentin 2008, Mittelmann–Vallentin 2010, Machado–de Oliveira Filho 2018,
Dostert–de Laat–Moustrou 2021, Leijenhorst–de Laat 2024, Nyam-Osor 2026, Hashimoto 2026,
and Kremer 2026 for $d=15\text{--}18$). Lower bounds shown for context match the December 8, 2026 MIT table.

| Dim $d$ | Degree $d_{\mathrm{BV}}$ | Known Lower | MIT Upper (2026-12-08) | Certified Upper (Real) | **Certified Int Upper** | Delta vs MIT | Certificate File |
|---:|---:|---:|---:|---:|---:|---:|---|
| 12 | 23 | 841 | 1,354 | `1354.911537` (`0x1.52ba56a0d6177p+10`) | **1,354** | **0** | `certs/kissing_d12.cert.json` |
| 13 | 22 | 1,154 | 2,063 | `2063.548447` (`0x1.01f18ce02b12fp+11`) | **2,063** | **0** | `certs/kissing_d13.cert.json` |
| 14 | 26 | 1,932 | 3,173 | `3172.943025` (`0x1.8c9e2d435042fp+11`) | **3,172** | **-1** | `certs/kissing_d14.cert.json` |
| 15 | 22 | 2,564 | 4,852 | `4852.962653` (`0x1.2f4f6706d882fp+12`) | **4,852** | **0** *(prev -1)* | `certs/kissing_d15.cert.json` |
| 16 | 24 | 4,320 | 7,316 | `7314.487387` (`0x1.c927cc5680b23p+12`) | **7,314** | **-2** | `certs/kissing_d16.cert.json` |
| 17 | 24 | 5,730 | 10,966 | `10957.478418` (`0x1.566bd3cca42c4p+13`) | **10,957** | **-9** | `certs/kissing_d17.cert.json` |
| 18 | 24 | 8,358 | 16,393 | `16380.375960` (`0x1.ffe301f7927efp+13`) | **16,380** | **-13** | `certs/kissing_d18.cert.json` |
| 19 | 24 | 12,460 | 24,417 | `24378.417885` (`0x1.7ce9abea22db3p+14`) | **24,378** | **-39** | `certs/kissing_d19.cert.json` |
| 20 | 24 | 19,448 | 36,195 | `36128.800317` (`0x1.1a4199c32843fp+15`) | **36,128** | **-67** | `certs/kissing_d20.cert.json` |
| 21 | 24 | 31,560 | 53,524 | `53423.487879` (`0x1.a15ef9cb533bfp+15`) | **53,423** | **-101** | `certs/kissing_d21.cert.json` |
| 22 | 24 | 49,896 | 80,810 | `80638.116741` (`0x1.3afe1de2b56d7p+16`) | **80,638** | **-172** | `certs/kissing_d22.cert.json` |
| 23 | 24 | 93,150 | 122,351 | `122092.010624` (`0x1.dcec02b83c9b4p+16`) | **122,092** | **-259** | `certs/kissing_d23.cert.json` |
| 25 | 24 | 197,586 | 265,006 | `264296.506972` (`0x1.021a20723a778p+18`) | **264,296** | **-710** | `certs/kissing_d25.cert.json` |
| 26 | 24 | 201,214 | 367,775 | `366121.474259` (`0x1.658a5e5a405cfp+18`) | **366,121** | **-1,654** | `certs/kissing_d26.cert.json` |
| 27 | 22 | 210,108 | 522,212 | `521195.064102` (`0x1.fcfac41a4153bp+18`) | **521,195** | **-1,017** | `certs/kissing_d27.cert.json` |
| 29 | 22 | 232,272 | 1,075,991 | `1075058.741616` (`0x1.06772bdda8e5cp+20`) | **1,075,058** | **-933** | `certs/kissing_d29.cert.json` |

---

## 1b. Kissing-Number Upper Bounds — Wave 2 (`kissing-upper-bounds/wave2/`)

Comparison against Henry Cohn’s live December 8, 2026 MIT table (`https://cohn.mit.edu/kissing-numbers/`, already incorporating Wave 1). All 9 certificates independently pass `kissing-upper-bounds/wave2/verify_bv3_v2.c` (`exact_rational_ldlt_pd=PASS`, `3d_domain_T_le_0=PASS`, `1d_bernstein_g_plus_1=PASS`, `e1 = 0`, 6/6 tamper rejection).

| Dim $d$ | Degree $d_{\mathrm{BV}}$ | Known Lower | Live MIT Upper (2026-12-08) | Certified Real Upper | **Certified Int Upper** | Delta vs Live MIT | Certificate File |
|---:|---:|---:|---:|---:|---:|---:|---|
| 15 | 26 | 2,564 | 4,852 | `4851.733124` (`0x1.2f3bbadfcab18p+12`) | **4,851** | **-1** | `wave2/certs/kissing_d15.cert.json` |
| 27 | 24 | 210,108 | 521,195 | `519809.210544` (`0x1.fba04d798e595p+18`) | **519,809** | **-1,386** | `wave2/certs/kissing_d27.cert.json` |
| 29 | 24 | 232,272 | 1,075,058 | `1073065.182243` (`0x1.05fa92ea7762dp+20`) | **1,073,065** | **-1,993** | `wave2/certs/kissing_d29.cert.json` |
| 30 | 24 | 248,508 | 1,537,707 | `1535145.550195` (`0x1.76ca98cd991abp+20`) | **1,535,145** | **-2,562** | `wave2/certs/kissing_d30.cert.json` |
| 32 | 24 | 352,992 | 3,162,316 | `3157062.450291` (`0x1.8162339a32374p+21`) | **3,157,062** | **-5,254** | `wave2/certs/kissing_d32.cert.json` |
| 33 | 24 | 370,590 | 4,494,570 | `4488275.680831` (`0x1.11f14eb92bd2ap+22`) | **4,488,275** | **-6,295** | `wave2/certs/kissing_d33.cert.json` |
| 34 | 24 | 391,010 | 6,422,593 | `6415039.446535` (`0x1.878afdc9406cp+22`) | **6,415,039** | **-7,554** | `wave2/certs/kissing_d34.cert.json` |
| 35 | 24 | 415,373 | 9,162,403 | `9129495.857813` (`0x1.169c2fb733431p+23`) | **9,129,495** | **-32,908** | `wave2/certs/kissing_d35.cert.json` |
| 36 | 24 | 506,646 | 13,017,098 | `12987549.207658` (`0x1.8c593a6a5229dp+23`) | **12,987,549** | **-29,549** | `wave2/certs/kissing_d36.cert.json` |

**Combined Wave 2 reduction over live MIT table:** **-87,199** across 9 dimensions.

**Independent C11 verification (`kissing-upper-bounds/verify_bv3.c`, `kissing-upper-bounds/wave2/verify_bv3_v2.c`, & `kissing-upper-bounds/wave3/verify_bv3_v3.c`):**
1. Parses exact dyadic rationals in $\mathbb{Z}[1/2]$ directly from lossless ASCII C99 hex-float pairs `[hi, lo]`.
2. Verifies exact strict positive definiteness of every matrix $G_0, \dots, G_{d_{\mathrm{BV}}}$ and $b$ via exact arbitrary-precision fraction-free Bareiss $L D L^\top$ factorization with per-entry self-certifying integer Schur-complement identity $p_k M^{(k+1)}_{ij} + M^{(k)}_{ki} M^{(k)}_{kj} = M^{(k)}_{kk} M^{(k)}_{ij}$ and strictly positive pivots $p_{k+1} > 0$, plus exact $a_k \ge 0$.
3. Reconstructs the 3-variable Bachoc–Vallentin polynomial $T(u,v,t)$ and root 3D Bernstein tensor on $[-1, 1/2]^3$ in exact 256-bit fixed-point arithmetic (`2^-256` quantum; `verify_bv3_v3.c` adds exact 384-bit `FixIv` pre-splitting for high-magnitude boxes and lowers the DD-to-double handoff to `max_mag <= 1e-3`, tightening enclosures by $>1{,}000\times$ to `maxErr <= 2.15e-17`), then proves $T(u,v,t) \le 0$ on the entire Gram-determinant domain $D$ via rigorous IEEE-754 centered-error outward 3D de Casteljau branch-and-bound (with startup IEEE-754 binary64 self-test).
4. Reconstructs $g(u)+1$ on $[-1, 1/2]$ in 256-bit fixed-point arithmetic and proves $g(u)+1 \le 0$ via pure 1D Bernstein de Casteljau branch-and-bound (`e1 = 0` on all certificates), deriving the integer upper bound directly from Theorem 4.2.
5. Active 6-mode tamper-rejection check (`t1_neg_a`, `t2_nonpd_G0`, `t3_nonpd_b`, `t4_3d_viol`, `t5_1d_viol`, `t6_bound_viol`).

---

## 1b-2. Kissing-Number Upper Bounds — Wave 3 (`kissing-upper-bounds/wave3/`)

Three further exact dyadic Bachoc–Vallentin 3-point SDP certificates (`d_BV = 24`) strictly improving Henry Cohn’s live December 8, 2026 MIT table (`https://cohn.mit.edu/kissing-numbers/`). All 3 certificates independently pass both `kissing-upper-bounds/wave2/verify_bv3_v2.c` (`exact_rational_ldlt_pd=PASS`, `3d_domain_T_le_0=PASS`, `1d_bernstein_g_plus_1=PASS`, `e1 = 0`, 6/6 tamper rejection) and `kissing-upper-bounds/wave3/verify_bv3_v3.c` (exact 384-bit `FixIv` pre-split, `maxErr <= 2.15e-17`).

| Dim $d$ | Degree $d_{\mathrm{BV}}$ | Known Lower | Live MIT Upper (2026-12-08) | Certified Real Upper | **Certified Int Upper** | Delta vs Live MIT | Certificate File |
|---:|---:|---:|---:|---:|---:|---:|---|
| 28 | 24 | 223,528 | 752,292 | `749409.613589` (`0x1.6dec33a2861bbp+19`) | **749,409** | **-2,883** | `wave3/certs/kissing_d28.cert.json` |
| 31 | 24 | 251,536 | 2,213,487 | `2211182.602436` (`0x1.0deb74d1ca054p+21`) | **2,211,182** | **-2,305** | `wave3/certs/kissing_d31.cert.json` |
| 38 | 24 | 662,556 | 26,496,684 | `26346940.055225` (`0x1.9205bc0e23345p+24`) | **26,346,940** | **-149,744** | `wave3/certs/kissing_d38.cert.json` |

**Combined Wave 3 reduction over live MIT table:** **-154,932** across 3 dimensions (**23 of 34 open dimensions** improved across Waves 1–3 in $d = 14\text{--}48$).

---

## 1c. Sphere Packing Density Upper Bounds (`sphere-packing-upper-bounds/`)

Comparison against Henry Cohn’s live December 8, 2026 MIT sphere packing table (`https://cohn.mit.edu/sphere-packing/`, where all 39 open dimensions $n \in \{9\text{--}23, 25\text{--}48\}$ are currently held by A. Kravatskiy, 2026). All certificates use the Cohn–de Laat–Salmon 3-point bound (Theorem 2.4, jointly optimized $(f, Q)$ in 106-bit Double-Double arithmetic; single-shell $m_r = 1$ cyclic kernel $h(v) = v^a e^{-b(v-1)}$ with $b \ge a$ on $d = 11\text{--}15,\, 17\text{--}23,\, 25\text{--}48$, and multi-shell $m_r = 2$ kernel on $d = 10$). All 33 original $m_r = 1$ certificates pass `sphere-packing-upper-bounds/verify_sp3.c`, and all Wave 3 additions ($d = 10, 45, 47, 48$) plus exact controls pass `sphere-packing-upper-bounds/verify_sp3_v2.c` (`exact_bigint_pd=PASS`, `pair_compact=PASS`, `pair_tail=PASS`, `tri=(PASS,PASS,PASS,PASS)`, `active_tamper_rejection=6/6`).

### Exact Lattice Soundness Controls (`sphere-packing-upper-bounds/controls/`)

| Lattice | Dim $d$ | Exact Density | **Certified Upper Bound** | Margin vs Exact | Verify Time | Control File |
|---|---:|---:|---:|---:|---:|---|
| **$E_8$** | 8 | `0.2536695079010480` | **`<= 0.25367315621546926`** | `+0.0014%` | `0.442 s` | `controls/sp3_d8_E8_control.cert.json` |
| **Leech ($\Lambda_{24}$)** | 24 | `0.0019295743094039` | **`<= 0.0019299999602681072`** | `+0.0221%` | `2.365 s` | `controls/sp3_d24_Leech_control.cert.json` |

### 37 Certified Improvements Over Live MIT Sphere Packing Table (`sphere-packing-upper-bounds/certs/`)

The replay checks the declared density and center density against the computed upper endpoints. The import ledger records both outward decimal values and their exact binary64 endpoints. [Replay endpoints](sphere-packing-upper-bounds/replay_endpoints.tsv)

| Dim $d$ | Radial $D$ | Angular $d_{\mathrm{ang}}$ | Live MIT Upper (2026-12-08) | **Calistra Certified Upper** | Improvement vs MIT | Certificate File |
|---:|---:|---:|---:|---:|---:|---|
| 10 *(mr=2)* | 75 | 22 | `0.1433302815657680` | **`<= 0.14324016750753729`** | **-0.063%** | `certs/sp3_d10.cert.json` |
| 11 | 65 | 18 | `0.1066389960195138` | **`<= 0.10655615310453395`** | **-0.078%** | `certs/sp3_d11.cert.json` |
| 12 | 65 | 20 | `0.0795031060367749` | **`<= 0.079338981799903743`** | **-0.206%** | `certs/sp3_d12.cert.json` |
| 13 | 65 | 20 | `0.0599050256891010` | **`<= 0.059832321740113964`** | **-0.121%** | `certs/sp3_d13.cert.json` |
| 14 | 75 | 22 | `0.0450033823476154` | **`<= 0.044920990700147184`** | **-0.183%** | `certs/sp3_d14.cert.json` |
| 15 | 75 | 22 | `0.0336716025337935` | **`<= 0.03366570281594973`** | **-0.018%** | `certs/sp3_d15.cert.json` |
| 17 | 65 | 22 | `0.0180350458939927` | **`<= 0.017983487021387343`** | **-0.286%** | `certs/sp3_d17.cert.json` |
| 18 | 65 | 24 | `0.0129448437166614` | **`<= 0.012916004536069451`** | **-0.223%** | `certs/sp3_d18.cert.json` |
| 19 | 75 | 24 | `0.0092288097047995` | **`<= 0.009204001372399186`** | **-0.269%** | `certs/sp3_d19.cert.json` |
| 20 | 75 | 24 | `0.0066415952330928` | **`<= 0.006608033199864762`** | **-0.505%** | `certs/sp3_d20.cert.json` |
| 21 | 75 | 26 | `0.0048577138816471` | **`<= 0.0048269547436143234`** | **-0.633%** | `certs/sp3_d21.cert.json` |
| 22 | 75 | 26 | `0.0035915037511633` | **`<= 0.0035749080323955644`** | **-0.462%** | `certs/sp3_d22.cert.json` |
| 23 | 75 | 26 | `0.0026052022977356` | **`<= 0.002590955680626855`** | **-0.547%** | `certs/sp3_d23.cert.json` |
| 25 | 65 | 26 | `0.0013610778701900` | **`<= 0.0013556056015463784`** | **-0.402%** | `certs/sp3_d25.cert.json` |
| 26 | 65 | 26 | `0.0009611938430224` | **`<= 0.00095501130600064818`** | **-0.643%** | `certs/sp3_d26.cert.json` |
| 27 | 65 | 26 | `0.0006737405591167` | **`<= 0.00066922392322419288`** | **-0.670%** | `certs/sp3_d27.cert.json` |
| 28 | 65 | 28 | `0.0004715016967219` | **`<= 0.00046727334769384223`** | **-0.897%** | `certs/sp3_d28.cert.json` |
| 29 | 65 | 28 | `0.0003330455816769` | **`<= 0.00033080070520263215`** | **-0.674%** | `certs/sp3_d29.cert.json` |
| 30 | 65 | 28 | `0.0002390287063513` | **`<= 0.0002375505559620455`** | **-0.618%** | `certs/sp3_d30.cert.json` |
| 31 | 65 | 28 | `0.0001725305850576` | **`<= 0.00017210433404915676`** | **-0.247%** | `certs/sp3_d31.cert.json` |
| 32 | 65 | 28 | `0.0001227597021319` | **`<= 0.00012240261849164762`** | **-0.291%** | `certs/sp3_d32.cert.json` |
| 33 | 65 | 30 | `0.0000890871966911` | **`<= 8.9011136917210458e-05`** | **-0.085%** | `certs/sp3_d33.cert.json` |
| 34 | 65 | 30 | `0.0000632541986623` | **`<= 6.3176178910404876e-05`** | **-0.123%** | `certs/sp3_d34.cert.json` |
| 35 | 85 | 32 | `0.0000439109200365` | **`<= 4.3737859362565522e-05`** | **-0.394%** | `certs/sp3_d35.cert.json` |
| 36 | 85 | 32 | `0.0000304949047534` | **`<= 3.0413299963300233e-05`** | **-0.268%** | `certs/sp3_d36.cert.json` |
| 37 | 85 | 32 | `0.0000209426592470` | **`<= 2.0887999118893652e-05`** | **-0.261%** | `certs/sp3_d37.cert.json` |
| 38 | 85 | 34 | `0.0000145182018536` | **`<= 1.4502605201565657e-05`** | **-0.107%** | `certs/sp3_d38.cert.json` |
| 39 | 85 | 34 | `0.0000102200707605` | **`<= 1.0211376552808777e-05`** | **-0.085%** | `certs/sp3_d39.cert.json` |
| 40 | 85 | 34 | `0.0000073056578108` | **`<= 7.304083869094317e-06`** | **-0.022%** | `certs/sp3_d40.cert.json` |
| 41 | 85 | 36 | `0.0000051253080589` | **`<= 5.124813726776019e-06`** | **-0.010%** | `certs/sp3_d41.cert.json` |
| 42 | 85 | 36 | `0.0000036195942903` | **`<= 3.6171520503231894e-06`** | **-0.067%** | `certs/sp3_d42.cert.json` |
| 43 | 85 | 36 | `0.0000026096189902` | **`<= 2.6024976073872626e-06`** | **-0.273%** | `certs/sp3_d43.cert.json` |
| 44 | 95 | 38 | `0.0000018326064498` | **`<= 1.8263411402778424e-06`** | **-0.342%** | `certs/sp3_d44.cert.json` |
| 45 | 95 | 38 | `0.0000012613300683` | **`<= 1.2602037663717817e-06`** | **-0.089%** | `certs/sp3_d45.cert.json` |
| 46 | 95 | 38 | `0.0000008712449980` | **`<= 8.7122467624031644e-07`** | **-0.002%** | `certs/sp3_d46.cert.json` |
| 47 | 95 | 38 | `0.0000005937695380` | **`<= 5.91529137029874e-07`** | **-0.377%** | `certs/sp3_d47.cert.json` |
| 48 | 95 | 44 | `0.0000004069146857` | **`<= 4.066849937192801e-07`** | **-0.056%** | `certs/sp3_d48.cert.json` |

**Independent C11 verification (`sphere-packing-upper-bounds/verify_sp3.c` & `sphere-packing-upper-bounds/verify_sp3_v2.c`):**
1. Parses lossless ASCII C99 hex-float Double-Double pairs (`[hi, lo]`) directly into exact dyadic rationals in $\mathbb{Z}[1/2]$.
2. Certifies strict positive definiteness of every Gram matrix ($Q_0$, $Q_1$, $G_{0,\text{aug}}$, and $G_l$ for $l = 1 \dots d_{\mathrm{ang}}$) via exact arbitrary-precision fraction-free Bareiss $L D L^\top$ factorization.
3. Reconstructs the radial Laguerre expansion $p(s)$ in exact Error-Free-Transform (`twoSum`/`twoProd`) 106-bit Double-Double Interval (DDI) arithmetic and certifies $p(s) \le 0$ on $[s_0, s_{\mathrm{cut}}]$ (mean-value-form DDI branch-and-bound) and on $[s_{\mathrm{cut}}, +\infty)$ (106-bit DDI shifted-Taylor scaled Möbius–Bernstein de Casteljau).
4. For the single-shell $b \ge a$ cyclic kernel ($m_r = 1$), certifies the exact All-Scale Reduction theorem globally across all $(T, u, t) \in [1, \infty) \times [1, \infty) \times [-1, 1]$: (i) $Q(t) \le -\delta_Q < 0$ on $[-1, 1/2]$, (ii) $Q(t) < 0$ or $Q'(t) > 0$ on $[1/2, 1]$, (iii) 2D $T = 1$ mean-value-form triangle inequality on $[1, u_{\max}] \times [-1, 1]$, and (iv) analytic $u \ge u_{\max}$ tail $< \delta_Q$; for multi-shell $m_r \ge 2$ (`d = 10`), `verify_sp3_v2.c` certifies the full 3D compact + 2D $(T, \theta)$ / $(u, \xi)$ tail + asymptotic triangle bounds using precomputed Gegenbauer tables, 4th-order Taylor polynomials (`35×` faster on $d \ge 45$), and 1D/2D/3D mean-value-form centering, then derives $\Delta(d) \le \operatorname{vol}(B^d) (f(0) + K_{00}) / 2^d$ strictly outward.
5. `--tamper-test` enforces 6/6 active tamper rejections across PSD blocks, pair compact/tail inequalities, triangle inequalities, and claimed density bound.

---

## 2. Pure-Inviscid 1D gCLM Self-Similar PDE Blowup (`inviscid-gclm-blowup/`)

For the pure inviscid ($\nu = 0$) generalized Constantin–Lax–Majda equation
$\omega_t + a u \omega_x = \omega u_x$, $u_x = \mathcal{H}(\omega)$, $u(0,t) = 0$:

- **IVT enclosure assuming weighted-space local well-posedness**
  - `certs/inviscid_ac_lo.cblw1` ($a_- = 0.689066533700$): $\beta^*(a_-) \in [+8.594258 \times 10^{-13},\; +2.216319 \times 10^{-12}] > 0$ (strictly focusing).
  - `certs/inviscid_ac_hi.cblw1` ($a_+ = 0.689066533702$): $\beta^*(a_+) \in [-3.265148 \times 10^{-12},\; -1.908255 \times 10^{-12}] < 0$ (strictly expanding).
  - `certs/inviscid_ac_bridge.cblw1`: single continuous interval certificate covering $[a_-, a_+]$ with both outer profiles glued onto the bridge uniqueness ball (`glue_lo = 9.787e-10 < 1`, `glue_hi = 9.788e-10 < 1`), enclosing at least one $a_c \in (0.689066533700,\; 0.689066533702)$ with $\beta^*(a_c) = 0$ and supporting, under the stated local well-posedness assumption, nonlinear asymptotic stability in weighted $H^1(\mathbb{R})$.
- **Zero-Gap Continuous Global Branch (`paving_058_070/`):** `492/492` certified interval patches covering $a \in [0.58, 0.70]$ with `491/491` verified weighted-$H^1$ junction gluings (`max_glue_ratio = 0.7785 < 1`).
- **Extended Frontier (`certs/`):** `16` headline bundles spanning $a \in [0.50, 0.80]$, verified with FIPS 180-4 SHA-256 and active `--tamper-test` rejection by `verify_cblw1.c`.
- **Lean 4 Export Scope Disclosure:** `certs/inviscid_ac_bridge.lean4export.jsonl` (18 declarations, Lean export format v3.1.0) encodes ONLY the final scalar contraction inequality ($p(r_0) < 0$, $\kappa(r_0) < 1$); it is NOT a Lean 4 formalization of the weighted-$H^1$ functional analysis. Every PDE existence and stability statement is conditional on local well-posedness in the weighted space $H$, and existence of interiorly smooth self-similar profiles for $a \le 1$ was previously established non-constructively by D. Huang, X. Qin, X. Wang, and D. Wei (*Arch. Ration. Mech. Anal.*, 2024, `arXiv:2305.05895`). In concurrent independent work on the **periodic** domain $\mathbb{T}$, T. Y. Hou, X. Qin, and P. Song (`arXiv:2611.36518`, `arXiv:2611.36523`, November 26, 2026) studied steady states, global regularity, and computer-assisted blowup across $a \in (0.689, 0.690)$; our certificates address the **whole-line** ($\mathbb{R}$) sign-change enclosure $a_c$ to 12 digits and the 492-patch continuous branch on $[0.58, 0.70]$.

---

## 3. Constant-Weight Code Upper Bounds — 44 Certified Brouwer World Records (`constant-weight-codes/`)

**44 strictly improved open `A(n, d, w)` upper bounds** (**-1,139 codewords** removed across $d \in \{6, 8, 10, 12, 14\}$) against Prof. Andries E. Brouwer’s live constant-weight table ([`https://aeb.win.tue.nl/codes/Andw.html`](https://aeb.win.tue.nl/codes/Andw.html), verified December 9–10, 2026): **39** direct outward-rounded 212-bit Quad-Double (Rump-QDI) SDP certificates (`sdp/*.csdp1` in Release [`constant-weight-codes-44-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/constant-weight-codes-44-v1): 2 $A_4$ height-3, 36 $A_4$ height-2, 1 $B_4^+$ + $M_0$ + Dual-Hahn) plus **5** chained Johnson cascade certificates (`constant-weight-codes/johnson/*.cjhn1`), accompanied by **12** live Brouwer soundness/match anchors (`51` `.csdp1` certificates total, `3.30 GiB` compressed across four `.tar.zst` archives).

| Selected Highlights | Live Brouwer Table (Dec 9–10, 2026) | **Calistra Certified UB** | Delta | Method / Exact `outward_U` |
|---|---|---:|---:|---|
| **`A(30, 12, 10)`** | `159` (`L`, Delsarte 1973 LP) | **`<= 156`** | **-3** | `A_4 (h=2) + B_4+ + M_0 + DH` (`156.156214`) |
| **`A(25, 12, 10)`** | `36` (`KT`, Kim & Toan 2013) | **`<= 30`** | **-6** | `A_4 (h=2) + B_4+ + M_0 + DH` (`30.673390`) |
| **`A(32, 10, 7)`** | `124` (`Rod`, Rodriguez 2026) | **`<= 115`** | **-9** | `A_4 (h=2) + B_4+ + M_0 + DH` (`115.365810`) |
| **`A(27, 8, 7)`** | `499` (`Cha`, Chang 2026) | **`<= 497`** | **-2** | `A_4 (h=2) + B_4+ + M_0 + DH` (`497.795410`) |
| **`A(32, 10, 9)`** | `1,143` (Brouwer live) | **`<= 968`** | **-175** | `A_4 (h=2) + B_4+ + M_0 + DH` (`968.269979`) |
| **`A(34, 10, 8)`** | `637` (Brouwer live) | **`<= 509`** | **-128** | `A_4 (h=2) + B_4+ + M_0 + DH` (`509.995318`) |
| **`A(32, 10, 10)`** | `2,630` (Brouwer live) | **`<= 2,502`** | **-128** | `Johnson(A(31, 10, 9) <= 782)` |
| **`A(32, 14, 11)`** | `68` (`Po`, Polak 2019) | **`<= 65`** | **-3** | `B_4+ + M_0 + DH` (`65.676376`) |

See [`constant-weight-codes/README.md`](constant-weight-codes/README.md) for the complete 44-row table, archive SHA-256 manifest, and verification guide (`constant-weight-codes/classical_codes_c11_verifier.c`, `sh constant-weight-codes/verify_cw44.sh`).

**Independent C11 verification (`constant-weight-codes/classical_codes_c11_verifier.c` & `verify_cw.c`):**
1. Regenerates every Delsarte, Schrijver 3-point, Polak 4-point $B_4$/$B_4^+$, Dual-Hahn pair-moment, Gijswijt/Polak $A_4$ height-2/3 ($M_{4,\emptyset}$ non-trivial $S_n$ tableaux-polynomial irreps), and GMS 2012 hyperoctahedral $B_n$ constraint matrix (`F0`, `F_tau`, `objW`) directly from raw `(n, d, w, a4_height)` in 212-bit Quad-Double arithmetic (`regen=EXACT`; zero trust in stored constraint matrices).
2. Certifies strict positive definiteness of every witness block via outward-rounded 212-bit QDI Cholesky, evaluates the outward-rounded dual upper bound directly from regenerated matrices, and recursively verifies every chained Johnson `.cjhn1` certificate down to its verified `.csdp1` child.
3. `--tamper-test` enforces **4/4** active tamper rejections on `.csdp1` (payload digest, non-PD witness, forged integer bound, and forged `F0`/`F_tau` entry with re-signed hash) and **3/3** on `.cjhn1` (forged parent UB, forged child params, corrupted child hash). The original Dec 8 preview certificate `certs/A_25_12_10_k4_wr35.csdp1` (`<= 35`, now tightened to `<= 30`) and `verify_cw.c` remain untouched for `verify_all.sh` compatibility.

---

## 4. Paper & Forensic Audit Documentation

- `paper/calistra-kissing-upper-bounds-7d.tex` documents seven certificates and their comparison with the December 6, 2026 MIT table.
- `paper/calistra-inviscid-gclm-ac.tex` — arXiv-ready (`math.AP`) LaTeX note documenting the 12-digit inviscid 1D gCLM critical-transition enclosure $a_c \in (0.689066533700, 0.689066533702)$ and 492-patch continuous global branch.
- `AUDIT_SUMMARY.md` — Complete forensic audit across all four mathematical discovery domains (sphere packing / kissing numbers, conformal bootstrap / 2-RDM SDP, PDE blowup, and extremal combinatorics), documenting every strict inclusion, the focused $d=5$ $\tau(5) \le 42$ $Q_{43}$ frontier run, and every excluded non-record result (including why the Leech $d = 25, 27, 28, 29$ extensions were excluded against late-2026 live MIT table records).

---

## 5. Minimal Harmonic Energy World Records & Two-Sided Lower Bounds on $S^{n-1}$ (`harmonic-energy/`)

Twenty explicit $N$-point unit-sphere configurations strictly improving Henry Cohn's live MIT Minimal Harmonic Energy table ([`https://cohn.mit.edu/harmonic-energy/`](https://cohn.mit.edu/harmonic-energy/), snapshot fetched December 8–9, 2026; full `1,597/1,597` non-optimal table swept) across dimensions $n \in \{7, 10, 11, 12, 16, 17, 18, 20, 21, 32\}$ ($N \in \{40, 60..64, 80, 120, 256\}$), paired with **20/20 (100%) zero-trust two-sided formal lower-bound proofs** across five hierarchies — 106-bit DDI 2-point Delsarte, single-leaf 3D Bachoc–Vallentin (`D = 18..28`), zero-collar 4-point Lasserre Level-2, Wave-9 $Q_N(4)$ + 2-Pole $K_4$, and **Wave-10 Fusion Prover** ($\delta = 16$ Low-Rank GPU FP64 $\to$ 106-bit DD + 1-pass 24-perm Newton refinement + Coupled 3D+4D 212-bit QD GPU, advancing **14/20** records to **`13.32%–93.16%`** gap closure across 19/20 pairs, led by `(32, 80)` **`93.16%`**, `(7, 63)` **`62.71%`**, and all 8 $n = 10\text{–}12$ pairs at **`34.93%–63.55%`**) — polished to 106-bit Double-Double precision ($\max_i |\|x_i\|_2 - 1| \le 1.10 \times 10^{-31}$, $\|\operatorname{grad} E_n\|_\infty < 10^{-29}$) and independently certified from lossless hex-float coordinates and `H3B1` / `H4B1` / `HLB1` SDP certificates by the unified standalone zero-dependency ISO C11 outward-rounded 106-bit EFT DDI verifier `harmonic-energy/harmonic_energy_c11_verifier.c` (`7/7` self-tests, `18/18` active `--tamper-test` rejections; Wave-11 Release [`harmonic-energy-1597-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v2) further closes **62** open MIT conjectures to `99.9946%–100.000000%` exact global optimality across `n = 5..32`):

- **`n=7, N=63`**: `580.205825234758 < 580.5552292483` (`-0.349404`, ref `[4]`)
- **`n=10, N=64`**: `227.447372699231 < 227.4787241360` (`-0.031351`, ref `[4]`)
- **`n=11, N=40`**: `49.823604481783 < 49.8409168856` (`-0.017312`, ref `[4]`)
- **`n=11, N=61`**: `143.485817880225 < 143.7009592397` (`-0.215141`, ref `[4]`)
- **`n=11, N=62`**: `149.508415069700 < 149.5890128335` (`-0.080598`, ref `[4]`)
- **`n=12, N=61`**: `102.227157576573 < 102.2526006266` (`-0.025443`, ref `[4]`)
- **`n=12, N=62`**: `106.250035149053 < 106.5309652321` (`-0.280930`, ref `[4]`)
- **`n=12, N=63`**: `110.442357866235 < 110.7109666530` (`-0.268609`, ref `[4]`, improved over prior `110.523839`)
- **`n=12, N=64`**: `114.856138058405 < 114.9164843912` (`-0.060346`, ref `[4]`)
- **`n=16, N=256`**: `885.611440038404 < 892.5484983477` (`-6.937058`, ref `[43]`, improved over prior `887.221509`)
- **`n=17, N=60`**: `16.548434919636 < 16.5852280982` (`-0.036793`, ref `[41]`)
- **`n=17, N=61`**: `17.307362023588 < 17.3109753324` (`-0.003613`, ref `[5]`)
- **`n=18, N=62`**: `12.673732910016 < 12.6826382799` (`-0.008905`, ref `[41]`)
- **`n=18, N=63`**: `13.166836643584 < 13.1908994549` (`-0.024063`, ref `[41]`)
- **`n=18, N=64`**: `13.664552526882 < 13.7319579312` (`-0.067405`, ref `[41]`)
- **`n=20, N=62`**: `6.169379418493 < 6.1800039402` (`-0.010625`, ref `[4]`)
- **`n=20, N=120`** has a verified upper endpoint of `35.1472867038`. The December 9 table review lists `36.0105553750` as the displayed bound.
- **`n=21, N=63`**: `4.473626260377 < 4.4876312159` (`-0.014005`, ref `[5]`)
- **`n=21, N=64`** has a verified upper endpoint of `4.6450723547`. The December 9 table review lists `4.6923257617` as the displayed bound. Both Wave 2 upper bounds await table approval.
- **`n=32, N=80`**: `0.156994815027 < 0.1573625129` (`-0.000368`, ref `[18]`, 32D final MIT table row)

Compile and run `harmonic-energy/harmonic_energy_c11_verifier.c` (`cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror`) against `--self-test --tamper-test`, `controls/*.hev1.txt`, `certificates/*.hev1.txt`, and any `H3B1`, `H4B1`, or `HLB1` lower-bound certificate (see [`harmonic-energy/README.md`](harmonic-energy/README.md), [`harmonic-energy/lower-bounds/mit_62_exact_optimality_wave11.tsv`](harmonic-energy/lower-bounds/mit_62_exact_optimality_wave11.tsv), and [`harmonic-energy/lower-bounds/world_records_wave10_fusion_proofs.txt`](harmonic-energy/lower-bounds/world_records_wave10_fusion_proofs.txt)).

---

## 6. Constructive Kissing-Number Lower Bounds (`kissing-lower-bounds/`)

Four constructive kissing-number lower-bound world records strictly improving Henry Cohn's live MIT table ([`https://cohn.mit.edu/kissing-numbers/`](https://cohn.mit.edu/kissing-numbers/)), independently verified from explicit integer/hex-float witness files by `kissing-lower-bounds/kissing_lb_c11_verify.c` (`D4(24)`, `E8(240)`, `Leech24(196560)` soundness controls + `20/20` active `--tamper-test` rejection; see [`kissing-lower-bounds/README.md`](kissing-lower-bounds/README.md)):

| Dim $d$ | MIT Lower Bound | **Calistra Certified Lower Bound** | Gain | Certificate File |
|---:|---:|---:|---:|---|
| **29** | `232,272` | **`232,298`** | **`+26`** | `kissing-lower-bounds/certs/klb_d29_232298.cklb1.txt` |
| **35** | `415,373` | **`415,374`** *(antipodal)* | **`+1`** | `kissing-lower-bounds/certs/klb_d35_415374.cklb1.txt` |
| **43** | `2,921,074` | **`2,921,076`** | **`+2`** | `kissing-lower-bounds/certs/klb_d43_2921076.cklb1.txt` |
| **45** | `7,655,249` | **`7,655,602`** | **`+353`** | `kissing-lower-bounds/certs/klb_d45_7655602.cklb1.txt` |

---

## 7. Spherical Codes (`spherical-codes/`)

**3,671 certified strict spherical code world records** across **all 30 dimensions ($n = 3\text{--}32$, $N \le 1024$)** from a `100.0%` full-site sweep (`15,461 / 15,461` open rows) of [`spherical-codes.org`](https://spherical-codes.org/): `116` records with $|\Delta| \ge 10^{-3}$ (peak `-4.233e-03` at `n=13, N=318`), `601` with $|\Delta| \ge 10^{-4}$, `906` with $|\Delta| \ge 10^{-6}$, and all `3,671` with $|\Delta| \ge 10^{-11}$ independently verified `3,671/3,671 PASS` by `spherical-codes/spherical_code_c11_verifier.c` (`3/3` controls, `4/4` tamper rejection). Full ready-to-ingest plain `<n>/<N>.csv` and `.csc1` archives are attached to Release [`spherical-codes-3671-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/spherical-codes-3671-v2) alongside `spherical-codes/all_certified_ledger.tsv`, `118` inline flagship `.csc1` certificates, and `6` certified `BV3-CLR` 3-point SDP upper bounds (`spherical-codes/bv3_upper_bounds.txt`). See [`spherical-codes/README.md`](spherical-codes/README.md).

---

## 8. Grassmannian Codes (`grassmannian-codes/`)

**1,322 entries submitted for comparison** with Henry Cohn's MIT Grassmannian Codes table ([`https://cohn.mit.edu/grassmannian/`](https://cohn.mit.edu/grassmannian/), $m \le 16$, $1 \le n \le \lfloor m/2 \rfloor$, $N \le 100$):
- **17 strictly improved lower-bound packings** (`cohn-txt/<m>-<n>-<N>.txt` + 106-bit DD `certs/*.cert.json`, verified `17/17 PASS` by zero-trust polar-enclosure verifier `grassmannian-codes/verify_grassmannian.c`, `4/4` tamper rejection), including **4 permanent 100% simplex-bound closures** ($\mathrm{Gr}(3,6)\,N{=}17$ at $51/32$, $\mathrm{Gr}(3,7)\,N{=}23$ at $138/77$, $\mathrm{Gr}(2,10)\,N{=}28$ at $224/135$, $\mathrm{Gr}(2,16)\,N{=}49$ at $343/192$; independently certified `4/4 PASS` by `grassmannian-codes/verify_grassmannian_kant.c`).
- **13 exact 100% dual-rank closures**, **411 strict improvements over listed upper bounds** across $\mathrm{Gr}(1..4, m)$, and **881/881 (`100%`) blank-bound certifications** — including **33 $\mathrm{Gr}(2,4)$ rows** ($N \in \{19..100\}$) further sharpened beyond 2-point Bachoc LP by our 11-block $\mathrm{O}(2) \times \mathrm{O}(m-2)$ 3-point SDP (`grassmannian-codes/upper-bounds/gr2_3pt_33_beats_2pt_212qdi.txt`). Ready-to-ingest CSV summaries are in [`grassmannian-codes/submission/`](grassmannian-codes/submission/) (see [`grassmannian-codes/README.md`](grassmannian-codes/README.md)).

---

## 9. Stealth Radii Upper Bounds (`stealth-radii/`)

The [stealth replay ledger](stealth-radii/replay_endpoints.tsv) records all 77 exact radius endpoints and the 19 packing dependencies. The second packing checker and the stealth checker include [sp3_gegenbauer_c11.inc](sp3_gegenbauer_c11.inc) from the release root.

Standalone 106-bit Double-Double and 212-bit Quad-Double certified upper bounds compared against Henry Cohn's live MIT Stealth Radii table ([`https://cohn.mit.edu/stealth/`](https://cohn.mit.edu/stealth/), $d = 1\text{--}48$), with **two explicitly separated mathematical scopes** verified offline by `stealth-radii/stealth_c11_verifier.c` (`sh stealth-radii/verify_stealth.sh`, `77/77` certificates, `6/6` active tamper rejection):
- **Unconditional (`scope: all_stationary_l2_point_processes`, directly beating live MIT table):** **20** Matérn-II + Turán certificates across **19 of 20 non-exact dimensions below Leech $\Lambda_{24}$** ($d = 3\text{--}7,\, 9\text{--}22$: 7 `DD106` across $d = 3, 4, 5, 6, 7, 11$ + 13 `QD212` across $d = 9, 10, 12\text{--}22$) + **3** exact controls ($d = 1, 2, 8$), anchored to Hales ($d = 3$) or chained C11-verified real-space SP3 sphere-packing certificates.
- **Restricted scope (`scope: lattices_and_positive_bispectrum`):** **44/44** non-exact dimensions ($d = 3\text{--}7,\, 9\text{--}23,\, 25\text{--}48$) via Fourier-dual 3-point CDS SDP + **10** universal controls. See [`stealth-radii/README.md`](stealth-radii/README.md).

---

## 2026-12-09 Arithmetic Rigor & Proof-Documentation Update (Following Henry Cohn's Review)

1. **Sphere-packing verifiers (`sphere-packing-upper-bounds/verify_sp3.c` and `verify_sp3_v2.c`):** Fixed `ddi_div` by replacing `sub_lo(dd_mag(b.v), b.rad)` (which could overestimate `|b.v|` when double-double limbs have opposite signs) with exact Knuth `TwoSum` + EFT `ddi_abs_lo(b)` and strict outward bounds in `iv_exp_pt`/`iv_log_pt`. Added an automatic startup `--self-test` verifying `1 / ((1 - 2^{-54}) ± (1 - 2^{-53}))` (`hi >= 2^{54}`), its negative mirror, and zero-touching/zero-straddling rejection. Full replay confirmed **39/39 PASS** (`verify_sp3_v2.c`: $E_8$, $\Lambda_{24}$, and all 37 open dimensions including $d=10$ two-shell $m_r=2$, all `6/6` tamper rejection) and **35/35 PASS** (`verify_sp3.c`: $E_8$, $\Lambda_{24}$, and all 33 $m_r=1$ Wave-2 certificates).
2. **Stealth-radius verifier (`stealth-radii/stealth_c11_verifier.c`):** Fixed `qdi_lo_qd` with an exact `nextafter`/EFT lower-endpoint loop guaranteeing `lo <= x.mid - x.rad` for every finite `QDI` (including sub-limb radii like `2^{-240}` and `2^{-1074}`), upgraded `ddi_add`/`ddi_mul`/`ddi_div` to exact Knuth EFT + `ddi_abs_lo`, hardened `qdi_exp_neg` and 4-limb positivity checks, and added an automatic startup `--self-test`. Full replay confirmed **23/23 unconditional Matérn-II + Turán certificates** (all 3 controls + all 20 improvements across 19 dimensions, including all 11 chained `--sp3-cert` runs) and **10/10 controls** pass with `6/6` active tamper rejection.
3. **Grassmannian exact closures & simplex attainment proofs (`grassmannian-codes/PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md`):** Added complete, self-contained mathematical proofs for all **13 exact dual-rank sub-simplex entries** (Part I: closed-form linear-algebra proof of $d_c^2 \le n - \frac{Nn-m}{(N-1)^2}$ via $\ker(U)$ + Jensen on $x/(1-x)$ and explicit Helmert-simplex algebraic attainment) and all **4 exact simplex-bound attainment cases** ($\mathrm{Gr}(3,6)\,N{=}17$, $\mathrm{Gr}(3,7)\,N{=}23$, $\mathrm{Gr}(2,10)\,N{=}28$, $\mathrm{Gr}(2,16)\,N{=}49$; Part II: Welch–Rankin $\mathbb{Z}_g$-equivariant row-sum elimination lemma, polar-chart $C^2$ Lipschitz constant $L = \max(10\sqrt{n}+12, 5N)\rho_R^2$ derivation, and Newton–Kantorovich / Krawczyk existence theorem verified `4/4 PASS` by `verify_grassmannian_kant.c`).
