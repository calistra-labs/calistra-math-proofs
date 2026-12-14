# Calistra Labs — Independently Verified Mathematical Proof Certificates

**[Quantum nonlocality to 1,000 decimal places](paper/i3322/)** · [I3322 paper (PDF)](paper/i3322/I3322-interval-and-NPA-separation.pdf) · [Zenodo](https://doi.org/10.5281/zenodo.25138207) · [Proof archive](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/i3322-npa-v1)

Standalone, zero-dependency strict ISO C11 (`-std=c11 -pedantic-errors -Wall -Wextra -Werror`) proof certificates, papers, and verification receipts across **all six Henry Cohn MIT / `spherical-codes.org` geometry tables** — **Minimal Harmonic Energy** (**Wave 20: 40 brand-new literal zero-gap exact global optimality proofs** $E_{\min}(n, N) = E_n(S_{k+1} \perp O_r)$ [27 consecutive dims $n=5\text{--}31$ of $N=n+2$, 7 consecutive $n=5\text{--}11$ of $N=n+3$, 5 consecutive $n=5\text{--}9$ of $N=n+4$, plus $(6,11)$] + **1,597/1,597 (100.00%)** open MIT rows strictly beating 2-point Delsarte across all 30 dims $n=3\text{--}32$: mean **`72.75%`** / median **`85.71%`** gap closure, $n=3$ Thomson **`51.84%`** [rescuing $(3,219)$ `90.54%` & $(3,252)$ `94.50%`], `150` $\ge 99.99\%$, `654` $\ge 90\%$, `1,246` $\ge 50\%$, `0/1,597` overshoots + 20 UB world records live on MIT; Release `harmonic-energy-1597-v5`), **Spherical Codes** (**6,474** brand-new Wave-8 certified strict improvements over live `spherical-codes.org` across all 30 dims $n=3\text{--}32$; Release `spherical-codes-6474-v3`, Zenodo concept DOI `10.5281/zenodo.25018944`), **Kissing Numbers** (**41 of 42** open upper-bound dims in $d=5\text{--}48$ — **100% of $d=6\text{--}48$** — across Waves 1–4b completing `35/35` in $d=13\text{--}48$ [all 35 live on MIT as of Dec 12] + **Wave 5** whole-domain 4-point L2-SOS proofs across $d=6, 7, 9, 10, 11, 12$, **`-10`** vs. live Dec 12 MIT; Releases `kissing-numbers-41ub-4lb-v2` & `kissing-wave5-l2sos-v1` + 4 archival constructive lower-bound witnesses in $d=29, 35, 43, 45$), **Sphere Packing Density** (37 of 39 open dims + $E_8$/Leech controls improving Cohn–de Laat–Salmon 2022; Release `sphere-packing-37ub-v1`), **Grassmannian Codes** (1,322 submitted entries incl. 17 lower-bound records, 4 exact simplex closures, 13 dual-rank closures, 411 listed upper-bound improvements, and 881/881 blank-bound certifications; Release `grassmannian-codes-1322-v1`), and **Stealth Radii** (20 unconditional Matérn-II + Turán certificates across 19 of 20 non-exact dims below Leech $\Lambda_{24}$ — all 19 live on MIT — plus 44 restricted-scope positive-bispectrum/lattice bounds; Release `stealth-radii-19dims-v1`) — alongside **44 certified Brouwer constant-weight code upper bounds** (`-1,139` codewords across $d = 6\text{--}14$, `constant-weight-codes/`, Release `constant-weight-codes-44-v2`, Zenodo DOI `10.5281/zenodo.25034254`), **22 classical Ramsey constructive lower bounds** (`ramsey-lower-bounds/`, Release `ramsey-lower-bounds-22-v1.1`, Zenodo DOI `10.5281/zenodo.25099774`), and an inviscid 1D gCLM study (`inviscid-gclm-blowup/`).

External peer review is pending. Every verifier checks its certificates from raw mathematical coefficients or coordinates without relying on any external solver, multiprecision library, or internal codebase.

[December 9 certificate review, corrected table values, and replay instructions](certificate-review/README.md) · [December 12 Forensic Inclusion & Exclusion Ledger](AUDIT_SUMMARY.md)

## At-a-Glance Index (All Certified Proof Packs, Papers & Releases)

| Proof Pack | Target Table | Certified Headline | Paper PDF & GitHub Release | Standalone C11 Verifier |
|---|---|---|---|---|
| [`harmonic-energy/`](harmonic-energy/) | [MIT Harmonic Energy](https://cohn.mit.edu/harmonic-energy/) | **Wave 20: 40 literal exact `*` global optimality proofs** ($S_{k+1}\perp O_r$: $n=5\text{--}31$ for $N=n+2$, $n=5\text{--}11$ for $N=n+3$, $n=5\text{--}9$ for $N=n+4$, $(6,11)$) + **1,597/1,597 (100%)** open MIT lower bounds: mean **`72.75%`** / median **`85.71%`** closed, $n=3$ Thomson **`51.84%`**, `150` $\ge 99.99\%$, `654` $\ge 90\%$, `1,246` $\ge 50\%$, `0` overshoots + **20** UB world records live on MIT | [`Harmonic-Energy-1597-preprint.pdf`](harmonic-energy/Harmonic-Energy-1597-preprint.pdf) · [`harmonic-energy-1597-v5`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v5) | `harmonic_energy_c11_verifier.c` (`--exact-opt` 40/40, unified `HEV1`+`H3B1`+`H4B1`+`H5B1`+`HLB1`, 212-bit QDI, `8/8` self-tests, **`44/44`** tamper) |
| [`spherical-codes/`](spherical-codes/) | [`spherical-codes.org`](https://spherical-codes.org/) | **6,474** brand-new Wave-8 strict improvements over live `spherical-codes.org` (2026-12-11) across all 30 dims $n=3\text{--}32$, $N \le 1024$ (`154` $\ge 10^{-3}$, `1,437` $\ge 10^{-4}$, `4,135` $\ge 10^{-6}$) | [`Spherical-Codes-6474-preprint.pdf`](spherical-codes/Spherical-Codes-6474-preprint.pdf) · [`spherical-codes-6474-v3`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/spherical-codes-6474-v3) · Zenodo [`10.5281/zenodo.25018944`](https://doi.org/10.5281/zenodo.25018944) | `spherical_code_c11_verifier.c` (`6,474/6,474`, `3/3` controls, `6/6` tamper) |
| [`kissing-upper-bounds/`](kissing-upper-bounds/) & [`kissing-lower-bounds/`](kissing-lower-bounds/) | [MIT Kissing Numbers](https://cohn.mit.edu/kissing-numbers/) (UB + LB) | **41/42** open UB dims improved (**100% of $d=6\text{--}48$**): **Waves 1–4b** `35/35` in $d=13\text{--}48$ (**all 35 live on MIT**, incl. Wave 4b `d=39, 44..48`, `-57,001,950`; [`wave4b/`](kissing-upper-bounds/wave4b/)) + **Wave 5** `6/6` in $d=6, 7, 9, 10, 11, 12$ (**`-10`** vs. live Dec 12 MIT; [`wave5/`](kissing-upper-bounds/wave5/)) + **4** archival constructive LB witnesses (`d=29, 35, 43, 45`) | [`Kissing-Numbers-Bounds-preprint.pdf`](paper/Kissing-Numbers-Bounds-preprint.pdf) · [`kissing-numbers-41ub-4lb-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/kissing-numbers-41ub-4lb-v2) · [`kissing-wave5-l2sos-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/kissing-wave5-l2sos-v1) | `verify_bv3.c`, `verify_bv3_v2.c`, `verify_bv3_v3.c`, `wave5/verify_l2sos_c11.c` (`7/7` soundness, `12/12` tamper), `kissing_lb_c11_verify.c` (`21/21` tamper) |
| [`sphere-packing-upper-bounds/`](sphere-packing-upper-bounds/) | [MIT Sphere Packing](https://cohn.mit.edu/sphere-packing/) (UB) | **37/39** open dims ($d=10\text{--}15, 17\text{--}23, 25\text{--}48$, incl. $d=10$ $m_r=2$) + $E_8$/Leech controls improving Cohn–de Laat–Salmon (2022) *(subsequently improved further on MIT by A. Kravatskiy, Dec 2026; retained as `--sp3-cert` stealth anchors)* | [`Sphere-Packing-Upper-Bounds-preprint.pdf`](sphere-packing-upper-bounds/Sphere-Packing-Upper-Bounds-preprint.pdf) · [`sphere-packing-37ub-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/sphere-packing-37ub-v1) | `verify_sp3.c`, `verify_sp3_v2.c` (`39/39`, `6/6` tamper) |
| [`grassmannian-codes/`](grassmannian-codes/) | [MIT Grassmannian Codes](https://cohn.mit.edu/grassmannian/) | **1,322** submitted entries: **17** LB records (**4** exact simplex closures), **13** dual-rank closures, **411** listed UB beats, **881/881** blank bounds (**33** 11-block 3-pt SDP beats on $\mathrm{Gr}(2,4)$) — live on MIT | [`Grassmannian-Codes-1322-preprint.pdf`](grassmannian-codes/Grassmannian-Codes-1322-preprint.pdf) · [`grassmannian-codes-1322-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/grassmannian-codes-1322-v1) | `verify_grassmannian.c` + `verify_grassmannian_kant.c` |
| [`stealth-radii/`](stealth-radii/) | [MIT Stealth Radii](https://cohn.mit.edu/stealth/) | **20** unconditional Matérn-II + Turán bounds across **19/20** non-exact dims below $\Lambda_{24}$ ($d=3\text{--}7, 9\text{--}22$, all **19** live on MIT) + **44** restricted-scope positive-bispectrum/lattice bounds ($d=3\text{--}48$) | [`Stealth-Radii-Bounds-preprint.pdf`](stealth-radii/Stealth-Radii-Bounds-preprint.pdf) · [`stealth-radii-19dims-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/stealth-radii-19dims-v1) | `stealth_c11_verifier.c` (`verify_stealth.sh`, `77/77`, `6/6` tamper) |
| [`constant-weight-codes/`](constant-weight-codes/) | [Brouwer `Andw.html`](https://aeb.win.tue.nl/codes/Andw.html) | **44** strict world records across $d = 6\text{--}14$ (**-1,139** codewords; 39 direct 212-bit QDI SDP + 5 chained Johnson) | [`constant-weight-codes-44-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/constant-weight-codes-44-v2) · Zenodo [`10.5281/zenodo.25034254`](https://doi.org/10.5281/zenodo.25034254) | `classical_codes_c11_verifier.c` (`verify_cw44.sh`, `4/4` + `3/3` tamper) + `verify_cw.c` |
| [`ramsey-lower-bounds/`](ramsey-lower-bounds/) | Classical Ramsey numbers | **22 constructive lower bounds**, including $R(4,4,6) \ge 207$ and $R(6,15) \ge 403$. Independent record-priority review is pending. | [`ramsey-lower-bounds-22-v1.1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/ramsey-lower-bounds-22-v1.1) · Zenodo [`10.5281/zenodo.25099774`](https://doi.org/10.5281/zenodo.25099774) | [Standalone C11 verifier](ramsey-lower-bounds/supplement/verification/verify_ramsey_standalone.c) |
| [I3322](paper/i3322/) | I3322 Bell inequality | **1,000 decimal places** for the quantum limit. Adding 24 rows certifies a gap of at least **2.4693800475 × 10⁻³⁸** between NPA levels five and six. | [Paper (PDF)](paper/i3322/I3322-interval-and-NPA-separation.pdf) · [Zenodo](https://doi.org/10.5281/zenodo.25138207) · [i3322-npa-v1](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/i3322-npa-v1) | [C11 verification instructions](paper/i3322/#quick-replay) |
| [`inviscid-gclm-blowup/`](inviscid-gclm-blowup/) | Inviscid 1D gCLM PDE | 12-digit enclosure $a_c \in (0.689066533700, 0.689066533702)$ + 492-patch continuous branch | [`calistra-inviscid-gclm-ac.tex`](paper/calistra-inviscid-gclm-ac.tex) | `verify_cblw1.c` |

---

## One-Command Offline Verification (Zero External Dependencies)

Every certificate and tamper-rejection test is verified offline with strict ISO C11 flags (`-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off`):

```sh
sh verify_all.sh                          # Wave 1 Kissing (16 dims) + gCLM (492 patches) + A(25,12,10)
sh verify_wave2_and_sp3.sh                # Wave 2 Kissing (9 dims) + SP3-CDS Controls (E_8, Leech) + Sphere Packing (33 dims)
sh verify_wave3.sh                        # Wave 3 Kissing (d = 28, 31, 38) + SP3-CDS Controls + Sphere Packing (d = 10, 45, 47, 48)
sh verify_wave4.sh                        # Wave 4 Kissing (10 new dims: d = 13, 16..19, 37, 40..43; -1,965,797 vs. live MIT)
sh verify_wave4b.sh                       # Wave 4b Kissing (6 dims: d = 39, 44..48; -57,001,950; completes 35/35 of d = 13..48)
sh verify_wave5.sh                        # Wave 5 Kissing (6 dims: d = 6, 7, 9..12; 4-pt L2-SOS; 7/7 soundness + 12/12 tamper)
sh stealth-radii/verify_stealth.sh        # 77 Stealth Radii certificates (10 controls + 23 unconditional Matern-II + 44 CDS3)
sh constant-weight-codes/verify_cw44.sh   # 51 .csdp1 (39 WR + 12 anchors) + 5 Johnson .cjhn1
sha256sum -c SHA256SUMS
```
*(See `harmonic-energy/README.md`, `spherical-codes/README.md`, `kissing-upper-bounds/wave4/README.md`, `kissing-upper-bounds/wave4b/README.md`, `kissing-upper-bounds/wave5/README.md`, `kissing-lower-bounds/README.md`, `grassmannian-codes/README.md`, and `ramsey-lower-bounds/` for their self-contained C11 verification scripts and per-directory `SHA256SUMS` manifests.)*

---

## 1a. Kissing-Number Upper Bounds — Wave 1 (`kissing-upper-bounds/`)
Comparison against Henry Cohn's public table of kissing-number bounds (`https://cohn.mit.edu/kissing-numbers/`, live snapshot verified December 8, 2026). Lower bounds shown for context match the December 8, 2026 MIT table.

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

## 1b. Kissing-Number Upper Bounds — Wave 2 & Wave 3 (`kissing-upper-bounds/wave2/`, `wave3/`)

All 9 Wave-2 certificates (`d=15, 27, 29, 30, 32..36`, combined `-87,199`) and all 3 Wave-3 certificates (`d=28, 31, 38`, combined `-154,932`) are live on Henry Cohn's MIT table (`[12]`/`[13]`) and pass `verify_bv3_v2.c` and `verify_bv3_v3.c`.

| Dim $d$ | Wave | Degree $d_{\mathrm{BV}}$ | Certified Real Upper | **Certified Int Upper** | Certificate File |
|---:|:---:|---:|---:|---:|---|
| 15 | 2 | 26 | `4851.733124` (`0x1.2f3bbadfcab18p+12`) | **4,851** | `wave2/certs/kissing_d15.cert.json` |
| 27 | 2 | 24 | `519809.210544` (`0x1.fba04d798e595p+18`) | **519,809** | `wave2/certs/kissing_d27.cert.json` |
| 28 | 3 | 24 | `749409.613589` (`0x1.6dec33a2861bbp+19`) | **749,409** | `wave3/certs/kissing_d28.cert.json` |
| 29 | 2 | 24 | `1073065.182243` (`0x1.05fa92ea7762dp+20`) | **1,073,065** | `wave2/certs/kissing_d29.cert.json` |
| 30 | 2 | 24 | `1535145.550195` (`0x1.76ca98cd991abp+20`) | **1,535,145** | `wave2/certs/kissing_d30.cert.json` |
| 31 | 3 | 24 | `2211182.602436` (`0x1.0deb74d1ca054p+21`) | **2,211,182** | `wave3/certs/kissing_d31.cert.json` |
| 32 | 2 | 24 | `3157062.450291` (`0x1.8162339a32374p+21`) | **3,157,062** | `wave2/certs/kissing_d32.cert.json` |
| 33 | 2 | 24 | `4488275.680831` (`0x1.11f14eb92bd2ap+22`) | **4,488,275** | `wave2/certs/kissing_d33.cert.json` |
| 34 | 2 | 24 | `6415039.446535` (`0x1.878afdc9406cp+22`) | **6,415,039** | `wave2/certs/kissing_d34.cert.json` |
| 35 | 2 | 24 | `9129495.857813` (`0x1.169c2fb733431p+23`) | **9,129,495** | `wave2/certs/kissing_d35.cert.json` |
| 36 | 2 | 24 | `12987549.207658` (`0x1.8c593a6a5229dp+23`) | **12,987,549** | `wave2/certs/kissing_d36.cert.json` |
| 38 | 3 | 24 | `26346940.055225` (`0x1.9205bc0e23345p+24`) | **26,346,940** | `wave3/certs/kissing_d38.cert.json` |

---

## 1b-2. Kissing-Number Upper Bounds — Wave 4 (`kissing-upper-bounds/wave4/`, 2026-12-11)

Ten new lossless dyadic Bachoc–Vallentin 3-point SDP certificates strictly improving Henry Cohn's live December 11, 2026 MIT table (`https://cohn.mit.edu/kissing-numbers/`) across $d = 13, 16, 17, 18, 19, 37, 40, 41, 42, 43$ (**-1,965,797** combined reduction). Every certificate independently passes `kissing-upper-bounds/wave3/verify_bv3_v3.c` (`sh verify_wave4.sh`, `10/10 PASS`, `e1 = 0`, exact fraction-free Bareiss $L D L^\top$ PD, `0` failures). See [`kissing-upper-bounds/wave4/README.md`](kissing-upper-bounds/wave4/README.md) and preprint [`paper/Kissing-Numbers-Bounds-preprint.pdf`](paper/Kissing-Numbers-Bounds-preprint.pdf) (Release [`kissing-numbers-29ub-4lb-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/kissing-numbers-29ub-4lb-v1)).

| Dim $d$ | Degree $d_{\mathrm{BV}}$ | Live MIT Upper (2026-12-11) | Previous Holder | Certified Real Upper | **Certified Int Upper** | Delta vs. Live MIT | Certificate File |
|---:|---:|---:|---|---:|---:|---:|---|
| **13** | 28 | 2,063 | Hashimoto (2026) | `2062.8790179154` (`0x1.01dc20ea2de65p+11`) | **2,062** | **-1** | `wave4/certs/kissing_d13.cert.json` |
| **16** | 28 | 7,313 | Cai–Jiang–Luo–Yu (2026) | `7312.1752411201` (`0x1.c902cdc9a1ff4p+12`) | **7,312** | **-1** | `wave4/certs/kissing_d16.cert.json` |
| **17** | 26 | 10,954 | Cai–Jiang–Luo–Yu (2026) | `10951.7621062856` (`0x1.563e18cb2e248p+13`) | **10,951** | **-3** | `wave4/certs/kissing_d17.cert.json` |
| **18** | 26 | 16,375 | Cai–Jiang–Luo–Yu (2026) | `16369.9875761178` (`0x1.ff8fe68e4ec13p+13`) | **16,369** | **-6** | `wave4/certs/kissing_d18.cert.json` |
| **19** | 26 | 24,372 | Cai–Jiang–Luo–Yu (2026) | `24368.0350341502` (`0x1.7cc023dffe05dp+14`) | **24,368** | **-4** | `wave4/certs/kissing_d19.cert.json` |
| **37** | 24 | 18,498,316 | Leijenhorst–de Laat (2024) | `18346983.8660990410` (`0x1.17f3e7ddb8aabp+24`) | **18,346,983** | **-151,333** | `wave4/certs/kissing_d37.cert.json` |
| **40** | 24 | 53,589,200 | Leijenhorst–de Laat (2024) | `53564135.4667512551` (`0x1.98a973bbbe815p+25`) | **53,564,135** | **-25,065** | `wave4/certs/kissing_d40.cert.json` |
| **41** | 24 | 76,287,040 | Leijenhorst–de Laat (2024) | `76092464.4032221437` (`0x1.22450c19ce644p+26`) | **76,092,464** | **-194,576** | `wave4/certs/kissing_d41.cert.json` |
| **42** | 24 | 108,404,055 | Leijenhorst–de Laat (2024) | `106919591.0995575190` (`0x1.97dda9c65f268p+26`) | **106,919,591** | **-1,484,464** | `wave4/certs/kissing_d42.cert.json` |
| **43** | 22 | 153,813,582 | Leijenhorst–de Laat (2024) | `153703238.9727782011` (`0x1.252a68df20ffcp+27`) | **153,703,238** | **-110,344** | `wave4/certs/kissing_d43.cert.json` |

---

## 1b-3. Kissing-Number Upper Bounds — Wave 4b (`kissing-upper-bounds/wave4b/`, 2026-12-12)

Six lossless dyadic Bachoc–Vallentin 3-point SDP certificates completing **35 / 35 (100%)** of all open dimensions in $d = 13\text{--}48$ (excluding exact $\Lambda_{24}$ at $d = 24$), strictly lowering live December 12, 2026 MIT bounds across $d = 39, 44, 45, 46, 47, 48$ (**-57,001,950** combined reduction). All 6 independently pass `kissing-upper-bounds/wave3/verify_bv3_v3.c` (`sh verify_wave4b.sh`, `6/6 PASS`, `e1 = 0`, `0` failures). See [`kissing-upper-bounds/wave4b/README.md`](kissing-upper-bounds/wave4b/README.md).

| Dim $d$ | Degree $d_{\mathrm{BV}}$ | Live MIT Upper (2026-12-12) | Previous Holder | Certified Real Upper | **Certified Int Upper** | Delta vs. Live MIT | Certificate File |
|---:|---:|---:|---|---:|---:|---:|---|
| **39** | 24 | 37,826,766 | Leijenhorst–de Laat (2024) | `37486355.3181025833` (`0x1.1dff89a8b795ep+25`) | **37,486,355** | **-340,411** | `wave4b/certs/kissing_d39.cert.json` |
| **44** | 24 | 220,788,272 | Leijenhorst–de Laat (2024) | `219273067.8126287162` (`0x1.a23aed7a010dfp+27`) | **219,273,067** | **-1,515,205** | `wave4b/certs/kissing_d44.cert.json` |
| **45** | 22 | 316,735,249 | Leijenhorst–de Laat (2024) | `313338129.9879698157` (`0x1.2ad2911fceb97p+28`) | **313,338,129** | **-3,397,120** | `wave4b/certs/kissing_d45.cert.json` |
| **46** | 22 | 441,900,184 | Leijenhorst–de Laat (2024) | `432000814.4827328324` (`0x1.9bfcf2e7b9461p+28`) | **432,000,814** | **-9,899,370** | `wave4b/certs/kissing_d46.cert.json` |
| **47** | 22 | 621,658,419 | Leijenhorst–de Laat (2024) | `600426299.9026356936` (`0x1.1e4e39df38991p+29`) | **600,426,299** | **-21,232,120** | `wave4b/certs/kissing_d47.cert.json` |
| **48** | 24 | 867,897,072 | Leijenhorst–de Laat (2024) | `847279348.7721323967` (`0x1.9403a7a62d53cp+29`) | **847,279,348** | **-20,617,724** | `wave4b/certs/kissing_d48.cert.json` |

---

## 1b-4. Kissing-Number Upper Bounds — Wave 5 (`kissing-upper-bounds/wave5/`, 2026-12-12)

Six unrestricted whole-domain 4-point Lasserre Level-2 + exact 2-pole $O(d-2)$ sum-of-squares proofs (`.cl2c`, hosted on Release [`kissing-wave5-l2sos-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/kissing-wave5-l2sos-v1)) strictly lowering live December 12, 2026 MIT bounds across all six open low dimensions $d = 6, 7, 9, 10, 11, 12$ (**-10** vs. live Dec 12 MIT), verified end-to-end by the new standalone zero-dependency strict ISO C11 verifier `kissing-upper-bounds/wave5/verify_l2sos_c11.c` (`sh verify_wave5.sh`, `7/7` soundness PASS, `6/6` certs PASS with zero-bump strict PD, `12/12` tamper rejection PASS). Together with Waves 1–4b, Calistra holds standalone C11-verified improvements on **41 / 42 open dimensions in $d = 5\text{--}48$ (100% of $d = 6\text{--}48$)**. See [`kissing-upper-bounds/wave5/README.md`](kissing-upper-bounds/wave5/README.md).

| Dim $d$ | Degrees $(d_1, d_2, \delta)$ | Live MIT Upper (2026-12-12) | Previous Holder | Certified Real Upper | **Certified Int Upper** | Delta vs. Live MIT | Release Asset (`kissing-wave5-l2sos-v1`) |
|---:|:---:|---:|---|---:|---:|---:|---|
| **6** | `(16, 20, 20)` | 76 | Tomar (2026) | `75.880647385375` (`0x1.2f85c86d9df97p+6`) | **75** | **-1** | `kissing_d6.cl2c` |
| **7** | `(16, 20, 20)` | 132 | Tomar (2026) | `130.826607114026` (`0x1.05a7390c32c3ep+7`) | **130** | **-2** | `kissing_d7.cl2c` |
| **9** | `(16, 20, 20)` | 363 | Machado–de Oliveira Filho (2018) | `361.904300245700` (`0x1.69e780388d0c5p+8`) | **361** | **-2** | `kissing_d9.cl2c` |
| **10** | `(16, 22, 22)` | 552 | Nyam-Osor (2026) | `550.363481122924` (`0x1.132e868ca7d6p+9`) | **550** | **-2** | `kissing_d10.cl2c` |
| **11** | `(16, 20, 20)` | 867 | Nyam-Osor (2026) | `866.208403571153` (`0x1.b11aacf7dd3c9p+9`) | **866** | **-1** | `kissing_d11.cl2c` |
| **12** | `(16, 22, 22)` | 1,354 | Cai–Jiang–Luo–Yu (2026) | `1352.545118997911` (`0x1.5222e33acb1d3p+10`) | **1,352** | **-2** | `kissing_d12.cl2c` |

---

## 1c. Sphere Packing Density Upper Bounds (`sphere-packing-upper-bounds/`)

**37 exact 106-bit Double-Double Cohn–de Laat–Salmon 3-point SDP certificates** (`calistra-sp3-cds-v1`) across $d = 10\text{--}15,\, 17\text{--}23,\, 25\text{--}48$ (including the first multi-shell $m_r = 2$ certificate at $d = 10$) plus exact lattice soundness controls **$E_8$ ($d = 8$)** and **Leech ($\Lambda_{24}$, $d = 24$)**. All **37** certificates improved Cohn–de Laat–Salmon (2022) and were incorporated on Henry Cohn's MIT Sphere Packing table ([`https://cohn.mit.edu/sphere-packing/`](https://cohn.mit.edu/sphere-packing/)) prior to subsequent independent improvements by A. Kravatskiy (December 2026); all **39/39** certificates pass post-Dec 9 review `verify_sp3_v2.c` (`234/234` tamper rejections) and serve as the chained `--sp3-cert` packing anchors for our unconditional Stealth Radii bounds in $d=11\text{--}15, 17\text{--}22$. See [`Sphere-Packing-Upper-Bounds-preprint.pdf`](sphere-packing-upper-bounds/Sphere-Packing-Upper-Bounds-preprint.pdf), Release [`sphere-packing-37ub-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/sphere-packing-37ub-v1), [Replay endpoints](sphere-packing-upper-bounds/replay_endpoints.tsv), and [December 9 certificate review](certificate-review/README.md).

---

## 2. Pure-Inviscid 1D gCLM Self-Similar PDE Blowup (`inviscid-gclm-blowup/`)

Outward-rounded weighted-$H^1$ radii-polynomial proof bundles (`.cblw1`) for the pure inviscid ($\nu = 0$) generalized Constantin–Lax–Majda equation $\omega_t + a u \omega_x = \omega u_x$, $u_x = \mathcal{H}(\omega)$, $u(0,t) = 0$: conditional on local well-posedness in the weighted space, `inviscid_ac_lo.cblw1`, `inviscid_ac_hi.cblw1`, and `inviscid_ac_bridge.cblw1` enclose at least one zero $a_c \in (0.689066533700,\,0.689066533702)$, accompanied by `492/492` glued patches on $[0.58, 0.70]$ (`verify_cblw1.c`). The Lean export `inviscid_ac_bridge.lean4export.jsonl` encodes only the final scalar contraction inequalities.

---

## 3. Constant-Weight Code Upper Bounds (`constant-weight-codes/`)

**44 strictly improved open `A(n, d, w)` upper bounds** (**-1,139 codewords** across $d \in \{6, 8, 10, 12, 14\}$) against Prof. Andries E. Brouwer’s live constant-weight table ([`Andw.html`](https://aeb.win.tue.nl/codes/Andw.html)), verified offline in 212-bit QDI by `constant-weight-codes/classical_codes_c11_verifier.c` (`sh constant-weight-codes/verify_cw44.sh`, Release [`constant-weight-codes-44-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/constant-weight-codes-44-v2), Zenodo DOI [`10.5281/zenodo.25034254`](https://doi.org/10.5281/zenodo.25034254)). See [`constant-weight-codes/README.md`](constant-weight-codes/README.md).

---

## 4. Papers & Forensic Audit Documentation

- **Quantum nonlocality.** Chance Kremer, [*A thousand-place interval for I3322 and a strict step in the NPA hierarchy*](paper/i3322/I3322-interval-and-NPA-separation.pdf). [LaTeX](paper/i3322/main.tex) · [DOI 10.5281/zenodo.25138207](https://doi.org/10.5281/zenodo.25138207)
- `AUDIT_SUMMARY.md` — Complete forensic inclusion & exclusion ledger updated **2026-12-12 UTC** across all six Henry Cohn tables, constant-weight codes, classical Ramsey lower bounds, and inviscid 1D gCLM.
- `certificate-review/README.md` — December 9 certificate review, corrected table values, FLINT/Arb checks, and replay instructions.
- **Six standalone compiled PDF preprints** (with `.tex` sources and `.zenodo.json` metadata):
  1. [`harmonic-energy/Harmonic-Energy-1597-preprint.pdf`](harmonic-energy/Harmonic-Energy-1597-preprint.pdf)
  2. [`spherical-codes/Spherical-Codes-6474-preprint.pdf`](spherical-codes/Spherical-Codes-6474-preprint.pdf)
  3. [`paper/Kissing-Numbers-Bounds-preprint.pdf`](paper/Kissing-Numbers-Bounds-preprint.pdf)
  4. [`sphere-packing-upper-bounds/Sphere-Packing-Upper-Bounds-preprint.pdf`](sphere-packing-upper-bounds/Sphere-Packing-Upper-Bounds-preprint.pdf)
  5. [`grassmannian-codes/Grassmannian-Codes-1322-preprint.pdf`](grassmannian-codes/Grassmannian-Codes-1322-preprint.pdf)
  6. [`stealth-radii/Stealth-Radii-Bounds-preprint.pdf`](stealth-radii/Stealth-Radii-Bounds-preprint.pdf)

---

## 5. Minimal Harmonic Energy World Records & Wave-19 Complete 1,597-Row Lower Bounds (`harmonic-energy/`)

- **Wave-19 Complete `1,597 / 1,597` Certified Lower Bounds (Release [`harmonic-energy-1597-v4`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v4), preprint [`Harmonic-Energy-1597-preprint.pdf`](harmonic-energy/Harmonic-Energy-1597-preprint.pdf), superseding Wave-18 `harmonic-energy-1597-v3`):** Rigorous offline C11-verified higher-point semidefinite lower bounds strictly beating 106-bit DDI two-point Delsarte across **100% (`1,597 / 1,597`)** of open rows in $n = 3\text{--}32$ of Henry Cohn's live MIT table (`https://cohn.mit.edu/harmonic-energy/`):
  - **Mean gap closed:** `50.57%` (Wave 11) $\to$ `64.34%` (Wave 18) $\to$ **`72.63%`** (Wave 19, **`+8.29%`**) | **Median gap closed:** `53.21%` $\to$ `80.48%` $\to$ **`85.65%`** (**`+5.17%`**)
  - **Classical $n = 3$ Thomson problem (`241` rows):** `4.40%` $\to$ **`51.07%`** (**`+46.67%`**, `226` rows improved, `39` $\ge 90\%$, `118` $\ge 50\%$, peak `(3, 256)` jumping from `0.04%` to **`94.68%`**!)
  - **Near-tight lower bounds ($\ge 99.99\%$ of 2-point gap closed):** **`149`** (`5` within `1e-12`, `67` within `1e-9`, `119` within `1e-6`, `149` within `1e-4`; reported strictly as verified lower bounds $L_{\mathrm{C11}} \le E_{\min}(n, N)$)
  - **Distribution:** `308` $\ge 99\%$, `380` $\ge 98\%$, `495` $\ge 95\%$, `652` $\ge 90\%$, `926` $\ge 75\%$, `1,244` $\ge 50\%$ (`< 50%` slashed to `353`).
  - Backed by **`58` `H3B1` + `234` `H4B1` + `894` `H5B1` + `411` `HLB1` = `1,597`** certificates, introducing the standalone Two-Point Delsarte Excess Cap Exclusion Theorem (`sub_mode = 4`) and 212-bit outward quad-double interval (QDI) Gegenbauer tables (`deg1D <= 64`) in `harmonic-energy/harmonic_energy_c11_verifier.c` (`477/477` Wave-19 upgrades PASS, `8/8` self-tests, `38/38` tamper rejections, `0` unsound, `sh harmonic-energy/verify_mit_1597_wave19.sh`).
- **20 Upper-Bound World-Record Configurations (`HEV1`, `certificates/*.hev1.txt`):** All 20 records across $n \in \{7, 10, 11, 12, 16, 17, 18, 20, 21, 32\}$ are already incorporated live on Henry Cohn's MIT table (`[28]`/`[29]`). See [`harmonic-energy/README.md`](harmonic-energy/README.md).

---

## 6. Constructive Kissing-Number Lower Bounds (`kissing-lower-bounds/`)

Four constructive kissing-number lower-bound witnesses independently verified from exact integer/hex-float files by `kissing-lower-bounds/kissing_lb_c11_verify.c` (`D4`, `E8`, `Leech24` controls + `21/21` active `--tamper-test` rejection; see [`kissing-lower-bounds/README.md`](kissing-lower-bounds/README.md)):

| Dim $d$ | Baseline MIT Lower Bound (2026-12-10) | **Calistra Certified Lower Bound** | Gain | Live MIT Status (2026-12-12) | Certificate File |
|---:|---:|---:|---:|---|---|
| **29** | `232,272` | **`232,298`** | **`+26`** | Superseded on MIT by Kravatskiy (`232,515`, `[9]`) | `kissing-lower-bounds/certs/klb_d29_232298.cklb1.txt` |
| **35** | `415,373` | **`415,374`** *(antipodal)* | **`+1`** | Superseded on MIT by Kravatskiy (`415,384`, `[9]`) | `kissing-lower-bounds/certs/klb_d35_415374.cklb1.txt` |
| **43** | `2,921,074` | **`2,921,076`** | **`+2`** | Superseded on MIT by Kravatskiy (`2,921,383`, `[9]`) | `kissing-lower-bounds/certs/klb_d43_2921076.cklb1.txt` |
| **45** | `7,655,249` | **`7,655,896`** *(P_48m $\sqrt{3} D_4$)* | **`+647`** | Superseded on MIT by Kravatskiy (`7,655,929`, `[9]`) | `kissing-lower-bounds/certs/klb_d45_7655896.cklb1.txt` |

---

## 7. Spherical Codes (`spherical-codes/`)

**Wave 8: 6,474 brand-new certified strict improvements** over live [`spherical-codes.org`](https://spherical-codes.org/) (fetched **2026-12-11 UTC**, strictly beating live non-Kremer rows by $\Delta \le -10^{-11}$) across **all 30 dimensions ($n = 3\text{--}32$, $N \le 1024$)**, including `3` records at $|\Delta| \ge 10^{-2}$ (peak `-1.147e-02` at `n=13, N=395`), `154` at $|\Delta| \ge 10^{-3}$, `1,437` at $|\Delta| \ge 10^{-4}$, `4,135` at $|\Delta| \ge 10^{-6}$, and `5,022` at $|\Delta| \ge 10^{-9}$, all independently verified `6,474/6,474 PASS` by hardened `spherical-codes/spherical_code_c11_verifier.c` (`3/3` controls, `6/6` active tamper rejections). Preprint [`Spherical-Codes-6474-preprint.pdf`](spherical-codes/Spherical-Codes-6474-preprint.pdf), ready-to-ingest plain `<n>/<N>.csv` archives (`1,437`, `4,135`, and all `6,474`), and full 106-bit DD `.csc1` archives are attached to Release [`spherical-codes-6474-v3`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/spherical-codes-6474-v3) (Zenodo concept DOI [`10.5281/zenodo.25018944`](https://doi.org/10.5281/zenodo.25018944)). See [`spherical-codes/README.md`](spherical-codes/README.md).

---

## 8. Grassmannian Codes (`grassmannian-codes/`)

**1,322 entries submitted for comparison** with Henry Cohn's MIT Grassmannian Codes table ([`https://cohn.mit.edu/grassmannian/`](https://cohn.mit.edu/grassmannian/), live refs `[32]`/`[33]`): **17** strict lower-bound packings (`verify_grassmannian.c`), **4** exact simplex attainment proofs ($\mathrm{Gr}(3,6)\,N{=}17$, $\mathrm{Gr}(3,7)\,N{=}23$, $\mathrm{Gr}(2,10)\,N{=}28$, $\mathrm{Gr}(2,16)\,N{=}49$, `verify_grassmannian_kant.c`), **13** exact dual-rank closures (`PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md`), **411** strict improvements over listed upper bounds ($n = 1\text{--}4$), and **881/881** blank-bound certifications (incl. **33** $\mathrm{Gr}(2,4)$ 3-point SDP sharpenings). Preprint [`Grassmannian-Codes-1322-preprint.pdf`](grassmannian-codes/Grassmannian-Codes-1322-preprint.pdf), Release [`grassmannian-codes-1322-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/grassmannian-codes-1322-v1). See [`grassmannian-codes/README.md`](grassmannian-codes/README.md).

---

## 9. Stealth Radii Upper Bounds (`stealth-radii/`)

Standalone 106-bit DD and 212-bit QD certified upper bounds compared against Henry Cohn's live MIT Stealth Radii table ([`https://cohn.mit.edu/stealth/`](https://cohn.mit.edu/stealth/), live ref `[13]`): **20** unconditional Matérn-II + Turán certificates across **19/20** non-exact dims below Leech $\Lambda_{24}$ ($d = 3\text{--}7,\, 9\text{--}22$, all **19** live on MIT) + **3** controls ($d=1, 2, 8$), alongside **44/44** explicitly scoped restricted-scope (`lattices_and_positive_bispectrum`) bounds + **10** controls (`stealth_c11_verifier.c`, `sh stealth-radii/verify_stealth.sh`, `77/77 PASS`, `462/462` tamper). Preprint [`Stealth-Radii-Bounds-preprint.pdf`](stealth-radii/Stealth-Radii-Bounds-preprint.pdf), Release [`stealth-radii-19dims-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/stealth-radii-19dims-v1). See [`stealth-radii/README.md`](stealth-radii/README.md).

---

## 2026-12-12 Kissing-Number Upper Bounds Update (Waves 4b & 5 — 41/42 Open Dims $d = 6\text{--}48$ C11 Verified)

1. **Kissing-Number Upper Bounds Wave 4b (`kissing-upper-bounds/wave4b/`, `verify_wave4b.sh`):** Added the final 6 standalone C11-verified BV3 certificates in $d = 13\text{--}48$ (`d = 39 <= 37,486,355`, `44 <= 219,273,067`, `45 <= 313,338,129`, `46 <= 432,000,814`, `47 <= 600,426,299`, `48 <= 847,279,348`, combined **`-57,001,950`** vs. live Dec 12 MIT), all `6/6 PASS` (`e1 = 0`) with `verify_bv3_v3.c`, completing **35 / 35 (100%)** of all open dimensions in $d = 13\text{--}48$.
2. **Kissing-Number Upper Bounds Wave 5 (`kissing-upper-bounds/wave5/`, `verify_wave5.sh`, Release `kissing-wave5-l2sos-v1`):** Published standalone zero-dependency strict ISO C11 whole-domain 4-point L2-SOS verifier `verify_l2sos_c11.c` (`7/7` soundness PASS, `12/12` tamper PASS) and verified all 6 low-dimensional whole-domain proofs (`d = 6 <= 75`, `7 <= 130`, `9 <= 361`, `10 <= 550`, `11 <= 866`, `12 <= 1,352`, combined **`-10`** vs. live Dec 12 MIT, zero-bump strict PD), bringing total standalone C11-verified kissing-number upper-bound coverage to **41 / 42 open dimensions (100% of $d = 6\text{--}48$)**.

## 2026-12-12 Harmonic Energy Wave 19 & Complete 6-Area Preprint / Release Pack

1. **Minimal Harmonic Energy Wave 19 (`harmonic-energy/`, Release `harmonic-energy-1597-v4`):** Upgraded `harmonic_energy_c11_verifier.c` with 212-bit outward quad-double interval (QDI) Gegenbauer table construction (`deg1D <= 64`), standalone Delsarte-excess cap exclusion (`sub_mode = 4`), optional ISO C11 `<threads.h>` parallel verification, and `38/38` active tamper checks. Verified all `477/477` Wave-19 upgrade certificates (`230 H5B1 + 247 HLB1`), raising 1,597-row mean gap closure `64.34% -> 72.63%`, median `80.48% -> 85.65%`, and the classical $n=3$ Thomson problem `4.40% -> 51.07%` (peaking at `94.68%` for $N=256$). Two marginal `.h5b1` candidates (`w19_n3_N219`, `w19_n3_N252`) failed `ERR_CAP_EXCLUSION` and were strictly excluded.
2. **Six Publication-Grade Preprints & Tagged GitHub Releases:** Added compiled PDF preprints, LaTeX sources, and `.zenodo.json` descriptors across all six Henry Cohn geometry areas, linked to tagged GitHub Releases `harmonic-energy-1597-v4`, `spherical-codes-6474-v3`, `kissing-numbers-29ub-4lb-v1`, `sphere-packing-37ub-v1`, `grassmannian-codes-1322-v1`, and `stealth-radii-19dims-v1`.
3. **Live Table Disclosure Updates:** Updated Sphere Packing notes to record A. Kravatskiy's subsequent December 2026 improvements on `cohn.mit.edu/sphere-packing/` and noted the canonical Spherical Codes Zenodo concept DOI `10.5281/zenodo.25018944`.

## 2026-12-11 Henry Cohn Tables Update (Kissing Wave 4, Harmonic Wave 18, Spherical Codes Wave 8)

1. **Kissing-Number Upper Bounds Wave 4 (`kissing-upper-bounds/wave4/`, `verify_wave4.sh`):** Added 10 new C11-verified BV3 certificates (`d = 13, 16, 17, 18, 19, 37, 40, 41, 42, 43`, `-1,965,797` vs. live Dec 11 MIT table), all verified `10/10 PASS` (`e1 = 0`) with `verify_bv3_v3.c`.
2. **Minimal Harmonic Energy Wave 18 (`harmonic-energy/`, Release `harmonic-energy-1597-v3`):** Unified-verified all `1,597 / 1,597` open MIT lower bounds (median `53.21% -> 80.48%`, mean `50.57% -> 64.34%`, `149` rows `>= 99.99%` gap closed).
3. **Spherical Codes Wave 8 (`spherical-codes/`, Release `spherical-codes-6474-v3`):** Hardened `spherical_code_c11_verifier.c` (`volatile` EFT barriers, `lo_lim = 2^-450`, `6/6` tamper rejections) and certified `6,474 / 6,474` brand-new spherical codes strictly beating live `spherical-codes.org` (2026-12-11 UTC) across all 30 dimensions.

## 2026-12-09 Arithmetic Rigor & Proof-Documentation Update (Following Henry Cohn's Review)

1. **Sphere-packing verifiers (`sphere-packing-upper-bounds/verify_sp3.c` and `verify_sp3_v2.c`):** Fixed `ddi_div` with exact Knuth `TwoSum` + EFT `ddi_abs_lo(b)` and strict outward bounds in `iv_exp_pt`/`iv_log_pt`, plus startup `--self-test` (`39/39 PASS` on `verify_sp3_v2.c`, `35/35 PASS` on `verify_sp3.c`, `6/6` tamper).
2. **Stealth-radius verifier (`stealth-radii/stealth_c11_verifier.c`):** Fixed `qdi_lo_qd` with exact `nextafter`/EFT lower-endpoint loop, upgraded `ddi_add`/`ddi_mul`/`ddi_div` to exact Knuth EFT + `ddi_abs_lo`, hardened `qdi_exp_neg` and 4-limb positivity checks, plus startup `--self-test` (`77/77 PASS`, `6/6` tamper).
3. **Grassmannian exact closures & simplex attainment proofs (`grassmannian-codes/PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md`):** Complete self-contained proofs for all 13 exact dual-rank closures and all 4 exact simplex-bound attainment cases (`4/4 PASS` by `verify_grassmannian_kant.c`).
