# Calistra Labs — Independently Verified Mathematical Proof Certificates

Exact kissing-number certificates (Wave 1: 16 dims `d = 12..23, 25..27, 29`; Wave 2: 9 further improvements `d = 15, 27, 29, 30, 32..36`; Wave 3: 3 further improvements `d = 28, 31, 38`), **37 sphere packing density upper-bound certificates** (`d = 10..15, 17..23, 25..48` plus exact `E_8` and `Leech` soundness controls), a 212-bit outward-rounded constant-weight coding upper-bound proof (`A(25, 12, 10) <= 35`), and a computer-assisted study of the inviscid 1D gCLM equation are accompanied by strict ISO C11 verifiers compiled with `-std=c11 -pedantic-errors -Wall -Wextra -Werror`.

External peer review is pending. Every verifier checks its certificates from raw mathematical coefficients without relying on any external solver, multiprecision library, or internal codebase.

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
5. **Constant-Weight Code Upper Bound `A(25, 12, 10) <= 35` (`constant-weight-codes/`)** —
   Outward-rounded 212-bit Quad-Double (Rump-QDI) 4-point Polak $B_4$ + 3-point $M_0$ + Dual-Hahn SDP certificate (`666` PSD blocks, `2,228` quadruple orbits, `outward_U = 35.497762636581`, `pen = 0.00e+00`, `minPD = 2.03e-14`), tightening the 13-year-old live bound $A(25, 12, 10) \le 36$ (Kim & Toan, 2013) on Andries Brouwer’s constant-weight table (`Andw.html`, verified Dec 8, 2026) to **$A(25, 12, 10) \le 35$**. Verified from raw `(n, d, w) = (25, 12, 10)` with from-scratch Terwilliger / Dual-Hahn constraint regeneration and 4/4 active tamper rejection by `constant-weight-codes/verify_cw.c`.

---

## One-Command Offline Verification (Zero External Dependencies)

Every certificate and tamper-rejection test is verified offline with strict ISO C11 flags (`-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror`):

```sh
sh verify_all.sh              # Wave 1 Kissing (16 dims) + gCLM (492 patches) + A(25,12,10)
sh verify_wave2_and_sp3.sh    # Wave 2 Kissing (9 dims) + SP3-CDS Controls (E_8, Leech) + Sphere Packing (33 dims)
sh verify_wave3.sh            # Wave 3 Kissing (d = 28, 31, 38) + SP3-CDS Controls + Sphere Packing (d = 10, 45, 47, 48)
sha256sum -c SHA256SUMS
```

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
| **$E_8$** | 8 | `0.2536695079010480` | **`<= 0.2536731562154692`** | `+0.0014%` | `0.442 s` | `controls/sp3_d8_E8_control.cert.json` |
| **Leech ($\Lambda_{24}$)** | 24 | `0.0019295743094039` | **`<= 0.0019299999602681`** | `+0.0221%` | `2.365 s` | `controls/sp3_d24_Leech_control.cert.json` |

### 37 Certified Improvements Over Live MIT Sphere Packing Table (`sphere-packing-upper-bounds/certs/`)

| Dim $d$ | Radial $D$ | Angular $d_{\mathrm{ang}}$ | Live MIT Upper (2026-12-08) | **Calistra Certified Upper** | Improvement vs MIT | Certificate File |
|---:|---:|---:|---:|---:|---:|---|
| 10 *(mr=2)* | 75 | 22 | `0.1433302815657680` | **`<= 0.1432401675075373`** | **-0.063%** | `certs/sp3_d10.cert.json` |
| 11 | 65 | 18 | `0.1066389960195138` | **`<= 0.1065561531045340`** | **-0.078%** | `certs/sp3_d11.cert.json` |
| 12 | 65 | 20 | `0.0795031060367749` | **`<= 0.0793389817999040`** | **-0.206%** | `certs/sp3_d12.cert.json` |
| 13 | 65 | 20 | `0.0599050256891010` | **`<= 0.0598323217401140`** | **-0.121%** | `certs/sp3_d13.cert.json` |
| 14 | 75 | 22 | `0.0450033823476154` | **`<= 0.0449209907001490`** | **-0.183%** | `certs/sp3_d14.cert.json` |
| 15 | 75 | 22 | `0.0336716025337935` | **`<= 0.0336657028159511`** | **-0.018%** | `certs/sp3_d15.cert.json` |
| 17 | 65 | 22 | `0.0180350458939927` | **`<= 0.0179834870213875`** | **-0.286%** | `certs/sp3_d17.cert.json` |
| 18 | 65 | 24 | `0.0129448437166614` | **`<= 0.0129160045360696`** | **-0.223%** | `certs/sp3_d18.cert.json` |
| 19 | 75 | 24 | `0.0092288097047995` | **`<= 0.0092040013724021`** | **-0.269%** | `certs/sp3_d19.cert.json` |
| 20 | 75 | 24 | `0.0066415952330928` | **`<= 0.0066080331998654`** | **-0.505%** | `certs/sp3_d20.cert.json` |
| 21 | 75 | 26 | `0.0048577138816471` | **`<= 0.0048269547436155`** | **-0.633%** | `certs/sp3_d21.cert.json` |
| 22 | 75 | 26 | `0.0035915037511633` | **`<= 0.0035749080323968`** | **-0.462%** | `certs/sp3_d22.cert.json` |
| 23 | 75 | 26 | `0.0026052022977356` | **`<= 0.0025909556806283`** | **-0.547%** | `certs/sp3_d23.cert.json` |
| 25 | 65 | 26 | `0.0013610778701900` | **`<= 0.0013556056015475`** | **-0.402%** | `certs/sp3_d25.cert.json` |
| 26 | 65 | 26 | `0.0009611938430224` | **`<= 0.0009550113060014`** | **-0.643%** | `certs/sp3_d26.cert.json` |
| 27 | 65 | 26 | `0.0006737405591167` | **`<= 0.0006692239232259`** | **-0.670%** | `certs/sp3_d27.cert.json` |
| 28 | 65 | 28 | `0.0004715016967219` | **`<= 0.0004672733476961`** | **-0.897%** | `certs/sp3_d28.cert.json` |
| 29 | 65 | 28 | `0.0003330455816769` | **`<= 0.0003308007052043`** | **-0.674%** | `certs/sp3_d29.cert.json` |
| 30 | 65 | 28 | `0.0002390287063513` | **`<= 0.0002375505559665`** | **-0.618%** | `certs/sp3_d30.cert.json` |
| 31 | 65 | 28 | `0.0001725305850576` | **`<= 0.0001721043340505`** | **-0.247%** | `certs/sp3_d31.cert.json` |
| 32 | 65 | 28 | `0.0001227597021319` | **`<= 0.0001224026184925`** | **-0.291%** | `certs/sp3_d32.cert.json` |
| 33 | 65 | 30 | `0.0000890871966911` | **`<= 0.0000890111369180`** | **-0.085%** | `certs/sp3_d33.cert.json` |
| 34 | 65 | 30 | `0.0000632541986623` | **`<= 0.0000631761789111`** | **-0.123%** | `certs/sp3_d34.cert.json` |
| 35 | 85 | 32 | `0.0000439109200365` | **`<= 0.0000437378593764`** | **-0.394%** | `certs/sp3_d35.cert.json` |
| 36 | 85 | 32 | `0.0000304949047534` | **`<= 0.0000304132999673`** | **-0.268%** | `certs/sp3_d36.cert.json` |
| 37 | 85 | 32 | `0.0000209426592470` | **`<= 0.0000208879991234`** | **-0.261%** | `certs/sp3_d37.cert.json` |
| 38 | 85 | 34 | `0.0000145182018536` | **`<= 0.0000145026052080`** | **-0.107%** | `certs/sp3_d38.cert.json` |
| 39 | 85 | 34 | `0.0000102200707605` | **`<= 0.0000102113765528`** | **-0.085%** | `certs/sp3_d39.cert.json` |
| 40 | 85 | 34 | `0.0000073056578108` | **`<= 0.0000073040838691`** | **-0.022%** | `certs/sp3_d40.cert.json` |
| 41 | 85 | 36 | `0.0000051253080589` | **`<= 0.0000051248137288`** | **-0.010%** | `certs/sp3_d41.cert.json` |
| 42 | 85 | 36 | `0.0000036195942903` | **`<= 0.0000036171520544`** | **-0.067%** | `certs/sp3_d42.cert.json` |
| 43 | 85 | 36 | `0.0000026096189902` | **`<= 0.0000026024976074`** | **-0.273%** | `certs/sp3_d43.cert.json` |
| 44 | 95 | 38 | `0.0000018326064498` | **`<= 0.0000018263411403`** | **-0.342%** | `certs/sp3_d44.cert.json` |
| 45 | 95 | 38 | `0.0000012613300683` | **`<= 0.0000012602037664`** | **-0.089%** | `certs/sp3_d45.cert.json` |
| 46 | 95 | 38 | `0.0000008712449980` | **`<= 0.0000008712246778`** | **-0.002%** | `certs/sp3_d46.cert.json` |
| 47 | 95 | 38 | `0.0000005937695380` | **`<= 0.0000005915291370`** | **-0.377%** | `certs/sp3_d47.cert.json` |
| 48 | 95 | 44 | `0.0000004069146857` | **`<= 0.0000004066849937`** | **-0.056%** | `certs/sp3_d48.cert.json` |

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

## 3. Constant-Weight Code Upper Bound `A(25, 12, 10) <= 35` (`constant-weight-codes/`)

| Instance | Live Brouwer Table (`Andw.html`, Dec 8, 2026) | **Calistra Certified Bound** | Formulation | Independent C11 Certificate |
|---|---|---|---|---|
| **`A(25, 12, 10)`** | `<= 36` (Kim & Toan, 2013) | **`<= 35`** (`outward_U = 35.497762636581`) | 4-pt Polak $B_4$ + 3-pt $M_0$ + Dual-Hahn (`666` blocks, `2,228` orbits) | `constant-weight-codes/certs/A_25_12_10_k4_wr35.csdp1` |

**Independent C11 verification (`constant-weight-codes/verify_cw.c`):**
1. Regenerates every Terwilliger, Polak 4-point $B_4$, and Johnson Dual-Hahn constraint matrix (`F0`, `F_tau`, `objW`) directly from `(n, d, w) = (25, 12, 10)` in 212-bit Quad-Double arithmetic (`regen=EXACT`; zero trust in stored constraint matrices).
2. Certifies strict positive definiteness of all 666 witness blocks via outward-rounded 212-bit QDI Cholesky (`minPD = 2.03e-14`, `pen = 0.00e+00`) and evaluates the exact dual upper bound (`outward_U = 35.497762636581 < 36`, proving $A(25, 12, 10) \le 35$).
3. `--tamper-test` enforces 4/4 active tamper rejections (payload checksum corruption, non-PD witness perturbation, forged integer bound, and forged `F0`/`F_tau` constraint matrix with re-signed hash).

---

## 4. Paper & Forensic Audit Documentation

- `paper/calistra-kissing-upper-bounds-7d.tex` documents seven certificates and their comparison with the December 6, 2026 MIT table.
- `paper/calistra-inviscid-gclm-ac.tex` — arXiv-ready (`math.AP`) LaTeX note documenting the 12-digit inviscid 1D gCLM critical-transition enclosure $a_c \in (0.689066533700, 0.689066533702)$ and 492-patch continuous global branch.
- `AUDIT_SUMMARY.md` — Complete forensic audit across all four mathematical discovery domains (sphere packing / kissing numbers, conformal bootstrap / 2-RDM SDP, PDE blowup, and extremal combinatorics), documenting every strict inclusion, the focused $d=5$ $\tau(5) \le 42$ $Q_{43}$ frontier run, and every excluded non-record result (including why the Leech $d = 25, 27, 28, 29$ extensions were excluded against late-2026 live MIT table records).

---

## 5. Minimal Harmonic Energy World Records on $S^{n-1}$ (`harmonic-energy/`)

Nineteen explicit $N$-point unit-sphere configurations strictly improving Henry Cohn's live MIT Minimal Harmonic Energy table ([`https://cohn.mit.edu/harmonic-energy/`](https://cohn.mit.edu/harmonic-energy/), snapshot fetched December 8, 2026; full `1,597/1,597` non-optimal table swept) across dimensions $n \in \{7, 10, 11, 12, 16, 17, 18, 20, 21, 32\}$ ($N \in \{40, 60..64, 80, 120, 256\}$), polished to 106-bit Double-Double precision ($\max_i |\|x_i\|_2 - 1| \le 1.10 \times 10^{-31}$, $\|\operatorname{grad} E_n\|_\infty < 10^{-29}$) and independently certified from lossless hex-float coordinates by the standalone zero-dependency ISO C11 outward-rounded 106-bit EFT DDI verifier `harmonic-energy/harmonic_energy_c11_verifier.c` (4/4 analytic controls + 4/4 active `--tamper-test` rejection):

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
- **`n=20, N=120`**: `36.010555374959 < 36.6447542436` (`-0.634199`, ref `[18]`)
- **`n=21, N=63`**: `4.473626260377 < 4.4876312159` (`-0.014005`, ref `[5]`)
- **`n=32, N=80`**: `0.156994815027 < 0.1573625129` (`-0.000368`, ref `[18]`, 32D final MIT table row)

Compile and run `harmonic-energy/harmonic_energy_c11_verifier.c` (`cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror`) against `--self-test --tamper-test`, `controls/*.hev1.txt`, and `certificates/*.hev1.txt` (see `harmonic-energy/README.md`).
