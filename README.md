# Calistra Labs — Independently Verified Mathematical Proof Certificates

Sixteen exact kissing-number certificates (`d = 12..23, 25..27, 29`), a 212-bit outward-rounded constant-weight coding upper-bound proof (`A(25, 12, 10) <= 35`), and a computer-assisted study of the inviscid 1D gCLM equation are accompanied by strict ISO C11
verifiers compiled under both `gcc` and `clang` with
`-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror`.

External peer review is pending. Every verifier checks its certificates from raw
mathematical coefficients without relying on any external solver, multiprecision
library, or internal codebase.

---

## Results

1. **Kissing-Number Upper Bounds in Sixteen Dimensions (`kissing-upper-bounds/`)** —
   Sixteen exact lossless dyadic Bachoc–Vallentin 3-point SDP certificates
   (`bv3_exact_certificate_v1`, Theorem 4.2 of Bachoc & Vallentin, *J. Amer. Math. Soc.*
   21, 2008) covering $d = 12\text{--}23,\, 25\text{--}27,\, 29$ (`d_BV = 22..26`). Against Henry Cohn’s live December 8, 2026 MIT table (which already incorporated our Dec 6 commit `ffaa8b06804a964c54fee3acef3be049177bd57b` for $d = 15\text{--}18$), thirteen dimensions are strictly lowered (`d = 14, 16..23, 25..27, 29`, combined new reduction of **4,977**; cumulative **5,002** across 14 dimensions vs. the pre-Dec 6 baseline). [MIT table](https://cohn.mit.edu/kissing-numbers/) · [Cai et al. certificates](https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/tree/521f79881183fc4852e0b096de0bebd6321d596d) · [Hashimoto certificates](https://doi.org/10.5281/zenodo.24815979)
2. **Pure-Inviscid 1D gCLM Self-Similar PDE Blowup (`inviscid-gclm-blowup/`)** —
   Outward-rounded weighted-$H^1$ radii-polynomial proof bundles (`.cblw1`) for the pure
   inviscid ($\nu = 0$) generalized Constantin–Lax–Majda equation
   $\omega_t + a u \omega_x = \omega u_x$, $u_x = \mathcal{H}(\omega)$. Assuming local well-posedness in the weighted space, the endpoint signs and continuous bridge enclose at least one zero of $\beta^*$ in $(0.689066533700,\,0.689066533702)$. The verifier checks 492 patches and 491 junctions on $[0.58,0.70]$. The Lean export covers the final scalar contraction inequalities.
3. **Constant-Weight Code Upper Bound `A(25, 12, 10) <= 35` (`constant-weight-codes/`)** —
   Outward-rounded 212-bit Quad-Double (Rump-QDI) 4-point Polak $B_4$ + 3-point $M_0$ +
   Dual-Hahn SDP certificate (`666` PSD blocks, `2,228` quadruple orbits,
   `outward_U = 35.497762636581`, `pen = 0.00e+00`, `minPD = 2.03e-14`), tightening the
   13-year-old live bound $A(25, 12, 10) \le 36$ (Kim & Toan, 2013) on Andries Brouwer’s
   constant-weight table (`Andw.html`, verified Dec 8, 2026) to **$A(25, 12, 10) \le 35$**.
   Verified from raw `(n, d, w) = (25, 12, 10)` with from-scratch Terwilliger / Dual-Hahn
   constraint regeneration and 4/4 active tamper rejection by `constant-weight-codes/verify_cw.c`.

---

## One-Command Offline Verification (Zero External Dependencies)

Every certificate and tamper-rejection test is verified offline under both `gcc` and
`clang` with `-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror`:

```sh
sh verify_all.sh
sha256sum -c SHA256SUMS
```

---

## 1. Kissing-Number Upper Bounds (`kissing-upper-bounds/`)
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

**Independent C11 verification (`kissing-upper-bounds/verify_bv3.c`):**
1. Parses exact dyadic rationals in $\mathbb{Z}[1/2]$ directly from lossless ASCII C99 hex-float pairs `[hi, lo]`.
2. Verifies exact strict positive definiteness of every matrix $G_0, \dots, G_{d_{\mathrm{BV}}}$ and $b$ via exact arbitrary-precision fraction-free Bareiss $L D L^\top$ factorization with per-entry self-certifying integer Schur-complement identity $p_k M^{(k+1)}_{ij} + M^{(k)}_{ki} M^{(k)}_{kj} = M^{(k)}_{kk} M^{(k)}_{ij}$ and strictly positive pivots $p_{k+1} > 0$, plus exact $a_k \ge 0$.
3. Reconstructs the 3-variable Bachoc–Vallentin polynomial $T(u,v,t)$ and root 3D Bernstein tensor on $[-1, 1/2]^3$ in exact 256-bit fixed-point arithmetic (`2^-256` quantum), then proves $T(u,v,t) \le 0$ on the entire Gram-determinant domain $D$ via rigorous IEEE-754 centered-error outward 3D de Casteljau branch-and-bound (with startup IEEE-754 binary64 self-test).
4. Reconstructs $g(u)+1$ on $[-1, 1/2]$ in 256-bit fixed-point arithmetic and proves $g(u)+1 \le 0$ via pure 1D Bernstein de Casteljau branch-and-bound (`e1 = 0` on all 16 certificates), deriving the integer upper bound directly from Theorem 4.2.
5. `verify_all.sh` additionally runs a 6-mode tamper-rejection check (`t1_neg_a`, `t2_nonpd_G0`, `t3_nonpd_b`, `t4_3d_viol`, `t5_1d_viol`, `t6_bound_viol`).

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
