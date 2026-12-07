# Forensic Audit Summary — Inclusion & Exclusion Ledger

The pack contains seven exact kissing-number certificates and conditional gCLM certificates. The comparisons below use public results available on December 6, 2026.

## 1. Sphere Packing & Kissing Numbers

### Seven certified bounds

The certificates match the listed upper bounds in dimensions 12, 13 and 14 (1,354, 2,063 and 3,173). They lower the entries for dimensions 15–18 from 4,853 to 4,852, 7,319 to 7,316, 10,974 to 10,966 and 16,406 to 16,393. The four reductions total 25. [MIT table](https://cohn.mit.edu/kissing-numbers/) · [Cai et al.](https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/tree/521f79881183fc4852e0b096de0bebd6321d596d) · [Hashimoto](https://doi.org/10.5281/zenodo.24815979)

### Audited & Excluded from This Pack
- **Upper bounds `d = 9, 10, 11`:**
  - `d = 9` (`363.345 -> 363`) ties Machado–de Oliveira Filho (2018) / Cohn's table (`363`).
  - `d = 10` (`552.971 -> 552`) ties U. Nyam-Osor (2026) / Cohn's table (`552`).
  - `d = 11` (`868.039 -> 868`) does not improve Cohn's table (`867`).
- **Leech-extension lower bounds (`d = 25..31`):**
  - Our exact split-Leech multi-frame deep-hole and continuous-lift constructions
    (`d = 25: 197,138`, `d = 27: 200,696`, `d = 28: 204,640`, `d = 29: 209,528`) exceed
    Takhanov & Yun's September 2026 arXiv preprint (`arXiv:2609.21591`: `197,058`,
    `200,046`, `204,522`, `209,497`), **but fall below the subsequent late-2026 live
    MIT kissing-number table entries by A. Kravatskiy and R. Takhanov**
    (`cohn.mit.edu/kissing-numbers/`: `d = 25: 197,586`, `d = 27: 210,108`,
    `d = 28: 223,528`, `d = 29: 232,272`; as well as `d = 26: 201,214`, `d = 30: 248,508`,
    `d = 31: 251,536`). Strictly excluded under our live-table record bar.
- **Active `d = 5` frontier push ($\tau(5) \le 42$ / $41$, current published upper bound `43`):**
  - Executed a focused full-domain 5-point fixed-cardinality $Q_{43}$ Putinar SOS push
    with degree-minimal Weyl two-row $O(4)$ zonal blocks ($K_4(14,14) + K_5^{\mathrm{Weyl2R}}(\delta_5=14, d_H=2)$,
    all 20 two-row irreps $\lambda_1 + \lambda_2 \le 7$, $m = 19{,}009$, 175 SOS blocks,
    max block order 921, 255/255 double-double PSD certified).
  - Converged in 26 iterations (`relP = 1.3e-6`, `relD = 2.0e-11`, `gap = 3.4e-6`) to
    primal bound `B = 43.000284`, dual objective `dObj = 43.000674` (`B - 43 = +0.000284 > 0`,
    `excl = 0`).
  - Strong duality (`dObj > 43.0`) rigorously confirms that full-domain 5-point $Q_{43}$
    at $\delta_5 = 14$ (contact-slice degree $d_{\mathrm{slice}} = \lfloor \delta_5 / 2 \rfloor = 7$)
    cannot exclude $N = 43$; breaking $\tau(5) \le 42$ requires either $\delta_5 \ge 24$
    ($d_{\mathrm{slice}} \ge 12$) or 6-point Lasserre Level-3 where $\det(G_6) = 0$ enters in $\mathbb{R}^5$.
  - Excluded as still open.

## 2. Self-Similar Inviscid PDE Blowup (1D gCLM)

### Conditional IVT enclosure

Assuming local well-posedness in the weighted space, the IVT proves at least one zero on the continuous branch. Uniqueness of the transition parameter remains open.
- 12-digit rigorous IVT enclosure $a_c \in (0.689066533700,\; 0.689066533702)$ of the
  pure-inviscid ($\nu = 0$) focusing-to-expanding transition $\beta^*(a_c) = 0$ discovered
  numerically by Lushnikov, Silantyev, and Siegel (2021), plus the zero-gap continuous
  globally stable branch across $a \in [0.58, 0.70]$ (`492` patches, `491/491` glued) and
  `16` headline bundles spanning $[0.50, 0.80]$, verified independently in ISO C11 by
  `inviscid-gclm-blowup/verify_cblw1.c`. Whole-line ($\mathbb{R}$) existence for $a \le 1$ was previously established non-constructively by D. Huang, X. Qin, X. Wang, and D. Wei (2024, `arXiv:2305.05895`); concurrent independent work by T. Y. Hou, X. Qin, and P. Song (`arXiv:2611.36518`, `arXiv:2611.36523`, November 26, 2026) analyzes the **periodic** gCLM equation across $a \in (0.689, 0.690)$.
- Lean 4 export check: `inviscid_ac_bridge.lean4export.jsonl` (18 declarations, format v3.1.0)
  is included with explicit disclosure that it encodes only the final scalar contraction
  inequality ($p(r_0) < 0$, $\kappa(r_0) < 1$), not a Lean 4 formalization of the weighted-$H^1$
  functional analysis.

## 3. Conformal Bootstrap & 2-RDM Quantum Matter SDP (`.csdp1`)

### Audited & Excluded
- Certified 212-bit quad-double outward-rounded `.csdp1` solver and C11 verifier achieve
  major computational speedups over SDPB, but all audited bounds either reproduce published
  3D Ising CFT bounds (e.g., $\Lambda = 11$ $\Delta_\epsilon^{\max} \le 1.4390625$, matching
  El-Showk et al. 2012; published mixed-correlator literature reaches $\Lambda = 43$–$67$) or
  certify small active-space 2-RDM benchmarks (`H2 6-31G`, `2x2 Hubbard`, `BeH2`, `N2`, `Fe2`)
  where exact FCI is already computed directly. No strictly literature-improving physical bound
  was found; excluded in full.

## 4. Extremal Combinatorics (Ramsey / Schur / Weak-Schur & Binary LRAT)

### Audited & Excluded
- **Lower-bound witnesses:** Verified constructions for $R(3,3,5) \ge 45$, $R(3,4,4) \ge 55$,
  $R(4,6) \ge 34$, $S(5) \ge 160$, $S(6) \ge 535$, $\mathrm{WS}(5) \ge 207$, and
  $\mathrm{WS}(6) \ge 612$ either tie or fall below published records ($R(3,3,5) \ge 45$,
  $R(3,4,4) \ge 55$, $R(4,6) \ge 36$, $S(5) = 160$, $S(6) \ge 537$, $\mathrm{WS}(5) \ge 207$,
  $\mathrm{WS}(6) \ge 650$).
- **Weak-Schur templates:** The 5-color $b$-WS-template `a=140, b=36` yields
  $\mathrm{WS}(10) \ge 75{,}356$ and $\mathrm{WS}(12) \ge 818{,}336$, which do not exceed the
  public certificates $\mathrm{WS}(10) \ge 75{,}993$ and $\mathrm{WS}(12) \ge 818{,}354$, and
  template-width priority over post-2022 work is unconfirmed.
- **Binary-LRAT UNSAT theorems:** Verified circulant / 2-circulant Ramsey non-existence
  theorems ($R_{\mathrm{circ}}(3,10;40)$, $R_{\mathrm{2circ}}(5,5;46)$,
  $R_{\mathrm{2circ}}(5,5;42)$) restrict graph symmetry classes rather than tightening open
  general Ramsey bounds ($40 \le R(3,10) \le 41$, $43 \le R(5,5) \le 46$). Excluded in full.
