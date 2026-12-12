# Minimal Harmonic Energy Exact Optimality Proofs, World Records & Complete 1,597-Row Lower Bounds on $S^{n-1}$ (`harmonic-energy/`)

**Latest Release, Preprint & Wave-20 Certificate Archives (`harmonic-energy-1597-v5`):**
- **Preprint PDF (v2.0 — Wave 20):** [`Harmonic-Energy-1597-preprint.pdf`](Harmonic-Energy-1597-preprint.pdf) ([LaTeX source](Harmonic-Energy-1597-preprint.tex))
- **GitHub Release:** [`harmonic-energy-1597-v5`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v5) (`85 MiB` compressed across `wave20_40_exact_opt_certs.tar.gz` [`27 MiB`] + `wave20_34_upgrade_certs.tar.gz` [`58 MiB`], together with the upgraded strict ISO C11 verifier `harmonic_energy_c11_verifier.c`, complete 40-theorem exact optimality ledger [`lower-bounds/harmonic_energy_exact_opt_40_c11.tsv`](lower-bounds/harmonic_energy_exact_opt_40_c11.tsv), complete 1,597-row Wave-20 ledger [`lower-bounds/mit_1597_harmonic_energy_lower_bounds_wave20.tsv`](lower-bounds/mit_1597_harmonic_energy_lower_bounds_wave20.tsv), [`c11_verification_receipt_wave20.txt`](c11_verification_receipt_wave20.txt), [`verify_mit_1597_wave20.sh`](verify_mit_1597_wave20.sh), and [`RELEASE_SHA256SUMS_wave20.txt`](RELEASE_SHA256SUMS_wave20.txt)).
- *(Prior releases [`harmonic-energy-1597-v4`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v4) [Wave 19], [`harmonic-energy-1597-v3`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v3) [Wave 18], [`harmonic-energy-1597-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v2) [Wave 11], and [`harmonic-energy-1597-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v1) remain preserved unchanged as base archives for the unchanged rows.)*

This pack covers **all 1,597 open rows (100.00%)** across **all 30 dimensions ($3 \le n \le 32$)** of Henry Cohn's live MIT Minimal Harmonic Energy table ([`https://cohn.mit.edu/harmonic-energy/`](https://cohn.mit.edu/harmonic-energy/), which already incorporates our 20 upper-bound records `[28]`/`[29]`).

## 1. Forty Brand-New Literal Zero-Gap Exact Global Optimality Proofs ($E_{\min}(n, N) = E_n(S_{k+1} \perp O_r)$)

Wave 20 proves via a **6-stage outward 106-bit DDI + 212-bit QDI rigidity, 4-step band-graph uniqueness, quotient Riemannian Hessian, Faà di Bruno $L_3$, simultaneous slack-budget Frobenius Gram, and Tu–Boczar–Soltanolkotabi–Recht Procrustes geodesic basin closure bridge** — verified 100% offline in zero-dependency strict ISO C11 (`harmonic_energy_c11_verifier.c --exact-opt`: **`40/40` PASS**, `0` failures, `6/6` exact-opt adversarial tamper attacks rejected) — that the orthogonal product $X^* = S_{k+1} \perp O_r$ ($k = n - r \ge 2$, $r = N - n - 1 \ge 1$) is the **unique global minimizer up to $O(n)$** on **40 previously open MIT rows**:

- **$N = n + 2$ ($S_n \perp O_1$, $r = 1$):** **27 consecutive dimensions $n = 5, 6, \dots, 31$** (`27/28` of all open $N = n + 2$ rows in the MIT table; geodesic basin ratios `0.003 .. 0.819 < 1.000`).
- **$N = n + 3$ ($S_{n-1} \perp O_2$, $r = 2$):** **All 7 consecutive dimensions $n = 5, 6, \dots, 11$** (`basin ratios 0.006 .. 0.193`).
- **$N = n + 4$ ($S_{n-2} \perp O_3$, $r = 3$):** **All 5 consecutive dimensions $n = 5, 6, \dots, 9$** (`basin ratios 0.008 .. 0.566`).
- **$N = n + 5$ ($S_{n-3} \perp O_4$, $r = 4$):** **$(6, 11)$** (`basin ratio 0.022`).

See [`lower-bounds/harmonic_energy_exact_opt_40_c11.tsv`](lower-bounds/harmonic_energy_exact_opt_40_c11.tsv) for all 40 verified exact energies, gaps, geodesic bounds, local basin radii $r_{\mathrm{loc}}$, and certificate filenames.

## 2. Wave-20 Complete 1,597 / 1,597 Certified Lower-Bound Ledger (`H3B1` + `H4B1` + `HLB1` + `H5B1`)

Every single one of the **1,597 open MIT rows** strictly beats the classical 106-bit DDI two-point Delsarte linear programming bound (`LB2_DDI`), verified offline in zero-dependency strict ISO C11 (`harmonic_energy_c11_verifier.c`: **`40/40` exact proofs PASS**, **`34/34` Wave-20 upgrades/replacements PASS**, **`8/8` self-tests**, **`44/44` active tamper rejections**, `0` failures, **`0` overshoots against both live MIT UB and exact $S_{k+1} \perp O_r$ energy**).

### Full-Table Progression Across All 1,597 Open MIT Rows ($n = 3\text{--}32$)

| Metric across all 1,597 open MIT rows ($n = 3\text{--}32$) | Wave-11 (`v2`) | Wave-18 (`v3`) | Wave-19 (`v4`) | **Wave-20 (`v5`)** |
|---|---:|---:|---:|---:|
| **Literal exact global optimality proofs (`*`)** | `0` | `0` | `0` | **`40`** |
| **Mean % of 2-pt Delsarte gap closed** | `50.57%` | `64.34%` | `72.63%` | **`72.75%`** |
| **Median % of 2-pt Delsarte gap closed** | `53.21%` | `80.48%` | `85.65%` | **`85.71%`** |
| **Classical $n = 3$ Thomson problem (`241` rows) mean** | `2.18%` | `4.40%` | `51.07%` | **`51.84%`** |
| **Near-tight lower bounds ($\ge 99.99\%$ of 2-pt gap closed)** | `62` | `149` | `149` | **`150`** |
| Rows with $\ge 90\%$ of 2-pt gap closed | `320` | `613` | `652` | **`654`** |
| Rows with $\ge 75\%$ of 2-pt gap closed | `586` | `849` | `926` | **`928`** |
| Rows with $\ge 50\%$ of 2-pt gap closed | `829` | `1,108` | `1,244` | **`1,246`** |
| Rows remaining $< 50\%$ | `768` | `489` | `353` | **`351`** |
| Active adversarial tamper rejections in strict ISO C11 | `18/18` | `37/37` | `38/38` | **`44/44`** |

### Wave-20 Key Advances
1. **40 Standalone Strict ISO C11 Exact Global Optimality Proofs (`--exact-opt`):** Complete 6-stage outward DDI rigidity & Procrustes basin closure verified with zero external libraries and `6/6` active exact-opt tamper rejections.
2. **Thomson Problem Rescue via $O(\log M)$ Binary Max-Heap 1D Minorant Certification:** Eliminates the Wave-19 `ERR_CAP_EXCLUSION` exclusions on `(3, 219)` (`0.06% -> 90.54%`, `L_c11 = 22188.885336764979`) and `(3, 252)` (`0.04% -> 94.50%`, `L_c11 = 29540.402725361604`) with `d1_c11 = 0.00e+00`, lifting $n = 3$ mean closure to **`51.84%`**.
3. **Full-Ledger Exact-Energy Soundness Audit (`0/1,597` Overshoots):** Identified and cleanly replaced three legacy Wave-18 `H5B1` certificates whose capped lower bounds slightly exceeded exact $E(S_{k+1} \perp O_r)$ by `9.9e-13..7.3e-11`: `(5, 8)` upgraded to exact-opt-proved `h4_n5_N8_d8_dbv10.h4b1`, `(16, 19)` replaced by sound `h5_n16_N19_d10_dbv6.h5b1` (`99.9999%`), and `(17, 20)` replaced by sound `h5_n17_N20_d10_dbv6.h5b1` (`99.9999%`). All tabular lower bounds are downward-truncated at 12 decimals.

**Strict Scope Distinction:** The **40 rows** in `harmonic_energy_exact_opt_40_c11.tsv` are literal zero-gap exact global optimality proofs ($E_{\min}(n, N) = E_n(S_{k+1}\perp O_r)$, unique up to $O(n)$). The remaining **1,557 rows** in [`lower-bounds/mit_1597_harmonic_energy_lower_bounds_wave20.tsv`](lower-bounds/mit_1597_harmonic_energy_lower_bounds_wave20.tsv) are rigorous C11-verified numerical lower bounds $L_{\mathrm{C11}} \le E_{\min}(n, N)$.

### Final Wave-20 Certificate Mix (`1,597 / 1,597`)
- **53** lossless 3-point Putinar SOS certificates (`H3B1`)
- **234** lossless 4-point Lasserre Level-2 certificates (`H4B1`)
- **902** lossless 5-point $Q_N(5)$ certificates (`H5B1`)
- **408** lossless 4-point $Q_N(4)$ + two-pole Lukács certificates (`HLB1`)

## 3. Twenty Certified Upper-Bound World-Record Configurations (`HEV1` — Live on MIT `[28]`/`[29]`)

All **20** explicit $N$-point configurations in `certificates/*.hev1.txt` (106-bit DD polished to $\max_i |\|x_i\|_2 - 1| \le 1.10 \times 10^{-31}$, $\|\operatorname{grad} E_n\|_\infty < 10^{-29}$, paired with 4 exact controls in `controls/`) are live on Henry Cohn's MIT table (`[28]` Wave 1: 18 rows; `[29]` Wave 2: `(20, 120)` and `(21, 64)`).

## 4. One-Command Offline Verification (Zero External Dependencies)

Place `wave20_40_exact_opt_certs.tar.gz` and `wave20_34_upgrade_certs.tar.gz` from Release [`harmonic-energy-1597-v5`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v5) alongside `harmonic_energy_c11_verifier.c` and `verify_mit_1597_wave20.sh`, then run:

```sh
sh verify_mit_1597_wave20.sh
```

See [`c11_verification_receipt_wave20.txt`](c11_verification_receipt_wave20.txt) for the verbatim Wave-20 verification receipt (`8/8` self-tests, `44/44` tamper rejections, `40/40` exact global optimality proofs, `34/34` Wave-20 upgrades, `0` failures).
