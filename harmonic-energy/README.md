# Minimal Harmonic Energy World Records & Complete 1,597-Row Lower Bounds on $S^{n-1}$ (`harmonic-energy/`)

**Latest Release, Preprint & Wave-19 Certificate Archives (`harmonic-energy-1597-v4`):**
- **Preprint PDF:** [`Harmonic-Energy-1597-preprint.pdf`](Harmonic-Energy-1597-preprint.pdf) ([LaTeX source](Harmonic-Energy-1597-preprint.tex))
- **GitHub Release:** [`harmonic-energy-1597-v4`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v4) (`1.73 GiB` compressed across three `.tar.gz` archives containing all **477 Wave-19 upgrade certificates** — `230` `H5B1` + `247` `HLB1` — together with the upgraded 212-bit QDI ISO C11 verifier `harmonic_energy_c11_verifier.c`, complete 1,597-row Wave-19 ledger [`lower-bounds/mit_1597_harmonic_energy_lower_bounds_wave19.tsv`](lower-bounds/mit_1597_harmonic_energy_lower_bounds_wave19.tsv), [`c11_verified_sub_lb_map_wave19.txt`](c11_verified_sub_lb_map_wave19.txt), [`c11_verification_receipt_wave19.txt`](c11_verification_receipt_wave19.txt), and [`RELEASE_SHA256SUMS_wave19.txt`](RELEASE_SHA256SUMS_wave19.txt)).
- *(Prior releases [`harmonic-energy-1597-v3`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v3) [Wave 18 — base archives for the unchanged 1,120 rows], [`harmonic-energy-1597-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v2) [Wave 11], and [`harmonic-energy-1597-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v1) remain preserved unchanged.)*

This pack covers **all 1,597 open rows (100.00%)** across **all 30 dimensions ($3 \le n \le 32$)** of Henry Cohn's live MIT Minimal Harmonic Energy table ([`https://cohn.mit.edu/harmonic-energy/`](https://cohn.mit.edu/harmonic-energy/), which already incorporates our 20 upper-bound records `[28]`/`[29]`).

## 1. Wave-19 Complete 1,597 / 1,597 Certified Lower-Bound Sweep (`H3B1` + `H4B1` + `HLB1` + `H5B1`)

Every single one of the **1,597 open MIT rows** strictly beats the classical 106-bit DDI two-point Delsarte linear programming bound (`LB2_DDI`), verified offline in zero-dependency strict ISO C11 (`harmonic_energy_c11_verifier.c`: **`477 / 477` Wave-19 upgrades PASS** on top of Wave-18's verified base, **`8/8` self-tests**, **`38/38` active tamper rejections**, `0` failures, `0` unsound rows, `max(C11_PROVED_LO - live_MIT_UB) = 0.000e+00`). Two marginal Wave-19 `.h5b1` candidates (`w19_n3_N219.h5b1`, `w19_n3_N252.h5b1`) failed `ERR_CAP_EXCLUSION` under strict C11 replay and were strictly excluded (retaining their verified Wave-18 bounds).

### Wave-11 (`v2`) vs. Wave-18 (`v3`) vs. Wave-19 (`v4`) Progression (All 1,597 Open MIT Rows)

| Metric across all 1,597 open MIT rows ($n = 3\text{--}32$) | Wave-11 (`v2`, Dec 10) | Wave-18 (`v3`, Dec 11) | **Wave-19 (`v4`, Dec 12)** | Wave-19 Gain |
|---|---:|---:|---:|---:|
| **Mean % of 2-pt Delsarte gap closed** | `50.57%` | `64.34%` | **`72.63%`** | **`+8.29%`** |
| **Median % of 2-pt Delsarte gap closed** | `53.21%` | `80.48%` | **`85.65%`** | **`+5.17%`** |
| **Classical $n = 3$ Thomson problem (`241` rows) mean** | `2.18%` | `4.40%` | **`51.07%`** | **`+46.67%`** |
| **Near-tight lower bounds ($\ge 99.99\%$ of 2-pt gap closed)** | `62` | `149` | **`149`** | `0` |
| Rows with $\ge 99\%$ of 2-pt gap closed | `155` | `308` | **`308`** | `0` |
| Rows with $\ge 98\%$ of 2-pt gap closed | `191` | `380` | **`380`** | `0` |
| Rows with $\ge 95\%$ of 2-pt gap closed | `246` | `495` | **`495`** | `0` |
| Rows with $\ge 90\%$ of 2-pt gap closed | `320` | `613` | **`652`** | **`+39`** |
| Rows with $\ge 75\%$ of 2-pt gap closed | `586` | `849` | **`926`** | **`+77`** |
| Rows with $\ge 50\%$ of 2-pt gap closed | `829` | `1,108` | **`1,244`** | **`+136`** |
| Rows remaining $< 50\%$ | `768` | `489` | **`353`** | **`-136`** |

### Wave-19 Key Advances
1. **Standalone Two-Point Delsarte Excess Cap Exclusion Theorem (`sub_mode = 4`):** Certifies pairwise cap exclusion without requiring an inductive $(N-1)$ certificate map, unlocking high-$N$ regimes cleanly.
2. **212-Bit Outward Quad-Double Interval (QDI) Gegenbauer Tables (`deg1D <= 64`):** Eliminates naive 106-bit interval wrapping (`(1 + sqrt(2))^64 ~ 2^81`) in `h1d_build_gegenbauer_cheb` with exact 4-limb Knuth EFT `two_sum`/`two_prod` and self-certifying rational intervals (`qdi_rat`) — zero weakened tolerances.
3. **Thomson Problem ($n = 3$, 241 rows) Breakthrough:** 226 of 241 rows improved, lifting mean gap closure from `4.40%` to **`51.07%`** (`39` rows $\ge 90\%$, `118` rows $\ge 50\%$, led by `(3, 256)` jumping from `0.0355%` to **`94.6844%`**).
4. **Standard ISO C11 `<threads.h>` Parallelism (`--threads N`):** Verifies all 230 `.h5b1` Wave-19 certificates in ~152 seconds on 16 threads with zero non-ISO dependencies (`-std=c11 -pedantic-errors -Wall -Wextra -Werror -lm`).

**Honest Mathematical Scope Note on the 149 Near-Tight Rows ($\ge 99.99\%$):**
All 1,597 entries in [`lower-bounds/mit_1597_harmonic_energy_lower_bounds_wave19.tsv`](lower-bounds/mit_1597_harmonic_energy_lower_bounds_wave19.tsv) are **rigorous C11-verified numerical lower bounds** $E_{\min}(n, N) \ge L_{\mathrm{C11}}$, NOT literal algebraic equality proofs $E_{\min}(n, N) = U_{\mathrm{MIT}}$. Among the 149 rows closing $\ge 99.99\%$ of the 2-point Delsarte gap, $U_{\mathrm{MIT}} - L_{\mathrm{C11}}$ is `<= 1e-12` on `5` rows, `<= 1e-9` on `67` rows, `<= 1e-6` on `119` rows, and `<= 1e-4` on all `149` rows.

### Final Wave-19 Certificate Mix (`1,597 / 1,597`)
- **58** lossless 3-point Putinar SOS certificates (`H3B1`)
- **234** lossless 4-point Lasserre Level-2 certificates (`H4B1`)
- **894** lossless 5-point $Q_N(5)$ certificates (`H5B1`, incl. 230 new Wave-19 upgrades)
- **411** lossless 4-point $Q_N(4)$ + two-pole Lukács certificates (`HLB1`, incl. 247 new Wave-19 upgrades)

## 2. Twenty Certified Upper-Bound World-Record Configurations (`HEV1` — Live on MIT `[28]`/`[29]`)

All **20** explicit $N$-point configurations in `certificates/*.hev1.txt` (polished to 106-bit Double-Double precision, $\max_i |\|x_i\|_2 - 1| \le 1.10 \times 10^{-31}$, $\|\operatorname{grad} E_n\|_\infty < 10^{-29}$, paired with 4 exact controls in `controls/`) are already incorporated on Henry Cohn's live MIT table (`[28]` Wave 1: 18 rows; `[29]` Wave 2: `(20, 120)` and `(21, 64)`).

## 3. One-Command Offline Verification (Zero External Dependencies — `HEV1`, `H3B1`, `H4B1`, `H5B1`, `HLB1`)

To verify all 477 Wave-19 upgrade certificates (`harmonic-energy-1597-v4`), place the three Wave-19 archives alongside `harmonic_energy_c11_verifier.c` and `verify_mit_1597_wave19.sh`, then run:

```sh
sh verify_mit_1597_wave19.sh
```

Or run the self-tests (`8/8`), active tamper rejections (`38/38`), exact controls, and inline `HEV1` upper bounds directly:

```sh
cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off \
  harmonic_energy_c11_verifier.c -lm -o harmonic_energy_c11_verify
./harmonic_energy_c11_verify --self-test --tamper-test
./harmonic_energy_c11_verify --control controls/*.hev1.txt
./harmonic_energy_c11_verify --grad-tol 1e-26 --margin 1e-10 certificates/*.hev1.txt
```

See [`c11_verification_receipt_wave19.txt`](c11_verification_receipt_wave19.txt) for the verbatim Wave-19 verification receipt (`477/477 PASS`, `8/8` self-tests, `38/38` tamper rejections, `0` failures).
