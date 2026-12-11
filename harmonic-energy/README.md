# Minimal Harmonic Energy World Records & Complete 1,597-Row Lower Bounds on $S^{n-1}$ (`harmonic-energy/`)

**Latest Release & Full Wave-18 Certificate Archives (`harmonic-energy-1597-v3`):** [`harmonic-energy-1597-v3`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v3) (`2.5 GiB` compressed across four `.tar.gz` archives: all `268` lossless `H3B1` 3-point certificates, all `330` lossless `H4B1` 4-point certificates, all `331` lossless `HLB1` 4-point $Q_N(4)$+two-pole certificates, and all `668` lossless `H5B1` 5-point $Q_N(5)$ certificates — **1,597 / 1,597** open MIT rows unified in one standalone strict ISO C11 verification pass, with [`RELEASE_SHA256SUMS_wave18.txt`](RELEASE_SHA256SUMS_wave18.txt)). *(Prior releases [`harmonic-energy-1597-v2`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v2) [Wave 11] and [`harmonic-energy-1597-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/harmonic-energy-1597-v1) remain preserved unchanged.)*

This pack covers **all 1,597 open rows (100.00%)** across **all 30 dimensions ($3 \le n \le 32$)** of Henry Cohn's live MIT Minimal Harmonic Energy table ([`https://cohn.mit.edu/harmonic-energy/`](https://cohn.mit.edu/harmonic-energy/), re-fetched live **2026-12-11 UTC**, which already incorporates our 20 upper-bound records `[28]`/`[29]`):

## 1. Wave-18 Complete 1,597 / 1,597 Certified Lower-Bound Sweep (`H3B1` + `H4B1` + `HLB1` + `H5B1`)

Every single one of the **1,597 open MIT rows** strictly beats the classical 106-bit DDI two-point Delsarte linear programming bound (`LB2_DDI`), verified offline in zero-dependency strict ISO C11 (`harmonic_energy_c11_verifier.c`: `1,597 / 1,597 PASS`, `8/8` self-tests, `37/37` active tamper rejections, `0` failures, `0` unsound rows, `max(C11_PROVED_LO - live_MIT_UB) = 0.000e+00`).

### Wave-11 (`v2`) vs. Wave-18 (`v3`) Progression (Recomputed Against Live 2026-12-11 MIT Upper Bounds)

| Metric across all 1,597 open MIT rows ($n = 3\text{--}32$) | Wave-11 (`v2`, Dec 10) | **Wave-18 (`v3`, Dec 11)** | Gain |
|---|---:|---:|---:|
| **Mean % of 2-pt Delsarte gap closed** | `50.57%` | **`64.34%`** | **`+13.77%`** |
| **Median % of 2-pt Delsarte gap closed** | `53.21%` | **`80.48%`** | **`+27.27%`** |
| **Near-tight lower bounds ($\ge 99.99\%$ of 2-pt gap closed)** | `62` | **`149`** | **`+87`** (`2.40×`) |
| Rows with $\ge 99\%$ of 2-pt gap closed | `155` | **`308`** | **`+153`** |
| Rows with $\ge 98\%$ of 2-pt gap closed | `191` | **`380`** | **`+189`** |
| Rows with $\ge 95\%$ of 2-pt gap closed | `246` | **`495`** | **`+249`** |
| Rows with $\ge 90\%$ of 2-pt gap closed | `320` | **`613`** | **`+293`** |
| Rows with $\ge 75\%$ of 2-pt gap closed | `586` | **`849`** | **`+263`** |
| Rows with $\ge 50\%$ of 2-pt gap closed | `829` | **`1,108`** | **`+279`** |
| Rows remaining $< 50\%$ | `768` | **`489`** | **`-279`** |

**Honest Mathematical Scope Note on the 149 Near-Tight Rows ($\ge 99.99\%$):**
All 1,597 entries in [`lower-bounds/mit_1597_harmonic_energy_lower_bounds_wave18.tsv`](lower-bounds/mit_1597_harmonic_energy_lower_bounds_wave18.tsv) (and the 149-row subset in [`lower-bounds/mit_149_near_tight_9999_wave18.tsv`](lower-bounds/mit_149_near_tight_9999_wave18.tsv)) are **rigorous C11-verified numerical lower bounds** $E_{\min}(n, N) \ge L_{\mathrm{C11}}$, NOT literal algebraic equality proofs $E_{\min}(n, N) = U_{\mathrm{MIT}}$. Among the 149 rows closing $\ge 99.99\%$ of the 2-point Delsarte gap, the absolute gap $U_{\mathrm{MIT}} - L_{\mathrm{C11}}$ is:
- `<= 1e-12` (matching all published digits of the MIT table): **5** rows (`(6,9)`, `(8,10)`, `(10,12)`, `(16,19)`, `(17,20)` — with `(6,10)`, `(8,20)`, `(15,17)`, `(17,32)` within `8e-12`)
- `<= 1e-9`: **67** rows
- `<= 1e-6`: **119** rows
- `<= 1e-4`: **149** rows (`0` above `1e-4`).

### Certificate Mix & Non-Circular Inductive Grounding (`1,597 / 1,597`)

- **268** lossless 3-point Putinar SOS certificates (`H3B1`)
- **330** lossless 4-point Lasserre Level-2 certificates (`H4B1`, including `d4 = 6`, `d4 = 8`, `DET4`)
- **331** lossless 4-point $Q_N(4)$ + two-pole Lukács certificates (`HLB1`, including Wave-18 $\delta = 14, d_{\mathrm{BV}} = 12$)
- **668** lossless 5-point $Q_N(5)$ certificates (`H5B1`, including `d5 = 8/10`, `dBV = 8/10/12`)
- **Strict DAG inductive grounding (`sub_mode = 3`):** Exactly **1,474** certificates are completely standalone (`sub_mode ∈ {0, 1, 2}`); the remaining **123** use 1-point removal cap exclusion (`sub_mode = 3`) referencing strictly smaller $(n, N - 1)$ lower bounds (`100` directly from the 1,474 standalone C11-verified certificates and `23` inductively from strictly smaller C11-verified `sub_mode = 3` rows; `0` external assumptions, verified in strictly increasing $N$ order from a freshly constructed C11 map).

## 2. Twenty Certified Upper-Bound World-Record Configurations (`HEV1` — Live on MIT `[28]`/`[29]`)

All **20** explicit $N$-point configurations in `certificates/*.hev1.txt` (polished to 106-bit Double-Double precision, $\max_i |\|x_i\|_2 - 1| \le 1.10 \times 10^{-31}$, $\|\operatorname{grad} E_n\|_\infty < 10^{-29}$, paired with 4 exact controls in `controls/`) are already incorporated on Henry Cohn's live MIT table (`[28]` Wave 1: 18 rows; `[29]` Wave 2: `(20, 120)` and `(21, 64)`).

## 3. One-Command Offline Verification (Zero External Dependencies — `HEV1`, `H3B1`, `H4B1`, `H5B1`, `HLB1`)

To verify the full Wave-18 1,597-certificate release (`harmonic-energy-1597-v3`), place the four release archives alongside `harmonic_energy_c11_verifier.c` and `verify_mit_1597_wave18.sh`, then run:

```sh
sh verify_mit_1597_wave18.sh
```

Or verify the inline upper bounds, exact controls, `8/8` self-tests, and `37/37` active tamper rejections directly in the repository:

```sh
cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off \
  harmonic_energy_c11_verifier.c -lm -o harmonic_energy_c11_verify
./harmonic_energy_c11_verify --self-test --tamper-test
./harmonic_energy_c11_verify --control controls/*.hev1.txt
./harmonic_energy_c11_verify --grad-tol 1e-26 --margin 1e-10 certificates/*.hev1.txt
sha256sum -c SHA256SUMS.txt
```

See [`c11_verification_receipt_wave18.txt`](c11_verification_receipt_wave18.txt) for the complete verbatim Wave-18 verification log (`1,597 / 1,597 PASS`, `8/8` self-tests, `37/37` tamper rejections, `0` failures).
