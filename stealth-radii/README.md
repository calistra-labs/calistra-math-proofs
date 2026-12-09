# Certified Stealth Radii Upper Bounds & Controls (`stealth-radii/`)

Standalone 106-bit Double-Double and 212-bit Quad-Double certified upper bounds and exact soundness controls for **Stealth Radii** in dimensions $d = 1\text{--}48$, compared against Henry Cohn's live MIT Stealth Radii table (`https://cohn.mit.edu/stealth/`, verified December 8–9, 2026; Cohen–Cohn–Viazovska `arXiv:2609.03121`, Afkhami-Jeddi et al. 2020, Park 2026).

The C11 checker compares upper and lower claims to the outward replay endpoints. Both the hexadecimal radius and any displayed decimal must pass, as must a supplied center-density field. The [77-row replay ledger](replay_endpoints.tsv) records exact endpoints, conservative display values, witness hashes and packing dependencies. The second packing verifier and the stealth verifier share the portable [Gegenbauer interval evaluator](../sp3_gegenbauer_c11.inc). Compile each program from its directory inside the release tree.

## Mathematical Scope Disclosure (Exact & Explicit)

Two distinct mathematical scopes are separated explicitly in every certificate (`"scope"` field):

1. **`"scope": "all_stationary_l2_point_processes"`** (**unconditional, zero-caveat universal bounds** holding for ALL stationary locally $L^2$ point processes of intensity $1$ on $\mathbb{R}^d$, including non-lattice, non-periodic, non-simple, and non-ergodic processes, with **no** positive-bispectrum assumption):
   - **Matérn-II Hard-Core Thinning + Turán Convexity upper bounds (`lp_2pt_matern2` & `lp_2pt_matern2_qd`, `unconditional/`):** **20 independently C11-verified unconditional upper-bound certificates across 19 non-exact dimensions** strictly beating the live MIT 2-point LP upper bounds — **7 106-bit DD certificates** across $d = 3$ (both with the Hales/Flyspeck density anchor `1/sqrt(32)` and completely self-contained with zero external theorems), $4, 5, 6, 7, 11$, plus **13 212-bit QD certificates** across $d = 9, 10, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22$ (covering **19 of the 20 non-exact dimensions through $d = 24$**) — plus **3 exact soundness controls** ($d = 1, 2, 8$, all giving `gain_rel_lo = 0`). Every self-contained certificate chains directly via `--sp3-cert` to an independently C11-verified real-space 3-point sphere-packing certificate in `certs/`.
   - **2-point Fourier-duality LP upper bounds (`lp_2pt`, `controls/`):** Exact soundness controls in $d = 1, 2, 8, 24$.
   - **Constructive periodic stealthy crystals (`calistra-stealth-lb-v1`, `controls/`):** Certified lower bounds on the maximum achievable stealth radius via exact cyclotomic structure-factor vanishing $S(k) = 0$ on all nonzero dual vectors $0 < |k| < R_{\mathrm{LB}}$, checked by outward-rounded Cholesky + Fincke–Pohst sphere decoding (exact controls $\mathbb{Z}^1, A_2, E_8$ plus independent reproductions of Park's November 2026 $H_{12}$ $k = 24$ records in $d = 10, 11, 12$).
   - *Negative results & remaining high-dimension frontier documented honestly:*
     - A 106-bit DD thinning-gap sweep ($d = 1\text{--}48$, $D = 35$) confirms $r_1(d) > R_{\mathrm{SP,ub}}(d)$ and strictly positive continuous gain across **all 44 non-exact dimensions** ($4.95 \times 10^{-6}$ in $d = 3$ down to $4.8 \times 10^{-14}$ in $d = 48$, and `0` on exact $d = 1, 2, 8, 24$).
     - In the remaining 25 non-exact dimensions ($d \in \{23, 25\text{--}48\}$), our 212-bit QD sweep produced certified (`CERT_OK`) unconditional upper bounds within $+5.196 \times 10^{-12}$ of live MIT at $d = 23$ ($D = 201$), $+1.05 \times 10^{-10}$ at $d = 25$ ($D = 175$), $+1.77 \times 10^{-10}$ at $d = 29$ ($D = 207$), $+2.20 \times 10^{-10}$ at $d = 30$ ($D = 203$), and $+3.29 \times 10^{-10}$ at $d = 27$ ($D = 175$). At $d = 23$, the relative Matérn-II gain ($3.034 \times 10^{-11}$) requires radial degree $D \gtrsim 250$ for the 2-point Laguerre polynomial LP gap to fall below the gain, and $d \ge 25$ requires $D \gtrsim 300\text{--}500$, exceeding the 212-bit Quad-Double Laguerre-basis Schur conditioning ceiling ($\kappa(M) \gtrsim 10^{64}$); closing the final 25 dimensions requires $>212$-bit arithmetic, a better-conditioned dual basis, or tighter real-space packing anchors ($m_r \ge 2$).
     - Ball counting-measure integrality cuts for arbitrary stationary $L^2$ point processes were probed on $d = 3\text{--}12$ and proved non-separating (`minBallRatio` $\in [1.69, 2.68] > 1$).
     - Exact subgroup Poisson-summation obstructions rule out beating MIT via several candidate gluing families: $\Lambda_{24}/\sqrt{2}E_7$ ($d=17$, forces $|B| \ge 128$, $R \approx 1.595 < 1.699$), $\Lambda_{24}/\sqrt{2}D_5$ ($d=19$, forces $|B| \ge 64 < \text{MIT } 1.760$), $P_{48}/\sqrt{3}D_4$ ($d=44$, forces $|B| = 81c$; $c=1$ requires a $\{\pm 1\}$-valued function on $\mathbb{F}_3^4$ supported solely on $\pm e_1, \dots, \pm e_4$ with zero constant term, impossible by parity), $P_{48}/\begin{pmatrix}6&2\\2&6\end{pmatrix}$ ($d=46$, forces $|B| \ge 16 > 14$), and shortened/punctured `vardy28` Bierbrauer–Edel codes in $d=27$ ($d_{\min}(C_0^\perp) = 7$, $R \approx 1.8470 < 1.9597$).

2. **`"scope": "lattices_and_positive_bispectrum"`** (3-point Fourier-dual CDS upper bounds, `certs/`):
   - **3-point Cohn–de Laat–Salmon Fourier-dual SDP (`cds_3pt`):** Applies Theorem 2.4 of Cohn–de Laat–Salmon in Fourier space with radial Laguerre polynomial $f$ and cyclic single-shell 3-point kernel $h(v) = v^a e^{-b(v-1)}$ ($b \ge a$, All-Scale reduction $m_r = 1$). Because the Fourier-dual 3-point positive-semidefinite constraint requires nonnegative bispectrum ($\hat{\mu}_3 \ge 0$), these **44 certified upper bounds (`d = 3..7, 9..23, 25..48`) hold rigorously for ALL unit-density lattices and ALL positive-bispectrum / formally dual periodic configurations** (and do NOT claim to rule out hypothetical negative-bispectrum non-periodic point processes). Note also that in real space (for hard-core sphere packings, which satisfy $f(x) \le 0$ on $|x| \ge r$ and positive pair/triple counting measure without Fourier-bispectrum sign assumptions), the exact same verified `certs/stealth_cds3_d<N>_*.cert.json` polynomials yield unconditional center-density upper bounds $\delta_{\mathrm{SP,ub}}(d)$ consumed via `--sp3-cert` by the universal `lp_2pt_matern2` / `lp_2pt_matern2_qd` certificates in Section 1B.

---

Each Matérn-II witness naming a Calistra packing input requires a same-dimension packing certificate passed with `--sp3-cert`. The verifier replays its three-point proof before using the center-density endpoint. The Kepler input and the exact controls use their mathematical center-density bounds.

The December 9 independent table review verified improvements in dimensions 3, 4, 5, 6, 7, 9, 10 and 16 with established packing inputs. Its eleven proposals in dimensions 11–15 and 17–22 depend on acceptance of the stronger packing inputs. The separate 44 three-point stealth conclusions retain the lattices-and-positive-bispectrum scope.

## Proof Sketch: Unconditional Matérn-II + Turán Inequality (`lp_2pt_matern2` / `lp_2pt_matern2_qd`)

Let $\eta = \sum_i \delta_{X_i}$ be any stationary locally $L^2$ point process of intensity $1$ on $\mathbb{R}^d$ (proper representation, simple or non-simple). Attach i.i.d. $\mathrm{Uniform}[0,1]$ marks $U_i$ independent of $\eta$, and for any cutoff $r_0 > 0$ retain point $i$ iff no $j \ne i$ satisfies $|X_j - X_i| < r_0$ and $U_j < U_i$ (breaking ties on duplicate atoms $X_j = X_i$ as well).

1. **Packing ceiling:** The retained process $\eta_{\mathrm{hc}}$ is almost surely a simple sphere packing of minimum inter-point distance $\ge r_0$, so by reverse Fatou on $[-L, L]^d$ its intensity obeys $\lambda_{\mathrm{hc}} \le \delta_{\mathrm{SP,ub}}(d)(2/r_0)^d =: p$.
2. **Campbell–Mecke:** Letting $N(r_0) = \eta^!(B(0, r_0))$ under the reduced Palm measure $\mathbb{P}_0^!$, conditioning on $(X_i, U_i)$ yields $\lambda_{\mathrm{hc}} = \mathbb{E}_0^!\bigl[\frac{1}{1 + N(r_0)}\bigr]$.
3. **Turán convexity:** For every pair of integers $n, m \ge 0$, $(n - m)(n - m - 1) \ge 0$ implies $\frac{1}{1+n} \ge \frac{2m + 2 - n}{(m+1)(m+2)}$. Taking expectations bounds the reduced second factorial moment unconditionally from below:
   $$\alpha_2^!(B(0, r_0)) = \mathbb{E}_0^![N(r_0)] \;\ge\; \varepsilon_{\mathrm{Tur\acute{a}n}}(p) := \max_{m \ge 0} \bigl((2m + 2) - (m + 1)(m + 2)p\bigr).$$
4. **Duality contradiction:** Take a radial Laguerre test function $f(x) = p(2\pi |x|^2) e^{-\pi |x|^2}$ with $p(s) = v(s)^\top Q_0 v(s) + s\, v(s)^\top Q_1 v(s) \ge 0$ globally ($Q_0, Q_1 \succ 0$), $\hat{p}(s) \le 0$ for all $s \ge s_0$, and a monotone decreasing certified lower staircase $f(x) \ge m_k$ on $|x| \in [t_{k-1}, t_k]$ ($0 = t_0 < t_1 < \dots < t_K$, weights $w_k = m_k - m_{k+1} \ge 0$, $w_K = m_K \ge 0$). Rescaling $f_\lambda(x) = f(\lambda x)$ and applying Bartlett's identity with summation by parts gives a strict contradiction to stealth radius $\ge \lambda \sqrt{s_0 / (2\pi)}$ whenever, in outward interval arithmetic,
   $$\hat{p}(0)^{\mathrm{hi}} \;<\; (\lambda^d)^{\mathrm{lo}} \Biggl(p(0)^{\mathrm{lo}} + \sum_{k=1}^K w_k^{\mathrm{lo}}\, \varepsilon_{\mathrm{Tur\acute{a}n}}^{\mathrm{lo}}\!\Bigl(\delta_{\mathrm{SP,ub}}^{\mathrm{hi}} (2\lambda / t_k)^d\Bigr)\Biggr).$$

---

## One-Command Offline Verification (Zero External Dependencies)

`stealth_c11_verifier.c` is strict ISO C11 source (compiles cleanly against standard `libc` and `libm` only via `-std=c11 -pedantic-errors -Wall -Wextra -Werror`) and verifies every certificate from raw lossless C99 hex-float coefficients using:
- Arbitrary-precision fraction-free BigInt Bareiss $L D L^\top$ PD certification (`dd106`) and exact outward 212-bit QDI Cholesky + zero-trust Rump–Sylvester–Gershgorin preconditioned congruence ($G = W (P D M D P^\top) W^\top$ checked strictly diagonally dominant in outward QDI, `qd212`) for every PSD block (`Q_0, Q_1, ...`),
- Exact Knuth `TwoSum` / Veltkamp–Dekker `TwoProd` 212-bit quad-double intervals (`QDI`) with every discarded limb accumulated outward into the radius (no unproven epsilon constants),
- Zero hardcoded digits of $\pi$ or $\ln 2$ (computed in `QDI` via Machin's formula and $2\operatorname{artanh}(1/3)$) and zero trust in `libm` `exp`/`log` (48-term Taylor enclosure with Lagrange remainder),
- 106-bit EFT-DDI and 212-bit QDI point-centered shifted Taylor–Horner compact/staircase tile certifiers + scaled Möbius–Bernstein / ratio infinite-tail proofs (5.6–14.4 s single-pass verification at $D = 107\text{--}165$),
- End-to-end `--sp3-cert` chained replay verifying `derived_delta_hi <= delta_sp_hi` directly from each real-space 3-point sphere-packing certificate,
- Strict 0-ULP claimed-bound check (`derived_R_hi <= claimed_R_hi`),
- Full All-Scale 2D+1D (`T = 1` mean-value-form + $Q(t)$ sign/monotone + analytic $u \ge u_{\max}$ tail) and general 4-region 3D cyclic triangle verification,
- Exact cyclotomic phase-cancellation + outward Cholesky / Fincke–Pohst sphere-decoding verification for constructive periodic lower bounds,
- Active **6/6 adversarial tamper-rejection suite** (`--tamper-test`), including 1-ULP tightening `nextafter(derived_R_hi, 0.0)`.

```sh
sh stealth-radii/verify_stealth.sh
# Fast controls-only check (~4s):
STEALTH_CONTROLS_ONLY=1 sh stealth-radii/verify_stealth.sh
# All 23 unconditional Matérn-II certificates (3 exact controls + 20 strict MIT improvements across 19 dims):
STEALTH_UNCOND_ONLY=1 sh stealth-radii/verify_stealth.sh
```

---

## 1. Exact Soundness Controls & Park $H_{12}$ Reproductions (`controls/`, 10 Certificates)

| Dim $d$ | Kind / Method | Mathematical Scope | Exact / MIT Reference | **C11-Verified Bound** | Tamper Test | Certificate File |
|---:|---|---|---:|---:|---:|---|
| 1 | LB (`Z_1` lattice) | Explicit periodic construction | `1.0000000000000000` | **`>= 0.99999999999999845`** | 6/6 REJECTED | `controls/stealth_lb_d1_Z1_control.cert.json` |
| 2 | LB (`A_2` lattice) | Explicit periodic construction | `1.0745699318235420` | **`>= 1.0745699318235395`** | 6/6 REJECTED | `controls/stealth_lb_d2_A2_control.cert.json` |
| 8 | LB (`E_8` lattice) | Explicit periodic construction | `1.4142135623730949` | **`>= 1.4142135623729106`** | 6/6 REJECTED | `controls/stealth_lb_d8_E8_control.cert.json` |
| 1 | UB (`lp_2pt`, $D=41$) | `all_stationary_l2_point_processes` | `1.0000000000000000` | **`<= 1.0000002056442217`** | 6/6 REJECTED | `controls/stealth_lp2_d1_D41.cert.json` |
| 2 | UB (`lp_2pt`, $D=41$) | `all_stationary_l2_point_processes` | `1.0745699318235420` | **`<= 1.074570035389961`** | 6/6 REJECTED | `controls/stealth_lp2_d2_D41.cert.json` |
| 8 | UB (`lp_2pt`, $D=41$) | `all_stationary_l2_point_processes` | `1.4142135623730949` | **`<= 1.4142143314511399`** | 6/6 REJECTED | `controls/stealth_lp2_d8_D41.cert.json` |
| 24 | UB (`lp_2pt`, $D=41$) | `all_stationary_l2_point_processes` | `2.0000000000000000` | **`<= 2.0001576143828106`** | 6/6 REJECTED | `controls/stealth_lp2_d24_D41.cert.json` |
| 10 | LB (Park $H_{12}$, $k=24$) | Explicit periodic construction | `1.4554888120826024` | **`>= 1.4554888120825997`** | 6/6 REJECTED | `controls/stealth_lb_d10_k24.cert.json` |
| 11 | LB (Park $H_{12}$, $k=24$) | Explicit periodic construction | `1.4981532695504101` | **`>= 1.498153269550407`** | 6/6 REJECTED | `controls/stealth_lb_d11_k24.cert.json` |
| 12 | LB (Park $H_{12}$, $k=24$) | Explicit periodic construction | `1.5346607722884436` | **`>= 1.5346607722884404`** | 6/6 REJECTED | `controls/stealth_lb_d12_k24.cert.json` |

---

## 1B. Unconditional Zero-Caveat Upper Bounds (`unconditional/`, `scope: all_stationary_l2_point_processes`)

Every row below holds for **all stationary locally $L^2$ point processes of intensity $1$ on $\mathbb{R}^d$** with zero lattice or positive-bispectrum assumption, verified by `stealth_c11_verifier.c` (0-ULP slack, chained `--sp3-cert` replay where listed, and **6/6** active tamper rejection):

### Strict Improvements Over Live MIT Table (20 Certificates Across 19 Dimensions)

| Dim $d$ | Method | $D$ | Packing Anchor (`sp_source`) | `gain_rel_lo` | C11 Derived `R_UB` | Claimed Hex Upper Bound | Live MIT Upper | Delta vs MIT (Derived) | Certificate File |
|---:|---|---:|---|---:|---:|---|---:|---:|---|
| **3** | `lp_2pt_matern2` | 55 | Hales–Flyspeck (`1/sqrt(32)`) | `4.953e-06` | **`<= 1.1419601282960279`** | `0x1.24577fbc5e0e4p+0` | `1.1419619994409846` | **`-1.871145e-06`** | `unconditional/stealth_matern2_d3_D55_hales.cert.json` |
| **3** | `lp_2pt_matern2` | 59 | Self-contained SP3 (`d3_D55_da14_mr1`) | `9.470e-09` | **`<= 1.1419619978761129`** | `0x1.24579f1a27192p+0` | `1.1419619994409846` | **`-1.564872e-09`** | `unconditional/stealth_matern2_d3_D59_sp3.cert.json` |
| **4** | `lp_2pt_matern2` | 57 | Self-contained SP3 (`d4_D55_da14_mr1`) | `4.451e-08` | **`<= 1.2038069911434588`** | `0x1.342cb1e9a8460p+0` | `1.2038070015137623` | **`-1.037030e-08`** | `unconditional/stealth_matern2_d4_D57.cert.json` |
| **5** | `lp_2pt_matern2` | 57 | Self-contained SP3 (`d5_D55_da14_mr1`) | `8.441e-08` | **`<= 1.2612432374534706`** | `0x1.42e0d63929f01p+0` | `1.2612432538551848` | **`-1.640171e-08`** | `unconditional/stealth_matern2_d5_D57.cert.json` |
| **6** | `lp_2pt_matern2` | 65 | Self-contained SP3 (`d6_D55_da16_mr1`) | `1.365e-08` | **`<= 1.3150827254216311`** | `0x1.50a942f1386fap+0` | `1.3150827265517071` | **`-1.130076e-09`** | `unconditional/stealth_matern2_d6_D65.cert.json` |
| **7** | `lp_2pt_matern2` | 71 | Self-contained SP3 (`d7_D55_da16_mr1`) | `9.906e-09` | **`<= 1.3659223604514685`** | `0x1.5dad167b03a16p+0` | `1.3659223615064033` | **`-1.054935e-09`** | `unconditional/stealth_matern2_d7_D71.cert.json` |
| **9** | `lp_2pt_matern2_qd` | 91 | Self-contained SP3 (`d9_D65_da18_mr1`) | `1.848e-09` | **`<= 1.4603062340578041`** | `0x1.75d6a11d6c565p+0` | `1.4603062342103026` | **`-1.524985e-10`** | `unconditional/stealth_matern2_qd_d9_D91.cert.json` |
| **10** | `lp_2pt_matern2_qd` | 89 | Self-contained SP3 (`d10_D65_da18_mr1`) | `6.447e-09` | **`<= 1.5044775164497917`** | `0x1.81257042b81abp+0` | `1.5044775167553952` | **`-3.056035e-10`** | `unconditional/stealth_matern2_qd_d10_D89.cert.json` |
| **11** | `lp_2pt_matern2` | 85 | Self-contained SP3 (`d11_D65_da18_mr1`) | `1.740e-08` | **`<= 1.5469510780916746`** | `0x1.8c04fc60ea6a4p+0` | `1.5469510784906266` | **`-3.989520e-10`** | `unconditional/stealth_matern2_d11_D85.cert.json` |
| **12** | `lp_2pt_matern2_qd` | 91 | Self-contained SP3 (`d12_D65_da20_mr1`) | `1.661e-08` | **`<= 1.5879104094075052`** | `0x1.96814bed6219bp+0` | `1.5879104104752624` | **`-1.067757e-09`** | `unconditional/stealth_matern2_qd_d12_D91.cert.json` |
| **13** | `lp_2pt_matern2_qd` | 107 | Self-contained SP3 (`d13_D65_da20_mr1`) | `4.957e-09` | **`<= 1.6275082030817503`** | `0x1.a0a460aa35353p+0` | `1.6275082034878632` | **`-4.061129e-10`** | `unconditional/stealth_matern2_qd_d13_D107.cert.json` |
| **14** | `lp_2pt_matern2_qd` | 129 | Self-contained SP3 (`d14_D75_da22_mr1`) | `1.110e-09` | **`<= 1.6658731084250213`** | `0x1.aa76a8f7f8a8fp+0` | `1.6658731085328777` | **`-1.078564e-10`** | `unconditional/stealth_matern2_qd_d14_D129.cert.json` |
| **15** | `lp_2pt_matern2_qd` | 155 | Self-contained SP3 (`d15_D75_da22_mr1`) | `1.220e-10` | **`<= 1.70311471083799`** | `0x1.b3ff536062badp+0` | `1.7031147108493787` | **`-1.138870e-11`** | `unconditional/stealth_matern2_qd_d15_D155.cert.json` |
| **16** | `lp_2pt_matern2_qd` | 185 | Self-contained SP3 (`d16_D75_da22_mr1`) | `1.344e-11` | **`<= 1.7393272583614761`** | `0x1.bd448d1bb4319p+0` | `1.7393272583625206` | **`-1.044500e-12`** | `unconditional/stealth_matern2_qd_d16_D185.cert.json` |
| **17** | `lp_2pt_matern2_qd` | 159 | Self-contained SP3 (`d17_D75_da22_mr1`) | `1.787e-10` | **`<= 1.7745925041291062`** | `0x1.c64bb1c0f614ep+0` | `1.7745925041367820` | **`-7.675800e-12`** | `unconditional/stealth_matern2_qd_d17_D159.cert.json` |
| **18** | `lp_2pt_matern2_qd` | 149 | Self-contained SP3 (`d18_D75_da24_mr1`) | `4.878e-10` | **`<= 1.8089819066180859`** | `0x1.cf19702ffafbdp+0` | `1.8089819066308510` | **`-1.276510e-11`** | `unconditional/stealth_matern2_qd_d18_D149.cert.json` |
| **19** | `lp_2pt_matern2_qd` | 157 | Self-contained SP3 (`d19_D75_da24_mr1`) | `1.049e-09` | **`<= 1.8425583562618633`** | `0x1.d7b1e7891dc09p+0` | `1.8425583563286747` | **`-6.681140e-11`** | `unconditional/stealth_matern2_qd_d19_D157.cert.json` |
| **20** | `lp_2pt_matern2_qd` | 161 | Self-contained SP3 (`d20_D75_da24_mr1`) | `1.049e-09` | **`<= 1.8753775474762442`** | `0x1.e018be32102b0p+0` | `1.8753775475072483` | **`-3.100410e-11`** | `unconditional/stealth_matern2_qd_d20_D161.cert.json` |
| **21** | `lp_2pt_matern2_qd` | 165 | Self-contained SP3 (`d21_D75_da24_mr1`) | `4.546e-10` | **`<= 1.9074890802806517`** | `0x1.e851345148531p+0` | `1.9074890802830911` | **`-2.439400e-12`** | `unconditional/stealth_matern2_qd_d21_D165.cert.json` |
| **22** | `lp_2pt_matern2_qd` | 193 | Self-contained SP3 (`d22_D75_da24_mr1`) | `7.567e-11` | **`<= 1.9389373549672957`** | `0x1.f05e32d093c88p+0` | `1.9389373549681346` | **`-8.389000e-13`** | `unconditional/stealth_matern2_qd_d22_D193.cert.json` |

### `lp_2pt_matern2` Exact-Dimension Soundness Controls (3 Certificates, `gain_rel_lo = 0`)

| Dim $d$ | $D$ | `gain_rel_lo` | C11 Derived `R_UB` | Exact Reference | Delta vs Exact | Tamper Test | Certificate File |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 55 | `0` | **`<= 1.0000000000000016`** | `1.0000000000000000` | `+1.600e-15` | 6/6 REJECTED | `unconditional/stealth_matern2_d1_D55.cert.json` |
| 2 | 55 | `0` | **`<= 1.0745699318235429`** | `1.0745699318235420` | `+9.000e-16` | 6/6 REJECTED | `unconditional/stealth_matern2_d2_D55.cert.json` |
| 8 | 65 | `0` | **`<= 1.4142135693324274`** | `1.4142135623730949` | `+6.959e-09` | 6/6 REJECTED | `unconditional/stealth_matern2_d8_D65.cert.json` |

---

## 2. All 44 Non-Exact Dimensions (`d = 3..7, 9..23, 25..48`, `certs/`)

Every row below reports the **conservative outward-rounded radius upper bound independently derived by `stealth_c11_verifier.c`** under `"scope": "lattices_and_positive_bispectrum"` (all 44 pass exact BigInt PD, 106-bit EFT-DDI pair/tail, All-Scale 2D+1D triangle certification, and 6/6 active tamper rejection):

| Dim $d$ | $D$ | $d_{\mathrm{ang}}$ | Live MIT Lower | Live MIT Upper (2-pt LP) | **Calistra C11-Verified Upper** | Delta vs MIT Upper | Certificate File |
|---:|---:|---:|---:|---:|---:|---:|---|
| 3 | 55 | 14 | `1.1224620483093730` | `1.1419619994409846` | **`<= 1.1394839154118679`** | **-2.478084e-03** | `certs/stealth_cds3_d3_D55_da14_mr1.cert.json` |
| 4 | 55 | 14 | `1.1892071150027210` | `1.2038070015137623` | **`<= 1.199359288721169`** | **-4.447713e-03** | `certs/stealth_cds3_d4_D55_da14_mr1.cert.json` |
| 5 | 55 | 14 | `1.2311444133449163` | `1.2612432538551848` | **`<= 1.2552488329851335`** | **-5.994421e-03** | `certs/stealth_cds3_d5_D55_da14_mr1.cert.json` |
| 6 | 55 | 16 | `1.2904907420478493` | `1.3150827265517071` | **`<= 1.3114731406267384`** | **-3.609586e-03** | `certs/stealth_cds3_d6_D55_da16_mr1.cert.json` |
| 7 | 55 | 16 | `1.3459001926323562` | `1.3659223615064033` | **`<= 1.3623301122801708`** | **-3.592249e-03** | `certs/stealth_cds3_d7_D55_da16_mr1.cert.json` |
| 9 | 65 | 18 | `1.4142135623730949` | `1.4603062342103026` | **`<= 1.4577625623715347`** | **-2.543672e-03** | `certs/stealth_cds3_d9_D65_da18_mr1.cert.json` |
| 10 | 65 | 18 | `1.4554888120826024` | `1.5044775167553952` | **`<= 1.5001842969116848`** | **-4.293220e-03** | `certs/stealth_cds3_d10_D65_da18_mr1.cert.json` |
| 11 | 65 | 18 | `1.4981532695504101` | `1.5469510784906266` | **`<= 1.5403071210864181`** | **-6.643957e-03** | `certs/stealth_cds3_d11_D65_da18_mr1.cert.json` |
| 12 | 65 | 20 | `1.5346607722884436` | `1.5879104104752624` | **`<= 1.5806081101415375`** | **-7.302300e-03** | `certs/stealth_cds3_d12_D65_da20_mr1.cert.json` |
| 13 | 65 | 20 | `1.5350402047198868` | `1.6275082034878632` | **`<= 1.6220380582889113`** | **-5.470145e-03** | `certs/stealth_cds3_d13_D65_da20_mr1.cert.json` |
| 14 | 75 | 22 | `1.5775436348394221` | `1.6658731085328777` | **`<= 1.6621550003408028`** | **-3.718108e-03** | `certs/stealth_cds3_d14_D75_da22_mr1.cert.json` |
| 15 | 75 | 22 | `1.6245047927124709` | `1.7031147108493787` | **`<= 1.7011168208345147`** | **-1.997890e-03** | `certs/stealth_cds3_d15_D75_da22_mr1.cert.json` |
| 16 | 75 | 22 | `1.6817928305074290` | `1.7393272583625206` | **`<= 1.7382542384161865`** | **-1.073020e-03** | `certs/stealth_cds3_d16_D75_da22_mr1.cert.json` |
| 17 | 75 | 22 | `1.6990235884354028` | `1.7745925041367820` | **`<= 1.7717598055903039`** | **-2.832699e-03** | `certs/stealth_cds3_d17_D75_da22_mr1.cert.json` |
| 18 | 75 | 24 | `1.7320508075688772` | `1.8089819066308510` | **`<= 1.8045694159370469`** | **-4.412491e-03** | `certs/stealth_cds3_d18_D75_da24_mr1.cert.json` |
| 19 | 75 | 24 | `1.7602611410053086` | `1.8425583563286747` | **`<= 1.8362176337222758`** | **-6.340723e-03** | `certs/stealth_cds3_d19_D75_da24_mr1.cert.json` |
| 20 | 75 | 24 | `1.8071014001374761` | `1.8753775475072483` | **`<= 1.8683012567933697`** | **-7.076291e-03** | `certs/stealth_cds3_d20_D75_da24_mr1.cert.json` |
| 21 | 75 | 24 | `1.8415906080098641` | `1.9074890802830911` | **`<= 1.9014898981009229`** | **-5.999182e-03** | `certs/stealth_cds3_d21_D75_da24_mr1.cert.json` |
| 22 | 75 | 24 | `1.8901799372393533` | `1.9389373549681346` | **`<= 1.9352301962421041`** | **-3.707159e-03** | `certs/stealth_cds3_d22_D75_da24_mr1.cert.json` |
| 23 | 75 | 26 | `1.9406255054995964` | `1.9697623045979658` | **`<= 1.966703029597497`** | **-3.059275e-03** | `certs/stealth_cds3_d23_D75_da26_mr1.cert.json` |
| 25 | 65 | 26 | `1.9724654089867184` | `2.0296831534729196` | **`<= 2.0278462334831397`** | **-1.836920e-03** | `certs/stealth_cds3_d25_D65_da26_mr1.cert.json` |
| 26 | 65 | 26 | `1.9581889111847020` | `2.0588415410788183` | **`<= 2.0558338146506157`** | **-3.007726e-03** | `certs/stealth_cds3_d26_D65_da26_mr1.cert.json` |
| 27 | 65 | 26 | `1.9597217689480486` | `2.0875023590523845` | **`<= 2.0830480347063958`** | **-4.454324e-03** | `certs/stealth_cds3_d27_D65_da26_mr1.cert.json` |
| 28 | 65 | 28 | `2.0000000000000000` | `2.1156905264609165` | **`<= 2.1096737165010619`** | **-6.016810e-03** | `certs/stealth_cds3_d28_D65_da28_mr1.cert.json` |
| 29 | 65 | 28 | `2.0000000000000000` | `2.1434289436957155` | **`<= 2.1369968887463653`** | **-6.432055e-03** | `certs/stealth_cds3_d29_D65_da28_mr1.cert.json` |
| 30 | 65 | 28 | `2.0000000000000000` | `2.1707387144220776` | **`<= 2.1653043767811462`** | **-5.434338e-03** | `certs/stealth_cds3_d30_D65_da28_mr1.cert.json` |
| 31 | 75 | 28 | `2.0224850413303614` | `2.1976393371069123` | **`<= 2.193886834502087`** | **-3.752503e-03** | `certs/stealth_cds3_d31_D75_da28_mr1.cert.json` |
| 32 | 75 | 28 | `2.0597671439071177` | `2.2241488710685267` | **`<= 2.2211952619642297`** | **-2.953609e-03** | `certs/stealth_cds3_d32_D75_da28_mr1.cert.json` |
| 33 | 75 | 30 | `2.0513753278894078` | `2.2502840810710825` | **`<= 2.2483198369189124`** | **-1.964244e-03** | `certs/stealth_cds3_d33_D75_da30_mr1.cert.json` |
| 34 | 65 | 30 | `2.0832320213011677` | `2.2760605637569342` | **`<= 2.2745283709291511`** | **-1.532193e-03** | `certs/stealth_cds3_d34_D65_da30_mr1.cert.json` |
| 35 | 85 | 32 | `2.0893757450244532` | `2.3014928586291070` | **`<= 2.2987711738843633`** | **-2.721685e-03** | `certs/stealth_cds3_d35_D85_da32_mr1.cert.json` |
| 36 | 85 | 34 | `2.1189261887185906` | `2.3265945458302895` | **`<= 2.3230465576367099`** | **-3.547988e-03** | `certs/stealth_cds3_d36_D85_da34_mr1.cert.json` |
| 37 | 85 | 34 | `2.1238615101614395` | `2.3513783325887454` | **`<= 2.3461905486908639`** | **-5.187784e-03** | `certs/stealth_cds3_d37_D85_da34_mr1.cert.json` |
| 38 | 85 | 34 | `2.1318490122648823` | `2.3758561298963561` | **`<= 2.3701137929562206`** | **-5.742337e-03** | `certs/stealth_cds3_d38_D85_da34_mr1.cert.json` |
| 39 | 85 | 34 | `2.1549467265409530` | `2.4000391207348080` | **`<= 2.3942400213828408`** | **-5.799099e-03** | `certs/stealth_cds3_d39_D85_da34_mr1.cert.json` |
| 40 | 85 | 34 | `2.1946410573397608` | `2.4239378209614575` | **`<= 2.4196256733733064`** | **-4.312148e-03** | `certs/stealth_cds3_d40_D85_da34_mr1.cert.json` |
| 41 | 85 | 36 | `2.2114374729966362` | `2.4475621337976805` | **`<= 2.4435626714736394`** | **-3.999462e-03** | `certs/stealth_cds3_d41_D85_da36_mr1.cert.json` |
| 42 | 85 | 36 | `2.2351955319241372` | `2.4709213987226875` | **`<= 2.4668034614620984`** | **-4.117937e-03** | `certs/stealth_cds3_d42_D85_da36_mr1.cert.json` |
| 43 | 85 | 36 | `2.2611809595117882` | `2.4940244354593242` | **`<= 2.4914609018540741`** | **-2.563534e-03** | `certs/stealth_cds3_d43_D85_da36_mr1.cert.json` |
| 44 | 95 | 38 | `2.2937532905435618` | `2.5168795836410061` | **`<= 2.5145405782827051`** | **-2.339005e-03** | `certs/stealth_cds3_d44_D95_da38_mr1.cert.json` |
| 45 | 95 | 38 | `2.3253162570178918` | `2.5394947386671269` | **`<= 2.5365453437664796`** | **-2.949395e-03** | `certs/stealth_cds3_d45_D95_da38_mr1.cert.json` |
| 46 | 95 | 38 | `2.3632916657167349` | `2.5618773841853217` | **`<= 2.5587968103528285`** | **-3.080574e-03** | `certs/stealth_cds3_d46_D95_da38_mr1.cert.json` |
| 47 | 95 | 38 | `2.4032415302433638` | `2.5840346215806069` | **`<= 2.581402181277543`** | **-2.632440e-03** | `certs/stealth_cds3_d47_D95_da38_mr1.cert.json` |
| 48 | 95 | 40 | `2.4494897427831779` | `2.6059731968018105` | **`<= 2.600663855380041`** | **-5.309341e-03** | `certs/stealth_cds3_d48_D95_da40_mr1.cert.json` |

---

## 2026-12-09 Independent Arithmetic Rigor Update (Following Henry Cohn's Review)

- **`qdi_lo_qd` exact outward lower endpoint:** Replaced the two-step subtraction in `stealth_c11_verifier.c` (which could return the unchanged midpoint when `x.rad` was smaller than `0.5 * ulp(c[3])`, e.g. `1 + 2^{-60} + 2^{-120} + 2^{-180} ± 2^{-240}`) with an exact Knuth-EFT / `nextafter(..., -INFINITY)` lower-endpoint loop guaranteeing `lo <= x.mid - x.rad` in $\mathbb{R}$ for every finite `QDI` (including sub-limb radii down to `2^{-1074}`).
- **Exact Knuth EFT `ddi_add`/`ddi_mul`/`ddi_div` + `ddi_abs_lo`:** Replaced heuristic DDI radii and `fabs(b.v.h) - fabs(b.v.l) - b.rad` in `stealth_c11_verifier.c` with exact Knuth `TwoSum`/`TwoProd` EFT and exact EFT denominator lower bound `ddi_abs_lo(b)`, plus subnormal `ldexp` guards in `qdi_exp_neg` and 4-limb outward positivity checks `qdi_lo_d(qdi_from_qd(...)) > 0`.
- **Adversarial `--self-test` & full replay:** `stealth_c11_verifier --self-test` (run automatically at startup) verifies both the `1 + 2^{-60} + 2^{-120} + 2^{-180} ± 2^{-240}` / `2^{-1074}` `qdi_lo_qd` cases and the `1 / ((1 - 2^{-54}) ± (1 - 2^{-53})) >= 2^{54}` opposite-sign limb `ddi_div` case. Under the repaired verifier, **all 23/23 unconditional Matérn-II + Turán certificates** (3 controls + 20 improvements across all 19 dimensions, including 19 explicit `--sp3-cert` replays) and **all 10/10 controls** pass with `6/6` active tamper rejection.
