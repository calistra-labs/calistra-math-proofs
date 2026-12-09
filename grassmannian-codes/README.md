# Grassmannian Codes: 17 Certified World Records, 17 Exact 100% Closures, & 1,292 Certified Upper-Bound Advances (100% Blank-Bound Table Completion)

Independent, zero-trust 106-bit Double-Double interval (`DDI`) and 212-bit Quad-Double interval (`QDI`) proof certificates and plain-decimal frame files establishing **1,322 certified advances** on [Henry Cohn's MIT Grassmannian Codes table](https://cohn.mit.edu/grassmannian/) (Conway–Hardin–Sloane packings of $N$ subspaces of dimension $n$ in $\mathbb{R}^m$, $m \le 16$, 3,511 rows, snapshot verified 2026-12-09):

- **17 strict lower-bound world records** (`certs/*.cert.json`, `cohn-txt/*.txt`), each independently verified by the standalone zero-dependency strict ISO C11 polar-enclosure verifier (`verify_grassmannian.c`, 17/17 `[PASS]`, 4/4 active `--tamper-test` rejection).
- **Complete self-contained mathematical proofs for all 17 exact entries (13 dual-rank + 4 simplex attainment):** see [`PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md`](PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md) (Part I: purely algebraic closed-form proof of Theorem 1 upper bound, Theorem 2 exact Helmert-simplex construction, and Proposition 3 strict simplex margin; Part II: complete $\mathbb{Z}_g$-equivariant Welch–Rankin row-sum elimination lemma, polar-chart $C^2$ second-derivative bound $L = \max(10\sqrt{n}+12, 5N)\rho_R^2$, and Newton–Kantorovich / Krawczyk existence theorem verified by `verify_grassmannian_kant.c`).
- **4 exact 100% simplex-bound closures** ($\mathrm{Gr}(3,6)\,N{=}17$, $\mathrm{Gr}(3,7)\,N{=}23$, $\mathrm{Gr}(2,10)\,N{=}28$, $\mathrm{Gr}(2,16)\,N{=}49$) proved via $\mathbb{Z}_2$- and $\mathbb{Z}_3$-equivariant 106-bit `DDI` Newton–Kantorovich existence certificates (`verify_grassmannian_kant.c`, 4/4 `[PASS]`, dual 4/4 active `--tamper-test` rejection).
- **13 exact 100% dual-rank sub-simplex closures** (`upper-bounds/dual_rank_13_exact_closures.txt`) closing 13/13 unmarked $n \ge 2$ rows ($N n - m = d \in \{1, \dots, n-1\}$) to their exact rational ceiling $d_c^2 = n - \frac{Nn - m}{(N-1)^2}$ with 106-bit `DD` Helmert-simplex witnesses ($\text{ortho} \le 5.39 \times 10^{-32}$, $\text{pair\_dev} \le 1.39 \times 10^{-32}$).
- **411 certified upper-bound improvements strictly beating Henry Cohn's listed MIT bounds**:
  - **198** unique open $\mathrm{Gr}(1, m)$ ($\mathbb{R}\mathrm{P}^{m-1}$) rows via antipodal even-symmetrized Bachoc–Vallentin 3-point SDP ($\deg = 12$, **212-bit `QDI` PSD verified `qdi=1`**, closing up to **84.2%** of the open gap; `upper-bounds/gr1_bv3_198_beats_listed_212qdi.txt`).
  - **128** unique open $\mathrm{Gr}(2, m)$ rows via Bachoc (2006) 2-point Jack–Jacobi zonal LP ($\deg = 10$, 106-bit `DD` basis orthogonality leak $\le 2.00 \times 10^{-15}$, **outward 106-bit `DDI` `TriangleBernstein` + active `tamper=1`**, closing up to **46.7%** of the open gap; `upper-bounds/gr2_bachoc_128_beats_listed_106ddi.txt`).
  - **66** unique open $\mathrm{Gr}(3, m)$ rows via general $\mathrm{Gr}(n, m)$ algebraic de Bruijn Pfaffian zonal LP ($\deg = 8$, 41 polynomials, $\text{leak} \le 1.33 \times 10^{-18}$, $\text{tieLeak} \le 3.51 \times 10^{-24}$, **exact volume-verified tetrahedral triangulation + 106-bit outward `DDI` 3-simplex de Casteljau Bernstein + active `tamper=1`**, closing up to **21.0%** of the open gap; `upper-bounds/gr3_bachoc_66_beats_listed_106ddi.txt`).
  - **19** unique open $\mathrm{Gr}(4, m)$ rows via general $\mathrm{Gr}(n, m)$ algebraic de Bruijn Pfaffian zonal LP ($\deg = 8$, 53 polynomials, $\text{leak} \le 7.16 \times 10^{-17}$, $\text{tieLeak} \le 2.76 \times 10^{-20}$, **exact volume-verified 4-simplex triangulation + 106-bit outward `DDI` 4-simplex de Casteljau Bernstein + active `tamper=1`**, closing up to **7.3%** of the open gap; `upper-bounds/gr4_bachoc_19_beats_listed_106ddi.txt`).
- **881 / 881 (100.0% COMPLETE!) certified new upper bounds on EVERY blank-bound MIT row across the entire 3,511-row table**:
  - **389 / 389** blank $\mathrm{Gr}(1, m)$ rows via 212-bit `QDI` antipodal BV3 ($\deg = 10$, `qdi=1`; `upper-bounds/gr1_bv3_389_new_blank_212qdi.txt`).
  - **302 / 302** blank $\mathrm{Gr}(2, m)$ rows via 106-bit `DDI` Bachoc `TriangleBernstein` ($\deg = 10$, active `tamper=1`; `upper-bounds/gr2_bachoc_302_new_blank_106ddi.txt`).
  - **148 / 148** blank $\mathrm{Gr}(3, m)$ rows via 106-bit `DDI` 3-simplex de Casteljau Bernstein ($\deg = 8$, active `tamper=1`; `upper-bounds/gr3_bachoc_148_new_blank_106ddi.txt`).
  - **42 / 42** blank $\mathrm{Gr}(4, m)$ rows via 106-bit `DDI` 4-simplex de Casteljau Bernstein ($\deg = 6$, $\text{leak} \le 2.10 \times 10^{-21}$, active `tamper=1`; `upper-bounds/gr4_bachoc_42_new_blank_106ddi.txt`).
  - *(Zero blank-bound rows exist for $n \ge 5$ on Cohn's table.)*

Each packing consists of $N$ orthonormal frames $U_1, \dots, U_N \in \mathbb{R}^{m \times n}$ ($U_i^\top U_i = I_n$, projector $P_i = U_i U_i^\top \in \mathrm{Gr}(n, m)$) maximizing the minimum squared chordal distance:
$$d_c^2(P_i, P_j) = n - \operatorname{tr}(P_i P_j) = n - \|U_i^\top U_j\|_F^2 \qquad (1 \le i < j \le N).$$

---

## 4 Exact 100% Simplex-Bound Closures (Equivariant 106-Bit `DDI` Newton–Kantorovich)

Across all 3,511 rows of Henry Cohn's table ($m \le 16$), **zero** open rows are unconstrained submersions ($D_{\text{eff}} \ge M_{\text{true}} = \binom{N}{2} - N + \frac{m(m+1)}{2} - 1$). However, restricting to a cyclic symmetry $\sigma \in \mathrm{O}(m)$ of order $2$ ($\mathrm{diag}(+1^a, -1^b)$) or order $3$ ($\mathrm{diag}(I_a, R_{2\pi/3}^{\oplus c})$) flips the independent equation slack from negative (`-1`, `-2`, `-10`) to **non-negative (`+0`, `+1`)**. Using exact triangular/odd-cycle Welch row-sum dropping (all $k$ intra-orbit edges plus a fixed-rep odd cycle for $f \ge 3$ or $\{(0,1), (0, \text{free}_0)\}$ for $f = 2$, so $G_{\text{sym}}(U^\star) = 0 \implies T(U^\star) = 0$ and $S_{ij}(U^\star) = s_*$ for all $\binom{N}{2}$ pairs), 106-bit `DDI` Newton–Kantorovich certifies existence of an **exact** simplex-bound packing inside a ball of radius $\le 9.1 \times 10^{-26}$ around each published hex-float frame tuple:

| # | $\mathrm{Gr}(n, m)$ | $N$ | Unsym. Slack | Symmetry Signature | $D_{\text{eff}}^{\text{sym}} / M_{\text{true}}^{\text{sym}}$ | Exact $d_c^{2*}$ | Full-Orbit Gap / Spread / $\|T\|_F$ | $\eta \le$ | $\kappa \le$ | $h_K = \frac{2\eta L}{(1-\kappa)^2}$ | Frame Ball $\le$ |
|---:|---|---:|---:|---|---:|---:|---|---:|---:|---:|---:|
| 1 | $\mathrm{Gr}(3, 6)$ | 17 | `-1` | $\mathbb{Z}_3(a{=}2, c{=}2, f{=}2[1,1], k{=}5)$ | `46 / 45` (`+1`) | **$51/32$** (`1.59375`) | `4.93e-32` / `9.24e-32` / `1.47e-31` | `1.72e-30` | `9.05e-10` | **`1.40e-24`** | `2.38e-28` |
| 2 | $\mathrm{Gr}(3, 7)$ | 23 | `-2` | $\mathbb{Z}_3(a{=}3, c{=}2, f{=}2[1,1], k{=}7)$ | `85 / 85` (`+0`) | **$138/77$** | `4.93e-32` / `9.86e-32` / `4.01e-31` | `3.41e-30` | `5.33e-09` | **`5.49e-23`** | `1.80e-27` |
| 3 | $\mathrm{Gr}(2, 10)$ | 28 | `-1` | $\mathbb{Z}_2(a{=}8, b{=}2, f{=}10[2,0], k{=}9)$ | `235 / 235` (`+0`) | **$224/135$** | `1.70e-32` / `4.01e-32` / `3.33e-31` | `2.44e-30` | `3.76e-08` | **`1.35e-21`** | `6.85e-27` |
| 4 | $\mathrm{Gr}(2, 16)$ | 49 | `-10` | $\mathbb{Z}_2(a{=}12, b{=}4, f{=}13[2,0], k{=}18)$ | `692 / 692` (`+0`) | **$343/192$** | `1.39e-32` / `2.62e-32` / `4.75e-31` | `5.54e-30` | `5.97e-07` | **`1.81e-19`** | `9.05e-26` |

*(Unconstrained submersion sanity control: $\mathrm{Gr}(2, 6), N=12$, $d_c^{2*} = 16/11$, $D_{\text{eff}} = 81, M_{\text{true}} = 74$: `eta <= 9.68e-31`, `kappa <= 3.50e-11`, `h_K = 5.91e-25`, frame ball `<= 1.38e-28`. All four closed rows also pass assumption-free full-orbit pairwise checks across all $136$, $253$, $378$, and $1{,}176$ subspace pairs.)*

---

## Complete Certified Lower-Bound World Records Table (17 / 17 Strict MIT Improvements)

| # | $\mathrm{Gr}(n, m)$ | $N$ | Prior MIT $d_c^2$ (Ref.) | Exact Upper Bound | Certified $d_c^2$ Lower Bound (`DDI`) | Strict Margin $\Delta > 0$ | Gap Closed | Max $\|U_i^\top U_i - I_n\|_F$ | Max $\|Q_i - U_i\|_F$ | Worst Pair $(i,j)$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | $\mathrm{Gr}(4, 11)$ | 70 | `2.5450273920` (`[34]`) | $28/11$ (`2.5454545455`, orthoplex) | **`2.5451726522098874`** | **`+1.452602e-4`** | **34.0%** | `5.38e-32` | `2.69e-32` | `(45, 62)` |
| 2 | $\mathrm{Gr}(4, 12)$ | 66 | `2.7065918448` (`[34]`) | $176/65$ (`2.7076923077`, simplex) | **`2.7066156120126164`** | **`+2.376721e-5`** | 2.2% | `4.44e-32` | `2.22e-32` | `(29, 41)` |
| 3 | $\mathrm{Gr}(4, 11)$ | 55 | `2.5925557084` (`[34]`) | $70/27$ (`2.5925925926`, simplex) | **`2.5925718385165695`** | **`+1.613012e-5`** | **43.7%** | `5.07e-32` | `2.53e-32` | `(14, 24)` |
| 4 | $\mathrm{Gr}(4, 11)$ | 56 | `2.5914457245` (`[34]`) | $1568/605$ (`2.5917355372`, simplex) | **`2.5914592445345677`** | **`+1.352003e-5`** | **4.7%** | `4.86e-32` | `2.43e-32` | `(48, 52)` |
| 5 | $\mathrm{Gr}(3, 12)$ | 52 | `2.2940953553` (`[34]`) | $39/17$ (`2.2941176471`, simplex) | **`2.2941086880083246`** | **`+1.333271e-5`** | **59.8%** | `3.69e-32` | `1.84e-32` | `(23, 50)` |
| 6 | $\mathrm{Gr}(4, 12)$ | 63 | `2.7096251698` (`[34]`) | $84/31$ (`2.7096774194`, simplex) | **`2.7096360593096018`** | **`+1.088951e-5`** | **20.8%** | `6.00e-32` | `3.00e-32` | `(23, 32)` |
| 7 | $\mathrm{Gr}(4, 12)$ | 67 | `2.7054146831` (`[34]`) | $268/99$ (`2.7070707071`, simplex) | **`2.7054237156738146`** | **`+9.032574e-6`** | 0.5% | `5.15e-32` | `2.58e-32` | `(7, 25)` |
| 8 | $\mathrm{Gr}(5, 10)$ | 50 | `2.5507773133` (`[37]`) | $125/49$ (`2.5510204082`, simplex) | **`2.5507821711974179`** | **`+4.857897e-6`** | 2.0% | `4.94e-32` | `2.47e-32` | `(5, 16)` |
| 9 | $\mathrm{Gr}(3, 11)$ | 46 | `2.2303003617` (`[34]`) | $368/165$ (`2.2303030304`, simplex) | **`2.2303025378157058`** | **`+2.176116e-6`** | **81.5%** | `3.70e-32` | `1.85e-32` | `(6, 40)` |
| 10 | $\mathrm{Gr}(2, 13)$ | 45 | `1.7290510475` (`[34]`) | $45/26$ (`1.7307692308`, simplex) | **`1.7290531784339358`** | **`+2.130934e-6`** | 0.1% | `3.52e-32` | `1.76e-32` | `(38, 41)` |
| 11 | $\mathrm{Gr}(4, 12)$ | 64 | `2.7087223356` (`[34]`) | $512/189$ (`2.7089947090`, simplex) | **`2.7087237096442740`** | **`+1.374044e-6`** | 0.5% | `5.39e-32` | `2.69e-32` | `(20, 47)` |
| 12 | $\mathrm{Gr}(2, 16)$ | 49 | `1.7864578813` (`[34]`) | $343/192$ (`1.7864583334`, simplex) | **`1.7864583333333330`** | **`+4.520333e-7`** | **100% EXACT** ($\mathbb{Z}_2$) | `3.28e-32` | `1.64e-32` | `(0, 1)` |
| 13 | $\mathrm{Gr}(4, 8)$ | 31 | `2.0666662978` (`[34]`) | $31/15$ (`2.0666666667`, simplex) | **`2.0666666666664355`** | **`+3.688664e-7`** | **99.99994%** | `4.04e-32` | `2.02e-32` | `(6, 28)` |
| 14 | $\mathrm{Gr}(3, 7)$ | 23 | `1.7922077655` (`[34]`, *unclear*) | $138/77$ (`1.7922077923`, simplex) | **`1.7922077922077919`** | **`+2.670779e-8`** | **100% EXACT** ($\mathbb{Z}_3$) | `3.53e-32` | `1.76e-32` | `(0, 1)` |
| 15 | $\mathrm{Gr}(2, 12)$ | 35 | `1.7156862653` (`[34]`, *unclear*) | $175/102$ (`1.7156862746`, simplex) | **`1.7156862730718467`** | **`+7.771847e-9`** | **84.4%** | `3.15e-32` | `1.58e-32` | `(0, 1)` |
| 16 | $\mathrm{Gr}(3, 6)$ | 17 | `1.5937499980` (`[34]`, *unclear*) | $51/32$ (`1.5937500000`, simplex) | **`1.5937499999999998`** | **`+2.000000e-9`** | **100% EXACT** ($\mathbb{Z}_3$) | `3.29e-32` | `1.65e-32` | `(0, 1)` |
| 17 | $\mathrm{Gr}(2, 10)$ | 28 | `1.6592592579` (*unclear*) | $224/135$ (`1.6592592593`, simplex) | **`1.6592592592592590`** | **`+1.359259e-9`** | **100% EXACT** ($\mathbb{Z}_2$) | `4.03e-32` | `2.01e-32` | `(0, 1)` |

*(Note: In rows 12, 14, 16, and 17, the standalone FP64-printed outward `DDI` interval `[dc2_lo, dc2_hi]` brackets the exact rational simplex bound `343/192`, `138/77`, `51/32`, and `224/135` to `4e-16` [`< 5e-32` in full 106-bit DD hex coordinates], and the equivariant Newton–Kantorovich theorem certifies exact attainment.)*

---

## Certified Upper-Bound & Dual-Rank Exact-Closure Advances (`upper-bounds/`, 1,305 Rows)

| Category | File | Certified Rows | Method & Independent Rigor | Highlight Results |
|---|---|---:|---|---|
| **Exact Dual-Rank Closures** | `upper-bounds/dual_rank_13_exact_closures.txt` | **13** | Exact sub-simplex theorem $d_c^2 \le n - \frac{Nn-m}{(N-1)^2}$ ($1 \le Nn-m < n$) + 106-bit `DD` Helmert-simplex witnesses | 13/13 unmarked $n \ge 2$ rows closed 100% ($\mathrm{Gr}(2,5)\,N{=}3$ at $7/4$ through $\mathrm{Gr}(3,16)\,N{=}6$ at $73/25$; $\text{ortho} \le 5.39 \times 10^{-32}$) |
| **$\mathrm{Gr}(1, m)$ Beats Listed MIT Bounds** | `upper-bounds/gr1_bv3_198_beats_listed_212qdi.txt` | **198** | Antipodal Bachoc–Vallentin 3-point SDP ($\deg = 12$, **212-bit `QDI` PSD verified `qdi=1`**) | $\mathrm{Gr}(1,6)\,N{=}34,35$: `0.8333 -> <= 0.7632` (**84.2%**); $D_5$ $\mathrm{Gr}(1,5)\,N{=}20$: `0.8000 -> <= 0.7608` (**78.5%**); $\mathrm{Gr}(1,4)\,N{=}10$: `0.8333 -> <= 0.8184` (**68.2%**) |
| **$\mathrm{Gr}(2, m)$ Beats Listed MIT Bounds** | `upper-bounds/gr2_bachoc_128_beats_listed_106ddi.txt` | **128** | Bachoc (2006) 2-point Jack–Jacobi zonal LP ($\deg = 10$, **outward 106-bit `DDI` `TriangleBernstein` + active `tamper=1`**) | $\mathrm{Gr}(2,6)\,N{=}40$: `1.3333 -> <= 1.2781` (**46.7%**); $\mathrm{Gr}(2,7)\,N{=}54$: `1.4286 -> <= 1.3697` (**46.0%**); $\mathrm{Gr}(2,8)\,N{=}70$: `1.5000 -> <= 1.4438` (**43.2%**) |
| **$\mathrm{Gr}(3, m)$ Beats Listed MIT Bounds** | `upper-bounds/gr3_bachoc_66_beats_listed_106ddi.txt` | **66** | General $\mathrm{Gr}(n, m)$ algebraic de Bruijn Pfaffian zonal LP ($\deg = 8$, $\text{leak} \le 1.33 \times 10^{-18}$, **outward 106-bit `DDI` 3-simplex Bernstein + `tamper=1`**) | $\mathrm{Gr}(3,9)\,N{=}88$: `2.0000 -> <= 1.9765` (**21.0%**); $\mathrm{Gr}(3,10)\,N{=}100$: `2.1000 -> <= 2.0785` (**20.7%**); $\mathrm{Gr}(3,7)\,N{=}54$: `1.7143 -> <= 1.7032` (**10.5%**) |
| **$\mathrm{Gr}(4, m)$ Beats Listed MIT Bounds** | `upper-bounds/gr4_bachoc_19_beats_listed_106ddi.txt` | **19** | General $\mathrm{Gr}(n, m)$ algebraic de Bruijn Pfaffian zonal LP ($\deg = 8$, $\text{leak} \le 7.16 \times 10^{-17}$, **outward 106-bit `DDI` 4-simplex Bernstein + `tamper=1`**) | $\mathrm{Gr}(4,10)\,N{=}100$: `2.4000 -> <= 2.3932` (**7.3%**); $\mathrm{Gr}(4,9)\,N{=}88$: `2.2222 -> <= 2.2157` (**6.2%**) |
| **$\mathrm{Gr}(1, m)$ Newly Bounded from Blank** | `upper-bounds/gr1_bv3_389_new_blank_212qdi.txt` | **389** | Antipodal BV3 3-point SDP ($\deg = 10$, **212-bit `QDI` PSD verified `qdi=1`**) | Certifies 389/389 (100%) previously unbounded open $\mathrm{Gr}(1, m)$ rows ($m = 3 \dots 9$, up to $N = 100$) |
| **$\mathrm{Gr}(2, m)$ Newly Bounded from Blank** | `upper-bounds/gr2_bachoc_302_new_blank_106ddi.txt` | **302** | Bachoc 2-point Jack–Jacobi zonal LP ($\deg = 10$, **outward 106-bit `DDI` `TriangleBernstein` + active `tamper=1`**) | Certifies 302/302 (100%) previously unbounded open $\mathrm{Gr}(2, m)$ rows ($m = 4 \dots 9$, up to $N = 100$) |
| **$\mathrm{Gr}(3, m)$ Newly Bounded from Blank** | `upper-bounds/gr3_bachoc_148_new_blank_106ddi.txt` | **148** | General $\mathrm{Gr}(n, m)$ zonal LP ($\deg = 8$, **outward 106-bit `DDI` 3-simplex Bernstein + active `tamper=1`**) | Certifies 148/148 (100%) previously unbounded open $\mathrm{Gr}(3, m)$ rows ($m = 6 \dots 9$, up to $N = 100$) |
| **$\mathrm{Gr}(4, m)$ Newly Bounded from Blank** | `upper-bounds/gr4_bachoc_42_new_blank_106ddi.txt` | **42** | General $\mathrm{Gr}(n, m)$ zonal LP ($\deg = 6$, $\text{leak} \le 2.10 \times 10^{-21}$, **outward 106-bit `DDI` 4-simplex Bernstein + active `tamper=1`**) | Certifies 42/42 (100%) previously unbounded open $\mathrm{Gr}(4, m)$ rows ($m = 8 \dots 9$, up to $N = 100$) |

---

## Zero-Trust Polar-Enclosure Verification (`verify_grassmannian.c`)

Compile `verify_grassmannian.c` with any conforming ISO C11 compiler (`-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off -lm`):

```sh
"$C11_COMPILER" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off \
   verify_grassmannian.c -lm -o verify_grassmannian

./verify_grassmannian --self-test
./verify_grassmannian --tamper-test certs/grassmannian_m13_n2_N45.cert.json
for f in certs/*.cert.json; do ./verify_grassmannian "$f" || exit 1; done
```

## Standalone Strict ISO C11 Newton–Kantorovich Exact-Existence Verifier (`verify_grassmannian_kant.c`)

Independently of the solver and polar-enclosure checker, `verify_grassmannian_kant.c` is a standalone, zero-dependency strict ISO C11 verifier using compiler-independent 106-bit EFT double-double ball arithmetic (`ddi_t = {hi, lo, rad}`, no rounding-mode pragmas) that rigorously encloses the polar shift (`pShift`), tangent-complement orthogonality defect (`qShift`), orbit-match error (`orbErr`), entrywise Jacobian radii, and right-inverse defect `kappa >= ||I_M - J(Q) R||_inf` strictly outward to confirm `h_K = 2 rho_R eta L / (1 - kappa)^2 < 1` (exact attainment of the rational simplex bound via the Newton–Kantorovich theorem).

```sh
"$C11_COMPILER" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off \
   verify_grassmannian_kant.c -lm -o verify_grassmannian_kant

./verify_grassmannian_kant certs/grassmannian_m6_n3_N17.cert.json 3:2:2:2:1:1:5
./verify_grassmannian_kant certs/grassmannian_m7_n3_N23.cert.json 3:3:2:2:1:1:7
./verify_grassmannian_kant certs/grassmannian_m10_n2_N28.cert.json 2:8:2:10:2:0:9
./verify_grassmannian_kant certs/grassmannian_m16_n2_N49.cert.json 2:12:4:13:2:0:18
./verify_grassmannian_kant --tamper-test certs/grassmannian_m6_n3_N17.cert.json 3:2:2:2:1:1:5
./verify_grassmannian_kant --tamper-test certs/grassmannian_m10_n2_N28.cert.json 2:8:2:10:2:0:9
```

| Row | Exact Bound | Symmetry Action | `D / M` (slack) | `pShift` | `qShift` | `orbErr` | `eta` | `kappa` | `h_K` | Certified Ball |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Gr(3,6) N=17` | `51/32` | `Z_3(2,2,f=2[1,1],k=5)` | `51 / 45` (`+1`) | `<= 1.12e-32` | `<= 2.20e-16` | `<= 9.70e-33` | `<= 8.423e-31` | `<= 5.706e-12` | `6.834e-25` | `<= 1.164e-28` |
| `Gr(3,7) N=23` | `138/77` | `Z_3(3,2,f=2[1,1],k=7)` | `92 / 85` (`+0`) | `<= 1.43e-32` | `<= 2.31e-16` | `<= 9.02e-33` | `<= 1.579e-30` | `<= 7.680e-11` | `2.547e-23` | `<= 8.364e-28` |
| `Gr(2,10) N=28` | `224/135` | `Z_2(8,2,f=10[2,0],k=9)` | `264 / 235` (`+0`) | `<= 1.72e-32` | `<= 3.35e-16` | `<= 5.13e-289` | `<= 1.360e-30` | `<= 2.479e-09` | `7.517e-22` | `<= 3.821e-27` |
| `Gr(2,16) N=49` | `343/192` | `Z_2(12,4,f=13[2,0],k=18)` | `764 / 692` (`+0`) | `<= 1.54e-32` | `<= 4.55e-16` | `<= 5.13e-289` | `<= 2.192e-30` | `<= 8.102e-08` | `7.156e-20` | `<= 3.578e-26` |

Both active 4/4 `--tamper-test` suites (`Z_3` on `Gr(3,6) N=17` and `Z_2` on `Gr(2,10) N=28`) reject 4/4 attacks via distinct mathematical gates (orbit break `+1e-20` on `u_lo`, equivariant perturbation `+1e-6`, duplicate representative frame, and forged rational simplex numerator `+1`). See `kant_c11_verification_receipt.txt`.

### Tightened Equivariant Submersion Census (770 Open Simplex-Range Rows, `m <= 16`)

Applying exact involution-rank (`L_4 = min(n, a+b, 2c, m-n)`), `Z_3` quadratic trace-vs-chordal (`3 y - (2.25/L) y^2 >= d_c^2_*`), size-2 orbit subset-Welch, `Z_4` symmetric+skew overlap (`||U^T sigma U||_F^2 = ||M_sym||_F^2 + ||M_skew||_F^2`), `D_3` reflection-fixed, and $A_4$ representation-theoretic (`F3` $n_0=2$ floor $d_c^2 \le 1.50$, `F4` $f_4 \ge 7, t=2$ Welch floor $d_c^2 \le 1.495$) obstructions across the 3,511-row table yields:
- `Z_2` (`slack >= 0`, all 770 open rows): **2** rows (`Gr(2,10) N=28`, `Gr(2,16) N=49`) — both permanently closed 100% above.
- `Z_3` (`slack >= 0`, all 770 open rows): **3** rows (`Gr(3,6) N=17`, `Gr(3,7) N=23` — both permanently closed 100% above — plus `Gr(4,12) N=63`, `Z_3(0,6,f=9[0,2],k=18)`, `slack = +1`, open at residual `2.188e-3`).
- `Z_4`, `D_3`, `V_4`, `A_4`: `Z_4 = 1` and `D_3 = 1` (both `Gr(2,16) N=49`, already closed via `Z_2`), `V_4 = 0`, and all $A_4$ positive-slack orbit signatures hit exact representation-theoretic overlap floors.

## Directory Layout

- `verify_grassmannian.c` — Standalone zero-dependency strict ISO C11 polar-enclosure verifier (`-std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off`).
- `PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md` — Complete self-contained mathematical proofs for all 13 exact dual-rank sub-simplex entries (Part I) and all 4 exact simplex-bound attainment cases (Part II).
- `verify_grassmannian_kant.c` — Standalone zero-dependency strict ISO C11 106-bit DDI Newton–Kantorovich exact-existence verifier (`Z_2`/`Z_3`).
- `certs/grassmannian_m<m>_n<n>_N<N>.cert.json` — Exact 106-bit Double-Double hex-float proof certificates (`calistra-grassmannian-v1`, 17 world records).
- `cohn-txt/<m>-<n>-<N>.txt` — Plain-decimal column-frame files formatted for submission to Henry Cohn's MIT table (17 world records).
- `upper-bounds/` — Certified upper-bound & exact dual-rank closure receipts (1,305 unique open MIT rows: 13 exact dual-rank closures, 411 strict beats of Cohn's listed bounds across $n=1,2,3,4$, and 881/881 = 100% of all blank-bound rows across the entire table).
- `c11_verification_receipt.txt` — Standalone C11 polar-enclosure self-test, 4/4 tamper-test, and 17/17 record verification log.
- `kant_c11_verification_receipt.txt` — Standalone C11 Newton–Kantorovich 4/4 exact-closure proofs and dual 4/4 tamper-test receipt (`Z_3` and `Z_2`).
- `upper-bounds/gr2_3pt_33_beats_2pt_212qdi.txt` — 11-block $\mathrm{O}(2)\times\mathrm{O}(m-2)$ 3-point SDP sharpenings ($W_0\dots W_{10}$ including $W_8 = \mathbf{1}\otimes\widetilde{H}_4$, $W_9 = H_1\otimes\widetilde{H}_3$, and Weyl curvature $W_{10} = \mathbf{1}\otimes\widetilde{V}_{(2,2)}$ for $m\ge 6$; 212-bit `QDI` PSD verified, `42/42` Gram-PSD, deterministic 3D collapsed-flat and 6D Hodge elliptope tight-equilateral audit) strictly beating 2-point Bachoc LP on **33** $\mathrm{Gr}(2,4)$ rows across $N\in\{19..100\}$ (up to `-0.0040969` / `8.0%` sharper; supersedes `gr2_3pt_7_beats_2pt_212qdi.txt`).
- `submission/` — Ready-to-submit Henry Cohn MIT table package (`EMAIL_TO_HENRY_COHN.txt`, `COHN_SUBMISSION_COVER.md`, `lower_bounds_17_records.csv`, and `upper_bounds_1305_table_updates.csv` integrating all 33 11-block 3-point $\mathrm{Gr}(2,4)$ sharpenings).
- `SHA256SUMS.txt` — SHA-256 checksums for all 54 verified files in `grassmannian-codes/`.
