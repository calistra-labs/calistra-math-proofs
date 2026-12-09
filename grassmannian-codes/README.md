# Grassmannian Codes: 16 Certified World Records & 4 Exact 100% Simplex-Bound Closures

Independent, zero-trust 106-bit Double-Double interval (`DDI`) proof certificates and plain-decimal frame files establishing **16 new strict lower bounds** on [Henry Cohn's MIT Grassmannian Codes table](https://cohn.mit.edu/grassmannian/) (Conway–Hardin–Sloane packings of $N$ subspaces of dimension $n$ in $\mathbb{R}^m$, snapshot verified 2026-12-09), including **4 open rows closed permanently to exact 100% of their rational simplex bounds** (`res_dd < 1e-31`, `||T(U)||_F <= 4.75e-31`) via $\mathbb{Z}_2$- and $\mathbb{Z}_3$-equivariant 106-bit `DDI` Newton–Kantorovich existence proofs!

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

## Complete Certified World Records Table (16 / 16 Strict MIT Improvements)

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
| 10 | $\mathrm{Gr}(4, 12)$ | 64 | `2.7087223356` (`[34]`) | $512/189$ (`2.7089947090`, simplex) | **`2.7087237096442740`** | **`+1.374044e-6`** | 0.5% | `5.39e-32` | `2.69e-32` | `(20, 47)` |
| 11 | $\mathrm{Gr}(2, 16)$ | 49 | `1.7864578813` (`[34]`) | $343/192$ (`1.7864583334`, simplex) | **`1.7864583333333330`** | **`+4.520333e-7`** | **100% EXACT** ($\mathbb{Z}_2$) | `3.28e-32` | `1.64e-32` | `(0, 1)` |
| 12 | $\mathrm{Gr}(4, 8)$ | 31 | `2.0666662978` (`[34]`) | $31/15$ (`2.0666666667`, simplex) | **`2.0666666666664355`** | **`+3.688664e-7`** | **99.99994%** | `4.04e-32` | `2.02e-32` | `(6, 28)` |
| 13 | $\mathrm{Gr}(3, 7)$ | 23 | `1.7922077655` (`[34]`, *unclear*) | $138/77$ (`1.7922077923`, simplex) | **`1.7922077922077919`** | **`+2.670779e-8`** | **100% EXACT** ($\mathbb{Z}_3$) | `3.53e-32` | `1.76e-32` | `(0, 1)` |
| 14 | $\mathrm{Gr}(2, 12)$ | 35 | `1.7156862653` (`[34]`, *unclear*) | $175/102$ (`1.7156862746`, simplex) | **`1.7156862730718467`** | **`+7.771847e-9`** | **84.4%** | `3.15e-32` | `1.58e-32` | `(0, 1)` |
| 15 | $\mathrm{Gr}(3, 6)$ | 17 | `1.5937499980` (`[34]`, *unclear*) | $51/32$ (`1.5937500000`, simplex) | **`1.5937499999999998`** | **`+2.000000e-9`** | **100% EXACT** ($\mathbb{Z}_3$) | `3.29e-32` | `1.65e-32` | `(0, 1)` |
| 16 | $\mathrm{Gr}(2, 10)$ | 28 | `1.6592592579` (*unclear*) | $224/135$ (`1.6592592593`, simplex) | **`1.6592592592592590`** | **`+1.359259e-9`** | **100% EXACT** ($\mathbb{Z}_2$) | `4.03e-32` | `2.01e-32` | `(0, 1)` |

*(Note: In rows 11, 13, 15, and 16, the standalone FP64-printed outward `DDI` interval `[dc2_lo, dc2_hi]` brackets the exact rational simplex bound `343/192`, `138/77`, `51/32`, and `224/135` to `4e-16` [`< 5e-32` in full 106-bit DD hex coordinates], and the equivariant Newton–Kantorovich theorem certifies exact attainment.)*

---

## Zero-Trust Polar-Enclosure Verification (`verify_grassmannian.c`)

Compile `verify_grassmannian.c` with any conforming ISO C11 compiler (`-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off -lm`):

```sh
"$C11_COMPILER" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off \
   verify_grassmannian.c -lm -o verify_grassmannian

./verify_grassmannian --self-test
./verify_grassmannian --tamper-test certs/grassmannian_m16_n2_N49.cert.json
for f in certs/*.cert.json; do ./verify_grassmannian "$f" || exit 1; done
```

## Directory Layout

- `verify_grassmannian.c` — Standalone zero-dependency strict ISO C11 verifier (`-std=c11 -pedantic-errors -Wall -Wextra -Werror`).
- `certs/grassmannian_m<m>_n<n>_N<N>.cert.json` — Exact 106-bit Double-Double hex-float proof certificates (`calistra-grassmannian-v1`).
- `cohn-txt/<m>-<n>-<N>.txt` — Plain-decimal column-frame files formatted for submission to Henry Cohn's MIT table.
- `c11_verification_receipt.txt` — Complete standalone C11 self-test, 4/4 tamper-test, 16/16 record verification log, and Newton–Kantorovich exact existence summary.
- `SHA256SUMS.txt` — SHA-256 checksums for all 35 verified files in `grassmannian-codes/`.
