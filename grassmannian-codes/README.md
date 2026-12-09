# Grassmannian Codes: 14 Certified World-Record Subspace Packings

Independent, zero-trust 106-bit Double-Double interval (`DDI`) proof certificates and plain-decimal frame files establishing **14 new strict lower bounds** on [Henry Cohn's MIT Grassmannian Codes table](https://cohn.mit.edu/grassmannian/) (Conway–Hardin–Sloane packings of $N$ subspaces of dimension $n$ in $\mathbb{R}^m$, snapshot verified 2026-12-09) — including **all three** overdetermined $\text{slack} = -1$ open rows (`Gr(4,8) N=31`, `Gr(3,6) N=17`, `Gr(2,10) N=28`), closing them to **99.99994%**, **99.96%**, and **99.33%** of their exact rational simplex bounds respectively.

Each packing consists of $N$ orthonormal frames $U_1, \dots, U_N \in \mathbb{R}^{m \times n}$ ($U_i^\top U_i = I_n$, projector $P_i = U_i U_i^\top \in \mathrm{Gr}(n, m)$) maximizing the minimum squared chordal distance:
$$d_c^2(P_i, P_j) = n - \operatorname{tr}(P_i P_j) = n - \|U_i^\top U_j\|_F^2 \qquad (1 \le i < j \le N).$$

---

## Certified World Records Table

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
| 11 | $\mathrm{Gr}(4, 8)$ | 31 | `2.0666662978` (`[34]`) | $31/15$ (`2.0666666667`, simplex) | **`2.0666666666664306`** | **`+3.688664e-7`** | **99.99994%** | `4.42e-32` | `2.21e-32` | `(1, 5)` |
| 12 | $\mathrm{Gr}(2, 16)$ | 49 | `1.7864578813` (`[34]`) | $343/192$ (`1.7864583334`, simplex) | **`1.7864580814094435`** | **`+2.001094e-7`** | **44.3%** | `4.02e-32` | `2.01e-32` | `(0, 1)` |
| 13 | $\mathrm{Gr}(3, 6)$ | 17 | `1.5937499980` (`[34]`, *unclear*) | $51/32$ (`1.5937500000`, simplex) | **`1.5937499999991300`** | **`+1.999130e-9`** | **99.96%** | `2.87e-32` | `1.43e-32` | `(5, 10)` |
| 14 | $\mathrm{Gr}(2, 10)$ | 28 | `1.6592592579` (*unclear*) | $224/135$ (`1.6592592593`, simplex) | **`1.6592592592501845`** | **`+1.350185e-9`** | **99.33%** | `2.95e-32` | `1.47e-32` | `(0, 1)` |

*(Note: MIT's table rounds prior $d_c^2$ values down to 10 decimal digits; every certificate exceeds the prior table entry by at least $1.35 \times 10^{-9}$, over $13.5\times$ larger than the $10^{-10}$ rounding unit. Both $\mathrm{Gr}(4, 8), N=31$ (`rem = 2.36e-13`) and $\mathrm{Gr}(3, 6), N=17$ (`rem = 8.70e-13`) match their exact simplex bounds to **12 decimal places**, past the 10-decimal table column, while $\mathrm{Gr}(2, 10), N=28$ (`rem = 9.07e-12`) matches to 11 decimal places.)*

### Exact Equichordal Closure & 106-Bit DD KKT Analysis

By the Welch–Rankin identity $\sum_{i<j}(S_{ij}(U) - s_*) = \frac{1}{2}\|T(U)\|_F^2 \ge 0$, where $T(U) = \sum_{i=1}^N U_i U_i^\top - \frac{Nn}{m} I_m$ is traceless symmetric, enforcing $T(U) = 0$ removes $N$ linearly dependent pair equations along any odd-cycle unicyclic edge set. The exact independent equation count for an unconstrained equichordal tight fusion frame is $M_{\text{true}} = \binom{N}{2} - N + \frac{m(m+1)}{2} - 1$ versus intrinsic dimension $D_{\text{eff}} = Nn(m-n) - \frac{m(m-1)}{2}$ modulo $\mathrm{SO}(m)$.

Across all 3,511 rows of Henry Cohn's table ($m \le 16$), zero open rows have $D_{\text{eff}} \ge M_{\text{true}}$ (every unconstrained submersion case has already been closed, e.g. by `[44]`). Validating on the submersion control $\mathrm{Gr}(2,6), N=12$ ($D_{\text{eff}}=81, M_{\text{true}}=74, \text{slack}=+7$), our 106-bit `DDI` Newton–Kantorovich prover certifies an exact 100% simplex-bound packing (`eta <= 9.68e-31`, `kappa <= 3.50e-11`, `h_K = 5.91e-25 < 1`, certified frame ball `<= 1.38e-28`). On all three $\text{slack} = -1$ open rows (`Gr(4,8) N=31`, `Gr(3,6) N=17`, `Gr(2,10) N=28`) plus `Gr(3,11) N=46`, `Gr(3,12) N=52`, and `Gr(2,16) N=49`, full 106-bit DD Riemannian equichordal predictor-corrector (`reg = 0`) achieves $10^{-15}$–$10^{-32}$ pairwise spread and confirms that each discovered basin is a strict positive-multiplier KKT local minimum strictly below the simplex bound (e.g., `Gr(4,8) N=31`: `kkt_slope_dd = 9.64e-12`, `min_w_dd = +2.150e-3` $\approx 1/465$, $\|T\|_F = 1.465 \times 10^{-5}$; `Gr(3,6) N=17`: `kkt_slope_dd = 8.16e-11`, `min_w_dd = +7.353e-3` $\approx 1/136$, $\|T\|_F = 1.537 \times 10^{-5}$; `Gr(2,10) N=28`: `kkt_slope_dd = 1.60e-10`, `min_w_dd = +2.645e-3` $\approx 1/378$, $\|T\|_F = 8.283 \times 10^{-5}$).

---

## Zero-Trust Polar-Enclosure Verification (`verify_grassmannian.c`)

The standalone zero-dependency strict ISO C11 verifier `verify_grassmannian.c` makes **zero trust assumptions** about orthonormality or solver claims:

1. **Bit-exact hex-float ingestion:** Reads raw IEEE-754 hexadecimal Double-Double coordinates `(u_hi, u_lo)` from `certs/grassmannian_m<m>_n<n>_N<N>.cert.json` (`calistra-grassmannian-v1`).
2. **Exact polar factor enclosure:** Computes a rigorous outward 106-bit `DDI` upper bound $\delta_i \ge \|U_i^\top U_i - I_n\|_F$ and bounds the exact orthonormal polar factor $Q_i = U_i (U_i^\top U_i)^{-1/2}$ via $\|Q_i - U_i\|_F \le \delta_i / (1 + \sqrt{1 - \delta_i})$.
3. **Outward pairwise chordal distance:** Bounds every pair $1 \le i < j \le N$ strictly outward in 106-bit `DDI` to certify $\min_{i<j} d_c^2(Q_i Q_i^\top, Q_j Q_j^\top) \ge d_{c,\text{lo}}^2 > d_{c,\text{MIT}}^2$.
4. **Controls & tamper testing:** Passes exact known-tight soundness controls (`--self-test`) and rejects 4/4 adversarial mutations (`--tamper-test`).

Compile `verify_grassmannian.c` with any conforming ISO C11 compiler (`-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off -lm`):

```sh
"$C11_COMPILER" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off \
   verify_grassmannian.c -lm -o verify_grassmannian

./verify_grassmannian --self-test
./verify_grassmannian --tamper-test certs/grassmannian_m8_n4_N31.cert.json
for f in certs/*.cert.json; do ./verify_grassmannian "$f" || exit 1; done
```

---

## Directory Layout

- `verify_grassmannian.c` — Standalone zero-dependency strict ISO C11 verifier (`-std=c11 -pedantic-errors -Wall -Wextra -Werror`).
- `certs/grassmannian_m<m>_n<n>_N<N>.cert.json` — Exact 106-bit Double-Double hex-float proof certificates (`calistra-grassmannian-v1`).
- `cohn-txt/<m>-<n>-<N>.txt` — Plain-decimal column-frame files formatted for submission to Henry Cohn's MIT table.
- `c11_verification_receipt.txt` — Complete standalone C11 self-test, 4/4 tamper-test, and 14/14 record verification log.
- `SHA256SUMS.txt` — SHA-256 checksums for all 31 verified files in `grassmannian-codes/`.

## Methodology Summary

Packings were discovered on NVIDIA H100 GPUs and AMD Zen 5 CPUs via a four-stage sovereign pipeline with full-FP64 multi-round warm-start iterative deepening and 106-bit Double-Double manifold continuation:
1. **Stage 1 (GPU massively parallel search):** Register-resident Stiefel/Grassmann homotopy continuation (Riesz $L_p$, global-denominator LogSumExp, and active-set hinge) seeded with Haar Stiefel frames, DHST block-Gram alternating projection, and $\mathrm{SO}(m)$ finite-group orbits.
2. **Stage 2 (Second-order Riemannian minimax tightening):** Intrinsic-tangent ($U_i^\perp$) block-sparse Gauss–Newton Cholesky augmented with explicit tight-fusion-frame equations $T(U) = \sum_i U_i U_i^\top - \frac{Nn}{m} I_m = 0$, fixed-target quadratic spring Riemannian L-BFGS with 5-stage active-set $L_\infty$ ratcheting, and an exact $(D+1) \times (D+1)$ Moreau–Yosida epigraph Newton–Cholesky minimax solver.
3. **Stage 3 (106-bit Double-Double equichordal predictor-corrector):** Sparse pairwise Gram continuation ($G = J_S J_S^\top$, including full 106-bit DD Cholesky for $P \le 500$) with fixed-chart Newton–chord equichordal projection (reaching $10^{-32}$ pairwise spread) and exact KKT dual multiplier certification.
4. **Stage 4 (106-bit DD polar polish & DDI certification):** Polar orthonormalization to $\|U_i^\top U_i - I_n\|_F \le 6 \times 10^{-32}$ and outward `DDI` polar-enclosure certification (plus Newton–Kantorovich exact existence proofs for $D_{\text{eff}} \ge M_{\text{true}}$).
