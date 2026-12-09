# Grassmannian Codes: 12 Certified World-Record Subspace Packings

Independent, zero-trust 106-bit Double-Double interval (`DDI`) proof certificates and plain-decimal frame files establishing **12 new strict lower bounds** on [Henry Cohn's MIT Grassmannian Codes table](https://cohn.mit.edu/grassmannian/) (Conway–Hardin–Sloane packings of $N$ subspaces of dimension $n$ in $\mathbb{R}^m$, snapshot verified 2026-12-09).

Each packing consists of $N$ orthonormal frames $U_1, \dots, U_N \in \mathbb{R}^{m \times n}$ ($U_i^\top U_i = I_n$, projector $P_i = U_i U_i^\top \in \mathrm{Gr}(n, m)$) maximizing the minimum squared chordal distance:
$$d_c^2(P_i, P_j) = n - \operatorname{tr}(P_i P_j) = n - \|U_i^\top U_j\|_F^2 \qquad (1 \le i < j \le N).$$

---

## Certified World Records Table

| # | $\mathrm{Gr}(n, m)$ | $N$ | Prior MIT $d_c^2$ (Ref.) | Exact Upper Bound | Certified $d_c^2$ Lower Bound (`DDI`) | Strict Margin $\Delta > 0$ | Gap Closed | Max $\|U_i^\top U_i - I_n\|_F$ | Max $\|Q_i - U_i\|_F$ | Worst Pair $(i,j)$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | $\mathrm{Gr}(4, 11)$ | 70 | `2.5450273920` (`[34]`) | $28/11$ (`2.5454545455`, orthoplex) | **`2.5451726522098874`** | **`+1.452602e-4`** | **34.0%** | `5.38e-32` | `2.69e-32` | `(45, 62)` |
| 2 | $\mathrm{Gr}(4, 12)$ | 66 | `2.7065918448` (`[34]`) | $176/65$ (`2.7076923077`, simplex) | **`2.7066156120126164`** | **`+2.376721e-5`** | 2.2% | `4.44e-32` | `2.22e-32` | `(29, 41)` |
| 3 | $\mathrm{Gr}(4, 11)$ | 55 | `2.5925557084` (`[34]`) | $70/27$ (`2.5925925926`, simplex) | **`2.5925717903689511`** | **`+1.608197e-5`** | **43.6%** | `5.97e-32` | `2.99e-32` | `(19, 46)` |
| 4 | $\mathrm{Gr}(4, 11)$ | 56 | `2.5914457245` (`[34]`) | $1568/605$ (`2.5917355372`, simplex) | **`2.5914592445345677`** | **`+1.352003e-5`** | **4.7%** | `4.86e-32` | `2.43e-32` | `(48, 52)` |
| 5 | $\mathrm{Gr}(3, 12)$ | 52 | `2.2940953553` (`[34]`) | $39/17$ (`2.2941176471`, simplex) | **`2.2941076808199377`** | **`+1.232552e-5`** | **55.3%** | `4.12e-32` | `2.06e-32` | `(22, 50)` |
| 6 | $\mathrm{Gr}(4, 12)$ | 63 | `2.7096251698` (`[34]`) | $84/31$ (`2.7096774194`, simplex) | **`2.7096360593096018`** | **`+1.088951e-5`** | **20.8%** | `6.00e-32` | `3.00e-32` | `(23, 32)` |
| 7 | $\mathrm{Gr}(4, 12)$ | 67 | `2.7054146831` (`[34]`) | $268/99$ (`2.7070707071`, simplex) | **`2.7054237156738146`** | **`+9.032574e-6`** | 0.5% | `5.15e-32` | `2.58e-32` | `(7, 25)` |
| 8 | $\mathrm{Gr}(5, 10)$ | 50 | `2.5507773133` (`[37]`) | $125/49$ (`2.5510204082`, simplex) | **`2.5507821711974179`** | **`+4.857897e-6`** | 2.0% | `4.94e-32` | `2.47e-32` | `(5, 16)` |
| 9 | $\mathrm{Gr}(3, 11)$ | 46 | `2.2303003617` (`[34]`) | $368/165$ (`2.2303030304`, simplex) | **`2.2303023100586179`** | **`+1.948359e-6`** | **73.0%** | `4.54e-32` | `2.27e-32` | `(4, 34)` |
| 10 | $\mathrm{Gr}(4, 12)$ | 64 | `2.7087223356` (`[34]`) | $512/189$ (`2.7089947090`, simplex) | **`2.7087237096442740`** | **`+1.374044e-6`** | 0.5% | `5.39e-32` | `2.69e-32` | `(20, 47)` |
| 11 | $\mathrm{Gr}(4, 8)$ | 31 | `2.0666662978` (`[34]`) | $31/15$ (`2.0666666667`, simplex) | **`2.0666666628521670`** | **`+3.650522e-7`** | **99.0%** | `4.71e-32` | `2.36e-32` | `(5, 16)` |
| 12 | $\mathrm{Gr}(2, 16)$ | 49 | `1.7864578813` (`[34]`) | $343/192$ (`1.7864583334`, simplex) | **`1.7864580671127752`** | **`+1.858128e-7`** | **41.1%** | `3.94e-32` | `1.97e-32` | `(7, 12)` |

*(Note: MIT's table rounds prior $d_c^2$ values down to 10 decimal digits; every certificate exceeds the prior table entry by at least $1.85 \times 10^{-7}$, over $185\times$ larger than 10-digit rounding. In $\mathrm{Gr}(4, 8), N=31$, our certified packing is within $3.81 \times 10^{-9}$ of the exact simplex bound $31/15$.)*

---

## Zero-Trust Polar-Enclosure Verification (`verify_grassmannian.c`)

The standalone zero-dependency strict ISO C11 verifier `verify_grassmannian.c` makes **zero trust assumptions** about orthonormality or solver claims:

1. **Bit-exact hex-float ingestion:** Reads raw IEEE-754 hexadecimal Double-Double coordinates `(u_hi, u_lo)` from `certs/grassmannian_m<m>_n<n>_N<N>.cert.json` (`calistra-grassmannian-v1`).
2. **Compiler-independent 106-bit EFT DDI arithmetic:** Uses Knuth `TwoSum`, C11 `fma` `TwoProd`, and algebraically self-checked outward bounds (no reliance on hardware `fesetround` optimization barriers).
3. **Unconditional Polar Factor Perturbation Theorem:** For each numerical frame $U_i \in \mathbb{R}^{m \times n}$, computes a rigorous upper bound $\delta_i \ge \|U_i^\top U_i - I_n\|_F$ in 106-bit DDI and requires $\delta_i < 0.25$ (guaranteeing full column rank). For the exact nearest orthonormal frame $Q_i = U_i (U_i^\top U_i)^{-1/2}$:
   $$\|Q_i - U_i\|_F \le \frac{\delta_i}{1 + \sqrt{1 - \delta_i}}.$$
   Every pairwise overlap $\|Q_i^\top Q_j\|_F^2$ is strictly upper-bounded via $\|Q_i^\top Q_j\|_F \le \|U_i^\top U_j\|_F + \|Q_i - U_i\|_F \|U_j\|_2 + \|Q_j - U_j\|_F$ with all rounding directed outward, certifying a mathematically rigorous lower bound on $\min_{i < j} d_c^2(Q_i Q_i^\top, Q_j Q_j^\top)$ for the **exact** orthonormal subspaces $Q_1, \dots, Q_N$.
4. **Exact soundness controls & 4/4 active tamper suite:** `--self-test` verifies three exact algebraic packings ($\mathrm{Gr}(1,3), N=6$ icosahedron $d_c^2 = 4/5$; $\mathrm{Gr}(2,4), N=4$ equiisoclinic $d_c^2 = 4/3$; $\mathrm{Gr}(2,6), N=3$ orthogonal $d_c^2 = 2$) plus 4/4 active tamper rejections (0.92× frame shrink, rank-deficient frame, subspace collision, and forged `+1e-11` baseline).

---

## Independent Verification (Standalone Strict ISO C11)

Compile `verify_grassmannian.c` with any conforming ISO C11 compiler (`-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off -lm`):

```sh
"$C11_COMPILER" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off \
   verify_grassmannian.c -lm -o verify_grassmannian

./verify_grassmannian --self-test
./verify_grassmannian --tamper-test certs/grassmannian_m11_n4_N70.cert.json
for f in certs/*.cert.json; do ./verify_grassmannian "$f" || exit 1; done
```

---

## Directory Layout

- `verify_grassmannian.c` — Standalone zero-dependency strict ISO C11 verifier (`-std=c11 -pedantic-errors -Wall -Wextra -Werror`).
- `certs/grassmannian_m<m>_n<n>_N<N>.cert.json` — Exact 106-bit Double-Double hex-float proof certificates (`calistra-grassmannian-v1`).
- `cohn-txt/<m>-<n>-<N>.txt` — Plain-decimal column-frame files formatted for submission to Henry Cohn's MIT table.
- `c11_verification_receipt.txt` — Complete standalone C11 self-test, 4/4 tamper-test, and 12/12 record verification log.
- `SHA256SUMS.txt` — SHA-256 checksums for all 27 verified files in `grassmannian-codes/`.

## Methodology Summary

Packings were discovered on NVIDIA H100 GPUs and AMD Zen 5 CPUs via a three-stage sovereign pipeline with full-FP64 multi-round warm-start iterative deepening:
1. **Stage 1 (GPU massively parallel search):** Register-resident Stiefel/Grassmann homotopy continuation (Riesz $L_p$, global-denominator LogSumExp, and active-set hinge) seeded with Haar Stiefel frames, DHST block-Gram alternating projection, and $\mathrm{SO}(m)$ finite-group orbits.
2. **Stage 2 (Second-order Riemannian minimax tightening):** Intrinsic-tangent ($U_i^\perp$) block-sparse Gauss–Newton Cholesky augmented with explicit tight-fusion-frame equations $T(U) = \sum_i U_i U_i^\top - \frac{Nn}{m} I_m = 0$, fixed-target quadratic spring Riemannian L-BFGS with 5-stage active-set $L_\infty$ ratcheting, and an exact $(D+1) \times (D+1)$ Moreau–Yosida epigraph Newton–Cholesky minimax solver $\Phi_\rho(U, t) = t + \frac{\rho}{2}\sum_{i<j}\max(0, S_{ij}(U) - t)^2$, preserving exact unperturbed FP64 warm-starts across rounds.
3. **Stage 3 (106-bit Double-Double polish & certification):** Newton–Schulz / modified Gram–Schmidt polar orthonormalization to $\|U_i^\top U_i - I_n\|_F \le 6 \times 10^{-32}$, mixed-precision DD refinement, and outward DDI polar-enclosure certification.
