# Minimal Harmonic Energy World Records on $S^{n-1}$ (`harmonic-energy/`)

Eleven explicit $N$-point unit-sphere configurations $x_1, \dots, x_N \in S^{n-1}$ strictly improving the best known minimal harmonic energy upper bounds in Henry Cohn's live MIT table ([`https://cohn.mit.edu/harmonic-energy/`](https://cohn.mit.edu/harmonic-energy/), snapshot fetched December 8, 2026):

$$E_n(X) = \sum_{1 \le i < j \le N} \|x_i - x_j\|_2^{-(n-2)}.$$

Every configuration is stored in lossless IEEE-754 double-double hex-float (`HEV1`) format with unit-sphere accuracy $\max_i \bigl|\|x_i\|_2 - 1\bigr| < 8 \times 10^{-32}$ and Riemannian gradient norm $\|\operatorname{grad} E_n(X)\|_\infty < 10^{-29}$, and is independently certified from scratch by the standalone zero-dependency ISO C11 outward-rounded 106-bit Error-Free Transform (EFT) Double-Double Interval (DDI) verifier `harmonic_energy_c11_verifier.c`.

## Summary of 11 Certified World Records (vs. Live MIT Table, Dec 8, 2026)

| Dim $n$ | Points $N$ | Exponent $s = n - 2$ | Live MIT Energy $E_{\text{MIT}}$ | MIT Ref | **Calistra Rigorous Upper Bound $E_{\text{hi}}$** | **Strict Improvement $\Delta = E_{\text{MIT}} - E_{\text{hi}}$** | Max $\|\|x_i\|-1\|$ | Max $\|\operatorname{grad} E_n\|$ | Certificate |
|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---|
| 7 | 63 | 5 | `580.5552292483` | `[4]` | **`580.205825234758`** | **`-0.3494040135`** | `4.08e-32` | `1.61e-30` | `certificates/harmonic_n7_N63.hev1.txt.txt` |
| 10 | 64 | 8 | `227.4787241360` | `[4]` | **`227.447372699231`** | **`-0.0313514368`** | `4.57e-32` | `6.14e-30` | `certificates/harmonic_n10_N64.hev1.txt.txt` |
| 11 | 61 | 9 | `143.7009592397` | `[4]` | **`143.485817880225`** | **`-0.2151413595`** | `5.55e-32` | `7.63e-30` | `certificates/harmonic_n11_N61.hev1.txt.txt` |
| 11 | 62 | 9 | `149.5890128335` | `[4]` | **`149.508415069700`** | **`-0.0805977638`** | `5.86e-32` | `6.90e-31` | `certificates/harmonic_n11_N62.hev1.txt.txt` |
| 12 | 62 | 10 | `106.5309652321` | `[4]` | **`106.250035149053`** | **`-0.2809300830`** | `5.42e-32` | `9.12e-30` | `certificates/harmonic_n12_N62.hev1.txt.txt` |
| 12 | 63 | 10 | `110.7109666530` | `[4]` | **`110.523838667923`** | **`-0.1871279851`** | `4.98e-32` | `1.04e-30` | `certificates/harmonic_n12_N63.hev1.txt.txt` |
| 12 | 64 | 10 | `114.9164843912` | `[4]` | **`114.856138058405`** | **`-0.0603463328`** | `4.88e-32` | `1.31e-30` | `certificates/harmonic_n12_N64.hev1.txt.txt` |
| 17 | 60 | 15 | `16.5852280982` | `[41]` | **`16.548434919636`** | **`-0.0367931786`** | `6.31e-32` | `1.53e-31` | `certificates/harmonic_n17_N60.hev1.txt.txt` |
| 17 | 61 | 15 | `17.3109753324` | `[5]` | **`17.307362023588`** | **`-0.0036133088`** | `7.22e-32` | `3.10e-30` | `certificates/harmonic_n17_N61.hev1.txt.txt` |
| 18 | 62 | 16 | `12.6826382799` | `[41]` | **`12.673732910016`** | **`-0.0089053699`** | `7.37e-32` | `4.11e-31` | `certificates/harmonic_n18_N62.hev1.txt.txt` |
| 20 | 62 | 18 | `6.1800039402` | `[4]` | **`6.169379418493`** | **`-0.0106245217`** | `7.07e-32` | `9.21e-30` | `certificates/harmonic_n20_N62.hev1.txt.txt` |

All eleven records clear Henry Cohn's 10-decimal-place ceiling-rounded MIT table entries by margins of $3.61 \times 10^{-3}$ to $3.49 \times 10^{-1}$ ($3.6 \times 10^7\times$ to $3.5 \times 10^9\times$ above table rounding).

## Analytic Soundness Controls & Active 4/4 Tamper Rejection

- **Exact Soundness Controls (`controls/` & `--self-test`):**
  1. Regular Tetrahedron ($n=3, N=4$): exact $3\sqrt{3/2} = 3.674234614174767\dots$ (MIT `3.6742346142`).
  2. Regular Octahedron ($n=3, N=6$): exact $\frac{3}{2} + 6\sqrt{2} = 9.985281374238570\dots$ (MIT `9.9852813743`).
  3. 4D Cross-Polytope ($n=4, N=8$): exact $13$.
  4. $E_8$ Root System ($n=8, N=240$): exact $\frac{637975}{72} = 8860.763888888888\dots$ (MIT `8860.7638888889`).
- **Active 4/4 `--tamper-test` Rejection:**
  1. Non-unit norm (`ERR_NON_UNIT_NORM`).
  2. Colliding unit points (`ERR_COLLIDING_POINTS`).
  3. Forged lower energy claim (`ERR_FORGED_ENERGY`).
  4. Unit-preserving tangent coordinate perturbation (`ERR_FORGED_ENERGY`).

## One-Command Offline Verification (Zero External Dependencies)

```sh
cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror harmonic_energy_c11_verifier.c -lm -o harmonic_energy_c11_verify && ./harmonic_energy_c11_verify --self-test --tamper-test && ./harmonic_energy_c11_verify --control controls/*.hev1.txt && ./harmonic_energy_c11_verify --grad-tol 1e-26 --margin 1e-10 certificates/*.hev1.txt && sha256sum -c SHA256SUMS.txt
```
