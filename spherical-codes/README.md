# Calistra Sovereign Spherical & Real Projective Code Proofs (`spherical-codes/`)

Rigorous 106-bit Double-Double Interval (DDI) certificates for new spherical code records improving the live tables at [spherical-codes.org](https://spherical-codes.org) (fetched 2026-12-08/09), together with certified Bachoc–Vallentin 3-point SDP (`BV3-CLR`) upper bounds on $M(n, \theta)$ and a standalone zero-dependency strict ISO C11 verifier.

## Certified Strict Improvements (`spherical-codes.org` live baseline, 2026-12-09)

All 5 configurations below were discovered by Calistra's zero-NVCC H100 `sm_90a` SMEM geodesic-preconditioned FIRE + 34-TFLOPS FP64 FIRE + Exact-Lipschitz Dual-Simplex Minimax SQP + 106-bit DD active-set solver (`cnc-spherical-codes`) and independently certified by the standalone zero-dependency ISO C11 verifier (`spherical_code_c11_verifier.c`, zero `-lm`, zero `strtod`, zero `fesetround`, zero FMA assumptions).

| Bucket | Dimension $n$ ($S^{n-1}$) | Points $N$ | Live Table Baseline (`spherical-codes.org`) | Certified 106-bit DDI Upper Bound | Strict Improvement $\Delta$ | DDI Radius | Contact Edges | Vault ID |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `spherical_code_n4_N494` | 4 ($S^3$) | 494 | `0.931637578863` (Vadim Borisov, 2026) | `0.9316355373959162` | **`-2.041467e-06`** | `1.421e-33` | 1217 | `comb-spherical_code_n4_N494-9f0bcf0a0d93` |
| `spherical_code_n7_N748` | 7 ($S^6$) | 748 | `0.742143443826` (Vadim Borisov, 2026) | `0.7421433081926665` | **`-1.356333e-07`** | `1.443e-33` | 2990 | `comb-spherical_code_n7_N748-7f5a2c88f6a7` |
| `spherical_code_n8_N300` | 8 ($S^7$) | 300 | `0.585924842666` (Vadim Borisov, 2026) | `0.58592484243289344` | **`-2.331066e-10`** | `2.757e-33` | 1793 | `comb-spherical_code_n8_N300-11207de70551` |
| `spherical_code_n7_N722` | 7 ($S^6$) | 722 | `0.741468757495` (Vadim Borisov, 2026) | `0.74146875743919138` | **`-5.580862e-11`** | `6.735e-34` | 3257 | `comb-spherical_code_n7_N722-da5848b4bf08` |
| `spherical_code_n7_N651` | 7 ($S^6$) | 651 | `0.727103550977` (Vadim Borisov, 2026) | `0.72710355095733681` | **`-1.966319e-11`** | `3.046e-34` | 3210 | `comb-spherical_code_n7_N651-e113f4bbc889` |

## Certified BV3-CLR 3-Point SDP Upper Bounds on $M(n, \theta)$

Computed with Calistra's native `ClusteredLowRankBv3Solver.h` (degree $d = 10$, exact 3D Bernstein + 1D Chebyshev positivity certification, `zen5-1`):

| Dimension $n$ | Threshold $s_0 = \cos \theta$ | Certified SDP Upper Bound | Certified Integer Bound $M(n, \theta) \le$ | Elapsed |
|---:|---:|---:|---:|---:|
| 4 | `0.5` ($\pi/3$) | `24.140009613982` | **24** (exact $D_4$ kissing number) | 1.375 s |
| 5 | `0.5` ($\pi/3$) | `45.162561739452` | **45** | 0.835 s |
| 6 | `0.5` ($\pi/3$) | `78.919831928822` | **78** | 0.893 s |
| 8 | `0.5` ($\pi/3$) | `240.000023014802` | **240** (exact $E_8$ kissing number) | 0.699 s |
| 4 | `1/3` | `15.000918781179` | **15** | 1.220 s |
| 5 | `1/3` | `23.178823555444` | **23** | 0.996 s |

## Real Projective Code Sweep ($\mathbb{RP}^{n-1}$)

All 53 open real projective code rows on [cohn.mit.edu/spherical-codes/](https://cohn.mit.edu/spherical-codes/) ($n = 3\dots 14, N = 8\dots 16$) were swept on H100 `sm_90a`, reproducing the published records to 16 decimal digits (`delta = 0.000e+00`) across 35+ open rows in `0.04–0.12 s` GPU time per instance (confirming no improvement found over Cohn's $N \le 16$ real projective table).

## Zero-Trust Independent Verification

Anyone can independently verify every certificate with ANY strict ISO C11 compiler (zero external libraries, no `-lm`; built natively in Calistra via `cnc-cc`):

```sh
$CC -std=c11 -O2 -pedantic-errors -Wall -Wextra -Werror spherical_code_c11_verifier.c -o spherical_code_c11_verifier
./spherical_code_c11_verifier --soundness-test --tamper-test --require-beat certs/*.csc1
```

Expected result:
- **3/3 Soundness Controls PASS:** 12 icosahedron vertices in $\mathbb{R}^3$ ($\cos = 1/\sqrt{5}$, err $1.622\times 10^{-32}$), 240 $E_8$ roots in $\mathbb{R}^8$ ($\cos = 1/2$, err $8.779\times 10^{-33}$), 6 equiangular projective lines in $\mathbb{R}^3$ ($|\cos| = 1/\sqrt{5}$, err $1.622\times 10^{-32}$).
- **4/4 Active Tamper Tests PASS:** $10^{-12}$ coordinate perturbation, projective antipodal collision, zero vector, forged DD claim & malformed hex float.
- **5/5 Strict Record Certificates PASS (`VERDICT: PASS (0 failures)`).**
