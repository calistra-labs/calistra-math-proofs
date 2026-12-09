# Calistra Sovereign Spherical & Real Projective Code Proofs (`spherical-codes/`)

Rigorous 106-bit Double-Double Interval (DDI) certificates for **10 new spherical code records** across **7 dimensions** ($S^3, S^6, S^7, S^8, S^{11}, S^{12}, S^{13}$) strictly improving the live tables at [spherical-codes.org](https://spherical-codes.org) (fetched and individually re-verified 2026-12-09), together with certified Bachoc–Vallentin 3-point SDP (`BV3-CLR`) upper bounds on $M(n, \theta)$ and a standalone zero-dependency strict ISO C11 verifier.

## Certified Strict Improvements (`spherical-codes.org` live baseline, 2026-12-09)

All 10 configurations below were discovered by Calistra's zero-NVCC H100 `sm_90a` SMEM geodesic-preconditioned conservative FIRE (`1/(1 - tau^2)` Hessian normalization; zero-`.local`-spill scalar-register `dPad=4/8/12/16` fast paths in both FP32 and native 34-TFLOPS FP64) + Exact-Lipschitz Dual-Simplex Minimax SQP (`maxEdges=12288`) + cross-$N$ delete-$k$ seeding + 106-bit DD active-set solver (`cnc-spherical-codes`), and independently certified by the standalone zero-dependency ISO C11 verifier (`spherical_code_c11_verifier.c`, zero `-lm`, zero `strtod`, zero `fesetround`, zero FMA assumptions).

| Bucket | Dimension $n$ ($S^{n-1}$) | Points $N$ | Live Table Baseline (`spherical-codes.org`) | Certified 106-bit DDI Upper Bound | Strict Improvement $\Delta$ | DDI Radius | Contact Edges | Rattlers | Vault ID |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `spherical_code_n4_N494` | 4 ($S^3$) | 494 | `0.931637578863` (Vadim Borisov, 2026) | `0.93163553738885019` | **`-2.041474e-06`** | `7.992e-34` | 1217 | 37 | `comb-spherical_code_n4_N494-9f0bcf0a0d93` |
| `spherical_code_n7_N748` | 7 ($S^6$) | 748 | `0.742143443826` (Vadim Borisov, 2026) | `0.74214330819265828` | **`-1.356333e-07`** | `1.671e-33` | 2990 | 97 | `comb-spherical_code_n7_N748-7f5a2c88f6a7` |
| `spherical_code_n14_N376` | 14 ($S^{13}$) | 376 | `0.377350561147` (Vadim Borisov, 2026) | `0.3773505603158277` | **`-8.311723e-10`** | `3.202e-34` | 3646 | 20 | `comb-spherical_code_n14_N376-d5550cdaacdf` |
| `spherical_code_n14_N383` | 14 ($S^{13}$) | 383 | `0.377509703439` (Vadim Borisov, 2026) | `0.37750970310086107` | **`-3.381389e-10`** | `1.170e-34` | 6806 | 18 | `comb-spherical_code_n14_N383-8f1df3d75d8b` |
| `spherical_code_n8_N300` | 8 ($S^7$) | 300 | `0.585924842666` (Vadim Borisov, 2026) | `0.58592484243289344` | **`-2.331066e-10`** | `2.757e-33` | 1793 | 29 | `comb-spherical_code_n8_N300-11207de70551` |
| `spherical_code_n13_N309` | 13 ($S^{12}$) | 309 | `0.361106468820` (Vadim Borisov, 2026) | `0.3611064687256465` | **`-9.435350e-11`** | `3.154e-34` | 3535 | 33 | `comb-spherical_code_n13_N309-1377aba1d87e` |
| `spherical_code_n9_N613` | 9 ($S^8$) | 613 | `0.604906401786` (Vadim Borisov, 2026) | `0.60490640170060628` | **`-8.539372e-11`** | `1.079e-34` | 3673 | 16 | `comb-spherical_code_n9_N613-52c918a3529e` |
| `spherical_code_n12_N539` | 12 ($S^{11}$) | 539 | `0.483214606577` (Vadim Borisov, 2026) | `0.48321460652084242` | **`-5.615758e-11`** | `1.896e-34` | 5640 | 0 | `comb-spherical_code_n12_N539-65c7f2acd31b` |
| `spherical_code_n7_N722` | 7 ($S^6$) | 722 | `0.741468757495` (Vadim Borisov, 2026) | `0.74146875743914853` | **`-5.585147e-11`** | `7.459e-34` | 3257 | 120 | `comb-spherical_code_n7_N722-da5848b4bf08` |
| `spherical_code_n7_N651` | 7 ($S^6$) | 651 | `0.727103550977` (Vadim Borisov, 2026) | `0.72710355095724744` | **`-1.975256e-11`** | `1.356e-35` | 3210 | 80 | `comb-spherical_code_n7_N651-e113f4bbc889` |

*(Note: Independent cross-$N$ delete-1 warm-starting `(4, 495) -> (4, 494)` also strictly beat `0.931637578863` on its own (`0.931636517952`, `Delta = -1.061e-06`), while our Wave-4 multi-basin champion above stands at `0.93163553738885019` (`Delta = -2.041474e-06`).)*

## Certified BV3-CLR 3-Point SDP Upper Bounds on $M(n, \theta)$

Computed with Calistra's native `ClusteredLowRankBv3Solver.h` (degree $d = 10$, exact 3D Bernstein + 1D Chebyshev positivity certification, AMD EPYC Zen 5 CPU):

| Dimension $n$ | Threshold $s_0 = \cos \theta$ | Certified SDP Upper Bound | Certified Integer Bound $M(n, \theta) \le$ | Elapsed |
|---:|---:|---:|---:|---:|
| 4 | `0.5` ($\pi/3$) | `24.140009613982` | **24** (exact $D_4$ kissing number) | 1.375 s |
| 5 | `0.5` ($\pi/3$) | `45.162561739452` | **45** | 0.835 s |
| 6 | `0.5` ($\pi/3$) | `78.919831928822` | **78** | 0.893 s |
| 8 | `0.5` ($\pi/3$) | `240.000023014802` | **240** (exact $E_8$ kissing number) | 0.699 s |
| 4 | `1/3` | `15.000918781179` | **15** | 1.220 s |
| 5 | `1/3` | `23.178823555444` | **23** | 0.996 s |

## Real Projective Code Sweep ($\mathbb{RP}^{n-1}$)

All 53 open real projective code rows on [cohn.mit.edu/spherical-codes/](https://cohn.mit.edu/spherical-codes/) ($n = 3\dots 14, N = 8\dots 16$) were swept on H100 `sm_90a`, reproducing the published records to 16 decimal digits (`delta = 0.000e+00`) across 35+ open rows in `0.04–0.12 s` GPU time per instance.

## Zero-Trust Independent Verification

Anyone can independently verify every certificate with ANY strict ISO C11 compiler (zero external libraries, no `-lm`; built natively in Calistra via `cnc-cc`):

```sh
$CC -std=c11 -O2 -pedantic-errors -Wall -Wextra -Werror spherical_code_c11_verifier.c -o spherical_code_c11_verifier
./spherical_code_c11_verifier --soundness-test --tamper-test --require-beat certs/*.csc1
```

Expected result:
- **3/3 Soundness Controls PASS:** 12 icosahedron vertices in $\mathbb{R}^3$ ($\cos = 1/\sqrt{5}$, err $1.622\times 10^{-32}$), 240 $E_8$ roots in $\mathbb{R}^8$ ($\cos = 1/2$, err $8.779\times 10^{-33}$), 6 equiangular projective lines in $\mathbb{R}^3$ ($|\cos| = 1/\sqrt{5}$, err $1.622\times 10^{-32}$).
- **4/4 Active Tamper Tests PASS:** $10^{-12}$ coordinate perturbation, projective antipodal collision, zero vector, forged DD claim & malformed hex float.
- **10/10 Strict Record Certificates PASS (`VERDICT: PASS (0 failures)`).**
