# Kissing-Number Upper Bounds — Wave 4b (`d = 39, 44, 45, 46, 47, 48`)

Six lossless dyadic Bachoc–Vallentin 3-point semidefinite programming certificates (`calistra_bv3_exact_certificate_v1`, Theorem 4.2 of Bachoc & Vallentin, *J. Amer. Math. Soc.* 21, 2008) strictly lowering the upper bounds on Henry Cohn's live MIT Kissing Numbers table ([`https://cohn.mit.edu/kissing-numbers/`](https://cohn.mit.edu/kissing-numbers/), fetched live **2026-12-12 UTC**) across the remaining **6 open dimensions in $d = 13\text{--}48$** for a combined reduction of **-57,001,950**.

Together with Waves 1–4, **100% of all 35 open dimensions in $d = 13\text{--}48$ (excluding exact $\Lambda_{24}$ at $d = 24$)** now hold standalone, zero-dependency strict ISO C11 verified improvements over the prior MIT table.

Every certificate is verified offline from raw dyadic C99 hex-float coefficients using the existing standalone zero-dependency strict ISO C11 verifier [`../wave3/verify_bv3_v3.c`](../wave3/verify_bv3_v3.c) (exact arbitrary-precision fraction-free Bareiss $L D L^\top$ PD check on $G_0, \dots, G_{d_{\mathrm{BV}}}$ and $b$, exact $a_k \ge 0$, exact 256/384-bit fixed-point 3D Bernstein tensor + outward branch-and-bound proof of $T(u, v, t) \le 0$ on $D$, and exact 1D Bernstein proof of $g(u) + 1 \le 0$ with $e_1 = 0$).

## Summary of Certified Wave-4b Improvements

| Dim $d$ | Degree $d_{\mathrm{BV}}$ | Live MIT Upper (2026-12-12) | Previous Table Ref | Certified Real Upper (Hex / Dec) | **Certified Int Upper** | Delta vs. Live MIT | C11 Verify Time | Certificate File |
|---:|---:|---:|---|---:|---:|---:|---:|---|
| **39** | 24 | 37,826,766 | Leijenhorst–de Laat (2024) | `37486355.3181025833` (`0x1.1dff89a8b795ep+25`) | **37,486,355** | **-340,411** | `0.85 s` | `certs/kissing_d39.cert.json` |
| **44** | 24 | 220,788,272 | Leijenhorst–de Laat (2024) | `219273067.8126287162` (`0x1.a23aed7a010dfp+27`) | **219,273,067** | **-1,515,205** | `0.84 s` | `certs/kissing_d44.cert.json` |
| **45** | 22 | 316,735,249 | Leijenhorst–de Laat (2024) | `313338129.9879698157` (`0x1.2ad2911fceb97p+28`) | **313,338,129** | **-3,397,120** | `0.52 s` | `certs/kissing_d45.cert.json` |
| **46** | 22 | 441,900,184 | Leijenhorst–de Laat (2024) | `432000814.4827328324` (`0x1.9bfcf2e7b9461p+28`) | **432,000,814** | **-9,899,370** | `0.56 s` | `certs/kissing_d46.cert.json` |
| **47** | 22 | 621,658,419 | Leijenhorst–de Laat (2024) | `600426299.9026356936` (`0x1.1e4e39df38991p+29`) | **600,426,299** | **-21,232,120** | `1.11 s` | `certs/kissing_d47.cert.json` |
| **48** | 24 | 867,897,072 | Leijenhorst–de Laat (2024) | `847279348.7721323967` (`0x1.9403a7a62d53cp+29`) | **847,279,348** | **-20,617,724** | `1.02 s` | `certs/kissing_d48.cert.json` |

**Combined Wave-4b reduction vs. live MIT table (2026-12-12):** **-57,001,950** across 6 dimensions (`e1 = 0` on all 6). Combined with Waves 1–4, Calistra holds **35 / 35 (100%)** of all open kissing-number upper bounds in $d = 13\text{--}48$.

## One-Command Offline Verification

From the repository root:

```sh
sh verify_wave4b.sh
```

Or compile and run `verify_bv3_v3.c` directly:

```sh
cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off \
  ../wave3/verify_bv3_v3.c -lm -o verify_bv3_v3
for f in certs/kissing_d*.cert.json; do
  ./verify_bv3_v3 "$f"
done
sha256sum -c SHA256SUMS.txt
```

See [`c11_verification_receipt_wave4b.txt`](c11_verification_receipt_wave4b.txt) for the full verbatim C11 replay log (`6/6 PASS`, `e1 = 0`, `0` failures).
