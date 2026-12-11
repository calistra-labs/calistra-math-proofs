# Kissing-Number Upper Bounds — Wave 4 (`d = 13, 16, 17, 18, 19, 37, 40, 41, 42, 43`)

Ten lossless dyadic Bachoc–Vallentin 3-point semidefinite programming certificates (`calistra_bv3_exact_certificate_v1`, Theorem 4.2 of Bachoc & Vallentin, *J. Amer. Math. Soc.* 21, 2008) strictly lowering the upper bounds on Henry Cohn's live MIT Kissing Numbers table ([`https://cohn.mit.edu/kissing-numbers/`](https://cohn.mit.edu/kissing-numbers/), fetched live **2026-12-11 UTC**) across **10 open dimensions** for a combined reduction of **-1,965,797**.

Every certificate is verified offline from raw dyadic C99 hex-float coefficients using the existing standalone zero-dependency strict ISO C11 verifier [`../wave3/verify_bv3_v3.c`](../wave3/verify_bv3_v3.c) (exact arbitrary-precision fraction-free Bareiss $L D L^\top$ PD check on $G_0, \dots, G_{d_{\mathrm{BV}}}$ and $b$, exact $a_k \ge 0$, exact 256/384-bit fixed-point 3D Bernstein tensor + outward branch-and-bound proof of $T(u, v, t) \le 0$ on $D$, and exact 1D Bernstein proof of $g(u) + 1 \le 0$ with $e_1 = 0$).

## Summary of Certified Wave-4 Improvements

| Dim $d$ | Degree $d_{\mathrm{BV}}$ | Live MIT Upper (2026-12-11) | Previous Table Ref | Certified Real Upper (Hex / Dec) | **Certified Int Upper** | Delta vs. Live MIT | C11 Verify Time | Certificate File |
|---:|---:|---:|---|---:|---:|---:|---:|---|
| **13** | 28 | 2,063 | Hashimoto (2026) | `2062.8790179154` (`0x1.01dc20ea2de65p+11`) | **2,062** | **-1** | `11.69 s` | `certs/kissing_d13.cert.json` |
| **16** | 28 | 7,313 | Cai–Jiang–Luo–Yu (2026) | `7312.1752411201` (`0x1.c902cdc9a1ff4p+12`) | **7,312** | **-1** | `1.38 s` | `certs/kissing_d16.cert.json` |
| **17** | 26 | 10,954 | Cai–Jiang–Luo–Yu (2026) | `10951.7621062856` (`0x1.563e18cb2e248p+13`) | **10,951** | **-3** | `1.08 s` | `certs/kissing_d17.cert.json` |
| **18** | 26 | 16,375 | Cai–Jiang–Luo–Yu (2026) | `16369.9875761178` (`0x1.ff8fe68e4ec13p+13`) | **16,369** | **-6** | `27.34 s` | `certs/kissing_d18.cert.json` |
| **19** | 26 | 24,372 | Cai–Jiang–Luo–Yu (2026) | `24368.0350341502` (`0x1.7cc023dffe05dp+14`) | **24,368** | **-4** | `20.93 s` | `certs/kissing_d19.cert.json` |
| **37** | 24 | 18,498,316 | Leijenhorst–de Laat (2024) | `18346983.8660990410` (`0x1.17f3e7ddb8aabp+24`) | **18,346,983** | **-151,333** | `0.78 s` | `certs/kissing_d37.cert.json` |
| **40** | 24 | 53,589,200 | Leijenhorst–de Laat (2024) | `53564135.4667512551` (`0x1.98a973bbbe815p+25`) | **53,564,135** | **-25,065** | `0.50 s` | `certs/kissing_d40.cert.json` |
| **41** | 24 | 76,287,040 | Leijenhorst–de Laat (2024) | `76092464.4032221437` (`0x1.22450c19ce644p+26`) | **76,092,464** | **-194,576** | `0.57 s` | `certs/kissing_d41.cert.json` |
| **42** | 24 | 108,404,055 | Leijenhorst–de Laat (2024) | `106919591.0995575190` (`0x1.97dda9c65f268p+26`) | **106,919,591** | **-1,484,464** | `0.95 s` | `certs/kissing_d42.cert.json` |
| **43** | 22 | 153,813,582 | Leijenhorst–de Laat (2024) | `153703238.9727782011` (`0x1.252a68df20ffcp+27`) | **153,703,238** | **-110,344** | `16.68 s` | `certs/kissing_d43.cert.json` |

**Combined Wave-4 reduction vs. live MIT table (2026-12-11):** **-1,965,797** across 10 dimensions. Across Waves 1–4, Calistra holds **29 of the 35 open dimensions** in $d = 13\text{--}48$ (`d = 13..23, 25..38, 40..43`).

## One-Command Offline Verification

From the repository root:

```sh
sh verify_wave4.sh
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

See [`c11_verification_receipt_wave4.txt`](c11_verification_receipt_wave4.txt) for the full verbatim C11 replay log (`10/10 PASS`, `0` failures).
