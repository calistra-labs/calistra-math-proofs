# Submission Package for Henry Cohn's MIT Grassmannian Codes Table (`https://cohn.mit.edu/grassmannian/`)

**Date:** 2026-12-09  
**Scope:** Real Grassmannian packings $\mathrm{Gr}(n, m)$ ($m \le 16$, $1 \le n \le \lfloor m/2 \rfloor$, $N \le 100$) under squared chordal distance $d_c^2(P_i, P_j) = n - \|U_i^\top U_j\|_F^2$.

This directory packages **1,322 verified updates** to the live MIT Grassmannian Codes table (snapshot verified 2026-12-09) in ready-to-ingest formats with standalone, zero-dependency strict ISO C11 verification code.

---

## 1. Lower-Bound Packings (`lower_bounds_17_records.csv`, `../cohn-txt/*.txt`, `../certs/*.cert.json`)

- **17 strictly improved lower-bound packings** exceeding the current table entries (margin $\Delta \in [+1.36 \times 10^{-9},\ +1.45 \times 10^{-4}]$), formatted in plain-decimal column-frame files `../cohn-txt/<m>-<n>-<N>.txt` and accompanied by exact 106-bit Double-Double hex-float certificates `../certs/grassmannian_m<m>_n<n>_N<N>.cert.json`.
- **Zero-trust polar-enclosure verification:** Every packing is certified by `../verify_grassmannian.c` (`-std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off`), which rigorously bounds the exact polar orthonormal factor $Q_i = U_i (U_i^\top U_i)^{-1/2}$ outward from $\|U_i^\top U_i - I_n\|_F \le 6.00 \times 10^{-32}$ (`17/17 [PASS]`, `4/4` active `--tamper-test` rejection; see `../c11_verification_receipt.txt`).
- **Complete written mathematical proofs (all 13 exact dual-rank closures + all 4 simplex attainment cases):** [`../PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md`](../PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md).
- **4 permanent 100% simplex-bound closures (previously marked *unclear* or open):**
  - $\mathrm{Gr}(3, 6), N = 17$ at exact $d_c^2 = 51/32$ ($\mathbb{Z}_3$-equivariant Newton–Kantorovich, $h_K \le 6.83 \times 10^{-25}$)
  - $\mathrm{Gr}(3, 7), N = 23$ at exact $d_c^2 = 138/77$ ($\mathbb{Z}_3$-equivariant Newton–Kantorovich, $h_K \le 2.55 \times 10^{-23}$)
  - $\mathrm{Gr}(2, 10), N = 28$ at exact $d_c^2 = 224/135$ ($\mathbb{Z}_2$-equivariant Newton–Kantorovich, $h_K \le 7.52 \times 10^{-22}$)
  - $\mathrm{Gr}(2, 16), N = 49$ at exact $d_c^2 = 343/192$ ($\mathbb{Z}_2$-equivariant Newton–Kantorovich, $h_K \le 7.16 \times 10^{-20}$)
  - Independently certified by `../verify_grassmannian_kant.c` (`4/4 [PASS]`, dual `4/4` active tamper rejection; see `../kant_c11_verification_receipt.txt`).

---

## 2. Upper-Bound & Exact Dual-Rank Updates (`upper_bounds_1305_table_updates.csv`, `../upper-bounds/*.txt`)

- **13 exact 100% dual-rank closures** (full purely algebraic proof in [`../PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md`](../PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md), Part I) ($1 \le N n - m < n$, $n \ge 2$): exact rational upper bound $d_c^2 \le n - \frac{Nn - m}{(N - 1)^2}$ matched to `< 1e-31` by explicit 106-bit `DD` Helmert-simplex frames across all 13 unmarked table rows.
- **411 strict improvements over currently listed upper bounds:**
  - **198** $\mathrm{Gr}(1, m)$ rows via antipodal Bachoc–Vallentin 3-point SDP ($\deg = 12$, 212-bit `QDI` PSD verified, closing up to **84.2%** of the open gap).
  - **128** $\mathrm{Gr}(2, m)$ rows via Bachoc 2-point Jack–Jacobi zonal LP ($\deg = 10$, 106-bit outward `DDI` `TriangleBernstein` + active tamper test, closing up to **46.7%**).
  - **66** $\mathrm{Gr}(3, m)$ rows via exact algebraic de Bruijn Pfaffian zonal LP ($\deg = 8$, 106-bit outward `DDI` 3-simplex Bernstein + active tamper test, closing up to **21.0%**).
  - **19** $\mathrm{Gr}(4, m)$ rows via exact algebraic de Bruijn Pfaffian zonal LP ($\deg = 8$, 106-bit outward `DDI` 4-simplex Bernstein + active tamper test, closing up to **7.3%**).
- **881 / 881 (`100.0%`) newly bounded rows eliminating every blank bound cell on the table:**
  - **389** $\mathrm{Gr}(1, m)$ (212-bit `QDI` BV3), **302** $\mathrm{Gr}(2, m)$ (106-bit `DDI` `TriangleBernstein`, with **33** $\mathrm{Gr}(2, 4)$ rows across $N \in \{19..100\}$ further sharpened beyond 2-point Bachoc LP by up to `-0.0040969` (`8.0%` additional gap closed) via our 11-block $\mathrm{O}(2) \times \mathrm{O}(m-2)$ 3-point SDP (`../upper-bounds/gr2_3pt_33_beats_2pt_212qdi.txt`, 212-bit `QDI` PSD verified, deterministic 3D collapsed-flat and 6D Hodge elliptope tight-equilateral audit)), **148** $\mathrm{Gr}(3, m)$ (106-bit `DDI` 3-simplex Bernstein), and **42** $\mathrm{Gr}(4, m)$ (106-bit `DDI` 4-simplex Bernstein).

---

## 3. Standalone Verification Quick-Start

```sh
cd ..
sha256sum -c SHA256SUMS.txt

"$C11_COMPILER" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off \
  verify_grassmannian.c -lm -o verify_grassmannian
./verify_grassmannian --self-test
for f in certs/*.cert.json; do ./verify_grassmannian "$f" || exit 1; done

"$C11_COMPILER" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off \
  verify_grassmannian_kant.c -lm -o verify_grassmannian_kant
./verify_grassmannian_kant certs/grassmannian_m6_n3_N17.cert.json 3:2:2:2:1:1:5
./verify_grassmannian_kant certs/grassmannian_m7_n3_N23.cert.json 3:3:2:2:1:1:7
./verify_grassmannian_kant certs/grassmannian_m10_n2_N28.cert.json 2:8:2:10:2:0:9
./verify_grassmannian_kant certs/grassmannian_m16_n2_N49.cert.json 2:12:4:13:2:0:18
```
