# Kissing-Number Upper Bounds — Wave 5 (`d = 6, 7, 9, 10, 11, 12`)

Six standalone, unrestricted whole-domain 4-point Lasserre Level-2 + exact 2-pole $O(d-2)$ sum-of-squares semidefinite programming certificates (`.cl2c`, CL2C v3) strictly lowering the upper bounds on Henry Cohn's live MIT Kissing Numbers table ([`https://cohn.mit.edu/kissing-numbers/`](https://cohn.mit.edu/kissing-numbers/), fetched live **2026-12-12 UTC**) across **all six open low dimensions $d \in \{6, 7, 9, 10, 11, 12\}$** for a combined reduction of **-10** over the live 2026-12-12 MIT table.

Together with Waves 1–4 and Wave 4b ($35/35$ open dimensions in $d = 13\text{--}48$), Calistra now holds standalone, zero-dependency strict ISO C11 verified upper-bound improvements across **41 of the 42 open dimensions in $d = 5\text{--}48$** — **100% of all open dimensions $d = 6\text{--}48$** (excluding exact $d = 8$ and $d = 24$, with only $d = 5$ remaining open).

## Summary of Certified Wave-5 Improvements

| Dim $d$ | Degrees $(d_1, d_2, \delta)$ | 2-Pole | Live MIT Upper (2026-12-12) | Previous Table Ref | Certified Real Upper (Hex / Dec) | **Certified Int Upper** | Delta vs. Live MIT | PSD Blocks (Zero Bump) | C11 Verify Time | Release Asset (`kissing-wave5-l2sos-v1`) |
|---:|:---:|---:|---:|---|---:|---:|---:|:---:|---:|---|
| **6** | `(16, 20, 20)` | 10 | 76 | Tomar (2026) | `75.880647385375` (`0x1.2f85c86d9df97p+6`) | **75** | **-1** | `207/207` | `572.54 s` (32T) | `kissing_d6.cl2c` (`33.1 MB`) |
| **7** | `(16, 20, 20)` | 10 | 132 | Tomar (2026) | `130.826607114026` (`0x1.05a7390c32c3ep+7`) | **130** | **-2** | `207/207` | `572.08 s` (32T) | `kissing_d7.cl2c` (`33.1 MB`) |
| **9** | `(16, 20, 20)` | 10 | 363 | Machado–de Oliveira Filho (2018) | `361.904300245700` (`0x1.69e780388d0c5p+8`) | **361** | **-2** | `207/207` | `574.23 s` (32T) | `kissing_d9.cl2c` (`33.1 MB`) |
| **10** | `(16, 22, 22)` | 10 | 552 | Nyam-Osor (2026) | `550.363481122924` (`0x1.132e868ca7d6p+9`) | **550** | **-2** | `213/213` | `342.53 s` (64T) | `kissing_d10.cl2c` (`81.2 MB`) |
| **11** | `(16, 20, 20)` | 10 | 867 | Nyam-Osor (2026) | `866.208403571153` (`0x1.b11aacf7dd3c9p+9`) | **866** | **-1** | `207/207` | `189.83 s` (64T) | `kissing_d11.cl2c` (`33.1 MB`) |
| **12** | `(16, 22, 22)` | 10 | 1,354 | Cai–Jiang–Luo–Yu (2026) | `1352.545118997911` (`0x1.5222e33acb1d3p+10`) | **1,352** | **-2** | `213/213` | `344.37 s` (64T) | `kissing_d12.cl2c` (`81.2 MB`) |

The 6 binary `.cl2c` certificate files (`294.88 MB` total, bit-exact SHA-256 authenticated) are hosted on GitHub Release [`kissing-wave5-l2sos-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/kissing-wave5-l2sos-v1).

## Standalone Zero-Dependency Strict ISO C11 Verifier (`verify_l2sos_c11.c`)

[`verify_l2sos_c11.c`](verify_l2sos_c11.c) (`7,868` lines, `-std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off -lm`) independently replays every mathematical step from raw binary certificate matrices with **zero external libraries**, **zero solver trust**, and **zero diagonal bump**:

1. **Exact CL2C v1/v2/v3 parsing & FIPS 180-4 SHA-256 authentication:** Checks magic, version, exact byte length (rejects truncation and trailing bytes), `nCaps == 0` (strictly rejecting restricted-domain smuggling), finite $s_0 = 0.5$, and `slackS1 >= 0`.
2. **Independent Two-Row $O(d)$ Zonal Polynomial Builder:** Constructs all `81/81` two-row $O(d)$ zonal blocks from first principles (Gorin–López orthogonal integration + Section 3.3 Euclidean $S^\top S = I$ reduction + Eq. (3.12) column scaling) in outward-rounded 106-bit Double-Double Interval (`DDI`) / 212-bit Quad-Double Interval (`QDI`), mechanically certifying symmetry and odd-vanishing enclosures (`qdiEscalated = 0`, `maxCoeffRad <= 1.1e-18` across all 6 dimensions).
3. **Strict Zero-Bump PSD Certification:** Certifies strict positive definiteness of every matrix block $X = X_H + X_L$ (`207/207` for $d_2=20$, `213/213` for $d_2=22$) via outward 106-bit DDI Cholesky / Rump-congruence ($R \tilde{A} R^\top$ Gershgorin dominance with lossless $2^e$ equilibration) and 212-bit QDI fallback, plus an automatic negative tamper control on block 0.
4. **Independent $S_3$/$S_4$ Representation Theory & Exact 2-Pole Cone:** Builds $S_3$ and $S_4$ real orthogonal irreps (with Schur orthogonality and homomorphism checks), orbit-by-orbit Chebyshev isotypic bases (with completeness check $\sum d_\rho n_\rho = |\text{monomials}|$), exact $S_k$-averaging precomputation, exact 2-pole $O(d-2)$ homogeneous Gegenbauer/Legendre cone evaluation, and Bröcker $k=3,4$ cube SOS contractions in 106-bit outward DDI.
5. **Unrestricted Whole-Domain Sup Bounds via Exact Leja-Simplex Newton-to-Chebyshev Conversion:** Evaluates residuals on all $S_k$-orbits of Leja-ordered Chebyshev–Lobatto simplex nodes over the entire unrestricted domain $[-1, s_0]^{\binom{k}{2}}$ and converts them via exact outward 106-bit DDI Newton-to-Chebyshev operators (zero matrix inversion) to certify $\sup |r_k|$ ($k = 1, 2, 3, 4$) globally.
6. **Final Outward-Rounded Cardinality Theorem:**
   $$\tau(d) \le \left\lfloor \operatorname{up}\!\left(\frac{K_{00} + \sum_{k=2}^{4} \binom{N}{k} \sup |r_k|}{\operatorname{dn}(1 - |r_1|)}\right) \right\rfloor < N.$$
7. **Built-In Soundness & Adversarial Tamper Suites:**
   - `--soundness-test`: **`7/7 PASS`** (SHA-256 FIPS 180-4 vectors, DDI/QDI enclosures, PSD accept/reject, $S_3$/$S_4$ Schur irreps, 1D/6D Leja simplex exactness, $O(6)$ two-row zonals positive-type, 2-pole Gegenbauer/Legendre identities).
   - `--tamper-test certs/kissing_d6.cl2c`: **`12/12 PASS`** (rejects corrupted magic, unsupported version, 1-bit payload flip, trailing bytes, truncation, restricted-domain smuggling `nCaps=1`, negative `slackS1`, `NaN` in PSD block, indefinite PSD perturbation, forged lower $K_{00}$, perturbed SOS block, and impossible `target-N`).

## One-Command Offline Verification

From the repository root (auto-downloads any missing `.cl2c` files from GitHub Release `kissing-wave5-l2sos-v1`, verifies `SHA256SUMS.txt`, runs `--soundness-test`, verifies all 6 certificates, and runs `--tamper-test`):

```sh
sh verify_wave5.sh
```

Or compile and verify manually:

```sh
cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off \
  verify_l2sos_c11.c -lm -o verify_l2sos_c11
./verify_l2sos_c11 --soundness-test --threads 16
./verify_l2sos_c11 certs/kissing_d6.cl2c  --expect-int 75   --threads 16
./verify_l2sos_c11 certs/kissing_d7.cl2c  --expect-int 130  --threads 16
./verify_l2sos_c11 certs/kissing_d9.cl2c  --expect-int 361  --threads 16
./verify_l2sos_c11 certs/kissing_d10.cl2c --expect-int 550  --threads 16
./verify_l2sos_c11 certs/kissing_d11.cl2c --expect-int 866  --threads 16
./verify_l2sos_c11 certs/kissing_d12.cl2c --expect-int 1352 --threads 16
./verify_l2sos_c11 --tamper-test certs/kissing_d6.cl2c --threads 16
sha256sum -c SHA256SUMS.txt
```

See [`c11_verification_receipt_wave5.txt`](c11_verification_receipt_wave5.txt) for the full verbatim C11 replay log (`SOUNDNESS=7/7 PASS`, `CERTIFICATES=6/6 PASS`, `TAMPER=12/12 PASS`, `0` failures).
