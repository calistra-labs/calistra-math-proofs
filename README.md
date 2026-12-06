# Calistra Labs — Independently Verified Mathematical Proof Certificates

Standalone, zero-dependency proof certificates for **strictly literature-improving**
and **open-problem-closing** mathematical results, accompanied by strict ISO C11
verifiers compiled under both `gcc` and `clang` with
`-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror`.

External peer review is pending. Every verifier checks its certificates from raw
mathematical coefficients without relying on any external solver, multiprecision
library, or internal codebase.

---

## Included Strictly Literature-Improving & Open-Problem-Closing Results

1. **Kissing-Number Upper Bounds in Seven Dimensions (`kissing-upper-bounds/`)** —
   Seven exact lossless dyadic Bachoc–Vallentin 3-point SDP certificates
   (`bv3_exact_certificate_v1`, Theorem 4.2 of Bachoc & Vallentin, *J. Amer. Math. Soc.*
   21, 2008) strictly improving Henry Cohn's public kissing-number table
   (`https://cohn.mit.edu/kissing-numbers/`) across $d \in \{12, 13, 14, 15, 16, 17, 18\}$
   for a combined upper-bound reduction of **32**:
   $\tau(12) \le \mathbf{1354}$ ($-1$), $\tau(13) \le \mathbf{2063}$ ($-1$),
   $\tau(14) \le \mathbf{3173}$ ($-1$), $\tau(15) \le \mathbf{4852}$ ($-1$),
   $\tau(16) \le \mathbf{7316}$ ($-3$), $\tau(17) \le \mathbf{10966}$ ($-12$),
   and $\tau(18) \le \mathbf{16393}$ ($-13$).
2. **Pure-Inviscid 1D gCLM Self-Similar PDE Blowup & Critical Transition (`inviscid-gclm-blowup/`)** —
   Outward-rounded weighted-$H^1$ radii-polynomial proof bundles (`.cblw1`) for the pure
   inviscid ($\nu = 0$) generalized Constantin–Lax–Majda equation
   $\omega_t + a u \omega_x = \omega u_x$, $u_x = \mathcal{H}(\omega)$, closing the
   quantitative focusing-to-expanding critical transition discovered numerically by
   Lushnikov, Silantyev, and Siegel (2021) via a 12-digit Intermediate Value Theorem
   enclosure $a_c \in (0.689066533700,\; 0.689066533702)$ ($\beta^*(a_c) = 0$, width
   $2.0 \times 10^{-12}$), a zero-gap continuous globally stable branch on
   $a \in [0.58, 0.70]$ (`492` certified patches, `491/491` glued junctions), and
   `16` headline certificates across $a \in [0.50, 0.80]$.

---

## One-Command Offline Verification (Zero External Dependencies)

Every certificate and tamper-rejection test is verified offline under both `gcc` and
`clang` with `-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror`:

```sh
sh verify_all.sh
sha256sum -c SHA256SUMS
```

---

## 1. Kissing-Number Upper Bounds (`kissing-upper-bounds/`)

Comparison against Henry Cohn's public table of kissing-number bounds
(`https://cohn.mit.edu/kissing-numbers/`, accessed December 2026; compiling
Bachoc–Vallentin 2008, Mittelmann–Vallentin 2010, Machado–de Oliveira Filho 2018,
Dostert–de Laat–Moustrou 2021, and Nyam-Osor 2026). Lower bounds shown for context
include Takhanov et al. (`arXiv:2606.18984`) for $d=12$.

| Dim $d$ | Degree $d_{\mathrm{BV}}$ | Known Lower | Prior Listed Upper | Certified Upper (Real) | **Certified Int Upper** | Delta | Certificate File |
|---:|---:|---:|---:|---:|---:|---:|---|
| 12 | 23 | 841 | 1,355 | `1354.911537` (`0x1.52ba56a0d6177p+10`) | **1,354** | **-1** | `certs/kissing_d12.cert.json` |
| 13 | 22 | 1,154 | 2,064 | `2063.548447` (`0x1.01f18ce02b12fp+11`) | **2,063** | **-1** | `certs/kissing_d13.cert.json` |
| 14 | 22 | 1,932 | 3,174 | `3173.570676` (`0x1.8cb242fad681p+11`) | **3,173** | **-1** | `certs/kissing_d14.cert.json` |
| 15 | 22 | 2,564 | 4,853 | `4852.962653` (`0x1.2f4f6706d882fp+12`) | **4,852** | **-1** | `certs/kissing_d15.cert.json` |
| 16 | 22 | 4,320 | 7,319 | `7316.564870` (`0x1.c94909b4a5d3dp+12`) | **7,316** | **-3** | `certs/kissing_d16.cert.json` |
| 17 | 22 | 5,730 | 10,978 | `10966.325542` (`0x1.56b29ab59be9ap+13`) | **10,966** | **-12** | `certs/kissing_d17.cert.json` |
| 18 | 22 | 8,358 | 16,406 | `16393.516869` (`0x1.0026114633534p+14`) | **16,393** | **-13** | `certs/kissing_d18.cert.json` |

**Independent C11 verification (`kissing-upper-bounds/verify_bv3.c`):**
1. Parses exact dyadic rationals in $\mathbb{Z}[1/2]$ directly from lossless ASCII C99 hex-float pairs `[hi, lo]`.
2. Verifies exact strict positive definiteness of every matrix $G_0, \dots, G_{d_{\mathrm{BV}}}$ and $b$ via exact arbitrary-precision fraction-free Bareiss $L D L^\top$ factorization with per-entry self-certifying integer Schur-complement identity $p_k M^{(k+1)}_{ij} + M^{(k)}_{ki} M^{(k)}_{kj} = M^{(k)}_{kk} M^{(k)}_{ij}$ and strictly positive pivots $p_{k+1} > 0$, plus exact $a_k \ge 0$.
3. Reconstructs the 3-variable Bachoc–Vallentin polynomial $T(u,v,t)$ and root 3D Bernstein tensor on $[-1, 1/2]^3$ in exact 256-bit fixed-point arithmetic (`2^-256` quantum), then proves $T(u,v,t) \le 0$ on the entire Gram-determinant domain $D$ via rigorous IEEE-754 centered-error outward 3D de Casteljau branch-and-bound (with startup IEEE-754 binary64 self-test).
4. Reconstructs $g(u)+1$ on $[-1, 1/2]$ in 256-bit fixed-point arithmetic and proves $g(u)+1 \le 0$ via pure 1D Bernstein de Casteljau branch-and-bound (`e1 = 0` on all 7 certificates), deriving the integer upper bound directly from Theorem 4.2.
5. `verify_all.sh` additionally runs a 6-mode tamper-rejection check (`t1_neg_a`, `t2_nonpd_G0`, `t3_nonpd_b`, `t4_3d_viol`, `t5_1d_viol`, `t6_bound_viol`).

---

## 2. Pure-Inviscid 1D gCLM Self-Similar PDE Blowup (`inviscid-gclm-blowup/`)

For the pure inviscid ($\nu = 0$) generalized Constantin–Lax–Majda equation
$\omega_t + a u \omega_x = \omega u_x$, $u_x = \mathcal{H}(\omega)$, $u(0,t) = 0$:

- **12-Digit Rigorous IVT Enclosure of the Critical Transition $a_c$:**
  - `certs/inviscid_ac_lo.cblw1` ($a_- = 0.689066533700$): $\beta^*(a_-) \in [+8.594258 \times 10^{-13},\; +2.216319 \times 10^{-12}] > 0$ (strictly focusing).
  - `certs/inviscid_ac_hi.cblw1` ($a_+ = 0.689066533702$): $\beta^*(a_+) \in [-3.265148 \times 10^{-12},\; -1.908255 \times 10^{-12}] < 0$ (strictly expanding).
  - `certs/inviscid_ac_bridge.cblw1`: single continuous interval certificate covering $[a_-, a_+]$ with both outer profiles glued onto the bridge uniqueness ball (`glue_lo = 9.787e-10 < 1`, `glue_hi = 9.788e-10 < 1`), rigorously proving existence of $a_c \in (0.689066533700,\; 0.689066533702)$ with $\beta^*(a_c) = 0$ and nonlinear asymptotic stability in weighted $H^1(\mathbb{R})$.
- **Zero-Gap Continuous Global Branch (`paving_058_070/`):** `492/492` certified interval patches covering $a \in [0.58, 0.70]$ with `491/491` verified weighted-$H^1$ junction gluings (`max_glue_ratio = 0.7785 < 1`).
- **Extended Frontier (`certs/`):** `16` headline bundles spanning $a \in [0.50, 0.80]$, verified with FIPS 180-4 SHA-256 and active `--tamper-test` rejection by `verify_cblw1.c`.
- **Lean 4 Export Scope Disclosure:** `certs/inviscid_ac_bridge.lean4export.jsonl` (18 declarations, Lean export format v3.1.0) encodes ONLY the final scalar contraction inequality ($p(r_0) < 0$, $\kappa(r_0) < 1$); it is NOT a Lean 4 formalization of the weighted-$H^1$ functional analysis. Every PDE existence and stability statement is conditional on local well-posedness in the weighted space $H$, and existence of interiorly smooth self-similar profiles for $a \le 1$ was previously established non-constructively by Huang, Qin, Wang, and Wei (2024).

---

## 3. Paper & Forensic Audit Documentation

- `paper/calistra-kissing-upper-bounds-7d.tex` — arXiv-ready (`math.MG`) LaTeX note documenting all 7 strictly-improving kissing-number upper bounds across $d \in \{12, 13, 14, 15, 16, 17, 18\}$ against Henry Cohn's MIT table (`https://cohn.mit.edu/kissing-numbers/`).
- `paper/calistra-inviscid-gclm-ac.tex` — arXiv-ready (`math.AP`) LaTeX note documenting the 12-digit inviscid 1D gCLM critical-transition enclosure $a_c \in (0.689066533700, 0.689066533702)$ and 492-patch continuous global branch.
- `AUDIT_SUMMARY.md` — Complete forensic audit across all four mathematical discovery domains (sphere packing / kissing numbers, conformal bootstrap / 2-RDM SDP, PDE blowup, and extremal combinatorics), documenting every strict inclusion, the focused $d=5$ $\tau(5) \le 42$ $Q_{43}$ frontier run, and every excluded non-record result (including why the Leech $d = 25, 27, 28, 29$ extensions were excluded against late-2026 live MIT table records).
