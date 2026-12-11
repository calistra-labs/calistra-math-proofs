# Forensic Audit Summary — Inclusion & Exclusion Ledger (2026-12-11 UTC)

This ledger tracks every certified inclusion and every strict exclusion across all proof packs in `calistra-labs/calistra-math-proofs`, audited directly against live public tables on **2026-12-11 UTC** (`cohn.mit.edu`, `spherical-codes.org`, `aeb.win.tue.nl/codes/Andw.html`, and Radziszowski's Dynamic Survey). Every included result passes standalone, zero-dependency strict ISO C11 verification (`-std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off`).

## 1. Henry Cohn Geometry & Coding Tables (`cohn.mit.edu` & `spherical-codes.org`)

### Included & Standalone Strict ISO C11 Verified
1. **Kissing Numbers — Upper Bounds (`kissing-upper-bounds/`, Waves 1–4):**
   - **Waves 1–3** (`23` dims in $d = 14\text{--}48$, already incorporated on live MIT for $d = 14, 15, 20\text{--}36, 38$).
   - **Wave 4 (2026-12-11, `kissing-upper-bounds/wave4/`):** **10** new strict improvements over live MIT (`2026-12-11`) totaling **`-1,965,797`**: $d=13 \le 2{,}062$ (`-1`), $d=16 \le 7{,}312$ (`-1`), $d=17 \le 10{,}951$ (`-3`), $d=18 \le 16{,}369$ (`-6`), $d=19 \le 24{,}368$ (`-4`), $d=37 \le 18{,}346{,}983$ (`-151,333`), $d=40 \le 53{,}564{,}135$ (`-25,065`), $d=41 \le 76{,}092{,}464$ (`-194,576`), $d=42 \le 106{,}919{,}591$ (`-1,484,464`), $d=43 \le 153{,}703{,}238$ (`-110,344`). Verified `10/10 PASS` (`e1 = 0`) by `verify_bv3_v3.c`.
2. **Kissing Numbers — Lower Bounds (`kissing-lower-bounds/`):**
   - `d=35` (`415,374`, `+1`), `d=43` (`2,921,076`, `+2`), `d=45` (`7,655,896`, `+647`, `P_48m` $\sqrt{3} D_4$) — all three live on MIT (`[11]`).
   - `d=29` (`232,298`, `+26` over Dec 10 MIT `232,272`) remains verified in `kissing-lower-bounds/certs/` for provenance, while noting that live MIT `d=29` was subsequently raised to `232,392` by R. Takhanov (`[26]`).
3. **Sphere Packing Density Upper Bounds (`sphere-packing-upper-bounds/`):**
   - **37/39** open dimensions ($d=10\text{--}15, 17\text{--}23, 25\text{--}48$) + $E_8$/$\Lambda_{24}$ controls, post-Dec 9 review hardened (`verify_sp3_v2.c`, `39/39 PASS`, `6/6` tamper) — all **37** live on MIT (`[27]`).
4. **Spherical Codes (`spherical-codes/`, Release `spherical-codes-6474-v3`):**
   - **6,474** brand-new codes strictly beating **live `spherical-codes.org` (2026-12-11 UTC)** across all 30 dims $n=3\text{--}32$ (`154` at $|\Delta| \ge 10^{-3}$, `1,437` at $\ge 10^{-4}$, `4,135` at $\ge 10^{-6}$, `5,022` at $\ge 10^{-9}$, `6,474` at $\ge 10^{-11}$), verified `6,474/6,474 PASS` with `3/3` soundness + `6/6` tamper by hardened `spherical_code_c11_verifier.c`.
5. **Minimal Harmonic Energy (`harmonic-energy/`, Wave-18 Release `harmonic-energy-1597-v3`):**
   - **20** upper-bound records (`HEV1`, all 20 live on MIT `[28]`/`[29]`) + **1,597 / 1,597 (100%)** certified lower bounds across all 30 dims ($n = 3\text{--}32$): mean `64.34%`, median `80.48%`, `149` near-tight rows ($\ge 99.99\%$ of 2-pt Delsarte gap closed; `5` within `1e-12`, `67` within `1e-9`, `119` within `1e-6`, `149` within `1e-4`), `613` $\ge 90\%$, `1,108` $\ge 50\%$. Verified `1,597/1,597 PASS` (`1,474` standalone + `123` strict increasing-$N$ inductive `sub_mode=3`, `8/8` self-tests, `37/37` tamper) by `harmonic_energy_c11_verifier.c`.
6. **Grassmannian & Real Projective Codes (`grassmannian-codes/`):**
   - **17** LB records (`verify_grassmannian.c`), **4** exact simplex attainment proofs (`verify_grassmannian_kant.c`), **13** exact dual-rank closures (`PROOFS_13_EXACT_DUAL_RANK_AND_4_SIMPLEX.md`), **411** listed UB beats, and **881/881** blank-bound bounds — live on MIT (`[32]`, `[33]`).
7. **Stealth Radii (`stealth-radii/`):**
   - **20** unconditional Matérn-II + Turán bounds across **19/20** non-exact dims below $\Lambda_{24}$ ($d=3\text{--}7, 9\text{--}22$, all **19** live on MIT `[13]`) + **44** restricted-scope (`lattices_and_positive_bispectrum`) bounds + controls, post-Dec 9 hardened (`stealth_c11_verifier.c`, `77/77 PASS`, `6/6` tamper).

### Audited & Strictly Excluded from This Release
- **Low-dimensional 4-point L2-SOS kissing upper bounds (`d = 6 <= 75`, `d = 7 <= 130`, `d = 9 <= 361`, `d = 11 <= 866`):** Internal C++20 outward whole-domain interval replay (`L2SosOutwardWholeDomainVerifier.h`, `.cl2c` certificates) verifies `EXCLUDES_N=1` (`75.881`, `130.827`, `361.904`, `866.208`), **but no standalone zero-dependency strict ISO C11 verifier exists yet for `.cl2c`**. Held strictly back from Wave 4 until an independent C11 verifier is completed and audited.
- **Unverified or failing kissing upper-bound runs (`d = 5`, `d = 10`, `d = 12`, `d = 39`, `d = 44..48`):**
  - `d = 5` ($\tau(5) \le 42$): active multi-GPU search still open; excluded.
  - `d = 10` (`<= 551`) and `d = 12` (`<= 1353`) L2-SOS cube polish failed strict PD (`g0 block lost strict PD`); excluded.
  - `d = 37` (`d_bv = 26` candidates), `d = 39`, `d = 43` (`d_bv = 26`), and `d = 44..48` BV3 solver outputs failed `verify_bv3_v3.c` 3D domain checks (`GENUINE_3D_POSITIVE_WITNESS_IN_D` or `3D_MAX_DEPTH_EXCEEDED`); strictly excluded. Only the 10 certificates passing `verify_bv3_v3.c` with `0` failures are included in Wave 4.
- **Spherical code `(n=9, N=32)` 212-bit L2-SOS near-closure:** Internal whole-domain replay excludes $N=32$ at $s_0 = 0.150221$ (within `1.05e-7` of Ericson–Zinoviev's `0.150221104823`) but does not close exact optimality and lacks a standalone C11 `.cl2c` verifier; excluded.
- **Spherical code bank non-beating rows (`518` of `6,992`):** Every certificate in our Wave-8 bank not strictly beating live `spherical-codes.org` (2026-12-11 UTC) by `<= -1e-11` was strictly excluded (`6,474` retained, `0` borderline rows).
- **Harmonic Energy literal optimality claims:** Wave-18's `149` rows at `>= 99.99%` of the 2-point gap are reported strictly as verified lower bounds $L_{\mathrm{C11}} \le E_{\min}(n, N)$ rather than claiming literal equality $E_{\min} = U_{\mathrm{MIT}}$.

## 2. Other Proof Packs in This Repository
- **Constant-Weight Binary Codes (`constant-weight-codes/`, Release `constant-weight-codes-44-v2`):** 44 certified Brouwer `A(n,d,w)` upper bounds (`-1,139` codewords) verified offline in 212-bit QDI C11 (`classical_codes_c11_verifier.c`).
- **Classical Ramsey Lower Bounds (`ramsey-lower-bounds/`, Release `ramsey-lower-bounds-22-v1.1`, Zenodo DOI `10.5281/zenodo.25099774`):** 22 explicit verified constructive lower bounds (incl. $R(4,4,6) \ge 207$, $R(6,15) \ge 403$) with standalone C11 verifier (`verify_ramsey_standalone.c`); independent priority review pending.
- **Pure-Inviscid 1D gCLM Blowup (`inviscid-gclm-blowup/`):** Conditional weighted-$H^1$ radii-polynomial IVT enclosure $a_c \in (0.689066533700, 0.689066533702)$ and 492-patch continuous branch on $[0.58, 0.70]$ (`verify_cblw1.c`).
- **Conformal Bootstrap & 2-RDM Quantum Matter SDP:** Audited Dec 6; no literature-improving bound found; excluded in full.
