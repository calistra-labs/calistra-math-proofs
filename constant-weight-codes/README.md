# Constant-Weight Binary Code Upper Bounds — 44 Certified Brouwer World Records

**Chance Kremer · Calistra Labs · December 10, 2026**

Standalone, zero-dependency strict ISO C11 (`-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off`) semidefinite-programming and chained-Johnson upper-bound proof certificates strictly improving **44 open entries** (**-1,139 codewords** removed across minimum distances $d \in \{6, 8, 10, 12, 14\}$) on Prof. Andries E. Brouwer's live table of bounds on constant-weight binary codes [`A(n, d, w)`](https://aeb.win.tue.nl/codes/Andw.html) (snapshot verified December 9–10, 2026).

External peer review is pending. Every certificate is verified completely offline from raw problem parameters `(n, d, w, a4_height)` without relying on any external solver, multiprecision library, or internal codebase.

---

## Summary of Results

- **44 strictly improved open `A(n, d, w)` cells** across $d = 6, 8, 10, 12, 14$, removing **1,139** codewords in aggregate:
  - **39 direct outward-rounded 212-bit Quad-Double (Rump-QDI) SDP certificates** (`sdp/*.csdp1` in Release [`constant-weight-codes-44-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/constant-weight-codes-44-v1)): **2** Gijswijt/Polak $A_4$ height-3 + $B_4^+$ + $M_0$ + Dual-Hahn certificates, **36** $A_4$ height-2 + $B_4^+$ + $M_0$ + Dual-Hahn certificates, and **1** $B_4^+$ + $M_0$ + Dual-Hahn certificate.
  - **5 exact chained Johnson cascade certificates** (`johnson/*.cjhn1`, stored inline in this directory), each cryptographically linked to a verified `.csdp1` child certificate via $A(n, d, w) \le \lfloor (n / w) A(n - 1, d, w - 1) \rfloor$.
- **Previous record holders improved (live [`Andw.html`](https://aeb.win.tue.nl/codes/Andw.html), Dec 9–10, 2026):**
  - **17** Polak (`Po`, 2019)
  - **1** Chang (`Cha`, 2026) — `A(27, 8, 7): 499 -> 497`
  - **1** Rodriguez (`Rod`, 2026) — `A(32, 10, 7): 124 -> 115`
  - **1** Kim & Toan (`KT`, 2013) — `A(25, 12, 10): 36 -> 30` *(superseding our Dec 8 preview bound `<= 35`)*
  - **2** Kang, Kim & Toan (`KKT`, 2011) — `A(18, 6, 8): 427 -> 422`, `A(26, 10, 9): 213 -> 206`
  - **3** Mounits, Etzion & Litsyn (`MEL`, 2007) — `A(24, 10, 9): 116 -> 114`, `A(25, 10, 9): 157 -> 154`, `A(28, 10, 10): 785 -> 781`
  - **1** Delsarte (`L`, 1973 LP bound, 53 years old) — `A(30, 12, 10): 159 -> 156`
  - **18** Johnson / derived live bounds on `Andw.html`
- **12 soundness & live-table match anchors** (`sdp/*.csdp1`, bundled in Release Part 1) across constant-weight `A(n, d, w)` and unrestricted binary [`A(n, d)`](https://aeb.win.tue.nl/codes/binary-1.html) verifying exact reproduction of established Brouwer bounds (`51` `.csdp1` certificates total).
- **Backward compatibility:** The earlier December 8 preview certificate `certs/A_25_12_10_k4_wr35.csdp1` (`<= 35`) and `verify_cw.c` remain untouched in-tree so repository-root `sh verify_all.sh` continues to pass unchanged; the tightened world-record proof `A(25, 12, 10) <= 30` (`outward_U = 30.673389572147`) is verified by `classical_codes_c11_verifier.c` via `verify_cw44.sh`.

---

## All 44 Certified Constant-Weight World Records

| # | Instance | Live Brouwer Table (`Andw.html`, Dec 9–10, 2026) | Calistra Certified UB | Delta | Exact Bound (`outward_U` / Johnson) | Formulation | Proof File |
|---:|---|---|---:|---:|---:|---|---|
| 1 | `A(18, 6, 8)` | `260 - 427` (`KKT`, Kang-Kim-Toan 2011) | **`<= 422`** | `-5` | `422.115791046819` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_18_6_8_k4_pm_a4h2_wr422.csdp1` |
| 2 | `A(20, 6, 8)` | `597 - 1084` (`Po`, Polak 2019) | **`<= 1070`** | `-14` | `1070.995852824337` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_20_6_8_k4_pm_a4h2_wr1070.csdp1` |
| 3 | `A(21, 6, 8)` | `791 - 1665` (`Po`, Polak 2019) | **`<= 1649`** | `-16` | `1649.305724236272` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_21_6_8_k4_pm_a4h2_wr1649.csdp1` |
| 4 | `A(21, 8, 9)` | `280 - 294` (`Po`, Polak 2019) | **`<= 288`** | `-6` | `288.940793955217` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_21_8_9_k4_pm_a4h2_wr288.csdp1` |
| 5 | `A(22, 8, 9)` | `292 - 440` (`Po`, Polak 2019) | **`<= 433`** | `-7` | `433.481628459500` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_22_8_9_k4_pm_a4h2_wr433.csdp1` |
| 6 | `A(23, 8, 10)` | `648 - 1012` (Brouwer live) | **`<= 995`** | `-17` | `floor(23*433/10) = 995` | `Johnson(A(22,8,9)<=433)` | `johnson/A_23_8_10_johnson_wr995.cjhn1` |
| 7 | `A(25, 8, 8)` | `759 - 850` (`Po`, Polak 2019) | **`<= 835`** | `-15` | `835.260859784252` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_25_8_8_k4_pm_a4h2_wr835.csdp1` |
| 8 | `A(26, 8, 8)` | `763 - 1066` (Brouwer live) | **`<= 1063`** | `-3` | `1063.867095389309` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_26_8_8_k4_pm_a4h2_wr1063.csdp1` |
| 9 | `A(27, 8, 7)` | `303 - 499` (`Cha`, Chang 2026) | **`<= 497`** | `-2` | `497.795409818522` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_27_8_7_k4_pm_a4h2_wr497.csdp1` |
| 10 | `A(28, 8, 8)` | `1057 - 1746` (Brouwer live) | **`<= 1695`** | `-51` | `1695.424630402592` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_28_8_8_k4_pm_a4h2_wr1695.csdp1` |
| 11 | `A(23, 10, 10)` | `56 - 116` (`Po`, Polak 2019) | **`<= 114`** | `-2` | `114.975239405944` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_23_10_10_k4_pm_a4h2_wr114.csdp1` |
| 12 | `A(24, 10, 9)` | `60 - 116` (`MEL`, Mounits-Etzion-Litsyn 2007) | **`<= 114`** | `-2` | `114.067308040286` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_24_10_9_k4_pm_a4h2_wr114.csdp1` |
| 13 | `A(25, 10, 9)` | `75 - 157` (`MEL`, Mounits-Etzion-Litsyn 2007) | **`<= 154`** | `-3` | `154.512959105198` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_25_10_9_k4_pm_a4h2_wr154.csdp1` |
| 14 | `A(26, 10, 9)` | `91 - 213` (`KKT`, Kang-Kim-Toan 2011) | **`<= 206`** | `-7` | `206.353900002493` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_26_10_9_k4_pm_a4h2_wr206.csdp1` |
| 15 | `A(27, 10, 9)` | `118 - 291` (`Po`, Polak 2019) | **`<= 279`** | `-12` | `279.651594450510` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_27_10_9_k4_pm_a4h2_wr279.csdp1` |
| 16 | `A(28, 10, 8)` | `85 - 168` (Brouwer live) | **`<= 161`** | `-7` | `161.754691331543` | `A_4 (h=3) + B_4+ + M_0 + DH` | `sdp/A_28_10_8_k4_pm_a4h3_wr161.csdp1` |
| 17 | `A(28, 10, 10)` | `225 - 785` (`MEL`, Mounits-Etzion-Litsyn 2007) | **`<= 781`** | `-4` | `floor(28*279/10) = 781` | `Johnson(A(27,10,9)<=279)` | `johnson/A_28_10_10_johnson_wr781.cjhn1` |
| 18 | `A(29, 10, 8)` | `94 - 203` (Brouwer live) | **`<= 197`** | `-6` | `197.323834674989` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_29_10_8_k4_pm_a4h2_wr197.csdp1` |
| 19 | `A(29, 10, 9)` | `161 - 523` (`Po`, Polak 2019) | **`<= 507`** | `-16` | `507.859308471629` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_29_10_9_k4_pm_a4h2_wr507.csdp1` |
| 20 | `A(30, 10, 7)` | `48 - 85` (Brouwer live) | **`<= 84`** | `-1` | `84.361379379959` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_30_10_7_k4_pm_a4h2_wr84.csdp1` |
| 21 | `A(30, 10, 8)` | `110 - 247` (Brouwer live) | **`<= 237`** | `-10` | `237.385513831370` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_30_10_8_k4_pm_a4h2_wr237.csdp1` |
| 22 | `A(30, 10, 9)` | `204 - 657` (`Po`, Polak 2019) | **`<= 632`** | `-25` | `632.482454243347` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_30_10_9_k4_pm_a4h2_wr632.csdp1` |
| 23 | `A(30, 10, 10)` | `420 - 1569` (Brouwer live) | **`<= 1521`** | `-48` | `floor(30*507/10) = 1521` | `Johnson(A(29,10,9)<=507)` | `johnson/A_30_10_10_johnson_wr1521.cjhn1` |
| 24 | `A(31, 10, 7)` | `54 - 109` (Brouwer live) | **`<= 98`** | `-11` | `98.088941303922` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_31_10_7_k4_pm_a4h2_wr98.csdp1` |
| 25 | `A(31, 10, 8)` | `124 - 322` (`Po`, Polak 2019) | **`<= 286`** | `-36` | `286.542955144921` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_31_10_8_k4_pm_a4h2_wr286.csdp1` |
| 26 | `A(31, 10, 9)` | `248 - 822` (`Po`, Polak 2019) | **`<= 782`** | `-40` | `782.539093636899` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_31_10_9_k4_pm_a4h2_wr782.csdp1` |
| 27 | `A(31, 10, 10)` | `527 - 2036` (Brouwer live) | **`<= 1959`** | `-77` | `floor(31*632/10) = 1959` | `Johnson(A(30,10,9)<=632)` | `johnson/A_31_10_10_johnson_wr1959.cjhn1` |
| 28 | `A(32, 10, 7)` | `64 - 124` (`Rod`, Rodriguez 2026) | **`<= 115`** | `-9` | `115.365809537702` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_32_10_7_k4_pm_a4h2_wr115.csdp1` |
| 29 | `A(32, 10, 8)` | `155 - 402` (`Po`, Polak 2019) | **`<= 346`** | `-56` | `346.556625519715` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_32_10_8_k4_pm_a4h2_wr346.csdp1` |
| 30 | `A(32, 10, 9)` | `310 - 1143` (Brouwer live) | **`<= 968`** | `-175` | `968.269979170627` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_32_10_9_k4_pm_a4h2_wr968.csdp1` |
| 31 | `A(32, 10, 10)` | `704 - 2630` (Brouwer live) | **`<= 2502`** | `-128` | `floor(32*782/10) = 2502` | `Johnson(A(31,10,9)<=782)` | `johnson/A_32_10_10_johnson_wr2502.cjhn1` |
| 32 | `A(33, 10, 7)` | `72 - 150` (Brouwer live) | **`<= 136`** | `-14` | `136.014151948925` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_33_10_7_k4_pm_a4h2_wr136.csdp1` |
| 33 | `A(33, 10, 8)` | `165 - 511` (Brouwer live) | **`<= 419`** | `-92` | `419.754014065991` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_33_10_8_k4_pm_a4h2_wr419.csdp1` |
| 34 | `A(34, 10, 8)` | `181 - 637` (Brouwer live) | **`<= 509`** | `-128` | `509.995317601654` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_34_10_8_k4_pm_a4h2_wr509.csdp1` |
| 35 | `A(35, 10, 8)` | `210 - 678` (Brouwer live) | **`<= 621`** | `-57` | `621.157981404567` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_35_10_8_k4_pm_a4h2_wr621.csdp1` |
| 36 | `A(36, 10, 8)` | `245 - 765` (Brouwer live) | **`<= 756`** | `-9` | `756.570611732783` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_36_10_8_k4_pm_a4h2_wr756.csdp1` |
| 37 | `A(38, 10, 8)` | `285 - 1053` (Brouwer live) | **`<= 1044`** | `-9` | `1044.195930838835` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_38_10_8_k4_pm_a4h2_wr1044.csdp1` |
| 38 | `A(25, 12, 10)` | `28 - 36` (`KT`, Kim & Toan 2013) | **`<= 30`** | `-6` | `30.673389572147` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_25_12_10_k4_pm_a4h2_wr30.csdp1` |
| 39 | `A(29, 12, 9)` | `42 - 59` (`Po`, Polak 2019) | **`<= 58`** | `-1` | `58.486007069865` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_29_12_9_k4_pm_a4h2_wr58.csdp1` |
| 40 | `A(29, 12, 10)` | `70 - 126` (`Po`, Polak 2019) | **`<= 123`** | `-3` | `123.606490635006` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_29_12_10_k4_pm_a4h2_wr123.csdp1` |
| 41 | `A(30, 12, 9)` | `45 - 74` (`Po`, Polak 2019) | **`<= 73`** | `-1` | `73.569200850382` | `A_4 (h=3) + B_4+ + M_0 + DH` | `sdp/A_30_12_9_k4_pm_a4h3_wr73.csdp1` |
| 42 | `A(30, 12, 10)` | `101 - 159` (`L`, Delsarte 1973 LP) | **`<= 156`** | `-3` | `156.156213751860` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_30_12_10_k4_pm_a4h2_wr156.csdp1` |
| 43 | `A(31, 12, 9)` | `50 - 94` (`Po`, Polak 2019) | **`<= 92`** | `-2` | `92.611156255756` | `A_4 (h=2) + B_4+ + M_0 + DH` | `sdp/A_31_12_9_k4_pm_a4h2_wr92.csdp1` |
| 44 | `A(32, 14, 11)` | `40 - 68` (`Po`, Polak 2019) | **`<= 65`** | `-3` | `65.676376417861` | `B_4+ + M_0 + DH` | `sdp/A_32_14_11_k4_pm_wr65.csdp1` |

---

## Downloading the 51 Binary `.csdp1` Certificates (GitHub Release `constant-weight-codes-44-v1`)

Because the 51 binary 212-bit Quad-Double `.csdp1` certificates total `32.01 GiB` uncompressed (`3.30 GiB` compressed with `zstd -3`), they are distributed as four SHA-256-pinned `.tar.zst` archives attached to GitHub Release **[`constant-weight-codes-44-v1`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/constant-weight-codes-44-v1)**:

| Archive | Contents | Compressed Size | SHA-256 |
|---|---|---:|---|
| [`cw44_sdp_part1_d6_d8_anchors.tar.zst`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/constant-weight-codes-44-v1/cw44_sdp_part1_d6_d8_anchors.tar.zst) | 21 `.csdp1` files ($d = 6, 8$ records + 12 soundness/match anchors) | `891 MiB` | `b61b35b3cf257083aeecc4ea8dafabb4cf0d8beacb03a0ffb68e006a33daee0b` |
| [`cw44_sdp_part2_d10_n23_29.tar.zst`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/constant-weight-codes-44-v1/cw44_sdp_part2_d10_n23_29.tar.zst) | 8 `.csdp1` files ($d = 10$, $n = 23\text{--}29$) | `994 MiB` | `08eb09d8905f215a0cb47923983690a2a2c4532d1c6d875d29ecbcfeab55cede` |
| [`cw44_sdp_part3_d10_n30_38.tar.zst`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/constant-weight-codes-44-v1/cw44_sdp_part3_d10_n30_38.tar.zst) | 15 `.csdp1` files ($d = 10$, $n = 30\text{--}38$) | `689 MiB` | `b4d1bbce6f320c649a32e816661ab97e1f29f9d2195e22f874dc188cc1842468` |
| [`cw44_sdp_part4_d12_d14.tar.zst`](https://github.com/calistra-labs/calistra-math-proofs/releases/download/constant-weight-codes-44-v1/cw44_sdp_part4_d12_d14.tar.zst) | 7 `.csdp1` files ($d = 12, 14$) | `798 MiB` | `4ed3fd994c9aa542a34f3937526a300173547a7d116b22d3812d152db405953d` |

Complete SHA-256 checksums for all 4 archives and all 51 extracted `sdp/*.csdp1` files are recorded in [`RELEASE_SHA256SUMS.txt`](RELEASE_SHA256SUMS.txt).

---

## Independent Zero-Trust Offline Verification

```sh
cd constant-weight-codes

# 1. Download all 4 archives from GitHub Release constant-weight-codes-44-v1
BASE="https://github.com/calistra-labs/calistra-math-proofs/releases/download/constant-weight-codes-44-v1"
for f in \
  cw44_sdp_part1_d6_d8_anchors.tar.zst \
  cw44_sdp_part2_d10_n23_29.tar.zst \
  cw44_sdp_part3_d10_n30_38.tar.zst \
  cw44_sdp_part4_d12_d14.tar.zst; do
  curl -fLO "$BASE/$f"
done

# 2. Verify archive SHA-256s and unpack into ./sdp/
grep '\.tar\.zst$' RELEASE_SHA256SUMS.txt | sha256sum -c -
for f in cw44_sdp_part*.tar.zst; do
  tar --zstd -xf "$f"
done

# 3. Compile classical_codes_c11_verifier.c and verify all 51 .csdp1 + 5 .cjhn1 certificates
sh verify_cw44.sh
```

### What `classical_codes_c11_verifier.c` Checks (Zero Trust)

1. **Independent From-Scratch Constraint Regeneration (`regen=EXACT`):** Rebuilds every Delsarte, Schrijver 3-point, Polak 4-point $B_4$/$B_4^+$, Dual-Hahn pair-moment, Gijswijt/Polak $A_4$ height-2 and height-3 ($M_{4,\emptyset}$ non-trivial $S_n$ tableaux-polynomial irreps), and GMS 2012 binary hyperoctahedral $B_n$ $M_{4,\emptyset}$ constraint matrix (`F0`, `F_tau`, `objW`) directly from `(n, d, w, a4_height)` in standalone 212-bit Quad-Double arithmetic, rejecting any discrepancy against stored matrices.
2. **Strict Outward-Rounded 212-bit QDI Cholesky PD Proof:** Certifies strict positive definiteness ($X_j \succ 0$) of every primal witness block via outward-rounded 212-bit Quad-Double Interval Cholesky (with exact power-of-two diagonal equilibration) and computes the outward-rounded dual upper bound directly from the regenerated constraint matrices, asserting $\lfloor U_{\mathrm{cert}} \rfloor \le U_{\mathrm{claimed}}$.
3. **Chained Johnson Cascade Proof (`verify-johnson`):** Recursively verifies each `johnson/*.cjhn1` file by checking exact integer arithmetic $\lfloor n \cdot U_{\mathrm{child}} / w \rfloor \le U_{\mathrm{parent}}$ and invoking full zero-trust `.csdp1` verification on the linked child certificate.
4. **Active Tamper Rejection (`--tamper-test`):**
   - **`.csdp1` (4/4 mutations rejected):** payload byte flip (FNV-1a64), negative $X_0(0,0)$ with re-signed hash (QDI Cholesky PD), forged `claimedIntBound - 1` with re-signed hash, and forged `F0`/`F_tau` constraint entry with re-signed hash (independent regeneration).
   - **`.cjhn1` (3/3 mutations rejected):** forged parent UB (`-1`), forged child weight (`w + 1`), and corrupted child `.csdp1` hash.

---

## Directory Contents

- `README.md` — This overview and 44-record table.
- `classical_codes_c11_verifier.c` — Standalone zero-dependency strict ISO C11 verifier (`A_4 h=2/3`, `B_4+`, `M_0`, Dual-Hahn, `B_n`, and chained Johnson cascade).
- `verify_cw44.sh` — One-command verification script for all 51 `sdp/*.csdp1` + 5 `johnson/*.cjhn1` certificates.
- `johnson/*.cjhn1` — All 5 chained Johnson cascade world-record certificates.
- `RELEASE_SHA256SUMS.txt` — SHA-256 manifest for all 4 `.tar.zst` Release archives and all 51 extracted `sdp/*.csdp1` files.
- `SHA256SUMS.txt` — SHA-256 manifest for all inline files in this directory.
- `EMAIL_TO_ANDRIES_BROUWER.txt` — Submission cover note for Prof. Andries E. Brouwer (`aeb@cwi.nl`).
- `verify_cw.c` & `certs/A_25_12_10_k4_wr35.csdp1` — Original Dec 8 preview certificate (`<= 35`, now sharpened to `<= 30`), retained unchanged for root `verify_all.sh` compatibility.
