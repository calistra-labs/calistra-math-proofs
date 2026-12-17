# Constructive kissing-number lower bounds

**[17 December 2026 · 13 larger configurations](december-17/)** · [Upper and lower bounds by dimension](../kissing-upper-bounds/)

## CKLB1 archive · 10 December 2026

The four original CKLB1 inputs below remain available for replay. Their comparison values belong to this historical release. For the newer constructions in dimensions 35, 43 and 45 see the December 17 directory.

This directory contains self-contained, independently verified kissing-number lower-bound configurations in Euclidean dimensions **29, 35, 43, and 45**, strictly exceeding the live MIT kissing-numbers table (https://cohn.mit.edu/kissing-numbers/, re-fetched live on **2026-12-10 UTC**) by **+676 total new kissing points** (`+26` in `d=29`, `+1` in `d=35`, `+2` in `d=43`, and **`+647`** in `d=45`).

These are constructive lower bounds (`tau(d) >= N`), not optimality claims.

## Original comparisons

| Dimension | Previous Live MIT Lower Bound (2026-12-10 UTC) | Certified Calistra Lower Bound | Delta | CKLB1 Mode | C11 Verify Time | Vault Record ID | Witness |
| ---: | ---: | ---: | ---: | --- | ---: | --- | --- |
| **29** | 232,272 | **232,298** | **+26** | `LEECH_INT128_FULL` | 6.69 s | `comb-kissing_lb_d29-103a6bab22f7` | `certs/klb_d29_232298.cklb1.txt` |
| **35** | 415,373 | **415,374** | **+1** | `AFFINE_INT_ERS` | 975.69 ms | `comb-kissing_lb_d35-ef3b149ec0df` | `certs/klb_d35_415374.cklb1.txt` |
| **43** | 2,921,074 | **2,921,076** | **+2** | `P48P_AFFINE_D43` | 388.32 ms | `comb-kissing_lb_d43-e982ad9df653` | `certs/klb_d43_2921076.cklb1.txt` |
| **45** | 7,655,249 | **7,655,896** | **+647** | `P48M_D4_HEADS` | 183.11 ms | `comb-kissing_lb_d45-626c99893e0c` | `certs/klb_d45_7655896.cklb1.txt` |

*(Prior `d=45` `P_48n` record `certs/klb_d45_7655602.cklb1.txt` [`+353`, `P48N_D4_HEADS`, `comb-kissing_lb_d45-35e5274201c5`] is retained for historical provenance and also re-verified at `21/21` tamper rejections in `129.27 ms`.)*

## Construction Summaries

### 1. Dimension 29: `232,298` (`+26` over MIT `232,272`)
- **Mode:** `LEECH_INT128_FULL` — every point has exact integer coordinates in `Z^29` with `||x||^2 = 128` and pairwise inner product `<x, y> <= 64`.
- **Method (`cnc-leech-universal-sat`):** Built from Alexey Kravatskiy's MIT-licensed `232,272` base (`alexlegeartis/KissingNumbers`) via 3 waves of exact sparse-tail all-shell Leech `Lambda_24` candidate generation coupled with `Calistra::SAT` Max-Gain packing (`delEq=4, delTl=29, add=59`; final `eq=164,358`, `tail=67,940`).
- **Verification:** The C11 verifier independently parses all `164,358` equatorial Leech points and `67,940` tail points, confirms exact `||x||^2 = 128`, uniqueness, and `<x, y> <= 64` across all `13,474,370,350` cross and intra-layer pairs in exact integer arithmetic.

### 2. Dimension 35: `415,374` (`+1` over MIT `415,373`, antipodal)
- **Mode:** `AFFINE_INT_ERS` — exact integer coordinates normalized to `S^34`, checked with exact 128-bit/256-bit arithmetic (`x_i . x_j <= 0` or `4 (x_i . x_j)^2 <= ||x_i||^2 ||x_j||^2`).
- **Method (`cnc-affine-split`):** Built from Philip Carder's MIT-licensed `415,368` base (Zenodo DOI `10.5281/zenodo.24707886`). Retires 2 of 3 norm-51 head quartets (`-8`) and packs 7 antipodal 1-for-2 dense splits (`-14 + 28 = +14`, 6 using primitive norm-41 `(+-2, +-2, +-1^33)` partners) across free axes `0` and `18` with zero deleted stars (`326/326`), zero deleted roots (`2,102/2,102`), and `130` octad parity flips.

### 3. Dimension 43: `2,921,076` (`+2` over MIT `2,921,074`)
- **Mode:** `P48P_AFFINE_D43` — exact 256-bit unsigned integer verification over the extremal `P_48p` affine section.
- **Method (`cnc-d4143-break`):** Built from Alexey Kravatskiy's MIT-licensed `dim41-43-affine-sections` (`alexlegeartis/KissingNumbers`). Applies an exact 256-bit mod-18 zero-enumeration head-nudge moving `7` full affine families and `40` tiny-head groups while preserving exact family cutoff dominance, unlocking `6` pure heads (`119` full families summing to `2,917,905`, `3,165` tiny-head points across `210` groups, `6` pure heads, `maxCos = 0.49911950 < 0.50`).
- **Verification:** Independently verifies exact 256-bit cutoff dominance for all `119` families, all `5,007,030` `(tiny, tiny)` pairs, and all pure-head separation inequalities.

### 4. Dimension 45: `7,655,896` (`+647` over MIT `7,655,249`, `+294` over prior `7,655,602` `P_48n` record)
- **Mode:** `P48M_D4_HEADS` — exact 128-bit/256-bit unsigned integer verification over Gabriele Nebe's extremal 48D lattice `P_48m` (2014) `sqrt(3) * D_4` section.
- **Method (`cnc-p48-d4-hunt` / `P48SectionMipFrontier.h`):** Built from first principles by decomposing `P_48m` over `M_40 = (sqrt(3) * E_8)^perp` across all `Aut(P_48m)` orbits (`|Aut| = 1,200`) and sweeping `144` exact 1,656-point two-anchor slices (`564,852` ordered orthogonal `D_4` completions), discovering a `P_48m` `sqrt(3) * D_4` embedding with calibration counts `calib = [0, 20, 20, 148]` whose 53-family base alone reaches `7,655,573` (`+324` over live MIT `7,655,249`). Combining this `P_48m` section with south-pole unlocking (`poles = (0, 1)`, `56` families at scale `S = 24`) adds `+323` more spheres to reach **`7,655,896`** (`+647` over live MIT).
- **Verification:** Independently checks exact Gram symmetry, even diagonal `>= 6`, exact integer unimodularity `G * GINV == I_48`, rigorous zero-`-lm` `LDL^T` positive-definiteness (`det(G) == +1`), `N * G * N^T == K`, `K * adj == 324 * I_4`, verifies all `1,656` unique `Z^48` section points (`x^T G x == 6`, independent recount `calib = [0, 20, 20, 148]`), performs full `11^4` enumeration of the `324`-class `sqrt(3) * D_4` discriminant table, and verifies all `1,540` cross-family exact multi-limb integer inequalities and polar bounds.

## Independent Verification (Zero-Dependency ISO C11)

`kissing_lb_c11_verify.c` is a standalone, zero-dependency strict ISO C11 checker requiring **no external libraries** (not even `-lm`) and **no `__int128`**. It runs `5/5` soundness controls (`D4`, `E8`, `D4_DDI106`, `Leech24`, `hex_f64`) and `21/21` adversarial tamper rejection tests (`T1..T21`, covering every mode including `P48M_D4_HEADS` unimodularity/SPD checks and 256-bit `E = 1.2e13` overflow guards).

Compile and run with any conforming ISO C11 compiler (`$CC` or `cnc-cc`):

```sh
"$CC" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror kissing_lb_c11_verify.c -o kissing-lb-c11-verifier
for w in \
  certs/klb_d29_232298.cklb1.txt \
  certs/klb_d35_415374.cklb1.txt \
  certs/klb_d43_2921076.cklb1.txt \
  certs/klb_d45_7655896.cklb1.txt
do
  ./kissing-lb-c11-verifier --soundness-test --tamper-test --require-beat-mit "$w"
done
```

Expected output (all four reigning records):

```text
VERIFY d=29 status=VERIFIED total=232298 mit_lb=232272 delta=+26 beats_mit=1 detail="OK leech_int128_full eq=164358 tail=67940 exhaustive_pairs=13474370350"
VERIFY d=35 status=VERIFIED total=415374 mit_lb=415373 delta=+1 beats_mit=1 detail="OK affine_int dense=131072(-14=131058) octads=2202(281856) sparse=2432 addInt=28"
VERIFY d=43 status=VERIFIED total=2921076 mit_lb=2921074 delta=+2 beats_mit=1 detail="OK p48p_affine_d43 fams=119(sum=2917905) tiny=3165(grps=210) pure=6 tiny_pairs=5007030"
VERIFY d=45 status=VERIFIED total=7655896 mit_lb=7655249 delta=+647 beats_mit=1 detail="OK p48m_d4_heads fams=56 poles=(0,1) calib=[0,20,20,148] S=24 cross_checks=1540"
```

## Attribution & License

- Constructions build on classical lattices by Leech, Conway-Sloane, Cheng-Sloane, Edel-Rains-Sloane, and Gabriele Nebe (`P_48m` 2014 / `P_48n` 1998), together with **MIT-licensed** universal affine population tables and bases from **Alexey Kravatskiy**'s `alexlegeartis/KissingNumbers` repository (MIT License) and **Philip Carder**'s MIT-licensed 35D `415,368`-point base certificate (Zenodo DOI `10.5281/zenodo.24707886`).
- Live lower-bound baselines cataloged in Henry Cohn's MIT Kissing Numbers table (https://cohn.mit.edu/kissing-numbers/, re-fetched live `2026-12-10 UTC`).
