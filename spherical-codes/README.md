# Spherical codes

**17 December 2026 at 12:05 UTC** · [Counts by dimension](credits-2026-12-17.tsv) · [Public table](https://spherical-codes.org/)

The table credited Chance Kremer on **9,448 of 16,634 rows** across dimensions 3–32. We counted each distinct dimension and cardinality pair once if the credit included his full name, including shared credits. This is a dated count of attributions. It is not a claim of optimality.

Recheck the current table with the same method. Counts may change. The SHA-256 of the HTML at the time of the count was `0e225f4d7645a729acc6833473faa30020b89bd87aa84d8642fa268ed2067eda`.

```sh
curl -fsSL https://spherical-codes.org/ |
  awk -F'"' '/<tr id="[0-9]+-[0-9]+"/{split($2, a, "-"); if (a[1]>=3 && a[1]<=32 && !seen[$2]++) {rows++; if (/Chance Kremer/) credit++}}
             END {print credit, rows}'
```

## Wave 8 archive · 11 December 2026

The **6,474** configurations below were compared with the December 11 table. All comparisons in the original archive refer to that snapshot.

- **Preprint PDF:** [`Spherical-Codes-6474-preprint.pdf`](Spherical-Codes-6474-preprint.pdf) ([LaTeX source](Spherical-Codes-6474-preprint.tex))
- **GitHub Release:** [`spherical-codes-6474-v3`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/spherical-codes-6474-v3) · **Zenodo Concept DOI:** [`10.5281/zenodo.25018944`](https://doi.org/10.5281/zenodo.25018944) *(v1.0.0: `10.5281/zenodo.25018945`, updated to v2.0.0 with Wave 8 and the preprint; note that some live rows on `spherical-codes.org` display a typographical DOI `10.5281/zenodo.19500559`)*

Zero-trust, 106-bit Double-Double Interval (`DDI`) certified strict improvements over live public records at [spherical-codes.org](https://spherical-codes.org) (maintained by Henry Cohn et al., fetched live **2026-12-11 UTC** — after existing Kremer `999` rows and Borisov `10,804` rows).

## Summary

- **6,474 / 6,474 brand-new certified strict spherical code world records** across **all 30 dimensions (`n = 3..32`)**, covering up to **`N = 1024` points** and **`147,755` active contact edges** (`n = 25, N = 981`).
- **100% strictly beating live non-Kremer rows on `spherical-codes.org` (2026-12-11 UTC):** Every single record satisfies `Δ = certified_upper - live_table_baseline <= -1.0e-11` (`>= 10×` the 12-decimal table rounding quantum), independently verified offline with zero failures by our hardened standalone strict ISO C11 verifier `spherical_code_c11_verifier.c` (`3/3` exact soundness controls + `6/6` active tamper rejections including opposite-sign divisor DDI division and sub-53-bit overlapping-interval max-reduction proofs).
- **Improvement magnitude tiers (all `6,474` records vs. live `spherical-codes.org` 2026-12-11):**

| Minimum Strict Improvement | Certified Records | Notes |
|---|---:|---|
| `|Δ| >= 1e-2` | **3** | Over `0.01` drop in max cosine (`n=13, N=395: -1.147e-02`; `n=13, N=394: -1.067e-02`; `n=13, N=393: -1.017e-02`) |
| `|Δ| >= 1e-3` | **154** | Major new basins & multi-point cascades across `n = 8..32` |
| `|Δ| >= 5e-4` | **386** | Deep structural basin shifts |
| `|Δ| >= 1e-4` | **1,437** | Large new packings (exported in `spherical_codes_1437_ge1e-4_csv.tar.gz`, `139 MiB`) |
| `|Δ| >= 1e-5` | **3,078** | Structural improvements |
| `|Δ| >= 1e-6` | **4,135** | Multi-digit structural improvements (exported in `spherical_codes_4135_ge1e-6_csv.tar.gz`, `446 MiB`) |
| `|Δ| >= 1e-7` | **4,593** | High-dimensional convergence & active-set improvements |
| `|Δ| >= 1e-9` | **5,022** | Strict multi-digit improvements well beyond table rounding |
| `|Δ| >= 1e-11` (Total) | **6,474** | **100% independently verified** by strict ISO C11 verifier (`0` failures) |

## Repository & Release Contents

- [`all_certified_ledger.tsv`](all_certified_ledger.tsv): Complete machine-readable ledger of all **6,474** Wave-8 verified records sorted by strict `Δ` vs. live `spherical-codes.org` (2026-12-11).
- [`c11_verification_receipt.txt`](c11_verification_receipt.txt): Complete verbatim output of `spherical_code_c11_verifier` across `3/3` soundness controls, `6/6` active tamper-rejection checks, and **all `6,474 / 6,474` `.csc1` certificates** (`VERDICT: PASS (0 failures)`).
- `certs/`: Includes the **top 20 Wave-8 flagship `.csc1` hex-float Double-Double certificates** (`|Δ| >= 3.24e-3`, led by `n=13, N=395/394/393`, `n=19, N=382/383/381/376/654`, `n=28, N=190/192..194`, `n=30, N=833`, `n=12, N=495/1007`) alongside prior archival inline certificates.
- **Full downloadable archives ([Release `spherical-codes-6474-v3`](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/spherical-codes-6474-v3), [`RELEASE_SHA256SUMS_wave8.txt`](RELEASE_SHA256SUMS_wave8.txt)):**
  - `spherical_codes_1437_ge1e-4_csv.tar.gz` (`139 MiB`) — all **1,437** codes with `|Δ| >= 1e-4` as plain `<n>/<N>.csv` matching `spherical-codes.org/coordinates/<n>/<N>`.
  - `spherical_codes_4135_ge1e-6_csv.tar.gz` (`446 MiB`) — all **4,135** codes with `|Δ| >= 1e-6` as plain `<n>/<N>.csv`.
  - `spherical_codes_6474_all_csv.tar.gz` (`602 MiB`) — all **6,474** certified codes (`|Δ| >= 1e-11`) as plain `<n>/<N>.csv`.
  - `spherical_codes_6474_csc1_n3_n16.tar.gz` (`449 MiB`) + `spherical_codes_6474_csc1_n17_n32.tar.gz` (`858 MiB`) — all **6,474** full 106-bit DD hex-float `.csc1` certificates.
  *(Prior archival releases `spherical-codes-3671-v2` and `spherical-codes-2062-v1` remain preserved unchanged.)*

## Top 20 Wave-8 Headline Improvements (vs. Live `spherical-codes.org`, 2026-12-11 UTC)

| Rank | $n$ | $N$ | Certified Upper Cosine | Live Table Baseline | Strict $\Delta$ | Active Edges | Certificate |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 13 | 395 | `0.41538052740214459` | `0.426853463886` | **`-1.147e-02`** | 631 | [`spherical_code_n13_N395.csc1`](certs/spherical_code_n13_N395.csc1) |
| 2 | 13 | 394 | `0.415380229268144` | `0.426048358687` | **`-1.067e-02`** | 2,125 | [`spherical_code_n13_N394.csc1`](certs/spherical_code_n13_N394.csc1) |
| 3 | 13 | 393 | `0.41537308284655228` | `0.425544824234` | **`-1.017e-02`** | 2 | [`spherical_code_n13_N393.csc1`](certs/spherical_code_n13_N393.csc1) |
| 4 | 19 | 382 | `0.26443267671987808` | `0.271675868009` | **`-7.243e-03`** | 11 | [`spherical_code_n19_N382.csc1`](certs/spherical_code_n19_N382.csc1) |
| 5 | 28 | 190 | `0.1359720526065733` | `0.142154389156` | **`-6.182e-03`** | 785 | [`spherical_code_n28_N190.csc1`](certs/spherical_code_n28_N190.csc1) |
| 6 | 19 | 383 | `0.26596037369777387` | `0.271868855316` | **`-5.908e-03`** | 4,790 | [`spherical_code_n19_N383.csc1`](certs/spherical_code_n19_N383.csc1) |
| 7 | 28 | 192 | `0.13660526955495128` | `0.142230254232` | **`-5.625e-03`** | 694 | [`spherical_code_n28_N192.csc1`](certs/spherical_code_n28_N192.csc1) |
| 8 | 28 | 193 | `0.13682094091822794` | `0.142338762524` | **`-5.518e-03`** | 1,470 | [`spherical_code_n28_N193.csc1`](certs/spherical_code_n28_N193.csc1) |
| 9 | 28 | 194 | `0.13695060480065954` | `0.142380115707` | **`-5.430e-03`** | 5 | [`spherical_code_n28_N194.csc1`](certs/spherical_code_n28_N194.csc1) |
| 10 | 30 | 833 | `0.24074003104830724` | `0.245908466359` | **`-5.168e-03`** | 196 | [`spherical_code_n30_N833.csc1`](certs/spherical_code_n30_N833.csc1) |
| 11 | 12 | 495 | `0.4663730542061324` | `0.471375592613` | **`-5.003e-03`** | 3,255 | [`spherical_code_n12_N495.csc1`](certs/spherical_code_n12_N495.csc1) |
| 12 | 19 | 381 | `0.26501535550952338` | `0.269391688229` | **`-4.376e-03`** | 690 | [`spherical_code_n19_N381.csc1`](certs/spherical_code_n19_N381.csc1) |
| 13 | 10 | 618 | `0.55932018100039693` | `0.563644807329` | **`-4.325e-03`** | 541 | [`spherical_code_n10_N618.csc1`](certs/spherical_code_n10_N618.csc1) |
| 14 | 17 | 130 | `0.19338867730409653` | `0.197510829950` | **`-4.122e-03`** | 1 | [`spherical_code_n17_N130.csc1`](certs/spherical_code_n17_N130.csc1) |
| 15 | 19 | 376 | `0.2649664191761042` | `0.268767296170` | **`-3.801e-03`** | 7 | [`spherical_code_n19_N376.csc1`](certs/spherical_code_n19_N376.csc1) |
| 16 | 19 | 654 | `0.30843943038137067` | `0.312240307040` | **`-3.801e-03`** | 742 | [`spherical_code_n19_N654.csc1`](certs/spherical_code_n19_N654.csc1) |
| 17 | 13 | 137 | `0.28692088030294838` | `0.290652401042` | **`-3.732e-03`** | 3,510 | [`spherical_code_n13_N137.csc1`](certs/spherical_code_n13_N137.csc1) |
| 18 | 8 | 286 | `0.57369243577214768` | `0.577194949313` | **`-3.503e-03`** | 165 | [`spherical_code_n8_N286.csc1`](certs/spherical_code_n8_N286.csc1) |
| 19 | 27 | 623 | `0.22998036320146087` | `0.233303465068` | **`-3.323e-03`** | 10,743 | [`spherical_code_n27_N623.csc1`](certs/spherical_code_n27_N623.csc1) |
| 20 | 12 | 1007 | `0.54363595976977186` | `0.546877480576` | **`-3.242e-03`** | 4,152 | [`spherical_code_n12_N1007.csc1`](certs/spherical_code_n12_N1007.csc1) |

## Independent Verification (Zero-Dependency Strict ISO C11)

```sh
cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off \
  spherical_code_c11_verifier.c -lm -o spherical-code-c11-verifier
./spherical-code-c11-verifier --soundness-test --tamper-test
./spherical-code-c11-verifier --require-beat certs/spherical_code_n13_N395.csc1
```

To verify all `6,474` Wave-8 certificates after downloading the two `.csc1` archives from Release `spherical-codes-6474-v3`:

```sh
sha256sum -c RELEASE_SHA256SUMS_wave8.txt
mkdir -p w8_csc1 && tar -xzf spherical_codes_6474_csc1_n3_n16.tar.gz -C w8_csc1 && tar -xzf spherical_codes_6474_csc1_n17_n32.tar.gz -C w8_csc1
ls w8_csc1/*.csc1 | xargs -n 16 -P "$(nproc)" ./spherical-code-c11-verifier --require-beat
```
