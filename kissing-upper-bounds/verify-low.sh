#!/bin/sh
# Checks the packaged block, endpoint and order calculations only.
set -eu
export LC_ALL=C
cd "$(dirname "$0")/low-dimensions"
src=src/tools/math-discovery/packing
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
trap 'exit 1' HUP INT TERM
set -- -std=c11 -O2 -DCNC_D5_SIX_PAIRS_LIBRARY=1 \
  "$src/d5_three_components.c" "$src/d5_component3_certificate.c"
"${CC:-cc}" "$@" -lm -o "$tmp/components"
"${CC:-cc}" "$@" -DCNC_D5_QUARTET_ROWS=1 -DCNC_BV3_LDLT_ONLY=1 \
  "$src/verify_d5_arc.c" -lm -o "$tmp/arc"
"$tmp/arc" --blocks-43 \
  certs/d5-tvFmix-298450.arc certs/d5-tlProbe5-397150.arc \
  certs/d5-tjParityHigh-392040.arc certs/k252-45ed397d-9-5.arc \
  certs/d5-tvPair93-489300.arc certs/d5-tkParity9-495000.arc > "$tmp/blocks"
cmp results/blocks.txt "$tmp/blocks"
"$tmp/components" --quartic-567 > "$tmp/edges"
cmp results/edge-checks.txt "$tmp/edges"
"$tmp/components" --quartic-components > "$tmp/pairs"
cmp results/paired-lines.txt "$tmp/pairs"
"$tmp/components" --component-energy > "$tmp/energy"
rc=0
"$tmp/components" --refine-43 > "$tmp/orders" || rc=$?
test "$rc" = 3
grep '^LIVE43 ' "$tmp/orders" > "$tmp/survivors"
cmp results/survivors.txt "$tmp/survivors"
grep -E '^(SPLIT43|EQUALITY43|REFINE43|RESTRICT43|GEOMETRY43)' "$tmp/orders" > "$tmp/summary"
cmp results/order-summary.txt "$tmp/summary"
grep -q 'remain=34 full_replay=0' "$tmp/summary"
echo 'PASS restricted checks. 34 order profiles remain at 43 points. Dimensions 5, 6 and 7 remain open.'
