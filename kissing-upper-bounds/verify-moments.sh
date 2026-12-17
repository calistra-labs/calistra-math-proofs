#!/bin/sh
# Run from any directory with a C11 compiler. No solver or network required.
set -eu
export LC_ALL=C
cd "$(dirname "$0")/.."
src=kissing-upper-bounds/low-dimensions/src/tools/math-discovery/packing
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
trap 'exit 1' HUP INT TERM
"${CC:-cc}" -std=c11 -O2 -ffp-contract=off "$src/bv3_c11_verifier.c" -lm -o "$tmp/check"
rows=kissing-upper-bounds/december-17
awk -F '\t' 'NR == FNR { if (FNR > 1 && $1 >= 13) ub[$1]=$6; next }
  FNR > 1 { if (NF != 7 || !($1 in ub) || ub[$1] != $2 || seen[$1]++) exit 1; n++ }
  END { if (n != 35) exit 1 }' "$rows/bounds.tsv" "$rows/parameters.tsv"
n=0
while read -r d upper floor probe t1 t3 cert; do
  if [ "$d" = dimension ]; then continue; fi
  set -- --cert "$cert" --triple-floor "$floor" 0 --moment-probe "$probe"
  if [ "$t1" != 0 ] || [ "$t3" != 0 ]; then
    set -- "$@" --tilt 1 "$t1" --tilt 3 "$t3"
  fi
  "$tmp/check" "$@" --expect-int "$upper" >"$tmp/yes" 2>&1 || { cat "$tmp/yes"; exit 1; }
  grep -q "C11_INDEPENDENT_CHECK PASS .* dim=$d " "$tmp/yes"
  grep -Fq "tau($d) <= $upper " "$tmp/yes"
  bad=$((upper - 1))
  rc=0
  "$tmp/check" "$@" --expect-int "$bad" >"$tmp/no" 2>&1 || rc=$?
  test "$rc" = 1
  grep -Fq "stage=expect_int derived=$upper expect<=$bad " "$tmp/no"
  printf 'd=%s upper=%s verified, upper=%s rejected\n' "$d" "$upper" "$bad"
  n=$((n + 1))
done < "$rows/parameters.tsv"
test "$n" = 35
echo 'PASS 35 three-point bounds and 35 rejection controls'
