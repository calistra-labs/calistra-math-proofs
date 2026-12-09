#!/bin/sh
# Standalone zero-dependency ISO C11 verification for:
#   - Wave 2 Kissing-Number Upper Bounds (9 dimensions: d = 15, 27, 29, 30, 32..36)
#   - SP3-CDS Sphere Packing Density Upper Bounds (33 dimensions: d = 11..15, 17..23, 25..44, 46)
#   - Exact SP3-CDS Soundness Controls: E_8 (d = 8) and Leech (d = 24)
#
# Usage:
#   sh verify_wave2_and_sp3.sh            # Uses gcc (or cc / clang if CC=... is set)
#   CC=clang sh verify_wave2_and_sp3.sh
set -eu

ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
CC="${CC:-gcc}"
CFLAGS="-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/calistra_wave2_sp3_verify.XXXXXX")
trap 'rm -rf "$TMP"' EXIT INT TERM

echo "=== Compiling standalone ISO C11 verifiers with $CC ($CFLAGS) ==="
"$CC" $CFLAGS "$ROOT/kissing-upper-bounds/wave2/verify_bv3_v2.c" -lm -o "$TMP/verify_bv3_v2"
"$CC" $CFLAGS "$ROOT/sphere-packing-upper-bounds/verify_sp3.c" -lm -o "$TMP/verify_sp3"

echo ""
echo "=== [1/3] Wave 2 Kissing-Number Upper Bounds (9 dimensions, 6/6 tamper rejection) ==="
for pair in "15:4851" "27:519809" "29:1073065" "30:1535145" "32:3157062" "33:4488275" "34:6415039" "35:9129495" "36:12987549"; do
  D=${pair%%:*}; E=${pair##*:}
  "$TMP/verify_bv3_v2" "$ROOT/kissing-upper-bounds/wave2/certs/kissing_d${D}.cert.json" --expect-int "$E" --tamper-test
done

echo ""
echo "=== [2/3] SP3-CDS Exact Soundness Controls: E_8 (d=8) and Leech (d=24) ==="
"$TMP/verify_sp3" "$ROOT/sphere-packing-upper-bounds/controls/sp3_d8_E8_control.cert.json" --tamper-test
"$TMP/verify_sp3" "$ROOT/sphere-packing-upper-bounds/controls/sp3_d24_Leech_control.cert.json" --tamper-test

echo ""
echo "=== [3/3] SP3-CDS Sphere Packing Density Upper Bounds (33 dimensions, 6/6 tamper rejection) ==="
for D in 11 12 13 14 15 17 18 19 20 21 22 23 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 46; do
  "$TMP/verify_sp3" "$ROOT/sphere-packing-upper-bounds/certs/sp3_d${D}.cert.json" --tamper-test
done

echo ""
echo "ALL 42 WORLD-RECORD CERTIFICATES + 2 EXACT SOUNDNESS CONTROLS VERIFIED (6/6 TAMPER REJECTION, ZERO ERRORS)"
