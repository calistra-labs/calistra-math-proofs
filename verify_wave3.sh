#!/bin/sh
# Standalone zero-dependency ISO C11 verification for Wave 3 additions:
#   - Wave 3 Kissing-Number Upper Bounds (3 dimensions: d = 28, 31, 38; verified on BOTH v2 + 6/6 tamper and v3 384-bit FixIv)
#   - SP3-CDS Exact Soundness Controls: E_8 (d = 8) and Leech (d = 24)
#   - Wave 3 SP3-CDS Sphere Packing Density Upper Bounds (4 dimensions: d = 10 [mr=2 multi-shell], 45, 47, 48; 6/6 tamper)
#
# Usage:
#   sh verify_wave3.sh            # Uses gcc (or cc / clang if CC=... is set)
#   CC=clang sh verify_wave3.sh
set -eu

ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
CC="${CC:-gcc}"
CFLAGS="-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/calistra_wave3_verify.XXXXXX")
trap 'rm -rf "$TMP"' EXIT INT TERM

echo "=== Compiling standalone ISO C11 verifiers with $CC ($CFLAGS) ==="
"$CC" $CFLAGS "$ROOT/kissing-upper-bounds/wave2/verify_bv3_v2.c" -lm -o "$TMP/verify_bv3_v2"
"$CC" $CFLAGS "$ROOT/kissing-upper-bounds/wave3/verify_bv3_v3.c" -lm -o "$TMP/verify_bv3_v3"
"$CC" $CFLAGS "$ROOT/sphere-packing-upper-bounds/verify_sp3_v2.c" -lm -o "$TMP/verify_sp3_v2"

echo ""
echo "=== [1/3] Wave 3 Kissing-Number Upper Bounds (d = 28, 31, 38; v2 6/6 tamper + v3 384-bit FixIv) ==="
for pair in "28:749409" "31:2211182" "38:26346940"; do
  D=${pair%%:*}; E=${pair##*:}
  "$TMP/verify_bv3_v2" "$ROOT/kissing-upper-bounds/wave3/certs/kissing_d${D}.cert.json" --expect-int "$E" --tamper-test
  "$TMP/verify_bv3_v3" "$ROOT/kissing-upper-bounds/wave3/certs/kissing_d${D}.cert.json" --expect-int "$E"
done

echo ""
echo "=== [2/3] SP3-CDS Exact Soundness Controls via verify_sp3_v2: E_8 (d=8) and Leech (d=24) ==="
"$TMP/verify_sp3_v2" "$ROOT/sphere-packing-upper-bounds/controls/sp3_d8_E8_control.cert.json" --tamper-test
"$TMP/verify_sp3_v2" "$ROOT/sphere-packing-upper-bounds/controls/sp3_d24_Leech_control.cert.json" --tamper-test

echo ""
echo "=== [3/3] Wave 3 SP3-CDS Sphere Packing Density Upper Bounds (d = 10 [mr=2], 45, 47, 48; 6/6 tamper) ==="
for D in 10 45 47 48; do
  "$TMP/verify_sp3_v2" "$ROOT/sphere-packing-upper-bounds/certs/sp3_d${D}.cert.json" --tamper-test
done

echo ""
echo "ALL 7 WAVE 3 WORLD-RECORD CERTIFICATES + 2 EXACT SOUNDNESS CONTROLS VERIFIED (6/6 TAMPER REJECTION, ZERO ERRORS)"
