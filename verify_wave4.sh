#!/bin/sh
# Standalone zero-dependency strict ISO C11 verification for Wave 4 Kissing-Number Upper Bounds:
#   10 dimensions strictly beating live cohn.mit.edu/kissing-numbers/ (2026-12-11 UTC):
#   d = 13 (<= 2,062), 16 (<= 7,312), 17 (<= 10,951), 18 (<= 16,369), 19 (<= 24,368),
#   37 (<= 18,346,983), 40 (<= 53,564,135), 41 (<= 76,092,464), 42 (<= 106,919,591),
#   43 (<= 153,703,238). Total reduction: -1,965,797 vs. live MIT table.
#
# Usage:
#   sh verify_wave4.sh            # Uses cc (or gcc / clang if CC=... is set)
#   CC=clang sh verify_wave4.sh
set -eu

ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
CC="${CC:-cc}"
CFLAGS="-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/calistra_wave4_verify.XXXXXX")
trap 'rm -rf "$TMP"' EXIT INT TERM

echo "=== Compiling standalone ISO C11 BV3 v3 verifier with $CC ($CFLAGS) ==="
"$CC" $CFLAGS "$ROOT/kissing-upper-bounds/wave3/verify_bv3_v3.c" -lm -o "$TMP/verify_bv3_v3"

echo ""
echo "=== Verifying all 10 Wave 4 Kissing-Number Upper-Bound Certificates ==="
for pair in \
  "13:2062" \
  "16:7312" \
  "17:10951" \
  "18:16369" \
  "19:24368" \
  "37:18346983" \
  "40:53564135" \
  "41:76092464" \
  "42:106919591" \
  "43:153703238"
do
  D=${pair%%:*}; E=${pair##*:}
  "$TMP/verify_bv3_v3" "$ROOT/kissing-upper-bounds/wave4/certs/kissing_d${D}.cert.json" --expect-int "$E"
done

echo ""
echo "ALL 10 WAVE 4 KISSING-NUMBER UPPER-BOUND CERTIFICATES VERIFIED (ZERO ERRORS)"
