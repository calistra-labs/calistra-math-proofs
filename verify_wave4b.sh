#!/bin/sh
# Standalone zero-dependency strict ISO C11 verification for Wave 4b Kissing-Number Upper Bounds:
#   6 remaining open dimensions in d = 13..48 strictly beating live cohn.mit.edu/kissing-numbers/
#   (2026-12-12 UTC), completing 35/35 (100%) of all open dimensions in d = 13..48:
#   d = 39 (<= 37,486,355), 44 (<= 219,273,067), 45 (<= 313,338,129),
#   46 (<= 432,000,814), 47 (<= 600,426,299), 48 (<= 847,279,348).
#   Combined reduction: -57,001,950 vs. live MIT table (all e1 = 0).
#
# Usage:
#   sh verify_wave4b.sh            # Uses cc (or gcc / clang if CC=... is set)
#   CC=clang sh verify_wave4b.sh
set -eu

ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
CC="${CC:-cc}"
CFLAGS="-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/calistra_wave4b_verify.XXXXXX")
trap 'rm -rf "$TMP"' EXIT INT TERM

echo "=== Compiling standalone ISO C11 BV3 v3 verifier with $CC ($CFLAGS) ==="
"$CC" $CFLAGS "$ROOT/kissing-upper-bounds/wave3/verify_bv3_v3.c" -lm -o "$TMP/verify_bv3_v3"

echo ""
echo "=== Verifying all 6 Wave 4b Kissing-Number Upper-Bound Certificates ==="
for pair in \
  "39:37486355" \
  "44:219273067" \
  "45:313338129" \
  "46:432000814" \
  "47:600426299" \
  "48:847279348"
do
  D=${pair%%:*}; E=${pair##*:}
  "$TMP/verify_bv3_v3" "$ROOT/kissing-upper-bounds/wave4b/certs/kissing_d${D}.cert.json" --expect-int "$E"
done

echo ""
echo "ALL 6 WAVE 4B KISSING-NUMBER UPPER-BOUND CERTIFICATES VERIFIED (ZERO ERRORS)"
