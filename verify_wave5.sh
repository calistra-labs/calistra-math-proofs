#!/bin/sh
# Standalone zero-dependency strict ISO C11 verification for Wave 5 Kissing-Number Upper Bounds:
#   6 low-dimensional whole-domain 4-point Lasserre Level-2 + Exact 2-Pole SOS proofs (.cl2c)
#   strictly beating live cohn.mit.edu/kissing-numbers/ (2026-12-12 UTC):
#     d =  6 (<=    75, MIT    76, -1)
#     d =  7 (<=   130, MIT   132, -2)
#     d =  9 (<=   361, MIT   363, -2)
#     d = 10 (<=   550, MIT   552, -2)
#     d = 11 (<=   866, MIT   867, -1)
#     d = 12 (<= 1,352, MIT 1,354, -2)
#
# Usage:
#   sh verify_wave5.sh                  # Auto-detects CPU threads, uses cc (or CC=clang/gcc)
#   THREADS=16 sh verify_wave5.sh       # Override thread count
#   CC=clang sh verify_wave5.sh
set -eu

ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
WAVE5="$ROOT/kissing-upper-bounds/wave5"
CERT_DIR="$WAVE5/certs"
RELEASE_URL="https://github.com/calistra-labs/calistra-math-proofs/releases/download/kissing-wave5-l2sos-v1"
CC="${CC:-cc}"
CFLAGS="-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off"
THREADS="${THREADS:-$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)}"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/calistra_wave5_verify.XXXXXX")
trap 'rm -rf "$TMP"' EXIT INT TERM

echo "=== Compiling standalone strict ISO C11 L2-SOS verifier with $CC ($CFLAGS) ==="
if ! "$CC" $CFLAGS "$WAVE5/verify_l2sos_c11.c" -lm -o "$TMP/verify_l2sos_c11" 2>"$TMP/cc.err"; then
  if "$CC" $CFLAGS "$WAVE5/verify_l2sos_c11.c" -lm -lpthread -o "$TMP/verify_l2sos_c11"; then
    echo "(linked with -lpthread for C11 <threads.h> on glibc < 2.34)"
  else
    cat "$TMP/cc.err" >&2
    exit 1
  fi
fi

echo ""
echo "=== Running 7-Check Built-In Mathematical Soundness Test ==="
"$TMP/verify_l2sos_c11" --soundness-test --threads "$THREADS"

mkdir -p "$CERT_DIR"
for D in 6 7 9 10 11 12; do
  F="$CERT_DIR/kissing_d${D}.cl2c"
  if [ ! -f "$F" ]; then
    echo "Downloading kissing_d${D}.cl2c from GitHub Release kissing-wave5-l2sos-v1..."
    if command -v curl >/dev/null 2>&1; then
      curl -fSL -o "$F.tmp" "$RELEASE_URL/kissing_d${D}.cl2c" && mv "$F.tmp" "$F"
    elif command -v wget >/dev/null 2>&1; then
      wget -q -O "$F.tmp" "$RELEASE_URL/kissing_d${D}.cl2c" && mv "$F.tmp" "$F"
    else
      echo "ERROR: $F missing and neither curl nor wget is available" >&2
      exit 1
    fi
  fi
done

echo ""
echo "=== Verifying SHA-256 Digests ==="
(
  cd "$WAVE5"
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum -c SHA256SUMS.txt
  elif command -v shasum >/dev/null 2>&1; then
    shasum -a 256 -c SHA256SUMS.txt
  else
    echo "WARNING: sha256sum/shasum not found; relying on verifier built-in FIPS 180-4 SHA-256 check" >&2
  fi
)

echo ""
echo "=== Verifying All 6 Wave 5 Whole-Domain 4-Point L2-SOS Certificates (threads=$THREADS) ==="
for pair in \
  "6:75" \
  "7:130" \
  "9:361" \
  "10:550" \
  "11:866" \
  "12:1352"
do
  D=${pair%%:*}; E=${pair##*:}
  "$TMP/verify_l2sos_c11" "$CERT_DIR/kissing_d${D}.cl2c" --expect-int "$E" --threads "$THREADS"
done

echo ""
echo "=== Running 12-Attack Adversarial Tamper & Negative Control Suite ==="
"$TMP/verify_l2sos_c11" --tamper-test "$CERT_DIR/kissing_d6.cl2c" --threads "$THREADS"

echo ""
echo "ALL 6 WAVE 5 WHOLE-DOMAIN L2-SOS CERTIFICATES + SOUNDNESS + TAMPER TESTS VERIFIED (ZERO ERRORS)"
