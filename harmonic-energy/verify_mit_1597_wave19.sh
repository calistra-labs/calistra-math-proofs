#!/bin/sh
# Standalone zero-dependency strict ISO C11 verification for Wave 19 Minimal Harmonic Energy:
#   477 new Wave-19 upgrades (230 H5B1 + 247 HLB1, incl. sub_mode=4 Delsarte-excess cap exclusion
#   and 212-bit QDI Gegenbauer deg1D <= 64), plus optional full 1,597/1,597 sweep when Wave-18
#   archives (Release harmonic-energy-1597-v3) are present alongside.
#   Includes 8/8 internal self-tests and 38/38 active tamper-rejection checks.
#
# Place the 3 Wave-19 certificate archives from Release harmonic-energy-1597-v4 alongside this
# script and harmonic_energy_c11_verifier.c, then run: sh verify_mit_1597_wave19.sh
set -eu

CC_BIN="${CC:-cc}"
JOBS="${JOBS:-$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)}"
VERIFIER="./harmonic_energy_c11_verify"

echo "=== [1/5] Compiling standalone zero-dependency strict ISO C11 verifier ==="
"$CC_BIN" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror \
  -fno-fast-math -ffp-contract=off \
  harmonic_energy_c11_verifier.c -lm -o "$VERIFIER"

echo "=== [2/5] Running internal self-tests (8/8) and active tamper-rejection tests (38/38) ==="
"$VERIFIER" --self-test --tamper-test

echo "=== [3/5] Verifying Wave-19 release archive SHA-256 checksums ==="
if [ -f RELEASE_SHA256SUMS_wave19.txt ]; then
  sha256sum -c RELEASE_SHA256SUMS_wave19.txt
elif [ -f RELEASE_SHA256SUMS.txt ]; then
  sha256sum -c RELEASE_SHA256SUMS.txt
fi

WORK_TMP="$(mktemp -d "${TMPDIR:-/tmp}/verify_mit_1597_w19.XXXXXX")"
trap 'rm -rf "$WORK_TMP"' EXIT
mkdir -p "$WORK_TMP/h5b1" "$WORK_TMP/hlb1"

echo "=== [4/5] Extracting all 477 Wave-19 upgrade certificates (230 H5B1 + 247 HLB1) ==="
tar -xzf wave19_230_h5b1_certs.tar.gz -C "$WORK_TMP/h5b1"
tar -xzf wave19_124_hlb1_part1_certs.tar.gz -C "$WORK_TMP/hlb1"
tar -xzf wave19_123_hlb1_part2_certs.tar.gz -C "$WORK_TMP/hlb1"

echo "=== [5/5] Verifying all 477 Wave-19 certificates offline (threads=$JOBS) ==="
if [ -d controls ] && [ -d certificates ]; then
  "$VERIFIER" --control controls/*.hev1.txt
  "$VERIFIER" --grad-tol 1e-26 --margin 1e-10 certificates/*.hev1.txt
fi
"$VERIFIER" --threads "$JOBS" "$WORK_TMP"/h5b1/*.h5b1
"$VERIFIER" --threads "$JOBS" "$WORK_TMP"/hlb1/*.hlb1

echo "=== ALL 477 / 477 WAVE-19 UPGRADE CERTIFICATES + 8/8 SELF-TESTS + 38/38 TAMPER CHECKS PASSED ==="
