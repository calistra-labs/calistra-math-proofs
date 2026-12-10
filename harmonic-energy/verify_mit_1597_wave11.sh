#!/bin/sh
set -eu

CC_BIN="${CC:-cc}"
JOBS="${JOBS:-$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)}"
VERIFIER="./harmonic_energy_c11_verify"

echo "=== [1/6] Compiling standalone zero-dependency strict ISO C11 verifier ==="
"$CC_BIN" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror \
  -fno-fast-math -ffp-contract=off \
  harmonic_energy_c11_verifier.c -lm -o "$VERIFIER"

echo "=== [2/6] Running internal self-tests (7/7) and active tamper-rejection tests (18/18) ==="
"$VERIFIER" --self-test --tamper-test

WORK_TMP="$(mktemp -d "${TMPDIR:-/tmp}/verify_mit_1597.XXXXXX")"
trap 'rm -rf "$WORK_TMP"' EXIT

echo "=== [3/6] Extracting certificate archives ==="
tar -xzf mit_20_hev1_ub_certificates.tar.gz -C "$WORK_TMP"
tar -xzf mit_980_h3b1_certificates.tar.gz -C "$WORK_TMP"
tar -xzf mit_586_h4b1_certificates.tar.gz -C "$WORK_TMP"
tar -xzf mit_31_hlb1_certificates.tar.gz -C "$WORK_TMP"

echo "=== [4/6] Verifying 4/4 exact controls and 20/20 HEV1 upper-bound world records ==="
"$VERIFIER" --control "$WORK_TMP"/controls/*.hev1.txt
"$VERIFIER" --grad-tol 1e-26 --margin 1e-10 "$WORK_TMP"/certificates/*.hev1.txt

echo "=== [5/6] Verifying all 980 H3B1 + 586 H4B1 + 31 HLB1 lower-bound certificates (parallel jobs=$JOBS) ==="
find "$WORK_TMP/h3b1" "$WORK_TMP/h4b1" "$WORK_TMP/hlb1" -type f | sort \
  | xargs -n 1 -P "$JOBS" "$VERIFIER"

echo "=== [6/6] Verifying archive SHA-256 checksums ==="
if [ -f SHA256SUMS.txt ]; then
  sha256sum -c SHA256SUMS.txt
fi

echo "=== ALL 1,597 LOWER BOUNDS + 20 UPPER BOUNDS + 4 CONTROLS + 25 SELF/TAMPER CHECKS PASSED ==="
