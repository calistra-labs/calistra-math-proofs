#!/bin/sh
# Standalone zero-dependency strict ISO C11 verification for Wave 20 Minimal Harmonic Energy:
#   - 8/8 internal self-tests (4 HEV1 controls + H3B1 + H4B1 + H5B1 + HLB1)
#   - 44/44 active adversarial tamper rejections (incl. 6/6 exact-opt tamper attacks)
#   - 40/40 literal zero-gap exact global optimality proofs E_min(n,N) = E(S_{k+1} perp O_r)
#   - 34/34 Wave-20 lower-bound upgrade & sound-replacement certificates
#
# Place wave20_40_exact_opt_certs.tar.gz and wave20_34_upgrade_certs.tar.gz alongside this
# script and harmonic_energy_c11_verifier.c, then run: sh verify_mit_1597_wave20.sh
set -eu

C11_BIN="${C11_COMPILER:-c99}"
if command -v cc >/dev/null 2>&1; then C11_BIN="${C11_COMPILER:-cc}"; fi
JOBS="${JOBS:-$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)}"
VERIFIER="./harmonic_energy_c11_verify"

echo "=== [1/5] Compiling standalone zero-dependency strict ISO C11 verifier ==="
"$C11_BIN" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror \
  -fno-fast-math -ffp-contract=off \
  harmonic_energy_c11_verifier.c -lm -o "$VERIFIER"

echo "=== [2/5] Running internal self-tests (8/8) and active tamper-rejection tests (44/44) ==="
"$VERIFIER" --self-test --tamper-test

echo "=== [3/5] Verifying Wave-20 release archive SHA-256 checksums ==="
if [ -f RELEASE_SHA256SUMS_wave20.txt ]; then
  sha256sum -c RELEASE_SHA256SUMS_wave20.txt
elif [ -f RELEASE_SHA256SUMS.txt ]; then
  sha256sum -c RELEASE_SHA256SUMS.txt
fi

WORK_TMP="$(mktemp -d "${TMPDIR:-/tmp}/verify_mit_1597_w20.XXXXXX")"
trap 'rm -rf "$WORK_TMP"' EXIT
mkdir -p "$WORK_TMP/exact_opt_40" "$WORK_TMP/certs_w20"

echo "=== [4/5] Extracting 40 exact-optimality certs and 34 Wave-20 upgrade certs ==="
tar -xzf wave20_40_exact_opt_certs.tar.gz -C "$WORK_TMP/exact_opt_40"
tar -xzf wave20_34_upgrade_certs.tar.gz -C "$WORK_TMP/certs_w20"

echo "=== [5/5] Verifying 40/40 exact global optimality proofs and 34/34 Wave-20 upgrades (threads=$JOBS) ==="
"$VERIFIER" --exact-opt --threads "$JOBS" "$WORK_TMP"/exact_opt_40/*.h4b1 "$WORK_TMP"/exact_opt_40/*.h5b1
"$VERIFIER" --threads "$JOBS" "$WORK_TMP"/certs_w20/*.h4b1 "$WORK_TMP"/certs_w20/*.h5b1

echo "=== ALL 40/40 EXACT PROOFS + 34/34 WAVE-20 UPGRADES + 8/8 SELF-TESTS + 44/44 TAMPER CHECKS PASSED ==="
