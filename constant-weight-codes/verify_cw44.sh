#!/bin/sh
# Standalone zero-dependency strict ISO C11 verification for all 44 certified
# Brouwer A(n,d,w) constant-weight binary code world records (51 .csdp1 + 5 .cjhn1).
set -eu

DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$DIR"

CFLAGS="-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off"

if command -v sha256sum >/dev/null 2>&1; then
  SHA_CMD="sha256sum -c"
elif command -v shasum >/dev/null 2>&1; then
  SHA_CMD="shasum -a 256 -c"
else
  echo "ERROR: neither sha256sum nor shasum found in PATH" >&2
  exit 1
fi

echo "=== [1/5] Checking inline SHA256SUMS.txt ==="
$SHA_CMD SHA256SUMS.txt

if [ ! -d sdp ] || [ "$(ls -1 sdp/*.csdp1 2>/dev/null | wc -l | tr -d ' ')" -lt 51 ]; then
  echo "" >&2
  echo "ERROR: Expected 51 extracted sdp/*.csdp1 files in $DIR/sdp/." >&2
  echo "Download and unpack the 4 .tar.zst archives from GitHub Release constant-weight-codes-44-v1:" >&2
  echo "  https://github.com/calistra-labs/calistra-math-proofs/releases/tag/constant-weight-codes-44-v1" >&2
  echo "Then run:" >&2
  echo "  for f in cw44_sdp_part*.tar.zst; do tar --zstd -xf \"\$f\"; done" >&2
  exit 1
fi

echo "=== [2/5] Checking SHA-256 of all 51 extracted sdp/*.csdp1 certificates ==="
grep '  sdp/' RELEASE_SHA256SUMS.txt | $SHA_CMD -

echo "=== [3/5] Compiling classical_codes_c11_verifier.c under strict ISO C11 ==="
VERIFIER=""
BUILT_ANY=0
if command -v gcc >/dev/null 2>&1; then
  echo "  Building with gcc $CFLAGS"
  gcc $CFLAGS classical_codes_c11_verifier.c -o ./classical_codes_c11_verifier_gcc -lm
  VERIFIER="./classical_codes_c11_verifier_gcc"
  BUILT_ANY=1
fi
if command -v clang >/dev/null 2>&1; then
  echo "  Building with clang $CFLAGS"
  clang $CFLAGS classical_codes_c11_verifier.c -o ./classical_codes_c11_verifier_clang -lm
  if [ -z "$VERIFIER" ]; then
    VERIFIER="./classical_codes_c11_verifier_clang"
  fi
  BUILT_ANY=1
fi
if [ "$BUILT_ANY" -eq 0 ]; then
  echo "  Building with cc $CFLAGS"
  cc $CFLAGS classical_codes_c11_verifier.c -o ./classical_codes_c11_verifier_cc -lm
  VERIFIER="./classical_codes_c11_verifier_cc"
fi

echo "=== [4/5] Verifying all 51 .csdp1 certificates (regen=EXACT + QDI Cholesky + 4/4 tamper) ==="
COUNT_SDP=0
for f in sdp/*.csdp1; do
  COUNT_SDP=$((COUNT_SDP + 1))
  echo "[$COUNT_SDP/51] $f"
  "$VERIFIER" verify-csdp1 "$f" --tamper-test
done
if [ "$COUNT_SDP" -ne 51 ]; then
  echo "ERROR: Verified $COUNT_SDP .csdp1 files, expected 51" >&2
  exit 1
fi

echo "=== [5/5] Verifying all 5 chained Johnson .cjhn1 certificates (3/3 tamper) ==="
COUNT_J=0
for f in johnson/*.cjhn1; do
  COUNT_J=$((COUNT_J + 1))
  echo "[$COUNT_J/5] $f"
  "$VERIFIER" verify-johnson "$f" --tamper-test
done
if [ "$COUNT_J" -ne 5 ]; then
  echo "ERROR: Verified $COUNT_J .cjhn1 files, expected 5" >&2
  exit 1
fi

if [ -x ./classical_codes_c11_verifier_gcc ] && [ -x ./classical_codes_c11_verifier_clang ]; then
  echo "=== Cross-compiler spot check with clang (A(30,12,10)<=156 + Johnson A(32,10,10)<=2502) ==="
  ./classical_codes_c11_verifier_clang verify-csdp1 sdp/A_30_12_10_k4_pm_a4h2_wr156.csdp1 --tamper-test
  ./classical_codes_c11_verifier_clang verify-johnson johnson/A_32_10_10_johnson_wr2502.cjhn1 --tamper-test
fi

rm -f ./classical_codes_c11_verifier_gcc ./classical_codes_c11_verifier_clang ./classical_codes_c11_verifier_cc
echo ""
echo "ALL 51 .csdp1 (39 WR + 12 anchors) AND ALL 5 .cjhn1 JOHNSON CERTIFICATES PASSED INDEPENDENT C11 VERIFICATION!"
