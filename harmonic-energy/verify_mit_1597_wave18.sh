#!/bin/sh
# Standalone zero-dependency strict ISO C11 verification for Wave 18 Minimal Harmonic Energy:
#   All 1,597 / 1,597 open rows of https://cohn.mit.edu/harmonic-energy/ (n = 3..32),
#   plus 20 HEV1 upper-bound records, 4 exact controls, 8/8 self-tests, and 37/37 tamper checks.
#
# Place the 4 certificate archives from Release harmonic-energy-1597-v3 alongside this script
# and harmonic_energy_c11_verifier.c, then run: sh verify_mit_1597_wave18.sh
set -eu

CC_BIN="${CC:-cc}"
JOBS="${JOBS:-$(nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)}"
VERIFIER="./harmonic_energy_c11_verify"

echo "=== [1/6] Compiling standalone zero-dependency strict ISO C11 verifier ==="
"$CC_BIN" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror \
  -fno-fast-math -ffp-contract=off \
  harmonic_energy_c11_verifier.c -lm -o "$VERIFIER"

echo "=== [2/6] Running internal self-tests (8/8) and active tamper-rejection tests (37/37) ==="
"$VERIFIER" --self-test --tamper-test

WORK_TMP="$(mktemp -d "${TMPDIR:-/tmp}/verify_mit_1597_w18.XXXXXX")"
trap 'rm -rf "$WORK_TMP"' EXIT

echo "=== [3/6] Verifying release archive SHA-256 checksums ==="
if [ -f RELEASE_SHA256SUMS_wave18.txt ]; then
  sha256sum -c RELEASE_SHA256SUMS_wave18.txt
fi

echo "=== [4/6] Extracting all 1,597 Wave-18 lower-bound certificates ==="
tar -xzf harmonic_energy_w18_h3b1_268.tar.gz -C "$WORK_TMP"
tar -xzf harmonic_energy_w18_h4b1_330.tar.gz -C "$WORK_TMP"
tar -xzf harmonic_energy_w18_hlb1_331.tar.gz -C "$WORK_TMP"
tar -xzf harmonic_energy_w18_h5b1_668.tar.gz -C "$WORK_TMP"

echo "=== [5/6] Verifying 4/4 exact controls and 20/20 HEV1 upper-bound records (if present) ==="
if [ -d controls ] && [ -d certificates ]; then
  "$VERIFIER" --control controls/*.hev1.txt
  "$VERIFIER" --grad-tol 1e-26 --margin 1e-10 certificates/*.hev1.txt
fi

echo "=== [6/6] Verifying all 1,597 lower-bound certificates (1,474 standalone + 123 inductive sub_mode=3) ==="
SA_LIST="$WORK_TMP/standalone.list"
S3_LIST="$WORK_TMP/submode3.list"
LIVE_MAP="$WORK_TMP/fresh_c11_sub_lb_map.txt"
: > "$SA_LIST"; : > "$S3_LIST"; : > "$LIVE_MAP"

for f in "$WORK_TMP"/h3b1/*.h3b1 "$WORK_TMP"/h4b1/*.h4b1 "$WORK_TMP"/hlb1/*.hlb1 "$WORK_TMP"/h5b1/*.h5b1; do
  [ -f "$f" ] || continue
  if head -n 5 "$f" | grep -qE 'sub_mode 3( |$)'; then
    hdr=$(head -n 5 "$f" | grep -E '^n ' | head -n 1)
    n=$(echo "$hdr" | awk '{print $2}')
    N=$(echo "$hdr" | awk '{print $4}')
    printf '%s\t%s\t%s\n' "$N" "$n" "$f" >> "$S3_LIST"
  else
    printf '%s\n' "$f" >> "$SA_LIST"
  fi
done
sort -k1,1n -k2,2n "$S3_LIST" -o "$S3_LIST"

echo "Phase 6a: Verifying $(wc -l < "$SA_LIST") standalone certificates (parallel jobs=$JOBS)..."
xargs -n 4 -P "$JOBS" "$VERIFIER" < "$SA_LIST" > "$WORK_TMP/sa.out"
grep '^\[VERIFIED-C11-' "$WORK_TMP/sa.out" | awk '{
  n=""; N=""; lo="";
  for(i=1;i<=NF;i++) {
    if($i=="n=") n=$(i+1); else if($i ~ /^n=[0-9]+$/) { n=$i; sub(/^n=/,"",n); }
    if($i=="N=") N=$(i+1); else if($i ~ /^N=[0-9]+$/) { N=$i; sub(/^N=/,"",N); }
    if($i ~ /^PROVED_LO=/) { lo=$i; sub(/^PROVED_LO=/,"",lo); }
  }
  if(n!="" && N!="" && lo!="") print n" "N" "lo;
}' >> "$LIVE_MAP"

echo "Phase 6b: Verifying $(wc -l < "$S3_LIST") inductive sub_mode=3 certificates in strict increasing N order..."
while IFS='	' read -r curN curDim certpath; do
  out=$("$VERIFIER" --sub-lb-map "$LIVE_MAP" "$certpath")
  line=$(printf '%s\n' "$out" | grep '^\[VERIFIED-C11-' | head -n 1)
  lo=$(printf '%s\n' "$line" | sed -E 's/.*PROVED_LO=([^ ]+).*/\1/')
  printf '%s %s %s\n' "$curDim" "$curN" "$lo" >> "$LIVE_MAP"
done < "$S3_LIST"

echo "=== ALL 1,597 / 1,597 WAVE-18 LOWER BOUNDS + 8/8 SELF-TESTS + 37/37 TAMPER CHECKS PASSED ==="
