#!/bin/sh
# Standalone, zero-dependency offline verification of every certificate in
# calistra-math-proofs under BOTH gcc and clang with strict ISO C11 flags:
#   -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror
#
# Usage:
#   sh verify_all.sh                # Full verification (SHA-256 + gcc + clang + tamper + parity)
#   sh verify_all.sh --no-sha       # Skip SHA256SUMS check
#   sh verify_all.sh --gcc-only     # Run gcc pass only
#   sh verify_all.sh --clang-only   # Run clang pass only
#   sh verify_all.sh --serial-chain # Run 492-patch chain in one single process
set -eu

ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
TMP=$(mktemp -d "${TMPDIR:-/tmp}/calistra_math_proofs_verify.XXXXXX")
cleanup() {
  wait 2>/dev/null || true
  rm -rf "$TMP"
}
trap cleanup EXIT INT TERM

CHECK_SHA=1
COMPILERS="gcc clang"
SERIAL_CHAIN=0
for arg in "$@"; do
  case "$arg" in
    --no-sha) CHECK_SHA=0 ;;
    --gcc-only) COMPILERS="gcc" ;;
    --clang-only) COMPILERS="clang" ;;
    --serial-chain) SERIAL_CHAIN=1 ;;
    *) echo "Unknown option: $arg" >&2; exit 2 ;;
  esac
done

T_ALL_START=$(date +%s)

if [ "$CHECK_SHA" -eq 1 ] && [ -f "$ROOT/SHA256SUMS" ]; then
  echo "=== [0] Verifying SHA256SUMS integrity ==="
  (cd "$ROOT" && sha256sum -c SHA256SUMS --quiet)
  echo "SHA256SUMS: ALL $(wc -l < "$ROOT/SHA256SUMS") FILES VERIFIED"
fi

CFLAGS="-O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror"
CFLAGS_QD="$CFLAGS -fno-fast-math -ffp-contract=off"

# Pre-generate 5 tampered BV3 certificates once (shared read-only across compilers)
TDIR="$TMP/bv3_tamper"
mkdir -p "$TDIR"
D12_CERT="$ROOT/kissing-upper-bounds/certs/kissing_d12.cert.json"
awk '/"a": \[/ { in_a=1 } in_a && !done && /\["0x/ { sub(/\["0x/, "[\"-0x"); done=1 } { print }' "$D12_CERT" > "$TDIR/t1_neg_a.cert.json"
awk '/"entries": \[/ && !done { in_g0=1 } in_g0 && !done && /\[\["0x/ { sub(/\[\["0x/, "[[\"-0x"); done=1 } { print }' "$D12_CERT" > "$TDIR/t2_nonpd_G0.cert.json"
awk '/"b00":/ { sub(/\["0x/, "[\"-0x") } { print }' "$D12_CERT" > "$TDIR/t3_nonpd_b.cert.json"
awk '/"b11":/ { sub(/\[.*\]/, "[\"0x1p-10\", \"0x0p+0\"]") } { print }' "$D12_CERT" > "$TDIR/t4_3d_viol.cert.json"
awk '/"a": \[/ { in_a=1 } in_a && !done && /\["0x/ { sub(/\[.*\]/, "[\"0x1p+10\", \"0x0p+0\"]"); done=1 } { print }' "$D12_CERT" > "$TDIR/t5_1d_viol.cert.json"

PDIR="$ROOT/inviscid-gclm-blowup/paving_058_070"
NPATCH=$(ls -1 "$PDIR"/pave_patch_*.cblw1 | wc -l | tr -d ' ')
if [ "$NPATCH" -ne 492 ]; then
  echo "ERROR: expected 492 paving patches in $PDIR (found $NPATCH)" >&2
  exit 1
fi

run_compiler_pass() {
  CC="$1"
  if ! command -v "$CC" >/dev/null 2>&1; then
    echo "ERROR: required compiler not found: $CC" >&2
    exit 1
  fi
  T_CC_START=$(date +%s)
  echo ""
  echo "=========================================================================="
  echo "Compiler: $CC ($CFLAGS)"
  echo "=========================================================================="

  "$CC" $CFLAGS "$ROOT/kissing-upper-bounds/verify_bv3.c" -lm -o "$TMP/verify_bv3_$CC" &
  P_C1=$!
  "$CC" $CFLAGS "$ROOT/inviscid-gclm-blowup/verify_cblw1.c" -lm -o "$TMP/verify_cblw1_$CC" &
  P_C2=$!
  "$CC" $CFLAGS_QD "$ROOT/constant-weight-codes/verify_cw.c" -lm -o "$TMP/verify_cw_$CC" &
  P_C3=$!
  wait "$P_C1"
  wait "$P_C2"
  wait "$P_C3"

  # Overlap ALL BV3 records (d=12..23, 25..27, 29) + 6 BV3 tamper probes + 16 CBLW1 + IVT + 492-patch chain + A(25,12,10)
  BV3_PIDS=""
  for pair in "12:1354" "13:2063" "14:3172" "15:4852" "16:7314" "17:10957" "18:16380" "19:24378" "20:36128" "21:53423" "22:80638" "23:122092" "25:264296" "26:366121" "27:521195" "29:1075058"; do
    D=${pair%%:*}
    E=${pair##*:}
    "$TMP/verify_bv3_$CC" "$ROOT/kissing-upper-bounds/certs/kissing_d${D}.cert.json" --expect-int "$E" \
      > "$TMP/bv3_${CC}_d${D}.log" 2>&1 &
    BV3_PIDS="$BV3_PIDS $!"
  done

  "$TMP/verify_cw_$CC" verify-csdp1 "$ROOT/constant-weight-codes/certs/A_25_12_10_k4_wr35.csdp1" --tamper-test \
    > "$TMP/cw_${CC}.log" 2>&1 &
  CW_PID=$!

  CHAIN_PIDS=""
  if [ "$SERIAL_CHAIN" -eq 1 ]; then
    "$TMP/verify_cblw1_$CC" --chain \
      "$PDIR"/pave_patch_*.cblw1 > "$TMP/chain_${CC}_serial.log" 2>&1 &
    CHAIN_PIDS="$!"
  else
    CID=0
    for rng in "1:63" "63:124" "124:185" "185:246" "246:307" "307:369" "369:430" "430:492"; do
      S=${rng%%:*}; E=${rng##*:}
      CID=$((CID + 1))
      (
        set --
        k=$S
        while [ "$k" -le "$E" ]; do
          p=$(printf '%s/pave_patch_%03d.cblw1' "$PDIR" "$k")
          set -- "$@" "$p"
          k=$((k + 1))
        done
        "$TMP/verify_cblw1_$CC" --chain "$@" > "$TMP/chain_${CC}_${CID}.log" 2>&1
      ) &
      CHAIN_PIDS="$CHAIN_PIDS $!"
    done
  fi

  HCOUNT=0
  HEAD_PIDS=""
  for f in "$ROOT"/inviscid-gclm-blowup/certs/*.cblw1; do
    HCOUNT=$((HCOUNT + 1))
    "$TMP/verify_cblw1_$CC" "$f" --tamper-test > "$TMP/cblw1_${CC}_${HCOUNT}.log" 2>&1 &
    HEAD_PIDS="$HEAD_PIDS $!"
  done
  "$TMP/verify_cblw1_$CC" --ivt \
    "$ROOT/inviscid-gclm-blowup/certs/inviscid_ac_lo.cblw1" \
    "$ROOT/inviscid-gclm-blowup/certs/inviscid_ac_bridge.cblw1" \
    "$ROOT/inviscid-gclm-blowup/certs/inviscid_ac_hi.cblw1" > "$TMP/ivt_${CC}.log" 2>&1 &
  IVT_PID=$!

  TAMP_PIDS=""
  for tf in "$TDIR/t1_neg_a.cert.json" "$TDIR/t2_nonpd_G0.cert.json" "$TDIR/t3_nonpd_b.cert.json" "$TDIR/t4_3d_viol.cert.json" "$TDIR/t5_1d_viol.cert.json"; do
    ( ! "$TMP/verify_bv3_$CC" "$tf" --expect-int 1354 >/dev/null 2>&1 ) &
    TAMP_PIDS="$TAMP_PIDS $!"
  done
  ( ! "$TMP/verify_bv3_$CC" "$D12_CERT" --expect-int 1353 >/dev/null 2>&1 ) &
  TAMP_PIDS="$TAMP_PIDS $!"

  BFAIL=0; for pid in $BV3_PIDS; do if ! wait "$pid"; then BFAIL=1; fi; done
  TFAIL=0; for pid in $TAMP_PIDS; do if ! wait "$pid"; then TFAIL=1; fi; done
  CWFAIL=0; if ! wait "$CW_PID"; then CWFAIL=1; fi
  HFAIL=0; for pid in $HEAD_PIDS; do if ! wait "$pid"; then HFAIL=1; fi; done
  if ! wait "$IVT_PID"; then HFAIL=1; fi
  CFAIL=0; for pid in $CHAIN_PIDS; do if ! wait "$pid"; then CFAIL=1; fi; done

  echo "--- [1/3] Kissing-Number Upper Bounds (d = 12..23, 25..27, 29; 16 exact dyadic certs + 6 tamper probes) ---"
  for D in 12 13 14 15 16 17 18 19 20 21 22 23 25 26 27 29; do cat "$TMP/bv3_${CC}_d${D}.log"; done
  if [ "$BFAIL" -ne 0 ]; then echo "ERROR: BV3 verification failed ($CC)!" >&2; exit 1; fi
  if [ "$TFAIL" -ne 0 ]; then echo "ERROR: a BV3 tamper probe was NOT rejected ($CC)!" >&2; exit 1; fi
  echo "BV3_TAMPER ($CC): 6/6 tamper modes rejected on kissing_d12.cert.json"

  echo "--- [2/3] Pure-Inviscid gCLM Self-Similar PDE Blowup (16 headline + IVT + 492-patch chain + tamper) ---"
  IDX=1
  while [ "$IDX" -le "$HCOUNT" ]; do
    grep -E '^\[C11 (VERIFY|BETA|TAMPER)' "$TMP/cblw1_${CC}_${IDX}.log" | head -n 3
    IDX=$((IDX + 1))
  done
  if [ "$HFAIL" -ne 0 ]; then echo "ERROR: CBLW1 headline/IVT verification failed ($CC)!" >&2; exit 1; fi
  echo "CBLW1 headline bundles verified ($CC): $HCOUNT/16 (all tamper-tested)"
  grep -E '^\[C11 IVT\]' "$TMP/ivt_${CC}.log"

  if [ "$CFAIL" -ne 0 ]; then echo "ERROR: CBLW1 chain verification failed ($CC)!" >&2; exit 1; fi
  if [ "$SERIAL_CHAIN" -eq 1 ]; then
    grep -E '^\[C11 CHAIN\]' "$TMP/chain_${CC}_serial.log"
  else
    TOT_GLUED=0
    IDX=1
    while [ "$IDX" -le 8 ]; do
      LINE=$(grep -E '^\[C11 CHAIN\]' "$TMP/chain_${CC}_${IDX}.log")
      echo "  chunk $IDX/8: $LINE"
      G=${LINE#*glued=}; G=${G%%/*}
      TOT_GLUED=$((TOT_GLUED + G))
      IDX=$((IDX + 1))
    done
    if [ "$TOT_GLUED" -ne 491 ]; then
      echo "ERROR: expected 491 total glued junctions across overlapping chunks (got $TOT_GLUED)" >&2
      exit 1
    fi
    echo "[C11 CHAIN AGGREGATE] unique_patches=492/492 overlapping_chunks=8/8 glued=491/491 -> PASS"
  fi

  echo "--- [3/3] Constant-Weight Code Upper Bound A(25, 12, 10) <= 35 (212-bit Rump-QDI + 4/4 tamper) ---"
  cat "$TMP/cw_${CC}.log"
  if [ "$CWFAIL" -ne 0 ]; then echo "ERROR: Constant-weight code A(25,12,10) verification failed ($CC)!" >&2; exit 1; fi

  T_CC_END=$(date +%s)
  echo "Compiler $CC pass complete in $((T_CC_END - T_CC_START))s"
}

PASS_PIDS=""
for CC in $COMPILERS; do
  run_compiler_pass "$CC" > "$TMP/pass_${CC}.log" 2>&1 &
  PASS_PIDS="$PASS_PIDS $CC:$!"
done

ANY_FAIL=0
for entry in $PASS_PIDS; do
  CC=${entry%%:*}
  PID=${entry##*:}
  if ! wait "$PID"; then ANY_FAIL=1; fi
  cat "$TMP/pass_${CC}.log"
done
if [ "$ANY_FAIL" -ne 0 ]; then
  echo "ERROR: verification failed under one or more compilers!" >&2
  exit 1
fi

if [ "$COMPILERS" = "gcc clang" ]; then
  for D in 12 13 14 15 16 17 18 19 20 21 22 23 25 26 27 29; do
    LG=$(grep 'derived_bound:' "$TMP/bv3_gcc_d${D}.log")
    LC=$(grep 'derived_bound:' "$TMP/bv3_clang_d${D}.log")
    BG=${LG#*final_ub<=}; BG=${BG%% *}
    BC=${LC#*final_ub<=}; BC=${BC%% *}
    if [ "$BG" != "$BC" ]; then
      echo "ERROR: GCC vs Clang hex-float bound mismatch on d=$D: $BG vs $BC" >&2
      exit 1
    fi
  done
  echo "DUAL_COMPILER_PARITY: 16/16 BV3 hex-float bounds bit-for-bit identical across gcc and clang"
fi

T_ALL_END=$(date +%s)
echo ""
echo "=========================================================================="
echo "ALL VERIFIERS PASSED UNDER ALL SELECTED COMPILERS IN $((T_ALL_END - T_ALL_START))s (ZERO WARNINGS, ZERO ERRORS)"
echo "=========================================================================="
