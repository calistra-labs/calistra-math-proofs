#!/bin/sh
# Standalone zero-dependency ISO C11 verification for:
#   - [1/3] Exact Soundness Controls & Park H_12 Reproductions (10 certificates)
#   - [2/3] Unconditional Matern-II + Turan Upper Bounds (3 exact controls d=1,2,8 +
#           20 strict improvements over live MIT across 19 non-exact dimensions:
#           7 dd106 across d=3,4,5,6,7,11 + 13 qd212 across d=9,10,12,13,14,15,16,17,18,19,20,21,22;
#           scope: all_stationary_l2_point_processes; chained --sp3-cert replay)
#   - [3/3] 3-Point CDS Fourier-Dual Upper Bounds (44 non-exact dimensions: d=3..7,9..23,25..48;
#           scope: lattices_and_positive_bispectrum)
#
# Usage:
#   sh stealth-radii/verify_stealth.sh
#   CC=clang sh stealth-radii/verify_stealth.sh
#   STEALTH_CONTROLS_ONLY=1 sh stealth-radii/verify_stealth.sh
#   STEALTH_UNCOND_ONLY=1 sh stealth-radii/verify_stealth.sh
set -eu

DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
CC="${CC:-cc}"
CFLAGS="${CFLAGS:--std=c11 -pedantic-errors -Wall -Wextra -Werror}"
TMP=$(mktemp -d "${TMPDIR:-/tmp}/calistra_stealth_verify.XXXXXX")
trap 'rm -rf "$TMP"' EXIT INT TERM

echo "=== Compiling standalone ISO C11 stealth verifier with $CC ($CFLAGS) ==="
"$CC" $CFLAGS "$DIR/stealth_c11_verifier.c" -ffp-contract=off -lm -o "$TMP/stealth_c11_verifier"

if [ "${STEALTH_UNCOND_ONLY:-0}" != "1" ]; then
  echo ""
  echo "=== [1/3] Exact Soundness Controls & Park H_12 Reproductions (10 certificates, 6/6 tamper rejection) ==="
  CTRL_COUNT=0
  for f in \
    "$DIR/controls/stealth_lb_d1_Z1_control.cert.json" \
    "$DIR/controls/stealth_lb_d2_A2_control.cert.json" \
    "$DIR/controls/stealth_lb_d8_E8_control.cert.json" \
    "$DIR/controls/stealth_lp2_d1_D41.cert.json" \
    "$DIR/controls/stealth_lp2_d2_D41.cert.json" \
    "$DIR/controls/stealth_lp2_d8_D41.cert.json" \
    "$DIR/controls/stealth_lp2_d24_D41.cert.json" \
    "$DIR/controls/stealth_lb_d10_k24.cert.json" \
    "$DIR/controls/stealth_lb_d11_k24.cert.json" \
    "$DIR/controls/stealth_lb_d12_k24.cert.json"
  do
    CTRL_COUNT=$((CTRL_COUNT + 1))
    "$TMP/stealth_c11_verifier" "$f" --tamper-test
  done
  if [ "$CTRL_COUNT" -ne 10 ]; then
    echo "ERROR: expected 10 control certificates (got $CTRL_COUNT)" >&2
    exit 1
  fi
  if [ "${STEALTH_CONTROLS_ONLY:-0}" = "1" ]; then
    echo ""
    echo "ALL 10 STEALTH SOUNDNESS CONTROLS VERIFIED (6/6 TAMPER REJECTION, ZERO ERRORS)"
    exit 0
  fi
fi

echo ""
echo "=== [2/3] Unconditional Matern-II + Turan Upper Bounds (3 controls + 20 strict MIT improvements across 19 dims, chained --sp3-cert, 6/6 tamper rejection) ==="
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_d1_D55.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_d2_D55.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_d8_D65.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_d3_D55_hales.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_d3_D59_sp3.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d3_D55_da14_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_d4_D57.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d4_D55_da14_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_d5_D57.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d5_D55_da14_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_d6_D65.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d6_D55_da16_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_d7_D71.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d7_D55_da16_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d9_D91.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d9_D65_da18_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d10_D89.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d10_D65_da18_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_d11_D85.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d11_D65_da18_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d12_D91.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d12_D65_da20_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d13_D107.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d13_D65_da20_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d14_D129.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d14_D75_da22_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d15_D155.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d15_D75_da22_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d16_D185.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d16_D75_da22_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d17_D159.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d17_D75_da22_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d18_D149.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d18_D75_da24_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d19_D157.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d19_D75_da24_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d20_D161.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d20_D75_da24_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d21_D165.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d21_D75_da24_mr1.cert.json" --tamper-test
"$TMP/stealth_c11_verifier" "$DIR/unconditional/stealth_matern2_qd_d22_D193.cert.json" --sp3-cert "$DIR/certs/stealth_cds3_d22_D75_da24_mr1.cert.json" --tamper-test

if [ "${STEALTH_UNCOND_ONLY:-0}" = "1" ]; then
  echo ""
  echo "ALL 23 UNCONDITIONAL MATERN-II CERTIFICATES VERIFIED (6/6 TAMPER REJECTION, ZERO ERRORS)"
  exit 0
fi

echo ""
echo "=== [3/3] Stealth Radii 3-Point CDS Upper Bounds (d = 3..7, 9..23, 25..48; 44 certificates, 6/6 tamper rejection) ==="
CERT_COUNT=0
for D in 3 4 5 6 7 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 43 44 45 46 47 48; do
  MATCH=""
  for f in "$DIR/certs/stealth_cds3_d${D}_"*.cert.json; do
    if [ -f "$f" ]; then
      MATCH="$f"
      break
    fi
  done
  if [ -z "$MATCH" ]; then
    echo "ERROR: missing certificate for dimension d=$D" >&2
    exit 1
  fi
  CERT_COUNT=$((CERT_COUNT + 1))
  "$TMP/stealth_c11_verifier" "$MATCH" --tamper-test
done
if [ "$CERT_COUNT" -ne 44 ]; then
  echo "ERROR: expected 44 certified upper bounds (got $CERT_COUNT)" >&2
  exit 1
fi

echo ""
echo "ALL 77 STEALTH RADII CERTIFICATES VERIFIED (10 CONTROLS + 23 UNCONDITIONAL MATERN-II + 44 CDS3, 6/6 TAMPER REJECTION, ZERO ERRORS)"
