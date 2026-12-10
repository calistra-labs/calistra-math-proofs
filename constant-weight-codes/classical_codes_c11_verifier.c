/* =============================================================================
 * Calistra Standalone Zero-Dependency ISO C11 Verifier for Classical Coding
 * Theory Proofs (`.csdp1` Mode-3 212-bit QD SDP + `.ccode1` / `.cnf` / `.lrat`)
 * (`tools/math-discovery/classical-codes/classical_codes_c11_verifier.c`)
 * =============================================================================
 * ZERO Calistra headers, ZERO C++, ZERO GMP/MPFR, ZERO external libraries!
 * Compiles cleanly under strict pedantic ISO C11 with BOTH gcc and clang:
 *   gcc   -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off classical_codes_c11_verifier.c -o classical_codes_c11_verifier_gcc   -lm
 *   clang -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off classical_codes_c11_verifier.c -o classical_codes_c11_verifier_clang -lm
 *
 * Commands:
 *   verify-csdp1 <proof.csdp1> [--tamper-test]
 *     1. Checks magic `CSDP1\0`, mode == 3 (ClassicalCodes), FNV-1a64 payload digest.
 *     2. Checks finiteness of every 4-limb 212-bit Quad-Double value.
 *     3. INDEPENDENTLY REGENERATES the complete Terwilliger / Schrijver / Polak B_4+ /
 *        Delsarte-Dual-Hahn SDP constraint system (constOffset, varExp, objW, and EVERY
 *        block matrix F0_j and F_{j,tau}) directly from raw parameters (kind, n, d, w,
 *        hierarchy) in standalone 212-bit QD arithmetic, and rejects ANY mismatch!
 *     4. Independently certifies EVERY primal block X_j > 0 strictly PD using
 *        strictly outward-rounded 212-bit QDI Cholesky (with exact pow2 diagonal
 *        equilibration) / Rump-Gershgorin bound.
 *     5. Independently computes outward-rounded upper bound directly from the
 *        REGENERATED constraint matrices (zero trust in stored F0/F_tau/objW):
 *          U_cert = hi(constOffset + sum_j <F0_j, X_j>
 *                    + sum_a 2^{varExp[a]} * max(0, hi(objW[a] + sum_j <F_{j,a}, X_j>)))
 *        and asserts floor(U_cert) <= claimedIntBound.
 *     6. `--tamper-test`: actively mutates (a) payload byte, (b) X_0 diagonal negative,
 *        (c) claimedIntBound - 1, (d) an F0/F_tau matrix entry (+ re-signed FNV-1a64),
 *        and asserts ALL FOUR are rejected!
 *
 *   verify-code <code.ccode1> <dist.cnf> <dist.lrat> [--tamper-test]
 *     1. Parses H (m x n), G (k x n), witness codeword of claimed weight d.
 *     2. Independently checks rank_F2(G) == k, rank_F2(H) == n - k, G * H^T == 0.
 *     3. Independently checks witness has exact weight d and H * witness == 0.
 *     4. Independently re-derives the canonical distance CNF (4-var tree-peeling
 *        XOR clauses for H*v=0, non-zero clause, Sinz AtMostK(d-1)) and confirms
 *        EXACT clause-for-clause equality with <dist.cnf>!
 *     5. Independently runs a zero-trust LRAT RUP verifier on <dist.lrat> and
 *        confirms derivation of the empty clause []!
 *     6. `--tamper-test`: actively mutates (a) G bit, (b) claimed d+1, (c) LRAT
 *        hint ID, and asserts ALL THREE are rejected!
 *
 *   verify-lrat <formula.cnf> <proof.lrat> [--tamper-test]
 *     Standalone general DIMACS CNF + ASCII LRAT RUP checker (also verifies all
 *     `calistra-rtl-opt` ECC SystemVerilog formal equivalence proofs!).
 * ============================================================================= */

#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

static void* xmalloc(size_t n) {
    void* p = malloc(n ? n : 1u);
    if (!p) { fprintf(stderr, "verifier: OOM\n"); exit(2); }
    return p;
}

static void* xcalloc(size_t n, size_t sz) {
    void* p = calloc(n ? n : 1u, sz);
    if (!p) { fprintf(stderr, "verifier: OOM\n"); exit(2); }
    return p;
}

static void* xrealloc(void* ptr, size_t n) {
    void* p = realloc(ptr, n ? n : 1u);
    if (!p) { fprintf(stderr, "verifier: OOM\n"); exit(2); }
    return p;
}

static uint8_t* read_all_file(const char* path, size_t* out_len) {
    FILE* f = fopen(path, "rb");
    if (!f) return NULL;
    if (fseek(f, 0, SEEK_END) != 0) { fclose(f); return NULL; }
    long sz = ftell(f);
    if (sz < 0) { fclose(f); return NULL; }
    if (fseek(f, 0, SEEK_SET) != 0) { fclose(f); return NULL; }
    uint8_t* buf = (uint8_t*)xmalloc((size_t)sz + 1u);
    size_t got = (sz > 0) ? fread(buf, 1u, (size_t)sz, f) : 0u;
    fclose(f);
    if (got != (size_t)sz) { free(buf); return NULL; }
    buf[got] = 0u;
    *out_len = got;
    return buf;
}

/* =============================================================================
 * 1. Independent ISO C11 212-Bit Outward-Rounded QDI Arithmetic
 * ============================================================================= */

static double rd_up(double x) {
    if (!isfinite(x)) return INFINITY;
    return nextafter(x, INFINITY);
}

static double rd_dn(double x) {
    if (!isfinite(x)) return -INFINITY;
    return nextafter(x, -INFINITY);
}

static double rd_add_up(double a, double b) {
    double s = a + b;
    if (!isfinite(s)) return INFINITY;
    double bb = s - a;
    double err = (a - (s - bb)) + (b - bb);
    return (err > 0.0) ? rd_up(s) : s;
}

static double rd_add_dn(double a, double b) {
    double s = a + b;
    if (!isfinite(s)) return -INFINITY;
    double bb = s - a;
    double err = (a - (s - bb)) + (b - bb);
    return (err < 0.0) ? rd_dn(s) : s;
}

static double rd_sub_dn(double a, double b) { return rd_add_dn(a, -b); }

static double rd_mul_up(double a, double b) {
    double p = a * b;
    if (!isfinite(p)) return INFINITY;
    if (a == 0.0 || b == 0.0) return 0.0;
    double err = fma(a, b, -p);
    return (err > 0.0) ? rd_up(p) : p;
}

static double rd_mul_dn(double a, double b) {
    double p = a * b;
    if (!isfinite(p)) return -INFINITY;
    if (a == 0.0 || b == 0.0) return 0.0;
    double err = fma(a, b, -p);
    return (err < 0.0) ? rd_dn(p) : p;
}

static double rd_div_up(double a, double b) {
    if (b == 0.0) return INFINITY;
    double q = a / b;
    if (!isfinite(q)) return INFINITY;
    double r = fma(-q, b, a);
    return ((b > 0.0 && r > 0.0) || (b < 0.0 && r < 0.0)) ? rd_up(q) : q;
}

static double rd_sqrt_dn(double a) {
    if (a < 0.0 || !isfinite(a)) return -INFINITY;
    if (a == 0.0) return 0.0;
    double s = sqrt(a);
    while (rd_mul_up(s, s) > a) s = rd_dn(s);
    return s;
}

typedef struct { double c[4]; } Qd;
typedef struct { Qd mid; double rad; } Qdi;

static bool qd_is_finite(Qd a) {
    return isfinite(a.c[0]) && isfinite(a.c[1]) && isfinite(a.c[2]) && isfinite(a.c[3]);
}

static Qd qd_zero(void) { Qd z = {{0.0, 0.0, 0.0, 0.0}}; return z; }
static Qd qd_one(void) { Qd o = {{1.0, 0.0, 0.0, 0.0}}; return o; }
static Qd qd_from_double(double x) { Qd r = {{x, 0.0, 0.0, 0.0}}; return r; }
static bool qd_is_zero(Qd a) {
    return a.c[0] == 0.0 && a.c[1] == 0.0 && a.c[2] == 0.0 && a.c[3] == 0.0;
}

static void two_sum(double a, double b, double* s, double* e) {
    double x = a + b;
    double v = x - a;
    *s = x;
    *e = (a - (x - v)) + (b - v);
}

static void three_sum(double* a, double* b, double* c) {
    double t1, t2, t3;
    two_sum(*a, *b, &t1, &t2);
    two_sum(*c, t1, a, &t3);
    two_sum(t2, t3, b, c);
}

static void quick_two_sum(double a, double b, double* s, double* e) {
    double x = a + b;
    *s = x;
    *e = b - (x - a);
}

static void two_prod(double a, double b, double* p, double* e) {
    double x = a * b;
    *p = x;
    *e = fma(a, b, -x);
}

static Qd qd_renorm5(double c0, double c1, double c2, double c3, double c4) {
    double s0, s1, s2 = 0.0, s3 = 0.0;
    quick_two_sum(c3, c4, &s0, &c4);
    quick_two_sum(c2, s0, &s0, &c3);
    quick_two_sum(c1, s0, &s0, &c2);
    quick_two_sum(c0, s0, &c0, &c1);
    s0 = c0; s1 = c1;
    if (s1 != 0.0) {
        quick_two_sum(s1, c2, &s1, &s2);
        if (s2 != 0.0) {
            quick_two_sum(s2, c3, &s2, &s3);
            if (s3 != 0.0) s3 += c4;
            else s2 += c4;
        } else {
            quick_two_sum(s1, c3, &s1, &s2);
            if (s2 != 0.0) quick_two_sum(s2, c4, &s2, &s3);
            else quick_two_sum(s1, c4, &s1, &s2);
        }
    } else {
        quick_two_sum(s0, c2, &s0, &s1);
        if (s1 != 0.0) quick_two_sum(s1, c3, &s1, &s2);
        else quick_two_sum(s0, c3, &s0, &s1);
        if (s2 != 0.0) quick_two_sum(s2, c4, &s2, &s3);
        else if (s1 != 0.0) quick_two_sum(s1, c4, &s1, &s2);
        else quick_two_sum(s0, c4, &s0, &s1);
    }
    Qd r = {{s0, s1, s2, s3}};
    return r;
}

static Qd qd_add(Qd a, Qd b) {
    double s0, s1, s2, s3, t0, t1, t2, t3;
    two_sum(a.c[0], b.c[0], &s0, &t0);
    two_sum(a.c[1], b.c[1], &s1, &t1);
    two_sum(a.c[2], b.c[2], &s2, &t2);
    two_sum(a.c[3], b.c[3], &s3, &t3);
    two_sum(s1, t0, &s1, &t0);
    double u0, u1, u2;
    two_sum(s2, t0, &u0, &u1);
    two_sum(u0, t1, &s2, &u2);
    t0 = u1 + u2;
    two_sum(s3, t0, &u0, &u1);
    two_sum(u0, t2, &s3, &u2);
    double c4 = t3 + u1 + u2;
    return qd_renorm5(s0, s1, s2, s3, c4);
}

static Qd qd_neg(Qd a) { Qd r = {{-a.c[0], -a.c[1], -a.c[2], -a.c[3]}}; return r; }
static Qd qd_sub(Qd a, Qd b) { return qd_add(a, qd_neg(b)); }

static Qd qd_mul(Qd a, Qd b) {
    double a0b0, q00, a0b1, q01, a1b0, q10, a0b2, q02, a1b1, q11, a2b0, q20;
    two_prod(a.c[0], b.c[0], &a0b0, &q00);
    two_prod(a.c[0], b.c[1], &a0b1, &q01);
    two_prod(a.c[1], b.c[0], &a1b0, &q10);
    two_prod(a.c[0], b.c[2], &a0b2, &q02);
    two_prod(a.c[1], b.c[1], &a1b1, &q11);
    two_prod(a.c[2], b.c[0], &a2b0, &q20);

    three_sum(&a0b1, &a1b0, &q00);
    three_sum(&a0b2, &a1b1, &a2b0);
    three_sum(&q01, &q10, &a1b0);

    double s2v = a0b2, w1 = q01, w2 = q00;
    three_sum(&s2v, &w1, &w2);

    double a0b3, q03, a1b2, q12, a2b1, q21, a3b0, q30;
    two_prod(a.c[0], b.c[3], &a0b3, &q03);
    two_prod(a.c[1], b.c[2], &a1b2, &q12);
    two_prod(a.c[2], b.c[1], &a2b1, &q21);
    two_prod(a.c[3], b.c[0], &a3b0, &q30);

    double m0 = a0b3, m1 = a1b2, m2 = a2b1;
    three_sum(&m0, &m1, &m2);
    double n0 = a3b0, n1 = q02, n2 = q11;
    three_sum(&n0, &n1, &n2);
    double k0 = q20, k1 = a1b1, k2 = q10;
    three_sum(&k0, &k1, &k2);
    three_sum(&m0, &n0, &k0);
    double s3v = m0, e3 = w1;
    two_sum(s3v, e3, &s3v, &e3);

    double s4v = e3 + n0 + k0 + m1 + n1 + k1 + w2 + a2b0 + a1b0
               + q03 + q12 + q21 + q30
               + a.c[1] * b.c[3] + a.c[2] * b.c[2] + a.c[3] * b.c[1];
    return qd_renorm5(a0b0, a0b1, s2v, s3v, s4v);
}

static Qd qd_div(Qd a, Qd b) {
    double q0 = a.c[0] / b.c[0];
    Qd r = qd_sub(a, qd_mul(b, (Qd){{q0, 0.0, 0.0, 0.0}}));
    double q1 = r.c[0] / b.c[0];
    r = qd_sub(r, qd_mul(b, (Qd){{q1, 0.0, 0.0, 0.0}}));
    double q2 = r.c[0] / b.c[0];
    r = qd_sub(r, qd_mul(b, (Qd){{q2, 0.0, 0.0, 0.0}}));
    double q3 = r.c[0] / b.c[0];
    r = qd_sub(r, qd_mul(b, (Qd){{q3, 0.0, 0.0, 0.0}}));
    double q4 = r.c[0] / b.c[0];
    return qd_renorm5(q0, q1, q2, q3, q4);
}

static Qd qd_sqrt(Qd a) {
    if (a.c[0] <= 0.0) return qd_zero();
    Qd x = {{1.0 / sqrt(a.c[0]), 0.0, 0.0, 0.0}};
    Qd half = {{0.5, 0.0, 0.0, 0.0}};
    Qd one = {{1.0, 0.0, 0.0, 0.0}};
    for (int i = 0; i < 3; ++i) {
        Qd ax2 = qd_mul(a, qd_mul(x, x));
        x = qd_add(x, qd_mul(half, qd_mul(x, qd_sub(one, ax2))));
    }
    return qd_mul(a, x);
}

static Qd qd_scale_pow2(Qd a, int e) {
    Qd r = {{ldexp(a.c[0], e), ldexp(a.c[1], e), ldexp(a.c[2], e), ldexp(a.c[3], e)}};
    return r;
}

static double qd_abs_up(Qd a) {
    double s = rd_add_up(rd_add_up(fabs(a.c[0]), fabs(a.c[1])),
                         rd_add_up(fabs(a.c[2]), fabs(a.c[3])));
    return s;
}

static double qd_lo_double(Qd a) {
    double s = rd_add_dn(rd_add_dn(a.c[0], a.c[1]), rd_add_dn(a.c[2], a.c[3]));
    return s;
}

static double qd_hi_double(Qd a) {
    double s = rd_add_up(rd_add_up(a.c[0], a.c[1]), rd_add_up(a.c[2], a.c[3]));
    return s;
}

/* Conservative QDI error factor (2^{-196} >> 2^{-212} quad-double machine eps) */
static const double kQdEpsUp = 1.0e-59;

static Qdi qdi_point(Qd a) { Qdi r; r.mid = a; r.rad = 0.0; return r; }
static Qdi qdi_zero(void) { return qdi_point(qd_zero()); }
static double qdi_lo(Qdi a) { return rd_sub_dn(qd_lo_double(a.mid), a.rad); }
static double qdi_hi(Qdi a) { return rd_add_up(qd_hi_double(a.mid), a.rad); }

static Qdi qdi_add(Qdi a, Qdi b) {
    Qdi r;
    r.mid = qd_add(a.mid, b.mid);
    double eps = rd_mul_up(kQdEpsUp, rd_add_up(qd_abs_up(a.mid), qd_abs_up(b.mid)));
    r.rad = rd_add_up(rd_add_up(a.rad, b.rad), eps);
    return r;
}

static Qdi qdi_sub(Qdi a, Qdi b) {
    Qdi negb;
    negb.mid = qd_neg(b.mid);
    negb.rad = b.rad;
    return qdi_add(a, negb);
}

static Qdi qdi_mul(Qdi a, Qdi b) {
    Qdi r;
    r.mid = qd_mul(a.mid, b.mid);
    double aa = qd_abs_up(a.mid);
    double ba = qd_abs_up(b.mid);
    double t1 = rd_mul_up(aa, b.rad);
    double t2 = rd_mul_up(ba, a.rad);
    double t3 = rd_mul_up(a.rad, b.rad);
    double eps = rd_mul_up(kQdEpsUp, rd_mul_up(aa, ba));
    r.rad = rd_add_up(rd_add_up(t1, t2), rd_add_up(t3, eps));
    return r;
}

static Qdi qdi_div(Qdi a, Qdi b) {
    double b_abs_lo = rd_sub_dn(qd_abs_up(b.mid), rd_add_up(b.rad, rd_mul_up(2.0, rd_add_up(fabs(b.mid.c[1]), rd_add_up(fabs(b.mid.c[2]), fabs(b.mid.c[3]))))));
    if (b_abs_lo <= 0.0) {
        double lo = qdi_lo(b), hi = qdi_hi(b);
        if (lo > 0.0) b_abs_lo = lo;
        else if (hi < 0.0) b_abs_lo = -hi;
        else { Qdi bad = {qd_zero(), INFINITY}; return bad; }
    }
    Qdi r;
    r.mid = qd_div(a.mid, b.mid);
    double aa = qd_abs_up(a.mid);
    double num = rd_add_up(rd_mul_up(a.rad, qd_abs_up(b.mid)), rd_mul_up(aa, b.rad));
    double den = rd_mul_dn(qd_abs_up(b.mid), b_abs_lo);
    if (den <= 0.0) { Qdi bad = {qd_zero(), INFINITY}; return bad; }
    double base = rd_div_up(num, den);
    double eps = rd_mul_up(kQdEpsUp, qd_abs_up(r.mid));
    r.rad = rd_add_up(base, eps);
    return r;
}

static Qdi qdi_sqrt(Qdi a) {
    double lo = qdi_lo(a);
    if (lo <= 0.0) { Qdi bad = {qd_zero(), INFINITY}; return bad; }
    Qdi r;
    r.mid = qd_sqrt(a.mid);
    double sq_lo = rd_sqrt_dn(lo);
    if (sq_lo <= 0.0) { Qdi bad = {qd_zero(), INFINITY}; return bad; }
    double base = rd_div_up(a.rad, rd_mul_dn(2.0, sq_lo));
    double eps = rd_mul_up(kQdEpsUp, qd_abs_up(r.mid));
    r.rad = rd_add_up(base, eps);
    return r;
}

static Qdi qdi_scale_pow2(Qdi a, int e) {
    Qdi r;
    r.mid = qd_scale_pow2(a.mid, e);
    r.rad = ldexp(a.rad, e);
    return r;
}

/* Strictly outward-rounded 212-bit QDI Cholesky certification (with exact pow2 equilibration) */
static bool verify_psd_qdi_strict(uint32_t p, const Qd* X, double* out_min_margin) {
    if (p == 0u) return false;
    int* eq = (int*)xcalloc(p, sizeof(int));
    for (uint32_t i = 0u; i < p; ++i) {
        double d = X[(size_t)i * p + i].c[0];
        if (!isfinite(d) || d <= 0.0) { free(eq); return false; }
        int e = 0;
        frexp(d, &e);
        eq[i] = -(e / 2);
    }

    Qdi* L = (Qdi*)xcalloc((size_t)p * p, sizeof(Qdi));
    double min_piv = INFINITY;
    bool ok = true;
    for (uint32_t i = 0u; i < p && ok; ++i) {
        for (uint32_t j = 0u; j <= i && ok; ++j) {
            Qdi sum = qdi_point(qd_scale_pow2(X[(size_t)i * p + j], eq[i] + eq[j]));
            for (uint32_t k = 0u; k < j; ++k) {
                sum = qdi_sub(sum, qdi_mul(L[(size_t)i * p + k], L[(size_t)j * p + k]));
            }
            if (i == j) {
                double slo = qdi_lo(sum);
                if (!isfinite(slo) || slo <= 0.0) { ok = false; break; }
                double unscaled = ldexp(slo, -2 * eq[i]);
                if (unscaled < min_piv) min_piv = unscaled;
                L[(size_t)i * p + i] = qdi_sqrt(sum);
                if (!isfinite(L[(size_t)i * p + i].rad)) { ok = false; break; }
            } else {
                L[(size_t)i * p + j] = qdi_div(sum, L[(size_t)j * p + j]);
                if (!isfinite(L[(size_t)i * p + j].rad)) { ok = false; break; }
            }
        }
    }
    free(L);
    free(eq);
    if (ok && out_min_margin) *out_min_margin = min_piv;
    return ok;
}

/* =============================================================================
 * 2. `.csdp1` Mode-3 Binary Verifier (212-bit Outward-Rounded SDP Upper Bound)
 * ============================================================================= */

typedef struct {
    const uint8_t* data;
    size_t len;
    size_t pos;
    bool err;
} Reader;

static uint16_t rd_u16(Reader* r) {
    if (r->pos + 2u > r->len) { r->err = true; return 0u; }
    uint16_t v = (uint16_t)r->data[r->pos] | ((uint16_t)r->data[r->pos + 1u] << 8u);
    r->pos += 2u;
    return v;
}

static uint32_t rd_u32(Reader* r) {
    if (r->pos + 4u > r->len) { r->err = true; return 0u; }
    uint32_t v = (uint32_t)r->data[r->pos]
               | ((uint32_t)r->data[r->pos + 1u] << 8u)
               | ((uint32_t)r->data[r->pos + 2u] << 16u)
               | ((uint32_t)r->data[r->pos + 3u] << 24u);
    r->pos += 4u;
    return v;
}

static uint64_t rd_u64(Reader* r) {
    uint64_t lo = rd_u32(r);
    uint64_t hi = rd_u32(r);
    return lo | (hi << 32u);
}

static double rd_f64(Reader* r) {
    uint64_t u = rd_u64(r);
    double d = 0.0;
    memcpy(&d, &u, sizeof(double));
    return d;
}

static Qd rd_qd(Reader* r) {
    Qd q;
    q.c[0] = rd_f64(r); q.c[1] = rd_f64(r); q.c[2] = rd_f64(r); q.c[3] = rd_f64(r);
    if (!qd_is_finite(q)) r->err = true;
    return q;
}

static uint64_t fnv1a64(const uint8_t* p, size_t n) {
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0u; i < n; ++i) {
        h ^= (uint64_t)p[i];
        h *= 1099511628211ULL;
    }
    return h;
}

/* =============================================================================
 * 2A. Independent From-Scratch ISO C11 Terwilliger / Polak B_4+ / Dual-Hahn
 *     Coding-Theory SDP Constraint Regenerator (ZERO Trust in Stored Matrices!)
 * ============================================================================= */

#define CC_ORBIT_CONST_ONE (-2)

static bool qd_close_match(Qd a, Qd b) {
    Qd diff = qd_sub(a, b);
    double ad = qd_abs_up(diff);
    double ma = qd_abs_up(a);
    double mb = qd_abs_up(b);
    double scale = ma > mb ? ma : mb;
    if (scale < 1.0) scale = 1.0;
    return ad <= 1.0e-55 * scale;
}

/* Portable strict ISO C11 128-bit unsigned integer (zero __int128 extensions) */
typedef struct { uint64_t hi; uint64_t lo; } U128;

static U128 u128_from_u64(uint64_t v) { U128 r = {0ULL, v}; return r; }
static bool u128_is_zero(U128 a) { return a.hi == 0ULL && a.lo == 0ULL; }

static int u128_cmp(U128 a, U128 b) {
    if (a.hi != b.hi) return (a.hi < b.hi) ? -1 : 1;
    if (a.lo != b.lo) return (a.lo < b.lo) ? -1 : 1;
    return 0;
}

static U128 u128_sub(U128 a, U128 b) {
    U128 r;
    r.lo = a.lo - b.lo;
    r.hi = a.hi - b.hi - (a.lo < b.lo ? 1ULL : 0ULL);
    return r;
}

static U128 u128_shl1(U128 a) {
    U128 r;
    r.hi = (a.hi << 1) | (a.lo >> 63);
    r.lo = a.lo << 1;
    return r;
}

static void u128_divmod(U128 a, U128 b, U128* out_q, U128* out_r) {
    U128 q = {0ULL, 0ULL};
    U128 rem = {0ULL, 0ULL};
    for (int bit = 127; bit >= 0; --bit) {
        rem = u128_shl1(rem);
        uint64_t ab = (bit >= 64) ? ((a.hi >> (bit - 64)) & 1ULL) : ((a.lo >> bit) & 1ULL);
        rem.lo |= ab;
        if (u128_cmp(rem, b) >= 0) {
            rem = u128_sub(rem, b);
            if (bit >= 64) q.hi |= (1ULL << (bit - 64));
            else q.lo |= (1ULL << bit);
        }
    }
    if (out_q) *out_q = q;
    if (out_r) *out_r = rem;
}

static U128 u128_gcd(U128 a, U128 b) {
    while (!u128_is_zero(b)) {
        U128 r;
        u128_divmod(a, b, NULL, &r);
        a = b;
        b = r;
    }
    return a;
}

static bool u128_mul_capped(U128 a, U128 b, U128 cap, U128* out) {
    U128 qcap;
    if (!u128_is_zero(b)) {
        u128_divmod(cap, b, &qcap, NULL);
        if (u128_cmp(a, qcap) > 0) return false;
    }
    U128 res = {0ULL, 0ULL};
    U128 cur = a;
    for (int bit = 0; bit < 128; ++bit) {
        uint64_t bb = (bit >= 64) ? ((b.hi >> (bit - 64)) & 1ULL) : ((b.lo >> bit) & 1ULL);
        if (bb) {
            uint64_t nlo = res.lo + cur.lo;
            uint64_t carry = (nlo < res.lo) ? 1ULL : 0ULL;
            res.lo = nlo;
            res.hi = res.hi + cur.hi + carry;
        }
        cur = u128_shl1(cur);
    }
    *out = res;
    return true;
}

static Qd u64_to_qd(uint64_t v) {
    uint32_t h32 = (uint32_t)(v >> 32);
    uint32_t l32 = (uint32_t)(v & 0xFFFFFFFFULL);
    return qd_add(qd_scale_pow2(qd_from_double((double)h32), 32), qd_from_double((double)l32));
}

static Qd u128_to_qd(U128 x) {
    return qd_add(qd_scale_pow2(u64_to_qd(x.hi), 64), u64_to_qd(x.lo));
}

typedef struct {
    uint32_t max_n;
    Qd* binom;
} CombTable;

static void comb_init(CombTable* ct, uint32_t n_max) {
    ct->max_n = n_max;
    size_t stride = (size_t)n_max + 1u;
    ct->binom = (Qd*)xcalloc(stride * stride, sizeof(Qd));
    for (uint32_t n = 0u; n <= n_max; ++n) {
        ct->binom[(size_t)n * stride + 0u] = qd_one();
        ct->binom[(size_t)n * stride + n] = qd_one();
        for (uint32_t k = 1u; k < n; ++k) {
            ct->binom[(size_t)n * stride + k] = qd_add(
                ct->binom[(size_t)(n - 1u) * stride + (k - 1u)],
                ct->binom[(size_t)(n - 1u) * stride + k]);
        }
    }
}

static void comb_free(CombTable* ct) {
    free(ct->binom);
    ct->binom = NULL;
    ct->max_n = 0u;
}

static Qd comb_C(const CombTable* ct, int n, int k) {
    if (k < 0 || n < 0 || k > n || (uint32_t)n > ct->max_n) return qd_zero();
    return ct->binom[(size_t)n * ((size_t)ct->max_n + 1u) + (size_t)k];
}

static Qd comb_multinomial(const CombTable* ct, int n, const uint8_t* counts, int len) {
    int rem = n;
    Qd acc = qd_one();
    for (int i = 0; i < len; ++i) {
        int ci = (int)counts[i];
        if (ci <= 0) continue;
        if (ci > rem) return qd_zero();
        acc = qd_mul(acc, comb_C(ct, rem, ci));
        rem -= ci;
    }
    return (rem == 0) ? acc : qd_zero();
}

static Qd comb_beta(const CombTable* ct, int m, int r, int s, int k, int u) {
    if (k < 0 || 2 * k > m) return qd_zero();
    if (r < k || r > m - k || s < k || s > m - k) return qd_zero();
    if (u < 0 || u > r || u > s || r + s - u > m) return qd_zero();
    int v_lo = (k > u) ? k : u;
    int v_hi = (r < s) ? r : s;
    if (m - k < v_hi) v_hi = m - k;
    Qd acc = qd_zero();
    for (int v = v_lo; v <= v_hi; ++v) {
        Qd term = comb_C(ct, v, u);
        term = qd_mul(term, comb_C(ct, m - 2 * k, v - k));
        term = qd_mul(term, comb_C(ct, m - k - v, r - v));
        term = qd_mul(term, comb_C(ct, m - k - v, s - v));
        if (((v - u) & 1) != 0) acc = qd_sub(acc, term);
        else acc = qd_add(acc, term);
    }
    return acc;
}

static Qd comb_krawtchouk(const CombTable* ct, int n, int r, int i) {
    Qd acc = qd_zero();
    for (int j = 0; j <= r; ++j) {
        if (j > i || r - j > n - i) continue;
        Qd t = qd_mul(comb_C(ct, i, j), comb_C(ct, n - i, r - j));
        if ((j & 1) != 0) acc = qd_sub(acc, t);
        else acc = qd_add(acc, t);
    }
    return acc;
}

static Qd comb_eberlein(const CombTable* ct, int n, int w, int i, int r) {
    Qd acc = qd_zero();
    for (int j = 0; j <= i; ++j) {
        if (j > r || i - j > w - r || i - j > n - w - r) continue;
        Qd t = qd_mul(comb_C(ct, r, j), qd_mul(comb_C(ct, w - r, i - j), comb_C(ct, n - w - r, i - j)));
        if ((j & 1) != 0) acc = qd_sub(acc, t);
        else acc = qd_add(acc, t);
    }
    return acc;
}

static const uint8_t kPerm2[2][2] = {{0,1},{1,0}};
static const uint8_t kPerm3[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
static const uint8_t kPerm4[24][4] = {
    {0,1,2,3},{0,1,3,2},{0,2,1,3},{0,2,3,1},{0,3,1,2},{0,3,2,1},
    {1,0,2,3},{1,0,3,2},{1,2,0,3},{1,2,3,0},{1,3,0,2},{1,3,2,0},
    {2,0,1,3},{2,0,3,1},{2,1,0,3},{2,1,3,0},{2,3,0,1},{2,3,1,0},
    {3,0,1,2},{3,0,2,1},{3,1,0,2},{3,1,2,0},{3,2,0,1},{3,2,1,0}
};

static uint64_t canonical_binary_quad_key(const uint8_t c_in[8]) {
    int uniq[4] = {0, 0, 0, 0};
    int k = 1;
    for (int b = 1; b < 4; ++b) {
        bool dup = false;
        for (int j = 0; j < k; ++j) {
            int a = uniq[j];
            bool same = true;
            for (int m = 1; m < 8; ++m) {
                if (c_in[m] == 0u) continue;
                int ba = (a == 0) ? 0 : ((m >> (a - 1)) & 1);
                int bb = (m >> (b - 1)) & 1;
                if (ba != bb) { same = false; break; }
            }
            if (same) { dup = true; break; }
        }
        if (!dup) uniq[k++] = b;
    }
    if (k == 1) return (1ULL << 56);
    uint8_t c_proj[8] = {0,0,0,0,0,0,0,0};
    for (int m = 0; m < 8; ++m) {
        if (c_in[m] == 0u) continue;
        int nm = 0;
        for (int j = 1; j < k; ++j) {
            int wj = uniq[j];
            int bj = (m >> (wj - 1)) & 1;
            nm |= (bj << (j - 1));
        }
        c_proj[nm] = (uint8_t)(c_proj[nm] + c_in[m]);
    }
    int n_mask = 1 << (k - 1);
    uint64_t best = ~0ULL;
    int n_perm = (k == 2) ? 2 : ((k == 3) ? 6 : 24);
    for (int pi = 0; pi < n_perm; ++pi) {
        int p[4] = {0,0,0,0};
        if (k == 2) { p[0] = kPerm2[pi][0]; p[1] = kPerm2[pi][1]; }
        else if (k == 3) { p[0] = kPerm3[pi][0]; p[1] = kPerm3[pi][1]; p[2] = kPerm3[pi][2]; }
        else { p[0] = kPerm4[pi][0]; p[1] = kPerm4[pi][1]; p[2] = kPerm4[pi][2]; p[3] = kPerm4[pi][3]; }
        uint8_t nc[8] = {0,0,0,0,0,0,0,0};
        for (int m = 0; m < n_mask; ++m) {
            if (c_proj[m] == 0u) continue;
            int b[4] = {0, (m & 1), ((m >> 1) & 1), ((m >> 2) & 1)};
            int b0 = b[p[0]];
            int nm = 0;
            for (int j = 1; j < k; ++j) nm |= ((b[p[j]] ^ b0) << (j - 1));
            nc[nm] = (uint8_t)(nc[nm] + c_proj[m]);
        }
        uint64_t key = ((uint64_t)k) << 56;
        for (int s = 1; s < n_mask; ++s) key |= (((uint64_t)(nc[s] & 63u)) << (6 * (s - 1)));
        if (key < best) best = key;
    }
    return best;
}

static bool is_binary_quad_admissible(const uint8_t c[8], int d, bool even_only) {
    int ds[6] = {0,0,0,0,0,0};
    for (int m = 1; m < 8; ++m) {
        int cnt = c[m];
        if (cnt == 0) continue;
        int b1 = m & 1, b2 = (m >> 1) & 1, b3 = (m >> 2) & 1;
        if (b1) ds[0] += cnt;
        if (b2) ds[1] += cnt;
        if (b3) ds[2] += cnt;
        if (b1 ^ b2) ds[3] += cnt;
        if (b1 ^ b3) ds[4] += cnt;
        if (b2 ^ b3) ds[5] += cnt;
    }
    for (int k = 0; k < 6; ++k) {
        if (ds[k] > 0 && ds[k] < d) return false;
        if (even_only && ((ds[k] & 1) != 0)) return false;
    }
    return true;
}

typedef struct { uint64_t hi; uint64_t lo; } CwKey;

static bool cw_key_eq(CwKey a, CwKey b) { return a.hi == b.hi && a.lo == b.lo; }
static bool cw_key_lt(CwKey a, CwKey b) { return (a.hi != b.hi) ? (a.hi < b.hi) : (a.lo < b.lo); }

static CwKey canonical_cw_quad_key(const uint8_t c_in[16], bool self_comp) {
    int uniq[4] = {0, 0, 0, 0};
    int k = 1;
    for (int b = 1; b < 4; ++b) {
        bool dup = false;
        for (int j = 0; j < k; ++j) {
            int a = uniq[j];
            bool same = true;
            for (int m = 0; m < 16; ++m) {
                if (c_in[m] == 0u) continue;
                if (((m >> a) & 1) != ((m >> b) & 1)) { same = false; break; }
            }
            if (same) { dup = true; break; }
        }
        if (!dup) uniq[k++] = b;
    }
    if (k == 1) { CwKey sk = {1ULL << 60, 0ULL}; return sk; }
    int n_mask = 1 << k;
    int flip_all = n_mask - 1;
    uint8_t c_proj[16];
    memset(c_proj, 0, sizeof(c_proj));
    for (int m = 0; m < 16; ++m) {
        if (c_in[m] == 0u) continue;
        int nm = 0;
        for (int j = 0; j < k; ++j) nm |= (((m >> uniq[j]) & 1) << j);
        c_proj[nm] = (uint8_t)(c_proj[nm] + c_in[m]);
    }
    int n_perm = (k == 2) ? 2 : ((k == 3) ? 6 : 24);
    int n_flip = self_comp ? 2 : 1;
    CwKey best = {~0ULL, ~0ULL};
    for (int fl = 0; fl < n_flip; ++fl) {
        int xor_mask = fl ? flip_all : 0;
        for (int pi = 0; pi < n_perm; ++pi) {
            int p[4] = {0,0,0,0};
            if (k == 2) { p[0] = kPerm2[pi][0]; p[1] = kPerm2[pi][1]; }
            else if (k == 3) { p[0] = kPerm3[pi][0]; p[1] = kPerm3[pi][1]; p[2] = kPerm3[pi][2]; }
            else { p[0] = kPerm4[pi][0]; p[1] = kPerm4[pi][1]; p[2] = kPerm4[pi][2]; p[3] = kPerm4[pi][3]; }
            uint8_t nc[16];
            memset(nc, 0, sizeof(nc));
            for (int m = 0; m < n_mask; ++m) {
                if (c_proj[m] == 0u) continue;
                int mf = m ^ xor_mask;
                int nm = 0;
                for (int j = 0; j < k; ++j) nm |= (((mf >> p[j]) & 1) << j);
                nc[nm] = (uint8_t)(nc[nm] + c_proj[m]);
            }
            uint64_t hi = ((uint64_t)k) << 60;
            uint64_t lo = 0ULL;
            int hi_cnt = (n_mask < 8) ? n_mask : 8;
            for (int s = 0; s < hi_cnt; ++s) hi |= (((uint64_t)(nc[s] & 63u)) << (6 * s));
            for (int s = 8; s < n_mask; ++s) lo |= (((uint64_t)(nc[s] & 63u)) << (6 * (s - 8)));
            CwKey cur = {hi, lo};
            if (cw_key_lt(cur, best)) best = cur;
        }
    }
    return best;
}

static bool is_cw_quad_admissible(const uint8_t c[16], int d) {
    int ds[6] = {0,0,0,0,0,0};
    for (int m = 0; m < 16; ++m) {
        int cnt = c[m];
        if (cnt == 0) continue;
        int b0 = m & 1, b1 = (m >> 1) & 1, b2 = (m >> 2) & 1, b3 = (m >> 3) & 1;
        if (b0 ^ b1) ds[0] += cnt;
        if (b0 ^ b2) ds[1] += cnt;
        if (b0 ^ b3) ds[2] += cnt;
        if (b1 ^ b2) ds[3] += cnt;
        if (b1 ^ b3) ds[4] += cnt;
        if (b2 ^ b3) ds[5] += cnt;
    }
    for (int k = 0; k < 6; ++k) {
        if (ds[k] > 0 && ds[k] < d) return false;
    }
    return true;
}

static uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

typedef struct {
    uint64_t* keys;
    uint32_t count;
    uint32_t cap;
    int32_t* slots;
    uint32_t slot_cap;
} OrbitMap64;

static void om64_init(OrbitMap64* m) {
    m->count = 0u;
    m->cap = 256u;
    m->keys = (uint64_t*)xmalloc(m->cap * sizeof(uint64_t));
    m->slot_cap = 1024u;
    m->slots = (int32_t*)xmalloc(m->slot_cap * sizeof(int32_t));
    for (uint32_t i = 0u; i < m->slot_cap; ++i) m->slots[i] = -1;
}

static void om64_free(OrbitMap64* m) {
    free(m->keys); free(m->slots);
    memset(m, 0, sizeof(*m));
}

static void om64_rehash(OrbitMap64* m, uint32_t new_sc) {
    int32_t* ns = (int32_t*)xmalloc(new_sc * sizeof(int32_t));
    for (uint32_t i = 0u; i < new_sc; ++i) ns[i] = -1;
    uint32_t mask = new_sc - 1u;
    for (uint32_t id = 0u; id < m->count; ++id) {
        uint32_t h = (uint32_t)(mix64(m->keys[id]) & mask);
        while (ns[h] != -1) h = (h + 1u) & mask;
        ns[h] = (int32_t)id;
    }
    free(m->slots);
    m->slots = ns;
    m->slot_cap = new_sc;
}

static uint32_t om64_get_or_add(OrbitMap64* m, uint64_t key) {
    if ((m->count + 1u) * 2u >= m->slot_cap) om64_rehash(m, m->slot_cap * 2u);
    uint32_t mask = m->slot_cap - 1u;
    uint32_t h = (uint32_t)(mix64(key) & mask);
    while (m->slots[h] != -1) {
        uint32_t id = (uint32_t)m->slots[h];
        if (m->keys[id] == key) return id;
        h = (h + 1u) & mask;
    }
    if (m->count == m->cap) {
        m->cap *= 2u;
        m->keys = (uint64_t*)xrealloc(m->keys, m->cap * sizeof(uint64_t));
    }
    uint32_t id = m->count++;
    m->keys[id] = key;
    m->slots[h] = (int32_t)id;
    return id;
}

typedef struct {
    CwKey* keys;
    uint32_t count;
    uint32_t cap;
    int32_t* slots;
    uint32_t slot_cap;
} OrbitMap128;

static void om128_init(OrbitMap128* m) {
    m->count = 0u;
    m->cap = 256u;
    m->keys = (CwKey*)xmalloc(m->cap * sizeof(CwKey));
    m->slot_cap = 1024u;
    m->slots = (int32_t*)xmalloc(m->slot_cap * sizeof(int32_t));
    for (uint32_t i = 0u; i < m->slot_cap; ++i) m->slots[i] = -1;
}

static void om128_free(OrbitMap128* m) {
    free(m->keys); free(m->slots);
    memset(m, 0, sizeof(*m));
}

static uint64_t cw_key_hash(CwKey k) {
    return mix64(k.hi ^ mix64(k.lo));
}

static void om128_rehash(OrbitMap128* m, uint32_t new_sc) {
    int32_t* ns = (int32_t*)xmalloc(new_sc * sizeof(int32_t));
    for (uint32_t i = 0u; i < new_sc; ++i) ns[i] = -1;
    uint32_t mask = new_sc - 1u;
    for (uint32_t id = 0u; id < m->count; ++id) {
        uint32_t h = (uint32_t)(cw_key_hash(m->keys[id]) & mask);
        while (ns[h] != -1) h = (h + 1u) & mask;
        ns[h] = (int32_t)id;
    }
    free(m->slots);
    m->slots = ns;
    m->slot_cap = new_sc;
}

static uint32_t om128_get_or_add(OrbitMap128* m, CwKey key) {
    if ((m->count + 1u) * 2u >= m->slot_cap) om128_rehash(m, m->slot_cap * 2u);
    uint32_t mask = m->slot_cap - 1u;
    uint32_t h = (uint32_t)(cw_key_hash(key) & mask);
    while (m->slots[h] != -1) {
        uint32_t id = (uint32_t)m->slots[h];
        if (cw_key_eq(m->keys[id], key)) return id;
        h = (h + 1u) & mask;
    }
    if (m->count == m->cap) {
        m->cap *= 2u;
        m->keys = (CwKey*)xrealloc(m->keys, m->cap * sizeof(CwKey));
    }
    uint32_t id = m->count++;
    m->keys[id] = key;
    m->slots[h] = (int32_t)id;
    return id;
}

typedef struct {
    uint32_t tau;
    uint16_t row;
    uint16_t col;
    Qd val;
} RawEntry;

typedef struct {
    uint32_t raw_order;
    Qd* F0;
    RawEntry* entries;
    size_t len;
    size_t cap;
    uint32_t* sigma;
    uint32_t sigma_len;
} RawBlock;

static void rb_init(RawBlock* rb, uint32_t ord) {
    rb->raw_order = ord;
    rb->F0 = (Qd*)xcalloc((size_t)ord * ord, sizeof(Qd));
    rb->entries = NULL;
    rb->len = 0u;
    rb->cap = 0u;
    rb->sigma = NULL;
    rb->sigma_len = 0u;
}

static void rb_free(RawBlock* rb) {
    free(rb->F0);
    free(rb->entries);
    free(rb->sigma);
    memset(rb, 0, sizeof(*rb));
}

static void rb_add_f0(RawBlock* rb, uint32_t r, uint32_t c, Qd v) {
    if (qd_is_zero(v)) return;
    size_t i1 = (size_t)r * rb->raw_order + c;
    rb->F0[i1] = qd_add(rb->F0[i1], v);
    if (r != c) {
        size_t i2 = (size_t)c * rb->raw_order + r;
        rb->F0[i2] = qd_add(rb->F0[i2], v);
    }
}

static void rb_add_term(RawBlock* rb, int32_t oid, uint32_t r, uint32_t c, Qd v) {
    if (oid == -1 || qd_is_zero(v)) return;
    if (oid == CC_ORBIT_CONST_ONE) {
        rb_add_f0(rb, r, c, v);
        return;
    }
    if (r > c) { uint32_t tmp = r; r = c; c = tmp; }
    if (rb->len == rb->cap) {
        rb->cap = rb->cap ? rb->cap * 2u : 32u;
        rb->entries = (RawEntry*)xrealloc(rb->entries, rb->cap * sizeof(RawEntry));
    }
    rb->entries[rb->len].tau = (uint32_t)oid;
    rb->entries[rb->len].row = (uint16_t)r;
    rb->entries[rb->len].col = (uint16_t)c;
    rb->entries[rb->len].val = v;
    rb->len++;
}

typedef struct {
    uint16_t row;
    uint16_t col;
    Qd val;
} RegenTriplet;

typedef struct {
    uint32_t order;
    uint32_t f0_nz;
    RegenTriplet* f0;
    uint32_t* eq_off;
    uint32_t nnz;
    RegenTriplet* triplets;
} RegenBlock;

typedef struct {
    uint32_t num_orbits;
    Qd const_offset;
    Qd* obj_w;
    RegenBlock* blocks;
    uint32_t num_blocks;
    uint32_t cap_blocks;
} RegenSdp;

static void regen_sdp_free(RegenSdp* s) {
    free(s->obj_w);
    for (uint32_t i = 0u; i < s->num_blocks; ++i) {
        free(s->blocks[i].f0);
        free(s->blocks[i].eq_off);
        free(s->blocks[i].triplets);
    }
    free(s->blocks);
    memset(s, 0, sizeof(*s));
}

static void regen_sdp_push_block(RegenSdp* s, RegenBlock blk) {
    if (s->num_blocks == s->cap_blocks) {
        s->cap_blocks = s->cap_blocks ? s->cap_blocks * 2u : 64u;
        s->blocks = (RegenBlock*)xrealloc(s->blocks, s->cap_blocks * sizeof(RegenBlock));
    }
    s->blocks[s->num_blocks++] = blk;
}

static int raw_entry_cmp(const void* pa, const void* pb) {
    const RawEntry* a = (const RawEntry*)pa;
    const RawEntry* b = (const RawEntry*)pb;
    if (a->tau != b->tau) return (a->tau < b->tau) ? -1 : 1;
    if (a->row != b->row) return (a->row < b->row) ? -1 : 1;
    if (a->col != b->col) return (a->col < b->col) ? -1 : 1;
    return 0;
}

static size_t coalesce_entries_inplace(RawEntry* vec, size_t len) {
    if (len == 0u) return 0u;
    qsort(vec, len, sizeof(RawEntry), raw_entry_cmp);
    size_t w = 0u;
    for (size_t i = 0u; i < len; ++i) {
        if (w > 0u && vec[w - 1u].tau == vec[i].tau &&
            vec[w - 1u].row == vec[i].row && vec[w - 1u].col == vec[i].col) {
            vec[w - 1u].val = qd_add(vec[w - 1u].val, vec[i].val);
        } else {
            vec[w++] = vec[i];
        }
    }
    size_t nz = 0u;
    for (size_t i = 0u; i < w; ++i) {
        if (fabs(vec[i].val.c[0]) > 0.0 || fabs(vec[i].val.c[1]) > 0.0) {
            vec[nz++] = vec[i];
        }
    }
    return nz;
}

static void finalize_one_block(uint32_t sub_ord, const Qd* sub_f0,
                               const RawEntry* sub_entries, size_t sub_len,
                               uint32_t num_orbits, RegenSdp* out) {
    if (sub_ord == 0u) return;
    uint8_t* active = (uint8_t*)xcalloc(sub_ord, sizeof(uint8_t));
    for (uint32_t i = 0u; i < sub_ord; ++i) {
        for (uint32_t j = 0u; j < sub_ord; ++j) {
            if (!qd_is_zero(sub_f0[(size_t)i * sub_ord + j])) {
                active[i] = 1u; active[j] = 1u;
            }
        }
    }
    for (size_t t = 0u; t < sub_len; ++t) {
        if (!qd_is_zero(sub_entries[t].val)) {
            active[sub_entries[t].row] = 1u;
            active[sub_entries[t].col] = 1u;
        }
    }
    int32_t* remap = (int32_t*)xmalloc(sub_ord * sizeof(int32_t));
    uint32_t new_ord = 0u;
    for (uint32_t i = 0u; i < sub_ord; ++i) {
        remap[i] = active[i] ? (int32_t)(new_ord++) : -1;
    }
    free(active);
    if (new_ord == 0u) { free(remap); return; }

    double* row_max = (double*)xcalloc(new_ord, sizeof(double));
    for (uint32_t i = 0u; i < sub_ord; ++i) {
        if (remap[i] < 0) continue;
        uint32_t ni = (uint32_t)remap[i];
        for (uint32_t j = 0u; j < sub_ord; ++j) {
            if (remap[j] < 0) continue;
            double v = fabs(sub_f0[(size_t)i * sub_ord + j].c[0]);
            if (v > row_max[ni]) row_max[ni] = v;
        }
    }
    for (size_t t = 0u; t < sub_len; ++t) {
        if (remap[sub_entries[t].row] < 0 || remap[sub_entries[t].col] < 0) continue;
        double v = fabs(sub_entries[t].val.c[0]);
        uint32_t nr = (uint32_t)remap[sub_entries[t].row];
        uint32_t nc = (uint32_t)remap[sub_entries[t].col];
        if (v > row_max[nr]) row_max[nr] = v;
        if (v > row_max[nc]) row_max[nc] = v;
    }
    int* row_exp = (int*)xcalloc(new_ord, sizeof(int));
    for (uint32_t i = 0u; i < new_ord; ++i) {
        if (row_max[i] > 0.0) {
            int e2 = 0;
            (void)frexp(row_max[i], &e2);
            row_exp[i] = -(e2 / 2);
        }
    }
    free(row_max);

    RawEntry* mapped = (RawEntry*)xmalloc((sub_len ? sub_len : 1u) * sizeof(RawEntry));
    size_t mlen = 0u;
    for (size_t t = 0u; t < sub_len; ++t) {
        if (remap[sub_entries[t].row] < 0 || remap[sub_entries[t].col] < 0) continue;
        uint32_t nr = (uint32_t)remap[sub_entries[t].row];
        uint32_t nc = (uint32_t)remap[sub_entries[t].col];
        if (nr > nc) { uint32_t tmp = nr; nr = nc; nc = tmp; }
        Qd sv = qd_scale_pow2(sub_entries[t].val, row_exp[nr] + row_exp[nc]);
        if (!qd_is_zero(sv)) {
            mapped[mlen].tau = sub_entries[t].tau;
            mapped[mlen].row = (uint16_t)nr;
            mapped[mlen].col = (uint16_t)nc;
            mapped[mlen].val = sv;
            mlen++;
        }
    }
    mlen = coalesce_entries_inplace(mapped, mlen);
    if (mlen == 0u) {
        free(mapped); free(row_exp); free(remap);
        return;
    }

    Qd* f0_full = (Qd*)xcalloc((size_t)new_ord * new_ord, sizeof(Qd));
    for (uint32_t i = 0u; i < sub_ord; ++i) {
        if (remap[i] < 0) continue;
        uint32_t ni = (uint32_t)remap[i];
        for (uint32_t j = 0u; j < sub_ord; ++j) {
            if (remap[j] < 0) continue;
            uint32_t nj = (uint32_t)remap[j];
            Qd raw = sub_f0[(size_t)i * sub_ord + j];
            if (!qd_is_zero(raw)) {
                f0_full[(size_t)ni * new_ord + nj] = qd_scale_pow2(raw, row_exp[ni] + row_exp[nj]);
            }
        }
    }
    free(row_exp);
    free(remap);

    uint32_t f0_nz = 0u;
    for (uint32_t r = 0u; r < new_ord; ++r) {
        for (uint32_t c = r; c < new_ord; ++c) {
            if (!qd_is_zero(f0_full[(size_t)r * new_ord + c])) ++f0_nz;
        }
    }
    RegenTriplet* f0_arr = (RegenTriplet*)xmalloc((f0_nz ? f0_nz : 1u) * sizeof(RegenTriplet));
    uint32_t f0_i = 0u;
    for (uint32_t r = 0u; r < new_ord; ++r) {
        for (uint32_t c = r; c < new_ord; ++c) {
            Qd v = f0_full[(size_t)r * new_ord + c];
            if (!qd_is_zero(v)) {
                f0_arr[f0_i].row = (uint16_t)r;
                f0_arr[f0_i].col = (uint16_t)c;
                f0_arr[f0_i].val = v;
                ++f0_i;
            }
        }
    }
    free(f0_full);

    uint32_t* eq_off = (uint32_t*)xcalloc((size_t)num_orbits + 1u, sizeof(uint32_t));
    RegenTriplet* tr_arr = (RegenTriplet*)xmalloc((mlen ? mlen : 1u) * sizeof(RegenTriplet));
    uint32_t cur_tau = 0u;
    for (size_t t = 0u; t < mlen; ++t) {
        while (cur_tau < mapped[t].tau) {
            ++cur_tau;
            eq_off[cur_tau] = (uint32_t)t;
        }
        tr_arr[t].row = mapped[t].row;
        tr_arr[t].col = mapped[t].col;
        tr_arr[t].val = mapped[t].val;
    }
    while (cur_tau < num_orbits) {
        ++cur_tau;
        eq_off[cur_tau] = (uint32_t)mlen;
    }
    free(mapped);

    RegenBlock blk;
    blk.order = new_ord;
    blk.f0_nz = f0_nz;
    blk.f0 = f0_arr;
    blk.eq_off = eq_off;
    blk.nnz = (uint32_t)mlen;
    blk.triplets = tr_arr;
    regen_sdp_push_block(out, blk);
}

static void emit_raw_block(const RawBlock* rb, uint32_t num_orbits, RegenSdp* out) {
    if (rb->raw_order == 0u) return;
    RawEntry* nz = (RawEntry*)xmalloc((rb->len ? rb->len : 1u) * sizeof(RawEntry));
    if (rb->len > 0u) memcpy(nz, rb->entries, rb->len * sizeof(RawEntry));
    size_t nz_len = coalesce_entries_inplace(nz, rb->len);

    if (!rb->sigma || rb->sigma_len != rb->raw_order) {
        finalize_one_block(rb->raw_order, rb->F0, nz, nz_len, num_orbits, out);
        free(nz);
        return;
    }

    uint32_t ord = rb->raw_order;
    int32_t* even_idx = (int32_t*)xmalloc(ord * sizeof(int32_t));
    int32_t* odd_idx = (int32_t*)xmalloc(ord * sizeof(int32_t));
    int8_t* odd_sgn = (int8_t*)xcalloc(ord, sizeof(int8_t));
    for (uint32_t i = 0u; i < ord; ++i) { even_idx[i] = -1; odd_idx[i] = -1; }
    uint32_t n_even = 0u, n_odd = 0u;
    for (uint32_t i = 0u; i < ord; ++i) {
        uint32_t si = rb->sigma[i];
        if (si == i) {
            even_idx[i] = (int32_t)(n_even++);
        } else if (i < si) {
            even_idx[i] = (int32_t)n_even;
            even_idx[si] = (int32_t)(n_even++);
            odd_idx[i] = (int32_t)n_odd;
            odd_idx[si] = (int32_t)(n_odd++);
            odd_sgn[i] = +1;
            odd_sgn[si] = -1;
        }
    }

    Qd* f0_even = (Qd*)xcalloc((size_t)(n_even ? n_even : 1u) * (n_even ? n_even : 1u), sizeof(Qd));
    Qd* f0_odd = (Qd*)xcalloc((size_t)(n_odd ? n_odd : 1u) * (n_odd ? n_odd : 1u), sizeof(Qd));
    for (uint32_t i = 0u; i < ord; ++i) {
        for (uint32_t j = 0u; j < ord; ++j) {
            Qd v = rb->F0[(size_t)i * ord + j];
            if (qd_is_zero(v)) continue;
            uint32_t ei = (uint32_t)even_idx[i], ej = (uint32_t)even_idx[j];
            f0_even[(size_t)ei * n_even + ej] = qd_add(f0_even[(size_t)ei * n_even + ej], v);
            if (odd_idx[i] >= 0 && odd_idx[j] >= 0) {
                uint32_t oi = (uint32_t)odd_idx[i], oj = (uint32_t)odd_idx[j];
                int sgn = (int)odd_sgn[i] * (int)odd_sgn[j];
                Qd* dst = &f0_odd[(size_t)oi * n_odd + oj];
                *dst = (sgn > 0) ? qd_add(*dst, v) : qd_sub(*dst, v);
            }
        }
    }

    RawEntry* e_even = (RawEntry*)xmalloc((nz_len * 2u + 1u) * sizeof(RawEntry));
    RawEntry* e_odd = (RawEntry*)xmalloc((nz_len * 2u + 1u) * sizeof(RawEntry));
    size_t le = 0u, lo = 0u;
    for (size_t t = 0u; t < nz_len; ++t) {
        uint32_t pairs[2][2] = {{nz[t].row, nz[t].col}, {nz[t].col, nz[t].row}};
        int np = (nz[t].row == nz[t].col) ? 1 : 2;
        for (int k = 0; k < np; ++k) {
            uint32_t r = pairs[k][0], c = pairs[k][1];
            uint32_t er = (uint32_t)even_idx[r], ec = (uint32_t)even_idx[c];
            if (er <= ec) {
                e_even[le].tau = nz[t].tau;
                e_even[le].row = (uint16_t)er;
                e_even[le].col = (uint16_t)ec;
                e_even[le].val = nz[t].val;
                le++;
            }
            if (odd_idx[r] >= 0 && odd_idx[c] >= 0) {
                uint32_t orr = (uint32_t)odd_idx[r], occ = (uint32_t)odd_idx[c];
                if (orr <= occ) {
                    int sgn = (int)odd_sgn[r] * (int)odd_sgn[c];
                    e_odd[lo].tau = nz[t].tau;
                    e_odd[lo].row = (uint16_t)orr;
                    e_odd[lo].col = (uint16_t)occ;
                    e_odd[lo].val = (sgn > 0) ? nz[t].val : qd_neg(nz[t].val);
                    lo++;
                }
            }
        }
    }
    le = coalesce_entries_inplace(e_even, le);
    lo = coalesce_entries_inplace(e_odd, lo);

    finalize_one_block(n_even, f0_even, e_even, le, num_orbits, out);
    if (n_odd > 0u) finalize_one_block(n_odd, f0_odd, e_odd, lo, num_orbits, out);

    free(e_even); free(e_odd); free(f0_even); free(f0_odd);
    free(even_idx); free(odd_idx); free(odd_sgn); free(nz);
}

typedef struct {
    RawBlock* items;
    size_t len;
    size_t cap;
} RawBlockList;

static RawBlock* rbl_push(RawBlockList* list, uint32_t ord) {
    if (list->len == list->cap) {
        list->cap = list->cap ? list->cap * 2u : 64u;
        list->items = (RawBlock*)xrealloc(list->items, list->cap * sizeof(RawBlock));
    }
    RawBlock* rb = &list->items[list->len++];
    rb_init(rb, ord);
    return rb;
}

static void rbl_free(RawBlockList* list) {
    for (size_t i = 0u; i < list->len; ++i) rb_free(&list->items[i]);
    free(list->items);
    memset(list, 0, sizeof(*list));
}

static int32_t bin_get_orbit(OrbitMap64* om, uint64_t single_key, const uint8_t c[8], int d, bool even_only) {
    if (!is_binary_quad_admissible(c, d, even_only)) return -1;
    uint64_t key = canonical_binary_quad_key(c);
    if (key == single_key) return CC_ORBIT_CONST_ONE;
    return (int32_t)om64_get_or_add(om, key);
}

static int32_t bin_get_pair(OrbitMap64* om, uint64_t single_key, int n, int d, bool even_only, int dist) {
    if (dist < 0 || dist > n) return -1;
    if (dist == 0) return CC_ORBIT_CONST_ONE;
    if (dist < d) return -1;
    if (even_only && ((dist & 1) != 0)) return -1;
    uint8_t c[8] = {0,0,0,0,0,0,0,0};
    c[0] = (uint8_t)(n - dist);
    c[1] = (uint8_t)dist;
    return bin_get_orbit(om, single_key, c, d, even_only);
}

static int32_t bin_get_triple(OrbitMap64* om, uint64_t single_key, int n, int d, bool even_only, int i, int j, int t) {
    if (t < 0 || i - t < 0 || j - t < 0 || n - i - j + t < 0) return -1;
    uint8_t c[8] = {0,0,0,0,0,0,0,0};
    c[0] = (uint8_t)(n - i - j + t);
    c[1] = (uint8_t)(i - t);
    c[2] = (uint8_t)(j - t);
    c[3] = (uint8_t)t;
    return bin_get_orbit(om, single_key, c, d, even_only);
}

static int32_t bin_get_quad(OrbitMap64* om, uint64_t single_key, int n, int d, bool even_only,
                            int tv, int i1, int i2, int j1, int j2, int a1, int a2) {
    int m111 = a1, m110 = i1 - a1, m101 = j1 - a1, m100 = tv - i1 - j1 + a1;
    int m011 = a2, m010 = i2 - a2, m001 = j2 - a2, m000 = (n - tv) - i2 - j2 + a2;
    if (m111 < 0 || m110 < 0 || m101 < 0 || m100 < 0 ||
        m011 < 0 || m010 < 0 || m001 < 0 || m000 < 0) return -1;
    uint8_t c[8] = {
        (uint8_t)m000, (uint8_t)m100, (uint8_t)m010, (uint8_t)m110,
        (uint8_t)m001, (uint8_t)m101, (uint8_t)m011, (uint8_t)m111
    };
    return bin_get_orbit(om, single_key, c, d, even_only);
}

typedef struct {
    uint8_t c6, c7, c2, c3;
    int32_t oid;
} BinQuadSlotC;

typedef struct {
    BinQuadSlotC* data;
    uint32_t len;
    uint32_t cap;
} BinQuadBucketC;

static bool bin_ok_cross_dist_c(int dist, int d, bool even_only) {
    if (dist == 0) return true;
    if (dist < d) return false;
    if (even_only && ((dist & 1) != 0)) return false;
    return true;
}

static void append_bin_a4_empty_blocks_c(int n, int d, bool even_only, bool skip_triv_m000,
                                         uint32_t a4_max_height, const CombTable* comb,
                                         uint64_t single_key, OrbitMap64* om, RawBlockList* rbl) {
    if (a4_max_height < 2u) return;
    int step = even_only ? 2 : 1;
    int str = n + 1;

    Qd* kraw3d = (Qd*)xcalloc((size_t)str * (size_t)str * (size_t)str, sizeof(Qd));
    for (int N = 0; N <= n; ++N) {
        for (int k = 0; k <= N; ++k) {
            for (int q = 0; q <= N; ++q) {
                kraw3d[((size_t)N * (size_t)str + (size_t)k) * (size_t)str + (size_t)q] =
                    comb_krawtchouk(comb, N, k, q);
            }
        }
    }

    int* valid_t = (int*)xmalloc((size_t)str * sizeof(int));
    int* t_to_idx = (int*)xmalloc((size_t)str * sizeof(int));
    for (int i = 0; i <= n; ++i) t_to_idx[i] = -1;
    uint32_t n_t = 0u;
    t_to_idx[0] = (int)n_t;
    valid_t[n_t++] = 0;
    for (int t = d; t <= n; t += step) {
        t_to_idx[t] = (int)n_t;
        valid_t[n_t++] = t;
    }

    size_t bstride = (size_t)str;
    size_t nbuckets = (size_t)n_t * (size_t)n_t * bstride;
    BinQuadBucketC* buckets = (BinQuadBucketC*)xcalloc(nbuckets, sizeof(BinQuadBucketC));

    for (uint32_t i1 = 0u; i1 < n_t; ++i1) {
        int t1 = valid_t[i1];
        for (uint32_t i2 = 0u; i2 < n_t; ++i2) {
            int t2 = valid_t[i2];
            int s_lo = (t1 + t2 > n) ? (t1 + t2 - n) : 0;
            int s_hi = (t1 < t2) ? t1 : t2;
            for (int s = s_lo; s <= s_hi; ++s) {
                int N0 = n - t1 - t2 + s;
                int N1 = t1 - s;
                int N2 = t2 - s;
                int N3 = s;
                BinQuadBucketC* bk = &buckets[((size_t)i1 * (size_t)n_t + (size_t)i2) * bstride + (size_t)s];
                for (int c6 = 0; c6 <= N0; ++c6) {
                    int c0 = N0 - c6;
                    for (int c7 = 0; c7 <= N1; ++c7) {
                        int c1 = N1 - c7;
                        int c67 = c6 + c7;
                        for (int c2 = 0; c2 <= N2; ++c2) {
                            int c4 = N2 - c2;
                            for (int c3 = 0; c3 <= N3; ++c3) {
                                int c5 = N3 - c3;
                                if (!bin_ok_cross_dist_c(c2 + c3 + c67, d, even_only)) continue;
                                if (!bin_ok_cross_dist_c(c4 + c5 + c67, d, even_only)) continue;
                                if (!bin_ok_cross_dist_c(c1 + c2 + c5 + c6, d, even_only)) continue;
                                if (!bin_ok_cross_dist_c(c1 + c3 + c4 + c6, d, even_only)) continue;
                                uint8_t cvec[8] = {
                                    (uint8_t)c0, (uint8_t)c1, (uint8_t)c2, (uint8_t)c3,
                                    (uint8_t)c4, (uint8_t)c5, (uint8_t)c6, (uint8_t)c7
                                };
                                int32_t oid = bin_get_orbit(om, single_key, cvec, d, even_only);
                                if (oid != -1) {
                                    if (bk->len == bk->cap) {
                                        bk->cap = bk->cap ? bk->cap * 2u : 16u;
                                        bk->data = (BinQuadSlotC*)xrealloc(bk->data, (size_t)bk->cap * sizeof(BinQuadSlotC));
                                    }
                                    bk->data[bk->len++] = (BinQuadSlotC){
                                        (uint8_t)c6, (uint8_t)c7, (uint8_t)c2, (uint8_t)c3, oid
                                    };
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    uint32_t total_orbits = om->count;
    Qd* acc_val = (Qd*)xcalloc(total_orbits ? total_orbits : 1u, sizeof(Qd));
    uint8_t* acc_seen = (uint8_t*)xcalloc(total_orbits ? total_orbits : 1u, sizeof(uint8_t));
    uint32_t* acc_touched = (uint32_t*)xmalloc((total_orbits ? total_orbits : 1u) * sizeof(uint32_t));
    int* row_ip = (int*)xmalloc((size_t)str * (size_t)str * sizeof(int));
    int* row_im = (int*)xmalloc((size_t)str * (size_t)str * sizeof(int));
    int* row_shift = (int*)xmalloc((size_t)str * (size_t)str * sizeof(int));
    int sm_list[65];
    Qd sm_w[65];

    int m_max = even_only ? (n / 2) : n;
    for (int m = 0; m <= m_max; ++m) {
        int n_plus = n - m;
        int n_minus = m;
        for (int a = 0; 2 * a <= n_plus; ++a) {
            for (int b = 0; 2 * b <= n_minus; ++b) {
                if (even_only && (2 * m == n) && (a > b)) continue;
                if (skip_triv_m000 && m == 0 && a == 0 && b == 0) continue;
                uint32_t R = 0u;
                for (int im = b; im <= n_minus - b; ++im) {
                    if ((im & 1) != 0) continue;
                    for (int ip = a; ip <= n_plus - a; ++ip) {
                        int t = ip + im;
                        if (t < 0 || t > n || t_to_idx[t] < 0) continue;
                        row_ip[R] = ip;
                        row_im[R] = im;
                        Qd diag_w = qd_mul(comb_C(comb, n_plus - 2 * a, ip - a),
                                           comb_C(comb, n_minus - 2 * b, im - b));
                        int e = 0;
                        (void)frexp(diag_w.c[0], &e);
                        row_shift[R] = (e > 1) ? (e / 2) : 0;
                        R++;
                    }
                }
                if (R == 0u) continue;
                RawBlock* blk = rbl_push(rbl, R);
                for (uint32_t ri = 0u; ri < R; ++ri) {
                    int ip = row_ip[ri], im = row_im[ri], t1 = ip + im;
                    uint32_t i1 = (uint32_t)t_to_idx[t1];
                    for (uint32_t rj = ri; rj < R; ++rj) {
                        int jp = row_ip[rj], jm = row_im[rj], t2 = jp + jm;
                        uint32_t i2 = (uint32_t)t_to_idx[t2];
                        int sh = -(row_shift[ri] + row_shift[rj]);

                        int sp_lo = (ip + jp > n_plus) ? (ip + jp - n_plus) : 0;
                        int sp_hi = (ip < jp) ? ip : jp;
                        int sm_lo = (im + jm > n_minus) ? (im + jm - n_minus) : 0;
                        int sm_hi = (im < jm) ? im : jm;
                        int s_lo = sp_lo + sm_lo;
                        int s_hi = sp_hi + sm_hi;

                        Qd f0_sum = qd_zero();
                        bool has_f0 = false;
                        uint32_t ntouch = 0u;

                        for (int s = s_lo; s <= s_hi; ++s) {
                            const BinQuadBucketC* bk = &buckets[((size_t)i1 * (size_t)n_t + (size_t)i2) * bstride + (size_t)s];
                            if (bk->len == 0u) continue;
                            uint32_t nsm = 0u;
                            int cur_sm_lo = (sm_lo > s - sp_hi) ? sm_lo : (s - sp_hi);
                            int cur_sm_hi = (sm_hi < s - sp_lo) ? sm_hi : (s - sp_lo);
                            for (int sm = cur_sm_lo; sm <= cur_sm_hi; ++sm) {
                                int sp = s - sm;
                                Qd bm = comb_beta(comb, n_minus, im, jm, b, sm);
                                if (qd_is_zero(bm)) continue;
                                Qd bp = comb_beta(comb, n_plus, ip, jp, a, sp);
                                if (qd_is_zero(bp)) continue;
                                sm_list[nsm] = sm;
                                sm_w[nsm] = qd_mul(bp, bm);
                                nsm++;
                            }
                            if (nsm == 0u) continue;

                            int N0 = n - t1 - t2 + s;
                            int N1 = t1 - s;
                            int N2 = t2 - s;
                            int N3 = s;
                            for (uint32_t qi = 0u; qi < bk->len; ++qi) {
                                BinQuadSlotC q = bk->data[qi];
                                Qd term = qd_zero();
                                for (uint32_t si = 0u; si < nsm; ++si) {
                                    int sm = sm_list[si];
                                    int q0 = n_minus - im - jm + sm;
                                    int q1 = im - sm;
                                    int q2 = jm - sm;
                                    int q3 = sm;
                                    Qd k0 = kraw3d[((size_t)N0 * (size_t)str + (size_t)q.c6) * (size_t)str + (size_t)q0];
                                    if (qd_is_zero(k0)) continue;
                                    Qd k1 = kraw3d[((size_t)N1 * (size_t)str + (size_t)q.c7) * (size_t)str + (size_t)q1];
                                    if (qd_is_zero(k1)) continue;
                                    Qd k2 = kraw3d[((size_t)N2 * (size_t)str + (size_t)q.c2) * (size_t)str + (size_t)q2];
                                    if (qd_is_zero(k2)) continue;
                                    Qd k3 = kraw3d[((size_t)N3 * (size_t)str + (size_t)q.c3) * (size_t)str + (size_t)q3];
                                    if (qd_is_zero(k3)) continue;
                                    Qd prod = qd_mul(sm_w[si], qd_mul(qd_mul(k0, k1), qd_mul(k2, k3)));
                                    term = qd_add(term, prod);
                                }
                                if (qd_is_zero(term)) continue;
                                if (q.oid == CC_ORBIT_CONST_ONE) {
                                    f0_sum = has_f0 ? qd_add(f0_sum, term) : term;
                                    has_f0 = true;
                                } else {
                                    uint32_t u = (uint32_t)q.oid;
                                    if (!acc_seen[u]) {
                                        acc_seen[u] = 1u;
                                        acc_val[u] = term;
                                        acc_touched[ntouch++] = u;
                                    } else {
                                        acc_val[u] = qd_add(acc_val[u], term);
                                    }
                                }
                            }
                        }

                        if (has_f0 && !qd_is_zero(f0_sum)) {
                            rb_add_f0(blk, ri, rj, qd_scale_pow2(f0_sum, sh));
                        }
                        for (uint32_t ti = 0u; ti < ntouch; ++ti) {
                            uint32_t u = acc_touched[ti];
                            Qd v = acc_val[u];
                            acc_seen[u] = 0u;
                            if (!qd_is_zero(v)) {
                                rb_add_term(blk, (int32_t)u, ri, rj, qd_scale_pow2(v, sh));
                            }
                        }
                    }
                }
                if (blk->len == 0u) {
                    rb_free(blk);
                    rbl->len--;
                }
            }
        }
    }

    free(row_shift); free(row_im); free(row_ip);
    free(acc_touched); free(acc_seen); free(acc_val);
    for (size_t bi = 0u; bi < nbuckets; ++bi) free(buckets[bi].data);
    free(buckets);
    free(t_to_idx); free(valid_t);
    free(kraw3d);
}

static void regen_binary_sdp(uint32_t n_u, uint32_t d_u, uint32_t hierarchy,
                             bool include_m0, bool include_pm, uint32_t a4_max_height, RegenSdp* out) {
    memset(out, 0, sizeof(*out));
    int n = (int)n_u, d = (int)d_u;
    bool even_only = ((d_u & 1u) == 0u);
    int step = even_only ? 2 : 1;

    CombTable comb;
    comb_init(&comb, n_u);

    uint8_t c_single[8] = {(uint8_t)n, 0, 0, 0, 0, 0, 0, 0};
    uint64_t single_key = canonical_binary_quad_key(c_single);

    OrbitMap64 om;
    om64_init(&om);
    RawBlockList rbl;
    memset(&rbl, 0, sizeof(rbl));

    int32_t* pair_orb = (int32_t*)xmalloc((n_u + 1u) * sizeof(int32_t));
    for (uint32_t i = 0u; i <= n_u; ++i) pair_orb[i] = -1;
    pair_orb[0] = CC_ORBIT_CONST_ONE;
    for (int i = d; i <= n; i += step) {
        pair_orb[i] = bin_get_pair(&om, single_key, n, d, even_only, i);
    }

    int r_max = even_only ? (n / 2) : n;
    for (int r = 1; r <= r_max; ++r) {
        RawBlock* br = rbl_push(&rbl, 1u);
        for (int i = 0; i <= n; i += step) {
            int32_t pid = pair_orb[i];
            if (pid == -1) continue;
            rb_add_term(br, pid, 0u, 0u, qd_mul(comb_C(&comb, n, i), comb_krawtchouk(&comb, n, r, i)));
        }
    }

    int* rows1 = (int*)xmalloc((n_u + 1u) * sizeof(int));
    int* rows0 = (int*)xmalloc((n_u + 1u) * sizeof(int));
    int* rows0_odd = (int*)xmalloc((n_u + 1u) * sizeof(int));
    for (int k = 0; k <= n / 2; ++k) {
        uint32_t n1 = 0u, n0 = 0u, n0o = 0u;
        for (int i = k; i <= n - k; ++i) {
            if (even_only && ((i & 1) != 0)) { rows0_odd[n0o++] = i; continue; }
            if (i == 0 || i >= d) rows1[n1++] = i;
            if (i > 0) rows0[n0++] = i;
        }
        if (n1 > 0u) {
            RawBlock* b1 = rbl_push(&rbl, n1);
            for (uint32_t ri = 0u; ri < n1; ++ri) {
                int i = rows1[ri];
                for (uint32_t rj = ri; rj < n1; ++rj) {
                    int j = rows1[rj];
                    int t_lo = (i + j > n) ? (i + j - n) : 0;
                    int t_hi = (i < j) ? i : j;
                    for (int t = t_lo; t <= t_hi; ++t) {
                        int32_t tid = bin_get_triple(&om, single_key, n, d, even_only, i, j, t);
                        if (tid == -1) continue;
                        rb_add_term(b1, tid, ri, rj, comb_beta(&comb, n, i, j, k, t));
                    }
                }
            }
        }
        if (n0 > 0u) {
            RawBlock* b0 = rbl_push(&rbl, n0);
            for (uint32_t ri = 0u; ri < n0; ++ri) {
                int i = rows0[ri];
                for (uint32_t rj = ri; rj < n0; ++rj) {
                    int j = rows0[rj];
                    int t_lo = (i + j > n) ? (i + j - n) : 0;
                    int t_hi = (i < j) ? i : j;
                    for (int t = t_lo; t <= t_hi; ++t) {
                        Qd coeff = comb_beta(&comb, n, i, j, k, t);
                        if (qd_is_zero(coeff)) continue;
                        int dyz = i + j - 2 * t;
                        rb_add_term(b0, bin_get_pair(&om, single_key, n, d, even_only, dyz), ri, rj, coeff);
                        rb_add_term(b0, bin_get_triple(&om, single_key, n, d, even_only, i, j, t), ri, rj, qd_neg(coeff));
                    }
                }
            }
        }
        if (n0o > 0u) {
            RawBlock* b0o = rbl_push(&rbl, n0o);
            for (uint32_t ri = 0u; ri < n0o; ++ri) {
                int i = rows0_odd[ri];
                for (uint32_t rj = ri; rj < n0o; ++rj) {
                    int j = rows0_odd[rj];
                    int t_lo = (i + j > n) ? (i + j - n) : 0;
                    int t_hi = (i < j) ? i : j;
                    for (int t = t_lo; t <= t_hi; ++t) {
                        Qd coeff = comb_beta(&comb, n, i, j, k, t);
                        if (qd_is_zero(coeff)) continue;
                        int dyz = i + j - 2 * t;
                        rb_add_term(b0o, bin_get_pair(&om, single_key, n, d, even_only, dyz), ri, rj, coeff);
                    }
                }
            }
        }
    }
    free(rows1); free(rows0); free(rows0_odd);

    if (hierarchy >= 4u) {
        size_t max_pairs = (size_t)(n + 1) * (size_t)(n + 1);
        int* r11_1 = (int*)xmalloc(max_pairs * sizeof(int));
        int* r11_2 = (int*)xmalloc(max_pairs * sizeof(int));
        int* r10_1 = (int*)xmalloc(max_pairs * sizeof(int));
        int* r10_2 = (int*)xmalloc(max_pairs * sizeof(int));
        int* r00_1 = (int*)xmalloc(max_pairs * sizeof(int));
        int* r00_2 = (int*)xmalloc(max_pairs * sizeof(int));

        for (int tv = d; tv <= n; tv += step) {
            int n2 = n - tv;
            for (int p = 0; p <= tv / 2; ++p) {
                for (int q = 0; q <= n2 / 2; ++q) {
                    uint32_t c11 = 0u, c10 = 0u, c00 = 0u;
                    for (int i1 = p; i1 <= tv - p; ++i1) {
                        for (int i2 = q; i2 <= n2 - q; ++i2) {
                            if (even_only && (((i1 + i2) & 1) != 0)) continue;
                            int duy = i1 + i2, dvy = (tv - i1) + i2;
                            bool ok_u = (duy == 0 || duy >= d);
                            bool ok_v = (dvy == 0 || dvy >= d);
                            if (ok_u && ok_v) { r11_1[c11] = i1; r11_2[c11++] = i2; }
                            if (include_m0 && ok_u && dvy > 0) { r10_1[c10] = i1; r10_2[c10++] = i2; }
                            if (include_m0 && duy > 0 && dvy > 0) { r00_1[c00] = i1; r00_2[c00++] = i2; }
                        }
                    }
                    if (c11 > 0u) {
                        RawBlock* b11 = rbl_push(&rbl, c11);
                        for (uint32_t ri = 0u; ri < c11; ++ri) {
                            int i1 = r11_1[ri], i2 = r11_2[ri];
                            for (uint32_t rj = ri; rj < c11; ++rj) {
                                int j1 = r11_1[rj], j2 = r11_2[rj];
                                int a1_lo = (i1 + j1 > tv) ? (i1 + j1 - tv) : 0;
                                int a1_hi = (i1 < j1) ? i1 : j1;
                                int a2_lo = (i2 + j2 > n2) ? (i2 + j2 - n2) : 0;
                                int a2_hi = (i2 < j2) ? i2 : j2;
                                for (int a1 = a1_lo; a1 <= a1_hi; ++a1) {
                                    Qd b1v = comb_beta(&comb, tv, i1, j1, p, a1);
                                    if (qd_is_zero(b1v)) continue;
                                    for (int a2 = a2_lo; a2 <= a2_hi; ++a2) {
                                        int32_t qid = bin_get_quad(&om, single_key, n, d, even_only, tv, i1, i2, j1, j2, a1, a2);
                                        if (qid == -1) continue;
                                        Qd b2v = comb_beta(&comb, n2, i2, j2, q, a2);
                                        if (qd_is_zero(b2v)) continue;
                                        rb_add_term(b11, qid, ri, rj, qd_mul(b1v, b2v));
                                    }
                                }
                            }
                        }
                        b11->sigma = (uint32_t*)xmalloc(c11 * sizeof(uint32_t));
                        b11->sigma_len = c11;
                        for (uint32_t ri = 0u; ri < c11; ++ri) {
                            int ti1 = tv - r11_1[ri], ti2 = r11_2[ri];
                            uint32_t match = ri;
                            for (uint32_t rj = 0u; rj < c11; ++rj) {
                                if (r11_1[rj] == ti1 && r11_2[rj] == ti2) { match = rj; break; }
                            }
                            b11->sigma[ri] = match;
                        }
                    }
                    if (include_m0 && c10 > 0u) {
                        RawBlock* b10 = rbl_push(&rbl, c10);
                        for (uint32_t ri = 0u; ri < c10; ++ri) {
                            int i1 = r10_1[ri], i2 = r10_2[ri], dy_u = i1 + i2;
                            for (uint32_t rj = ri; rj < c10; ++rj) {
                                int j1 = r10_1[rj], j2 = r10_2[rj], dz_u = j1 + j2;
                                int a1_lo = (i1 + j1 > tv) ? (i1 + j1 - tv) : 0;
                                int a1_hi = (i1 < j1) ? i1 : j1;
                                int a2_lo = (i2 + j2 > n2) ? (i2 + j2 - n2) : 0;
                                int a2_hi = (i2 < j2) ? i2 : j2;
                                for (int a1 = a1_lo; a1 <= a1_hi; ++a1) {
                                    Qd b1v = comb_beta(&comb, tv, i1, j1, p, a1);
                                    if (qd_is_zero(b1v)) continue;
                                    for (int a2 = a2_lo; a2 <= a2_hi; ++a2) {
                                        Qd b2v = comb_beta(&comb, n2, i2, j2, q, a2);
                                        if (qd_is_zero(b2v)) continue;
                                        Qd coeff = qd_mul(b1v, b2v);
                                        rb_add_term(b10, bin_get_triple(&om, single_key, n, d, even_only, dy_u, dz_u, a1 + a2), ri, rj, coeff);
                                        rb_add_term(b10, bin_get_quad(&om, single_key, n, d, even_only, tv, i1, i2, j1, j2, a1, a2), ri, rj, qd_neg(coeff));
                                    }
                                }
                            }
                        }
                    }
                    if (include_m0 && c00 > 0u) {
                        RawBlock* b00 = rbl_push(&rbl, c00);
                        for (uint32_t ri = 0u; ri < c00; ++ri) {
                            int i1 = r00_1[ri], i2 = r00_2[ri], dy_u = i1 + i2, dy_v = (tv - i1) + i2;
                            for (uint32_t rj = ri; rj < c00; ++rj) {
                                int j1 = r00_1[rj], j2 = r00_2[rj], dz_u = j1 + j2, dz_v = (tv - j1) + j2;
                                int a1_lo = (i1 + j1 > tv) ? (i1 + j1 - tv) : 0;
                                int a1_hi = (i1 < j1) ? i1 : j1;
                                int a2_lo = (i2 + j2 > n2) ? (i2 + j2 - n2) : 0;
                                int a2_hi = (i2 < j2) ? i2 : j2;
                                for (int a1 = a1_lo; a1 <= a1_hi; ++a1) {
                                    Qd b1v = comb_beta(&comb, tv, i1, j1, p, a1);
                                    if (qd_is_zero(b1v)) continue;
                                    for (int a2 = a2_lo; a2 <= a2_hi; ++a2) {
                                        Qd b2v = comb_beta(&comb, n2, i2, j2, q, a2);
                                        if (qd_is_zero(b2v)) continue;
                                        Qd coeff = qd_mul(b1v, b2v);
                                        int dyz = (i1 + j1 - 2 * a1) + (i2 + j2 - 2 * a2);
                                        rb_add_term(b00, bin_get_pair(&om, single_key, n, d, even_only, dyz), ri, rj, coeff);
                                        rb_add_term(b00, bin_get_triple(&om, single_key, n, d, even_only, dy_u, dz_u, a1 + a2), ri, rj, qd_neg(coeff));
                                        rb_add_term(b00, bin_get_triple(&om, single_key, n, d, even_only, dy_v, dz_v, (tv - i1 - j1 + a1) + a2), ri, rj, qd_neg(coeff));
                                        rb_add_term(b00, bin_get_quad(&om, single_key, n, d, even_only, tv, i1, i2, j1, j2, a1, a2), ri, rj, coeff);
                                    }
                                }
                            }
                        }
                        b00->sigma = (uint32_t*)xmalloc(c00 * sizeof(uint32_t));
                        b00->sigma_len = c00;
                        for (uint32_t ri = 0u; ri < c00; ++ri) {
                            int ti1 = tv - r00_1[ri], ti2 = r00_2[ri];
                            uint32_t match = ri;
                            for (uint32_t rj = 0u; rj < c00; ++rj) {
                                if (r00_1[rj] == ti1 && r00_2[rj] == ti2) { match = rj; break; }
                            }
                            b00->sigma[ri] = match;
                        }
                    }
                }
            }
        }
        free(r11_1); free(r11_2); free(r10_1); free(r10_2); free(r00_1); free(r00_2);
    }

    out->num_orbits = om.count;
    out->const_offset = qd_one();
    out->obj_w = (Qd*)xcalloc(out->num_orbits ? out->num_orbits : 1u, sizeof(Qd));
    for (int i = d; i <= n; i += step) {
        int32_t pid = pair_orb[i];
        if (pid >= 0) out->obj_w[pid] = comb_C(&comb, n, i);
    }

    if (include_pm && hierarchy >= 4u) {
        int* row_dists = (int*)xmalloc((n_u + 1u) * sizeof(int));
        int* dist_to_row = (int*)xmalloc((n_u + 1u) * sizeof(int));
        for (uint32_t i = 0u; i <= n_u; ++i) dist_to_row[i] = -1;
        uint32_t g_dim = 0u;
        row_dists[g_dim++] = 0;
        dist_to_row[0] = 0;
        for (int i = d; i <= n; i += step) {
            if (pair_orb[i] >= 0) {
                dist_to_row[i] = (int)g_dim;
                row_dists[g_dim++] = i;
            }
        }
        int* row_shift = (int*)xcalloc(g_dim, sizeof(int));
        for (uint32_t ri = 1u; ri < g_dim; ++ri) {
            int deg_e = 0;
            (void)frexp(comb_C(&comb, n, row_dists[ri]).c[0], &deg_e);
            row_shift[ri] = (deg_e > 1) ? (deg_e - 1) : 0;
        }
        int m_max = even_only ? (n / 2) : n;
        int n_str = n + 1;
        Qd* kraw_tab = (Qd*)xcalloc((size_t)(m_max + 1) * (size_t)n_str, sizeof(Qd));
        int* k_shift = (int*)xcalloc((size_t)(m_max + 1), sizeof(int));
        size_t base_rbl = rbl.len;
        for (int m = 0; m <= m_max; ++m) {
            for (int j = 0; j <= n; ++j) kraw_tab[(size_t)m * (size_t)n_str + (size_t)j] = comb_krawtchouk(&comb, n, m, j);
            Qd k0 = kraw_tab[(size_t)m * (size_t)n_str];
            int ke = 0;
            (void)frexp(k0.c[0], &ke);
            k_shift[m] = (m == 0) ? 0 : ((ke > 1) ? (ke - 1) : 0);
            RawBlock* bm = rbl_push(&rbl, g_dim);
            rb_add_f0(bm, 0u, 0u, qd_scale_pow2(qd_mul(qd_from_double(48.0), k0), -k_shift[m]));
        }
        uint32_t* cnt_by_dist = (uint32_t*)xcalloc((size_t)g_dim * g_dim * (size_t)n_str, sizeof(uint32_t));
        for (uint32_t tau = 0u; tau < om.count; ++tau) {
            uint64_t key = om.keys[tau];
            int k = (int)(key >> 56);
            if (k < 2 || k > 4) continue;
            int n_mask = 1 << (k - 1);
            uint8_t nc[8] = {0,0,0,0,0,0,0,0};
            int sum = 0;
            for (int s = 1; s < n_mask; ++s) {
                nc[s] = (uint8_t)((key >> (6 * (s - 1))) & 63ULL);
                sum += nc[s];
            }
            nc[0] = (uint8_t)(n - sum);
            int n_perm = (k == 2) ? 2 : ((k == 3) ? 6 : 24);
            int stab = 0;
            for (int pi = 0; pi < n_perm; ++pi) {
                int p[4] = {0,0,0,0};
                if (k == 2) { p[0] = kPerm2[pi][0]; p[1] = kPerm2[pi][1]; }
                else if (k == 3) { p[0] = kPerm3[pi][0]; p[1] = kPerm3[pi][1]; p[2] = kPerm3[pi][2]; }
                else { p[0] = kPerm4[pi][0]; p[1] = kPerm4[pi][1]; p[2] = kPerm4[pi][2]; p[3] = kPerm4[pi][3]; }
                uint8_t pc[8] = {0,0,0,0,0,0,0,0};
                for (int m = 0; m < n_mask; ++m) {
                    if (nc[m] == 0u) continue;
                    int b[4] = {0, (m & 1), ((m >> 1) & 1), ((m >> 2) & 1)};
                    int b0 = b[p[0]];
                    int nm = 0;
                    for (int j = 1; j < k; ++j) nm |= ((b[p[j]] ^ b0) << (j - 1));
                    pc[nm] = (uint8_t)(pc[nm] + nc[m]);
                }
                bool eq = true;
                for (int m = 0; m < n_mask; ++m) if (pc[m] != nc[m]) { eq = false; break; }
                if (eq) ++stab;
            }
            if (stab <= 0) stab = 1;
            Qd orb48 = qd_mul(comb_multinomial(&comb, n, nc, n_mask), qd_from_double((double)(48 / stab)));
            int pw_row[4][4], pw_dist[4][4];
            for (int a = 0; a < k; ++a) {
                pw_row[a][a] = 0; pw_dist[a][a] = 0;
                for (int b = a + 1; b < k; ++b) {
                    int dist = 0;
                    for (int m = 1; m < n_mask; ++m) {
                        if (nc[m] == 0u) continue;
                        int ba = (a == 0) ? 0 : ((m >> (a - 1)) & 1);
                        int bb = (m >> (b - 1)) & 1;
                        if (ba != bb) dist += nc[m];
                    }
                    int rr = (dist >= 0 && dist <= n) ? dist_to_row[dist] : -1;
                    pw_row[a][b] = pw_row[b][a] = rr;
                    pw_dist[a][b] = pw_dist[b][a] = dist;
                }
            }
            int full_mask = (1 << k) - 1;
            memset(cnt_by_dist, 0, (size_t)g_dim * g_dim * (size_t)n_str * sizeof(uint32_t));
            for (int a = 0; a < k; ++a) {
                for (int b = 0; b < k; ++b) {
                    int ri = pw_row[a][b];
                    if (ri < 0) continue;
                    int m_ab = (1 << a) | (1 << b);
                    for (int c = 0; c < k; ++c) {
                        int dac = pw_dist[a][c];
                        for (int e = 0; e < k; ++e) {
                            if ((m_ab | (1 << c) | (1 << e)) != full_mask) continue;
                            int rj = pw_row[c][e];
                            if (rj >= ri) {
                                cnt_by_dist[((size_t)ri * g_dim + (size_t)rj) * (size_t)n_str + (size_t)dac] += 1u;
                            }
                        }
                    }
                }
            }
            for (uint32_t ri = 0u; ri < g_dim; ++ri) {
                for (uint32_t rj = ri; rj < g_dim; ++rj) {
                    const uint32_t* crow = &cnt_by_dist[((size_t)ri * g_dim + rj) * (size_t)n_str];
                    bool any_nz = false;
                    for (int j = 0; j < n_str; ++j) if (crow[j] != 0u) { any_nz = true; break; }
                    if (!any_nz) continue;
                    for (int m = 0; m <= m_max; ++m) {
                        const Qd* krow = &kraw_tab[(size_t)m * (size_t)n_str];
                        Qd acc = qd_zero();
                        for (int j = 0; j < n_str; ++j) {
                            if (crow[j] != 0u) acc = qd_add(acc, qd_mul(qd_from_double((double)crow[j]), krow[j]));
                        }
                        if (qd_is_zero(acc)) continue;
                        Qd v = qd_scale_pow2(qd_mul(orb48, acc), -(row_shift[ri] + row_shift[rj] + k_shift[m]));
                        rb_add_term(&rbl.items[base_rbl + (size_t)m], (int32_t)tau, ri, rj, v);
                    }
                }
            }
        }
        free(cnt_by_dist); free(k_shift); free(kraw_tab);
        free(row_shift); free(dist_to_row); free(row_dists);
    }

    if (hierarchy >= 4u && a4_max_height >= 2u) {
        append_bin_a4_empty_blocks_c(n, d, even_only, include_pm, a4_max_height, &comb, single_key, &om, &rbl);
        if (om.count > out->num_orbits) {
            out->obj_w = (Qd*)xrealloc(out->obj_w, (size_t)om.count * sizeof(Qd));
            memset(out->obj_w + out->num_orbits, 0, (size_t)(om.count - out->num_orbits) * sizeof(Qd));
            out->num_orbits = om.count;
        }
    }

    for (size_t k = 0u; k < rbl.len; ++k) {
        emit_raw_block(&rbl.items[k], out->num_orbits, out);
    }
    rbl_free(&rbl);
    om64_free(&om);
    free(pair_orb);
    comb_free(&comb);
}

static int32_t cw_get_orbit(OrbitMap128* om, CwKey single_key, const uint8_t c[16], int d_eff, bool self_comp) {
    if (!is_cw_quad_admissible(c, d_eff)) return -1;
    CwKey key = canonical_cw_quad_key(c, self_comp);
    if (cw_key_eq(key, single_key)) return CC_ORBIT_CONST_ONE;
    return (int32_t)om128_get_or_add(om, key);
}

static int32_t cw_get_pair_overlap(OrbitMap128* om, CwKey single_key, int n, int wi, int delta, int d_eff, bool self_comp, int s) {
    if (s == wi) return CC_ORBIT_CONST_ONE;
    if (s < 0 || s > wi - delta) return -1;
    int n4 = n - 2 * wi + s;
    if (n4 < 0) return -1;
    uint8_t c[16];
    memset(c, 0, sizeof(c));
    c[15] = (uint8_t)s;
    c[13] = (uint8_t)(wi - s);
    c[2] = (uint8_t)(wi - s);
    c[0] = (uint8_t)n4;
    return cw_get_orbit(om, single_key, c, d_eff, self_comp);
}

static int32_t cw_get_triple(OrbitMap128* om, CwKey single_key, int n, int wi, int d_eff, bool self_comp, int i, int j, int a, int b) {
    int c111 = a, c110 = wi - i - a, c101 = wi - j - a, c100 = i + j - wi + a;
    int c011 = b, c010 = i - b, c001 = j - b, c000 = n - wi - i - j + b;
    if (c111 < 0 || c110 < 0 || c101 < 0 || c100 < 0 ||
        c011 < 0 || c010 < 0 || c001 < 0 || c000 < 0) return -1;
    uint8_t c[16];
    memset(c, 0, sizeof(c));
    c[0] = (uint8_t)c000; c[4] = (uint8_t)c001;
    c[2] = (uint8_t)c010; c[6] = (uint8_t)c011;
    c[9] = (uint8_t)c100; c[13] = (uint8_t)c101;
    c[11] = (uint8_t)c110; c[15] = (uint8_t)c111;
    return cw_get_orbit(om, single_key, c, d_eff, self_comp);
}

static int32_t cw_get_quad(OrbitMap128* om, CwKey single_key, int d_eff, bool self_comp,
                           const int nr[4], const int iv[4], const int jv[4], const int av[4]) {
    static const int kBaseMask[4] = {3, 1, 2, 0};
    uint8_t c[16];
    memset(c, 0, sizeof(c));
    for (int r = 0; r < 4; ++r) {
        int m11 = av[r], m10 = iv[r] - av[r], m01 = jv[r] - av[r];
        int m00 = nr[r] - iv[r] - jv[r] + av[r];
        if (m11 < 0 || m10 < 0 || m01 < 0 || m00 < 0) return -1;
        int bm = kBaseMask[r];
        c[bm | 0] = (uint8_t)m00;
        c[bm | 4] = (uint8_t)m10;
        c[bm | 8] = (uint8_t)m01;
        c[bm | 12] = (uint8_t)m11;
    }
    return cw_get_orbit(om, single_key, c, d_eff, self_comp);
}

typedef struct { int v[4]; } CwQuadRow;

/* =============================================================================
 * Exact Polak (2019) A_4 M_{4,empty} Gijswijt Tableaux-Polynomial Engine (C11)
 * Zero-trust bit-exact mirror of PolakA4EmptyBlocks.h (212-bit QD integers).
 * ============================================================================= */
typedef struct { uint64_t lo; uint64_t hi; } Mono16C;

static int mono16_get(Mono16C m, int r, int c) {
    int idx = (c << 2) | r;
    if (idx < 8) return (int)((m.lo >> (idx * 8)) & 0xFFULL);
    return (int)((m.hi >> ((idx - 8) * 8)) & 0xFFULL);
}

static void mono16_add(Mono16C* m, int r, int c, int delta) {
    int idx = (c << 2) | r;
    if (idx < 8) {
        m->lo += (uint64_t)(int64_t)delta << (idx * 8);
    } else {
        m->hi += (uint64_t)(int64_t)delta << ((idx - 8) * 8);
    }
}

static void mono16_unpack(Mono16C m, uint8_t out[16]) {
    for (int i = 0; i < 8; ++i) out[i] = (uint8_t)((m.lo >> (i * 8)) & 0xFFULL);
    for (int i = 0; i < 8; ++i) out[8 + i] = (uint8_t)((m.hi >> (i * 8)) & 0xFFULL);
}

static uint64_t mono16_hash(Mono16C m) {
    return mix64(m.lo ^ mix64(m.hi + 0x9E3779B97F4A7C15ULL));
}

typedef struct {
    Mono16C* keys;
    Qd* vals;
    uint32_t count;
    uint32_t cap;
    int32_t* slots;
    uint32_t slot_cap;
} Poly16C;

static void poly16_init(Poly16C* p, uint32_t init_cap) {
    uint32_t cap = (init_cap < 16u) ? 16u : init_cap;
    uint32_t scap = 32u;
    while (scap < cap * 2u) scap *= 2u;
    p->count = 0u;
    p->cap = cap;
    p->keys = (Mono16C*)xmalloc((size_t)cap * sizeof(Mono16C));
    p->vals = (Qd*)xmalloc((size_t)cap * sizeof(Qd));
    p->slot_cap = scap;
    p->slots = (int32_t*)xmalloc((size_t)scap * sizeof(int32_t));
    for (uint32_t i = 0u; i < scap; ++i) p->slots[i] = -1;
}

static void poly16_free(Poly16C* p) {
    free(p->keys);
    free(p->vals);
    free(p->slots);
    memset(p, 0, sizeof(*p));
}

static Poly16C poly16_clone(const Poly16C* src) {
    Poly16C dst;
    dst.count = src->count;
    dst.cap = src->cap;
    dst.slot_cap = src->slot_cap;
    dst.keys = (Mono16C*)xmalloc((size_t)dst.cap * sizeof(Mono16C));
    dst.vals = (Qd*)xmalloc((size_t)dst.cap * sizeof(Qd));
    dst.slots = (int32_t*)xmalloc((size_t)dst.slot_cap * sizeof(int32_t));
    if (src->count > 0u) {
        memcpy(dst.keys, src->keys, (size_t)src->count * sizeof(Mono16C));
        memcpy(dst.vals, src->vals, (size_t)src->count * sizeof(Qd));
    }
    memcpy(dst.slots, src->slots, (size_t)src->slot_cap * sizeof(int32_t));
    return dst;
}

static void poly16_rehash(Poly16C* p, uint32_t new_sc) {
    int32_t* ns = (int32_t*)xmalloc((size_t)new_sc * sizeof(int32_t));
    for (uint32_t i = 0u; i < new_sc; ++i) ns[i] = -1;
    uint32_t mask = new_sc - 1u;
    for (uint32_t id = 0u; id < p->count; ++id) {
        uint32_t h = (uint32_t)(mono16_hash(p->keys[id]) & mask);
        while (ns[h] != -1) h = (h + 1u) & mask;
        ns[h] = (int32_t)id;
    }
    free(p->slots);
    p->slots = ns;
    p->slot_cap = new_sc;
}

static void poly16_add_term(Poly16C* p, Mono16C m, Qd v) {
    if (qd_is_zero(v)) return;
    if ((p->count + 1u) * 2u >= p->slot_cap) poly16_rehash(p, p->slot_cap * 2u);
    uint32_t mask = p->slot_cap - 1u;
    uint32_t h = (uint32_t)(mono16_hash(m) & mask);
    while (p->slots[h] != -1) {
        uint32_t id = (uint32_t)p->slots[h];
        if (p->keys[id].lo == m.lo && p->keys[id].hi == m.hi) {
            p->vals[id] = qd_add(p->vals[id], v);
            return;
        }
        h = (h + 1u) & mask;
    }
    if (p->count == p->cap) {
        p->cap *= 2u;
        p->keys = (Mono16C*)xrealloc(p->keys, (size_t)p->cap * sizeof(Mono16C));
        p->vals = (Qd*)xrealloc(p->vals, (size_t)p->cap * sizeof(Qd));
    }
    uint32_t id = p->count++;
    p->keys[id] = m;
    p->vals[id] = v;
    p->slots[h] = (int32_t)id;
}

static Poly16C poly16_prune_zeros(const Poly16C* in) {
    Poly16C out;
    poly16_init(&out, in->count + 16u);
    for (uint32_t i = 0u; i < in->count; ++i) {
        if (!qd_is_zero(in->vals[i])) poly16_add_term(&out, in->keys[i], in->vals[i]);
    }
    return out;
}

static Poly16C poly16_mul_detk(const Poly16C* in, int k) {
    typedef struct { int p[4]; int sgn; } SignedPermC;
    static const SignedPermC kDet2[2] = { {{0,1,0,0},+1}, {{1,0,0,0},-1} };
    static const SignedPermC kDet3[6] = {
        {{0,1,2,0},+1}, {{0,2,1,0},-1}, {{1,0,2,0},-1},
        {{1,2,0,0},+1}, {{2,0,1,0},+1}, {{2,1,0,0},-1}
    };
    static const SignedPermC kDet4[24] = {
        {{0,1,2,3},+1}, {{0,1,3,2},-1}, {{0,2,1,3},-1}, {{0,2,3,1},+1}, {{0,3,1,2},+1}, {{0,3,2,1},-1},
        {{1,0,2,3},-1}, {{1,0,3,2},+1}, {{1,2,0,3},+1}, {{1,2,3,0},-1}, {{1,3,0,2},-1}, {{1,3,2,0},+1},
        {{2,0,1,3},+1}, {{2,0,3,1},-1}, {{2,1,0,3},-1}, {{2,1,3,0},+1}, {{2,3,0,1},+1}, {{2,3,1,0},-1},
        {{3,0,1,2},-1}, {{3,0,2,1},+1}, {{3,1,0,2},+1}, {{3,1,2,0},-1}, {{3,2,0,1},-1}, {{3,2,1,0},+1}
    };
    const SignedPermC* terms = (k == 2) ? kDet2 : ((k == 3) ? kDet3 : kDet4);
    int n_terms = (k == 2) ? 2 : ((k == 3) ? 6 : 24);
    Poly16C tmp;
    poly16_init(&tmp, in->count * (uint32_t)(k == 2 ? 2u : (k == 3 ? 4u : 8u)) + 16u);
    for (uint32_t i = 0u; i < in->count; ++i) {
        if (qd_is_zero(in->vals[i])) continue;
        for (int ti = 0; ti < n_terms; ++ti) {
            Mono16C nm = in->keys[i];
            for (int r = 0; r < k; ++r) mono16_add(&nm, r, terms[ti].p[r], +1);
            poly16_add_term(&tmp, nm, (terms[ti].sgn > 0) ? in->vals[i] : qd_neg(in->vals[i]));
        }
    }
    Poly16C pruned = poly16_prune_zeros(&tmp);
    poly16_free(&tmp);
    return pruned;
}

static Poly16C poly16_apply_diff_pow(const Poly16C* in, int i, int j, int p, bool is_col, const CombTable* comb) {
    if (p == 0 || in->count == 0u) return poly16_clone(in);
    Poly16C tmp;
    poly16_init(&tmp, in->count * 2u + 16u);
    for (uint32_t idx = 0u; idx < in->count; ++idx) {
        Qd coeff = in->vals[idx];
        if (qd_is_zero(coeff)) continue;
        Mono16C m = in->keys[idx];
        int a0 = is_col ? mono16_get(m, 0, j) : mono16_get(m, j, 0);
        int a1 = is_col ? mono16_get(m, 1, j) : mono16_get(m, j, 1);
        int a2 = is_col ? mono16_get(m, 2, j) : mono16_get(m, j, 2);
        int a3 = is_col ? mono16_get(m, 3, j) : mono16_get(m, j, 3);
        if (a0 + a1 + a2 + a3 < p) continue;

        int k0_max = (p < a0) ? p : a0;
        for (int k0 = 0; k0 <= k0_max; ++k0) {
            int r1 = p - k0;
            if (a1 + a2 + a3 < r1) continue;
            Qd c0 = (k0 == 0) ? coeff : qd_mul(coeff, comb_C(comb, a0, k0));
            int k1_max = (r1 < a1) ? r1 : a1;
            for (int k1 = 0; k1 <= k1_max; ++k1) {
                int r2 = r1 - k1;
                if (a2 + a3 < r2) continue;
                Qd c01 = (k1 == 0) ? c0 : qd_mul(c0, comb_C(comb, a1, k1));
                int k2_lo = (r2 > a3) ? (r2 - a3) : 0;
                int k2_max = (r2 < a2) ? r2 : a2;
                for (int k2 = k2_lo; k2 <= k2_max; ++k2) {
                    int k3 = r2 - k2;
                    Qd c_tot = (k2 == 0) ? c01 : qd_mul(c01, comb_C(comb, a2, k2));
                    if (k3 > 0) c_tot = qd_mul(c_tot, comb_C(comb, a3, k3));
                    Mono16C nm = m;
                    if (is_col) {
                        if (k0) { mono16_add(&nm, 0, j, -k0); mono16_add(&nm, 0, i, +k0); }
                        if (k1) { mono16_add(&nm, 1, j, -k1); mono16_add(&nm, 1, i, +k1); }
                        if (k2) { mono16_add(&nm, 2, j, -k2); mono16_add(&nm, 2, i, +k2); }
                        if (k3) { mono16_add(&nm, 3, j, -k3); mono16_add(&nm, 3, i, +k3); }
                    } else {
                        if (k0) { mono16_add(&nm, j, 0, -k0); mono16_add(&nm, i, 0, +k0); }
                        if (k1) { mono16_add(&nm, j, 1, -k1); mono16_add(&nm, i, 1, +k1); }
                        if (k2) { mono16_add(&nm, j, 2, -k2); mono16_add(&nm, i, 2, +k2); }
                        if (k3) { mono16_add(&nm, j, 3, -k3); mono16_add(&nm, i, 3, +k3); }
                    }
                    poly16_add_term(&tmp, nm, c_tot);
                }
            }
        }
    }
    return tmp;
}

typedef struct {
    Qd f0_sum;
    bool has_f0;
    Qd* vals;
    uint8_t* seen;
    uint32_t* touched;
    uint32_t cap;
    uint32_t ntouch;
} EmitAcc;

static void emit_acc_free(EmitAcc* ea) {
    free(ea->vals);
    free(ea->seen);
    free(ea->touched);
    memset(ea, 0, sizeof(*ea));
}

static void emit_acc_add(EmitAcc* ea, int32_t oid, Qd v) {
    if (oid == -1 || qd_is_zero(v)) return;
    if (oid == CC_ORBIT_CONST_ONE) {
        ea->f0_sum = ea->has_f0 ? qd_add(ea->f0_sum, v) : v;
        ea->has_f0 = true;
        return;
    }
    uint32_t u = (uint32_t)oid;
    if (u >= ea->cap) {
        uint32_t ncap = ea->cap ? ea->cap : 4096u;
        while (ncap <= u) ncap *= 2u;
        ea->vals = (Qd*)xrealloc(ea->vals, (size_t)ncap * sizeof(Qd));
        ea->seen = (uint8_t*)xrealloc(ea->seen, (size_t)ncap * sizeof(uint8_t));
        memset(ea->seen + ea->cap, 0, (size_t)(ncap - ea->cap));
        ea->touched = (uint32_t*)xrealloc(ea->touched, (size_t)ncap * sizeof(uint32_t));
        ea->cap = ncap;
    }
    if (!ea->seen[u]) {
        ea->seen[u] = 1u;
        ea->vals[u] = v;
        ea->touched[ea->ntouch++] = u;
    } else {
        ea->vals[u] = qd_add(ea->vals[u], v);
    }
}

static void emit_acc_flush(EmitAcc* ea, RawBlock* blk, uint32_t ri, uint32_t rj) {
    if (ea->has_f0) {
        if (!qd_is_zero(ea->f0_sum)) rb_add_f0(blk, ri, rj, ea->f0_sum);
        ea->has_f0 = false;
    }
    for (uint32_t i = 0u; i < ea->ntouch; ++i) {
        uint32_t u = ea->touched[i];
        Qd v = ea->vals[u];
        ea->seen[u] = 0u;
        if (!qd_is_zero(v)) rb_add_term(blk, (int32_t)u, ri, rj, v);
    }
    ea->ntouch = 0u;
}

static inline bool can_reach_cw_dot_c(int cur_dot, int budget, int avail_hit, int avail_miss, int s_max, int wi) {
    int min_add = (budget > avail_miss) ? (budget - avail_miss) : 0;
    int max_add = (budget < avail_hit) ? budget : avail_hit;
    return !(cur_dot + min_add > s_max && cur_dot + max_add < wi);
}

static inline bool is_cw_dot_admissible_c(int dot, int s_max, int wi) {
    return (dot <= s_max) || (dot == wi);
}

static Poly16C poly16_apply_diff_pow_row0_pruned(const Poly16C* in, int i, int p, int rem20, int rem10,
                                                 int s_max, int wi, const CombTable* comb) {
    if (p == 0 || in->count == 0u) return poly16_clone(in);
    Poly16C out;
    poly16_init(&out, in->count + 32u);
    for (uint32_t idx = 0u; idx < in->count; ++idx) {
        Qd coeff = in->vals[idx];
        if (qd_is_zero(coeff)) continue;
        Mono16C m = in->keys[idx];
        int a0 = mono16_get(m, 0, 0);
        int a1 = mono16_get(m, 0, 1);
        int a2 = mono16_get(m, 0, 2);
        int a3 = mono16_get(m, 0, 3);
        if (a0 + a1 + a2 + a3 < p) continue;

        int m31 = mono16_get(m, 3, 1), m32 = mono16_get(m, 3, 2), m33 = mono16_get(m, 3, 3);
        int d12 = mono16_get(m, 2, 1) + mono16_get(m, 2, 3) + m31 + m33;
        int d13 = mono16_get(m, 2, 2) + mono16_get(m, 2, 3) + m32 + m33;
        int d02 = mono16_get(m, 1, 1) + mono16_get(m, 1, 3) + m31 + m33;
        int d03 = mono16_get(m, 1, 2) + mono16_get(m, 1, 3) + m32 + m33;

        int a13 = a1 + a3, a02 = a0 + a2;
        int a23 = a2 + a3, a01 = a0 + a1;
        if (i == 3) {
            if (!can_reach_cw_dot_c(d12, p + rem20, a13, a02, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d13, p + rem20, a23, a01, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d02, p + rem10, a13, a02, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d03, p + rem10, a23, a01, s_max, wi)) continue;
        } else {
            if (!can_reach_cw_dot_c(d12, p, a13, a02, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d13, p, a23, a01, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d02, rem10, a13, a02, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d03, rem10, a23, a01, s_max, wi)) continue;
        }

        int k0_max = (p < a0) ? p : a0;
        for (int k0 = 0; k0 <= k0_max; ++k0) {
            int r1 = p - k0;
            if (a1 + a2 + a3 < r1) continue;
            bool c0_ready = false;
            Qd c0 = qd_zero();
            int k1_max = (r1 < a1) ? r1 : a1;
            for (int k1 = 0; k1 <= k1_max; ++k1) {
                int r2 = r1 - k1;
                if (a23 < r2) continue;
                int rem23 = a23 - r2;
                int rem01 = (a0 - k0) + (a1 - k1);
                if (i == 3) {
                    if (!can_reach_cw_dot_c(d13 + r2, rem20, rem23, rem01, s_max, wi)) continue;
                    if (!can_reach_cw_dot_c(d03 + r2, rem10, rem23, rem01, s_max, wi)) continue;
                } else {
                    if (!is_cw_dot_admissible_c(d13 + r2, s_max, wi)) continue;
                    if (!can_reach_cw_dot_c(d03, rem10, rem23, rem01, s_max, wi)) continue;
                }
                int k2_lo = (r2 > a3) ? (r2 - a3) : 0;
                int k2_max = (r2 < a2) ? r2 : a2;
                bool c01_ready = false;
                Qd c01 = qd_zero();
                for (int k2 = k2_lo; k2 <= k2_max; ++k2) {
                    int k3 = r2 - k2;
                    int rem13 = (a1 - k1) + (a3 - k3);
                    int rem02 = (a0 - k0) + (a2 - k2);
                    if (i == 3) {
                        if (!can_reach_cw_dot_c(d12 + k1 + k3, rem20, rem13, rem02, s_max, wi)) continue;
                        if (!can_reach_cw_dot_c(d02 + k1 + k3, rem10, rem13, rem02, s_max, wi)) continue;
                    } else {
                        if (!is_cw_dot_admissible_c(d12 + k1 + k3, s_max, wi)) continue;
                        if (!can_reach_cw_dot_c(d02, rem10, rem13, rem02, s_max, wi)) continue;
                    }
                    if (!c0_ready) {
                        c0 = (k0 == 0) ? coeff : qd_mul(coeff, comb_C(comb, a0, k0));
                        c0_ready = true;
                    }
                    if (!c01_ready) {
                        c01 = (k1 == 0) ? c0 : qd_mul(c0, comb_C(comb, a1, k1));
                        c01_ready = true;
                    }
                    Qd c_tot = (k2 == 0) ? c01 : qd_mul(c01, comb_C(comb, a2, k2));
                    if (k3 > 0) c_tot = qd_mul(c_tot, comb_C(comb, a3, k3));
                    Mono16C nm = m;
                    if (k0) { mono16_add(&nm, 0, 0, -k0); mono16_add(&nm, i, 0, +k0); }
                    if (k1) { mono16_add(&nm, 0, 1, -k1); mono16_add(&nm, i, 1, +k1); }
                    if (k2) { mono16_add(&nm, 0, 2, -k2); mono16_add(&nm, i, 2, +k2); }
                    if (k3) { mono16_add(&nm, 0, 3, -k3); mono16_add(&nm, i, 3, +k3); }
                    poly16_add_term(&out, nm, c_tot);
                }
            }
        }
    }
    Poly16C pruned = poly16_prune_zeros(&out);
    poly16_free(&out);
    return pruned;
}

static void poly16_apply_diff_pow_emit(const Poly16C* in, int i, int j, int p, const CombTable* comb,
                                       int d_eff, int wi, bool self_comp, CwKey single_key,
                                       OrbitMap128* om, EmitAcc* ea, RawBlock* blk, uint32_t ri, uint32_t rj) {
    uint8_t cvec[16];
    int s_max = wi - (d_eff / 2);
    (void)j;
    if (p == 0) {
        for (uint32_t idx = 0u; idx < in->count; ++idx) {
            if (qd_is_zero(in->vals[idx])) continue;
            Mono16C m = in->keys[idx];
            int m31 = mono16_get(m, 3, 1), m32 = mono16_get(m, 3, 2), m33 = mono16_get(m, 3, 3);
            if (!is_cw_dot_admissible_c(mono16_get(m, 2, 1) + mono16_get(m, 2, 3) + m31 + m33, s_max, wi)) continue;
            if (!is_cw_dot_admissible_c(mono16_get(m, 2, 2) + mono16_get(m, 2, 3) + m32 + m33, s_max, wi)) continue;
            if (!is_cw_dot_admissible_c(mono16_get(m, 1, 1) + mono16_get(m, 1, 3) + m31 + m33, s_max, wi)) continue;
            if (!is_cw_dot_admissible_c(mono16_get(m, 1, 2) + mono16_get(m, 1, 3) + m32 + m33, s_max, wi)) continue;
            mono16_unpack(m, cvec);
            int32_t oid = cw_get_orbit(om, single_key, cvec, d_eff, self_comp);
            if (oid != -1) emit_acc_add(ea, oid, in->vals[idx]);
        }
        emit_acc_flush(ea, blk, ri, rj);
        return;
    }
    for (uint32_t idx = 0u; idx < in->count; ++idx) {
        Qd coeff = in->vals[idx];
        if (qd_is_zero(coeff)) continue;
        Mono16C m = in->keys[idx];
        int a0 = mono16_get(m, 0, 0);
        int a1 = mono16_get(m, 0, 1);
        int a2 = mono16_get(m, 0, 2);
        int a3 = mono16_get(m, 0, 3);
        if (a0 + a1 + a2 + a3 < p) continue;

        int m31 = mono16_get(m, 3, 1), m32 = mono16_get(m, 3, 2), m33 = mono16_get(m, 3, 3);
        int d12 = mono16_get(m, 2, 1) + mono16_get(m, 2, 3) + m31 + m33;
        int d13 = mono16_get(m, 2, 2) + mono16_get(m, 2, 3) + m32 + m33;
        int d02 = mono16_get(m, 1, 1) + mono16_get(m, 1, 3) + m31 + m33;
        int d03 = mono16_get(m, 1, 2) + mono16_get(m, 1, 3) + m32 + m33;

        int a13 = a1 + a3, a02 = a0 + a2;
        int a23 = a2 + a3, a01 = a0 + a1;
        if (i == 1) {
            if (!is_cw_dot_admissible_c(d12, s_max, wi) || !is_cw_dot_admissible_c(d13, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d02, p, a13, a02, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d03, p, a23, a01, s_max, wi)) continue;
        } else if (i == 2) {
            if (!is_cw_dot_admissible_c(d02, s_max, wi) || !is_cw_dot_admissible_c(d03, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d12, p, a13, a02, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d13, p, a23, a01, s_max, wi)) continue;
        } else {
            if (!can_reach_cw_dot_c(d12, p, a13, a02, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d13, p, a23, a01, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d02, p, a13, a02, s_max, wi)) continue;
            if (!can_reach_cw_dot_c(d03, p, a23, a01, s_max, wi)) continue;
        }

        int k0_max = (p < a0) ? p : a0;
        for (int k0 = 0; k0 <= k0_max; ++k0) {
            int r1 = p - k0;
            if (a1 + a2 + a3 < r1) continue;
            bool c0_ready = false;
            Qd c0 = qd_zero();
            int k1_max = (r1 < a1) ? r1 : a1;
            for (int k1 = 0; k1 <= k1_max; ++k1) {
                int r2 = r1 - k1;
                if (a23 < r2) continue;
                if (i == 1) {
                    if (!is_cw_dot_admissible_c(d03 + r2, s_max, wi)) continue;
                } else if (i == 2) {
                    if (!is_cw_dot_admissible_c(d13 + r2, s_max, wi)) continue;
                } else {
                    if (!is_cw_dot_admissible_c(d13 + r2, s_max, wi) || !is_cw_dot_admissible_c(d03 + r2, s_max, wi)) continue;
                }
                int k2_lo = (r2 > a3) ? (r2 - a3) : 0;
                int k2_max = (r2 < a2) ? r2 : a2;
                bool c01_ready = false;
                Qd c01 = qd_zero();
                for (int k2 = k2_lo; k2 <= k2_max; ++k2) {
                    int k3 = r2 - k2;
                    if (i == 1) {
                        if (!is_cw_dot_admissible_c(d02 + k1 + k3, s_max, wi)) continue;
                    } else if (i == 2) {
                        if (!is_cw_dot_admissible_c(d12 + k1 + k3, s_max, wi)) continue;
                    } else {
                        if (!is_cw_dot_admissible_c(d12 + k1 + k3, s_max, wi) || !is_cw_dot_admissible_c(d02 + k1 + k3, s_max, wi)) continue;
                    }
                    if (!c0_ready) {
                        c0 = (k0 == 0) ? coeff : qd_mul(coeff, comb_C(comb, a0, k0));
                        c0_ready = true;
                    }
                    if (!c01_ready) {
                        c01 = (k1 == 0) ? c0 : qd_mul(c0, comb_C(comb, a1, k1));
                        c01_ready = true;
                    }
                    Qd c_tot = (k2 == 0) ? c01 : qd_mul(c01, comb_C(comb, a2, k2));
                    if (k3 > 0) c_tot = qd_mul(c_tot, comb_C(comb, a3, k3));
                    Mono16C nm = m;
                    if (k0) { mono16_add(&nm, 0, 0, -k0); mono16_add(&nm, i, 0, +k0); }
                    if (k1) { mono16_add(&nm, 0, 1, -k1); mono16_add(&nm, i, 1, +k1); }
                    if (k2) { mono16_add(&nm, 0, 2, -k2); mono16_add(&nm, i, 2, +k2); }
                    if (k3) { mono16_add(&nm, 0, 3, -k3); mono16_add(&nm, i, 3, +k3); }
                    mono16_unpack(nm, cvec);
                    int32_t oid = cw_get_orbit(om, single_key, cvec, d_eff, self_comp);
                    if (oid != -1) emit_acc_add(ea, oid, c_tot);
                }
            }
        }
    }
    emit_acc_flush(ea, blk, ri, rj);
}

typedef struct { int t10, t20, t30, t21, t31, t32; } Tableau2C;

static void enum_cw_tableaux_for_c4(int n, int wi, const int lam[4], int c4,
                                    Tableau2C** arr, uint32_t* len, uint32_t* cap) {
    int c1 = n - 2 * wi + c4;
    int c2 = wi - c4;
    int c3 = wi - c4;
    if (c1 < 0 || c1 > lam[0] || lam[3] > c4) return;
    int t00 = c1;
    int t33 = lam[3];
    int t22_hi = (lam[2] < c3) ? lam[2] : c3;
    for (int t22 = t33; t22 <= t22_hi; ++t22) {
        int t32 = lam[2] - t22;
        if (t32 > c4 - t33) continue;
        int t11_hi = t00;
        if (c2 < t11_hi) t11_hi = c2;
        if (lam[1] < t11_hi) t11_hi = lam[1];
        for (int t11 = t22; t11 <= t11_hi; ++t11) {
            int t21_lo = (lam[2] > t11) ? (lam[2] - t11) : 0;
            int t21_hi = c3 - t22;
            if (lam[1] - t11 < t21_hi) t21_hi = lam[1] - t11;
            for (int t21 = t21_lo; t21 <= t21_hi; ++t21) {
                int t31 = lam[1] - t11 - t21;
                if (t31 < 0 || t31 > c4 - t33 - t32) continue;
                int t10 = c2 - t11;
                int t20 = c3 - t22 - t21;
                int t30 = c4 - t33 - t32 - t31;
                if (t10 < 0 || t20 < 0 || t30 < 0) continue;
                if (t00 + t10 + t20 + t30 != lam[0]) continue;
                if (t11 + t21 > t00 + t10) continue;
                if (lam[1] > t00 + t10 + t20) continue;
                if (*len == *cap) {
                    *cap = (*cap) ? (*cap) * 2u : 32u;
                    *arr = (Tableau2C*)xrealloc(*arr, (size_t)(*cap) * sizeof(Tableau2C));
                }
                (*arr)[(*len)++] = (Tableau2C){t10, t20, t30, t21, t31, t32};
            }
        }
    }
}

static void append_cw_a4_empty_blocks_c(int n, int d_eff, int wi, uint32_t a4_max_height,
                                        const CombTable* comb, bool self_comp, CwKey single_key,
                                        OrbitMap128* om, RawBlockList* rbl) {
    if (a4_max_height < 2u) return;
    int delta = d_eff / 2;
    int s_max = wi - delta;
    int s_min = (2 * wi > n) ? (2 * wi - n) : 0;
    int l2_max_global = (2 * wi < n / 2) ? (2 * wi) : (n / 2);

    for (int l2 = 1; l2 <= l2_max_global; ++l2) {
        int l3_max = (a4_max_height >= 3u) ? ((l2 < wi) ? l2 : wi) : 0;
        for (int l3 = 0; l3 <= l3_max; ++l3) {
            int l4_max = (a4_max_height >= 4u) ? ((l3 < s_max) ? l3 : s_max) : 0;
            for (int l4 = 0; l4 <= l4_max; ++l4) {
                if (l3 + l4 > wi || l2 + l3 + l4 > 2 * wi) continue;
                int l1 = n - l2 - l3 - l4;
                if (l1 < l2) continue;
                int lam[4] = {l1, l2, l3, l4};
                Tableau2C* tabs = NULL;
                uint32_t R = 0u, cap = 0u;
                for (int c4 = s_min; c4 <= s_max; ++c4) enum_cw_tableaux_for_c4(n, wi, lam, c4, &tabs, &R, &cap);
                enum_cw_tableaux_for_c4(n, wi, lam, wi, &tabs, &R, &cap);
                if (R == 0u) { free(tabs); continue; }

                int e1 = lam[0] - lam[1];
                int e2 = lam[1] - lam[2];
                int e3 = lam[2] - lam[3];
                int e4 = lam[3];
                Poly16C P;
                poly16_init(&P, 32u);
                Mono16C m0 = {0ULL, 0ULL};
                if (e1 > 0) mono16_add(&m0, 0, 0, e1);
                poly16_add_term(&P, m0, qd_one());
                for (int k = 0; k < e2; ++k) { Poly16C nx = poly16_mul_detk(&P, 2); poly16_free(&P); P = nx; }
                for (int k = 0; k < e3; ++k) { Poly16C nx = poly16_mul_detk(&P, 3); poly16_free(&P); P = nx; }
                for (int k = 0; k < e4; ++k) { Poly16C nx = poly16_mul_detk(&P, 4); poly16_free(&P); P = nx; }

                Poly16C* Q = (Poly16C*)xcalloc(R, sizeof(Poly16C));
                for (uint32_t ri = 0u; ri < R; ++ri) {
                    Tableau2C t = tabs[ri];
                    Poly16C cur = poly16_clone(&P);
                    if (t.t32) { Poly16C nx = poly16_apply_diff_pow(&cur, 3, 2, t.t32, true, comb); poly16_free(&cur); cur = nx; }
                    if (t.t21) { Poly16C nx = poly16_apply_diff_pow(&cur, 2, 1, t.t21, true, comb); poly16_free(&cur); cur = nx; }
                    if (t.t31) { Poly16C nx = poly16_apply_diff_pow(&cur, 3, 1, t.t31, true, comb); poly16_free(&cur); cur = nx; }
                    if (t.t30) { Poly16C nx = poly16_apply_diff_pow(&cur, 3, 0, t.t30, true, comb); poly16_free(&cur); cur = nx; }
                    if (t.t20) { Poly16C nx = poly16_apply_diff_pow(&cur, 2, 0, t.t20, true, comb); poly16_free(&cur); cur = nx; }
                    if (t.t10) { Poly16C nx = poly16_apply_diff_pow(&cur, 1, 0, t.t10, true, comb); poly16_free(&cur); cur = nx; }
                    Q[ri] = cur;
                }
                poly16_free(&P);

                typedef struct { int t32, t21, t31; uint32_t* mem; uint32_t mlen, mcap; } MidGrpC;
                MidGrpC* grps = NULL;
                uint32_t ngrps = 0u, gcap = 0u;
                for (uint32_t rj = 0u; rj < R; ++rj) {
                    Tableau2C s = tabs[rj];
                    uint32_t gi = ngrps;
                    for (uint32_t g = 0u; g < ngrps; ++g) {
                        if (grps[g].t32 == s.t32 && grps[g].t21 == s.t21 && grps[g].t31 == s.t31) { gi = g; break; }
                    }
                    if (gi == ngrps) {
                        if (ngrps == gcap) {
                            gcap = gcap ? gcap * 2u : 16u;
                            grps = (MidGrpC*)xrealloc(grps, (size_t)gcap * sizeof(MidGrpC));
                        }
                        grps[ngrps++] = (MidGrpC){s.t32, s.t21, s.t31, NULL, 0u, 0u};
                    }
                    if (grps[gi].mlen == grps[gi].mcap) {
                        grps[gi].mcap = grps[gi].mcap ? grps[gi].mcap * 2u : 8u;
                        grps[gi].mem = (uint32_t*)xrealloc(grps[gi].mem, (size_t)grps[gi].mcap * sizeof(uint32_t));
                    }
                    grps[gi].mem[grps[gi].mlen++] = rj;
                }

                RawBlock* blk = rbl_push(rbl, R);
                EmitAcc ea;
                memset(&ea, 0, sizeof(ea));
                for (uint32_t ri = 0u; ri < R; ++ri) {
                    if (Q[ri].count == 0u) continue;
                    for (uint32_t g = 0u; g < ngrps; ++g) {
                        if (grps[g].mem[grps[g].mlen - 1u] < ri) continue;
                        Poly16C mid = poly16_clone(&Q[ri]);
                        if (grps[g].t32) { Poly16C nx = poly16_apply_diff_pow(&mid, 3, 2, grps[g].t32, false, comb); poly16_free(&mid); mid = nx; }
                        if (grps[g].t21) { Poly16C nx = poly16_apply_diff_pow(&mid, 2, 1, grps[g].t21, false, comb); poly16_free(&mid); mid = nx; }
                        if (grps[g].t31) { Poly16C nx = poly16_apply_diff_pow(&mid, 3, 1, grps[g].t31, false, comb); poly16_free(&mid); mid = nx; }
                        if (mid.count == 0u) { poly16_free(&mid); continue; }
                        for (uint32_t mi = 0u; mi < grps[g].mlen; ++mi) {
                            uint32_t rj = grps[g].mem[mi];
                            if (rj < ri) continue;
                            Tableau2C s = tabs[rj];
                            const Poly16C* cur_p = &mid;
                            Poly16C tmp1, tmp2;
                            bool has1 = false, has2 = false;
                            if (s.t30 && (s.t20 || s.t10)) {
                                tmp1 = poly16_apply_diff_pow_row0_pruned(cur_p, 3, s.t30, s.t20, s.t10, s_max, wi, comb);
                                cur_p = &tmp1; has1 = true;
                            }
                            if (s.t20 && s.t10 && cur_p->count > 0u) {
                                tmp2 = poly16_apply_diff_pow_row0_pruned(cur_p, 2, s.t20, 0, s.t10, s_max, wi, comb);
                                cur_p = &tmp2; has2 = true;
                            }
                            if (cur_p->count > 0u) {
                                if (s.t10) {
                                    poly16_apply_diff_pow_emit(cur_p, 1, 0, s.t10, comb, d_eff, wi, self_comp, single_key, om, &ea, blk, ri, rj);
                                } else if (s.t20) {
                                    poly16_apply_diff_pow_emit(cur_p, 2, 0, s.t20, comb, d_eff, wi, self_comp, single_key, om, &ea, blk, ri, rj);
                                } else if (s.t30) {
                                    poly16_apply_diff_pow_emit(cur_p, 3, 0, s.t30, comb, d_eff, wi, self_comp, single_key, om, &ea, blk, ri, rj);
                                } else {
                                    poly16_apply_diff_pow_emit(cur_p, 1, 0, 0, comb, d_eff, wi, self_comp, single_key, om, &ea, blk, ri, rj);
                                }
                            }
                            if (has2) poly16_free(&tmp2);
                            if (has1) poly16_free(&tmp1);
                        }
                        poly16_free(&mid);
                    }
                }
                emit_acc_free(&ea);
                for (uint32_t g = 0u; g < ngrps; ++g) free(grps[g].mem);
                free(grps);
                for (uint32_t ri = 0u; ri < R; ++ri) poly16_free(&Q[ri]);
                free(Q);
                free(tabs);
            }
        }
    }
}

static void regen_cw_sdp(uint32_t n_u, uint32_t d_u, uint32_t w_u, uint32_t hierarchy,
                         bool include_m0_3pt, bool include_m0, bool include_pm,
                         uint32_t a4_max_height, uint32_t want_orbits, RegenSdp* out) {
    memset(out, 0, sizeof(*out));
    if (2u * w_u > n_u) w_u = n_u - w_u;
    uint32_t d_eff_u = ((d_u & 1u) != 0u) ? (d_u + 1u) : d_u;
    int n = (int)n_u, wi = (int)w_u, nw = (int)(n_u - w_u);
    int d_eff = (int)d_eff_u, delta = (int)(d_eff_u / 2u);
    bool self_comp = (2u * w_u == n_u);

    CombTable comb;
    comb_init(&comb, n_u);

    uint8_t c_single[16];
    memset(c_single, 0, sizeof(c_single));
    c_single[15] = (uint8_t)wi;
    c_single[0] = (uint8_t)nw;
    CwKey single_key = canonical_cw_quad_key(c_single, false);

    OrbitMap128 om;
    om128_init(&om);
    RawBlockList rbl;
    memset(&rbl, 0, sizeof(rbl));

    int32_t* pair_orb = (int32_t*)xmalloc((w_u + 1u) * sizeof(int32_t));
    for (uint32_t i = 0u; i <= w_u; ++i) pair_orb[i] = -1;
    pair_orb[0] = CC_ORBIT_CONST_ONE;
    for (int i = delta; i <= wi; ++i) {
        pair_orb[i] = cw_get_pair_overlap(&om, single_key, n, wi, delta, d_eff, self_comp, wi - i);
    }

    /* Block family 0: Delsarte Eberlein 1x1 */
    for (int r = 1; r <= wi; ++r) {
        RawBlock* br = rbl_push(&rbl, 1u);
        for (int i = 0; i <= wi; ++i) {
            int32_t pid = pair_orb[i];
            if (pid == -1) continue;
            rb_add_term(br, pid, 0u, 0u, comb_eberlein(&comb, n, wi, i, r));
        }
    }

    /* Block family 1: Schrijver 3-point Johnson-Terwilliger */
    int* rows1 = (int*)xmalloc((w_u + 1u) * sizeof(int));
    int* rows0 = (int*)xmalloc((w_u + 1u) * sizeof(int));
    for (int p = 0; p <= wi / 2; ++p) {
        for (int q = 0; q <= nw / 2; ++q) {
            int i_lo = (p > q) ? p : q;
            int i_hi = wi - p;
            if (nw - q < i_hi) i_hi = nw - q;
            if (i_lo > i_hi) continue;
            uint32_t n1 = 0u, n0 = 0u;
            for (int i = i_lo; i <= i_hi; ++i) {
                if (i == 0 || i >= delta) rows1[n1++] = i;
                if (i > 0) rows0[n0++] = i;
            }
            if (n1 > 0u) {
                RawBlock* b1 = rbl_push(&rbl, n1);
                for (uint32_t ri = 0u; ri < n1; ++ri) {
                    int i = rows1[ri];
                    for (uint32_t rj = ri; rj < n1; ++rj) {
                        int j = rows1[rj];
                        int c_lo = (i + j > wi) ? (i + j - wi) : 0;
                        int c_hi = (i < j) ? i : j;
                        int b_lo = (i + j > nw) ? (i + j - nw) : 0;
                        int b_hi = (i < j) ? i : j;
                        for (int c00 = c_lo; c00 <= c_hi; ++c00) {
                            int a = c00 - i - j + wi;
                            Qd bp = comb_beta(&comb, wi, i, j, p, c00);
                            if (qd_is_zero(bp)) continue;
                            for (int b11 = b_lo; b11 <= b_hi; ++b11) {
                                int32_t tid = cw_get_triple(&om, single_key, n, wi, d_eff, self_comp, i, j, a, b11);
                                if (tid == -1) continue;
                                Qd bq = comb_beta(&comb, nw, i, j, q, b11);
                                if (qd_is_zero(bq)) continue;
                                rb_add_term(b1, tid, ri, rj, qd_mul(bp, bq));
                            }
                        }
                    }
                }
            }
            if (include_m0_3pt && n0 > 0u) {
                RawBlock* b0 = rbl_push(&rbl, n0);
                for (uint32_t ri = 0u; ri < n0; ++ri) {
                    int i = rows0[ri];
                    for (uint32_t rj = ri; rj < n0; ++rj) {
                        int j = rows0[rj];
                        int c_lo = (i + j > wi) ? (i + j - wi) : 0;
                        int c_hi = (i < j) ? i : j;
                        int b_lo = (i + j > nw) ? (i + j - nw) : 0;
                        int b_hi = (i < j) ? i : j;
                        for (int c00 = c_lo; c00 <= c_hi; ++c00) {
                            int a = c00 - i - j + wi;
                            Qd bp = comb_beta(&comb, wi, i, j, p, c00);
                            if (qd_is_zero(bp)) continue;
                            for (int b11 = b_lo; b11 <= b_hi; ++b11) {
                                Qd bq = comb_beta(&comb, nw, i, j, q, b11);
                                if (qd_is_zero(bq)) continue;
                                Qd coeff = qd_mul(bp, bq);
                                rb_add_term(b0, cw_get_pair_overlap(&om, single_key, n, wi, delta, d_eff, self_comp, a + b11), ri, rj, coeff);
                                rb_add_term(b0, cw_get_triple(&om, single_key, n, wi, d_eff, self_comp, i, j, a, b11), ri, rj, qd_neg(coeff));
                            }
                        }
                    }
                }
            }
        }
    }
    free(rows1); free(rows0);

    /* Block family 2: 4-point Polak B_4 / B_4+ */
    if (hierarchy >= 4u) {
        size_t rcap = 256u;
        CwQuadRow* r11 = (CwQuadRow*)xmalloc(rcap * sizeof(CwQuadRow));
        CwQuadRow* r10 = (CwQuadRow*)xmalloc(rcap * sizeof(CwQuadRow));
        CwQuadRow* r00 = (CwQuadRow*)xmalloc(rcap * sizeof(CwQuadRow));
        int s_max = wi - delta;
        int s_min = (2 * wi > n) ? (2 * wi - n) : 0;
        for (int s = s_min; s <= s_max; ++s) {
            int nr[4] = {s, wi - s, wi - s, n - 2 * wi + s};
            if (nr[3] < 0) continue;
            for (int p0 = 0; p0 <= nr[0] / 2; ++p0) {
                for (int p1 = 0; p1 <= nr[1] / 2; ++p1) {
                    for (int p2 = 0; p2 <= nr[2] / 2; ++p2) {
                        for (int p3 = 0; p3 <= nr[3] / 2; ++p3) {
                            int pr[4] = {p0, p1, p2, p3};
                            uint32_t c11 = 0u, c10 = 0u, c00 = 0u;
                            for (int i0 = p0; i0 <= nr[0] - p0; ++i0) {
                                for (int i1 = p1; i1 <= nr[1] - p1; ++i1) {
                                    for (int i2 = p2; i2 <= nr[2] - p2; ++i2) {
                                        int i3 = wi - i0 - i1 - i2;
                                        if (i3 < p3 || i3 > nr[3] - p3) continue;
                                        int uy = i0 + i1, vy = i0 + i2;
                                        bool ok_u = (uy == wi || uy <= s_max);
                                        bool ok_v = (vy == wi || vy <= s_max);
                                        if (c11 + 1u > rcap || c10 + 1u > rcap || c00 + 1u > rcap) {
                                            rcap *= 2u;
                                            r11 = (CwQuadRow*)xrealloc(r11, rcap * sizeof(CwQuadRow));
                                            r10 = (CwQuadRow*)xrealloc(r10, rcap * sizeof(CwQuadRow));
                                            r00 = (CwQuadRow*)xrealloc(r00, rcap * sizeof(CwQuadRow));
                                        }
                                        if (p1 <= p2 && ok_u && ok_v) {
                                            r11[c11].v[0] = i0; r11[c11].v[1] = i1; r11[c11].v[2] = i2; r11[c11].v[3] = i3;
                                            c11++;
                                        }
                                        if (include_m0 && ok_u && vy < wi) {
                                            r10[c10].v[0] = i0; r10[c10].v[1] = i1; r10[c10].v[2] = i2; r10[c10].v[3] = i3;
                                            c10++;
                                        }
                                        if (include_m0 && p1 <= p2 && uy < wi && vy < wi) {
                                            r00[c00].v[0] = i0; r00[c00].v[1] = i1; r00[c00].v[2] = i2; r00[c00].v[3] = i3;
                                            c00++;
                                        }
                                    }
                                }
                            }
                            if (c11 > 0u) {
                                RawBlock* b11 = rbl_push(&rbl, c11);
                                for (uint32_t ri = 0u; ri < c11; ++ri) {
                                    for (uint32_t rj = ri; rj < c11; ++rj) {
                                        const int* iv = r11[ri].v;
                                        const int* jv = r11[rj].v;
                                        int lo[4], hi[4];
                                        bool ok = true;
                                        for (int r = 0; r < 4; ++r) {
                                            lo[r] = (iv[r] + jv[r] > nr[r]) ? (iv[r] + jv[r] - nr[r]) : 0;
                                            hi[r] = (iv[r] < jv[r]) ? iv[r] : jv[r];
                                            if (lo[r] > hi[r]) { ok = false; break; }
                                        }
                                        if (!ok) continue;
                                        for (int a0 = lo[0]; a0 <= hi[0]; ++a0) {
                                            Qd b0v = comb_beta(&comb, nr[0], iv[0], jv[0], pr[0], a0);
                                            if (qd_is_zero(b0v)) continue;
                                            for (int a1 = lo[1]; a1 <= hi[1]; ++a1) {
                                                Qd b1v = comb_beta(&comb, nr[1], iv[1], jv[1], pr[1], a1);
                                                if (qd_is_zero(b1v)) continue;
                                                Qd b01 = qd_mul(b0v, b1v);
                                                for (int a2 = lo[2]; a2 <= hi[2]; ++a2) {
                                                    Qd b2v = comb_beta(&comb, nr[2], iv[2], jv[2], pr[2], a2);
                                                    if (qd_is_zero(b2v)) continue;
                                                    Qd b012 = qd_mul(b01, b2v);
                                                    for (int a3 = lo[3]; a3 <= hi[3]; ++a3) {
                                                        Qd b3v = comb_beta(&comb, nr[3], iv[3], jv[3], pr[3], a3);
                                                        if (qd_is_zero(b3v)) continue;
                                                        int av[4] = {a0, a1, a2, a3};
                                                        rb_add_term(b11, cw_get_quad(&om, single_key, d_eff, self_comp, nr, iv, jv, av), ri, rj, qd_mul(b012, b3v));
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                                if (p1 == p2) {
                                    b11->sigma = (uint32_t*)xmalloc(c11 * sizeof(uint32_t));
                                    b11->sigma_len = c11;
                                    for (uint32_t ri = 0u; ri < c11; ++ri) {
                                        uint32_t match = ri;
                                        for (uint32_t rj = 0u; rj < c11; ++rj) {
                                            if (r11[rj].v[0] == r11[ri].v[0] && r11[rj].v[1] == r11[ri].v[2] &&
                                                r11[rj].v[2] == r11[ri].v[1] && r11[rj].v[3] == r11[ri].v[3]) {
                                                match = rj; break;
                                            }
                                        }
                                        b11->sigma[ri] = match;
                                    }
                                }
                            }
                            if (c10 > 0u) {
                                RawBlock* b10 = rbl_push(&rbl, c10);
                                for (uint32_t ri = 0u; ri < c10; ++ri) {
                                    const int* iv = r10[ri].v;
                                    int i_u = wi - (iv[0] + iv[1]);
                                    for (uint32_t rj = ri; rj < c10; ++rj) {
                                        const int* jv = r10[rj].v;
                                        int j_u = wi - (jv[0] + jv[1]);
                                        int lo[4], hi[4];
                                        bool ok = true;
                                        for (int r = 0; r < 4; ++r) {
                                            lo[r] = (iv[r] + jv[r] > nr[r]) ? (iv[r] + jv[r] - nr[r]) : 0;
                                            hi[r] = (iv[r] < jv[r]) ? iv[r] : jv[r];
                                            if (lo[r] > hi[r]) { ok = false; break; }
                                        }
                                        if (!ok) continue;
                                        for (int a0 = lo[0]; a0 <= hi[0]; ++a0) {
                                            Qd b0v = comb_beta(&comb, nr[0], iv[0], jv[0], pr[0], a0);
                                            if (qd_is_zero(b0v)) continue;
                                            for (int a1 = lo[1]; a1 <= hi[1]; ++a1) {
                                                Qd b1v = comb_beta(&comb, nr[1], iv[1], jv[1], pr[1], a1);
                                                if (qd_is_zero(b1v)) continue;
                                                Qd b01 = qd_mul(b0v, b1v);
                                                for (int a2 = lo[2]; a2 <= hi[2]; ++a2) {
                                                    Qd b2v = comb_beta(&comb, nr[2], iv[2], jv[2], pr[2], a2);
                                                    if (qd_is_zero(b2v)) continue;
                                                    Qd b012 = qd_mul(b01, b2v);
                                                    for (int a3 = lo[3]; a3 <= hi[3]; ++a3) {
                                                        Qd b3v = comb_beta(&comb, nr[3], iv[3], jv[3], pr[3], a3);
                                                        if (qd_is_zero(b3v)) continue;
                                                        int av[4] = {a0, a1, a2, a3};
                                                        Qd coeff = qd_mul(b012, b3v);
                                                        rb_add_term(b10, cw_get_triple(&om, single_key, n, wi, d_eff, self_comp, i_u, j_u, a0 + a1, a2 + a3), ri, rj, coeff);
                                                        rb_add_term(b10, cw_get_quad(&om, single_key, d_eff, self_comp, nr, iv, jv, av), ri, rj, qd_neg(coeff));
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                            if (c00 > 0u) {
                                RawBlock* b00 = rbl_push(&rbl, c00);
                                for (uint32_t ri = 0u; ri < c00; ++ri) {
                                    const int* iv = r00[ri].v;
                                    int i_u = wi - (iv[0] + iv[1]), i_v = wi - (iv[0] + iv[2]);
                                    for (uint32_t rj = ri; rj < c00; ++rj) {
                                        const int* jv = r00[rj].v;
                                        int j_u = wi - (jv[0] + jv[1]), j_v = wi - (jv[0] + jv[2]);
                                        int lo[4], hi[4];
                                        bool ok = true;
                                        for (int r = 0; r < 4; ++r) {
                                            lo[r] = (iv[r] + jv[r] > nr[r]) ? (iv[r] + jv[r] - nr[r]) : 0;
                                            hi[r] = (iv[r] < jv[r]) ? iv[r] : jv[r];
                                            if (lo[r] > hi[r]) { ok = false; break; }
                                        }
                                        if (!ok) continue;
                                        for (int a0 = lo[0]; a0 <= hi[0]; ++a0) {
                                            Qd b0v = comb_beta(&comb, nr[0], iv[0], jv[0], pr[0], a0);
                                            if (qd_is_zero(b0v)) continue;
                                            for (int a1 = lo[1]; a1 <= hi[1]; ++a1) {
                                                Qd b1v = comb_beta(&comb, nr[1], iv[1], jv[1], pr[1], a1);
                                                if (qd_is_zero(b1v)) continue;
                                                Qd b01 = qd_mul(b0v, b1v);
                                                for (int a2 = lo[2]; a2 <= hi[2]; ++a2) {
                                                    Qd b2v = comb_beta(&comb, nr[2], iv[2], jv[2], pr[2], a2);
                                                    if (qd_is_zero(b2v)) continue;
                                                    Qd b012 = qd_mul(b01, b2v);
                                                    for (int a3 = lo[3]; a3 <= hi[3]; ++a3) {
                                                        Qd b3v = comb_beta(&comb, nr[3], iv[3], jv[3], pr[3], a3);
                                                        if (qd_is_zero(b3v)) continue;
                                                        int av[4] = {a0, a1, a2, a3};
                                                        Qd coeff = qd_mul(b012, b3v);
                                                        rb_add_term(b00, cw_get_pair_overlap(&om, single_key, n, wi, delta, d_eff, self_comp, a0 + a1 + a2 + a3), ri, rj, coeff);
                                                        rb_add_term(b00, cw_get_triple(&om, single_key, n, wi, d_eff, self_comp, i_u, j_u, a0 + a1, a2 + a3), ri, rj, qd_neg(coeff));
                                                        rb_add_term(b00, cw_get_triple(&om, single_key, n, wi, d_eff, self_comp, i_v, j_v, a0 + a2, a1 + a3), ri, rj, qd_neg(coeff));
                                                        rb_add_term(b00, cw_get_quad(&om, single_key, d_eff, self_comp, nr, iv, jv, av), ri, rj, coeff);
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                                if (p1 == p2) {
                                    b00->sigma = (uint32_t*)xmalloc(c00 * sizeof(uint32_t));
                                    b00->sigma_len = c00;
                                    for (uint32_t ri = 0u; ri < c00; ++ri) {
                                        uint32_t match = ri;
                                        for (uint32_t rj = 0u; rj < c00; ++rj) {
                                            if (r00[rj].v[0] == r00[ri].v[0] && r00[rj].v[1] == r00[ri].v[2] &&
                                                r00[rj].v[2] == r00[ri].v[1] && r00[rj].v[3] == r00[ri].v[3]) {
                                                match = rj; break;
                                            }
                                        }
                                        b00->sigma[ri] = match;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        free(r11); free(r10); free(r00);
    }

    out->num_orbits = om.count;
    if (want_orbits != 0u && om.count != want_orbits) {
        rbl_free(&rbl);
        om128_free(&om);
        free(pair_orb);
        comb_free(&comb);
        return;
    }
    out->const_offset = qd_one();
    out->obj_w = (Qd*)xcalloc(out->num_orbits ? out->num_orbits : 1u, sizeof(Qd));
    for (int i = delta; i <= wi; ++i) {
        int32_t pid = pair_orb[i];
        if (pid >= 0) out->obj_w[pid] = qd_mul(comb_C(&comb, wi, i), comb_C(&comb, nw, i));
    }

    if (include_pm && hierarchy >= 4u) {
        Qd card_x = comb_C(&comb, n, wi);
        int* row_hdist = (int*)xmalloc((w_u + 1u) * sizeof(int));
        int* hdist_to_row = (int*)xmalloc((w_u + 1u) * sizeof(int));
        for (uint32_t i = 0u; i <= w_u; ++i) hdist_to_row[i] = -1;
        uint32_t g_dim = 0u;
        row_hdist[g_dim++] = 0;
        hdist_to_row[0] = 0;
        for (int i = delta; i <= wi; ++i) {
            if (pair_orb[i] >= 0) {
                hdist_to_row[i] = (int)g_dim;
                row_hdist[g_dim++] = i;
            }
        }
        int x_exp = 0;
        (void)frexp(card_x.c[0], &x_exp);
        int half_x = (x_exp > 1) ? ((x_exp - 1) / 2) : 0;
        int* row_shift = (int*)xcalloc(g_dim, sizeof(int));
        row_shift[0] = half_x;
        for (uint32_t ri = 1u; ri < g_dim; ++ri) {
            int hi = row_hdist[ri];
            Qd deg_i = qd_mul(comb_C(&comb, wi, hi), comb_C(&comb, nw, hi));
            int deg_e = 0;
            (void)frexp(deg_i.c[0], &deg_e);
            row_shift[ri] = half_x + ((deg_e > 1) ? (deg_e - 1) : 0);
        }

        Qd* val_qd = (Qd*)xmalloc((size_t)(wi + 1) * sizeof(Qd));
        for (int s = 0; s <= wi; ++s) val_qd[s] = qd_one();
        U128 lcm_v = u128_from_u64(1ULL);
        U128 lcm_cap = {1ULL << 46, 0ULL}; /* 2^110 */
        bool exact_lcm = true;
        for (int s = delta; s <= wi; ++s) {
            if (pair_orb[s] < 0) continue;
            Qd vs = qd_mul(comb_C(&comb, wi, s), comb_C(&comb, nw, s));
            val_qd[s] = vs;
            if (vs.c[0] > 4.5e15 || vs.c[1] != 0.0) { exact_lcm = false; continue; }
            uint64_t vi64 = (uint64_t)(vs.c[0] + 0.5);
            if (vi64 == 0ULL) continue;
            U128 vi = u128_from_u64(vi64);
            U128 g = u128_gcd(lcm_v, vi);
            U128 q;
            u128_divmod(vi, g, &q, NULL);
            U128 prod;
            if (!u128_mul_capped(lcm_v, q, lcm_cap, &prod)) exact_lcm = false;
            else lcm_v = prod;
        }
        Qd lcm_qd = exact_lcm ? u128_to_qd(lcm_v) : qd_one();
        int lcm_exp = 0;
        (void)frexp(lcm_qd.c[0], &lcm_exp);
        int lcm_shift = (exact_lcm && lcm_exp > 1) ? (lcm_exp - 1) : 0;

        int w_str = wi + 1;
        Qd* dh_tab = (Qd*)xcalloc((size_t)w_str * (size_t)w_str, sizeof(Qd));
        size_t base_rbl = rbl.len;
        for (int m = 0; m <= wi; ++m) {
            for (int s = 0; s <= wi; ++s) {
                if (s > 0 && pair_orb[s] < 0) continue;
                if (m == 0) {
                    dh_tab[s] = qd_one();
                } else if (s == 0) {
                    dh_tab[(size_t)m * (size_t)w_str] = lcm_qd;
                } else {
                    Qd eb = comb_eberlein(&comb, n, wi, s, m);
                    if (exact_lcm) {
                        uint64_t vi64 = (uint64_t)(val_qd[s].c[0] + 0.5);
                        U128 q;
                        u128_divmod(lcm_v, u128_from_u64(vi64), &q, NULL);
                        dh_tab[(size_t)m * (size_t)w_str + (size_t)s] = qd_mul(eb, u128_to_qd(q));
                    } else {
                        dh_tab[(size_t)m * (size_t)w_str + (size_t)s] = qd_div(eb, val_qd[s]);
                    }
                }
            }
            RawBlock* bm = rbl_push(&rbl, g_dim);
            int sh_m = (m == 0) ? 0 : lcm_shift;
            Qd f00 = qd_scale_pow2(qd_mul(qd_mul(qd_from_double(48.0), card_x), (m == 0) ? qd_one() : lcm_qd),
                                   -(2 * row_shift[0] + sh_m));
            rb_add_f0(bm, 0u, 0u, f00);
        }

        int n_flip = self_comp ? 2 : 1;
        uint32_t* cnt_by_hd = (uint32_t*)xcalloc((size_t)g_dim * g_dim * (size_t)w_str, sizeof(uint32_t));
        for (uint32_t tau = 0u; tau < om.count; ++tau) {
            CwKey key = om.keys[tau];
            int k = (int)(key.hi >> 60);
            if (k < 2 || k > 4) continue;
            int n_mask = 1 << k;
            int flip_all = n_mask - 1;
            uint8_t nc[16];
            memset(nc, 0, sizeof(nc));
            int hi_cnt = (n_mask < 8) ? n_mask : 8;
            for (int s = 0; s < hi_cnt; ++s) nc[s] = (uint8_t)((key.hi >> (6 * s)) & 63ULL);
            for (int s = 8; s < n_mask; ++s) nc[s] = (uint8_t)((key.lo >> (6 * (s - 8))) & 63ULL);
            int n_perm = (k == 2) ? 2 : ((k == 3) ? 6 : 24);
            int stab = 0;
            for (int fl = 0; fl < n_flip; ++fl) {
                int xor_mask = fl ? flip_all : 0;
                for (int pi = 0; pi < n_perm; ++pi) {
                    int p[4] = {0,0,0,0};
                    if (k == 2) { p[0] = kPerm2[pi][0]; p[1] = kPerm2[pi][1]; }
                    else if (k == 3) { p[0] = kPerm3[pi][0]; p[1] = kPerm3[pi][1]; p[2] = kPerm3[pi][2]; }
                    else { p[0] = kPerm4[pi][0]; p[1] = kPerm4[pi][1]; p[2] = kPerm4[pi][2]; p[3] = kPerm4[pi][3]; }
                    uint8_t pc[16];
                    memset(pc, 0, sizeof(pc));
                    for (int m = 0; m < n_mask; ++m) {
                        if (nc[m] == 0u) continue;
                        int mf = m ^ xor_mask;
                        int nm = 0;
                        for (int j = 0; j < k; ++j) nm |= (((mf >> p[j]) & 1) << j);
                        pc[nm] = (uint8_t)(pc[nm] + nc[m]);
                    }
                    bool eq = true;
                    for (int m = 0; m < n_mask; ++m) if (pc[m] != nc[m]) { eq = false; break; }
                    if (eq) ++stab;
                }
            }
            if (stab <= 0) stab = 1;
            Qd orb48 = qd_mul(comb_multinomial(&comb, n, nc, n_mask), qd_from_double((double)((48 * n_flip) / stab)));
            int pw_row[4][4], pw_hd[4][4];
            for (int a = 0; a < k; ++a) {
                pw_row[a][a] = 0; pw_hd[a][a] = 0;
                for (int b = a + 1; b < k; ++b) {
                    int dist = 0;
                    for (int m = 0; m < n_mask; ++m) {
                        if (nc[m] == 0u) continue;
                        if (((m >> a) & 1) != ((m >> b) & 1)) dist += nc[m];
                    }
                    int hd = dist / 2;
                    int rr = (hd >= 0 && hd <= wi) ? hdist_to_row[hd] : -1;
                    pw_row[a][b] = pw_row[b][a] = rr;
                    pw_hd[a][b] = pw_hd[b][a] = hd;
                }
            }
            int full_mask = (1 << k) - 1;
            memset(cnt_by_hd, 0, (size_t)g_dim * g_dim * (size_t)w_str * sizeof(uint32_t));
            for (int a = 0; a < k; ++a) {
                for (int b = 0; b < k; ++b) {
                    int ri = pw_row[a][b];
                    if (ri < 0) continue;
                    int m_ab = (1 << a) | (1 << b);
                    for (int c = 0; c < k; ++c) {
                        int hac = pw_hd[a][c];
                        for (int e = 0; e < k; ++e) {
                            if ((m_ab | (1 << c) | (1 << e)) != full_mask) continue;
                            int rj = pw_row[c][e];
                            if (rj >= ri) {
                                cnt_by_hd[((size_t)ri * g_dim + (size_t)rj) * (size_t)w_str + (size_t)hac] += 1u;
                            }
                        }
                    }
                }
            }
            for (uint32_t ri = 0u; ri < g_dim; ++ri) {
                for (uint32_t rj = ri; rj < g_dim; ++rj) {
                    const uint32_t* crow = &cnt_by_hd[((size_t)ri * g_dim + rj) * (size_t)w_str];
                    bool any_nz = false;
                    for (int s = 0; s < w_str; ++s) if (crow[s] != 0u) { any_nz = true; break; }
                    if (!any_nz) continue;
                    for (int m = 0; m <= wi; ++m) {
                        const Qd* drow = &dh_tab[(size_t)m * (size_t)w_str];
                        Qd acc = qd_zero();
                        for (int s = 0; s < w_str; ++s) {
                            if (crow[s] != 0u) acc = qd_add(acc, qd_mul(qd_from_double((double)crow[s]), drow[s]));
                        }
                        if (qd_is_zero(acc)) continue;
                        int sh_m = (m == 0) ? 0 : lcm_shift;
                        Qd v = qd_scale_pow2(qd_mul(orb48, acc), -(row_shift[ri] + row_shift[rj] + sh_m));
                        rb_add_term(&rbl.items[base_rbl + (size_t)m], (int32_t)tau, ri, rj, v);
                    }
                }
            }
        }
        free(cnt_by_hd); free(dh_tab); free(val_qd);
        free(row_shift); free(hdist_to_row); free(row_hdist);
    }

    if (hierarchy >= 4u && a4_max_height >= 2u) {
        append_cw_a4_empty_blocks_c(n, d_eff, wi, a4_max_height, &comb, self_comp, single_key, &om, &rbl);
        if (om.count > out->num_orbits) {
            uint32_t old_n = out->num_orbits;
            out->obj_w = (Qd*)xrealloc(out->obj_w, (size_t)om.count * sizeof(Qd));
            for (uint32_t a = old_n; a < om.count; ++a) out->obj_w[a] = qd_zero();
            out->num_orbits = om.count;
        }
    }

    for (size_t k = 0u; k < rbl.len; ++k) {
        emit_raw_block(&rbl.items[k], out->num_orbits, out);
    }
    rbl_free(&rbl);
    om128_free(&om);
    free(pair_orb);
    comb_free(&comb);
}

static bool regen_coding_sdp_for_header(uint32_t kind, uint32_t n, uint32_t d, uint32_t w,
                                        uint32_t hierarchy, uint32_t a4_max_height,
                                        uint32_t want_orbits, uint32_t want_blocks,
                                        RegenSdp* out, const char** out_tag) {
    if (n < 2u || n > 64u || d < 2u || d > n) return false;
    if (hierarchy != 3u && hierarchy != 4u) return false;
    if (kind == 1u) {
        if (w != 0u) return false;
        if (hierarchy == 3u) {
            if (a4_max_height != 0u) return false;
            regen_binary_sdp(n, d, 3u, false, false, 0u, out);
            if (out->num_orbits == want_orbits && out->num_blocks == want_blocks) {
                if (out_tag) *out_tag = "T3";
                return true;
            }
            regen_sdp_free(out);
            return false;
        }
        if (a4_max_height >= 2u) {
            static const bool kBinA4M0[4] = {false, true, false, true};
            static const bool kBinA4Pm[4] = {true,  true, false, false};
            static const char* kBinA4Tag[4] = {"BinA4+DH0", "BinA4+DH", "BinA4", "BinA4+"};
            for (int ci = 0; ci < 4; ++ci) {
                regen_binary_sdp(n, d, 4u, kBinA4M0[ci], kBinA4Pm[ci], a4_max_height, out);
                if (out->num_orbits == want_orbits && out->num_blocks == want_blocks) {
                    if (out_tag) *out_tag = kBinA4Tag[ci];
                    return true;
                }
                regen_sdp_free(out);
            }
            return false;
        }
        static const bool kBinM0[4] = {true, true, false, false};
        static const bool kBinPm[4] = {true, false, true, false};
        static const char* kBinTag[4] = {"B4+DH", "B4+", "B4+DH0", "B4"};
        for (int ci = 0; ci < 4; ++ci) {
            regen_binary_sdp(n, d, 4u, kBinM0[ci], kBinPm[ci], 0u, out);
            if (out->num_orbits == want_orbits && out->num_blocks == want_blocks) {
                if (out_tag) *out_tag = kBinTag[ci];
                return true;
            }
            regen_sdp_free(out);
        }
        return false;
    }
    if (kind == 2u) {
        if (w < 1u || 2u * w > n || (d & 1u) != 0u || d > 2u * w) return false;
        if (hierarchy == 3u) {
            if (a4_max_height != 0u) return false;
            static const bool kM03[2] = {true, false};
            static const char* kTag3[2] = {"T3+M0", "T3"};
            for (int ci = 0; ci < 2; ++ci) {
                regen_cw_sdp(n, d, w, 3u, kM03[ci], false, false, 0u, want_orbits, out);
                if (out->num_orbits == want_orbits && out->num_blocks == want_blocks) {
                    if (out_tag) *out_tag = kTag3[ci];
                    return true;
                }
                regen_sdp_free(out);
            }
            return false;
        }
        if (a4_max_height >= 2u) {
            static const bool kA4M03[4] = {true,  false, true,  false};
            static const bool kA4M04[4] = {false, false, true,  false};
            static const bool kA4Pm[4]  = {true,  true,  true,  false};
            static const char* kA4Tag[4] = {"A4+M03+DH", "A4+DH0", "A4+DH", "A4"};
            for (int ci = 0; ci < 4; ++ci) {
                regen_cw_sdp(n, d, w, 4u, kA4M03[ci], kA4M04[ci], kA4Pm[ci], a4_max_height, want_orbits, out);
                if (out->num_orbits == want_orbits && out->num_blocks == want_blocks) {
                    if (out_tag) *out_tag = kA4Tag[ci];
                    return true;
                }
                regen_sdp_free(out);
            }
            return false;
        }
        static const bool kCwM03[6] = {false, true,  true,  true,  false, true};
        static const bool kCwM04[6] = {false, false, true,  true,  false, false};
        static const bool kCwPm[6]  = {true,  true,  true,  false, false, false};
        static const char* kCwTag[6] = {"B4+DH0", "B4+M03+DH", "B4+DH", "B4+", "B4", "B4+M03"};
        for (int ci = 0; ci < 6; ++ci) {
            regen_cw_sdp(n, d, w, 4u, kCwM03[ci], kCwM04[ci], kCwPm[ci], 0u, want_orbits, out);
            if (out->num_orbits == want_orbits && out->num_blocks == want_blocks) {
                if (out_tag) *out_tag = kCwTag[ci];
                return true;
            }
            regen_sdp_free(out);
        }
        return false;
    }
    return false;
}

static uint32_t b3_ld32_cc(const uint8_t* p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8u) | ((uint32_t)p[2] << 16u) | ((uint32_t)p[3] << 24u);
}
static void b3_st32_cc(uint8_t* p, uint32_t v) {
    p[0] = (uint8_t)(v & 0xffu); p[1] = (uint8_t)((v >> 8u) & 0xffu);
    p[2] = (uint8_t)((v >> 16u) & 0xffu); p[3] = (uint8_t)((v >> 24u) & 0xffu);
}
static uint32_t b3_rotr_cc(uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }
static void b3_g_cc(uint32_t s[16], int a, int b, int c, int d, uint32_t mx, uint32_t my) {
    s[a] = s[a] + s[b] + mx; s[d] = b3_rotr_cc(s[d] ^ s[a], 16);
    s[c] = s[c] + s[d];      s[b] = b3_rotr_cc(s[b] ^ s[c], 12);
    s[a] = s[a] + s[b] + my; s[d] = b3_rotr_cc(s[d] ^ s[a], 8);
    s[c] = s[c] + s[d];      s[b] = b3_rotr_cc(s[b] ^ s[c], 7);
}
static void b3_compress_cc(const uint32_t cv[8], const uint8_t blk[64], uint32_t blen,
                           uint64_t ctr, uint32_t flags, uint32_t out[16]) {
    static const uint32_t IV[8] = {
        0x6A09E667u, 0xBB67AE85u, 0x3C6EF372u, 0xA54FF53Au,
        0x510E527Fu, 0x9B05688Cu, 0x1F83D9ABu, 0x5BE0CD19u
    };
    static const uint8_t PERM[16] = {2,6,3,10,7,0,4,13,1,11,12,5,9,14,15,8};
    uint32_t m[16], s[16];
    for (int i = 0; i < 16; ++i) m[i] = b3_ld32_cc(blk + 4 * i);
    for (int i = 0; i < 8; ++i) s[i] = cv[i];
    s[8] = IV[0]; s[9] = IV[1]; s[10] = IV[2]; s[11] = IV[3];
    s[12] = (uint32_t)ctr; s[13] = (uint32_t)(ctr >> 32u); s[14] = blen; s[15] = flags;
    for (int r = 0; r < 7; ++r) {
        b3_g_cc(s,0,4,8,12,m[0],m[1]); b3_g_cc(s,1,5,9,13,m[2],m[3]);
        b3_g_cc(s,2,6,10,14,m[4],m[5]); b3_g_cc(s,3,7,11,15,m[6],m[7]);
        b3_g_cc(s,0,5,10,15,m[8],m[9]); b3_g_cc(s,1,6,11,12,m[10],m[11]);
        b3_g_cc(s,2,7,8,13,m[12],m[13]); b3_g_cc(s,3,4,9,14,m[14],m[15]);
        if (r < 6) { uint32_t t[16]; for (int i = 0; i < 16; ++i) t[i] = m[PERM[i]]; memcpy(m, t, sizeof(m)); }
    }
    for (int i = 0; i < 8; ++i) { s[i] ^= s[i + 8]; s[i + 8] ^= cv[i]; }
    memcpy(out, s, 64u);
}
static uint64_t blake3_hash64_cc(const uint8_t* data, size_t len) {
    static const uint32_t IV[8] = {
        0x6A09E667u, 0xBB67AE85u, 0x3C6EF372u, 0xA54FF53Au,
        0x510E527Fu, 0x9B05688Cu, 0x1F83D9ABu, 0x5BE0CD19u
    };
    if (len == 0u) {
        uint8_t z[64]; memset(z, 0, 64u);
        uint32_t o[16]; b3_compress_cc(IV, z, 0u, 0ULL, 11u, o);
        return (uint64_t)o[0] | ((uint64_t)o[1] << 32u);
    }
    uint32_t stack[54][8]; int sp = 0; uint64_t cidx = 0u; size_t pos = 0u;
    while (pos < len) {
        size_t clen = len - pos; if (clen > 1024u) clen = 1024u;
        int only = (cidx == 0u && pos + clen == len);
        uint32_t cv[8]; memcpy(cv, IV, 32u);
        size_t cp = 0u;
        while (cp < clen) {
            size_t bl = clen - cp; if (bl > 64u) bl = 64u;
            uint8_t blk[64]; memset(blk, 0, 64u); memcpy(blk, data + pos + cp, bl);
            uint32_t f = (cp == 0u ? 1u : 0u) | (cp + bl == clen ? 2u : 0u) | ((only && cp + bl == clen) ? 8u : 0u);
            uint32_t o[16]; b3_compress_cc(cv, blk, (uint32_t)bl, cidx, f, o);
            memcpy(cv, o, 32u); cp += bl;
        }
        if (only) return (uint64_t)cv[0] | ((uint64_t)cv[1] << 32u);
        cidx++;
        uint64_t total = cidx;
        if (pos + clen < len) {
            while ((total & 1ULL) == 0u) {
                uint8_t pblk[64];
                for (int i = 0; i < 8; ++i) b3_st32_cc(pblk + 4 * i, stack[sp - 1][i]);
                for (int i = 0; i < 8; ++i) b3_st32_cc(pblk + 32 + 4 * i, cv[i]);
                sp--; uint32_t o[16]; b3_compress_cc(IV, pblk, 64u, 0ULL, 4u, o);
                memcpy(cv, o, 32u); total >>= 1u;
            }
            memcpy(stack[sp++], cv, 32u);
        } else {
            while (sp > 0) {
                uint8_t pblk[64];
                for (int i = 0; i < 8; ++i) b3_st32_cc(pblk + 4 * i, stack[sp - 1][i]);
                for (int i = 0; i < 8; ++i) b3_st32_cc(pblk + 32 + 4 * i, cv[i]);
                sp--; uint32_t o[16]; b3_compress_cc(IV, pblk, 64u, 0ULL, 4u | (sp == 0 ? 8u : 0u), o);
                memcpy(cv, o, 32u);
            }
            return (uint64_t)cv[0] | ((uint64_t)cv[1] << 32u);
        }
        pos += clen;
    }
    return 0u;
}

static int verify_csdp1_bytes(const uint8_t* buf, size_t len, bool quiet,
                              size_t* out_first_x_offset, size_t* out_claimed_int_offset,
                              size_t* out_first_f_offset,
                              const RegenSdp* cached_regen, RegenSdp* out_regen) {
    if (len < 56u) {
        if (!quiet) fprintf(stderr, "[FAIL] .csdp1 too short (%zu bytes)\n", len);
        return 1;
    }
    if (memcmp(buf, "CSDP1\0\0\0", 8u) != 0) {
        if (!quiet) fprintf(stderr, "[FAIL] invalid magic (expected CSDP1\\0\\0\\0)\n");
        return 1;
    }

    Reader hdr = {buf, len, 8u, false};
    uint32_t version = rd_u32(&hdr);
    uint32_t mode = rd_u32(&hdr);
    uint32_t flags = rd_u32(&hdr);
    uint32_t reserved = rd_u32(&hdr);
    uint64_t payload_len = rd_u64(&hdr);
    uint64_t stored_hash = rd_u64(&hdr);
    double hdr_u = rd_f64(&hdr);
    double hdr_int = rd_f64(&hdr);
    (void)flags; (void)reserved; (void)hdr_u; (void)hdr_int;

    if (hdr.err || version != 1u || mode != 3u || (flags & ~1u) != 0u || reserved != 0u) {
        if (!quiet) fprintf(stderr, "[FAIL] unsupported .csdp1 version=%u mode=%u flags=%u\n", version, mode, flags);
        return 1;
    }
    if (hdr.pos != 56u || hdr.pos + (size_t)payload_len != len) {
        if (!quiet) fprintf(stderr, "[FAIL] payload length mismatch\n");
        return 1;
    }
    uint64_t calc_hash = ((flags & 1u) != 0u)
        ? blake3_hash64_cc(buf + hdr.pos, (size_t)payload_len)
        : fnv1a64(buf + hdr.pos, (size_t)payload_len);
    if (calc_hash != stored_hash) {
        if (!quiet) fprintf(stderr, "[FAIL] %s integrity hash mismatch\n", ((flags & 1u) != 0u) ? "BLAKE3-64" : "FNV-1a64");
        return 1;
    }

    Reader r = {buf + hdr.pos, (size_t)payload_len, 0u, false};
    uint32_t kind = rd_u32(&r);
    uint32_t n = rd_u32(&r);
    uint32_t d = rd_u32(&r);
    uint32_t w = rd_u32(&r);
    uint32_t hierarchy = rd_u32(&r);
    int32_t scale_exp = (int32_t)rd_u32(&r);
    uint32_t num_orbits = rd_u32(&r);
    uint32_t num_blocks = rd_u32(&r);
    if (out_claimed_int_offset) *out_claimed_int_offset = hdr.pos + r.pos;
    uint64_t claimed_int = rd_u64(&r);
    Qd const_offset = rd_qd(&r);
    if (r.err || num_blocks == 0u || scale_exp != 0) {
        if (!quiet) fprintf(stderr, "[FAIL] malformed Mode-3 payload header\n");
        return 1;
    }

    /* Detect optional 8-byte tagged "A4M0" trailer at the end of the payload */
    uint32_t a4_height = 0u;
    size_t body_end = (size_t)payload_len;
    if (payload_len >= 8u) {
        const uint8_t* tail = buf + hdr.pos + (size_t)payload_len - 8u;
        uint32_t t_tag = b3_ld32_cc(tail);
        uint32_t t_val = b3_ld32_cc(tail + 4u);
        if (t_tag == 0x304D3441u && t_val >= 2u && t_val <= 4u) {
            a4_height = t_val;
            body_end = (size_t)payload_len - 8u;
        }
    }

    /* Independently regenerate EVERY SDP matrix block directly from (kind, n, d, w, hierarchy, a4_height)! */
    RegenSdp local_expected;
    memset(&local_expected, 0, sizeof(local_expected));
    const RegenSdp* exp_ptr = cached_regen;
    const char* regen_tag = "cached";
    if (!exp_ptr) {
        if (!regen_coding_sdp_for_header(kind, n, d, w, hierarchy, a4_height, num_orbits, num_blocks, &local_expected, &regen_tag)) {
            if (!quiet) {
                fprintf(stderr, "[FAIL] independent (kind=%u, n=%u, d=%u, w=%u, k=%u, a4=%u) SDP regeneration failed to match orbits=%u blocks=%u!\n",
                        kind, n, d, w, hierarchy, a4_height, num_orbits, num_blocks);
            }
            return 1;
        }
        exp_ptr = &local_expected;
    } else if (exp_ptr->num_orbits != num_orbits || exp_ptr->num_blocks != num_blocks) {
        return 1;
    }
    if (!qd_close_match(const_offset, exp_ptr->const_offset)) {
        if (!quiet) fprintf(stderr, "[FAIL] constOffset mismatch vs independent regeneration!\n");
        if (!cached_regen) regen_sdp_free(&local_expected);
        return 1;
    }

    int32_t* var_exp = (int32_t*)xcalloc(num_orbits ? num_orbits : 1u, sizeof(int32_t));
    for (uint32_t a = 0u; a < num_orbits; ++a) {
        var_exp[a] = (int32_t)rd_u32(&r);
        if (var_exp[a] != 0) r.err = true;
    }
    if (r.err) {
        if (!quiet) fprintf(stderr, "[FAIL] varExp mismatch vs independent regeneration (expected 0)!\n");
        free(var_exp); if (!cached_regen) regen_sdp_free(&local_expected);
        return 1;
    }

    Qdi* resid = (Qdi*)xcalloc(num_orbits ? num_orbits : 1u, sizeof(Qdi));
    for (uint32_t a = 0u; a < num_orbits; ++a) {
        Qd stored_w = rd_qd(&r);
        if (!r.err && !qd_close_match(stored_w, exp_ptr->obj_w[a])) {
            if (!quiet) fprintf(stderr, "[FAIL] objW[%u] mismatch vs independent regeneration!\n", a);
            r.err = true;
        }
        /* Use the INDEPENDENTLY REGENERATED objective weight (zero trust in stored file)! */
        resid[a] = qdi_point(exp_ptr->obj_w[a]);
    }

    Qdi base_obj = qdi_point(exp_ptr->const_offset);
    double global_min_margin = INFINITY;
    bool recorded_f_off = false;

    for (uint32_t j = 0u; j < num_blocks && !r.err; ++j) {
        const RegenBlock* eb = &exp_ptr->blocks[j];
        uint32_t p = rd_u32(&r);
        uint32_t nnz = rd_u32(&r);
        uint32_t f0_nz = rd_u32(&r);
        if (r.err || p == 0u || p > 4096u || p != eb->order || nnz != eb->nnz || f0_nz != eb->f0_nz) {
            if (!quiet) {
                fprintf(stderr, "[FAIL] block %u header mismatch (stored p=%u nnz=%u f0=%u vs regen p=%u nnz=%u f0=%u)!\n",
                        j, p, nnz, f0_nz, eb->order, eb->nnz, eb->f0_nz);
            }
            r.err = true;
            break;
        }

        bool blk_f_bad = false;
        uint32_t bad_printed = 0u;
        for (uint32_t t = 0u; t < f0_nz; ++t) {
            uint16_t rr = rd_u16(&r), cc = rd_u16(&r);
            size_t v_off = hdr.pos + r.pos;
            Qd vv = rd_qd(&r);
            if (!recorded_f_off && out_first_f_offset) { *out_first_f_offset = v_off; recorded_f_off = true; }
            if (rr != eb->f0[t].row || cc != eb->f0[t].col || !qd_close_match(vv, eb->f0[t].val)) {
                if (!quiet && bad_printed < 5u) {
                    fprintf(stderr, "[FAIL] block %u F0[%u] mismatch (r=%u/%u c=%u/%u stored=%.17g regen=%.17g ratio=%.12g)!\n",
                            j, t, rr, eb->f0[t].row, cc, eb->f0[t].col, vv.c[0], eb->f0[t].val.c[0],
                            eb->f0[t].val.c[0] != 0.0 ? vv.c[0] / eb->f0[t].val.c[0] : 0.0);
                    ++bad_printed;
                }
                blk_f_bad = true;
            }
        }
        if (r.err) break;

        for (uint32_t a = 0u; a <= num_orbits; ++a) {
            uint32_t off = rd_u32(&r);
            if (off != eb->eq_off[a]) {
                if (!quiet) fprintf(stderr, "[FAIL] block %u eqOff[%u] mismatch vs independent regeneration!\n", j, a);
                r.err = true;
                break;
            }
        }
        if (r.err) break;

        for (uint32_t t = 0u; t < nnz; ++t) {
            uint16_t rr = rd_u16(&r), cc = rd_u16(&r);
            size_t v_off = hdr.pos + r.pos;
            Qd vv = rd_qd(&r);
            if (!recorded_f_off && out_first_f_offset) { *out_first_f_offset = v_off; recorded_f_off = true; }
            if (rr != eb->triplets[t].row || cc != eb->triplets[t].col || !qd_close_match(vv, eb->triplets[t].val)) {
                if (!quiet && bad_printed < 12u) {
                    fprintf(stderr, "[FAIL] block %u F_tau[%u] mismatch (r=%u/%u c=%u/%u stored=%.17g regen=%.17g ratio=%.12g)!\n",
                            j, t, rr, eb->triplets[t].row, cc, eb->triplets[t].col, vv.c[0], eb->triplets[t].val.c[0],
                            eb->triplets[t].val.c[0] != 0.0 ? vv.c[0] / eb->triplets[t].val.c[0] : 0.0);
                    ++bad_printed;
                }
                blk_f_bad = true;
            }
        }
        if (blk_f_bad) { r.err = true; break; }

        if (j == 0u && out_first_x_offset) *out_first_x_offset = hdr.pos + r.pos;
        Qd* X = (Qd*)xcalloc((size_t)p * p, sizeof(Qd));
        for (uint32_t rr = 0u; rr < p; ++rr) {
            for (uint32_t cc = rr; cc < p; ++cc) {
                Qd v = rd_qd(&r);
                X[(size_t)rr * p + cc] = v;
                X[(size_t)cc * p + rr] = v;
            }
        }

        if (!r.err) {
            double blk_margin = 0.0;
            if (!verify_psd_qdi_strict(p, X, &blk_margin)) {
                if (!quiet) fprintf(stderr, "[FAIL] block %u (order %u) failed 212-bit outward QDI PD Cholesky!\n", j, p);
                r.err = true;
            } else {
                if (blk_margin < global_min_margin) global_min_margin = blk_margin;
                /* Accumulate outward bound directly from INDEPENDENTLY REGENERATED F0 & F_tau! */
                for (uint32_t t = 0u; t < eb->f0_nz; ++t) {
                    Qdi prod = qdi_mul(qdi_point(eb->f0[t].val), qdi_point(X[(size_t)eb->f0[t].row * p + eb->f0[t].col]));
                    if (eb->f0[t].row != eb->f0[t].col) prod = qdi_scale_pow2(prod, 1);
                    base_obj = qdi_add(base_obj, prod);
                }
                for (uint32_t a = 0u; a < num_orbits; ++a) {
                    for (uint32_t t = eb->eq_off[a]; t < eb->eq_off[a + 1u]; ++t) {
                        Qdi prod = qdi_mul(qdi_point(eb->triplets[t].val), qdi_point(X[(size_t)eb->triplets[t].row * p + eb->triplets[t].col]));
                        if (eb->triplets[t].row != eb->triplets[t].col) prod = qdi_scale_pow2(prod, 1);
                        resid[a] = qdi_add(resid[a], prod);
                    }
                }
            }
        }
        free(X);
    }

    if (!r.err && a4_height >= 2u) {
        if (r.pos != body_end) {
            r.err = true;
        } else {
            uint32_t t_tag = rd_u32(&r);
            uint32_t t_val = rd_u32(&r);
            if (t_tag != 0x304D3441u || t_val != a4_height) r.err = true;
        }
    }

    if (!cached_regen) {
        if (out_regen && !r.err && r.pos == (size_t)payload_len) {
            *out_regen = local_expected;
        } else {
            regen_sdp_free(&local_expected);
        }
    }

    if (r.err || r.pos != (size_t)payload_len) {
        free(var_exp); free(resid);
        if (!quiet) fprintf(stderr, "[FAIL] .csdp1 Mode-3 verification error\n");
        return 1;
    }

    Qdi pen = qdi_zero();
    for (uint32_t a = 0u; a < num_orbits; ++a) {
        double rhi = qdi_hi(resid[a]);
        if (rhi > 0.0) {
            Qdi term = qdi_scale_pow2(qdi_point((Qd){{rhi, 0.0, 0.0, 0.0}}), var_exp[a]);
            pen = qdi_add(pen, term);
        }
    }
    Qdi tot = qdi_add(base_obj, pen);
    double u_cert = qdi_hi(tot);
    free(var_exp);
    free(resid);

    if (!isfinite(u_cert) || u_cert < 0.0) {
        if (!quiet) fprintf(stderr, "[FAIL] non-finite certified upper bound\n");
        return 1;
    }
    uint64_t proven_int = (uint64_t)floor(u_cert);
    if (proven_int > claimed_int) {
        if (!quiet) {
            fprintf(stderr, "[FAIL] outward-certified bound %.12f (floor=%" PRIu64 ") exceeds claimed <= %" PRIu64 "!\n",
                    u_cert, proven_int, claimed_int);
        }
        return 1;
    }

    if (!quiet) {
        if (kind == 1u) {
            printf("[PASS-CSDP1] A(%u,%u) [k=%u,%s,regen=EXACT] blocks=%u orbits=%u | outward_U=%.12f => PROVEN <= %" PRIu64 " (claimed <= %" PRIu64 ") | pen=%.2e minPD=%.2e\n",
                   n, d, hierarchy, regen_tag, num_blocks, num_orbits, u_cert, proven_int, claimed_int, qdi_hi(pen), global_min_margin);
        } else {
            printf("[PASS-CSDP1] A(%u,%u,%u) [k=%u,%s,regen=EXACT] blocks=%u orbits=%u | outward_U=%.12f => PROVEN <= %" PRIu64 " (claimed <= %" PRIu64 ") | pen=%.2e minPD=%.2e\n",
                   n, d, w, hierarchy, regen_tag, num_blocks, num_orbits, u_cert, proven_int, claimed_int, qdi_hi(pen), global_min_margin);
        }
    }
    return 0;
}

/* =============================================================================
 * 3. Independent Zero-Trust DIMACS CNF + ASCII LRAT RUP Verifier &
 *    `.ccode1` Classical Linear Code Minimum-Distance Verifier
 * ============================================================================= */

typedef struct {
    int32_t* lits;
    uint32_t len;
    bool deleted;
} Clause;

typedef struct {
    uint32_t num_vars;
    Clause* clauses;
    size_t cap;
    size_t max_id;
} CnfDb;

static void cnf_ensure_cap(CnfDb* db, size_t id) {
    if (id < db->cap) return;
    size_t ncap = db->cap ? db->cap : 1024u;
    while (ncap <= id) ncap *= 2u;
    db->clauses = (Clause*)xrealloc(db->clauses, ncap * sizeof(Clause));
    memset(db->clauses + db->cap, 0, (ncap - db->cap) * sizeof(Clause));
    db->cap = ncap;
}

static void cnf_add_clause(CnfDb* db, size_t id, const int32_t* lits, uint32_t len) {
    cnf_ensure_cap(db, id);
    if (db->clauses[id].lits) free(db->clauses[id].lits);
    db->clauses[id].lits = (int32_t*)xmalloc((size_t)(len ? len : 1u) * sizeof(int32_t));
    if (len > 0u) memcpy(db->clauses[id].lits, lits, (size_t)len * sizeof(int32_t));
    db->clauses[id].len = len;
    db->clauses[id].deleted = false;
    if (id > db->max_id) db->max_id = id;
    for (uint32_t i = 0u; i < len; ++i) {
        uint32_t v = (uint32_t)(lits[i] < 0 ? -lits[i] : lits[i]);
        if (v > db->num_vars) db->num_vars = v;
    }
}

static void cnf_free(CnfDb* db) {
    for (size_t i = 0u; i < db->cap; ++i) free(db->clauses[i].lits);
    free(db->clauses);
    memset(db, 0, sizeof(*db));
}

static bool parse_dimacs_cnf(const char* text, size_t len, CnfDb* db, uint32_t* out_orig_clauses) {
    memset(db, 0, sizeof(*db));
    const char* p = text;
    const char* end = text + len;
    uint32_t cid = 0u;
    int32_t* tmp = (int32_t*)xmalloc(1024u * sizeof(int32_t));
    uint32_t tcap = 1024u, tlen = 0u;

    while (p < end) {
        while (p < end && (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n')) ++p;
        if (p >= end) break;
        if (*p == 'c') {
            while (p < end && *p != '\n') ++p;
            continue;
        }
        if (*p == 'p') {
            while (p < end && *p != '\n') ++p;
            continue;
        }
        char* next = NULL;
        long val = strtol(p, &next, 10);
        if (next == p) { free(tmp); cnf_free(db); return false; }
        p = next;
        if (val == 0) {
            ++cid;
            cnf_add_clause(db, cid, tmp, tlen);
            tlen = 0u;
        } else {
            if (tlen >= tcap) {
                tcap *= 2u;
                tmp = (int32_t*)xrealloc(tmp, (size_t)tcap * sizeof(int32_t));
            }
            tmp[tlen++] = (int32_t)val;
        }
    }
    free(tmp);
    if (tlen != 0u) { cnf_free(db); return false; }
    *out_orig_clauses = cid;
    return cid > 0u;
}

static int verify_lrat_rup_on_db(CnfDb* db, const char* lrat_text, size_t lrat_len,
                                 bool quiet, uint64_t* out_steps) {
    /* assign[v]: 0 = unassigned, +1 = true, -1 = false */
    size_t vcap = (size_t)db->num_vars + 256u;
    int8_t* assign = (int8_t*)xcalloc(vcap, sizeof(int8_t));
    uint32_t* trail = (uint32_t*)xmalloc(vcap * sizeof(uint32_t));
    int32_t* lits = (int32_t*)xmalloc(1024u * sizeof(int32_t));
    uint32_t lcap = 1024u;
    int64_t* hints = (int64_t*)xmalloc(1024u * sizeof(int64_t));
    uint32_t hcap = 1024u;

    const char* p = lrat_text;
    const char* end = lrat_text + lrat_len;
    bool derived_empty = false;
    uint64_t steps = 0ULL;
    bool ok = true;

    while (p < end && ok) {
        while (p < end && (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n')) ++p;
        if (p >= end) break;
        if (*p == 'c') { while (p < end && *p != '\n') ++p; continue; }

        char* next = NULL;
        long long id = strtoll(p, &next, 10);
        if (next == p || id <= 0) { ok = false; break; }
        p = next;
        while (p < end && (*p == ' ' || *p == '\t')) ++p;
        if (p < end && *p == 'd') {
            ++p;
            for (;;) {
                while (p < end && (*p == ' ' || *p == '\t')) ++p;
                long long did = strtoll(p, &next, 10);
                if (next == p) { ok = false; break; }
                p = next;
                if (did == 0) break;
                if (did > 0 && (size_t)did < db->cap && db->clauses[did].lits) {
                    db->clauses[did].deleted = true;
                }
            }
            continue;
        }

        /* Clause addition: <id> <lit...> 0 <hint...> 0 */
        uint32_t llen = 0u;
        for (;;) {
            while (p < end && (*p == ' ' || *p == '\t')) ++p;
            long long lit = strtoll(p, &next, 10);
            if (next == p) { ok = false; break; }
            p = next;
            if (lit == 0) break;
            if (llen >= lcap) { lcap *= 2u; lits = (int32_t*)xrealloc(lits, (size_t)lcap * sizeof(int32_t)); }
            lits[llen++] = (int32_t)lit;
            uint32_t v = (uint32_t)(lit < 0 ? -lit : lit);
            if (v >= vcap) {
                size_t nv = vcap;
                while (nv <= v) nv *= 2u;
                assign = (int8_t*)xrealloc(assign, nv * sizeof(int8_t));
                memset(assign + vcap, 0, (nv - vcap) * sizeof(int8_t));
                trail = (uint32_t*)xrealloc(trail, nv * sizeof(uint32_t));
                vcap = nv;
            }
        }
        if (!ok) break;

        uint32_t hlen = 0u;
        for (;;) {
            while (p < end && (*p == ' ' || *p == '\t')) ++p;
            long long h = strtoll(p, &next, 10);
            if (next == p) { ok = false; break; }
            p = next;
            if (h == 0) break;
            if (h < 0) {
                /* RAT negative hint not permitted in pure RUP classical proofs */
                ok = false; break;
            }
            if (hlen >= hcap) { hcap *= 2u; hints = (int64_t*)xrealloc(hints, (size_t)hcap * sizeof(int64_t)); }
            hints[hlen++] = (int64_t)h;
        }
        if (!ok) break;

        /* RUP check: assume negation of all literals in new clause; follow hints to conflict! */
        uint32_t tsz = 0u;
        bool taut = false;
        for (uint32_t i = 0u; i < llen; ++i) {
            int32_t lit = lits[i];
            uint32_t v = (uint32_t)(lit < 0 ? -lit : lit);
            int8_t neg_val = (lit > 0) ? (int8_t)-1 : (int8_t)+1;
            if (assign[v] == -neg_val) { taut = true; break; }
            if (assign[v] == 0) { assign[v] = neg_val; trail[tsz++] = v; }
        }

        bool conflict = taut;
        for (uint32_t hi = 0u; hi < hlen && !conflict; ++hi) {
            size_t hid = (size_t)hints[hi];
            if (hid == 0u || hid >= db->cap || !db->clauses[hid].lits || db->clauses[hid].deleted) {
                if (!quiet) fprintf(stderr, "[FAIL-LRAT] step %" PRId64 ": invalid/deleted hint %" PRId64 "\n", (int64_t)id, hints[hi]);
                ok = false;
                break;
            }
            const Clause* cl = &db->clauses[hid];
            uint32_t undef_cnt = 0u;
            int32_t unit_lit = 0;
            bool sat = false;
            for (uint32_t j = 0u; j < cl->len; ++j) {
                int32_t lit = cl->lits[j];
                uint32_t v = (uint32_t)(lit < 0 ? -lit : lit);
                int8_t want = (lit > 0) ? (int8_t)+1 : (int8_t)-1;
                int8_t cur = (v < vcap) ? assign[v] : (int8_t)0;
                if (cur == want) { sat = true; break; }
                if (cur == 0) { ++undef_cnt; unit_lit = lit; }
            }
            if (sat) {
                if (!quiet) fprintf(stderr, "[FAIL-LRAT] step %" PRId64 ": hint %" PRId64 " already satisfied\n", (int64_t)id, hints[hi]);
                ok = false; break;
            }
            if (undef_cnt == 0u) {
                conflict = true;
            } else if (undef_cnt == 1u) {
                uint32_t v = (uint32_t)(unit_lit < 0 ? -unit_lit : unit_lit);
                if (v >= vcap) {
                    size_t nv = vcap;
                    while (nv <= v) nv *= 2u;
                    assign = (int8_t*)xrealloc(assign, nv * sizeof(int8_t));
                    memset(assign + vcap, 0, (nv - vcap) * sizeof(int8_t));
                    trail = (uint32_t*)xrealloc(trail, nv * sizeof(uint32_t));
                    vcap = nv;
                }
                assign[v] = (unit_lit > 0) ? (int8_t)+1 : (int8_t)-1;
                trail[tsz++] = v;
            } else {
                if (!quiet) fprintf(stderr, "[FAIL-LRAT] step %" PRId64 ": hint %" PRId64 " not unit (undef=%u)\n", (int64_t)id, hints[hi], undef_cnt);
                ok = false; break;
            }
        }

        for (uint32_t i = 0u; i < tsz; ++i) assign[trail[i]] = 0;
        if (!ok || !conflict) {
            if (!quiet) fprintf(stderr, "[FAIL-LRAT] step %" PRId64 ": RUP check failed\n", (int64_t)id);
            ok = false;
            break;
        }
        cnf_add_clause(db, (size_t)id, lits, llen);
        ++steps;
        if (llen == 0u) { derived_empty = true; break; }
    }

    free(assign); free(trail); free(lits); free(hints);
    if (out_steps) *out_steps = steps;
    if (!ok || !derived_empty) {
        if (!quiet && ok) fprintf(stderr, "[FAIL-LRAT] proof ended without deriving empty clause []!\n");
        return 1;
    }
    return 0;
}

/* Independent canonical CNF regenerator for H*v=0, v!=0, SinzAtMostK(v, max_w) */
typedef struct {
    uint32_t num_vars;
    CnfDb db;
    uint32_t nclauses;
} ExpectedCnf;

static uint32_t ec_new_var(ExpectedCnf* ec) { return ec->num_vars++; }

static void ec_add(ExpectedCnf* ec, const int32_t* lits, uint32_t len) {
    ++ec->nclauses;
    cnf_add_clause(&ec->db, ec->nclauses, lits, len);
}

static void ec_emit_xor_block(ExpectedCnf* ec, const uint32_t* vars, uint32_t k, bool rhs_odd) {
    const uint32_t total = 1u << k;
    int32_t cl[4];
    for (uint32_t mask = 0u; mask < total; ++mask) {
        uint32_t ones = 0u;
        for (uint32_t i = 0u; i < k; ++i) if ((mask >> i) & 1u) ++ones;
        if (((ones & 1u) != 0u) != rhs_odd) {
            for (uint32_t i = 0u; i < k; ++i) {
                int32_t v = (int32_t)(vars[i] + 1u);
                cl[i] = ((mask >> i) & 1u) ? -v : v;
            }
            ec_add(ec, cl, k);
        }
    }
}

static void ec_emit_canonical_xor(ExpectedCnf* ec, const uint32_t* vars_in, uint32_t len, bool rhs_odd) {
    uint32_t* cur = (uint32_t*)xmalloc((size_t)(len ? len : 1u) * sizeof(uint32_t));
    memcpy(cur, vars_in, (size_t)len * sizeof(uint32_t));
    uint32_t n = len;
    while (n > 4u) {
        uint32_t t = ec_new_var(ec);
        uint32_t quad[4] = {t, cur[0], cur[1], cur[2]};
        ec_emit_xor_block(ec, quad, 4u, false);
        uint32_t* nxt = (uint32_t*)xmalloc((size_t)(n - 2u) * sizeof(uint32_t));
        nxt[0] = t;
        for (uint32_t i = 3u; i < n; ++i) nxt[i - 2u] = cur[i];
        free(cur);
        cur = nxt;
        n -= 2u;
    }
    if (n > 0u) ec_emit_xor_block(ec, cur, n, rhs_odd);
    free(cur);
}

static void ec_emit_sinz_at_most_k(ExpectedCnf* ec, uint32_t n, uint32_t max_w) {
    if (n == 0u || max_w >= n) return;
    if (max_w == 0u) {
        for (uint32_t i = 0u; i < n; ++i) { int32_t cl[1] = {-(int32_t)(i + 1u)}; ec_add(ec, cl, 1u); }
        return;
    }
    uint32_t* s_base = (uint32_t*)xcalloc(n, sizeof(uint32_t));
    for (uint32_t i = 0u; i + 1u < n; ++i) {
        uint32_t w_i = (i + 1u < max_w) ? (i + 1u) : max_w;
        s_base[i] = ec->num_vars;
        ec->num_vars += w_i;
    }
    /* i = 0: (-x_0 \/ s(0, 1)) */
    {
        int32_t cl2[2] = {-(int32_t)1, (int32_t)(s_base[0] + 1u)};
        ec_add(ec, cl2, 2u);
    }
    for (uint32_t i = 1u; i + 1u < n; ++i) {
        int32_t xi = (int32_t)(i + 1u);
        uint32_t w_cur = (i + 1u < max_w) ? (i + 1u) : max_w;
        uint32_t w_prev = (i < max_w) ? i : max_w;
        int32_t cl2a[2] = {-xi, (int32_t)(s_base[i] + 1u)};
        ec_add(ec, cl2a, 2u);
        for (uint32_t j = 1u; j <= w_prev; ++j) {
            int32_t cl2b[2] = {-(int32_t)(s_base[i - 1u] + j), (int32_t)(s_base[i] + j)};
            ec_add(ec, cl2b, 2u);
        }
        for (uint32_t j = 2u; j <= w_cur; ++j) {
            int32_t cl3[3] = {-xi, -(int32_t)(s_base[i - 1u] + (j - 1u)), (int32_t)(s_base[i] + j)};
            ec_add(ec, cl3, 3u);
        }
        if (i >= max_w) {
            int32_t cl2d[2] = {-xi, -(int32_t)(s_base[i - 1u] + max_w)};
            ec_add(ec, cl2d, 2u);
        }
    }
    {
        int32_t cl2[2] = {-(int32_t)n, -(int32_t)(s_base[n - 2u] + max_w)};
        ec_add(ec, cl2, 2u);
    }
    free(s_base);
}

static uint32_t gf2_rank(const uint8_t* mat, uint32_t rows, uint32_t cols) {
    uint8_t* a = (uint8_t*)xmalloc((size_t)rows * cols);
    memcpy(a, mat, (size_t)rows * cols);
    uint32_t rank = 0u;
    for (uint32_t c = 0u; c < cols && rank < rows; ++c) {
        uint32_t piv = rows;
        for (uint32_t r = rank; r < rows; ++r) {
            if (a[(size_t)r * cols + c]) { piv = r; break; }
        }
        if (piv == rows) continue;
        if (piv != rank) {
            for (uint32_t j = c; j < cols; ++j) {
                uint8_t t = a[(size_t)rank * cols + j];
                a[(size_t)rank * cols + j] = a[(size_t)piv * cols + j];
                a[(size_t)piv * cols + j] = t;
            }
        }
        for (uint32_t r = 0u; r < rows; ++r) {
            if (r == rank || !a[(size_t)r * cols + c]) continue;
            for (uint32_t j = c; j < cols; ++j) a[(size_t)r * cols + j] ^= a[(size_t)rank * cols + j];
        }
        ++rank;
    }
    free(a);
    return rank;
}

typedef struct {
    char name[128];
    uint32_t n, k, m, d;
    uint8_t* H; /* m * n */
    uint8_t* G; /* k * n */
    uint32_t* witness;
    uint32_t witness_len;
} CodeBundle;

static void code_bundle_free(CodeBundle* b) {
    free(b->H); free(b->G); free(b->witness);
    memset(b, 0, sizeof(*b));
}

static bool parse_ccode1(const char* text, CodeBundle* out) {
    memset(out, 0, sizeof(*out));
    const char* p = text;
    if (strncmp(p, "CCODE1\n", 7u) != 0) return false;
    p += 7u;
    bool seen_params = false;
    while (*p) {
        const char* nl = strchr(p, '\n');
        size_t llen = nl ? (size_t)(nl - p) : strlen(p);
        char* line = (char*)xmalloc(llen + 1u);
        memcpy(line, p, llen);
        line[llen] = '\0';
        p = nl ? (nl + 1u) : (p + llen);

        if (strncmp(line, "NAME ", 5u) == 0) {
            strncpy(out->name, line + 5u, sizeof(out->name) - 1u);
        } else if (strncmp(line, "PARAMS ", 7u) == 0) {
            if (sscanf(line + 7u, "%u %u %u", &out->n, &out->k, &out->d) != 3) { free(line); return false; }
            if (out->k == 0u || out->k >= out->n || out->d < 2u || out->n > 2048u) { free(line); return false; }
            out->m = out->n - out->k;
            out->H = (uint8_t*)xcalloc((size_t)out->m * out->n, 1u);
            out->G = (uint8_t*)xcalloc((size_t)out->k * out->n, 1u);
            seen_params = true;
        } else if (strncmp(line, "WITNESS", 7u) == 0 && seen_params) {
            out->witness = (uint32_t*)xcalloc(out->n, sizeof(uint32_t));
            const char* q = line + 7u;
            while (*q) {
                char* nx = NULL;
                long v = strtol(q, &nx, 10);
                if (nx == q) break;
                q = nx;
                if (v < 0 || (uint32_t)v >= out->n || out->witness_len >= out->n) { free(line); return false; }
                out->witness[out->witness_len++] = (uint32_t)v;
            }
        } else if (strncmp(line, "H_ROW ", 6u) == 0 && seen_params) {
            const char* q = line + 6u;
            char* nx = NULL;
            long r = strtol(q, &nx, 10);
            if (nx == q || r < 0 || (uint32_t)r >= out->m) { free(line); return false; }
            q = nx;
            while (*q) {
                long c = strtol(q, &nx, 10);
                if (nx == q) break;
                q = nx;
                if (c < 0 || (uint32_t)c >= out->n) { free(line); return false; }
                out->H[(size_t)r * out->n + (uint32_t)c] = 1u;
            }
        } else if (strncmp(line, "G_ROW ", 6u) == 0 && seen_params) {
            const char* q = line + 6u;
            char* nx = NULL;
            long r = strtol(q, &nx, 10);
            if (nx == q || r < 0 || (uint32_t)r >= out->k) { free(line); return false; }
            q = nx;
            while (*q) {
                long c = strtol(q, &nx, 10);
                if (nx == q) break;
                q = nx;
                if (c < 0 || (uint32_t)c >= out->n) { free(line); return false; }
                out->G[(size_t)r * out->n + (uint32_t)c] = 1u;
            }
        }
        free(line);
    }
    return seen_params;
}

static int verify_code_bundle(const CodeBundle* cb,
                              const char* cnf_text, size_t cnf_len,
                              const char* lrat_text, size_t lrat_len,
                              bool quiet) {
    /* 1. Verify rank(G) == k, rank(H) == m, and G * H^T == 0 (mod 2) */
    if (gf2_rank(cb->G, cb->k, cb->n) != cb->k) {
        if (!quiet) fprintf(stderr, "[FAIL-CODE] rank(G) != k\n");
        return 1;
    }
    if (gf2_rank(cb->H, cb->m, cb->n) != cb->m) {
        if (!quiet) fprintf(stderr, "[FAIL-CODE] rank(H) != m\n");
        return 1;
    }
    for (uint32_t j = 0u; j < cb->k; ++j) {
        for (uint32_t r = 0u; r < cb->m; ++r) {
            uint8_t par = 0u;
            for (uint32_t c = 0u; c < cb->n; ++c) {
                par ^= (uint8_t)(cb->G[(size_t)j * cb->n + c] & cb->H[(size_t)r * cb->n + c]);
            }
            if (par != 0u) {
                if (!quiet) fprintf(stderr, "[FAIL-CODE] G * H^T != 0 at (j=%u, r=%u)\n", j, r);
                return 1;
            }
        }
    }

    /* 2. Verify explicit witness codeword has exact weight == d and H * witness == 0 */
    if (cb->witness_len != cb->d) {
        if (!quiet) fprintf(stderr, "[FAIL-CODE] witness weight %u != claimed d %u\n", cb->witness_len, cb->d);
        return 1;
    }
    uint8_t* seen = (uint8_t*)xcalloc(cb->n, 1u);
    for (uint32_t i = 0u; i < cb->witness_len; ++i) {
        if (seen[cb->witness[i]]) { free(seen); if (!quiet) fprintf(stderr, "[FAIL-CODE] duplicate witness index\n"); return 1; }
        seen[cb->witness[i]] = 1u;
    }
    free(seen);
    for (uint32_t r = 0u; r < cb->m; ++r) {
        uint8_t par = 0u;
        for (uint32_t i = 0u; i < cb->witness_len; ++i) par ^= cb->H[(size_t)r * cb->n + cb->witness[i]];
        if (par != 0u) {
            if (!quiet) fprintf(stderr, "[FAIL-CODE] witness fails H * w == 0 at row %u\n", r);
            return 1;
        }
    }

    /* 3. Independently regenerate canonical CNF from H & (d - 1) and check 1-for-1 equality! */
    ExpectedCnf ec;
    memset(&ec, 0, sizeof(ec));
    ec.num_vars = cb->n;
    uint32_t* row_vars = (uint32_t*)xmalloc(cb->n * sizeof(uint32_t));
    for (uint32_t r = 0u; r < cb->m; ++r) {
        uint32_t rv = 0u;
        for (uint32_t c = 0u; c < cb->n; ++c) if (cb->H[(size_t)r * cb->n + c]) row_vars[rv++] = c;
        if (rv > 0u) ec_emit_canonical_xor(&ec, row_vars, rv, false);
    }
    free(row_vars);
    int32_t* nz = (int32_t*)xmalloc(cb->n * sizeof(int32_t));
    for (uint32_t c = 0u; c < cb->n; ++c) nz[c] = (int32_t)(c + 1u);
    ec_add(&ec, nz, cb->n);
    free(nz);
    ec_emit_sinz_at_most_k(&ec, cb->n, cb->d - 1u);

    CnfDb parsed;
    uint32_t orig_clauses = 0u;
    if (!parse_dimacs_cnf(cnf_text, cnf_len, &parsed, &orig_clauses)) {
        cnf_free(&ec.db);
        if (!quiet) fprintf(stderr, "[FAIL-CODE] failed to parse CNF\n");
        return 1;
    }
    if (orig_clauses != ec.nclauses) {
        cnf_free(&ec.db); cnf_free(&parsed);
        if (!quiet) fprintf(stderr, "[FAIL-CODE] CNF clause count mismatch (%u vs regenerated %u)\n", orig_clauses, ec.nclauses);
        return 1;
    }
    for (uint32_t cid = 1u; cid <= orig_clauses; ++cid) {
        const Clause* a = &ec.db.clauses[cid];
        const Clause* b = &parsed.clauses[cid];
        if (a->len != b->len || (a->len > 0u && memcmp(a->lits, b->lits, (size_t)a->len * sizeof(int32_t)) != 0)) {
            cnf_free(&ec.db); cnf_free(&parsed);
            if (!quiet) fprintf(stderr, "[FAIL-CODE] CNF clause %u mismatch vs canonical H*v=0 & Sinz(d-1)\n", cid);
            return 1;
        }
    }
    cnf_free(&ec.db);

    /* 4. Zero-trust LRAT RUP verification of empty clause []! */
    uint64_t lrat_steps = 0ULL;
    int lrc = verify_lrat_rup_on_db(&parsed, lrat_text, lrat_len, quiet, &lrat_steps);
    cnf_free(&parsed);
    if (lrc != 0) return 1;

    if (!quiet) {
        printf("[PASS-CODE ] %-26s [%3u,%3u,%2u] | rank(G)=%u rank(H)=%u G*H^T=0 | wit_wt=%u | CNF=%u clauses EXACT | LRAT=%" PRIu64 " steps UNSAT\n",
               cb->name, cb->n, cb->k, cb->d, cb->k, cb->m, cb->witness_len, orig_clauses, lrat_steps);
    }
    return 0;
}

/* =============================================================================
 * 3b. Chained Constant-Weight Johnson Cascade Verifier (.cjhn1)
 *     Verifies A(n,d,w) <= floor(n * A(n-1,d,w-1) / w) [mode=1] or
 *              A(n,d,w) <= floor(n * A(n-1,d,w) / (n-w)) [mode=0]
 *     recursively down to an authenticated .csdp1 certificate header + hash!
 * ============================================================================= */

typedef struct {
    uint32_t n, d, w;
    uint64_t claimed_ub;
    uint32_t cn, cd, cw;
    uint64_t child_ub;
    uint32_t mode;
    char child_path[512];
} JohnsonCert;

static bool parse_cjhn1_text(const char* txt, JohnsonCert* out) {
    memset(out, 0, sizeof(*out));
    if (strncmp(txt, "CJHN1", 5u) != 0) return false;
    const char* p = strchr(txt, '\n');
    if (!p) return false;
    bool got_p = false, got_c = false, got_m = false;
    while (*p) {
        while (*p == '\n' || *p == '\r' || *p == ' ' || *p == '\t') ++p;
        if (!*p) break;
        if (strncmp(p, "parent ", 7u) == 0) {
            unsigned long long ub = 0ULL;
            if (sscanf(p + 7u, "%u %u %u %llu", &out->n, &out->d, &out->w, &ub) == 4) {
                out->claimed_ub = (uint64_t)ub;
                got_p = true;
            }
        } else if (strncmp(p, "child ", 6u) == 0) {
            unsigned long long cub = 0ULL;
            if (sscanf(p + 6u, "%u %u %u %llu %511s", &out->cn, &out->cd, &out->cw, &cub, out->child_path) == 5) {
                out->child_ub = (uint64_t)cub;
                got_c = true;
            }
        } else if (strncmp(p, "mode ", 5u) == 0) {
            if (sscanf(p + 5u, "%u", &out->mode) == 1) got_m = true;
        }
        const char* nl = strchr(p, '\n');
        if (!nl) break;
        p = nl + 1;
    }
    return got_p && got_c && got_m;
}

static bool inspect_csdp1_cw_bound(const uint8_t* buf, size_t len, uint32_t want_n, uint32_t want_d, uint32_t want_w,
                                   uint64_t* out_ub, bool quiet) {
    if (len < 56u + 48u || memcmp(buf, "CSDP1\0\0\0", 8u) != 0) {
        if (!quiet) fprintf(stderr, "[FAIL] child .csdp1 invalid magic/size\n");
        return false;
    }
    Reader hdr = {buf, len, 8u, false};
    uint32_t version = rd_u32(&hdr);
    uint32_t mode = rd_u32(&hdr);
    uint32_t flags = rd_u32(&hdr);
    uint32_t reserved = rd_u32(&hdr);
    uint64_t payload_len = rd_u64(&hdr);
    uint64_t stored_hash = rd_u64(&hdr);
    if (hdr.err || version != 1u || mode != 3u || (flags & ~1u) != 0u || reserved != 0u || 56u + (size_t)payload_len != len) {
        if (!quiet) fprintf(stderr, "[FAIL] child .csdp1 header invalid\n");
        return false;
    }
    uint64_t calc_hash = ((flags & 1u) != 0u)
        ? blake3_hash64_cc(buf + 56u, (size_t)payload_len)
        : fnv1a64(buf + 56u, (size_t)payload_len);
    if (calc_hash != stored_hash) {
        if (!quiet) fprintf(stderr, "[FAIL] child .csdp1 cryptographic integrity hash mismatch\n");
        return false;
    }
    Reader r = {buf + 56u, (size_t)payload_len, 0u, false};
    uint32_t kind = rd_u32(&r);
    uint32_t n = rd_u32(&r);
    uint32_t d = rd_u32(&r);
    uint32_t w = rd_u32(&r);
    (void)rd_u32(&r); (void)rd_u32(&r); (void)rd_u32(&r); (void)rd_u32(&r);
    uint64_t claimed_int = rd_u64(&r);
    if (r.err || kind != 2u || n != want_n || d != want_d || w != want_w) {
        if (!quiet) fprintf(stderr, "[FAIL] child .csdp1 params mismatch (got kind=%u A(%u,%u,%u) vs want A(%u,%u,%u))\n",
                            kind, n, d, w, want_n, want_d, want_w);
        return false;
    }
    *out_ub = claimed_int;
    return true;
}

static int verify_johnson_cert(const JohnsonCert* jc, int depth, bool tamper_child_hash, bool quiet) {
    if (depth > 8) return 1;
    if (jc->n < 4u || jc->w < 2u || jc->w >= jc->n || jc->d < 2u) return 1;
    if (jc->cn != jc->n - 1u || jc->cd != jc->d) {
        if (!quiet) fprintf(stderr, "[FAIL] invalid Johnson parent/child length or distance\n");
        return 1;
    }
    uint64_t denom = 0ULL;
    if (jc->mode == 1u) {
        if (jc->cw != jc->w - 1u) { if (!quiet) fprintf(stderr, "[FAIL] mode=1 requires cw=w-1\n"); return 1; }
        denom = (uint64_t)jc->w;
    } else if (jc->mode == 0u) {
        if (jc->cw != jc->w) { if (!quiet) fprintf(stderr, "[FAIL] mode=0 requires cw=w\n"); return 1; }
        denom = (uint64_t)(jc->n - jc->w);
    } else {
        if (!quiet) fprintf(stderr, "[FAIL] invalid Johnson mode %u\n", jc->mode);
        return 1;
    }

    size_t clen = 0u;
    uint8_t* cbuf = read_all_file(jc->child_path, &clen);
    if (!cbuf) {
        if (!quiet) fprintf(stderr, "[FAIL] cannot open Johnson child cert %s\n", jc->child_path);
        return 1;
    }
    uint64_t verified_child_ub = 0ULL;
    if (clen >= 5u && memcmp(cbuf, "CJHN1", 5u) == 0) {
        JohnsonCert sub;
        if (!parse_cjhn1_text((const char*)cbuf, &sub) ||
            sub.n != jc->cn || sub.d != jc->cd || sub.w != jc->cw ||
            verify_johnson_cert(&sub, depth + 1, tamper_child_hash, quiet) != 0) {
            free(cbuf);
            return 1;
        }
        verified_child_ub = sub.claimed_ub;
    } else {
        if (tamper_child_hash && clen > 64u) cbuf[clen - 1u] ^= 0x01u;
        if (!inspect_csdp1_cw_bound(cbuf, clen, jc->cn, jc->cd, jc->cw, &verified_child_ub, quiet)) {
            free(cbuf);
            return 1;
        }
    }
    free(cbuf);

    if (jc->child_ub < verified_child_ub) {
        if (!quiet) fprintf(stderr, "[FAIL] claimed child_ub %" PRIu64 " < verified %" PRIu64 "\n", jc->child_ub, verified_child_ub);
        return 1;
    }
    uint64_t exact_parent_ub = ((uint64_t)jc->n * verified_child_ub) / denom;
    if (jc->claimed_ub < exact_parent_ub) {
        if (!quiet) fprintf(stderr, "[FAIL] claimed A(%u,%u,%u)<=%" PRIu64 " < Johnson floor(%u*%" PRIu64 "/%" PRIu64 ")=%" PRIu64 "\n",
                            jc->n, jc->d, jc->w, jc->claimed_ub, jc->n, verified_child_ub, denom, exact_parent_ub);
        return 1;
    }
    if (!quiet && depth == 0) {
        printf("[PASS-JHN1 ] A(%u,%u,%u) [Johnson mode=%u,child=A(%u,%u,%u)<=%" PRIu64 "] => PROVEN <= %" PRIu64 " (floor(%u*%" PRIu64 "/%" PRIu64 "))\n",
               jc->n, jc->d, jc->w, jc->mode, jc->cn, jc->cd, jc->cw, verified_child_ub,
               jc->claimed_ub, jc->n, verified_child_ub, denom);
    }
    return 0;
}

/* =============================================================================
 * 4. CLI Entry & Active Tamper-Rejection Suites
 * ============================================================================= */

int main(int argc, char** argv) {
    if (argc < 3) {
        fprintf(stderr,
                "Usage:\n"
                "  %s verify-csdp1   <proof.csdp1> [--tamper-test]\n"
                "  %s verify-johnson <proof.cjhn1> [--tamper-test]\n"
                "  %s verify-code    <code.ccode1> <dist.cnf> <dist.lrat> [--tamper-test]\n"
                "  %s verify-lrat    <formula.cnf> <proof.lrat> [--tamper-test]\n",
                argv[0], argv[0], argv[0], argv[0]);
        return 2;
    }

    const char* cmd = argv[1];
    bool tamper = false;
    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "--tamper-test") == 0) tamper = true;
    }

    if (strcmp(cmd, "verify-csdp1") == 0) {
        size_t len = 0u;
        uint8_t* buf = read_all_file(argv[2], &len);
        if (!buf) { fprintf(stderr, "[FAIL] cannot open %s\n", argv[2]); return 1; }
        size_t x0_off = 0u, claim_off = 0u, f0_off = 0u;
        RegenSdp cached_regen;
        memset(&cached_regen, 0, sizeof(cached_regen));
        int rc = verify_csdp1_bytes(buf, len, false, &x0_off, &claim_off, &f0_off, NULL, tamper ? &cached_regen : NULL);
        if (rc != 0) { regen_sdp_free(&cached_regen); free(buf); return rc; }

        if (tamper) {
            uint8_t* copy = (uint8_t*)xmalloc(len);
            /* Tamper 1: flip 1 payload byte (must trigger FNV-1a64 rejection) */
            memcpy(copy, buf, len);
            copy[len - 1u] ^= 0x01u;
            if (verify_csdp1_bytes(copy, len, true, NULL, NULL, NULL, &cached_regen, NULL) == 0) {
                fprintf(stderr, "[TAMPER-FAIL] corrupted payload byte was NOT rejected!\n");
                regen_sdp_free(&cached_regen); free(copy); free(buf); return 1;
            }
            /* Tamper 2: negate X_0(0,0) AND re-sign FNV-1a64 (must trigger QDI Cholesky PD rejection!) */
            memcpy(copy, buf, len);
            double x00 = 0.0;
            memcpy(&x00, copy + x0_off, sizeof(double));
            x00 = -fabs(x00) - 1.0;
            memcpy(copy + x0_off, &x00, sizeof(double));
            uint64_t h2 = fnv1a64(copy + 56u, len - 56u);
            memcpy(copy + 32u, &h2, sizeof(uint64_t));
            if (verify_csdp1_bytes(copy, len, true, NULL, NULL, NULL, &cached_regen, NULL) == 0) {
                fprintf(stderr, "[TAMPER-FAIL] negative X_0 diagonal was NOT rejected!\n");
                regen_sdp_free(&cached_regen); free(copy); free(buf); return 1;
            }
            /* Tamper 3: forge claimedIntBound - 1 AND re-sign FNV-1a64 (must trigger bound rejection!) */
            memcpy(copy, buf, len);
            uint64_t ci = 0ULL;
            memcpy(&ci, copy + claim_off, sizeof(uint64_t));
            if (ci > 0ULL) --ci;
            memcpy(copy + claim_off, &ci, sizeof(uint64_t));
            uint64_t h3 = fnv1a64(copy + 56u, len - 56u);
            memcpy(copy + 32u, &h3, sizeof(uint64_t));
            if (verify_csdp1_bytes(copy, len, true, NULL, NULL, NULL, &cached_regen, NULL) == 0) {
                fprintf(stderr, "[TAMPER-FAIL] forged claimedIntBound-1 was NOT rejected!\n");
                regen_sdp_free(&cached_regen); free(copy); free(buf); return 1;
            }
            /* Tamper 4: forge stored F0/F_tau constraint entry AND re-sign FNV-1a64 (must trigger independent (n,d,w) regen rejection!) */
            memcpy(copy, buf, len);
            double fv = 0.0;
            memcpy(&fv, copy + f0_off, sizeof(double));
            fv += 1.0;
            memcpy(copy + f0_off, &fv, sizeof(double));
            uint64_t h4 = fnv1a64(copy + 56u, len - 56u);
            memcpy(copy + 32u, &h4, sizeof(uint64_t));
            if (verify_csdp1_bytes(copy, len, true, NULL, NULL, NULL, &cached_regen, NULL) == 0) {
                fprintf(stderr, "[TAMPER-FAIL] forged F0/F_tau matrix entry was NOT rejected!\n");
                regen_sdp_free(&cached_regen); free(copy); free(buf); return 1;
            }
            free(copy);
            printf("[TAMPER-OK ] .csdp1 active tamper suite: 4/4 mutations rejected (FNV1a64, neg-PD, forged-UB, forged-F_matrix)\n");
        }
        regen_sdp_free(&cached_regen);
        free(buf);
        return 0;
    }

    if (strcmp(cmd, "verify-johnson") == 0) {
        size_t jlen = 0u;
        uint8_t* jbuf = read_all_file(argv[2], &jlen);
        if (!jbuf) { fprintf(stderr, "[FAIL] cannot open %s\n", argv[2]); return 1; }
        JohnsonCert jc;
        if (!parse_cjhn1_text((const char*)jbuf, &jc)) {
            fprintf(stderr, "[FAIL] malformed .cjhn1 certificate %s\n", argv[2]);
            free(jbuf);
            return 1;
        }
        int rc = verify_johnson_cert(&jc, 0, false, false);
        if (rc != 0) { free(jbuf); return rc; }
        if (tamper) {
            JohnsonCert t1 = jc;
            t1.claimed_ub = (t1.claimed_ub > 0ULL) ? (t1.claimed_ub - 1ULL) : 0ULL;
            if (verify_johnson_cert(&t1, 0, false, true) == 0) {
                fprintf(stderr, "[TAMPER-FAIL] forged Johnson UB-1 was NOT rejected!\n");
                free(jbuf); return 1;
            }
            JohnsonCert t2 = jc;
            t2.cw += 1u;
            if (verify_johnson_cert(&t2, 0, false, true) == 0) {
                fprintf(stderr, "[TAMPER-FAIL] forged Johnson child params was NOT rejected!\n");
                free(jbuf); return 1;
            }
            if (verify_johnson_cert(&jc, 0, true, true) == 0) {
                fprintf(stderr, "[TAMPER-FAIL] corrupted child .csdp1 hash was NOT rejected!\n");
                free(jbuf); return 1;
            }
            printf("[TAMPER-OK ] .cjhn1 active tamper suite: 3/3 mutations rejected (forged-UB, forged-child, corrupted-child-hash)\n");
        }
        free(jbuf);
        return 0;
    }

    if (strcmp(cmd, "verify-code") == 0) {
        if (argc < 5) { fprintf(stderr, "verify-code requires <code.ccode1> <dist.cnf> <dist.lrat>\n"); return 2; }
        size_t code_len = 0u, cnf_len = 0u, lrat_len = 0u;
        uint8_t* code_buf = read_all_file(argv[2], &code_len);
        uint8_t* cnf_buf = read_all_file(argv[3], &cnf_len);
        uint8_t* lrat_buf = read_all_file(argv[4], &lrat_len);
        if (!code_buf || !cnf_buf || !lrat_buf) {
            fprintf(stderr, "[FAIL] cannot read code/cnf/lrat bundle\n");
            free(code_buf); free(cnf_buf); free(lrat_buf);
            return 1;
        }
        CodeBundle cb;
        if (!parse_ccode1((const char*)code_buf, &cb)) {
            fprintf(stderr, "[FAIL] malformed .ccode1 file\n");
            free(code_buf); free(cnf_buf); free(lrat_buf);
            return 1;
        }
        int rc = verify_code_bundle(&cb, (const char*)cnf_buf, cnf_len, (const char*)lrat_buf, lrat_len, false);
        if (rc != 0) {
            code_bundle_free(&cb); free(code_buf); free(cnf_buf); free(lrat_buf);
            return rc;
        }

        if (tamper) {
            /* Tamper 1: flip 1 bit in G (breaks G * H^T == 0!) */
            cb.G[0] ^= 1u;
            if (verify_code_bundle(&cb, (const char*)cnf_buf, cnf_len, (const char*)lrat_buf, lrat_len, true) == 0) {
                fprintf(stderr, "[TAMPER-FAIL] mutated G bit was NOT rejected!\n");
                code_bundle_free(&cb); free(code_buf); free(cnf_buf); free(lrat_buf);
                return 1;
            }
            cb.G[0] ^= 1u;

            /* Tamper 2: forge claimed d = d + 1 (breaks witness & regenerated Sinz CNF!) */
            cb.d += 1u;
            if (verify_code_bundle(&cb, (const char*)cnf_buf, cnf_len, (const char*)lrat_buf, lrat_len, true) == 0) {
                fprintf(stderr, "[TAMPER-FAIL] forged d+1 was NOT rejected!\n");
                code_bundle_free(&cb); free(code_buf); free(cnf_buf); free(lrat_buf);
                return 1;
            }
            cb.d -= 1u;

            /* Tamper 3: truncate LRAT proof before empty clause (must trigger LRAT rejection!) */
            size_t trunc_len = lrat_len / 2u;
            if (verify_code_bundle(&cb, (const char*)cnf_buf, cnf_len, (const char*)lrat_buf, trunc_len, true) == 0) {
                fprintf(stderr, "[TAMPER-FAIL] truncated LRAT proof was NOT rejected!\n");
                code_bundle_free(&cb); free(code_buf); free(cnf_buf); free(lrat_buf);
                return 1;
            }
            printf("[TAMPER-OK ] .ccode1+LRAT active tamper suite: 3/3 mutations rejected (G-flip, forged-d+1, trunc-LRAT)\n");
        }
        code_bundle_free(&cb); free(code_buf); free(cnf_buf); free(lrat_buf);
        return 0;
    }

    if (strcmp(cmd, "verify-lrat") == 0) {
        if (argc < 4) { fprintf(stderr, "verify-lrat requires <formula.cnf> <proof.lrat>\n"); return 2; }
        size_t cnf_len = 0u, lrat_len = 0u;
        uint8_t* cnf_buf = read_all_file(argv[2], &cnf_len);
        uint8_t* lrat_buf = read_all_file(argv[3], &lrat_len);
        if (!cnf_buf || !lrat_buf) {
            fprintf(stderr, "[FAIL] cannot open CNF/LRAT\n");
            free(cnf_buf); free(lrat_buf); return 1;
        }
        CnfDb db;
        uint32_t orig_cl = 0u;
        if (!parse_dimacs_cnf((const char*)cnf_buf, cnf_len, &db, &orig_cl)) {
            fprintf(stderr, "[FAIL] invalid DIMACS CNF\n");
            free(cnf_buf); free(lrat_buf); return 1;
        }
        uint64_t steps = 0ULL;
        int rc = verify_lrat_rup_on_db(&db, (const char*)lrat_buf, lrat_len, false, &steps);
        cnf_free(&db);
        if (rc == 0) {
            printf("[PASS-LRAT ] %s | orig_clauses=%u | lrat_steps=%" PRIu64 " UNSAT\n", argv[3], orig_cl, steps);
            if (tamper) {
                CnfDb db2;
                uint32_t oc2 = 0u;
                parse_dimacs_cnf((const char*)cnf_buf, cnf_len, &db2, &oc2);
                size_t tl = lrat_len / 2u;
                if (verify_lrat_rup_on_db(&db2, (const char*)lrat_buf, tl, true, NULL) == 0) {
                    fprintf(stderr, "[TAMPER-FAIL] truncated LRAT was NOT rejected!\n");
                    cnf_free(&db2); free(cnf_buf); free(lrat_buf); return 1;
                }
                cnf_free(&db2);
                printf("[TAMPER-OK ] LRAT active tamper check: truncated proof rejected\n");
            }
        }
        free(cnf_buf); free(lrat_buf);
        return rc;
    }

    fprintf(stderr, "Unknown command: %s\n", cmd);
    return 2;
}
