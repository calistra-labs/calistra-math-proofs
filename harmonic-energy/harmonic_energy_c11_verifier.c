/*
 * ============================================================================
 * Standalone Zero-Dependency ISO C11 Independent Verifier for
 * Minimal Harmonic Energy Configurations on S^{n-1} (HEV1 Format)
 * (`harmonic-energy/harmonic_energy_c11_verifier.c`)
 * ============================================================================
 *
 * Compile with ANY strict ISO C11 compiler (zero external libraries beyond -lm):
 *   cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror \
 *          harmonic_energy_c11_verifier.c -lm -o harmonic_energy_c11_verify
 *
 * Independently proves from scratch (zero trust in the solver):
 *   1. Exact IEEE-754 binary64 Error-Free Transforms (Knuth TwoSum, Dekker-Veltkamp
 *      TwoProd with #pragma STDC FP_CONTRACT OFF and volatile barriers).
 *   2. Outward-rounded 106-bit Double-Double Interval (DDI) arithmetic using
 *      ISO C11 nextafter(..., +INFINITY / -INFINITY) upper/lower rounding and
 *      self-certifying residual bounds for reciprocal (1/x) and square root (sqrt(x)).
 *   3. Exact unit-sphere projection enclosure: verifies raw point norm error
 *      max_i | ||c_i||_2 - 1 | <= unit_tol AND encloses exact normalized sphere
 *      points x_hat_i = c_i / ||c_i||_2 on S^{n-1} in 106-bit DDI.
 *   4. Strict pairwise non-collision (||x_hat_i - x_hat_j||_lo > 0) and rigorous
 *      upper/lower energy bounds:
 *          E_lo <= sum_{1 <= i < j <= N} ||x_hat_i - x_hat_j||_2^{-s} <= E_hi
 *      with s = n - 2.
 *   5. Independent check against claimed energy interval, stationary gradient norm,
 *      and exact decimal DDI enclosure of MIT's harmonic-energy table bound E_MIT.
 *   6. Built-in --self-test (tetrahedron n=3 N=4, octahedron n=3 N=6,
 *      cross-polytope n=4 N=8, E8 roots n=8 N=240) and 4/4 active --tamper-test
 *      (non-unit norm, colliding points, forged energy, perturbed coordinate).
 * ============================================================================
 */

#pragma STDC FP_CONTRACT OFF

#include <ctype.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * Rigorous IEEE-754 Binary64 Error-Free Transforms & 106-bit Outward DDI
 * ============================================================================ */

static const double HEV_U = 1.11022302462515654042e-16; /* 2^-53 */
static const double HEV_SPLIT = 134217729.0;            /* 2^27 + 1 */

typedef struct {
    double hi;
    double lo;
} dd_t;

typedef struct {
    double hi;
    double lo;
    double rad; /* non-negative conservative upper bound on |true - (hi + lo)| */
} ddi_t;

static int is_fin(double x) {
    return isfinite(x) != 0;
}

/* Volatile anti-reassociation / anti-FMA-contraction helpers */
static double strict_add(double a, double b) {
    volatile double r = a + b;
    return r;
}

static double strict_sub(double a, double b) {
    volatile double r = a - b;
    return r;
}

static double strict_mul(double a, double b) {
    volatile double r = a * b;
    return r;
}

static double strict_div(double a, double b) {
    volatile double r = a / b;
    return r;
}

/* Strictly conservative upward/downward binary64 bounds using ISO C11 nextafter */
static double up_add(double a, double b) {
    double s = strict_add(a, b);
    if (!is_fin(s)) return INFINITY;
    return nextafter(s, INFINITY);
}

static double up_mul(double a, double b) {
    double p = strict_mul(a, b);
    if (!is_fin(p)) return INFINITY;
    if (p == 0.0 && a != 0.0 && b != 0.0) return DBL_MIN;
    return nextafter(p, INFINITY);
}

static double up_div(double a, double b) {
    double q = strict_div(a, b);
    if (!is_fin(q)) return INFINITY;
    if (q == 0.0 && a != 0.0) return DBL_MIN;
    return nextafter(q, INFINITY);
}

static double dn_add(double a, double b) {
    double s = strict_add(a, b);
    if (!is_fin(s)) return -INFINITY;
    return nextafter(s, -INFINITY);
}

static double dn_sub(double a, double b) {
    double s = strict_sub(a, b);
    if (!is_fin(s)) return -INFINITY;
    return nextafter(s, -INFINITY);
}

static dd_t two_sum(double a, double b) {
    dd_t r;
    double s = strict_add(a, b);
    double bb = strict_sub(s, a);
    double e = strict_add(strict_sub(a, strict_sub(s, bb)), strict_sub(b, bb));
    r.hi = s;
    r.lo = e;
    return r;
}

static void dekker_split(double a, double *hi, double *lo) {
    double c = strict_mul(HEV_SPLIT, a);
    double abig = strict_sub(c, a);
    double ahi = strict_sub(c, abig);
    *hi = ahi;
    *lo = strict_sub(a, ahi);
}

/* Exact Dekker-Veltkamp TwoProd (guarded against split overflow/underflow) */
static int two_prod_checked(double a, double b, dd_t *out) {
    double aa = fabs(a);
    double ab = fabs(b);
    if (!is_fin(a) || !is_fin(b)) return 0;
    if (aa == 0.0 || ab == 0.0) {
        out->hi = 0.0;
        out->lo = 0.0;
        return 1;
    }
    /* Guard Dekker split against overflow (>= 2^995) or underflow subnormal loss */
    if (aa > 1.0e145 || ab > 1.0e145) return 0;
    if (aa < 1.0e-145 || ab < 1.0e-145) {
        /* Scale by exact powers of two (2^200) to avoid subnormals, then scale back */
        double sa = ldexp(a, 200);
        double sb = ldexp(b, 200);
        double p = strict_mul(sa, sb);
        double ahi, alo, bhi, blo;
        dekker_split(sa, &ahi, &alo);
        dekker_split(sb, &bhi, &blo);
        double err1 = strict_sub(strict_mul(ahi, bhi), p);
        double err2 = strict_add(err1, strict_mul(ahi, blo));
        double err3 = strict_add(err2, strict_mul(alo, bhi));
        double e = strict_add(err3, strict_mul(alo, blo));
        out->hi = ldexp(p, -400);
        out->lo = ldexp(e, -400);
        return is_fin(out->hi) && is_fin(out->lo);
    }
    {
        double p = strict_mul(a, b);
        double ahi, alo, bhi, blo;
        dekker_split(a, &ahi, &alo);
        dekker_split(b, &bhi, &blo);
        double err1 = strict_sub(strict_mul(ahi, bhi), p);
        double err2 = strict_add(err1, strict_mul(ahi, blo));
        double err3 = strict_add(err2, strict_mul(alo, bhi));
        double e = strict_add(err3, strict_mul(alo, blo));
        out->hi = p;
        out->lo = e;
        return is_fin(p) && is_fin(e);
    }
}

/* Untrusted DD helpers (used ONLY as hints for self-certifying DDI inv/sqrt) */
static dd_t dd_add_hint(dd_t a, dd_t b) {
    dd_t s = two_sum(a.hi, b.hi);
    dd_t t = two_sum(a.lo, b.lo);
    dd_t c = two_sum(s.lo, t.hi);
    dd_t v = two_sum(s.hi, c.hi);
    double rem = strict_add(strict_add(v.lo, c.lo), t.lo);
    return two_sum(v.hi, rem);
}

static dd_t dd_sub_hint(dd_t a, dd_t b) {
    dd_t nb;
    nb.hi = -b.hi;
    nb.lo = -b.lo;
    return dd_add_hint(a, nb);
}

static dd_t dd_mul_hint(dd_t a, dd_t b) {
    dd_t p;
    if (!two_prod_checked(a.hi, b.hi, &p)) {
        p.hi = strict_mul(a.hi, b.hi);
        p.lo = 0.0;
    }
    double lo = strict_add(p.lo, strict_add(strict_mul(a.hi, b.lo), strict_mul(a.lo, b.hi)));
    return two_sum(p.hi, lo);
}

static dd_t dd_div_hint(dd_t a, dd_t b) {
    double q1 = strict_div(a.hi, b.hi);
    dd_t q1d; q1d.hi = q1; q1d.lo = 0.0;
    dd_t r1 = dd_sub_hint(a, dd_mul_hint(b, q1d));
    double q2 = strict_div(r1.hi, b.hi);
    dd_t q2d; q2d.hi = q2; q2d.lo = 0.0;
    dd_t r2 = dd_sub_hint(r1, dd_mul_hint(b, q2d));
    double q3 = strict_div(r2.hi, b.hi);
    dd_t s1 = two_sum(q1, q2);
    dd_t q3d; q3d.hi = q3; q3d.lo = 0.0;
    return dd_add_hint(s1, q3d);
}

static dd_t dd_sqrt_hint(dd_t a) {
    if (a.hi <= 0.0) {
        dd_t z = {0.0, 0.0};
        return z;
    }
    double x = sqrt(a.hi);
    dd_t xd; xd.hi = x; xd.lo = 0.0;
    /* Two Newton steps: x <- x + (a - x^2) / (2*x) */
    for (int k = 0; k < 2; ++k) {
        dd_t x2 = dd_mul_hint(xd, xd);
        dd_t rem = dd_sub_hint(a, x2);
        dd_t twox; twox.hi = strict_mul(2.0, xd.hi); twox.lo = strict_mul(2.0, xd.lo);
        dd_t corr = dd_div_hint(rem, twox);
        xd = dd_add_hint(xd, corr);
    }
    return xd;
}

/* Outward-rounded 106-bit DDI constructors and rigorous interval accessors */
static ddi_t ddi_point(double hi, double lo) {
    dd_t n = two_sum(hi, lo);
    ddi_t r;
    r.hi = n.hi;
    r.lo = n.lo;
    r.rad = 0.0;
    return r;
}

static ddi_t ddi_neg(ddi_t a) {
    ddi_t r;
    r.hi = -a.hi;
    r.lo = -a.lo;
    r.rad = a.rad;
    return r;
}

static double ddi_lo(ddi_t a) {
    if (!is_fin(a.hi) || !is_fin(a.lo) || !is_fin(a.rad) || a.rad < 0.0) return -INFINITY;
    double sum_lo = dn_add(a.hi, a.lo);
    return dn_sub(sum_lo, a.rad);
}

static double ddi_hi(ddi_t a) {
    if (!is_fin(a.hi) || !is_fin(a.lo) || !is_fin(a.rad) || a.rad < 0.0) return INFINITY;
    double sum_hi = up_add(a.hi, a.lo);
    return up_add(sum_hi, a.rad);
}

static double ddi_max_abs(ddi_t a) {
    double lo = fabs(ddi_lo(a));
    double hi = fabs(ddi_hi(a));
    return (lo > hi) ? lo : hi;
}

static int ddi_is_finite(ddi_t a) {
    return is_fin(a.hi) && is_fin(a.lo) && is_fin(a.rad) && (a.rad >= 0.0);
}

static ddi_t ddi_add(ddi_t a, ddi_t b) {
    dd_t s = two_sum(a.hi, b.hi);
    dd_t t = two_sum(a.lo, b.lo);
    dd_t c = two_sum(s.lo, t.hi);
    dd_t v = two_sum(s.hi, c.hi);
    double w1 = strict_add(v.lo, c.lo);
    double rem = strict_add(w1, t.lo);
    dd_t fin = two_sum(v.hi, rem);

    /* Exact upper bound on rounding error of (v.lo + c.lo) + t.lo */
    double e1 = up_mul(HEV_U, up_add(fabs(v.lo), fabs(c.lo)));
    double e2 = up_mul(HEV_U, up_add(fabs(w1), fabs(t.lo)));
    double round_err = up_add(up_add(e1, e2), 4.0 * DBL_MIN);
    double rad = up_add(up_add(a.rad, b.rad), round_err);

    ddi_t out;
    out.hi = fin.hi;
    out.lo = fin.lo;
    out.rad = rad;
    return out;
}

static ddi_t ddi_sub(ddi_t a, ddi_t b) {
    return ddi_add(a, ddi_neg(b));
}

static int ddi_mul(ddi_t a, ddi_t b, ddi_t *out) {
    dd_t p, q1, q2;
    if (!ddi_is_finite(a) || !ddi_is_finite(b)) return 0;
    if (!two_prod_checked(a.hi, b.hi, &p) ||
        !two_prod_checked(a.hi, b.lo, &q1) ||
        !two_prod_checked(a.lo, b.hi, &q2)) {
        return 0;
    }
    /* Exact sum of p + q1 + q2 via ddi_add, plus rigorous bound on a.lo*b.lo and rad cross-terms */
    ddi_t t0 = ddi_point(p.hi, p.lo);
    ddi_t t1 = ddi_point(q1.hi, q1.lo);
    ddi_t t2 = ddi_point(q2.hi, q2.lo);
    ddi_t mid = ddi_add(ddi_add(t0, t1), t2);

    double al_bl = up_mul(fabs(a.lo), fabs(b.lo));
    double a_center_mag = up_add(fabs(a.hi), fabs(a.lo));
    double b_center_mag = up_add(fabs(b.hi), fabs(b.lo));
    double cross1 = up_mul(a_center_mag, b.rad);
    double cross2 = up_mul(b_center_mag, a.rad);
    double cross3 = up_mul(a.rad, b.rad);
    double extra = up_add(up_add(al_bl, cross1), up_add(cross2, cross3));

    mid.rad = up_add(mid.rad, up_add(extra, 4.0 * DBL_MIN));
    if (!ddi_is_finite(mid)) return 0;
    *out = mid;
    return 1;
}

/* Self-certifying reciprocal 1 / b for strictly positive b_lo > 0 */
static int ddi_inv(ddi_t b, ddi_t *out) {
    if (!ddi_is_finite(b)) return 0;
    double b_lo = ddi_lo(b);
    if (!(b_lo > 0.0)) return 0;

    dd_t one = {1.0, 0.0};
    dd_t bm = {b.hi, b.lo};
    dd_t q = dd_div_hint(one, bm);
    if (!is_fin(q.hi) || !is_fin(q.lo)) return 0;

    ddi_t qb;
    if (!ddi_mul(ddi_point(q.hi, q.lo), b, &qb)) return 0;
    ddi_t rem = ddi_sub(ddi_point(1.0, 0.0), qb);
    double rem_max = ddi_max_abs(rem);
    double rad = up_div(rem_max, b_lo);
    if (!is_fin(rad) || rad < 0.0) return 0;

    out->hi = q.hi;
    out->lo = q.lo;
    out->rad = rad;
    return 1;
}

/* Self-certifying square root sqrt(a) for strictly positive a_lo > 0 */
static int ddi_sqrt(ddi_t a, ddi_t *out) {
    if (!ddi_is_finite(a)) return 0;
    double a_lo = ddi_lo(a);
    if (!(a_lo > 0.0)) return 0;

    dd_t am = {a.hi, a.lo};
    dd_t s = dd_sqrt_hint(am);
    if (!is_fin(s.hi) || !is_fin(s.lo) || !(s.hi > 0.0)) return 0;

    ddi_t s_pt = ddi_point(s.hi, s.lo);
    double s_lo = ddi_lo(s_pt);
    if (!(s_lo > 0.0)) return 0;

    ddi_t s_sq;
    if (!ddi_mul(s_pt, s_pt, &s_sq)) return 0;
    ddi_t rem = ddi_sub(a, s_sq);
    double rem_max = ddi_max_abs(rem);

    /* Certified lower bound on sqrt(a_lo) + s: check sq_lo^2 <= a_lo */
    double sq_lo = nextafter(sqrt(a_lo), -INFINITY);
    double denom = s_lo;
    if (sq_lo > 0.0 && up_mul(sq_lo, sq_lo) <= a_lo) {
        double d2 = dn_add(s_lo, sq_lo);
        if (d2 > denom) denom = d2;
    }
    double rad = up_div(rem_max, denom);
    if (!is_fin(rad) || rad < 0.0) return 0;

    out->hi = s.hi;
    out->lo = s.lo;
    out->rad = rad;
    return 1;
}

static int ddi_pow_uint(ddi_t base, unsigned int exp, ddi_t *out) {
    ddi_t res = ddi_point(1.0, 0.0);
    ddi_t b = base;
    unsigned int e = exp;
    while (e > 0u) {
        if ((e & 1u) != 0u) {
            if (!ddi_mul(res, b, &res)) return 0;
        }
        e >>= 1u;
        if (e > 0u) {
            if (!ddi_mul(b, b, &b)) return 0;
        }
    }
    *out = res;
    return 1;
}

/* Exact decimal string -> rigorous DDI enclosure [M_lo, M_hi] */
static int parse_decimal_ddi(const char *str, ddi_t *out) {
    if (!str || !str[0]) return 0;
    const char *p = str;
    int neg = 0;
    while (isspace((unsigned char)*p)) ++p;
    if (*p == '-') { neg = 1; ++p; }
    else if (*p == '+') { ++p; }

    ddi_t acc = ddi_point(0.0, 0.0);
    ddi_t ten = ddi_point(10.0, 0.0);
    int seen_digit = 0;
    int seen_dot = 0;
    unsigned int frac_digits = 0u;

    while (*p != '\0' && !isspace((unsigned char)*p)) {
        if (*p == '.') {
            if (seen_dot) return 0;
            seen_dot = 1;
        } else if (*p >= '0' && *p <= '9') {
            seen_digit = 1;
            if (!ddi_mul(acc, ten, &acc)) return 0;
            acc = ddi_add(acc, ddi_point((double)(*p - '0'), 0.0));
            if (seen_dot) ++frac_digits;
        } else {
            return 0;
        }
        ++p;
    }
    if (!seen_digit) return 0;
    if (frac_digits > 0u) {
        ddi_t p10, inv_p10;
        if (!ddi_pow_uint(ten, frac_digits, &p10)) return 0;
        if (!ddi_inv(p10, &inv_p10)) return 0;
        if (!ddi_mul(acc, inv_p10, &acc)) return 0;
    }
    if (neg) acc = ddi_neg(acc);
    *out = acc;
    return 1;
}

/* ============================================================================
 * Core Zero-Trust Verification Engine
 * ============================================================================ */

typedef enum {
    HEV_OK = 0,
    HEV_ERR_IO = 1,
    HEV_ERR_PARSE = 2,
    HEV_ERR_NON_UNIT_NORM = 3,
    HEV_ERR_COLLIDING_POINTS = 4,
    HEV_ERR_ARITH_OVERFLOW = 5,
    HEV_ERR_FORGED_ENERGY = 6,
    HEV_ERR_NOT_BEATING_MIT = 7,
    HEV_ERR_GRAD_NORM = 8
} hev_status_t;

static const char *hev_status_name(hev_status_t st) {
    switch (st) {
        case HEV_OK:                   return "OK";
        case HEV_ERR_IO:               return "ERR_IO";
        case HEV_ERR_PARSE:            return "ERR_PARSE";
        case HEV_ERR_NON_UNIT_NORM:    return "ERR_NON_UNIT_NORM";
        case HEV_ERR_COLLIDING_POINTS: return "ERR_COLLIDING_POINTS";
        case HEV_ERR_ARITH_OVERFLOW:   return "ERR_ARITH_OVERFLOW";
        case HEV_ERR_FORGED_ENERGY:    return "ERR_FORGED_ENERGY";
        case HEV_ERR_NOT_BEATING_MIT:  return "ERR_NOT_BEATING_MIT";
        case HEV_ERR_GRAD_NORM:        return "ERR_GRAD_NORM";
        default:                       return "ERR_UNKNOWN";
    }
}

typedef struct {
    unsigned int n;
    unsigned int N;
    unsigned int s;
    char mit_energy_str[128];
    double claimed_lo;
    double claimed_hi;
    double claimed_max_norm_err;
    double claimed_max_grad_norm;
    dd_t *coords; /* length N * n */
} hev_cert_t;

typedef struct {
    hev_status_t status;
    double energy_lo;
    double energy_hi;
    ddi_t  energy_ddi;
    double max_norm_err;
    double min_pair_dist;
    double max_grad_norm;
    double mit_lo;
    double mit_hi;
} hev_verify_report_t;

static double compute_dd_grad_norm(const dd_t *x_unit, unsigned int N, unsigned int n, unsigned int s) {
    size_t Nn = (size_t)N * (size_t)n;
    dd_t *g = (dd_t *)calloc(Nn, sizeof(dd_t));
    if (!g) return INFINITY;

    for (unsigned int i = 0u; i < N; ++i) {
        const dd_t *xi = x_unit + (size_t)i * n;
        for (unsigned int j = i + 1u; j < N; ++j) {
            const dd_t *xj = x_unit + (size_t)j * n;
            dd_t d2 = {0.0, 0.0};
            for (unsigned int k = 0u; k < n; ++k) {
                dd_t diff = dd_sub_hint(xi[k], xj[k]);
                d2 = dd_add_hint(d2, dd_mul_hint(diff, diff));
            }
            if (!(d2.hi > 0.0)) { free(g); return INFINITY; }
            dd_t one = {1.0, 0.0};
            dd_t inv_d2 = dd_div_hint(one, d2);
            dd_t p = {1.0, 0.0};
            dd_t b = inv_d2;
            unsigned int e = s >> 1u;
            while (e > 0u) {
                if ((e & 1u) != 0u) p = dd_mul_hint(p, b);
                e >>= 1u;
                if (e > 0u) b = dd_mul_hint(b, b);
            }
            if ((s & 1u) != 0u) p = dd_mul_hint(p, dd_div_hint(one, dd_sqrt_hint(d2)));
            dd_t w = dd_mul_hint(p, inv_d2);
            dd_t *gi = g + (size_t)i * n;
            dd_t *gj = g + (size_t)j * n;
            for (unsigned int k = 0u; k < n; ++k) {
                dd_t diff = dd_sub_hint(xi[k], xj[k]);
                dd_t f = dd_mul_hint(w, diff);
                gi[k] = dd_sub_hint(gi[k], f);
                gj[k] = dd_add_hint(gj[k], f);
            }
        }
    }

    dd_t s_dd = {(double)s, 0.0};
    double max_gn = 0.0;
    for (unsigned int i = 0u; i < N; ++i) {
        const dd_t *xi = x_unit + (size_t)i * n;
        dd_t *gi = g + (size_t)i * n;
        dd_t dot = {0.0, 0.0};
        for (unsigned int k = 0u; k < n; ++k) {
            gi[k] = dd_mul_hint(s_dd, gi[k]);
            dot = dd_add_hint(dot, dd_mul_hint(xi[k], gi[k]));
        }
        dd_t g2 = {0.0, 0.0};
        for (unsigned int k = 0u; k < n; ++k) {
            gi[k] = dd_sub_hint(gi[k], dd_mul_hint(dot, xi[k]));
            g2 = dd_add_hint(g2, dd_mul_hint(gi[k], gi[k]));
        }
        double gn = sqrt(g2.hi > 0.0 ? g2.hi : 0.0);
        if (gn > max_gn) max_gn = gn;
    }
    free(g);
    return max_gn;
}

static hev_verify_report_t verify_cert(const hev_cert_t *cert,
                                       int require_strict_beat,
                                       double unit_tol,
                                       double grad_tol,
                                       double beat_margin) {
    hev_verify_report_t rep;
    memset(&rep, 0, sizeof(rep));

    if (!cert || !cert->coords || cert->n < 3u || cert->N < 2u || cert->s == 0u) {
        rep.status = HEV_ERR_PARSE;
        return rep;
    }

    unsigned int n = cert->n;
    unsigned int N = cert->N;
    unsigned int s = cert->s;
    size_t Nn = (size_t)N * (size_t)n;

    ddi_t *x_hat = (ddi_t *)malloc(Nn * sizeof(ddi_t));
    dd_t  *x_unit = (dd_t *)malloc(Nn * sizeof(dd_t));
    if (!x_hat || !x_unit) {
        free(x_hat); free(x_unit);
        rep.status = HEV_ERR_IO;
        return rep;
    }

    /* Step 1: Verify raw unit-norm tolerance AND rigorously enclose x_hat_i = c_i / ||c_i||_2 */
    double max_norm_err = 0.0;
    for (unsigned int i = 0u; i < N; ++i) {
        const dd_t *ci = cert->coords + (size_t)i * n;
        ddi_t r2 = ddi_point(0.0, 0.0);
        for (unsigned int k = 0u; k < n; ++k) {
            if (!is_fin(ci[k].hi) || !is_fin(ci[k].lo)) {
                free(x_hat); free(x_unit);
                rep.status = HEV_ERR_PARSE;
                return rep;
            }
            ddi_t c_iv = ddi_point(ci[k].hi, ci[k].lo);
            ddi_t c_sq;
            if (!ddi_mul(c_iv, c_iv, &c_sq)) {
                free(x_hat); free(x_unit);
                rep.status = HEV_ERR_ARITH_OVERFLOW;
                return rep;
            }
            r2 = ddi_add(r2, c_sq);
        }
        ddi_t norm;
        if (!ddi_sqrt(r2, &norm)) {
            free(x_hat); free(x_unit);
            rep.status = HEV_ERR_NON_UNIT_NORM;
            return rep;
        }
        ddi_t nerr = ddi_sub(norm, ddi_point(1.0, 0.0));
        double err = ddi_max_abs(nerr);
        if (err > max_norm_err) max_norm_err = err;
        if (!(err <= unit_tol)) {
            rep.max_norm_err = max_norm_err;
            free(x_hat); free(x_unit);
            rep.status = HEV_ERR_NON_UNIT_NORM;
            return rep;
        }

        ddi_t inv_norm;
        if (!ddi_inv(norm, &inv_norm)) {
            free(x_hat); free(x_unit);
            rep.status = HEV_ERR_NON_UNIT_NORM;
            return rep;
        }
        for (unsigned int k = 0u; k < n; ++k) {
            ddi_t c_iv = ddi_point(ci[k].hi, ci[k].lo);
            ddi_t proj;
            if (!ddi_mul(c_iv, inv_norm, &proj)) {
                free(x_hat); free(x_unit);
                rep.status = HEV_ERR_ARITH_OVERFLOW;
                return rep;
            }
            x_hat[(size_t)i * n + k] = proj;
            x_unit[(size_t)i * n + k].hi = proj.hi;
            x_unit[(size_t)i * n + k].lo = proj.lo;
        }
    }
    rep.max_norm_err = max_norm_err;

    /* Step 2: Rigorous pairwise distance lower bound & outward-rounded DDI energy */
    ddi_t total_e = ddi_point(0.0, 0.0);
    double min_dist = INFINITY;
    for (unsigned int i = 0u; i < N; ++i) {
        const ddi_t *xi = x_hat + (size_t)i * n;
        for (unsigned int j = i + 1u; j < N; ++j) {
            const ddi_t *xj = x_hat + (size_t)j * n;
            ddi_t d2 = ddi_point(0.0, 0.0);
            for (unsigned int k = 0u; k < n; ++k) {
                ddi_t diff = ddi_sub(xi[k], xj[k]);
                ddi_t dsq;
                if (!ddi_mul(diff, diff, &dsq)) {
                    free(x_hat); free(x_unit);
                    rep.status = HEV_ERR_ARITH_OVERFLOW;
                    return rep;
                }
                d2 = ddi_add(d2, dsq);
            }
            double d2_lo = ddi_lo(d2);
            if (!(d2_lo > 0.0)) {
                free(x_hat); free(x_unit);
                rep.status = HEV_ERR_COLLIDING_POINTS;
                return rep;
            }
            double d_lo = sqrt(d2_lo);
            if (d_lo < min_dist) min_dist = d_lo;

            ddi_t inv_d2, term;
            if (!ddi_inv(d2, &inv_d2) || !ddi_pow_uint(inv_d2, s >> 1u, &term)) {
                free(x_hat); free(x_unit);
                rep.status = HEV_ERR_ARITH_OVERFLOW;
                return rep;
            }
            if ((s & 1u) != 0u) {
                ddi_t d_norm, inv_d;
                if (!ddi_sqrt(d2, &d_norm) || !ddi_inv(d_norm, &inv_d) || !ddi_mul(term, inv_d, &term)) {
                    free(x_hat); free(x_unit);
                    rep.status = HEV_ERR_ARITH_OVERFLOW;
                    return rep;
                }
            }
            total_e = ddi_add(total_e, term);
        }
    }

    rep.energy_ddi = total_e;
    rep.energy_lo = ddi_lo(total_e);
    rep.energy_hi = ddi_hi(total_e);
    rep.min_pair_dist = min_dist;
    rep.max_grad_norm = compute_dd_grad_norm(x_unit, N, n, s);

    free(x_hat);
    free(x_unit);

    if (!is_fin(rep.energy_lo) || !is_fin(rep.energy_hi) || !(rep.energy_lo <= rep.energy_hi)) {
        rep.status = HEV_ERR_ARITH_OVERFLOW;
        return rep;
    }

    /* Step 3: Verify claimed energy consistency (catches forged energy & perturbed coords!) */
    if (cert->claimed_hi > 0.0) {
        /* True energy upper bound must NOT exceed claimed upper bound by more than 1e-14 rel
           (or strictly: claimed_hi must be >= rep.energy_lo and rep.energy_hi must be <= claimed_hi * (1 + 1e-13)) */
        double slack = up_add(up_mul(1.0e-13, fabs(rep.energy_hi)), 1.0e-24);
        if (cert->claimed_hi < rep.energy_lo || rep.energy_hi > up_add(cert->claimed_hi, slack)) {
            rep.status = HEV_ERR_FORGED_ENERGY;
            return rep;
        }
    }

    /* Step 4: Verify stationary Riemannian gradient bound if requested */
    if (grad_tol > 0.0 && !(rep.max_grad_norm <= grad_tol)) {
        rep.status = HEV_ERR_GRAD_NORM;
        return rep;
    }

    /* Step 5: Verify strict beat against MIT table bound if mit_energy_str is set */
    if (cert->mit_energy_str[0] != '\0' && strcmp(cert->mit_energy_str, "0") != 0) {
        ddi_t mit_iv;
        if (!parse_decimal_ddi(cert->mit_energy_str, &mit_iv)) {
            rep.status = HEV_ERR_PARSE;
            return rep;
        }
        rep.mit_lo = ddi_lo(mit_iv);
        rep.mit_hi = ddi_hi(mit_iv);
        if (require_strict_beat) {
            double thresh = dn_sub(rep.mit_lo, beat_margin);
            if (!(rep.energy_hi < thresh)) {
                rep.status = HEV_ERR_NOT_BEATING_MIT;
                return rep;
            }
        }
    }

    rep.status = HEV_OK;
    return rep;
}

/* ============================================================================
 * HEV1 File Loader
 * ============================================================================ */

static int load_hev1_file(const char *path, hev_cert_t *out) {
    FILE *f = fopen(path, "rb");
    if (!f) return 0;
    memset(out, 0, sizeof(*out));

    char line[4096];
    if (!fgets(line, (int)sizeof(line), f) || strncmp(line, "HEV1", 4) != 0) {
        fclose(f);
        return 0;
    }

    int is_dd_hex = 1;
    while (fgets(line, (int)sizeof(line), f)) {
        char key[64];
        char val[256];
        if (sscanf(line, "%63s %255s", key, val) < 2) continue;
        if (strcmp(key, "n") == 0) out->n = (unsigned int)strtoul(val, NULL, 10);
        else if (strcmp(key, "N") == 0) out->N = (unsigned int)strtoul(val, NULL, 10);
        else if (strcmp(key, "s") == 0) out->s = (unsigned int)strtoul(val, NULL, 10);
        else if (strcmp(key, "mit_energy_str") == 0) {
            strncpy(out->mit_energy_str, val, sizeof(out->mit_energy_str) - 1u);
            out->mit_energy_str[sizeof(out->mit_energy_str) - 1u] = '\0';
        }
        else if (strcmp(key, "claimed_energy_lo_hex") == 0) out->claimed_lo = strtod(val, NULL);
        else if (strcmp(key, "claimed_energy_hi_hex") == 0) out->claimed_hi = strtod(val, NULL);
        else if (strcmp(key, "max_norm_err") == 0) out->claimed_max_norm_err = strtod(val, NULL);
        else if (strcmp(key, "max_grad_norm") == 0) out->claimed_max_grad_norm = strtod(val, NULL);
        else if (strcmp(key, "coord_format") == 0) {
            is_dd_hex = (strcmp(val, "dd_hex") == 0) ? 1 : 0;
            break;
        }
    }

    if (out->n < 3u || out->N < 2u || out->s == 0u || out->n > 256u || out->N > 4096u) {
        fclose(f);
        return 0;
    }

    size_t Nn = (size_t)out->N * (size_t)out->n;
    out->coords = (dd_t *)calloc(Nn, sizeof(dd_t));
    if (!out->coords) { fclose(f); return 0; }

    for (unsigned int i = 0u; i < out->N; ++i) {
        for (unsigned int k = 0u; k < out->n; ++k) {
            char tok1[128], tok2[128];
            if (fscanf(f, "%127s", tok1) != 1) { free(out->coords); out->coords = NULL; fclose(f); return 0; }
            double h = strtod(tok1, NULL);
            double l = 0.0;
            if (is_dd_hex) {
                if (fscanf(f, "%127s", tok2) != 1) { free(out->coords); out->coords = NULL; fclose(f); return 0; }
                l = strtod(tok2, NULL);
            }
            out->coords[(size_t)i * out->n + k].hi = h;
            out->coords[(size_t)i * out->n + k].lo = l;
        }
    }
    fclose(f);
    return 1;
}

/* ============================================================================
 * Analytic Soundness Control Builders (Pure ISO C11)
 * ============================================================================ */

static void build_simplex_dd(unsigned int n, dd_t *X) {
    unsigned int N = n + 1u;
    memset(X, 0, (size_t)N * n * sizeof(dd_t));
    dd_t one = {1.0, 0.0};
    dd_t neg_one = {-1.0, 0.0};
    dd_t n_dd = {(double)n, 0.0};
    dd_t neg_inv_n = dd_div_hint(neg_one, n_dd);
    for (unsigned int i = 0u; i < N; ++i) {
        for (unsigned int j = 0u; j < i && j < n; ++j) {
            dd_t sum = {0.0, 0.0};
            for (unsigned int k = 0u; k < j; ++k) {
                sum = dd_add_hint(sum, dd_mul_hint(X[(size_t)i * n + k], X[(size_t)j * n + k]));
            }
            X[(size_t)i * n + j] = dd_div_hint(dd_sub_hint(neg_inv_n, sum), X[(size_t)j * n + j]);
        }
        if (i < n) {
            dd_t sq = {0.0, 0.0};
            for (unsigned int k = 0u; k < i; ++k) {
                dd_t v = X[(size_t)i * n + k];
                sq = dd_add_hint(sq, dd_mul_hint(v, v));
            }
            X[(size_t)i * n + i] = dd_sqrt_hint(dd_sub_hint(one, sq));
        }
    }
}

static void build_crosspolytope_dd(unsigned int n, dd_t *X) {
    unsigned int N = 2u * n;
    memset(X, 0, (size_t)N * n * sizeof(dd_t));
    for (unsigned int k = 0u; k < n; ++k) {
        X[(size_t)(2u * k) * n + k].hi = 1.0;
        X[(size_t)(2u * k + 1u) * n + k].hi = -1.0;
    }
}

static void build_e8_dd(dd_t *X) {
    memset(X, 0, 240u * 8u * sizeof(dd_t));
    dd_t one = {1.0, 0.0};
    dd_t two = {2.0, 0.0};
    dd_t inv_s2 = dd_div_hint(one, dd_sqrt_hint(two));
    dd_t neg_inv_s2 = {-inv_s2.hi, -inv_s2.lo};
    dd_t half_inv_s2 = {strict_mul(0.5, inv_s2.hi), strict_mul(0.5, inv_s2.lo)};
    dd_t neg_half_inv_s2 = {-half_inv_s2.hi, -half_inv_s2.lo};
    unsigned int idx = 0u;
    for (unsigned int a = 0u; a < 8u; ++a) {
        for (unsigned int b = a + 1u; b < 8u; ++b) {
            for (int sa = 0; sa < 2; ++sa) {
                for (int sb = 0; sb < 2; ++sb) {
                    X[(size_t)idx * 8u + a] = (sa == 0) ? inv_s2 : neg_inv_s2;
                    X[(size_t)idx * 8u + b] = (sb == 0) ? inv_s2 : neg_inv_s2;
                    ++idx;
                }
            }
        }
    }
    for (unsigned int mask = 0u; mask < 256u; ++mask) {
        unsigned int pop = 0u;
        for (unsigned int b = 0u; b < 8u; ++b) pop += (mask >> b) & 1u;
        if ((pop & 1u) != 0u) continue;
        for (unsigned int b = 0u; b < 8u; ++b) {
            X[(size_t)idx * 8u + b] = ((mask >> b) & 1u) ? neg_half_inv_s2 : half_inv_s2;
        }
        ++idx;
    }
}

/* ============================================================================
 * Built-In Soundness Controls (--self-test) & 4/4 Adversarial --tamper-test
 * ============================================================================ */

static int run_self_test(void) {
    printf("=== ISO C11 Standalone Soundness Controls (106-bit Outward DDI) ===\n");
    int all_pass = 1;

    /* Control 1: Regular Tetrahedron (n=3, N=4, s=1), exact = 3*sqrt(3/2) = 3.6742346141747673... */
    {
        dd_t X[4 * 3];
        build_simplex_dd(3u, X);
        hev_cert_t c;
        memset(&c, 0, sizeof(c));
        c.n = 3u; c.N = 4u; c.s = 1u; c.coords = X;
        strcpy(c.mit_energy_str, "3.6742346142");
        hev_verify_report_t r = verify_cert(&c, 0, 1.0e-28, 1.0e-26, 0.0);
        ddi_t half3, sq, exact;
        ddi_t three = ddi_point(3.0, 0.0);
        ddi_t two = ddi_point(2.0, 0.0);
        ddi_t inv2;
        ddi_inv(two, &inv2);
        ddi_mul(three, inv2, &half3);
        ddi_sqrt(half3, &sq);
        ddi_mul(three, sq, &exact);
        int ok = (r.status == HEV_OK) &&
                 (r.energy_lo <= ddi_hi(exact)) && (ddi_lo(exact) <= r.energy_hi) &&
                 (r.energy_hi < r.mit_hi) && (r.energy_ddi.rad < 1.0e-28) &&
                 (r.energy_hi - r.energy_lo < 1.0e-14);
        if (!ok) all_pass = 0;
        printf("  [%s] Control 1: Tetrahedron (n=3, N=4)   E_lo=%.15f E_hi=%.15f rad=%.2e MIT=%s normErr=%.2e grad=%.2e\n",
               ok ? "PASS" : "FAIL", r.energy_lo, r.energy_hi, r.energy_ddi.rad, c.mit_energy_str, r.max_norm_err, r.max_grad_norm);
    }

    /* Control 2: Regular Octahedron (n=3, N=6, s=1), exact = 1.5 + 6*sqrt(2) = 9.9852813742385703... */
    {
        dd_t X[6 * 3];
        build_crosspolytope_dd(3u, X);
        hev_cert_t c;
        memset(&c, 0, sizeof(c));
        c.n = 3u; c.N = 6u; c.s = 1u; c.coords = X;
        strcpy(c.mit_energy_str, "9.9852813743");
        hev_verify_report_t r = verify_cert(&c, 0, 1.0e-28, 1.0e-26, 0.0);
        ddi_t s2, term, exact;
        ddi_sqrt(ddi_point(2.0, 0.0), &s2);
        ddi_mul(ddi_point(6.0, 0.0), s2, &term);
        exact = ddi_add(ddi_point(1.5, 0.0), term);
        int ok = (r.status == HEV_OK) &&
                 (r.energy_lo <= ddi_hi(exact)) && (ddi_lo(exact) <= r.energy_hi) &&
                 (r.energy_hi < r.mit_hi);
        if (!ok) all_pass = 0;
        printf("  [%s] Control 2: Octahedron  (n=3, N=6)   E_lo=%.15f E_hi=%.15f MIT=%s normErr=%.2e grad=%.2e\n",
               ok ? "PASS" : "FAIL", r.energy_lo, r.energy_hi, c.mit_energy_str, r.max_norm_err, r.max_grad_norm);
    }

    /* Control 3: 4D Cross-Polytope (n=4, N=8, s=2), exact = 13.0 */
    {
        dd_t X[8 * 4];
        build_crosspolytope_dd(4u, X);
        hev_cert_t c;
        memset(&c, 0, sizeof(c));
        c.n = 4u; c.N = 8u; c.s = 2u; c.coords = X;
        strcpy(c.mit_energy_str, "13");
        hev_verify_report_t r = verify_cert(&c, 0, 1.0e-28, 1.0e-26, 0.0);
        int ok = (r.status == HEV_OK) &&
                 (r.energy_lo <= 13.0) && (13.0 <= r.energy_hi) &&
                 (fabs(r.energy_hi - 13.0) < 1.0e-14);
        if (!ok) all_pass = 0;
        printf("  [%s] Control 3: CrossPoly   (n=4, N=8)   E_lo=%.15f E_hi=%.15f MIT=%s normErr=%.2e grad=%.2e\n",
               ok ? "PASS" : "FAIL", r.energy_lo, r.energy_hi, c.mit_energy_str, r.max_norm_err, r.max_grad_norm);
    }

    /* Control 4: E8 Root System (n=8, N=240, s=6), exact = 637975 / 72 = 8860.763888888888... */
    {
        dd_t *X = (dd_t *)malloc(240u * 8u * sizeof(dd_t));
        build_e8_dd(X);
        hev_cert_t c;
        memset(&c, 0, sizeof(c));
        c.n = 8u; c.N = 240u; c.s = 6u; c.coords = X;
        strcpy(c.mit_energy_str, "8860.7638888889");
        hev_verify_report_t r = verify_cert(&c, 0, 1.0e-28, 1.0e-24, 0.0);
        ddi_t inv72, exact;
        ddi_inv(ddi_point(72.0, 0.0), &inv72);
        ddi_mul(ddi_point(637975.0, 0.0), inv72, &exact);
        int ok = (r.status == HEV_OK) &&
                 (r.energy_lo <= ddi_hi(exact)) && (ddi_lo(exact) <= r.energy_hi) &&
                 (r.energy_hi < r.mit_hi);
        if (!ok) all_pass = 0;
        printf("  [%s] Control 4: E8 Roots    (n=8, N=240) E_lo=%.12f E_hi=%.12f MIT=%s normErr=%.2e grad=%.2e\n",
               ok ? "PASS" : "FAIL", r.energy_lo, r.energy_hi, c.mit_energy_str, r.max_norm_err, r.max_grad_norm);
        free(X);
    }

    printf("Self-Test Verdict: %s\n", all_pass ? "PASS (4/4)" : "FAIL");
    return all_pass ? 0 : 1;
}

static int run_tamper_test(void) {
    printf("=== ISO C11 Active 4/4 Adversarial --tamper-test ===\n");
    int rejected = 0;

    /* Baseline valid control: 4D cross-polytope (n=4, N=8, s=2, exact E = 13.0) */
    dd_t base[8 * 4];
    build_crosspolytope_dd(4u, base);

    /* Tamper 1: Non-unit norm (scale point 0 by 1.001) */
    {
        dd_t X[8 * 4];
        memcpy(X, base, sizeof(X));
        X[0].hi = 1.001;
        hev_cert_t c;
        memset(&c, 0, sizeof(c));
        c.n = 4u; c.N = 8u; c.s = 2u; c.coords = X; c.claimed_hi = 13.0;
        hev_verify_report_t r = verify_cert(&c, 0, 1.0e-12, 1.0e-12, 0.0);
        int ok = (r.status == HEV_ERR_NON_UNIT_NORM);
        if (ok) ++rejected;
        printf("  [%s] Tamper 1 (non-unit norm):     status=%s (maxNormErr=%.3e)\n",
               ok ? "PASS" : "FAIL", hev_status_name(r.status), r.max_norm_err);
    }

    /* Tamper 2: Colliding points (set point 1 = point 0, both exact unit norm) */
    {
        dd_t X[8 * 4];
        memcpy(X, base, sizeof(X));
        memcpy(X + 4, X + 0, 4u * sizeof(dd_t));
        hev_cert_t c;
        memset(&c, 0, sizeof(c));
        c.n = 4u; c.N = 8u; c.s = 2u; c.coords = X; c.claimed_hi = 13.0;
        hev_verify_report_t r = verify_cert(&c, 0, 1.0e-12, 1.0e-12, 0.0);
        int ok = (r.status == HEV_ERR_COLLIDING_POINTS);
        if (ok) ++rejected;
        printf("  [%s] Tamper 2 (colliding points):  status=%s\n",
               ok ? "PASS" : "FAIL", hev_status_name(r.status));
    }

    /* Tamper 3: Forged energy (valid unit cross-polytope E=13.0, forged claimed_hi = 12.999999) */
    {
        dd_t X[8 * 4];
        memcpy(X, base, sizeof(X));
        hev_cert_t c;
        memset(&c, 0, sizeof(c));
        c.n = 4u; c.N = 8u; c.s = 2u; c.coords = X; c.claimed_hi = 12.999999;
        hev_verify_report_t r = verify_cert(&c, 0, 1.0e-12, 1.0e-12, 0.0);
        int ok = (r.status == HEV_ERR_FORGED_ENERGY);
        if (ok) ++rejected;
        printf("  [%s] Tamper 3 (forged energy):     status=%s (true_lo=%.6f > claimed=12.999999)\n",
               ok ? "PASS" : "FAIL", hev_status_name(r.status), r.energy_lo);
    }

    /* Tamper 4: Unit-preserving perturbed coordinate (rotate point 0 by 0.05 rad in (0,1)-plane) */
    {
        dd_t X[8 * 4];
        memcpy(X, base, sizeof(X));
        /* Exact unit-norm tangent perturbation: (cos(0.05), sin(0.05), 0, 0) */
        double eps = 0.05;
        double cx = cos(eps);
        double sx = sin(eps);
        double inv = 1.0 / sqrt(cx * cx + sx * sx);
        X[0].hi = cx * inv; X[0].lo = 0.0;
        X[1].hi = sx * inv; X[1].lo = 0.0;
        hev_cert_t c;
        memset(&c, 0, sizeof(c));
        c.n = 4u; c.N = 8u; c.s = 2u; c.coords = X; c.claimed_hi = 13.0;
        hev_verify_report_t r = verify_cert(&c, 0, 1.0e-12, 1.0e-12, 0.0);
        int ok = (r.status == HEV_ERR_FORGED_ENERGY || r.status == HEV_ERR_GRAD_NORM);
        if (ok) ++rejected;
        printf("  [%s] Tamper 4 (perturbed coord):   status=%s (E_hi=%.9f > 13.0, grad=%.3e)\n",
               ok ? "PASS" : "FAIL", hev_status_name(r.status), r.energy_hi, r.max_grad_norm);
    }

    printf("Tamper-Test Verdict: %s (%d/4 actively rejected)\n",
           (rejected == 4) ? "PASS" : "FAIL", rejected);
    return (rejected == 4) ? 0 : 1;
}

/* ============================================================================
 * CLI Entry Point
 * ============================================================================ */

int main(int argc, char **argv) {
    int do_self_test = 0;
    int do_tamper_test = 0;
    int control_mode = 0;
    double unit_tol = 1.0e-12;
    double grad_tol = 0.0; /* optional stationary gradient check; 0 => info only unless --grad-tol */
    double beat_margin = 1.0e-10;
    const char *files[4096];
    int n_files = 0;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--self-test") == 0) do_self_test = 1;
        else if (strcmp(argv[i], "--tamper-test") == 0) do_tamper_test = 1;
        else if (strcmp(argv[i], "--control") == 0) control_mode = 1;
        else if (strcmp(argv[i], "--unit-tol") == 0 && i + 1 < argc) unit_tol = strtod(argv[++i], NULL);
        else if (strcmp(argv[i], "--grad-tol") == 0 && i + 1 < argc) grad_tol = strtod(argv[++i], NULL);
        else if (strcmp(argv[i], "--margin") == 0 && i + 1 < argc) beat_margin = strtod(argv[++i], NULL);
        else if (argv[i][0] != '-' && n_files < 4096) files[n_files++] = argv[i];
    }

    if (!do_self_test && !do_tamper_test && n_files == 0) {
        printf("Usage: harmonic_energy_c11_verify [--self-test] [--tamper-test] [--control]\n"
               "                                  [--unit-tol TOL] [--grad-tol TOL] [--margin M]\n"
               "                                  <cert1.hev1> [cert2.hev1 ...]\n");
        return 1;
    }

    int rc = 0;
    if (do_self_test) {
        if (run_self_test() != 0) rc = 1;
    }
    if (do_tamper_test) {
        if (run_tamper_test() != 0) rc = 1;
    }

    int passed_files = 0;
    for (int i = 0; i < n_files; ++i) {
        hev_cert_t cert;
        if (!load_hev1_file(files[i], &cert)) {
            printf("[FAIL] %s : ERR_PARSE (failed to load HEV1)\n", files[i]);
            rc = 1;
            continue;
        }
        hev_verify_report_t rep = verify_cert(&cert, control_mode ? 0 : 1, unit_tol, grad_tol,
                                              control_mode ? 0.0 : beat_margin);
        if (rep.status == HEV_OK) {
            ++passed_files;
            double margin = (rep.mit_lo > 0.0) ? (rep.mit_lo - rep.energy_hi) : 0.0;
            printf("[VERIFIED] %-42s n=%2u N=%3u s=%2u E_hi=%.12f MIT=%-14s delta=%.3e normErr=%.2e grad=%.2e\n",
                   files[i], cert.n, cert.N, cert.s,
                   rep.energy_hi, cert.mit_energy_str, margin,
                   rep.max_norm_err, rep.max_grad_norm);
        } else {
            printf("[FAIL    ] %-42s n=%2u N=%3u status=%s E_hi=%.12f MIT=%s normErr=%.2e grad=%.2e\n",
                   files[i], cert.n, cert.N, hev_status_name(rep.status),
                   rep.energy_hi, cert.mit_energy_str, rep.max_norm_err, rep.max_grad_norm);
            rc = 1;
        }
        free(cert.coords);
    }
    if (n_files > 0) {
        printf("Batch Certificate Verification: %d/%d VERIFIED\n", passed_files, n_files);
    }
    return rc;
}
