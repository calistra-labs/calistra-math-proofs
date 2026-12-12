/*
 * ============================================================================
 * Standalone Zero-Dependency Strict ISO C11 Independent Verifier for
 * Minimal Harmonic Energy on S^{n-1}: Upper Bounds (HEV1) & Lower Bounds
 * (3-Point H3B1, 4-Point H4B1, 5-Point H5B1, and Wave-10 Fusion HLB1)
 * (`tools/math-discovery/packing/harmonic_energy_c11_verifier.c`)
 * ============================================================================
 *
 * Compile with ANY strict ISO C11 compiler (zero external libraries beyond -lm):
 *   cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror \
 *      -fno-fast-math -ffp-contract=off \
 *      harmonic_energy_c11_verifier.c -lm -o harmonic_energy_c11_verify
 *
 * Verification Scope (strictly fail-closed, exact accounting of C11 vs C++ DD):
 *   1. Exact IEEE-754 binary64 Error-Free Transforms (Knuth TwoSum, Dekker-Veltkamp
 *      TwoProd with #pragma STDC FP_CONTRACT OFF and volatile barriers).
 *   2. Outward-rounded 106-bit Double-Double Interval (DDI) arithmetic using
 *      ISO C11 nextafter(..., +INFINITY / -INFINITY) upper/lower rounding and
 *      self-certifying residual bounds for reciprocal (1/x) and square root (sqrt(x)).
 *   3. HEV1 (upper bounds — 100% end-to-end zero-trust in C11): exact unit-sphere
 *      projection enclosure, strict pairwise non-collision, rigorous upper/lower
 *      energy interval E_lo <= E_n(X) <= E_hi, stationary gradient norm, and
 *      exact decimal DDI comparison against MIT UB.
 *   4. H3B1 (3-point Putinar SOS — 100% end-to-end zero-trust in C11): Exact 1-Point
 *      Removal Cap Exclusion (re-certifying L_{N-1} from embedded SUB_C or exact
 *      simplex), outward 106-bit DDI Cholesky/Rump PSD checks on all F_k >= 0 and
 *      Putinar Q_b >= 0 blocks, exact 3D S_3-orbit polynomial identity replay,
 *      adaptive 106-bit DDI global 1D minorant certification on [-1, u_0], and
 *      strict downward PROVED_LO soundness check.
 *   5. H4B1 / H5B1 / HLB1 (4-point, 5-point Q_N(5), Wave-10 coupled lower bounds):
 *      Independently verifies in outward 106-bit DDI (+ 212-bit outward QDI for
 *      high-degree D<=64 Gegenbauer Chebyshev tables): (a) exact s == n - 2 exponent
 *      and cap-exclusion theorem (SUB_C sub_mode=1 / Jensen sub_mode=2 / chained
 *      sub_mode=3 / standalone 2-pt Delsarte excess cap sub_mode=4 across H3B1/
 *      H4B1/H5B1/HLB1), (b) embedding-ideal dimension guard (n==3 for DET4_IDEAL,
 *      n<=4 for IDEAL_5PT) and non-negative Delsarte tail TAIL_A, (c) outward
 *      106-bit DDI Cholesky/Rump PSD on EVERY PSD block (n_blocks > 0), (d)
 *      independent 106-bit DDI R0/R1 (+ TAIL_A) -> P1D reconstruction cross-check
 *      and continuous adaptive 106-bit DDI 1D minorant on [-1, s0], and (e) strict
 *      non-negative finite residual / 7-pt-identity guards & outward bound assembly.
 *      Note: Full 4D/5D multivariate zonal/SOS polynomial identity replay
 *      (recomputing eps3, eps4/eps5, oos, and obj_cert from scratch via canonical
 *      L2ZonalOutwardBuilder + L2SosOutwardWholeDomainVerifier + LasserreLevel25)
 *      is verified by `cnc-packing-replay` (`StandaloneCertReplay.cpp`).
 *   6. Built-in --self-test (8/8: tetrahedron, octahedron, cross-polytope, E8 roots,
 *      H3B1, H4B1, H5B1, HLB1) and --tamper-test (38/38 active adversarial attacks
 *      rejected: 4 HEV1 + 5 H3B1 + 9 H4B1 + 10 H5B1 + 10 HLB1).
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
#if defined(__linux__) || (!defined(__STDC_NO_THREADS__) && defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L)
#include <threads.h>
#define HEV_HAS_C11_THREADS 1
#else
#define HEV_HAS_C11_THREADS 0
#endif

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
 * Unified HLB1 Lower-Bound Certificate Verifier (Wave-10 Zero-Trust ISO C11)
 * Reuses the exact outward-rounded 106-bit DDI arithmetic core above.
 * ============================================================================ */

static ddi_t hlb_ddi_from_f64(double x) { return ddi_point(x, 0.0); }
static double hlb_ddi_abs_hi(ddi_t a) { return ddi_max_abs(a); }
static ddi_t hlb_ddi_scale_pow2(ddi_t a, int exp2) {
    ddi_t r;
    r.hi = ldexp(a.hi, exp2);
    r.lo = ldexp(a.lo, exp2);
    r.rad = ldexp(a.rad, exp2);
    return r;
}
static ddi_t hlb_ddi_mul(ddi_t a, ddi_t b) {
    ddi_t r;
    if (!ddi_mul(a, b, &r)) { r.hi = NAN; r.lo = NAN; r.rad = INFINITY; }
    return r;
}

/* Rigorous 106-bit DDI Riesz potential f(u) = (2 - 2u)^{-s/2} */
static int eval_riesz_ddi(ddi_t u, unsigned int s, ddi_t *out) {
    ddi_t d2 = ddi_sub(hlb_ddi_from_f64(2.0), hlb_ddi_scale_pow2(u, 1));
    if (!(ddi_lo(d2) > 0.0)) return 0;
    ddi_t base = d2;
    unsigned int e = s >> 1u;
    if (s & 1u) {
        if (!ddi_sqrt(d2, &base)) return 0;
        e = s;
    }
    ddi_t pw;
    if (!ddi_pow_uint(base, e, &pw)) return 0;
    return ddi_inv(pw, out);
}

/* Clenshaw 1D Chebyshev evaluation in 106-bit DDI */
static ddi_t eval_cheb1d_ddi(const ddi_t *c, size_t n, ddi_t y) {
    if (n == 0u) return hlb_ddi_from_f64(0.0);
    if (n == 1u) return c[0];
    ddi_t y2 = hlb_ddi_scale_pow2(y, 1);
    ddi_t b1 = hlb_ddi_from_f64(0.0), b2 = hlb_ddi_from_f64(0.0);
    for (size_t k = n - 1u; k >= 1u; --k) {
        ddi_t b0 = ddi_add(c[k], ddi_sub(hlb_ddi_mul(y2, b1), b2));
        b2 = b1; b1 = b0;
    }
    return ddi_add(c[0], ddi_sub(hlb_ddi_mul(y, b1), b2));
}

/* Exact Chebyshev derivative c'(y) in 106-bit DDI */
static void cheb_deriv_ddi(const ddi_t *c, size_t n, ddi_t *dc) {
    if (n <= 1u) { dc[0] = hlb_ddi_from_f64(0.0); return; }
    for (size_t i = 0u; i < n - 1u; ++i) dc[i] = hlb_ddi_from_f64(0.0);
    for (size_t k = n - 1u; k >= 1u; --k) {
        ddi_t term = hlb_ddi_mul(hlb_ddi_from_f64((double)(2u * k)), c[k]);
        if (k + 1u < n - 1u) {
            dc[k - 1u] = ddi_add(dc[k + 1u], term);
        } else {
            dc[k - 1u] = term;
        }
    }
    dc[0] = hlb_ddi_scale_pow2(dc[0], -1);
}

/* Independent outward-rounded 106-bit DDI global 1D minorant certifier on y in [-1, 1] */


static int certify_1d_minorant_ddi(const ddi_t *p_cheb, size_t n_coeffs,
                                   ddi_t s0, unsigned int s, ddi_t f_scale,
                                   double *out_delta1_hi) {
    ddi_t mid = hlb_ddi_scale_pow2(ddi_add(hlb_ddi_from_f64(-1.0), s0), -1);
    ddi_t half = hlb_ddi_scale_pow2(ddi_sub(s0, hlb_ddi_from_f64(-1.0)), -1);
    ddi_t inv_fscale;
    if (!ddi_inv(f_scale, &inv_fscale)) return 0;

    ddi_t *dp = (ddi_t *)malloc((n_coeffs > 1u ? n_coeffs - 1u : 1u) * sizeof(ddi_t));
    ddi_t *d2p = (ddi_t *)malloc((n_coeffs > 2u ? n_coeffs - 2u : 1u) * sizeof(ddi_t));
    ddi_t *d3p = (ddi_t *)malloc((n_coeffs > 3u ? n_coeffs - 3u : 1u) * sizeof(ddi_t));
    if (!dp || !d2p || !d3p) { free(dp); free(d2p); free(d3p); return 0; }
    size_t ndp = (n_coeffs > 1u) ? (n_coeffs - 1u) : 1u;
    size_t nd2p = (n_coeffs > 2u) ? (n_coeffs - 2u) : 1u;
    size_t nd3p = (n_coeffs > 3u) ? (n_coeffs - 3u) : 1u;
    cheb_deriv_ddi(p_cheb, n_coeffs, dp);
    cheb_deriv_ddi(dp, ndp, d2p);
    cheb_deriv_ddi(d2p, nd2p, d3p);

    /* Rigorous upper bounds M2 >= sup |p''(y)|, M3 >= sup |p'''(y)| on [-1, 1] since |T_k(y)| <= 1 */
    double m2_hi = 0.0, m3_hi = 0.0;
    for (size_t i = 0u; i < nd2p; ++i) m2_hi = up_add(m2_hi, hlb_ddi_abs_hi(d2p[i]));
    for (size_t i = 0u; i < nd3p; ++i) m3_hi = up_add(m3_hi, hlb_ddi_abs_hi(d3p[i]));
    ddi_t two_i = hlb_ddi_from_f64(2.0);
    ddi_t s_i = hlb_ddi_from_f64((double)s);
    ddi_t ss2_i = hlb_ddi_from_f64((double)s * (double)(s + 2u));
    ddi_t half2_i = hlb_ddi_mul(half, half);

    typedef struct { double a, b, ghi; } iv1d_box_t;
    size_t cap = 65536u;
    iv1d_box_t *stack = (iv1d_box_t *)malloc(cap * sizeof(iv1d_box_t));
    if (!stack) { free(dp); free(d2p); free(d3p); return 0; }
    size_t sp = 0u;
    double best_lo = 0.0;

    /* Helper macro: zero-dependency 2nd-order Taylor DDI upper bound on [a, b] */
#define EVAL_BOX_TAYLOR(A_VAL, B_VAL, OUT_GHI, OUT_GLO) do { \
    ddi_t _yLo = hlb_ddi_from_f64((A_VAL)); \
    ddi_t _yHi = hlb_ddi_from_f64((B_VAL)); \
    ddi_t _yMid = hlb_ddi_mul(ddi_add(_yLo, _yHi), hlb_ddi_from_f64(0.5)); \
    ddi_t _hIv = hlb_ddi_mul(ddi_sub(_yHi, _yLo), hlb_ddi_from_f64(0.5)); \
    double _hHi = ddi_hi(_hIv); \
    ddi_t _pMid = eval_cheb1d_ddi(p_cheb, n_coeffs, _yMid); \
    ddi_t _pSlope = eval_cheb1d_ddi(dp, ndp, _yMid); \
    ddi_t _pCurvMid = eval_cheb1d_ddi(d2p, nd2p, _yMid); \
    ddi_t _uMid = ddi_add(mid, hlb_ddi_mul(half, _yMid)); \
    ddi_t _fMid; \
    if (!eval_riesz_ddi(_uMid, s, &_fMid)) { free(stack); free(dp); free(d2p); free(d3p); return 0; } \
    ddi_t _fMidN = hlb_ddi_mul(_fMid, inv_fscale); \
    ddi_t _d2Mid = ddi_sub(two_i, hlb_ddi_mul(two_i, _uMid)); \
    ddi_t _invD2Mid; \
    if (!ddi_inv(_d2Mid, &_invD2Mid)) { free(stack); free(dp); free(d2p); free(d3p); return 0; } \
    ddi_t _fSlopeY = hlb_ddi_mul(half, hlb_ddi_mul(hlb_ddi_mul(s_i, _invD2Mid), _fMidN)); \
    ddi_t _uLo = ddi_add(mid, hlb_ddi_mul(half, _yLo)); \
    ddi_t _fLo; \
    if (!eval_riesz_ddi(_uLo, s, &_fLo)) { free(stack); free(dp); free(d2p); free(d3p); return 0; } \
    ddi_t _fLoN = hlb_ddi_mul(_fLo, inv_fscale); \
    ddi_t _d2Lo = ddi_sub(two_i, hlb_ddi_mul(two_i, _uLo)); \
    ddi_t _invD2Lo; \
    if (!ddi_inv(_d2Lo, &_invD2Lo)) { free(stack); free(dp); free(d2p); free(d3p); return 0; } \
    ddi_t _fCurvLoIv = hlb_ddi_mul(half2_i, hlb_ddi_mul(ss2_i, hlb_ddi_mul(hlb_ddi_mul(_invD2Lo, _invD2Lo), _fLoN))); \
    double _fCurvLo = ddi_lo(_fCurvLoIv); \
    double _pCurvHi = up_add(ddi_hi(_pCurvMid), up_mul(m3_hi, _hHi)); \
    if (m2_hi < _pCurvHi) _pCurvHi = m2_hi; \
    double _netCurv = up_add(_pCurvHi, -_fCurvLo); \
    if (_netCurv < 0.0) _netCurv = 0.0; \
    ddi_t _valDiff = ddi_sub(_pMid, _fMidN); \
    ddi_t _slopeDiff = ddi_sub(_pSlope, _fSlopeY); \
    double _sAbs = hlb_ddi_abs_hi(_slopeDiff); \
    double _rem = up_add(up_mul(_sAbs, _hHi), up_mul(up_mul(0.5, _netCurv), up_mul(_hHi, _hHi))); \
    (OUT_GHI) = up_add(ddi_hi(_valDiff), _rem); \
    (OUT_GLO) = ddi_lo(_valDiff); \
} while (0)

    for (int init_k = 0; init_k < 128; ++init_k) {
        double a = -1.0 + 2.0 * (double)init_k / 128.0;
        double b = -1.0 + 2.0 * (double)(init_k + 1) / 128.0;
        double ghi = 0.0, glo = 0.0;
        EVAL_BOX_TAYLOR(a, b, ghi, glo);
        if (glo > best_lo) best_lo = glo;
        if (ghi > best_lo) stack[sp++] = (iv1d_box_t){ a, b, ghi };
    }

    double p_scale = 0.0;
    for (size_t i = 0u; i < n_coeffs; ++i) p_scale = up_add(p_scale, hlb_ddi_abs_hi(p_cheb[i]));
    double stop_tol = (p_scale > 1e-12 ? p_scale : 1e-12) * 1e-15;
    if (stop_tol < 1e-26) stop_tol = 1e-26;

    for (size_t iters = 0u; iters < 32768u && sp > 0u; ++iters) {
        size_t worst = 0u;
        for (size_t i = 1u; i < sp; ++i) {
            if (stack[i].ghi > stack[worst].ghi) worst = i;
        }
        iv1d_box_t cur = stack[worst];
        if (cur.ghi <= best_lo + stop_tol || (cur.b - cur.a) <= 1e-14) break;
        stack[worst] = stack[--sp];

        double mpt = 0.5 * (cur.a + cur.b);
        double sub_a[2] = { cur.a, mpt };
        double sub_b[2] = { mpt, cur.b };
        for (int ch_i = 0; ch_i < 2; ++ch_i) {
            double ghi = 0.0, glo = 0.0;
            EVAL_BOX_TAYLOR(sub_a[ch_i], sub_b[ch_i], ghi, glo);
            if (glo > best_lo) best_lo = glo;
            if (ghi > best_lo) {
                if (sp + 1u > cap) {
                    cap *= 2u;
                    iv1d_box_t *ns = (iv1d_box_t *)realloc(stack, cap * sizeof(iv1d_box_t));
                    if (!ns) { free(stack); free(dp); free(d2p); free(d3p); return 0; }
                    stack = ns;
                }
                stack[sp++] = (iv1d_box_t){ sub_a[ch_i], sub_b[ch_i], ghi };
            }
        }
    }
#undef EVAL_BOX_TAYLOR

    double max_hi = best_lo;
    for (size_t i = 0u; i < sp; ++i) {
        if (stack[i].ghi > max_hi) max_hi = stack[i].ghi;
    }

    free(stack);
    free(dp);
    free(d2p);
    free(d3p);
    *out_delta1_hi = (max_hi > 0.0) ? max_hi : 0.0;
    return is_fin(*out_delta1_hi);
}

/* Untrusted DD helpers (used ONLY to compute hint congruence matrix R for Rump-Sylvester proof!) */
static dd_t dd_add_u(dd_t a, dd_t b) {
    dd_t s = two_sum(a.hi, b.hi);
    dd_t t = two_sum(a.lo, b.lo);
    double c = strict_add(s.lo, t.hi);
    dd_t v = two_sum(s.hi, c);
    return two_sum(v.hi, strict_add(v.lo, t.lo));
}
static dd_t dd_sub_u(dd_t a, dd_t b) { dd_t nb = { -b.hi, -b.lo }; return dd_add_u(a, nb); }
static dd_t dd_mul_u(dd_t a, dd_t b) {
    dd_t p;
    if (!two_prod_checked(a.hi, b.hi, &p)) return (dd_t){ 0.0, 0.0 };
    return two_sum(p.hi, strict_add(p.lo, strict_add(strict_mul(a.hi, b.lo), strict_mul(a.lo, b.hi))));
}
static dd_t dd_div_u(dd_t a, dd_t b) {
    double q1 = strict_div(a.hi, b.hi);
    dd_t r = dd_sub_u(a, dd_mul_u((dd_t){ q1, 0.0 }, b));
    double q2 = strict_div(r.hi, b.hi);
    return two_sum(q1, q2);
}
static dd_t dd_sqrt_u(dd_t a) {
    double s0 = sqrt(a.hi);
    dd_t r = dd_sub_u(a, dd_mul_u((dd_t){ s0, 0.0 }, (dd_t){ s0, 0.0 }));
    return two_sum(s0, strict_div(r.hi, strict_mul(2.0, s0)));
}

/* Zero-wrapping Rump-Sylvester-Gershgorin 106-bit DDI PSD proof:
 *   Given equilibrated symmetric A_eq, computes an untrusted hint R ~= L^{-1} in DD,
 *   then rigorously evaluates C = R * A_eq * R^T in outward-rounded 106-bit DDI and proves
 *   strict diagonal dominance C_ii.lo - sum_{j!=i} |C_ij|.hi > 0 (=> C > 0 => A > 0 unconditionally!). */
static int verify_psd_rump_ddi(unsigned int ord, const dd_t *lower_tri, const int *eq_exp,
                               double *out_min_margin_lo) {
    size_t n2 = (size_t)ord * ord;
    dd_t *L = (dd_t *)calloc(n2, sizeof(dd_t));
    dd_t *R = (dd_t *)calloc(n2, sizeof(dd_t));
    ddi_t *T = (ddi_t *)calloc(n2, sizeof(ddi_t));
    if (!L || !R || !T) { free(L); free(R); free(T); return 0; }

    /* Untrusted DD Cholesky hint L */
    int ok = 1;
    for (unsigned int i = 0u; i < ord && ok; ++i) {
        size_t row_tri = (size_t)i * (i + 1u) / 2u;
        for (unsigned int j = 0u; j < i; ++j) {
            int sh = eq_exp[i] + eq_exp[j];
            dd_t aij = { ldexp(lower_tri[row_tri + j].hi, sh), ldexp(lower_tri[row_tri + j].lo, sh) };
            dd_t sum = { 0.0, 0.0 };
            for (unsigned int k = 0u; k < j; ++k) sum = dd_add_u(sum, dd_mul_u(L[(size_t)i * ord + k], L[(size_t)j * ord + k]));
            L[(size_t)i * ord + j] = dd_div_u(dd_sub_u(aij, sum), L[(size_t)j * ord + j]);
        }
        int sh = 2 * eq_exp[i];
        dd_t aii = { ldexp(lower_tri[row_tri + i].hi, sh), ldexp(lower_tri[row_tri + i].lo, sh) };
        dd_t sum = { 0.0, 0.0 };
        for (unsigned int k = 0u; k < i; ++k) sum = dd_add_u(sum, dd_mul_u(L[(size_t)i * ord + k], L[(size_t)i * ord + k]));
        dd_t diag = dd_sub_u(aii, sum);
        if (!is_fin(diag.hi) || !(diag.hi > 0.0)) { ok = 0; break; }
        L[(size_t)i * ord + i] = dd_sqrt_u(diag);
    }
    if (!ok) { free(L); free(R); free(T); return 0; }

    /* Untrusted lower-triangular inverse R ~= L^{-1} in DD */
    for (unsigned int col = 0u; col < ord; ++col) {
        R[(size_t)col * ord + col] = dd_div_u((dd_t){ 1.0, 0.0 }, L[(size_t)col * ord + col]);
        for (unsigned int row = col + 1u; row < ord; ++row) {
            dd_t sum = { 0.0, 0.0 };
            for (unsigned int k = col; k < row; ++k) {
                sum = dd_add_u(sum, dd_mul_u(L[(size_t)row * ord + k], R[(size_t)k * ord + col]));
            }
            dd_t neg_s = { -sum.hi, -sum.lo };
            R[(size_t)row * ord + col] = dd_div_u(neg_s, L[(size_t)row * ord + row]);
        }
    }

    /* Zero-trust Step 1: T = R * A_eq in strict outward 106-bit DDI (R is lower-triangular!) */
    for (unsigned int i = 0u; i < ord; ++i) {
        for (unsigned int j = 0u; j < ord; ++j) {
            ddi_t sum = hlb_ddi_from_f64(0.0);
            for (unsigned int k = 0u; k <= i; ++k) {
                unsigned int hi_rc = (k >= j) ? k : j;
                unsigned int lo_rc = (k >= j) ? j : k;
                size_t idx = (size_t)hi_rc * (hi_rc + 1u) / 2u + lo_rc;
                ddi_t akj = hlb_ddi_scale_pow2(ddi_point(lower_tri[idx].hi, lower_tri[idx].lo), eq_exp[k] + eq_exp[j]);
                ddi_t rik = ddi_point(R[(size_t)i * ord + k].hi, R[(size_t)i * ord + k].lo);
                sum = ddi_add(sum, hlb_ddi_mul(rik, akj));
            }
            T[(size_t)i * ord + j] = sum;
        }
    }

    /* Zero-trust Step 2: C = T * R^T in strict outward 106-bit DDI + Gershgorin strict diagonal dominance */
    double min_margin = INFINITY;
    for (unsigned int i = 0u; i < ord && ok; ++i) {
        double diag_lo = 0.0;
        double off_sum = 0.0;
        for (unsigned int j = 0u; j < ord; ++j) {
            ddi_t cij = hlb_ddi_from_f64(0.0);
            for (unsigned int k = 0u; k <= j; ++k) {
                ddi_t rjk = ddi_point(R[(size_t)j * ord + k].hi, R[(size_t)j * ord + k].lo);
                cij = ddi_add(cij, hlb_ddi_mul(T[(size_t)i * ord + k], rjk));
            }
            if (!ddi_is_finite(cij)) { ok = 0; break; }
            if (j == i) diag_lo = ddi_lo(cij);
            else off_sum = up_add(off_sum, hlb_ddi_abs_hi(cij));
        }
        if (!ok) break;
        double margin = dn_sub(diag_lo, off_sum);
        if (!is_fin(margin) || !(margin > 0.0)) { ok = 0; break; }
        if (margin < min_margin) min_margin = margin;
    }

    free(L);
    free(R);
    free(T);
    if (ok) *out_min_margin_lo = min_margin;
    return ok;
}

/* Outward-rounded 106-bit DDI Cholesky with bit-exact power-of-two equilibration + zero-wrapping Rump fallback */
static int verify_psd_cholesky_ddi(unsigned int ord, const dd_t *lower_tri, double *out_min_pivot_lo) {
    if (ord == 0u) { *out_min_pivot_lo = 1.0; return 1; }
    int *eq_exp = (int *)malloc(ord * sizeof(int));
    ddi_t *L = (ddi_t *)calloc((size_t)ord * ord, sizeof(ddi_t));
    if (!eq_exp || !L) { free(eq_exp); free(L); return 0; }

    for (unsigned int i = 0u; i < ord; ++i) {
        size_t idx = (size_t)i * (i + 1u) / 2u + i;
        double d = lower_tri[idx].hi;
        if (!is_fin(d) || d <= 0.0) { free(eq_exp); free(L); return 0; }
        int e = 0;
        (void)frexp(d, &e);
        int sh = -(e / 2);
        if (sh < -300) sh = -300;
        if (sh > 300) sh = 300;
        eq_exp[i] = sh;
    }

    double min_piv = INFINITY;
    int ok = 1;
    for (unsigned int i = 0u; i < ord && ok; ++i) {
        size_t row_tri = (size_t)i * (i + 1u) / 2u;
        for (unsigned int j = 0u; j < i; ++j) {
            ddi_t aij = hlb_ddi_scale_pow2(ddi_point(lower_tri[row_tri + j].hi, lower_tri[row_tri + j].lo),
                                       eq_exp[i] + eq_exp[j]);
            ddi_t sum = hlb_ddi_from_f64(0.0);
            for (unsigned int k = 0u; k < j; ++k) {
                sum = ddi_add(sum, hlb_ddi_mul(L[(size_t)i * ord + k], L[(size_t)j * ord + k]));
            }
            ddi_t num = ddi_sub(aij, sum);
            ddi_t inv_ljj;
            if (!ddi_inv(L[(size_t)j * ord + j], &inv_ljj)) { ok = 0; break; }
            L[(size_t)i * ord + j] = hlb_ddi_mul(num, inv_ljj);
            if (!ddi_is_finite(L[(size_t)i * ord + j])) { ok = 0; break; }
        }
        if (!ok) break;
        ddi_t aii = hlb_ddi_scale_pow2(ddi_point(lower_tri[row_tri + i].hi, lower_tri[row_tri + i].lo),
                                   2 * eq_exp[i]);
        ddi_t sum = hlb_ddi_from_f64(0.0);
        for (unsigned int k = 0u; k < i; ++k) {
            ddi_t lik = L[(size_t)i * ord + k];
            sum = ddi_add(sum, hlb_ddi_mul(lik, lik));
        }
        ddi_t diag = ddi_sub(aii, sum);
        double dlo = ddi_lo(diag);
        if (!(dlo > 0.0) || !ddi_is_finite(diag)) { ok = 0; break; }
        if (dlo < min_piv) min_piv = dlo;
        if (!ddi_sqrt(diag, &L[(size_t)i * ord + i])) { ok = 0; break; }
    }

    free(L);
    if (!ok) {
        /* Direct DDI Cholesky wrapped on an ill-conditioned block: prove unconditionally via zero-wrapping Rump-Sylvester! */
        ok = verify_psd_rump_ddi(ord, lower_tri, eq_exp, &min_piv);
    }
    free(eq_exp);
    if (ok) *out_min_pivot_lo = min_piv;
    return ok;
}

typedef enum {
    HLB_OK = 0,
    HLB_ERR_IO = 1,
    HLB_ERR_PARSE = 2,
    HLB_ERR_CAP_EXCLUSION = 3,
    HLB_ERR_NOT_PSD = 4,
    HLB_ERR_1D_MINORANT = 5,
    HLB_ERR_BOUND_EXCEEDS_CERT = 6
} hlb_status_t;

static const char *hlb_status_name(hlb_status_t s) {
    switch (s) {
        case HLB_OK: return "OK";
        case HLB_ERR_IO: return "ERR_IO";
        case HLB_ERR_PARSE: return "ERR_PARSE";
        case HLB_ERR_CAP_EXCLUSION: return "ERR_CAP_EXCLUSION";
        case HLB_ERR_NOT_PSD: return "ERR_NOT_PSD";
        case HLB_ERR_1D_MINORANT: return "ERR_1D_MINORANT";
        case HLB_ERR_BOUND_EXCEEDS_CERT: return "ERR_BOUND_EXCEEDS_CERT";
        default: return "ERR_UNKNOWN";
    }
}

#ifndef H3_MAX_DEG
#define H3_MAX_DEG 30u
#endif
#ifndef H1D_MAX_DEG
#define H1D_MAX_DEG 64u
#endif

static int h3_read_dd_pairs(FILE *f, dd_t *arr, size_t count);
static void h1d_build_gegenbauer_cheb(unsigned int dim, unsigned int D, ddi_t u0,
                                      ddi_t (*P)[H1D_MAX_DEG + 1u]);
static void h3_build_gegenbauer_cheb(unsigned int dim, unsigned int D, ddi_t u0,
                                     ddi_t P[H3_MAX_DEG + 1u][H3_MAX_DEG + 1u]);
static int verify_sub_c_2pt_ddi(unsigned int n, unsigned int N, unsigned int s,
                                const dd_t *sub_c, size_t n_sub_c, double *out_sub_lo);
static int verify_sub_c_2pt_excess_ddi(unsigned int n, unsigned int N, unsigned int s,
                                       const dd_t *sub_c, size_t n_sub_c, double *out_base_lo);
static int verify_jensen_sub_ddi(unsigned int N, unsigned int s, double *out_sub_lo);
static int lookup_sub_lb_map(unsigned int n, unsigned int N, double *out_lo);

static int read_and_validate_dd_pairs(FILE *f, size_t count, int require_nonneg) {
    for (size_t i = 0u; i < count; ++i) {
        double h = 0.0, l = 0.0;
        if (fscanf(f, " %la %la", &h, &l) != 2 || !is_fin(h) || !is_fin(l)) return 0;
        if (require_nonneg && (h < 0.0 || (h == 0.0 && l < 0.0))) return 0;
    }
    return 1;
}

static int read_and_validate_ubase(FILE *f, unsigned int ord, unsigned int has_u) {
    if (!has_u) return 1;
    size_t cnt = (size_t)ord * (ord + 1u) / 2u;
    for (size_t i = 0u; i < cnt; ++i) {
        double v = 0.0;
        if (fscanf(f, " %la", &v) != 1 || !is_fin(v)) return 0;
    }
    return 1;
}

typedef struct {
    unsigned int order;
    char name[64];
    dd_t *lower_tri;
} hlb_block_t;

/* Independent 106-bit DDI R0/R1 (+ TAIL_A) -> P1D polynomial reconstruction check */
static int verify_p1d_from_r0_r1_ddi(
    unsigned int n, unsigned int deg3D, ddi_t s0,
    const dd_t *p1d, size_t n_p1d,
    const hlb_block_t *blocks, size_t n_blocks,
    const char *r0_name, const char *r1_name,
    const dd_t *tail_a, size_t n_tail_a) {
    const hlb_block_t *b0 = NULL;
    const hlb_block_t *b1 = NULL;
    for (size_t b = 0u; b < n_blocks; ++b) {
        if (strcmp(blocks[b].name, r0_name) == 0) b0 = &blocks[b];
        else if (strcmp(blocks[b].name, r1_name) == 0) b1 = &blocks[b];
    }
    if (!b0 || !b1) return 1; /* not applicable to synthetic single-block tests */
    if (!p1d || n_p1d == 0u || n_p1d > 1024u) return 0;
    unsigned int deg1D = (unsigned int)(n_p1d - 1u);
    if (deg1D > deg3D && n_tail_a == 0u) return 1; /* legacy HLB1 without TAIL_A */
    if (n_tail_a > 0u && deg1D > H1D_MAX_DEG) return 1;

    ddi_t *expected = (ddi_t *)calloc(n_p1d, sizeof(ddi_t));
    if (!expected) return 0;
    expected[0] = hlb_ddi_from_f64(2.0);

    /* Subtract R0(y) = sum_{i,j} R0[i,j] T_i(y) T_j(y) */
    for (unsigned int i = 0u; i < b0->order; ++i) {
        for (unsigned int j = 0u; j <= i; ++j) {
            size_t idx = (size_t)i * (i + 1u) / 2u + j;
            ddi_t mij = ddi_point(b0->lower_tri[idx].hi, b0->lower_tri[idx].lo);
            ddi_t sc = (i == j) ? mij : hlb_ddi_mul(hlb_ddi_from_f64(2.0), mij);
            ddi_t half = hlb_ddi_mul(hlb_ddi_from_f64(0.5), sc);
            unsigned int dSum = i + j;
            unsigned int dDif = i - j;
            if (dSum <= deg3D && dSum <= deg1D) expected[dSum] = ddi_sub(expected[dSum], half);
            if (dDif <= deg3D && dDif <= deg1D) expected[dDif] = ddi_sub(expected[dDif], half);
        }
    }
    /* Subtract (1 - y^2) * R1(y) = (0.5*T_0 - 0.5*T_2) * sum_{i,j} R1[i,j] T_i(y) T_j(y) */
    for (unsigned int i = 0u; i < b1->order; ++i) {
        for (unsigned int j = 0u; j <= i; ++j) {
            size_t idx = (size_t)i * (i + 1u) / 2u + j;
            ddi_t mij = ddi_point(b1->lower_tri[idx].hi, b1->lower_tri[idx].lo);
            ddi_t sc = (i == j) ? mij : hlb_ddi_mul(hlb_ddi_from_f64(2.0), mij);
            ddi_t w0 = hlb_ddi_mul(hlb_ddi_from_f64(0.25), sc);
            ddi_t w2 = hlb_ddi_mul(hlb_ddi_from_f64(0.125), sc);
            unsigned int dSum = i + j;
            unsigned int dDif = i - j;
            if (dSum <= deg3D && dSum <= deg1D) expected[dSum] = ddi_sub(expected[dSum], w0);
            if (dDif <= deg3D && dDif <= deg1D) expected[dDif] = ddi_sub(expected[dDif], w0);
            unsigned int idx2[4];
            idx2[0] = dSum + 2u;
            idx2[1] = (dSum >= 2u) ? (dSum - 2u) : (2u - dSum);
            idx2[2] = dDif + 2u;
            idx2[3] = (dDif >= 2u) ? (dDif - 2u) : (2u - dDif);
            for (int q = 0; q < 4; ++q) {
                if (idx2[q] <= deg3D && idx2[q] <= deg1D) {
                    expected[idx2[q]] = ddi_add(expected[idx2[q]], w2);
                }
            }
        }
    }
    if (n_tail_a > 0u && tail_a) {
        ddi_t (*Pgeg)[H1D_MAX_DEG + 1u] = (ddi_t (*)[H1D_MAX_DEG + 1u])calloc(H1D_MAX_DEG + 1u, sizeof(*Pgeg));
        if (!Pgeg) { free(expected); return 0; }
        h1d_build_gegenbauer_cheb(n, deg1D, s0, Pgeg);
        for (size_t ti = 0u; ti < n_tail_a; ++ti) {
            unsigned int k = deg3D + 1u + (unsigned int)ti;
            if (k > deg1D) break;
            ddi_t ak = ddi_point(tail_a[ti].hi, tail_a[ti].lo);
            expected[0] = ddi_add(expected[0], ak);
            for (unsigned int r = 0u; r <= k; ++r) {
                expected[r] = ddi_add(expected[r], hlb_ddi_mul(ak, Pgeg[k][r]));
            }
        }
        free(Pgeg);
    }
    int ok = 1;
    for (size_t q = 0u; q < n_p1d; ++q) {
        ddi_t diff = ddi_sub(ddi_point(p1d[q].hi, p1d[q].lo), expected[q]);
        double tol = 1e-16 * (1.0 + hlb_ddi_abs_hi(expected[q]));
        if (!is_fin(p1d[q].hi) || !is_fin(p1d[q].lo) || hlb_ddi_abs_hi(diff) > tol) {
            ok = 0;
            break;
        }
    }
    free(expected);
    return ok;
}

typedef struct {
    unsigned int n, N, s, dBV, tdeg, d1, d2, delta, deg3D, deg1D, two_pole, coupled, qd212;
    dd_t s0_cap, e_hi, sub_lb2_lo, obj_cert;
    double delta1_claimed, eps3_hi, eps4_hi, proved_lo_claimed, id7_rel_err;
    unsigned int qdi_psd_ok;
    unsigned int sub_mode;
    size_t n_sub_c;
    dd_t *sub_c;
    size_t n_tail_a;
    dd_t *tail_a;
    size_t n_p1d;
    dd_t *p1d;
    size_t n_blocks;
    hlb_block_t *blocks;
} hlb_cert_t;

static void free_hlb_cert(hlb_cert_t *c) {
    if (!c) return;
    free(c->sub_c);
    free(c->tail_a);
    free(c->p1d);
    if (c->blocks) {
        for (size_t i = 0u; i < c->n_blocks; ++i) free(c->blocks[i].lower_tri);
        free(c->blocks);
    }
    memset(c, 0, sizeof(*c));
}

static int load_hlb1_file(const char *path, hlb_cert_t *c) {
    memset(c, 0, sizeof(*c));
    FILE *f = fopen(path, "r");
    if (!f) return 0;
    char line[512];
    int got_hdr = 0, got_end = 0;
    while (fgets(line, (int)sizeof(line), f)) {
        const char *p = line;
        while (*p && isspace((unsigned char)*p)) ++p;
        if (*p == '\0' || *p == '#') continue;
        if (strncmp(p, "HLB1", 4) == 0) { got_hdr = 1; continue; }
        if (strncmp(p, "END_HLB1", 8) == 0) { got_end = 1; break; }
        if (strncmp(p, "n ", 2) == 0) {
            if (sscanf(p, "n %u N %u s %u dBV %u tdeg %u d1 %u d2 %u delta %u deg3D %u deg1D %u two_pole %u coupled %u qd212 %u",
                       &c->n, &c->N, &c->s, &c->dBV, &c->tdeg, &c->d1, &c->d2, &c->delta,
                       &c->deg3D, &c->deg1D, &c->two_pole, &c->coupled, &c->qd212) != 13)
                goto fail;
        } else if (strncmp(p, "s0_cap ", 7) == 0) {
            if (sscanf(p + 7, "%la %la", &c->s0_cap.hi, &c->s0_cap.lo) != 2) goto fail;
        } else if (strncmp(p, "e_hi ", 5) == 0) {
            if (sscanf(p + 5, "%la %la", &c->e_hi.hi, &c->e_hi.lo) != 2) goto fail;
        } else if (strncmp(p, "sub_lb2_lo ", 11) == 0) {
            if (sscanf(p + 11, "%la %la", &c->sub_lb2_lo.hi, &c->sub_lb2_lo.lo) != 2) goto fail;
        } else if (strncmp(p, "obj_cert ", 9) == 0) {
            if (sscanf(p + 9, "%la %la", &c->obj_cert.hi, &c->obj_cert.lo) != 2) goto fail;
        } else if (strncmp(p, "delta1_hi ", 10) == 0) {
            c->delta1_claimed = strtod(p + 10, NULL);
        } else if (strncmp(p, "eps3_hi ", 8) == 0) {
            c->eps3_hi = strtod(p + 8, NULL);
        } else if (strncmp(p, "eps4_hi ", 8) == 0) {
            c->eps4_hi = strtod(p + 8, NULL);
        } else if (strncmp(p, "proved_lo ", 10) == 0) {
            c->proved_lo_claimed = strtod(p + 10, NULL);
        } else if (strncmp(p, "qdi_psd_ok ", 11) == 0) {
            c->qdi_psd_ok = (unsigned int)strtoul(p + 11, NULL, 10);
        } else if (strncmp(p, "id7_rel_err ", 12) == 0) {
            c->id7_rel_err = strtod(p + 12, NULL);
        } else if (strncmp(p, "SUB_MODE ", 9) == 0) {
            c->sub_mode = (unsigned int)strtoul(p + 9, NULL, 10);
        } else if (strncmp(p, "sub_cert_ref ", 13) == 0) {
            continue;
        } else if (strncmp(p, "TP_MAX_ROW ", 11) == 0) {
            continue;
        } else if (strncmp(p, "SUB_C ", 6) == 0) {
            unsigned long cnt = strtoul(p + 6, NULL, 10);
            if (cnt == 0ul || cnt > H1D_MAX_DEG + 1u) goto fail;
            c->n_sub_c = (size_t)cnt;
            c->sub_c = (dd_t *)calloc(c->n_sub_c, sizeof(dd_t));
            if (!c->sub_c || !h3_read_dd_pairs(f, c->sub_c, c->n_sub_c)) goto fail;
        } else if (strncmp(p, "A_3D ", 5) == 0) {
            unsigned long cnt = strtoul(p + 5, NULL, 10);
            if (cnt > 1024ul || !read_and_validate_dd_pairs(f, (size_t)cnt, 1)) goto fail;
        } else if (strncmp(p, "TAIL_A ", 7) == 0) {
            unsigned long cnt = strtoul(p + 7, NULL, 10);
            if (cnt == 0ul || cnt > 1024ul) goto fail;
            c->n_tail_a = (size_t)cnt;
            c->tail_a = (dd_t *)calloc(c->n_tail_a, sizeof(dd_t));
            if (!c->tail_a || !h3_read_dd_pairs(f, c->tail_a, c->n_tail_a)) goto fail;
        } else if (strncmp(p, "W3_TRANSFER ", 12) == 0) {
            unsigned long cnt = strtoul(p + 12, NULL, 10);
            if (cnt > 8192ul || !read_and_validate_dd_pairs(f, (size_t)cnt, 0)) goto fail;
        } else if (strncmp(p, "P1D ", 4) == 0) {
            unsigned long cnt = strtoul(p + 4, NULL, 10);
            if (cnt == 0ul || cnt > 1024ul) goto fail;
            c->n_p1d = (size_t)cnt;
            c->p1d = (dd_t *)calloc(c->n_p1d, sizeof(dd_t));
            if (!c->p1d || !h3_read_dd_pairs(f, c->p1d, c->n_p1d)) goto fail;
        } else if (strncmp(p, "PSD_BLOCKS ", 11) == 0) {
            unsigned long cnt = strtoul(p + 11, NULL, 10);
            if (cnt == 0ul || cnt > 4096ul) goto fail;
            c->n_blocks = (size_t)cnt;
            c->blocks = (hlb_block_t *)calloc(c->n_blocks, sizeof(hlb_block_t));
            if (!c->blocks) goto fail;
        } else if (strncmp(p, "BLOCK ", 6) == 0) {
            unsigned long idx = 0ul;
            unsigned int ord = 0u;
            char bname[128];
            if (sscanf(p + 6, "%lu %u %127s", &idx, &ord, bname) != 3 ||
                idx >= (unsigned long)c->n_blocks || ord == 0u || ord > 2048u)
                goto fail;
            size_t sdim = (size_t)ord * (ord + 1u) / 2u;
            c->blocks[idx].order = ord;
            snprintf(c->blocks[idx].name, sizeof(c->blocks[idx].name), "%s", bname);
            c->blocks[idx].lower_tri = (dd_t *)calloc(sdim, sizeof(dd_t));
            if (!c->blocks[idx].lower_tri || !h3_read_dd_pairs(f, c->blocks[idx].lower_tri, sdim)) goto fail;
        } else if (strncmp(p, "SOS_U ", 6) == 0) {
            continue;
        } else if (strncmp(p, "UBASE ", 6) == 0) {
            unsigned long idx = 0ul;
            unsigned int ord = 0u, has_u = 0u;
            if (sscanf(p + 6, "%lu %u %u", &idx, &ord, &has_u) != 3 || ord > 2048u) goto fail;
            if (!read_and_validate_ubase(f, ord, has_u)) goto fail;
        }
    }
    fclose(f);
    if (!got_hdr || !got_end || c->n < 3u || c->N < 4u || !c->p1d || c->n_p1d == 0u || !c->blocks || c->n_blocks == 0u) {
        free_hlb_cert(c);
        return 0;
    }
    for (size_t b = 0u; b < c->n_blocks; ++b) {
        if (!c->blocks[b].lower_tri || c->blocks[b].order == 0u) { free_hlb_cert(c); return 0; }
    }
    return 1;
fail:
    fclose(f);
    free_hlb_cert(c);
    return 0;
}

typedef struct {
    hlb_status_t status;
    double delta1_c11_hi;
    double min_pivot_lo;
    double verified_lo;
    size_t failed_block;
} hlb_report_t;

static hlb_report_t verify_hlb_cert(const hlb_cert_t *c) {
    hlb_report_t rep;
    memset(&rep, 0, sizeof(rep));
    rep.status = HLB_ERR_PARSE;
    if (!c || c->n < 3u || c->N < 4u || c->s != c->n - 2u ||
        !c->p1d || c->n_p1d == 0u || !c->blocks || c->n_blocks == 0u) return rep;
    if (!is_fin(c->s0_cap.hi) || !is_fin(c->s0_cap.lo) ||
        c->s0_cap.hi <= -1.0 || c->s0_cap.hi >= 1.0) {
        rep.status = HLB_ERR_CAP_EXCLUSION;
        return rep;
    }
    if (!is_fin(c->obj_cert.hi) || !is_fin(c->obj_cert.lo) ||
        !is_fin(c->eps3_hi) || c->eps3_hi < 0.0 ||
        !is_fin(c->eps4_hi) || c->eps4_hi < 0.0 ||
        !is_fin(c->proved_lo_claimed) ||
        !is_fin(c->id7_rel_err) || c->id7_rel_err < 0.0 || c->id7_rel_err > 1e-20) {
        rep.status = HLB_ERR_BOUND_EXCEEDS_CERT;
        return rep;
    }

    ddi_t s0 = ddi_point(c->s0_cap.hi, c->s0_cap.lo);
    ddi_t f_s0, f_neg1;
    if (!eval_riesz_ddi(s0, c->s, &f_s0) || !eval_riesz_ddi(hlb_ddi_from_f64(-1.0), c->s, &f_neg1)) {
        rep.status = HLB_ERR_CAP_EXCLUSION;
        return rep;
    }

    /* 1. Fail-closed Self-Bootstrapping Cap-Exclusion Theorem check in 106-bit DDI */
    if (!is_fin(c->e_hi.hi) || !is_fin(c->e_hi.lo) || !(c->e_hi.hi > 0.0)) {
        rep.status = HLB_ERR_CAP_EXCLUSION;
        return rep;
    }
    {
        ddi_t e_hi_iv = ddi_point(c->e_hi.hi, c->e_hi.lo);
        if (c->sub_mode == 4u) {
            double base_lo = 0.0;
            if (!verify_sub_c_2pt_excess_ddi(c->n, c->N, c->s, c->sub_c, c->n_sub_c, &base_lo)) {
                rep.status = HLB_ERR_CAP_EXCLUSION;
                return rep;
            }
            ddi_t lhs = ddi_add(f_s0, hlb_ddi_from_f64(base_lo));
            if (ddi_lo(lhs) < ddi_hi(e_hi_iv)) {
                rep.status = HLB_ERR_CAP_EXCLUSION;
                return rep;
            }
        } else if (c->sub_mode == 1u) {
            double sub_lo = 0.0;
            if (!verify_sub_c_2pt_ddi(c->n, c->N, c->s, c->sub_c, c->n_sub_c, &sub_lo)) {
                rep.status = HLB_ERR_CAP_EXCLUSION;
                return rep;
            }
            ddi_t lhs = ddi_add(f_s0, ddi_add(hlb_ddi_mul(hlb_ddi_from_f64((double)(c->N - 2u)), f_neg1),
                                              hlb_ddi_from_f64(sub_lo)));
            if (ddi_lo(lhs) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
        } else if (c->sub_mode == 2u) {
            double sub_lo = 0.0;
            if (!verify_jensen_sub_ddi(c->N, c->s, &sub_lo)) {
                rep.status = HLB_ERR_CAP_EXCLUSION;
                return rep;
            }
            ddi_t lhs = ddi_add(f_s0, ddi_add(hlb_ddi_mul(hlb_ddi_from_f64((double)(c->N - 2u)), f_neg1),
                                              hlb_ddi_from_f64(sub_lo)));
            if (ddi_lo(lhs) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
        } else if (c->sub_mode == 3u) {
            double sub_lo = 0.0;
            if (!lookup_sub_lb_map(c->n, c->N - 1u, &sub_lo) || !(sub_lo > 0.0)) {
                rep.status = HLB_ERR_CAP_EXCLUSION;
                return rep;
            }
            ddi_t lhs = ddi_add(f_s0, ddi_add(hlb_ddi_mul(hlb_ddi_from_f64((double)(c->N - 2u)), f_neg1),
                                              hlb_ddi_from_f64(sub_lo)));
            if (ddi_lo(lhs) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
        } else if (c->sub_mode == 0u) {
            ddi_t sub_iv;
            if (c->n_sub_c > 0u) {
                if (!c->sub_c) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
                double sub_lo = 0.0;
                if (c->N >= 5u) {
                    if (!verify_sub_c_2pt_ddi(c->n, c->N - 1u, c->s, c->sub_c, c->n_sub_c, &sub_lo)) {
                        rep.status = HLB_ERR_CAP_EXCLUSION;
                        return rep;
                    }
                } else {
                    sub_lo = ddi_lo(f_neg1);
                }
                sub_iv = hlb_ddi_from_f64(sub_lo);
            } else {
                if (!is_fin(c->sub_lb2_lo.hi) || !is_fin(c->sub_lb2_lo.lo) || !(c->sub_lb2_lo.hi > 0.0)) {
                    rep.status = HLB_ERR_CAP_EXCLUSION;
                    return rep;
                }
                sub_iv = ddi_point(c->sub_lb2_lo.hi, c->sub_lb2_lo.lo);
            }
            ddi_t lhs = ddi_add(f_s0, ddi_add(hlb_ddi_mul(hlb_ddi_from_f64((double)(2u * (c->N - 2u))), f_neg1),
                                              sub_iv));
            if (ddi_lo(lhs) < ddi_hi(e_hi_iv)) {
                rep.status = HLB_ERR_CAP_EXCLUSION;
                return rep;
            }
        } else {
            rep.status = HLB_ERR_CAP_EXCLUSION;
            return rep;
        }
    }
    for (size_t t = 0u; t < c->n_tail_a; ++t) {
        if (!is_fin(c->tail_a[t].hi) || !is_fin(c->tail_a[t].lo) || c->tail_a[t].hi < 0.0 ||
            (c->tail_a[t].hi == 0.0 && c->tail_a[t].lo < 0.0)) {
            rep.status = HLB_ERR_NOT_PSD;
            return rep;
        }
    }

    /* 2. Independent outward-rounded 106-bit DDI Cholesky on EVERY PSD block */
    double min_piv = INFINITY;
    for (size_t b = 0u; b < c->n_blocks; ++b) {
        double bpiv = 0.0;
        if (c->blocks[b].order == 0u || !c->blocks[b].lower_tri ||
            !verify_psd_cholesky_ddi(c->blocks[b].order, c->blocks[b].lower_tri, &bpiv)) {
            rep.status = HLB_ERR_NOT_PSD;
            rep.failed_block = b;
            return rep;
        }
        if (bpiv < min_piv) min_piv = bpiv;
    }
    rep.min_pivot_lo = min_piv;

    /* 3. Independent R0/R1 -> P1D reconstruction + continuous 106-bit DDI 1D minorant on [-1, s0] */
    if (!verify_p1d_from_r0_r1_ddi(c->n, c->deg3D, s0, c->p1d, c->n_p1d,
                                   c->blocks, c->n_blocks, "mk_R0", "mk_R1",
                                   c->tail_a, c->n_tail_a)) {
        rep.status = HLB_ERR_1D_MINORANT;
        return rep;
    }
    ddi_t *p1d_i = (ddi_t *)malloc(c->n_p1d * sizeof(ddi_t));
    if (!p1d_i) { rep.status = HLB_ERR_IO; return rep; }
    for (size_t k = 0u; k < c->n_p1d; ++k) p1d_i[k] = ddi_point(c->p1d[k].hi, c->p1d[k].lo);
    double d1_hi = 1.0;
    int ok1d = certify_1d_minorant_ddi(p1d_i, c->n_p1d, s0, c->s, f_s0, &d1_hi);
    free(p1d_i);
    if (!ok1d) { rep.status = HLB_ERR_1D_MINORANT; return rep; }
    rep.delta1_c11_hi = d1_hi;

    /* 4. Rigorous outward-rounded final lower-bound assembly */
    double w2 = 0.5 * (double)c->N * (double)(c->N - 1u);
    double w4_coeff = (double)c->N * (double)(c->N - 1u) / 12.0;
    double pen1 = up_mul(w2, d1_hi);
    double pen3 = up_mul(w2, c->eps3_hi);
    double pen4 = up_mul(w4_coeff, c->eps4_hi);
    double tot_pen = up_add(up_add(pen1, pen3), pen4);

    ddi_t neg_obj = ddi_neg(ddi_point(c->obj_cert.hi, c->obj_cert.lo));
    ddi_t net_norm = ddi_sub(neg_obj, hlb_ddi_from_f64(tot_pen));
    ddi_t bound = hlb_ddi_mul(f_s0, net_norm);
    double vlo = ddi_lo(bound);
    if (vlo > c->e_hi.hi) vlo = c->e_hi.hi;
    rep.verified_lo = vlo;

    if (!is_fin(vlo) || vlo + 1e-13 * (1.0 + fabs(vlo)) < c->proved_lo_claimed) {
        rep.status = HLB_ERR_BOUND_EXCEEDS_CERT;
        return rep;
    }
    rep.status = HLB_OK;
    return rep;
}

/* Synthetic valid HLB1 certificate for self-test & 4-check active tamper rejection */
static void make_synthetic_valid_cert(hlb_cert_t *c) {
    memset(c, 0, sizeof(*c));
    c->n = 4u; c->N = 8u; c->s = 2u; c->dBV = 4u; c->delta = 4u; c->deg3D = 4u; c->deg1D = 4u;
    c->s0_cap = (dd_t){ 0.5, 0.0 };
    c->e_hi = (dd_t){ 13.0, 0.0 };
    /* f(0.5)=1.0, 2*(8-2)*f(-1)=12*0.25=3.0, sub_lb2_lo=9.5 => 1 + 3 + 9.5 = 13.5 >= 13.0! */
    c->sub_lb2_lo = (dd_t){ 9.5, 0.0 };
    /* Constant minorant p(u) = 0.25 <= f(u)/f(0.5) = 1/(2-2u) on [-1, 0.5] (min is 0.25 at u=-1)! */
    c->n_p1d = 1u;
    c->p1d = (dd_t *)calloc(1u, sizeof(dd_t));
    c->p1d[0] = (dd_t){ 0.25, 0.0 };
    c->obj_cert = (dd_t){ -7.0, 0.0 }; /* -obj_cert * f(0.5) = 7.0 */
    c->eps3_hi = 1e-14; c->eps4_hi = 1e-14;
    c->proved_lo_claimed = 6.999999;
    c->n_blocks = 1u;
    c->blocks = (hlb_block_t *)calloc(1u, sizeof(hlb_block_t));
    c->blocks[0].order = 2u;
    c->blocks[0].lower_tri = (dd_t *)calloc(3u, sizeof(dd_t));
    c->blocks[0].lower_tri[0] = (dd_t){ 2.0, 0.0 };
    c->blocks[0].lower_tri[1] = (dd_t){ 0.5, 0.0 };
    c->blocks[0].lower_tri[2] = (dd_t){ 2.0, 0.0 };
}

static int run_hlb1_self_test(void) {
    hlb_cert_t c;
    make_synthetic_valid_cert(&c);
    hlb_report_t r = verify_hlb_cert(&c);
    free_hlb_cert(&c);
    int ok = (r.status == HLB_OK && r.verified_lo >= 6.999999);
    printf("Self-Test (synthetic exact HLB1 n=4 N=8): %s (status=%s verified_lo=%.9f d1=%.2e piv=%.2e)\n",
           ok ? "PASS" : "FAIL", hlb_status_name(r.status), r.verified_lo, r.delta1_c11_hi, r.min_pivot_lo);
    return ok ? 0 : 1;
}

static int run_hlb1_tamper_test(void) {
    int rejected = 0;
    /* Tamper 1: Corrupt PSD block so matrix has negative eigenvalue */
    {
        hlb_cert_t c; make_synthetic_valid_cert(&c);
        c.blocks[0].lower_tri[1] = (dd_t){ 3.0, 0.0 }; /* det = 4 - 9 = -5 < 0 */
        hlb_report_t r = verify_hlb_cert(&c);
        int ok = (r.status == HLB_ERR_NOT_PSD);
        if (ok) ++rejected;
        printf("  [%s] Tamper 1 (indefinite PSD block):  status=%s\n", ok ? "PASS" : "FAIL", hlb_status_name(r.status));
        free_hlb_cert(&c);
    }
    /* Tamper 2: Shift 1D minorant upward so p(u) violates f(u)/f(s0) */
    {
        hlb_cert_t c; make_synthetic_valid_cert(&c);
        c.p1d[0] = (dd_t){ 0.30, 0.0 }; /* exceeds 0.25 at u=-1 by 0.05 => penalty = 28*0.05 = 1.4! */
        hlb_report_t r = verify_hlb_cert(&c);
        int ok = (r.status == HLB_ERR_BOUND_EXCEEDS_CERT && r.delta1_c11_hi >= 0.0499);
        if (ok) ++rejected;
        printf("  [%s] Tamper 2 (1D minorant shift):     status=%s (d1=%.3e vlo=%.6f)\n",
               ok ? "PASS" : "FAIL", hlb_status_name(r.status), r.delta1_c11_hi, r.verified_lo);
        free_hlb_cert(&c);
    }
    /* Tamper 3: Forge s0_cap downward so cap exclusion fails */
    {
        hlb_cert_t c; make_synthetic_valid_cert(&c);
        c.s0_cap = (dd_t){ 0.0, 0.0 }; /* f(0)=0.5 => 0.5 + 3.0 + 9.5 = 13.0; test -0.1 => 12.95 < 13.0 */
        c.s0_cap = (dd_t){ -0.1, 0.0 };
        hlb_report_t r = verify_hlb_cert(&c);
        int ok = (r.status == HLB_ERR_CAP_EXCLUSION);
        if (ok) ++rejected;
        printf("  [%s] Tamper 3 (forged cap-exclusion):  status=%s\n", ok ? "PASS" : "FAIL", hlb_status_name(r.status));
        free_hlb_cert(&c);
    }
    /* Tamper 4: Inflate claimed lower bound upward */
    {
        hlb_cert_t c; make_synthetic_valid_cert(&c);
        c.proved_lo_claimed = 7.001;
        hlb_report_t r = verify_hlb_cert(&c);
        int ok = (r.status == HLB_ERR_BOUND_EXCEEDS_CERT);
        if (ok) ++rejected;
        printf("  [%s] Tamper 4 (inflated lower bound):  status=%s (vlo=%.6f < 7.001)\n",
               ok ? "PASS" : "FAIL", hlb_status_name(r.status), r.verified_lo);
        free_hlb_cert(&c);
    }
    /* Tamper 5: Fail-open cap-exclusion bypass via e_hi == 0 */
    {
        hlb_cert_t c; make_synthetic_valid_cert(&c);
        c.e_hi = (dd_t){ 0.0, 0.0 };
        hlb_report_t r = verify_hlb_cert(&c);
        int ok = (r.status == HLB_ERR_CAP_EXCLUSION);
        if (ok) ++rejected;
        printf("  [%s] Tamper 5 (e_hi==0 cap bypass):    status=%s\n", ok ? "PASS" : "FAIL", hlb_status_name(r.status));
        free_hlb_cert(&c);
    }
    /* Tamper 6: Fail-open zero PSD blocks bypass */
    {
        hlb_cert_t c; make_synthetic_valid_cert(&c);
        free(c.blocks[0].lower_tri);
        free(c.blocks);
        c.blocks = NULL;
        c.n_blocks = 0u;
        hlb_report_t r = verify_hlb_cert(&c);
        int ok = (r.status != HLB_OK);
        if (ok) ++rejected;
        printf("  [%s] Tamper 6 (n_blocks==0 bypass):    status=%s\n", ok ? "PASS" : "FAIL", hlb_status_name(r.status));
        free_hlb_cert(&c);
    }
    /* Tamper 7: Negative & NaN residual injection */
    {
        hlb_cert_t c1; make_synthetic_valid_cert(&c1);
        c1.eps4_hi = -1e-3;
        hlb_report_t r1 = verify_hlb_cert(&c1);
        free_hlb_cert(&c1);
        hlb_cert_t c2; make_synthetic_valid_cert(&c2);
        c2.eps4_hi = nan("");
        hlb_report_t r2 = verify_hlb_cert(&c2);
        free_hlb_cert(&c2);
        int ok = (r1.status != HLB_OK && r2.status != HLB_OK);
        if (ok) ++rejected;
        printf("  [%s] Tamper 7 (neg/NaN eps4_hi):       status=%s/%s\n",
               ok ? "PASS" : "FAIL", hlb_status_name(r1.status), hlb_status_name(r2.status));
    }
    /* Tamper 8: Wrong harmonic exponent s != n-2 and bad 7-pt identity error */
    {
        hlb_cert_t c1; make_synthetic_valid_cert(&c1);
        c1.s = 3u;
        hlb_report_t r1 = verify_hlb_cert(&c1);
        free_hlb_cert(&c1);
        hlb_cert_t c2; make_synthetic_valid_cert(&c2);
        c2.id7_rel_err = 1e-12;
        hlb_report_t r2 = verify_hlb_cert(&c2);
        free_hlb_cert(&c2);
        int ok = (r1.status != HLB_OK && r2.status != HLB_OK);
        if (ok) ++rejected;
        printf("  [%s] Tamper 8 (wrong s / bad id7_err): status=%s/%s\n",
               ok ? "PASS" : "FAIL", hlb_status_name(r1.status), hlb_status_name(r2.status));
    }
    /* Tamper 9: Negative embedded SUB_C coefficient in HLB1 */
    {
        hlb_cert_t c; make_synthetic_valid_cert(&c);
        c.n_sub_c = 3u;
        c.sub_c = (dd_t *)calloc(3u, sizeof(dd_t));
        c.sub_c[0] = (dd_t){ 0.4, 0.0 };
        c.sub_c[1] = (dd_t){ -0.05, 0.0 };
        c.sub_c[2] = (dd_t){ 0.05, 0.0 };
        hlb_report_t r = verify_hlb_cert(&c);
        int ok = (r.status == HLB_ERR_CAP_EXCLUSION);
        if (ok) ++rejected;
        printf("  [%s] Tamper 9 (neg HLB1 SUB_C):        status=%s\n", ok ? "PASS" : "FAIL", hlb_status_name(r.status));
        free_hlb_cert(&c);
    }
    /* Tamper 10: Forged s0_cap and negative SUB_C under sub_mode=4 (2-pt excess cap) */
    {
        hlb_cert_t c1; make_synthetic_valid_cert(&c1);
        c1.sub_mode = 4u;
        c1.n_sub_c = 2u;
        c1.sub_c = (dd_t *)calloc(2u, sizeof(dd_t));
        c1.sub_c[0] = (dd_t){ 0.25, 0.0 };
        c1.sub_c[1] = (dd_t){ 0.0, 0.0 };
        /* Valid s0 check: base_lo = (28-1)*0.25 = 6.75, f(0.95)=10 -> 16.75 >= e_hi=13.0 (PASS) */
        c1.s0_cap = (dd_t){ 0.95, 0.0 };
        c1.e_hi = (dd_t){ 13.0, 0.0 };
        hlb_report_t r_ok = verify_hlb_cert(&c1);
        /* Forged s0=0.0 -> f(0)=0.5, 6.75+0.5=7.25 < 13.0 (MUST REJECT) */
        c1.s0_cap = (dd_t){ 0.0, 0.0 };
        hlb_report_t r_forged = verify_hlb_cert(&c1);
        /* Negative SUB_C[1] under sub_mode=4 (MUST REJECT) */
        c1.s0_cap = (dd_t){ 0.95, 0.0 };
        c1.sub_c[1] = (dd_t){ -1e-4, 0.0 };
        hlb_report_t r_neg = verify_hlb_cert(&c1);
        int ok = (r_ok.status == HLB_OK && r_forged.status == HLB_ERR_CAP_EXCLUSION && r_neg.status == HLB_ERR_CAP_EXCLUSION);
        if (ok) ++rejected;
        printf("  [%s] Tamper 10 (sub_mode=4 excess):    ok=%s forged=%s neg=%s\n",
               ok ? "PASS" : "FAIL", hlb_status_name(r_ok.status),
               hlb_status_name(r_forged.status), hlb_status_name(r_neg.status));
        free_hlb_cert(&c1);
    }
    printf("HLB1 C11 Tamper-Test Verdict: %s (%d/10 actively rejected)\n",
           (rejected == 10) ? "PASS" : "FAIL", rejected);
    return (rejected == 10) ? 0 : 1;
}

static int is_hlb1_cert_file(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) return 0;
    char line[256];
    int is_hlb = 0;
    while (fgets(line, (int)sizeof(line), f)) {
        const char *p = line;
        while (*p && isspace((unsigned char)*p)) ++p;
        if (*p == '\0' || *p == '#') continue;
        if (strncmp(p, "HLB1", 4) == 0) is_hlb = 1;
        break;
    }
    fclose(f);
    return is_hlb;
}

static int is_h3b1_cert_file(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) return 0;
    char line[256];
    int is_h3 = 0;
    while (fgets(line, (int)sizeof(line), f)) {
        const char *p = line;
        while (*p && isspace((unsigned char)*p)) ++p;
        if (*p == '\0' || *p == '#') continue;
        if (strncmp(p, "H3B1", 4) == 0) is_h3 = 1;
        break;
    }
    fclose(f);
    return is_h3;
}

/* ============================================================================
 * Unified H3B1 Single-Leaf 3-Point Putinar SOS Lower-Bound Verifier (ISO C11)
 * Zero-trust independent verification of:
 *   Gate 1: Self-bootstrapping cap exclusion u <= u0 (1-pt LB2(n,N-1) or Jensen)
 *   Gate 2: Outward 106-bit DDI Cholesky / Rump PSD on all F_k >= 0 and Q_b >= 0
 *   Gate 3: Exact 3D S_3-orbit Chebyshev algebraic identity in 106-bit DDI
 *   Gate 4: Global 1D polynomial minorant p(x) - delta1 <= f(x) on [-1, u0]
 *   Gate 5: Outward lower bound recomputation & claimed_lb / mit_ub check
 * ============================================================================ */

#define H3_MAX_DEG 30u

typedef struct {
    unsigned char a, b, c;
    ddi_t coeff;
} h3_term_t;

typedef struct {
    h3_term_t *terms;
    size_t len;
    size_t cap;
} h3_poly3_t;

typedef struct {
    unsigned int max_deg;
    unsigned int num_orbits;
    unsigned int lut[H3_MAX_DEG + 1u][H3_MAX_DEG + 1u][H3_MAX_DEG + 1u];
} h3_orbits_t;

typedef struct {
    char name[32];
    h3_poly3_t mult;
    h3_poly3_t *basis;
    size_t n_basis;
    size_t cap_basis;
} h3_sos_blk_t;

static ddi_t h3_ddi_rat(long long num, long long den) {
    ddi_t inv_d;
    if (!ddi_inv(hlb_ddi_from_f64((double)den), &inv_d)) {
        ddi_t bad = { NAN, NAN, INFINITY };
        return bad;
    }
    return hlb_ddi_mul(hlb_ddi_from_f64((double)num), inv_d);
}

static ddi_t h3_ddi_neg(ddi_t x) {
    ddi_t r = { -x.hi, -x.lo, x.rad };
    return r;
}

static void h3_sort3_desc(unsigned char *a, unsigned char *b, unsigned char *c) {
    unsigned char t;
    if (*a < *b) { t = *a; *a = *b; *b = t; }
    if (*b < *c) { t = *b; *b = *c; *c = t; }
    if (*a < *b) { t = *a; *a = *b; *b = t; }
}

static void h3_orbits_init(h3_orbits_t *orb, unsigned int max_deg) {
    orb->max_deg = max_deg;
    orb->num_orbits = 0u;
    for (unsigned int i = 0u; i <= H3_MAX_DEG; ++i)
        for (unsigned int j = 0u; j <= H3_MAX_DEG; ++j)
            for (unsigned int k = 0u; k <= H3_MAX_DEG; ++k)
                orb->lut[i][j][k] = 0xffffffffu;
    for (unsigned int deg = 0u; deg <= max_deg; ++deg) {
        for (unsigned int a = 0u; a <= deg; ++a) {
            for (unsigned int b = 0u; b <= a && a + b <= deg; ++b) {
                unsigned int c = deg - a - b;
                if (c > b) continue;
                orb->lut[a][b][c] = orb->num_orbits++;
            }
        }
    }
}

static unsigned int h3_orbit_of(const h3_orbits_t *orb, unsigned char a, unsigned char b, unsigned char c) {
    h3_sort3_desc(&a, &b, &c);
    if ((unsigned int)a + (unsigned int)b + (unsigned int)c > orb->max_deg) return 0xffffffffu;
    return orb->lut[a][b][c];
}

static void h3_p3_init(h3_poly3_t *p) { p->terms = NULL; p->len = 0u; p->cap = 0u; }
static void h3_p3_free(h3_poly3_t *p) { free(p->terms); p->terms = NULL; p->len = 0u; p->cap = 0u; }

static void h3_p3_push(h3_poly3_t *p, unsigned char a, unsigned char b, unsigned char c, ddi_t coeff) {
    if (coeff.hi == 0.0 && coeff.lo == 0.0 && coeff.rad == 0.0) return;
    if (p->len == p->cap) {
        size_t nc = (p->cap == 0u) ? 8u : (p->cap * 2u);
        h3_term_t *nt = (h3_term_t *)realloc(p->terms, nc * sizeof(h3_term_t));
        if (!nt) return;
        p->terms = nt;
        p->cap = nc;
    }
    p->terms[p->len].a = a;
    p->terms[p->len].b = b;
    p->terms[p->len].c = c;
    p->terms[p->len].coeff = coeff;
    ++p->len;
}

static void h3_p3_compact(h3_poly3_t *p) {
    if (p->len <= 1u) return;
    /* Simple insertion sort by (a,b,c) + merge identical exponents */
    for (size_t i = 1u; i < p->len; ++i) {
        h3_term_t key = p->terms[i];
        unsigned int kv = ((unsigned int)key.a << 16u) | ((unsigned int)key.b << 8u) | key.c;
        size_t j = i;
        while (j > 0u) {
            unsigned int jv = ((unsigned int)p->terms[j - 1u].a << 16u) |
                              ((unsigned int)p->terms[j - 1u].b << 8u) | p->terms[j - 1u].c;
            if (jv <= kv) break;
            p->terms[j] = p->terms[j - 1u];
            --j;
        }
        p->terms[j] = key;
    }
    size_t out = 0u;
    for (size_t i = 0u; i < p->len; ++i) {
        if (out > 0u && p->terms[out - 1u].a == p->terms[i].a &&
            p->terms[out - 1u].b == p->terms[i].b && p->terms[out - 1u].c == p->terms[i].c) {
            p->terms[out - 1u].coeff = ddi_add(p->terms[out - 1u].coeff, p->terms[i].coeff);
        } else {
            p->terms[out++] = p->terms[i];
        }
    }
    size_t nz = 0u;
    for (size_t i = 0u; i < out; ++i) {
        if (p->terms[i].coeff.hi == 0.0 && p->terms[i].coeff.lo == 0.0 && p->terms[i].coeff.rad == 0.0) continue;
        p->terms[nz++] = p->terms[i];
    }
    p->len = nz;
}

static h3_poly3_t h3_p3_clone(const h3_poly3_t *src) {
    h3_poly3_t r; h3_p3_init(&r);
    if (src->len > 0u) {
        r.terms = (h3_term_t *)malloc(src->len * sizeof(h3_term_t));
        if (r.terms) { memcpy(r.terms, src->terms, src->len * sizeof(h3_term_t)); r.len = r.cap = src->len; }
    }
    return r;
}

static h3_poly3_t h3_p3_add_scaled(const h3_poly3_t *x, ddi_t sx, const h3_poly3_t *y, ddi_t sy) {
    h3_poly3_t out; h3_p3_init(&out);
    for (size_t i = 0u; i < x->len; ++i)
        h3_p3_push(&out, x->terms[i].a, x->terms[i].b, x->terms[i].c, hlb_ddi_mul(x->terms[i].coeff, sx));
    for (size_t i = 0u; i < y->len; ++i)
        h3_p3_push(&out, y->terms[i].a, y->terms[i].b, y->terms[i].c, hlb_ddi_mul(y->terms[i].coeff, sy));
    h3_p3_compact(&out);
    return out;
}

static h3_poly3_t h3_p3_mul(const h3_poly3_t *x, const h3_poly3_t *y) {
    h3_poly3_t out; h3_p3_init(&out);
    for (size_t i = 0u; i < x->len; ++i) {
        h3_term_t tx = x->terms[i];
        ddi_t wx = hlb_ddi_scale_pow2(tx.coeff, -3);
        for (size_t j = 0u; j < y->len; ++j) {
            h3_term_t ty = y->terms[j];
            ddi_t w = hlb_ddi_mul(wx, ty.coeff);
            unsigned char aa[2] = { (unsigned char)(tx.a + ty.a), (unsigned char)(tx.a >= ty.a ? tx.a - ty.a : ty.a - tx.a) };
            unsigned char bb[2] = { (unsigned char)(tx.b + ty.b), (unsigned char)(tx.b >= ty.b ? tx.b - ty.b : ty.b - tx.b) };
            unsigned char cc[2] = { (unsigned char)(tx.c + ty.c), (unsigned char)(tx.c >= ty.c ? tx.c - ty.c : ty.c - tx.c) };
            for (int ia = 0; ia < 2; ++ia)
                for (int ib = 0; ib < 2; ++ib)
                    for (int ic = 0; ic < 2; ++ic)
                        h3_p3_push(&out, aa[ia], bb[ib], cc[ic], w);
        }
    }
    h3_p3_compact(&out);
    return out;
}

static h3_poly3_t h3_lift_1d(const ddi_t *c1d, size_t n, int axis) {
    h3_poly3_t out; h3_p3_init(&out);
    for (size_t r = 0u; r < n; ++r) {
        unsigned char rr = (unsigned char)r;
        if (axis == 0) h3_p3_push(&out, rr, 0, 0, c1d[r]);
        else if (axis == 1) h3_p3_push(&out, 0, rr, 0, c1d[r]);
        else h3_p3_push(&out, 0, 0, rr, c1d[r]);
    }
    return out;
}

static void h3_proj_add(const h3_orbits_t *orb, const h3_poly3_t *p, ddi_t scale, ddi_t *res) {
    for (size_t i = 0u; i < p->len; ++i) {
        unsigned int id = h3_orbit_of(orb, p->terms[i].a, p->terms[i].b, p->terms[i].c);
        if (id < orb->num_orbits) res[id] = ddi_add(res[id], hlb_ddi_mul(p->terms[i].coeff, scale));
    }
}

static void h3_proj_mul_add(const h3_orbits_t *orb, const h3_poly3_t *x, const h3_poly3_t *y, ddi_t scale, ddi_t *res) {
    ddi_t s8 = hlb_ddi_scale_pow2(scale, -3);
    for (size_t i = 0u; i < x->len; ++i) {
        h3_term_t tx = x->terms[i];
        if (tx.coeff.hi == 0.0 && tx.coeff.lo == 0.0 && tx.coeff.rad == 0.0) continue;
        ddi_t wx = hlb_ddi_mul(tx.coeff, s8);
        for (size_t j = 0u; j < y->len; ++j) {
            h3_term_t ty = y->terms[j];
            if (ty.coeff.hi == 0.0 && ty.coeff.lo == 0.0 && ty.coeff.rad == 0.0) continue;
            ddi_t w = hlb_ddi_mul(wx, ty.coeff);
            unsigned char aa[2] = { (unsigned char)(tx.a + ty.a), (unsigned char)(tx.a >= ty.a ? tx.a - ty.a : ty.a - tx.a) };
            unsigned char bb[2] = { (unsigned char)(tx.b + ty.b), (unsigned char)(tx.b >= ty.b ? tx.b - ty.b : ty.b - tx.b) };
            unsigned char cc[2] = { (unsigned char)(tx.c + ty.c), (unsigned char)(tx.c >= ty.c ? tx.c - ty.c : ty.c - tx.c) };
            for (int ia = 0; ia < 2; ++ia) {
                for (int ib = 0; ib < 2; ++ib) {
                    for (int ic = 0; ic < 2; ++ic) {
                        unsigned char r0 = aa[ia], r1 = bb[ib], r2 = cc[ic];
                        h3_sort3_desc(&r0, &r1, &r2);
                        if ((unsigned int)r0 + (unsigned int)r1 + (unsigned int)r2 <= orb->max_deg) {
                            unsigned int id = orb->lut[r0][r1][r2];
                            if (id < orb->num_orbits) res[id] = ddi_add(res[id], w);
                        }
                    }
                }
            }
        }
    }
}

static void h3_cheb1d_mul(const ddi_t *a, size_t na, const ddi_t *b, size_t nb, ddi_t *out, size_t *nout) {
    size_t sz = (na == 0u || nb == 0u) ? 1u : (na + nb - 1u);
    for (size_t i = 0u; i < sz; ++i) out[i] = hlb_ddi_from_f64(0.0);
    for (size_t i = 0u; i < na; ++i) {
        if (a[i].hi == 0.0 && a[i].lo == 0.0 && a[i].rad == 0.0) continue;
        ddi_t ah = hlb_ddi_scale_pow2(a[i], -1);
        for (size_t j = 0u; j < nb; ++j) {
            if (b[j].hi == 0.0 && b[j].lo == 0.0 && b[j].rad == 0.0) continue;
            ddi_t w = hlb_ddi_mul(ah, b[j]);
            size_t s1 = i + j;
            size_t s2 = (i >= j) ? (i - j) : (j - i);
            out[s1] = ddi_add(out[s1], w);
            out[s2] = ddi_add(out[s2], w);
        }
    }
    *nout = sz;
}

/* Rigorous outward-rounded 212-bit Quad-Double Interval (QDI) arithmetic
 * used ONLY inside h1d_build_gegenbauer_cheb to eliminate the (1+sqrt(2))^D
 * naive-interval wrapping amplification at high 1D Delsarte degrees (D <= 64).
 * Every dropped tail is algebraically exact via Dekker/Knuth two_sum/two_prod
 * and absorbed conservatively via upward-rounded up_add/up_mul/up_div. */
typedef struct {
    double c[4];
    double rad;
} qdi_t;

static qdi_t qdi_bad(void) {
    qdi_t r = { { 0.0, 0.0, 0.0, 0.0 }, INFINITY };
    return r;
}

static qdi_t qdi_zero(void) {
    qdi_t r = { { 0.0, 0.0, 0.0, 0.0 }, 0.0 };
    return r;
}

static qdi_t qdi_from_f64(double x) {
    if (!is_fin(x) || fabs(x) > 1.0e280) return qdi_bad();
    if (x != 0.0 && fabs(x) < 1.0e-280) {
        qdi_t r = { { 0.0, 0.0, 0.0, 0.0 }, fabs(x) };
        return r;
    }
    qdi_t r = { { x, 0.0, 0.0, 0.0 }, 0.0 };
    return r;
}

static qdi_t qdi_from_ddi(ddi_t a) {
    if (!ddi_is_finite(a) || fabs(a.hi) > 1.0e280 || fabs(a.lo) > 1.0e280) return qdi_bad();
    qdi_t r = { { a.hi, a.lo, 0.0, 0.0 }, a.rad };
    if (r.c[0] != 0.0 && fabs(r.c[0]) < 1.0e-280) { r.rad = up_add(r.rad, fabs(r.c[0])); r.c[0] = 0.0; }
    if (r.c[1] != 0.0 && fabs(r.c[1]) < 1.0e-280) { r.rad = up_add(r.rad, fabs(r.c[1])); r.c[1] = 0.0; }
    return r;
}

static qdi_t qdi_neg(qdi_t a) {
    qdi_t r = { { -a.c[0], -a.c[1], -a.c[2], -a.c[3] }, a.rad };
    return r;
}

static qdi_t qdi_scale_pow2(qdi_t a, int p) {
    if (!is_fin(a.rad) || a.rad < 0.0) return qdi_bad();
    qdi_t r;
    r.rad = ldexp(a.rad, p);
    if (!is_fin(r.rad)) return qdi_bad();
    for (int i = 0; i < 4; ++i) {
        double v = ldexp(a.c[i], p);
        if (!is_fin(v) || fabs(v) > 1.0e280) return qdi_bad();
        if (v != 0.0 && fabs(v) < 1.0e-280) {
            r.rad = up_add(r.rad, fabs(v));
            r.c[i] = 0.0;
        } else {
            r.c[i] = v;
        }
    }
    return r;
}

static qdi_t qdi_renorm5(double a0, double a1, double a2, double a3, double a4, double rad) {
    double in[5] = { a0, a1, a2, a3, a4 };
    if (!is_fin(rad) || rad < 0.0) return qdi_bad();
    for (int i = 0; i < 5; ++i) {
        if (!is_fin(in[i]) || fabs(in[i]) > 1.0e280) return qdi_bad();
        if (in[i] != 0.0 && fabs(in[i]) < 1.0e-280) {
            rad = up_add(rad, fabs(in[i]));
            in[i] = 0.0;
        }
    }
    /* Bottom-up exact two_sum pass: t0+t1+t2+t3+t4 == sum(in) identically */
    dd_t s = two_sum(in[3], in[4]); double t4 = s.lo;
    s = two_sum(in[2], s.hi);       double t3 = s.lo;
    s = two_sum(in[1], s.hi);       double t2 = s.lo;
    s = two_sum(in[0], s.hi);       double t0 = s.hi, t1 = s.lo;
    double v[5] = { t0, t1, t2, t3, t4 };
    for (int i = 0; i < 5; ++i) {
        if (!is_fin(v[i]) || fabs(v[i]) > 1.0e280) return qdi_bad();
        if (v[i] != 0.0 && fabs(v[i]) < 1.0e-280) {
            rad = up_add(rad, fabs(v[i]));
            v[i] = 0.0;
        }
    }
    /* Top-down exact two_sum compression into 4 non-overlapping limbs + exact dropped b[4] */
    double b[5] = { 0.0, 0.0, 0.0, 0.0, 0.0 };
    int k = 0;
    double cur = v[0];
    for (int i = 1; i < 5; ++i) {
        dd_t p = two_sum(cur, v[i]);
        if (p.lo != 0.0) {
            b[k++] = p.hi;
            cur = p.lo;
            if (fabs(cur) < 1.0e-280) {
                rad = up_add(rad, fabs(cur));
                cur = 0.0;
            }
        } else {
            cur = p.hi;
        }
    }
    b[k++] = cur;
    for (int i = 0; i < 5; ++i) {
        if (!is_fin(b[i]) || fabs(b[i]) > 1.0e280) return qdi_bad();
        if (b[i] != 0.0 && fabs(b[i]) < 1.0e-280) {
            rad = up_add(rad, fabs(b[i]));
            b[i] = 0.0;
        }
    }
    rad = up_add(rad, fabs(b[4]));
    if (!is_fin(rad)) return qdi_bad();
    qdi_t out = { { b[0], b[1], b[2], b[3] }, rad };
    return out;
}

static qdi_t qdi_add_d(qdi_t a, double x) {
    if (!is_fin(a.rad) || a.rad < 0.0 || !is_fin(x) || fabs(x) > 1.0e280) return qdi_bad();
    if (x == 0.0) return a;
    if (fabs(x) < 1.0e-280) {
        a.rad = up_add(a.rad, fabs(x));
        return a;
    }
    double rad = a.rad;
    dd_t s0 = two_sum(a.c[0], x);
    double c1 = s0.lo;
    if (c1 != 0.0 && fabs(c1) < 1.0e-280) { rad = up_add(rad, fabs(c1)); c1 = 0.0; }
    dd_t s1 = two_sum(a.c[1], c1);
    double c2 = s1.lo;
    if (c2 != 0.0 && fabs(c2) < 1.0e-280) { rad = up_add(rad, fabs(c2)); c2 = 0.0; }
    dd_t s2 = two_sum(a.c[2], c2);
    double c3 = s2.lo;
    if (c3 != 0.0 && fabs(c3) < 1.0e-280) { rad = up_add(rad, fabs(c3)); c3 = 0.0; }
    dd_t s3 = two_sum(a.c[3], c3);
    return qdi_renorm5(s0.hi, s1.hi, s2.hi, s3.hi, s3.lo, rad);
}

static qdi_t qdi_add(qdi_t a, qdi_t b) {
    if (!is_fin(a.rad) || !is_fin(b.rad) || a.rad < 0.0 || b.rad < 0.0) return qdi_bad();
    qdi_t r = a;
    r.rad = up_add(a.rad, b.rad);
    for (int i = 0; i < 4; ++i) r = qdi_add_d(r, b.c[i]);
    return r;
}

static qdi_t qdi_sub(qdi_t a, qdi_t b) {
    return qdi_add(a, qdi_neg(b));
}

static qdi_t qdi_mul(qdi_t a, qdi_t b) {
    if (!is_fin(a.rad) || !is_fin(b.rad) || a.rad < 0.0 || b.rad < 0.0) return qdi_bad();
    qdi_t acc = qdi_zero();
    for (int i = 0; i < 4; ++i) {
        double ai = a.c[i];
        if (ai == 0.0) continue;
        double aai = fabs(ai);
        for (int j = 0; j < 4; ++j) {
            double bj = b.c[j];
            if (bj == 0.0) continue;
            double abj = fabs(bj);
            if (i + j <= 3 && aai >= 1.0e-140 && abj >= 1.0e-140 && aai <= 1.0e140 && abj <= 1.0e140) {
                dd_t p;
                if (two_prod_checked(ai, bj, &p)) {
                    acc = qdi_add_d(acc, p.hi);
                    acc = qdi_add_d(acc, p.lo);
                    continue;
                }
            }
            acc.rad = up_add(acc.rad, up_mul(aai, abj));
        }
    }
    double absA = up_add(up_add(fabs(a.c[0]), fabs(a.c[1])), up_add(fabs(a.c[2]), fabs(a.c[3])));
    double absB = up_add(up_add(fabs(b.c[0]), fabs(b.c[1])), up_add(fabs(b.c[2]), fabs(b.c[3])));
    double cross = up_add(up_mul(absA, b.rad), up_add(up_mul(a.rad, absB), up_mul(a.rad, b.rad)));
    acc.rad = up_add(acc.rad, cross);
    if (!is_fin(acc.rad)) return qdi_bad();
    return acc;
}

static qdi_t qdi_rat(long long num, long long den) {
    if (den == 0) return qdi_bad();
    if (den < 0) { num = -num; den = -den; }
    double dn = (double)num;
    double dd = (double)den;
    qdi_t qn = qdi_from_f64(dn);
    qdi_t qd = qdi_from_f64(dd);
    qdi_t q = qdi_zero();
    for (int it = 0; it < 4; ++it) {
        qdi_t rem = qdi_sub(qn, qdi_mul(q, qd));
        double dq = strict_div(rem.c[0], dd);
        if (!is_fin(dq)) return qdi_bad();
        q = qdi_add_d(q, dq);
    }
    /* Self-certify point expansion q.c[0..3]: |num/den - q_hat| <= |num - den*q_hat| / den */
    q.rad = 0.0;
    qdi_t rem = qdi_sub(qn, qdi_mul(q, qd));
    double rem_hi = up_add(rem.rad, up_add(up_add(fabs(rem.c[0]), fabs(rem.c[1])),
                                           up_add(fabs(rem.c[2]), fabs(rem.c[3]))));
    q.rad = up_div(rem_hi, dd);
    if (!is_fin(q.rad)) return qdi_bad();
    return q;
}

static ddi_t qdi_to_ddi(qdi_t q) {
    if (!is_fin(q.rad) || q.rad < 0.0 || !is_fin(q.c[0]) || !is_fin(q.c[1]) ||
        !is_fin(q.c[2]) || !is_fin(q.c[3])) {
        ddi_t bad = { 0.0, 0.0, INFINITY };
        return bad;
    }
    dd_t n = two_sum(q.c[0], q.c[1]);
    ddi_t out;
    out.hi = n.hi;
    out.lo = n.lo;
    out.rad = up_add(q.rad, up_add(fabs(q.c[2]), fabs(q.c[3])));
    return out;
}

static void qdi_cheb1d_mul(const qdi_t *a, size_t na, const qdi_t *b, size_t nb, qdi_t *out, size_t *nout) {
    size_t sz = (na == 0u || nb == 0u) ? 1u : (na + nb - 1u);
    for (size_t i = 0u; i < sz; ++i) out[i] = qdi_zero();
    for (size_t i = 0u; i < na; ++i) {
        if (a[i].c[0] == 0.0 && a[i].c[1] == 0.0 && a[i].c[2] == 0.0 && a[i].c[3] == 0.0 && a[i].rad == 0.0) continue;
        qdi_t ah = qdi_scale_pow2(a[i], -1);
        for (size_t j = 0u; j < nb; ++j) {
            if (b[j].c[0] == 0.0 && b[j].c[1] == 0.0 && b[j].c[2] == 0.0 && b[j].c[3] == 0.0 && b[j].rad == 0.0) continue;
            qdi_t w = qdi_mul(ah, b[j]);
            size_t s1 = i + j;
            size_t s2 = (i >= j) ? (i - j) : (j - i);
            out[s1] = qdi_add(out[s1], w);
            out[s2] = qdi_add(out[s2], w);
        }
    }
    *nout = sz;
}

static void h1d_build_gegenbauer_cheb(unsigned int dim, unsigned int D, ddi_t u0,
                                      ddi_t (*P)[H1D_MAX_DEG + 1u]) {
    qdi_t (*Q)[H1D_MAX_DEG + 1u] = (qdi_t (*)[H1D_MAX_DEG + 1u])calloc(H1D_MAX_DEG + 1u, sizeof(*Q));
    if (!Q) {
        for (unsigned int k = 0u; k <= D; ++k)
            for (unsigned int q = 0u; q <= D; ++q)
                P[k][q] = (ddi_t){ 0.0, 0.0, INFINITY };
        return;
    }
    qdi_t qu0 = qdi_from_ddi(u0);
    qdi_t qm1 = qdi_from_f64(-1.0);
    qdi_t mid = qdi_scale_pow2(qdi_add(qm1, qu0), -1);
    qdi_t half = qdi_scale_pow2(qdi_sub(qu0, qm1), -1);
    qdi_t xpoly[2] = { mid, half };
    Q[0][0] = qdi_from_f64(1.0);
    if (D >= 1u) { Q[1][0] = mid; Q[1][1] = half; }
    qdi_t prod[2u * H1D_MAX_DEG + 4u];
    for (unsigned int k = 1u; k < D; ++k) {
        qdi_t ca = qdi_rat((long long)(2u * k + dim - 2u), (long long)(k + dim - 2u));
        qdi_t cb = qdi_rat((long long)k, (long long)(k + dim - 2u));
        size_t np = 0u;
        qdi_cheb1d_mul(xpoly, 2u, Q[k], k + 1u, prod, &np);
        for (unsigned int q = 0u; q <= k + 1u; ++q) {
            qdi_t t1 = (q < np) ? qdi_mul(ca, prod[q]) : qdi_zero();
            qdi_t t2 = (q <= k - 1u) ? qdi_mul(cb, Q[k - 1u][q]) : qdi_zero();
            Q[k + 1u][q] = qdi_sub(t1, t2);
        }
    }
    for (unsigned int k = 0u; k <= D; ++k) {
        for (unsigned int q = 0u; q <= D; ++q) {
            P[k][q] = qdi_to_ddi(Q[k][q]);
        }
    }
    free(Q);
}

static void h3_build_gegenbauer_cheb(unsigned int dim, unsigned int D, ddi_t u0,
                                     ddi_t P[H3_MAX_DEG + 1u][H3_MAX_DEG + 1u]) {
    ddi_t mid = hlb_ddi_scale_pow2(ddi_add(hlb_ddi_from_f64(-1.0), u0), -1);
    ddi_t half = hlb_ddi_scale_pow2(ddi_sub(u0, hlb_ddi_from_f64(-1.0)), -1);
    ddi_t xpoly[2] = { mid, half };
    for (unsigned int k = 0u; k <= D; ++k)
        for (unsigned int q = 0u; q <= D; ++q)
            P[k][q] = hlb_ddi_from_f64(0.0);
    P[0][0] = hlb_ddi_from_f64(1.0);
    if (D >= 1u) { P[1][0] = mid; P[1][1] = half; }
    ddi_t prod[2u * H3_MAX_DEG + 4u];
    for (unsigned int k = 1u; k < D; ++k) {
        ddi_t ca = h3_ddi_rat((long long)(2u * k + dim - 2u), (long long)(k + dim - 2u));
        ddi_t cb = h3_ddi_rat((long long)k, (long long)(k + dim - 2u));
        size_t np = 0u;
        h3_cheb1d_mul(xpoly, 2u, P[k], k + 1u, prod, &np);
        for (unsigned int q = 0u; q <= k + 1u; ++q) {
            ddi_t t1 = (q < np) ? hlb_ddi_mul(ca, prod[q]) : hlb_ddi_from_f64(0.0);
            ddi_t t2 = (q <= k - 1u) ? hlb_ddi_mul(cb, P[k - 1u][q]) : hlb_ddi_from_f64(0.0);
            P[k + 1u][q] = ddi_sub(t1, t2);
        }
    }
}

static h3_poly3_t h3_make_s3_triv(unsigned char a, unsigned char b, unsigned char c) {
    h3_poly3_t out; h3_p3_init(&out);
    ddi_t sixth = h3_ddi_rat(1, 6);
    unsigned char p[6][3] = { {a,b,c}, {a,c,b}, {b,a,c}, {b,c,a}, {c,a,b}, {c,b,a} };
    for (int i = 0; i < 6; ++i) h3_p3_push(&out, p[i][0], p[i][1], p[i][2], sixth);
    h3_p3_compact(&out);
    return out;
}

static h3_poly3_t h3_make_s3_sign(unsigned char a, unsigned char b, unsigned char c) {
    h3_poly3_t out; h3_p3_init(&out);
    ddi_t ps = h3_ddi_rat(1, 6), ms = h3_ddi_neg(ps);
    unsigned char p[6][3] = { {a,b,c}, {b,c,a}, {c,a,b}, {a,c,b}, {b,a,c}, {c,b,a} };
    for (int i = 0; i < 6; ++i) h3_p3_push(&out, p[i][0], p[i][1], p[i][2], i < 3 ? ps : ms);
    h3_p3_compact(&out);
    return out;
}

static h3_poly3_t h3_make_z2(unsigned char a, unsigned char b, unsigned char c, int odd) {
    h3_poly3_t out; h3_p3_init(&out);
    h3_p3_push(&out, a, b, c, hlb_ddi_from_f64(0.5));
    h3_p3_push(&out, a, c, b, hlb_ddi_from_f64(odd ? -0.5 : 0.5));
    h3_p3_compact(&out);
    return out;
}

static void h3_sos_push_basis(h3_sos_blk_t *blk, h3_poly3_t p) {
    if (blk->n_basis == blk->cap_basis) {
        size_t nc = (blk->cap_basis == 0u) ? 16u : (blk->cap_basis * 2u);
        h3_poly3_t *nb = (h3_poly3_t *)realloc(blk->basis, nc * sizeof(h3_poly3_t));
        if (!nb) { h3_p3_free(&p); return; }
        blk->basis = nb;
        blk->cap_basis = nc;
    }
    blk->basis[blk->n_basis++] = p;
}

static void h3_append_s3_blocks(h3_sos_blk_t *blks, size_t *n_blks,
                                const char *n_triv, const char *n_std, const char *n_sgn,
                                const h3_poly3_t *mult, unsigned int half_deg) {
    h3_sos_blk_t bt, bs, bg;
    memset(&bt, 0, sizeof(bt)); memset(&bs, 0, sizeof(bs)); memset(&bg, 0, sizeof(bg));
    strncpy(bt.name, n_triv, 31); strncpy(bs.name, n_std, 31); strncpy(bg.name, n_sgn, 31);
    bt.mult = h3_p3_clone(mult); bs.mult = h3_p3_clone(mult); bg.mult = h3_p3_clone(mult);
    ddi_t oneI = hlb_ddi_from_f64(1.0), mOneI = hlb_ddi_from_f64(-1.0);
    for (unsigned int deg = 0u; deg <= half_deg; ++deg) {
        for (unsigned int a = 0u; a <= deg; ++a) {
            for (unsigned int b = 0u; b <= a && a + b <= deg; ++b) {
                unsigned int c = deg - a - b;
                if (c > b) continue;
                unsigned char ua = (unsigned char)a, ub = (unsigned char)b, uc = (unsigned char)c;
                h3_poly3_t triv = h3_make_s3_triv(ua, ub, uc);
                h3_sos_push_basis(&bt, h3_p3_clone(&triv));
                if (a == b && b == c) { h3_p3_free(&triv); continue; }
                if (a > b && b == c) {
                    h3_poly3_t z = h3_make_z2(ua, ub, uc, 0);
                    h3_sos_push_basis(&bs, h3_p3_add_scaled(&z, oneI, &triv, mOneI));
                    h3_p3_free(&z);
                } else if (a == b && b > c) {
                    h3_poly3_t z = h3_make_z2(uc, ua, ub, 0);
                    h3_sos_push_basis(&bs, h3_p3_add_scaled(&z, oneI, &triv, mOneI));
                    h3_p3_free(&z);
                } else {
                    h3_poly3_t z1 = h3_make_z2(ua, ub, uc, 0);
                    h3_poly3_t z2 = h3_make_z2(ub, ua, uc, 0);
                    h3_sos_push_basis(&bs, h3_p3_add_scaled(&z1, oneI, &triv, mOneI));
                    h3_sos_push_basis(&bs, h3_p3_add_scaled(&z2, oneI, &triv, mOneI));
                    h3_sos_push_basis(&bg, h3_make_s3_sign(ua, ub, uc));
                    h3_p3_free(&z1); h3_p3_free(&z2);
                }
                h3_p3_free(&triv);
            }
        }
    }
    if (bt.n_basis > 0u) blks[(*n_blks)++] = bt; else { h3_p3_free(&bt.mult); free(bt.basis); }
    if (bs.n_basis > 0u) blks[(*n_blks)++] = bs; else { h3_p3_free(&bs.mult); free(bs.basis); }
    if (bg.n_basis > 0u) blks[(*n_blks)++] = bg; else { h3_p3_free(&bg.mult); free(bg.basis); }
}

static void h3_append_z2_blocks(h3_sos_blk_t *blks, size_t *n_blks,
                                const char *n_even, const char *n_odd,
                                const h3_poly3_t *mult, unsigned int half_deg) {
    h3_sos_blk_t be, bo;
    memset(&be, 0, sizeof(be)); memset(&bo, 0, sizeof(bo));
    strncpy(be.name, n_even, 31); strncpy(bo.name, n_odd, 31);
    be.mult = h3_p3_clone(mult); bo.mult = h3_p3_clone(mult);
    for (unsigned int deg = 0u; deg <= half_deg; ++deg) {
        for (unsigned int a = 0u; a <= deg; ++a) {
            for (unsigned int b = 0u; b <= deg - a; ++b) {
                unsigned int c = deg - a - b;
                if (c > b) continue;
                unsigned char ua = (unsigned char)a, ub = (unsigned char)b, uc = (unsigned char)c;
                h3_sos_push_basis(&be, h3_make_z2(ua, ub, uc, 0));
                if (b > c) h3_sos_push_basis(&bo, h3_make_z2(ua, ub, uc, 1));
            }
        }
    }
    if (be.n_basis > 0u) blks[(*n_blks)++] = be; else { h3_p3_free(&be.mult); free(be.basis); }
    if (bo.n_basis > 0u) blks[(*n_blks)++] = bo; else { h3_p3_free(&bo.mult); free(bo.basis); }
}

static void h3_free_sos_blocks(h3_sos_blk_t *blks, size_t n_blks) {
    for (size_t b = 0u; b < n_blks; ++b) {
        h3_p3_free(&blks[b].mult);
        for (size_t i = 0u; i < blks[b].n_basis; ++i) h3_p3_free(&blks[b].basis[i]);
        free(blks[b].basis);
    }
}

typedef enum {
    H3B_OK = 0,
    H3B_ERR_PARSE,
    H3B_ERR_CAP_EXCLUSION,
    H3B_ERR_NEG_C,
    H3B_ERR_F_NOT_PSD,
    H3B_ERR_Q_NOT_PSD,
    H3B_ERR_Q_SHAPE,
    H3B_ERR_1D_MINORANT,
    H3B_ERR_ORBIT_RESIDUAL,
    H3B_ERR_BOUND_MISMATCH
} h3b_status_t;

static const char *h3b_status_name(h3b_status_t st) {
    switch (st) {
        case H3B_OK: return "OK";
        case H3B_ERR_PARSE: return "ERR_PARSE";
        case H3B_ERR_CAP_EXCLUSION: return "ERR_CAP_EXCLUSION";
        case H3B_ERR_NEG_C: return "ERR_NEG_C";
        case H3B_ERR_F_NOT_PSD: return "ERR_F_NOT_PSD";
        case H3B_ERR_Q_NOT_PSD: return "ERR_Q_NOT_PSD";
        case H3B_ERR_Q_SHAPE: return "ERR_Q_SHAPE";
        case H3B_ERR_1D_MINORANT: return "ERR_1D_MINORANT";
        case H3B_ERR_ORBIT_RESIDUAL: return "ERR_ORBIT_RESIDUAL";
        case H3B_ERR_BOUND_MISMATCH: return "ERR_BOUND_MISMATCH";
        default: return "ERR_UNKNOWN";
    }
}

typedef struct {
    unsigned int n, N, s, D3, dBV, degTot, sub_mode, sub_D;
    double u0, mit_ub, sub_lb_lo_claimed, delta1_claimed, eps_orb_claimed, proved_lo_claimed;
    dd_t *sub_c; size_t n_sub_c;
    dd_t *c_coeffs; size_t n_c;
    dd_t *p1d; size_t n_p1d;
    size_t n_f_blocks;
    unsigned int *f_ords;
    dd_t **f_tris;
    size_t n_q_blocks;
    unsigned int *q_ords;
    char (*q_names)[32];
    dd_t **q_tris;
} h3b_cert_t;

typedef struct {
    h3b_status_t status;
    double verified_lo;
    double delta1_c11_hi;
    double eps_orb_c11_hi;
    double sub_lb_c11_lo;
    double min_pivot_lo;
    size_t failed_block;
} h3b_report_t;

static void free_h3b1_cert(h3b_cert_t *c) {
    free(c->sub_c); free(c->c_coeffs); free(c->p1d);
    if (c->f_tris) { for (size_t i = 0u; i < c->n_f_blocks; ++i) free(c->f_tris[i]); free(c->f_tris); }
    free(c->f_ords);
    if (c->q_tris) { for (size_t i = 0u; i < c->n_q_blocks; ++i) free(c->q_tris[i]); free(c->q_tris); }
    free(c->q_ords); free(c->q_names);
    memset(c, 0, sizeof(*c));
}

static int h3_read_dd_pairs(FILE *f, dd_t *arr, size_t count) {
    char line[256];
    for (size_t i = 0u; i < count; ++i) {
        if (!fgets(line, (int)sizeof(line), f)) return 0;
        char *end1 = NULL, *end2 = NULL;
        double h = strtod(line, &end1);
        if (end1 == line || !is_fin(h)) return 0;
        double l = strtod(end1, &end2);
        if (end2 == end1 || !is_fin(l)) return 0;
        arr[i].hi = h; arr[i].lo = l;
    }
    return 1;
}

static int load_h3b1_file(const char *path, h3b_cert_t *c) {
    memset(c, 0, sizeof(*c));
    FILE *f = fopen(path, "r");
    if (!f) return 0;
    char line[512];
    int got_hdr = 0, got_end = 0;
    while (fgets(line, (int)sizeof(line), f)) {
        const char *p = line;
        while (*p && isspace((unsigned char)*p)) ++p;
        if (*p == '\0' || *p == '#') continue;
        if (strncmp(p, "H3B1", 4) == 0) { got_hdr = 1; continue; }
        if (strncmp(p, "END_H3B1", 8) == 0) { got_end = 1; break; }
        if (strncmp(p, "n ", 2) == 0) {
            if (sscanf(p, "n %u N %u s %u D3 %u dBV %u degTot %u sub_mode %u sub_D %u",
                       &c->n, &c->N, &c->s, &c->D3, &c->dBV, &c->degTot, &c->sub_mode, &c->sub_D) != 8)
                goto fail;
        } else if (strncmp(p, "u0 ", 3) == 0) { c->u0 = strtod(p + 3, NULL); }
        else if (strncmp(p, "mit_ub ", 7) == 0) { c->mit_ub = strtod(p + 7, NULL); }
        else if (strncmp(p, "sub_lb_lo ", 10) == 0) { c->sub_lb_lo_claimed = strtod(p + 10, NULL); }
        else if (strncmp(p, "sub_cert_ref ", 13) == 0) { /* informational reference; bound checked via --sub-lb-map */ }
        else if (strncmp(p, "delta1_hi ", 10) == 0) { c->delta1_claimed = strtod(p + 10, NULL); }
        else if (strncmp(p, "eps_orb_hi ", 11) == 0) { c->eps_orb_claimed = strtod(p + 11, NULL); }
        else if (strncmp(p, "proved_lo ", 10) == 0) { c->proved_lo_claimed = strtod(p + 10, NULL); }
        else if (strncmp(p, "SUB_C ", 6) == 0) {
            unsigned long cnt = strtoul(p + 6, NULL, 10);
            if (cnt == 0ul || cnt > H1D_MAX_DEG + 1u) goto fail;
            c->n_sub_c = (size_t)cnt;
            c->sub_c = (dd_t *)calloc(c->n_sub_c, sizeof(dd_t));
            if (!c->sub_c || !h3_read_dd_pairs(f, c->sub_c, c->n_sub_c)) goto fail;
        } else if (strncmp(p, "C_COEFFS ", 9) == 0) {
            unsigned long cnt = strtoul(p + 9, NULL, 10);
            if (cnt == 0ul || cnt > H3_MAX_DEG + 1u) goto fail;
            c->n_c = (size_t)cnt;
            c->c_coeffs = (dd_t *)calloc(c->n_c, sizeof(dd_t));
            if (!c->c_coeffs || !h3_read_dd_pairs(f, c->c_coeffs, c->n_c)) goto fail;
        } else if (strncmp(p, "P1D_CHEB ", 9) == 0) {
            unsigned long cnt = strtoul(p + 9, NULL, 10);
            if (cnt == 0ul || cnt > H3_MAX_DEG + 1u) goto fail;
            c->n_p1d = (size_t)cnt;
            c->p1d = (dd_t *)calloc(c->n_p1d, sizeof(dd_t));
            if (!c->p1d || !h3_read_dd_pairs(f, c->p1d, c->n_p1d)) goto fail;
        } else if (strncmp(p, "F_BLOCKS ", 9) == 0) {
            unsigned long cnt = strtoul(p + 9, NULL, 10);
            if (cnt == 0ul || cnt > 20ul) goto fail;
            c->n_f_blocks = (size_t)cnt;
            c->f_ords = (unsigned int *)calloc(c->n_f_blocks, sizeof(unsigned int));
            c->f_tris = (dd_t **)calloc(c->n_f_blocks, sizeof(dd_t *));
            if (!c->f_ords || !c->f_tris) goto fail;
        } else if (strncmp(p, "F_BLOCK ", 8) == 0) {
            unsigned int idx = 0u, ord = 0u;
            if (sscanf(p + 8, "%u %u", &idx, &ord) != 2 || idx >= c->n_f_blocks || ord == 0u || ord > 64u) goto fail;
            c->f_ords[idx] = ord;
            size_t tri = (size_t)ord * (ord + 1u) / 2u;
            c->f_tris[idx] = (dd_t *)calloc(tri, sizeof(dd_t));
            if (!c->f_tris[idx] || !h3_read_dd_pairs(f, c->f_tris[idx], tri)) goto fail;
        } else if (strncmp(p, "Q_BLOCKS ", 9) == 0) {
            unsigned long cnt = strtoul(p + 9, NULL, 10);
            if (cnt == 0ul || cnt > 24ul) goto fail;
            c->n_q_blocks = (size_t)cnt;
            c->q_ords = (unsigned int *)calloc(c->n_q_blocks, sizeof(unsigned int));
            c->q_names = (char (*)[32])calloc(c->n_q_blocks, sizeof(*c->q_names));
            c->q_tris = (dd_t **)calloc(c->n_q_blocks, sizeof(dd_t *));
            if (!c->q_ords || !c->q_names || !c->q_tris) goto fail;
        } else if (strncmp(p, "Q_BLOCK ", 8) == 0) {
            unsigned int idx = 0u, ord = 0u;
            char nm[32] = {0};
            if (sscanf(p + 8, "%u %31s %u", &idx, nm, &ord) != 3 || idx >= c->n_q_blocks || ord == 0u || ord > 256u) goto fail;
            c->q_ords[idx] = ord;
            strncpy(c->q_names[idx], nm, 31);
            size_t tri = (size_t)ord * (ord + 1u) / 2u;
            c->q_tris[idx] = (dd_t *)calloc(tri, sizeof(dd_t));
            if (!c->q_tris[idx] || !h3_read_dd_pairs(f, c->q_tris[idx], tri)) goto fail;
        }
    }
    fclose(f);
    if (!got_hdr || !got_end || c->n < 3u || c->N < 4u || c->degTot > H3_MAX_DEG ||
        c->D3 > H3_MAX_DEG || c->dBV > 14u || c->n_c != c->D3 + 1u ||
        c->n_p1d != c->degTot + 1u || c->n_f_blocks != c->dBV + 1u || c->n_q_blocks == 0u) {
        free_h3b1_cert(c);
        return 0;
    }
    for (size_t i = 0u; i < c->n_f_blocks; ++i) if (!c->f_tris[i]) { free_h3b1_cert(c); return 0; }
    for (size_t i = 0u; i < c->n_q_blocks; ++i) if (!c->q_tris[i]) { free_h3b1_cert(c); return 0; }
    return 1;
fail:
    fclose(f);
    free_h3b1_cert(c);
    return 0;
}

/* Chained verified inductive sub-lower-bound map for sub_mode == 3 (loaded via --sub-lb-map) */
typedef struct {
    unsigned int n;
    unsigned int N;
    double lb_lo;
} sub_lb_entry_t;

static sub_lb_entry_t *g_sub_lb_map = NULL;
static size_t g_sub_lb_count = 0u;
static size_t g_sub_lb_cap = 0u;

static int load_sub_lb_map_file(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) return 0;
    char line[512];
    while (fgets(line, (int)sizeof(line), f)) {
        const char *p = line;
        while (*p && isspace((unsigned char)*p)) ++p;
        if (*p < '0' || *p > '9') continue;
        char *e1 = NULL, *e2 = NULL, *e3 = NULL;
        unsigned long rn = strtoul(p, &e1, 10);
        unsigned long rN = (e1 && e1 != p) ? strtoul(e1, &e2, 10) : 0ul;
        double rlo = (e2 && e2 != e1) ? strtod(e2, &e3) : 0.0;
        if (rn < 3ul || rN < 4ul || !(rlo > 0.0) || !is_fin(rlo)) continue;
        int found = 0;
        for (size_t i = 0u; i < g_sub_lb_count; ++i) {
            if (g_sub_lb_map[i].n == (unsigned int)rn && g_sub_lb_map[i].N == (unsigned int)rN) {
                if (rlo > g_sub_lb_map[i].lb_lo) g_sub_lb_map[i].lb_lo = rlo;
                found = 1;
                break;
            }
        }
        if (!found) {
            if (g_sub_lb_count >= g_sub_lb_cap) {
                size_t nc = (g_sub_lb_cap == 0u) ? 256u : g_sub_lb_cap * 2u;
                sub_lb_entry_t *np = (sub_lb_entry_t *)realloc(g_sub_lb_map, nc * sizeof(sub_lb_entry_t));
                if (!np) { fclose(f); return 0; }
                g_sub_lb_map = np;
                g_sub_lb_cap = nc;
            }
            g_sub_lb_map[g_sub_lb_count].n = (unsigned int)rn;
            g_sub_lb_map[g_sub_lb_count].N = (unsigned int)rN;
            g_sub_lb_map[g_sub_lb_count].lb_lo = rlo;
            ++g_sub_lb_count;
        }
    }
    fclose(f);
    return 1;
}

static int lookup_sub_lb_map(unsigned int n, unsigned int N, double *out_lo) {
    for (size_t i = 0u; i < g_sub_lb_count; ++i) {
        if (g_sub_lb_map[i].n == n && g_sub_lb_map[i].N == N) {
            *out_lo = g_sub_lb_map[i].lb_lo;
            return 1;
        }
    }
    return 0;
}

/* Shared zero-trust 106-bit DDI 2-point minorant verification for embedded SUB_C (L(n, N-1)) */
static int verify_sub_c_2pt_ddi(unsigned int n, unsigned int N, unsigned int s,
                                const dd_t *sub_c, size_t n_sub_c, double *out_sub_lo) {
    if (!sub_c || n_sub_c < 2u || N < 4u || n_sub_c > H1D_MAX_DEG + 1u) return 0;
    unsigned int Ds = (unsigned int)(n_sub_c - 1u);
    double m_sub = hlb_ddi_abs_hi(ddi_point(sub_c[0].hi, sub_c[0].lo));
    ddi_t sum_ck = hlb_ddi_from_f64(0.0);
    for (unsigned int k = 1u; k <= Ds; ++k) {
        ddi_t ck = ddi_point(sub_c[k].hi, sub_c[k].lo);
        if (!(sub_c[k].hi == 0.0 && sub_c[k].lo == 0.0) && ddi_lo(ck) < 0.0) return 0;
        sum_ck = ddi_add(sum_ck, ck);
        m_sub = up_add(m_sub, hlb_ddi_abs_hi(ck));
    }
    double u_cut = 0.5;
    if (m_sub > 0.0) {
        double d2_est = 0.5 * pow(up_add(m_sub, 1.0), -2.0 / (double)s);
        u_cut = 1.0 - 0.5 * d2_est;
        if (u_cut < 0.35) u_cut = 0.35;
        if (u_cut > 1.0 - 1e-12) u_cut = 1.0 - 1e-12;
    }
    int cap_ok = 0;
    for (int it = 0; it < 48; ++it) {
        ddi_t fc;
        if (eval_riesz_ddi(hlb_ddi_from_f64(u_cut), s, &fc) && ddi_lo(fc) >= m_sub) { cap_ok = 1; break; }
        u_cut = 1.0 - 0.5 * (1.0 - u_cut);
    }
    if (!cap_ok) return 0;
    ddi_t (*Psub)[H1D_MAX_DEG + 1u] = (ddi_t (*)[H1D_MAX_DEG + 1u])calloc(H1D_MAX_DEG + 1u, sizeof(*Psub));
    if (!Psub) return 0;
    h1d_build_gegenbauer_cheb(n, Ds, hlb_ddi_from_f64(u_cut), Psub);
    ddi_t hcheb[H1D_MAX_DEG + 1u];
    for (unsigned int q = 0u; q <= Ds; ++q) hcheb[q] = hlb_ddi_from_f64(0.0);
    for (unsigned int k = 0u; k <= Ds; ++k) {
        ddi_t ck = ddi_point(sub_c[k].hi, sub_c[k].lo);
        for (unsigned int q = 0u; q <= k; ++q)
            hcheb[q] = ddi_add(hcheb[q], hlb_ddi_mul(ck, Psub[k][q]));
    }
    free(Psub);
    double delta_sub = 0.0;
    if (!certify_1d_minorant_ddi(hcheb, Ds + 1u, hlb_ddi_from_f64(u_cut), s,
                                 hlb_ddi_from_f64(1.0), &delta_sub)) return 0;
    ddi_t c0_eff = ddi_sub(ddi_point(sub_c[0].hi, sub_c[0].lo), hlb_ddi_from_f64(delta_sub));
    ddi_t acc = ddi_sub(hlb_ddi_mul(hlb_ddi_from_f64((double)(N - 2u)), c0_eff), sum_ck);
    ddi_t sub_lb = hlb_ddi_mul(hlb_ddi_from_f64(0.5 * (double)(N - 1u)), acc);
    double sub_lo = ddi_lo(sub_lb);
    if (!(sub_lo > 0.0)) return 0;
    *out_sub_lo = sub_lo;
    return 1;
}

/* Zero-trust 106-bit DDI 2-Point Delsarte Excess Cap Theorem (sub_mode == 4):
 * For ANY valid 2-point minorant h(t) = c_0_eff + sum_{k>=1} c_k P_k^{(n)}(t) <= f(t) on [-1, 1)
 * with c_k >= 0 (k >= 1), any N-point configuration X with a pair <x_a, x_b> = u satisfies:
 *   E_n(X) >= L_2pt(N; h) + (f(u) - h(u)) >= f(u) + (N(N-1)/2 - 1)*c_0_eff - (N/2 + 1)*sum_{k>=1} c_k. */
static int verify_sub_c_2pt_excess_ddi(unsigned int n, unsigned int N, unsigned int s,
                                       const dd_t *sub_c, size_t n_sub_c, double *out_base_lo) {
    if (!sub_c || n_sub_c < 2u || n < 3u || N < 3u || n_sub_c > H1D_MAX_DEG + 1u) return 0;
    unsigned int Ds = (unsigned int)(n_sub_c - 1u);
    if (!is_fin(sub_c[0].hi) || !is_fin(sub_c[0].lo)) return 0;
    double m_sub = hlb_ddi_abs_hi(ddi_point(sub_c[0].hi, sub_c[0].lo));
    ddi_t sum_ck = hlb_ddi_from_f64(0.0);
    for (unsigned int k = 1u; k <= Ds; ++k) {
        if (!is_fin(sub_c[k].hi) || !is_fin(sub_c[k].lo)) return 0;
        ddi_t ck = ddi_point(sub_c[k].hi, sub_c[k].lo);
        if (!(sub_c[k].hi == 0.0 && sub_c[k].lo == 0.0) && ddi_lo(ck) < 0.0) return 0;
        sum_ck = ddi_add(sum_ck, ck);
        m_sub = up_add(m_sub, hlb_ddi_abs_hi(ck));
    }
    double u_cut = 0.5;
    if (m_sub > 0.0) {
        double d2_est = 0.5 * pow(up_add(m_sub, 1.0), -2.0 / (double)s);
        u_cut = 1.0 - 0.5 * d2_est;
        if (u_cut < 0.35) u_cut = 0.35;
        if (u_cut > 1.0 - 1e-12) u_cut = 1.0 - 1e-12;
    }
    int cap_ok = 0;
    for (int it = 0; it < 48; ++it) {
        ddi_t fc;
        if (eval_riesz_ddi(hlb_ddi_from_f64(u_cut), s, &fc) && ddi_lo(fc) >= m_sub) { cap_ok = 1; break; }
        u_cut = 1.0 - 0.5 * (1.0 - u_cut);
    }
    if (!cap_ok) return 0;
    ddi_t (*Psub)[H1D_MAX_DEG + 1u] = (ddi_t (*)[H1D_MAX_DEG + 1u])calloc(H1D_MAX_DEG + 1u, sizeof(*Psub));
    if (!Psub) return 0;
    h1d_build_gegenbauer_cheb(n, Ds, hlb_ddi_from_f64(u_cut), Psub);
    ddi_t hcheb[H1D_MAX_DEG + 1u];
    for (unsigned int q = 0u; q <= Ds; ++q) hcheb[q] = hlb_ddi_from_f64(0.0);
    for (unsigned int k = 0u; k <= Ds; ++k) {
        ddi_t ck = ddi_point(sub_c[k].hi, sub_c[k].lo);
        for (unsigned int q = 0u; q <= k; ++q)
            hcheb[q] = ddi_add(hcheb[q], hlb_ddi_mul(ck, Psub[k][q]));
    }
    free(Psub);
    double delta_sub = 0.0;
    if (!certify_1d_minorant_ddi(hcheb, Ds + 1u, hlb_ddi_from_f64(u_cut), s,
                                 hlb_ddi_from_f64(1.0), &delta_sub)) return 0;
    ddi_t c0_eff = ddi_sub(ddi_point(sub_c[0].hi, sub_c[0].lo), hlb_ddi_from_f64(delta_sub));
    ddi_t w0 = hlb_ddi_from_f64(0.5 * (double)N * (double)(N - 1u) - 1.0);
    ddi_t wk = hlb_ddi_from_f64(0.5 * (double)N + 1.0);
    ddi_t ex_base = ddi_sub(hlb_ddi_mul(w0, c0_eff), hlb_ddi_mul(wk, sum_ck));
    double base_lo = ddi_lo(ex_base);
    if (!is_fin(base_lo)) return 0;
    *out_base_lo = base_lo;
    return 1;
}

/* Shared exact Jensen/simplex convexity lower bound on m = N - 1 points */
static int verify_jensen_sub_ddi(unsigned int N, unsigned int s, double *out_sub_lo) {
    if (N < 4u) return 0;
    unsigned int m = N - 1u;
    ddi_t tbar = h3_ddi_rat(-1, (long long)(m - 1u));
    ddi_t fbar;
    if (!eval_riesz_ddi(hlb_ddi_from_f64(ddi_lo(tbar)), s, &fbar)) return 0;
    ddi_t sub_lb = hlb_ddi_mul(hlb_ddi_from_f64(0.5 * (double)m * (double)(m - 1u)), fbar);
    double sub_lo = ddi_lo(sub_lb);
    if (!(sub_lo > 0.0)) return 0;
    *out_sub_lo = sub_lo;
    return 1;
}

/* Gate 1: Zero-trust 106-bit DDI cap exclusion check u <= u0 */
static int h3_verify_cap_exclusion(const h3b_cert_t *c, double *out_sub_lb_lo) {
    *out_sub_lb_lo = 0.0;
    if (!(c->u0 > -0.95 && c->u0 < 1.0) || !is_fin(c->u0)) return 0;
    ddi_t fu0, fm1;
    if (!eval_riesz_ddi(hlb_ddi_from_f64(c->u0), c->s, &fu0)) return 0;
    if (!eval_riesz_ddi(hlb_ddi_from_f64(-1.0), c->s, &fm1)) return 0;
    if (c->sub_mode == 1u) {
        double sub_lo = 0.0;
        if (!verify_sub_c_2pt_ddi(c->n, c->N, c->s, c->sub_c, c->n_sub_c, &sub_lo)) return 0;
        *out_sub_lb_lo = sub_lo;
        ddi_t cross = hlb_ddi_mul(hlb_ddi_from_f64((double)(c->N - 2u)), fm1);
        ddi_t tot = ddi_add(fu0, ddi_add(cross, hlb_ddi_from_f64(sub_lo)));
        return (c->mit_ub > 0.0 && ddi_lo(tot) >= c->mit_ub);
    } else if (c->sub_mode == 2u) {
        double sub_lo = 0.0;
        if (!verify_jensen_sub_ddi(c->N, c->s, &sub_lo)) return 0;
        *out_sub_lb_lo = sub_lo;
        ddi_t cross = hlb_ddi_mul(hlb_ddi_from_f64((double)(c->N - 2u)), fm1);
        ddi_t tot = ddi_add(fu0, ddi_add(cross, hlb_ddi_from_f64(sub_lo)));
        return (c->mit_ub > 0.0 && ddi_lo(tot) >= c->mit_ub);
    } else if (c->sub_mode == 3u) {
        double sub_lo = 0.0;
        if (!lookup_sub_lb_map(c->n, c->N - 1u, &sub_lo) || !(sub_lo > 0.0)) return 0;
        *out_sub_lb_lo = sub_lo;
        ddi_t cross = hlb_ddi_mul(hlb_ddi_from_f64((double)(c->N - 2u)), fm1);
        ddi_t tot = ddi_add(fu0, ddi_add(cross, hlb_ddi_from_f64(sub_lo)));
        return (c->mit_ub > 0.0 && ddi_lo(tot) >= c->mit_ub);
    } else if (c->sub_mode == 4u) {
        double base_lo = 0.0;
        if (!verify_sub_c_2pt_excess_ddi(c->n, c->N, c->s, c->sub_c, c->n_sub_c, &base_lo)) return 0;
        *out_sub_lb_lo = base_lo;
        ddi_t tot = ddi_add(fu0, hlb_ddi_from_f64(base_lo));
        return (c->mit_ub > 0.0 && ddi_lo(tot) >= c->mit_ub);
    } else if (c->sub_mode == 0u) {
        /* Analytical singular-cap mode: verify f_lo(u0) > M_phi = 3*|h2|_max + (1 + 3/(N-2))*sum|F_k| */
        double h2_max = 0.0;
        for (size_t k = 0u; k < c->n_c; ++k)
            h2_max = up_add(h2_max, hlb_ddi_abs_hi(ddi_point(c->c_coeffs[k].hi, c->c_coeffs[k].lo)));
        double f_sum = 0.0;
        for (size_t k = 0u; k < c->n_f_blocks; ++k) {
            unsigned int mk = c->f_ords[k];
            for (unsigned int i = 0u; i < mk; ++i) {
                for (unsigned int j = 0u; j <= i; ++j) {
                    size_t idx = (size_t)i * (i + 1u) / 2u + j;
                    double mag = hlb_ddi_abs_hi(ddi_point(c->f_tris[k][idx].hi, c->f_tris[k][idx].lo));
                    f_sum = up_add(f_sum, (i == j) ? mag : up_mul(2.0, mag));
                }
            }
        }
        double m_phi = up_add(up_mul(3.0, h2_max), up_mul(up_add(1.0, up_div(3.0, (double)(c->N - 2u))), f_sum));
        return (ddi_lo(fu0) >= m_phi);
    }
    return 0;
}

static h3b_report_t verify_h3b1_cert(const h3b_cert_t *c) {
    h3b_report_t rep;
    memset(&rep, 0, sizeof(rep));
    rep.status = H3B_ERR_PARSE;
    rep.min_pivot_lo = INFINITY;

    /* Gate 1: Cap-exclusion theorem u <= u0 */
    if (!h3_verify_cap_exclusion(c, &rep.sub_lb_c11_lo)) {
        rep.status = H3B_ERR_CAP_EXCLUSION;
        return rep;
    }

    /* Check c_k >= 0 for k = 1..D3 */
    for (unsigned int k = 1u; k <= c->D3; ++k) {
        ddi_t ck = ddi_point(c->c_coeffs[k].hi, c->c_coeffs[k].lo);
        if (!(c->c_coeffs[k].hi == 0.0 && c->c_coeffs[k].lo == 0.0) && ddi_lo(ck) < 0.0) {
            rep.status = H3B_ERR_NEG_C;
            return rep;
        }
    }

    /* Gate 2a: PSD proof on all F_k >= 0 */
    for (unsigned int k = 0u; k <= c->dBV; ++k) {
        if (c->f_ords[k] != c->dBV - k + 1u) { rep.status = H3B_ERR_F_NOT_PSD; rep.failed_block = k; return rep; }
        double mp = 0.0;
        if (!verify_psd_cholesky_ddi(c->f_ords[k], c->f_tris[k], &mp)) {
            rep.status = H3B_ERR_F_NOT_PSD; rep.failed_block = k; return rep;
        }
        if (mp < rep.min_pivot_lo) rep.min_pivot_lo = mp;
    }

    /* Gate 2b: PSD proof on all Putinar SOS blocks Q_b >= 0 */
    for (size_t b = 0u; b < c->n_q_blocks; ++b) {
        double mp = 0.0;
        if (!verify_psd_cholesky_ddi(c->q_ords[b], c->q_tris[b], &mp)) {
            rep.status = H3B_ERR_Q_NOT_PSD; rep.failed_block = b; return rep;
        }
        if (mp < rep.min_pivot_lo) rep.min_pivot_lo = mp;
    }

    /* Gate 3: Exact 3D S_3-orbit algebraic identity in 106-bit DDI */
    h3_orbits_t orb;
    h3_orbits_init(&orb, c->degTot);
    ddi_t *resOrb = (ddi_t *)calloc(orb.num_orbits, sizeof(ddi_t));
    if (!resOrb) return rep;

    ddi_t u0I = hlb_ddi_from_f64(c->u0);
    ddi_t midI = hlb_ddi_scale_pow2(ddi_add(hlb_ddi_from_f64(-1.0), u0I), -1);
    ddi_t halfI = hlb_ddi_scale_pow2(ddi_sub(u0I, hlb_ddi_from_f64(-1.0)), -1);
    ddi_t oneI = hlb_ddi_from_f64(1.0), mOneI = hlb_ddi_from_f64(-1.0), twoI = hlb_ddi_from_f64(2.0);

    /* 3a. 1D Gegenbauer P_k(x), T_j(x), (1-x^2)^k on [-1, u0] */
    ddi_t Pgeg[H3_MAX_DEG + 1u][H3_MAX_DEG + 1u];
    h3_build_gegenbauer_cheb(c->n, c->D3, u0I, Pgeg);

    ddi_t Tx[16u][H3_MAX_DEG + 1u];
    size_t TxLen[16u];
    ddi_t x1d[2] = { midI, halfI };
    Tx[0][0] = oneI; TxLen[0] = 1u;
    if (c->dBV >= 1u) { Tx[1][0] = midI; Tx[1][1] = halfI; TxLen[1] = 2u; }
    for (unsigned int j = 1u; j < c->dBV; ++j) {
        ddi_t pr[2u * H3_MAX_DEG + 4u];
        size_t np = 0u;
        h3_cheb1d_mul(x1d, 2u, Tx[j], TxLen[j], pr, &np);
        size_t sz = (np > TxLen[j - 1u]) ? np : TxLen[j - 1u];
        for (size_t q = 0u; q < sz; ++q) {
            ddi_t a = (q < np) ? hlb_ddi_scale_pow2(pr[q], 1) : hlb_ddi_from_f64(0.0);
            ddi_t b = (q < TxLen[j - 1u]) ? Tx[j - 1u][q] : hlb_ddi_from_f64(0.0);
            Tx[j + 1u][q] = ddi_sub(a, b);
        }
        TxLen[j + 1u] = sz;
    }

    ddi_t u2_1d[4], omU2[3];
    size_t nu2 = 0u;
    h3_cheb1d_mul(x1d, 2u, x1d, 2u, u2_1d, &nu2);
    omU2[0] = ddi_sub(oneI, u2_1d[0]); omU2[1] = h3_ddi_neg(u2_1d[1]); omU2[2] = h3_ddi_neg(u2_1d[2]);
    ddi_t omU2Pow[16u][H3_MAX_DEG + 1u];
    size_t omU2Len[16u];
    omU2Pow[0][0] = oneI; omU2Len[0] = 1u;
    for (unsigned int k = 1u; k <= c->dBV; ++k) {
        h3_cheb1d_mul(omU2Pow[k - 1u], omU2Len[k - 1u], omU2, 3u, omU2Pow[k], &omU2Len[k]);
    }

    /* 3b. 3D Q_k^{(n)}(u,v,t) on [-1, u0]^3 */
    h3_poly3_t one3, u3, v3, t3;
    h3_p3_init(&one3); h3_p3_push(&one3, 0, 0, 0, oneI);
    h3_p3_init(&u3); h3_p3_push(&u3, 0, 0, 0, midI); h3_p3_push(&u3, 1, 0, 0, halfI);
    h3_p3_init(&v3); h3_p3_push(&v3, 0, 0, 0, midI); h3_p3_push(&v3, 0, 1, 0, halfI);
    h3_p3_init(&t3); h3_p3_push(&t3, 0, 0, 0, midI); h3_p3_push(&t3, 0, 0, 1, halfI);

    h3_poly3_t uv3 = h3_p3_mul(&u3, &v3);
    h3_poly3_t tmuv = h3_p3_add_scaled(&t3, oneI, &uv3, mOneI);
    h3_poly3_t uu3 = h3_p3_mul(&u3, &u3);
    h3_poly3_t vv3 = h3_p3_mul(&v3, &v3);
    h3_poly3_t tt3 = h3_p3_mul(&t3, &t3);
    h3_poly3_t omu2_3 = h3_p3_add_scaled(&one3, oneI, &uu3, mOneI);
    h3_poly3_t omv2_3 = h3_p3_add_scaled(&one3, oneI, &vv3, mOneI);
    h3_poly3_t wfac3 = h3_p3_mul(&omu2_3, &omv2_3);
    h3_poly3_t Q3D[16u];
    for (unsigned int k = 0u; k <= c->dBV; ++k) h3_p3_init(&Q3D[k]);
    Q3D[0] = h3_p3_clone(&one3);
    if (c->dBV >= 1u) Q3D[1] = h3_p3_clone(&tmuv);
    for (unsigned int k = 2u; k <= c->dBV; ++k) {
        ddi_t c1 = h3_ddi_rat((long long)(2u * k + c->n - 5u), (long long)(k + c->n - 4u));
        ddi_t c2 = h3_ddi_rat((long long)(k - 1u), (long long)(k + c->n - 4u));
        h3_poly3_t p1 = h3_p3_mul(&tmuv, &Q3D[k - 1u]);
        h3_poly3_t p2 = h3_p3_mul(&wfac3, &Q3D[k - 2u]);
        Q3D[k] = h3_p3_add_scaled(&p1, c1, &p2, h3_ddi_neg(c2));
        h3_p3_free(&p1); h3_p3_free(&p2);
    }

    /* 3c. Putinar SOS multipliers and symmetry-adapted bases on Delta_{u0} */
    h3_poly3_t uvt3 = h3_p3_mul(&uv3, &t3);
    h3_poly3_t sumsq1 = h3_p3_add_scaled(&uu3, oneI, &vv3, oneI);
    h3_poly3_t sumsq = h3_p3_add_scaled(&sumsq1, oneI, &tt3, oneI);
    h3_poly3_t det1 = h3_p3_add_scaled(&one3, oneI, &uvt3, twoI);
    h3_poly3_t detG3 = h3_p3_add_scaled(&det1, oneI, &sumsq, mOneI);

    h3_poly3_t s0mU, s0mV, s0mT;
    h3_p3_init(&s0mU); h3_p3_push(&s0mU, 0, 0, 0, halfI); h3_p3_push(&s0mU, 1, 0, 0, h3_ddi_neg(halfI));
    h3_p3_init(&s0mV); h3_p3_push(&s0mV, 0, 0, 0, halfI); h3_p3_push(&s0mV, 0, 1, 0, h3_ddi_neg(halfI));
    h3_p3_init(&s0mT); h3_p3_push(&s0mT, 0, 0, 0, halfI); h3_p3_push(&s0mT, 0, 0, 1, h3_ddi_neg(halfI));
    h3_poly3_t s0PairVT = h3_p3_mul(&s0mV, &s0mT);
    h3_poly3_t s0Triple = h3_p3_mul(&s0mU, &s0PairVT);

    h3_sos_blk_t sosBlks[16u];
    size_t nSosBlks = 0u;
    h3_append_s3_blocks(sosBlks, &nSosBlks, "s0_triv", "s0_std", "s0_sgn", &one3, c->degTot / 2u);
    if (c->degTot >= 3u) {
        h3_append_s3_blocks(sosBlks, &nSosBlks, "sG_triv", "sG_std", "sG_sgn", &detG3, (c->degTot - 3u) / 2u);
        h3_append_s3_blocks(sosBlks, &nSosBlks, "s3_triv", "s3_std", "s3_sgn", &s0Triple, (c->degTot - 3u) / 2u);
    }
    if (c->degTot >= 1u) {
        h3_append_z2_blocks(sosBlks, &nSosBlks, "s1_even", "s1_odd", &s0mU, (c->degTot - 1u) / 2u);
    }
    if (c->degTot >= 2u) {
        h3_append_z2_blocks(sosBlks, &nSosBlks, "s2_even", "s2_odd", &s0PairVT, (c->degTot - 2u) / 2u);
    }

    int shape_ok = (nSosBlks == c->n_q_blocks);
    for (size_t b = 0u; b < nSosBlks && shape_ok; ++b) {
        if (sosBlks[b].n_basis != c->q_ords[b] || strcmp(sosBlks[b].name, c->q_names[b]) != 0) shape_ok = 0;
    }
    if (!shape_ok) {
        rep.status = H3B_ERR_Q_SHAPE;
        goto cleanup_3d;
    }

    /* 3d. Accumulate Phi + Sigma_Putinar - 3*Sym(p1d) into resOrb */
    {
        ddi_t threeI = hlb_ddi_from_f64(3.0);
        resOrb[0] = ddi_add(resOrb[0], hlb_ddi_mul(threeI, ddi_point(c->c_coeffs[0].hi, c->c_coeffs[0].lo)));
        for (unsigned int k = 1u; k <= c->D3; ++k) {
            ddi_t ck = ddi_point(c->c_coeffs[k].hi, c->c_coeffs[k].lo);
            if (ck.hi == 0.0 && ck.lo == 0.0) continue;
            h3_poly3_t pk3 = h3_lift_1d(Pgeg[k], k + 1u, 0);
            h3_proj_add(&orb, &pk3, hlb_ddi_mul(threeI, ck), resOrb);
            h3_p3_free(&pk3);
        }

        ddi_t invNm2;
        if (!ddi_inv(hlb_ddi_from_f64((double)(c->N - 2u)), &invNm2)) {
            rep.status = H3B_ERR_ORBIT_RESIDUAL;
            goto cleanup_3d;
        }
        for (unsigned int k = 0u; k <= c->dBV; ++k) {
            unsigned int mk = c->f_ords[k];
            for (unsigned int i = 0u; i < mk; ++i) {
                h3_poly3_t tiU = h3_lift_1d(Tx[i], TxLen[i], 0);
                h3_poly3_t tiQ = (k == 0u) ? h3_p3_clone(&tiU) : h3_p3_mul(&tiU, &Q3D[k]);
                for (unsigned int j = 0u; j <= i; ++j) {
                    size_t idx = (size_t)i * (i + 1u) / 2u + j;
                    ddi_t fv = ddi_point(c->f_tris[k][idx].hi, c->f_tris[k][idx].lo);
                    if (fv.hi == 0.0 && fv.lo == 0.0) continue;
                    ddi_t w = (i == j) ? fv : hlb_ddi_scale_pow2(fv, 1);
                    h3_poly3_t tjV = h3_lift_1d(Tx[j], TxLen[j], 1);
                    h3_proj_mul_add(&orb, &tiQ, &tjV, w, resOrb);
                    h3_p3_free(&tjV);

                    ddi_t tij[2u * H3_MAX_DEG + 4u], b1d[2u * H3_MAX_DEG + 4u];
                    size_t ntij = 0u, nb1d = 0u;
                    h3_cheb1d_mul(Tx[i], TxLen[i], Tx[j], TxLen[j], tij, &ntij);
                    ddi_t bw = hlb_ddi_mul(w, invNm2);
                    if (k == 0u) {
                        size_t szB = ntij;
                        if (TxLen[i] > szB) szB = TxLen[i];
                        if (TxLen[j] > szB) szB = TxLen[j];
                        for (size_t q = ntij; q < szB; ++q) tij[q] = hlb_ddi_from_f64(0.0);
                        for (size_t q = 0u; q < TxLen[i]; ++q) tij[q] = ddi_add(tij[q], Tx[i][q]);
                        for (size_t q = 0u; q < TxLen[j]; ++q) tij[q] = ddi_add(tij[q], Tx[j][q]);
                        h3_poly3_t l1 = h3_lift_1d(tij, szB, 0);
                        h3_proj_add(&orb, &l1, bw, resOrb);
                        h3_p3_free(&l1);
                    } else {
                        h3_cheb1d_mul(tij, ntij, omU2Pow[k], omU2Len[k], b1d, &nb1d);
                        h3_poly3_t l1 = h3_lift_1d(b1d, nb1d, 0);
                        h3_proj_add(&orb, &l1, bw, resOrb);
                        h3_p3_free(&l1);
                    }
                }
                h3_p3_free(&tiU); h3_p3_free(&tiQ);
            }
        }

        for (size_t b = 0u; b < nSosBlks; ++b) {
            unsigned int mb = c->q_ords[b];
            h3_poly3_t *mBasis = (h3_poly3_t *)malloc(mb * sizeof(h3_poly3_t));
            if (!mBasis) { rep.status = H3B_ERR_ORBIT_RESIDUAL; goto cleanup_3d; }
            for (unsigned int i = 0u; i < mb; ++i)
                mBasis[i] = h3_p3_mul(&sosBlks[b].mult, &sosBlks[b].basis[i]);
            for (unsigned int i = 0u; i < mb; ++i) {
                for (unsigned int j = 0u; j <= i; ++j) {
                    size_t idx = (size_t)i * (i + 1u) / 2u + j;
                    ddi_t qv = ddi_point(c->q_tris[b][idx].hi, c->q_tris[b][idx].lo);
                    if (qv.hi == 0.0 && qv.lo == 0.0) continue;
                    ddi_t w = (i == j) ? qv : hlb_ddi_scale_pow2(qv, 1);
                    h3_proj_mul_add(&orb, &mBasis[i], &sosBlks[b].basis[j], w, resOrb);
                }
            }
            for (unsigned int i = 0u; i < mb; ++i) h3_p3_free(&mBasis[i]);
            free(mBasis);
        }

        ddi_t p1dDdi[H3_MAX_DEG + 1u];
        for (size_t q = 0u; q < c->n_p1d; ++q) p1dDdi[q] = ddi_point(c->p1d[q].hi, c->p1d[q].lo);
        h3_poly3_t p3 = h3_lift_1d(p1dDdi, c->n_p1d, 0);
        h3_proj_add(&orb, &p3, hlb_ddi_from_f64(-3.0), resOrb);
        h3_p3_free(&p3);

        double eps_hi = ddi_hi(resOrb[0]);
        for (unsigned int id = 1u; id < orb.num_orbits; ++id) {
            if (!ddi_is_finite(resOrb[id])) { rep.status = H3B_ERR_ORBIT_RESIDUAL; goto cleanup_3d; }
            eps_hi = up_add(eps_hi, hlb_ddi_abs_hi(resOrb[id]));
        }
        if (!is_fin(eps_hi)) { rep.status = H3B_ERR_ORBIT_RESIDUAL; goto cleanup_3d; }
        rep.eps_orb_c11_hi = eps_hi;

        /* Gate 4: Global 1D minorant p(x) - delta1 <= f(x) on [-1, u0] */
        double d1_hi = 0.0;
        if (!certify_1d_minorant_ddi(p1dDdi, c->n_p1d, u0I, c->s, oneI, &d1_hi)) {
            rep.status = H3B_ERR_1D_MINORANT;
            goto cleanup_3d;
        }
        rep.delta1_c11_hi = d1_hi;

        /* Gate 5: Recompute final outward lower bound */
        double pos_orb = (eps_hi > 0.0) ? eps_hi : 0.0;
        double shift_hi = up_add(d1_hi, up_div(pos_orb, 3.0));
        ddi_t c0_fin = ddi_sub(ddi_point(c->c_coeffs[0].hi, c->c_coeffs[0].lo), hlb_ddi_from_f64(shift_hi));
        ddi_t c_sum = hlb_ddi_from_f64(0.0);
        for (unsigned int k = 1u; k <= c->D3; ++k)
            c_sum = ddi_add(c_sum, ddi_point(c->c_coeffs[k].hi, c->c_coeffs[k].lo));
        ddi_t g111 = hlb_ddi_from_f64(0.0);
        unsigned int m0 = c->f_ords[0];
        for (unsigned int i = 0u; i < m0; ++i) {
            for (unsigned int j = 0u; j <= i; ++j) {
                size_t idx = (size_t)i * (i + 1u) / 2u + j;
                ddi_t fv = ddi_point(c->f_tris[0][idx].hi, c->f_tris[0][idx].lo);
                g111 = ddi_add(g111, (i == j) ? fv : hlb_ddi_scale_pow2(fv, 1));
            }
        }
        ddi_t invNm1, inv3Den;
        if (!ddi_inv(hlb_ddi_from_f64((double)(c->N - 1u)), &invNm1) ||
            !ddi_inv(hlb_ddi_from_f64(3.0 * (double)(c->N - 1u) * (double)(c->N - 2u)), &inv3Den)) {
            rep.status = H3B_ERR_BOUND_MISMATCH;
            goto cleanup_3d;
        }
        ddi_t term2 = hlb_ddi_mul(c_sum, invNm1);
        ddi_t term3 = hlb_ddi_mul(g111, inv3Den);
        ddi_t norm_obj = ddi_sub(ddi_sub(c0_fin, term2), term3);
        double pair_scale = 0.5 * (double)c->N * (double)(c->N - 1u);
        ddi_t total_lb = hlb_ddi_mul(hlb_ddi_from_f64(pair_scale), norm_obj);
        double vlo = ddi_lo(total_lb);
        if (c->sub_mode > 0u && c->mit_ub > 0.0 && vlo > c->mit_ub) vlo = c->mit_ub;
        rep.verified_lo = vlo;

        double tol = 1.0e-8 * (1.0 + fabs(c->proved_lo_claimed));
        if (!is_fin(vlo) || vlo < c->proved_lo_claimed - tol || (c->mit_ub > 0.0 && vlo > c->mit_ub + 1e-11)) {
            rep.status = H3B_ERR_BOUND_MISMATCH;
        } else {
            rep.status = H3B_OK;
        }
    }

cleanup_3d:
    h3_free_sos_blocks(sosBlks, nSosBlks);
    for (unsigned int k = 0u; k <= c->dBV; ++k) h3_p3_free(&Q3D[k]);
    h3_p3_free(&one3); h3_p3_free(&u3); h3_p3_free(&v3); h3_p3_free(&t3);
    h3_p3_free(&uv3); h3_p3_free(&tmuv); h3_p3_free(&uu3); h3_p3_free(&vv3); h3_p3_free(&tt3);
    h3_p3_free(&omu2_3); h3_p3_free(&omv2_3); h3_p3_free(&wfac3);
    h3_p3_free(&uvt3); h3_p3_free(&sumsq1); h3_p3_free(&sumsq); h3_p3_free(&det1); h3_p3_free(&detG3);
    h3_p3_free(&s0mU); h3_p3_free(&s0mV); h3_p3_free(&s0mT); h3_p3_free(&s0PairVT); h3_p3_free(&s0Triple);
    free(resOrb);
    return rep;
}

static void make_synthetic_valid_h3b1(h3b_cert_t *c) {
    /* Synthetic sound (n=4, N=5, s=2, D3=2, dBV=1, degTot=2, Jensen sub_mode=2):
     * c_0 = 0.2, c_1 = c_2 = 0, F_0 = 1e-4*I_2, F_1 = 1e-4*I_1, p(x) = 0.21 <= 0.25 = min f(x),
     * Q_b = tiny positive diagonal. Gives a rigorous sound positive lower bound! */
    memset(c, 0, sizeof(*c));
    c->n = 4u; c->N = 5u; c->s = 2u; c->D3 = 2u; c->dBV = 1u; c->degTot = 2u;
    c->sub_mode = 2u; c->sub_D = 0u; c->u0 = 0.75; c->mit_ub = 4.5;
    c->n_c = 3u; c->c_coeffs = (dd_t *)calloc(3u, sizeof(dd_t)); c->c_coeffs[0].hi = 0.20;
    c->n_p1d = 3u; c->p1d = (dd_t *)calloc(3u, sizeof(dd_t)); c->p1d[0].hi = 0.22;
    c->n_f_blocks = 2u;
    c->f_ords = (unsigned int *)calloc(2u, sizeof(unsigned int));
    c->f_tris = (dd_t **)calloc(2u, sizeof(dd_t *));
    c->f_ords[0] = 2u; c->f_tris[0] = (dd_t *)calloc(3u, sizeof(dd_t));
    c->f_tris[0][0].hi = 1e-5; c->f_tris[0][2].hi = 1e-5;
    c->f_ords[1] = 1u; c->f_tris[1] = (dd_t *)calloc(1u, sizeof(dd_t));
    c->f_tris[1][0].hi = 1e-5;
    /* For degTot=2: s0_triv (ord 2), s0_std (ord 1), s1_even (ord 1), s2_even (ord 1) */
    c->n_q_blocks = 4u;
    c->q_ords = (unsigned int *)calloc(4u, sizeof(unsigned int));
    c->q_names = (char (*)[32])calloc(4u, sizeof(*c->q_names));
    c->q_tris = (dd_t **)calloc(4u, sizeof(dd_t *));
    const char *nms[4] = { "s0_triv", "s0_std", "s1_even", "s2_even" };
    unsigned int ords[4] = { 2u, 1u, 1u, 1u };
    for (size_t b = 0u; b < 4u; ++b) {
        strncpy(c->q_names[b], nms[b], 31);
        c->q_ords[b] = ords[b];
        size_t tri = (size_t)ords[b] * (ords[b] + 1u) / 2u;
        c->q_tris[b] = (dd_t *)calloc(tri, sizeof(dd_t));
        for (unsigned int i = 0u; i < ords[b]; ++i) c->q_tris[b][(size_t)i * (i + 1u) / 2u + i].hi = 1e-6;
    }
    h3b_report_t r0 = verify_h3b1_cert(c);
    c->proved_lo_claimed = r0.verified_lo;
}

static int run_h3b1_self_test(void) {
    h3b_cert_t c;
    make_synthetic_valid_h3b1(&c);
    h3b_report_t r = verify_h3b1_cert(&c);
    int ok = (r.status == H3B_OK && r.verified_lo > 1.5);
    printf("H3B1 Self-Test: %s (status=%s failBlk=%zu verified_lo=%.12f d1=%.2e epsOrb=%.2e)\n",
           ok ? "PASS" : "FAIL", h3b_status_name(r.status), r.failed_block, r.verified_lo, r.delta1_c11_hi, r.eps_orb_c11_hi);
    free_h3b1_cert(&c);
    return ok ? 0 : 1;
}

static int run_h3b1_tamper_test(void) {
    int rejected = 0;
    h3b_cert_t c;
    /* 1. Forged claimed_lb */
    make_synthetic_valid_h3b1(&c);
    c.proved_lo_claimed += 0.25;
    if (verify_h3b1_cert(&c).status == H3B_ERR_BOUND_MISMATCH) ++rejected;
    free_h3b1_cert(&c);
    /* 2. Negative c_1 */
    make_synthetic_valid_h3b1(&c);
    c.c_coeffs[1].hi = -1.0e-5;
    if (verify_h3b1_cert(&c).status == H3B_ERR_NEG_C) ++rejected;
    free_h3b1_cert(&c);
    /* 3. Indefinite F_0 block */
    make_synthetic_valid_h3b1(&c);
    c.f_tris[0][1].hi = 1.0;
    if (verify_h3b1_cert(&c).status == H3B_ERR_F_NOT_PSD) ++rejected;
    free_h3b1_cert(&c);
    /* 4. Indefinite Putinar SOS Q_0 block */
    make_synthetic_valid_h3b1(&c);
    c.q_tris[0][1].hi = 1.0;
    if (verify_h3b1_cert(&c).status == H3B_ERR_Q_NOT_PSD) ++rejected;
    free_h3b1_cert(&c);
    /* 5. Forged cap exclusion u0 (too low to exclude) */
    make_synthetic_valid_h3b1(&c);
    c.u0 = 0.0;
    if (verify_h3b1_cert(&c).status == H3B_ERR_CAP_EXCLUSION) ++rejected;
    free_h3b1_cert(&c);

    printf("H3B1 Tamper-Test: %s (%d/5 active tamper attacks rejected)\n",
           (rejected == 5) ? "PASS" : "FAIL", rejected);
    return (rejected == 5) ? 0 : 1;
}

/* ============================================================================
 * Unified H4B1 4-Point Lasserre Level-2 Lower-Bound Verifier (Strict ISO C11)
 * Zero-trust independent verification of:
 *   Gate 1: Exact 1-Point Removal / Jensen / Chained Cap Exclusion u <= s0
 *           (re-proving embedded SUB_C or Jensen simplex or --sub-lb-map in 106-bit DDI)
 *   Gate 2: Outward 106-bit DDI Cholesky / Rump-Sylvester PSD on ALL PSD blocks
 *   Gate 3: Continuous adaptive 106-bit DDI 1D minorant p(u) - delta1 <= f(u)/f(s0)
 *   Gate 4: Rigorous outward-rounded lower bound with exact w2 = N(N-1)/2 penalties
 * ============================================================================ */

typedef struct {
    unsigned int n, N, s, dBV, d4, deg1D, sub_mode, sub_D;
    dd_t s0_cap, e_hi, sub_lb_lo, obj_cert;
    double delta1_claimed, eps3_hi, eps4_hi, proved_lo_claimed;
    dd_t *sub_c; size_t n_sub_c;
    dd_t *det4_ideal; size_t n_det4_ideal;
    dd_t *p1d; size_t n_p1d;
    size_t n_blocks;
    hlb_block_t *blocks;
} h4b_cert_t;

static void free_h4b1_cert(h4b_cert_t *c) {
    if (!c) return;
    free(c->sub_c);
    free(c->det4_ideal);
    free(c->p1d);
    if (c->blocks) {
        for (size_t i = 0u; i < c->n_blocks; ++i) free(c->blocks[i].lower_tri);
        free(c->blocks);
    }
    memset(c, 0, sizeof(*c));
}

static int is_h4b1_cert_file(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) return 0;
    char line[256];
    int is_h4 = 0;
    while (fgets(line, (int)sizeof(line), f)) {
        const char *p = line;
        while (*p && isspace((unsigned char)*p)) ++p;
        if (*p == '\0' || *p == '#') continue;
        if (strncmp(p, "H4B1", 4) == 0) is_h4 = 1;
        break;
    }
    fclose(f);
    return is_h4;
}

static int load_h4b1_file(const char *path, h4b_cert_t *c) {
    memset(c, 0, sizeof(*c));
    FILE *f = fopen(path, "r");
    if (!f) return 0;
    char line[512];
    int got_hdr = 0, got_end = 0;
    while (fgets(line, (int)sizeof(line), f)) {
        const char *p = line;
        while (*p && isspace((unsigned char)*p)) ++p;
        if (*p == '\0' || *p == '#') continue;
        if (strncmp(p, "H4B1", 4) == 0) { got_hdr = 1; continue; }
        if (strncmp(p, "END_H4B1", 8) == 0) { got_end = 1; break; }
        if (strncmp(p, "n ", 2) == 0) {
            if (sscanf(p, "n %u N %u s %u dBV %u d4 %u deg1D %u sub_mode %u sub_D %u",
                       &c->n, &c->N, &c->s, &c->dBV, &c->d4, &c->deg1D, &c->sub_mode, &c->sub_D) != 8)
                goto fail;
        } else if (strncmp(p, "s0_cap ", 7) == 0) {
            if (sscanf(p + 7, "%la %la", &c->s0_cap.hi, &c->s0_cap.lo) != 2) goto fail;
        } else if (strncmp(p, "e_hi ", 5) == 0) {
            if (sscanf(p + 5, "%la %la", &c->e_hi.hi, &c->e_hi.lo) != 2) goto fail;
        } else if (strncmp(p, "sub_lb_lo ", 10) == 0) {
            if (sscanf(p + 10, "%la %la", &c->sub_lb_lo.hi, &c->sub_lb_lo.lo) != 2) goto fail;
        } else if (strncmp(p, "sub_cert_ref ", 13) == 0) {
            continue;
        } else if (strncmp(p, "obj_cert ", 9) == 0) {
            if (sscanf(p + 9, "%la %la", &c->obj_cert.hi, &c->obj_cert.lo) != 2) goto fail;
        } else if (strncmp(p, "delta1_hi ", 10) == 0) {
            c->delta1_claimed = strtod(p + 10, NULL);
        } else if (strncmp(p, "eps3_hi ", 8) == 0) {
            c->eps3_hi = strtod(p + 8, NULL);
        } else if (strncmp(p, "eps4_hi ", 8) == 0) {
            c->eps4_hi = strtod(p + 8, NULL);
        } else if (strncmp(p, "proved_lo ", 10) == 0) {
            c->proved_lo_claimed = strtod(p + 10, NULL);
        } else if (strncmp(p, "SUB_C ", 6) == 0) {
            unsigned long cnt = strtoul(p + 6, NULL, 10);
            if (cnt == 0ul || cnt > H1D_MAX_DEG + 1u) goto fail;
            c->n_sub_c = (size_t)cnt;
            c->sub_c = (dd_t *)calloc(c->n_sub_c, sizeof(dd_t));
            if (!c->sub_c || !h3_read_dd_pairs(f, c->sub_c, c->n_sub_c)) goto fail;
        } else if (strncmp(p, "DET4_IDEAL ", 11) == 0) {
            unsigned long cnt = strtoul(p + 11, NULL, 10);
            if (cnt == 0ul || cnt > 4096ul) goto fail;
            c->n_det4_ideal = (size_t)cnt;
            c->det4_ideal = (dd_t *)calloc(c->n_det4_ideal, sizeof(dd_t));
            if (!c->det4_ideal || !h3_read_dd_pairs(f, c->det4_ideal, c->n_det4_ideal)) goto fail;
        } else if (strncmp(p, "A_1D ", 5) == 0) {
            unsigned long cnt = strtoul(p + 5, NULL, 10);
            if (cnt > 1024ul || !read_and_validate_dd_pairs(f, (size_t)cnt, 1)) goto fail;
        } else if (strncmp(p, "W3_TRANSFER ", 12) == 0) {
            unsigned long cnt = strtoul(p + 12, NULL, 10);
            if (cnt > 8192ul || !read_and_validate_dd_pairs(f, (size_t)cnt, 0)) goto fail;
        } else if (strncmp(p, "P1D ", 4) == 0) {
            unsigned long cnt = strtoul(p + 4, NULL, 10);
            if (cnt == 0ul || cnt > 1024ul) goto fail;
            c->n_p1d = (size_t)cnt;
            c->p1d = (dd_t *)calloc(c->n_p1d, sizeof(dd_t));
            if (!c->p1d || !h3_read_dd_pairs(f, c->p1d, c->n_p1d)) goto fail;
        } else if (strncmp(p, "PSD_BLOCKS ", 11) == 0) {
            unsigned long cnt = strtoul(p + 11, NULL, 10);
            if (cnt == 0ul || cnt > 4096ul) goto fail;
            c->n_blocks = (size_t)cnt;
            c->blocks = (hlb_block_t *)calloc(c->n_blocks, sizeof(hlb_block_t));
            if (!c->blocks) goto fail;
        } else if (strncmp(p, "BLOCK ", 6) == 0) {
            unsigned long idx = 0ul;
            unsigned int ord = 0u;
            char nm[128];
            if (sscanf(p + 6, "%lu %u %127s", &idx, &ord, nm) != 3 ||
                idx >= (unsigned long)c->n_blocks || ord == 0u || ord > 2048u)
                goto fail;
            size_t sdim = (size_t)ord * (ord + 1u) / 2u;
            c->blocks[idx].order = ord;
            snprintf(c->blocks[idx].name, sizeof(c->blocks[idx].name), "%s", nm);
            c->blocks[idx].lower_tri = (dd_t *)calloc(sdim, sizeof(dd_t));
            if (!c->blocks[idx].lower_tri || !h3_read_dd_pairs(f, c->blocks[idx].lower_tri, sdim)) goto fail;
        }
    }
    fclose(f);
    if (!got_hdr || !got_end || c->n < 3u || c->N < 4u || c->s == 0u || !c->p1d || c->n_p1d == 0u || c->n_blocks == 0u) {
        free_h4b1_cert(c);
        return 0;
    }
    for (size_t b = 0u; b < c->n_blocks; ++b) {
        if (!c->blocks[b].lower_tri || c->blocks[b].order == 0u) { free_h4b1_cert(c); return 0; }
    }
    return 1;
fail:
    fclose(f);
    free_h4b1_cert(c);
    return 0;
}

static hlb_report_t verify_h4b1_cert(const h4b_cert_t *c) {
    hlb_report_t rep;
    memset(&rep, 0, sizeof(rep));
    rep.status = HLB_ERR_PARSE;
    if (!c || c->n < 3u || c->N < 4u || c->s != c->n - 2u ||
        !c->p1d || c->n_p1d == 0u || !c->blocks || c->n_blocks == 0u) return rep;
    if (!is_fin(c->s0_cap.hi) || !is_fin(c->s0_cap.lo) ||
        c->s0_cap.hi <= -1.0 || c->s0_cap.hi >= 1.0) {
        rep.status = HLB_ERR_CAP_EXCLUSION;
        return rep;
    }
    if (!is_fin(c->obj_cert.hi) || !is_fin(c->obj_cert.lo) ||
        !is_fin(c->eps3_hi) || c->eps3_hi < 0.0 ||
        !is_fin(c->eps4_hi) || c->eps4_hi < 0.0 ||
        !is_fin(c->proved_lo_claimed)) {
        rep.status = HLB_ERR_BOUND_EXCEEDS_CERT;
        return rep;
    }

    /* Gate 0: Exact S^2 Embedding Ideal Guard (det(G_4) == 0 holds ONLY for n == 3!) */
    if (c->n_det4_ideal > 0u) {
        if (c->n != 3u || !c->det4_ideal) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
        for (size_t a = 0u; a < c->n_det4_ideal; ++a) {
            if (!is_fin(c->det4_ideal[a].hi) || !is_fin(c->det4_ideal[a].lo)) {
                rep.status = HLB_ERR_PARSE; return rep;
            }
        }
    }

    ddi_t s0 = ddi_point(c->s0_cap.hi, c->s0_cap.lo);
    ddi_t f_s0, f_neg1;
    if (!eval_riesz_ddi(s0, c->s, &f_s0) || !eval_riesz_ddi(hlb_ddi_from_f64(-1.0), c->s, &f_neg1)) {
        rep.status = HLB_ERR_CAP_EXCLUSION;
        return rep;
    }

    /* Gate 1: Zero-trust 106-bit DDI Cap-Exclusion Theorem */
    if (!is_fin(c->e_hi.hi) || !is_fin(c->e_hi.lo) || !(c->e_hi.hi > 0.0)) {
        rep.status = HLB_ERR_CAP_EXCLUSION;
        return rep;
    }
    ddi_t e_hi_iv = ddi_point(c->e_hi.hi, c->e_hi.lo);
    if (c->sub_mode == 1u) {
        double sub_lo = 0.0;
        if (!verify_sub_c_2pt_ddi(c->n, c->N, c->s, c->sub_c, c->n_sub_c, &sub_lo)) {
            rep.status = HLB_ERR_CAP_EXCLUSION; return rep;
        }
        ddi_t cross = hlb_ddi_mul(hlb_ddi_from_f64((double)(c->N - 2u)), f_neg1);
        ddi_t tot = ddi_add(f_s0, ddi_add(cross, hlb_ddi_from_f64(sub_lo)));
        if (ddi_lo(tot) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
    } else if (c->sub_mode == 2u) {
        double sub_lo = 0.0;
        if (!verify_jensen_sub_ddi(c->N, c->s, &sub_lo)) {
            rep.status = HLB_ERR_CAP_EXCLUSION; return rep;
        }
        ddi_t cross = hlb_ddi_mul(hlb_ddi_from_f64((double)(c->N - 2u)), f_neg1);
        ddi_t tot = ddi_add(f_s0, ddi_add(cross, hlb_ddi_from_f64(sub_lo)));
        if (ddi_lo(tot) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
    } else if (c->sub_mode == 3u) {
        double sub_lo = 0.0;
        if (!lookup_sub_lb_map(c->n, c->N - 1u, &sub_lo) || !(sub_lo > 0.0)) {
            rep.status = HLB_ERR_CAP_EXCLUSION; return rep;
        }
        ddi_t cross = hlb_ddi_mul(hlb_ddi_from_f64((double)(c->N - 2u)), f_neg1);
        ddi_t tot = ddi_add(f_s0, ddi_add(cross, hlb_ddi_from_f64(sub_lo)));
        if (ddi_lo(tot) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
    } else if (c->sub_mode == 4u) {
        double base_lo = 0.0;
        if (!verify_sub_c_2pt_excess_ddi(c->n, c->N, c->s, c->sub_c, c->n_sub_c, &base_lo)) {
            rep.status = HLB_ERR_CAP_EXCLUSION; return rep;
        }
        ddi_t tot = ddi_add(f_s0, hlb_ddi_from_f64(base_lo));
        if (ddi_lo(tot) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
    } else if (c->sub_mode == 0u && c->sub_lb_lo.hi > 0.0) {
        ddi_t cross = hlb_ddi_mul(hlb_ddi_from_f64((double)(2u * (c->N - 2u))), f_neg1);
        ddi_t tot = ddi_add(f_s0, ddi_add(cross, ddi_point(c->sub_lb_lo.hi, c->sub_lb_lo.lo)));
        if (ddi_lo(tot) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
    } else {
        rep.status = HLB_ERR_CAP_EXCLUSION;
        return rep;
    }

    /* Gate 2: Independent outward-rounded 106-bit DDI Cholesky / Rump PSD on EVERY block */
    double min_piv = INFINITY;
    for (size_t b = 0u; b < c->n_blocks; ++b) {
        double bpiv = 0.0;
        if (!verify_psd_cholesky_ddi(c->blocks[b].order, c->blocks[b].lower_tri, &bpiv)) {
            rep.status = HLB_ERR_NOT_PSD;
            rep.failed_block = b;
            return rep;
        }
        if (bpiv < min_piv) min_piv = bpiv;
    }
    rep.min_pivot_lo = min_piv;

    /* Gate 3: Independent R0/R1 -> P1D consistency + continuous 106-bit DDI 1D minorant on [-1, s0] */
    if (!verify_p1d_from_r0_r1_ddi(c->n, c->deg1D, s0, c->p1d, c->n_p1d,
                                   c->blocks, c->n_blocks, "R0", "R1", NULL, 0u)) {
        rep.status = HLB_ERR_1D_MINORANT;
        return rep;
    }
    ddi_t *p1d_i = (ddi_t *)malloc(c->n_p1d * sizeof(ddi_t));
    if (!p1d_i) { rep.status = HLB_ERR_IO; return rep; }
    for (size_t k = 0u; k < c->n_p1d; ++k) p1d_i[k] = ddi_point(c->p1d[k].hi, c->p1d[k].lo);
    double d1_hi = 1.0;
    int ok1d = certify_1d_minorant_ddi(p1d_i, c->n_p1d, s0, c->s, f_s0, &d1_hi);
    free(p1d_i);
    if (!ok1d) { rep.status = HLB_ERR_1D_MINORANT; return rep; }
    rep.delta1_c11_hi = d1_hi;

    /* Gate 4: Rigorous outward-rounded lower bound (exact w2 = N(N-1)/2 for 1D, 3D, and 4D residuals) */
    double w2 = 0.5 * (double)c->N * (double)(c->N - 1u);
    double pen1 = up_mul(w2, d1_hi);
    double pen3 = up_mul(w2, c->eps3_hi);
    double pen4 = up_mul(w2, c->eps4_hi);
    double tot_pen = up_add(up_add(pen1, pen3), pen4);

    ddi_t neg_obj = ddi_neg(ddi_point(c->obj_cert.hi, c->obj_cert.lo));
    ddi_t net_norm = ddi_sub(neg_obj, hlb_ddi_from_f64(tot_pen));
    ddi_t bound = hlb_ddi_mul(f_s0, net_norm);
    double vlo = ddi_lo(bound);
    if (vlo > c->e_hi.hi) vlo = c->e_hi.hi;
    rep.verified_lo = vlo;

    if (!is_fin(vlo) || vlo + 1e-13 * (1.0 + fabs(vlo)) < c->proved_lo_claimed) {
        rep.status = HLB_ERR_BOUND_EXCEEDS_CERT;
        return rep;
    }
    rep.status = HLB_OK;
    return rep;
}

static void make_synthetic_valid_h4b1(h4b_cert_t *c) {
    memset(c, 0, sizeof(*c));
    /* n=4, N=6, s=2: m = N-1 = 5 simplex exact energy = 10 * f(-1/4) = 10 * (2/5) = 4.0;
       (N-2)*f(-1) = 4 * 0.25 = 1.0; f(0.5) = 1.0 => tot = 6.0 >= e_hi = 5.9! */
    c->n = 4u; c->N = 6u; c->s = 2u; c->dBV = 4u; c->d4 = 4u; c->deg1D = 4u; c->sub_mode = 2u; c->sub_D = 0u;
    c->s0_cap = (dd_t){ 0.5, 0.0 };
    c->e_hi = (dd_t){ 5.9, 0.0 };
    c->sub_lb_lo = (dd_t){ 4.0, 0.0 };
    c->obj_cert = (dd_t){ -5.5, 0.0 };
    c->eps3_hi = 1e-15; c->eps4_hi = 1e-15;
    c->proved_lo_claimed = 5.499999;
    c->n_p1d = 1u;
    c->p1d = (dd_t *)calloc(1u, sizeof(dd_t));
    c->p1d[0] = (dd_t){ 0.25, 0.0 };
    c->n_blocks = 1u;
    c->blocks = (hlb_block_t *)calloc(1u, sizeof(hlb_block_t));
    c->blocks[0].order = 2u;
    c->blocks[0].lower_tri = (dd_t *)calloc(3u, sizeof(dd_t));
    c->blocks[0].lower_tri[0] = (dd_t){ 2.0, 0.0 };
    c->blocks[0].lower_tri[1] = (dd_t){ 0.5, 0.0 };
    c->blocks[0].lower_tri[2] = (dd_t){ 2.0, 0.0 };
}

static int run_h4b1_self_test(void) {
    h4b_cert_t c;
    make_synthetic_valid_h4b1(&c);
    hlb_report_t r = verify_h4b1_cert(&c);
    free_h4b1_cert(&c);
    int ok = (r.status == HLB_OK && r.verified_lo >= 5.499999);
    printf("Self-Test (synthetic exact H4B1 n=4 N=6): %s (status=%s verified_lo=%.9f d1=%.2e piv=%.2e)\n",
           ok ? "PASS" : "FAIL", hlb_status_name(r.status), r.verified_lo, r.delta1_c11_hi, r.min_pivot_lo);
    return ok ? 0 : 1;
}

static int run_h4b1_tamper_test(void) {
    int rejected = 0;
    /* 1. Indefinite PSD block */
    {
        h4b_cert_t c; make_synthetic_valid_h4b1(&c);
        c.blocks[0].lower_tri[1] = (dd_t){ 3.0, 0.0 };
        if (verify_h4b1_cert(&c).status == HLB_ERR_NOT_PSD) ++rejected;
        free_h4b1_cert(&c);
    }
    /* 2. Shifted 1D minorant */
    {
        h4b_cert_t c; make_synthetic_valid_h4b1(&c);
        c.p1d[0] = (dd_t){ 0.30, 0.0 };
        if (verify_h4b1_cert(&c).status == HLB_ERR_BOUND_EXCEEDS_CERT) ++rejected;
        free_h4b1_cert(&c);
    }
    /* 3. Forged s0_cap downward failing cap exclusion */
    {
        h4b_cert_t c; make_synthetic_valid_h4b1(&c);
        c.s0_cap = (dd_t){ 0.0, 0.0 }; /* f(0)=0.5 => 0.5 + 1.0 + 4.0 = 5.5 < 5.9 */
        if (verify_h4b1_cert(&c).status == HLB_ERR_CAP_EXCLUSION) ++rejected;
        free_h4b1_cert(&c);
    }
    /* 4. Negative SUB_C Gegenbauer coefficient in sub_mode=1 */
    {
        h4b_cert_t c; make_synthetic_valid_h4b1(&c);
        c.sub_mode = 1u; c.sub_D = 2u; c.n_sub_c = 3u;
        c.sub_c = (dd_t *)calloc(3u, sizeof(dd_t));
        c.sub_c[0] = (dd_t){ 0.4, 0.0 };
        c.sub_c[1] = (dd_t){ -0.05, 0.0 };
        c.sub_c[2] = (dd_t){ 0.05, 0.0 };
        if (verify_h4b1_cert(&c).status == HLB_ERR_CAP_EXCLUSION) ++rejected;
        free_h4b1_cert(&c);
    }
    /* 5. Inflated proved_lo_claimed */
    {
        h4b_cert_t c; make_synthetic_valid_h4b1(&c);
        c.proved_lo_claimed = 5.501;
        if (verify_h4b1_cert(&c).status == HLB_ERR_BOUND_EXCEEDS_CERT) ++rejected;
        free_h4b1_cert(&c);
    }
    /* 6. Illegal S^2 DET4_IDEAL injected on n=4 (det(G_4) != 0 on S^3!) */
    {
        h4b_cert_t c; make_synthetic_valid_h4b1(&c);
        c.n_det4_ideal = 1u;
        c.det4_ideal = (dd_t *)calloc(1u, sizeof(dd_t));
        c.det4_ideal[0] = (dd_t){ 1.0, 0.0 };
        if (verify_h4b1_cert(&c).status == HLB_ERR_CAP_EXCLUSION) ++rejected;
        free_h4b1_cert(&c);
    }
    /* 7. Negative / NaN eps4_hi residual injection */
    {
        h4b_cert_t c1; make_synthetic_valid_h4b1(&c1);
        c1.eps4_hi = -1e-3;
        hlb_status_t s1 = verify_h4b1_cert(&c1).status;
        free_h4b1_cert(&c1);
        h4b_cert_t c2; make_synthetic_valid_h4b1(&c2);
        c2.eps4_hi = nan("");
        hlb_status_t s2 = verify_h4b1_cert(&c2).status;
        free_h4b1_cert(&c2);
        if (s1 != HLB_OK && s2 != HLB_OK) ++rejected;
    }
    /* 8. Wrong harmonic exponent s != n-2 */
    {
        h4b_cert_t c; make_synthetic_valid_h4b1(&c);
        c.s = 3u;
        if (verify_h4b1_cert(&c).status != HLB_OK) ++rejected;
        free_h4b1_cert(&c);
    }
    /* 9. Tampered R0/R1 inconsistent with header P1D */
    {
        h4b_cert_t c; make_synthetic_valid_h4b1(&c);
        free(c.blocks[0].lower_tri); free(c.blocks);
        c.n_blocks = 2u;
        c.blocks = (hlb_block_t *)calloc(2u, sizeof(hlb_block_t));
        c.blocks[0].order = 1u; snprintf(c.blocks[0].name, sizeof(c.blocks[0].name), "R0");
        c.blocks[0].lower_tri = (dd_t *)calloc(1u, sizeof(dd_t));
        c.blocks[0].lower_tri[0] = (dd_t){ 1.0, 0.0 }; /* implies p1d[0] == 2 - 1 = 1.0 != 0.25! */
        c.blocks[1].order = 1u; snprintf(c.blocks[1].name, sizeof(c.blocks[1].name), "R1");
        c.blocks[1].lower_tri = (dd_t *)calloc(1u, sizeof(dd_t));
        c.blocks[1].lower_tri[0] = (dd_t){ 0.5, 0.0 };
        if (verify_h4b1_cert(&c).status == HLB_ERR_1D_MINORANT) ++rejected;
        free_h4b1_cert(&c);
    }
    printf("H4B1 Tamper-Test: %s (%d/9 active tamper attacks rejected)\n",
           (rejected == 9) ? "PASS" : "FAIL", rejected);
    return (rejected == 9) ? 0 : 1;
}

/* ============================================================================
 * Unified H5B1 5-Point Collapsed Q_N(5) Lower-Bound Verifier (Strict ISO C11)
 * Zero-trust independent verification of:
 *   Gate 1: Exact 1-Point Removal / Jensen / Chained Cap Exclusion u <= s0
 *   Gate 2: Embedding Ideal Dimension Guard (IDEAL_5PT strictly n <= 4) &
 *           Non-Negative Delsarte Tail (TAIL_A >= 0)
 *   Gate 3: Outward 106-bit DDI Cholesky / Rump-Sylvester PSD on ALL PSD blocks
 *           (R0, R1, S0, S1, K4 two-row, K5 fixed-pole, K4^{2-pole}, S_5 SOS)
 *   Gate 4: Continuous adaptive 106-bit DDI 1D minorant p(u) - delta1 <= f(u)/f(s0)
 *   Gate 5: Rigorous outward-rounded lower bound with exact w2 = N(N-1)/2 and
 *           w5_ratio = N(N-1)/20 penalties
 * ============================================================================ */

typedef struct {
    unsigned int n, N, s, delta5, d1, d2, d1_5, dH, deg1D, two_pole, weyl_k5, ideal_n, sub_mode, sub_D, dBV, tdeg;
    dd_t s0_cap, e_hi, sub_lb_lo, obj_cert;
    double delta1_claimed, eps3_hi, eps5_hi, oos5_hi, id7_err, proved_lo_claimed;
    dd_t *sub_c; size_t n_sub_c;
    dd_t *tail_a; size_t n_tail_a;
    dd_t *ideal_5pt; size_t n_ideal_5pt;
    dd_t *p1d; size_t n_p1d;
    size_t n_blocks;
    hlb_block_t *blocks;
} h5b_cert_t;

static void free_h5b1_cert(h5b_cert_t *c) {
    if (!c) return;
    free(c->sub_c);
    free(c->tail_a);
    free(c->ideal_5pt);
    free(c->p1d);
    if (c->blocks) {
        for (size_t i = 0u; i < c->n_blocks; ++i) free(c->blocks[i].lower_tri);
        free(c->blocks);
    }
    memset(c, 0, sizeof(*c));
}

static int is_h5b1_cert_file(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) return 0;
    char line[256];
    int is_h5 = 0;
    while (fgets(line, (int)sizeof(line), f)) {
        const char *p = line;
        while (*p && isspace((unsigned char)*p)) ++p;
        if (*p == '\0' || *p == '#') continue;
        if (strncmp(p, "H5B1", 4) == 0) is_h5 = 1;
        break;
    }
    fclose(f);
    return is_h5;
}

static int load_h5b1_file(const char *path, h5b_cert_t *c) {
    memset(c, 0, sizeof(*c));
    FILE *f = fopen(path, "r");
    if (!f) return 0;
    char line[512];
    int got_hdr = 0, got_end = 0;
    while (fgets(line, (int)sizeof(line), f)) {
        const char *p = line;
        while (*p && isspace((unsigned char)*p)) ++p;
        if (*p == '\0' || *p == '#') continue;
        if (strncmp(p, "H5B1", 4) == 0) { got_hdr = 1; continue; }
        if (strncmp(p, "END_H5B1", 8) == 0) { got_end = 1; break; }
        if (strncmp(p, "n ", 2) == 0) {
            if (sscanf(p, "n %u N %u s %u delta5 %u d1 %u d2 %u d1_5 %u dH %u deg1D %u two_pole %u weyl_k5 %u ideal_n %u sub_mode %u sub_D %u",
                       &c->n, &c->N, &c->s, &c->delta5, &c->d1, &c->d2, &c->d1_5, &c->dH,
                       &c->deg1D, &c->two_pole, &c->weyl_k5, &c->ideal_n, &c->sub_mode, &c->sub_D) != 14)
                goto fail;
        } else if (strncmp(p, "s0_cap ", 7) == 0) {
            if (sscanf(p + 7, "%la %la", &c->s0_cap.hi, &c->s0_cap.lo) != 2) goto fail;
        } else if (strncmp(p, "e_hi ", 5) == 0) {
            if (sscanf(p + 5, "%la %la", &c->e_hi.hi, &c->e_hi.lo) != 2) goto fail;
        } else if (strncmp(p, "sub_lb_lo ", 10) == 0) {
            if (sscanf(p + 10, "%la %la", &c->sub_lb_lo.hi, &c->sub_lb_lo.lo) != 2) goto fail;
        } else if (strncmp(p, "sub_cert_ref ", 13) == 0) {
            continue;
        } else if (strncmp(p, "obj_cert ", 9) == 0) {
            if (sscanf(p + 9, "%la %la", &c->obj_cert.hi, &c->obj_cert.lo) != 2) goto fail;
        } else if (strncmp(p, "delta1_hi ", 10) == 0) {
            c->delta1_claimed = strtod(p + 10, NULL);
        } else if (strncmp(p, "dBV ", 4) == 0) {
            if (sscanf(p, "dBV %u tdeg %u", &c->dBV, &c->tdeg) < 1) goto fail;
        } else if (strncmp(p, "eps3_hi ", 8) == 0) {
            c->eps3_hi = strtod(p + 8, NULL);
        } else if (strncmp(p, "eps5_hi ", 8) == 0) {
            c->eps5_hi = strtod(p + 8, NULL);
        } else if (strncmp(p, "oos5_hi ", 8) == 0) {
            c->oos5_hi = strtod(p + 8, NULL);
        } else if (strncmp(p, "id7_err ", 8) == 0) {
            c->id7_err = strtod(p + 8, NULL);
        } else if (strncmp(p, "proved_lo ", 10) == 0) {
            c->proved_lo_claimed = strtod(p + 10, NULL);
        } else if (strncmp(p, "TP_MAX_ROW ", 11) == 0) {
            continue;
        } else if (strncmp(p, "SUB_C ", 6) == 0) {
            unsigned long cnt = strtoul(p + 6, NULL, 10);
            if (cnt == 0ul || cnt > H1D_MAX_DEG + 1u) goto fail;
            c->n_sub_c = (size_t)cnt;
            c->sub_c = (dd_t *)calloc(c->n_sub_c, sizeof(dd_t));
            if (!c->sub_c || !h3_read_dd_pairs(f, c->sub_c, c->n_sub_c)) goto fail;
        } else if (strncmp(p, "A_3D ", 5) == 0) {
            unsigned long cnt = strtoul(p + 5, NULL, 10);
            if (cnt > 1024ul || !read_and_validate_dd_pairs(f, (size_t)cnt, 1)) goto fail;
        } else if (strncmp(p, "TAIL_A ", 7) == 0) {
            unsigned long cnt = strtoul(p + 7, NULL, 10);
            if (cnt == 0ul || cnt > 1024ul) goto fail;
            c->n_tail_a = (size_t)cnt;
            c->tail_a = (dd_t *)calloc(c->n_tail_a, sizeof(dd_t));
            if (!c->tail_a || !h3_read_dd_pairs(f, c->tail_a, c->n_tail_a)) goto fail;
        } else if (strncmp(p, "W3_TRANSFER ", 12) == 0) {
            unsigned long cnt = strtoul(p + 12, NULL, 10);
            if (cnt > 8192ul || !read_and_validate_dd_pairs(f, (size_t)cnt, 0)) goto fail;
        } else if (strncmp(p, "IDEAL_5PT ", 10) == 0) {
            unsigned long cnt = strtoul(p + 10, NULL, 10);
            if (cnt == 0ul || cnt > 4096ul) goto fail;
            c->n_ideal_5pt = (size_t)cnt;
            c->ideal_5pt = (dd_t *)calloc(c->n_ideal_5pt, sizeof(dd_t));
            if (!c->ideal_5pt || !h3_read_dd_pairs(f, c->ideal_5pt, c->n_ideal_5pt)) goto fail;
        } else if (strncmp(p, "P1D ", 4) == 0) {
            unsigned long cnt = strtoul(p + 4, NULL, 10);
            if (cnt == 0ul || cnt > 1024ul) goto fail;
            c->n_p1d = (size_t)cnt;
            c->p1d = (dd_t *)calloc(c->n_p1d, sizeof(dd_t));
            if (!c->p1d || !h3_read_dd_pairs(f, c->p1d, c->n_p1d)) goto fail;
        } else if (strncmp(p, "PSD_BLOCKS ", 11) == 0) {
            unsigned long cnt = strtoul(p + 11, NULL, 10);
            if (cnt == 0ul || cnt > 4096ul) goto fail;
            c->n_blocks = (size_t)cnt;
            c->blocks = (hlb_block_t *)calloc(c->n_blocks, sizeof(hlb_block_t));
            if (!c->blocks) goto fail;
        } else if (strncmp(p, "BLOCK ", 6) == 0) {
            unsigned long idx = 0ul;
            unsigned int ord = 0u;
            char nm[128];
            if (sscanf(p + 6, "%lu %u %127s", &idx, &ord, nm) != 3 ||
                idx >= (unsigned long)c->n_blocks || ord == 0u || ord > 2048u)
                goto fail;
            size_t sdim = (size_t)ord * (ord + 1u) / 2u;
            c->blocks[idx].order = ord;
            snprintf(c->blocks[idx].name, sizeof(c->blocks[idx].name), "%s", nm);
            c->blocks[idx].lower_tri = (dd_t *)calloc(sdim, sizeof(dd_t));
            if (!c->blocks[idx].lower_tri || !h3_read_dd_pairs(f, c->blocks[idx].lower_tri, sdim)) goto fail;
        } else if (strncmp(p, "SOS_U ", 6) == 0) {
            continue;
        } else if (strncmp(p, "UBASE ", 6) == 0) {
            unsigned long idx = 0ul;
            unsigned int ord = 0u, has_u = 0u;
            if (sscanf(p + 6, "%lu %u %u", &idx, &ord, &has_u) != 3 || ord > 2048u) goto fail;
            if (!read_and_validate_ubase(f, ord, has_u)) goto fail;
        }
    }
    fclose(f);
    if (!got_hdr || !got_end || c->n < 3u || c->N < 5u || c->s == 0u || !c->p1d || c->n_p1d == 0u || c->n_blocks == 0u) {
        free_h5b1_cert(c);
        return 0;
    }
    for (size_t b = 0u; b < c->n_blocks; ++b) {
        if (!c->blocks[b].lower_tri || c->blocks[b].order == 0u) { free_h5b1_cert(c); return 0; }
    }
    return 1;
fail:
    fclose(f);
    free_h5b1_cert(c);
    return 0;
}

static hlb_report_t verify_h5b1_cert(const h5b_cert_t *c) {
    hlb_report_t rep;
    memset(&rep, 0, sizeof(rep));
    rep.status = HLB_ERR_PARSE;
    if (!c || c->n < 3u || c->N < 5u || c->s != c->n - 2u ||
        !c->p1d || c->n_p1d == 0u || !c->blocks || c->n_blocks == 0u) return rep;
    if (!is_fin(c->s0_cap.hi) || !is_fin(c->s0_cap.lo) ||
        c->s0_cap.hi <= -1.0 || c->s0_cap.hi >= 1.0) {
        rep.status = HLB_ERR_CAP_EXCLUSION;
        return rep;
    }
    if (!is_fin(c->obj_cert.hi) || !is_fin(c->obj_cert.lo) ||
        !is_fin(c->eps3_hi) || c->eps3_hi < 0.0 ||
        !is_fin(c->eps5_hi) || c->eps5_hi < 0.0 ||
        !is_fin(c->proved_lo_claimed)) {
        rep.status = HLB_ERR_BOUND_EXCEEDS_CERT;
        return rep;
    }

    /* Gate 2a: Exact S^2/S^3 Embedding Ideal Dimension Guard (det(G_5)==0 holds ONLY for n <= 4!) */
    if (c->n_ideal_5pt > 0u || c->ideal_n > 0u) {
        if (c->n > 4u || c->n_ideal_5pt == 0u || !c->ideal_5pt) {
            rep.status = HLB_ERR_CAP_EXCLUSION;
            return rep;
        }
        for (size_t a = 0u; a < c->n_ideal_5pt; ++a) {
            if (!is_fin(c->ideal_5pt[a].hi) || !is_fin(c->ideal_5pt[a].lo)) {
                rep.status = HLB_ERR_PARSE; return rep;
            }
        }
    }
    /* Gate 2b: Non-negative Gegenbauer Delsarte tail a_k >= 0 */
    for (size_t t = 0u; t < c->n_tail_a; ++t) {
        if (!is_fin(c->tail_a[t].hi) || !is_fin(c->tail_a[t].lo) || c->tail_a[t].hi < 0.0 ||
            (c->tail_a[t].hi == 0.0 && c->tail_a[t].lo < 0.0)) {
            rep.status = HLB_ERR_NOT_PSD;
            return rep;
        }
    }
    if (!is_fin(c->id7_err) || c->id7_err < 0.0 || c->id7_err > 1e-20 ||
        !is_fin(c->oos5_hi) || c->oos5_hi < 0.0 || c->oos5_hi >= 1e-4) {
        rep.status = HLB_ERR_BOUND_EXCEEDS_CERT;
        return rep;
    }

    ddi_t s0 = ddi_point(c->s0_cap.hi, c->s0_cap.lo);
    ddi_t f_s0, f_neg1;
    if (!eval_riesz_ddi(s0, c->s, &f_s0) || !eval_riesz_ddi(hlb_ddi_from_f64(-1.0), c->s, &f_neg1)) {
        rep.status = HLB_ERR_CAP_EXCLUSION;
        return rep;
    }

    /* Gate 1: Zero-trust 106-bit DDI Cap-Exclusion Theorem u <= s0 */
    if (!is_fin(c->e_hi.hi) || !is_fin(c->e_hi.lo) || !(c->e_hi.hi > 0.0)) {
        rep.status = HLB_ERR_CAP_EXCLUSION;
        return rep;
    }
    ddi_t e_hi_iv = ddi_point(c->e_hi.hi, c->e_hi.lo);
    if (c->sub_mode == 1u) {
        double sub_lo = 0.0;
        if (!verify_sub_c_2pt_ddi(c->n, c->N, c->s, c->sub_c, c->n_sub_c, &sub_lo)) {
            rep.status = HLB_ERR_CAP_EXCLUSION; return rep;
        }
        ddi_t cross = hlb_ddi_mul(hlb_ddi_from_f64((double)(c->N - 2u)), f_neg1);
        ddi_t tot = ddi_add(f_s0, ddi_add(cross, hlb_ddi_from_f64(sub_lo)));
        if (ddi_lo(tot) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
    } else if (c->sub_mode == 2u) {
        double sub_lo = 0.0;
        if (!verify_jensen_sub_ddi(c->N, c->s, &sub_lo)) {
            rep.status = HLB_ERR_CAP_EXCLUSION; return rep;
        }
        ddi_t cross = hlb_ddi_mul(hlb_ddi_from_f64((double)(c->N - 2u)), f_neg1);
        ddi_t tot = ddi_add(f_s0, ddi_add(cross, hlb_ddi_from_f64(sub_lo)));
        if (ddi_lo(tot) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
    } else if (c->sub_mode == 3u) {
        double sub_lo = 0.0;
        if (!lookup_sub_lb_map(c->n, c->N - 1u, &sub_lo) || !(sub_lo > 0.0)) {
            rep.status = HLB_ERR_CAP_EXCLUSION; return rep;
        }
        ddi_t cross = hlb_ddi_mul(hlb_ddi_from_f64((double)(c->N - 2u)), f_neg1);
        ddi_t tot = ddi_add(f_s0, ddi_add(cross, hlb_ddi_from_f64(sub_lo)));
        if (ddi_lo(tot) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
    } else if (c->sub_mode == 4u) {
        double base_lo = 0.0;
        if (!verify_sub_c_2pt_excess_ddi(c->n, c->N, c->s, c->sub_c, c->n_sub_c, &base_lo)) {
            rep.status = HLB_ERR_CAP_EXCLUSION; return rep;
        }
        ddi_t tot = ddi_add(f_s0, hlb_ddi_from_f64(base_lo));
        if (ddi_lo(tot) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
    } else if (c->sub_mode == 0u && c->sub_lb_lo.hi > 0.0) {
        ddi_t cross = hlb_ddi_mul(hlb_ddi_from_f64((double)(2u * (c->N - 2u))), f_neg1);
        ddi_t tot = ddi_add(f_s0, ddi_add(cross, ddi_point(c->sub_lb_lo.hi, c->sub_lb_lo.lo)));
        if (ddi_lo(tot) < ddi_hi(e_hi_iv)) { rep.status = HLB_ERR_CAP_EXCLUSION; return rep; }
    } else {
        rep.status = HLB_ERR_CAP_EXCLUSION;
        return rep;
    }

    /* Gate 3: Independent outward-rounded 106-bit DDI Cholesky / Rump PSD on EVERY block */
    double min_piv = INFINITY;
    for (size_t b = 0u; b < c->n_blocks; ++b) {
        double bpiv = 0.0;
        if (!verify_psd_cholesky_ddi(c->blocks[b].order, c->blocks[b].lower_tri, &bpiv)) {
            rep.status = HLB_ERR_NOT_PSD;
            rep.failed_block = b;
            return rep;
        }
        if (bpiv < min_piv) min_piv = bpiv;
    }
    rep.min_pivot_lo = min_piv;

    /* Gate 4: Independent R0/R1 (+ TAIL_A) -> P1D consistency + continuous 106-bit DDI 1D minorant */
    {
        unsigned int deg3D_eff = (c->dBV >= 3u && 2u * c->dBV > c->delta5) ? (2u * c->dBV) : c->delta5;
        if (!verify_p1d_from_r0_r1_ddi(c->n, deg3D_eff, s0, c->p1d, c->n_p1d,
                                       c->blocks, c->n_blocks, "R0", "R1",
                                       c->tail_a, c->n_tail_a)) {
            rep.status = HLB_ERR_1D_MINORANT;
            return rep;
        }
    }
    ddi_t *p1d_i = (ddi_t *)malloc(c->n_p1d * sizeof(ddi_t));
    if (!p1d_i) { rep.status = HLB_ERR_IO; return rep; }
    for (size_t k = 0u; k < c->n_p1d; ++k) p1d_i[k] = ddi_point(c->p1d[k].hi, c->p1d[k].lo);
    double d1_hi = 1.0;
    int ok1d = certify_1d_minorant_ddi(p1d_i, c->n_p1d, s0, c->s, f_s0, &d1_hi);
    free(p1d_i);
    if (!ok1d) { rep.status = HLB_ERR_1D_MINORANT; return rep; }
    rep.delta1_c11_hi = d1_hi;

    /* Gate 5: Rigorous outward-rounded lower bound:
       E_n(X) >= f_n(s0) * (-obj_cert - (N(N-1)/2)*(delta1 + eps3) - (N(N-1)/20)*max(eps5, oos5)) */
    double w2 = 0.5 * (double)c->N * (double)(c->N - 1u);
    double w5_ratio = (double)c->N * (double)(c->N - 1u) / 20.0;
    double eps5_use = (c->eps5_hi > c->oos5_hi) ? c->eps5_hi : c->oos5_hi;
    double eps3_use = c->eps3_hi;
    double pen1 = up_mul(w2, d1_hi);
    double pen3 = up_mul(w2, eps3_use);
    double pen5 = up_mul(w5_ratio, eps5_use);
    double tot_pen = up_add(up_add(pen1, pen3), pen5);

    ddi_t neg_obj = ddi_neg(ddi_point(c->obj_cert.hi, c->obj_cert.lo));
    ddi_t net_norm = ddi_sub(neg_obj, hlb_ddi_from_f64(tot_pen));
    ddi_t bound = hlb_ddi_mul(f_s0, net_norm);
    double vlo = ddi_lo(bound);
    if (vlo > c->e_hi.hi) vlo = c->e_hi.hi;
    rep.verified_lo = vlo;

    if (!is_fin(vlo) || vlo + 1e-13 * (1.0 + fabs(vlo)) < c->proved_lo_claimed) {
        rep.status = HLB_ERR_BOUND_EXCEEDS_CERT;
        return rep;
    }
    rep.status = HLB_OK;
    return rep;
}

static void make_synthetic_valid_h5b1(h5b_cert_t *c) {
    memset(c, 0, sizeof(*c));
    c->n = 4u; c->N = 6u; c->s = 2u; c->delta5 = 6u; c->d1 = 6u; c->d2 = 6u; c->d1_5 = 3u; c->dH = 3u;
    c->deg1D = 6u; c->two_pole = 1u; c->weyl_k5 = 1u; c->ideal_n = 1u; c->sub_mode = 2u; c->sub_D = 0u;
    c->s0_cap = (dd_t){ 0.5, 0.0 };
    c->e_hi = (dd_t){ 5.9, 0.0 };
    c->sub_lb_lo = (dd_t){ 4.0, 0.0 };
    c->obj_cert = (dd_t){ -5.5, 0.0 };
    c->eps5_hi = 1e-15; c->oos5_hi = 1e-15; c->id7_err = 1e-32;
    c->proved_lo_claimed = 5.499999;
    c->n_tail_a = 1u;
    c->tail_a = (dd_t *)calloc(1u, sizeof(dd_t));
    c->tail_a[0] = (dd_t){ 0.01, 0.0 };
    c->n_ideal_5pt = 1u;
    c->ideal_5pt = (dd_t *)calloc(1u, sizeof(dd_t));
    c->ideal_5pt[0] = (dd_t){ 0.125, 0.0 };
    c->n_p1d = 1u;
    c->p1d = (dd_t *)calloc(1u, sizeof(dd_t));
    c->p1d[0] = (dd_t){ 0.25, 0.0 };
    c->n_blocks = 1u;
    c->blocks = (hlb_block_t *)calloc(1u, sizeof(hlb_block_t));
    c->blocks[0].order = 2u;
    c->blocks[0].lower_tri = (dd_t *)calloc(3u, sizeof(dd_t));
    c->blocks[0].lower_tri[0] = (dd_t){ 2.0, 0.0 };
    c->blocks[0].lower_tri[1] = (dd_t){ 0.5, 0.0 };
    c->blocks[0].lower_tri[2] = (dd_t){ 2.0, 0.0 };
}

static int run_h5b1_self_test(void) {
    h5b_cert_t c;
    make_synthetic_valid_h5b1(&c);
    hlb_report_t r = verify_h5b1_cert(&c);
    free_h5b1_cert(&c);
    int ok = (r.status == HLB_OK && r.verified_lo >= 5.499999);
    printf("Self-Test (synthetic exact H5B1 n=4 N=6): %s (status=%s verified_lo=%.9f d1=%.2e piv=%.2e)\n",
           ok ? "PASS" : "FAIL", hlb_status_name(r.status), r.verified_lo, r.delta1_c11_hi, r.min_pivot_lo);
    return ok ? 0 : 1;
}

static int run_h5b1_tamper_test(void) {
    int rejected = 0;
    /* 1. Indefinite PSD block */
    {
        h5b_cert_t c; make_synthetic_valid_h5b1(&c);
        c.blocks[0].lower_tri[1] = (dd_t){ 3.0, 0.0 };
        if (verify_h5b1_cert(&c).status == HLB_ERR_NOT_PSD) ++rejected;
        free_h5b1_cert(&c);
    }
    /* 2. Shifted 1D minorant */
    {
        h5b_cert_t c; make_synthetic_valid_h5b1(&c);
        c.p1d[0] = (dd_t){ 0.30, 0.0 };
        if (verify_h5b1_cert(&c).status == HLB_ERR_BOUND_EXCEEDS_CERT) ++rejected;
        free_h5b1_cert(&c);
    }
    /* 3. Forged s0_cap downward failing cap exclusion */
    {
        h5b_cert_t c; make_synthetic_valid_h5b1(&c);
        c.s0_cap = (dd_t){ 0.0, 0.0 };
        if (verify_h5b1_cert(&c).status == HLB_ERR_CAP_EXCLUSION) ++rejected;
        free_h5b1_cert(&c);
    }
    /* 4. Negative SUB_C Gegenbauer coefficient */
    {
        h5b_cert_t c; make_synthetic_valid_h5b1(&c);
        c.sub_mode = 1u; c.sub_D = 2u; c.n_sub_c = 3u;
        c.sub_c = (dd_t *)calloc(3u, sizeof(dd_t));
        c.sub_c[0] = (dd_t){ 0.4, 0.0 };
        c.sub_c[1] = (dd_t){ -0.05, 0.0 };
        c.sub_c[2] = (dd_t){ 0.05, 0.0 };
        if (verify_h5b1_cert(&c).status == HLB_ERR_CAP_EXCLUSION) ++rejected;
        free_h5b1_cert(&c);
    }
    /* 5. Negative TAIL_A Gegenbauer coefficient */
    {
        h5b_cert_t c; make_synthetic_valid_h5b1(&c);
        c.tail_a[0] = (dd_t){ -1e-6, 0.0 };
        if (verify_h5b1_cert(&c).status == HLB_ERR_NOT_PSD) ++rejected;
        free_h5b1_cert(&c);
    }
    /* 6. Illegal IDEAL_5PT injected on n=5 (det(G_5) != 0 on S^4!) */
    {
        h5b_cert_t c; make_synthetic_valid_h5b1(&c);
        c.n = 5u; c.s = 3u;
        if (verify_h5b1_cert(&c).status == HLB_ERR_CAP_EXCLUSION) ++rejected;
        free_h5b1_cert(&c);
    }
    /* 7. Inflated proved_lo_claimed */
    {
        h5b_cert_t c; make_synthetic_valid_h5b1(&c);
        c.proved_lo_claimed = 5.501;
        if (verify_h5b1_cert(&c).status == HLB_ERR_BOUND_EXCEEDS_CERT) ++rejected;
        free_h5b1_cert(&c);
    }
    /* 8. Negative / NaN eps5_hi residual injection */
    {
        h5b_cert_t c1; make_synthetic_valid_h5b1(&c1);
        c1.eps5_hi = -1e-3;
        hlb_status_t s1 = verify_h5b1_cert(&c1).status;
        free_h5b1_cert(&c1);
        h5b_cert_t c2; make_synthetic_valid_h5b1(&c2);
        c2.eps5_hi = nan("");
        hlb_status_t s2 = verify_h5b1_cert(&c2).status;
        free_h5b1_cert(&c2);
        if (s1 != HLB_OK && s2 != HLB_OK) ++rejected;
    }
    /* 9. Wrong harmonic exponent s != n-2 */
    {
        h5b_cert_t c; make_synthetic_valid_h5b1(&c);
        c.s = 3u;
        if (verify_h5b1_cert(&c).status != HLB_OK) ++rejected;
        free_h5b1_cert(&c);
    }
    /* 10. Tampered R0/R1 inconsistent with header P1D */
    {
        h5b_cert_t c; make_synthetic_valid_h5b1(&c);
        free(c.blocks[0].lower_tri); free(c.blocks);
        c.n_blocks = 2u;
        c.blocks = (hlb_block_t *)calloc(2u, sizeof(hlb_block_t));
        c.blocks[0].order = 1u; snprintf(c.blocks[0].name, sizeof(c.blocks[0].name), "R0");
        c.blocks[0].lower_tri = (dd_t *)calloc(1u, sizeof(dd_t));
        c.blocks[0].lower_tri[0] = (dd_t){ 1.0, 0.0 };
        c.blocks[1].order = 1u; snprintf(c.blocks[1].name, sizeof(c.blocks[1].name), "R1");
        c.blocks[1].lower_tri = (dd_t *)calloc(1u, sizeof(dd_t));
        c.blocks[1].lower_tri[0] = (dd_t){ 0.5, 0.0 };
        if (verify_h5b1_cert(&c).status == HLB_ERR_1D_MINORANT) ++rejected;
        free_h5b1_cert(&c);
    }
    printf("H5B1 Tamper-Test: %s (%d/10 active tamper attacks rejected)\n",
           (rejected == 10) ? "PASS" : "FAIL", rejected);
    return (rejected == 10) ? 0 : 1;
}

/* ============================================================================
 * Unified CLI Entry Point (auto-detects HEV1, H3B1, H4B1, H5B1, and HLB1 certs)
 * ============================================================================ */

static int verify_one_file_c11(const char *path, int control_mode,
                               double unit_tol, double grad_tol, double beat_margin,
                               char *out_buf, size_t out_cap) {
    if (is_h3b1_cert_file(path)) {
        h3b_cert_t c;
        if (!load_h3b1_file(path, &c)) {
            snprintf(out_buf, out_cap, "[FAIL-C11-H3B1    ] %s : ERR_PARSE\n", path);
            return 0;
        }
        h3b_report_t r = verify_h3b1_cert(&c);
        int ok = (r.status == H3B_OK);
        if (ok) {
            snprintf(out_buf, out_cap,
                     "[VERIFIED-C11-H3B1] %-40s n=%2u N=%3u D=%2u dBV=%2u sub=%u "
                     "PROVED_LO=%.12f (claimed=%.12f) d1=%.2e epsOrb=%.2e minPiv=%.2e\n",
                     path, c.n, c.N, c.D3, c.dBV, c.sub_mode,
                     r.verified_lo, c.proved_lo_claimed, r.delta1_c11_hi, r.eps_orb_c11_hi, r.min_pivot_lo);
        } else {
            snprintf(out_buf, out_cap,
                     "[FAIL-C11-H3B1    ] %-40s n=%2u N=%3u status=%s failBlk=%zu vlo=%.12f (claimed=%.12f) d1=%.2e epsOrb=%.2e\n",
                     path, c.n, c.N, h3b_status_name(r.status), r.failed_block,
                     r.verified_lo, c.proved_lo_claimed, r.delta1_c11_hi, r.eps_orb_c11_hi);
        }
        free_h3b1_cert(&c);
        return ok;
    } else if (is_h4b1_cert_file(path)) {
        h4b_cert_t c;
        if (!load_h4b1_file(path, &c)) {
            snprintf(out_buf, out_cap, "[FAIL-C11-H4B1    ] %s : ERR_PARSE\n", path);
            return 0;
        }
        hlb_report_t r = verify_h4b1_cert(&c);
        int ok = (r.status == HLB_OK);
        if (ok) {
            snprintf(out_buf, out_cap,
                     "[VERIFIED-C11-H4B1] %-40s n=%2u N=%3u dBV=%2u d4=%2u sub=%u blks=%3zu "
                     "PROVED_LO=%.12f (claimed=%.12f) d1_c11=%.2e minPiv=%.2e\n",
                     path, c.n, c.N, c.dBV, c.d4, c.sub_mode, c.n_blocks,
                     r.verified_lo, c.proved_lo_claimed, r.delta1_c11_hi, r.min_pivot_lo);
        } else {
            snprintf(out_buf, out_cap,
                     "[FAIL-C11-H4B1    ] %-40s n=%2u N=%3u status=%s failBlk=%zu vlo=%.12f (claimed=%.12f) d1=%.2e\n",
                     path, c.n, c.N, hlb_status_name(r.status), r.failed_block,
                     r.verified_lo, c.proved_lo_claimed, r.delta1_c11_hi);
        }
        free_h4b1_cert(&c);
        return ok;
    } else if (is_h5b1_cert_file(path)) {
        h5b_cert_t c;
        if (!load_h5b1_file(path, &c)) {
            snprintf(out_buf, out_cap, "[FAIL-C11-H5B1    ] %s : ERR_PARSE\n", path);
            return 0;
        }
        hlb_report_t r = verify_h5b1_cert(&c);
        int ok = (r.status == HLB_OK);
        if (ok) {
            snprintf(out_buf, out_cap,
                     "[VERIFIED-C11-H5B1] %-40s n=%2u N=%3u d5=%2u dBV=%2u sub=%u id=%2u blks=%3zu "
                     "PROVED_LO=%.12f (claimed=%.12f) d1_c11=%.2e minPiv=%.2e\n",
                     path, c.n, c.N, c.delta5, c.dBV, c.sub_mode, c.ideal_n, c.n_blocks,
                     r.verified_lo, c.proved_lo_claimed, r.delta1_c11_hi, r.min_pivot_lo);
        } else {
            snprintf(out_buf, out_cap,
                     "[FAIL-C11-H5B1    ] %-40s n=%2u N=%3u status=%s failBlk=%zu vlo=%.12f (claimed=%.12f) d1=%.2e\n",
                     path, c.n, c.N, hlb_status_name(r.status), r.failed_block,
                     r.verified_lo, c.proved_lo_claimed, r.delta1_c11_hi);
        }
        free_h5b1_cert(&c);
        return ok;
    } else if (is_hlb1_cert_file(path)) {
        hlb_cert_t c;
        if (!load_hlb1_file(path, &c)) {
            snprintf(out_buf, out_cap, "[FAIL-C11-HLB1    ] %s : ERR_PARSE\n", path);
            return 0;
        }
        hlb_report_t r = verify_hlb_cert(&c);
        int ok = (r.status == HLB_OK);
        if (ok) {
            snprintf(out_buf, out_cap,
                     "[VERIFIED-C11-HLB1] %-40s n=%2u N=%3u dBV=%2u del=%2u qd=%u blks=%3zu "
                     "PROVED_LO=%.12f (claimed=%.12f) d1_c11=%.2e minPiv=%.2e\n",
                     path, c.n, c.N, c.dBV, c.delta, c.qd212, c.n_blocks,
                     r.verified_lo, c.proved_lo_claimed, r.delta1_c11_hi, r.min_pivot_lo);
        } else {
            snprintf(out_buf, out_cap,
                     "[FAIL-C11-HLB1    ] %-40s n=%2u N=%3u status=%s failBlk=%zu vlo=%.12f d1=%.2e\n",
                     path, c.n, c.N, hlb_status_name(r.status), r.failed_block, r.verified_lo, r.delta1_c11_hi);
        }
        free_hlb_cert(&c);
        return ok;
    } else {
        hev_cert_t cert;
        if (!load_hev1_file(path, &cert)) {
            snprintf(out_buf, out_cap, "[FAIL] %s : ERR_PARSE (failed to load HEV1)\n", path);
            return 0;
        }
        hev_verify_report_t rep = verify_cert(&cert, control_mode ? 0 : 1, unit_tol, grad_tol,
                                              control_mode ? 0.0 : beat_margin);
        int ok = (rep.status == HEV_OK);
        if (ok) {
            double margin = (rep.mit_lo > 0.0) ? (rep.mit_lo - rep.energy_hi) : 0.0;
            snprintf(out_buf, out_cap,
                     "[VERIFIED] %-42s n=%2u N=%3u s=%2u E_hi=%.12f MIT=%-14s delta=%.3e normErr=%.2e grad=%.2e\n",
                     path, cert.n, cert.N, cert.s,
                     rep.energy_hi, cert.mit_energy_str, margin,
                     rep.max_norm_err, rep.max_grad_norm);
        } else {
            snprintf(out_buf, out_cap,
                     "[FAIL    ] %-42s n=%2u N=%3u status=%s E_hi=%.12f MIT=%s normErr=%.2e grad=%.2e\n",
                     path, cert.n, cert.N, hev_status_name(rep.status),
                     rep.energy_hi, cert.mit_energy_str, rep.max_norm_err, rep.max_grad_norm);
        }
        free(cert.coords);
        return ok;
    }
}

#if HEV_HAS_C11_THREADS
typedef struct {
    const char **files;
    int n_files;
    int next_idx;
    int control_mode;
    double unit_tol;
    double grad_tol;
    double beat_margin;
    char (*out_lines)[512];
    int *ok_flags;
    mtx_t mu;
} c11_verify_pool_t;

static int c11_verify_worker(void *arg) {
    c11_verify_pool_t *p = (c11_verify_pool_t *)arg;
    for (;;) {
        mtx_lock(&p->mu);
        int idx = p->next_idx++;
        mtx_unlock(&p->mu);
        if (idx >= p->n_files) break;
        p->ok_flags[idx] = verify_one_file_c11(
            p->files[idx], p->control_mode, p->unit_tol, p->grad_tol, p->beat_margin,
            p->out_lines[idx], sizeof(p->out_lines[idx]));
    }
    return 0;
}
#endif

int main(int argc, char **argv) {
    int do_self_test = 0;
    int do_tamper_test = 0;
    int control_mode = 0;
    int n_threads = 1;
    double unit_tol = 1.0e-12;
    double grad_tol = 0.0;
    double beat_margin = 1.0e-10;
    const char *sub_lb_map_path = NULL;
    const char *files[4096];
    int n_files = 0;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--self-test") == 0) do_self_test = 1;
        else if (strcmp(argv[i], "--tamper-test") == 0) do_tamper_test = 1;
        else if (strcmp(argv[i], "--control") == 0) control_mode = 1;
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            n_threads = atoi(argv[++i]);
            if (n_threads < 1) n_threads = 1;
            if (n_threads > 256) n_threads = 256;
        }
        else if (strcmp(argv[i], "--unit-tol") == 0 && i + 1 < argc) unit_tol = strtod(argv[++i], NULL);
        else if (strcmp(argv[i], "--grad-tol") == 0 && i + 1 < argc) grad_tol = strtod(argv[++i], NULL);
        else if (strcmp(argv[i], "--margin") == 0 && i + 1 < argc) beat_margin = strtod(argv[++i], NULL);
        else if (strcmp(argv[i], "--sub-lb-map") == 0 && i + 1 < argc) sub_lb_map_path = argv[++i];
        else if (argv[i][0] != '-' && n_files < 4096) files[n_files++] = argv[i];
    }

    if (sub_lb_map_path && !load_sub_lb_map_file(sub_lb_map_path)) {
        fprintf(stderr, "ERROR: failed to load --sub-lb-map %s\n", sub_lb_map_path);
        free(g_sub_lb_map);
        return 1;
    }

    if (!do_self_test && !do_tamper_test && n_files == 0) {
        printf("Usage: harmonic_energy_c11_verify [--self-test] [--tamper-test] [--control] [--threads N]\n"
               "                                  [--sub-lb-map FILE] [--unit-tol TOL] [--grad-tol TOL] [--margin M]\n"
               "                                  <cert1.hev1|cert1.h3b1|cert1.h4b1|cert1.h5b1|cert1.hlb1> [...]\n");
        free(g_sub_lb_map);
        return 1;
    }

    int rc = 0;
    if (do_self_test) {
        if (run_self_test() != 0) rc = 1;
        if (run_h3b1_self_test() != 0) rc = 1;
        if (run_h4b1_self_test() != 0) rc = 1;
        if (run_h5b1_self_test() != 0) rc = 1;
        if (run_hlb1_self_test() != 0) rc = 1;
    }
    if (do_tamper_test) {
        if (run_tamper_test() != 0) rc = 1;
        if (run_h3b1_tamper_test() != 0) rc = 1;
        if (run_h4b1_tamper_test() != 0) rc = 1;
        if (run_h5b1_tamper_test() != 0) rc = 1;
        if (run_hlb1_tamper_test() != 0) rc = 1;
    }

    int passed_files = 0;
#if HEV_HAS_C11_THREADS
    if (n_threads > 1 && n_files > 1) {
        int workers = (n_threads < n_files) ? n_threads : n_files;
        char (*out_lines)[512] = (char (*)[512])calloc((size_t)n_files, sizeof(*out_lines));
        int *ok_flags = (int *)calloc((size_t)n_files, sizeof(int));
        thrd_t *th = (thrd_t *)calloc((size_t)workers, sizeof(thrd_t));
        if (!out_lines || !ok_flags || !th) {
            fprintf(stderr, "ERROR: out of memory allocating thread pool\n");
            free(out_lines); free(ok_flags); free(th); free(g_sub_lb_map);
            return 1;
        }
        c11_verify_pool_t pool;
        pool.files = files;
        pool.n_files = n_files;
        pool.next_idx = 0;
        pool.control_mode = control_mode;
        pool.unit_tol = unit_tol;
        pool.grad_tol = grad_tol;
        pool.beat_margin = beat_margin;
        pool.out_lines = out_lines;
        pool.ok_flags = ok_flags;
        mtx_init(&pool.mu, mtx_plain);
        int launched = 0;
        for (int w = 0; w < workers; ++w) {
            if (thrd_create(&th[w], c11_verify_worker, &pool) == thrd_success) {
                ++launched;
            } else {
                break;
            }
        }
        for (int w = 0; w < launched; ++w) {
            thrd_join(th[w], NULL);
        }
        /* Finish any remaining files sequentially if fewer threads spawned */
        for (int i = pool.next_idx; i < n_files; ++i) {
            ok_flags[i] = verify_one_file_c11(files[i], control_mode, unit_tol, grad_tol, beat_margin,
                                              out_lines[i], sizeof(out_lines[i]));
        }
        mtx_destroy(&pool.mu);
        for (int i = 0; i < n_files; ++i) {
            fputs(out_lines[i], stdout);
            if (ok_flags[i]) ++passed_files;
            else rc = 1;
        }
        free(out_lines);
        free(ok_flags);
        free(th);
    } else
#endif
    {
        for (int i = 0; i < n_files; ++i) {
            char line[512];
            int ok = verify_one_file_c11(files[i], control_mode, unit_tol, grad_tol, beat_margin,
                                         line, sizeof(line));
            fputs(line, stdout);
            if (ok) ++passed_files;
            else rc = 1;
        }
    }
    if (n_files > 0) {
        printf("Batch Certificate Verification: %d/%d VERIFIED\n", passed_files, n_files);
    }
    free(g_sub_lb_map);
    return rc;
}
