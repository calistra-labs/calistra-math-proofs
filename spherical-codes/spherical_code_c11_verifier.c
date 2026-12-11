/* =============================================================================
 * Calistra Zero-Trust Standalone ISO C11 Verifier for Spherical & Real
 * Projective Codes (tools/math-discovery/packing/spherical_code_c11_verifier.c)
 * =============================================================================
 * ZERO shared C++ solver/checker headers, ZERO external libraries (not even
 * -lm!), ZERO strtod, ZERO fesetround, ZERO FMA assumptions!
 *
 * Compiles strictly under ISO C11:
 *   cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror \
 *      spherical_code_c11_verifier.c -o spherical_code_c11_verifier
 *
 * Mathematical certification guarantees:
 *   1. Direct exact C99 hex-float parser -> bit-exact IEEE-754 binary64 pairs
 *      (hi, lo) for every coordinate x_{i,k} = hi + lo (no strtod).
 *   2. Exact Knuth TwoSum + range-guarded Veltkamp/Dekker TwoProd 106-bit
 *      outward-rounded Double-Double Interval arithmetic (DDI) with bit-level
 *      1-ULP upward rounding (next_up_pos) — zero reliance on hardware FMA or
 *      FP rounding modes.
 *   3. Self-certifying DDI sqrt & DDI div via exact residual enclosure:
 *        |sqrt(a_true) - s|    <= max|A - s^2| / s_lo   (proven for all a_true in A > 0)
 *        |a_true / b_true - q| <= max|A - q*B| / b_lo   (proven for all b_true in B > 0)
 *   4. Rigorous enclosure of exact normalized inner products:
 *        c_hat(i,j) = <x_i, x_j> / (sqrt(<x_i, x_i>) * sqrt(<x_j, x_j>))
 *      certifying a mathematically sound 106-bit UPPER bound on:
 *        - SPHERICAL : max_{0 <= i < j < N}  <x_hat_i, x_hat_j>
 *        - PROJECTIVE: max_{0 <= i < j < N} |<x_hat_i, x_hat_j>|
 *   5. Exact decimal parser into 106-bit DDI for live table baselines, proving
 *      strict inequality: certified_upper_bound < table_baseline_lower_bound.
 *   6. Built-in exact soundness controls (--soundness-test: 12 icosahedron
 *      points in R^3 cos=1/sqrt(5), 240 E_8 roots in R^8 cos=1/2, 6 projective
 *      lines in R^3 |cos|=1/sqrt(5)) and 6/6 active tamper rejection tests
 *      (--tamper-test, including adversarial opposite-sign divisor DDI
 *      division and sub-53-bit overlapping-interval max-reduction proofs).
 * ============================================================================= */

#pragma STDC FP_CONTRACT OFF

#include <ctype.h>
#include <float.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(double) == 8 && DBL_MANT_DIG == 53 && FLT_RADIX == 2,
               "IEEE-754 binary64 required");

/* =============================================================================
 * 1. Bit-Level IEEE-754 Binary64 Helpers (Zero libm, Zero fesetround)
 * ============================================================================= */

static uint64_t f64_to_bits(double x) {
    uint64_t u = 0;
    memcpy(&u, &x, sizeof(u));
    return u;
}

static double bits_to_f64(uint64_t u) {
    double x = 0.0;
    memcpy(&x, &u, sizeof(x));
    return x;
}

static bool f64_isfinite(double x) {
    uint64_t u = f64_to_bits(x);
    return ((u >> 52) & 0x7FFULL) != 0x7FFULL;
}

static double f64_abs(double x) {
    return bits_to_f64(f64_to_bits(x) & 0x7FFFFFFFFFFFFFFFULL);
}

static double f64_pos_inf(void) {
    return bits_to_f64(0x7FF0000000000000ULL);
}

/* Strictly larger IEEE-754 binary64 for finite x >= 0.0. */
static double next_up_pos(double x) {
    if (!f64_isfinite(x)) return f64_pos_inf();
    if (x <= 0.0) return bits_to_f64(1ULL); /* +2^-1074 */
    return bits_to_f64(f64_to_bits(x) + 1ULL);
}

/* Strictly smaller IEEE-754 binary64 for finite x > 0.0 (clamped at 0.0). */
static double next_down_pos(double x) {
    if (!f64_isfinite(x) || x <= 0.0) return 0.0;
    uint64_t u = f64_to_bits(x);
    if (u == 0ULL) return 0.0;
    return bits_to_f64(u - 1ULL);
}

/* Guaranteed upper bound >= a + b for finite a >= 0, b >= 0. */
static double up_add_pos(double a, double b) {
    if (!f64_isfinite(a) || !f64_isfinite(b)) return f64_pos_inf();
    if (a <= 0.0 && b <= 0.0) return 0.0;
    volatile double s = a + b;
    if (!f64_isfinite(s)) return f64_pos_inf();
    return next_up_pos(s);
}

/* Guaranteed upper bound >= a * b for finite a >= 0, b >= 0. */
static double up_mul_pos(double a, double b) {
    if (!f64_isfinite(a) || !f64_isfinite(b)) return f64_pos_inf();
    if (a <= 0.0 || b <= 0.0) return 0.0;
    volatile double p = a * b;
    if (!f64_isfinite(p)) return f64_pos_inf();
    return next_up_pos(p);
}

/* Guaranteed upper bound >= a / b for finite a >= 0, b > 0. */
static double up_div_pos(double a, double b) {
    if (!f64_isfinite(a) || !f64_isfinite(b) || b <= 0.0) return f64_pos_inf();
    if (a <= 0.0) return 0.0;
    volatile double q = a / b;
    if (!f64_isfinite(q)) return f64_pos_inf();
    return next_up_pos(q);
}

/* Initial approximation to sqrt(x) for finite x > 0 (zero libm!). */
static double approx_sqrt_f64(double x) {
    if (x <= 0.0 || !f64_isfinite(x)) return 0.0;
    uint64_t u = f64_to_bits(x);
    uint64_t g_bits = (u >> 1) + 0x1FF8000000000000ULL;
    double y = bits_to_f64(g_bits);
    for (int it = 0; it < 7; ++it) {
        y = 0.5 * (y + x / y);
    }
    return y;
}

/* =============================================================================
 * 2. Rigorous 106-Bit Outward-Rounded Double-Double Interval (DDI) Arithmetic
 *    All multi-double structs passed strictly via pointers (portable ABI).
 * ============================================================================= */

typedef struct {
    double h;
    double l;
} DD;

typedef struct {
    double h;
    double l;
    double rad; /* Non-negative certified radius; true value in [h+l - rad, h+l + rad] */
} DDI;

static void ddi_set_invalid(DDI* out) {
    out->h = 0.0;
    out->l = 0.0;
    out->rad = f64_pos_inf();
}

static bool ddi_isfinite(const DDI* a) {
    return f64_isfinite(a->h) && f64_isfinite(a->l) && f64_isfinite(a->rad) && a->rad >= 0.0;
}

/* Exact Knuth TwoSum (6 flops, zero FMA required):
 * Mathematically out->h + out->l == a + b with zero error when finite. */
static void two_sum(double a, double b, DD* out) {
    volatile double s = a + b;
    volatile double bb = s - a;
    volatile double e = (a - (s - bb)) + (b - bb);
    out->h = s;
    out->l = e;
}

/* Exact Veltkamp/Dekker TwoProd without FMA:
 * Exact when |a|, |b| in [2^-480, 2^480]; guarded outside that range. */
static void ddi_two_prod_f64(double a, double b, DDI* out) {
    if (!f64_isfinite(a) || !f64_isfinite(b)) {
        ddi_set_invalid(out);
        return;
    }
    if (a == 0.0 || b == 0.0) {
        out->h = 0.0;
        out->l = 0.0;
        out->rad = 0.0;
        return;
    }
    double aa = f64_abs(a);
    double ab = f64_abs(b);
    const double hi_lim = bits_to_f64(0x5DF0000000000000ULL); /* 2^+480 */
    const double lo_lim = bits_to_f64(0x23D0000000000000ULL); /* 2^-450 (al*bl >= 2^-1004, strictly normal) */
    const double eps52  = bits_to_f64(0x3CB0000000000000ULL); /* 2^-52  */
    if (aa > hi_lim || ab > hi_lim) {
        ddi_set_invalid(out);
        return;
    }
    if (aa < lo_lim || ab < lo_lim) {
        volatile double p = a * b;
        double ap = f64_abs(p);
        out->h = p;
        out->l = 0.0;
        out->rad = up_add_pos(up_mul_pos(eps52, ap), bits_to_f64(1ULL));
        return;
    }
    const double split = 134217729.0; /* 2^27 + 1 */
    volatile double ca = split * a;
    volatile double ah = ca - (ca - a);
    volatile double al = a - ah;
    volatile double cb = split * b;
    volatile double bh = cb - (cb - b);
    volatile double bl = b - bh;
    volatile double p = a * b;
    volatile double err = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
    out->h = p;
    out->l = err;
    out->rad = 0.0;
}

static void ddi_from_dd(const DD* v, DDI* out) {
    if (!f64_isfinite(v->h) || !f64_isfinite(v->l)) {
        ddi_set_invalid(out);
        return;
    }
    DD n;
    two_sum(v->h, v->l, &n);
    if (!f64_isfinite(n.h) || !f64_isfinite(n.l)) {
        ddi_set_invalid(out);
        return;
    }
    out->h = n.h;
    out->l = n.l;
    out->rad = 0.0;
}

static void ddi_from_f64(double x, DDI* out) {
    if (!f64_isfinite(x)) {
        ddi_set_invalid(out);
        return;
    }
    out->h = x;
    out->l = 0.0;
    out->rad = 0.0;
}

static void ddi_neg(const DDI* a, DDI* out) {
    out->h = -a->h;
    out->l = -a->l;
    out->rad = a->rad;
}

/* Exact Knuth TwoSum reduction chain:
 * (A.h + A.l) + (B.h + B.l) == out.h + out.l + z.l + w.l  (MATHEMATICAL IDENTITY!) */
static void ddi_add(const DDI* a, const DDI* b, DDI* out) {
    if (!ddi_isfinite(a) || !ddi_isfinite(b)) {
        ddi_set_invalid(out);
        return;
    }
    DD s, t, c, v, w, z, out_v;
    two_sum(a->h, b->h, &s);
    two_sum(a->l, b->l, &t);
    two_sum(s.l, t.h, &c);
    two_sum(s.h, c.h, &v);
    two_sum(v.l, c.l, &w);
    two_sum(w.h, t.l, &z);
    two_sum(v.h, z.h, &out_v);
    if (!f64_isfinite(out_v.h) || !f64_isfinite(out_v.l) ||
        !f64_isfinite(z.l) || !f64_isfinite(w.l)) {
        ddi_set_invalid(out);
        return;
    }
    double tail = up_add_pos(f64_abs(z.l), f64_abs(w.l));
    double rsum = up_add_pos(a->rad, b->rad);
    out->h = out_v.h;
    out->l = out_v.l;
    out->rad = up_add_pos(rsum, tail);
}

static void ddi_sub(const DDI* a, const DDI* b, DDI* out) {
    DDI nb;
    ddi_neg(b, &nb);
    ddi_add(a, &nb, out);
}

/* Guaranteed upper bound on max |x| for x in DDI a. */
static double ddi_max_abs_hi(const DDI* a) {
    if (!ddi_isfinite(a)) return f64_pos_inf();
    double vmag = up_add_pos(f64_abs(a->h), f64_abs(a->l));
    return up_add_pos(vmag, a->rad);
}

/* Rigorous DDI multiplication via exact 4-term TwoProd + exact TwoSum chain. */
static void ddi_mul(const DDI* a, const DDI* b, DDI* out) {
    if (!ddi_isfinite(a) || !ddi_isfinite(b)) {
        ddi_set_invalid(out);
        return;
    }
    DDI p0, p1, p2, p3, s01, s23, m;
    ddi_two_prod_f64(a->h, b->h, &p0);
    ddi_two_prod_f64(a->h, b->l, &p1);
    ddi_two_prod_f64(a->l, b->h, &p2);
    ddi_two_prod_f64(a->l, b->l, &p3);
    ddi_add(&p0, &p1, &s01);
    ddi_add(&p2, &p3, &s23);
    ddi_add(&s01, &s23, &m);
    if (!ddi_isfinite(&m)) {
        ddi_set_invalid(out);
        return;
    }

    double amag = up_add_pos(f64_abs(a->h), f64_abs(a->l));
    double bmag = up_add_pos(f64_abs(b->h), f64_abs(b->l));
    double e1 = up_mul_pos(a->rad, bmag);
    double e2 = up_mul_pos(b->rad, amag);
    double e3 = up_mul_pos(a->rad, b->rad);
    double err = up_add_pos(up_add_pos(e1, e2), e3);
    out->h = m.h;
    out->l = m.l;
    out->rad = up_add_pos(m.rad, err);
}

/* Certified binary64 lower bound <= min(a). Returns 0.0 if min(a) <= 0. */
static double ddi_pos_lower_f64(const DDI* a) {
    if (!ddi_isfinite(a)) return 0.0;
    DD s;
    two_sum(a->h, a->l, &s);
    if (!f64_isfinite(s.h) || !f64_isfinite(s.l) || s.h <= 0.0) return 0.0;
    double sub = up_add_pos(f64_abs(s.l), a->rad);
    if (s.h <= sub) return 0.0;
    volatile double diff = s.h - sub;
    if (diff <= 0.0) return 0.0;
    return next_down_pos(diff);
}

/* Strict 106-bit sign certification: true ONLY IF every x in A satisfies x > 0. */
static bool ddi_is_strictly_positive(const DDI* a) {
    if (!ddi_isfinite(a)) return false;
    DD t1, t2, t3, t4, t5, t6;
    two_sum(a->h, a->l, &t1);
    if (!f64_isfinite(t1.h) || !f64_isfinite(t1.l)) return false;
    two_sum(t1.h, -a->rad, &t2);
    if (!f64_isfinite(t2.h) || !f64_isfinite(t2.l)) return false;
    two_sum(t2.l, t1.l, &t3);
    if (!f64_isfinite(t3.h) || !f64_isfinite(t3.l)) return false;
    two_sum(t2.h, t3.h, &t4);
    if (!f64_isfinite(t4.h) || !f64_isfinite(t4.l)) return false;
    two_sum(t4.l, t3.l, &t5);
    if (!f64_isfinite(t5.h) || !f64_isfinite(t5.l)) return false;
    two_sum(t4.h, t5.h, &t6);
    if (!f64_isfinite(t6.h) || !f64_isfinite(t6.l)) return false;
    double rem_bound = up_add_pos(f64_abs(t6.l), f64_abs(t5.l));
    return (t6.h > 0.0) && (t6.h > rem_bound);
}

static bool ddi_strictly_less(const DDI* a, const DDI* b) {
    DDI d;
    ddi_sub(b, a, &d);
    return ddi_is_strictly_positive(&d);
}

static bool ddi_less_or_equal(const DDI* a, const DDI* b) {
    DDI d;
    ddi_sub(b, a, &d);
    if (!ddi_isfinite(&d)) return false;
    if (d.h == 0.0 && d.l == 0.0 && d.rad == 0.0) return true;
    return ddi_is_strictly_positive(&d);
}

/* DD point-value helpers (for initial approximation ONLY; always enclosed rigorously). */
static void dd_approx_add(const DD* a, const DD* b, DD* out) {
    DD s, t, c, v;
    two_sum(a->h, b->h, &s);
    two_sum(a->l, b->l, &t);
    two_sum(s.l, t.h, &c);
    two_sum(s.h, c.h, &v);
    two_sum(v.h, v.l + c.l + t.l, out);
}

static void dd_approx_sub(const DD* a, const DD* b, DD* out) {
    DD nb;
    nb.h = -b->h;
    nb.l = -b->l;
    dd_approx_add(a, &nb, out);
}

static void dd_approx_mul(const DD* a, const DD* b, DD* out) {
    DDI p;
    ddi_two_prod_f64(a->h, b->h, &p);
    double lo = p.l + (a->h * b->l + a->l * b->h);
    two_sum(p.h, lo, out);
}

/* Self-certifying 106-bit DDI square root for strictly positive DDI a. */
static bool ddi_sqrt(const DDI* a, DDI* out) {
    double a_lo = ddi_pos_lower_f64(a);
    if (!(a_lo > 0.0)) return false;

    double s0 = approx_sqrt_f64(a->h);
    if (!(s0 > 0.0) || !f64_isfinite(s0)) return false;
    DD av;
    av.h = a->h;
    av.l = a->l;
    DD s;
    s.h = s0;
    s.l = 0.0;
    for (int it = 0; it < 3; ++it) {
        DD s2, diff, next_s;
        dd_approx_mul(&s, &s, &s2);
        dd_approx_sub(&av, &s2, &diff);
        double corr = diff.h / (2.0 * s.h);
        two_sum(s.h, s.l + corr, &next_s);
        s = next_s;
    }

    DDI s_pt, s_sq, rem;
    ddi_from_dd(&s, &s_pt);
    double s_lo = ddi_pos_lower_f64(&s_pt);
    if (!(s_lo > 0.0)) return false;

    ddi_mul(&s_pt, &s_pt, &s_sq);
    ddi_sub(a, &s_sq, &rem);
    if (!ddi_isfinite(&rem)) return false;
    double rmax = ddi_max_abs_hi(&rem);
    double rad = up_div_pos(rmax, s_lo);
    if (!f64_isfinite(rad)) return false;

    out->h = s_pt.h;
    out->l = s_pt.l;
    out->rad = rad;
    return true;
}

/* Self-certifying 106-bit DDI division a / b for strictly positive DDI b. */
static bool ddi_div_pos(const DDI* a, const DDI* b, DDI* out) {
    if (!ddi_isfinite(a) || !ddi_isfinite(b)) return false;
    double b_lo = ddi_pos_lower_f64(b);
    if (!(b_lo > 0.0)) return false;

    DD av, bv, q1d, qb1, r1, s1, qb2, r2, q3d, q;
    av.h = a->h; av.l = a->l;
    bv.h = b->h; bv.l = b->l;
    double q1 = av.h / bv.h;
    q1d.h = q1; q1d.l = 0.0;
    dd_approx_mul(&bv, &q1d, &qb1);
    dd_approx_sub(&av, &qb1, &r1);
    double q2 = r1.h / bv.h;
    two_sum(q1, q2, &s1);
    dd_approx_mul(&bv, &s1, &qb2);
    dd_approx_sub(&av, &qb2, &r2);
    double q3 = r2.h / bv.h;
    q3d.h = q3; q3d.l = 0.0;
    dd_approx_add(&s1, &q3d, &q);
    if (!f64_isfinite(q.h) || !f64_isfinite(q.l)) return false;

    DDI q_pt, qb, rem;
    ddi_from_dd(&q, &q_pt);
    ddi_mul(&q_pt, b, &qb);
    ddi_sub(a, &qb, &rem);
    if (!ddi_isfinite(&rem)) return false;
    double rmax = ddi_max_abs_hi(&rem);
    double rad = up_div_pos(rmax, b_lo);
    if (!f64_isfinite(rad)) return false;

    out->h = q_pt.h;
    out->l = q_pt.l;
    out->rad = rad;
    return true;
}

/* Guaranteed IEEE-754 binary64 upper bound >= max(a) = a->h + a->l + a->rad
 * for any finite DDI a (negative, zero, or positive). */
static double ddi_upper_f64(const DDI* a) {
    if (!ddi_isfinite(a)) return f64_pos_inf();
    DD s;
    two_sum(a->h, a->l, &s);
    if (!f64_isfinite(s.h) || !f64_isfinite(s.l)) return f64_pos_inf();
    double rem = up_add_pos(f64_abs(s.l), a->rad);
    volatile double u = s.h + rem;
    if (!f64_isfinite(u)) return f64_pos_inf();
    if (u == 0.0) return bits_to_f64(1ULL); /* +2^-1074 > 0 */
    uint64_t bits = f64_to_bits(u);
    if ((bits >> 63) == 0ULL) return bits_to_f64(bits + 1ULL);
    return bits_to_f64(bits - 1ULL); /* negative u: step 1 ULP toward +inf */
}

/* Rigorous DDI enclosure of the scalar real upper endpoint U(a) = a->h + a->l + a->rad. */
static void ddi_upper_enclosure(const DDI* a, DDI* out) {
    if (!ddi_isfinite(a)) {
        ddi_set_invalid(out);
        return;
    }
    DD av;
    av.h = a->h;
    av.l = a->l;
    DDI apt, rpt;
    ddi_from_dd(&av, &apt);
    ddi_from_f64(a->rad, &rpt);
    ddi_add(&apt, &rpt, out);
}

/* Mathematically sound 106-bit upper-endpoint max without any 53-bit tie-breaker
 * and with zero exponential radius blowup on equal-edge polytopes (e.g. E_8).
 * Guarantees: U(out) = out->h + out->l + out->rad >= max(U(a), U(b)). */
static void ddi_upper_max(const DDI* a, const DDI* b, DDI* out, bool* b_wins) {
    if (b_wins) *b_wins = false;
    if (!ddi_isfinite(a) || !ddi_isfinite(b)) {
        ddi_set_invalid(out);
        return;
    }
    DDI ua, ub;
    ddi_upper_enclosure(a, &ua);
    ddi_upper_enclosure(b, &ub);
    if (!ddi_isfinite(&ua) || !ddi_isfinite(&ub)) {
        ddi_set_invalid(out);
        return;
    }

    /* Case 1: Proven U(a) < U(b). */
    if (ddi_strictly_less(&ua, &ub)) {
        *out = *b;
        if (b_wins) *b_wins = true;
        return;
    }
    /* Case 2: Proven U(b) < U(a). */
    if (ddi_strictly_less(&ub, &ua)) {
        *out = *a;
        return;
    }

    /* Case 3: Upper endpoints overlap within ~10^-31. Compare exact DD centers
     * m_a = a->h + a->l and m_b = b->h + b->l rigorously in 106-bit DDI so we
     * never use a 53-bit float tie-breaker and never double radii on ties. */
    DD av, bv;
    av.h = a->h; av.l = a->l;
    bv.h = b->h; bv.l = b->l;
    DDI ma, mb, cdiff, ncdiff;
    ddi_from_dd(&av, &ma);
    ddi_from_dd(&bv, &mb);
    ddi_sub(&mb, &ma, &cdiff);
    if (!ddi_isfinite(&cdiff)) {
        ddi_set_invalid(out);
        return;
    }
    double rmax = (a->rad > b->rad) ? a->rad : b->rad;

    /* Subcase 3a: Proven m_b > m_a => max(U(a), U(b)) <= m_b + max(a.rad, b.rad). */
    if (ddi_is_strictly_positive(&cdiff)) {
        out->h = mb.h;
        out->l = mb.l;
        out->rad = rmax;
        if (b_wins) *b_wins = true;
        return;
    }
    /* Subcase 3b: Proven m_a > m_b => max(U(a), U(b)) <= m_a + max(a.rad, b.rad). */
    ddi_neg(&cdiff, &ncdiff);
    if (ddi_is_strictly_positive(&ncdiff)) {
        out->h = ma.h;
        out->l = ma.l;
        out->rad = rmax;
        return;
    }
    /* Subcase 3c: Exact center equality m_a == m_b => exact U(out) == max(U(a), U(b)). */
    if (cdiff.h == 0.0 && cdiff.l == 0.0 && cdiff.rad == 0.0) {
        out->h = ma.h;
        out->l = ma.l;
        out->rad = rmax;
        if (b_wins && b->rad > a->rad) *b_wins = true;
        return;
    }
    /* Subcase 3d: |m_b - m_a| <= cdiff.rad (~10^-32). Certified enclosing hull:
     * U(b) = m_a + (m_b - m_a) + b.rad <= m_a + |m_b - m_a| + b.rad <= m_a + need_b. */
    double dm = ddi_max_abs_hi(&cdiff);
    double need_b = up_add_pos(b->rad, dm);
    if (!f64_isfinite(need_b)) {
        ddi_set_invalid(out);
        return;
    }
    out->h = ma.h;
    out->l = ma.l;
    out->rad = (a->rad > need_b) ? a->rad : need_b;
    if (b_wins && need_b > a->rad) *b_wins = true;
}

/* Certified DDI upper bound on |c|: guarantees U(out) >= max(U(c), U(-c)) = max_{x in c} |x|. */
static void ddi_abs_upper(const DDI* c, DDI* out) {
    DDI nc;
    ddi_neg(c, &nc);
    ddi_upper_max(c, &nc, out, NULL);
}

/* =============================================================================
 * 3. Direct Exact C99 Hex-Float Parser & Exact 106-Bit Decimal Parser (Zero strtod)
 * ============================================================================= */

static int hex_digit(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return 10 + (c - 'a');
    if (c >= 'A' && c <= 'F') return 10 + (c - 'A');
    return -1;
}

static bool parse_hex_f64_exact(const char* s, double* out) {
    if (!s || !*s) return false;
    bool neg = false;
    if (*s == '-') { neg = true; ++s; }
    else if (*s == '+') { ++s; }
    if (s[0] != '0' || (s[1] != 'x' && s[1] != 'X')) return false;
    s += 2;

    uint64_t mant = 0ULL;
    int mant_bits = 0;
    bool saw_digit = false;
    bool seen_dot = false;
    int64_t exp2 = 0;

    while (*s && *s != 'p' && *s != 'P') {
        if (*s == '.') {
            if (seen_dot) return false;
            seen_dot = true;
            ++s;
            continue;
        }
        int d = hex_digit(*s);
        if (d < 0) return false;
        saw_digit = true;
        for (int b = 3; b >= 0; --b) {
            uint64_t bit = (uint64_t)((d >> b) & 1);
            if (mant == 0ULL) {
                if (bit) {
                    mant = 1ULL;
                    mant_bits = 1;
                    if (seen_dot) exp2 -= 1;
                } else {
                    if (seen_dot) exp2 -= 1;
                }
            } else {
                if (mant_bits < 53) {
                    mant = (mant << 1) | bit;
                    ++mant_bits;
                    if (!seen_dot) exp2 += 1;
                } else {
                    if (bit) return false;
                    if (!seen_dot) exp2 += 1;
                }
            }
        }
        ++s;
    }
    if (!saw_digit || (*s != 'p' && *s != 'P')) return false;
    ++s;
    bool exp_neg = false;
    if (*s == '-') { exp_neg = true; ++s; }
    else if (*s == '+') { ++s; }
    if (!isdigit((unsigned char)*s)) return false;
    int64_t pexp = 0;
    while (isdigit((unsigned char)*s)) {
        if (pexp < 1000000) pexp = pexp * 10 + (*s - '0');
        ++s;
    }
    if (*s != '\0') return false;
    if (exp_neg) pexp = -pexp;

    if (mant == 0ULL) {
        *out = neg ? -0.0 : 0.0;
        return true;
    }
    int shift = 53 - mant_bits;
    mant <<= shift;
    int64_t E = exp2 + pexp;
    if (E > 1023 || E < -1022) {
        if (E < -1022 && E >= -1074) {
            int sub_shift = (int)(-1022 - E);
            if (sub_shift >= 53) return false;
            if ((mant & ((1ULL << sub_shift) - 1ULL)) != 0ULL) return false;
            uint64_t bits = (neg ? (1ULL << 63) : 0ULL) | (mant >> sub_shift);
            *out = bits_to_f64(bits);
            return true;
        }
        return false;
    }
    uint64_t biased = (uint64_t)(E + 1023);
    uint64_t bits = (neg ? (1ULL << 63) : 0ULL) | (biased << 52) | (mant & ((1ULL << 52) - 1ULL));
    *out = bits_to_f64(bits);
    return true;
}

static bool parse_decimal_ddi(const char* s, DDI* out) {
    if (!s || !*s) return false;
    bool neg = false;
    if (*s == '-') { neg = true; ++s; }
    else if (*s == '+') { ++s; }

    DDI acc, ten, dpt, prod, next_acc;
    ddi_from_f64(0.0, &acc);
    ddi_from_f64(10.0, &ten);
    bool seen_dot = false;
    bool saw_digit = false;
    int frac_digits = 0;

    while (*s && *s != 'e' && *s != 'E') {
        if (*s == '.') {
            if (seen_dot) return false;
            seen_dot = true;
            ++s;
            continue;
        }
        if (!isdigit((unsigned char)*s)) return false;
        saw_digit = true;
        ddi_from_f64((double)(*s - '0'), &dpt);
        ddi_mul(&acc, &ten, &prod);
        ddi_add(&prod, &dpt, &next_acc);
        acc = next_acc;
        if (!ddi_isfinite(&acc)) return false;
        if (seen_dot) ++frac_digits;
        ++s;
    }
    if (!saw_digit) return false;

    int exp10 = -frac_digits;
    if (*s == 'e' || *s == 'E') {
        ++s;
        bool eneg = false;
        if (*s == '-') { eneg = true; ++s; }
        else if (*s == '+') { ++s; }
        if (!isdigit((unsigned char)*s)) return false;
        int e = 0;
        while (isdigit((unsigned char)*s)) {
            if (e < 10000) e = e * 10 + (*s - '0');
            ++s;
        }
        exp10 += eneg ? -e : e;
    }
    if (*s != '\0') return false;

    if (exp10 > 0) {
        for (int i = 0; i < exp10; ++i) {
            DDI tmp;
            ddi_mul(&acc, &ten, &tmp);
            acc = tmp;
            if (!ddi_isfinite(&acc)) return false;
        }
    } else if (exp10 < 0) {
        int steps = -exp10;
        while (steps > 0) {
            int chunk = (steps > 15) ? 15 : steps;
            double p = 1.0;
            for (int k = 0; k < chunk; ++k) p *= 10.0;
            DDI den, tmp;
            ddi_from_f64(p, &den);
            if (!ddi_div_pos(&acc, &den, &tmp)) return false;
            acc = tmp;
            steps -= chunk;
        }
    }
    if (neg) ddi_neg(&acc, out);
    else *out = acc;
    return ddi_isfinite(out);
}

/* =============================================================================
 * 4. Core Certificate Structure & Rigorous 106-Bit DDI Verification Engine
 * ============================================================================= */

typedef enum {
    MODE_SPHERICAL = 0,
    MODE_PROJECTIVE = 1
} CodeMode;

typedef struct {
    CodeMode mode;
    uint32_t dim;
    uint32_t count;
    bool has_claim_hex;
    DD claim_hex;
    bool has_claim_dec;
    char claim_dec_str[128];
    bool has_baseline_dec;
    char baseline_dec_str[128];
    char table_source[256];
    DD* coords;
} CodeCert;

static void cert_free(CodeCert* c) {
    free(c->coords);
    c->coords = NULL;
}

typedef struct {
    bool ok;
    bool beat_baseline;
    bool matched_claim;
    DDI max_inner_upper;
    DDI max_inner_encl;
    uint32_t worst_i;
    uint32_t worst_j;
    uint32_t contact_edges;
    uint32_t rattlers;
    char error_msg[256];
} VerifyReport;

static void verify_code_cert(const CodeCert* cert, bool require_beat_baseline, VerifyReport* rep) {
    memset(rep, 0, sizeof(*rep));

    if (!cert || cert->dim < 2u || cert->dim > 128u || cert->count < 2u || cert->count > 4096u || !cert->coords) {
        snprintf(rep->error_msg, sizeof(rep->error_msg), "invalid dimensions or null coordinates");
        return;
    }

    const uint32_t n = cert->dim;
    const uint32_t N = cert->count;
    const double min_sq_lo = bits_to_f64(0x39B0000000000000ULL); /* 2^-100 */

    DDI* norms = (DDI*)calloc((size_t)N, sizeof(DDI));
    DDI* x_ddi = (DDI*)calloc((size_t)N * (size_t)n, sizeof(DDI));
    uint32_t* deg = (uint32_t*)calloc((size_t)N, sizeof(uint32_t));
    if (!norms || !x_ddi || !deg) {
        free(norms); free(x_ddi); free(deg);
        snprintf(rep->error_msg, sizeof(rep->error_msg), "out of memory");
        return;
    }

    /* Step 1: Rigorously enclose every vector norm ||x_i||_2 in 106-bit DDI. */
    for (uint32_t i = 0; i < N; ++i) {
        DDI sq_sum;
        ddi_from_f64(0.0, &sq_sum);
        for (uint32_t k = 0; k < n; ++k) {
            DD v = cert->coords[(size_t)i * (size_t)n + k];
            if (!f64_isfinite(v.h) || !f64_isfinite(v.l)) {
                snprintf(rep->error_msg, sizeof(rep->error_msg), "non-finite coordinate at point %u dim %u", i, k);
                goto fail;
            }
            DDI xik, sq, next_sq;
            ddi_from_dd(&v, &xik);
            x_ddi[(size_t)i * (size_t)n + k] = xik;
            ddi_mul(&xik, &xik, &sq);
            ddi_add(&sq_sum, &sq, &next_sq);
            sq_sum = next_sq;
        }
        double sq_lo = ddi_pos_lower_f64(&sq_sum);
        if (!(sq_lo > min_sq_lo)) {
            snprintf(rep->error_msg, sizeof(rep->error_msg), "degenerate/zero norm at point %u", i);
            goto fail;
        }
        if (!ddi_sqrt(&sq_sum, &norms[i])) {
            snprintf(rep->error_msg, sizeof(rep->error_msg), "ddi_sqrt failed at point %u", i);
            goto fail;
        }
    }

    /* Step 2: Rigorously enclose EVERY pairwise normalized inner product. */
    DDI global_upper, global_encl;
    ddi_from_f64(-2.0, &global_upper);
    ddi_from_f64(-2.0, &global_encl);
    bool have_any = false;
    uint32_t worst_i = 0, worst_j = 1;

    for (uint32_t i = 0; i < N; ++i) {
        const DDI* xi = x_ddi + (size_t)i * (size_t)n;
        for (uint32_t j = i + 1u; j < N; ++j) {
            const DDI* xj = x_ddi + (size_t)j * (size_t)n;
            DDI dot;
            ddi_from_f64(0.0, &dot);
            for (uint32_t k = 0; k < n; ++k) {
                DDI prod, next_dot;
                ddi_mul(&xi[k], &xj[k], &prod);
                ddi_add(&dot, &prod, &next_dot);
                dot = next_dot;
            }
            DDI denom, c_hat, pair_upper;
            ddi_mul(&norms[i], &norms[j], &denom);
            if (!ddi_div_pos(&dot, &denom, &c_hat)) {
                snprintf(rep->error_msg, sizeof(rep->error_msg), "ddi_div failed on pair (%u,%u)", i, j);
                goto fail;
            }
            if (cert->mode == MODE_PROJECTIVE) ddi_abs_upper(&c_hat, &pair_upper);
            else pair_upper = c_hat;

            if (!have_any) {
                have_any = true;
                global_upper = pair_upper;
                global_encl = c_hat;
                worst_i = i;
                worst_j = j;
            } else {
                DDI next_upper;
                bool b_wins = false;
                ddi_upper_max(&global_upper, &pair_upper, &next_upper, &b_wins);
                if (!ddi_isfinite(&next_upper)) {
                    snprintf(rep->error_msg, sizeof(rep->error_msg),
                             "non-finite upper enclosure on pair (%u,%u)", i, j);
                    goto fail;
                }
                global_upper = next_upper;
                if (b_wins) {
                    global_encl = c_hat;
                    worst_i = i;
                    worst_j = j;
                }
            }
        }
    }

    double max_approx = global_upper.h + global_upper.l;
    for (uint32_t i = 0; i < N; ++i) {
        const DDI* xi = x_ddi + (size_t)i * (size_t)n;
        double ni = norms[i].h;
        for (uint32_t j = i + 1u; j < N; ++j) {
            const DDI* xj = x_ddi + (size_t)j * (size_t)n;
            double d64 = 0.0;
            for (uint32_t k = 0; k < n; ++k) d64 += xi[k].h * xj[k].h;
            double c64 = d64 / (ni * norms[j].h);
            if (cert->mode == MODE_PROJECTIVE) c64 = f64_abs(c64);
            if (c64 >= max_approx - 1e-8) {
                ++rep->contact_edges;
                ++deg[i];
                ++deg[j];
            }
        }
    }
    for (uint32_t i = 0; i < N; ++i) {
        if (deg[i] == 0u) ++rep->rattlers;
    }

    rep->max_inner_upper = global_upper;
    rep->max_inner_encl = global_encl;
    rep->worst_i = worst_i;
    rep->worst_j = worst_j;

    /* Step 3: Verify certified upper bound <= CLAIM_UPPER_HEX / DEC (if supplied). */
    rep->matched_claim = true;
    if (cert->has_claim_hex) {
        DDI claim;
        ddi_from_dd(&cert->claim_hex, &claim);
        if (!ddi_less_or_equal(&global_upper, &claim)) {
            snprintf(rep->error_msg, sizeof(rep->error_msg),
                     "certified upper bound %.17g exceeds CLAIM_UPPER_HEX %.17g",
                     ddi_upper_f64(&global_upper),
                     cert->claim_hex.h + cert->claim_hex.l);
            rep->matched_claim = false;
            goto fail;
        }
    }
    if (cert->has_claim_dec) {
        DDI claim_d;
        if (!parse_decimal_ddi(cert->claim_dec_str, &claim_d)) {
            snprintf(rep->error_msg, sizeof(rep->error_msg), "invalid CLAIM_UPPER_DEC");
            goto fail;
        }
        if (!ddi_less_or_equal(&global_upper, &claim_d)) {
            snprintf(rep->error_msg, sizeof(rep->error_msg),
                     "certified upper bound exceeds CLAIM_UPPER_DEC %s", cert->claim_dec_str);
            rep->matched_claim = false;
            goto fail;
        }
    }

    /* Step 4: Verify strict improvement against live table baseline. */
    rep->beat_baseline = false;
    if (cert->has_baseline_dec) {
        DDI base_d;
        if (!parse_decimal_ddi(cert->baseline_dec_str, &base_d)) {
            snprintf(rep->error_msg, sizeof(rep->error_msg), "invalid TABLE_BASELINE_DEC");
            goto fail;
        }
        rep->beat_baseline = ddi_strictly_less(&global_upper, &base_d);
        if (require_beat_baseline && !rep->beat_baseline) {
            snprintf(rep->error_msg, sizeof(rep->error_msg),
                     "certified upper bound %.17g is NOT strictly < TABLE_BASELINE_DEC %s",
                     ddi_upper_f64(&global_upper),
                     cert->baseline_dec_str);
            goto fail;
        }
    } else if (require_beat_baseline) {
        snprintf(rep->error_msg, sizeof(rep->error_msg), "missing TABLE_BASELINE_DEC");
        goto fail;
    }

    rep->ok = true;
fail:
    free(norms);
    free(x_ddi);
    free(deg);
}

/* =============================================================================
 * 5. CSC1 Certificate File Parser
 * ============================================================================= */

static char* next_tok(char** p) {
    char* s = *p;
    while (*s && isspace((unsigned char)*s)) ++s;
    if (!*s) { *p = s; return NULL; }
    char* start = s;
    while (*s && !isspace((unsigned char)*s)) ++s;
    if (*s) { *s = '\0'; ++s; }
    *p = s;
    return start;
}

static bool parse_csc1_file(const char* path, CodeCert* out, char* err, size_t err_cap) {
    memset(out, 0, sizeof(*out));
    FILE* fp = fopen(path, "r");
    if (!fp) {
        snprintf(err, err_cap, "cannot open file: %s", path);
        return false;
    }

    char line[32768];
    bool saw_magic = false;
    bool in_coords = false;
    uint32_t row_idx = 0;

    while (fgets(line, sizeof(line), fp)) {
        size_t len = strlen(line);
        if (len == sizeof(line) - 1u && line[len - 1u] != '\n' && !feof(fp)) {
            snprintf(err, err_cap, "input line exceeds %zu-byte buffer", sizeof(line) - 1u);
            cert_free(out);
            fclose(fp);
            return false;
        }
        while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r')) line[--len] = '\0';
        char* p = line;
        while (*p && isspace((unsigned char)*p)) ++p;
        if (*p == '\0' || *p == '#') continue;

        if (!saw_magic) {
            if (strcmp(p, "CSC1") != 0) {
                snprintf(err, err_cap, "missing CSC1 magic header");
                fclose(fp);
                return false;
            }
            saw_magic = true;
            continue;
        }

        if (!in_coords) {
            char* key = next_tok(&p);
            if (!key) continue;
            if (strcmp(key, "MODE") == 0) {
                char* v = next_tok(&p);
                if (!v) { snprintf(err, err_cap, "missing MODE value"); fclose(fp); return false; }
                if (strcmp(v, "SPHERICAL") == 0) out->mode = MODE_SPHERICAL;
                else if (strcmp(v, "PROJECTIVE") == 0) out->mode = MODE_PROJECTIVE;
                else { snprintf(err, err_cap, "unknown MODE: %s", v); fclose(fp); return false; }
            } else if (strcmp(key, "DIM") == 0) {
                char* v = next_tok(&p);
                if (!v || !isdigit((unsigned char)*v)) { snprintf(err, err_cap, "missing DIM"); fclose(fp); return false; }
                char* end = NULL;
                unsigned long d = strtoul(v, &end, 10);
                if (!end || *end != '\0' || d < 2UL || d > 128UL) { snprintf(err, err_cap, "invalid DIM %s", v); fclose(fp); return false; }
                out->dim = (uint32_t)d;
            } else if (strcmp(key, "COUNT") == 0) {
                char* v = next_tok(&p);
                if (!v || !isdigit((unsigned char)*v)) { snprintf(err, err_cap, "missing COUNT"); fclose(fp); return false; }
                char* end = NULL;
                unsigned long n = strtoul(v, &end, 10);
                if (!end || *end != '\0' || n < 2UL || n > 4096UL) { snprintf(err, err_cap, "invalid COUNT %s", v); fclose(fp); return false; }
                out->count = (uint32_t)n;
            } else if (strcmp(key, "CLAIM_UPPER_HEX") == 0) {
                char* h = next_tok(&p);
                char* l = next_tok(&p);
                if (!h || !l || !parse_hex_f64_exact(h, &out->claim_hex.h) || !parse_hex_f64_exact(l, &out->claim_hex.l)) {
                    snprintf(err, err_cap, "invalid CLAIM_UPPER_HEX");
                    fclose(fp);
                    return false;
                }
                out->has_claim_hex = true;
            } else if (strcmp(key, "CLAIM_UPPER_DEC") == 0) {
                char* v = next_tok(&p);
                if (!v) { snprintf(err, err_cap, "missing CLAIM_UPPER_DEC"); fclose(fp); return false; }
                snprintf(out->claim_dec_str, sizeof(out->claim_dec_str), "%s", v);
                out->has_claim_dec = true;
            } else if (strcmp(key, "TABLE_BASELINE_DEC") == 0) {
                char* v = next_tok(&p);
                if (!v) { snprintf(err, err_cap, "missing TABLE_BASELINE_DEC"); fclose(fp); return false; }
                snprintf(out->baseline_dec_str, sizeof(out->baseline_dec_str), "%s", v);
                out->has_baseline_dec = true;
            } else if (strcmp(key, "TABLE_SOURCE") == 0) {
                while (*p && isspace((unsigned char)*p)) ++p;
                snprintf(out->table_source, sizeof(out->table_source), "%s", p);
            } else if (strcmp(key, "COORDS_DD_HEX") == 0) {
                if (out->dim < 2u || out->count < 2u) {
                    snprintf(err, err_cap, "COORDS_DD_HEX before valid DIM/COUNT");
                    fclose(fp);
                    return false;
                }
                out->coords = (DD*)calloc((size_t)out->count * (size_t)out->dim, sizeof(DD));
                if (!out->coords) { snprintf(err, err_cap, "OOM"); fclose(fp); return false; }
                in_coords = true;
            } else {
                snprintf(err, err_cap, "unknown header key: %s", key);
                fclose(fp);
                return false;
            }
        } else {
            if (strcmp(p, "END_CSC1") == 0) {
                in_coords = false;
                break;
            }
            if (row_idx >= out->count) {
                snprintf(err, err_cap, "too many coordinate rows (expected %u)", out->count);
                cert_free(out);
                fclose(fp);
                return false;
            }
            for (uint32_t k = 0; k < out->dim; ++k) {
                char* th = next_tok(&p);
                char* tl = next_tok(&p);
                if (!th || !tl) {
                    snprintf(err, err_cap, "truncated coordinate row %u at dim %u", row_idx, k);
                    cert_free(out);
                    fclose(fp);
                    return false;
                }
                DD val;
                if (!parse_hex_f64_exact(th, &val.h) || !parse_hex_f64_exact(tl, &val.l)) {
                    snprintf(err, err_cap, "invalid hex-float at row %u dim %u", row_idx, k);
                    cert_free(out);
                    fclose(fp);
                    return false;
                }
                out->coords[(size_t)row_idx * (size_t)out->dim + k] = val;
            }
            if (next_tok(&p) != NULL) {
                snprintf(err, err_cap, "extra trailing tokens at row %u", row_idx);
                cert_free(out);
                fclose(fp);
                return false;
            }
            ++row_idx;
        }
    }
    fclose(fp);

    if (!saw_magic || !out->coords || row_idx != out->count) {
        snprintf(err, err_cap, "incomplete certificate: got %u of %u rows", row_idx, out->count);
        cert_free(out);
        return false;
    }
    return true;
}

/* =============================================================================
 * 6. Built-In Exact Soundness Controls & 4/4 Active Tamper-Rejection Suite
 * ============================================================================= */

static void exact_dd_phi(DD* out) {
    DDI five, one, two, s5, num, phi;
    ddi_from_f64(5.0, &five);
    ddi_from_f64(1.0, &one);
    ddi_from_f64(2.0, &two);
    (void)ddi_sqrt(&five, &s5);
    ddi_add(&one, &s5, &num);
    (void)ddi_div_pos(&num, &two, &phi);
    out->h = phi.h;
    out->l = phi.l;
}

static void build_icosahedron_12_r3(CodeCert* c) {
    memset(c, 0, sizeof(*c));
    c->mode = MODE_SPHERICAL;
    c->dim = 3u;
    c->count = 12u;
    c->coords = (DD*)calloc(12u * 3u, sizeof(DD));
    DD phi, nphi, one, none, zero;
    exact_dd_phi(&phi);
    nphi.h = -phi.h; nphi.l = -phi.l;
    one.h = 1.0; one.l = 0.0;
    none.h = -1.0; none.l = 0.0;
    zero.h = 0.0; zero.l = 0.0;
    const DD pts[12][3] = {
        {zero,  one,  phi}, {zero,  one, nphi}, {zero, none,  phi}, {zero, none, nphi},
        { one,  phi, zero}, { one, nphi, zero}, {none,  phi, zero}, {none, nphi, zero},
        { phi, zero,  one}, {nphi, zero,  one}, { phi, zero, none}, {nphi, zero, none}
    };
    for (uint32_t i = 0; i < 12u; ++i) {
        for (uint32_t k = 0; k < 3u; ++k) c->coords[i * 3u + k] = pts[i][k];
    }
}

static void build_projective_6_r3(CodeCert* c) {
    memset(c, 0, sizeof(*c));
    c->mode = MODE_PROJECTIVE;
    c->dim = 3u;
    c->count = 6u;
    c->coords = (DD*)calloc(6u * 3u, sizeof(DD));
    DD phi, nphi, one, zero;
    exact_dd_phi(&phi);
    nphi.h = -phi.h; nphi.l = -phi.l;
    one.h = 1.0; one.l = 0.0;
    zero.h = 0.0; zero.l = 0.0;
    const DD pts[6][3] = {
        {zero, one,  phi}, {zero, one, nphi},
        { one,  phi, zero}, { one, nphi, zero},
        { phi, zero, one}, {nphi, zero, one}
    };
    for (uint32_t i = 0; i < 6u; ++i) {
        for (uint32_t k = 0; k < 3u; ++k) c->coords[i * 3u + k] = pts[i][k];
    }
}

static void build_e8_240_r8(CodeCert* c) {
    memset(c, 0, sizeof(*c));
    c->mode = MODE_SPHERICAL;
    c->dim = 8u;
    c->count = 240u;
    c->coords = (DD*)calloc(240u * 8u, sizeof(DD));
    uint32_t idx = 0;
    for (uint32_t i = 0; i < 8u; ++i) {
        for (uint32_t j = i + 1u; j < 8u; ++j) {
            for (int si = -1; si <= 1; si += 2) {
                for (int sj = -1; sj <= 1; sj += 2) {
                    c->coords[idx * 8u + i].h = (double)si;
                    c->coords[idx * 8u + j].h = (double)sj;
                    ++idx;
                }
            }
        }
    }
    for (uint32_t mask = 0; mask < 256u; ++mask) {
        uint32_t pop = 0;
        for (uint32_t b = 0; b < 8u; ++b) pop += (mask >> b) & 1u;
        if ((pop & 1u) != 0u) continue;
        for (uint32_t b = 0; b < 8u; ++b) {
            c->coords[idx * 8u + b].h = ((mask >> b) & 1u) ? -0.5 : 0.5;
        }
        ++idx;
    }
}

static int run_soundness_controls(void) {
    int fails = 0;
    DDI five, one, s5, inv_sqrt5;
    ddi_from_f64(5.0, &five);
    ddi_from_f64(1.0, &one);
    if (!ddi_sqrt(&five, &s5) || !ddi_div_pos(&one, &s5, &inv_sqrt5)) {
        printf("[FAIL] exact 1/sqrt(5) setup\n");
        return 1;
    }

    /* Control 1: 12 icosahedron points in R^3, exact cos = 1/sqrt(5) */
    {
        CodeCert c;
        VerifyReport r;
        DDI diff;
        build_icosahedron_12_r3(&c);
        verify_code_cert(&c, false, &r);
        ddi_sub(&r.max_inner_upper, &inv_sqrt5, &diff);
        double err = ddi_max_abs_hi(&diff);
        bool pass = r.ok && err < 1e-28 && r.contact_edges == 30u && r.rattlers == 0u;
        if (!pass) ++fails;
        printf("[%s] soundness_icosahedron_12_R3   upper=%.17g err_vs_inv_sqrt5=%.3e edges=%u rattlers=%u\n",
               pass ? "PASS" : "FAIL",
               r.max_inner_upper.h + r.max_inner_upper.l, err, r.contact_edges, r.rattlers);
        cert_free(&c);
    }

    /* Control 2: 240 E_8 roots in R^8, exact cos = 1/2 */
    {
        CodeCert c;
        VerifyReport r;
        DDI half, diff;
        build_e8_240_r8(&c);
        verify_code_cert(&c, false, &r);
        ddi_from_f64(0.5, &half);
        ddi_sub(&r.max_inner_upper, &half, &diff);
        double err = ddi_max_abs_hi(&diff);
        bool pass = r.ok && err < 1e-29 && r.contact_edges == 6720u && r.rattlers == 0u;
        if (!pass) ++fails;
        printf("[%s] soundness_E8_240_R8           upper=%.17g err_vs_0.5=%.3e edges=%u rattlers=%u\n",
               pass ? "PASS" : "FAIL",
               r.max_inner_upper.h + r.max_inner_upper.l, err, r.contact_edges, r.rattlers);
        cert_free(&c);
    }

    /* Control 3: 6 projective lines in R^3, exact |cos| = 1/sqrt(5) */
    {
        CodeCert c;
        VerifyReport r;
        DDI diff;
        build_projective_6_r3(&c);
        verify_code_cert(&c, false, &r);
        ddi_sub(&r.max_inner_upper, &inv_sqrt5, &diff);
        double err = ddi_max_abs_hi(&diff);
        bool pass = r.ok && err < 1e-28 && r.contact_edges == 15u && r.rattlers == 0u;
        if (!pass) ++fails;
        printf("[%s] soundness_projective_6_R3     upper=%.17g err_vs_inv_sqrt5=%.3e edges=%u rattlers=%u\n",
               pass ? "PASS" : "FAIL",
               r.max_inner_upper.h + r.max_inner_upper.l, err, r.contact_edges, r.rattlers);
        cert_free(&c);
    }

    return fails;
}

static int run_tamper_tests(void) {
    int fails = 0;

    /* Tamper 1: Perturb one icosahedron vertex by 1e-12 toward neighbor -> MUST REJECT vs 1/sqrt(5) */
    {
        CodeCert c;
        VerifyReport r;
        build_icosahedron_12_r3(&c);
        c.coords[0].h = 1e-12;
        c.coords[0].l = 0.0;
        snprintf(c.baseline_dec_str, sizeof(c.baseline_dec_str), "0.44721359549995793928183473374626");
        c.has_baseline_dec = true;
        verify_code_cert(&c, true, &r);
        bool rejected = !r.ok && !r.beat_baseline;
        if (!rejected) ++fails;
        printf("[%s] tamper_1_coord_perturbation_1e-12  rejected=%d msg=%s\n",
               rejected ? "PASS" : "FAIL", rejected ? 1 : 0, r.error_msg);
        cert_free(&c);
    }

    /* Tamper 2: Antipodal collision in PROJECTIVE mode (dot = -1.0, |dot| = 1.0!) -> MUST REJECT */
    {
        CodeCert c;
        VerifyReport r;
        build_projective_6_r3(&c);
        c.coords[5u * 3u + 0].h = -c.coords[0].h; c.coords[5u * 3u + 0].l = -c.coords[0].l;
        c.coords[5u * 3u + 1].h = -c.coords[1].h; c.coords[5u * 3u + 1].l = -c.coords[1].l;
        c.coords[5u * 3u + 2].h = -c.coords[2].h; c.coords[5u * 3u + 2].l = -c.coords[2].l;
        snprintf(c.baseline_dec_str, sizeof(c.baseline_dec_str), "0.5");
        c.has_baseline_dec = true;
        verify_code_cert(&c, true, &r);
        bool rejected = !r.ok && (r.max_inner_upper.h > 0.999999);
        if (!rejected) ++fails;
        printf("[%s] tamper_2_projective_antipodal      rejected=%d upper=%.6f\n",
               rejected ? "PASS" : "FAIL", rejected ? 1 : 0, r.max_inner_upper.h);
        cert_free(&c);
    }

    /* Tamper 3: Zero / degenerate vector injection -> MUST REJECT */
    {
        CodeCert c;
        VerifyReport r;
        build_icosahedron_12_r3(&c);
        c.coords[3u * 3u + 0].h = 0.0; c.coords[3u * 3u + 0].l = 0.0;
        c.coords[3u * 3u + 1].h = 0.0; c.coords[3u * 3u + 1].l = 0.0;
        c.coords[3u * 3u + 2].h = 0.0; c.coords[3u * 3u + 2].l = 0.0;
        verify_code_cert(&c, false, &r);
        bool rejected = !r.ok;
        if (!rejected) ++fails;
        printf("[%s] tamper_3_zero_vector_rejected      rejected=%d msg=%s\n",
               rejected ? "PASS" : "FAIL", rejected ? 1 : 0, r.error_msg);
        cert_free(&c);
    }

    /* Tamper 4: Sub-106-bit forged CLAIM_UPPER_HEX (1e-26 below true 1/2 on E_8) & bad hex parser */
    {
        CodeCert c;
        VerifyReport r;
        build_e8_240_r8(&c);
        c.has_claim_hex = true;
        c.claim_hex.h = 0.5;
        c.claim_hex.l = -1e-26;
        verify_code_cert(&c, false, &r);
        double bad_v = 0.0;
        bool bad_hex_rejected = !parse_hex_f64_exact("0x1.fffffffffffff8p+0", &bad_v) &&
                                !parse_hex_f64_exact("nan", &bad_v) &&
                                !parse_hex_f64_exact("0x1p+2000", &bad_v);
        bool rejected = (!r.ok) && bad_hex_rejected;
        if (!rejected) ++fails;
        printf("[%s] tamper_4_forged_dd_claim_&_hex     rejected=%d bad_hex=%d msg=%s\n",
               rejected ? "PASS" : "FAIL", (!r.ok) ? 1 : 0, bad_hex_rejected ? 1 : 0, r.error_msg);
        cert_free(&c);
    }

    /* Tamper 5: Adversarial opposite-sign limb divisor (1 / ((1 - 2^-54) +- (1 - 2^-53))
     * and 1 / ((1 - 2^-54) +- (1 - 2^-52))) — verifies ddi_div_pos NEVER overestimates
     * the denominator lower bound. */
    {
        DDI one, b1, q1, b2, q2;
        ddi_from_f64(1.0, &one);
        double eps54 = bits_to_f64(0x3C90000000000000ULL); /* 2^-54 */
        double eps53 = bits_to_f64(0x3CA0000000000000ULL); /* 2^-53 */
        double eps52 = bits_to_f64(0x3CB0000000000000ULL); /* 2^-52 */
        b1.h = 1.0; b1.l = -eps54; b1.rad = 1.0 - eps53;
        bool b1_safe_reject = !ddi_div_pos(&one, &b1, &q1);

        b2.h = 1.0; b2.l = -eps54; b2.rad = 1.0 - eps52; /* exact lower endpoint = 3 * 2^-54 */
        bool b2_ok = ddi_div_pos(&one, &b2, &q2);
        double exact_hi_lb = bits_to_f64(0x4350000000000000ULL) / 3.0; /* 2^54 / 3 */
        double q2_hi = ddi_upper_f64(&q2);
        bool b2_encloses = b2_ok && (q2_hi >= exact_hi_lb);
        bool pass = b1_safe_reject && b2_encloses;
        if (!pass) ++fails;
        printf("[%s] tamper_5_adversarial_ddi_div       safe_reject=%d encloses_2p54_div3=%d q2_hi=%.6e\n",
               pass ? "PASS" : "FAIL", b1_safe_reject ? 1 : 0, b2_encloses ? 1 : 0, q2_hi);
    }

    /* Tamper 6: Sub-53-bit overlapping-interval max-reduction test — A and B tie
     * identically in 53-bit float (0.5 + l + rad == 0.5), yet U(B) > mid > U(A);
     * ddi_upper_max MUST cover U(B) and reject any claim strictly below U(B). */
    {
        double e75 = bits_to_f64(0x3B40000000000000ULL); /* 2^-75 */
        double e76 = bits_to_f64(0x3B30000000000000ULL); /* 2^-76 */
        double e80 = bits_to_f64(0x3AF0000000000000ULL); /* 2^-80 */
        DDI a, b, m, mid_claim;
        a.h = 0.5; a.l = 0.0; a.rad = e80;
        b.h = 0.5; b.l = e75; b.rad = e80;
        bool b_wins = false;
        ddi_upper_max(&a, &b, &m, &b_wins);
        mid_claim.h = 0.5; mid_claim.l = e76; mid_claim.rad = 0.0;
        bool rejected_mid = !ddi_strictly_less(&m, &mid_claim) && !ddi_less_or_equal(&m, &mid_claim);
        bool pass = b_wins && rejected_mid;
        if (!pass) ++fails;
        printf("[%s] tamper_6_sub53_overlap_max_upper   b_wins=%d mid_claim_rejected=%d\n",
               pass ? "PASS" : "FAIL", b_wins ? 1 : 0, rejected_mid ? 1 : 0);
    }

    return fails;
}

/* =============================================================================
 * 7. Main Entry Point
 * ============================================================================= */

static void print_usage(const char* argv0) {
    printf("Usage:\n");
    printf("  %s --soundness-test\n", argv0);
    printf("  %s --tamper-test\n", argv0);
    printf("  %s [--require-beat] <cert.csc1> [cert2.csc1 ...]\n", argv0);
}

int main(int argc, char** argv) {
    if (argc < 2) {
        print_usage(argv[0]);
        return 1;
    }

    bool do_soundness = false;
    bool do_tamper = false;
    bool require_beat = false;
    int file_start = 1;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--soundness-test") == 0) {
            do_soundness = true;
            file_start = i + 1;
        } else if (strcmp(argv[i], "--tamper-test") == 0) {
            do_tamper = true;
            file_start = i + 1;
        } else if (strcmp(argv[i], "--require-beat") == 0) {
            require_beat = true;
            file_start = i + 1;
        } else if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            print_usage(argv[0]);
            return 0;
        } else {
            file_start = i;
            break;
        }
    }

    int total_fails = 0;
    if (do_soundness) {
        printf("=== Calistra Zero-Trust C11 Soundness Controls ===\n");
        total_fails += run_soundness_controls();
    }
    if (do_tamper) {
        printf("=== Calistra Zero-Trust C11 Tamper-Rejection Suite (6/6) ===\n");
        total_fails += run_tamper_tests();
    }

    int checked = 0;
    for (int i = file_start; i < argc; ++i) {
        if (argv[i][0] == '-') continue;
        ++checked;
        CodeCert cert;
        char err[256] = {0};
        if (!parse_csc1_file(argv[i], &cert, err, sizeof(err))) {
            printf("[FAIL] %s parse error: %s\n", argv[i], err);
            ++total_fails;
            continue;
        }
        VerifyReport rep;
        verify_code_cert(&cert, require_beat, &rep);
        if (rep.ok) {
            printf("[CERTIFIED] %s mode=%s n=%u N=%u upper=%.17g (hex=%a %a rad=%.3e) worst=(%u,%u) edges=%u rattlers=%u beat_baseline=%d",
                   argv[i],
                   cert.mode == MODE_PROJECTIVE ? "PROJECTIVE" : "SPHERICAL",
                   cert.dim, cert.count,
                   ddi_upper_f64(&rep.max_inner_upper),
                   rep.max_inner_upper.h, rep.max_inner_upper.l, rep.max_inner_upper.rad,
                   rep.worst_i, rep.worst_j, rep.contact_edges, rep.rattlers,
                   rep.beat_baseline ? 1 : 0);
            if (cert.has_baseline_dec) {
                printf(" baseline=%s", cert.baseline_dec_str);
            }
            printf("\n");
        } else {
            printf("[FAIL] %s: %s\n", argv[i], rep.error_msg);
            ++total_fails;
        }
        cert_free(&cert);
    }

    if (!do_soundness && !do_tamper && checked == 0) {
        print_usage(argv[0]);
        return 1;
    }

    if (total_fails == 0) {
        printf("VERDICT: PASS (0 failures)\n");
        return 0;
    }
    printf("VERDICT: FAIL (%d failures)\n", total_fails);
    return 1;
}
