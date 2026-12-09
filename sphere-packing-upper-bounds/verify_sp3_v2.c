/*
 * Standalone Zero-Dependency ISO C11 Independent Verifier for
 * Multi-Shell Cohn-de Laat-Salmon 3-Point Sphere Packing Upper Bounds
 * (calistra-sp3-cds-v1).
 *
 * Compile with ANY strict ISO C11 compiler (zero external libraries beyond -lm):
 *   cnc-cc -std=c11 -pedantic-errors -Wall -Wextra -Werror sp3_c11_verifier.c -lm -o sp3_c11_verify
 *
 * Independently proves from scratch (zero trust in the solver):
 *   1. Exact Arbitrary-Precision BigInt Fraction-Free Bareiss L*D*L^T PD proof
 *      of Q0, Q1, G0_aug, G_1..G_{d_ang} (ZERO floating-point!).
 *   2. Exact IEEE-754 FE_DOWNWARD / FE_UPWARD outward-interval Laguerre-Fourier
 *      reconstruction: pHat(s) = v^T Q0 v + s w^T Q1 w >= 0 on [0, inf),
 *      p_k = (-1)^k pHat_k, pHat(0) > 0.
 *   3. Outward-interval 1D Pair proof on ALL v in [1, +inf):
 *      - Adaptive branch-and-bound on [1, v_cut] for f(s0*v) + 2*K(0,v) + K(v,v) <= 0
 *      - Exact Mobius-Bernstein proof of p(s) <= 0 on ALL [s_cut, +inf)
 *      - Analytic tail proof of 2*K(0,v) + K(v,v) <= 0 on ALL [v_cut, +inf).
 *   4. Outward-interval 3D Cyclic Triangle proof on ALL {T >= 1, u >= 1, -1 <= t <= 1/(2u)}:
 *      - Region 1: 3D B&B on [1, T_max] x [1, u_max] x [0, 1]
 *      - Region 2: 2D B&B on [1, T_max] x [u_max, +inf) (sub-cases 2a & 2b)
 *      - Region 3: 2D monotone-envelope B&B on [T_max, +inf) x [1, u_max]
 *      - Region 4: 1D monotone-envelope B&B on [T_max, +inf) x [u_max, +inf).
 *   5. Strict outward-rounded final density upper bound Delta_n + 6/6 tamper rejection!
 */

#include <ctype.h>
#include <fenv.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#pragma STDC FENV_ACCESS ON

static double wall_sec(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

/* ============================================================================
 * 1. Exact Arbitrary-Precision Signed BigInt (Base 2^30) for Exact PD Proofs
 * ============================================================================ */
#define BI_BITS 30u
#define BI_BASE ((uint32_t)1u << BI_BITS)
#define BI_MASK (BI_BASE - 1u)

typedef struct {
    int sign; /* -1, 0, +1 */
    size_t len;
    size_t cap;
    uint32_t *d;
} BigInt;

static void bi_init(BigInt *a) {
    a->sign = 0; a->len = 0; a->cap = 0; a->d = NULL;
}
static void bi_free(BigInt *a) {
    free(a->d); a->d = NULL; a->len = a->cap = 0; a->sign = 0;
}
static void bi_reserve(BigInt *a, size_t n) {
    if (n <= a->cap) return;
    size_t nc = a->cap ? a->cap * 2u : 8u;
    while (nc < n) nc *= 2u;
    uint32_t *p = (uint32_t *)realloc(a->d, nc * sizeof(uint32_t));
    if (!p) { fprintf(stderr, "OOM BigInt\n"); exit(3); }
    a->d = p; a->cap = nc;
}
static void bi_trim(BigInt *a) {
    while (a->len > 0 && a->d[a->len - 1] == 0) a->len--;
    if (a->len == 0) a->sign = 0;
}
static void bi_copy(BigInt *dst, const BigInt *src) {
    if (dst == src) return;
    bi_reserve(dst, src->len);
    if (src->len) memcpy(dst->d, src->d, src->len * sizeof(uint32_t));
    dst->len = src->len;
    dst->sign = src->sign;
}
static void bi_set_i64(BigInt *a, int64_t v) {
    if (v == 0) { a->len = 0; a->sign = 0; return; }
    uint64_t u;
    if (v < 0) { a->sign = -1; u = (uint64_t)(-(v + 1)) + 1u; }
    else { a->sign = 1; u = (uint64_t)v; }
    bi_reserve(a, 3u);
    a->len = 0;
    while (u > 0) { a->d[a->len++] = (uint32_t)(u & BI_MASK); u >>= BI_BITS; }
}
static void bi_shl(BigInt *a, int bits) {
    if (a->sign == 0 || bits <= 0) return;
    size_t w = (size_t)(bits / (int)BI_BITS);
    unsigned r = (unsigned)(bits % (int)BI_BITS);
    size_t old = a->len;
    bi_reserve(a, old + w + 2u);
    if (r == 0) {
        memmove(a->d + w, a->d, old * sizeof(uint32_t));
        memset(a->d, 0, w * sizeof(uint32_t));
        a->len = old + w;
    } else {
        uint64_t carry = 0;
        for (size_t i = old; i > 0; --i) {
            uint64_t cur = ((uint64_t)a->d[i - 1] << r);
            if (i == old) {
                a->d[i + w] = (uint32_t)(cur >> BI_BITS);
            } else {
                a->d[i + w] |= (uint32_t)(cur >> BI_BITS);
            }
            a->d[i - 1 + w] = (uint32_t)(cur & BI_MASK);
        }
        (void)carry;
        memset(a->d, 0, w * sizeof(uint32_t));
        a->len = old + w + 1u;
    }
    bi_trim(a);
}
static int bi_cmp_abs(const BigInt *a, const BigInt *b) {
    if (a->len != b->len) return (a->len < b->len) ? -1 : 1;
    for (size_t i = a->len; i > 0; --i) {
        if (a->d[i - 1] != b->d[i - 1]) return (a->d[i - 1] < b->d[i - 1]) ? -1 : 1;
    }
    return 0;
}
static void bi_add_abs(BigInt *out, const BigInt *a, const BigInt *b) {
    size_t n = (a->len > b->len) ? a->len : b->len;
    bi_reserve(out, n + 1u);
    uint64_t c = 0;
    for (size_t i = 0; i < n; ++i) {
        uint64_t s = c + (i < a->len ? a->d[i] : 0u) + (i < b->len ? b->d[i] : 0u);
        out->d[i] = (uint32_t)(s & BI_MASK);
        c = s >> BI_BITS;
    }
    out->len = n;
    if (c) out->d[out->len++] = (uint32_t)c;
}
static void bi_sub_abs(BigInt *out, const BigInt *a, const BigInt *b) {
    /* requires |a| >= |b| */
    bi_reserve(out, a->len);
    int64_t borrow = 0;
    for (size_t i = 0; i < a->len; ++i) {
        int64_t diff = (int64_t)a->d[i] - (i < b->len ? (int64_t)b->d[i] : 0) - borrow;
        if (diff < 0) { diff += (int64_t)BI_BASE; borrow = 1; } else borrow = 0;
        out->d[i] = (uint32_t)diff;
    }
    out->len = a->len;
    bi_trim(out);
}
static void bi_add_signed(BigInt *out, const BigInt *a, const BigInt *b, int b_sign_mul) {
    int sb = b->sign * b_sign_mul;
    if (a->sign == 0) { bi_copy(out, b); out->sign = sb; return; }
    if (sb == 0) { bi_copy(out, a); return; }
    BigInt tmp; bi_init(&tmp);
    if (a->sign == sb) {
        bi_add_abs(&tmp, a, b);
        tmp.sign = a->sign;
    } else {
        int cmp = bi_cmp_abs(a, b);
        if (cmp == 0) { tmp.sign = 0; tmp.len = 0; }
        else if (cmp > 0) { bi_sub_abs(&tmp, a, b); tmp.sign = a->sign; }
        else { bi_sub_abs(&tmp, b, a); tmp.sign = sb; }
    }
    bi_trim(&tmp);
    bi_copy(out, &tmp);
    bi_free(&tmp);
}
static void bi_mul(BigInt *out, const BigInt *a, const BigInt *b) {
    if (a->sign == 0 || b->sign == 0) { out->sign = 0; out->len = 0; return; }
    size_t n = a->len + b->len;
    uint32_t *res = (uint32_t *)calloc(n, sizeof(uint32_t));
    if (!res) { fprintf(stderr, "OOM mul\n"); exit(3); }
    for (size_t i = 0; i < a->len; ++i) {
        uint64_t ai = a->d[i];
        uint64_t carry = 0;
        for (size_t j = 0; j < b->len; ++j) {
            uint64_t cur = res[i + j] + ai * (uint64_t)b->d[j] + carry;
            res[i + j] = (uint32_t)(cur & BI_MASK);
            carry = cur >> BI_BITS;
        }
        res[i + b->len] = (uint32_t)(res[i + b->len] + carry);
    }
    free(out->d);
    out->d = res; out->len = n; out->cap = n;
    out->sign = a->sign * b->sign;
    bi_trim(out);
}
static void bi_divexact(BigInt *q, const BigInt *a, const BigInt *b) {
    /* Exact division a / b assuming b != 0 divides a exactly (Bareiss invariant!). */
    if (a->sign == 0) { q->sign = 0; q->len = 0; return; }
    int qsign = a->sign * b->sign;
    int cmp = bi_cmp_abs(a, b);
    if (cmp == 0) { bi_set_i64(q, qsign); return; }
    if (cmp < 0) { fprintf(stderr, "Bareiss non-exact div!\n"); exit(4); }

    /* Knuth Algorithm D (base 2^30) */
    size_t n = b->len;
    size_t m = a->len - n;
    if (n == 1) {
        uint64_t d = b->d[0];
        bi_reserve(q, a->len);
        uint64_t rem = 0;
        for (size_t i = a->len; i > 0; --i) {
            uint64_t cur = (rem << BI_BITS) | a->d[i - 1];
            q->d[i - 1] = (uint32_t)(cur / d);
            rem = cur % d;
        }
        if (rem != 0) { fprintf(stderr, "Bareiss rem!=0 (n=1)\n"); exit(4); }
        q->len = a->len; q->sign = qsign; bi_trim(q);
        return;
    }
    unsigned sh = 0;
    uint32_t top = b->d[n - 1];
    while ((top << sh) < (BI_BASE >> 1)) sh++;
    BigInt u, v; bi_init(&u); bi_init(&v);
    bi_copy(&u, a); u.sign = 1;
    bi_copy(&v, b); v.sign = 1;
    if (sh > 0) { bi_shl(&u, (int)sh); bi_shl(&v, (int)sh); }
    bi_reserve(&u, a->len + 2u);
    while (u.len <= m + n) u.d[u.len++] = 0;
    bi_reserve(q, m + 1u);
    memset(q->d, 0, (m + 1u) * sizeof(uint32_t));
    q->len = m + 1u;

    uint64_t vn1 = v.d[n - 1], vn2 = v.d[n - 2];
    for (size_t j = m + 1u; j > 0; --j) {
        size_t jj = j - 1u;
        uint64_t u2 = ((uint64_t)u.d[jj + n] << BI_BITS) | u.d[jj + n - 1];
        uint64_t qhat = u2 / vn1;
        uint64_t rhat = u2 % vn1;
        if (qhat >= BI_BASE) { qhat = BI_BASE - 1u; rhat += vn1; }
        while (rhat < BI_BASE && qhat * vn2 > ((rhat << BI_BITS) | u.d[jj + n - 2])) {
            qhat--; rhat += vn1;
        }
        int64_t borrow = 0;
        for (size_t i = 0; i < n; ++i) {
            uint64_t p = qhat * (uint64_t)v.d[i];
            int64_t sub = (int64_t)u.d[jj + i] - (int64_t)(p & BI_MASK) - borrow;
            u.d[jj + i] = (uint32_t)(sub & (int64_t)BI_MASK);
            borrow = (int64_t)(p >> BI_BITS) - (sub >> BI_BITS);
        }
        int64_t sub_top = (int64_t)u.d[jj + n] - borrow;
        if (sub_top < 0) {
            qhat--;
            uint64_t carry = 0;
            for (size_t i = 0; i < n; ++i) {
                uint64_t s = (uint64_t)u.d[jj + i] + v.d[i] + carry;
                u.d[jj + i] = (uint32_t)(s & BI_MASK);
                carry = s >> BI_BITS;
            }
            sub_top += (int64_t)carry;
        }
        u.d[jj + n] = (uint32_t)sub_top;
        q->d[jj] = (uint32_t)qhat;
    }
    u.len = n; bi_trim(&u);
    if (u.len != 0) { fprintf(stderr, "Bareiss rem!=0\n"); exit(4); }
    q->sign = qsign; bi_trim(q);
    bi_free(&u); bi_free(&v);
}

static void decompose_double(double x, int64_t *sig, int *exp_out) {
    if (x == 0.0 || !isfinite(x)) { *sig = 0; *exp_out = 0; return; }
    int e = 0;
    double m = frexp(x, &e);
    int64_t s = (int64_t)ldexp(m, 53);
    int ex = e - 53;
    while (s != 0 && (s & 1) == 0) { s /= 2; ex++; }
    *sig = s; *exp_out = ex;
}

static bool verify_dd_matrix_pd_bigint(uint32_t n, const double *hi, const double *lo, uint32_t *fail_piv) {
    *fail_piv = 0u;
    if (n == 0u) return true;
    int min_exp = 0;
    for (uint32_t i = 0; i < n; ++i) {
        for (uint32_t j = i; j < n; ++j) {
            double h = hi[(size_t)i * n + j], l = lo[(size_t)i * n + j];
            if (!isfinite(h) || !isfinite(l)) return false;
            int64_t sh, sl; int eh, el;
            decompose_double(h, &sh, &eh);
            decompose_double(l, &sl, &el);
            if (sh != 0 && eh < min_exp) min_exp = eh;
            if (sl != 0 && el < min_exp) min_exp = el;
        }
    }
    int scale = (min_exp < 0) ? -min_exp : 0;
    size_t nn = (size_t)n * n;
    BigInt *M = (BigInt *)malloc(nn * sizeof(BigInt));
    for (size_t idx = 0; idx < nn; ++idx) bi_init(&M[idx]);
    for (uint32_t i = 0; i < n; ++i) {
        for (uint32_t j = i; j < n; ++j) {
            int64_t sh, sl; int eh, el;
            decompose_double(hi[(size_t)i * n + j], &sh, &eh);
            decompose_double(lo[(size_t)i * n + j], &sl, &el);
            BigInt bh, bl; bi_init(&bh); bi_init(&bl);
            bi_set_i64(&bh, sh); if (sh != 0) bi_shl(&bh, eh + scale);
            bi_set_i64(&bl, sl); if (sl != 0) bi_shl(&bl, el + scale);
            bi_add_signed(&M[(size_t)i * n + j], &bh, &bl, 1);
            if (i != j) bi_copy(&M[(size_t)j * n + i], &M[(size_t)i * n + j]);
            bi_free(&bh); bi_free(&bl);
        }
    }
    BigInt prev_piv, p1, p2, diff;
    bi_init(&prev_piv); bi_init(&p1); bi_init(&p2); bi_init(&diff);
    bi_set_i64(&prev_piv, 1);
    bool ok = true;
    for (uint32_t k = 0; k < n; ++k) {
        const BigInt *piv = &M[(size_t)k * n + k];
        if (piv->sign <= 0) { ok = false; *fail_piv = k; break; }
        for (uint32_t i = k + 1u; i < n; ++i) {
            for (uint32_t j = i; j < n; ++j) {
                bi_mul(&p1, piv, &M[(size_t)i * n + j]);
                bi_mul(&p2, &M[(size_t)i * n + k], &M[(size_t)k * n + j]);
                bi_add_signed(&diff, &p1, &p2, -1);
                if (k == 0u) bi_copy(&M[(size_t)i * n + j], &diff);
                else bi_divexact(&M[(size_t)i * n + j], &diff, &prev_piv);
                if (i != j) bi_copy(&M[(size_t)j * n + i], &M[(size_t)i * n + j]);
            }
        }
        bi_copy(&prev_piv, piv);
    }
    bi_free(&prev_piv); bi_free(&p1); bi_free(&p2); bi_free(&diff);
    for (size_t idx = 0; idx < nn; ++idx) bi_free(&M[idx]);
    free(M);
    return ok;
}

/* ============================================================================
 * 2. Strict IEEE-754 Outward-Rounded Interval Arithmetic (FE_DOWNWARD/UPWARD)
 * ============================================================================ */
typedef struct { double lo, hi; } Iv;

/* IEEE-754 Binary64 Guaranteed Outward Rounding (zero fesetround overhead, 100% portable C11):
 * In FE_TONEAREST, |fl(a op b) - (a op b)| <= 0.5*ulp(r) <= 2^-53*|r| + 2^-1075.
 * Inflating by 2^-52*|r| + 2^-1022 guarantees strict outward containment for every finite pair! */
static double out_dn(double r) {
    if (!isfinite(r)) return r;
    return r - (fabs(r) * 2.220446049250313080847263336181640625e-16 + 2.22507385850720138309023271733240406421921598046233e-308);
}
static double out_up(double r) {
    if (!isfinite(r)) return r;
    return r + (fabs(r) * 2.220446049250313080847263336181640625e-16 + 2.22507385850720138309023271733240406421921598046233e-308);
}
static double add_lo(double a, double b) { return out_dn(a + b); }
static double add_hi(double a, double b) { return out_up(a + b); }
static double sub_lo(double a, double b) { return out_dn(a - b); }
static double sub_hi(double a, double b) { return out_up(a - b); }
static double mul_lo(double a, double b) { return out_dn(a * b); }
static double mul_hi(double a, double b) { return out_up(a * b); }
static double div_lo(double a, double b) { return out_dn(a / b); }
static double div_hi(double a, double b) { return out_up(a / b); }
static double sqrt_lo(double a) { double r = out_dn(sqrt(a)); return (r < 0.0) ? 0.0 : r; }
static double sqrt_hi(double a) { return out_up(sqrt(a)); }

static Iv iv_pt(double x) { Iv r = {x, x}; return r; }
static Iv iv_of(double a, double b) { Iv r = {a, b}; return r; }
static Iv iv_neg(Iv a) { Iv r = {-a.hi, -a.lo}; return r; }
static Iv iv_add(Iv a, Iv b) { Iv r = {add_lo(a.lo, b.lo), add_hi(a.hi, b.hi)}; return r; }
static Iv iv_sub(Iv a, Iv b) { Iv r = {sub_lo(a.lo, b.hi), sub_hi(a.hi, b.lo)}; return r; }
static Iv iv_scale(Iv a, double s) {
    if (s >= 0.0) return iv_of(mul_lo(a.lo, s), mul_hi(a.hi, s));
    return iv_of(mul_lo(a.hi, s), mul_hi(a.lo, s));
}
static Iv iv_mul(Iv a, Iv b) {
    double p1 = mul_lo(a.lo, b.lo), p2 = mul_lo(a.lo, b.hi), p3 = mul_lo(a.hi, b.lo), p4 = mul_lo(a.hi, b.hi);
    double q1 = mul_hi(a.lo, b.lo), q2 = mul_hi(a.lo, b.hi), q3 = mul_hi(a.hi, b.lo), q4 = mul_hi(a.hi, b.hi);
    double lo = p1; if (p2 < lo) lo = p2; if (p3 < lo) lo = p3; if (p4 < lo) lo = p4;
    double hi = q1; if (q2 > hi) hi = q2; if (q3 > hi) hi = q3; if (q4 > hi) hi = q4;
    return iv_of(lo, hi);
}
static Iv iv_sq(Iv a) {
    if (a.lo >= 0.0) return iv_of(mul_lo(a.lo, a.lo), mul_hi(a.hi, a.hi));
    if (a.hi <= 0.0) return iv_of(mul_lo(a.hi, a.hi), mul_hi(a.lo, a.lo));
    double m = (-a.lo > a.hi) ? -a.lo : a.hi;
    return iv_of(0.0, mul_hi(m, m));
}
static bool iv_div(Iv a, Iv b, Iv *out) {
    if (b.lo <= 0.0 && b.hi >= 0.0) return false;
    double p1 = div_lo(a.lo, b.lo), p2 = div_lo(a.lo, b.hi), p3 = div_lo(a.hi, b.lo), p4 = div_lo(a.hi, b.hi);
    double q1 = div_hi(a.lo, b.lo), q2 = div_hi(a.lo, b.hi), q3 = div_hi(a.hi, b.lo), q4 = div_hi(a.hi, b.hi);
    double lo = p1; if (p2 < lo) lo = p2; if (p3 < lo) lo = p3; if (p4 < lo) lo = p4;
    double hi = q1; if (q2 > hi) hi = q2; if (q3 > hi) hi = q3; if (q4 > hi) hi = q4;
    *out = iv_of(lo, hi);
    return true;
}
static Iv iv_sqrt(Iv a) {
    double lo = (a.lo <= 0.0) ? 0.0 : sqrt_lo(a.lo);
    double hi = (a.hi <= 0.0) ? 0.0 : sqrt_hi(a.hi);
    return iv_of(lo, hi);
}
static double iv_maxabs(Iv a) {
    double u = fabs(a.lo), v = fabs(a.hi);
    return (u > v) ? u : v;
}
static Iv iv_pi(void) {
    const double p = 3.141592653589793115997963468544185161590576171875;
    return iv_of(p, nextafter(p, 4.0));
}
static Iv iv_exp_pt(double x) {
    if (x < -740.0) return iv_of(0.0, ldexp(1.0, -1022));
    if (x > 700.0) return iv_of(1e300, INFINITY);
    const double l2 = 0.69314718055994528622676398299518041312694549560546875;
    Iv ln2 = iv_of(l2, nextafter(l2, 1.0));
    double kf = round(x / 0.6931471805599453);
    int k = (int)kf;
    Iv r = iv_sub(iv_pt(x), iv_mul(iv_pt(kf), ln2));
    Iv sum = iv_pt(1.0), term = iv_pt(1.0);
    for (int m = 1; m <= 20; ++m) {
        Iv nxt;
        if (!iv_div(iv_mul(term, r), iv_pt((double)m), &nxt)) return iv_of(0.0, INFINITY);
        term = nxt;
        sum = iv_add(sum, term);
    }
    double rm = iv_maxabs(r);
    double rem = 1e-24;
    if (rm > 0.5) {
        double p = 1.0;
        for (int m = 1; m <= 21; ++m) p = mul_hi(p, div_hi(rm, (double)m));
        rem = mul_hi(p, 3.0);
    }
    sum = iv_add(sum, iv_of(-rem, rem));
    double lo = ldexp(sum.lo, k); if (lo < 0.0) lo = 0.0;
    double hi = ldexp(sum.hi, k);
    return iv_of(lo, hi);
}
static Iv iv_exp(Iv x) {
    Iv a = iv_exp_pt(x.lo), b = iv_exp_pt(x.hi);
    return iv_of(a.lo, b.hi);
}
static Iv iv_log_pt(double x) {
    if (!(x > 0.0)) return iv_of(-INFINITY, -INFINITY);
    int e = 0;
    double m = frexp(x, &e);
    if (m < 0.7071067811865475) { m *= 2.0; --e; }
    Iv mIv = iv_pt(m), u;
    iv_div(iv_sub(mIv, iv_pt(1.0)), iv_add(mIv, iv_pt(1.0)), &u);
    Iv u2 = iv_mul(u, u), p = u, sum = u;
    for (int k = 1; k <= 11; ++k) {
        p = iv_mul(p, u2);
        Iv term;
        iv_div(p, iv_pt((double)(2 * k + 1)), &term);
        sum = iv_add(sum, term);
    }
    double um = iv_maxabs(u);
    double rem = 1e-22;
    if (um > 0.0) {
        double up = um;
        for (int k = 0; k < 22; ++k) up = mul_hi(up, um);
        double den = sub_lo(1.0, mul_hi(um, um)); if (den < 0.5) den = 0.5;
        rem = div_hi(mul_hi(2.0, up), mul_lo(23.0, den));
    }
    const double l2 = 0.69314718055994528622676398299518041312694549560546875;
    Iv ln2 = iv_of(l2, nextafter(l2, 1.0));
    return iv_add(iv_add(iv_scale(sum, 2.0), iv_of(-rem, rem)), iv_mul(iv_pt((double)e), ln2));
}
static Iv iv_log(Iv x) {
    Iv a = iv_log_pt(x.lo), b = iv_log_pt(x.hi);
    return iv_of(a.lo, b.hi);
}
static Iv iv_psi0_pt(double v, uint32_t two_a, double b) {
    Iv lin = iv_mul(iv_pt(b), iv_sub(iv_pt(v), iv_pt(1.0)));
    if (two_a == 0u) return iv_exp(iv_neg(lin));
    Iv lp = iv_scale(iv_log_pt(v), 0.5 * (double)two_a);
    return iv_exp(iv_sub(lp, lin));
}
static Iv iv_psi0(Iv v, uint32_t two_a, double b) {
    if (b >= 0.5 * (double)two_a && v.lo >= 1.0) {
        Iv pHi = iv_psi0_pt(v.hi, two_a, b);
        Iv pLo = iv_psi0_pt(v.lo, two_a, b);
        return iv_of(pHi.lo, pLo.hi);
    }
    Iv lin = iv_mul(iv_pt(b), iv_sub(v, iv_pt(1.0)));
    if (two_a == 0u) return iv_exp(iv_neg(lin));
    Iv lp = iv_scale(iv_log(v), 0.5 * (double)two_a);
    return iv_exp(iv_sub(lp, lin));
}

/* ============================================================================
 * 2b. Rigorous 106-bit Double-Double Interval Arithmetic (DDI, Pure ISO C11)
 * ============================================================================ */
typedef struct { double h, l; } DD;
typedef struct { DD v; double rad; } DDI;

static DD dd_two_sum(double a, double b) {
    volatile double s = a + b;
    volatile double v = s - a;
    volatile double e = (a - (s - v)) + (b - v);
    DD r = {s, e};
    return r;
}
static DD dd_quick_two_sum(double a, double b) {
    volatile double s = a + b;
    volatile double e = b - (s - a);
    DD r = {s, e};
    return r;
}
static DD dd_two_prod(double a, double b) {
    volatile double p = a * b;
    volatile double e = fma(a, b, -p);
    DD r = {p, e};
    return r;
}
static DD dd_add(DD a, DD b) {
    DD s = dd_two_sum(a.h, b.h);
    DD t = dd_two_sum(a.l, b.l);
    s.l += t.h;
    s = dd_quick_two_sum(s.h, s.l);
    s.l += t.l;
    return dd_quick_two_sum(s.h, s.l);
}
static DD dd_sub(DD a, DD b) { DD nb = {-b.h, -b.l}; return dd_add(a, nb); }
static DD dd_mul(DD a, DD b) {
    DD p = dd_two_prod(a.h, b.h);
    p.l += a.h * b.l + a.l * b.h;
    return dd_quick_two_sum(p.h, p.l);
}
static DD dd_div(DD a, DD b) {
    double q1 = a.h / b.h;
    DD r = dd_sub(a, dd_mul((DD){q1, 0.0}, b));
    double q2 = r.h / b.h;
    r = dd_sub(r, dd_mul((DD){q2, 0.0}, b));
    double q3 = r.h / b.h;
    DD s = dd_quick_two_sum(q1, q2);
    return dd_add(s, (DD){q3, 0.0});
}
static double dd_abs_hi(DD a) { return add_hi(fabs(a.h), fabs(a.l)); }
static DDI ddi_pt(double x) { DDI r = {{x, 0.0}, 0.0}; return r; }
static DDI ddi_from_dd(double h, double l) {
    DD s = dd_two_sum(h, l);
    DDI r = {s, 0.0};
    return r;
}
static DDI ddi_add(DDI a, DDI b) {
    /* Exact Knuth TwoSum EFT identity: (a.h+a.l)+(b.h+b.l) = v.h+v.l+t.l+w.l */
    DD s = dd_two_sum(a.v.h, b.v.h);
    DD t = dd_two_sum(a.v.l, b.v.l);
    DD w = dd_two_sum(s.l, t.h);
    DD v = dd_two_sum(s.h, w.h);
    double dropped = add_hi(fabs(t.l), fabs(w.l));
    double r = add_hi(add_hi(a.rad, b.rad), dropped);
    DDI out = {v, r};
    return out;
}
static DDI ddi_sub(DDI a, DDI b) {
    DDI nb = {{-b.v.h, -b.v.l}, b.rad};
    return ddi_add(a, nb);
}
static DDI ddi_mul(DDI a, DDI b) {
    /* Exact TwoProd/TwoSum EFT identity: (a.h+a.l)*(b.h+b.l) = v.h+v.l+x1.l+x2.l+x3.l+y1.l+y2.l+t.l */
    DD p = dd_two_prod(a.v.h, b.v.h);
    DD x1 = dd_two_prod(a.v.h, b.v.l);
    DD x2 = dd_two_prod(a.v.l, b.v.h);
    DD x3 = dd_two_prod(a.v.l, b.v.l);
    DD y1 = dd_two_sum(x1.h, x2.h);
    DD y2 = dd_two_sum(y1.h, x3.h);
    DD t = dd_two_sum(p.l, y2.h);
    DD v = dd_two_sum(p.h, t.h);
    double ma = dd_abs_hi(a.v), mb = dd_abs_hi(b.v);
    double dropped = add_hi(add_hi(add_hi(fabs(x1.l), fabs(x2.l)), add_hi(fabs(x3.l), fabs(y1.l))),
                            add_hi(fabs(y2.l), fabs(t.l)));
    double prop = add_hi(add_hi(mul_hi(ma, b.rad), mul_hi(mb, a.rad)), mul_hi(a.rad, b.rad));
    DDI out = {v, add_hi(prop, dropped)};
    return out;
}
static double ddi_abs_lo(DDI b) {
    /* Rigorous lower bound on min_{y in [b]} |y| = max(0, |b.v.h + b.v.l| - b.rad).
     * Exact Knuth TwoSum guarantees b.v.h + b.v.l == s.h + s.l in R with sign(s.h + s.l) == sign(s.h),
     * handling opposite-sign limbs without overestimating |b.v|; exact EFT subtraction bounds |b.v| - b.rad. */
    if (!isfinite(b.v.h) || !isfinite(b.v.l) || !isfinite(b.rad) || b.rad < 0.0) return 0.0;
    DD s = dd_two_sum(b.v.h, b.v.l);
    if (!isfinite(s.h) || !isfinite(s.l)) return 0.0;
    if (s.h == 0.0 && s.l == 0.0) return 0.0;
    DD ab = (s.h > 0.0 || (s.h == 0.0 && s.l > 0.0)) ? s : (DD){-s.h, -s.l};
    DDI diff = ddi_sub((DDI){ab, 0.0}, ddi_pt(b.rad));
    if (!isfinite(diff.v.h) || !isfinite(diff.v.l) || !isfinite(diff.rad)) return 0.0;
    double mb_lo = sub_lo(add_lo(diff.v.h, diff.v.l), diff.rad);
    return (isfinite(mb_lo) && mb_lo > 0.0) ? mb_lo : 0.0;
}
static bool ddi_div(DDI a, DDI b, DDI *out) {
    if (!isfinite(a.v.h) || !isfinite(a.v.l) || !isfinite(a.rad) || a.rad < 0.0) return false;
    double mb_lo = ddi_abs_lo(b);
    if (!(mb_lo > 0.0)) return false;
    DD an = dd_two_sum(a.v.h, a.v.l);
    DD bn = dd_two_sum(b.v.h, b.v.l);
    if (!isfinite(an.h) || !isfinite(an.l) || !isfinite(bn.h) || !isfinite(bn.l) || bn.h == 0.0) return false;
    DD q = dd_div(an, bn);
    if (!isfinite(q.h) || !isfinite(q.l)) return false;
    double mq = dd_abs_hi(q);
    /* Exact self-certifying residual identity: a_v/b_v - q = (a_v - q*b_v)/b_v */
    DDI qa = ddi_mul(ddi_from_dd(q.h, q.l), ddi_from_dd(bn.h, bn.l));
    DDI rem = ddi_sub(ddi_from_dd(an.h, an.l), qa);
    double rem_hi = add_hi(dd_abs_hi(rem.v), rem.rad);
    double num = add_hi(add_hi(a.rad, mul_hi(mq, b.rad)), rem_hi);
    double r = div_hi(num, mb_lo);
    out->v = q;
    out->rad = r;
    return isfinite(q.h) && isfinite(q.l) && isfinite(r) && r >= 0.0;
}
static Iv ddi_to_iv(DDI a) {
    double lo = sub_lo(add_lo(a.v.h, a.v.l), a.rad);
    double hi = add_hi(add_hi(a.v.h, a.v.l), a.rad);
    return iv_of(lo, hi);
}
static bool verify_ddi_arithmetic_self_test(void) {
    /* Adversarial opposite-sign limb test: 1 / ((1 - 2^-54) +/- (1 - 2^-53)).
     * Exact lower divisor endpoint is 2^-54, so quotient upper endpoint must be >= 2^54. */
    DDI one = ddi_pt(1.0);
    DDI b_pos = {{1.0, -ldexp(1.0, -54)}, 1.0 - ldexp(1.0, -53)};
    DDI q;
    if (!ddi_div(one, b_pos, &q)) return false;
    if (!(ddi_to_iv(q).hi >= ldexp(1.0, 54))) return false;
    /* Symmetric negative opposite-sign limb test: 1 / ((-1 + 2^-54) +/- (1 - 2^-53)) <= -2^54. */
    DDI b_neg = {{-1.0, ldexp(1.0, -54)}, 1.0 - ldexp(1.0, -53)};
    if (!ddi_div(one, b_neg, &q)) return false;
    if (!(ddi_to_iv(q).lo <= -ldexp(1.0, 54))) return false;
    /* Zero-touching / zero-straddling opposite-sign divisors MUST be rejected. */
    DDI b_zero = {{1.0, -ldexp(1.0, -54)}, 1.0 - ldexp(1.0, -54)};
    if (ddi_div(one, b_zero, &q)) return false;
    DDI b_straddle = {{1.0, -ldexp(1.0, -53)}, 1.0 - ldexp(1.0, -54)};
    if (ddi_div(one, b_straddle, &q)) return false;
    return true;
}
static Iv iv_vol_ball(uint32_t n) {
    Iv pi = iv_pi(), num = iv_pt(1.0), den = iv_pt(1.0), out;
    if (n % 2u == 0u) {
        for (uint32_t k = 1u; k <= n / 2u; ++k) {
            num = iv_mul(num, pi);
            den = iv_mul(den, iv_pt((double)k));
        }
    } else {
        num = iv_pt(2.0);
        for (uint32_t k = 1u; k <= n / 2u; ++k) {
            num = iv_mul(num, iv_scale(pi, 2.0));
            den = iv_mul(den, iv_pt((double)(2u * k + 1u)));
        }
    }
    iv_div(num, den, &out);
    return out;
}

/* ============================================================================
 * 3. Certificate Representation & Minimal Strict JSON Parser
 * ============================================================================ */
typedef struct {
    uint32_t order;
    double *hi;
    double *lo;
} DdMat;

typedef struct {
    uint32_t dim, D, d_ang, mr, two_a;
    double s0, v_cut, b_decay, gamma_decay, t_max, u_max;
    double claimed_density;
    DdMat Q0, Q1, G0_aug;
    DdMat *Gl; /* length d_ang */
} Sp3Cert;

static void free_mat(DdMat *m) { free(m->hi); free(m->lo); m->hi = m->lo = NULL; m->order = 0; }
static void free_cert(Sp3Cert *c) {
    free_mat(&c->Q0); free_mat(&c->Q1); free_mat(&c->G0_aug);
    if (c->Gl) { for (uint32_t l = 0; l < c->d_ang; ++l) free_mat(&c->Gl[l]); free(c->Gl); }
    memset(c, 0, sizeof(*c));
}

static const char *skip_ws(const char *p) { while (*p && isspace((unsigned char)*p)) p++; return p; }
static const char *find_key(const char *src, const char *key) {
    char pat[128];
    snprintf(pat, sizeof(pat), "\"%s\"", key);
    const char *p = strstr(src, pat);
    if (!p) return NULL;
    p += strlen(pat);
    p = skip_ws(p);
    if (*p != ':') return NULL;
    return skip_ws(p + 1);
}
static bool parse_u32_key(const char *src, const char *key, uint32_t *out) {
    const char *p = find_key(src, key);
    if (!p) return false;
    char *end = NULL;
    unsigned long v = strtoul(p, &end, 10);
    if (end == p) return false;
    *out = (uint32_t)v;
    return true;
}
static bool parse_hex_key(const char *src, const char *key, double *out) {
    const char *p = find_key(src, key);
    if (!p || *p != '"') return false;
    char *end = NULL;
    double v = strtod(p + 1, &end);
    if (end == p + 1 || *end != '"') return false;
    *out = v;
    return true;
}
static bool parse_dbl_key(const char *src, const char *key, double *out) {
    const char *p = find_key(src, key);
    if (!p) return false;
    char *end = NULL;
    double v = strtod(p, &end);
    if (end == p) return false;
    *out = v;
    return true;
}
static const char *parse_hex_array(const char *p, double *dst, size_t n) {
    p = skip_ws(p);
    if (*p != '[') return NULL;
    p++;
    for (size_t i = 0; i < n; ++i) {
        p = skip_ws(p);
        if (*p != '"') return NULL;
        char *end = NULL;
        dst[i] = strtod(p + 1, &end);
        if (end == p + 1 || *end != '"') return NULL;
        p = skip_ws(end + 1);
        if (i + 1 < n) { if (*p != ',') return NULL; p++; }
    }
    p = skip_ws(p);
    if (*p != ']') return NULL;
    return p + 1;
}
static const char *parse_dd_mat(const char *p, DdMat *m) {
    p = skip_ws(p);
    if (*p != '{') return NULL;
    const char *po = find_key(p, "order");
    if (!po) return NULL;
    m->order = (uint32_t)strtoul(po, NULL, 10);
    size_t nn = (size_t)m->order * m->order;
    m->hi = (double *)malloc(nn * sizeof(double));
    m->lo = (double *)malloc(nn * sizeof(double));
    const char *ph = find_key(p, "hi");
    const char *pl = find_key(p, "lo");
    if (!ph || !pl) return NULL;
    ph = parse_hex_array(ph, m->hi, nn);
    pl = parse_hex_array(pl, m->lo, nn);
    if (!ph || !pl) return NULL;
    const char *end = skip_ws(pl);
    if (*end != '}') return NULL;
    return end + 1;
}

static bool load_cert(const char *path, Sp3Cert *c) {
    memset(c, 0, sizeof(*c));
    FILE *fp = fopen(path, "rb");
    if (!fp) return false;
    fseek(fp, 0, SEEK_END);
    long sz = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    char *buf = (char *)malloc((size_t)sz + 1u);
    if (!buf || fread(buf, 1, (size_t)sz, fp) != (size_t)sz) { fclose(fp); free(buf); return false; }
    buf[sz] = '\0';
    fclose(fp);

    bool ok = parse_u32_key(buf, "dim", &c->dim) &&
              parse_u32_key(buf, "radial_deg", &c->D) &&
              parse_u32_key(buf, "d_ang", &c->d_ang) &&
              parse_u32_key(buf, "mr", &c->mr) &&
              parse_u32_key(buf, "two_a", &c->two_a) &&
              parse_hex_key(buf, "s0_hex", &c->s0) &&
              parse_hex_key(buf, "v_cut_hex", &c->v_cut) &&
              parse_hex_key(buf, "b_decay_hex", &c->b_decay) &&
              parse_hex_key(buf, "gamma_decay_hex", &c->gamma_decay) &&
              parse_hex_key(buf, "t_max_hex", &c->t_max) &&
              parse_hex_key(buf, "u_max_hex", &c->u_max) &&
              parse_dbl_key(buf, "certified_density_hi", &c->claimed_density);
    if (ok) {
        const char *pQ0 = find_key(buf, "Q0");
        const char *pQ1 = find_key(buf, "Q1");
        const char *pG0 = find_key(buf, "G0_aug");
        const char *pGl = find_key(buf, "Gl");
        if (!pQ0 || !pQ1 || !pG0 || !pGl) ok = false;
        else {
            ok = (parse_dd_mat(pQ0, &c->Q0) != NULL) &&
                 (parse_dd_mat(pQ1, &c->Q1) != NULL) &&
                 (parse_dd_mat(pG0, &c->G0_aug) != NULL);
            if (ok) {
                c->Gl = (DdMat *)calloc(c->d_ang, sizeof(DdMat));
                pGl = skip_ws(pGl);
                if (*pGl != '[') ok = false;
                else {
                    pGl++;
                    for (uint32_t l = 0; l < c->d_ang && ok; ++l) {
                        pGl = parse_dd_mat(pGl, &c->Gl[l]);
                        if (!pGl) { ok = false; break; }
                        pGl = skip_ws(pGl);
                        if (l + 1u < c->d_ang) { if (*pGl != ',') { ok = false; break; } pGl++; }
                    }
                }
            }
        }
    }
    free(buf);
    if (!ok) free_cert(c);
    return ok;
}

/* ============================================================================
 * 4. Independent 106-bit DDI + Outward-Interval Mathematical Verification Engine
 * ============================================================================ */
static void mul_s_lag_ddi(DDI alpha, const DDI *in, size_t n, DDI *out) {
    for (size_t k = 0; k <= n; ++k) out[k] = ddi_pt(0.0);
    for (size_t k = 0; k < n; ++k) {
        if (in[k].v.h == 0.0 && in[k].v.l == 0.0 && in[k].rad == 0.0) continue;
        DDI dk = ddi_pt((double)k);
        DDI diag = ddi_add(ddi_add(ddi_mul(dk, ddi_pt(2.0)), ddi_pt(1.0)), alpha);
        DDI upC = ddi_add(ddi_add(dk, ddi_pt(1.0)), alpha);
        out[k] = ddi_add(out[k], ddi_mul(in[k], diag));
        out[k + 1u] = ddi_sub(out[k + 1u], ddi_mul(in[k], upC));
        if (k > 0u) out[k - 1u] = ddi_sub(out[k - 1u], ddi_mul(in[k], dk));
    }
}

static DDI eval_lag_poly_at_ddi(DDI alpha, uint32_t deg, const DDI *c, DDI s) {
    DDI l0 = ddi_pt(1.0);
    if (deg == 0u) return ddi_mul(c[0], l0);
    DDI inv1A;
    ddi_div(ddi_pt(1.0), ddi_add(ddi_pt(1.0), alpha), &inv1A);
    DDI l1 = ddi_sub(ddi_pt(1.0), ddi_mul(s, inv1A));
    DDI acc = ddi_add(ddi_mul(c[0], l0), ddi_mul(c[1], l1));
    for (uint32_t k = 1u; k < deg; ++k) {
        DDI dk = ddi_pt((double)k), invD;
        ddi_div(ddi_pt(1.0), ddi_add(ddi_add(dk, ddi_pt(1.0)), alpha), &invD);
        DDI c1 = ddi_sub(ddi_add(ddi_add(ddi_mul(dk, ddi_pt(2.0)), ddi_pt(1.0)), alpha), s);
        DDI l2 = ddi_mul(ddi_sub(ddi_mul(c1, l1), ddi_mul(dk, l0)), invD);
        acc = ddi_add(acc, ddi_mul(c[k + 1u], l2));
        l0 = l1; l1 = l2;
    }
    return acc;
}

static Iv eval_lag_poly_mvt_ddi(DDI alpha, uint32_t D, const DDI *pDdi, const DDI *pDerivDdi, Iv sIv) {
    double mid = 0.5 * (sIv.lo + sIv.hi);
    Iv pMid = ddi_to_iv(eval_lag_poly_at_ddi(alpha, D, pDdi, ddi_pt(mid)));
    if (sIv.lo == sIv.hi) return pMid;
    double h1 = sub_hi(sIv.hi, mid), h2 = sub_hi(mid, sIv.lo);
    double h = (h1 > h2) ? h1 : h2;
    DDI sBox = {{mid, 0.0}, h};
    DDI alpha1 = ddi_add(alpha, ddi_pt(1.0));
    Iv dBox = ddi_to_iv(eval_lag_poly_at_ddi(alpha1, D - 1u, pDerivDdi, sBox));
    Iv mvt = iv_add(pMid, iv_mul(iv_of(-h, h), dBox));
    Iv dir = ddi_to_iv(eval_lag_poly_at_ddi(alpha, D, pDdi, sBox));
    double lo = (mvt.lo > dir.lo) ? mvt.lo : dir.lo;
    double hi = (mvt.hi < dir.hi) ? mvt.hi : dir.hi;
    return iv_of(lo, hi);
}

static bool verify_mobius_tail_ddi(DDI alpha, uint32_t D, double s_cut, const DDI *pDdi) {
    size_t len = (size_t)D + 1u;
    DDI sc = ddi_pt(s_cut), inv1A;
    if (!ddi_div(ddi_pt(1.0), ddi_add(ddi_pt(1.0), alpha), &inv1A)) return false;
    DDI *binom = (DDI *)malloc(len * sizeof(DDI));
    binom[0] = ddi_pt(1.0);
    for (uint32_t j = 1u; j <= D; ++j) {
        if (!ddi_div(ddi_mul(binom[j - 1u], ddi_pt((double)(D - j + 1u))), ddi_pt((double)j), &binom[j])) {
            free(binom); return false;
        }
    }
    DDI *l0 = (DDI *)malloc(len * sizeof(DDI));
    DDI *l1 = (DDI *)malloc(len * sizeof(DDI));
    DDI *l2 = (DDI *)malloc(len * sizeof(DDI));
    DDI *ash = (DDI *)malloc(len * sizeof(DDI));
    Iv *bern = (Iv *)malloc(len * sizeof(Iv));
    const double mults[9] = {1.0, 0.5, 2.0, 0.25, 4.0, 8.0, 16.0, 0.125, 32.0};
    bool ok = false;
    for (int mi = 0; mi < 9 && !ok; ++mi) {
        double L = s_cut * mults[mi]; if (L < 1.0) L = 1.0;
        DDI LDdi = ddi_pt(L);
        for (size_t j = 0; j < len; ++j) { l0[j] = ddi_pt(0.0); l1[j] = ddi_pt(0.0); ash[j] = ddi_pt(0.0); }
        l0[0] = ddi_pt(1.0);
        ash[0] = ddi_add(ash[0], pDdi[0]);
        if (D >= 1u) {
            l1[0] = ddi_sub(ddi_pt(1.0), ddi_mul(sc, inv1A));
            l1[1] = ddi_sub(ddi_pt(0.0), ddi_mul(LDdi, inv1A));
            ash[0] = ddi_add(ash[0], ddi_mul(pDdi[1], l1[0]));
            ash[1] = ddi_add(ash[1], ddi_mul(pDdi[1], l1[1]));
        }
        for (uint32_t k = 1u; k < D; ++k) {
            DDI dk = ddi_pt((double)k);
            DDI c0 = ddi_sub(ddi_add(ddi_add(ddi_mul(dk, ddi_pt(2.0)), ddi_pt(1.0)), alpha), sc);
            DDI invDen; ddi_div(ddi_pt(1.0), ddi_add(ddi_add(dk, ddi_pt(1.0)), alpha), &invDen);
            for (uint32_t j = 0u; j <= k + 1u; ++j) l2[j] = ddi_pt(0.0);
            for (uint32_t j = 0u; j <= k; ++j) {
                DDI v = ddi_mul(c0, l1[j]);
                if (j < k) v = ddi_sub(v, ddi_mul(dk, l0[j]));
                l2[j] = ddi_add(l2[j], ddi_mul(v, invDen));
                l2[j + 1u] = ddi_sub(l2[j + 1u], ddi_mul(ddi_mul(LDdi, l1[j]), invDen));
            }
            for (uint32_t j = 0u; j <= k + 1u; ++j) ash[j] = ddi_add(ash[j], ddi_mul(pDdi[k + 1u], l2[j]));
            memcpy(l0, l1, len * sizeof(DDI));
            memcpy(l1, l2, len * sizeof(DDI));
        }
        bool pok = true;
        double worst = INFINITY;
        for (uint32_t j = 0u; j <= D; ++j) {
            DDI negA = ddi_sub(ddi_pt(0.0), ash[j]), bj;
            if (!ddi_div(negA, binom[j], &bj)) { pok = false; break; }
            bern[j] = ddi_to_iv(bj);
            if (!isfinite(bern[j].lo) || !isfinite(bern[j].hi)) { pok = false; break; }
            if (bern[j].lo < worst) worst = bern[j].lo;
        }
        if (!pok) continue;
        if (worst >= 0.0) { ok = true; break; }
        size_t cap = 64u, sp = 0u;
        Iv **stk = (Iv **)malloc(cap * sizeof(Iv *));
        uint32_t *dep = (uint32_t *)malloc(cap * sizeof(uint32_t));
        stk[0] = (Iv *)malloc(len * sizeof(Iv));
        memcpy(stk[0], bern, len * sizeof(Iv));
        dep[0] = 0u; sp = 1u;
        bool seg_ok = true;
        uint64_t ops = 0;
        Iv *tmp = (Iv *)malloc(len * sizeof(Iv));
        while (sp > 0u) {
            Iv *cur = stk[--sp]; uint32_t dcur = dep[sp];
            if (++ops > 20000u) { free(cur); seg_ok = false; break; }
            double mn = INFINITY;
            for (size_t j = 0; j < len; ++j) if (cur[j].lo < mn) mn = cur[j].lo;
            if (mn >= 0.0) { free(cur); continue; }
            if (cur[0].hi < 0.0 || cur[len - 1u].hi < 0.0 || dcur >= 24u) { free(cur); seg_ok = false; break; }
            Iv *left = (Iv *)malloc(len * sizeof(Iv));
            Iv *right = (Iv *)malloc(len * sizeof(Iv));
            memcpy(tmp, cur, len * sizeof(Iv));
            free(cur);
            left[0] = tmp[0]; right[len - 1u] = tmp[len - 1u];
            for (size_t r = 1u; r < len; ++r) {
                for (size_t i = 0; i < len - r; ++i) tmp[i] = iv_scale(iv_add(tmp[i], tmp[i + 1u]), 0.5);
                left[r] = tmp[0]; right[len - 1u - r] = tmp[len - 1u - r];
            }
            if (sp + 2u > cap) {
                cap *= 2u;
                stk = (Iv **)realloc(stk, cap * sizeof(Iv *));
                dep = (uint32_t *)realloc(dep, cap * sizeof(uint32_t));
            }
            stk[sp] = right; dep[sp++] = dcur + 1u;
            stk[sp] = left;  dep[sp++] = dcur + 1u;
        }
        while (sp > 0u) free(stk[--sp]);
        free(stk); free(dep); free(tmp);
        if (seg_ok) { ok = true; break; }
    }
    free(bern); free(ash); free(l2); free(l1); free(l0); free(binom);
    return ok;
}

typedef struct {
    uint32_t dim, d_ang;
    DDI c1[129];
    DDI dk[129];
    DDI invD[129];
    Iv inv6;
    Iv inv24;
} GegTable;

static void init_geg_table(GegTable *gt, uint32_t dim, uint32_t d_ang) {
    gt->dim = dim;
    gt->d_ang = d_ang;
    DDI dm2 = ddi_pt((double)(dim - 2u));
    for (uint32_t k = 1u; k < d_ang; ++k) {
        DDI dk = ddi_pt((double)k);
        gt->dk[k] = dk;
        gt->c1[k] = ddi_add(ddi_mul(dk, ddi_pt(2.0)), dm2);
        ddi_div(ddi_pt(1.0), ddi_add(dk, dm2), &gt->invD[k]);
    }
    iv_div(iv_pt(1.0), iv_pt(6.0), &gt->inv6);
    iv_div(iv_pt(1.0), iv_pt(24.0), &gt->inv24);
}

static Iv compute_geg_m4_bound(uint32_t dim, uint32_t d_ang, const Iv *coeffs) {
    Iv m4B = iv_pt(0.0);
    Iv den4 = iv_mul(iv_mul(iv_pt((double)(dim - 1u)), iv_pt((double)(dim + 1u))),
                     iv_mul(iv_pt((double)(dim + 3u)), iv_pt((double)(dim + 5u))));
    for (uint32_t l = 4u; l <= d_ang; ++l) {
        Iv num = iv_mul(iv_mul(iv_pt((double)l), iv_pt((double)(l - 1u))),
                        iv_mul(iv_pt((double)(l - 2u)), iv_pt((double)(l - 3u))));
        num = iv_mul(num, iv_mul(iv_mul(iv_pt((double)(l + dim - 2u)), iv_pt((double)(l + dim - 1u))),
                                 iv_mul(iv_pt((double)(l + dim)), iv_pt((double)(l + dim + 1u)))));
        Iv p4; iv_div(num, den4, &p4);
        m4B = iv_add(m4B, iv_mul(iv_pt(iv_maxabs(coeffs[l])), p4));
    }
    return m4B;
}

static void eval_geg_basis_pt_ddi(const GegTable *gt, double mid, bool need_derivs,
                                  Iv *pIv, Iv *dpIv, Iv *d2Iv, Iv *d3Iv) {
    uint32_t d_ang = gt->d_ang;
    pIv[0] = iv_pt(1.0);
    if (need_derivs) { dpIv[0] = iv_pt(0.0); d2Iv[0] = iv_pt(0.0); d3Iv[0] = iv_pt(0.0); }
    if (d_ang == 0u) return;
    DDI mD = ddi_pt(mid);
    DDI p0 = ddi_pt(1.0), p1 = mD;
    pIv[1] = iv_pt(mid);
    if (!need_derivs) {
        for (uint32_t k = 1u; k < d_ang; ++k) {
            DDI p2 = ddi_mul(ddi_sub(ddi_mul(ddi_mul(gt->c1[k], mD), p1), ddi_mul(gt->dk[k], p0)), gt->invD[k]);
            pIv[k + 1u] = ddi_to_iv(p2);
            p0 = p1; p1 = p2;
        }
        return;
    }
    DDI dp0 = ddi_pt(0.0), dp1 = ddi_pt(1.0);
    DDI d20 = ddi_pt(0.0), d21 = ddi_pt(0.0);
    DDI d30 = ddi_pt(0.0), d31 = ddi_pt(0.0);
    dpIv[1] = iv_pt(1.0); d2Iv[1] = iv_pt(0.0); d3Iv[1] = iv_pt(0.0);
    for (uint32_t k = 1u; k < d_ang; ++k) {
        uint32_t l = k + 1u;
        DDI c1 = gt->c1[k], dk = gt->dk[k], invD = gt->invD[k];
        DDI p2 = ddi_mul(ddi_sub(ddi_mul(ddi_mul(c1, mD), p1), ddi_mul(dk, p0)), invD);
        DDI dp2 = ddi_mul(ddi_sub(ddi_mul(c1, ddi_add(p1, ddi_mul(mD, dp1))), ddi_mul(dk, dp0)), invD);
        DDI d22 = ddi_mul(ddi_sub(ddi_mul(c1, ddi_add(ddi_mul(ddi_pt(2.0), dp1), ddi_mul(mD, d21))), ddi_mul(dk, d20)), invD);
        DDI d32 = ddi_mul(ddi_sub(ddi_mul(c1, ddi_add(ddi_mul(ddi_pt(3.0), d21), ddi_mul(mD, d31))), ddi_mul(dk, d30)), invD);
        pIv[l] = ddi_to_iv(p2);
        dpIv[l] = ddi_to_iv(dp2);
        d2Iv[l] = ddi_to_iv(d22);
        d3Iv[l] = ddi_to_iv(d32);
        p0 = p1; p1 = p2; dp0 = dp1; dp1 = dp2; d20 = d21; d21 = d22; d30 = d31; d31 = d32;
    }
}

static void eval_geg_contract_4(const GegTable *gt, const Iv *coeffs, Iv m4_bound, double h,
                                const Iv *pIv, const Iv *dpIv, const Iv *d2Iv, const Iv *d3Iv,
                                Iv *val_out, Iv *der_out) {
    uint32_t d_ang = gt->d_ang;
    if (h == 0.0 && !der_out) {
        Iv f0 = coeffs[0];
        for (uint32_t l = 1u; l <= d_ang; ++l) f0 = iv_add(f0, iv_mul(coeffs[l], pIv[l]));
        *val_out = f0;
        return;
    }
    Iv f0 = coeffs[0], f1 = iv_pt(0.0), f2 = iv_pt(0.0), f3 = iv_pt(0.0);
    for (uint32_t l = 1u; l <= d_ang; ++l) {
        f0 = iv_add(f0, iv_mul(coeffs[l], pIv[l]));
        f1 = iv_add(f1, iv_mul(coeffs[l], dpIv[l]));
        if (h > 0.0) {
            f2 = iv_add(f2, iv_mul(coeffs[l], d2Iv[l]));
            f3 = iv_add(f3, iv_mul(coeffs[l], d3Iv[l]));
        }
    }
    if (h == 0.0) {
        *val_out = f0;
        if (der_out) *der_out = f1;
        return;
    }
    double h2 = mul_hi(h, h);
    double h3 = mul_hi(h2, h);
    double h4 = mul_hi(h2, h2);
    Iv dx = iv_of(-h, h);
    Iv dx2 = iv_of(0.0, h2);
    Iv dx3 = iv_of(-h3, h3);
    Iv rVal = iv_mul(m4_bound, iv_mul(iv_of(0.0, h4), gt->inv24));
    Iv rDer = iv_mul(m4_bound, iv_mul(iv_of(0.0, h3), gt->inv6));
    Iv t01 = iv_add(f0, iv_mul(dx, f1));
    Iv t23 = iv_add(iv_mul(iv_scale(dx2, 0.5), f2), iv_mul(iv_mul(dx3, gt->inv6), f3));
    *val_out = iv_add(iv_add(t01, t23), iv_of(-rVal.hi, rVal.hi));
    if (der_out) {
        Iv d01 = iv_add(f1, iv_mul(dx, f2));
        Iv d2t = iv_mul(iv_scale(dx2, 0.5), f3);
        *der_out = iv_add(iv_add(d01, d2t), iv_of(-rDer.hi, rDer.hi));
    }
}

static void eval_geg_val_deriv_ddi(const GegTable *gt, const Iv *coeffs, Iv m4_bound,
                                   Iv thIv, Iv *val_out, Iv *der_out) {
    double mid = 0.5 * (thIv.lo + thIv.hi);
    double h1 = sub_hi(thIv.hi, mid), h2 = sub_hi(mid, thIv.lo);
    double h = (h1 > h2) ? h1 : h2;
    bool need_d = (h > 0.0) || (der_out != NULL);
    Iv pIv[129], dpIv[129], d2Iv[129], d3Iv[129];
    eval_geg_basis_pt_ddi(gt, mid, need_d, pIv, dpIv, d2Iv, d3Iv);
    eval_geg_contract_4(gt, coeffs, m4_bound, h, pIv, dpIv, d2Iv, d3Iv, val_out, der_out);
}

static void eval_geg_iv(uint32_t dim, uint32_t d_ang, Iv t, Iv *out) {
    out[0] = iv_pt(1.0);
    if (d_ang == 0u) return;
    out[1] = t;
    double dm2 = (double)(dim - 2u);
    for (uint32_t k = 1u; k < d_ang; ++k) {
        double dk = (double)k;
        Iv num = iv_sub(iv_mul(iv_mul(iv_pt(2.0 * dk + dm2), t), out[k]), iv_mul(iv_pt(dk), out[k - 1u]));
        Iv nxt;
        iv_div(num, iv_pt(dk + dm2), &nxt);
        if (t.lo >= -1.0 && t.hi <= 1.0) {
            if (nxt.lo < -1.0) nxt.lo = -1.0;
            if (nxt.hi > 1.0) nxt.hi = 1.0;
        }
        out[k + 1u] = nxt;
    }
}

static void eval_shell_iv(uint32_t mr, double gamma, Iv v, Iv *r) {
    r[0] = iv_pt(1.0);
    if (mr <= 1u) return;
    Iv ue = iv_exp(iv_mul(iv_pt(-gamma), iv_sub(v, iv_pt(1.0))));
    Iv q = iv_sub(iv_scale(ue, 2.0), iv_pt(1.0));
    Iv t0 = iv_pt(1.0), t1 = q;
    if (t1.lo < -1.0) t1.lo = -1.0; if (t1.hi > 1.0) t1.hi = 1.0;
    r[1] = ue;
    if (mr == 2u) return;
    r[2] = iv_mul(ue, t1);
    for (uint32_t j = 3u; j < mr; ++j) {
        Iv t2 = iv_sub(iv_mul(iv_scale(q, 2.0), t1), t0);
        if (t2.lo < -1.0) t2.lo = -1.0; if (t2.hi > 1.0) t2.hi = 1.0;
        r[j] = iv_mul(ue, t2);
        t0 = t1; t1 = t2;
    }
}

static void eval_shell_deriv_iv(uint32_t mr, double gamma, Iv v, Iv *r, Iv *dr) {
    r[0] = iv_pt(1.0);
    dr[0] = iv_pt(0.0);
    if (mr <= 1u) return;
    Iv ue = iv_exp(iv_mul(iv_pt(-gamma), iv_sub(v, iv_pt(1.0))));
    Iv due = iv_mul(iv_pt(-gamma), ue);
    Iv q = iv_sub(iv_scale(ue, 2.0), iv_pt(1.0));
    Iv dq = iv_scale(due, 2.0);
    Iv t0 = iv_pt(1.0), dt0 = iv_pt(0.0);
    Iv t1 = q, dt1 = dq;
    if (t1.lo < -1.0) t1.lo = -1.0; if (t1.hi > 1.0) t1.hi = 1.0;
    r[1] = ue; dr[1] = due;
    if (mr == 2u) return;
    r[2] = iv_mul(ue, t1);
    dr[2] = iv_add(iv_mul(due, t1), iv_mul(ue, dt1));
    for (uint32_t j = 3u; j < mr; ++j) {
        Iv t2 = iv_sub(iv_mul(iv_scale(q, 2.0), t1), t0);
        Iv dt2 = iv_sub(iv_scale(iv_add(iv_mul(dq, t1), iv_mul(q, dt1)), 2.0), dt0);
        if (t2.lo < -1.0) t2.lo = -1.0; if (t2.hi > 1.0) t2.hi = 1.0;
        r[j] = iv_mul(ue, t2);
        dr[j] = iv_add(iv_mul(due, t2), iv_mul(ue, dt2));
        t0 = t1; dt0 = dt1; t1 = t2; dt1 = dt2;
    }
}

typedef struct { Iv v, dt, du, dx; } Dual3;
static Dual3 d3_const(double c) { Dual3 r = {iv_pt(c), iv_pt(0.0), iv_pt(0.0), iv_pt(0.0)}; return r; }
static Dual3 d3_add(Dual3 a, Dual3 b) {
    Dual3 r = {iv_add(a.v, b.v), iv_add(a.dt, b.dt), iv_add(a.du, b.du), iv_add(a.dx, b.dx)}; return r;
}
static Dual3 d3_sub(Dual3 a, Dual3 b) {
    Dual3 r = {iv_sub(a.v, b.v), iv_sub(a.dt, b.dt), iv_sub(a.du, b.du), iv_sub(a.dx, b.dx)}; return r;
}
static Dual3 d3_scale(Dual3 a, double s) {
    Dual3 r = {iv_scale(a.v, s), iv_scale(a.dt, s), iv_scale(a.du, s), iv_scale(a.dx, s)}; return r;
}
static Dual3 d3_mul(Dual3 a, Dual3 b) {
    Dual3 r = {iv_mul(a.v, b.v),
               iv_add(iv_mul(a.dt, b.v), iv_mul(a.v, b.dt)),
               iv_add(iv_mul(a.du, b.v), iv_mul(a.v, b.du)),
               iv_add(iv_mul(a.dx, b.v), iv_mul(a.v, b.dx))};
    return r;
}
static Dual3 d3_div(Dual3 a, Dual3 b) {
    Iv q, invB; iv_div(a.v, b.v, &q); iv_div(iv_pt(1.0), b.v, &invB);
    Dual3 r = {q,
               iv_mul(iv_sub(a.dt, iv_mul(q, b.dt)), invB),
               iv_mul(iv_sub(a.du, iv_mul(q, b.du)), invB),
               iv_mul(iv_sub(a.dx, iv_mul(q, b.dx)), invB)};
    return r;
}
static Dual3 d3_sqrt(Dual3 a) {
    Iv s = iv_sqrt(a.v), inv2s; iv_div(iv_pt(0.5), s, &inv2s);
    Dual3 r = {s, iv_mul(a.dt, inv2s), iv_mul(a.du, inv2s), iv_mul(a.dx, inv2s)}; return r;
}
static Dual3 d3_exp(Dual3 a) {
    Iv e = iv_exp(a.v);
    Dual3 r = {e, iv_mul(e, a.dt), iv_mul(e, a.du), iv_mul(e, a.dx)}; return r;
}
static Dual3 d3_log(Dual3 a) {
    Iv lv = iv_log(a.v), invA; iv_div(iv_pt(1.0), a.v, &invA);
    Dual3 r = {lv, iv_mul(a.dt, invA), iv_mul(a.du, invA), iv_mul(a.dx, invA)}; return r;
}

typedef struct { Iv v, du, dx; } Dual2;
static Dual2 d2_const(double c) { Dual2 r = {iv_pt(c), iv_pt(0.0), iv_pt(0.0)}; return r; }
static Dual2 d2_add(Dual2 a, Dual2 b) { Dual2 r = {iv_add(a.v, b.v), iv_add(a.du, b.du), iv_add(a.dx, b.dx)}; return r; }
static Dual2 d2_sub(Dual2 a, Dual2 b) { Dual2 r = {iv_sub(a.v, b.v), iv_sub(a.du, b.du), iv_sub(a.dx, b.dx)}; return r; }
static Dual2 d2_scale(Dual2 a, double s) { Dual2 r = {iv_scale(a.v, s), iv_scale(a.du, s), iv_scale(a.dx, s)}; return r; }
static Dual2 d2_mul(Dual2 a, Dual2 b) {
    Dual2 r = {iv_mul(a.v, b.v),
               iv_add(iv_mul(a.du, b.v), iv_mul(a.v, b.du)),
               iv_add(iv_mul(a.dx, b.v), iv_mul(a.v, b.dx))};
    return r;
}
static Dual2 d2_div(Dual2 a, Dual2 b) {
    Iv q, invB; iv_div(a.v, b.v, &q); iv_div(iv_pt(1.0), b.v, &invB);
    Dual2 r = {q, iv_mul(iv_sub(a.du, iv_mul(q, b.du)), invB), iv_mul(iv_sub(a.dx, iv_mul(q, b.dx)), invB)};
    return r;
}
static Dual2 d2_sqrt(Dual2 a) {
    Iv s = iv_sqrt(a.v), inv2s; iv_div(iv_pt(0.5), s, &inv2s);
    Dual2 r = {s, iv_mul(a.du, inv2s), iv_mul(a.dx, inv2s)};
    return r;
}
static Dual2 d2_exp(Dual2 a) {
    Iv e = iv_exp(a.v);
    Dual2 r = {e, iv_mul(e, a.du), iv_mul(e, a.dx)};
    return r;
}
static Dual2 d2_log(Dual2 a) {
    Iv lv = iv_log(a.v), invA; iv_div(iv_pt(1.0), a.v, &invA);
    Dual2 r = {lv, iv_mul(a.du, invA), iv_mul(a.dx, invA)};
    return r;
}

typedef struct {
    bool pass;
    bool psd_ok;
    bool pair_compact_ok;
    bool pair_tail_ok;
    bool tri1_ok, tri2_ok, tri3_ok, tri4_ok;
    double derived_density_hi;
    double total_sec;
    const char *fail_stage;
} VerifyReport;

static VerifyReport verify_cert(const Sp3Cert *c) {
    VerifyReport rep;
    memset(&rep, 0, sizeof(rep));
    rep.fail_stage = "none";
    double t0 = wall_sec();

    uint32_t m0 = (c->D % 2u == 1u) ? ((c->D + 1u) / 2u) : (c->D / 2u + 1u);
    uint32_t m1 = (c->D % 2u == 1u) ? ((c->D + 1u) / 2u) : (c->D / 2u);
    uint32_t mr = c->mr;
    if (c->dim < 2u || c->D < 4u || mr < 1u || mr > 16u || c->d_ang > 120u ||
        c->Q0.order != m0 || c->Q1.order != m1 || c->G0_aug.order != mr + 1u) {
        rep.fail_stage = "schema_mismatch"; rep.total_sec = wall_sec() - t0; return rep;
    }

    /* 1. Exact BigInt PD check of ALL matrices */
    uint32_t fp = 0u;
    bool pd = verify_dd_matrix_pd_bigint(m0, c->Q0.hi, c->Q0.lo, &fp) &&
              verify_dd_matrix_pd_bigint(m1, c->Q1.hi, c->Q1.lo, &fp) &&
              verify_dd_matrix_pd_bigint(mr + 1u, c->G0_aug.hi, c->G0_aug.lo, &fp);
    for (uint32_t l = 0; l < c->d_ang && pd; ++l) {
        if (c->Gl[l].order != mr) { pd = false; break; }
        pd = pd && verify_dd_matrix_pd_bigint(mr, c->Gl[l].hi, c->Gl[l].lo, &fp);
    }
    rep.psd_ok = pd;
    if (!pd) { rep.fail_stage = "exact_bigint_pd"; rep.total_sec = wall_sec() - t0; return rep; }

    /* 2. Exact 106-bit DDI Laguerre product table & pHat(s), p(s), p'(s) reconstruction */
    DDI alphaDdi;
    ddi_div(ddi_pt((double)c->dim - 2.0), ddi_pt(2.0), &alphaDdi);
    size_t Dp1 = (size_t)c->D + 1u;
    DDI ***prod = (DDI ***)malloc(m0 * sizeof(DDI **));
    DDI *sTmp = (DDI *)malloc((Dp1 + 4u) * sizeof(DDI));
    for (uint32_t i = 0; i < m0; ++i) {
        prod[i] = (DDI **)malloc(m0 * sizeof(DDI *));
        for (uint32_t j = 0; j < m0; ++j) prod[i][j] = (DDI *)calloc((size_t)(i + j + 2u), sizeof(DDI));
        prod[i][0][i] = ddi_pt(1.0);
        if (m0 > 1u) {
            mul_s_lag_ddi(alphaDdi, prod[i][0], i + 1u, sTmp);
            prod[i][1][i] = ddi_pt(1.0);
            DDI inv1A; ddi_div(ddi_pt(1.0), ddi_add(ddi_pt(1.0), alphaDdi), &inv1A);
            for (size_t k = 0; k <= (size_t)i + 1u; ++k) prod[i][1][k] = ddi_sub(prod[i][1][k], ddi_mul(inv1A, sTmp[k]));
        }
        for (uint32_t j = 2u; j < m0; ++j) {
            mul_s_lag_ddi(alphaDdi, prod[i][j - 1u], i + j, sTmp);
            DDI dj = ddi_pt((double)j), den = ddi_add(dj, alphaDdi);
            DDI c1, cS, c2;
            ddi_div(ddi_add(ddi_sub(ddi_mul(dj, ddi_pt(2.0)), ddi_pt(1.0)), alphaDdi), den, &c1);
            ddi_div(ddi_pt(-1.0), den, &cS);
            ddi_div(ddi_pt(-(double)(j - 1u)), den, &c2);
            for (size_t k = 0; k < (size_t)(i + j); ++k) prod[i][j][k] = ddi_add(prod[i][j][k], ddi_mul(c1, prod[i][j - 1u][k]));
            for (size_t k = 0; k <= (size_t)(i + j); ++k) prod[i][j][k] = ddi_add(prod[i][j][k], ddi_mul(cS, sTmp[k]));
            for (size_t k = 0; k < (size_t)(i + j - 1u); ++k) prod[i][j][k] = ddi_add(prod[i][j][k], ddi_mul(c2, prod[i][j - 2u][k]));
        }
    }

    DDI *pHat = (DDI *)calloc(Dp1, sizeof(DDI));
    for (uint32_t i = 0; i < m0; ++i) {
        for (uint32_t j = 0; j <= i; ++j) {
            size_t idx = (size_t)i * m0 + j;
            DDI qij = ddi_from_dd(c->Q0.hi[idx], c->Q0.lo[idx]);
            DDI w = (i == j) ? qij : ddi_mul(qij, ddi_pt(2.0));
            for (size_t k = 0; k <= (size_t)(i + j) && k <= c->D; ++k) pHat[k] = ddi_add(pHat[k], ddi_mul(w, prod[i][j][k]));
        }
    }
    for (uint32_t i = 0; i < m1; ++i) {
        for (uint32_t j = 0; j <= i; ++j) {
            size_t idx = (size_t)i * m1 + j;
            DDI qij = ddi_from_dd(c->Q1.hi[idx], c->Q1.lo[idx]);
            DDI w = (i == j) ? qij : ddi_mul(qij, ddi_pt(2.0));
            mul_s_lag_ddi(alphaDdi, prod[i][j], i + j + 1u, sTmp);
            for (size_t k = 0; k <= (size_t)(i + j + 1u) && k <= c->D; ++k) pHat[k] = ddi_add(pHat[k], ddi_mul(w, sTmp[k]));
        }
    }
    for (uint32_t i = 0; i < m0; ++i) { for (uint32_t j = 0; j < m0; ++j) free(prod[i][j]); free(prod[i]); }
    free(prod); free(sTmp);

    DDI *pDdi = (DDI *)malloc(Dp1 * sizeof(DDI));
    DDI *pDerivDdi = (DDI *)malloc(c->D * sizeof(DDI));
    DDI *pDeriv2Ddi = (DDI *)malloc((c->D - 1u) * sizeof(DDI));
    DDI pHat0Ddi = ddi_pt(0.0), p0Ddi = ddi_pt(0.0);
    for (uint32_t k = 0; k <= c->D; ++k) {
        pHat0Ddi = ddi_add(pHat0Ddi, pHat[k]);
        pDdi[k] = ((k & 1u) == 0u) ? pHat[k] : ddi_sub(ddi_pt(0.0), pHat[k]);
        p0Ddi = ddi_add(p0Ddi, pDdi[k]);
    }
    free(pHat);
    DDI alpha1Ddi = ddi_add(alphaDdi, ddi_pt(1.0));
    {
        DDI inv1A, inv2A;
        ddi_div(ddi_pt(1.0), alpha1Ddi, &inv1A);
        ddi_div(ddi_pt(1.0), ddi_add(alphaDdi, ddi_pt(2.0)), &inv2A);
        for (uint32_t k = 1u; k <= c->D; ++k) {
            pDerivDdi[k - 1u] = ddi_mul(pDdi[k], ddi_mul(ddi_pt(-(double)k), inv1A));
        }
        for (uint32_t j = 1u; j < c->D; ++j) {
            pDeriv2Ddi[j - 1u] = ddi_mul(pDerivDdi[j], ddi_mul(ddi_pt(-(double)j), inv2A));
        }
    }
    Iv pHat0 = ddi_to_iv(pHat0Ddi), p0 = ddi_to_iv(p0Ddi);
    if (!(pHat0.lo > 0.0)) { free(pDdi); free(pDerivDdi); free(pDeriv2Ddi); rep.fail_stage = "phat0_not_pos"; rep.total_sec = wall_sec() - t0; return rep; }

    bool diag = (getenv("SP3_DIAG") != NULL);

    /* Convert G0_aug and Gl to Iv */
    Iv G0[17 * 17];
    for (size_t idx = 0; idx < (size_t)(mr + 1u) * (mr + 1u); ++idx)
        G0[idx] = iv_add(iv_pt(c->G0_aug.hi[idx]), iv_pt(c->G0_aug.lo[idx]));
    Iv Gl[128][16 * 16];
    for (uint32_t l = 0; l < c->d_ang; ++l)
        for (size_t idx = 0; idx < (size_t)mr * mr; ++idx)
            Gl[l][idx] = iv_add(iv_pt(c->Gl[l].hi[idx]), iv_pt(c->Gl[l].lo[idx]));
    Iv diagM[16 * 16];
    for (uint32_t i = 0; i < mr; ++i) {
        for (uint32_t j = 0; j < mr; ++j) {
            Iv s = G0[(1u + i) * (mr + 1u) + (1u + j)];
            for (uint32_t l = 0; l < c->d_ang; ++l) s = iv_add(s, Gl[l][i * mr + j]);
            diagM[i * mr + j] = s;
        }
    }

    /* 3a. Pair on [1, v_cut] via exact 1D MVT centering + 106-bit DDI Laguerre */
    {
        typedef struct { double lo, hi; uint32_t d; } Seg1;
        size_t cap = 4096u, sp = 0u;
        Seg1 *st = (Seg1 *)malloc(cap * sizeof(Seg1));
        for (uint32_t i = 64u; i > 0u; --i) {
            st[sp++] = (Seg1){1.0 + (c->v_cut - 1.0) * (double)(i - 1u) / 64.0,
                              1.0 + (c->v_cut - 1.0) * (double)i / 64.0, 0u};
        }
        bool ok = true;
        uint64_t boxes = 0;
        while (sp > 0u) {
            Seg1 cur = st[--sp];
            if (++boxes > 250000u) {
                if (diag) fprintf(stderr, "[SP3_DIAG] pair_compact cap at [%.10f,%.10f] d=%u\n", cur.lo, cur.hi, cur.d);
                ok = false; break;
            }
            Iv vIv = iv_of(cur.lo, cur.hi);
            Iv sIv = iv_mul(iv_pt(c->s0), vIv);
            Iv pv = eval_lag_poly_mvt_ddi(alphaDdi, c->D, pDdi, pDerivDdi, sIv);
            Iv eIv = iv_exp(iv_neg(iv_scale(sIv, 0.5)));
            Iv fv = iv_mul(pv, eIv);
            Iv psi0 = iv_psi0(vIv, c->two_a, c->b_decay);
            Iv r[16], dr[16];
            eval_shell_deriv_iv(mr, c->gamma_decay, vIv, r, dr);
            Iv k0x = iv_pt(0.0), kxx = iv_pt(0.0);
            for (uint32_t i = 0; i < mr; ++i) {
                k0x = iv_add(k0x, iv_mul(G0[1u + i], r[i]));
                for (uint32_t j = 0; j < mr; ++j) kxx = iv_add(kxx, iv_mul(diagM[i * mr + j], iv_mul(r[i], r[j])));
            }
            Iv val = iv_add(iv_add(fv, iv_mul(iv_scale(psi0, 2.0), k0x)), iv_mul(iv_mul(psi0, psi0), kxx));
            if (val.hi <= 0.0) continue;

            double mid = 0.5 * (cur.lo + cur.hi);
            DDI sMid = ddi_mul(ddi_pt(c->s0), ddi_pt(mid));
            Iv pm = ddi_to_iv(eval_lag_poly_at_ddi(alphaDdi, c->D, pDdi, sMid));
            Iv em = iv_exp(iv_neg(iv_scale(ddi_to_iv(sMid), 0.5)));
            Iv fm = iv_mul(pm, em);
            Iv psi0m = iv_psi0_pt(mid, c->two_a, c->b_decay);
            Iv rm[16]; eval_shell_iv(mr, c->gamma_decay, iv_pt(mid), rm);
            Iv k0xm = iv_pt(0.0), kxxm = iv_pt(0.0);
            for (uint32_t i = 0; i < mr; ++i) {
                k0xm = iv_add(k0xm, iv_mul(G0[1u + i], rm[i]));
                for (uint32_t j = 0; j < mr; ++j) kxxm = iv_add(kxxm, iv_mul(diagM[i * mr + j], iv_mul(rm[i], rm[j])));
            }
            Iv fMid = iv_add(iv_add(fm, iv_mul(iv_scale(psi0m, 2.0), k0xm)), iv_mul(iv_mul(psi0m, psi0m), kxxm));
            if (fMid.lo > 0.0) {
                if (diag) fprintf(stderr, "[SP3_DIAG] pair_compact pos mid=%.10f val=[%.3e,%.3e]\n", mid, fMid.lo, fMid.hi);
                ok = false; break;
            }
            Iv dpv = eval_lag_poly_mvt_ddi(alpha1Ddi, c->D - 1u, pDerivDdi, pDeriv2Ddi, sIv);
            Iv dfv = iv_mul(iv_pt(c->s0), iv_mul(iv_sub(dpv, iv_scale(pv, 0.5)), eIv));
            Iv invV; iv_div(iv_pt(1.0), vIv, &invV);
            Iv dpsi0 = iv_mul(psi0, iv_sub(iv_scale(invV, 0.5 * (double)c->two_a), iv_pt(c->b_decay)));
            Iv dk0x = iv_pt(0.0), dkxx = iv_pt(0.0);
            for (uint32_t i = 0; i < mr; ++i) {
                dk0x = iv_add(dk0x, iv_mul(G0[1u + i], dr[i]));
                for (uint32_t j = 0; j < mr; ++j) {
                    Iv drr = iv_add(iv_mul(dr[i], r[j]), iv_mul(r[i], dr[j]));
                    dkxx = iv_add(dkxx, iv_mul(diagM[i * mr + j], drr));
                }
            }
            Iv dTerm2 = iv_scale(iv_add(iv_mul(dpsi0, k0x), iv_mul(psi0, dk0x)), 2.0);
            Iv dTerm3 = iv_add(iv_mul(iv_scale(iv_mul(psi0, dpsi0), 2.0), kxx), iv_mul(iv_mul(psi0, psi0), dkxx));
            Iv dF = iv_add(dfv, iv_add(dTerm2, dTerm3));
            double h1 = sub_hi(cur.hi, mid), h2 = sub_hi(mid, cur.lo);
            double h = (h1 > h2) ? h1 : h2;
            double mvHi = add_hi(fMid.hi, mul_hi(h, iv_maxabs(dF)));
            if (mvHi <= 0.0) continue;

            if (cur.d >= 46u || !(mid > cur.lo && mid < cur.hi)) {
                if (diag) fprintf(stderr, "[SP3_DIAG] pair_compact maxdep=%u mid=%.12f fMid=[%.3e,%.3e] mvHi=%.3e |dF|=%.3e\n",
                                  cur.d, mid, fMid.lo, fMid.hi, mvHi, iv_maxabs(dF));
                ok = false; break;
            }
            if (sp + 2u > cap) { cap *= 2u; st = (Seg1 *)realloc(st, cap * sizeof(Seg1)); }
            st[sp++] = (Seg1){mid, cur.hi, cur.d + 1u};
            st[sp++] = (Seg1){cur.lo, mid, cur.d + 1u};
        }
        if (diag && ok) fprintf(stderr, "[SP3_DIAG] pair_compact PASS boxes=%llu\n", (unsigned long long)boxes);
        free(st);
        rep.pair_compact_ok = ok;
    }

    /* 3b. Pair tail on [v_cut, +inf): 106-bit DDI Shifted-Taylor Mobius-Bernstein + kernel tail */
    {
        Iv sCutIv = iv_mul(iv_pt(c->s0), iv_pt(c->v_cut));
        bool mob = verify_mobius_tail_ddi(alphaDdi, c->D, sCutIv.lo, pDdi);
        bool mono = (c->v_cut * c->b_decay >= 0.5 * (double)c->two_a);
        Iv eGam = iv_exp(iv_mul(iv_pt(-c->gamma_decay), iv_pt(c->v_cut - 1.0)));
        Iv psiC = iv_psi0_pt(c->v_cut, c->two_a, c->b_decay);
        Iv rhs = iv_scale(G0[1u], 2.0);
        for (uint32_t j = 1u; j < mr; ++j) rhs = iv_add(rhs, iv_mul(iv_pt(2.0 * iv_maxabs(G0[1u + j])), eGam));
        Iv db = iv_pt(0.0);
        for (uint32_t i = 0; i < mr; ++i) {
            for (uint32_t j = 0; j < mr; ++j) {
                Iv t = iv_pt(iv_maxabs(diagM[i * mr + j]));
                if (i > 0u) t = iv_mul(t, eGam);
                if (j > 0u) t = iv_mul(t, eGam);
                db = iv_add(db, t);
            }
        }
        rhs = iv_add(rhs, iv_mul(psiC, db));
        rep.pair_tail_ok = mob && mono && (rhs.hi <= 0.0);
    }
    free(pDdi); free(pDerivDdi); free(pDeriv2Ddi);

    /* Exact power-of-2 congruence rescaling of G0[1+i,1+j] & Gl for homogeneous triangle checks */
    Iv G0s[17 * 17];
    Iv Gls[128][16 * 16];
    double inv_scale = 1.0;
    {
        double ref = fabs(G0[(mr + 1u) + 1u].hi);
        if (ref > 0.0 && isfinite(ref)) {
            int e = 0;
            (void)frexp(ref, &e);
            inv_scale = ldexp(1.0, -e);
        }
    }
    Iv M1 = iv_pt(0.0), M2 = iv_pt(0.0), Mall = iv_pt(0.0);
    for (uint32_t i = 0; i < mr; ++i) {
        for (uint32_t j = 0; j < mr; ++j) {
            G0s[(1u + i) * (mr + 1u) + (1u + j)] = iv_scale(G0[(1u + i) * (mr + 1u) + (1u + j)], inv_scale);
            double ab = iv_maxabs(G0s[(1u + i) * (mr + 1u) + (1u + j)]);
            for (uint32_t l = 0; l < c->d_ang; ++l) {
                Gls[l][i * mr + j] = iv_scale(Gl[l][i * mr + j], inv_scale);
                ab += iv_maxabs(Gls[l][i * mr + j]);
            }
            Mall = iv_add(Mall, iv_pt(ab));
            if (i == 0u && j > 0u) M1 = iv_add(M1, iv_pt(ab));
            if (i > 0u && j > 0u) M2 = iv_add(M2, iv_pt(ab));
        }
    }

    /* 4. Global Cyclic Triangle Proof on ALL {T >= 1, u >= 1, -1 <= t <= 1/(2u)} */
    GegTable gt;
    init_geg_table(&gt, c->dim, c->d_ang);
    bool use_allscale = (mr == 1u) && (c->b_decay >= 0.5 * (double)c->two_a);
    if (use_allscale) {
        Iv qCoeffs[129];
        qCoeffs[0] = G0s[(mr + 1u) + 1u];
        for (uint32_t l = 1u; l <= c->d_ang; ++l) qCoeffs[l] = Gls[l - 1u][0];
        Iv m4B = compute_geg_m4_bound(c->dim, c->d_ang, qCoeffs);
        typedef struct { double lo, hi; uint32_t d; } Seg1;
        bool qNegOk = true;
        double maxQHi = -INFINITY;
        {
            size_t cap = 1024u, sp = 0u;
            Seg1 *st = (Seg1 *)malloc(cap * sizeof(Seg1));
            for (uint32_t i = 0; i < 64u; ++i)
                st[sp++] = (Seg1){-1.0 + 1.5 * (double)i / 64.0, -1.0 + 1.5 * (double)(i + 1u) / 64.0, 0u};
            uint64_t bq = 0;
            while (sp > 0u) {
                Seg1 cur = st[--sp];
                if (++bq > 50000u) { qNegOk = false; break; }
                Iv qv; eval_geg_val_deriv_ddi(&gt, qCoeffs, m4B, iv_of(cur.lo, cur.hi), &qv, NULL);
                if (qv.hi < 0.0) { if (qv.hi > maxQHi) maxQHi = qv.hi; continue; }
                double mid = 0.5 * (cur.lo + cur.hi);
                Iv mv; eval_geg_val_deriv_ddi(&gt, qCoeffs, m4B, iv_pt(mid), &mv, NULL);
                if (mv.lo >= 0.0 || cur.d >= 32u) { qNegOk = false; break; }
                if (sp + 2u > cap) { cap *= 2u; st = (Seg1 *)realloc(st, cap * sizeof(Seg1)); }
                st[sp++] = (Seg1){mid, cur.hi, cur.d + 1u};
                st[sp++] = (Seg1){cur.lo, mid, cur.d + 1u};
            }
            free(st);
        }
        double deltaQ = (qNegOk && maxQHi < 0.0) ? (-maxQHi) : 0.0;

        bool qSignOk = qNegOk && (deltaQ > 0.0);
        {
            size_t cap = 1024u, sp = 0u;
            Seg1 *st = (Seg1 *)malloc(cap * sizeof(Seg1));
            for (uint32_t i = 0; i < 64u; ++i)
                st[sp++] = (Seg1){0.5 + 0.5 * (double)i / 64.0, 0.5 + 0.5 * (double)(i + 1u) / 64.0, 0u};
            uint64_t bm = 0;
            while (qSignOk && sp > 0u) {
                Seg1 cur = st[--sp];
                if (++bm > 50000u) { qSignOk = false; break; }
                Iv qv, qd; eval_geg_val_deriv_ddi(&gt, qCoeffs, m4B, iv_of(cur.lo, cur.hi), &qv, &qd);
                if (qv.hi < 0.0 || qd.lo > 0.0) continue;
                double mid = 0.5 * (cur.lo + cur.hi);
                Iv mv, md; eval_geg_val_deriv_ddi(&gt, qCoeffs, m4B, iv_pt(mid), &mv, &md);
                if ((mv.lo >= 0.0 && md.hi <= 0.0) || cur.d >= 32u) { qSignOk = false; break; }
                if (sp + 2u > cap) { cap *= 2u; st = (Seg1 *)realloc(st, cap * sizeof(Seg1)); }
                st[sp++] = (Seg1){mid, cur.hi, cur.d + 1u};
                st[sp++] = (Seg1){cur.lo, mid, cur.d + 1u};
            }
            free(st);
        }

        bool ok2d = qSignOk;
        {
            typedef struct { double u0, u1, x0, x1; uint32_t d; } Box2;
            size_t cap = 8192u, sp = 0u;
            Box2 *st = (Box2 *)malloc(cap * sizeof(Box2));
            for (uint32_t iu = 0; iu < 16u; ++iu)
                for (uint32_t ix = 0; ix < 16u; ++ix)
                    st[sp++] = (Box2){1.0 + (c->u_max - 1.0) * (double)iu / 16.0,
                                      1.0 + (c->u_max - 1.0) * (double)(iu + 1u) / 16.0,
                                      (double)ix / 16.0, (double)(ix + 1u) / 16.0, 0u};
            uint64_t boxes = 0;
            while (ok2d && sp > 0u) {
                Box2 cur = st[--sp];
                ++boxes;
                double um = 0.5 * (cur.u0 + cur.u1), xm = 0.5 * (cur.x0 + cur.x1);
                /* Fast exact analytic prune: Q(t) <= -deltaQ < 0 ALWAYS on t in [-1, 0.5]!
                 * And |Q(x)| <= Mall ALWAYS! Plus if alp.hi <= 0.5 then Q(alp) <= -deltaQ < 0,
                 * and if bet.hi <= 0.5 then Q(bet) <= -deltaQ < 0! */
                Dual2 uD = {iv_of(cur.u0, cur.u1), iv_pt(1.0), iv_pt(0.0)};
                Dual2 xiD = {iv_of(cur.x0, cur.x1), iv_pt(0.0), iv_pt(1.0)};
                Dual2 tD = d2_add(d2_const(-1.0), d2_mul(xiD, d2_add(d2_const(1.0), d2_div(d2_const(0.5), uD))));
                if (tD.v.lo < -1.0) tD.v.lo = -1.0; if (tD.v.hi > 0.5 / cur.u0) tD.v.hi = 0.5 / cur.u0;
                Dual2 u2D = d2_mul(uD, uD);
                Dual2 delD = d2_mul(d2_sub(d2_const(1.0), xiD), d2_add(d2_const(1.0), d2_scale(uD, 2.0)));
                if (delD.v.lo < 0.0) delD.v.lo = 0.0;
                Dual2 w2D = d2_add(u2D, delD), wD = d2_sqrt(w2D);
                Dual2 alpD = d2_div(d2_add(d2_const(1.0), delD), d2_scale(wD, 2.0));
                if (alpD.v.lo < -1.0) alpD.v.lo = -1.0; if (alpD.v.hi > 1.0) alpD.v.hi = 1.0;
                Dual2 betD = d2_div(d2_sub(d2_add(d2_scale(u2D, 2.0), delD), d2_const(1.0)), d2_scale(d2_mul(uD, wD), 2.0));
                if (betD.v.lo < -1.0) betD.v.lo = -1.0; if (betD.v.hi > 1.0) betD.v.hi = 1.0;
                if (alpD.v.hi <= 0.5 && betD.v.hi <= 0.5) continue;
                Dual2 w13D = d2_exp(d2_sub(d2_scale(d2_log(d2_div(w2D, u2D)), 0.5 * (double)c->two_a), d2_scale(delD, c->b_decay)));
                Dual2 w23D = d2_exp(d2_sub(d2_scale(d2_log(w2D), 0.5 * (double)c->two_a), d2_scale(d2_sub(w2D, d2_const(1.0)), c->b_decay)));
                {
                    double posW = 0.0;
                    if (alpD.v.hi > 0.5) posW = add_hi(posW, w13D.v.hi);
                    if (betD.v.hi > 0.5) posW = add_hi(posW, w23D.v.hi);
                    if (mul_hi(posW, Mall.hi) < deltaQ) continue;
                }
                if (boxes > 10000000u) {
                    if (diag) fprintf(stderr, "[SP3_DIAG] allscale_2d cap boxes=%llu u=[%.6f,%.6f] xi=[%.6f,%.6f] d=%u\n",
                                      (unsigned long long)boxes, cur.u0, cur.u1, cur.x0, cur.x1, cur.d);
                    ok2d = false; break;
                }
                Iv midV;
                {
                    Iv uIv = iv_pt(um), xiIv = iv_pt(xm), inv2u;
                    iv_div(iv_pt(0.5), uIv, &inv2u);
                    Iv tIv = iv_add(iv_pt(-1.0), iv_mul(xiIv, iv_add(iv_pt(1.0), inv2u)));
                    if (tIv.lo < -1.0) tIv.lo = -1.0; if (tIv.hi > 1.0) tIv.hi = 1.0;
                    Iv u2 = iv_sq(uIv);
                    Iv del = iv_mul(iv_sub(iv_pt(1.0), xiIv), iv_add(iv_pt(1.0), iv_scale(uIv, 2.0)));
                    if (del.lo < 0.0) del.lo = 0.0;
                    Iv w2 = iv_add(u2, del), wIv = iv_sqrt(w2), alp, bet, w2u2;
                    iv_div(iv_add(iv_pt(1.0), del), iv_scale(wIv, 2.0), &alp);
                    if (alp.lo < -1.0) alp.lo = -1.0; if (alp.hi > 1.0) alp.hi = 1.0;
                    iv_div(iv_sub(iv_add(iv_scale(u2, 2.0), del), iv_pt(1.0)), iv_scale(iv_mul(uIv, wIv), 2.0), &bet);
                    if (bet.lo < -1.0) bet.lo = -1.0; if (bet.hi > 1.0) bet.hi = 1.0;
                    iv_div(w2, u2, &w2u2);
                    Iv w13 = iv_exp(iv_sub(iv_scale(iv_log(w2u2), 0.5 * (double)c->two_a), iv_mul(iv_pt(c->b_decay), del)));
                    Iv w23 = iv_exp(iv_sub(iv_scale(iv_log(w2), 0.5 * (double)c->two_a), iv_mul(iv_pt(c->b_decay), iv_sub(w2, iv_pt(1.0)))));
                    Iv q1, q2, q3;
                    eval_geg_val_deriv_ddi(&gt, qCoeffs, m4B, tIv, &q1, NULL);
                    eval_geg_val_deriv_ddi(&gt, qCoeffs, m4B, alp, &q2, NULL);
                    eval_geg_val_deriv_ddi(&gt, qCoeffs, m4B, bet, &q3, NULL);
                    midV = iv_add(q1, iv_add(iv_mul(w13, q2), iv_mul(w23, q3)));
                }
                if (midV.lo > 0.0) {
                    if (diag) fprintf(stderr, "[SP3_DIAG] allscale_2d pos mid u=%.8f xi=%.8f mid=[%.3e,%.3e] boxes=%llu\n",
                                      um, xm, midV.lo, midV.hi, (unsigned long long)boxes);
                    ok2d = false; break;
                }
                Iv q1v, q1d, q2v, q2d, q3v, q3d;
                eval_geg_val_deriv_ddi(&gt, qCoeffs, m4B, tD.v, &q1v, &q1d);
                eval_geg_val_deriv_ddi(&gt, qCoeffs, m4B, alpD.v, &q2v, &q2d);
                eval_geg_val_deriv_ddi(&gt, qCoeffs, m4B, betD.v, &q3v, &q3d);
                if (tD.v.hi <= 0.5 && q1v.hi > -deltaQ) q1v.hi = -deltaQ;
                if (alpD.v.hi <= 0.5 && q2v.hi > -deltaQ) q2v.hi = -deltaQ;
                if (betD.v.hi <= 0.5 && q3v.hi > -deltaQ) q3v.hi = -deltaQ;
                Dual2 Q1D = {q1v, iv_mul(q1d, tD.du), iv_mul(q1d, tD.dx)};
                Dual2 Q2D = {q2v, iv_mul(q2d, alpD.du), iv_mul(q2d, alpD.dx)};
                Dual2 Q3D = {q3v, iv_mul(q3d, betD.du), iv_mul(q3d, betD.dx)};
                Dual2 totD = d2_add(Q1D, d2_add(d2_mul(w13D, Q2D), d2_mul(w23D, Q3D)));
                double hU = mul_hi(0.5, sub_hi(cur.u1, cur.u0)), hX = mul_hi(0.5, sub_hi(cur.x1, cur.x0));
                double wU = mul_hi(hU, iv_maxabs(totD.du)), wX = mul_hi(hX, iv_maxabs(totD.dx));
                double rad = add_hi(wU, wX);
                double mvHi = add_hi(midV.hi, rad);
                double upper = (totD.v.hi < mvHi) ? totD.v.hi : mvHi;
                if (upper <= 0.0) continue;
                if (cur.d >= 44u) {
                    if (diag) fprintf(stderr, "[SP3_DIAG] allscale_2d maxdep u=%.8f xi=%.8f mid=[%.3e,%.3e] upper=%.3e\n",
                                      um, xm, midV.lo, midV.hi, upper);
                    ok2d = false; break;
                }
                if (sp + 2u > cap) { cap *= 2u; st = (Box2 *)realloc(st, cap * sizeof(Box2)); }
                if (wX >= wU) {
                    st[sp++] = (Box2){cur.u0, cur.u1, xm, cur.x1, cur.d + 1u};
                    st[sp++] = (Box2){cur.u0, cur.u1, cur.x0, xm, cur.d + 1u};
                } else {
                    st[sp++] = (Box2){um, cur.u1, cur.x0, cur.x1, cur.d + 1u};
                    st[sp++] = (Box2){cur.u0, um, cur.x0, cur.x1, cur.d + 1u};
                }
            }
            if (diag && ok2d) fprintf(stderr, "[SP3_DIAG] allscale_2d PASS boxes=%llu deltaQ=%.3e\n", (unsigned long long)boxes, deltaQ);
            free(st);
        }

        double tSplit = 0.48 - 1.0 / c->u_max;
        if (tSplit > 0.35) tSplit = 0.35;
        double u2Min = c->u_max * c->u_max;
        double rU = 1.0 + 1.0 / c->u_max;
        Iv w23Max = iv_psi0_pt(u2Min, c->two_a, c->b_decay);
        Iv w13Max = iv_exp(iv_sub(iv_scale(iv_log_pt(rU * rU), 0.5 * (double)c->two_a),
                                  iv_pt(c->b_decay * (1.0 + 2.0 * c->u_max * tSplit))));
        Iv tailErr = iv_mul(iv_add(w13Max, w23Max), Mall);
        bool tailOk = (tSplit > 0.0) && (u2Min * c->b_decay >= 0.5 * (double)c->two_a) && (tailErr.hi < deltaQ);

        rep.tri1_ok = ok2d;
        rep.tri2_ok = tailOk;
        rep.tri3_ok = qNegOk && qSignOk;
        rep.tri4_ok = qNegOk && qSignOk && tailOk;
    } else {
        /* Precompute Q_{ij}(theta) coefficient arrays and exact 4th-derivative bounds */
        Iv qMat[16 * 16][129];
        Iv m4Mat[16 * 16];
        for (uint32_t i = 0; i < mr; ++i) {
            for (uint32_t j = 0; j < mr; ++j) {
                uint32_t ij = i * mr + j;
                qMat[ij][0] = G0s[(1u + i) * (mr + 1u) + (1u + j)];
                for (uint32_t l = 1u; l <= c->d_ang; ++l) qMat[ij][l] = Gls[l - 1u][ij];
                m4Mat[ij] = compute_geg_m4_bound(c->dim, c->d_ang, qMat[ij]);
            }
        }
        /* 4a. TRI-R1: 3D MVT (Dual3 + 4th-order DDI Gegenbauer) */
        {
            typedef struct { double t0, t1, u0, u1, x0, x1; uint32_t d; } Box3;
            size_t cap = 16384u, sp = 0u;
            Box3 *st = (Box3 *)malloc(cap * sizeof(Box3));
            for (uint32_t it = 0; it < 6u; ++it)
                for (uint32_t iu = 0; iu < 6u; ++iu)
                    for (uint32_t ix = 0; ix < 6u; ++ix)
                        st[sp++] = (Box3){1.0 + (c->t_max - 1.0) * (double)it / 6.0, 1.0 + (c->t_max - 1.0) * (double)(it + 1u) / 6.0,
                                          1.0 + (c->u_max - 1.0) * (double)iu / 6.0, 1.0 + (c->u_max - 1.0) * (double)(iu + 1u) / 6.0,
                                          (double)ix / 6.0, (double)(ix + 1u) / 6.0, 0u};
            bool ok = true;
            uint64_t boxes = 0;
            while (sp > 0u) {
                Box3 cur = st[--sp];
                if (++boxes > 2500000u) {
                    if (diag) fprintf(stderr, "[SP3_DIAG] tri1 cap T=[%.5f,%.5f] u=[%.5f,%.5f] xi=[%.5f,%.5f] d=%u\n",
                                      cur.t0, cur.t1, cur.u0, cur.u1, cur.x0, cur.x1, cur.d);
                    ok = false; break;
                }
                double tm = 0.5 * (cur.t0 + cur.t1), um = 0.5 * (cur.u0 + cur.u1), xm = 0.5 * (cur.x0 + cur.x1);
                /* Midpoint value check (fast exact DDI Gegenbauer basis, value only) */
                Iv midV;
                {
                    Iv TIv = iv_pt(tm), uIv = iv_pt(um), xiIv = iv_pt(xm), inv2u;
                    iv_div(iv_pt(0.5), uIv, &inv2u);
                    Iv tIv = iv_add(iv_pt(-1.0), iv_mul(xiIv, iv_add(iv_pt(1.0), inv2u)));
                    if (tIv.lo < -1.0) tIv.lo = -1.0; if (tIv.hi > 1.0) tIv.hi = 1.0;
                    Iv u2 = iv_sq(uIv);
                    Iv del = iv_mul(iv_sub(iv_pt(1.0), xiIv), iv_add(iv_pt(1.0), iv_scale(uIv, 2.0)));
                    if (del.lo < 0.0) del.lo = 0.0;
                    Iv w2 = iv_add(u2, del), wIv = iv_sqrt(w2), alp, bet, w2u2;
                    iv_div(iv_add(iv_pt(1.0), del), iv_scale(wIv, 2.0), &alp);
                    if (alp.lo < -1.0) alp.lo = -1.0; if (alp.hi > 1.0) alp.hi = 1.0;
                    iv_div(iv_sub(iv_add(iv_scale(u2, 2.0), del), iv_pt(1.0)), iv_scale(iv_mul(uIv, wIv), 2.0), &bet);
                    if (bet.lo < -1.0) bet.lo = -1.0; if (bet.hi > 1.0) bet.hi = 1.0;
                    Iv v1 = TIv, v2 = iv_mul(TIv, u2), v3 = iv_mul(TIv, w2);
                    iv_div(w2, u2, &w2u2);
                    Iv w13 = iv_exp(iv_sub(iv_scale(iv_log(w2u2), 0.5 * (double)c->two_a), iv_mul(iv_pt(c->b_decay), iv_mul(TIv, del))));
                    Iv w23 = iv_exp(iv_sub(iv_scale(iv_log(w2), 0.5 * (double)c->two_a), iv_mul(iv_pt(c->b_decay), iv_mul(TIv, iv_sub(w2, iv_pt(1.0))))));
                    Iv r1[16], r2[16], r3[16];
                    eval_shell_iv(mr, c->gamma_decay, v1, r1);
                    eval_shell_iv(mr, c->gamma_decay, v2, r2);
                    eval_shell_iv(mr, c->gamma_decay, v3, r3);
                    double mt1 = 0.5 * (tIv.lo + tIv.hi), ht1 = fmax(sub_hi(tIv.hi, mt1), sub_hi(mt1, tIv.lo));
                    double mt2 = 0.5 * (alp.lo + alp.hi), ht2 = fmax(sub_hi(alp.hi, mt2), sub_hi(mt2, alp.lo));
                    double mt3 = 0.5 * (bet.lo + bet.hi), ht3 = fmax(sub_hi(bet.hi, mt3), sub_hi(mt3, bet.lo));
                    Iv p1[129], dp1[129], d21[129], d31[129];
                    Iv p2[129], dp2[129], d22[129], d32[129];
                    Iv p3[129], dp3[129], d23[129], d33[129];
                    eval_geg_basis_pt_ddi(&gt, mt1, ht1 > 0.0, p1, dp1, d21, d31);
                    eval_geg_basis_pt_ddi(&gt, mt2, ht2 > 0.0, p2, dp2, d22, d32);
                    eval_geg_basis_pt_ddi(&gt, mt3, ht3 > 0.0, p3, dp3, d23, d33);
                    Iv s1 = iv_pt(0.0), s2 = iv_pt(0.0), s3 = iv_pt(0.0);
                    for (uint32_t i = 0; i < mr; ++i) {
                        for (uint32_t j = 0; j < mr; ++j) {
                            uint32_t ij = i * mr + j;
                            Iv q1, q2, q3;
                            eval_geg_contract_4(&gt, qMat[ij], m4Mat[ij], ht1, p1, dp1, d21, d31, &q1, NULL);
                            eval_geg_contract_4(&gt, qMat[ij], m4Mat[ij], ht2, p2, dp2, d22, d32, &q2, NULL);
                            eval_geg_contract_4(&gt, qMat[ij], m4Mat[ij], ht3, p3, dp3, d23, d33, &q3, NULL);
                            s1 = iv_add(s1, iv_mul(iv_mul(r1[i], r2[j]), q1));
                            s2 = iv_add(s2, iv_mul(iv_mul(r1[i], r3[j]), q2));
                            s3 = iv_add(s3, iv_mul(iv_mul(r2[i], r3[j]), q3));
                        }
                    }
                    midV = iv_add(s1, iv_add(iv_mul(w13, s2), iv_mul(w23, s3)));
                }
                if (midV.lo > 0.0) {
                    if (diag) fprintf(stderr, "[SP3_DIAG] tri1 pos mid T=%.6f u=%.6f xi=%.6f mid=[%.3e,%.3e] d=%u boxes=%llu\n",
                                      tm, um, xm, midV.lo, midV.hi, cur.d, (unsigned long long)boxes);
                    ok = false; break;
                }
                Dual3 TD = {iv_of(cur.t0, cur.t1), iv_pt(1.0), iv_pt(0.0), iv_pt(0.0)};
                Dual3 uD = {iv_of(cur.u0, cur.u1), iv_pt(0.0), iv_pt(1.0), iv_pt(0.0)};
                Dual3 xiD = {iv_of(cur.x0, cur.x1), iv_pt(0.0), iv_pt(0.0), iv_pt(1.0)};
                Dual3 tD = d3_add(d3_const(-1.0), d3_mul(xiD, d3_add(d3_const(1.0), d3_div(d3_const(0.5), uD))));
                if (tD.v.lo < -1.0) tD.v.lo = -1.0; if (tD.v.hi > 0.5 / cur.u0) tD.v.hi = 0.5 / cur.u0;
                Dual3 u2D = d3_mul(uD, uD);
                Dual3 delD = d3_mul(d3_sub(d3_const(1.0), xiD), d3_add(d3_const(1.0), d3_scale(uD, 2.0)));
                if (delD.v.lo < 0.0) delD.v.lo = 0.0;
                Dual3 w2D = d3_add(u2D, delD), wD = d3_sqrt(w2D);
                Dual3 alpD = d3_div(d3_add(d3_const(1.0), delD), d3_scale(wD, 2.0));
                if (alpD.v.lo < -1.0) alpD.v.lo = -1.0; if (alpD.v.hi > 1.0) alpD.v.hi = 1.0;
                Dual3 betD = d3_div(d3_sub(d3_add(d3_scale(u2D, 2.0), delD), d3_const(1.0)), d3_scale(d3_mul(uD, wD), 2.0));
                if (betD.v.lo < -1.0) betD.v.lo = -1.0; if (betD.v.hi > 1.0) betD.v.hi = 1.0;
                Dual3 v1D = TD, v2D = d3_mul(TD, u2D), v3D = d3_mul(TD, w2D);
                Dual3 w13D = d3_exp(d3_sub(d3_scale(d3_log(d3_div(w2D, u2D)), 0.5 * (double)c->two_a),
                                           d3_scale(d3_mul(TD, delD), c->b_decay)));
                Dual3 w23D = d3_exp(d3_sub(d3_scale(d3_log(w2D), 0.5 * (double)c->two_a),
                                           d3_scale(d3_mul(TD, d3_sub(w2D, d3_const(1.0))), c->b_decay)));
                Iv r1v[16], r1d[16], r2v[16], r2d[16], r3v[16], r3d[16];
                eval_shell_deriv_iv(mr, c->gamma_decay, v1D.v, r1v, r1d);
                eval_shell_deriv_iv(mr, c->gamma_decay, v2D.v, r2v, r2d);
                eval_shell_deriv_iv(mr, c->gamma_decay, v3D.v, r3v, r3d);
                Dual3 R1[16], R2[16], R3[16];
                for (uint32_t i = 0; i < mr; ++i) {
                    R1[i] = (Dual3){r1v[i], iv_mul(r1d[i], v1D.dt), iv_mul(r1d[i], v1D.du), iv_mul(r1d[i], v1D.dx)};
                    R2[i] = (Dual3){r2v[i], iv_mul(r2d[i], v2D.dt), iv_mul(r2d[i], v2D.du), iv_mul(r2d[i], v2D.dx)};
                    R3[i] = (Dual3){r3v[i], iv_mul(r3d[i], v3D.dt), iv_mul(r3d[i], v3D.du), iv_mul(r3d[i], v3D.dx)};
                }
                double m1 = 0.5 * (tD.v.lo + tD.v.hi), h1 = fmax(sub_hi(tD.v.hi, m1), sub_hi(m1, tD.v.lo));
                double m2 = 0.5 * (alpD.v.lo + alpD.v.hi), h2 = fmax(sub_hi(alpD.v.hi, m2), sub_hi(m2, alpD.v.lo));
                double m3 = 0.5 * (betD.v.lo + betD.v.hi), h3 = fmax(sub_hi(betD.v.hi, m3), sub_hi(m3, betD.v.lo));
                Iv p1[129], dp1[129], d21[129], d31[129];
                Iv p2[129], dp2[129], d22[129], d32[129];
                Iv p3[129], dp3[129], d23[129], d33[129];
                eval_geg_basis_pt_ddi(&gt, m1, true, p1, dp1, d21, d31);
                eval_geg_basis_pt_ddi(&gt, m2, true, p2, dp2, d22, d32);
                eval_geg_basis_pt_ddi(&gt, m3, true, p3, dp3, d23, d33);
                Dual3 s1D = d3_const(0.0), s2D = d3_const(0.0), s3D = d3_const(0.0);
                for (uint32_t i = 0; i < mr; ++i) {
                    for (uint32_t j = 0; j < mr; ++j) {
                        uint32_t ij = i * mr + j;
                        Iv q1v, q1d, q2v, q2d, q3v, q3d;
                        eval_geg_contract_4(&gt, qMat[ij], m4Mat[ij], h1, p1, dp1, d21, d31, &q1v, &q1d);
                        eval_geg_contract_4(&gt, qMat[ij], m4Mat[ij], h2, p2, dp2, d22, d32, &q2v, &q2d);
                        eval_geg_contract_4(&gt, qMat[ij], m4Mat[ij], h3, p3, dp3, d23, d33, &q3v, &q3d);
                        Dual3 Q1 = {q1v, iv_pt(0.0), iv_mul(q1d, tD.du), iv_mul(q1d, tD.dx)};
                        Dual3 Q2 = {q2v, iv_pt(0.0), iv_mul(q2d, alpD.du), iv_mul(q2d, alpD.dx)};
                        Dual3 Q3 = {q3v, iv_pt(0.0), iv_mul(q3d, betD.du), iv_mul(q3d, betD.dx)};
                        s1D = d3_add(s1D, d3_mul(d3_mul(R1[i], R2[j]), Q1));
                        s2D = d3_add(s2D, d3_mul(d3_mul(R1[i], R3[j]), Q2));
                        s3D = d3_add(s3D, d3_mul(d3_mul(R2[i], R3[j]), Q3));
                    }
                }
                Dual3 totD = d3_add(s1D, d3_add(d3_mul(w13D, s2D), d3_mul(w23D, s3D)));
                double hT = fmax(sub_hi(cur.t1, tm), sub_hi(tm, cur.t0));
                double hU = fmax(sub_hi(cur.u1, um), sub_hi(um, cur.u0));
                double hX = fmax(sub_hi(cur.x1, xm), sub_hi(xm, cur.x0));
                double wT = mul_hi(hT, iv_maxabs(totD.dt));
                double wU = mul_hi(hU, iv_maxabs(totD.du));
                double wX = mul_hi(hX, iv_maxabs(totD.dx));
                double mvHi = add_hi(midV.hi, add_hi(wT, add_hi(wU, wX)));
                double upper = (totD.v.hi < mvHi) ? totD.v.hi : mvHi;
                if (upper <= 0.0) continue;
                if (cur.d >= 120u) {
                    if (diag) fprintf(stderr, "[SP3_DIAG] tri1 maxdep=%u T=%.12f u=%.12f xi=%.12f mid=[%.3e,%.3e] upper=%.3e w=(%.2e,%.2e,%.2e)\n",
                                      cur.d, tm, um, xm, midV.lo, midV.hi, upper, wT, wU, wX);
                    ok = false; break;
                }
                if (sp + 2u > cap) { cap *= 2u; st = (Box3 *)realloc(st, cap * sizeof(Box3)); }
                if (wX >= wU && wX >= wT && xm > cur.x0 && xm < cur.x1) {
                    st[sp++] = (Box3){cur.t0, cur.t1, cur.u0, cur.u1, xm, cur.x1, cur.d + 1u};
                    st[sp++] = (Box3){cur.t0, cur.t1, cur.u0, cur.u1, cur.x0, xm, cur.d + 1u};
                } else if (wU >= wT && um > cur.u0 && um < cur.u1) {
                    st[sp++] = (Box3){cur.t0, cur.t1, um, cur.u1, cur.x0, cur.x1, cur.d + 1u};
                    st[sp++] = (Box3){cur.t0, cur.t1, cur.u0, um, cur.x0, cur.x1, cur.d + 1u};
                } else if (tm > cur.t0 && tm < cur.t1) {
                    st[sp++] = (Box3){tm, cur.t1, cur.u0, cur.u1, cur.x0, cur.x1, cur.d + 1u};
                    st[sp++] = (Box3){cur.t0, tm, cur.u0, cur.u1, cur.x0, cur.x1, cur.d + 1u};
                } else {
                    if (diag) fprintf(stderr, "[SP3_DIAG] tri1 ulp_exhausted T=%.12f u=%.12f xi=%.12f\n", tm, um, xm);
                    ok = false; break;
                }
            }
            if (diag && ok) fprintf(stderr, "[SP3_DIAG] tri1 PASS boxes=%llu\n", (unsigned long long)boxes);
            free(st);
            rep.tri1_ok = ok;
        }
        /* 4b. TRI-R2: 2D MVT (Dual2 + 4th-order DDI Gegenbauer) */
        {
            double tSplit = 0.48 - 1.0 / c->u_max; if (tSplit > 0.35) tSplit = 0.35;
            double u2Min = c->u_max * c->u_max;
            bool monoU = (tSplit > 0.0) && (u2Min * c->b_decay >= 0.5 * (double)c->two_a);
            Iv eGamU = iv_exp(iv_mul(iv_pt(-c->gamma_decay), iv_pt(u2Min - 1.0)));
            Iv errU = iv_mul(iv_add(M1, M2), eGamU);
            Iv w23Max = iv_psi0_pt(u2Min, c->two_a, c->b_decay);
            Iv term3Max = iv_mul(w23Max, Mall);
            double rU = 1.0 + 1.0 / c->u_max;
            Iv w13Max2a = iv_exp(iv_sub(iv_scale(iv_log_pt(rU * rU), 0.5 * (double)c->two_a),
                                        iv_pt(c->b_decay * (1.0 + 2.0 * c->u_max * tSplit))));
            Iv add2a = iv_add(iv_add(errU, iv_mul(w13Max2a, Mall)), term3Max);
            Iv add2b = iv_add(errU, term3Max);
            double bounds[2][2] = {{-1.0, -tSplit}, {-tSplit, 1.0 / c->u_max + tSplit}};
            Iv adds[2] = {add2a, add2b};
            bool ok = monoU;
            typedef struct { double a0, a1, b0, b1; uint32_t d; } Box2;
            for (int pass = 0; pass < 2 && ok; ++pass) {
                double thLo = bounds[pass][0], thHi = bounds[pass][1];
                if (thLo < -1.0 || thHi > 1.0) { ok = false; break; }
                size_t cap = 4096u, sp = 0u;
                Box2 *st = (Box2 *)malloc(cap * sizeof(Box2));
                for (uint32_t i = 0; i < 8u; ++i)
                    for (uint32_t j = 0; j < 12u; ++j)
                        st[sp++] = (Box2){1.0 + (c->t_max - 1.0) * (double)i / 8.0, 1.0 + (c->t_max - 1.0) * (double)(i + 1u) / 8.0,
                                          thLo + (thHi - thLo) * (double)j / 12.0, thLo + (thHi - thLo) * (double)(j + 1u) / 12.0, 0u};
                uint64_t boxes = 0;
                while (sp > 0u) {
                    Box2 cur = st[--sp];
                    if (++boxes > 500000u) {
                        if (diag) fprintf(stderr, "[SP3_DIAG] tri2 pass=%d cap a=[%.5f,%.5f] b=[%.5f,%.5f]\n", pass, cur.a0, cur.a1, cur.b0, cur.b1);
                        ok = false; break;
                    }
                    double am = 0.5 * (cur.a0 + cur.a1), bm = 0.5 * (cur.b0 + cur.b1);
                    double hA = fmax(sub_hi(cur.a1, am), sub_hi(am, cur.a0));
                    double hB = fmax(sub_hi(cur.b1, bm), sub_hi(bm, cur.b0));
                    Iv pB[129], dpB[129], d2B[129], d3B[129];
                    eval_geg_basis_pt_ddi(&gt, bm, true, pB, dpB, d2B, d3B);
                    Iv rAm[16]; eval_shell_iv(mr, c->gamma_decay, iv_pt(am), rAm);
                    Iv sm = iv_pt(0.0);
                    for (uint32_t i = 0; i < mr; ++i) {
                        Iv qm; eval_geg_contract_4(&gt, qMat[i * mr], m4Mat[i * mr], 0.0, pB, dpB, d2B, d3B, &qm, NULL);
                        sm = iv_add(sm, iv_mul(rAm[i], qm));
                    }
                    Iv midV = iv_add(sm, adds[pass]);
                    if (midV.lo > 0.0) {
                        if (diag) fprintf(stderr, "[SP3_DIAG] tri2 pass=%d pos mid T=%.6f th=%.6f mid=[%.3e,%.3e]\n", pass, am, bm, midV.lo, midV.hi);
                        ok = false; break;
                    }
                    Iv rAv[16], rAd[16]; eval_shell_deriv_iv(mr, c->gamma_decay, iv_of(cur.a0, cur.a1), rAv, rAd);
                    Iv sv = iv_pt(0.0), sda = iv_pt(0.0), sdb = iv_pt(0.0);
                    for (uint32_t i = 0; i < mr; ++i) {
                        Iv qv, qd;
                        eval_geg_contract_4(&gt, qMat[i * mr], m4Mat[i * mr], hB, pB, dpB, d2B, d3B, &qv, &qd);
                        sv = iv_add(sv, iv_mul(rAv[i], qv));
                        sda = iv_add(sda, iv_mul(rAd[i], qv));
                        sdb = iv_add(sdb, iv_mul(rAv[i], qd));
                    }
                    Iv val = iv_add(sv, adds[pass]);
                    double wA = mul_hi(hA, iv_maxabs(sda)), wB = mul_hi(hB, iv_maxabs(sdb));
                    double mvHi = add_hi(midV.hi, add_hi(wA, wB));
                    double upper = (val.hi < mvHi) ? val.hi : mvHi;
                    if (upper <= 0.0) continue;
                    if (cur.d >= 84u) {
                        if (diag) fprintf(stderr, "[SP3_DIAG] tri2 pass=%d maxdep T=%.12f th=%.12f mid=[%.3e,%.3e] upper=%.3e\n", pass, am, bm, midV.lo, midV.hi, upper);
                        ok = false; break;
                    }
                    if (sp + 2u > cap) { cap *= 2u; st = (Box2 *)realloc(st, cap * sizeof(Box2)); }
                    if (wA >= wB && am > cur.a0 && am < cur.a1) {
                        st[sp++] = (Box2){am, cur.a1, cur.b0, cur.b1, cur.d + 1u};
                        st[sp++] = (Box2){cur.a0, am, cur.b0, cur.b1, cur.d + 1u};
                    } else if (bm > cur.b0 && bm < cur.b1) {
                        st[sp++] = (Box2){cur.a0, cur.a1, bm, cur.b1, cur.d + 1u};
                        st[sp++] = (Box2){cur.a0, cur.a1, cur.b0, bm, cur.d + 1u};
                    } else {
                        ok = false; break;
                    }
                }
                if (diag && ok) fprintf(stderr, "[SP3_DIAG] tri2 pass=%d PASS boxes=%llu\n", pass, (unsigned long long)boxes);
                free(st);
            }
            rep.tri2_ok = ok;
        }
        /* 4c. TRI-R3: 2D MVT over 3 exact smooth branches max(f1, f1+E*A*f2, f1+E*(A*f2+C*f3)) */
        {
            Iv eGamT = iv_exp(iv_mul(iv_pt(-c->gamma_decay), iv_pt(c->t_max - 1.0)));
            Iv epsT = iv_add(iv_mul(iv_scale(M1, 2.0), eGamT), iv_mul(M2, iv_mul(eGamT, eGamT)));
            double uSplitT = (c->u_max < 2.5) ? c->u_max : 2.5;
            typedef struct { double u0, u1, x0, x1; uint32_t d; } Box2;
            size_t cap = 4096u, sp = 0u;
            Box2 *st = (Box2 *)malloc(cap * sizeof(Box2));
            for (uint32_t iu = 0; iu < 12u; ++iu)
                for (uint32_t ix = 0; ix < 12u; ++ix)
                    st[sp++] = (Box2){1.0 + (uSplitT - 1.0) * (double)iu / 12.0, 1.0 + (uSplitT - 1.0) * (double)(iu + 1u) / 12.0,
                                      (double)ix / 12.0, (double)(ix + 1u) / 12.0, 0u};
            bool ok3 = true;
            uint64_t boxes = 0;
            while (sp > 0u) {
                Box2 cur = st[--sp];
                if (++boxes > 500000u) {
                    if (diag) fprintf(stderr, "[SP3_DIAG] tri3 cap u=[%.5f,%.5f] xi=[%.5f,%.5f]\n", cur.u0, cur.u1, cur.x0, cur.x1);
                    ok3 = false; break;
                }
                double um = 0.5 * (cur.u0 + cur.u1), xm = 0.5 * (cur.x0 + cur.x1);
                double hU = fmax(sub_hi(cur.u1, um), sub_hi(um, cur.u0));
                double hX = fmax(sub_hi(cur.x1, xm), sub_hi(xm, cur.x0));
                Iv mB1, mB2, mB3;
                {
                    Iv uIv = iv_pt(um), xiIv = iv_pt(xm), inv2u;
                    iv_div(iv_pt(0.5), uIv, &inv2u);
                    Iv tIv = iv_add(iv_pt(-1.0), iv_mul(xiIv, iv_add(iv_pt(1.0), inv2u)));
                    if (tIv.lo < -1.0) tIv.lo = -1.0; if (tIv.hi > 1.0) tIv.hi = 1.0;
                    Iv u2 = iv_sq(uIv);
                    Iv del = iv_mul(iv_sub(iv_pt(1.0), xiIv), iv_add(iv_pt(1.0), iv_scale(uIv, 2.0)));
                    if (del.lo < 0.0) del.lo = 0.0;
                    Iv w2 = iv_add(u2, del), wIv = iv_sqrt(w2), alp, bet, w2u2;
                    iv_div(iv_add(iv_pt(1.0), del), iv_scale(wIv, 2.0), &alp);
                    if (alp.lo < -1.0) alp.lo = -1.0; if (alp.hi > 1.0) alp.hi = 1.0;
                    iv_div(iv_sub(iv_add(iv_scale(u2, 2.0), del), iv_pt(1.0)), iv_scale(iv_mul(uIv, wIv), 2.0), &bet);
                    if (bet.lo < -1.0) bet.lo = -1.0; if (bet.hi > 1.0) bet.hi = 1.0;
                    Iv q1, q2, q3;
                    eval_geg_val_deriv_ddi(&gt, qMat[0], m4Mat[0], tIv, &q1, NULL);
                    eval_geg_val_deriv_ddi(&gt, qMat[0], m4Mat[0], alp, &q2, NULL);
                    eval_geg_val_deriv_ddi(&gt, qMat[0], m4Mat[0], bet, &q3, NULL);
                    Iv f1 = iv_add(q1, epsT), f2 = iv_add(q2, epsT), f3 = iv_add(q3, epsT);
                    iv_div(w2, u2, &w2u2);
                    Iv bt = iv_mul(iv_pt(c->b_decay), iv_pt(c->t_max));
                    Iv E = iv_exp(iv_neg(iv_mul(bt, del)));
                    Iv A = iv_exp(iv_scale(iv_log(w2u2), 0.5 * (double)c->two_a));
                    Iv C = iv_exp(iv_sub(iv_scale(iv_log(w2), 0.5 * (double)c->two_a), iv_mul(bt, iv_sub(u2, iv_pt(1.0)))));
                    mB1 = f1;
                    mB2 = iv_add(f1, iv_mul(E, iv_mul(A, f2)));
                    mB3 = iv_add(mB2, iv_mul(E, iv_mul(C, f3)));
                }
                if (mB1.lo > 0.0 || mB2.lo > 0.0 || mB3.lo > 0.0) {
                    if (diag) fprintf(stderr, "[SP3_DIAG] tri3 pos mid u=%.6f xi=%.6f b=(%.2e,%.2e,%.2e)\n", um, xm, mB1.lo, mB2.lo, mB3.lo);
                    ok3 = false; break;
                }
                Dual2 uD = {iv_of(cur.u0, cur.u1), iv_pt(1.0), iv_pt(0.0)};
                Dual2 xiD = {iv_of(cur.x0, cur.x1), iv_pt(0.0), iv_pt(1.0)};
                Dual2 tD = d2_add(d2_const(-1.0), d2_mul(xiD, d2_add(d2_const(1.0), d2_div(d2_const(0.5), uD))));
                if (tD.v.lo < -1.0) tD.v.lo = -1.0; if (tD.v.hi > 0.5 / cur.u0) tD.v.hi = 0.5 / cur.u0;
                Dual2 u2D = d2_mul(uD, uD);
                Dual2 delD = d2_mul(d2_sub(d2_const(1.0), xiD), d2_add(d2_const(1.0), d2_scale(uD, 2.0)));
                if (delD.v.lo < 0.0) delD.v.lo = 0.0;
                Dual2 w2D = d2_add(u2D, delD), wD = d2_sqrt(w2D);
                Dual2 alpD = d2_div(d2_add(d2_const(1.0), delD), d2_scale(wD, 2.0));
                if (alpD.v.lo < -1.0) alpD.v.lo = -1.0; if (alpD.v.hi > 1.0) alpD.v.hi = 1.0;
                Dual2 betD = d2_div(d2_sub(d2_add(d2_scale(u2D, 2.0), delD), d2_const(1.0)), d2_scale(d2_mul(uD, wD), 2.0));
                if (betD.v.lo < -1.0) betD.v.lo = -1.0; if (betD.v.hi > 1.0) betD.v.hi = 1.0;
                Iv q1v, q1d, q2v, q2d, q3v, q3d;
                eval_geg_val_deriv_ddi(&gt, qMat[0], m4Mat[0], tD.v, &q1v, &q1d);
                eval_geg_val_deriv_ddi(&gt, qMat[0], m4Mat[0], alpD.v, &q2v, &q2d);
                eval_geg_val_deriv_ddi(&gt, qMat[0], m4Mat[0], betD.v, &q3v, &q3d);
                Dual2 f1D = {iv_add(q1v, epsT), iv_mul(q1d, tD.du), iv_mul(q1d, tD.dx)};
                Dual2 f2D = {iv_add(q2v, epsT), iv_mul(q2d, alpD.du), iv_mul(q2d, alpD.dx)};
                Dual2 f3D = {iv_add(q3v, epsT), iv_mul(q3d, betD.du), iv_mul(q3d, betD.dx)};
                Iv bt = iv_mul(iv_pt(c->b_decay), iv_pt(c->t_max));
                Dual2 btD = {bt, iv_pt(0.0), iv_pt(0.0)};
                Dual2 eD = d2_exp(d2_sub(d2_const(0.0), d2_mul(btD, delD)));
                Dual2 aD = d2_exp(d2_scale(d2_log(d2_div(w2D, u2D)), 0.5 * (double)c->two_a));
                Dual2 cD = d2_exp(d2_sub(d2_scale(d2_log(w2D), 0.5 * (double)c->two_a), d2_mul(btD, d2_sub(u2D, d2_const(1.0)))));
                Dual2 b2D = d2_add(f1D, d2_mul(eD, d2_mul(aD, f2D)));
                Dual2 b3D = d2_add(b2D, d2_mul(eD, d2_mul(cD, f3D)));
                double wU1 = mul_hi(hU, iv_maxabs(f1D.du)), wX1 = mul_hi(hX, iv_maxabs(f1D.dx));
                double m1h = add_hi(mB1.hi, add_hi(wU1, wX1));
                double u1 = (isnan(f1D.v.hi) || isnan(m1h)) ? INFINITY : ((f1D.v.hi < m1h) ? f1D.v.hi : m1h);
                double wU2 = mul_hi(hU, iv_maxabs(b2D.du)), wX2 = mul_hi(hX, iv_maxabs(b2D.dx));
                double m2h = add_hi(mB2.hi, add_hi(wU2, wX2));
                double u2h = (f2D.v.hi <= 0.0) ? u1 : ((isnan(b2D.v.hi) || isnan(m2h)) ? INFINITY : ((b2D.v.hi < m2h) ? b2D.v.hi : m2h));
                double wU3 = mul_hi(hU, iv_maxabs(b3D.du)), wX3 = mul_hi(hX, iv_maxabs(b3D.dx));
                double m3h = add_hi(mB3.hi, add_hi(wU3, wX3));
                double u3h = (f3D.v.hi <= 0.0) ? u2h : ((isnan(b3D.v.hi) || isnan(m3h)) ? INFINITY : ((b3D.v.hi < m3h) ? b3D.v.hi : m3h));
                double worst = u1;
                if (isnan(u2h) || u2h > worst) worst = u2h;
                if (isnan(u3h) || u3h > worst) worst = u3h;
                if (worst <= 0.0) continue;
                if (cur.d >= 44u) {
                    if (diag) fprintf(stderr, "[SP3_DIAG] tri3 maxdep u=%.6f xi=%.6f worst=%.3e\n", um, xm, worst);
                    ok3 = false; break;
                }
                double wU = (u3h == worst) ? wU3 : ((u2h == worst) ? wU2 : wU1);
                double wX = (u3h == worst) ? wX3 : ((u2h == worst) ? wX2 : wX1);
                if (sp + 2u > cap) { cap *= 2u; st = (Box2 *)realloc(st, cap * sizeof(Box2)); }
                if (wU >= wX) {
                    st[sp++] = (Box2){um, cur.u1, cur.x0, cur.x1, cur.d + 1u};
                    st[sp++] = (Box2){cur.u0, um, cur.x0, cur.x1, cur.d + 1u};
                } else {
                    st[sp++] = (Box2){cur.u0, cur.u1, xm, cur.x1, cur.d + 1u};
                    st[sp++] = (Box2){cur.u0, cur.u1, cur.x0, xm, cur.d + 1u};
                }
            }
            if (diag && ok3) fprintf(stderr, "[SP3_DIAG] tri3 PASS boxes=%llu\n", (unsigned long long)boxes);
            free(st);
            rep.tri3_ok = ok3;

            double tSplit = 0.48 - 1.0 / uSplitT; if (tSplit > 0.35) tSplit = 0.35;
            double u2Min = uSplitT * uSplitT;
            bool ok4 = (tSplit > 0.0) && (c->t_max * u2Min * c->b_decay >= 0.5 * (double)c->two_a);
            Iv w23R4 = iv_exp(iv_sub(iv_scale(iv_log_pt(u2Min), 0.5 * (double)c->two_a),
                                     iv_pt(c->b_decay * c->t_max * (u2Min - 1.0))));
            double rU = 1.0 + 1.0 / uSplitT;
            Iv w13R4 = iv_exp(iv_sub(iv_scale(iv_log_pt(rU * rU), 0.5 * (double)c->two_a),
                                     iv_pt(c->b_decay * c->t_max * (1.0 + 2.0 * uSplitT * tSplit))));
            Iv add4 = iv_add(iv_add(epsT, iv_mul(w13R4, Mall)), iv_mul(w23R4, Mall));
            typedef struct { double lo, hi; uint32_t d; } Seg1;
            size_t cap4 = 1024u, sp4 = 0u;
            Seg1 *s4 = (Seg1 *)malloc(cap4 * sizeof(Seg1));
            double th4Hi = 1.0 / uSplitT + tSplit;
            for (uint32_t i = 0; i < 32u; ++i)
                s4[sp4++] = (Seg1){-1.0 + (1.0 + th4Hi) * (double)i / 32.0, -1.0 + (1.0 + th4Hi) * (double)(i + 1u) / 32.0, 0u};
            uint64_t b4 = 0;
            while (ok4 && sp4 > 0u) {
                Seg1 cur = s4[--sp4];
                if (++b4 > 50000u) { ok4 = false; break; }
                if (cur.lo < -1.0 || cur.hi > 1.0) { ok4 = false; break; }
                Iv s; eval_geg_val_deriv_ddi(&gt, qMat[0], m4Mat[0], iv_of(cur.lo, cur.hi), &s, NULL);
                Iv val = iv_add(s, add4);
                if (val.hi <= 0.0) continue;
                if (cur.d >= 28u) { ok4 = false; break; }
                if (sp4 + 2u > cap4) { cap4 *= 2u; s4 = (Seg1 *)realloc(s4, cap4 * sizeof(Seg1)); }
                double mid = 0.5 * (cur.lo + cur.hi);
                s4[sp4++] = (Seg1){mid, cur.hi, cur.d + 1u};
                s4[sp4++] = (Seg1){cur.lo, mid, cur.d + 1u};
            }
            free(s4);
            rep.tri4_ok = ok4;
        }
    }

    /* 5. Outward-rounded final density upper bound */
    {
        Iv pi = iv_pi(), vol = iv_vol_ball(c->dim), r0sq, ratio;
        iv_div(iv_pt(c->s0), iv_scale(pi, 2.0), &r0sq);
        Iv qr0 = iv_scale(r0sq, 0.25), powR = iv_pt(1.0);
        for (uint32_t k = 0; k < c->dim / 2u; ++k) powR = iv_mul(powR, qr0);
        if (c->dim & 1u) powR = iv_mul(powR, iv_sqrt(qr0));
        iv_div(iv_add(p0, G0[0]), pHat0, &ratio);
        Iv dens = iv_mul(vol, iv_mul(powR, ratio));
        rep.derived_density_hi = dens.hi;
    }

    rep.pass = rep.psd_ok && rep.pair_compact_ok && rep.pair_tail_ok &&
               rep.tri1_ok && rep.tri2_ok && rep.tri3_ok && rep.tri4_ok;
    if (!rep.pass) {
        if (!rep.pair_compact_ok) rep.fail_stage = "pair_compact";
        else if (!rep.pair_tail_ok) rep.fail_stage = "pair_tail";
        else if (!rep.tri1_ok) rep.fail_stage = "tri_region1";
        else if (!rep.tri2_ok) rep.fail_stage = "tri_region2";
        else if (!rep.tri3_ok) rep.fail_stage = "tri_region3";
        else if (!rep.tri4_ok) rep.fail_stage = "tri_region4";
    }
    rep.total_sec = wall_sec() - t0;
    return rep;
}

int main(int argc, char **argv) {
    if (!verify_ddi_arithmetic_self_test()) {
        fprintf(stderr, "SP3_C11_CHECK FAIL arithmetic_self_test\n");
        return 3;
    }
    if (argc == 2 && strcmp(argv[1], "--self-test") == 0) {
        printf("SP3_C11_SELF_TEST PASS (ddi_div opposite-sign limb + zero-straddle soundness verified)\n");
        return 0;
    }
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <sp3_cds.cert.json> [--tamper-test] | --self-test\n", argv[0]);
        return 2;
    }
    const char *path = argv[1];
    bool tamper = (argc >= 3 && strcmp(argv[2], "--tamper-test") == 0);
    Sp3Cert cert;
    if (!load_cert(path, &cert)) {
        fprintf(stderr, "SP3_C11_CHECK FAIL parse_error file=%s\n", path);
        return 1;
    }
    VerifyReport r = verify_cert(&cert);
    printf("SP3_C11_CHECK %s file=%s dim=%u D=%u d_ang=%u mr=%u 2a=%u s0=%.6f\n",
           r.pass ? "PASS" : "FAIL", path, cert.dim, cert.D, cert.d_ang, cert.mr, cert.two_a, cert.s0);
    printf("  exact_bigint_pd=%s pair_compact=%s pair_tail=%s tri=(%s,%s,%s,%s) fail=%s\n",
           r.psd_ok ? "PASS" : "FAIL", r.pair_compact_ok ? "PASS" : "FAIL", r.pair_tail_ok ? "PASS" : "FAIL",
           r.tri1_ok ? "PASS" : "FAIL", r.tri2_ok ? "PASS" : "FAIL",
           r.tri3_ok ? "PASS" : "FAIL", r.tri4_ok ? "PASS" : "FAIL", r.fail_stage);
    printf("  derived_density_upper_bound <= %.16f (claimed=%.16f) time=%.3fs\n",
           r.derived_density_hi, cert.claimed_density, r.total_sec);

    int rc = r.pass ? 0 : 1;
    if (tamper && r.pass) {
        int rej = 0;
        /* Tamper 1: negate Q0[0,0] -> must fail exact_bigint_pd */
        { double sv = cert.Q0.hi[0]; cert.Q0.hi[0] = -fabs(sv) - 1.0;
          VerifyReport t = verify_cert(&cert); cert.Q0.hi[0] = sv; if (!t.pass) rej++; }
        /* Tamper 2: negate G0_aug[0,0] -> must fail exact_bigint_pd */
        { double sv = cert.G0_aug.hi[0]; cert.G0_aug.hi[0] = -1.0;
          VerifyReport t = verify_cert(&cert); cert.G0_aug.hi[0] = sv; if (!t.pass) rej++; }
        /* Tamper 3: blow up G0_aug[0,1] positive -> must fail pair_tail / pair_compact */
        { double sv = cert.G0_aug.hi[1]; cert.G0_aug.hi[1] = 1e3; cert.G0_aug.hi[cert.mr + 1u] = 1e3;
          VerifyReport t = verify_cert(&cert); cert.G0_aug.hi[1] = sv; cert.G0_aug.hi[cert.mr + 1u] = sv; if (!t.pass) rej++; }
        /* Tamper 4: boost G0_aug[1,1] hugely -> must fail tri regions */
        { size_t idx = (size_t)(cert.mr + 1u) + 1u; double sv = cert.G0_aug.hi[idx]; cert.G0_aug.hi[idx] += 1e6;
          VerifyReport t = verify_cert(&cert); cert.G0_aug.hi[idx] = sv; if (!t.pass) rej++; }
        /* Tamper 5: shrink s0 by 20% -> must fail pair_compact */
        { double sv = cert.s0; cert.s0 *= 0.8;
          VerifyReport t = verify_cert(&cert); cert.s0 = sv; if (!t.pass) rej++; }
        /* Tamper 6: corrupt Gl[0][0,0] negative -> must fail exact_bigint_pd */
        { double sv = cert.Gl[0].hi[0]; cert.Gl[0].hi[0] = -1.0;
          VerifyReport t = verify_cert(&cert); cert.Gl[0].hi[0] = sv; if (!t.pass) rej++; }
        printf("  active_tamper_rejection=%d/6 (%s)\n", rej, (rej == 6) ? "PASS" : "FAIL");
        if (rej != 6) rc = 1;
    }
    free_cert(&cert);
    return rc;
}
