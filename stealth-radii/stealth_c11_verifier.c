/*
 * Standalone Zero-Dependency ISO C11 Independent Verifier for
 * 106-Bit Double-Double Certified Stealth Radii Upper & Lower Bounds
 * (`calistra-stealth-ub-v1` [lp_2pt & cds_3pt] and `calistra-stealth-lb-v1`).
 *
 * Compile with ANY strict ISO C11 compiler (zero external libraries beyond -lm):
 *   cnc-cc -std=c11 -pedantic-errors -Wall -Wextra -Werror stealth_c11_verifier.c -lm -o stealth_c11_verify
 *
 * Independently proves from scratch (zero trust in the solver):
 *   UPPER BOUNDS (`calistra-stealth-ub-v1`):
 *     1. Exact Arbitrary-Precision BigInt Fraction-Free Bareiss L*D*L^T PD proof
 *        of Q0, Q1 (and G0_aug, G_1..G_{d_ang} for 3-pt CDS) (ZERO floating-point!).
 *     2. Exact 106-bit EFT-DDI Laguerre-Fourier reconstruction:
 *          p(s) = v^T Q0 v + s w^T Q1 w >= 0 on [0, inf),
 *          pHat_k = (-1)^k p_k,  p(0) > 0,  pHat(0) > 0.
 *     3. Global Fourier-side proof:
 *          - For `lp_2pt`: scaled Mobius-Bernstein proof of pHat(s) <= 0 on ALL [s0, inf)
 *            (Cohen-Cohn-Viazovska 2026 Theorem 3.1: ALL stationary locally L^2 point processes).
 *          - For `cds_3pt`: 1D Pair B&B on [1, v_cut] + Mobius-Bernstein on [s_cut, inf) +
 *            analytic tail + 4-region 3D cyclic triangle B&B on {T>=1, u>=1, -1<=t<=1/(2u)}
 *            (lattices and positive-bispectrum / formally dual stealth configurations).
 *     4. Strict outward-rounded d-th root R_UB via bisection + exact interval integer powers.
 *   LOWER BOUNDS (`calistra-stealth-lb-v1`):
 *     1. Strict outward-rounded upper Cholesky R^T R = G^* + det(G^*) enclosure.
 *     2. Exact integer cyclotomic vanishing check A(m) == 0 (ZERO floating-point error!).
 *     3. Exact outward-rounded Fincke-Pohst enumeration of ALL nonzero m in Z^d \ {0}
 *        with m^T G^* m < K^2.
 *     4. Strict outward-rounded d-th root R_LB^lo via bisection + exact interval powers.
 *   ACTIVE TAMPER REJECTION (`--tamper-test`):
 *     Runs 6 independent adversarial mutations on the loaded certificate and asserts
 *     6/6 deterministic rejections!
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
    int sign;
    size_t len;
    size_t cap;
    uint32_t *d;
} BigInt;

static void bi_init(BigInt *a) { a->sign = 0; a->len = 0; a->cap = 0; a->d = NULL; }
static void bi_free(BigInt *a) { free(a->d); a->d = NULL; a->len = a->cap = 0; a->sign = 0; }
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
        a->d[old + w] = 0;
        for (size_t i = old; i > 0; --i) {
            uint64_t cur = ((uint64_t)a->d[i - 1] << r);
            if (i == old) a->d[i + w] = (uint32_t)(cur >> BI_BITS);
            else a->d[i + w] |= (uint32_t)(cur >> BI_BITS);
            a->d[i - 1 + w] = (uint32_t)(cur & BI_MASK);
        }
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
    uint64_t carry = 0;
    for (size_t i = 0; i < n; ++i) {
        uint64_t s = carry + (i < a->len ? a->d[i] : 0u) + (i < b->len ? b->d[i] : 0u);
        out->d[i] = (uint32_t)(s & BI_MASK);
        carry = s >> BI_BITS;
    }
    out->len = n;
    if (carry) out->d[out->len++] = (uint32_t)carry;
    bi_trim(out);
}
static void bi_sub_abs(BigInt *out, const BigInt *a, const BigInt *b) {
    bi_reserve(out, a->len);
    int64_t borrow = 0;
    for (size_t i = 0; i < a->len; ++i) {
        int64_t s = (int64_t)a->d[i] - (i < b->len ? (int64_t)b->d[i] : 0) - borrow;
        if (s < 0) { s += (int64_t)BI_BASE; borrow = 1; }
        else borrow = 0;
        out->d[i] = (uint32_t)s;
    }
    out->len = a->len;
    bi_trim(out);
}
static void bi_add_signed(BigInt *out, const BigInt *a, const BigInt *b, int sb) {
    int bs = b->sign * sb;
    if (a->sign == 0) { bi_copy(out, b); out->sign = bs; return; }
    if (bs == 0) { bi_copy(out, a); return; }
    if (a->sign == bs) {
        bi_add_abs(out, a, b);
        out->sign = a->sign;
    } else {
        int c = bi_cmp_abs(a, b);
        if (c == 0) { out->len = 0; out->sign = 0; }
        else if (c > 0) { bi_sub_abs(out, a, b); out->sign = a->sign; }
        else { bi_sub_abs(out, b, a); out->sign = bs; }
    }
}
static void bi_mul(BigInt *out, const BigInt *a, const BigInt *b) {
    if (a->sign == 0 || b->sign == 0) { out->len = 0; out->sign = 0; return; }
    size_t n = a->len + b->len;
    bi_reserve(out, n);
    memset(out->d, 0, n * sizeof(uint32_t));
    for (size_t i = 0; i < a->len; ++i) {
        uint64_t carry = 0;
        uint64_t ai = a->d[i];
        for (size_t j = 0; j < b->len; ++j) {
            uint64_t cur = out->d[i + j] + ai * b->d[j] + carry;
            out->d[i + j] = (uint32_t)(cur & BI_MASK);
            carry = cur >> BI_BITS;
        }
        out->d[i + b->len] = (uint32_t)carry;
    }
    out->len = n;
    out->sign = a->sign * b->sign;
    bi_trim(out);
}
static void bi_divexact(BigInt *q, const BigInt *a, const BigInt *b) {
    if (a->sign == 0) { q->len = 0; q->sign = 0; return; }
    int qsign = a->sign * b->sign;
    if (b->len == 1u) {
        uint32_t d = b->d[0];
        bi_reserve(q, a->len);
        uint64_t rem = 0;
        for (size_t i = a->len; i > 0; --i) {
            uint64_t cur = (rem << BI_BITS) | a->d[i - 1];
            q->d[i - 1] = (uint32_t)(cur / d);
            rem = cur % d;
        }
        if (rem != 0) { fprintf(stderr, "Bareiss rem!=0\n"); exit(4); }
        q->len = a->len; q->sign = qsign; bi_trim(q);
        return;
    }
    BigInt u, v;
    bi_init(&u); bi_init(&v);
    bi_copy(&u, a); u.sign = 1;
    bi_copy(&v, b); v.sign = 1;
    size_t n = v.len;
    size_t m = u.len - n;
    unsigned shift = 0;
    uint32_t top = v.d[n - 1];
    while ((top << shift) < (BI_BASE >> 1)) shift++;
    if (shift > 0) { bi_shl(&u, (int)shift); bi_shl(&v, (int)shift); }
    bi_reserve(&u, m + n + 2u);
    while (u.len <= m + n) u.d[u.len++] = 0;
    bi_reserve(q, m + 1u);
    memset(q->d, 0, (m + 1u) * sizeof(uint32_t));
    q->len = m + 1u;
    uint64_t vn1 = v.d[n - 1];
    uint64_t vn2 = v.d[n - 2];
    for (size_t jj = m + 1u; jj > 0; ) {
        jj--;
        uint64_t num = ((uint64_t)u.d[jj + n] << BI_BITS) | u.d[jj + n - 1];
        uint64_t qhat = num / vn1;
        uint64_t rhat = num % vn1;
        if (qhat >= BI_BASE) { qhat = BI_BASE - 1u; rhat = num - qhat * vn1; }
        while (rhat < BI_BASE && qhat * vn2 > ((rhat << BI_BITS) | u.d[jj + n - 2])) {
            qhat--; rhat += vn1;
        }
        int64_t borrow = 0;
        for (size_t i = 0; i < n; ++i) {
            uint64_t p = qhat * v.d[i];
            int64_t sub = (int64_t)u.d[jj + i] - (int64_t)(p & BI_MASK) - borrow;
            borrow = (int64_t)(p >> BI_BITS);
            if (sub < 0) {
                int64_t k = (-sub + (int64_t)BI_BASE - 1) / (int64_t)BI_BASE;
                sub += k * (int64_t)BI_BASE;
                borrow += k;
            }
            u.d[jj + i] = (uint32_t)sub;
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
        for (uint32_t j = 0; j < n; ++j) {
            double h = hi[(size_t)i * n + j], l = lo[(size_t)i * n + j];
            if (!isfinite(h) || !isfinite(l)) return false;
            /* Enforce exact symmetry! */
            if (hi[(size_t)j * n + i] != h || lo[(size_t)j * n + i] != l) return false;
            if (j >= i) {
                int64_t sh, sl; int eh, el;
                decompose_double(h, &sh, &eh);
                decompose_double(l, &sl, &el);
                if (sh != 0 && eh < min_exp) min_exp = eh;
                if (sl != 0 && el < min_exp) min_exp = el;
            }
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
 * 2. Strict Outward-Rounded Binary64 Intervals + 106-bit EFT DDI
 * ============================================================================ */
typedef struct { double lo, hi; } Iv;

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
static double div_hi(double a, double b) { return out_up(a / b); }
static Iv iv_pt(double x) { Iv r = {x, x}; return r; }
static Iv iv_of(double lo, double hi) { Iv r = {lo, hi}; return r; }
static Iv iv_neg(Iv a) { Iv r = {-a.hi, -a.lo}; return r; }
static double iv_maxabs(Iv a) { double u = fabs(a.lo), v = fabs(a.hi); return (u > v) ? u : v; }
static Iv iv_add(Iv a, Iv b) { return iv_of(add_lo(a.lo, b.lo), add_hi(a.hi, b.hi)); }
static Iv iv_sub(Iv a, Iv b) { return iv_of(sub_lo(a.lo, b.hi), sub_hi(a.hi, b.lo)); }
static Iv iv_scale(Iv a, double s) {
    if (s >= 0.0) return iv_of(out_dn(a.lo * s), out_up(a.hi * s));
    return iv_of(out_dn(a.hi * s), out_up(a.lo * s));
}
static Iv iv_mul(Iv a, Iv b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    double mn = p1; if (p2 < mn) mn = p2; if (p3 < mn) mn = p3; if (p4 < mn) mn = p4;
    double mx = p1; if (p2 > mx) mx = p2; if (p3 > mx) mx = p3; if (p4 > mx) mx = p4;
    return iv_of(out_dn(mn), out_up(mx));
}
static Iv iv_sq(Iv a) {
    if (a.lo >= 0.0) return iv_of(out_dn(a.lo * a.lo), out_up(a.hi * a.hi));
    if (a.hi <= 0.0) return iv_of(out_dn(a.hi * a.hi), out_up(a.lo * a.lo));
    double m = (-a.lo > a.hi) ? -a.lo : a.hi;
    return iv_of(0.0, out_up(m * m));
}
static bool iv_div(Iv a, Iv b, Iv *out) {
    if (b.lo <= 0.0 && b.hi >= 0.0) return false;
    double q1 = a.lo / b.lo, q2 = a.lo / b.hi, q3 = a.hi / b.lo, q4 = a.hi / b.hi;
    double mn = q1; if (q2 < mn) mn = q2; if (q3 < mn) mn = q3; if (q4 < mn) mn = q4;
    double mx = q1; if (q2 > mx) mx = q2; if (q3 > mx) mx = q3; if (q4 > mx) mx = q4;
    *out = iv_of(out_dn(mn), out_up(mx));
    return true;
}
static Iv iv_sqrt(Iv a) {
    double lo = (a.lo <= 0.0) ? 0.0 : out_dn(sqrt(a.lo));
    if (lo < 0.0) lo = 0.0;
    double hi = (a.hi <= 0.0) ? 0.0 : out_up(sqrt(a.hi));
    return iv_of(lo, hi);
}
static Iv iv_pi(void) {
    return iv_of(3.141592653589793115997963468544185161590576171875,
                 3.141592653589793560087173318606801331043243408203125);
}
static Iv iv_pow_int(Iv base, uint32_t d) {
    Iv res = iv_pt(1.0), b = base;
    uint32_t e = d;
    while (e > 0u) {
        if (e & 1u) res = iv_mul(res, b);
        e >>= 1u;
        if (e > 0u) b = iv_mul(b, b);
    }
    return res;
}
/* Strict outward-rounded d-th root via bisection + exact interval integer powers (ZERO pow() trust!) */
static bool iv_nth_root(Iv x, uint32_t d, Iv *out) {
    if (d == 0u || !(x.lo > 0.0) || !isfinite(x.hi)) return false;
    if (d == 1u) { *out = x; return true; }
    double aLo = pow(x.lo, 1.0 / (double)d);
    double aHi = pow(x.hi, 1.0 / (double)d);
    double lo = aLo * (1.0 - 1e-12); if (!(lo > 0.0)) lo = 1e-300;
    while (iv_pow_int(iv_pt(lo), d).hi > x.lo) lo *= 0.999;
    double hi = aLo * (1.0 + 1e-12);
    while (iv_pow_int(iv_pt(hi), d).lo < x.lo) hi *= 1.001;
    for (int it = 0; it < 64; ++it) {
        double mid = 0.5 * (lo + hi);
        if (mid == lo || mid == hi) break;
        if (iv_pow_int(iv_pt(mid), d).hi <= x.lo) lo = mid; else hi = mid;
    }
    double rLo = lo;

    lo = aHi * (1.0 - 1e-12); if (!(lo > 0.0)) lo = 1e-300;
    while (iv_pow_int(iv_pt(lo), d).hi > x.hi) lo *= 0.999;
    hi = aHi * (1.0 + 1e-12);
    while (iv_pow_int(iv_pt(hi), d).lo < x.hi) hi *= 1.001;
    for (int it = 0; it < 64; ++it) {
        double mid = 0.5 * (lo + hi);
        if (mid == lo || mid == hi) break;
        if (iv_pow_int(iv_pt(mid), d).lo >= x.hi) hi = mid; else lo = mid;
    }
    double rHi = hi;
    if (!(iv_pow_int(iv_pt(rLo), d).hi <= x.lo) || !(iv_pow_int(iv_pt(rHi), d).lo >= x.hi)) return false;
    *out = iv_of(rLo, rHi);
    return true;
}

/* 106-bit Double-Double & EFT-DDI (portable C11, zero FMA dependency via Veltkamp split) */
typedef struct { double h, l; } DD;
typedef struct { DD v; double rad; } DDI;

static DD dd_two_sum(double a, double b) {
    double s = a + b, bb = s - a, e = (a - (s - bb)) + (b - bb);
    DD r = {s, e}; return r;
}
static DD dd_quick_two_sum(double a, double b) {
    double s = a + b, e = b - (s - a);
    DD r = {s, e}; return r;
}
static void dd_split(double a, double *hi, double *lo) {
    double c = 134217729.0 * a;
    *hi = c - (c - a);
    *lo = a - *hi;
}
static DD dd_two_prod(double a, double b) {
    double p = a * b;
    double ah, al, bh, bl;
    dd_split(a, &ah, &al); dd_split(b, &bh, &bl);
    double e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
    DD r = {p, e}; return r;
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
    DD r = dd_sub(a, dd_mul(b, (DD){q1, 0.0}));
    double q2 = r.h / b.h;
    r = dd_sub(r, dd_mul(b, (DD){q2, 0.0}));
    double q3 = r.h / b.h;
    DD s = dd_quick_two_sum(q1, q2);
    return dd_add(s, (DD){q3, 0.0});
}

static double dd_abs_hi(DD a) { return add_hi(fabs(a.h), fabs(a.l)); }
static DDI ddi_pt(double x) { DDI r = {{x, 0.0}, 0.0}; return r; }
static DDI ddi_from_dd(double h, double l) {
    DD c = dd_two_sum(h, l);
    DDI r = {c, 0.0}; return r;
}
static Iv ddi_to_iv(DDI a) {
    double lo = sub_lo(add_lo(a.v.h, a.v.l), a.rad);
    double hi = add_hi(add_hi(a.v.h, a.v.l), a.rad);
    return iv_of(lo, hi);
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
static DDI ddi_sub(DDI a, DDI b) { DDI nb = {{-b.v.h, -b.v.l}, b.rad}; return ddi_add(a, nb); }
static DD dd_two_prod_safe(double a, double b, double *extra_rad) {
    if (fabs(a) > 1e148 || fabs(b) > 1e148 || (fabs(a * b) < 1e-290 && a * b != 0.0)) {
        Iv p = iv_mul(iv_pt(a), iv_pt(b));
        double pm = 0.5 * (p.lo + p.hi);
        *extra_rad = add_hi(*extra_rad, add_hi(fabs(p.hi - pm), fabs(pm - p.lo)));
        DD r = {pm, 0.0};
        return r;
    }
    return dd_two_prod(a, b);
}
static DDI ddi_mul(DDI a, DDI b) {
    /* Exact TwoProd/TwoSum EFT identity: (a.h+a.l)*(b.h+b.l) = v.h+v.l+x1.l+x2.l+x3.l+y1.l+y2.l+t.l */
    double extra = 0.0;
    DD p = dd_two_prod_safe(a.v.h, b.v.h, &extra);
    DD x1 = dd_two_prod_safe(a.v.h, b.v.l, &extra);
    DD x2 = dd_two_prod_safe(a.v.l, b.v.h, &extra);
    DD x3 = dd_two_prod_safe(a.v.l, b.v.l, &extra);
    DD y1 = dd_two_sum(x1.h, x2.h);
    DD y2 = dd_two_sum(y1.h, x3.h);
    DD t = dd_two_sum(p.l, y2.h);
    DD v = dd_two_sum(p.h, t.h);
    double ma = dd_abs_hi(a.v), mb = dd_abs_hi(b.v);
    double dropped = add_hi(add_hi(add_hi(fabs(x1.l), fabs(x2.l)), add_hi(fabs(x3.l), fabs(y1.l))),
                            add_hi(add_hi(fabs(y2.l), fabs(t.l)), extra));
    double prop = add_hi(add_hi(mul_hi(ma, b.rad), mul_hi(mb, a.rad)), mul_hi(a.rad, b.rad));
    DDI out = {v, add_hi(prop, dropped)};
    return out;
}
static double ddi_abs_lo(DDI b) {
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
    DDI qa = ddi_mul(ddi_from_dd(q.h, q.l), ddi_from_dd(bn.h, bn.l));
    DDI rem = ddi_sub(ddi_from_dd(an.h, an.l), qa);
    double rem_hi = add_hi(dd_abs_hi(rem.v), rem.rad);
    double num = add_hi(add_hi(a.rad, mul_hi(mq, b.rad)), rem_hi);
    double r = div_hi(num, mb_lo);
    out->v = q; out->rad = r;
    return isfinite(q.h) && isfinite(q.l) && isfinite(r) && r >= 0.0;
}

/* ============================================================================
 * 2b. Exact Knuth/Dekker-Certified 212-Bit Quad-Double Interval (QDI)
 *     Zero unproven epsilon constants: every discarded expansion remainder
 *     from exact TwoSum / Veltkamp-Dekker TwoProd is summed outward into rad!
 * ============================================================================ */
typedef struct { double c[4]; } QD;
typedef struct { QD mid; double rad; } QDI;

static QD qd_zero(void) { QD r = {{0.0, 0.0, 0.0, 0.0}}; return r; }
static QD qd_from_d(double x) { QD r = {{x, 0.0, 0.0, 0.0}}; return r; }
static QDI qdi_pt(double x) { QDI r; r.mid = qd_from_d(x); r.rad = 0.0; return r; }
static QDI qdi_from_qd(QD v) { QDI r; r.mid = v; r.rad = 0.0; return r; }

static bool qdi_finite(QDI a) {
    return isfinite(a.mid.c[0]) && isfinite(a.mid.c[1]) &&
           isfinite(a.mid.c[2]) && isfinite(a.mid.c[3]) &&
           isfinite(a.rad) && a.rad >= 0.0;
}

static QDI qdi_compress_exact(double *buf, int n, double initRad) {
    /* Exact Knuth TwoSum extraction of top 4 limbs; invariant sum(c) + sum(buf) == S in R. */
    QDI out;
    out.mid = qd_zero();
    double rad = initRad;
    /* Filter exact zeros and guard non-finite */
    int m = 0;
    for (int i = 0; i < n; ++i) {
        if (!isfinite(buf[i])) { out.rad = INFINITY; return out; }
        if (buf[i] != 0.0) buf[m++] = buf[i];
    }
    for (int limb = 0; limb < 4 && m > 0; ++limb) {
        /* Insertion sort descending by |x| so cancelling terms meet first */
        for (int i = 1; i < m; ++i) {
            double key = buf[i];
            double ak = fabs(key);
            int j = i - 1;
            while (j >= 0 && fabs(buf[j]) < ak) { buf[j + 1] = buf[j]; --j; }
            buf[j + 1] = key;
        }
        double acc = buf[0];
        int nm = 0;
        for (int i = 1; i < m; ++i) {
            DD s = dd_two_sum(acc, buf[i]);
            if (!isfinite(s.h) || !isfinite(s.l)) { out.rad = INFINITY; return out; }
            acc = s.h;
            if (s.l != 0.0) buf[nm++] = s.l;
        }
        out.mid.c[limb] = acc;
        m = nm;
    }
    for (int i = 0; i < m; ++i) rad = add_hi(rad, fabs(buf[i]));
    out.rad = rad;
    return out;
}

static double qdi_lo_d(QDI a) {
    if (!qdi_finite(a)) return -INFINITY;
    Iv s = iv_add(iv_add(iv_pt(a.mid.c[0]), iv_pt(a.mid.c[1])),
                  iv_add(iv_pt(a.mid.c[2]), iv_pt(a.mid.c[3])));
    return sub_lo(s.lo, a.rad);
}

static double qdi_hi_d(QDI a) {
    if (!qdi_finite(a)) return INFINITY;
    Iv s = iv_add(iv_add(iv_pt(a.mid.c[0]), iv_pt(a.mid.c[1])),
                  iv_add(iv_pt(a.mid.c[2]), iv_pt(a.mid.c[3])));
    return add_hi(s.hi, a.rad);
}

static double qdi_maxabs_hi(QDI a) {
    double lo = qdi_lo_d(a), hi = qdi_hi_d(a);
    double al = fabs(lo), ah = fabs(hi);
    return (al > ah) ? al : ah;
}

static QDI qdi_neg(QDI a) {
    QDI r;
    for (int i = 0; i < 4; ++i) r.mid.c[i] = -a.mid.c[i];
    r.rad = a.rad;
    return r;
}

static QDI qdi_add(QDI a, QDI b) {
    if (!qdi_finite(a) || !qdi_finite(b)) { QDI bad = {qd_zero(), INFINITY}; return bad; }
    double buf[8];
    for (int i = 0; i < 4; ++i) { buf[i] = a.mid.c[i]; buf[4 + i] = b.mid.c[i]; }
    return qdi_compress_exact(buf, 8, add_hi(a.rad, b.rad));
}

static QDI qdi_sub(QDI a, QDI b) { return qdi_add(a, qdi_neg(b)); }

static QDI qdi_mul(QDI a, QDI b) {
    if (!qdi_finite(a) || !qdi_finite(b)) { QDI bad = {qd_zero(), INFINITY}; return bad; }
    double ma = add_hi(add_hi(fabs(a.mid.c[0]), fabs(a.mid.c[1])),
                       add_hi(fabs(a.mid.c[2]), fabs(a.mid.c[3])));
    double mb = add_hi(add_hi(fabs(b.mid.c[0]), fabs(b.mid.c[1])),
                       add_hi(fabs(b.mid.c[2]), fabs(b.mid.c[3])));
    double rad = add_hi(add_hi(mul_hi(ma, b.rad), mul_hi(mb, a.rad)), mul_hi(a.rad, b.rad));
    double buf[32];
    int n = 0;
    for (int i = 0; i < 4; ++i) {
        if (a.mid.c[i] == 0.0) continue;
        for (int j = 0; j < 4; ++j) {
            if (b.mid.c[j] == 0.0) continue;
            if (i + j >= 5) {
                rad = add_hi(rad, mul_hi(fabs(a.mid.c[i]), fabs(b.mid.c[j])));
                continue;
            }
            /* Guard Veltkamp split overflow (> 1e299) or subnormal underflow (< 1e-290) */
            double ai = a.mid.c[i], bj = b.mid.c[j];
            if (fabs(ai) > 1e148 || fabs(bj) > 1e148 || (fabs(ai * bj) < 1e-290 && ai * bj != 0.0)) {
                Iv p = iv_mul(iv_pt(ai), iv_pt(bj));
                double pm = 0.5 * (p.lo + p.hi);
                buf[n++] = pm;
                rad = add_hi(rad, add_hi(fabs(p.hi - pm), fabs(pm - p.lo)));
            } else {
                DD p = dd_two_prod(ai, bj);
                buf[n++] = p.h;
                if (p.l != 0.0) buf[n++] = p.l;
            }
        }
    }
    return qdi_compress_exact(buf, n, rad);
}

static bool qdi_div(QDI a, QDI b, QDI *out) {
    if (!qdi_finite(a) || !qdi_finite(b)) return false;
    double bLo = qdi_lo_d(b), bHi = qdi_hi_d(b);
    if (bLo <= 0.0 && bHi >= 0.0) return false;
    double minB = (bLo > 0.0) ? bLo : -bHi;
    double b0 = b.mid.c[0];
    if (b0 == 0.0) return false;
    /* 5-step long division in QD, then exact residual certification |a - q*b| / min|b|! */
    QDI rem = qdi_from_qd(a.mid);
    double qs[5];
    for (int k = 0; k < 5; ++k) {
        qs[k] = rem.mid.c[0] / b0;
        if (!isfinite(qs[k])) return false;
        rem = qdi_sub(rem, qdi_mul(qdi_pt(qs[k]), qdi_from_qd(b.mid)));
    }
    QDI qApprox = qdi_compress_exact(qs, 5, 0.0);
    if (!qdi_finite(qApprox)) return false;
    QD q = qApprox.mid;
    QDI diff = qdi_sub(a, qdi_mul(qdi_from_qd(q), b));
    double numUp = qdi_maxabs_hi(diff);
    double r = out_up(numUp / minB);
    if (!isfinite(r)) return false;
    out->mid = q; out->rad = r;
    return true;
}

static bool qdi_sqrt(QDI a, QDI *out) {
    if (!qdi_finite(a)) return false;
    double aLo = qdi_lo_d(a);
    if (!(aLo > 0.0)) return false;
    /* 3 Newton iterations from binary64 sqrt -> 212 bits, then exact residual cert! */
    QD x = qd_from_d(sqrt(a.mid.c[0]));
    QDI aPt = qdi_from_qd(a.mid);
    for (int it = 0; it < 3; ++it) {
        QDI q;
        if (!qdi_div(aPt, qdi_from_qd(x), &q)) return false;
        QDI avg = qdi_mul(qdi_pt(0.5), qdi_add(qdi_from_qd(x), q));
        x = avg.mid;
    }
    QDI diff = qdi_sub(a, qdi_mul(qdi_from_qd(x), qdi_from_qd(x)));
    double numUp = qdi_maxabs_hi(diff);
    double sLo = qdi_lo_d(qdi_from_qd(x));
    double sqLo = out_dn(sqrt(aLo));
    if (!(sLo > 0.0) || !(sqLo > 0.0)) return false;
    double denLo = add_lo(sLo, sqLo);
    if (!(denLo > 0.0)) return false;
    double r = out_up(numUp / denLo);
    if (!isfinite(r)) return false;
    out->mid = x; out->rad = r;
    return true;
}

static QDI qdi_pow_u32(QDI base, uint32_t e) {
    QDI res = qdi_pt(1.0), cur = base;
    while (e > 0u) {
        if (e & 1u) res = qdi_mul(res, cur);
        e >>= 1u;
        if (e > 0u) cur = qdi_mul(cur, cur);
    }
    return res;
}

static QDI qdi_atan_inv_int(double m) {
    /* Alternating series atan(1/m) = sum_{k=0}^{N-1} (-1)^k / ((2k+1) * m^(2k+1)) */
    QDI invM, invM2;
    qdi_div(qdi_pt(1.0), qdi_pt(m), &invM);
    invM2 = qdi_mul(invM, invM);
    QDI pwr = invM, sum = qdi_pt(0.0);
    int N = 56;
    for (int k = 0; k < N; ++k) {
        QDI term;
        qdi_div(pwr, qdi_pt((double)(2 * k + 1)), &term);
        sum = (k & 1) ? qdi_sub(sum, term) : qdi_add(sum, term);
        pwr = qdi_mul(pwr, invM2);
    }
    QDI rem;
    qdi_div(pwr, qdi_pt((double)(2 * N + 1)), &rem);
    sum.rad = add_hi(sum.rad, qdi_maxabs_hi(rem));
    return sum;
}

static QDI qdi_pi(void) {
    /* Zero-trust Machin formula: pi = 16*atan(1/5) - 4*atan(1/239) certified to ~212 bits */
    static bool cached = false;
    static QDI val;
    if (!cached) {
        QDI a = qdi_mul(qdi_pt(16.0), qdi_atan_inv_int(5.0));
        QDI b = qdi_mul(qdi_pt(4.0), qdi_atan_inv_int(239.0));
        val = qdi_sub(a, b);
        cached = true;
    }
    return val;
}

static QDI qdi_ln2(void) {
    /* Zero-trust series: ln(2) = 2 * sum_{k=0}^{N-1} 1 / ((2k+1) * 3^(2k+1)) */
    static bool cached = false;
    static QDI val;
    if (!cached) {
        QDI inv3, inv9;
        qdi_div(qdi_pt(1.0), qdi_pt(3.0), &inv3);
        qdi_div(qdi_pt(1.0), qdi_pt(9.0), &inv9);
        QDI pwr = inv3, sum = qdi_pt(0.0);
        int N = 72;
        for (int k = 0; k < N; ++k) {
            QDI term;
            qdi_div(pwr, qdi_pt((double)(2 * k + 1)), &term);
            sum = qdi_add(sum, term);
            pwr = qdi_mul(pwr, inv9);
        }
        /* Tail <= pwr / (2N+1) * (9/8) */
        QDI rem;
        qdi_div(qdi_mul(pwr, qdi_pt(1.125)), qdi_pt((double)(2 * N + 1)), &rem);
        sum.rad = add_hi(sum.rad, qdi_maxabs_hi(rem));
        val = qdi_mul(qdi_pt(2.0), sum);
        cached = true;
    }
    return val;
}

static QDI qdi_exp_neg(QDI x) {
    /* Self-contained 48-term Taylor exp(-x) + rigorous Lagrange remainder (zero libm exp trust!) */
    const double l2 = 0.6931471805599453094172321214581766;
    long long n = (long long)llround(x.mid.c[0] / l2);
    QDI nLn2 = qdi_mul(qdi_pt((double)n), qdi_ln2());
    QDI negR = qdi_sub(nLn2, x);
    QDI sum = qdi_pt(1.0), term = qdi_pt(1.0);
    for (int k = 1; k <= 48; ++k) {
        QDI tmp;
        if (!qdi_div(qdi_mul(term, negR), qdi_pt((double)k), &tmp)) {
            QDI bad = {qd_zero(), INFINITY}; return bad;
        }
        term = tmp;
        sum = qdi_add(sum, term);
    }
    double rAbs = qdi_maxabs_hi(negR);
    double rem = 1.0;
    for (int k = 1; k <= 49; ++k) rem = mul_hi(rem, out_up(rAbs / (double)k));
    double expUp = (rAbs <= 1.0) ? 3.0 : add_hi(mul_hi(out_up(exp(rAbs)), 1.05), 1.0);
    sum.rad = add_hi(sum.rad, mul_hi(rem, expUp));
    int sh = (int)(-n);
    const double minNorm = ldexp(1.0, -1022);
    QDI out;
    bool anySub = false;
    for (int i = 0; i < 4; ++i) {
        out.mid.c[i] = ldexp(sum.mid.c[i], sh);
        if (sum.mid.c[i] != 0.0 && fabs(out.mid.c[i]) < minNorm) anySub = true;
    }
    out.rad = ldexp(sum.rad, sh);
    if ((sum.rad > 0.0 && out.rad < minNorm) || anySub) out.rad = add_hi(out.rad, minNorm);
    return out;
}

static QD qdi_lo_qd(QDI x) {
    /* Guaranteed sound 212-bit lower endpoint: returns a QD `lo` satisfying
     * `lo <= x.mid - x.rad` in R for EVERY finite QDI (including sub-limb rad << ulp(c[3])). */
    if (!qdi_finite(x)) return qd_from_d(-INFINITY);
    QDI cur = qdi_sub(qdi_from_qd(x.mid), qdi_pt(x.rad));
    if (!qdi_finite(cur)) return qd_from_d(-INFINITY);
    for (int it = 0; it < 16 && cur.rad > 0.0; ++it) {
        double y = cur.mid.c[3];
        double y_dn = nextafter(y, -INFINITY);
        if (isfinite(y_dn)) {
            double gap_lo = sub_lo(y, y_dn);
            if (gap_lo > 0.0 && cur.rad <= gap_lo) {
                /* Exact decrease in R is (y - y_dn) >= gap_lo >= cur.rad, with zero new error. */
                cur.mid.c[3] = y_dn;
                cur.rad = 0.0;
                break;
            }
        }
        double step = cur.rad;
        if (isfinite(y_dn)) {
            double gap_hi = sub_hi(y, y_dn);
            if (isfinite(gap_hi) && step < mul_hi(2.0, gap_hi)) step = mul_hi(2.0, gap_hi);
        }
        cur = qdi_sub(qdi_from_qd(cur.mid), qdi_pt(step));
        if (!qdi_finite(cur)) return qd_from_d(-INFINITY);
    }
    if (cur.rad > 0.0) return qd_from_d(qdi_lo_d(cur));
    return cur.mid;
}

static bool verify_stealth_arithmetic_self_test(void) {
    /* 1. Adversarial sub-limb qdi_lo_qd test:
     *    midpoint = 1 + 2^-60 + 2^-120 + 2^-180, rad = 2^-240 -> lo MUST satisfy mid - lo >= rad. */
    QDI x1;
    x1.mid.c[0] = 1.0;
    x1.mid.c[1] = ldexp(1.0, -60);
    x1.mid.c[2] = ldexp(1.0, -120);
    x1.mid.c[3] = ldexp(1.0, -180);
    x1.rad = ldexp(1.0, -240);
    QD lo1 = qdi_lo_qd(x1);
    QDI d1 = qdi_sub(qdi_from_qd(x1.mid), qdi_from_qd(lo1));
    if (!(qdi_lo_d(d1) >= x1.rad)) return false;

    /* 2. Negative 4-limb midpoint with sub-limb rad = 2^-240. */
    QDI x2 = qdi_neg(x1);
    QD lo2 = qdi_lo_qd(x2);
    QDI d2 = qdi_sub(qdi_from_qd(x2.mid), qdi_from_qd(lo2));
    if (!(qdi_lo_d(d2) >= x2.rad)) return false;

    /* 3. Single-limb midpoint with tiny rad = 2^-300 and minimum subnormal rad = 2^-1074. */
    QDI x3 = qdi_pt(1.0); x3.rad = ldexp(1.0, -300);
    QD lo3 = qdi_lo_qd(x3);
    if (!(qdi_lo_d(qdi_sub(qdi_from_qd(x3.mid), qdi_from_qd(lo3))) >= x3.rad)) return false;
    QDI x4 = qdi_pt(1.0); x4.rad = nextafter(0.0, 1.0);
    QD lo4 = qdi_lo_qd(x4);
    if (!(qdi_lo_d(qdi_sub(qdi_from_qd(x4.mid), qdi_from_qd(lo4))) >= x4.rad)) return false;

    /* 4. Opposite-sign limb ddi_div adversarial test: 1 / ((1 - 2^-54) +/- (1 - 2^-53)) >= 2^54. */
    DDI one = ddi_pt(1.0);
    DDI b_pos = {{1.0, -ldexp(1.0, -54)}, 1.0 - ldexp(1.0, -53)};
    DDI q;
    if (!ddi_div(one, b_pos, &q) || !(ddi_to_iv(q).hi >= ldexp(1.0, 54))) return false;
    DDI b_zero = {{1.0, -ldexp(1.0, -54)}, 1.0 - ldexp(1.0, -54)};
    if (ddi_div(one, b_zero, &q)) return false;
    return true;
}

static bool verify_qd_matrix_pd_qdi(uint32_t m, const QD *M) {
    /* Exact bit-lossless power-of-two congruence equilibration D*M*D + outward 212-bit QDI Cholesky */
    if (m == 0u || m > 256u) return false;
    int eqExp[256];
    for (uint32_t i = 0u; i < m; ++i) {
        for (uint32_t j = 0u; j < i; ++j) {
            const QD a = M[(size_t)i * m + j], b = M[(size_t)j * m + i];
            for (int l = 0; l < 4; ++l) if (a.c[l] != b.c[l]) return false; /* strict symmetry */
        }
        double dLo = qdi_lo_d(qdi_from_qd(M[(size_t)i * m + i]));
        if (!(dLo > 0.0) || !isfinite(dLo)) return false;
        int e = 0; (void)frexp(dLo, &e);
        int sh = -(e / 2);
        if (sh < -450) sh = -450;
        if (sh > 450) sh = 450;
        eqExp[i] = sh;
    }
    size_t tri = (size_t)m * (m + 1u) / 2u;
    QDI *L = (QDI *)calloc(tri, sizeof(QDI));
    if (!L) return false;
    bool ok = true;
    for (uint32_t i = 0u; i < m && ok; ++i) {
        size_t ri = (size_t)i * (i + 1u) / 2u;
        for (uint32_t j = 0u; j <= i; ++j) {
            int sh = eqExp[i] + eqExp[j];
            QD a = M[(size_t)i * m + j];
            for (int l = 0; l < 4; ++l) a.c[l] = ldexp(a.c[l], sh);
            QDI s = qdi_from_qd(a);
            size_t rj = (size_t)j * (j + 1u) / 2u;
            for (uint32_t k = 0u; k < j; ++k) s = qdi_sub(s, qdi_mul(L[ri + k], L[rj + k]));
            if (i == j) {
                if (!(qdi_lo_d(s) > 0.0) || !qdi_sqrt(s, &L[ri + j])) { ok = false; break; }
            } else {
                if (!qdi_div(s, L[rj + j], &L[ri + j])) { ok = false; break; }
            }
        }
    }
    free(L);
    if (ok) return true;

    /* Rump-Sylvester-Gershgorin fallback (zero trust in approximate factor W):
     * Compute untrusted pivoted point-QD Cholesky P*(D*M*D)*P^T ~= L_pt * L_pt^T,
     * invert lower-triangular L_pt to W ~= L_pt^{-1} (all rows finite), then enclose
     * G = W * (P*D*M*D*P^T) * W^T in exact outward 212-bit QDI and verify strict
     * Gershgorin diagonal dominance G_{ii}.lo > sum_{j!=i} |G_{ij}|.hi.
     * By Gershgorin every real matrix in G is SPD, forcing W nonsingular and M SPD
     * by Sylvester's law of inertia. */
    size_t nn = (size_t)m * m;
    QD *A = (QD *)malloc(nn * sizeof(QD));
    QD *Lp = (QD *)calloc(nn, sizeof(QD));
    QD *W = (QD *)calloc(nn, sizeof(QD));
    uint32_t *perm = (uint32_t *)malloc(m * sizeof(uint32_t));
    double *diagRem = (double *)malloc(m * sizeof(double));
    if (!A || !Lp || !W || !perm || !diagRem) {
        free(A); free(Lp); free(W); free(perm); free(diagRem);
        return false;
    }
    for (uint32_t i = 0u; i < m; ++i) {
        perm[i] = i;
        int sh = eqExp[i] + eqExp[i];
        diagRem[i] = ldexp(M[(size_t)i * m + i].c[0], sh);
    }
    for (uint32_t k = 0u; k < m; ++k) {
        uint32_t best = k;
        double bestV = diagRem[k];
        for (uint32_t i = k + 1u; i < m; ++i) {
            if (diagRem[i] > bestV) { bestV = diagRem[i]; best = i; }
        }
        if (best != k) {
            uint32_t tp = perm[k]; perm[k] = perm[best]; perm[best] = tp;
            double td = diagRem[k]; diagRem[k] = diagRem[best]; diagRem[best] = td;
            for (uint32_t t = 0u; t < k; ++t) {
                QD tl = Lp[(size_t)k * m + t];
                Lp[(size_t)k * m + t] = Lp[(size_t)best * m + t];
                Lp[(size_t)best * m + t] = tl;
            }
        }
        uint32_t pk = perm[k];
        for (uint32_t i = k; i < m; ++i) {
            uint32_t pi = perm[i];
            int sh = eqExp[pi] + eqExp[pk];
            QD a = M[(size_t)pi * m + pk];
            for (int l = 0; l < 4; ++l) a.c[l] = ldexp(a.c[l], sh);
            A[(size_t)i * m + k] = a;
            A[(size_t)k * m + i] = a;
        }
        QD sd = A[(size_t)k * m + k];
        for (uint32_t t = 0u; t < k; ++t) {
            QDI v = qdi_from_qd(Lp[(size_t)k * m + t]);
            sd = qdi_sub(qdi_from_qd(sd), qdi_mul(v, v)).mid;
        }
        QDI sq;
        if (!(sd.c[0] > 0.0) || !qdi_sqrt(qdi_from_qd(sd), &sq)) {
            free(A); free(Lp); free(W); free(perm); free(diagRem);
            return false;
        }
        Lp[(size_t)k * m + k] = sq.mid;
        for (uint32_t i = k + 1u; i < m; ++i) {
            QDI s = qdi_from_qd(A[(size_t)i * m + k]);
            for (uint32_t t = 0u; t < k; ++t)
                s = qdi_sub(s, qdi_mul(qdi_from_qd(Lp[(size_t)i * m + t]), qdi_from_qd(Lp[(size_t)k * m + t])));
            QDI qv;
            if (!qdi_div(qdi_from_qd(s.mid), qdi_from_qd(Lp[(size_t)k * m + k]), &qv)) {
                free(A); free(Lp); free(W); free(perm); free(diagRem);
                return false;
            }
            Lp[(size_t)i * m + k] = qv.mid;
            diagRem[i] -= qv.mid.c[0] * qv.mid.c[0];
        }
    }
    /* Compute approximate lower-triangular inverse W ~= Lp^{-1} */
    for (uint32_t i = 0u; i < m; ++i) {
        QDI invD;
        if (!qdi_div(qdi_pt(1.0), qdi_from_qd(Lp[(size_t)i * m + i]), &invD) || !qdi_finite(invD)) {
            free(A); free(Lp); free(W); free(perm); free(diagRem);
            return false;
        }
        W[(size_t)i * m + i] = invD.mid;
        for (uint32_t j = 0u; j < i; ++j) {
            QDI s = qdi_pt(0.0);
            for (uint32_t k = j; k < i; ++k)
                s = qdi_sub(s, qdi_mul(qdi_from_qd(Lp[(size_t)i * m + k]), qdi_from_qd(W[(size_t)k * m + j])));
            W[(size_t)i * m + j] = qdi_mul(qdi_from_qd(s.mid), qdi_from_qd(invD.mid)).mid;
            for (int l = 0; l < 4; ++l) {
                if (!isfinite(W[(size_t)i * m + j].c[l])) {
                    free(A); free(Lp); free(W); free(perm); free(diagRem);
                    return false;
                }
            }
        }
    }
    free(Lp); free(diagRem);
    /* Verify lossless ldexp scaling for every permuted entry (enclose any subnormal underflow outward) */
    QDI *Aq = (QDI *)malloc(nn * sizeof(QDI));
    QDI *T = (QDI *)malloc(nn * sizeof(QDI));
    if (!Aq || !T) { free(A); free(W); free(perm); free(Aq); free(T); return false; }
    for (uint32_t i = 0u; i < m; ++i) {
        for (uint32_t j = 0u; j <= i; ++j) {
            uint32_t pi = perm[i], pj = perm[j];
            int sh = eqExp[pi] + eqExp[pj];
            QD orig = M[(size_t)pi * m + pj];
            QD sc;
            double rad = 0.0;
            for (int l = 0; l < 4; ++l) {
                sc.c[l] = ldexp(orig.c[l], sh);
                if (!isfinite(sc.c[l])) {
                    free(A); free(W); free(perm); free(Aq); free(T);
                    return false;
                }
                if (ldexp(sc.c[l], -sh) != orig.c[l]) {
                    if (sh >= 0) {
                        free(A); free(W); free(perm); free(Aq); free(T);
                        return false;
                    }
                    rad = add_hi(rad, 1e-307);
                }
            }
            QDI entry = qdi_from_qd(sc);
            entry.rad = add_hi(entry.rad, rad);
            Aq[(size_t)i * m + j] = entry;
            Aq[(size_t)j * m + i] = entry;
        }
    }
    free(A); free(perm);
    /* Exact outward 212-bit QDI product T = W * Aq (W is lower-triangular) */
    for (uint32_t i = 0u; i < m; ++i) {
        for (uint32_t j = 0u; j < m; ++j) {
            QDI sum = qdi_pt(0.0);
            for (uint32_t k = 0u; k <= i; ++k) {
                sum = qdi_add(sum, qdi_mul(qdi_from_qd(W[(size_t)i * m + k]), Aq[(size_t)k * m + j]));
            }
            T[(size_t)i * m + j] = sum;
        }
    }
    free(Aq);
    /* Check strict Gershgorin diagonal dominance of G = T * W^T in exact outward 212-bit QDI */
    bool gershOk = true;
    for (uint32_t i = 0u; i < m && gershOk; ++i) {
        double diagLo = 0.0;
        double offSum = 0.0;
        for (uint32_t j = 0u; j < m; ++j) {
            QDI gij = qdi_pt(0.0);
            for (uint32_t k = 0u; k <= j; ++k) {
                gij = qdi_add(gij, qdi_mul(T[(size_t)i * m + k], qdi_from_qd(W[(size_t)j * m + k])));
            }
            if (!qdi_finite(gij)) { gershOk = false; break; }
            if (i == j) diagLo = qdi_lo_d(gij);
            else offSum = add_hi(offSum, qdi_maxabs_hi(gij));
        }
        if (!(diagLo > offSum)) gershOk = false;
    }
    free(T); free(W);
    return gershOk;
}

/* ============================================================================
 * 3. Minimal Zero-Dependency JSON Parser
 * ============================================================================ */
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
static bool parse_str_key(const char *src, const char *key, char *dst, size_t cap) {
    const char *p = find_key(src, key);
    if (!p || *p != '"') return false;
    p++;
    size_t i = 0;
    while (*p && *p != '"' && i + 1 < cap) dst[i++] = *p++;
    dst[i] = '\0';
    return (*p == '"');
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
/* Compare each advertised representation to the exact binary proof endpoint.
 * Parsing upper claims downward and lower claims upward keeps a sub-ULP
 * change in a decimal claim visible to the final comparison. */
static bool parse_positive_bound(const char *p, bool quoted, int direction, double *out) {
    if (!p || (quoted && *p++ != '"')) return false;
    int previous = fegetround();
    if (previous < 0 || fesetround(direction) != 0) return false;
    char *end = NULL;
    double value = strtod(p, &end);
    if (fesetround(previous) != 0 || end == p || !isfinite(value) || !(value > 0.0))
        return false;
    if (quoted && *end++ != '"') return false;
    const char *tail = skip_ws(end);
    if (*tail != ',' && *tail != '}') return false;
    *out = value;
    return true;
}
static bool parse_radius_bound(const char *buf, bool upper, double *out) {
    int direction = upper ? FE_DOWNWARD : FE_UPWARD;
    const char *hex_key = upper ? "cert_stealth_radius_hi_hex" : "cert_stealth_radius_lo_hex";
    const char *decimal_key = upper ? "cert_stealth_radius_hi" : "cert_stealth_radius_lo";
    if (!parse_positive_bound(find_key(buf, hex_key), true, direction, out)) return false;
    const char *decimal = find_key(buf, decimal_key);
    if (!decimal) return true;
    double limit;
    if (!parse_positive_bound(decimal, false, direction, &limit)) return false;
    if (upper ? limit < *out : limit > *out) *out = limit;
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
static const char *parse_i32_array(const char *p, int32_t *dst, size_t n) {
    p = skip_ws(p);
    if (*p != '[') return NULL;
    p++;
    for (size_t i = 0; i < n; ++i) {
        p = skip_ws(p);
        char *end = NULL;
        long v = strtol(p, &end, 10);
        if (end == p) return NULL;
        dst[i] = (int32_t)v;
        p = skip_ws(end);
        if (i + 1 < n) { if (*p != ',') return NULL; p++; }
    }
    p = skip_ws(p);
    if (*p != ']') return NULL;
    return p + 1;
}

typedef struct {
    uint32_t order;
    double *hi;
    double *lo;
} DdMat;

static void free_mat(DdMat *m) { free(m->hi); free(m->lo); m->hi = m->lo = NULL; m->order = 0; }
static bool parse_named_dd_mat(const char *src, const char *name, DdMat *m) {
    char kOrd[64], kHi[64], kLo[64];
    snprintf(kOrd, sizeof(kOrd), "%s_order", name);
    snprintf(kHi, sizeof(kHi), "%s_hi_hex", name);
    snprintf(kLo, sizeof(kLo), "%s_lo_hex", name);
    if (!parse_u32_key(src, kOrd, &m->order)) return false;
    size_t nn = (size_t)m->order * m->order;
    m->hi = (double *)malloc(nn * sizeof(double));
    m->lo = (double *)malloc(nn * sizeof(double));
    const char *ph = find_key(src, kHi);
    const char *pl = find_key(src, kLo);
    if (!ph || !pl || !parse_hex_array(ph, m->hi, nn) || !parse_hex_array(pl, m->lo, nn)) {
        free_mat(m);
        return false;
    }
    return true;
}

/* ============================================================================
 * 4. Laguerre-Fourier + Scaled Mobius-Bernstein Tail Verifier (106-bit DDI)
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

/* Proves pHat(s) <= 0 on ALL [sCut, +inf) via exact scaled Mobius-Bernstein in 106-bit DDI */
static bool verify_tail_mobius_bernstein(DDI alphaDdi, uint32_t D, double sCut, const DDI *pHat) {
    size_t len = (size_t)D + 1u;
    DDI scDdi = ddi_pt(sCut);
    DDI inv1A;
    if (!ddi_div(ddi_pt(1.0), ddi_add(ddi_pt(1.0), alphaDdi), &inv1A)) return false;

    DDI *binom = (DDI *)malloc(len * sizeof(DDI));
    binom[0] = ddi_pt(1.0);
    for (uint32_t j = 1u; j <= D; ++j) {
        if (!ddi_div(ddi_mul(binom[j - 1u], ddi_pt((double)(D - j + 1u))), ddi_pt((double)j), &binom[j])) {
            free(binom); return false;
        }
    }

    const double mults[7] = {1.0, 0.5, 2.0, 0.25, 4.0, 8.0, 16.0};
    DDI *l0 = (DDI *)malloc(len * sizeof(DDI));
    DDI *l1 = (DDI *)malloc(len * sizeof(DDI));
    DDI *l2 = (DDI *)malloc(len * sizeof(DDI));
    DDI *ash = (DDI *)malloc(len * sizeof(DDI));
    Iv *bern = (Iv *)malloc(len * sizeof(Iv));
    bool verified = false;

    for (int mi = 0; mi < 7 && !verified; ++mi) {
        double L = sCut * mults[mi];
        if (L < 1.0) L = 1.0;
        DDI LDdi = ddi_pt(L);
        for (size_t j = 0; j < len; ++j) {
            l0[j] = ddi_pt(0.0); l1[j] = ddi_pt(0.0); ash[j] = ddi_pt(0.0);
        }
        l0[0] = ddi_pt(1.0);
        ash[0] = ddi_add(ash[0], pHat[0]);
        if (D >= 1u) {
            l1[0] = ddi_sub(ddi_pt(1.0), ddi_mul(scDdi, inv1A));
            l1[1] = ddi_sub(ddi_pt(0.0), ddi_mul(LDdi, inv1A));
            ash[0] = ddi_add(ash[0], ddi_mul(pHat[1], l1[0]));
            ash[1] = ddi_add(ash[1], ddi_mul(pHat[1], l1[1]));
        }
        for (uint32_t k = 1u; k < D; ++k) {
            DDI dk = ddi_pt((double)k);
            DDI c0 = ddi_sub(ddi_add(ddi_add(ddi_mul(dk, ddi_pt(2.0)), ddi_pt(1.0)), alphaDdi), scDdi);
            DDI invDen;
            ddi_div(ddi_pt(1.0), ddi_add(ddi_add(dk, ddi_pt(1.0)), alphaDdi), &invDen);
            for (uint32_t j = 0u; j <= k + 1u; ++j) l2[j] = ddi_pt(0.0);
            for (uint32_t j = 0u; j <= k; ++j) {
                DDI v = ddi_mul(c0, l1[j]);
                if (j < k) v = ddi_sub(v, ddi_mul(dk, l0[j]));
                l2[j] = ddi_add(l2[j], ddi_mul(v, invDen));
                l2[j + 1u] = ddi_sub(l2[j + 1u], ddi_mul(ddi_mul(LDdi, l1[j]), invDen));
            }
            for (uint32_t j = 0u; j <= k + 1u; ++j) {
                ash[j] = ddi_add(ash[j], ddi_mul(pHat[k + 1u], l2[j]));
            }
            DDI *tmp = l0; l0 = l1; l1 = l2; l2 = tmp;
        }
        bool pok = true;
        double worst = 1e300;
        for (uint32_t j = 0u; j <= D; ++j) {
            DDI negAsh = ddi_sub(ddi_pt(0.0), ash[j]);
            DDI bj;
            if (!ddi_div(negAsh, binom[j], &bj)) { pok = false; break; }
            bern[j] = ddi_to_iv(bj);
            if (!isfinite(bern[j].lo) || !isfinite(bern[j].hi)) { pok = false; break; }
            if (bern[j].lo < worst) worst = bern[j].lo;
        }
        if (!pok) continue;
        if (worst >= 0.0) { verified = true; break; }

        /* Adaptive de Casteljau Bernstein subdivision */
        size_t cap = 1024u, sp = 0u;
        Iv **stkC = (Iv **)malloc(cap * sizeof(Iv *));
        uint32_t *stkD = (uint32_t *)malloc(cap * sizeof(uint32_t));
        Iv *root = (Iv *)malloc(len * sizeof(Iv));
        memcpy(root, bern, len * sizeof(Iv));
        stkC[sp] = root; stkD[sp] = 0u; sp++;
        Iv *tmp = (Iv *)malloc(len * sizeof(Iv));
        bool segOk = true;
        uint64_t ops = 0u;
        while (sp > 0u) {
            sp--;
            Iv *cur = stkC[sp];
            uint32_t dep = stkD[sp];
            if (++ops > 20000u) { free(cur); segOk = false; break; }
            double mn = 1e300;
            for (size_t j = 0; j < len; ++j) if (cur[j].lo < mn) mn = cur[j].lo;
            if (mn >= 0.0) { free(cur); continue; }
            if (cur[0].hi < 0.0 || cur[len - 1u].hi < 0.0 || dep >= 24u) { free(cur); segOk = false; break; }
            Iv *left = (Iv *)malloc(len * sizeof(Iv));
            Iv *right = (Iv *)malloc(len * sizeof(Iv));
            memcpy(tmp, cur, len * sizeof(Iv));
            left[0] = tmp[0];
            right[len - 1u] = tmp[len - 1u];
            for (size_t r = 1u; r < len; ++r) {
                for (size_t i = 0; i < len - r; ++i) tmp[i] = iv_scale(iv_add(tmp[i], tmp[i + 1u]), 0.5);
                left[r] = tmp[0];
                right[len - 1u - r] = tmp[len - 1u - r];
            }
            free(cur);
            if (sp + 2u > cap) {
                cap *= 2u;
                stkC = (Iv **)realloc(stkC, cap * sizeof(Iv *));
                stkD = (uint32_t *)realloc(stkD, cap * sizeof(uint32_t));
            }
            stkC[sp] = right; stkD[sp] = dep + 1u; sp++;
            stkC[sp] = left;  stkD[sp] = dep + 1u; sp++;
        }
        while (sp > 0u) free(stkC[--sp]);
        free(stkC); free(stkD); free(tmp);
        if (segOk) { verified = true; break; }
    }

    free(binom); free(l0); free(l1); free(l2); free(ash); free(bern);
    return verified;
}

/* ============================================================================
 * 5. Upper-Bound Certificate Verifier (`calistra-stealth-ub-v1`)
 *    Supports BOTH `lp_2pt` (exact 2-pt CCV LP) and `cds_3pt` (Fourier-dual 3-pt)
 * ============================================================================ */
typedef struct {
    char method[64];
    char scope[128];
    uint32_t dim, D, d_ang, mr, two_a;
    double s0, v_cut, b_decay, gamma_decay, t_max, u_max;
    double claimed_R_hi, claimed_center_hi;
    DdMat Q0, Q1;
    bool has_R;
    DdMat R0, R1;
    bool has_3pt;
    DdMat G0_aug;
    DdMat *Gl;
} StealthUbCert;

static void free_ub_cert(StealthUbCert *c) {
    free_mat(&c->Q0); free_mat(&c->Q1);
    if (c->has_R) { free_mat(&c->R0); free_mat(&c->R1); }
    if (c->has_3pt) {
        free_mat(&c->G0_aug);
        if (c->Gl) { for (uint32_t l = 0; l < c->d_ang; ++l) free_mat(&c->Gl[l]); free(c->Gl); }
    }
    memset(c, 0, sizeof(*c));
}

static bool load_ub_cert(const char *buf, StealthUbCert *c) {
    memset(c, 0, sizeof(*c));
    if (!parse_str_key(buf, "method", c->method, sizeof(c->method))) return false;
    if (!parse_str_key(buf, "scope", c->scope, sizeof(c->scope))) return false;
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
              parse_radius_bound(buf, true, &c->claimed_R_hi);
    c->claimed_center_hi = INFINITY;
    const char *center = find_key(buf, "cert_center_density_hi");
    if (center) ok = ok && parse_positive_bound(center, false, FE_DOWNWARD, &c->claimed_center_hi);
    if (!ok) return false;
    if (!parse_named_dd_mat(buf, "Q0", &c->Q0) || !parse_named_dd_mat(buf, "Q1", &c->Q1)) {
        free_ub_cert(c); return false;
    }
    if (find_key(buf, "R0_order") != NULL) {
        c->has_R = parse_named_dd_mat(buf, "R0", &c->R0) && parse_named_dd_mat(buf, "R1", &c->R1);
        if (!c->has_R) { free_ub_cert(c); return false; }
    }
    if (strcmp(c->method, "cds_3pt") == 0) {
        c->has_3pt = true;
        if (!parse_named_dd_mat(buf, "G0_aug", &c->G0_aug)) { free_ub_cert(c); return false; }
        if (c->d_ang > 0u) {
            c->Gl = (DdMat *)calloc(c->d_ang, sizeof(DdMat));
            const char *ph = find_key(buf, "G_l_hi_hex");
            const char *pl = find_key(buf, "G_l_lo_hex");
            if (!ph || !pl) { free_ub_cert(c); return false; }
            ph = skip_ws(ph); pl = skip_ws(pl);
            if (*ph != '[' || *pl != '[') { free_ub_cert(c); return false; }
            ph++; pl++;
            size_t mm = (size_t)c->mr * c->mr;
            for (uint32_t l = 0; l < c->d_ang; ++l) {
                c->Gl[l].order = c->mr;
                c->Gl[l].hi = (double *)malloc(mm * sizeof(double));
                c->Gl[l].lo = (double *)malloc(mm * sizeof(double));
                ph = parse_hex_array(ph, c->Gl[l].hi, mm);
                pl = parse_hex_array(pl, c->Gl[l].lo, mm);
                if (!ph || !pl) { free_ub_cert(c); return false; }
                ph = skip_ws(ph); pl = skip_ws(pl);
                if (l + 1u < c->d_ang) {
                    if (*ph != ',' || *pl != ',') { free_ub_cert(c); return false; }
                    ph++; pl++;
                }
            }
        }
    }
    return true;
}

typedef struct {
    bool pass;
    bool psd_ok;
    bool tail_ok;
    bool bound_ok;
    double derived_R_hi;
    double derived_delta_hi;
    double total_sec;
    const char *fail_stage;
} UbReport;

/* Zero-trust Taylor-interval exp/log + Dual2 AD + 106-bit DDI Gegenbauer/Laguerre MVT evaluators */
/* Cyclic reduction gives -1 <= t <= 1/(2u).  Keep both closed endpoints. */
static Iv clip_cyclic_cosine(Iv t, double u0) {
    const double upper = div_hi(0.5, u0);
    if (t.lo < -1.0) t.lo = -1.0;
    if (t.hi > upper) t.hi = upper;
    return t;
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
    double lo = ldexp(sum.lo, k), hi = ldexp(sum.hi, k);
    /* Scaling by a power of two is exact above the subnormal boundary. */
    if (lo <= 0x1p-1022) lo = fmax(0.0, nextafter(lo, -INFINITY));
    if (hi <= 0x1p-1022) hi = nextafter(hi, INFINITY);
    return iv_of(lo, hi);
}
static Iv iv_exp(Iv x) { Iv a = iv_exp_pt(x.lo), b = iv_exp_pt(x.hi); return iv_of(a.lo, b.hi); }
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
        for (int k = 0; k < 22; ++k) up *= um;
        double den = 1.0 - um * um; if (den < 0.5) den = 0.5;
        rem = div_hi(mul_hi(2.0, up), mul_lo(23.0, den));
    }
    const double l2 = 0.69314718055994528622676398299518041312694549560546875;
    Iv ln2 = iv_of(l2, nextafter(l2, 1.0));
    return iv_add(iv_add(iv_scale(sum, 2.0), iv_of(-rem, rem)), iv_mul(iv_pt((double)e), ln2));
}
static Iv iv_log(Iv x) { Iv a = iv_log_pt(x.lo), b = iv_log_pt(x.hi); return iv_of(a.lo, b.hi); }
static Iv iv_psi0_pt(double v, uint32_t two_a, double b) {
    Iv lin = iv_mul(iv_pt(b), iv_sub(iv_pt(v), iv_pt(1.0)));
    if (two_a == 0u) return iv_exp(iv_neg(lin));
    Iv lp = iv_scale(iv_log_pt(v), 0.5 * (double)two_a);
    return iv_exp(iv_sub(lp, lin));
}
static Iv iv_psi0(Iv v, uint32_t two_a, double b) {
    Iv lin = iv_mul(iv_pt(b), iv_sub(v, iv_pt(1.0)));
    if (two_a == 0u) return iv_exp(iv_neg(lin));
    Iv ex = iv_sub(iv_scale(iv_log(v), 0.5 * (double)two_a), lin);
    return iv_exp(ex);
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
#include "../sp3_gegenbauer_c11.inc"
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
static DDI eval_lag_poly_ddi(DDI alpha, uint32_t deg, const DDI *c, DDI s) {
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
    Iv pMid = ddi_to_iv(eval_lag_poly_ddi(alpha, D, pDdi, ddi_pt(mid)));
    if (sIv.lo == sIv.hi) return pMid;
    double h1 = sub_hi(sIv.hi, mid), h2 = sub_hi(mid, sIv.lo);
    double h = (h1 > h2) ? h1 : h2;
    DDI sBox = {{mid, 0.0}, h};
    DDI alpha1 = ddi_add(alpha, ddi_pt(1.0));
    Iv dBox = ddi_to_iv(eval_lag_poly_ddi(alpha1, D - 1u, pDerivDdi, sBox));
    Iv mvt = iv_add(pMid, iv_mul(iv_of(-h, h), dBox));
    Iv dir = ddi_to_iv(eval_lag_poly_ddi(alpha, D, pDdi, sBox));
    double lo = (mvt.lo > dir.lo) ? mvt.lo : dir.lo;
    double hi = (mvt.hi < dir.hi) ? mvt.hi : dir.hi;
    return iv_of(lo, hi);
}

static UbReport verify_ub_cert(const StealthUbCert *c) {
    UbReport rep;
    memset(&rep, 0, sizeof(rep));
    rep.fail_stage = "none";
    double t0 = wall_sec();

    uint32_t m0 = (c->D % 2u == 1u) ? ((c->D + 1u) / 2u) : (c->D / 2u + 1u);
    uint32_t m1 = (c->D % 2u == 1u) ? ((c->D + 1u) / 2u) : (c->D / 2u);
    if (c->dim < 1u || c->dim > 128u || c->D < 3u || c->s0 <= 0.0 ||
        c->Q0.order != m0 || c->Q1.order != m1) {
        rep.fail_stage = "schema_mismatch"; rep.total_sec = wall_sec() - t0; return rep;
    }
    if (strcmp(c->method, "lp_2pt") != 0 && strcmp(c->method, "cds_3pt") != 0) {
        rep.fail_stage = "unknown_method"; rep.total_sec = wall_sec() - t0; return rep;
    }

    const char *scope = c->has_3pt ? "lattices_and_positive_bispectrum" : "all_stationary_l2_point_processes";
    if (strcmp(c->scope, scope) != 0) {
        rep.fail_stage = "method_scope_mismatch"; rep.total_sec = wall_sec() - t0; return rep;
    }

    /* 1. Exact BigInt Bareiss PD proof of Q0, Q1 (and G0_aug, Gl for 3-pt CDS) */
    uint32_t fp = 0u;
    bool pd = verify_dd_matrix_pd_bigint(m0, c->Q0.hi, c->Q0.lo, &fp) &&
              verify_dd_matrix_pd_bigint(m1, c->Q1.hi, c->Q1.lo, &fp);
    if (c->has_3pt) {
        if (c->dim < 2u || c->mr < 1u || c->mr > 16u || c->d_ang > 120u || c->G0_aug.order != c->mr + 1u) {
            rep.fail_stage = "schema_mismatch_3pt"; rep.total_sec = wall_sec() - t0; return rep;
        }
        pd = pd && verify_dd_matrix_pd_bigint(c->mr + 1u, c->G0_aug.hi, c->G0_aug.lo, &fp);
        for (uint32_t l = 0; l < c->d_ang && pd; ++l) {
            pd = pd && verify_dd_matrix_pd_bigint(c->mr, c->Gl[l].hi, c->Gl[l].lo, &fp);
        }
    }
    rep.psd_ok = pd;
    if (!pd) { rep.fail_stage = "exact_bigint_pd"; rep.total_sec = wall_sec() - t0; return rep; }

    /* 2. Exact 106-bit DDI Laguerre product table + p(s), pHat(s) reconstruction */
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
    DDI *pDdi = (DDI *)calloc(Dp1, sizeof(DDI));
    for (uint32_t i = 0; i < m0; ++i) {
        for (uint32_t j = 0; j <= i; ++j) {
            size_t idx = (size_t)i * m0 + j;
            DDI qij = ddi_from_dd(c->Q0.hi[idx], c->Q0.lo[idx]);
            DDI w = (i == j) ? qij : ddi_mul(qij, ddi_pt(2.0));
            for (size_t k = 0; k <= (size_t)(i + j) && k <= c->D; ++k) pDdi[k] = ddi_add(pDdi[k], ddi_mul(w, prod[i][j][k]));
        }
    }
    for (uint32_t i = 0; i < m1; ++i) {
        for (uint32_t j = 0; j <= i; ++j) {
            size_t idx = (size_t)i * m1 + j;
            DDI qij = ddi_from_dd(c->Q1.hi[idx], c->Q1.lo[idx]);
            DDI w = (i == j) ? qij : ddi_mul(qij, ddi_pt(2.0));
            mul_s_lag_ddi(alphaDdi, prod[i][j], i + j + 1u, sTmp);
            for (size_t k = 0; k <= (size_t)(i + j + 1u) && k <= c->D; ++k) pDdi[k] = ddi_add(pDdi[k], ddi_mul(w, sTmp[k]));
        }
    }
    for (uint32_t i = 0; i < m0; ++i) { for (uint32_t j = 0; j < m0; ++j) free(prod[i][j]); free(prod[i]); }
    free(prod); free(sTmp);

    DDI *pHatDdi = (DDI *)malloc(Dp1 * sizeof(DDI));
    DDI p0Ddi = ddi_pt(0.0), pHat0Ddi = ddi_pt(0.0);
    for (uint32_t k = 0u; k <= c->D; ++k) {
        p0Ddi = ddi_add(p0Ddi, pDdi[k]);
        pHatDdi[k] = ((k & 1u) == 0u) ? pDdi[k] : ddi_sub(ddi_pt(0.0), pDdi[k]);
        pHat0Ddi = ddi_add(pHat0Ddi, pHatDdi[k]);
    }
    free(pDdi);
    Iv p0 = ddi_to_iv(p0Ddi), pHat0 = ddi_to_iv(pHat0Ddi);
    if (!(p0.lo > 0.0) || !(pHat0.lo > 0.0)) {
        free(pHatDdi); rep.fail_stage = "origin_positivity"; rep.total_sec = wall_sec() - t0; return rep;
    }

    /* 3. Verify Fourier-side negativity & 3-point cyclic inequalities */
    Iv numIv = pHat0;
    if (!c->has_3pt) {
        /* 2-pt LP: prove pHat(s) <= 0 on ALL [s0, +inf) via scaled Mobius-Bernstein */
        rep.tail_ok = verify_tail_mobius_bernstein(alphaDdi, c->D, c->s0, pHatDdi);
        if (!rep.tail_ok) {
            free(pHatDdi); rep.fail_stage = "mobius_bernstein_tail"; rep.total_sec = wall_sec() - t0; return rep;
        }
    } else {
        /* 3-pt CDS: prove pair [1, v_cut] + Mobius-Bernstein [s_cut, inf) + analytic kernel tail +
         * FULL 4-region 3D cyclic triangle proof on ALL {T >= 1, u >= 1, -1 <= t <= 1/(2u)}! */
        uint32_t mr = c->mr;
        DDI *pHatDeriv = (DDI *)malloc(c->D * sizeof(DDI));
        DDI inv1A; ddi_div(ddi_pt(1.0), ddi_add(ddi_pt(1.0), alphaDdi), &inv1A);
        for (uint32_t k = 1u; k <= c->D; ++k) {
            pHatDeriv[k - 1u] = ddi_mul(pHatDdi[k], ddi_mul(ddi_pt(-(double)k), inv1A));
        }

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

        /* 3a. Rigorous 106-bit DDI MVT Pair compact B&B on [1, v_cut] */
        bool pairCompactOk = true;
        {
            typedef struct { double lo, hi; uint32_t d; } Seg1;
            size_t cap = 4096u, sp = 0u;
            Seg1 *st = (Seg1 *)malloc(cap * sizeof(Seg1));
            for (uint32_t i = 64u; i > 0u; --i) {
                st[sp++] = (Seg1){1.0 + (c->v_cut - 1.0) * (double)(i - 1u) / 64.0,
                                  1.0 + (c->v_cut - 1.0) * (double)i / 64.0, 0u};
            }
            uint64_t boxes = 0u;
            while (sp > 0u) {
                Seg1 cur = st[--sp];
                if (++boxes > 250000u) { pairCompactOk = false; break; }
                Iv vIv = iv_of(cur.lo, cur.hi);
                Iv sIv = iv_mul(iv_pt(c->s0), vIv);
                Iv pv = eval_lag_poly_mvt_ddi(alphaDdi, c->D, pHatDdi, pHatDeriv, sIv);
                Iv fv = iv_mul(pv, iv_exp(iv_neg(iv_scale(sIv, 0.5))));
                Iv psi0 = iv_psi0(vIv, c->two_a, c->b_decay);
                Iv r[16]; eval_shell_iv(mr, c->gamma_decay, vIv, r);
                Iv k0x = iv_pt(0.0), kxx = iv_pt(0.0);
                for (uint32_t i = 0; i < mr; ++i) {
                    k0x = iv_add(k0x, iv_mul(G0[1u + i], r[i]));
                    for (uint32_t j = 0; j < mr; ++j) kxx = iv_add(kxx, iv_mul(diagM[i * mr + j], iv_mul(r[i], r[j])));
                }
                Iv val = iv_add(iv_add(fv, iv_mul(iv_scale(psi0, 2.0), k0x)), iv_mul(iv_mul(psi0, psi0), kxx));
                if (val.hi <= 0.0) continue;
                double mid = 0.5 * (cur.lo + cur.hi);
                if (cur.d >= 40u || !(mid > cur.lo && mid < cur.hi)) { pairCompactOk = false; break; }
                if (sp + 2u > cap) { cap *= 2u; st = (Seg1 *)realloc(st, cap * sizeof(Seg1)); }
                st[sp++] = (Seg1){mid, cur.hi, cur.d + 1u};
                st[sp++] = (Seg1){cur.lo, mid, cur.d + 1u};
            }
            free(st);
        }
        free(pHatDeriv);
        if (!pairCompactOk) { free(pHatDdi); rep.fail_stage = "cds3_pair_compact"; rep.total_sec = wall_sec() - t0; return rep; }

        /* 3b. Pair tail on [v_cut, +inf): 106-bit DDI Shifted-Taylor Mobius-Bernstein + kernel tail */
        bool pairTailOk = false;
        {
            Iv sCutIv = iv_mul(iv_pt(c->s0), iv_pt(c->v_cut));
            bool mob = verify_tail_mobius_bernstein(alphaDdi, c->D, sCutIv.lo, pHatDdi);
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
            pairTailOk = mob && mono && (rhs.hi <= 0.0);
        }
        if (!pairTailOk) { free(pHatDdi); rep.fail_stage = "cds3_pair_tail"; rep.total_sec = wall_sec() - t0; return rep; }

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

        /* 3c. Global Cyclic Triangle Proof on ALL {T >= 1, u >= 1, -1 <= t <= 1/(2u)} */
        bool tri1Ok = false, tri2Ok = false, tri3Ok = false, tri4Ok = false;
        bool use_allscale = (mr == 1u) && (c->b_decay >= 0.5 * (double)c->two_a);
        if (use_allscale) {
            Iv qCoeffs[129];
            qCoeffs[0] = G0s[(mr + 1u) + 1u];
            for (uint32_t l = 1u; l <= c->d_ang; ++l) qCoeffs[l] = Gls[l - 1u][0];
            GegTable table;
            init_geg_table(&table, c->dim, c->d_ang);
            Iv m4B = compute_geg_m4_bound(c->dim, c->d_ang, qCoeffs);
            typedef struct { double lo, hi; uint32_t d; } Seg1;
            bool qNegOk = true;
            double maxQHi = -INFINITY;
            {
                size_t cap = 1024u, sp = 0u;
                Seg1 *st = (Seg1 *)malloc(cap * sizeof(Seg1));
                for (uint32_t i = 0; i < 64u; ++i)
                    st[sp++] = (Seg1){-1.0 + 1.5 * (double)i / 64.0, -1.0 + 1.5 * (double)(i + 1u) / 64.0, 0u};
                uint64_t bq = 0u;
                while (sp > 0u) {
                    Seg1 cur = st[--sp];
                    if (++bq > 50000u) { qNegOk = false; break; }
                    Iv qv; eval_geg_val_deriv_ddi(&table, qCoeffs, m4B, iv_of(cur.lo, cur.hi), &qv, NULL);
                    if (qv.hi < 0.0) { if (qv.hi > maxQHi) maxQHi = qv.hi; continue; }
                    double mid = 0.5 * (cur.lo + cur.hi);
                    Iv mv; eval_geg_val_deriv_ddi(&table, qCoeffs, m4B, iv_pt(mid), &mv, NULL);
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
                uint64_t bm = 0u;
                while (qSignOk && sp > 0u) {
                    Seg1 cur = st[--sp];
                    if (++bm > 50000u) { qSignOk = false; break; }
                    Iv qv, qd; eval_geg_val_deriv_ddi(&table, qCoeffs, m4B, iv_of(cur.lo, cur.hi), &qv, &qd);
                    if (qv.hi < 0.0 || qd.lo > 0.0) continue;
                    double mid = 0.5 * (cur.lo + cur.hi);
                    Iv mv, md; eval_geg_val_deriv_ddi(&table, qCoeffs, m4B, iv_pt(mid), &mv, &md);
                    if ((mv.lo >= 0.0 && md.hi <= 0.0) || cur.d >= 32u) { qSignOk = false; break; }
                    if (sp + 2u > cap) { cap *= 2u; st = (Seg1 *)realloc(st, cap * sizeof(Seg1)); }
                    st[sp++] = (Seg1){mid, cur.hi, cur.d + 1u};
                    st[sp++] = (Seg1){cur.lo, mid, cur.d + 1u};
                }
                free(st);
            }

            bool ok2d = qSignOk;
            if (ok2d) {
                typedef struct { double u0, u1, x0, x1; uint32_t d; } Box2;
                size_t cap = 8192u, sp = 0u;
                Box2 *st = (Box2 *)malloc(cap * sizeof(Box2));
                for (uint32_t iu = 0; iu < 16u; ++iu)
                    for (uint32_t ix = 0; ix < 16u; ++ix)
                        st[sp++] = (Box2){1.0 + (c->u_max - 1.0) * (double)iu / 16.0,
                                          1.0 + (c->u_max - 1.0) * (double)(iu + 1u) / 16.0,
                                          (double)ix / 16.0, (double)(ix + 1u) / 16.0, 0u};
                uint64_t boxes = 0u;
                while (sp > 0u) {
                    Box2 cur = st[--sp];
                    ++boxes;
                    double um = 0.5 * (cur.u0 + cur.u1), xm = 0.5 * (cur.x0 + cur.x1);
                    Dual2 uD = {iv_of(cur.u0, cur.u1), iv_pt(1.0), iv_pt(0.0)};
                    Dual2 xiD = {iv_of(cur.x0, cur.x1), iv_pt(0.0), iv_pt(1.0)};
                    Dual2 tD = d2_add(d2_const(-1.0), d2_mul(xiD, d2_add(d2_const(1.0), d2_div(d2_const(0.5), uD))));
                    tD.v = clip_cyclic_cosine(tD.v, cur.u0);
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
                    if (boxes > 10000000u) { ok2d = false; break; }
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
                        eval_geg_val_deriv_ddi(&table, qCoeffs, m4B, tIv, &q1, NULL);
                        eval_geg_val_deriv_ddi(&table, qCoeffs, m4B, alp, &q2, NULL);
                        eval_geg_val_deriv_ddi(&table, qCoeffs, m4B, bet, &q3, NULL);
                        midV = iv_add(q1, iv_add(iv_mul(w13, q2), iv_mul(w23, q3)));
                    }
                    if (midV.lo > 0.0) { ok2d = false; break; }
                    Iv q1v, q1d, q2v, q2d, q3v, q3d;
                    eval_geg_val_deriv_ddi(&table, qCoeffs, m4B, tD.v, &q1v, &q1d);
                    eval_geg_val_deriv_ddi(&table, qCoeffs, m4B, alpD.v, &q2v, &q2d);
                    eval_geg_val_deriv_ddi(&table, qCoeffs, m4B, betD.v, &q3v, &q3d);
                    /* The 1-D sign proof already bounds q on [-1, 1/2]. */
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
                    if (cur.d >= 44u) { ok2d = false; break; }
                    if (sp + 2u > cap) { cap *= 2u; st = (Box2 *)realloc(st, cap * sizeof(Box2)); }
                    if (wX >= wU) {
                        st[sp++] = (Box2){cur.u0, cur.u1, xm, cur.x1, cur.d + 1u};
                        st[sp++] = (Box2){cur.u0, cur.u1, cur.x0, xm, cur.d + 1u};
                    } else {
                        st[sp++] = (Box2){um, cur.u1, cur.x0, cur.x1, cur.d + 1u};
                        st[sp++] = (Box2){cur.u0, um, cur.x0, cur.x1, cur.d + 1u};
                    }
                }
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

            tri1Ok = ok2d;
            tri2Ok = tailOk;
            tri3Ok = qNegOk && qSignOk;
            tri4Ok = qNegOk && qSignOk && tailOk;
        } else {
            /* Full 4-region 3D+2D+2D+1D cyclic triangle B&B for general multi-shell mr >= 1 */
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
                uint64_t boxes = 0u;
                while (sp > 0u) {
                    Box3 cur = st[--sp];
                    if (++boxes > 1500000u) { ok = false; break; }
                    Iv TIv = iv_of(cur.t0, cur.t1), uIv = iv_of(cur.u0, cur.u1), xiIv = iv_of(cur.x0, cur.x1);
                    Iv inv2u; iv_div(iv_pt(0.5), uIv, &inv2u);
                    Iv tIv = iv_add(iv_pt(-1.0), iv_mul(xiIv, iv_add(iv_pt(1.0), inv2u)));
                    tIv = clip_cyclic_cosine(tIv, cur.u0);
                    Iv u2 = iv_sq(uIv);
                    Iv delta = iv_mul(iv_sub(iv_pt(1.0), xiIv), iv_add(iv_pt(1.0), iv_scale(uIv, 2.0)));
                    if (delta.lo < 0.0) delta.lo = 0.0;
                    Iv w2 = iv_add(u2, delta), wIv = iv_sqrt(w2);
                    Iv alp, bet;
                    iv_div(iv_add(iv_pt(1.0), delta), iv_scale(wIv, 2.0), &alp);
                    if (alp.lo < -1.0) alp.lo = -1.0; if (alp.hi > 1.0) alp.hi = 1.0;
                    iv_div(iv_sub(iv_add(iv_scale(u2, 2.0), delta), iv_pt(1.0)), iv_scale(iv_mul(uIv, wIv), 2.0), &bet);
                    if (bet.lo < -1.0) bet.lo = -1.0; if (bet.hi > 1.0) bet.hi = 1.0;
                    Iv v1 = TIv, v2 = iv_mul(TIv, u2), v3 = iv_mul(TIv, w2), w2u2;
                    iv_div(w2, u2, &w2u2);
                    Iv w13 = iv_exp(iv_sub(iv_scale(iv_log(w2u2), 0.5 * (double)c->two_a), iv_mul(iv_pt(c->b_decay), iv_mul(TIv, delta))));
                    Iv w23 = iv_exp(iv_sub(iv_scale(iv_log(w2), 0.5 * (double)c->two_a), iv_mul(iv_pt(c->b_decay), iv_mul(TIv, iv_sub(w2, iv_pt(1.0))))));
                    Iv r1[16], r2[16], r3[16], P1[129], P2[129], P3[129];
                    eval_shell_iv(mr, c->gamma_decay, v1, r1);
                    eval_shell_iv(mr, c->gamma_decay, v2, r2);
                    eval_shell_iv(mr, c->gamma_decay, v3, r3);
                    eval_geg_iv(c->dim, c->d_ang, tIv, P1);
                    eval_geg_iv(c->dim, c->d_ang, alp, P2);
                    eval_geg_iv(c->dim, c->d_ang, bet, P3);
                    Iv s1 = iv_pt(0.0), s2 = iv_pt(0.0), s3 = iv_pt(0.0);
                    for (uint32_t i = 0; i < mr; ++i) {
                        for (uint32_t j = 0; j < mr; ++j) {
                            Iv a12 = iv_mul(r1[i], r2[j]), a13 = iv_mul(r1[i], r3[j]), a23 = iv_mul(r2[i], r3[j]);
                            Iv g0 = G0s[(1u + i) * (mr + 1u) + (1u + j)];
                            s1 = iv_add(s1, iv_mul(g0, a12));
                            s2 = iv_add(s2, iv_mul(g0, a13));
                            s3 = iv_add(s3, iv_mul(g0, a23));
                            for (uint32_t l = 1u; l <= c->d_ang; ++l) {
                                Iv gl = Gls[l - 1u][i * mr + j];
                                s1 = iv_add(s1, iv_mul(iv_mul(gl, a12), P1[l]));
                                s2 = iv_add(s2, iv_mul(iv_mul(gl, a13), P2[l]));
                                s3 = iv_add(s3, iv_mul(iv_mul(gl, a23), P3[l]));
                            }
                        }
                    }
                    Iv tot = iv_add(s1, iv_add(iv_mul(w13, s2), iv_mul(w23, s3)));
                    if (tot.hi <= 0.0) continue;
                    if (cur.d >= 36u) { ok = false; break; }
                    if (sp + 2u > cap) { cap *= 2u; st = (Box3 *)realloc(st, cap * sizeof(Box3)); }
                    double dT = (cur.t1 - cur.t0) / (c->t_max - 1.0);
                    double dU = (cur.u1 - cur.u0) / (c->u_max - 1.0);
                    double dX = (cur.x1 - cur.x0);
                    if (dX >= dU && dX >= dT) {
                        double xm = 0.5 * (cur.x0 + cur.x1);
                        st[sp++] = (Box3){cur.t0, cur.t1, cur.u0, cur.u1, xm, cur.x1, cur.d + 1u};
                        st[sp++] = (Box3){cur.t0, cur.t1, cur.u0, cur.u1, cur.x0, xm, cur.d + 1u};
                    } else if (dU >= dT) {
                        double um = 0.5 * (cur.u0 + cur.u1);
                        st[sp++] = (Box3){cur.t0, cur.t1, um, cur.u1, cur.x0, cur.x1, cur.d + 1u};
                        st[sp++] = (Box3){cur.t0, cur.t1, cur.u0, um, cur.x0, cur.x1, cur.d + 1u};
                    } else {
                        double tm = 0.5 * (cur.t0 + cur.t1);
                        st[sp++] = (Box3){tm, cur.t1, cur.u0, cur.u1, cur.x0, cur.x1, cur.d + 1u};
                        st[sp++] = (Box3){cur.t0, tm, cur.u0, cur.u1, cur.x0, cur.x1, cur.d + 1u};
                    }
                }
                free(st);
                tri1Ok = ok;
            }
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
                    size_t cap = 4096u, sp = 0u;
                    Box2 *st = (Box2 *)malloc(cap * sizeof(Box2));
                    for (uint32_t i = 0; i < 8u; ++i)
                        for (uint32_t j = 0; j < 12u; ++j)
                            st[sp++] = (Box2){1.0 + (c->t_max - 1.0) * (double)i / 8.0, 1.0 + (c->t_max - 1.0) * (double)(i + 1u) / 8.0,
                                              thLo + (thHi - thLo) * (double)j / 12.0, thLo + (thHi - thLo) * (double)(j + 1u) / 12.0, 0u};
                    uint64_t boxes = 0u;
                    while (sp > 0u) {
                        Box2 cur = st[--sp];
                        if (++boxes > 250000u) { ok = false; break; }
                        Iv rA[16], P[129];
                        eval_shell_iv(mr, c->gamma_decay, iv_of(cur.a0, cur.a1), rA);
                        eval_geg_iv(c->dim, c->d_ang, iv_of(cur.b0, cur.b1), P);
                        Iv s = iv_pt(0.0);
                        for (uint32_t i = 0; i < mr; ++i) s = iv_add(s, iv_mul(G0s[(1u + i) * (mr + 1u) + 1u], rA[i]));
                        for (uint32_t l = 1u; l <= c->d_ang; ++l) {
                            Iv cl = iv_pt(0.0);
                            for (uint32_t i = 0; i < mr; ++i) cl = iv_add(cl, iv_mul(Gls[l - 1u][i * mr + 0u], rA[i]));
                            s = iv_add(s, iv_mul(cl, P[l]));
                        }
                        Iv val = iv_add(s, adds[pass]);
                        if (val.hi <= 0.0) continue;
                        if (cur.d >= 30u) { ok = false; break; }
                        if (sp + 2u > cap) { cap *= 2u; st = (Box2 *)realloc(st, cap * sizeof(Box2)); }
                        if ((cur.a1 - cur.a0) / (c->t_max - 1.0) >= (cur.b1 - cur.b0) / (thHi - thLo)) {
                            double am = 0.5 * (cur.a0 + cur.a1);
                            st[sp++] = (Box2){am, cur.a1, cur.b0, cur.b1, cur.d + 1u};
                            st[sp++] = (Box2){cur.a0, am, cur.b0, cur.b1, cur.d + 1u};
                        } else {
                            double bm = 0.5 * (cur.b0 + cur.b1);
                            st[sp++] = (Box2){cur.a0, cur.a1, bm, cur.b1, cur.d + 1u};
                            st[sp++] = (Box2){cur.a0, cur.a1, cur.b0, bm, cur.d + 1u};
                        }
                    }
                    free(st);
                }
                tri2Ok = ok;
            }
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
                uint64_t boxes = 0u;
                while (sp > 0u) {
                    Box2 cur = st[--sp];
                    if (++boxes > 250000u) { ok3 = false; break; }
                    Iv uIv = iv_of(cur.u0, cur.u1), xiIv = iv_of(cur.x0, cur.x1), inv2u;
                    iv_div(iv_pt(0.5), uIv, &inv2u);
                    Iv tIv = iv_add(iv_pt(-1.0), iv_mul(xiIv, iv_add(iv_pt(1.0), inv2u)));
                    tIv = clip_cyclic_cosine(tIv, cur.u0);
                    Iv u2 = iv_sq(uIv);
                    Iv delta = iv_mul(iv_sub(iv_pt(1.0), xiIv), iv_add(iv_pt(1.0), iv_scale(uIv, 2.0)));
                    if (delta.lo < 0.0) delta.lo = 0.0;
                    Iv w2 = iv_add(u2, delta), wIv = iv_sqrt(w2), alp, bet, w2u2;
                    iv_div(iv_add(iv_pt(1.0), delta), iv_scale(wIv, 2.0), &alp);
                    if (alp.lo < -1.0) alp.lo = -1.0; if (alp.hi > 1.0) alp.hi = 1.0;
                    iv_div(iv_sub(iv_add(iv_scale(u2, 2.0), delta), iv_pt(1.0)), iv_scale(iv_mul(uIv, wIv), 2.0), &bet);
                    if (bet.lo < -1.0) bet.lo = -1.0; if (bet.hi > 1.0) bet.hi = 1.0;
                    Iv P1[129], P2[129], P3[129];
                    eval_geg_iv(c->dim, c->d_ang, tIv, P1);
                    eval_geg_iv(c->dim, c->d_ang, alp, P2);
                    eval_geg_iv(c->dim, c->d_ang, bet, P3);
                    Iv f1 = G0s[(mr + 1u) + 1u], f2 = f1, f3 = f1;
                    for (uint32_t l = 1u; l <= c->d_ang; ++l) {
                        Iv gl0 = Gls[l - 1u][0];
                        f1 = iv_add(f1, iv_mul(gl0, P1[l]));
                        f2 = iv_add(f2, iv_mul(gl0, P2[l]));
                        f3 = iv_add(f3, iv_mul(gl0, P3[l]));
                    }
                    f1 = iv_add(f1, epsT); f2 = iv_add(f2, epsT); f3 = iv_add(f3, epsT);
                    iv_div(w2, u2, &w2u2);
                    Iv f3p = iv_of(0.0, f3.hi > 0.0 ? f3.hi : 0.0);
                    Iv w2PowExp = iv_exp(iv_sub(iv_scale(iv_log(w2), 0.5 * (double)c->two_a),
                                                iv_mul(iv_pt(c->b_decay * c->t_max), iv_sub(u2, iv_pt(1.0)))));
                    Iv w2u2Pow = iv_exp(iv_scale(iv_log(w2u2), 0.5 * (double)c->two_a));
                    Iv B = iv_add(iv_mul(w2u2Pow, f2), iv_mul(w2PowExp, f3p));
                    Iv Bp = iv_of(0.0, B.hi > 0.0 ? B.hi : 0.0);
                    Iv expD = iv_exp(iv_mul(iv_pt(-c->b_decay * c->t_max), delta));
                    Iv val = iv_add(f1, iv_mul(expD, Bp));
                    if (val.hi <= 0.0) continue;
                    if (cur.d >= 32u) { ok3 = false; break; }
                    if (sp + 2u > cap) { cap *= 2u; st = (Box2 *)realloc(st, cap * sizeof(Box2)); }
                    if ((cur.u1 - cur.u0) / (uSplitT - 1.0) >= (cur.x1 - cur.x0)) {
                        double um = 0.5 * (cur.u0 + cur.u1);
                        st[sp++] = (Box2){um, cur.u1, cur.x0, cur.x1, cur.d + 1u};
                        st[sp++] = (Box2){cur.u0, um, cur.x0, cur.x1, cur.d + 1u};
                    } else {
                        double xm = 0.5 * (cur.x0 + cur.x1);
                        st[sp++] = (Box2){cur.u0, cur.u1, xm, cur.x1, cur.d + 1u};
                        st[sp++] = (Box2){cur.u0, cur.u1, cur.x0, xm, cur.d + 1u};
                    }
                }
                free(st);
                tri3Ok = ok3;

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
                uint64_t b4 = 0u;
                while (ok4 && sp4 > 0u) {
                    Seg1 cur = s4[--sp4];
                    if (++b4 > 50000u) { ok4 = false; break; }
                    Iv P[129]; eval_geg_iv(c->dim, c->d_ang, iv_of(cur.lo, cur.hi), P);
                    Iv s = G0s[(mr + 1u) + 1u];
                    for (uint32_t l = 1u; l <= c->d_ang; ++l) s = iv_add(s, iv_mul(Gls[l - 1u][0], P[l]));
                    Iv val = iv_add(s, add4);
                    if (val.hi <= 0.0) continue;
                    if (cur.d >= 28u) { ok4 = false; break; }
                    if (sp4 + 2u > cap4) { cap4 *= 2u; s4 = (Seg1 *)realloc(s4, cap4 * sizeof(Seg1)); }
                    double mid = 0.5 * (cur.lo + cur.hi);
                    s4[sp4++] = (Seg1){mid, cur.hi, cur.d + 1u};
                    s4[sp4++] = (Seg1){cur.lo, mid, cur.d + 1u};
                }
                free(s4);
                tri4Ok = ok4;
            }
        }
        bool triOk = tri1Ok && tri2Ok && tri3Ok && tri4Ok;
        rep.tail_ok = pairCompactOk && pairTailOk && triOk;
        if (!triOk) {
            free(pHatDdi);
            if (!tri1Ok) rep.fail_stage = "cds3_tri_region1";
            else if (!tri2Ok) rep.fail_stage = "cds3_tri_region2";
            else if (!tri3Ok) rep.fail_stage = "cds3_tri_region3";
            else rep.fail_stage = "cds3_tri_region4";
            rep.total_sec = wall_sec() - t0;
            return rep;
        }
        numIv = iv_add(pHat0, G0[0]);
    }
    free(pHatDdi);

    /* 4. Strict outward-rounded stealth radius bound R_UB = ((s0/(2*pi))^(d/2) * num / p0)^(1/d) */
    Iv pi = iv_pi(), r0sq, ratio, radIv;
    if (!iv_div(iv_pt(c->s0), iv_scale(pi, 2.0), &r0sq) || !iv_div(numIv, p0, &ratio)) {
        rep.fail_stage = "radius_div"; rep.total_sec = wall_sec() - t0; return rep;
    }
    Iv powR0 = iv_pow_int(r0sq, c->dim / 2u);
    if (c->dim & 1u) powR0 = iv_mul(powR0, iv_sqrt(r0sq));
    Iv rdIv = iv_mul(powR0, ratio);
    if (!iv_nth_root(rdIv, c->dim, &radIv)) {
        rep.fail_stage = "nth_root"; rep.total_sec = wall_sec() - t0; return rep;
    }
    rep.derived_R_hi = radIv.hi;
    rep.derived_delta_hi = ldexp(rdIv.hi, -(int)c->dim);
    if (rep.derived_delta_hi <= 0x1p-1022)
        rep.derived_delta_hi = nextafter(rep.derived_delta_hi, INFINITY);
    rep.bound_ok = rep.derived_R_hi > 0.0 && rep.derived_R_hi <= c->claimed_R_hi &&
                   isfinite(rep.derived_delta_hi) && rep.derived_delta_hi > 0.0 &&
                   rep.derived_delta_hi <= c->claimed_center_hi;
    if (!rep.bound_ok) { rep.fail_stage = "claimed_bound_check"; rep.total_sec = wall_sec() - t0; return rep; }

    rep.pass = rep.psd_ok && rep.tail_ok && rep.bound_ok;
    rep.total_sec = wall_sec() - t0;
    return rep;
}

/* ============================================================================
 * 5b. Unconditional Matérn-II + Turán Verifier (`lp_2pt_matern2` / `_qd`)
 *     Scope: `all_stationary_l2_point_processes` (ZERO bispectrum assumption).
 *     - `lp_2pt_matern2`: exact BigInt fraction-free Bareiss L*D*L^T on Q0, Q1
 *     - `lp_2pt_matern2_qd`: 212-bit Knuth/Dekker QDI equilibrated Cholesky
 *     - Full Laguerre-Fourier reconstruction, global Fourier nonpositivity on
 *       [s0, +inf), real-space adaptive MVT lower bound f(r) >= m_k on
 *       [t_{k-1}, t_k], Turán convexity sum, and strict R_UB <= claimed_R_hi
 *       (ZERO relative tolerance slack!) all verified in exact 212-bit QDI!
 * ============================================================================ */
typedef struct {
    char method[64];
    char scope[128];
    char sp_source[64];
    char sp_cert_file[256];
    bool is_qd;
    uint32_t dim, D, m0, step_count;
    double s0, s_tail, delta_sp_hi;
    QD lambda_qd;
    double claimed_R_hi;
    double *step_r;
    double *q0_hi, *q0_lo, *q1_hi, *q1_lo; /* for exact BigInt Bareiss on dd106 */
    QD *Q0, *Q1;                           /* lossless 4-limb promotion for unified QDI proof */
} StealthMatern2Cert;

static void free_matern2_cert(StealthMatern2Cert *c) {
    free(c->step_r);
    free(c->q0_hi); free(c->q0_lo); free(c->q1_hi); free(c->q1_lo);
    free(c->Q0); free(c->Q1);
    memset(c, 0, sizeof(*c));
}

static bool load_matern2_cert(const char *buf, StealthMatern2Cert *c) {
    memset(c, 0, sizeof(*c));
    if (!parse_str_key(buf, "method", c->method, sizeof(c->method))) return false;
    if (!parse_str_key(buf, "scope", c->scope, sizeof(c->scope))) return false;
    if (strcmp(c->scope, "all_stationary_l2_point_processes") != 0) return false;
    if (strcmp(c->method, "lp_2pt_matern2") == 0) c->is_qd = false;
    else if (strcmp(c->method, "lp_2pt_matern2_qd") == 0) c->is_qd = true;
    else return false;
    parse_str_key(buf, "sp_source", c->sp_source, sizeof(c->sp_source));
    parse_str_key(buf, "sp_cert_file", c->sp_cert_file, sizeof(c->sp_cert_file));
    bool ok = parse_u32_key(buf, "dim", &c->dim) &&
              parse_u32_key(buf, "radial_deg", &c->D) &&
              parse_hex_key(buf, "delta_sp_hi_hex", &c->delta_sp_hi) &&
              parse_hex_key(buf, "s0_hex", &c->s0) &&
              parse_hex_key(buf, "s_tail_hex", &c->s_tail) &&
              parse_radius_bound(buf, true, &c->claimed_R_hi) &&
              parse_u32_key(buf, "step_count", &c->step_count);
    if (!ok || c->dim < 1u || c->dim > 128u || c->D < 3u || (c->D & 1u) == 0u ||
        !(c->s0 > 0.0) || !(c->s_tail >= c->s0) || c->step_count > 4096u) return false;
    c->lambda_qd = qd_zero();
    if (!c->is_qd) {
        if (!parse_hex_key(buf, "lambda_hex", &c->lambda_qd.c[0])) return false;
    } else {
        if (!parse_hex_key(buf, "lambda_c0_hex", &c->lambda_qd.c[0]) ||
            !parse_hex_key(buf, "lambda_c1_hex", &c->lambda_qd.c[1])) return false;
    }
    if (c->step_count > 0u) {
        const char *ps = find_key(buf, "step_r_hex");
        c->step_r = (double *)malloc((size_t)c->step_count * sizeof(double));
        if (!ps || !c->step_r || !parse_hex_array(ps, c->step_r, c->step_count)) {
            free_matern2_cert(c); return false;
        }
    }
    c->m0 = (c->D + 1u) / 2u;
    size_t nn = (size_t)c->m0 * c->m0;
    c->Q0 = (QD *)calloc(nn, sizeof(QD));
    c->Q1 = (QD *)calloc(nn, sizeof(QD));
    if (!c->Q0 || !c->Q1) { free_matern2_cert(c); return false; }
    if (!c->is_qd) {
        DdMat mQ0, mQ1;
        if (!parse_named_dd_mat(buf, "Q0", &mQ0) || !parse_named_dd_mat(buf, "Q1", &mQ1) ||
            mQ0.order != c->m0 || mQ1.order != c->m0) {
            free_mat(&mQ0); free_mat(&mQ1); free_matern2_cert(c); return false;
        }
        c->q0_hi = mQ0.hi; c->q0_lo = mQ0.lo;
        c->q1_hi = mQ1.hi; c->q1_lo = mQ1.lo;
        for (size_t i = 0; i < nn; ++i) {
            c->Q0[i].c[0] = mQ0.hi[i]; c->Q0[i].c[1] = mQ0.lo[i];
            c->Q1[i].c[0] = mQ1.hi[i]; c->Q1[i].c[1] = mQ1.lo[i];
        }
    } else {
        uint32_t o0 = 0u, o1 = 0u;
        if (!parse_u32_key(buf, "Q0_order", &o0) || !parse_u32_key(buf, "Q1_order", &o1) ||
            o0 != c->m0 || o1 != c->m0) {
            free_matern2_cert(c); return false;
        }
        double *tmp = (double *)malloc(nn * sizeof(double));
        const char *k0[4] = {"Q0_c0_hex", "Q0_c1_hex", "Q0_c2_hex", "Q0_c3_hex"};
        const char *k1[4] = {"Q1_c0_hex", "Q1_c1_hex", "Q1_c2_hex", "Q1_c3_hex"};
        for (int l = 0; l < 4; ++l) {
            const char *p0 = find_key(buf, k0[l]);
            const char *p1 = find_key(buf, k1[l]);
            if (!p0 || !parse_hex_array(p0, tmp, nn)) { free(tmp); free_matern2_cert(c); return false; }
            for (size_t i = 0; i < nn; ++i) c->Q0[i].c[l] = tmp[i];
            if (!p1 || !parse_hex_array(p1, tmp, nn)) { free(tmp); free_matern2_cert(c); return false; }
            for (size_t i = 0; i < nn; ++i) c->Q1[i].c[l] = tmp[i];
        }
        free(tmp);
    }
    return true;
}

static void mul_s_lag_qdi(QDI alpha, const QDI *c, size_t n, QDI *out) {
    for (size_t k = 0; k <= n; ++k) out[k] = qdi_pt(0.0);
    for (size_t k = 0; k < n; ++k) {
        if (c[k].mid.c[0] == 0.0 && c[k].mid.c[1] == 0.0 && c[k].rad == 0.0) continue;
        QDI cMid = qdi_add(qdi_pt((double)(2u * k + 1u)), alpha);
        QDI cHi = qdi_add(qdi_pt((double)(k + 1u)), alpha);
        out[k] = qdi_add(out[k], qdi_mul(c[k], cMid));
        out[k + 1u] = qdi_sub(out[k + 1u], qdi_mul(c[k], cHi));
        if (k > 0u) out[k - 1u] = qdi_sub(out[k - 1u], qdi_mul(c[k], qdi_pt((double)k)));
    }
}

static QDI eval_lag_qdi(QDI alpha, const QDI *c, size_t n, QDI s) {
    if (n == 0u) return qdi_pt(0.0);
    QDI l0 = qdi_pt(1.0), sum = c[0];
    if (n == 1u) return sum;
    QDI q;
    if (!qdi_div(s, qdi_add(alpha, qdi_pt(1.0)), &q)) { QDI bad = {qd_zero(), INFINITY}; return bad; }
    QDI l1 = qdi_sub(qdi_pt(1.0), q);
    sum = qdi_add(sum, qdi_mul(c[1], l1));
    for (size_t k = 1u; k + 1u < n; ++k) {
        QDI c1 = qdi_sub(qdi_add(qdi_pt((double)(2u * k + 1u)), alpha), s);
        QDI den = qdi_add(qdi_pt((double)(k + 1u)), alpha);
        QDI l2;
        if (!qdi_div(qdi_sub(qdi_mul(c1, l1), qdi_mul(qdi_pt((double)k), l0)), den, &l2)) {
            QDI bad = {qd_zero(), INFINITY}; return bad;
        }
        sum = qdi_add(sum, qdi_mul(c[k + 1u], l2));
        l0 = l1; l1 = l2;
    }
    return sum;
}

static bool verify_tail_shift_neg_qdi(QDI alpha, uint32_t D, double sCut, const QDI *pHat) {
    size_t len = (size_t)D + 1u;
    QDI scQ = qdi_pt(sCut), inv1A;
    if (!qdi_div(qdi_pt(1.0), qdi_add(qdi_pt(1.0), alpha), &inv1A)) return false;
    const double mults[7] = {1.0, 2.0, 0.5, 4.0, 0.25, 8.0, 16.0};
    QDI *l0 = (QDI *)malloc(len * sizeof(QDI));
    QDI *l1 = (QDI *)malloc(len * sizeof(QDI));
    QDI *l2 = (QDI *)malloc(len * sizeof(QDI));
    QDI *ash = (QDI *)malloc(len * sizeof(QDI));
    bool ok = false;
    for (int mi = 0; mi < 7 && !ok; ++mi) {
        double L = (sCut * mults[mi] > 1.0) ? (sCut * mults[mi]) : 1.0;
        QDI LQ = qdi_pt(L);
        for (size_t j = 0; j < len; ++j) { l0[j] = l1[j] = ash[j] = qdi_pt(0.0); }
        l0[0] = qdi_pt(1.0);
        ash[0] = pHat[0];
        l1[0] = qdi_sub(qdi_pt(1.0), qdi_mul(scQ, inv1A));
        l1[1] = qdi_neg(qdi_mul(LQ, inv1A));
        ash[0] = qdi_add(ash[0], qdi_mul(pHat[1], l1[0]));
        ash[1] = qdi_add(ash[1], qdi_mul(pHat[1], l1[1]));
        for (uint32_t k = 1u; k < D; ++k) {
            QDI dk = qdi_pt((double)k);
            QDI c0 = qdi_sub(qdi_add(qdi_pt((double)(2u * k + 1u)), alpha), scQ);
            QDI invDen;
            qdi_div(qdi_pt(1.0), qdi_add(qdi_pt((double)(k + 1u)), alpha), &invDen);
            for (uint32_t j = 0u; j <= k + 1u; ++j) l2[j] = qdi_pt(0.0);
            for (uint32_t j = 0u; j <= k; ++j) {
                QDI v = qdi_mul(c0, l1[j]);
                if (j < k) v = qdi_sub(v, qdi_mul(dk, l0[j]));
                l2[j] = qdi_add(l2[j], qdi_mul(v, invDen));
                l2[j + 1u] = qdi_sub(l2[j + 1u], qdi_mul(qdi_mul(LQ, l1[j]), invDen));
            }
            for (uint32_t j = 0u; j <= k + 1u; ++j) ash[j] = qdi_add(ash[j], qdi_mul(pHat[k + 1u], l2[j]));
            QDI *tmp = l0; l0 = l1; l1 = l2; l2 = tmp;
        }
        bool allNeg = true;
        for (uint32_t j = 0u; j <= D; ++j) {
            if (!qdi_finite(ash[j]) || !(qdi_hi_d(ash[j]) <= 0.0)) { allNeg = false; break; }
        }
        if (allNeg) ok = true;
    }
    free(l0); free(l1); free(l2); free(ash);
    return ok;
}

static bool verify_tail_lag_ratio_qdi(QDI alpha, uint32_t D, double sTail, const QDI *pHat) {
    if ((D & 1u) == 0u) return false;
    double pDLo = qdi_lo_d(pHat[D]);
    if (!(pDLo > 0.0)) return false;
    double *invRho = (double *)malloc(D * sizeof(double));
    QDI sT = qdi_pt(sTail), one = qdi_pt(1.0), rho;
    if (!qdi_div(qdi_sub(sT, qdi_add(one, alpha)), qdi_add(one, alpha), &rho)) { free(invRho); return false; }
    double rLo = qdi_lo_d(rho);
    if (!(rLo > 1.0)) { free(invRho); return false; }
    invRho[0] = out_up(1.0 / rLo);
    for (uint32_t k = 1u; k < D; ++k) {
        QDI num1 = qdi_sub(sT, qdi_add(qdi_pt((double)(2u * k + 1u)), alpha));
        QDI kr, den = qdi_add(qdi_pt((double)(k + 1u)), alpha);
        if (!qdi_div(qdi_pt((double)k), qdi_pt(rLo), &kr) || !qdi_div(qdi_sub(num1, kr), den, &rho)) {
            free(invRho); return false;
        }
        rLo = qdi_lo_d(rho);
        if (!(rLo > 1.0)) { free(invRho); return false; }
        invRho[k] = out_up(1.0 / rLo);
    }
    double prod = 1.0, sum = 0.0;
    for (uint32_t rev = 0u; rev < D; ++rev) {
        uint32_t k = D - 1u - rev;
        prod = mul_hi(prod, invRho[k]);
        double sHi = ((k & 1u) == 0u) ? qdi_hi_d(pHat[k]) : (-qdi_lo_d(pHat[k]));
        if (sHi > 0.0) sum = add_hi(sum, mul_hi(sHi, prod));
    }
    free(invRho);
    return sum < pDLo;
}

static bool verify_tail_compact_qdi(QDI alpha, uint32_t D, double s0, double sTail, const QDI *pHat) {
    if (sTail <= s0) return true;
    QDI a1 = qdi_add(alpha, qdi_pt(1.0)), a2 = qdi_add(alpha, qdi_pt(2.0));
    QDI i1, i2;
    if (!qdi_div(qdi_pt(1.0), a1, &i1) || !qdi_div(qdi_pt(1.0), a2, &i2)) return false;
    QDI *d1 = (QDI *)malloc(D * sizeof(QDI));
    QDI *d2 = (QDI *)malloc(D * sizeof(QDI));
    for (uint32_t k = 1u; k <= D; ++k) d1[k - 1u] = qdi_mul(pHat[k], qdi_mul(qdi_pt(-(double)k), i1));
    for (uint32_t k = 1u; k < D; ++k) d2[k - 1u] = qdi_mul(d1[k], qdi_mul(qdi_pt(-(double)k), i2));
    typedef struct { double a, b; uint32_t dep; } Seg;
    size_t cap = 4096u, sp = 0u;
    Seg *stk = (Seg *)malloc(cap * sizeof(Seg));
    const uint32_t nInit = 256u;
    for (uint32_t i = nInit; i > 0u; --i) {
        double u0 = (double)(i - 1u) / (double)nInit;
        double u1 = (double)i / (double)nInit;
        double a = (i == 1u) ? s0 : (s0 + (sTail - s0) * u0 * u0);
        double b = (i == nInit) ? sTail : (s0 + (sTail - s0) * u1 * u1);
        stk[sp++] = (Seg){a, b, 0u};
    }
    bool ok = true;
    uint64_t nodes = 0u;
    while (sp > 0u) {
        Seg cur = stk[--sp];
        if (++nodes > 120000u) { ok = false; break; }
        double mid = 0.5 * (cur.a + cur.b);
        QDI pMid = eval_lag_qdi(alpha, pHat, (size_t)D + 1u, qdi_pt(mid));
        if (qdi_lo_d(pMid) > 0.0) { ok = false; break; }
        double h = out_up((mid - cur.a > cur.b - mid) ? (mid - cur.a) : (cur.b - mid));
        QDI sIv; sIv.mid = qd_from_d(mid); sIv.rad = h;
        QDI dm = eval_lag_qdi(a1, d1, D, qdi_pt(mid));
        QDI d2Iv = eval_lag_qdi(a2, d2, D - 1u, sIv);
        double d2Hi = qdi_hi_d(d2Iv);
        if (d2Hi < 0.0) {
            double cNeg = -d2Hi;
            if (qdi_hi_d(eval_lag_qdi(a1, d1, D, qdi_pt(cur.a))) <= 0.0 &&
                qdi_hi_d(eval_lag_qdi(alpha, pHat, (size_t)D + 1u, qdi_pt(cur.a))) <= 0.0) continue;
            if (qdi_lo_d(eval_lag_qdi(a1, d1, D, qdi_pt(cur.b))) >= 0.0 &&
                qdi_hi_d(eval_lag_qdi(alpha, pHat, (size_t)D + 1u, qdi_pt(cur.b))) <= 0.0) continue;
            QDI pk;
            if (qdi_div(qdi_mul(dm, dm), qdi_pt(mul_lo(2.0, cNeg)), &pk) &&
                qdi_hi_d(qdi_add(pMid, pk)) <= 0.0) continue;
        }
        double d2Pos = (d2Hi > 0.0) ? d2Hi : 0.0;
        double add2 = add_hi(mul_hi(qdi_maxabs_hi(dm), h), mul_hi(0.5, mul_hi(d2Pos, mul_hi(h, h))));
        QDI encl = pMid; encl.rad = add_hi(encl.rad, add2);
        if (qdi_hi_d(encl) <= 0.0) continue;
        if (cur.dep >= 44u || mid <= cur.a || mid >= cur.b) { ok = false; break; }
        if (sp + 2u > cap) { cap *= 2u; stk = (Seg *)realloc(stk, cap * sizeof(Seg)); }
        stk[sp++] = (Seg){mid, cur.b, cur.dep + 1u};
        stk[sp++] = (Seg){cur.a, mid, cur.dep + 1u};
    }
    free(stk); free(d1); free(d2);
    return ok;
}

static QDI eval_horner_qdi(const QDI *c, uint32_t deg, QDI u) {
    QDI acc = c[deg];
    for (uint32_t j = deg; j > 0u; --j) {
        acc = qdi_add(qdi_mul(acc, u), c[j - 1u]);
    }
    return acc;
}

/* Exact point-centered shifted Taylor-Horner tile certification of pHat(s) <= 0 on [A, B].
 * Returns +1 if certified <= 0, -1 if counterexample / uncertifiable at floor, 0 to bisect outer tile. */
static int verify_tail_tile_qdi(QDI alpha, uint32_t D, const QDI *pHat, const QDI *invDen,
                                double A, double B,
                                QDI *l0, QDI *l1, QDI *l2, QDI *b, QDI *b1, QDI *b2) {
    double m = 0.5 * (A + B);
    double diffA = m - A, diffB = B - m;
    double H = out_up(diffA > diffB ? diffA : diffB);
    if (!(H > 0.0)) return 1;
    QDI mQ = qdi_pt(m), HQ = qdi_pt(H);
    size_t len = (size_t)D + 1u;
    for (size_t j = 0u; j < len; ++j) {
        l0[j] = qdi_pt(0.0);
        l1[j] = qdi_pt(0.0);
        b[j] = qdi_pt(0.0);
    }
    l0[0] = qdi_pt(1.0);
    b[0] = pHat[0];
    if (D >= 1u) {
        l1[0] = qdi_sub(qdi_pt(1.0), qdi_mul(mQ, invDen[0]));
        l1[1] = qdi_sub(qdi_pt(0.0), qdi_mul(HQ, invDen[0]));
        b[0] = qdi_add(b[0], qdi_mul(pHat[1], l1[0]));
        b[1] = qdi_add(b[1], qdi_mul(pHat[1], l1[1]));
    }
    for (uint32_t k = 1u; k < D; ++k) {
        QDI dk = qdi_pt((double)k);
        QDI c0 = qdi_sub(qdi_add(qdi_pt((double)(2u * k + 1u)), alpha), mQ);
        QDI idK = invDen[k];
        for (uint32_t j = 0u; j <= k + 1u; ++j) l2[j] = qdi_pt(0.0);
        for (uint32_t j = 0u; j <= k; ++j) {
            QDI v = qdi_mul(c0, l1[j]);
            if (j < k) v = qdi_sub(v, qdi_mul(dk, l0[j]));
            l2[j] = qdi_add(l2[j], qdi_mul(v, idK));
            l2[j + 1u] = qdi_sub(l2[j + 1u], qdi_mul(qdi_mul(HQ, l1[j]), idK));
        }
        QDI pk1 = pHat[k + 1u];
        for (uint32_t j = 0u; j <= k + 1u; ++j) b[j] = qdi_add(b[j], qdi_mul(pk1, l2[j]));
        for (uint32_t j = 0u; j <= k + 1u; ++j) { l0[j] = l1[j]; l1[j] = l2[j]; }
    }
    if (!qdi_finite(b[0])) return 0;
    if (qdi_lo_d(b[0]) > 0.0) return -1;
    double tailAbs = 0.0;
    for (uint32_t j = 1u; j <= D; ++j) {
        if (!qdi_finite(b[j])) return 0;
        tailAbs = add_hi(tailAbs, qdi_maxabs_hi(b[j]));
    }
    if (add_hi(qdi_hi_d(b[0]), tailAbs) <= 0.0) return 1;
    double b0Abs = qdi_maxabs_hi(b[0]);
    double b0Scale = (b0Abs > 1.0) ? b0Abs : 1.0;
    if (tailAbs > 1e16 * b0Scale && (B - A) > 1e-4) return 0;

    for (uint32_t j = 0u; j < D; ++j) b1[j] = qdi_mul(b[j + 1u], qdi_pt((double)(j + 1u)));
    for (uint32_t j = 0u; j + 1u < D; ++j) b2[j] = qdi_mul(b1[j + 1u], qdi_pt((double)(j + 1u)));

    typedef struct { double a, b; uint32_t dep; } USeg;
    size_t cap = 128u, sp = 0u;
    USeg *ustk = (USeg *)malloc(cap * sizeof(USeg));
    ustk[sp++] = (USeg){-1.0, 1.0, 0u};
    uint32_t localNodes = 0u;
    int rc = 1;
    while (sp > 0u) {
        USeg cur = ustk[--sp];
        if (++localNodes > 400u) { rc = 0; break; }
        double uM = 0.5 * (cur.a + cur.b);
        QDI pM = eval_horner_qdi(b, D, qdi_pt(uM));
        if (qdi_lo_d(pM) > 0.0) { rc = -1; break; }
        double uDA = uM - cur.a, uDB = cur.b - uM;
        double uH = out_up(uDA > uDB ? uDA : uDB);
        QDI dM = (D >= 1u) ? eval_horner_qdi(b1, D - 1u, qdi_pt(uM)) : qdi_pt(0.0);
        QDI uIv; uIv.mid = qd_from_d(uM); uIv.rad = uH;
        QDI d2Iv = (D >= 2u) ? eval_horner_qdi(b2, D - 2u, uIv) : qdi_pt(0.0);
        double d2Hi = qdi_hi_d(d2Iv);
        if (d2Hi < 0.0) {
            if (qdi_hi_d(eval_horner_qdi(b1, D - 1u, qdi_pt(cur.a))) <= 0.0 &&
                qdi_hi_d(eval_horner_qdi(b, D, qdi_pt(cur.a))) <= 0.0) continue;
            if (qdi_lo_d(eval_horner_qdi(b1, D - 1u, qdi_pt(cur.b))) >= 0.0 &&
                qdi_hi_d(eval_horner_qdi(b, D, qdi_pt(cur.b))) <= 0.0) continue;
            QDI pk;
            if (qdi_div(qdi_mul(dM, dM), qdi_pt(mul_lo(2.0, -d2Hi)), &pk) &&
                qdi_hi_d(qdi_add(pM, pk)) <= 0.0) continue;
        }
        double d2Pos = (d2Hi > 0.0) ? d2Hi : 0.0;
        double add2 = add_hi(mul_hi(qdi_maxabs_hi(dM), uH), mul_hi(0.5, mul_hi(d2Pos, mul_hi(uH, uH))));
        if (add_hi(qdi_hi_d(pM), add2) <= 0.0) continue;
        if (cur.dep >= 48u || uM <= cur.a || uM >= cur.b) { rc = -1; break; }
        if (sp + 2u > cap) { cap *= 2u; ustk = (USeg *)realloc(ustk, cap * sizeof(USeg)); }
        ustk[sp++] = (USeg){uM, cur.b, cur.dep + 1u};
        ustk[sp++] = (USeg){cur.a, uM, cur.dep + 1u};
    }
    free(ustk);
    return rc;
}

static bool verify_tail_compact_tiles_qdi(QDI alpha, uint32_t D, double s0, double sTail, const QDI *pHat) {
    if (sTail <= s0) return true;
    size_t len = (size_t)D + 1u;
    QDI *invDen = (QDI *)malloc(D * sizeof(QDI));
    for (uint32_t k = 0u; k < D; ++k) {
        if (!qdi_div(qdi_pt(1.0), qdi_add(qdi_pt((double)(k + 1u)), alpha), &invDen[k])) {
            free(invDen);
            return false;
        }
    }
    QDI *l0 = (QDI *)malloc(len * sizeof(QDI));
    QDI *l1 = (QDI *)malloc(len * sizeof(QDI));
    QDI *l2 = (QDI *)malloc(len * sizeof(QDI));
    QDI *b  = (QDI *)malloc(len * sizeof(QDI));
    QDI *b1 = (QDI *)malloc(len * sizeof(QDI));
    QDI *b2 = (QDI *)malloc(len * sizeof(QDI));

    typedef struct { double a, b; } Tile;
    size_t cap = 1024u, sp = 0u;
    Tile *tiles = (Tile *)malloc(cap * sizeof(Tile));
    double cur = s0;
    size_t nEd = 0u, edCap = 1024u;
    double *edges = (double *)malloc(edCap * sizeof(double));
    edges[nEd++] = s0;
    while (cur < sTail) {
        double step = (cur < s0 + 48.0) ? 1.0 : ((cur < s0 + 180.0) ? 2.0 : 4.0);
        cur = (cur + step < sTail) ? (cur + step) : sTail;
        if (nEd >= edCap) { edCap *= 2u; edges = (double *)realloc(edges, edCap * sizeof(double)); }
        edges[nEd++] = cur;
    }
    for (size_t i = nEd - 1u; i > 0u; --i) {
        if (sp >= cap) { cap *= 2u; tiles = (Tile *)realloc(tiles, cap * sizeof(Tile)); }
        tiles[sp++] = (Tile){edges[i - 1u], edges[i]};
    }
    free(edges);

    bool ok = true;
    uint32_t tileCount = 0u;
    while (sp > 0u) {
        Tile t = tiles[--sp];
        if (++tileCount > 8000u) { ok = false; break; }
        int rc = verify_tail_tile_qdi(alpha, D, pHat, invDen, t.a, t.b, l0, l1, l2, b, b1, b2);
        if (rc == 1) continue;
        if (rc == -1) { ok = false; break; }
        double mid = 0.5 * (t.a + t.b);
        if (mid <= t.a || mid >= t.b || (t.b - t.a) <= 1e-12) { ok = false; break; }
        if (sp + 2u > cap) { cap *= 2u; tiles = (Tile *)realloc(tiles, cap * sizeof(Tile)); }
        tiles[sp++] = (Tile){mid, t.b};
        tiles[sp++] = (Tile){t.a, mid};
    }
    free(tiles); free(l0); free(l1); free(l2); free(b); free(b1); free(b2); free(invDen);
    return ok;
}

static QDI eval_poly_quad_qdi(QDI alpha, uint32_t m0, const QD *Q0, const QD *Q1, QDI s, QDI *v) {
    v[0] = qdi_pt(1.0);
    if (m0 > 1u) {
        QDI q;
        qdi_div(s, qdi_add(alpha, qdi_pt(1.0)), &q);
        v[1] = qdi_sub(qdi_pt(1.0), q);
        for (uint32_t k = 1u; k + 1u < m0; ++k) {
            QDI c1 = qdi_sub(qdi_add(qdi_pt((double)(2u * k + 1u)), alpha), s);
            QDI den = qdi_add(qdi_pt((double)(k + 1u)), alpha);
            qdi_div(qdi_sub(qdi_mul(c1, v[k]), qdi_mul(qdi_pt((double)k), v[k - 1u])), den, &v[k + 1u]);
        }
    }
    QDI q0v = qdi_pt(0.0), q1v = qdi_pt(0.0);
    for (uint32_t i = 0u; i < m0; ++i) {
        QDI r0 = qdi_pt(0.0), r1 = qdi_pt(0.0);
        size_t off = (size_t)i * m0;
        for (uint32_t j = 0u; j < m0; ++j) {
            r0 = qdi_add(r0, qdi_mul(qdi_from_qd(Q0[off + j]), v[j]));
            r1 = qdi_add(r1, qdi_mul(qdi_from_qd(Q1[off + j]), v[j]));
        }
        q0v = qdi_add(q0v, qdi_mul(v[i], r0));
        q1v = qdi_add(q1v, qdi_mul(v[i], r1));
    }
    return qdi_add(q0v, qdi_mul(s, q1v));
}

static QDI eval_poly_dquad_qdi(QDI alpha, uint32_t m0, const QD *Q0, const QD *Q1, QDI sIv, QDI *v, QDI *vp) {
    v[0] = qdi_pt(1.0); vp[0] = qdi_pt(0.0);
    if (m0 > 1u) {
        QDI a1 = qdi_add(alpha, qdi_pt(1.0)), q, ia;
        qdi_div(sIv, a1, &q); qdi_div(qdi_pt(-1.0), a1, &ia);
        v[1] = qdi_sub(qdi_pt(1.0), q); vp[1] = ia;
        for (uint32_t k = 1u; k + 1u < m0; ++k) {
            QDI c1 = qdi_sub(qdi_add(qdi_pt((double)(2u * k + 1u)), alpha), sIv);
            QDI den = qdi_add(qdi_pt((double)(k + 1u)), alpha);
            QDI kd = qdi_pt((double)k);
            qdi_div(qdi_sub(qdi_mul(c1, v[k]), qdi_mul(kd, v[k - 1u])), den, &v[k + 1u]);
            qdi_div(qdi_sub(qdi_sub(qdi_mul(c1, vp[k]), v[k]), qdi_mul(kd, vp[k - 1u])), den, &vp[k + 1u]);
        }
    }
    QDI t0 = qdi_pt(0.0), t1 = qdi_pt(0.0), t2 = qdi_pt(0.0);
    for (uint32_t i = 0u; i < m0; ++i) {
        QDI a = qdi_pt(0.0), b = qdi_pt(0.0), cc = qdi_pt(0.0);
        size_t off = (size_t)i * m0;
        for (uint32_t j = 0u; j < m0; ++j) {
            QDI q0 = qdi_from_qd(Q0[off + j]), q1 = qdi_from_qd(Q1[off + j]);
            a = qdi_add(a, qdi_mul(q0, vp[j]));
            b = qdi_add(b, qdi_mul(q1, v[j]));
            cc = qdi_add(cc, qdi_mul(q1, vp[j]));
        }
        t0 = qdi_add(t0, qdi_mul(v[i], a));
        t1 = qdi_add(t1, qdi_mul(v[i], b));
        t2 = qdi_add(t2, qdi_mul(v[i], cc));
    }
    return qdi_add(qdi_add(qdi_mul(qdi_pt(2.0), t0), t1), qdi_mul(qdi_mul(qdi_pt(2.0), sIv), t2));
}

static QD certify_f_lo_qdi(QDI alpha, uint32_t m0, const QD *Q0, const QD *Q1,
                           double rLo, double rHi, QD capAbove, QDI *v, QDI *vp) {
    typedef struct { double a, b; int d; } Seg;
    size_t cap = 64u, sp = 0u;
    Seg *st = (Seg *)malloc(cap * sizeof(Seg));
    st[sp++] = (Seg){rLo, rHi, 0};
    QDI pi = qdi_pi(), twoPi = qdi_add(pi, pi);
    QD best = capAbove;
    bool hasAny = false;
    while (sp > 0u) {
        Seg cur = st[--sp];
        QDI rA = qdi_pt(cur.a), rB = qdi_pt(cur.b);
        double rmD = 0.5 * (cur.a + cur.b);
        QDI rM = qdi_pt(rmD);
        QDI sM = qdi_mul(twoPi, qdi_mul(rM, rM));
        QDI pM = eval_poly_quad_qdi(alpha, m0, Q0, Q1, sM, v);
        QDI expLo = qdi_exp_neg(qdi_mul(pi, qdi_mul(rB, rB)));
        QDI sA = qdi_mul(twoPi, qdi_mul(rA, rA)), sB = qdi_mul(twoPi, qdi_mul(rB, rB));
        QDI sIv = qdi_mul(qdi_pt(0.5), qdi_add(sA, sB));
        double d1 = qdi_maxabs_hi(qdi_sub(sM, sA)), d2 = qdi_maxabs_hi(qdi_sub(sB, sM));
        double ms = (d1 > d2) ? d1 : d2;
        sIv.rad = add_hi(sIv.rad, add_hi(ms, sM.rad));
        QDI pd = eval_poly_dquad_qdi(alpha, m0, Q0, Q1, sIv, v, vp);
        QDI pE = pM; pE.rad = add_hi(pE.rad, mul_hi(qdi_maxabs_hi(pd), ms));
        QD fLo = qdi_lo_qd(qdi_mul(pE, expLo));
        QD fMidLo = qdi_lo_qd(qdi_mul(pM, expLo));
        if (hasAny && qdi_hi_d(qdi_sub(qdi_from_qd(best), qdi_from_qd(fLo))) <= 0.0) continue;
        if (qdi_hi_d(qdi_sub(qdi_from_qd(capAbove), qdi_from_qd(fLo))) <= 0.0) {
            if (!hasAny) { best = capAbove; hasAny = true; }
            continue;
        }
        bool fPos = (qdi_lo_d(qdi_from_qd(fLo)) > 0.0);
        bool tight = fPos && ((fMidLo.c[0] - fLo.c[0]) <= 0.015 * fMidLo.c[0]);
        if (tight || cur.d >= 22 || (cur.b - cur.a) <= 1e-13) {
            QD cl = fPos ? fLo : qd_zero();
            if (!hasAny || qdi_lo_d(qdi_sub(qdi_from_qd(best), qdi_from_qd(cl))) > 0.0) {
                best = cl; hasAny = true;
            }
            if (!fPos) { free(st); return qd_zero(); }
            continue;
        }
        if (sp + 2u > cap) { cap *= 2u; st = (Seg *)realloc(st, cap * sizeof(Seg)); }
        st[sp++] = (Seg){rmD, cur.b, cur.d + 1};
        st[sp++] = (Seg){cur.a, rmD, cur.d + 1};
    }
    free(st);
    return hasAny ? best : qd_zero();
}

/* Zero-wrapping shifted Taylor-Horner lower bound on f(r) = p(2*pi*r^2) * exp(-pi*r^2) for r in [rLo, rHi]. */
static QD certify_f_lo_poly_qdi(QDI alpha, uint32_t D, const QDI *pQdi, double rLo, double rHi, QD capAbove) {
    QDI pi = qdi_pi(), twoPi = qdi_add(pi, pi);
    QDI rA = qdi_pt(rLo), rB = qdi_pt(rHi);
    QDI sA = qdi_mul(twoPi, qdi_mul(rA, rA));
    QDI sB = qdi_mul(twoPi, qdi_mul(rB, rB));
    double sLo = qdi_lo_d(sA), sHi = qdi_hi_d(sB);
    double m = 0.5 * (sLo + sHi);
    double dA = sub_hi(m, sLo), dB = sub_hi(sHi, m);
    double H = (dA > dB) ? dA : dB;
    QDI expLo = qdi_exp_neg(qdi_mul(pi, qdi_mul(rB, rB)));
    if (!(H > 0.0)) {
        QDI pm = eval_lag_qdi(alpha, pQdi, (size_t)D + 1u, qdi_pt(m));
        QD fl = qdi_lo_qd(qdi_mul(pm, expLo));
        return (qdi_lo_d(qdi_from_qd(fl)) > 0.0) ? fl : qd_zero();
    }
    size_t len = (size_t)D + 1u;
    QDI *l0 = (QDI *)calloc(len, sizeof(QDI));
    QDI *l1 = (QDI *)calloc(len, sizeof(QDI));
    QDI *l2 = (QDI *)calloc(len, sizeof(QDI));
    QDI *b  = (QDI *)calloc(len, sizeof(QDI));
    QDI *b1 = (QDI *)calloc(len, sizeof(QDI));
    QDI mQ = qdi_pt(m), HQ = qdi_pt(H), inv1A;
    qdi_div(qdi_pt(1.0), qdi_add(qdi_pt(1.0), alpha), &inv1A);
    l0[0] = qdi_pt(1.0);
    b[0] = pQdi[0];
    if (D >= 1u) {
        l1[0] = qdi_sub(qdi_pt(1.0), qdi_mul(mQ, inv1A));
        l1[1] = qdi_sub(qdi_pt(0.0), qdi_mul(HQ, inv1A));
        b[0] = qdi_add(b[0], qdi_mul(pQdi[1], l1[0]));
        b[1] = qdi_add(b[1], qdi_mul(pQdi[1], l1[1]));
    }
    for (uint32_t k = 1u; k < D; ++k) {
        QDI dk = qdi_pt((double)k);
        QDI c0 = qdi_sub(qdi_add(qdi_pt((double)(2u * k + 1u)), alpha), mQ);
        QDI idK;
        qdi_div(qdi_pt(1.0), qdi_add(qdi_pt((double)(k + 1u)), alpha), &idK);
        for (uint32_t j = 0u; j <= k + 1u; ++j) l2[j] = qdi_pt(0.0);
        for (uint32_t j = 0u; j <= k; ++j) {
            QDI v = qdi_mul(c0, l1[j]);
            if (j < k) v = qdi_sub(v, qdi_mul(dk, l0[j]));
            l2[j] = qdi_add(l2[j], qdi_mul(v, idK));
            l2[j + 1u] = qdi_sub(l2[j + 1u], qdi_mul(qdi_mul(HQ, l1[j]), idK));
        }
        for (uint32_t j = 0u; j <= k + 1u; ++j) b[j] = qdi_add(b[j], qdi_mul(pQdi[k + 1u], l2[j]));
        for (uint32_t j = 0u; j <= k + 1u; ++j) { l0[j] = l1[j]; l1[j] = l2[j]; }
    }
    free(l0); free(l1); free(l2);
    for (uint32_t j = 0u; j < D; ++j) b1[j] = qdi_mul(b[j + 1u], qdi_pt((double)(j + 1u)));
    typedef struct { double a, b; int d; } USeg;
    size_t cap = 64u, sp = 0u;
    USeg *st = (USeg *)malloc(cap * sizeof(USeg));
    st[sp++] = (USeg){-1.0, 1.0, 0};
    QD best = capAbove;
    bool hasAny = false;
    while (sp > 0u) {
        USeg cur = st[--sp];
        double uM = 0.5 * (cur.a + cur.b);
        double uDA = sub_hi(uM, cur.a), uDB = sub_hi(cur.b, uM);
        double uH = (uDA > uDB) ? uDA : uDB;
        QDI pM = eval_horner_qdi(b, D, qdi_pt(uM));
        QDI uIv; uIv.mid = qd_from_d(uM); uIv.rad = uH;
        QDI pd = (D >= 1u) ? eval_horner_qdi(b1, D - 1u, uIv) : qdi_pt(0.0);
        QDI pE = pM; pE.rad = add_hi(pE.rad, mul_hi(qdi_maxabs_hi(pd), uH));
        double sRight = qdi_hi_d(qdi_add(mQ, qdi_mul(HQ, qdi_pt(cur.b))));
        if (sRight < 0.0) sRight = 0.0;
        QDI eLo = qdi_exp_neg(qdi_mul(qdi_pt(0.5), qdi_pt(sRight)));
        QD fLo = qdi_lo_qd(qdi_mul(pE, eLo));
        QD fMidLo = qdi_lo_qd(qdi_mul(pM, eLo));
        if (hasAny && qdi_hi_d(qdi_sub(qdi_from_qd(best), qdi_from_qd(fLo))) <= 0.0) continue;
        if (qdi_hi_d(qdi_sub(qdi_from_qd(capAbove), qdi_from_qd(fLo))) <= 0.0) {
            if (!hasAny) { best = capAbove; hasAny = true; }
            continue;
        }
        bool fPos = (qdi_lo_d(qdi_from_qd(fLo)) > 0.0);
        bool tight = fPos && ((fMidLo.c[0] - fLo.c[0]) <= 0.005 * fMidLo.c[0]);
        if (tight || cur.d >= 20 || (cur.b - cur.a) <= 1e-13) {
            QD cl = fPos ? fLo : qd_zero();
            if (!hasAny || qdi_lo_d(qdi_sub(qdi_from_qd(best), qdi_from_qd(cl))) > 0.0) {
                best = cl; hasAny = true;
            }
            if (!fPos) { free(st); free(b); free(b1); return qd_zero(); }
            continue;
        }
        if (sp + 2u > cap) { cap *= 2u; st = (USeg *)realloc(st, cap * sizeof(USeg)); }
        st[sp++] = (USeg){uM, cur.b, cur.d + 1};
        st[sp++] = (USeg){cur.a, uM, cur.d + 1};
    }
    free(st); free(b); free(b1);
    return hasAny ? best : qd_zero();
}

typedef struct {
    bool pass, psd_ok, tail_ok, matern_ok, sp_anchor_ok, bound_ok;
    double derived_R_hi, gain_rel_lo, total_sec;
    const char *fail_stage;
} Matern2Report;

static Matern2Report verify_matern2_cert(const StealthMatern2Cert *c, bool has_sp3_override, double sp3_delta_hi) {
    double t0 = wall_sec();
    Matern2Report rep;
    memset(&rep, 0, sizeof(rep));
    rep.fail_stage = "ok";

    if (c->dim < 1u || c->dim > 128u || c->D < 3u || (c->D & 1u) == 0u ||
        !(c->s0 > 0.0) || !(c->s_tail >= c->s0) || !(qdi_lo_d(qdi_from_qd(c->lambda_qd)) > 0.0) ||
        !(c->delta_sp_hi > 0.0) || !isfinite(c->delta_sp_hi)) {
        rep.fail_stage = "schema_invalid"; rep.total_sec = wall_sec() - t0; return rep;
    }
    for (uint32_t k = 0u; k < c->step_count; ++k) {
        if (!isfinite(c->step_r[k]) || !(c->step_r[k] > 0.0) ||
            (k > 0u && !(c->step_r[k] > c->step_r[k - 1u]))) {
            rep.fail_stage = "step_grid_not_increasing"; rep.total_sec = wall_sec() - t0; return rep;
        }
    }

    /* 0. Validate sphere-packing center-density anchor */
    QDI deltaSp = qdi_pt(c->delta_sp_hi);
    if (strcmp(c->sp_source, "hales_2005_flyspeck_2017") == 0) {
        if (c->dim != 3u) { rep.fail_stage = "hales_only_d3"; rep.total_sec = wall_sec() - t0; return rep; }
        QDI sq32, halesD;
        if (!qdi_sqrt(qdi_pt(32.0), &sq32) || !qdi_div(qdi_pt(1.0), sq32, &halesD)) {
            rep.fail_stage = "hales_sqrt32"; rep.total_sec = wall_sec() - t0; return rep;
        }
        /* Require cert's delta_sp_hi >= exact 1/sqrt(32) so tamper shrinking delta_sp_hi is rejected! */
        if (c->delta_sp_hi < qdi_lo_d(halesD)) {
            rep.fail_stage = "hales_anchor_tampered"; rep.total_sec = wall_sec() - t0; return rep;
        }
        deltaSp = (c->delta_sp_hi > qdi_hi_d(halesD)) ? qdi_pt(c->delta_sp_hi) : halesD;
        rep.sp_anchor_ok = true;
    } else if (strcmp(c->sp_source, "exact_soundness_control") == 0) {
        if (c->dim != 1u && c->dim != 2u && c->dim != 8u && c->dim != 24u) {
            rep.fail_stage = "invalid_control_dim"; rep.total_sec = wall_sec() - t0; return rep;
        }
        /* Exact center densities of Z, A2, E8 and the Leech lattice.
         * The control label alone does not establish the numerical input. */
        QDI control = qdi_pt(c->dim == 1u ? 0.5 : c->dim == 8u ? 0.0625 : 1.0);
        if (c->dim == 2u) {
            QDI root;
            if (!qdi_sqrt(qdi_pt(12.0), &root) || !qdi_div(qdi_pt(1.0), root, &control)) {
                rep.fail_stage = "control_sqrt12"; rep.total_sec = wall_sec() - t0; return rep;
            }
        }
        deltaSp = (c->delta_sp_hi > qdi_hi_d(control)) ? deltaSp : control;
        rep.sp_anchor_ok = true;
    } else if (strcmp(c->sp_source, "calistra_sp3_cds_c11_verified") == 0) {
        if (!has_sp3_override) {
            rep.fail_stage = "missing_required_sp3_cert"; rep.total_sec = wall_sec() - t0; return rep;
        }
        if (!(sp3_delta_hi > 0.0 && sp3_delta_hi <= c->delta_sp_hi)) {
            rep.fail_stage = "chained_sp3_delta_exceeds_anchor"; rep.total_sec = wall_sec() - t0; return rep;
        }
        rep.sp_anchor_ok = true;
    } else {
        rep.fail_stage = "unknown_sp_source"; rep.total_sec = wall_sec() - t0; return rep;
    }

    /* 1. Strict PD proof of Q0, Q1: exact BigInt Bareiss for dd106, 212-bit QDI Cholesky for qd212 */
    uint32_t m0 = c->m0, fp = 0u;
    if (!c->is_qd) {
        rep.psd_ok = verify_dd_matrix_pd_bigint(m0, c->q0_hi, c->q0_lo, &fp) &&
                     verify_dd_matrix_pd_bigint(m0, c->q1_hi, c->q1_lo, &fp);
    } else {
        rep.psd_ok = verify_qd_matrix_pd_qdi(m0, c->Q0) &&
                     verify_qd_matrix_pd_qdi(m0, c->Q1);
    }
    if (!rep.psd_ok) { rep.fail_stage = c->is_qd ? "qdi_cholesky_pd" : "exact_bigint_pd"; rep.total_sec = wall_sec() - t0; return rep; }

    /* 2. Exact 212-bit Knuth/Dekker QDI Laguerre product table + p_k, pHat_k = (-1)^k p_k */
    QDI alpha;
    qdi_div(qdi_pt((double)c->dim - 2.0), qdi_pt(2.0), &alpha);
    size_t Dp1 = (size_t)c->D + 1u;
    QDI ***prod = (QDI ***)malloc(m0 * sizeof(QDI **));
    QDI *sTmp = (QDI *)malloc((Dp1 + 4u) * sizeof(QDI));
    QDI inv1A;
    qdi_div(qdi_pt(1.0), qdi_add(qdi_pt(1.0), alpha), &inv1A);
    for (uint32_t i = 0u; i < m0; ++i) {
        prod[i] = (QDI **)malloc(m0 * sizeof(QDI *));
        for (uint32_t j = 0u; j < m0; ++j) prod[i][j] = (QDI *)calloc((size_t)(i + j + 2u), sizeof(QDI));
        prod[i][0][i] = qdi_pt(1.0);
        if (m0 > 1u) {
            mul_s_lag_qdi(alpha, prod[i][0], i + 1u, sTmp);
            prod[i][1][i] = qdi_pt(1.0);
            for (size_t k = 0; k <= (size_t)i + 1u; ++k) prod[i][1][k] = qdi_sub(prod[i][1][k], qdi_mul(inv1A, sTmp[k]));
        }
        for (uint32_t j = 2u; j < m0; ++j) {
            mul_s_lag_qdi(alpha, prod[i][j - 1u], i + j, sTmp);
            QDI den = qdi_add(qdi_pt((double)j), alpha), c1, cS, c2;
            qdi_div(qdi_add(qdi_pt((double)(2u * j - 1u)), alpha), den, &c1);
            qdi_div(qdi_pt(-1.0), den, &cS);
            qdi_div(qdi_pt(-(double)(j - 1u)), den, &c2);
            for (size_t k = 0; k < (size_t)(i + j); ++k) prod[i][j][k] = qdi_add(prod[i][j][k], qdi_mul(c1, prod[i][j - 1u][k]));
            for (size_t k = 0; k <= (size_t)(i + j); ++k) prod[i][j][k] = qdi_add(prod[i][j][k], qdi_mul(cS, sTmp[k]));
            for (size_t k = 0; k < (size_t)(i + j - 1u); ++k) prod[i][j][k] = qdi_add(prod[i][j][k], qdi_mul(c2, prod[i][j - 2u][k]));
        }
    }
    QDI *pQdi = (QDI *)calloc(Dp1, sizeof(QDI));
    for (uint32_t i = 0u; i < m0; ++i) {
        for (uint32_t j = 0u; j <= i; ++j) {
            size_t idx = (size_t)i * m0 + j;
            QDI w0 = (i == j) ? qdi_from_qd(c->Q0[idx]) : qdi_mul(qdi_from_qd(c->Q0[idx]), qdi_pt(2.0));
            for (size_t k = 0; k <= (size_t)(i + j) && k <= c->D; ++k) pQdi[k] = qdi_add(pQdi[k], qdi_mul(w0, prod[i][j][k]));
            QDI w1 = (i == j) ? qdi_from_qd(c->Q1[idx]) : qdi_mul(qdi_from_qd(c->Q1[idx]), qdi_pt(2.0));
            mul_s_lag_qdi(alpha, prod[i][j], i + j + 1u, sTmp);
            for (size_t k = 0; k <= (size_t)(i + j + 1u) && k <= c->D; ++k) pQdi[k] = qdi_add(pQdi[k], qdi_mul(w1, sTmp[k]));
        }
    }
    for (uint32_t i = 0u; i < m0; ++i) { for (uint32_t j = 0u; j < m0; ++j) free(prod[i][j]); free(prod[i]); }
    free(prod); free(sTmp);

    QDI *pHat = (QDI *)malloc(Dp1 * sizeof(QDI));
    QDI p0 = qdi_pt(0.0), pHat0 = qdi_pt(0.0);
    for (uint32_t k = 0u; k <= c->D; ++k) {
        p0 = qdi_add(p0, pQdi[k]);
        pHat[k] = ((k & 1u) == 0u) ? pQdi[k] : qdi_neg(pQdi[k]);
        pHat0 = qdi_add(pHat0, pHat[k]);
    }
    if (!(qdi_lo_d(p0) > 0.0) || !(qdi_lo_d(pHat0) > 0.0)) {
        free(pQdi); free(pHat); rep.fail_stage = "origin_positivity"; rep.total_sec = wall_sec() - t0; return rep;
    }

    /* 3. Global proof of pHat(s) <= 0 on ALL [s0, +inf) */
    bool farOk = verify_tail_shift_neg_qdi(alpha, c->D, c->s_tail, pHat) ||
                 verify_tail_lag_ratio_qdi(alpha, c->D, c->s_tail, pHat);
    if (!farOk) {
        DDI aD; ddi_div(ddi_pt((double)c->dim - 2.0), ddi_pt(2.0), &aD);
        DDI *phD = (DDI *)malloc(Dp1 * sizeof(DDI));
        for (uint32_t k = 0u; k <= c->D; ++k) {
            phD[k].v = dd_quick_two_sum(pHat[k].mid.c[0], pHat[k].mid.c[1]);
            phD[k].rad = add_hi(pHat[k].rad, add_hi(fabs(pHat[k].mid.c[2]), fabs(pHat[k].mid.c[3])));
        }
        farOk = verify_tail_mobius_bernstein(aD, c->D, c->s_tail, phD);
        free(phD);
    }
    if (!farOk) { free(pQdi); free(pHat); rep.fail_stage = "far_tail_nonpositivity"; rep.total_sec = wall_sec() - t0; return rep; }
    rep.tail_ok = c->is_qd
        ? verify_tail_compact_tiles_qdi(alpha, c->D, c->s0, c->s_tail, pHat)
        : verify_tail_compact_qdi(alpha, c->D, c->s0, c->s_tail, pHat);
    free(pHat);
    if (!rep.tail_ok) { free(pQdi); rep.fail_stage = "compact_tail_nonpositivity"; rep.total_sec = wall_sec() - t0; return rep; }

    /* 4. Independent 212-bit QDI real-space step lower bound f(r) >= m_k on [t_{k-1}, t_k] */
    QDI gain = qdi_pt(0.0);
    if (c->step_count > 0u) {
        QDI *vB = (QDI *)malloc(m0 * sizeof(QDI));
        QDI *vpB = (QDI *)malloc(m0 * sizeof(QDI));
        QD *mLo = (QD *)malloc(c->step_count * sizeof(QD));
        QD runMin = qdi_lo_qd(p0);
        for (uint32_t k = 0u; k < c->step_count; ++k) {
            double a = (k == 0u) ? 0.0 : c->step_r[k - 1u];
            double b = c->step_r[k];
            QD fLo = c->is_qd
                ? certify_f_lo_poly_qdi(alpha, c->D, pQdi, a, b, runMin)
                : certify_f_lo_qdi(alpha, m0, c->Q0, c->Q1, a, b, runMin, vB, vpB);
            if (qdi_lo_d(qdi_sub(qdi_from_qd(runMin), qdi_from_qd(fLo))) > 0.0) runMin = fLo;
            mLo[k] = runMin;
        }
        QDI twoLam = qdi_mul(qdi_pt(2.0), qdi_from_qd(c->lambda_qd));
        for (uint32_t k = 0u; k < c->step_count; ++k) {
            QD nxt = (k + 1u < c->step_count) ? mLo[k + 1u] : qd_zero();
            QD wLo = qdi_lo_qd(qdi_sub(qdi_from_qd(mLo[k]), qdi_from_qd(nxt)));
            if (!(qdi_lo_d(qdi_from_qd(wLo)) > 0.0)) continue;
            QDI ratio;
            if (!qdi_div(twoLam, qdi_pt(c->step_r[k]), &ratio)) continue;
            QDI pK = qdi_mul(deltaSp, qdi_pow_u32(ratio, c->dim));
            double pHi = qdi_hi_d(pK);
            if (pHi >= 1.0 || qdi_lo_d(pK) < 0.0) continue;
            int64_t m = 0;
            if (pHi > 0.0 && pHi < 0.5) {
                m = (int64_t)floor(1.0 / pHi) - 1;
                if (m < 0) m = 0;
                if (m > 1000000) m = 1000000;
            }
            /* Identity (n - m)(n - m - 1) >= 0 holds for ALL integers n, m >= 0! */
            QDI eps = qdi_sub(qdi_pt((double)(2 * m + 2)), qdi_mul(qdi_pt((double)((m + 1) * (m + 2))), pK));
            QD epsLo = qdi_lo_qd(eps);
            if (!(qdi_lo_d(qdi_from_qd(epsLo)) > 0.0)) continue;
            gain = qdi_add(gain, qdi_mul(qdi_from_qd(wLo), qdi_from_qd(epsLo)));
        }
        free(vB); free(vpB); free(mLo);
    }
    free(pQdi);

    /* 5. Strict Matérn-II + Turán contradiction: lam^d * (p(0) + gain) - pHat(0) > 0 */
    QDI rhs = qdi_mul(qdi_pow_u32(qdi_from_qd(c->lambda_qd), c->dim), qdi_add(p0, gain));
    QDI diff = qdi_sub(rhs, pHat0);
    double gRel = qdi_lo_d(gain) / qdi_hi_d(p0);
    rep.gain_rel_lo = (gRel > 0.0) ? gRel : 0.0;
    rep.matern_ok = (qdi_lo_d(diff) > 0.0);
    if (!rep.matern_ok) {
        rep.fail_stage = "matern2_turan_inequality"; rep.total_sec = wall_sec() - t0; return rep;
    }

    /* 6. Strict outward stealth radius bound R_UB = lam * sqrt(s0 / (2*pi)) <= claimed_R_hi (ZERO slack!) */
    QDI twoPi = qdi_add(qdi_pi(), qdi_pi()), r2, rRoot;
    if (!qdi_div(qdi_pt(c->s0), twoPi, &r2) || !qdi_sqrt(r2, &rRoot)) {
        rep.fail_stage = "radius_sqrt"; rep.total_sec = wall_sec() - t0; return rep;
    }
    QDI rUb = qdi_mul(qdi_from_qd(c->lambda_qd), rRoot);
    rep.derived_R_hi = qdi_hi_d(rUb);
    rep.bound_ok = isfinite(c->claimed_R_hi) && (rep.derived_R_hi <= c->claimed_R_hi);
    if (!rep.bound_ok) { rep.fail_stage = "claimed_bound_strict_check"; rep.total_sec = wall_sec() - t0; return rep; }

    rep.pass = rep.sp_anchor_ok && rep.psd_ok && rep.tail_ok && rep.matern_ok && rep.bound_ok;
    rep.total_sec = wall_sec() - t0;
    return rep;
}

static bool run_matern2_tamper_tests(StealthMatern2Cert *c, bool has_sp3, double sp3_delta, double gain_rel, double derived_R_hi) {
    int rej = 0;
    /* T1: Corrupt Q0[0,0] = -1.0 -> must fail PD */
    {
        QD sv = c->Q0[0]; double sh = c->q0_hi ? c->q0_hi[0] : 0.0;
        c->Q0[0] = qd_from_d(-1.0); if (c->q0_hi) c->q0_hi[0] = -1.0;
        Matern2Report r = verify_matern2_cert(c, has_sp3, sp3_delta);
        c->Q0[0] = sv; if (c->q0_hi) c->q0_hi[0] = sh;
        if (!r.pass) rej++;
    }
    /* T2: Corrupt Q1[0,0] = -1.0 -> must fail PD */
    {
        QD sv = c->Q1[0]; double sh = c->q1_hi ? c->q1_hi[0] : 0.0;
        c->Q1[0] = qd_from_d(-1.0); if (c->q1_hi) c->q1_hi[0] = -1.0;
        Matern2Report r = verify_matern2_cert(c, has_sp3, sp3_delta);
        c->Q1[0] = sv; if (c->q1_hi) c->q1_hi[0] = sh;
        if (!r.pass) rej++;
    }
    /* T3: Shrink s0 by 20% -> must fail Fourier nonpositivity */
    {
        double sv = c->s0; c->s0 *= 0.80;
        Matern2Report r = verify_matern2_cert(c, has_sp3, sp3_delta);
        c->s0 = sv;
        if (!r.pass) rej++;
    }
    /* T4: Shrink lambda by 0.1% -> must fail strict Matérn-II + Turán inequality */
    {
        QD sv = c->lambda_qd; c->lambda_qd.c[0] *= 0.999;
        Matern2Report r = verify_matern2_cert(c, has_sp3, sp3_delta);
        c->lambda_qd = sv;
        if (!r.pass) rej++;
    }
    /* T5: Double delta_sp_hi (wipes out Turán gain on active certs; corrupt dim+=2 on gain==0 controls) */
    if (gain_rel > 0.0) {
        double sv = c->delta_sp_hi; c->delta_sp_hi *= 2.0;
        Matern2Report r = verify_matern2_cert(c, has_sp3, sp3_delta);
        c->delta_sp_hi = sv;
        if (!r.pass) rej++;
    } else {
        uint32_t sv = c->dim; c->dim += 2u;
        Matern2Report r = verify_matern2_cert(c, has_sp3, sp3_delta);
        c->dim = sv;
        if (!r.pass) rej++;
    }
    /* T6: Falsify claimed_R_hi to 1 single IEEE-754 ULP strictly below derived_R_hi! */
    {
        double sv = c->claimed_R_hi; c->claimed_R_hi = nextafter(derived_R_hi, 0.0);
        Matern2Report r = verify_matern2_cert(c, has_sp3, sp3_delta);
        c->claimed_R_hi = sv;
        if (!r.pass) rej++;
    }
    printf("  [TAMPER-TEST] %d/6 adversarial mutations REJECTED (incl. 1-ULP radius tamper)\n", rej);
    return rej == 6;
}

/* ============================================================================
 * 6. Lower-Bound Certificate Verifier (`calistra-stealth-lb-v1`)
 * ============================================================================ */
typedef struct {
    char name[128];
    char construction[128];
    uint32_t dim, k, q;
    double claimed_R_lo;
    double *dual_gram;
    int32_t *rat_num;
} StealthLbCert;

static void free_lb_cert(StealthLbCert *c) {
    free(c->dual_gram); free(c->rat_num);
    memset(c, 0, sizeof(*c));
}

static bool load_lb_cert(const char *buf, StealthLbCert *c) {
    memset(c, 0, sizeof(*c));
    parse_str_key(buf, "name", c->name, sizeof(c->name));
    parse_str_key(buf, "construction", c->construction, sizeof(c->construction));
    bool ok = parse_u32_key(buf, "dim", &c->dim) &&
              parse_u32_key(buf, "num_translates", &c->k) &&
              parse_u32_key(buf, "rational_denom", &c->q) &&
              parse_radius_bound(buf, false, &c->claimed_R_lo);
    if (!ok || c->dim < 1u || c->dim > 64u || c->k < 1u || c->q < 1u || c->q > 64u) return false;
    c->dual_gram = (double *)malloc((size_t)c->dim * c->dim * sizeof(double));
    c->rat_num = (int32_t *)malloc((size_t)c->k * c->dim * sizeof(int32_t));
    const char *pg = find_key(buf, "dual_gram_hex");
    const char *pt = find_key(buf, "translates_num");
    if (!pg || !pt ||
        !parse_hex_array(pg, c->dual_gram, (size_t)c->dim * c->dim) ||
        !parse_i32_array(pt, c->rat_num, (size_t)c->k * c->dim)) {
        free_lb_cert(c); return false;
    }
    return true;
}

static bool cyclotomic_zero_c11(uint32_t q, const int64_t *counts) {
    if (q <= 1u) return false;
    if (q == 2u) return counts[0] == counts[1];
    if (q == 3u) return counts[0] == counts[1] && counts[1] == counts[2];
    if (q == 4u) return counts[0] == counts[2] && counts[1] == counts[3];
    if (q == 6u) {
        int64_t a0 = counts[0] - counts[2] - counts[3] + counts[5];
        int64_t a1 = counts[1] + counts[2] - counts[4] - counts[5];
        return a0 == 0 && a1 == 0;
    }
    if (q == 8u) {
        for (uint32_t r = 0; r < 4u; ++r) if (counts[r] != counts[r + 4u]) return false;
        return true;
    }
    if (q == 12u) {
        int64_t p[12];
        for (uint32_t r = 0; r < 12u; ++r) p[r] = counts[r];
        for (int r = 11; r >= 4; --r) { int64_t l = p[r]; p[r] = 0; p[r - 2] += l; p[r - 4] -= l; }
        return p[0] == 0 && p[1] == 0 && p[2] == 0 && p[3] == 0;
    }
    uint32_t p = 2u;
    while (p * p <= q && (q % p) != 0u) ++p;
    if ((q % p) != 0u) p = q;
    uint32_t tmp = q;
    while ((tmp % p) == 0u) tmp /= p;
    if (tmp == 1u) {
        uint32_t stride = q / p;
        for (uint32_t r = 0; r < stride; ++r)
            for (uint32_t t = 1u; t < p; ++t)
                if (counts[r + t * stride] != counts[r]) return false;
        return true;
    }
    return false;
}

static bool amp_is_zero_c11(const StealthLbCert *c, const int32_t *m) {
    if (c->k <= 1u || c->q <= 1u) return false;
    if (c->q == 2u) {
        int64_t sum = 0;
        for (uint32_t j = 0; j < c->k; ++j) {
            const int32_t *v = c->rat_num + (size_t)j * c->dim;
            int32_t dot = 0;
            for (uint32_t i = 0; i < c->dim; ++i) dot += m[i] * v[i];
            sum += (dot & 1) ? -1 : 1;
        }
        return sum == 0;
    }
    int64_t counts[64];
    for (uint32_t r = 0; r < c->q; ++r) counts[r] = 0;
    int64_t qi = (int64_t)c->q;
    for (uint32_t j = 0; j < c->k; ++j) {
        const int32_t *v = c->rat_num + (size_t)j * c->dim;
        int64_t dot = 0;
        for (uint32_t i = 0; i < c->dim; ++i) dot += (int64_t)m[i] * v[i];
        int64_t rem = dot % qi; if (rem < 0) rem += qi;
        counts[(uint32_t)rem]++;
    }
    return cyclotomic_zero_c11(c->q, counts);
}

typedef struct {
    const StealthLbCert *c;
    const Iv *R;
    int32_t *m;
    double boundSq;
    double minNonzeroLo;
    bool found;
    bool capped;
    uint64_t nodes;
    uint64_t vanished;
} LbEnum;

static void lb_recurse(LbEnum *st, int level, double partialLo, bool allZero) {
    if (st->capped) return;
    if (++st->nodes > 25000000ULL) { st->capped = true; return; }
    uint32_t d = st->c->dim;
    if (level < 0) {
        if (allZero) return;
        Iv qIv = iv_pt(0.0);
        for (uint32_t i = 0; i < d; ++i) {
            if (st->m[i] == 0) continue;
            Iv mi = iv_pt((double)st->m[i]);
            qIv = iv_add(qIv, iv_mul(iv_mul(mi, mi), iv_pt(st->c->dual_gram[(size_t)i * d + i])));
            for (uint32_t j = i + 1u; j < d; ++j) {
                if (st->m[j] == 0) continue;
                Iv mj = iv_pt((double)st->m[j]);
                qIv = iv_add(qIv, iv_scale(iv_mul(iv_mul(mi, mj), iv_pt(st->c->dual_gram[(size_t)i * d + j])), 2.0));
            }
        }
        if (qIv.lo >= st->boundSq) return;
        if (amp_is_zero_c11(st->c, st->m)) {
            st->vanished++;
        } else {
            st->found = true;
            if (qIv.lo < st->minNonzeroLo) st->minNonzeroLo = qIv.lo;
            if (qIv.hi < st->boundSq) st->boundSq = out_up(qIv.hi * (1.0 + 1e-13));
        }
        return;
    }
    Iv shift = iv_pt(0.0);
    for (uint32_t j = (uint32_t)level + 1u; j < d; ++j) {
        if (st->m[j] != 0) shift = iv_add(shift, iv_scale(st->R[(size_t)level * d + j], (double)st->m[j]));
    }
    double remHi = out_up(st->boundSq - partialLo);
    if (remHi < 0.0) return;
    double radHi = out_up(sqrt(remHi) * (1.0 + 1e-13) + 1e-15);
    Iv rii = st->R[(size_t)level * d + (uint32_t)level];
    int32_t mLo = (int32_t)ceil(out_dn((-radHi - shift.hi) / rii.lo) - 1e-12);
    int32_t mHi = (int32_t)floor(out_up((radHi - shift.lo) / rii.lo) + 1e-12);
    if (allZero && mLo < 0) mLo = 0;
    int32_t mStart = (int32_t)llround(-0.5 * (shift.lo + shift.hi) / rii.lo);
    if (mStart < mLo) mStart = mLo;
    if (mStart > mHi) mStart = mHi;

    for (int32_t step = 0; ; ++step) {
        int32_t vals[2];
        int cnt = 0;
        if (step == 0) { vals[cnt++] = mStart; }
        else {
            if (mStart + step <= mHi) vals[cnt++] = mStart + step;
            if (mStart - step >= mLo) vals[cnt++] = mStart - step;
        }
        if (cnt == 0) break;
        for (int vi = 0; vi < cnt; ++vi) {
            int32_t v = vals[vi];
            Iv term = iv_add(iv_scale(rii, (double)v), shift);
            double absLo = (term.lo > 0.0) ? term.lo : ((term.hi < 0.0) ? -term.hi : 0.0);
            double nextLo = out_dn(partialLo + out_dn(absLo * absLo));
            if (nextLo <= st->boundSq) {
                st->m[level] = v;
                lb_recurse(st, level - 1, nextLo, allZero && (v == 0));
                if (st->capped) { st->m[level] = 0; return; }
            }
        }
    }
    st->m[level] = 0;
}

typedef struct {
    bool pass;
    bool pd_ok;
    bool enum_ok;
    bool bound_ok;
    double derived_R_lo;
    uint64_t vanished;
    uint64_t nodes;
    double total_sec;
    const char *fail_stage;
} LbReport;

static LbReport verify_lb_cert(const StealthLbCert *c) {
    LbReport rep;
    memset(&rep, 0, sizeof(rep));
    rep.fail_stage = "none";
    double t0 = wall_sec();
    uint32_t d = c->dim;

    /* 1. Verify exact symmetry & outward-rounded upper Cholesky R^T R = G^* + det(G^*) */
    for (uint32_t i = 0; i < d; ++i)
        for (uint32_t j = 0; j < d; ++j)
            if (!isfinite(c->dual_gram[(size_t)i * d + j]) ||
                c->dual_gram[(size_t)i * d + j] != c->dual_gram[(size_t)j * d + i]) {
                rep.fail_stage = "dual_gram_asym"; rep.total_sec = wall_sec() - t0; return rep;
            }
    Iv *R = (Iv *)calloc((size_t)d * d, sizeof(Iv));
    Iv detIv = iv_pt(1.0);
    bool pd = true;
    for (uint32_t i = 0; i < d && pd; ++i) {
        Iv diag = iv_pt(c->dual_gram[(size_t)i * d + i]);
        for (uint32_t p = 0; p < i; ++p) diag = iv_sub(diag, iv_sq(R[(size_t)p * d + i]));
        if (!(diag.lo > 0.0)) { pd = false; break; }
        Iv rii = iv_sqrt(diag);
        R[(size_t)i * d + i] = rii;
        detIv = iv_mul(detIv, diag);
        for (uint32_t j = i + 1u; j < d; ++j) {
            Iv s = iv_pt(c->dual_gram[(size_t)i * d + j]);
            for (uint32_t p = 0; p < i; ++p) s = iv_sub(s, iv_mul(R[(size_t)p * d + i], R[(size_t)p * d + j]));
            if (!iv_div(s, rii, &R[(size_t)i * d + j])) { pd = false; break; }
        }
    }
    rep.pd_ok = pd;
    if (!pd) { free(R); rep.fail_stage = "dual_gram_pd"; rep.total_sec = wall_sec() - t0; return rep; }

    /* Verify all k translates are distinct mod q (prevent duplicate-particle cheating!) */
    for (uint32_t a = 0; a < c->k; ++a) {
        for (uint32_t b = a + 1u; b < c->k; ++b) {
            bool same = true;
            for (uint32_t i = 0; i < d; ++i) {
                int32_t va = ((c->rat_num[(size_t)a * d + i] % (int32_t)c->q) + (int32_t)c->q) % (int32_t)c->q;
                int32_t vb = ((c->rat_num[(size_t)b * d + i] % (int32_t)c->q) + (int32_t)c->q) % (int32_t)c->q;
                if (va != vb) { same = false; break; }
            }
            if (same) { free(R); rep.fail_stage = "duplicate_translates"; rep.total_sec = wall_sec() - t0; return rep; }
        }
    }

    /* 2. Outward-rounded Fincke-Pohst enumeration */
    double boundSq = 1e300;
    for (uint32_t i = 0; i < d; ++i) {
        double cand = (double)c->q * (double)c->q * c->dual_gram[(size_t)i * d + i];
        if (cand < boundSq) boundSq = cand;
    }
    boundSq = out_up(boundSq * (1.0 + 1e-12));
    int32_t *m = (int32_t *)calloc(d, sizeof(int32_t));
    LbEnum st = {c, R, m, boundSq, boundSq, false, false, 0u, 0u};
    lb_recurse(&st, (int)d - 1, 0.0, true);
    free(m); free(R);
    rep.nodes = st.nodes;
    rep.vanished = st.vanished;
    rep.enum_ok = (!st.capped) && st.found && (st.minNonzeroLo > 0.0);
    if (!rep.enum_ok) { rep.fail_stage = "fincke_pohst_enum"; rep.total_sec = wall_sec() - t0; return rep; }

    /* 3. Outward-rounded unit-density stealth radius lower bound */
    Iv minSq = iv_pt(st.minNonzeroLo);
    Iv powMin = iv_pow_int(minSq, d / 2u);
    if (d & 1u) powMin = iv_mul(powMin, iv_sqrt(minSq));
    Iv rhoIv = iv_scale(iv_sqrt(detIv), (double)c->k);
    Iv rdIv, radIv;
    if (!iv_div(powMin, rhoIv, &rdIv) || !iv_nth_root(rdIv, d, &radIv)) {
        rep.fail_stage = "radius_nth_root"; rep.total_sec = wall_sec() - t0; return rep;
    }
    rep.derived_R_lo = radIv.lo;
    rep.bound_ok = isfinite(rep.derived_R_lo) && rep.derived_R_lo >= c->claimed_R_lo;
    if (!rep.bound_ok) { rep.fail_stage = "claimed_bound_check"; rep.total_sec = wall_sec() - t0; return rep; }

    rep.pass = rep.pd_ok && rep.enum_ok && rep.bound_ok;
    rep.total_sec = wall_sec() - t0;
    return rep;
}

/* ============================================================================
 * 7. Active 6/6 Tamper Rejection Tests + CLI Entry Point
 * ============================================================================ */
static bool run_ub_tamper_tests(StealthUbCert *c, double derived_R_hi) {
    int rejected = 0;
    /* T1: Corrupt Q0[0,0] negative -> must fail exact BigInt PD */
    { double sv = c->Q0.hi[0]; c->Q0.hi[0] = -1.0; UbReport r = verify_ub_cert(c); c->Q0.hi[0] = sv; if (!r.pass) rejected++; }
    /* T2: Corrupt Q1[0,0] (or G0_aug[0,0] for 3-pt CDS) negative -> must fail exact BigInt PD */
    if (c->has_3pt) {
        double sv = c->G0_aug.hi[0]; c->G0_aug.hi[0] = -1.0; UbReport r = verify_ub_cert(c); c->G0_aug.hi[0] = sv; if (!r.pass) rejected++;
    } else {
        double sv = c->Q1.hi[0]; c->Q1.hi[0] = -1.0; UbReport r = verify_ub_cert(c); c->Q1.hi[0] = sv; if (!r.pass) rejected++;
    }
    /* T3: Shrink s0 by 20% -> breaks tail nonpositivity or claimed bound */
    { double sv = c->s0; c->s0 *= 0.80; UbReport r = verify_ub_cert(c); c->s0 = sv; if (!r.pass) rejected++; }
    /* T4: Claim one ULP less than the rigorous upper endpoint. */
    { double sv = c->claimed_R_hi; c->claimed_R_hi = nextafter(derived_R_hi, 0.0); UbReport r = verify_ub_cert(c); c->claimed_R_hi = sv; if (!r.pass) rejected++; }
    /* T5: Corrupt dim += 2 -> must fail tail or bound check */
    { uint32_t sv = c->dim; c->dim += 2u; UbReport r = verify_ub_cert(c); c->dim = sv; if (!r.pass) rejected++; }
    /* T6: Break Q0 symmetry / order -> must fail exact BigInt PD */
    {
        if (c->Q0.order >= 2u) {
            double sv = c->Q0.hi[1]; c->Q0.hi[1] += 1.0;
            UbReport r = verify_ub_cert(c);
            c->Q0.hi[1] = sv;
            if (!r.pass) rejected++;
        } else {
            double sv = c->Q0.hi[0]; c->Q0.hi[0] = 0.0;
            UbReport r = verify_ub_cert(c);
            c->Q0.hi[0] = sv;
            if (!r.pass) rejected++;
        }
    }
    printf("  [TAMPER-TEST] %d/6 adversarial mutations REJECTED\n", rejected);
    return rejected == 6;
}

static bool run_lb_tamper_tests(StealthLbCert *c, double derived_R_lo) {
    int rejected = 0;
    /* T1: Corrupt dual_gram[0,0] negative -> must fail dual_gram_pd */
    { double sv = c->dual_gram[0]; c->dual_gram[0] = -1.0; LbReport r = verify_lb_cert(c); c->dual_gram[0] = sv; if (!r.pass) rejected++; }
    /* T2: Claim one ULP more than the rigorous lower endpoint. */
    { double sv = c->claimed_R_lo; c->claimed_R_lo = nextafter(derived_R_lo, INFINITY); LbReport r = verify_lb_cert(c); c->claimed_R_lo = sv; if (!r.pass) rejected++; }
    /* T3: Inflate num_translates k *= 2 -> lowers density-normalized R -> must fail */
    { uint32_t sv = c->k; c->k = (c->k > 1u) ? (c->k - 1u) : 2u;
      /* Wait: if k=1 we cannot index rat_num[1], so mutate dim/scale instead for k=1! */
      if (sv == 1u) {
          c->k = 1u;
          double gsv = c->dual_gram[0]; c->dual_gram[0] = 0.0;
          LbReport r = verify_lb_cert(c); c->dual_gram[0] = gsv;
          if (!r.pass) rejected++;
      } else {
          /* Corrupt a translate to equal translate 0 (duplicate particle!) */
          c->k = sv;
          int32_t *svRow = (int32_t *)malloc(c->dim * sizeof(int32_t));
          memcpy(svRow, c->rat_num + c->dim, c->dim * sizeof(int32_t));
          memcpy(c->rat_num + c->dim, c->rat_num, c->dim * sizeof(int32_t));
          LbReport r = verify_lb_cert(c);
          memcpy(c->rat_num + c->dim, svRow, c->dim * sizeof(int32_t));
          free(svRow);
          if (!r.pass) rejected++;
      }
    }
    /* T4: Corrupt dual_gram symmetry (if dim >= 2) or set NaN */
    {
        if (c->dim >= 2u) {
            double sv = c->dual_gram[1]; c->dual_gram[1] += 0.5;
            LbReport r = verify_lb_cert(c); c->dual_gram[1] = sv;
            if (!r.pass) rejected++;
        } else {
            double sv = c->dual_gram[0]; c->dual_gram[0] = NAN;
            LbReport r = verify_lb_cert(c); c->dual_gram[0] = sv;
            if (!r.pass) rejected++;
        }
    }
    /* T5: Shear dual_gram[0,0] down by 75% (d>=2 breaks aspect ratio -> drops R_LB; d==1 corrupts q=0) */
    {
        if (c->dim >= 2u) {
            double sv = c->dual_gram[0]; c->dual_gram[0] *= 0.25;
            LbReport r = verify_lb_cert(c); c->dual_gram[0] = sv;
            if (!r.pass) rejected++;
        } else {
            uint32_t sv = c->q; c->q = 0u;
            LbReport r = verify_lb_cert(c); c->q = sv;
            if (!r.pass) rejected++;
        }
    }
    /* T6: Inflate claimed_R_lo by +1e-6 -> must fail strict bound check */
    { double sv = c->claimed_R_lo; c->claimed_R_lo += 1e-6; LbReport r = verify_lb_cert(c); c->claimed_R_lo = sv; if (!r.pass) rejected++; }
    printf("  [TAMPER-TEST] %d/6 adversarial mutations REJECTED\n", rejected);
    return rejected == 6;
}

int main(int argc, char **argv) {
    Iv angle = clip_cyclic_cosine(iv_of(-2.0, 1.0), 39.0 / 32.0);
    Iv subnormal = iv_exp_pt(-720.0);
    if (!(angle.lo == -1.0 && angle.hi >= 0x1.a41a41a41a41bp-2 &&
          subnormal.lo <= 0x1.32769b92ap-1039 &&
          subnormal.hi >= nextafter(0x1.32769b92ap-1039, INFINITY))) {
        fprintf(stderr, "FAIL: cyclic cosine or subnormal exponential enclosure\n");
        return 3;
    }
    if (!verify_stealth_arithmetic_self_test()) {
        fprintf(stderr, "ERROR: stealth arithmetic self-test failed\n");
        return 3;
    }
    if (argc == 2 && strcmp(argv[1], "--self-test") == 0) {
        printf("STEALTH_C11_SELF_TEST PASS (qdi_lo_qd sub-limb 2^-240/2^-1074 + ddi_div opposite-sign limb verified)\n");
        return 0;
    }
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <certificate.json> [--tamper-test] [--sp3-cert <cds3.cert.json>] | --self-test\n", argv[0]);
        return 2;
    }
    const char *path = argv[1];
    const char *sp3Path = NULL;
    bool doTamper = false;
    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "--tamper-test") == 0) doTamper = true;
        else if (strcmp(argv[i], "--sp3-cert") == 0 && !sp3Path && i + 1 < argc) sp3Path = argv[++i];
        else { fprintf(stderr, "ERROR: invalid or incomplete option %s\n", argv[i]); return 2; }
    }

    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "ERROR: cannot open %s\n", path); return 2; }
    fseek(fp, 0, SEEK_END);
    long sz = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    char *buf = (char *)malloc((size_t)sz + 1u);
    if (!buf || fread(buf, 1, (size_t)sz, fp) != (size_t)sz) {
        fclose(fp); free(buf); fprintf(stderr, "ERROR: read failed\n"); return 2;
    }
    buf[sz] = '\0';
    fclose(fp);

    char fmt[64];
    if (!parse_str_key(buf, "format", fmt, sizeof(fmt))) {
        free(buf); fprintf(stderr, "ERROR: missing format key in %s\n", path); return 2;
    }

    if (strcmp(fmt, "calistra-stealth-ub-v1") == 0) {
        char meth[64];
        if (parse_str_key(buf, "method", meth, sizeof(meth)) &&
            (strcmp(meth, "lp_2pt_matern2") == 0 || strcmp(meth, "lp_2pt_matern2_qd") == 0)) {
            StealthMatern2Cert mcert;
            if (!load_matern2_cert(buf, &mcert)) {
                free(buf); fprintf(stderr, "ERROR: failed to parse %s\n", path); return 2;
            }
            free(buf);
            bool hasSp3 = false;
            double sp3Delta = 0.0;
            if (sp3Path != NULL) {
                FILE *sf = fopen(sp3Path, "rb");
                if (!sf) { free_matern2_cert(&mcert); fprintf(stderr, "ERROR: cannot open --sp3-cert %s\n", sp3Path); return 2; }
                fseek(sf, 0, SEEK_END); long ssz = ftell(sf); fseek(sf, 0, SEEK_SET);
                char *sbuf = (char *)malloc((size_t)ssz + 1u);
                if (!sbuf || fread(sbuf, 1, (size_t)ssz, sf) != (size_t)ssz) {
                    fclose(sf); free(sbuf); free_matern2_cert(&mcert); return 2;
                }
                sbuf[ssz] = '\0'; fclose(sf);
                StealthUbCert spCert;
                if (!load_ub_cert(sbuf, &spCert) || strcmp(spCert.method, "cds_3pt") != 0 || spCert.dim != mcert.dim) {
                    free(sbuf); free_ub_cert(&spCert); free_matern2_cert(&mcert);
                    fprintf(stderr, "ERROR: invalid chained --sp3-cert %s\n", sp3Path); return 2;
                }
                free(sbuf);
                UbReport spRep = verify_ub_cert(&spCert);
                free_ub_cert(&spCert);
                printf("  [CHAINED-SP3] %s | d=%u delta_SP3_hi=%.17g R_SP3_hi=%.16f | t=%.3fs | %s (%s)\n",
                       sp3Path, mcert.dim, spRep.derived_delta_hi, spRep.derived_R_hi,
                       spRep.total_sec, spRep.pass ? "VERIFIED" : "FAILED", spRep.fail_stage);
                if (!spRep.pass) { free_matern2_cert(&mcert); return 1; }
                hasSp3 = true;
                sp3Delta = spRep.derived_delta_hi;
            }
            Matern2Report rep = verify_matern2_cert(&mcert, hasSp3, sp3Delta);
            printf("[C11-STEALTH-UNCOND] %s | d=%u method=%s scope=%s D=%u src=%s | pd=%d tail=%d matern=%d bound=%d | gain=%.3e | R_UB=%.16f (claimed=%.16f) | R_exact=%a | t=%.3fs | %s (%s)\n",
                   path, mcert.dim, mcert.method, mcert.scope, mcert.D, mcert.sp_source,
                   rep.psd_ok ? 1 : 0, rep.tail_ok ? 1 : 0, rep.matern_ok ? 1 : 0, rep.bound_ok ? 1 : 0,
                   rep.gain_rel_lo, rep.derived_R_hi, mcert.claimed_R_hi, rep.derived_R_hi, rep.total_sec,
                   rep.pass ? "VERIFIED" : "FAILED", rep.fail_stage);
            bool ok = rep.pass;
            if (ok && doTamper) ok = run_matern2_tamper_tests(&mcert, hasSp3, sp3Delta, rep.gain_rel_lo, rep.derived_R_hi);
            free_matern2_cert(&mcert);
            return ok ? 0 : 1;
        }
        StealthUbCert cert;
        if (!load_ub_cert(buf, &cert)) {
            free(buf); fprintf(stderr, "ERROR: failed to parse %s\n", path); return 2;
        }
        free(buf);
        UbReport rep = verify_ub_cert(&cert);
        printf("[C11-STEALTH-UB] %s | d=%u method=%s scope=%s D=%u | pd=%d tail=%d bound=%d | R_UB=%.16f (claimed=%.16f) | R_exact=%a | t=%.3fs | %s (%s)\n",
               path, cert.dim, cert.method, cert.scope, cert.D,
               rep.psd_ok ? 1 : 0, rep.tail_ok ? 1 : 0, rep.bound_ok ? 1 : 0,
               rep.derived_R_hi, cert.claimed_R_hi, rep.derived_R_hi, rep.total_sec,
               rep.pass ? "VERIFIED" : "FAILED", rep.fail_stage);
        printf("  center_density_upper_exact=%a\n", rep.derived_delta_hi);
        bool ok = rep.pass;
        if (ok && doTamper) ok = run_ub_tamper_tests(&cert, rep.derived_R_hi);
        free_ub_cert(&cert);
        return ok ? 0 : 1;
    }

    if (strcmp(fmt, "calistra-stealth-lb-v1") == 0) {
        StealthLbCert cert;
        if (!load_lb_cert(buf, &cert)) {
            free(buf); fprintf(stderr, "ERROR: failed to parse %s\n", path); return 2;
        }
        free(buf);
        LbReport rep = verify_lb_cert(&cert);
        printf("[C11-STEALTH-LB] %s | d=%u k=%u q=%u (%s) | pd=%d enum=%d bound=%d | R_LB=%.16f (claimed=%.16f) | R_exact=%a | vanished=%llu nodes=%llu | t=%.3fs | %s (%s)\n",
               path, cert.dim, cert.k, cert.q, cert.name,
               rep.pd_ok ? 1 : 0, rep.enum_ok ? 1 : 0, rep.bound_ok ? 1 : 0,
               rep.derived_R_lo, cert.claimed_R_lo, rep.derived_R_lo,
               (unsigned long long)rep.vanished, (unsigned long long)rep.nodes, rep.total_sec,
               rep.pass ? "VERIFIED" : "FAILED", rep.fail_stage);
        bool ok = rep.pass;
        if (ok && doTamper) ok = run_lb_tamper_tests(&cert, rep.derived_R_lo);
        free_lb_cert(&cert);
        return ok ? 0 : 1;
    }

    free(buf);
    fprintf(stderr, "ERROR: unknown format '%s'\n", fmt);
    return 2;
}
