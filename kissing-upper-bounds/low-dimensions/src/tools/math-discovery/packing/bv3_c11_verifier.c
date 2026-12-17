/* =============================================================================
 * Bachoc-Vallentin three-point verifier (ISO C11)
 * =============================================================================
 * Build verify-bv3-c11 with cnc-build. The optional native profiling
 * dependency has no role in the proof. The independent arithmetic is
 * self-contained and does not link the SDP solver.
 *   1. Exact arbitrary-precision Fraction-Free Bareiss L*D*L^T factorization with
 *      explicit per-entry self-certifying integer identity
 *        p_k * M^(k+1)[i,j] + M^(k)[k,i]*M^(k)[k,j] == M^(k)[k,k]*M^(k)[i,j]
 *      and strictly positive pivots p_{k+1} = M^(k)[k,k] > 0 (proving A = L*D*L^T
 *      with D > 0 by induction on exact Schur complements) for G_0..G_d and b,
 *      plus exact a_k >= 0.
 *   2. Centered 384-bit fixed-point arithmetic (2^-192 units and outward
 *      binary64 radii) for monomial reconstruction and Bernstein conversion.
 *   3. Full interval proofs by subdivision in one and three dimensions.
 *   4. Retained pair, triple and moment bounds at integer cardinality.
 * ============================================================================= */

#include <ctype.h>
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef CNC_BV3_TIMING
#include <cnc_timing_c.h>
#define BV3_TICK(name) const uint64_t name=cnc_timing_ticks()
#define BV3_SPAN(site,begin) cnc_timing_span(cnc_timing_intern("bv3." site),begin,cnc_timing_ticks())
#else
#define BV3_TICK(name) ((void)0)
#define BV3_SPAN(site,begin) ((void)0)
#endif

static double now_sec(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static void* xmalloc(size_t n) {
    void* p = malloc(n ? n : 1u);
    if (!p) { fprintf(stderr, "OOM\n"); exit(2); }
    return p;
}
static void* xcalloc(size_t n, size_t sz) {
    void* p = calloc(n ? n : 1u, sz);
    if (!p) { fprintf(stderr, "OOM\n"); exit(2); }
    return p;
}
static void* xrealloc(void* p, size_t n) {
    void* q = realloc(p, n ? n : 1u);
    if (!q) { fprintf(stderr, "OOM\n"); exit(2); }
    return q;
}

/* =============================================================================
 * 1. Exact Arbitrary-Precision Signed Integer (Base 2^32) + Exact Rational
 * ============================================================================= */
typedef struct {
    int8_t sign;      /* -1, 0, +1 */
    uint32_t len;
    uint32_t cap;
    uint32_t* d;      /* little-endian base 2^32 */
} BigInt;

static BigInt bi_zero(void) {
    BigInt z = {0, 0, 0, NULL};
    return z;
}
static void bi_free(BigInt* a) {
    free(a->d);
    a->d = NULL; a->len = 0; a->cap = 0; a->sign = 0;
}
static void bi_trim(BigInt* a) {
    while (a->len > 0 && a->d[a->len - 1] == 0u) --a->len;
    if (a->len == 0) a->sign = 0;
}
static BigInt bi_clone(const BigInt* a) {
    if (a->sign == 0 || a->len == 0) return bi_zero();
    BigInt r = {a->sign, a->len, a->len, (uint32_t*)xmalloc(a->len * sizeof(uint32_t))};
    memcpy(r.d, a->d, a->len * sizeof(uint32_t));
    return r;
}
static BigInt bi_from_u64(uint64_t mag, int8_t sign) {
    if (mag == 0 || sign == 0) return bi_zero();
    uint32_t lo = (uint32_t)mag;
    uint32_t hi = (uint32_t)(mag >> 32);
    uint32_t len = hi ? 2u : 1u;
    BigInt r = {sign, len, len, (uint32_t*)xmalloc(len * sizeof(uint32_t))};
    r.d[0] = lo;
    if (hi) r.d[1] = hi;
    return r;
}
static BigInt bi_one(void) { return bi_from_u64(1u, 1); }
static BigInt bi_abs(const BigInt* a) {
    BigInt r = bi_clone(a);
    if (r.sign < 0) r.sign = 1;
    return r;
}
static bool bi_is_zero(const BigInt* a) { return a->sign == 0; }
static bool bi_is_pos(const BigInt* a) { return a->sign > 0; }
static bool bi_is_neg(const BigInt* a) { return a->sign < 0; }

static int bi_cmp_abs(const BigInt* a, const BigInt* b) {
    if (a->len != b->len) return (a->len < b->len) ? -1 : 1;
    for (uint32_t i = a->len; i > 0; --i) {
        if (a->d[i - 1] != b->d[i - 1]) return (a->d[i - 1] < b->d[i - 1]) ? -1 : 1;
    }
    return 0;
}
static int bi_cmp(const BigInt* a, const BigInt* b) {
    if (a->sign != b->sign) return (a->sign < b->sign) ? -1 : 1;
    if (a->sign == 0) return 0;
    return (a->sign > 0) ? bi_cmp_abs(a, b) : -bi_cmp_abs(a, b);
}
static bool bi_eq(const BigInt* a, const BigInt* b) { return bi_cmp(a, b) == 0; }

static int c11_clz32(uint32_t x) {
    int n = 0;
    while ((x & 0x80000000u) == 0u) { x <<= 1; ++n; }
    return n;
}
static int c11_ctz32(uint32_t x) {
    int n = 0;
    while ((x & 1u) == 0u) { x >>= 1; ++n; }
    return n;
}
static int c11_clz64(uint64_t x) {
    int n = 0;
    while ((x & (UINT64_C(1) << 63)) == 0u) { x <<= 1; ++n; }
    return n;
}

static size_t bi_ctz(const BigInt* a) {
    if (a->sign == 0) return 0;
    size_t tz = 0;
    for (uint32_t i = 0; i < a->len; ++i) {
        if (a->d[i] == 0u) tz += 32u;
        else { tz += (size_t)c11_ctz32(a->d[i]); break; }
    }
    return tz;
}

static BigInt bi_add_abs(const BigInt* a, const BigInt* b, int8_t sign) {
    uint32_t n = (a->len > b->len) ? a->len : b->len;
    BigInt r = {sign, 0, n + 1u, (uint32_t*)xmalloc((n + 1u) * sizeof(uint32_t))};
    uint64_t carry = 0;
    for (uint32_t i = 0; i < n; ++i) {
        uint64_t av = (i < a->len) ? a->d[i] : 0u;
        uint64_t bv = (i < b->len) ? b->d[i] : 0u;
        uint64_t s = av + bv + carry;
        r.d[i] = (uint32_t)s;
        carry = s >> 32;
    }
    r.len = n;
    if (carry) r.d[r.len++] = (uint32_t)carry;
    bi_trim(&r);
    return r;
}
/* Assumes |a| >= |b| */
static BigInt bi_sub_abs(const BigInt* a, const BigInt* b, int8_t sign) {
    BigInt r = {sign, a->len, a->len, (uint32_t*)xmalloc((a->len ? a->len : 1u) * sizeof(uint32_t))};
    int64_t borrow = 0;
    for (uint32_t i = 0; i < a->len; ++i) {
        int64_t av = (int64_t)a->d[i];
        int64_t bv = (i < b->len) ? (int64_t)b->d[i] : 0;
        int64_t d = av - bv - borrow;
        if (d < 0) { d += ((int64_t)1 << 32); borrow = 1; }
        else borrow = 0;
        r.d[i] = (uint32_t)d;
    }
    bi_trim(&r);
    return r;
}
static BigInt bi_add(const BigInt* a, const BigInt* b) {
    if (a->sign == 0) return bi_clone(b);
    if (b->sign == 0) return bi_clone(a);
    if (a->sign == b->sign) return bi_add_abs(a, b, a->sign);
    int c = bi_cmp_abs(a, b);
    if (c == 0) return bi_zero();
    return (c > 0) ? bi_sub_abs(a, b, a->sign) : bi_sub_abs(b, a, b->sign);
}
static BigInt bi_sub(const BigInt* a, const BigInt* b) {
    if (b->sign == 0) return bi_clone(a);
    BigInt nb = *b;
    nb.sign = (int8_t)(-nb.sign);
    return bi_add(a, &nb);
}
static BigInt bi_mul(const BigInt* a, const BigInt* b) {
    if (a->sign == 0 || b->sign == 0) return bi_zero();
    uint32_t n = a->len + b->len;
    BigInt r = {(int8_t)(a->sign * b->sign), n, n, (uint32_t*)xcalloc(n, sizeof(uint32_t))};
    for (uint32_t i = 0; i < a->len; ++i) {
        uint64_t ai = a->d[i];
        uint64_t carry = 0;
        for (uint32_t j = 0; j < b->len; ++j) {
            uint64_t cur = (uint64_t)r.d[i + j] + ai * (uint64_t)b->d[j] + carry;
            r.d[i + j] = (uint32_t)cur;
            carry = cur >> 32;
        }
        uint32_t k = i + b->len;
        while (carry) {
            uint64_t cur = (uint64_t)r.d[k] + carry;
            r.d[k] = (uint32_t)cur;
            carry = cur >> 32;
            ++k;
        }
    }
    bi_trim(&r);
    return r;
}
static BigInt bi_shl(const BigInt* a, size_t bits) {
    if (a->sign == 0 || bits == 0) return bi_clone(a);
    uint32_t ws = (uint32_t)(bits / 32u);
    uint32_t bs = (uint32_t)(bits % 32u);
    uint32_t n = ws + a->len + 1u;
    BigInt r = {a->sign, n, n, (uint32_t*)xcalloc(n, sizeof(uint32_t))};
    if (bs == 0u) {
        memcpy(r.d + ws, a->d, a->len * sizeof(uint32_t));
    } else {
        uint32_t carry = 0;
        for (uint32_t i = 0; i < a->len; ++i) {
            r.d[ws + i] = (a->d[i] << bs) | carry;
            carry = a->d[i] >> (32u - bs);
        }
        r.d[ws + a->len] = carry;
    }
    bi_trim(&r);
    return r;
}
static BigInt bi_shr_sticky(const BigInt* a, size_t bits, bool* out_sticky) {
    *out_sticky = false;
    if (a->sign == 0 || bits == 0) return bi_clone(a);
    uint32_t ws = (uint32_t)(bits / 32u);
    uint32_t bs = (uint32_t)(bits % 32u);
    if (ws >= a->len) { *out_sticky = true; return bi_zero(); }
    for (uint32_t i = 0; i < ws; ++i) if (a->d[i] != 0u) { *out_sticky = true; break; }
    if (bs != 0u && (a->d[ws] & ((1u << bs) - 1u)) != 0u) *out_sticky = true;
    uint32_t rl = a->len - ws;
    BigInt r = {a->sign, rl, rl, (uint32_t*)xmalloc(rl * sizeof(uint32_t))};
    if (bs == 0u) {
        memcpy(r.d, a->d + ws, rl * sizeof(uint32_t));
    } else {
        for (uint32_t i = 0; i < rl; ++i) {
            uint32_t lo = a->d[ws + i] >> bs;
            uint32_t hi = (i + 1u < rl) ? (a->d[ws + i + 1u] << (32u - bs)) : 0u;
            r.d[i] = lo | hi;
        }
    }
    bi_trim(&r);
    return r;
}
static void u96_divmod_u64(uint64_t rem_in, uint32_t limb, uint64_t d,
                           uint32_t* q_out, uint64_t* rem_out) {
    if (d <= UINT64_C(0xFFFFFFFF)) {
        uint64_t cur = (rem_in << 32) | (uint64_t)limb;
        *q_out = (uint32_t)(cur / d);
        *rem_out = cur % d;
        return;
    }
    uint64_t rem = rem_in;
    uint32_t q = 0u;
    for (int b = 31; b >= 0; --b) {
        int carry = (rem >> 63) != 0u;
        rem = (rem << 1) | ((limb >> b) & 1u);
        if (carry || rem >= d) {
            rem -= d;
            q |= (1u << b);
        }
    }
    *q_out = q;
    *rem_out = rem;
}
static BigInt bi_div_rem_u64(const BigInt* a, uint64_t d, uint64_t* out_rem) {
    *out_rem = 0;
    if (a->sign == 0) return bi_zero();
    BigInt q = {a->sign, a->len, a->len, (uint32_t*)xmalloc(a->len * sizeof(uint32_t))};
    uint64_t rem = 0;
    for (uint32_t i = a->len; i > 0; --i) {
        u96_divmod_u64(rem, a->d[i - 1], d, &q.d[i - 1], &rem);
    }
    bi_trim(&q);
    *out_rem = rem;
    return q;
}

/* Exact division a / b (Knuth Algorithm D in base 2^32; caller verifies exact algebraic identity!) */
static bool bi_div_exact_raw(const BigInt* a, const BigInt* b, BigInt* q_out) {
    if (b->sign == 0) return false;
    if (a->sign == 0) { *q_out = bi_zero(); return true; }
    int8_t osgn = (int8_t)(a->sign * b->sign);
    int c = bi_cmp_abs(a, b);
    if (c < 0) return false;
    if (c == 0) { *q_out = bi_from_u64(1u, osgn); return true; }
    if (b->len == 1u) {
        uint64_t rem = 0;
        BigInt q = bi_div_rem_u64(a, b->d[0], &rem);
        if (rem != 0) { bi_free(&q); return false; }
        q.sign = osgn;
        bi_trim(&q);
        *q_out = q;
        return true;
    }
    uint32_t norm = (uint32_t)c11_clz32(b->d[b->len - 1]);
    BigInt ua = bi_abs(a), va = bi_abs(b);
    BigInt u = bi_shl(&ua, norm), v = bi_shl(&va, norm);
    bi_free(&ua); bi_free(&va);
    uint32_t n = v.len;
    uint32_t m = u.len - n;
    u.d = (uint32_t*)xrealloc(u.d, (size_t)(u.len + 1u) * sizeof(uint32_t));
    u.d[u.len] = 0u;
    u.cap = u.len + 1u;
    u.len = m + n + 1u;
    BigInt q = {osgn, m + 1u, m + 1u, (uint32_t*)xcalloc(m + 1u, sizeof(uint32_t))};
    uint64_t vn1 = v.d[n - 1], vn2 = v.d[n - 2];
    const uint64_t BASE = (uint64_t)1u << 32;

    for (uint32_t jj = m + 1u; jj > 0; --jj) {
        uint32_t j = jj - 1u;
        uint64_t u2 = ((uint64_t)u.d[j + n] << 32) | (uint64_t)u.d[j + n - 1];
        uint64_t qhat = u2 / vn1;
        uint64_t rhat = u2 % vn1;
        while (qhat >= BASE || qhat * vn2 > (rhat << 32) + (uint64_t)u.d[j + n - 2]) {
            --qhat;
            rhat += vn1;
            if (rhat >= BASE) break;
        }
        uint64_t borrow = 0;
        for (uint32_t i = 0; i < n; ++i) {
            uint64_t p = qhat * (uint64_t)v.d[i];
            uint64_t sub_amt = (p & UINT64_C(0xFFFFFFFF)) + borrow;
            uint64_t sub_lo = sub_amt & UINT64_C(0xFFFFFFFF);
            uint64_t u_val = (uint64_t)u.d[j + i];
            if (u_val >= sub_lo) {
                u.d[j + i] = (uint32_t)(u_val - sub_lo);
                borrow = (p >> 32) + (sub_amt >> 32);
            } else {
                u.d[j + i] = (uint32_t)(u_val + BASE - sub_lo);
                borrow = (p >> 32) + (sub_amt >> 32) + 1u;
            }
        }
        int64_t top_sub = (int64_t)(uint64_t)u.d[j + n] - (int64_t)borrow;
        if (top_sub < 0) {
            --qhat;
            uint64_t carry = 0;
            for (uint32_t i = 0; i < n; ++i) {
                uint64_t s = (uint64_t)u.d[j + i] + (uint64_t)v.d[i] + carry;
                u.d[j + i] = (uint32_t)s;
                carry = s >> 32;
            }
            top_sub += (int64_t)carry;
        }
        u.d[j + n] = (uint32_t)top_sub;
        q.d[j] = (uint32_t)qhat;
    }
    bool rem_nz = false;
    for (uint32_t i = 0; i < u.len; ++i) if (u.d[i] != 0u) { rem_nz = true; break; }
    bi_free(&u); bi_free(&v);
    if (rem_nz) { bi_free(&q); return false; }
    bi_trim(&q);
    *q_out = q;
    return true;
}

/* =============================================================================
 * 2. Direct ASCII Hex-Float Parser (No strtod!) + Self-Certifying Rational LDL^T
 * ============================================================================= */
typedef struct {
    BigInt mant;
    int32_t exp2;
} ExactDyadic;

static void dy_free(ExactDyadic* d) { bi_free(&d->mant); d->exp2 = 0; }
static ExactDyadic dy_clone(const ExactDyadic* d) {
    ExactDyadic r = {bi_clone(&d->mant), d->exp2};
    return r;
}
static bool dy_parse_hex(const char* s, ExactDyadic* out) {
    size_t p = 0;
    int8_t sgn = 1;
    if (s[p] == '+' || s[p] == '-') { if (s[p] == '-') sgn = -1; ++p; }
    if (s[p] != '0' || (s[p + 1] != 'x' && s[p + 1] != 'X')) return false;
    p += 2;
    BigInt mant = bi_zero();
    int32_t frac_nib = 0;
    bool seen_dot = false, seen_dig = false;
    while (s[p] && s[p] != 'p' && s[p] != 'P') {
        char c = s[p++];
        if (c == '.') { if (seen_dot) { bi_free(&mant); return false; } seen_dot = true; continue; }
        uint64_t nib = 0;
        if (c >= '0' && c <= '9') nib = (uint64_t)(c - '0');
        else if (c >= 'a' && c <= 'f') nib = (uint64_t)(c - 'a' + 10);
        else if (c >= 'A' && c <= 'F') nib = (uint64_t)(c - 'A' + 10);
        else { bi_free(&mant); return false; }
        seen_dig = true;
        BigInt sh = bi_shl(&mant, 4u);
        BigInt nb = bi_from_u64(nib, 1);
        BigInt sum = bi_add(&sh, &nb);
        bi_free(&mant); bi_free(&sh); bi_free(&nb);
        mant = sum;
        if (seen_dot) ++frac_nib;
    }
    if (!seen_dig || (s[p] != 'p' && s[p] != 'P')) { bi_free(&mant); return false; }
    ++p;
    char* ep = NULL;
    long exp_p = strtol(s + p, &ep, 10);
    if (ep == s + p || *ep != '\0') { bi_free(&mant); return false; }
    if (bi_is_zero(&mant)) { out->mant = bi_zero(); out->exp2 = 0; return true; }
    mant.sign = sgn;
    size_t tz = bi_ctz(&mant);
    bool dummy = false;
    out->mant = bi_shr_sticky(&mant, tz, &dummy);
    bi_free(&mant);
    out->exp2 = (int32_t)exp_p - 4 * frac_nib + (int32_t)tz;
    return true;
}
static ExactDyadic dy_add_exact(const ExactDyadic* a, const ExactDyadic* b) {
    if (bi_is_zero(&a->mant)) return dy_clone(b);
    if (bi_is_zero(&b->mant)) return dy_clone(a);
    int32_t me = (a->exp2 < b->exp2) ? a->exp2 : b->exp2;
    BigInt va = bi_shl(&a->mant, (size_t)(a->exp2 - me));
    BigInt vb = bi_shl(&b->mant, (size_t)(b->exp2 - me));
    BigInt s = bi_add(&va, &vb);
    bi_free(&va); bi_free(&vb);
    if (bi_is_zero(&s)) { ExactDyadic z = {bi_zero(), 0}; return z; }
    size_t tz = bi_ctz(&s);
    bool dummy = false;
    ExactDyadic out = {bi_shr_sticky(&s, tz, &dummy), me + (int32_t)tz};
    bi_free(&s);
    return out;
}

typedef struct {
    size_t side, count;
    BigInt *reduced;
    BigInt pivot;
    int32_t exponent;
    uint64_t probe, mask;
} ExactSchur;

/* Eliminate a variable whose gradient at the origin is negative.
 * Choose the largest scalar quadratic improvement, comparing g_i^2/A_ii
 * exactly by cross multiplication. The choice is only a hint. The final
 * exclusion rechecks every remaining sign at the size being excluded. */
static size_t bv3_choose_pivot(const BigInt *a,size_t m,size_t k,uint64_t probe) {
    const size_t c=m-2u;
    BigInt n=bi_from_u64(probe,1), best=bi_zero();
    size_t pick=c;
    for (size_t i=k;i<c;++i) {
        BigInt z=bi_mul(a+i*m+c+1u,&n), g=bi_add(a+i*m+c,&z);
        bi_free(&z);
        if (bi_is_neg(&g)) {
            BigInt sq=bi_mul(&g,&g);
            bool take=pick==c;
            if (!take) {
                BigInt l=bi_mul(&sq,a+pick*m+pick), r=bi_mul(&best,a+i*m+i);
                take=bi_cmp(&l,&r)>0;
                bi_free(&l); bi_free(&r);
            }
            if (take) { bi_free(&best); best=sq; pick=i; }
            else bi_free(&sq);
        }
        bi_free(&g);
    }
    bi_free(&best); bi_free(&n);
    return pick;
}

static bool verify_exact_schur(size_t m, const ExactDyadic *mat, size_t *fail_piv,
                               const char **reason, ExactSchur *stop) {
    if (m == 0) { *reason = "BAD_MATRIX_SHAPE"; return false; }
    int32_t min_e = 0;
    bool have_nz = false;
    for (size_t q = 0; q < m * m; ++q) {
        if (!bi_is_zero(&mat[q].mant)) {
            if (!have_nz || mat[q].exp2 < min_e) min_e = mat[q].exp2;
            have_nz = true;
        }
    }
    if (!have_nz) { *fail_piv = 0; *reason = "ZERO_MATRIX_NOT_PD"; return false; }

    BigInt* A = (BigInt*)xmalloc(m * m * sizeof(BigInt));
    for (size_t q = 0; q < m * m; ++q) {
        A[q] = bi_is_zero(&mat[q].mant) ? bi_zero() : bi_shl(&mat[q].mant, (size_t)(mat[q].exp2 - min_e));
    }
    bool ok = true;
    for (size_t i = 0; i < m && ok; ++i) {
        for (size_t j = i + 1; j < m; ++j) {
            if (!bi_eq(&A[i * m + j], &A[j * m + i])) {
                *fail_piv = i; *reason = "MATRIX_NOT_EXACTLY_SYMMETRIC"; ok = false; break;
            }
        }
    }
    /* Exact fraction-free Bareiss Schur-complement L*D*L^T certification.
     * At step k, M^(k) holds p_k * S^(k) in its upper triangle (p_0 = 1, S^(0) = A).
     * Checking p_{k+1} = M^(k)[k,k] > 0 and the exact integer identity
     *   p_k * M^(k+1)[i,j] + M^(k)[k,i] * M^(k)[k,j] == M^(k)[k,k] * M^(k)[i,j]
     * for every k < i <= j < m proves S^(k+1) = S^(k) - (1/(p_k*p_{k+1})) v_k v_k^T
     * with ZERO trust in division and ZERO GCD blowup => A = L*D*L^T with D > 0. */
    BigInt prev_piv = bi_one();
    const size_t pivots=stop ? stop->count : m;
    if (pivots>m) ok=false;
    uint8_t degree[40]={0};
    if (stop && stop->probe) {
        if (m<3u || m>42u || pivots!=m-2u) ok=false;
        else for (size_t i=0;i<m-2u;++i) degree[i]=(uint8_t)(m-2u-i);
    }
    for (size_t k = 0; k < pivots && ok; ++k) {
        if (stop && stop->probe) {
            const size_t r=bv3_choose_pivot(A,m,k,stop->probe);
            if (r==m-2u) { stop->count=k; break; }
            stop->mask|=UINT64_C(1)<<(degree[r]-1u);
            if (r!=k) {
                /* Symmetric permutation of the live upper triangle.
                 * The (k,r) entry is fixed by the transposition. */
                degree[r]=degree[k];
                for (size_t j=k;j<m;++j) if (j!=r) {
                    size_t at=j==k?r*m+r:(j<r?j*m+r:r*m+j);
                    BigInt tmp=A[k*m+j]; A[k*m+j]=A[at]; A[at]=tmp;
                }
            }
        }
        const BigInt* pk = &A[k * m + k];
        if (!bi_is_pos(pk)) {
            *fail_piv = k; *reason = "NONPOSITIVE_LDLT_PIVOT"; ok = false; break;
        }
        for (size_t i = k + 1; i < m && ok; ++i) {
            const BigInt* mki = &A[k * m + i];
            for (size_t j = i; j < m; ++j) {
                const BigInt* mkj = &A[k * m + j];
                BigInt prod_diag = bi_mul(pk, &A[i * m + j]);
                BigInt prod_off  = bi_mul(mki, mkj);
                BigInt num       = bi_sub(&prod_diag, &prod_off);
                BigInt nxt;
                if (k == 0) {
                    nxt = num;
                    BigInt lhs = bi_add(&nxt, &prod_off);
                    bool eq = bi_eq(&lhs, &prod_diag);
                    bi_free(&lhs);
                    if (!eq) {
                        bi_free(&nxt); bi_free(&prod_diag); bi_free(&prod_off);
                        *fail_piv = k; *reason = "LDLT_RECONSTRUCTION_MISMATCH"; ok = false; break;
                    }
                } else {
                    if (!bi_div_exact_raw(&num, &prev_piv, &nxt)) {
                        bi_free(&num); bi_free(&prod_diag); bi_free(&prod_off);
                        *fail_piv = k; *reason = "LDLT_RECONSTRUCTION_MISMATCH"; ok = false; break;
                    }
                    bi_free(&num);
                    BigInt lhs1 = bi_mul(&prev_piv, &nxt);
                    BigInt lhs  = bi_add(&lhs1, &prod_off);
                    bool eq = bi_eq(&lhs, &prod_diag);
                    bi_free(&lhs1); bi_free(&lhs);
                    if (!eq) {
                        bi_free(&nxt); bi_free(&prod_diag); bi_free(&prod_off);
                        *fail_piv = k; *reason = "LDLT_RECONSTRUCTION_MISMATCH"; ok = false; break;
                    }
                }
                bi_free(&prod_diag); bi_free(&prod_off);
                bi_free(&A[i * m + j]);
                A[i * m + j] = nxt;
            }
        }
        bi_free(&prev_piv);
        prev_piv = A[k * m + k];
        A[k * m + k] = bi_zero();
        for (size_t col = k + 1; col < m; ++col) {
            bi_free(&A[k * m + col]);
            A[k * m + col] = bi_zero();
        }
    }
    if (ok && stop) {
        stop->side=m;
        stop->reduced=A;
        stop->pivot=prev_piv;
        stop->exponent=min_e;
        return true;
    }
    bi_free(&prev_piv);
    for (size_t q = 0; q < m * m; ++q) bi_free(&A[q]);
    free(A);
    return ok;
}

static bool verify_exact_rational_ldlt_pd(size_t m, const ExactDyadic* mat, size_t* fail_piv, const char** reason) {
    return verify_exact_schur(m,mat,fail_piv,reason,NULL);
}

static inline void u64_mul_wide(uint64_t a, uint64_t b, uint64_t* lo, uint64_t* hi) {
    uint64_t al = a & UINT64_C(0xFFFFFFFF), ah = a >> 32;
    uint64_t bl = b & UINT64_C(0xFFFFFFFF), bh = b >> 32;
    uint64_t p00 = al * bl;
    uint64_t p01 = al * bh;
    uint64_t p10 = ah * bl;
    uint64_t p11 = ah * bh;
    uint64_t mid = (p00 >> 32) + (p01 & UINT64_C(0xFFFFFFFF)) + (p10 & UINT64_C(0xFFFFFFFF));
    *lo = (p00 & UINT64_C(0xFFFFFFFF)) | (mid << 32);
    *hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
}

static uint64_t* build_binom(size_t max_n) {
    size_t st = max_n + 1u;
    uint64_t* c = (uint64_t*)xcalloc(st * st, sizeof(uint64_t));
    for (size_t n = 0; n <= max_n; ++n) {
        c[n * st + 0] = 1u;
        c[n * st + n] = 1u;
        for (size_t k = 1; k < n; ++k) c[n * st + k] = c[(n - 1) * st + (k - 1)] + c[(n - 1) * st + k];
    }
    return c;
}

/* Integer-only consumers share the exact pivots and Bernstein arithmetic. */
#ifndef CNC_BV3_LDLT_ONLY
/* =============================================================================
 * 3. Zero-Malloc Stack-Allocated 384-Bit Centered Fixed-Point Balls (FixIv, 2^-192)
 *    + Bit-Exact IEEE-754 Iv64
 *    Each FixIv represents [mid * 2^-192 - rad, mid * 2^-192 + rad] with rad >= 0:
 *    - 3 fractional limbs (192 bits = 1.6e-58) + 3 signed integer limbs (192 bits = +-3.1e57)
 *    - 1 integer multiply per fx_mul (vs 2-4 in endpoint intervals) and 56 B/elem (vs 128 B).
 * ============================================================================= */
#define FIX_BITS 192u
#define FIX_LIMBS 3
#define I384_LIMBS 6

typedef struct {
    uint64_t w[I384_LIMBS]; /* 384-bit little-endian two's complement (w[3] = 2^0, 192 frac + 191 int bits) */
} I384;

typedef struct {
    I384 mid;
    double rad; /* non-negative outward-rounded radius in real units (exact 0.0 for exact dyadics) */
} FixIv;

typedef struct {
    double lo;
    double hi;
} Iv64;

/* Bit-exact IEEE-754 binary64 nextafter(-INF / +INF), verified at startup against libm nextafter(). */
static inline double ndown(double x) {
    if (!(x == x) || x == -INFINITY) return x;
    if (x == INFINITY) return DBL_MAX;
    uint64_t u;
    if (x == 0.0) {
        u = UINT64_C(0x8000000000000001);
        memcpy(&x, &u, sizeof(x));
        return x;
    }
    memcpy(&u, &x, sizeof(u));
    if (x > 0.0) --u; else ++u;
    memcpy(&x, &u, sizeof(x));
    return x;
}
static inline double nup(double x) {
    if (!(x == x) || x == INFINITY) return x;
    if (x == -INFINITY) return -DBL_MAX;
    uint64_t u;
    if (x == 0.0) {
        u = UINT64_C(0x0000000000000001);
        memcpy(&x, &u, sizeof(x));
        return x;
    }
    memcpy(&u, &x, sizeof(u));
    if (x > 0.0) ++u; else --u;
    memcpy(&x, &u, sizeof(x));
    return x;
}
static bool verify_ieee754_self_test(void) {
    if (sizeof(double) != 8u || FLT_RADIX != 2 || DBL_MANT_DIG != 53) return false;
    const double probes[] = {0.0, -0.0, 1.0, -1.0, DBL_MIN, -DBL_MIN, 1e100, -1e100};
    for (size_t i = 0; i < sizeof(probes) / sizeof(probes[0]); ++i) {
        double v = probes[i];
        if (nup(v) != nextafter(v, INFINITY)) return false;
        if (ndown(v) != nextafter(v, -INFINITY)) return false;
    }
    return true;
}
static inline Iv64 iv_pt(double x)   { Iv64 r = {x, x}; return r; }
static inline Iv64 iv_add(Iv64 a, Iv64 b) { Iv64 r = {ndown(a.lo + b.lo), nup(a.hi + b.hi)}; return r; }
static inline Iv64 iv_sub(Iv64 a, Iv64 b) { Iv64 r = {ndown(a.lo - b.hi), nup(a.hi - b.lo)}; return r; }
static inline Iv64 iv_avg(Iv64 a, Iv64 b) { Iv64 r = {ndown((a.lo + b.lo) * 0.5), nup((a.hi + b.hi) * 0.5)}; return r; }
static inline Iv64 iv_scale(Iv64 a, double c) {
    if (c >= 0.0) { Iv64 r = {ndown(a.lo * c), nup(a.hi * c)}; return r; }
    else          { Iv64 r = {ndown(a.hi * c), nup(a.lo * c)}; return r; }
}
static inline Iv64 iv_mul(Iv64 a, Iv64 b) {
    double p0 = a.lo * b.lo, p1 = a.lo * b.hi, p2 = a.hi * b.lo, p3 = a.hi * b.hi;
    double mn = p0 < p1 ? p0 : p1; if (p2 < mn) mn = p2; if (p3 < mn) mn = p3;
    double mx = p0 > p1 ? p0 : p1; if (p2 > mx) mx = p2; if (p3 > mx) mx = p3;
    Iv64 r = {ndown(mn), nup(mx)};
    return r;
}
static inline Iv64 iv_sqr(Iv64 a) {
    if (a.lo >= 0.0) { Iv64 r = {ndown(a.lo * a.lo), nup(a.hi * a.hi)}; return r; }
    if (a.hi <= 0.0) { Iv64 r = {ndown(a.hi * a.hi), nup(a.lo * a.lo)}; return r; }
    double m = (-a.lo > a.hi) ? -a.lo : a.hi;
    Iv64 r = {0.0, nup(m * m)};
    return r;
}
static inline bool iv_div(Iv64 a, Iv64 b, Iv64* out) {
    if (b.lo <= 0.0 && b.hi >= 0.0) return false;
    double q0 = a.lo / b.lo, q1 = a.lo / b.hi, q2 = a.hi / b.lo, q3 = a.hi / b.hi;
    double mn = q0 < q1 ? q0 : q1; if (q2 < mn) mn = q2; if (q3 < mn) mn = q3;
    double mx = q0 > q1 ? q0 : q1; if (q2 > mx) mx = q2; if (q3 > mx) mx = q3;
    out->lo = ndown(mn); out->hi = nup(mx);
    return isfinite(out->lo) && isfinite(out->hi);
}

static inline I384 i384_zero(void) { I384 r = {{0,0,0,0,0,0}}; return r; }
static inline bool i384_is_zero(const I384* a) {
    return (a->w[0] | a->w[1] | a->w[2] | a->w[3] | a->w[4] | a->w[5]) == 0u;
}
static inline bool i384_is_neg(const I384* a) { return (a->w[5] >> 63) != 0u; }
static inline I384 i384_neg(const I384* a) {
    if (a->w[5] == UINT64_C(0x8000000000000000) &&
        (a->w[0]|a->w[1]|a->w[2]|a->w[3]|a->w[4]) == 0u) {
        fprintf(stderr, "FATAL: I384 neg overflow\n"); exit(2);
    }
    I384 r;
    uint64_t c = 1u;
    for (int i = 0; i < 6; ++i) {
        uint64_t v = ~a->w[i] + c;
        c = (v < c);
        r.w[i] = v;
    }
    return r;
}
static inline int i384_abs_mag(const I384* a, uint64_t mag[6]) {
    if (i384_is_zero(a)) {
        for (int i = 0; i < 6; ++i) mag[i] = 0u;
        return 0;
    }
    if (i384_is_neg(a)) {
        I384 n = i384_neg(a);
        for (int i = 0; i < 6; ++i) mag[i] = n.w[i];
        return -1;
    }
    for (int i = 0; i < 6; ++i) mag[i] = a->w[i];
    return 1;
}
static inline I384 i384_from_mag(const uint64_t mag[6], int sgn) {
    if (sgn == 0) return i384_zero();
    if (mag[5] >= UINT64_C(0x8000000000000000)) {
        fprintf(stderr, "FATAL: I384 mag overflow\n"); exit(2);
    }
    I384 r;
    for (int i = 0; i < 6; ++i) r.w[i] = mag[i];
    return (sgn < 0) ? i384_neg(&r) : r;
}
static inline I384 i384_add(const I384* a, const I384* b) {
    I384 r;
    uint64_t c = 0u;
    for (int i = 0; i < 6; ++i) {
        uint64_t s1 = a->w[i] + b->w[i];
        uint64_t c1 = (s1 < a->w[i]);
        uint64_t s2 = s1 + c;
        uint64_t c2 = (s2 < s1);
        r.w[i] = s2;
        c = c1 + c2;
    }
    uint64_t sa = a->w[5] >> 63, sb = b->w[5] >> 63, sr = r.w[5] >> 63;
    if (sa == sb && sr != sa) { fprintf(stderr, "FATAL: I384 add overflow\n"); exit(2); }
    return r;
}
static inline I384 i384_sub(const I384* a, const I384* b) {
    I384 r;
    uint64_t br = 0u;
    for (int i = 0; i < 6; ++i) {
        uint64_t d1 = a->w[i] - b->w[i];
        uint64_t b1 = (a->w[i] < b->w[i]);
        uint64_t d2 = d1 - br;
        uint64_t b2 = (d1 < br);
        r.w[i] = d2;
        br = b1 + b2;
    }
    uint64_t sa = a->w[5] >> 63, sb = b->w[5] >> 63, sr = r.w[5] >> 63;
    if (sa != sb && sr != sa) { fprintf(stderr, "FATAL: I384 sub overflow\n"); exit(2); }
    return r;
}
static inline I384 i384_avg_floor(const I384* a, const I384* b, bool* out_odd) {
    I384 s;
    uint64_t c = 0u;
    for (int i = 0; i < 6; ++i) {
        uint64_t s1 = a->w[i] + b->w[i];
        uint64_t c1 = (s1 < a->w[i]);
        uint64_t s2 = s1 + c;
        uint64_t c2 = (s2 < s1);
        s.w[i] = s2;
        c = c1 + c2;
    }
    /* Exact 385th sign bit of signed sum a + b (never overflows 384-bit average!) */
    uint64_t top_bit = ((a->w[5] >> 63) + (b->w[5] >> 63) + c) & 1u;
    *out_odd = (s.w[0] & 1u) != 0u;
    I384 r;
    for (int i = 0; i < 5; ++i) r.w[i] = (s.w[i] >> 1) | (s.w[i + 1] << 63);
    r.w[5] = (s.w[5] >> 1) | (top_bit << 63);
    return r;
}
static inline I384 i384_mul_u64(const I384* a, uint64_t c) {
    uint64_t mag[6];
    int sgn = i384_abs_mag(a, mag);
    if (sgn == 0 || c == 0u) return i384_zero();
    uint64_t out[6];
    uint64_t carry = 0u;
    for (int i = 0; i < 6; ++i) {
        uint64_t lo, hi;
        u64_mul_wide(mag[i], c, &lo, &hi);
        uint64_t s = lo + carry;
        carry = hi + (s < lo);
        out[i] = s;
    }
    if (carry != 0u) { fprintf(stderr, "FATAL: I384 mul_u64 overflow\n"); exit(2); }
    return i384_from_mag(out, sgn);
}
static inline I384 i384_div_u64(const I384* a, uint64_t d, bool* out_rem) {
    uint64_t mag[6];
    int sgn = i384_abs_mag(a, mag);
    if (sgn == 0) { *out_rem = false; return i384_zero(); }
    uint64_t qmag[6];
    uint64_t rem = 0u;
    for (int i = 5; i >= 0; --i) {
        uint32_t hi32 = (uint32_t)(mag[i] >> 32), lo32 = (uint32_t)mag[i];
        uint32_t qh = 0u, ql = 0u;
        u96_divmod_u64(rem, hi32, d, &qh, &rem);
        u96_divmod_u64(rem, lo32, d, &ql, &rem);
        qmag[i] = ((uint64_t)qh << 32) | (uint64_t)ql;
    }
    *out_rem = (rem != 0u);
    return i384_from_mag(qmag, sgn);
}
static inline double i384_mag_ub_f64(const uint64_t mag[6], int n) {
    static const double kScale[6] = {
        0x1p-192, 0x1p-128, 0x1p-64, 1.0, 0x1p+64, 0x1p+128
    };
    if (n <= 0) return 0.0;
    double top = (double)mag[n - 1];
    return nup(nup(top * (1.0 + 0x1p-50) + 1.0) * kScale[n - 1]);
}
static inline void i384_scaled_to_f64(const I384* x, double* out_lo, double* out_hi) {
    uint64_t mag[6];
    int sgn = i384_abs_mag(x, mag);
    if (sgn == 0) { *out_lo = 0.0; *out_hi = 0.0; return; }
    int top = 5;
    while (top > 0 && mag[top] == 0u) --top;
    size_t bits = (size_t)top * 64u + (size_t)(64 - c11_clz64(mag[top]));
    uint64_t top53 = 0u;
    bool sticky = false;
    int exp2 = 0;
    if (bits <= 53u) {
        top53 = mag[0];
        exp2 = -(int)FIX_BITS;
    } else {
        size_t sh = bits - 53u;
        size_t ws = sh / 64u, bs = sh % 64u;
        for (size_t i = 0; i < ws; ++i) if (mag[i] != 0u) { sticky = true; break; }
        if (bs != 0u && (mag[ws] & ((UINT64_C(1) << bs) - 1u)) != 0u) sticky = true;
        top53 = (bs == 0u) ? mag[ws]
                           : ((mag[ws] >> bs) | ((ws + 1u < 6u) ? (mag[ws + 1u] << (64u - bs)) : 0u));
        exp2 = (int)sh - (int)FIX_BITS;
    }
    int eff = exp2 + (63 - c11_clz64(top53));
    double mlo = 0.0, mhi = 0.0;
    if (eff < -1021) {
        mlo = 0.0;
        mhi = ldexp(1.0, -1021);
    } else if (eff > 1020) {
        mlo = INFINITY; mhi = INFINITY;
    } else {
        double f = ldexp((double)top53, exp2);
        mlo = f;
        mhi = sticky ? nup(f) : f;
    }
    if (sgn > 0) { *out_lo = mlo; *out_hi = mhi; }
    else         { *out_lo = -mhi; *out_hi = -mlo; }
}

static inline FixIv fx_zero(void) { FixIv z = {i384_zero(), 0.0}; return z; }
static inline void fx_free(FixIv* x) { (void)x; }
static inline void fx_arr_free(FixIv* a, size_t n) { (void)n; free(a); }
static inline FixIv fx_clone(const FixIv* x) { return *x; }
static inline bool fx_is_zero(const FixIv* x) { return i384_is_zero(&x->mid) && x->rad == 0.0; }
static inline FixIv fx_from_i64(int64_t v) {
    I384 s = i384_zero();
    s.w[3] = (uint64_t)v;
    uint64_t ext = (v < 0) ? UINT64_MAX : 0u;
    s.w[4] = ext; s.w[5] = ext;
    FixIv r = {s, 0.0};
    return r;
}
static FixIv fx_from_dyadic(const ExactDyadic* d) {
    if (bi_is_zero(&d->mant)) return fx_zero();
    int sgn = d->mant.sign;
    int32_t sh = d->exp2 + (int32_t)FIX_BITS;
    uint64_t mag[6] = {0,0,0,0,0,0};
    bool sticky = false;
    if (sh >= 0) {
        size_t s = (size_t)sh;
        for (uint32_t i = 0; i < d->mant.len; ++i) {
            uint64_t limb = (uint64_t)d->mant.d[i];
            if (!limb) continue;
            size_t bit = (size_t)i * 32u + s;
            size_t w = bit / 64u, b = bit % 64u;
            if (w >= 6u) { fprintf(stderr, "FATAL: I384 dyadic shl overflow\n"); exit(2); }
            mag[w] |= (limb << b);
            if (b > 32u) {
                uint64_t hi = limb >> (64u - b);
                if (hi) {
                    if (w + 1u >= 6u) { fprintf(stderr, "FATAL: I384 dyadic shl overflow\n"); exit(2); }
                    mag[w + 1u] |= hi;
                }
            }
        }
        FixIv r = {i384_from_mag(mag, sgn), 0.0};
        return r;
    } else {
        size_t rsh = (size_t)(-sh);
        size_t ws32 = rsh / 32u, bs32 = rsh % 32u;
        for (uint32_t i = 0; i < d->mant.len && (size_t)i < ws32; ++i) {
            if (d->mant.d[i] != 0u) { sticky = true; break; }
        }
        if (ws32 < d->mant.len && bs32 != 0u && (d->mant.d[ws32] & ((1u << bs32) - 1u)) != 0u) sticky = true;
        if (ws32 < d->mant.len) {
            uint32_t rl = d->mant.len - (uint32_t)ws32;
            for (uint32_t i = 0; i < rl; ++i) {
                uint32_t lo = d->mant.d[ws32 + i] >> bs32;
                uint32_t hi = (bs32 != 0u && i + 1u < rl) ? (d->mant.d[ws32 + i + 1u] << (32u - bs32)) : 0u;
                uint32_t word32 = lo | hi;
                if (!word32) continue;
                size_t w = (size_t)i / 2u;
                if (w >= 6u) { fprintf(stderr, "FATAL: I384 dyadic shr overflow\n"); exit(2); }
                mag[w] |= ((uint64_t)word32 << (((size_t)i & 1u) * 32u));
            }
        }
        FixIv r = {i384_from_mag(mag, sgn), sticky ? 0x1p-192 : 0.0};
        return r;
    }
}
static inline FixIv fx_div_u64(const FixIv* a, uint64_t q) {
    bool rem = false;
    I384 m = i384_div_u64(&a->mid, q, &rem);
    double rrad = (a->rad == 0.0) ? (rem ? 0x1p-192 : 0.0)
                                  : nup(nup(a->rad / ndown((double)q)) + (rem ? 0x1p-192 : 0.0));
    FixIv r = {m, rrad};
    return r;
}
static inline FixIv fx_from_rat(int64_t num, uint64_t den) {
    FixIv n = fx_from_i64(num);
    return fx_div_u64(&n, den);
}
static inline FixIv fx_add(const FixIv* a, const FixIv* b) {
    double rad = (a->rad == 0.0 && b->rad == 0.0) ? 0.0 : nup(a->rad + b->rad);
    FixIv r = {i384_add(&a->mid, &b->mid), rad};
    return r;
}
static inline FixIv fx_sub(const FixIv* a, const FixIv* b) {
    double rad = (a->rad == 0.0 && b->rad == 0.0) ? 0.0 : nup(a->rad + b->rad);
    FixIv r = {i384_sub(&a->mid, &b->mid), rad};
    return r;
}
static inline FixIv fx_neg(const FixIv* a) {
    FixIv r = {i384_neg(&a->mid), a->rad};
    return r;
}
static inline FixIv fx_scale_i64(const FixIv* a, int64_t c) {
    if (c == 0) return fx_zero();
    if (c > 0) {
        uint64_t cu = (uint64_t)c;
        double rad = (a->rad == 0.0) ? 0.0 : nup(a->rad * nup((double)cu));
        FixIv r = {i384_mul_u64(&a->mid, cu), rad};
        return r;
    } else {
        uint64_t cu = (uint64_t)(-(c + 1)) + 1u;
        double rad = (a->rad == 0.0) ? 0.0 : nup(a->rad * nup((double)cu));
        I384 t = i384_mul_u64(&a->mid, cu);
        FixIv r = {i384_neg(&t), rad};
        return r;
    }
}
static inline FixIv fx_mul(const FixIv* a, const FixIv* b) {
    if (fx_is_zero(a) || fx_is_zero(b)) return fx_zero();
    uint64_t amag[6], bmag[6];
    int sa = i384_abs_mag(&a->mid, amag);
    int sb = i384_abs_mag(&b->mid, bmag);
    int na = 6, nb = 6;
    while (na > 0 && amag[na - 1] == 0u) --na;
    while (nb > 0 && bmag[nb - 1] == 0u) --nb;
    I384 mid = i384_zero();
    bool had_rem = false;
    if (sa != 0 && sb != 0) {
        int ia0 = 0, jb0 = 0;
        while (ia0 < na && amag[ia0] == 0u) ++ia0;
        while (jb0 < nb && bmag[jb0] == 0u) ++jb0;
        uint64_t p[12] = {0,0,0,0,0,0,0,0,0,0,0,0};
        for (int i = ia0; i < na; ++i) {
            uint64_t ai = amag[i];
            if (!ai) continue;
            uint64_t carry = 0u;
            for (int j = jb0; j < nb; ++j) {
                uint64_t bj = bmag[j];
                if (!bj && !carry) continue;
                uint64_t lo, hi;
                u64_mul_wide(ai, bj, &lo, &hi);
                uint64_t s1 = p[i + j] + lo;
                uint64_t c1 = (s1 < lo);
                uint64_t s2 = s1 + carry;
                uint64_t c2 = (s2 < carry);
                p[i + j] = s2;
                carry = hi + c1 + c2;
            }
            int k = i + nb;
            while (carry && k < 12) {
                uint64_t s = p[k] + carry;
                carry = (s < carry);
                p[k++] = s;
            }
        }
        if ((p[9] | p[10] | p[11]) != 0u || p[8] >= UINT64_C(0x7FFFFFFFFFFFFFFF)) {
            fprintf(stderr, "FATAL: I384 mul_fix overflow\n"); exit(2);
        }
        had_rem = (p[0] | p[1] | p[2]) != 0u;
        uint64_t q[6];
        for (int i = 0; i < 6; ++i) q[i] = p[i + 3];
        mid = i384_from_mag(q, sa * sb);
    }
    double rad;
    if (a->rad == 0.0 && b->rad == 0.0) {
        rad = had_rem ? 0x1p-192 : 0.0;
    } else {
        double am = i384_mag_ub_f64(amag, na);
        double bm = i384_mag_ub_f64(bmag, nb);
        double t1 = nup(am * b->rad);
        double t2 = nup(bm * a->rad);
        double t3 = nup(a->rad * b->rad);
        rad = nup(nup(t1 + t2) + nup(t3 + (had_rem ? 0x1p-192 : 0.0)));
    }
    FixIv r = {mid, rad};
    return r;
}
static inline FixIv fx_avg(const FixIv* a, const FixIv* b) {
    bool odd = false;
    I384 m = i384_avg_floor(&a->mid, &b->mid, &odd);
    double rad = nup(nup(0.5 * nup(a->rad + b->rad)) + (odd ? 0x1p-192 : 0.0));
    FixIv r = {m, rad};
    return r;
}
static inline Iv64 fx_to_iv64(const FixIv* x) {
    double lo1, hi1;
    i384_scaled_to_f64(&x->mid, &lo1, &hi1);
    if (x->rad == 0.0) { Iv64 r = {lo1, hi1}; return r; }
    Iv64 r = {ndown(lo1 - x->rad), nup(hi1 + x->rad)};
    return r;
}

/* =============================================================================
 * 4. Minimal Self-Contained JSON Parser for `calistra_bv3_exact_certificate_v1`
 * ============================================================================= */
typedef struct {
    size_t dim;
    size_t deg;
    ExactDyadic s0_dy;
    double s0_f64;
    ExactDyadic b00, b01, b11;
    size_t a_len;
    ExactDyadic* a;
    ExactDyadic** G;
} ParsedCert;

static void cert_free(ParsedCert* c) {
    dy_free(&c->s0_dy); dy_free(&c->b00); dy_free(&c->b01); dy_free(&c->b11);
    if (c->a) { for (size_t i = 0; i < c->a_len; ++i) dy_free(&c->a[i]); free(c->a); }
    if (c->G) {
        for (size_t k = 0; k <= c->deg; ++k) {
            if (c->G[k]) {
                size_t ord = c->deg - k + 1u;
                for (size_t q = 0; q < ord * ord; ++q) dy_free(&c->G[k][q]);
                free(c->G[k]);
            }
        }
        free(c->G);
    }
}

typedef struct { const char* s; size_t pos; size_t len; } JCur;

static void jc_ws(JCur* j) {
    while (j->pos < j->len && (j->s[j->pos]==' '||j->s[j->pos]=='\t'||j->s[j->pos]=='\n'||j->s[j->pos]=='\r')) ++j->pos;
}
static bool jc_eat(JCur* j, char c) {
    jc_ws(j);
    if (j->pos < j->len && j->s[j->pos] == c) { ++j->pos; return true; }
    return false;
}
static bool jc_str(JCur* j, char* out, size_t max_len) {
    jc_ws(j);
    if (j->pos >= j->len || j->s[j->pos] != '"') return false;
    ++j->pos;
    size_t w = 0;
    while (j->pos < j->len && j->s[j->pos] != '"') {
        if (j->s[j->pos] == '\\' && j->pos + 1 < j->len) ++j->pos;
        if (w + 1 < max_len) out[w++] = j->s[j->pos];
        ++j->pos;
    }
    if (j->pos >= j->len || j->s[j->pos] != '"') return false;
    ++j->pos;
    out[w] = '\0';
    return true;
}
static bool jc_num_tok(JCur* j, char* out, size_t max_len) {
    jc_ws(j);
    size_t start = j->pos, w = 0;
    while (j->pos < j->len) {
        char c = j->s[j->pos];
        if ((c >= '0' && c <= '9') || c == '-' || c == '+' || c == '.' || c == 'e' || c == 'E') {
            if (w + 1 < max_len) out[w++] = c;
            ++j->pos;
        } else break;
    }
    out[w] = '\0';
    return j->pos > start;
}
static bool jc_hex_pair(JCur* j, ExactDyadic* out) {
    char sh[128], sl[128];
    if (!jc_eat(j, '[') || !jc_str(j, sh, sizeof(sh)) || !jc_eat(j, ',') ||
        !jc_str(j, sl, sizeof(sl)) || !jc_eat(j, ']')) return false;
    ExactDyadic dh, dl;
    if (!dy_parse_hex(sh, &dh)) return false;
    if (!dy_parse_hex(sl, &dl)) { dy_free(&dh); return false; }
    *out = dy_add_exact(&dh, &dl);
    dy_free(&dh); dy_free(&dl);
    return true;
}
static bool jc_skip(JCur* j) {
    jc_ws(j);
    if (j->pos >= j->len) return false;
    char c = j->s[j->pos];
    char tmp[256];
    if (c == '"') return jc_str(j, tmp, sizeof(tmp));
    if (c == '{') {
        ++j->pos;
        if (jc_eat(j, '}')) return true;
        for (;;) {
            if (!jc_str(j, tmp, sizeof(tmp)) || !jc_eat(j, ':') || !jc_skip(j)) return false;
            if (jc_eat(j, '}')) return true;
            if (!jc_eat(j, ',')) return false;
        }
    }
    if (c == '[') {
        ++j->pos;
        if (jc_eat(j, ']')) return true;
        for (;;) {
            if (!jc_skip(j)) return false;
            if (jc_eat(j, ']')) return true;
            if (!jc_eat(j, ',')) return false;
        }
    }
    if (j->pos + 4 <= j->len && strncmp(j->s + j->pos, "true", 4) == 0) { j->pos += 4; return true; }
    if (j->pos + 5 <= j->len && strncmp(j->s + j->pos, "false", 5) == 0) { j->pos += 5; return true; }
    if (j->pos + 4 <= j->len && strncmp(j->s + j->pos, "null", 4) == 0) { j->pos += 4; return true; }
    return jc_num_tok(j, tmp, sizeof(tmp));
}

static bool load_cert_json(const char* path, ParsedCert* out, const char** err) {
    memset(out, 0, sizeof(*out));
    FILE* f = fopen(path, "rb");
    if (!f) { *err = "CANNOT_OPEN_FILE"; return false; }
    fseek(f, 0, SEEK_END);
    long sz = ftell(f);
    fseek(f, 0, SEEK_SET);
    if (sz <= 0 || sz > 64 * 1024 * 1024) { fclose(f); *err = "BAD_FILE_SIZE"; return false; }
    char* buf = (char*)xmalloc((size_t)sz + 1u);
    size_t nr = fread(buf, 1, (size_t)sz, f);
    fclose(f);
    if (nr != (size_t)sz) { free(buf); *err = "SHORT_READ"; return false; }
    buf[nr] = '\0';

    JCur jc = {buf, 0, nr};
    if (!jc_eat(&jc, '{')) { free(buf); *err = "EXPECTED_ROOT_OBJ"; return false; }
    bool h_fmt = false, h_dim = false, h_deg = false, h_s0 = false, h_b = false, h_a = false, h_g = false;
    size_t g_cnt = 0;
    ExactDyadic** g_tmp = NULL;
    size_t* g_ords = NULL;
    char key[128], val[128];

    for (;;) {
        if (jc_eat(&jc, '}')) break;
        if (!jc_str(&jc, key, sizeof(key)) || !jc_eat(&jc, ':')) { *err = "BAD_KEY"; goto fail; }
        if (strcmp(key, "format") == 0) {
            if (!jc_str(&jc, val, sizeof(val)) ||
                (strcmp(val, "calistra_bv3_exact_certificate_v1") != 0 &&
                 strcmp(val, "bv3_exact_certificate_v1") != 0)) { *err = "BAD_FORMAT"; goto fail; }
            h_fmt = true;
        } else if (strcmp(key, "dim") == 0) {
            if (!jc_num_tok(&jc, val, sizeof(val))) { *err = "BAD_DIM"; goto fail; }
            char* ep = NULL; long v = strtol(val, &ep, 10);
            if (*ep != '\0' || v < 3 || v > 64) { *err = "BAD_DIM_VAL"; goto fail; }
            out->dim = (size_t)v; h_dim = true;
        } else if (strcmp(key, "d_bv") == 0) {
            if (!jc_num_tok(&jc, val, sizeof(val))) { *err = "BAD_DEG"; goto fail; }
            char* ep = NULL; long v = strtol(val, &ep, 10);
            if (*ep != '\0' || v < 1 || v > 40) { *err = "BAD_DEG_VAL"; goto fail; }
            out->deg = (size_t)v; h_deg = true;
        } else if (strcmp(key, "s0_hex") == 0) {
            if (!jc_str(&jc, val, sizeof(val)) || !dy_parse_hex(val, &out->s0_dy)) { *err = "BAD_S0_HEX"; goto fail; }
            h_s0 = true;
        } else if (strcmp(key, "b") == 0) {
            if (!jc_eat(&jc, '{')) { *err = "BAD_B_OBJ"; goto fail; }
            bool h00 = false, h01 = false, h11 = false;
            for (;;) {
                if (jc_eat(&jc, '}')) break;
                if (!jc_str(&jc, val, sizeof(val)) || !jc_eat(&jc, ':')) { *err = "BAD_B_KEY"; goto fail; }
                if (strcmp(val, "b00") == 0) { if (!jc_hex_pair(&jc, &out->b00)) { *err = "BAD_B00"; goto fail; } h00 = true; }
                else if (strcmp(val, "b01") == 0) { if (!jc_hex_pair(&jc, &out->b01)) { *err = "BAD_B01"; goto fail; } h01 = true; }
                else if (strcmp(val, "b11") == 0) { if (!jc_hex_pair(&jc, &out->b11)) { *err = "BAD_B11"; goto fail; } h11 = true; }
                else if (!jc_skip(&jc)) { *err = "BAD_B_SKIP"; goto fail; }
                if (!jc_eat(&jc, ',')) { if (!jc_eat(&jc, '}')) { *err = "BAD_B_END"; goto fail; } break; }
            }
            if (!(h00 && h01 && h11)) { *err = "MISS_B"; goto fail; }
            h_b = true;
        } else if (strcmp(key, "a") == 0) {
            if (!jc_eat(&jc, '[')) { *err = "BAD_A_ARR"; goto fail; }
            size_t cap = 64;
            out->a = (ExactDyadic*)xmalloc(cap * sizeof(ExactDyadic));
            out->a_len = 0;
            if (!jc_eat(&jc, ']')) {
                for (;;) {
                    if (out->a_len == cap) { cap *= 2; out->a = (ExactDyadic*)xrealloc(out->a, cap * sizeof(ExactDyadic)); }
                    if (!jc_hex_pair(&jc, &out->a[out->a_len])) { *err = "BAD_A_VAL"; goto fail; }
                    ++out->a_len;
                    if (jc_eat(&jc, ']')) break;
                    if (!jc_eat(&jc, ',')) { *err = "BAD_A_COMMA"; goto fail; }
                }
            }
            h_a = true;
        } else if (strcmp(key, "G") == 0) {
            if (!jc_eat(&jc, '[')) { *err = "BAD_G_ARR"; goto fail; }
            size_t gcap = 64;
            g_tmp = (ExactDyadic**)xcalloc(gcap, sizeof(ExactDyadic*));
            g_ords = (size_t*)xcalloc(gcap, sizeof(size_t));
            if (!jc_eat(&jc, ']')) {
                for (;;) {
                    if (!jc_eat(&jc, '{')) { *err = "BAD_G_BLK"; goto fail; }
                    size_t kval = 0, ord = 0, mlen = 0, mcap = 64;
                    bool hk = false, ho = false, he = false;
                    ExactDyadic* mat = NULL;
                    for (;;) {
                        if (jc_eat(&jc, '}')) break;
                        if (!jc_str(&jc, val, sizeof(val)) || !jc_eat(&jc, ':')) { *err = "BAD_G_KEY"; goto fail; }
                        if (strcmp(val, "k") == 0) {
                            char nt[64]; if (!jc_num_tok(&jc, nt, sizeof(nt))) { *err = "BAD_G_K"; goto fail; }
                            kval = (size_t)strtoul(nt, NULL, 10); hk = true;
                        } else if (strcmp(val, "order") == 0) {
                            char nt[64]; if (!jc_num_tok(&jc, nt, sizeof(nt))) { *err = "BAD_G_O"; goto fail; }
                            ord = (size_t)strtoul(nt, NULL, 10); ho = true;
                        } else if (strcmp(val, "entries") == 0) {
                            if (!jc_eat(&jc, '[')) { *err = "BAD_G_ENT"; goto fail; }
                            mat = (ExactDyadic*)xmalloc(mcap * sizeof(ExactDyadic));
                            mlen = 0;
                            for (;;) {
                                if (!jc_eat(&jc, '[')) { *err = "BAD_G_ROW"; goto fail; }
                                for (;;) {
                                    if (mlen == mcap) { mcap *= 2; mat = (ExactDyadic*)xrealloc(mat, mcap * sizeof(ExactDyadic)); }
                                    if (!jc_hex_pair(&jc, &mat[mlen])) { *err = "BAD_G_VAL"; goto fail; }
                                    ++mlen;
                                    if (jc_eat(&jc, ']')) break;
                                    if (!jc_eat(&jc, ',')) { *err = "BAD_G_VC"; goto fail; }
                                }
                                if (jc_eat(&jc, ']')) break;
                                if (!jc_eat(&jc, ',')) { *err = "BAD_G_RC"; goto fail; }
                            }
                            he = true;
                        } else if (!jc_skip(&jc)) { *err = "BAD_G_SKIP"; goto fail; }
                        if (!jc_eat(&jc, ',')) { if (!jc_eat(&jc, '}')) { *err = "BAD_G_END"; goto fail; } break; }
                    }
                    if (!(hk && ho && he) || kval != g_cnt || mlen != ord * ord) { *err = "BAD_G_SHAPE"; goto fail; }
                    if (g_cnt == gcap) {
                        gcap *= 2;
                        g_tmp = (ExactDyadic**)xrealloc(g_tmp, gcap * sizeof(ExactDyadic*));
                        g_ords = (size_t*)xrealloc(g_ords, gcap * sizeof(size_t));
                    }
                    g_tmp[g_cnt] = mat;
                    g_ords[g_cnt] = ord;
                    ++g_cnt;
                    if (jc_eat(&jc, ']')) break;
                    if (!jc_eat(&jc, ',')) { *err = "BAD_G_COMMA"; goto fail; }
                }
            }
            h_g = true;
        } else if (!jc_skip(&jc)) { *err = "BAD_SKIP"; goto fail; }
        if (!jc_eat(&jc, ',')) { if (!jc_eat(&jc, '}')) { *err = "BAD_ROOT_END"; goto fail; } break; }
    }
    free(buf);
    if (!(h_fmt && h_dim && h_deg && h_s0 && h_b && h_a && h_g)) { *err = "MISSING_FIELDS"; goto fail_nobuf; }
    if (g_cnt != out->deg + 1u) { *err = "WRONG_NUM_G_BLOCKS"; goto fail_nobuf; }
    for (size_t k = 0; k <= out->deg; ++k) {
        if (g_ords[k] != out->deg - k + 1u) { *err = "WRONG_G_ORDER"; goto fail_nobuf; }
    }
    if (out->a_len == 0 || out->a_len > 2u * out->deg) { *err = "BAD_A_LEN"; goto fail_nobuf; }
    out->G = g_tmp;
    free(g_ords);
    FixIv s0_fx = fx_from_dyadic(&out->s0_dy);
    Iv64 s0_iv = fx_to_iv64(&s0_fx);
    fx_free(&s0_fx);
    if (!(s0_iv.lo > -1.0 && s0_iv.hi < 1.0 && s0_iv.lo == s0_iv.hi)) { *err = "BAD_S0_VAL"; cert_free(out); return false; }
    out->s0_f64 = s0_iv.lo;
    return true;
fail:
    free(buf);
fail_nobuf:
    free(g_ords);
    free(g_tmp);
    return false;
}

/* =============================================================================
 * 5. Centered 384-bit FixIv monomials to root Bernstein coefficients
 * ============================================================================= */
/* A row is the polar form of x^p on r copies of s0 and d-r copies of
 * -1. Its pth entry is [t^p] (1+s0*t)^r (1-t)^(d-r) / binom(d,p).
 * Logarithmic differentiation and cancellation of the binomial ratios
 * give a three-term recurrence. No signed binomial conversion, even
 * when the pair polynomial reaches degree 80. */
static FixIv* build_power_to_bern_1d(size_t deg, const FixIv* s0) {
    const size_t side=deg+1u;
    FixIv *M=(FixIv*)xmalloc(side*side*sizeof(*M));
    const FixIv one=fx_from_i64(1);
    const FixIv step=fx_sub(&one,s0);
    for (size_t r=0;r<side;++r) {
        FixIv *row=M+r*side;
        const FixIv left=fx_from_i64((int64_t)(deg-r));
        const FixIv right=fx_scale_i64(s0,(int64_t)r);
        FixIv factor=fx_sub(&right,&left);
        row[0]=one;
        for (size_t p=0;p<deg;++p) {
            FixIv num=fx_mul(&factor,row+p);
            if (p) {
                const FixIv scale=fx_scale_i64(s0,(int64_t)p);
                const FixIv term=fx_mul(&scale,row+p-1u);
                num=fx_sub(&num,&term);
            }
            row[p+1u]=fx_div_u64(&num,deg-p);
            factor=fx_add(&factor,&step);
        }
    }
    return M;
}

/* Add a normalized zonal expansion to consecutive powers. Share the
 * basis and its normalization between the original pair inequality
 * and the one-variable marginal in the symmetric triple inequality. */
static void bv3_add_zonal(FixIv *poly, const FixIv *cp, size_t as, size_t n,
                          size_t alen, const ExactDyadic *a, const int64_t *tilt) {
    FixIv inv_pn = fx_from_i64(1);
    for (size_t k = 1; k <= alen; ++k) {
        FixIv sc = fx_scale_i64(&inv_pn, (int64_t)k);
        FixIv nxt = fx_div_u64(&sc, (uint64_t)(k + n - 3u));
        fx_free(&sc); fx_free(&inv_pn); inv_pn = nxt;
        if (tilt && !tilt[k]) continue;
        FixIv ak = tilt ? fx_from_rat(tilt[k], UINT64_C(1)<<60) : fx_from_dyadic(&a[k - 1u]);
        FixIv w = fx_mul(&ak, &inv_pn);
        fx_free(&ak);
        for (size_t p = (k & 1u); p <= k; p += 2u) {
            if (fx_is_zero(&cp[k * as + p])) continue;
            FixIv tm = fx_mul(&w, &cp[k * as + p]);
            poly[p] = fx_add(&poly[p], &tm);
        }
        fx_free(&w);
    }
    fx_free(&inv_pn);
}

static FixIv* build_3d_root_bernstein_via_monomials(const ParsedCert* c, FixIv** out_poly1d_G, const int64_t *tilt) {
    size_t d = c->deg, d1 = d + 1u, n = c->dim, n3 = d1 * d1 * d1;
    size_t deg1d = 2u * d, d1_1d = deg1d + 1u;
    #define IDX3(iu,iv,it) (((iu) * d1 + (iv)) * d1 + (it))

    /* Precompute small exact integer binomial rows for (1 - x^2)^k to build 1D G-projection
     * FOR FREE while cp, gf, Yk are already hot in L1d cache (eliminating duplicate 1D work!). */
    FixIv* poly1d_G = NULL;
    uint64_t* binom1d = NULL;
    if (out_poly1d_G) {
        poly1d_G = (FixIv*)xmalloc(d1_1d * sizeof(FixIv));
        for (size_t r = 0; r < d1_1d; ++r) poly1d_G[r] = fx_zero();
        binom1d = build_binom(d);
    }

    FixIv lam_h = fx_from_rat((int64_t)n - 3, 2u);
    FixIv** H = (FixIv**)xmalloc((d + 1u) * sizeof(FixIv*));
    for (size_t k = 0; k <= d; ++k) {
        H[k] = (FixIv*)xmalloc(n3 * sizeof(FixIv));
        for (size_t q = 0; q < n3; ++q) H[k][q] = fx_zero();
    }
    fx_free(&H[0][IDX3(0,0,0)]); H[0][IDX3(0,0,0)] = fx_from_i64(1);
    if (d >= 1u) {
        FixIv tl = fx_scale_i64(&lam_h, 2);
        fx_free(&H[1][IDX3(0,0,1)]); H[1][IDX3(0,0,1)] = fx_clone(&tl);
        fx_free(&H[1][IDX3(1,1,0)]); H[1][IDX3(1,1,0)] = fx_neg(&tl);
        fx_free(&tl);
    }
    for (size_t k = 1; k < d; ++k) {
        FixIv fk = fx_from_i64((int64_t)k), fk1 = fx_from_i64((int64_t)k - 1);
        FixIv tmpA = fx_add(&fk, &lam_h), tmpA2 = fx_scale_i64(&tmpA, 2);
        FixIv cA = fx_div_u64(&tmpA2, (uint64_t)(k + 1u));
        FixIv tl = fx_scale_i64(&lam_h, 2), tmpB = fx_add(&fk1, &tl);
        FixIv cB = fx_div_u64(&tmpB, (uint64_t)(k + 1u));
        fx_free(&fk); fx_free(&fk1); fx_free(&tmpA); fx_free(&tmpA2); fx_free(&tl); fx_free(&tmpB);

        /* H[k](u,v,t) is non-zero ONLY when (iu+it)%2 == k%2, (iv+it)%2 == k%2, iu+it <= k, iv+it <= k (12x fewer iters) */
        for (size_t it = 0; it <= k; ++it) {
            size_t lim = k - it;
            size_t par = lim & 1u;
            for (size_t iu = par; iu <= lim; iu += 2u) for (size_t iv = par; iv <= lim; iv += 2u) {
                const FixIv* v = &H[k][IDX3(iu, iv, it)];
                if (fx_is_zero(v)) continue;
                FixIv cv = fx_mul(&cA, v);
                size_t i1 = IDX3(iu, iv, it + 1u), i2 = IDX3(iu + 1u, iv + 1u, it);
                FixIv s1 = fx_add(&H[k + 1][i1], &cv); fx_free(&H[k + 1][i1]); H[k + 1][i1] = s1;
                FixIv s2 = fx_sub(&H[k + 1][i2], &cv); fx_free(&H[k + 1][i2]); H[k + 1][i2] = s2;
                fx_free(&cv);
            }
        }
        for (size_t it = 0; it < k; ++it) {
            size_t lim = (k - 1u) - it;
            size_t par = lim & 1u;
            for (size_t iu = par; iu <= lim; iu += 2u) for (size_t iv = par; iv <= lim; iv += 2u) {
                const FixIv* v = &H[k - 1][IDX3(iu, iv, it)];
                if (fx_is_zero(v)) continue;
                FixIv cv = fx_mul(&cB, v);
                size_t j0 = IDX3(iu, iv, it), j1 = IDX3(iu + 2u, iv, it), j2 = IDX3(iu, iv + 2u, it), j3 = IDX3(iu + 2u, iv + 2u, it);
                FixIv r0 = fx_sub(&H[k + 1][j0], &cv); fx_free(&H[k + 1][j0]); H[k + 1][j0] = r0;
                FixIv r1 = fx_add(&H[k + 1][j1], &cv); fx_free(&H[k + 1][j1]); H[k + 1][j1] = r1;
                FixIv r2 = fx_add(&H[k + 1][j2], &cv); fx_free(&H[k + 1][j2]); H[k + 1][j2] = r2;
                FixIv r3 = fx_sub(&H[k + 1][j3], &cv); fx_free(&H[k + 1][j3]); H[k + 1][j3] = r3;
                fx_free(&cv);
            }
        }
        fx_free(&cA); fx_free(&cB);
    }
    fx_free(&lam_h);

    FixIv inv_hn = fx_from_i64(1);
    for (size_t k = 1; k <= d; ++k) {
        FixIv sc = fx_scale_i64(&inv_hn, (int64_t)k);
        FixIv nxt = fx_div_u64(&sc, (uint64_t)(k + n - 4u));
        fx_free(&sc); fx_free(&inv_hn); inv_hn = nxt;
        /* H[k] is symmetric in (iu, iv) with parity (iu+it)%2 == k%2 and iu+it,iv+it <= k */
        for (size_t it = 0; it <= k; ++it) {
            size_t lim = k - it;
            size_t par = lim & 1u;
            for (size_t iu = par; iu <= lim; iu += 2u) for (size_t iv = iu; iv <= lim; iv += 2u) {
                FixIv* v = &H[k][IDX3(iu, iv, it)];
                if (fx_is_zero(v)) continue;
                FixIv nv = fx_mul(v, &inv_hn);
                fx_free(v); *v = nv;
                if (iv != iu) H[k][IDX3(iv, iu, it)] = nv;
            }
        }
    }
    fx_free(&inv_hn);

    FixIv* W = (FixIv*)xmalloc(n3 * sizeof(FixIv));
    for (size_t q = 0; q < n3; ++q) W[q] = fx_zero();
    FixIv lam_p = fx_from_rat((int64_t)n - 2, 2u);

    for (size_t k = 0; k <= d; ++k) {
        size_t mk = d - k + 1u;
        FixIv fk = fx_from_i64((int64_t)k);
        FixIv al = fx_add(&fk, &lam_p);
        fx_free(&fk);

        FixIv* cp = (FixIv*)xmalloc(mk * mk * sizeof(FixIv));
        for (size_t q = 0; q < mk * mk; ++q) cp[q] = fx_zero();
        fx_free(&cp[0]); cp[0] = fx_from_i64(1);
        if (mk > 1u) { fx_free(&cp[mk + 1u]); cp[mk + 1u] = fx_scale_i64(&al, 2); }
        for (size_t i = 1; i + 1u < mk; ++i) {
            FixIv fi = fx_from_i64((int64_t)i), fim = fx_from_i64((int64_t)i - 1);
            FixIv t1 = fx_add(&fi, &al), t1s = fx_scale_i64(&t1, 2);
            FixIv c1 = fx_div_u64(&t1s, (uint64_t)(i + 1u));
            FixIv al2 = fx_scale_i64(&al, 2), t2 = fx_add(&fim, &al2);
            FixIv c2 = fx_div_u64(&t2, (uint64_t)(i + 1u));
            fx_free(&fi); fx_free(&fim); fx_free(&t1); fx_free(&t1s); fx_free(&al2); fx_free(&t2);
            for (size_t p = 0; p <= i; ++p) {
                FixIv tm = fx_mul(&c1, &cp[i * mk + p]);
                FixIv ns = fx_add(&cp[(i + 1u) * mk + p + 1u], &tm);
                fx_free(&tm); fx_free(&cp[(i + 1u) * mk + p + 1u]);
                cp[(i + 1u) * mk + p + 1u] = ns;
            }
            for (size_t p = 0; p < i; ++p) {
                FixIv tm = fx_mul(&c2, &cp[(i - 1u) * mk + p]);
                FixIv ns = fx_sub(&cp[(i + 1u) * mk + p], &tm);
                fx_free(&tm); fx_free(&cp[(i + 1u) * mk + p]);
                cp[(i + 1u) * mk + p] = ns;
            }
            fx_free(&c1); fx_free(&c2);
        }
        fx_free(&al);

        FixIv* gf = (FixIv*)xmalloc(mk * mk * sizeof(FixIv));
        for (size_t q = 0; q < mk * mk; ++q) gf[q] = fx_from_dyadic(&c->G[k][q]);
        FixIv* T1 = (FixIv*)xmalloc(mk * mk * sizeof(FixIv));
        FixIv* Yk = (FixIv*)xmalloc(mk * mk * sizeof(FixIv));
        for (size_t p = 0; p < mk; ++p) for (size_t j = 0; j < mk; ++j) {
            FixIv s = fx_zero();
            for (size_t i = p; i < mk; i += 2u) {
                if (fx_is_zero(&cp[i * mk + p])) continue;
                FixIv tm = fx_mul(&cp[i * mk + p], &gf[i * mk + j]);
                FixIv ns = fx_add(&s, &tm); fx_free(&tm); fx_free(&s); s = ns;
            }
            T1[p * mk + j] = s;
        }
        for (size_t p = 0; p < mk; ++p) for (size_t q = p; q < mk; ++q) {
            FixIv s = fx_zero();
            for (size_t j = q; j < mk; j += 2u) {
                if (fx_is_zero(&cp[j * mk + q])) continue;
                FixIv tm = fx_mul(&T1[p * mk + j], &cp[j * mk + q]);
                FixIv ns = fx_add(&s, &tm); fx_free(&tm); fx_free(&s); s = ns;
            }
            Yk[p * mk + q] = s;
            if (q != p) Yk[q * mk + p] = s;
        }
        /* Both H[k](u,v,t) and Yk(u,v) are symmetric in (u,v), and H[k] is non-zero ONLY when
         * hu == hv (mod 2), (hu+ht)%2 == k%2, and max(hu,hv)+ht <= k.
         * Keep ht innermost so both H[k][hu,hv,ht] and W[a,b,ht] stream contiguously in L1d! */
        for (size_t hu = 0; hu <= k; ++hu) {
            size_t ht_par = (k ^ hu) & 1u;
            for (size_t hv = (hu & 1u); hv <= k; hv += 2u) {
                size_t max_h = (hu > hv) ? hu : hv;
                size_t ht_lim = k - max_h;
                if (ht_par > ht_lim) continue;
                const FixIv* hbase = &H[k][IDX3(hu, hv, 0u)];
                for (size_t p = 0; p < mk; ++p) {
                    size_t a_idx = p + hu;
                    size_t q_start = (a_idx > hv) ? (a_idx - hv) : 0u;
                    for (size_t q = q_start; q < mk; ++q) {
                        const FixIv* yv = &Yk[p * mk + q];
                        if (fx_is_zero(yv)) continue;
                        FixIv* wbase = &W[IDX3(a_idx, q + hv, 0u)];
                        for (size_t ht = ht_par; ht <= ht_lim; ht += 2u) {
                            const FixIv* hval = &hbase[ht];
                            if (fx_is_zero(hval)) continue;
                            FixIv tm = fx_mul(yv, hval);
                            FixIv ns = fx_add(&wbase[ht], &tm);
                            fx_free(&tm); fx_free(&wbase[ht]); wbase[ht] = ns;
                        }
                    }
                }
            }
        }
        if (poly1d_G) {
            /* Accumulate 1D diagonal G[k] contribution: (1 - x^2)^k * sum_{p,q} Yk[p,q] * x^{p+q}
             * using exact integer binomial coefficients of (1 - x^2)^k (zero fx_mul!). */
            size_t ylen = 2u * (mk - 1u) + 1u;
            FixIv* yuu = (FixIv*)xmalloc(ylen * sizeof(FixIv));
            for (size_t r = 0; r < ylen; ++r) yuu[r] = fx_zero();
            for (size_t p = 0; p < mk; ++p) for (size_t q = p; q < mk; ++q) {
                const FixIv* ypq = &Yk[p * mk + q];
                if (!fx_is_zero(ypq)) {
                    FixIv addv = (q != p) ? fx_scale_i64(ypq, 2) : *ypq;
                    yuu[p + q] = fx_add(&yuu[p + q], &addv);
                }
            }
            for (size_t j = 0; j <= k; ++j) {
                int64_t coeff = (int64_t)binom1d[k * d1 + j];
                if (j & 1u) coeff = -coeff;
                size_t p2 = 2u * j;
                for (size_t q = 0; q < ylen; ++q) {
                    if (fx_is_zero(&yuu[q])) continue;
                    FixIv tm = fx_scale_i64(&yuu[q], coeff);
                    poly1d_G[p2 + q] = fx_add(&poly1d_G[p2 + q], &tm);
                }
            }
            free(yuu);
            if (k == 0u) {
                FixIv* c1v = (FixIv*)xmalloc(mk * sizeof(FixIv));
                c1v[0] = fx_from_i64(1);
                FixIv al2 = fx_scale_i64(&lam_p, 2);
                for (size_t i = 1; i < mk; ++i) {
                    FixIv fim = fx_from_i64((int64_t)i - 1), num = fx_add(&fim, &al2);
                    FixIv pr = fx_mul(&c1v[i - 1], &num);
                    c1v[i] = fx_div_u64(&pr, (uint64_t)i);
                }
                for (size_t i = 0; i < mk; ++i) {
                    FixIv wi = fx_zero();
                    for (size_t j = 0; j < mk; ++j) {
                        FixIv tm = fx_mul(&gf[i * mk + j], &c1v[j]);
                        wi = fx_add(&wi, &tm);
                    }
                    FixIv w2 = fx_scale_i64(&wi, 2);
                    for (size_t p = 0; p <= i; ++p) {
                        if (fx_is_zero(&cp[i * mk + p])) continue;
                        FixIv tm = fx_mul(&w2, &cp[i * mk + p]);
                        poly1d_G[p] = fx_add(&poly1d_G[p], &tm);
                    }
                }
                free(c1v);
            }
        }
        /* Add H(t) to W, after the pair projection. Symmetrization
         * then contributes exactly (H(u)+H(v)+H(t))/3. */
        if (k == 0u && tilt) bv3_add_zonal(W, cp, mk, n, d, NULL, tilt);
        for (size_t q = 0; q < mk * mk; ++q) { fx_free(&cp[q]); fx_free(&gf[q]); fx_free(&T1[q]); fx_free(&Yk[q]); }
        free(cp); free(gf); free(T1); free(Yk);
    }
    free(binom1d);
    if (out_poly1d_G) *out_poly1d_G = poly1d_G;
    fx_free(&lam_p);
    for (size_t k = 0; k <= d; ++k) { for (size_t q = 0; q < n3; ++q) fx_free(&H[k][q]); free(H[k]); }
    free(H);
    for (size_t a = 0; a < d1; ++a) for (size_t b = a + 1u; b < d1; ++b) for (size_t g = 0; g < d1; ++g)
        W[IDX3(b, a, g)] = W[IDX3(a, b, g)];

    /* S3-symmetrize monomial tensor T(u,v,t) = b11 + (W(u,v,t) + W(u,t,v) + W(v,t,u)) / 3
     * Compute only a <= b <= g and scatter all 6 permutations (~5.3x fewer I512 divisions). */
    FixIv* mono = (FixIv*)xmalloc(n3 * sizeof(FixIv));
    for (size_t a = 0; a < d1; ++a) for (size_t b = a; b < d1; ++b) for (size_t g = b; g < d1; ++g) {
        FixIv s1 = fx_add(&W[IDX3(a, b, g)], &W[IDX3(a, g, b)]);
        FixIv s2 = fx_add(&s1, &W[IDX3(b, g, a)]);
        FixIv mv = fx_div_u64(&s2, 3u);
        mono[IDX3(a, b, g)] = mv;
        mono[IDX3(a, g, b)] = mv;
        mono[IDX3(b, a, g)] = mv;
        mono[IDX3(b, g, a)] = mv;
        mono[IDX3(g, a, b)] = mv;
        mono[IDX3(g, b, a)] = mv;
    }
    for (size_t q = 0; q < n3; ++q) fx_free(&W[q]);
    free(W);
    FixIv b11f = fx_from_dyadic(&c->b11);
    FixIv m00 = fx_add(&mono[0], &b11f);
    fx_free(&b11f); fx_free(&mono[0]); mono[0] = m00;

    /* Convert ONCE at 256-bit FixIv precision -> Root 3D Bernstein on [-1, s0]^3 */
    FixIv s0_fx = fx_from_dyadic(&c->s0_dy);
    FixIv* M = build_power_to_bern_1d(d, &s0_fx);
    fx_free(&s0_fx);

    FixIv* t1 = (FixIv*)xmalloc(n3 * sizeof(FixIv));
    /* Pass 1: mono[iu,iv,it] is symmetric in (iu,iv) => compute only iu <= iv (2x fewer muls) */
    for (size_t iu = 0; iu < d1; ++iu) for (size_t iv = iu; iv < d1; ++iv) {
        size_t base = (iu * d1 + iv) * d1;
        size_t sym_base = (iv * d1 + iu) * d1;
        for (size_t rt = 0; rt < d1; ++rt) {
            FixIv s = fx_zero();
            const FixIv* mrow = &M[rt * d1];
            for (size_t it = 0; it < d1; ++it) {
                if (fx_is_zero(&mono[base + it])) continue;
                FixIv tm = fx_mul(&mono[base + it], &mrow[it]);
                FixIv ns = fx_add(&s, &tm); fx_free(&tm); fx_free(&s); s = ns;
            }
            t1[base + rt] = s;
            if (iv != iu) t1[sym_base + rt] = s;
        }
    }
    for (size_t q = 0; q < n3; ++q) fx_free(&mono[q]);
    free(mono);

    /* Pass 2: t2[iu,rv,rt] is symmetric in (rv,rt), and Pass 3 only reads rv <= rt!
     * Accumulate into stack-local FixIv s (zero repeated 64B store-load traffic) + skip zeros. */
    FixIv* t2 = (FixIv*)xmalloc(n3 * sizeof(FixIv));
    for (size_t q = 0; q < n3; ++q) t2[q] = fx_zero();
    for (size_t iu = 0; iu < d1; ++iu) for (size_t rv = 0; rv < d1; ++rv) {
        const FixIv* mrow = &M[rv * d1];
        size_t dst = (iu * d1 + rv) * d1;
        for (size_t rt = rv; rt < d1; ++rt) {
            FixIv s = fx_zero();
            for (size_t iv = 0; iv < d1; ++iv) {
                if (fx_is_zero(&mrow[iv])) continue;
                const FixIv* tv = &t1[(iu * d1 + iv) * d1 + rt];
                if (fx_is_zero(tv)) continue;
                FixIv tm = fx_mul(tv, &mrow[iv]);
                FixIv ns = fx_add(&s, &tm); fx_free(&tm); fx_free(&s); s = ns;
            }
            t2[dst + rt] = s;
        }
    }
    for (size_t q = 0; q < n3; ++q) fx_free(&t1[q]);
    free(t1);

    /* Pass 3: broot[ru,rv,rt] is fully S3-symmetric => compute only ru <= rv <= rt (~5.3x fewer muls) */
    FixIv* broot = (FixIv*)xmalloc(n3 * sizeof(FixIv));
    for (size_t ru = 0; ru < d1; ++ru) {
        const FixIv* mrow = &M[ru * d1];
        for (size_t rv = ru; rv < d1; ++rv) {
            for (size_t rt = rv; rt < d1; ++rt) {
                FixIv s = fx_zero();
                for (size_t iu = 0; iu < d1; ++iu) {
                    if (fx_is_zero(&mrow[iu])) continue;
                    FixIv tm = fx_mul(&t2[(iu * d1 + rv) * d1 + rt], &mrow[iu]);
                    FixIv ns = fx_add(&s, &tm); fx_free(&tm); fx_free(&s); s = ns;
                }
                broot[(ru * d1 + rv) * d1 + rt] = s;
                broot[(ru * d1 + rt) * d1 + rv] = s;
                broot[(rv * d1 + ru) * d1 + rt] = s;
                broot[(rv * d1 + rt) * d1 + ru] = s;
                broot[(rt * d1 + ru) * d1 + rv] = s;
                broot[(rt * d1 + rv) * d1 + ru] = s;
            }
        }
    }
    for (size_t q = 0; q < n3; ++q) fx_free(&t2[q]);
    free(t2);
    for (size_t q = 0; q < d1 * d1; ++q) fx_free(&M[q]);
    free(M);
    #undef IDX3
    return broot;
}

/* =============================================================================
 * 6. Full-Domain 3D Proof on D via 106-bit Centered DD Top Split + FP64 B&B
 * ============================================================================= */
typedef struct {
    bool certified;
    uint64_t examined, closed_neg, closed_out, closed_mult, closed_unsorted;
    size_t peak_pending, peak_pending_bytes;
    size_t split_fix, split_dd, split_ball;
    uint32_t max_depth;
    double max_err, fail_val, fail_pt[3];
    const char* fail_reason;
} Bern3DStats;

/* Convert an exact normal binary64 value v (with 2^-120 <= |v| < 2^160) to exact I384 (v * 2^192). */
static I384 i384_from_exact_f64(double v) {
    if (v == 0.0) return i384_zero();
    uint64_t bits = 0u;
    memcpy(&bits, &v, sizeof(bits));
    int sgn = (bits >> 63) ? -1 : 1;
    int exp = (int)((bits >> 52) & 0x7FFu) - 1023;
    uint64_t mant = (bits & UINT64_C(0x000FFFFFFFFFFFFF)) | UINT64_C(0x0010000000000000);
    int sh = exp - 52 + (int)FIX_BITS; /* guaranteed in [20, 300] for |v| in [2^-120, 2^160) */
    uint64_t mag[6] = {0, 0, 0, 0, 0, 0};
    int w = sh >> 6;
    int b = sh & 63;
    if (w >= 0 && w < 6) mag[w] = mant << b;
    if (b > 0 && w + 1 < 6) mag[w + 1] = mant >> (64 - b);
    return i384_from_mag(mag, sgn);
}

/* Knuth exact TwoSum: *s + *e == a + b bit-for-bit in IEEE-754 binary64 round-to-nearest-even. */
static inline void dd_two_sum(double a, double b, double* s, double* e) {
    double x = a + b;
    double v = x - a;
    *s = x;
    *e = (a - (x - v)) + (b - v);
}

/* Fast 106-bit Double-Double midpoint average (error <= 1.25 * 2^-106 * max_mag,
 * 25x tighter than dd_child_err's 2^-101 guard; 14 FP ops vs 26 and SSE2-vectorizable). */
static inline void dd_avg(double ah, double al, double bh, double bl, double* oh, double* ol) {
    double s, e, fh, fl;
    dd_two_sum(ah, bh, &s, &e);
    e += al + bl;
    dd_two_sum(s, e, &fh, &fl);
    *oh = 0.5 * fh;
    *ol = 0.5 * fl;
}

static void split_1d_fix(size_t deg, const FixIv* src, size_t st, FixIv* dl, FixIv* dr, FixIv* scr) {
    for (size_t i = 0; i <= deg; ++i) scr[i] = src[i * st];
    if (dl) dl[0] = scr[0];
    if (dr) dr[deg * st] = scr[deg];
    for (size_t r = 1; r <= deg; ++r) {
        for (size_t i = 0; i <= deg - r; ++i) scr[i] = fx_avg(&scr[i], &scr[i + 1]);
        if (dl) dl[r * st] = scr[0];
        if (dr) dr[(deg - r) * st] = scr[deg - r];
    }
}

static void split_3d_fix(size_t deg, int ax, const FixIv* src, FixIv* dst_l, FixIv* dst_r, FixIv* scr) {
    size_t d1 = deg + 1u, st0 = d1 * d1;
    if (ax == 0) {
        for (size_t j = 0; j < d1; ++j)
            for (size_t k = 0; k < d1; ++k) {
                size_t off = j * d1 + k;
                split_1d_fix(deg, src + off, st0, dst_l ? (dst_l + off) : NULL, dst_r ? (dst_r + off) : NULL, scr);
            }
    } else if (ax == 1) {
        for (size_t i = 0; i < d1; ++i)
            for (size_t k = 0; k < d1; ++k) {
                size_t off = i * st0 + k;
                split_1d_fix(deg, src + off, d1, dst_l ? (dst_l + off) : NULL, dst_r ? (dst_r + off) : NULL, scr);
            }
    } else {
        for (size_t i = 0; i < d1; ++i)
            for (size_t j = 0; j < d1; ++j) {
                size_t off = i * st0 + j * d1;
                split_1d_fix(deg, src + off, 1u, dst_l ? (dst_l + off) : NULL, dst_r ? (dst_r + off) : NULL, scr);
            }
    }
}

typedef struct {
    double s_lo[3], s_hi[3];
    uint32_t depth;
    Iv64 bdet[27];
    FixIv* bt;
} FixNode3;

static inline void transpose_sq_4x4(size_t d1, const double* restrict src, double* restrict dst) {
    size_t j = 0u;
    for (; j + 4u <= d1; j += 4u) {
        size_t k = 0u;
        for (; k + 4u <= d1; k += 4u) {
            const double* s0 = &src[(j + 0u) * d1 + k];
            const double* s1 = &src[(j + 1u) * d1 + k];
            const double* s2 = &src[(j + 2u) * d1 + k];
            const double* s3 = &src[(j + 3u) * d1 + k];
            double* d0 = &dst[(k + 0u) * d1 + j];
            double* d1p = &dst[(k + 1u) * d1 + j];
            double* d2 = &dst[(k + 2u) * d1 + j];
            double* d3 = &dst[(k + 3u) * d1 + j];
            d0[0]  = s0[0]; d0[1]  = s1[0]; d0[2]  = s2[0]; d0[3]  = s3[0];
            d1p[0] = s0[1]; d1p[1] = s1[1]; d1p[2] = s2[1]; d1p[3] = s3[1];
            d2[0]  = s0[2]; d2[1]  = s1[2]; d2[2]  = s2[2]; d2[3]  = s3[2];
            d3[0]  = s0[3]; d3[1]  = s1[3]; d3[2]  = s2[3]; d3[3]  = s3[3];
        }
        for (; k < d1; ++k) {
            dst[k * d1 + j + 0u] = src[(j + 0u) * d1 + k];
            dst[k * d1 + j + 1u] = src[(j + 1u) * d1 + k];
            dst[k * d1 + j + 2u] = src[(j + 2u) * d1 + k];
            dst[k * d1 + j + 3u] = src[(j + 3u) * d1 + k];
        }
    }
    for (; j < d1; ++j)
        for (size_t k = 0u; k < d1; ++k)
            dst[k * d1 + j] = src[j * d1 + k];
}

/* Vectorized slab 106-bit DD de Casteljau: processes len contiguous lanes in parallel so
 * GCC and Clang auto-vectorize dd_two_sum to 2-wide SSE2 with L1d-resident slab traffic. */
static void split_slab_dd_inplace(size_t deg, size_t len,
                                  double* restrict sh, double* restrict sl,
                                  double* restrict dl_h, double* restrict dl_l, size_t dl_st,
                                  double* restrict dr_h, double* restrict dr_l, size_t dr_st) {
    if (dl_h) {
        memcpy(&dl_h[0], &sh[0], len * sizeof(double));
        memcpy(&dl_l[0], &sl[0], len * sizeof(double));
    }
    if (dr_h) {
        memcpy(&dr_h[deg * dr_st], &sh[deg * len], len * sizeof(double));
        memcpy(&dr_l[deg * dr_st], &sl[deg * len], len * sizeof(double));
    }
    for (size_t r = 1u; r <= deg; ++r) {
        size_t lim = deg - r;
        for (size_t i = 0u; i <= lim; ++i) {
            double* rh0 = &sh[i * len];
            double* rl0 = &sl[i * len];
            const double* rh1 = &sh[(i + 1u) * len];
            const double* rl1 = &sl[(i + 1u) * len];
            for (size_t k = 0u; k < len; ++k)
                dd_avg(rh0[k], rl0[k], rh1[k], rl1[k], &rh0[k], &rl0[k]);
        }
        if (dl_h) {
            memcpy(&dl_h[r * dl_st], &sh[0], len * sizeof(double));
            memcpy(&dl_l[r * dl_st], &sl[0], len * sizeof(double));
        }
        if (dr_h) {
            memcpy(&dr_h[lim * dr_st], &sh[lim * len], len * sizeof(double));
            memcpy(&dr_l[lim * dr_st], &sl[lim * len], len * sizeof(double));
        }
    }
}

static void split_3d_dd(size_t deg, int ax, const double* restrict src_h, const double* restrict src_l,
                        double* restrict dl_h, double* restrict dl_l,
                        double* restrict dr_h, double* restrict dr_l,
                        double* restrict sh, double* restrict sl,
                        double* restrict tl_h, double* restrict tl_l,
                        double* restrict tr_h, double* restrict tr_l) {
    size_t d1 = deg + 1u, st0 = d1 * d1;
    if (ax == 0) {
        const size_t B = 48u;
        for (size_t off = 0u; off < st0; off += B) {
            size_t len = (off + B <= st0) ? B : (st0 - off);
            for (size_t i = 0u; i <= deg; ++i) {
                memcpy(&sh[i * len], &src_h[i * st0 + off], len * sizeof(double));
                memcpy(&sl[i * len], &src_l[i * st0 + off], len * sizeof(double));
            }
            split_slab_dd_inplace(deg, len, sh, sl,
                                  dl_h ? &dl_h[off] : NULL, dl_l ? &dl_l[off] : NULL, st0,
                                  dr_h ? &dr_h[off] : NULL, dr_l ? &dr_l[off] : NULL, st0);
        }
    } else if (ax == 1) {
        for (size_t i = 0u; i < d1; ++i) {
            size_t off = i * st0;
            memcpy(sh, &src_h[off], st0 * sizeof(double));
            memcpy(sl, &src_l[off], st0 * sizeof(double));
            split_slab_dd_inplace(deg, d1, sh, sl,
                                  dl_h ? &dl_h[off] : NULL, dl_l ? &dl_l[off] : NULL, d1,
                                  dr_h ? &dr_h[off] : NULL, dr_l ? &dr_l[off] : NULL, d1);
        }
    } else {
        for (size_t i = 0u; i < d1; ++i) {
            size_t off = i * st0;
            transpose_sq_4x4(d1, &src_h[off], sh);
            transpose_sq_4x4(d1, &src_l[off], sl);
            split_slab_dd_inplace(deg, d1, sh, sl,
                                  dl_h ? tl_h : NULL, dl_l ? tl_l : NULL, d1,
                                  dr_h ? tr_h : NULL, dr_l ? tr_l : NULL, d1);
            if (dl_h) {
                transpose_sq_4x4(d1, tl_h, &dl_h[off]);
                transpose_sq_4x4(d1, tl_l, &dl_l[off]);
            }
            if (dr_h) {
                transpose_sq_4x4(d1, tr_h, &dr_h[off]);
                transpose_sq_4x4(d1, tr_l, &dr_l[off]);
            }
        }
    }
}
static inline void split_1d_iv(size_t deg, const Iv64* src, size_t st, Iv64* dl, Iv64* dr, Iv64* scr) {
    for (size_t i = 0; i <= deg; ++i) scr[i] = src[i * st];
    dl[0] = scr[0];
    dr[deg * st] = scr[deg];
    for (size_t r = 1; r <= deg; ++r) {
        for (size_t i = 0; i <= deg - r; ++i) scr[i] = iv_avg(scr[i], scr[i + 1]);
        dl[r * st] = scr[0];
        dr[(deg - r) * st] = scr[deg - r];
    }
}
static void split_3d_iv(size_t deg, int ax, const Iv64* src, Iv64* dl, Iv64* dr, Iv64* scr) {
    size_t d1 = deg + 1u, st0 = d1 * d1;
    if (ax == 0) {
        for (size_t j = 0; j < d1; ++j) for (size_t k = 0; k < d1; ++k) {
            size_t o = j * d1 + k; split_1d_iv(deg, src + o, st0, dl + o, dr + o, scr);
        }
    } else if (ax == 1) {
        for (size_t i = 0; i < d1; ++i) for (size_t k = 0; k < d1; ++k) {
            size_t o = i * st0 + k; split_1d_iv(deg, src + o, d1, dl + o, dr + o, scr);
        }
    } else {
        for (size_t i = 0; i < d1; ++i) for (size_t j = 0; j < d1; ++j) {
            size_t o = (i * d1 + j) * d1; split_1d_iv(deg, src + o, 1u, dl + o, dr + o, scr);
        }
    }
}
static Iv64 eval_mid_1d_iv(size_t deg, const Iv64* src, Iv64* scr) {
    for (size_t i = 0; i <= deg; ++i) scr[i] = src[i];
    for (size_t r = 1; r <= deg; ++r) for (size_t i = 0; i <= deg - r; ++i) scr[i] = iv_avg(scr[i], scr[i + 1]);
    return scr[0];
}
static Iv64 eval_mid_3d_iv(size_t deg, const Iv64* b, Iv64* m2, Iv64* m1, Iv64* scr) {
    size_t d1 = deg + 1u;
    for (size_t i = 0; i < d1; ++i) for (size_t j = 0; j < d1; ++j)
        m2[i * d1 + j] = eval_mid_1d_iv(deg, b + (i * d1 + j) * d1, scr);
    for (size_t i = 0; i < d1; ++i) m1[i] = eval_mid_1d_iv(deg, m2 + i * d1, scr);
    return eval_mid_1d_iv(deg, m1, scr);
}
static void det_bern3_root(double s0, Iv64 out[27]) {
    Iv64 a = iv_pt(-1.0), b = iv_pt(s0);
    Iv64 x1[3] = {a, iv_avg(a, b), b};
    Iv64 x2[3] = {iv_sqr(a), iv_mul(a, b), iv_sqr(b)};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) for (int k = 0; k < 3; ++k) {
        Iv64 pr = iv_scale(iv_mul(iv_mul(x1[i], x1[j]), x1[k]), 2.0);
        out[(i * 3 + j) * 3 + k] = iv_sub(iv_sub(iv_sub(iv_add(iv_pt(1.0), pr), x2[i]), x2[j]), x2[k]);
    }
}

typedef struct { double s_lo[3], s_hi[3]; uint32_t depth; Iv64 bdet[27]; double* bt_h; double* bt_l; double err; } DdNode3;
typedef struct { double s_lo[3], s_hi[3]; uint32_t depth; uint32_t am_hint; uint8_t perm[3]; Iv64 bdet[27]; double* bt; double err; double t_max; double max_mag; } BallNode3;

static double* bt_pool_alloc(double*** pool, size_t* plen, size_t n3) {
    if (*plen > 0) return (*pool)[--(*plen)];
    return (double*)xmalloc(n3 * sizeof(double));
}
static void bt_pool_free(double*** pool, size_t* plen, size_t* pcap, double* p) {
    if (*plen == *pcap) {
        *pcap = (*pcap == 0) ? 128u : (*pcap * 2u);
        *pool = (double**)xrealloc(*pool, (*pcap) * sizeof(double*));
    }
    (*pool)[(*plen)++] = p;
}

static inline void update_max4(double a, double b, double c, double d,
                               double* restrict tmax, double* restrict mmag) {
    double m0 = (a > b) ? a : b;
    double m1 = (c > d) ? c : d;
    double m = (m0 > m1) ? m0 : m1;
    if (m > *tmax) *tmax = m;
    double a0 = fabs(a), a1 = fabs(b), a2 = fabs(c), a3 = fabs(d);
    double n0 = (a0 > a1) ? a0 : a1;
    double n1 = (a2 > a3) ? a2 : a3;
    double n = (n0 > n1) ? n0 : n1;
    if (n > *mmag) *mmag = n;
}

static inline void copy_scan_row(double* restrict dst, const double* restrict src, size_t n,
                                 double* restrict tmax, double* restrict mmag) {
    double tm = *tmax, mm = *mmag;
    size_t k = 0u;
    for (; k + 4u <= n; k += 4u) {
        double v0 = src[k], v1 = src[k + 1u], v2 = src[k + 2u], v3 = src[k + 3u];
        dst[k] = v0; dst[k + 1u] = v1; dst[k + 2u] = v2; dst[k + 3u] = v3;
        update_max4(v0, v1, v2, v3, &tm, &mm);
    }
    for (; k < n; ++k) {
        double v = src[k];
        dst[k] = v;
        if (v > tm) tm = v;
        double av = fabs(v);
        if (av > mm) mm = av;
    }
    *tmax = tm; *mmag = mm;
}

#define BV3_MAX2(v0, v1, mx, mg) do { \
    double _m = ((v0) > (v1)) ? (v0) : (v1); \
    if (_m > (mx)) (mx) = _m; \
    double _a0 = fabs(v0), _a1 = fabs(v1); \
    double _n = (_a0 > _a1) ? _a0 : _a1; \
    if (_n > (mg)) (mg) = _n; \
} while (0)

/* 4-wide (2x128-bit SSE2 full Zen 5 pipeline) 4-level de Casteljau pass reading from
 * non-aliasing src_in -> slab with fused (t_max, max_mag) tracking on write (zero extra reads!). */
static void decasteljau_4lvl_src(size_t deg, size_t len,
                                 const double* restrict src_in, size_t src_stride,
                                 double* restrict slab,
                                 double* restrict dl, size_t dl_stride,
                                 double* restrict dr, size_t dr_stride,
                                 double* restrict l_max, double* restrict l_mag,
                                 double* restrict r_max, double* restrict r_mag) {
    const double p0 = 0.5, p1 = 0.25, p2 = 0.125, p3 = 0.0625;
    size_t lim1 = deg - 1u, lim4 = lim1 - 3u;
    double* dl0 = dl ? &dl[1u * dl_stride] : NULL;
    double* dl1 = dl ? &dl[2u * dl_stride] : NULL;
    double* dl2 = dl ? &dl[3u * dl_stride] : NULL;
    double* dl3 = dl ? &dl[4u * dl_stride] : NULL;
    double* dr0 = dr ? &dr[(lim1 - 0u) * dr_stride] : NULL;
    double* dr1 = dr ? &dr[(lim1 - 1u) * dr_stride] : NULL;
    double* dr2 = dr ? &dr[(lim1 - 2u) * dr_stride] : NULL;
    double* dr3 = dr ? &dr[(lim1 - 3u) * dr_stride] : NULL;
    double lm = *l_max, lmg = *l_mag, rm = *r_max, rmg = *r_mag;

    size_t k = 0u;
    for (; k + 4u <= len; k += 4u) {
        const double* r0 = &src_in[0u * src_stride + k];
        const double* r1 = &src_in[1u * src_stride + k];
        const double* r2 = &src_in[2u * src_stride + k];
        const double* r3 = &src_in[3u * src_stride + k];
        double x00 = r0[0], x01 = r0[1], x02 = r0[2], x03 = r0[3];
        double x10 = r1[0], x11 = r1[1], x12 = r1[2], x13 = r1[3];
        double x20 = r2[0], x21 = r2[1], x22 = r2[2], x23 = r2[3];
        double x30 = r3[0], x31 = r3[1], x32 = r3[2], x33 = r3[3];

        double a00 = x00 + x10, a01 = x01 + x11, a02 = x02 + x12, a03 = x03 + x13;
        double a10 = x10 + x20, a11 = x11 + x21, a12 = x12 + x22, a13 = x13 + x23;
        double a20 = x20 + x30, a21 = x21 + x31, a22 = x22 + x32, a23 = x23 + x33;
        double b00 = a00 + a10, b01 = a01 + a11, b02 = a02 + a12, b03 = a03 + a13;
        double b10 = a10 + a20, b11 = a11 + a21, b12 = a12 + a22, b13 = a13 + a23;
        double c00 = b00 + b10, c01 = b01 + b11, c02 = b02 + b12, c03 = b03 + b13;

        if (dl0) {
            double v0 = a00 * p0, v1 = a01 * p0, v2 = a02 * p0, v3 = a03 * p0;
            dl0[k] = v0; dl0[k + 1u] = v1; dl0[k + 2u] = v2; dl0[k + 3u] = v3;
            update_max4(v0, v1, v2, v3, &lm, &lmg);
            v0 = b00 * p1; v1 = b01 * p1; v2 = b02 * p1; v3 = b03 * p1;
            dl1[k] = v0; dl1[k + 1u] = v1; dl1[k + 2u] = v2; dl1[k + 3u] = v3;
            update_max4(v0, v1, v2, v3, &lm, &lmg);
            v0 = c00 * p2; v1 = c01 * p2; v2 = c02 * p2; v3 = c03 * p2;
            dl2[k] = v0; dl2[k + 1u] = v1; dl2[k + 2u] = v2; dl2[k + 3u] = v3;
            update_max4(v0, v1, v2, v3, &lm, &lmg);
        }

        double px0 = x30, px1 = x31, px2 = x32, px3 = x33;
        double ac0 = a20, ac1 = a21, ac2 = a22, ac3 = a23;
        double bc0 = b10, bc1 = b11, bc2 = b12, bc3 = b13;
        double cc0 = c00, cc1 = c01, cc2 = c02, cc3 = c03;
        for (size_t i = 0u; i <= lim4; ++i) {
            const double* sn = &src_in[(i + 4u) * src_stride + k];
            double xn0 = sn[0], xn1 = sn[1], xn2 = sn[2], xn3 = sn[3];
            double an0 = px0 + xn0, an1 = px1 + xn1, an2 = px2 + xn2, an3 = px3 + xn3;
            double bn0 = ac0 + an0, bn1 = ac1 + an1, bn2 = ac2 + an2, bn3 = ac3 + an3;
            double cn0 = bc0 + bn0, cn1 = bc1 + bn1, cn2 = bc2 + bn2, cn3 = bc3 + bn3;
            double* dst = &slab[i * len + k];
            dst[0] = cc0 + cn0; dst[1] = cc1 + cn1; dst[2] = cc2 + cn2; dst[3] = cc3 + cn3;
            px0 = xn0; px1 = xn1; px2 = xn2; px3 = xn3;
            ac0 = an0; ac1 = an1; ac2 = an2; ac3 = an3;
            bc0 = bn0; bc1 = bn1; bc2 = bn2; bc3 = bn3;
            cc0 = cn0; cc1 = cn1; cc2 = cn2; cc3 = cn3;
        }

        if (dl3) {
            const double* s0 = &slab[k];
            double v0 = s0[0] * p3, v1 = s0[1] * p3, v2 = s0[2] * p3, v3 = s0[3] * p3;
            dl3[k] = v0; dl3[k + 1u] = v1; dl3[k + 2u] = v2; dl3[k + 3u] = v3;
            update_max4(v0, v1, v2, v3, &lm, &lmg);
        }
        if (dr0) {
            double v0 = ac0 * p0, v1 = ac1 * p0, v2 = ac2 * p0, v3 = ac3 * p0;
            dr0[k] = v0; dr0[k + 1u] = v1; dr0[k + 2u] = v2; dr0[k + 3u] = v3;
            update_max4(v0, v1, v2, v3, &rm, &rmg);
            v0 = bc0 * p1; v1 = bc1 * p1; v2 = bc2 * p1; v3 = bc3 * p1;
            dr1[k] = v0; dr1[k + 1u] = v1; dr1[k + 2u] = v2; dr1[k + 3u] = v3;
            update_max4(v0, v1, v2, v3, &rm, &rmg);
            v0 = cc0 * p2; v1 = cc1 * p2; v2 = cc2 * p2; v3 = cc3 * p2;
            dr2[k] = v0; dr2[k + 1u] = v1; dr2[k + 2u] = v2; dr2[k + 3u] = v3;
            update_max4(v0, v1, v2, v3, &rm, &rmg);
            const double* sl = &slab[lim4 * len + k];
            v0 = sl[0] * p3; v1 = sl[1] * p3; v2 = sl[2] * p3; v3 = sl[3] * p3;
            dr3[k] = v0; dr3[k + 1u] = v1; dr3[k + 2u] = v2; dr3[k + 3u] = v3;
            update_max4(v0, v1, v2, v3, &rm, &rmg);
        }
    }
    for (; k < len; ++k) {
        double x0 = src_in[0u * src_stride + k], x1 = src_in[1u * src_stride + k];
        double x2 = src_in[2u * src_stride + k], x3 = src_in[3u * src_stride + k];
        double a0 = x0 + x1, a1 = x1 + x2, a2 = x2 + x3;
        double b0 = a0 + a1, b1 = a1 + a2, c0 = b0 + b1;
        if (dl0) {
            double v0 = a0 * p0, v1 = b0 * p1, v2 = c0 * p2;
            dl0[k] = v0; dl1[k] = v1; dl2[k] = v2;
            update_max4(v0, v1, v2, v2, &lm, &lmg);
        }
        double px = x3, ac = a2, bc = b1, cc = c0;
        for (size_t i = 0u; i <= lim4; ++i) {
            double xn = src_in[(i + 4u) * src_stride + k];
            double an = px + xn, bn = ac + an, cn = bc + bn;
            slab[i * len + k] = cc + cn;
            px = xn; ac = an; bc = bn; cc = cn;
        }
        if (dl3) { double v3 = slab[k] * p3; dl3[k] = v3; BV3_MAX2(v3, v3, lm, lmg); }
        if (dr0) {
            double v0 = ac * p0, v1 = bc * p1, v2 = cc * p2, v3 = slab[lim4 * len + k] * p3;
            dr0[k] = v0; dr1[k] = v1; dr2[k] = v2; dr3[k] = v3;
            update_max4(v0, v1, v2, v3, &rm, &rmg);
        }
    }
    *l_max = lm; *l_mag = lmg; *r_max = rm; *r_mag = rmg;
}

/* 4-level fused pure-addition de Casteljau with zero-slab-write 3-level & 2-level terminal passes
 * and fused on-write (t_max, max_mag) tracking (zero extra tensor memory reads!). */
static void decasteljau_slab_fused(size_t deg, size_t len,
                                   const double* restrict src_in, size_t src_stride,
                                   double* restrict slab,
                                   double* restrict dl, size_t dl_stride,
                                   double* restrict dr, size_t dr_stride,
                                   double* restrict l_max, double* restrict l_mag,
                                   double* restrict r_max, double* restrict r_mag) {
    if (dl) copy_scan_row(dl, &src_in[0], len, l_max, l_mag);
    if (dr) copy_scan_row(&dr[deg * dr_stride], &src_in[deg * src_stride], len, r_max, r_mag);

    double scale = 1.0;
    size_t r = 1u;
    if (deg >= 4u) {
        decasteljau_4lvl_src(deg, len, src_in, src_stride, slab, dl, dl_stride, dr, dr_stride,
                             l_max, l_mag, r_max, r_mag);
        scale = 0.0625;
        r = 5u;
    } else {
        for (size_t i = 0u; i <= deg; ++i)
            memcpy(&slab[i * len], &src_in[i * src_stride], len * sizeof(double));
    }

    for (; r + 3u <= deg; r += 4u) {
        double p0 = 0.5 * scale;
        double p1 = 0.25 * scale;
        double p2 = 0.125 * scale;
        double p3 = 0.0625 * scale;
        scale = p3;
        size_t lim1 = deg - r;
        size_t lim4 = lim1 - 3u;
        double* dl0 = dl ? &dl[(r + 0u) * dl_stride] : NULL;
        double* dl1 = dl ? &dl[(r + 1u) * dl_stride] : NULL;
        double* dl2 = dl ? &dl[(r + 2u) * dl_stride] : NULL;
        double* dl3 = dl ? &dl[(r + 3u) * dl_stride] : NULL;
        double* dr0 = dr ? &dr[(lim1 - 0u) * dr_stride] : NULL;
        double* dr1 = dr ? &dr[(lim1 - 1u) * dr_stride] : NULL;
        double* dr2 = dr ? &dr[(lim1 - 2u) * dr_stride] : NULL;
        double* dr3 = dr ? &dr[(lim1 - 3u) * dr_stride] : NULL;
        double lm = *l_max, lmg = *l_mag, rm = *r_max, rmg = *r_mag;

        size_t k = 0u;
        for (; k + 4u <= len; k += 4u) {
            const double* r0 = &slab[0u * len + k];
            const double* r1 = &slab[1u * len + k];
            const double* r2 = &slab[2u * len + k];
            const double* r3 = &slab[3u * len + k];
            double x00 = r0[0], x01 = r0[1], x02 = r0[2], x03 = r0[3];
            double x10 = r1[0], x11 = r1[1], x12 = r1[2], x13 = r1[3];
            double x20 = r2[0], x21 = r2[1], x22 = r2[2], x23 = r2[3];
            double x30 = r3[0], x31 = r3[1], x32 = r3[2], x33 = r3[3];

            double a00 = x00 + x10, a01 = x01 + x11, a02 = x02 + x12, a03 = x03 + x13;
            double a10 = x10 + x20, a11 = x11 + x21, a12 = x12 + x22, a13 = x13 + x23;
            double a20 = x20 + x30, a21 = x21 + x31, a22 = x22 + x32, a23 = x23 + x33;
            double b00 = a00 + a10, b01 = a01 + a11, b02 = a02 + a12, b03 = a03 + a13;
            double b10 = a10 + a20, b11 = a11 + a21, b12 = a12 + a22, b13 = a13 + a23;
            double c00 = b00 + b10, c01 = b01 + b11, c02 = b02 + b12, c03 = b03 + b13;

            if (dl0) {
                double v0 = a00 * p0, v1 = a01 * p0, v2 = a02 * p0, v3 = a03 * p0;
                dl0[k] = v0; dl0[k + 1u] = v1; dl0[k + 2u] = v2; dl0[k + 3u] = v3;
                update_max4(v0, v1, v2, v3, &lm, &lmg);
                v0 = b00 * p1; v1 = b01 * p1; v2 = b02 * p1; v3 = b03 * p1;
                dl1[k] = v0; dl1[k + 1u] = v1; dl1[k + 2u] = v2; dl1[k + 3u] = v3;
                update_max4(v0, v1, v2, v3, &lm, &lmg);
                v0 = c00 * p2; v1 = c01 * p2; v2 = c02 * p2; v3 = c03 * p2;
                dl2[k] = v0; dl2[k + 1u] = v1; dl2[k + 2u] = v2; dl2[k + 3u] = v3;
                update_max4(v0, v1, v2, v3, &lm, &lmg);
            }

            double px0 = x30, px1 = x31, px2 = x32, px3 = x33;
            double ac0 = a20, ac1 = a21, ac2 = a22, ac3 = a23;
            double bc0 = b10, bc1 = b11, bc2 = b12, bc3 = b13;
            double cc0 = c00, cc1 = c01, cc2 = c02, cc3 = c03;
            for (size_t i = 0u; i <= lim4; ++i) {
                const double* sn = &slab[(i + 4u) * len + k];
                double xn0 = sn[0], xn1 = sn[1], xn2 = sn[2], xn3 = sn[3];
                double an0 = px0 + xn0, an1 = px1 + xn1, an2 = px2 + xn2, an3 = px3 + xn3;
                double bn0 = ac0 + an0, bn1 = ac1 + an1, bn2 = ac2 + an2, bn3 = ac3 + an3;
                double cn0 = bc0 + bn0, cn1 = bc1 + bn1, cn2 = bc2 + bn2, cn3 = bc3 + bn3;
                double* dst = &slab[i * len + k];
                dst[0] = cc0 + cn0; dst[1] = cc1 + cn1; dst[2] = cc2 + cn2; dst[3] = cc3 + cn3;
                px0 = xn0; px1 = xn1; px2 = xn2; px3 = xn3;
                ac0 = an0; ac1 = an1; ac2 = an2; ac3 = an3;
                bc0 = bn0; bc1 = bn1; bc2 = bn2; bc3 = bn3;
                cc0 = cn0; cc1 = cn1; cc2 = cn2; cc3 = cn3;
            }

            if (dl3) {
                const double* s0 = &slab[k];
                double v0 = s0[0] * p3, v1 = s0[1] * p3, v2 = s0[2] * p3, v3 = s0[3] * p3;
                dl3[k] = v0; dl3[k + 1u] = v1; dl3[k + 2u] = v2; dl3[k + 3u] = v3;
                update_max4(v0, v1, v2, v3, &lm, &lmg);
            }
            if (dr0) {
                double v0 = ac0 * p0, v1 = ac1 * p0, v2 = ac2 * p0, v3 = ac3 * p0;
                dr0[k] = v0; dr0[k + 1u] = v1; dr0[k + 2u] = v2; dr0[k + 3u] = v3;
                update_max4(v0, v1, v2, v3, &rm, &rmg);
                v0 = bc0 * p1; v1 = bc1 * p1; v2 = bc2 * p1; v3 = bc3 * p1;
                dr1[k] = v0; dr1[k + 1u] = v1; dr1[k + 2u] = v2; dr1[k + 3u] = v3;
                update_max4(v0, v1, v2, v3, &rm, &rmg);
                v0 = cc0 * p2; v1 = cc1 * p2; v2 = cc2 * p2; v3 = cc3 * p2;
                dr2[k] = v0; dr2[k + 1u] = v1; dr2[k + 2u] = v2; dr2[k + 3u] = v3;
                update_max4(v0, v1, v2, v3, &rm, &rmg);
                const double* sl = &slab[lim4 * len + k];
                v0 = sl[0] * p3; v1 = sl[1] * p3; v2 = sl[2] * p3; v3 = sl[3] * p3;
                dr3[k] = v0; dr3[k + 1u] = v1; dr3[k + 2u] = v2; dr3[k + 3u] = v3;
                update_max4(v0, v1, v2, v3, &rm, &rmg);
            }
        }
        for (; k < len; ++k) {
            double x0 = slab[0u * len + k], x1 = slab[1u * len + k];
            double x2 = slab[2u * len + k], x3 = slab[3u * len + k];
            double a0 = x0 + x1, a1 = x1 + x2, a2 = x2 + x3;
            double b0 = a0 + a1, b1 = a1 + a2, c0 = b0 + b1;
            if (dl0) {
                double v0 = a0 * p0, v1 = b0 * p1, v2 = c0 * p2;
                dl0[k] = v0; dl1[k] = v1; dl2[k] = v2;
                update_max4(v0, v1, v2, v2, &lm, &lmg);
            }
            double px = x3, ac = a2, bc = b1, cc = c0;
            for (size_t i = 0u; i <= lim4; ++i) {
                double xn = slab[(i + 4u) * len + k];
                double an = px + xn, bn = ac + an, cn = bc + bn;
                slab[i * len + k] = cc + cn;
                px = xn; ac = an; bc = bn; cc = cn;
            }
            if (dl3) { double v3 = slab[k] * p3; dl3[k] = v3; BV3_MAX2(v3, v3, lm, lmg); }
            if (dr0) {
                double v0 = ac * p0, v1 = bc * p1, v2 = cc * p2, v3 = slab[lim4 * len + k] * p3;
                dr0[k] = v0; dr1[k] = v1; dr2[k] = v2; dr3[k] = v3;
                update_max4(v0, v1, v2, v3, &rm, &rmg);
            }
        }
        if (scale < 0x1p-64) {
            for (size_t i = 0u; i <= lim4; ++i) {
                double* row = &slab[i * len];
                for (size_t j = 0u; j < len; ++j) row[j] *= scale;
            }
            scale = 1.0;
        }
        *l_max = lm; *l_mag = lmg; *r_max = rm; *r_mag = rmg;
    }

    /* Zero-slab-write register-only terminal pass for remaining rem in {1, 2, 3} levels! */
    size_t rem = (r <= deg) ? (deg - r + 1u) : 0u;
    if (rem == 3u) {
        double p0 = 0.5 * scale, p1 = 0.25 * scale, p2 = 0.125 * scale;
        double* dl0 = dl ? &dl[(r + 0u) * dl_stride] : NULL;
        double* dl1 = dl ? &dl[(r + 1u) * dl_stride] : NULL;
        double* dl2 = dl ? &dl[(r + 2u) * dl_stride] : NULL;
        double* dr2 = dr ? &dr[2u * dr_stride] : NULL;
        double* dr1 = dr ? &dr[1u * dr_stride] : NULL;
        double* dr0 = dr ? &dr[0u] : NULL;
        const double* s0 = &slab[0u * len];
        const double* s1 = &slab[1u * len];
        const double* s2 = &slab[2u * len];
        const double* s3 = &slab[3u * len];
        double lm = *l_max, lmg = *l_mag, rm = *r_max, rmg = *r_mag;
        for (size_t k = 0u; k < len; ++k) {
            double a0 = s0[k] + s1[k], a1 = s1[k] + s2[k], a2 = s2[k] + s3[k];
            double b0 = a0 + a1, b1 = a1 + a2;
            double c0 = b0 + b1;
            if (dl0) {
                double v0 = a0 * p0, v1 = b0 * p1, v2 = c0 * p2;
                dl0[k] = v0; dl1[k] = v1; dl2[k] = v2;
                update_max4(v0, v1, v2, v2, &lm, &lmg);
            }
            if (dr2) {
                double v0 = a2 * p0, v1 = b1 * p1, v2 = c0 * p2;
                dr2[k] = v0; dr1[k] = v1; dr0[k] = v2;
                update_max4(v0, v1, v2, v2, &rm, &rmg);
            }
        }
        *l_max = lm; *l_mag = lmg; *r_max = rm; *r_mag = rmg;
    } else if (rem == 2u) {
        double p0 = 0.5 * scale, p1 = 0.25 * scale;
        double* dl0 = dl ? &dl[(r + 0u) * dl_stride] : NULL;
        double* dl1 = dl ? &dl[(r + 1u) * dl_stride] : NULL;
        double* dr1 = dr ? &dr[1u * dr_stride] : NULL;
        double* dr0 = dr ? &dr[0u] : NULL;
        const double* s0 = &slab[0u * len];
        const double* s1 = &slab[1u * len];
        const double* s2 = &slab[2u * len];
        double lm = *l_max, lmg = *l_mag, rm = *r_max, rmg = *r_mag;
        for (size_t k = 0u; k < len; ++k) {
            double a0 = s0[k] + s1[k], a1 = s1[k] + s2[k];
            double b0 = a0 + a1;
            if (dl0) {
                double v0 = a0 * p0, v1 = b0 * p1;
                dl0[k] = v0; dl1[k] = v1;
                BV3_MAX2(v0, v1, lm, lmg);
            }
            if (dr1) {
                double v0 = a1 * p0, v1 = b0 * p1;
                dr1[k] = v0; dr0[k] = v1;
                BV3_MAX2(v0, v1, rm, rmg);
            }
        }
        *l_max = lm; *l_mag = lmg; *r_max = rm; *r_mag = rmg;
    } else if (rem == 1u) {
        double p0 = 0.5 * scale;
        double* dld = dl ? &dl[deg * dl_stride] : NULL;
        double* dr0 = dr ? dr : NULL;
        const double* s0 = &slab[0u * len];
        const double* s1 = &slab[1u * len];
        double lm = *l_max, lmg = *l_mag, rm = *r_max, rmg = *r_mag;
        for (size_t k = 0u; k < len; ++k) {
            double w = (s0[k] + s1[k]) * p0;
            if (dld) { dld[k] = w; BV3_MAX2(w, w, lm, lmg); }
            if (dr0) { dr0[k] = w; BV3_MAX2(w, w, rm, rmg); }
        }
        *l_max = lm; *l_mag = lmg; *r_max = rm; *r_mag = rmg;
    }
}

static void split_3d_ball(size_t deg, int pos,
                          const double* restrict src,
                          double* restrict dl, double* restrict dr,
                          double* restrict slab, double* restrict slab_t,
                          double* restrict out_l_max, double* restrict out_l_mag, uint32_t* restrict out_l_hint,
                          double* restrict out_r_max, double* restrict out_r_mag, uint32_t* restrict out_r_hint) {
    size_t d1 = deg + 1u, st0 = d1 * d1;
    double l_max = -1e300, l_mag = 0.0, r_max = -1e300, r_mag = 0.0;
    uint32_t l_hint = 0u, r_hint = 0u;
    if (pos == 0) {
        const size_t B = 48u;
        for (size_t off = 0u; off < st0; off += B) {
            size_t len = (off + B <= st0) ? B : (st0 - off);
            double plm = l_max, prm = r_max;
            decasteljau_slab_fused(deg, len, &src[off], st0, slab,
                                   dl ? &dl[off] : NULL, st0,
                                   dr ? &dr[off] : NULL, st0,
                                   &l_max, &l_mag, &r_max, &r_mag);
            if (l_max > plm) l_hint = 0x80000000u | (uint32_t)off;
            if (r_max > prm) r_hint = 0x80000000u | (uint32_t)off;
        }
    } else if (pos == 1) {
        for (size_t i = 0u; i < d1; ++i) {
            size_t off = i * st0;
            double plm = l_max, prm = r_max;
            decasteljau_slab_fused(deg, d1, &src[off], d1, slab,
                                   dl ? &dl[off] : NULL, d1,
                                   dr ? &dr[off] : NULL, d1,
                                   &l_max, &l_mag, &r_max, &r_mag);
            if (l_max > plm) l_hint = (uint32_t)i;
            if (r_max > prm) r_hint = (uint32_t)i;
        }
    } else {
        /* Single L1 input transpose into non-aliasing slab_t -> direct write into dl/dr! */
        for (size_t i = 0u; i < d1; ++i) {
            size_t off = i * st0;
            double plm = l_max, prm = r_max;
            transpose_sq_4x4(d1, &src[off], slab_t);
            decasteljau_slab_fused(deg, d1, slab_t, d1, slab,
                                   dl ? &dl[off] : NULL, d1,
                                   dr ? &dr[off] : NULL, d1,
                                   &l_max, &l_mag, &r_max, &r_mag);
            if (l_max > plm) l_hint = (uint32_t)i;
            if (r_max > prm) r_hint = (uint32_t)i;
        }
    }
    *out_l_max = l_max; *out_l_mag = l_mag; *out_l_hint = l_hint;
    *out_r_max = r_max; *out_r_mag = r_mag; *out_r_hint = r_hint;
}

/* Exact O(d1^3) 3D midpoint evaluation T(1/2,1/2,1/2) via exact dyadic weights w_i = C(d,i)*2^-d.
 * 12x fewer flops than 3D de Casteljau and 100% stride-1 vectorizable. */
static double eval_mid_3d_binom(size_t d1, const double* restrict b,
                                const double* restrict w,
                                double* restrict m2, double* restrict m1) {
    for (size_t i = 0; i < d1; ++i) {
        for (size_t j = 0; j < d1; ++j) {
            const double* row = &b[(i * d1 + j) * d1];
            double s = 0.0;
            for (size_t k = 0; k < d1; ++k) s += row[k] * w[k];
            m2[i * d1 + j] = s;
        }
    }
    for (size_t i = 0; i < d1; ++i) {
        const double* row = &m2[i * d1];
        double s = 0.0;
        for (size_t j = 0; j < d1; ++j) s += row[j] * w[j];
        m1[i] = s;
    }
    double val = 0.0;
    for (size_t i = 0; i < d1; ++i) val += m1[i] * w[i];
    return val;
}

/* On the Gram domain all triples receive base*2^-60. For a
 * monochromatic triangle (both classes defined on edge inner products)
 * an independently verified increment of extra*2^-60 is available.
 * See A. Gu, doi:10.5281/zenodo.25225801, Proposition 7.1. */
typedef struct {
    uint64_t base, extra;
    double left, right;
    bool fixed;
    uint64_t moment_start;
    int64_t tilt[41];
    bool tilted;
    uint64_t refine, probe;
} TripleFloor;

static bool bv3_unsorted(const double *lo, const double *hi) {
    /* Up to 90 dyadic splits. Only prune a strict separation beyond the
     * accumulated endpoint rounding of both coordinates. */
    return lo[0] > hi[1] + 0x1p-40 || lo[1] > hi[2] + 0x1p-40;
}

/* For the colour bonus, skip a box only when one whole coordinate lies
 * inside the first color and another lies outside. Use closed supersets
 * of both colors on their common frontier. All bounds are outward. */
static bool bv3_mixed_only(const TripleFloor *color, const double *lo, const double *hi) {
    if (!color) return false;
    /* Each bisection of [0,1] incurs at most 2^-52 endpoint error.
     * Allow more than 1000 such steps, beyond the subdivision limit. */
    bool inside=false, outside=false;
    for (size_t a=0; a<3u; ++a) {
        const double x=ndown(ndown(1.5*(lo[a]-0x1p-40))-1.0);
        const double y=nup(nup(1.5*(hi[a]+0x1p-40))-1.0);
        if (x>color->left && y<color->right) inside=true;
        if (x>color->right || y<color->left) outside=true;
    }
    return inside && outside;
}

static void bv3_add_floor(FixIv *root, size_t count, uint64_t units) {
    if (units==0) return;
    /* Bernstein bases sum to one, including on the tensor product. */
    const FixIv shift=fx_from_rat((int64_t)units,UINT64_C(1)<<60);
    for (size_t i=0;i<count;++i) root[i]=fx_add(root+i,&shift);
}

/* Independent boundary test for fixed subdivisions. Elevate the
 * interval determinant of degree two one axis at a time. An interval
 * of nonnegative multipliers is intersected downwards: each retained
 * lambda satisfies upper(T_i) + lambda upper(det_i) <= 0. */
static Iv64 bv3_raise_det(const Iv64 *w, const Iv64 *v, size_t stride) {
    return iv_add(iv_add(iv_mul(w[0],v[0]),iv_mul(w[1],v[stride])),
                  iv_mul(w[2],v[2u*stride]));
}

static bool bv3_fixed_boundary(size_t side, const FixNode3 *cell, Iv64 weights[41][3]) {
    double lower=0.0,upper=INFINITY;
    for (size_t i=0;i<side;++i) {
        Iv64 plane[9];
        for (size_t p=0;p<9u;++p)
            plane[p]=bv3_raise_det(weights[i],cell->bdet+p,9u);
        for (size_t j=0;j<side;++j) {
            Iv64 line[3];
            for (size_t p=0;p<3u;++p)
                line[p]=bv3_raise_det(weights[j],plane+p,3u);
            for (size_t k=0;k<side;++k) {
                const double du=bv3_raise_det(weights[k],line,1u).hi;
                const double tu=fx_to_iv64(cell->bt+(i*side+j)*side+k).hi;
                if (!isfinite(du) || !isfinite(tu)) return false;
                if (tu>=0.0) {
                    if (!(du<0.0)) return false;
                    lower=fmax(lower,nup(tu/(-du)));
                } else if (du>0.0) {
                    upper=fmin(upper,ndown((-tu)/du));
                }
                if (lower>upper) return false;
            }
        }
    }
    return isfinite(lower);
}

static Bern3DStats verify_3d_domain(size_t deg, double s0, FixIv* broot, const TripleFloor *color, bool fixed,
                                     TripleFloor *search) {
    Bern3DStats st;
    memset(&st, 0, sizeof(st));
    st.fail_reason = "none";
    /* A changing floor can only decrease. Previously pruned nodes
     * remain proved. A midpoint is a search hint, never a proof.
     * Keep the polynomial unshifted, reserving the floor as a one-sided
     * error allowance during each closure test, never during a split. */
    double floor_shift=search?(double)search->base*0x1p-60:0.0;
    double limiting[3]={0.0,0.0,0.0};
    size_t decreases=0;
    size_t d1 = deg + 1u, n3 = d1 * d1 * d1;
    uint64_t* binom = build_binom(deg);
    double* elev_m = (double*)xcalloc(d1 * 3u, sizeof(double));
    double elev_e = 0.0;
    Iv64 weights[41][3]={0};
    size_t dm2 = (deg >= 2u) ? (deg - 2u) : 0u;
    for (size_t r = 0; r <= deg; ++r) for (size_t k = 0; k <= 2u; ++k) {
        if (deg>=2u && r >= k && (r - k) <= dm2) {
            Iv64 num = iv_pt((double)(binom[2u * d1 + k] * binom[dm2 * d1 + (r - k)]));
            Iv64 den = iv_pt((double)binom[deg * d1 + r]);
            Iv64 ev = {0.0, 0.0};
            if (!iv_div(num, den, &ev)) { fprintf(stderr, "elev div fail\n"); exit(2); }
            double mid = 0.5 * ev.lo + 0.5 * ev.hi;
            double rl = nup(mid - ev.lo), rh = nup(ev.hi - mid);
            double rad = (rl > rh) ? rl : rh;
            weights[r][k]=ev;
            elev_m[r * 3u + k] = mid;
            if (rad > elev_e) elev_e = rad;
        }
    }
    double* mid_w = (double*)xmalloc(d1 * sizeof(double));
    for (size_t r = 0; r <= deg; ++r)
        mid_w[r] = ldexp((double)binom[deg * d1 + r], -(int)deg);
    free(binom);

    Iv64* iscr = (Iv64*)xmalloc((d1 + 2u) * sizeof(Iv64));
    size_t dcap = 64, dlen = 0;
    DdNode3* dstk = (DdNode3*)xmalloc(dcap * sizeof(DdNode3));
    /* Pre-split in exact 384-bit FixIv (2^-192 rounding unit) while max_mag > 1e5
     * so high-degree high-d (d >= 39, d_BV >= 26) root Bernstein magnitudes (~1e17..1e19)
     * never lose digits when handed off to 106-bit DD (dd_err stays <= ~1e-24). */
    size_t fcap = 64, flen = 0;
    FixNode3* fstk = (FixNode3*)xmalloc(fcap * sizeof(FixNode3));
    FixIv* fscr = (FixIv*)xmalloc(d1 * sizeof(FixIv));
    FixNode3 froot;
    for (int a = 0; a < 3; ++a) { froot.s_lo[a] = 0.0; froot.s_hi[a] = 1.0; }
    froot.depth = 0u;
    det_bern3_root(s0, froot.bdet);
    froot.bt = broot;
    fstk[flen++] = froot;
    size_t icap = 256, ilen = 0;
    BallNode3* istk = (BallNode3*)xmalloc(icap * sizeof(BallNode3));
    double** pool = NULL;
    size_t pool_len = 0, pool_cap = 0;
    size_t slab_cap = (d1 * 48u > d1 * d1) ? (d1 * 48u) : (d1 * d1);
    double* dd_sh = (double*)xmalloc(slab_cap * sizeof(double));
    double* dd_sl = (double*)xmalloc(slab_cap * sizeof(double));
    double* dd_tlh = (double*)xmalloc(d1 * d1 * sizeof(double));
    double* dd_tll = (double*)xmalloc(d1 * d1 * sizeof(double));
    double* dd_trh = (double*)xmalloc(d1 * d1 * sizeof(double));
    double* dd_trl = (double*)xmalloc(d1 * d1 * sizeof(double));

    double* d1b = (double*)xmalloc(9u * d1 * sizeof(double));
    double* d2b = (double*)xmalloc(3u * d1 * d1 * sizeof(double));
    double* slab  = (double*)xmalloc(slab_cap * sizeof(double));
    double* slab_t = (double*)xmalloc(d1 * d1 * sizeof(double));
    double* mid2  = (double*)xmalloc(d1 * d1 * sizeof(double));
    double* mid1  = (double*)xmalloc(d1 * sizeof(double));
    Iv64 dm2b[9], dm1b[3];
    /* Precomputed degree-d Bernstein quadratic basis x_r = r/d and x_r^2 - w_r = r*(r-1)/(d*(d-1)) */
    double sos_x[64], sos_x2mw[64];
    if (deg >= 2u && d1 <= 64u) {
        double inv_d = 1.0 / (double)deg;
        double inv_ddm1 = 1.0 / ((double)deg * (double)(deg - 1u));
        for (size_t r = 0u; r < d1; ++r) {
            sos_x[r] = (double)r * inv_d;
            sos_x2mw[r] = (double)(r * (r > 0u ? (r - 1u) : 0u)) * inv_ddm1;
        }
    }

    bool ok = true;
    /* Visit descendants before converting another sibling. Precision can
     * decrease along a path, so the three LIFO stacks together hold one
     * depth-first traversal, including on an early failure. */
    while (flen || dlen || ilen) {
        const size_t pending = flen + dlen + ilen;
        const size_t bytes = n3 * (flen * sizeof(FixIv) +
                                   (2u * dlen + ilen + pool_len) * sizeof(double));
        if (pending > st.peak_pending) st.peak_pending = pending;
        if (bytes > st.peak_pending_bytes) st.peak_pending_bytes = bytes;
        if (!ilen && !dlen) {
            FixNode3 fcur = fstk[--flen];
            if (bv3_unsorted(fcur.s_lo, fcur.s_hi) ||
                bv3_mixed_only(color,fcur.s_lo,fcur.s_hi)) {
                ++st.examined; ++st.closed_unsorted;
                fx_arr_free(fcur.bt, n3);
                continue;
            }
            double det_max = -1e300;
            for (int q = 0; q < 27; ++q) if (fcur.bdet[q].hi > det_max) det_max = fcur.bdet[q].hi;
            if (det_max < 0.0) {
                ++st.examined; ++st.closed_out;
                fx_arr_free(fcur.bt, n3);
                continue;
            }
            double fmag = 0.0, ftmax = -1e300;
            for (size_t q = 0; q < n3; ++q) {
                double mlo, mhi;
                i384_scaled_to_f64(&fcur.bt[q].mid, &mlo, &mhi);
                double am = fmax(fabs(mlo), fabs(mhi));
                if (am > fmag) fmag = am;
                double ub = nup(mhi + fcur.bt[q].rad);
                if (ub > ftmax) ftmax = ub;
            }
            if (ftmax < -floor_shift) {
                ++st.examined; ++st.closed_neg;
                if (fcur.depth > st.max_depth) st.max_depth = fcur.depth;
                fx_arr_free(fcur.bt, n3);
                continue;
            }
            if (fixed && deg>=2u && fcur.depth>=3u) {
                bool touches=false;
                for (size_t q=0;q<27u;++q) if (fcur.bdet[q].lo<0.0) touches=true;
                if (touches && bv3_fixed_boundary(d1,&fcur,weights)) {
                    ++st.examined; ++st.closed_mult;
                    if (fcur.depth>st.max_depth) st.max_depth=fcur.depth;
                    fx_arr_free(fcur.bt,n3);
                    continue;
                }
            }
            if (fixed && (fcur.depth>=90u || st.examined>=500000u)) {
                st.fail_reason="FIXED_SUBDIVISION_LIMIT";
                st.fail_val=ftmax;
                st.max_depth=fcur.depth;
                for (int j=0;j<3;++j)
                    st.fail_pt[j]=-1.0+(1.0+s0)*0.5*(fcur.s_lo[j]+fcur.s_hi[j]);
                fx_arr_free(fcur.bt,n3);
                ok = false;
                break;
            }
            if (fixed || (fmag > 1e5 && fcur.depth < 24u)) {
                ++st.examined;
                int ax = 2; double mw = fcur.s_hi[2] - fcur.s_lo[2];
                if (fcur.s_hi[0] - fcur.s_lo[0] > mw) { mw = fcur.s_hi[0] - fcur.s_lo[0]; ax = 0; }
                if (fcur.s_hi[1] - fcur.s_lo[1] > mw) ax = 1;
                double smid = 0.5 * (fcur.s_lo[ax] + fcur.s_hi[ax]);
                FixNode3 fL = fcur, fR = fcur;
                fL.s_hi[ax] = smid; fL.depth = fcur.depth + 1u; fL.bt = NULL;
                fR.s_lo[ax] = smid; fR.depth = fcur.depth + 1u; fR.bt = NULL;
                split_3d_iv(2u, ax, fcur.bdet, fL.bdet, fR.bdet, iscr);
                bool needL = true, needR = true;
                if (bv3_unsorted(fL.s_lo, fL.s_hi)) {
                    ++st.examined; ++st.closed_unsorted; needL = false;
                } else {
                    double dm = -1e300;
                    for (int q = 0; q < 27; ++q) if (fL.bdet[q].hi > dm) dm = fL.bdet[q].hi;
                    if (dm < 0.0) { ++st.examined; ++st.closed_out; needL = false; }
                }
                if (bv3_unsorted(fR.s_lo, fR.s_hi)) {
                    ++st.examined; ++st.closed_unsorted; needR = false;
                } else {
                    double dm = -1e300;
                    for (int q = 0; q < 27; ++q) if (fR.bdet[q].hi > dm) dm = fR.bdet[q].hi;
                    if (dm < 0.0) { ++st.examined; ++st.closed_out; needR = false; }
                }
                if (!needL && !needR) { fx_arr_free(fcur.bt, n3); continue; }
                if (needL) fL.bt = (FixIv*)xmalloc(n3 * sizeof(FixIv));
                if (needR) fR.bt = (FixIv*)xmalloc(n3 * sizeof(FixIv));
                ++st.split_fix;
                split_3d_fix(deg, ax, fcur.bt, fL.bt, fR.bt, fscr);
                fx_arr_free(fcur.bt, n3);
                if (flen + 2u > fcap) { fcap *= 2u; fstk = (FixNode3*)xrealloc(fstk, fcap * sizeof(FixNode3)); }
                if (needR) fstk[flen++] = fR;
                if (needL) fstk[flen++] = fL;
                continue;
            }
            DdNode3 root;
            for (int a = 0; a < 3; ++a) { root.s_lo[a] = fcur.s_lo[a]; root.s_hi[a] = fcur.s_hi[a]; }
            root.depth = fcur.depth;
            memcpy(root.bdet, fcur.bdet, sizeof(root.bdet));
            root.bt_h = bt_pool_alloc(&pool, &pool_len, n3);
            root.bt_l = bt_pool_alloc(&pool, &pool_len, n3);
            double root_err = 0.0;
            for (size_t q = 0; q < n3; ++q) {
                double mlo, mhi;
                i384_scaled_to_f64(&fcur.bt[q].mid, &mlo, &mhi);
                double hi = 0.5 * mlo + 0.5 * mhi;
                double lo = 0.0, rad = 0.0;
                if (fabs(hi) >= 0x1p-120 && fabs(hi) < 0x1p160) {
                    I384 hfx = i384_from_exact_f64(hi);
                    I384 rem = i384_sub(&fcur.bt[q].mid, &hfx);
                    double rlo, rhi;
                    i384_scaled_to_f64(&rem, &rlo, &rhi);
                    lo = 0.5 * rlo + 0.5 * rhi;
                    double rl = nup(lo - rlo), rh = nup(rhi - lo);
                    rad = nup(((rl > rh) ? rl : rh) + fcur.bt[q].rad);
                } else {
                    double rl = nup(hi - mlo), rh = nup(mhi - hi);
                    rad = nup(((rl > rh) ? rl : rh) + fcur.bt[q].rad);
                }
                if (rad > root_err) root_err = rad;
                double nh, nl;
                dd_two_sum(hi, lo, &nh, &nl);
                root.bt_h[q] = nh;
                root.bt_l[q] = nl;
            }
            fx_arr_free(fcur.bt, n3);
            root.err = root_err;
            if (dlen == dcap) { dcap *= 2u; dstk = (DdNode3*)xrealloc(dstk, dcap * sizeof(DdNode3)); }
            dstk[dlen++] = root;
            continue;
        }
        if (!ilen) {
            DdNode3 cur = dstk[--dlen];
            if (bv3_unsorted(cur.s_lo, cur.s_hi) ||
                bv3_mixed_only(color,cur.s_lo,cur.s_hi)) {
                ++st.examined; ++st.closed_unsorted;
                bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt_h); bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt_l);
                continue;
            }
            double det_max = -1e300;
            for (int q = 0; q < 27; ++q) if (cur.bdet[q].hi > det_max) det_max = cur.bdet[q].hi;
            if (det_max < 0.0) {
                ++st.examined; ++st.closed_out;
                bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt_h); bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt_l);
                continue;
            }
            double max_mag = 0.0, t_max = -1e300;
            for (size_t q = 0; q < n3; ++q) {
                double v = cur.bt_h[q];
                double am = fabs(v) + fabs(cur.bt_l[q]);
                if (am > max_mag) max_mag = am;
                double ub = nup(nup(v + cur.bt_l[q]) + cur.err);
                if (ub > t_max) t_max = ub;
            }
            if (t_max < -floor_shift) {
                ++st.examined; ++st.closed_neg;
                if (cur.depth > st.max_depth) st.max_depth = cur.depth;
                bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt_h); bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt_l);
                continue;
            }
            /* Transition to centered binary64 with the actual conversion
             * residual, tracked outward through all remaining splits. */
            if (max_mag > 64.0 && cur.depth < 42u) {
                ++st.examined;
                int ax = 2; double mw = cur.s_hi[2] - cur.s_lo[2];
                if (cur.s_hi[0] - cur.s_lo[0] > mw) { mw = cur.s_hi[0] - cur.s_lo[0]; ax = 0; }
                if (cur.s_hi[1] - cur.s_lo[1] > mw) ax = 1;
                double smid = 0.5 * (cur.s_lo[ax] + cur.s_hi[ax]);
                double dd_child_err = nup(cur.err + nup(nup((double)deg * nup(0x1p-101 * max_mag)) +
                                                        nup((double)deg * 0x1p-950)));
                DdNode3 bL = cur, bR = cur;
                bL.s_hi[ax] = smid; bL.depth = cur.depth + 1u; bL.err = dd_child_err;
                bR.s_lo[ax] = smid; bR.depth = cur.depth + 1u; bR.err = dd_child_err;
                split_3d_iv(2u, ax, cur.bdet, bL.bdet, bR.bdet, iscr);
                bool needL = true, needR = true;
                if (bv3_unsorted(bL.s_lo, bL.s_hi)) {
                    ++st.examined; ++st.closed_unsorted; needL = false;
                } else {
                    double dm = -1e300;
                    for (int q = 0; q < 27; ++q) if (bL.bdet[q].hi > dm) dm = bL.bdet[q].hi;
                    if (dm < 0.0) { ++st.examined; ++st.closed_out; needL = false; }
                }
                if (bv3_unsorted(bR.s_lo, bR.s_hi)) {
                    ++st.examined; ++st.closed_unsorted; needR = false;
                } else {
                    double dm = -1e300;
                    for (int q = 0; q < 27; ++q) if (bR.bdet[q].hi > dm) dm = bR.bdet[q].hi;
                    if (dm < 0.0) { ++st.examined; ++st.closed_out; needR = false; }
                }
                if (!needL && !needR) { bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt_h); bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt_l); continue; }
                bL.bt_h = needL ? bt_pool_alloc(&pool, &pool_len, n3) : NULL;
                bL.bt_l = needL ? bt_pool_alloc(&pool, &pool_len, n3) : NULL;
                bR.bt_h = needR ? bt_pool_alloc(&pool, &pool_len, n3) : NULL;
                bR.bt_l = needR ? bt_pool_alloc(&pool, &pool_len, n3) : NULL;
                ++st.split_dd;
                split_3d_dd(deg, ax, cur.bt_h, cur.bt_l, bL.bt_h, bL.bt_l, bR.bt_h, bR.bt_l,
                            dd_sh, dd_sl, dd_tlh, dd_tll, dd_trh, dd_trl);
                bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt_h); bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt_l);
                if (dlen + 2u > dcap) { dcap *= 2u; dstk = (DdNode3*)xrealloc(dstk, dcap * sizeof(DdNode3)); }
                if (needR) dstk[dlen++] = bR;
                if (needL) dstk[dlen++] = bL;
                continue;
            }
            double* bt_c = cur.bt_h; /* TwoSum reads each limb before this store. */
            double conv_err = 0.0, c_tmax = -1e300, c_mag = 0.0;
            uint32_t c_amq = 0u;
            for (size_t q = 0; q < n3; ++q) {
                double mid, rem_lo;
                dd_two_sum(cur.bt_h[q], cur.bt_l[q], &mid, &rem_lo);
                bt_c[q] = mid;
                double ar = fabs(rem_lo);
                if (ar > conv_err) conv_err = ar;
                if (mid > c_tmax) { c_tmax = mid; c_amq = (uint32_t)q; }
                double am = fabs(mid);
                if (am > c_mag) c_mag = am;
            }
            bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt_l);
            double init_err = nup(cur.err + conv_err);
            if (init_err > st.max_err) st.max_err = init_err;
            if (ilen == icap) { icap *= 2u; istk = (BallNode3*)xrealloc(istk, icap * sizeof(BallNode3)); }
            BallNode3 node;
            for (int a = 0; a < 3; ++a) { node.s_lo[a] = cur.s_lo[a]; node.s_hi[a] = cur.s_hi[a]; }
            node.depth = cur.depth;
            node.am_hint = c_amq / (uint32_t)(d1 * d1);
            node.perm[0] = 0u; node.perm[1] = 1u; node.perm[2] = 2u;
            memcpy(node.bdet, cur.bdet, sizeof(node.bdet));
            node.bt = bt_c;
            node.err = init_err;
            node.t_max = c_tmax;
            node.max_mag = c_mag;
            istk[ilen++] = node;
            continue;
        }
        BallNode3 cur = istk[--ilen];
        ++st.examined;
        if (cur.depth > st.max_depth) st.max_depth = cur.depth;
        if (cur.err > st.max_err) st.max_err = cur.err;
        if (bv3_unsorted(cur.s_lo, cur.s_hi) ||
            bv3_mixed_only(color,cur.s_lo,cur.s_hi)) {
            ++st.closed_unsorted;
            bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt);
            continue;
        }
        double det_max = -1e300, det_min = 1e300;
        for (int q = 0; q < 27; ++q) {
            if (cur.bdet[q].hi > det_max) det_max = cur.bdet[q].hi;
            if (cur.bdet[q].lo < det_min) det_min = cur.bdet[q].lo;
        }
        if (det_max < 0.0) {
            ++st.closed_out;
            bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt);
            continue;
        }

        double t_max = cur.t_max, max_mag = cur.max_mag;
        const double* bt = cur.bt;
        if (!isfinite(max_mag) || max_mag >= 1e200 || !isfinite(cur.err)) {
            st.fail_reason = "3D_NONFINITE_TENSOR";
            st.fail_val = t_max;
            bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt);
            ok = false; break;
        }
        const double split_err = cur.err;
        if (floor_shift>0.0) cur.err=nup(split_err+floor_shift);
        if (nup(t_max + cur.err) < 0.0) {
            ++st.closed_neg;
            bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt);
            continue;
        }

        if (deg >= 2u && det_min < 0.0) {
            /* Single-pass center-out streaming S-procedure certificate:
             * Proves exists lam >= 0 s.t. bt_true[q] + lam * det_true[q] < 0 for all q in {0..d}^3
             * using exact outward-rounded lam_lo/lam_hi with ZERO bdet_d buffer writes and ZERO Pass-2!
             * Center-out ru order hits the Bernstein overshoot hump on the first 1-2 slices. */
            double bt_pad = nup(cur.err + nup(0x1p-50 * max_mag + 0x1p-998));
            double bd[27];
            double bd_err = 0.0, bd_mag = 0.0;
            for (int q = 0; q < 27; ++q) {
                double m = 0.5 * cur.bdet[q].lo + 0.5 * cur.bdet[q].hi;
                double rl = nup(m - cur.bdet[q].lo), rh = nup(cur.bdet[q].hi - m);
                double rad = (rl > rh) ? rl : rh;
                if (rad > bd_err) bd_err = rad;
                double am = fabs(m);
                if (am > bd_mag) bd_mag = am;
                bd[q] = m;
            }
            double err_d = bd_err, mag_d = bd_mag;
            for (int axis = 0; axis < 3; ++axis) {
                double step_e = nup(nup(3.0 * nup(elev_e * mag_d)) + nup(8.0 * 0x1p-52 * mag_d + 0x1p-1000));
                err_d = nup(err_d + step_e);
                mag_d = nup(mag_d + step_e);
            }
            double det_pad = nup(err_d + nup(0x1p-50 * mag_d + 0x1p-998));

            /* Align 3x3x3 bdet with cur.bt's memory-axis permutation cur.perm[3] (27 scalar copies) */
            double bdp[27];
            uint8_t p0 = cur.perm[0], p1 = cur.perm[1], p2 = cur.perm[2];
            for (int l0 = 0; l0 < 3; ++l0) for (int l1 = 0; l1 < 3; ++l1) for (int l2 = 0; l2 < 3; ++l2) {
                int lv[3] = {l0, l1, l2};
                bdp[(lv[p0] * 3 + lv[p1]) * 3 + lv[p2]] = bd[(l0 * 3 + l1) * 3 + l2];
            }

            /* Stage 1: Coarse ~7x7x7 probe on stack-resident 7-point slices (ZERO full d1b/d2b build
             * on the ~64% of boxes rejected immediately by the coarse probe!). */
            size_t cidx[8];
            size_t nc = 0u;
            size_t cstep = (d1 > 6u) ? (d1 / 6u) : 1u;
            for (size_t r = 0u; ; ) {
                cidx[nc++] = r;
                if (r == deg || nc == 8u) break;
                r = (r + cstep < deg) ? (r + cstep) : deg;
            }
            double c1b[9 * 8], c2b[3 * 8 * 8];
            for (size_t i = 0; i < 3; ++i) for (size_t j = 0; j < 3; ++j) {
                const double* b3 = &bdp[(i * 3u + j) * 3u];
                double* dst = &c1b[(i * 3u + j) * 8u];
                for (size_t ic = 0; ic < nc; ++ic) {
                    const double* er = &elev_m[cidx[ic] * 3u];
                    dst[ic] = b3[0] * er[0] + b3[1] * er[1] + b3[2] * er[2];
                }
            }
            for (size_t i = 0; i < 3; ++i) for (size_t iv = 0; iv < nc; ++iv) {
                const double* er = &elev_m[cidx[iv] * 3u];
                const double* s0r = &c1b[(i * 3u + 0u) * 8u];
                const double* s1r = &c1b[(i * 3u + 1u) * 8u];
                const double* s2r = &c1b[(i * 3u + 2u) * 8u];
                double* dst = &c2b[(i * 8u + iv) * 8u];
                double e0 = er[0], e1 = er[1], e2 = er[2];
                for (size_t it = 0; it < nc; ++it)
                    dst[it] = s0r[it] * e0 + s1r[it] * e1 + s2r[it] * e2;
            }
            bool mult_cert = false;
            bool feas = isfinite(bt_pad) && isfinite(det_pad);
            double lam_lo = 0.0, lam_hi = 1e100;
            for (size_t iu = 0; iu < nc && feas; ++iu) {
                size_t ru = cidx[iu];
                const double* er = &elev_m[ru * 3u];
                double e0 = er[0], e1 = er[1], e2 = er[2];
                for (size_t iv = 0; iv < nc && feas; ++iv) {
                    size_t rv = cidx[iv];
                    const double* s0r = &c2b[(0u * 8u + iv) * 8u];
                    const double* s1r = &c2b[(1u * 8u + iv) * 8u];
                    const double* s2r = &c2b[(2u * 8u + iv) * 8u];
                    const double* btr = &bt[(ru * d1 + rv) * d1];
                    for (size_t it = 0; it < nc; ++it) {
                        double sv = s0r[it] * e0 + s1r[it] * e1 + s2r[it] * e2;
                        double bt_hi = btr[cidx[it]] + bt_pad;
                        double s_hi = sv + det_pad;
                        if (bt_hi >= 0.0) {
                            if (s_hi >= 0.0) { feas = false; break; }
                            double neg_s = -s_hi;
                            if (bt_hi >= (lam_lo * neg_s) * (1.0 - 0x1p-48)) {
                                double need = bt_hi / neg_s;
                                if (need > lam_lo) {
                                    lam_lo = need;
                                    if (!(lam_lo < lam_hi)) { feas = false; break; }
                                }
                            }
                        } else if (s_hi > 0.0) {
                            double neg_b = -bt_hi;
                            if (neg_b <= (lam_hi * s_hi) * (1.0 + 0x1p-48)) {
                                double allow = neg_b / s_hi;
                                if (allow < lam_hi) {
                                    lam_hi = allow;
                                    if (!(lam_lo < lam_hi)) { feas = false; break; }
                                }
                            }
                        }
                    }
                }
            }
            if (feas && isfinite(lam_lo)) {
                /* Only build full d1b/d2b for boxes that survive the 7x7x7 coarse probe! */
                for (size_t i = 0; i < 3; ++i) for (size_t j = 0; j < 3; ++j) {
                    const double* b3 = &bdp[(i * 3u + j) * 3u];
                    double* dst = &d1b[(i * 3u + j) * d1];
                    for (size_t rt = 0; rt < d1; ++rt) {
                        const double* er = &elev_m[rt * 3u];
                        dst[rt] = b3[0] * er[0] + b3[1] * er[1] + b3[2] * er[2];
                    }
                }
                for (size_t i = 0; i < 3; ++i) for (size_t rv = 0; rv < d1; ++rv) {
                    const double* er = &elev_m[rv * 3u];
                    const double* s0r = &d1b[(i * 3u + 0u) * d1];
                    const double* s1r = &d1b[(i * 3u + 1u) * d1];
                    const double* s2r = &d1b[(i * 3u + 2u) * d1];
                    double* dst = &d2b[(i * d1 + rv) * d1];
                    double e0 = er[0], e1 = er[1], e2 = er[2];
                    for (size_t rt = 0; rt < d1; ++rt)
                        dst[rt] = s0r[rt] * e0 + s1r[rt] * e1 + s2r[rt] * e2;
                }
                double cand_lo = nup(nup(lam_lo * (1.0 + 0x1p-48)) + 0x1p-998);
                double cand_hi = (lam_hi < 1e99) ? ndown(lam_hi * (1.0 - 0x1p-48)) : lam_hi;
                if (cand_lo < cand_hi) {
                    double lam = (cand_hi < 1e99) ? (0.5 * (cand_lo + cand_hi)) : (cand_lo * 1.5 + 1e-12);
                    if (lam >= 0.0 && isfinite(lam)) {
                        double comb_guard = nup(nup(8.0 * 0x1p-52 * nup(nup(max_mag + bt_pad) + nup(lam * nup(mag_d + det_pad)))) + 0x1p-990);
                        double neg_guard = -comb_guard;
                        bool fast_ok = isfinite(comb_guard);
                        size_t mid_u = d1 / 2u;
                        for (size_t step = 0; step < d1 && fast_ok; ++step) {
                            size_t ru = (step & 1u) ? (mid_u - (step + 1u) / 2u) : (mid_u + step / 2u);
                            const double* er = &elev_m[ru * 3u];
                            double e0 = er[0], e1 = er[1], e2 = er[2];
                            double le0 = lam * e0, le1 = lam * e1, le2 = lam * e2;
                            double cpad = bt_pad + lam * det_pad;
                            double slice_mx = -1e300;
                            for (size_t rv = 0; rv < d1; ++rv) {
                                const double* s0r = &d2b[(0u * d1 + rv) * d1];
                                const double* s1r = &d2b[(1u * d1 + rv) * d1];
                                const double* s2r = &d2b[(2u * d1 + rv) * d1];
                                const double* btr = &bt[(ru * d1 + rv) * d1];
                                double rmx = slice_mx;
                                for (size_t rt = 0; rt < d1; ++rt) {
                                    double v = btr[rt] + cpad + (s0r[rt] * le0 + s1r[rt] * le1 + s2r[rt] * le2);
                                    if (v > rmx) rmx = v;
                                }
                                slice_mx = rmx;
                            }
                            if (!(slice_mx < neg_guard)) fast_ok = false;
                        }
                        if (fast_ok) mult_cert = true;
                    }
                }
                if (!mult_cert) {
                    /* Exact Wave-5 streaming fallback (only when coarse lam missed a tight feasible window) */
                    size_t mid_u = d1 / 2u;
                    for (size_t step = 0; step < d1 && feas; ++step) {
                        size_t ru = (step & 1u) ? (mid_u - (step + 1u) / 2u) : (mid_u + step / 2u);
                        const double* er = &elev_m[ru * 3u];
                        double e0 = er[0], e1 = er[1], e2 = er[2];
                        for (size_t rv = 0; rv < d1 && feas; ++rv) {
                            const double* s0r = &d2b[(0u * d1 + rv) * d1];
                            const double* s1r = &d2b[(1u * d1 + rv) * d1];
                            const double* s2r = &d2b[(2u * d1 + rv) * d1];
                            const double* btr = &bt[(ru * d1 + rv) * d1];
                            for (size_t rt = 0; rt < d1; ++rt) {
                                double sv = s0r[rt] * e0 + s1r[rt] * e1 + s2r[rt] * e2;
                                double bt_hi = btr[rt] + bt_pad;
                                double s_hi = sv + det_pad;
                                if (bt_hi >= 0.0) {
                                    if (s_hi >= 0.0) { feas = false; break; }
                                    double neg_s = -s_hi;
                                    if (bt_hi >= (lam_lo * neg_s) * (1.0 - 0x1p-48)) {
                                        double need = bt_hi / neg_s;
                                        if (need > lam_lo) {
                                            lam_lo = need;
                                            if (!(lam_lo < lam_hi)) { feas = false; break; }
                                        }
                                    }
                                } else if (s_hi > 0.0) {
                                    double neg_b = -bt_hi;
                                    if (neg_b <= (lam_hi * s_hi) * (1.0 + 0x1p-48)) {
                                        double allow = neg_b / s_hi;
                                        if (allow < lam_hi) {
                                            lam_hi = allow;
                                            if (!(lam_lo < lam_hi)) { feas = false; break; }
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if (feas && isfinite(lam_lo)) {
                        double llo = nup(nup(lam_lo * (1.0 + 0x1p-50)) + 0x1p-1000);
                        double lhi = (lam_hi < 1e99) ? ndown(lam_hi * (1.0 - 0x1p-50)) : lam_hi;
                        if (llo < lhi) {
                            double lam = (lhi < 1e99) ? (0.5 * (llo + lhi)) : (llo * 1.5 + 1e-12);
                            if (lam > llo && lam < lhi && lam >= 0.0 && isfinite(lam)) mult_cert = true;
                        }
                    }
                }
            }
            if (mult_cert) {
                ++st.closed_mult;
                bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt);
                continue;
            }
        }

        double pt[3] = {
            -1.0 + (s0 + 1.0) * 0.5 * (cur.s_lo[0] + cur.s_hi[0]),
            -1.0 + (s0 + 1.0) * 0.5 * (cur.s_lo[1] + cur.s_hi[1]),
            -1.0 + (s0 + 1.0) * 0.5 * (cur.s_lo[2] + cur.s_hi[2])
        };
        if (!color && ((cur.depth & 7u) == 0u || cur.depth >= 48u ||
                       (search && cur.depth>=21u && (cur.depth%3u)==0u))) {
            Iv64 det_mid = eval_mid_3d_iv(2u, cur.bdet, dm2b, dm1b, iscr);
            if (det_mid.lo >= 0.0) {
                double mid_val = eval_mid_3d_binom(d1, cur.bt, mid_w, mid2, mid1);
                double mid_err = nup(split_err + nup(nup(6.0 * (double)d1 * nup(0x1p-52 * max_mag)) +
                                                   nup(3.0 * (double)d1 * 0x1p-1000)));
                double mid_lo = ndown(mid_val - mid_err);
                if (search && floor_shift>0.0 && mid_val > -floor_shift) {
                    const double target=floor(-mid_val*0x1p60)-(double)search->refine;
                    search->base=target>0.0?(uint64_t)target:0u;
                    floor_shift=(double)search->base*0x1p-60;
                    ++decreases;
                    memcpy(limiting,pt,sizeof(pt));
                    cur.err=split_err;
                    istk[ilen++]=cur;
                    continue;
                }
                if (mid_lo > 0.0) {
                    st.fail_reason = "GENUINE_3D_POSITIVE_WITNESS_IN_D";
                    st.fail_val = mid_lo;
                    memcpy(st.fail_pt, pt, sizeof(pt));
                    bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt);
                    ok = false; break;
                }
            }
        }
        if (cur.depth >= 90u || st.examined >= 2000000ull) {
            const double upper=nup(t_max+split_err);
            if (search && floor_shift>0.0 && upper<0.0) {
                const double target=floor(-upper*0x1p60)-(double)search->refine;
                if (target<(double)search->base) {
                    search->base=target>0.0?(uint64_t)target:0u;
                    floor_shift=(double)search->base*0x1p-60;
                    ++decreases;
                    memcpy(limiting,pt,sizeof(pt));
                    cur.err=split_err;
                    istk[ilen++]=cur;
                    continue;
                }
            }
            st.fail_reason = (cur.depth >= 90u) ? "3D_MAX_DEPTH_EXCEEDED" : "3D_MAX_BOXES_EXCEEDED";
            st.fail_val = nup(t_max + cur.err);
            memcpy(st.fail_pt, pt, sizeof(pt));
            bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt);
            ok = false; break;
        }

        /* Locate exact argmax in O(d1^2) using the zero-cost slice/chunk hint from split_3d_ball
         * (shared between the SOS quadratic Bernstein barrier and H6 axis selection!). */
        size_t st0_sz = d1 * d1;
        size_t am0 = deg / 2u, am1 = deg / 2u, am2 = deg / 2u;
        {
            uint32_t hint = cur.am_hint;
            if ((hint & 0x80000000u) == 0u) {
                am0 = (size_t)hint;
                const double* sl = &bt[am0 * st0_sz];
                for (size_t q = 0u; q < st0_sz; ++q) {
                    if (sl[q] == t_max) { am1 = q / d1; am2 = q - am1 * d1; break; }
                }
            } else {
                size_t off = (size_t)(hint & 0x7FFFFFFFu);
                size_t len = (off + 48u <= st0_sz) ? 48u : (st0_sz - off);
                int found = 0;
                for (size_t i = 0u; i < d1 && !found; ++i) {
                    const double* row = &bt[i * st0_sz + off];
                    for (size_t k = 0u; k < len; ++k) {
                        if (row[k] == t_max) {
                            am0 = i;
                            size_t jk = off + k;
                            am1 = jk / d1; am2 = jk - am1 * d1;
                            found = 1; break;
                        }
                    }
                }
            }
        }

        /* Exact Zero-Trust Sum-of-Squares Quadratic Bernstein Barrier:
         * For ANY finite doubles (e_m, d_m) and lam >= 0, P(u,v,t) = lam * sum_m w_m * (e_m . x - d_m)^2 >= 0
         * everywhere on R^3, with exact degree-d Bernstein representation via x_r = r/d and x_r^2 - w_r = r(r-1)/(d(d-1)).
         * If max_{i,j,k}(B[i,j,k] + P[i,j,k]) + err_tot <= 0, then T(u,v,t) <= T + P <= 0 rigorously on the entire box! */
        if (t_max > 0.0 && cur.depth >= 2u && deg >= 2u && d1 <= 64u) {
            double bt_pad = nup(cur.err + 0x1p-998);
            int c_ok = 1;
            for (int ca = 0; ca < 2 && c_ok; ++ca)
                for (int cb = 0; cb < 2 && c_ok; ++cb)
                    for (int cc = 0; cc < 2; ++cc) {
                        if (bt[((ca ? deg : 0u) * d1 + (cb ? deg : 0u)) * d1 + (cc ? deg : 0u)] + bt_pad >= 0.0) {
                            c_ok = 0; break;
                        }
                    }
            if (c_ok) {
                size_t ci0 = (am0 == 0u) ? 1u : ((am0 == deg) ? (deg - 1u) : am0);
                size_t ci1 = (am1 == 0u) ? 1u : ((am1 == deg) ? (deg - 1u) : am1);
                size_t ci2 = (am2 == 0u) ? 1u : ((am2 == deg) ? (deg - 1u) : am2);
                double dd = (double)deg, ddm1 = (double)(deg - 1u);
                double bc = bt[(ci0 * d1 + ci1) * d1 + ci2];
                double bp0 = bt[((ci0 + 1u) * d1 + ci1) * d1 + ci2], bm0 = bt[((ci0 - 1u) * d1 + ci1) * d1 + ci2];
                double bp1 = bt[(ci0 * d1 + ci1 + 1u) * d1 + ci2],   bm1 = bt[(ci0 * d1 + ci1 - 1u) * d1 + ci2];
                double bp2 = bt[(ci0 * d1 + ci1) * d1 + ci2 + 1u],   bm2 = bt[(ci0 * d1 + ci1) * d1 + ci2 - 1u];
                double g[3] = { 0.5 * dd * (bp0 - bm0), 0.5 * dd * (bp1 - bm1), 0.5 * dd * (bp2 - bm2) };
                double A[3][3];
                A[0][0] = -0.5 * dd * ddm1 * (bp0 - 2.0 * bc + bm0);
                A[1][1] = -0.5 * dd * ddm1 * (bp1 - 2.0 * bc + bm1);
                A[2][2] = -0.5 * dd * ddm1 * (bp2 - 2.0 * bc + bm2);
                double h01 = -0.125 * dd * dd * (bt[((ci0 + 1u) * d1 + ci1 + 1u) * d1 + ci2] - bt[((ci0 + 1u) * d1 + ci1 - 1u) * d1 + ci2]
                                               - bt[((ci0 - 1u) * d1 + ci1 + 1u) * d1 + ci2] + bt[((ci0 - 1u) * d1 + ci1 - 1u) * d1 + ci2]);
                double h02 = -0.125 * dd * dd * (bt[((ci0 + 1u) * d1 + ci1) * d1 + ci2 + 1u] - bt[((ci0 + 1u) * d1 + ci1) * d1 + ci2 - 1u]
                                               - bt[((ci0 - 1u) * d1 + ci1) * d1 + ci2 + 1u] + bt[((ci0 - 1u) * d1 + ci1) * d1 + ci2 - 1u]);
                double h12 = -0.125 * dd * dd * (bt[(ci0 * d1 + ci1 + 1u) * d1 + ci2 + 1u] - bt[(ci0 * d1 + ci1 + 1u) * d1 + ci2 - 1u]
                                               - bt[(ci0 * d1 + ci1 - 1u) * d1 + ci2 + 1u] + bt[(ci0 * d1 + ci1 - 1u) * d1 + ci2 - 1u]);
                A[0][1] = A[1][0] = h01; A[0][2] = A[2][0] = h02; A[1][2] = A[2][1] = h12;
                double V[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
                for (int sw = 0; sw < 6; ++sw) {
                    for (int p = 0; p < 3; ++p) for (int q = p + 1; q < 3; ++q) {
                        double apq = A[p][q];
                        if (fabs(apq) <= 1e-24 * (fabs(A[p][p]) + fabs(A[q][q]) + 1e-300)) continue;
                        double tau = (A[q][q] - A[p][p]) / (2.0 * apq);
                        double t = (tau >= 0.0) ? (1.0 / (tau + sqrt(1.0 + tau * tau)))
                                                : (-1.0 / (-tau + sqrt(1.0 + tau * tau)));
                        double cs = 1.0 / sqrt(1.0 + t * t), sn = t * cs;
                        A[p][p] -= t * apq; A[q][q] += t * apq; A[p][q] = A[q][p] = 0.0;
                        int r = 3 - p - q;
                        double arp = A[r][p], arq = A[r][q];
                        A[r][p] = A[p][r] = cs * arp - sn * arq;
                        A[r][q] = A[q][r] = sn * arp + cs * arq;
                        for (int k = 0; k < 3; ++k) {
                            double vp = V[k][p], vq = V[k][q];
                            V[k][p] = cs * vp - sn * vq; V[k][q] = sn * vp + cs * vq;
                        }
                    }
                }
                double mu[3] = { A[0][0], A[1][1], A[2][2] };
                int best_m = 0;
                if (mu[1] > mu[best_m]) best_m = 1;
                if (mu[2] > mu[best_m]) best_m = 2;
                double mmax = mu[best_m];
                int closed_q = 0;
                const size_t cidx[5] = { 0u, deg / 4u, deg / 2u, (3u * deg) / 4u, deg };
                for (int mode = 0; mode < 2 && mmax > 0.0 && isfinite(mmax) && !closed_q; ++mode) {
                    double xc0 = sos_x[ci0], xc1 = sos_x[ci1], xc2 = sos_x[ci2];
                    double Q00 = 0.0, Q11 = 0.0, Q22 = 0.0, Q01 = 0.0, Q02 = 0.0, Q12 = 0.0;
                    double L0 = 0.0, L1 = 0.0, L2 = 0.0, C0 = 0.0, msum2 = 0.0;
                    for (int m = 0; m < 3; ++m) {
                        if (mode == 1 && m != best_m) continue;
                        if (mu[m] <= 1e-6 * mmax) continue;
                        double wm = mu[m] / mmax;
                        double e0 = V[0][m], e1 = V[1][m], e2 = V[2][m];
                        double eg = e0 * g[0] + e1 * g[1] + e2 * g[2];
                        double sm = eg / (2.0 * mu[m]);
                        if (sm > 1.5) sm = 1.5;
                        if (sm < -1.5) sm = -1.5;
                        double dm = e0 * xc0 + e1 * xc1 + e2 * xc2 + sm;
                        if (!isfinite(wm) || !isfinite(e0) || !isfinite(e1) || !isfinite(e2) || !isfinite(dm)) continue;
                        Q00 += wm * e0 * e0; Q11 += wm * e1 * e1; Q22 += wm * e2 * e2;
                        Q01 += wm * e0 * e1; Q02 += wm * e0 * e2; Q12 += wm * e1 * e2;
                        L0  -= 2.0 * wm * dm * e0; L1 -= 2.0 * wm * dm * e1; L2 -= 2.0 * wm * dm * e2;
                        C0  += wm * dm * dm;
                        double mm = fabs(e0) + fabs(e1) + fabs(e2) + fabs(dm);
                        msum2 += wm * mm * mm;
                    }
                    double q0a[64], q1a[64], q2a[64];
                    for (size_t r = 0u; r < d1; ++r) {
                        double xr = sos_x[r], x2mw = sos_x2mw[r];
                        q0a[r] = Q00 * x2mw + L0 * xr + C0;
                        q1a[r] = Q11 * x2mw + L1 * xr;
                        q2a[r] = Q22 * x2mw + L2 * xr;
                    }
                    double lam_lo = 0.0, lam_hi = 1e100;
                    double pam = q0a[am0] + q1a[am1] + q2a[am2]
                               + 2.0 * (Q01 * sos_x[am0] * sos_x[am1] + (Q02 * sos_x[am0] + Q12 * sos_x[am1]) * sos_x[am2]);
                    int qfeas = (pam < 0.0);
                    if (qfeas) lam_lo = (t_max + bt_pad) / (-pam);
                    for (int ia = 0; ia < 5 && qfeas; ++ia) {
                        size_t ii = cidx[ia];
                        double xi = sos_x[ii], a0 = q0a[ii];
                        for (int ib = 0; ib < 5 && qfeas; ++ib) {
                            size_t jj = cidx[ib];
                            double xj = sos_x[jj];
                            double a01 = a0 + q1a[jj] + 2.0 * Q01 * xi * xj;
                            double lin = 2.0 * (Q02 * xi + Q12 * xj);
                            const double* row = &bt[(ii * d1 + jj) * d1];
                            for (int ic = 0; ic < 5; ++ic) {
                                size_t kk = cidx[ic];
                                double bv = row[kk] + bt_pad;
                                double pv = a01 + q2a[kk] + lin * sos_x[kk];
                                if (bv >= 0.0) {
                                    if (pv >= 0.0) { qfeas = 0; break; }
                                    double nd = bv / (-pv);
                                    if (nd > lam_lo) lam_lo = nd;
                                } else if (pv > 0.0) {
                                    double al = (-bv) / pv;
                                    if (al < lam_hi) lam_hi = al;
                                }
                                if (!(lam_lo < lam_hi)) { qfeas = 0; break; }
                            }
                        }
                    }
                    if (qfeas && lam_lo < lam_hi) {
                        double cands[2];
                        int ncands = 1;
                        cands[0] = (mmax > lam_lo && mmax < lam_hi) ? mmax
                                 : ((lam_hi < 1e99) ? (0.5 * (lam_lo + lam_hi)) : (lam_lo * 1.25));
                        if (lam_hi < 1e99 && cands[0] == mmax) {
                            cands[1] = 0.5 * (lam_lo + lam_hi);
                            ncands = 2;
                        }
                        for (int ci = 0; ci < ncands && !closed_q; ++ci) {
                            double lam = cands[ci];
                            if (!(lam >= 0.0) || !isfinite(lam)) continue;
                            double qerr = nup(cur.err + nup(256.0 * 0x1p-52 * nup(max_mag + nup(lam * msum2)) + 0x1p-990));
                            if (!isfinite(qerr)) continue;
                            double neg_qerr = -qerr;
                            double lq2[64];
                            for (size_t r = 0u; r < d1; ++r) lq2[r] = lam * q2a[r];
                            double l2Q01 = 2.0 * lam * Q01, l2Q02 = 2.0 * lam * Q02, l2Q12 = 2.0 * lam * Q12;
                            /* Build exact permutation of all d1 slices starting with am0, 0, deg for instant early-exit */
                            size_t ord[64];
                            size_t nord = 0u;
                            ord[nord++] = am0;
                            if (am0 != 0u) ord[nord++] = 0u;
                            if (am0 != deg) ord[nord++] = deg;
                            for (size_t ii = 1u; ii < deg; ++ii) if (ii != am0) ord[nord++] = ii;
                            int ok_scan = 1;
                            for (size_t s = 0u; s < nord && ok_scan; ++s) {
                                size_t ii = ord[s];
                                double xi = sos_x[ii], a0 = lam * q0a[ii];
                                double smx = -1e300;
                                for (size_t jj = 0u; jj < d1; ++jj) {
                                    double xj = sos_x[jj];
                                    double a01 = a0 + lam * q1a[jj] + l2Q01 * xi * xj;
                                    double lin = l2Q02 * xi + l2Q12 * xj;
                                    const double* row = &bt[(ii * d1 + jj) * d1];
                                    double rmx = smx;
                                    for (size_t kk = 0u; kk < d1; ++kk) {
                                        double v = row[kk] + a01 + lq2[kk] + lin * sos_x[kk];
                                        if (v > rmx) rmx = v;
                                    }
                                    smx = rmx;
                                }
                                if (!(smx <= neg_qerr)) ok_scan = 0;
                            }
                            if (ok_scan) closed_q = 1;
                        }
                    }
                }
                if (closed_q) {
                    ++st.closed_neg;
                    bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt);
                    continue;
                }
            }
        }

        /* Argmax-fiber exact L1 2nd-difference curvature + slope axis selector (H6) in memory coords,
         * with depth >= 60 widest-side fail-safe for guaranteed termination on any input. */
        int ax = 1, pos = 1;
        if (cur.depth >= 60u) {
            ax = 2; double mw = cur.s_hi[2] - cur.s_lo[2];
            if (cur.s_hi[0] - cur.s_lo[0] > mw) { mw = cur.s_hi[0] - cur.s_lo[0]; ax = 0; }
            if (cur.s_hi[1] - cur.s_lo[1] > mw) ax = 1;
            pos = ((int)cur.perm[0] == ax) ? 0 : (((int)cur.perm[1] == ax) ? 1 : 2);
        } else {
            double c0 = 0.0, c1 = 0.0, c2 = 0.0;
            const double* f2 = &bt[(am0 * d1 + am1) * d1];
            for (size_t k = 1u; k < deg; ++k) {
                c0 += fabs(bt[((k - 1u) * d1 + am1) * d1 + am2] - 2.0 * bt[(k * d1 + am1) * d1 + am2] + bt[((k + 1u) * d1 + am1) * d1 + am2]);
                c1 += fabs(bt[(am0 * d1 + (k - 1u)) * d1 + am2] - 2.0 * bt[(am0 * d1 + k) * d1 + am2] + bt[(am0 * d1 + (k + 1u)) * d1 + am2]);
                c2 += fabs(f2[k - 1u] - 2.0 * f2[k] + f2[k + 1u]);
            }
            double wcurv = 3.0 * (double)deg;
            double sc0 = fabs(bt[(deg * d1 + am1) * d1 + am2] - bt[(0u * d1 + am1) * d1 + am2]) + wcurv * c0;
            double sc1 = fabs(bt[(am0 * d1 + deg) * d1 + am2] - bt[(am0 * d1 + 0u) * d1 + am2]) + wcurv * c1;
            double sc2 = fabs(f2[deg] - f2[0u]) + wcurv * c2;
            pos = 1; double best = sc1;
            if (sc0 > best) { best = sc0; pos = 0; }
            if (sc2 > best) { best = sc2; pos = 2; }
            ax = (int)cur.perm[pos];
        }
        double smid = 0.5 * (cur.s_lo[ax] + cur.s_hi[ax]);
        cur.err=split_err;
        double child_err = nup(cur.err + nup(nup((double)deg * nup(0x1p-53 * max_mag)) +
                                             nup((double)deg * 0x1p-1000)));
        BallNode3 bL = cur, bR = cur;
        bL.s_hi[ax] = smid; bL.depth = cur.depth + 1u; bL.err = child_err;
        bR.s_lo[ax] = smid; bR.depth = cur.depth + 1u; bR.err = child_err;
        if (pos == 2) {
            uint8_t tmp = bL.perm[1]; bL.perm[1] = bL.perm[2]; bL.perm[2] = tmp;
            bR.perm[1] = bL.perm[1]; bR.perm[2] = bL.perm[2];
        }
        split_3d_iv(2u, ax, cur.bdet, bL.bdet, bR.bdet, iscr);

        /* Pre-cull unsorted or det<0 children BEFORE splitting their 3D Bernstein tensors! */
        bool needL = true, needR = true;
        if (bv3_unsorted(bL.s_lo, bL.s_hi)) {
            ++st.examined; ++st.closed_unsorted;
            if (bL.depth > st.max_depth) st.max_depth = bL.depth;
            needL = false;
        } else {
            double dm = -1e300;
            for (int q = 0; q < 27; ++q) if (bL.bdet[q].hi > dm) dm = bL.bdet[q].hi;
            if (dm < 0.0) {
                ++st.examined; ++st.closed_out;
                if (bL.depth > st.max_depth) st.max_depth = bL.depth;
                needL = false;
            }
        }
        if (bv3_unsorted(bR.s_lo, bR.s_hi)) {
            ++st.examined; ++st.closed_unsorted;
            if (bR.depth > st.max_depth) st.max_depth = bR.depth;
            needR = false;
        } else {
            double dm = -1e300;
            for (int q = 0; q < 27; ++q) if (bR.bdet[q].hi > dm) dm = bR.bdet[q].hi;
            if (dm < 0.0) {
                ++st.examined; ++st.closed_out;
                if (bR.depth > st.max_depth) st.max_depth = bR.depth;
                needR = false;
            }
        }
        if (!needL && !needR) {
            bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt);
            continue;
        }
        bL.bt = needL ? bt_pool_alloc(&pool, &pool_len, n3) : NULL;
        bR.bt = needR ? bt_pool_alloc(&pool, &pool_len, n3) : NULL;
        double l_max = -1e300, l_mag = 0.0, r_max = -1e300, r_mag = 0.0;
        uint32_t l_hint = 0u, r_hint = 0u;
        ++st.split_ball;
        split_3d_ball(deg, pos, cur.bt, bL.bt, bR.bt, slab, slab_t,
                      &l_max, &l_mag, &l_hint, &r_max, &r_mag, &r_hint);
        bt_pool_free(&pool, &pool_len, &pool_cap, cur.bt);

        if (needR) {
            if (isfinite(r_mag) && r_mag < 1e200 && isfinite(child_err) && nup(r_max + child_err) < -floor_shift) {
                ++st.examined; ++st.closed_neg;
                if (bR.depth > st.max_depth) st.max_depth = bR.depth;
                if (child_err > st.max_err) st.max_err = child_err;
                bt_pool_free(&pool, &pool_len, &pool_cap, bR.bt);
            } else {
                bR.t_max = r_max; bR.max_mag = r_mag; bR.am_hint = r_hint;
                if (ilen + 2u > icap) { icap *= 2u; istk = (BallNode3*)xrealloc(istk, icap * sizeof(BallNode3)); }
                istk[ilen++] = bR;
            }
        }
        if (needL) {
            if (isfinite(l_mag) && l_mag < 1e200 && isfinite(child_err) && nup(l_max + child_err) < -floor_shift) {
                ++st.examined; ++st.closed_neg;
                if (bL.depth > st.max_depth) st.max_depth = bL.depth;
                if (child_err > st.max_err) st.max_err = child_err;
                bt_pool_free(&pool, &pool_len, &pool_cap, bL.bt);
            } else {
                bL.t_max = l_max; bL.max_mag = l_mag; bL.am_hint = l_hint;
                if (ilen + 2u > icap) { icap *= 2u; istk = (BallNode3*)xrealloc(istk, icap * sizeof(BallNode3)); }
                istk[ilen++] = bL;
            }
        }
    }
    while (flen) fx_arr_free(fstk[--flen].bt, n3);
    free(fstk); free(fscr);
    while (dlen) {
        --dlen;
        free(dstk[dlen].bt_h);
        free(dstk[dlen].bt_l);
    }
    free(dstk); free(dd_sh); free(dd_sl); free(dd_tlh); free(dd_tll); free(dd_trh); free(dd_trl);
    for (size_t i = 0; i < ilen; ++i) free(istk[i].bt);
    for (size_t i = 0; i < pool_len; ++i) free(pool[i]);
    free(pool); free(istk); free(elev_m); free(mid_w); free(iscr);
    free(d1b); free(d2b);
    free(slab); free(slab_t);
    free(mid2); free(mid1);
    if (ok && search)
        printf("  adaptive_floor=%llu decreases=%zu near=(%.12f,%.12f,%.12f)\n",
               (unsigned long long)search->base,decreases,limiting[0],limiting[1],limiting[2]);
    st.certified = ok;
    return st;
}

/* =============================================================================
 * 7. Independent 1D Proof: 256-Bit FixIv Monomial -> 1D Bernstein -> de Casteljau
 * ============================================================================= */
static FixIv* build_1d_root_bernstein(const ParsedCert* c, const FixIv* precomp_poly1d_G) {
    size_t d = c->deg, n = c->dim, deg1d = 2u * d, d1 = deg1d + 1u;
    FixIv* poly = (FixIv*)xmalloc(d1 * sizeof(FixIv));
    if (precomp_poly1d_G) {
        memcpy(poly, precomp_poly1d_G, d1 * sizeof(FixIv));
    } else {
        for (size_t r = 0; r < d1; ++r) poly[r] = fx_zero();
    }

    FixIv one = fx_from_i64(1), b01 = fx_from_dyadic(&c->b01), b01_2 = fx_scale_i64(&b01, 2), b11 = fx_from_dyadic(&c->b11);
    FixIv p0a = fx_add(&one, &b01_2), p0b = fx_add(&p0a, &b11);
    poly[0] = fx_add(&poly[0], &p0b);
    fx_free(&one); fx_free(&b01); fx_free(&b01_2); fx_free(&b11); fx_free(&p0a);

    FixIv lam_p = fx_from_rat((int64_t)n - 2, 2u);
    size_t alen = c->a_len, as = alen + 1u;
    FixIv* cp = (FixIv*)xmalloc(as * as * sizeof(FixIv));
    for (size_t q = 0; q < as * as; ++q) cp[q] = fx_zero();
    fx_free(&cp[0]); cp[0] = fx_from_i64(1);
    if (alen >= 1u) { fx_free(&cp[as + 1u]); cp[as + 1u] = fx_scale_i64(&lam_p, 2); }
    for (size_t k = 1; k < alen; ++k) {
        FixIv fk = fx_from_i64((int64_t)k), fkm = fx_from_i64((int64_t)k - 1);
        FixIv t1 = fx_add(&fk, &lam_p), t1s = fx_scale_i64(&t1, 2);
        FixIv c1 = fx_div_u64(&t1s, (uint64_t)(k + 1u));
        FixIv lp2 = fx_scale_i64(&lam_p, 2), t2 = fx_add(&fkm, &lp2);
        FixIv c2 = fx_div_u64(&t2, (uint64_t)(k + 1u));
        fx_free(&fk); fx_free(&fkm); fx_free(&t1); fx_free(&t1s); fx_free(&lp2); fx_free(&t2);
        for (size_t p = (k & 1u); p <= k; p += 2u) {
            FixIv tm = fx_mul(&c1, &cp[k * as + p]);
            cp[(k + 1u) * as + p + 1u] = fx_add(&cp[(k + 1u) * as + p + 1u], &tm);
        }
        for (size_t p = ((k - 1u) & 1u); p < k; p += 2u) {
            FixIv tm = fx_mul(&c2, &cp[(k - 1u) * as + p]);
            cp[(k + 1u) * as + p] = fx_sub(&cp[(k + 1u) * as + p], &tm);
        }
        fx_free(&c1); fx_free(&c2);
    }
    bv3_add_zonal(poly, cp, as, n, alen, c->a, NULL);
    free(cp);
    fx_free(&lam_p);

    FixIv s0_fx = fx_from_dyadic(&c->s0_dy);
    FixIv* M = build_power_to_bern_1d(deg1d, &s0_fx);
    fx_free(&s0_fx);

    FixIv* broot = (FixIv*)xmalloc(d1 * sizeof(FixIv));
    for (size_t r = 0; r < d1; ++r) {
        FixIv s = fx_zero();
        for (size_t p = 0; p < d1; ++p) {
            if (fx_is_zero(&poly[p])) continue;
            FixIv tm = fx_mul(&M[r * d1 + p], &poly[p]);
            s = fx_add(&s, &tm);
        }
        broot[r] = s;
    }
    fx_arr_free(poly, d1);
    fx_arr_free(M, d1 * d1);
    return broot;
}

typedef struct { uint32_t depth; FixIv* b; } Seg1DFix;
typedef struct { double width; double ub; Iv64* b; } Seg1DIv;

static bool certify_1d_bernstein_max(size_t deg1d, FixIv* broot, double* out_max_ub, uint64_t* out_segs) {
    size_t d1 = deg1d + 1u;
    size_t fcap = 64, flen = 0;
    Seg1DFix* fstk = (Seg1DFix*)xmalloc(fcap * sizeof(Seg1DFix));
    fstk[flen++] = (Seg1DFix){0u, broot};
    size_t scap = 256, slen = 0;
    Seg1DIv* segs = (Seg1DIv*)xmalloc(scap * sizeof(Seg1DIv));
    FixIv* fscr = (FixIv*)xmalloc((d1 + 2u) * sizeof(FixIv));
    Iv64* iscr = (Iv64*)xmalloc((d1 + 2u) * sizeof(Iv64));
    double best_lb = -1e300;
    uint64_t exam = 0;

    while (flen > 0) {
        Seg1DFix cur = fstk[--flen];
        double max_mag = 0.0, ub = -1e300;
        Iv64* biv = (Iv64*)xmalloc(d1 * sizeof(Iv64));
        for (size_t r = 0; r < d1; ++r) {
            Iv64 iv = fx_to_iv64(&cur.b[r]);
            double am = fabs(iv.lo) > fabs(iv.hi) ? fabs(iv.lo) : fabs(iv.hi);
            if (am > max_mag) max_mag = am;
            if (iv.hi > ub) ub = iv.hi;
            biv[r] = iv;
        }
        if (biv[0].lo > best_lb) best_lb = biv[0].lo;
        if (biv[deg1d].lo > best_lb) best_lb = biv[deg1d].lo;
        if (max_mag > 1e4 && ub >= -1e-6 && cur.depth < 30u) {
            free(biv);
            FixIv* bl = (FixIv*)xmalloc(d1 * sizeof(FixIv));
            FixIv* br = (FixIv*)xmalloc(d1 * sizeof(FixIv));
            split_1d_fix(deg1d, cur.b, 1u, bl, br, fscr);
            fx_arr_free(cur.b, d1);
            if (flen + 2u > fcap) { fcap *= 2u; fstk = (Seg1DFix*)xrealloc(fstk, fcap * sizeof(Seg1DFix)); }
            fstk[flen++] = (Seg1DFix){cur.depth + 1u, br};
            fstk[flen++] = (Seg1DFix){cur.depth + 1u, bl};
            exam += 2u;
        } else {
            fx_arr_free(cur.b, d1);
            if (slen == scap) { scap *= 2u; segs = (Seg1DIv*)xrealloc(segs, scap * sizeof(Seg1DIv)); }
            segs[slen++] = (Seg1DIv){ldexp(1.0, -(int)cur.depth), ub, biv};
            exam += 1u;
        }
    }
    free(fstk); free(fscr);

    const double target_tol = 0x1p-44;
    bool ok = false;
    double res_ub = 1e300;
    for (uint32_t step = 0; step < 80000u; ++step) {
        if (slen == 0) break;
        size_t best_idx = 0; double max_ub = -1e300;
        for (size_t i = 0; i < slen; ++i) if (segs[i].ub > max_ub) { max_ub = segs[i].ub; best_idx = i; }
        if (max_ub < best_lb) max_ub = best_lb;
        if (max_ub <= best_lb + target_tol || segs[best_idx].width < 1e-12) {
            res_ub = max_ub; ok = isfinite(max_ub); break;
        }
        Seg1DIv cur = segs[best_idx];
        segs[best_idx] = segs[--slen];
        Iv64* bl = (Iv64*)xmalloc(d1 * sizeof(Iv64));
        Iv64* br = (Iv64*)xmalloc(d1 * sizeof(Iv64));
        split_1d_iv(deg1d, cur.b, 1u, bl, br, iscr);
        free(cur.b);
        if (bl[deg1d].lo > best_lb) best_lb = bl[deg1d].lo;
        double ubl = -1e300, ubr = -1e300;
        for (size_t r = 0; r < d1; ++r) {
            if (bl[r].hi > ubl) ubl = bl[r].hi;
            if (br[r].hi > ubr) ubr = br[r].hi;
        }
        double hw = 0.5 * cur.width;
        if (ubl >= best_lb) {
            if (slen == scap) { scap *= 2u; segs = (Seg1DIv*)xrealloc(segs, scap * sizeof(Seg1DIv)); }
            segs[slen++] = (Seg1DIv){hw, ubl, bl};
        } else free(bl);
        if (ubr >= best_lb) {
            if (slen == scap) { scap *= 2u; segs = (Seg1DIv*)xrealloc(segs, scap * sizeof(Seg1DIv)); }
            segs[slen++] = (Seg1DIv){hw, ubr, br};
        } else free(br);
        exam += 2u;
        size_t w = 0;
        for (size_t i = 0; i < slen; ++i) {
            if (segs[i].ub >= best_lb) segs[w++] = segs[i];
            else free(segs[i].b);
        }
        slen = w;
    }
    if (!ok && slen > 0) {
        double max_ub = best_lb;
        for (size_t i = 0; i < slen; ++i) if (segs[i].ub > max_ub) max_ub = segs[i].ub;
        res_ub = max_ub; ok = isfinite(max_ub);
    }
    for (size_t i = 0; i < slen; ++i) free(segs[i].b);
    free(segs); free(iscr);
    *out_max_ub = res_ub;
    *out_segs = exam;
    return ok;
}

/* Keep the k=0 kernel and the linear moments together. In reverse
 * degree order z_i=N^{-1} sum_xy P_i(x.y)>=0, followed by 1 and N,
 * the quadratic form below is twice
 *     (N,C_1(1)z_1,...,C_d(1)z_d) G_0 (...)^T + sum_i a_i z_i .
 * This is a lower bound (before doubling) by the addition formula
 * and convexity over the anchor. Eliminate a free suffix of moments
 * exactly. The remaining moment block is PSD by the G_0 test. */
static bool bv3_moment_setup(const ParsedCert *c, const FixIv *c1, size_t first, ExactSchur *s) {
    const size_t d=c->deg, m=d+2u;
    if (!first || first>d+1u) return false;
    BigInt factors[41];
    for (size_t i=0;i<=d;++i) {
        const uint64_t *p=c1[i].mid.w;
        if (c1[i].rad!=0.0 || p[0] || p[1] || p[2] || i384_is_neg(&c1[i].mid)) {
            for (size_t j=0;j<i;++j) bi_free(&factors[j]);
            return false;
        }
        BigInt value=bi_from_u64(p[5],1);
        for (int j=4;j>=3;--j) {
            BigInt scale=bi_shl(&value,64u), part=bi_from_u64(p[j],1);
            bi_free(&value);
            value=bi_add(&scale,&part);
            bi_free(&scale); bi_free(&part);
        }
        factors[i]=value;
    }
    ExactDyadic *data=(ExactDyadic*)xcalloc(m*m,sizeof(*data));
    for (size_t i=0;i<=d;++i) {
        const size_t row=i ? d-i : d+1u;
        if (i && i<=c->a_len) {
            data[row*m+d]=dy_clone(c->a+i-1u);
            data[d*m+row]=dy_clone(c->a+i-1u);
        }
        for (size_t j=0;j<=i;++j) {
            const size_t col=j ? d-j : d+1u;
            const ExactDyadic *g=&c->G[0][i*(d+1u)+j];
            BigInt f=bi_mul(&factors[i],&factors[j]);
            ExactDyadic term={bi_mul(&g->mant,&f),g->exp2+1};
            bi_free(&f);
            data[row*m+col]=term;
            if (row!=col) data[col*m+row]=dy_clone(&term);
        }
    }
    for (size_t i=0;i<=d;++i) bi_free(&factors[i]);
    s->count=d+1u-first;
    size_t failure=0;
    const char *why="moment Schur";
    const bool ok=verify_exact_schur(m,data,&failure,&why,s);
    for (size_t i=0;i<m*m;++i) dy_free(data+i);
    free(data);
    return ok;
}

static void bv3_moment_free(ExactSchur *s) {
    if (!s->reduced) return;
    bi_free(&s->pivot);
    for (size_t i=0;i<s->side*s->side;++i) bi_free(s->reduced+i);
    free(s->reduced);
    s->reduced=NULL;
}

/* Test every remaining linear coefficient at the actual cardinality.
 * Return zero when this choice of free suffix does not work. The
 * original sum is nonnegative regardless of this auxiliary test. */
static double bv3_moment_floor(const ExactSchur *s, uint64_t size) {
    if (!s->reduced) return 0.0;
    const size_t m=s->side, c=m-2u;
    const BigInt *a=s->reduced;
    BigInt n=bi_from_u64(size,1);
    for (size_t i=s->count;i<c;++i) {
        BigInt term=bi_mul(&a[i*m+c+1u],&n);
        BigInt b=bi_add(&a[i*m+c],&term);
        const bool bad=bi_is_neg(&b);
        bi_free(&term); bi_free(&b);
        if (bad) { bi_free(&n); return 0.0; }
    }
    BigInt sq=bi_mul(&n,&n), twice=bi_shl(&n,1u);
    BigInt t=bi_mul(&a[c*m+c+1u],&twice);
    BigInt u=bi_mul(&a[m*m-1u],&sq);
    BigInt w=bi_add(&a[c*m+c],&t);
    BigInt value=bi_add(&w,&u);
    bi_free(&n); bi_free(&sq); bi_free(&twice); bi_free(&t); bi_free(&u); bi_free(&w);
    if (!bi_is_pos(&value)) { bi_free(&value); return 0.0; }

    /* A[k:] = pivot * 2^(-exponent) * Schur. Include the factor
     * of two from the matrix and round down to units of 2^-32. */
    const int shift=s->exponent+31;
    BigInt num=bi_shl(&value,shift>0?(size_t)shift:0u);
    BigInt den=bi_shl(&s->pivot,shift<0?(size_t)-shift:0u);
    uint64_t l=0,r=UINT64_C(1)<<52;
    while (l+1u<r) {
        const uint64_t mid=l+(r-l)/2u;
        BigInt k=bi_from_u64(mid,1);
        BigInt p=bi_mul(&den,&k);
        if (bi_cmp(&p,&num)<=0) l=mid;
        else r=mid;
        bi_free(&k); bi_free(&p);
    }
    bi_free(&num); bi_free(&den); bi_free(&value);
    return (double)l*0x1p-32;
}

/* For m=N-1 the retained lower bound is
 *   N + (1,m)b(1,m)^T - m max(g+1) + m(m-1) beta
 *     + max(0,m(m-1)-3 floor(m^2/4)) eta.
 * The last count follows by counting the two bichromatic corners
 * of every nonmonochromatic triangle. B is PSD by the exact check.
 * Excluding size N excludes all larger sizes by taking subsets. */
static double bv3_retained_lower(const ParsedCert *c, uint64_t size, double pair_max,
                                 const TripleFloor *credit, const ExactSchur *moment) {
    const double n=(double)size, m=n-1.0;
    const Iv64 pairs=iv_pt(m);
    const Iv64 triples=iv_mul(pairs,iv_pt(m-1.0));
    const Iv64 cuts=iv_mul(iv_pt((double)((size-1u)/2u)),iv_pt((double)(size/2u)));
    const Iv64 mono=iv_sub(triples,iv_scale(cuts,3.0));
    const FixIv b00=fx_from_dyadic(&c->b00);
    const FixIv b01=fx_from_dyadic(&c->b01);
    const FixIv b11=fx_from_dyadic(&c->b11);
    const Iv64 b=iv_add(fx_to_iv64(&b00),iv_mul(pairs,
                    iv_add(iv_scale(fx_to_iv64(&b01),2.0),iv_mul(pairs,fx_to_iv64(&b11)))));
    Iv64 lhs=iv_add(iv_pt(n),iv_pt(fmax(0.0,b.lo)));
    lhs=iv_sub(lhs,iv_scale(pairs,pair_max));
    lhs=iv_add(lhs,iv_scale(triples,(double)credit->base*0x1p-60));
    lhs=iv_add(lhs,iv_scale(iv_pt(fmax(0.0,mono.lo)),(double)credit->extra*0x1p-60));
    /* Summed over ordered distinct triples, the marginal adds
     * (N-2) sum h_k (z_k-1) to the retained side. For negative h_k
     * fund the z_k term from (1-keep) a_k z_k. Discard all other
     * nonnegative residuals. Keep times the original Schur lower
     * bound remains valid. Each candidate cardinality is checked. */
    double keep=1.0;
    if (credit->tilted) {
        if (size<2u) return -INFINITY;
        int64_t sum=0;
        for (size_t k=1u;k<=c->deg;++k) {
            const int64_t h=credit->tilt[k];
            sum+=h; /* 40 * 2^46 fits exactly in binary64. */
            if (h>=0) continue;
            const FixIv ak=fx_from_dyadic(&c->a[k-1u]);
            const Iv64 bound=fx_to_iv64(&ak);
            const Iv64 cost=iv_mul(iv_pt(n-2.0),iv_pt((double)(-h)*0x1p-60));
            Iv64 ratio;
            if (!(bound.lo>0.0) || !iv_div(cost,bound,&ratio) || !(ratio.hi<=1.0))
                return -INFINITY;
            keep=fmin(keep,fmax(0.0,ndown(1.0-ratio.hi)));
        }
        lhs=iv_sub(lhs,iv_mul(iv_pt(n-2.0),iv_pt((double)sum*0x1p-60)));
    }
    return iv_add(lhs,iv_mul(iv_pt(keep),iv_pt(bv3_moment_floor(moment,size)))).lo;
}

static int bv3_check_file(const char *cert_path,int64_t expect_int,int *height_units, const TripleFloor *credit) {
    if (!verify_ieee754_self_test()) {
        fprintf(stderr, "FATAL: IEEE-754 binary64 self-test failed\n");
        return 2;
    }
    double t_all = now_sec();
    ParsedCert cert;
    const char* perr = NULL;
    if (!load_cert_json(cert_path, &cert, &perr)) {
        printf("C11_INDEPENDENT_CHECK REJECT file=%s stage=parse reason=%s\n", cert_path, perr);
        return 1;
    }

    if (credit && credit->tilted) {
        for (size_t k=1u;k<=40u;++k) if (credit->tilt[k]) {
            if (k>cert.deg || (credit->tilt[k]<0 && k>cert.a_len)) {
                cert_free(&cert); return 2;
            }
            printf("  marginal_degree=%zu units=%lld\n",k,(long long)credit->tilt[k]);
        }
    }
    if (credit && cert.s0_f64!=0.5) {
        fputs("Triple credits require a kissing certificate with s0=1/2.\n",stderr);
        cert_free(&cert); return 1;
    }
    if (height_units && (cert.dim != 5u || !(cert.s0_f64 > 0.0 && cert.s0_f64 <= 0.5))) {
        fputs("A five-dimensional height certificate needs dimension five and a positive cosine at most one half.\n",stderr);
        cert_free(&cert); return 1;
    }

    /* Stage 1: Exact a_k >= 0 and self-certifying Rational L * D * L^T strict PD */
    BV3_TICK(begin_t0);
    double t0 = now_sec();
    for (size_t k = 0; k < cert.a_len; ++k) {
        if (bi_is_neg(&cert.a[k].mant)) {
            printf("C11_INDEPENDENT_CHECK REJECT file=%s dim=%zu d_bv=%zu stage=a_nonneg index=%zu reason=NEGATIVE_A_COEFF\n",
                   cert_path, cert.dim, cert.deg, k + 1u);
            cert_free(&cert); return 1;
        }
    }
    for (size_t k = 0; k <= cert.deg; ++k) {
        size_t ord = cert.deg - k + 1u, fpiv = 0;
        const char* rsn = "none";
        if (!verify_exact_rational_ldlt_pd(ord, cert.G[k], &fpiv, &rsn)) {
            printf("C11_INDEPENDENT_CHECK REJECT file=%s dim=%zu d_bv=%zu stage=psd_G block=%zu order=%zu pivot=%zu reason=%s\n",
                   cert_path, cert.dim, cert.deg, k, ord, fpiv, rsn);
            cert_free(&cert); return 1;
        }
    }
    {
        ExactDyadic bmat[4] = {cert.b00, cert.b01, cert.b01, cert.b11};
        size_t fpiv = 0; const char* rsn = "none";
        if (!verify_exact_rational_ldlt_pd(2u, bmat, &fpiv, &rsn)) {
            printf("C11_INDEPENDENT_CHECK REJECT file=%s dim=%zu d_bv=%zu stage=psd_b pivot=%zu reason=%s\n",
                   cert_path, cert.dim, cert.deg, fpiv, rsn);
            cert_free(&cert); return 1;
        }
    }
    double dt_psd = now_sec() - t0;
    BV3_SPAN("psd",begin_t0);

    /* Stage 2: Exact 384-bit centered FixIv monomial -> root 3D Bernstein + shared 1D G[k] projection,
     * followed immediately by 1D Bernstein B&B on [-1, s0] (rejects 1D tamper before 3D B&B!). */
    BV3_TICK(begin_t1);
    double t1 = now_sec();
    FixIv* poly1d_G = NULL;
    FixIv* broot3 = build_3d_root_bernstein_via_monomials(&cert, &poly1d_G,
        credit && credit->tilted ? credit->tilt : NULL);
    double dt_ten = now_sec() - t1;
    BV3_SPAN("tensor",begin_t1);

    BV3_TICK(begin_t3);
    double t3 = now_sec();
    FixIv* broot1 = build_1d_root_bernstein(&cert, poly1d_G);
    free(poly1d_G);
    double max_1d_ub = 1e300; uint64_t segs_1d = 0;
    if (!certify_1d_bernstein_max(2u * cert.deg, broot1, &max_1d_ub, &segs_1d) || max_1d_ub >= 0.5) {
        printf("C11_INDEPENDENT_CHECK REJECT file=%s dim=%zu d_bv=%zu stage=1d_domain max1DUb=%.6e reason=1D_BOUND_FAILED\n",
               cert_path, cert.dim, cert.deg, max_1d_ub);
        free(broot3);
        cert_free(&cert); return 1;
    }
    /* Keep a proved negative upper endpoint as a positive pair credit. */
    double e1_ind = max_1d_ub;
    double dt_1d = now_sec() - t3;
    BV3_SPAN("pair",begin_t3);

    /* Stage 3: C11 centered-error 3D B&B on D */
    BV3_TICK(begin_t2);
    double t2 = now_sec();
    const size_t side=cert.deg+1u, extent=side*side*side;
    FixIv *mono_root=NULL;
    TripleFloor trial={0};
    if (credit && credit->refine) {
        trial=*credit;
        credit=&trial;
    } else if (credit) {
        bv3_add_floor(broot3,extent,credit->base);
        if (credit->extra) {
            mono_root=(FixIv*)xmalloc(extent*sizeof(FixIv));
            memcpy(mono_root,broot3,extent*sizeof(FixIv));
            bv3_add_floor(mono_root,extent,credit->extra);
        }
    }
    Bern3DStats b3 = verify_3d_domain(cert.deg, cert.s0_f64, broot3, NULL, credit && credit->fixed,
                                      trial.refine?&trial:NULL);
    if (mono_root) {
        if (b3.certified) {
            Bern3DStats special=verify_3d_domain(cert.deg,cert.s0_f64,mono_root,credit,credit->fixed,NULL);
            if (!special.certified) {
                printf("C11_INDEPENDENT_CHECK REJECT file=%s dim=%zu stage=monochromatic reason=%s failVal=%.8e at=(%.9f,%.9f,%.9f) exam=%llu\n",
                       cert_path,cert.dim,special.fail_reason,special.fail_val,
                       special.fail_pt[0],special.fail_pt[1],special.fail_pt[2],(unsigned long long)special.examined);
                cert_free(&cert); return 1;
            }
            printf("  monochromatic_triples=PASS exam=%llu depth=%u\n",
                   (unsigned long long)special.examined,special.max_depth);
        } else free(mono_root);
    }
    double dt_b3 = now_sec() - t2;
    BV3_SPAN("triple",begin_t2);
    if (!b3.certified) {
        printf("C11_INDEPENDENT_CHECK REJECT file=%s dim=%zu d_bv=%zu stage=3d_domain reason=%s failVal=%.3e at=(%.6f,%.6f,%.6f) exam=%llu\n",
               cert_path, cert.dim, cert.deg, b3.fail_reason, b3.fail_val,
               b3.fail_pt[0], b3.fail_pt[1], b3.fail_pt[2], (unsigned long long)b3.examined);
        cert_free(&cert); return 1;
    }

    /* Stage 4: Centered 384-bit FixIv Bachoc-Vallentin (2008, Theorem 4.2) Final Upper-Bound Deduction */
    size_t m0 = cert.deg + 1u;
    FixIv lam_p = fx_from_rat((int64_t)cert.dim - 2, 2u), lp2 = fx_scale_i64(&lam_p, 2);
    FixIv* c1 = (FixIv*)xmalloc(m0 * sizeof(FixIv));
    c1[0] = fx_from_i64(1);
    for (size_t i = 1; i < m0; ++i) {
        FixIv fim = fx_from_i64((int64_t)i - 1), num = fx_add(&fim, &lp2);
        FixIv pr = fx_mul(&c1[i - 1], &num);
        c1[i] = fx_div_u64(&pr, (uint64_t)i);
        fx_free(&fim); fx_free(&num); fx_free(&pr);
    }
    fx_free(&lam_p); fx_free(&lp2);
    FixIv s111 = fx_zero();
    for (size_t i = 0; i < m0; ++i) for (size_t j = 0; j < m0; ++j) {
        FixIv gij = fx_from_dyadic(&cert.G[0][i * m0 + j]);
        FixIv cc = fx_mul(&c1[i], &c1[j]);
        FixIv tm = fx_mul(&gij, &cc);
        FixIv ns = fx_add(&s111, &tm);
        fx_free(&gij); fx_free(&cc); fx_free(&tm); fx_free(&s111);
        s111 = ns;
    }
    ExactSchur moment={0};
    if (credit) moment.probe=credit->probe;
    if (credit && (credit->moment_start || credit->probe) &&
        !bv3_moment_setup(&cert,c1,credit->probe?1u:(size_t)credit->moment_start,&moment)) {
        printf("C11_INDEPENDENT_CHECK REJECT file=%s stage=moment_setup\n",cert_path);
        fx_arr_free(c1,m0); cert_free(&cert); return 1;
    }
    fx_arr_free(c1, m0);
    FixIv b00f = fx_from_dyadic(&cert.b00);
    FixIv rest = fx_add(&s111, &b00f);
    fx_free(&s111); fx_free(&b00f);
    for (size_t k = 0; k < cert.a_len; ++k) {
        FixIv ak = fx_from_dyadic(&cert.a[k]);
        FixIv ns = fx_add(&rest, &ak);
        fx_free(&ak); fx_free(&rest); rest = ns;
    }
    Iv64 rest_iv = fx_to_iv64(&rest);
    fx_free(&rest);
    Iv64 unscaled_iv = iv_add(iv_pt(1.0), rest_iv);
    Iv64 denom_iv = iv_sub(iv_pt(1.0), iv_pt(e1_ind));
    Iv64 scaled_frac;
    if (!(denom_iv.lo > 0.0) || !iv_div(rest_iv, denom_iv, &scaled_frac)) {
        bv3_moment_free(&moment);
        printf("C11_INDEPENDENT_CHECK REJECT file=%s dim=%zu d_bv=%zu stage=final_div reason=DENOM_NONPOSITIVE\n",
               cert_path, cert.dim, cert.deg);
        cert_free(&cert); return 1;
    }
    Iv64 final_ub_iv = iv_add(iv_pt(1.0), scaled_frac);
    if (!(final_ub_iv.hi >= 0.0 && final_ub_iv.hi < 0x1p64)) {
        bv3_moment_free(&moment);
        cert_free(&cert); return 1;
    }
    uint64_t derived_int = (uint64_t)floor(final_ub_iv.hi);
    if (credit && credit->tilted && (!derived_int || derived_int>=UINT64_C(4503599627370495))) {
        bv3_moment_free(&moment); cert_free(&cert); return 1;
    }
    if (credit && derived_int>0 && derived_int<UINT64_C(4503599627370495)) {
        uint64_t lower=1,upper=derived_int+1u;
        double passed=-1.0;
        /* Only the final witnessed exclusion is used. The search does
         * not need to assume monotonicity of the retained terms. */
        while (upper-lower>1u) {
            const uint64_t mid=lower+(upper-lower)/2u;
            const double lhs=bv3_retained_lower(&cert,mid,max_1d_ub,credit,&moment);
            if (isfinite(lhs) && lhs>unscaled_iv.hi) { upper=mid; passed=lhs; }
            else lower=mid;
        }
        if (passed>unscaled_iv.hi) {
            derived_int=upper-1u;
            final_ub_iv.hi=(double)derived_int;
        } else {
            passed=bv3_retained_lower(&cert,upper,max_1d_ub,credit,&moment);
        }
        /* A marginal proof does not establish the unshifted three-point
         * condition. Never fall back to the unshifted upper bound. */
        if (credit->tilted && (!isfinite(passed) || !(passed>unscaled_iv.hi))) {
            printf("C11_INDEPENDENT_CHECK REJECT file=%s stage=marginal_exclusion\n",cert_path);
            bv3_moment_free(&moment); cert_free(&cert); return 1;
        }
        if (moment.probe)
            printf("  moment_probe=%llu degree_mask=%llu pivots=%zu\n",
                   (unsigned long long)moment.probe,(unsigned long long)moment.mask,moment.count);
        if (moment.reduced)
            printf("  moment_start=%llu lower=%.12f N=%llu\n",
                   (unsigned long long)credit->moment_start,bv3_moment_floor(&moment,upper),
                   (unsigned long long)upper);
        printf("  retained_delta=(base=%llu extra=%llu)*2^-60 window=[%a,%a] pair=%a N=%llu lhs_lower=%a rhs_upper=%a fixed=%d\n",
               (unsigned long long)credit->base,(unsigned long long)credit->extra,
               credit->left,credit->right,-max_1d_ub,(unsigned long long)upper,passed,unscaled_iv.hi,credit->fixed?1:0);
    }
    bv3_moment_free(&moment);
    double dt_tot = now_sec() - t_all;

    if (expect_int >= 0 && derived_int > (uint64_t)expect_int) {
        printf("C11_INDEPENDENT_CHECK REJECT file=%s dim=%zu d_bv=%zu stage=expect_int derived=%llu expect<=%lld ub=%.10f\n",
               cert_path, cert.dim, cert.deg, (unsigned long long)derived_int, (long long)expect_int, final_ub_iv.hi);
        cert_free(&cert); return 1;
    }
    const char* sym = (cert.s0_f64 == 0.5) ? "tau" : "A_s0";
    printf("C11_INDEPENDENT_CHECK PASS file=%s dim=%zu d_bv=%zu a_len=%zu s0=%.6f\n"
           "  exact_rational_ldlt_pd=PASS (%zu matrices: G_0..G_%zu + b verified L*D*L^T==A; %zu a_k>=0; %.3fs)\n"
           "  3d_domain_T_le_0=PASS (exam=%llu neg=%llu out=%llu mult=%llu unsort=%llu maxDep=%u pending=%zu pending_bytes=%zu splits=%zu/%zu/%zu maxErr=%.3e ten256=%.3fs b3d=%.3fs)\n"
           "  1d_bernstein_g_plus_1=PASS (maxUb=%.6e e1=%.6e segs=%llu time=%.3fs)\n"
           "  derived_bound: unscaled<=%a (%.10f)  final_ub<=%a (%.10f)  =>  %s(%zu) <= %llu  (total=%.3fs)\n",
           cert_path, cert.dim, cert.deg, cert.a_len, cert.s0_f64,
           cert.deg + 2u, cert.deg, cert.a_len, dt_psd,
           (unsigned long long)b3.examined, (unsigned long long)b3.closed_neg, (unsigned long long)b3.closed_out,
           (unsigned long long)b3.closed_mult, (unsigned long long)b3.closed_unsorted,
           b3.max_depth, b3.peak_pending, b3.peak_pending_bytes,
           b3.split_fix, b3.split_dd, b3.split_ball, b3.max_err, dt_ten, dt_b3,
           max_1d_ub, e1_ind, (unsigned long long)segs_1d, dt_1d,
           unscaled_iv.hi, unscaled_iv.hi, final_ub_iv.hi, final_ub_iv.hi, sym, cert.dim, (unsigned long long)derived_int, dt_tot);
    /* s0_f64 is the exact dyadic input. The grid scaling is a power of two. */
    if (height_units) *height_units = (int)floor(0x1p20 * cert.s0_f64);
    cert_free(&cert);
    return 0;
}

/* Succeeds only after the independent verifier derives an upper bound below 41. */
int cnc_bv3_d5_height(const char *path,int *height_units) {
    if (!path || !height_units) return 0;
    *height_units = 0;
    return bv3_check_file(path,40,height_units,NULL) == 0 && *height_units > 0;
}
#ifndef CNC_BV3_LIBRARY
/* Units of 2^-60 for floors, dyadic coordinates for colors. */
static bool bv3_arg(const char *s, uint64_t maximum, uint64_t *out) {
    if (!s || *s<'0' || *s>'9') return false;
    char *end=NULL;
    const unsigned long long v=strtoull(s,&end,10);
    if (!end || *end || v>maximum) return false;
    *out=(uint64_t)v;
    return true;
}

int main(int argc,char **argv) {
    const char* cert_path = NULL;
    int64_t expect_int = -1;
    TripleFloor floor={0,0,-0.0625,0.0625,false,0,{0},false,0,0};
    bool active=false,window=false;
    for (int i=1;i<argc;++i) {
        if (strcmp(argv[i],"--cert")==0 && !cert_path && i+1<argc) cert_path=argv[++i];
        else if (strcmp(argv[i],"--expect-int")==0 && expect_int<0 && i+1<argc) {
            uint64_t v;
            if (!bv3_arg(argv[++i],INT64_MAX,&v)) return 2;
            expect_int=(int64_t)v;
        } else if (strcmp(argv[i],"--triple-floor")==0 && !active && i+2<argc) {
            if (!bv3_arg(argv[++i],UINT64_C(1)<<50,&floor.base) ||
                !bv3_arg(argv[++i],UINT64_C(1)<<50,&floor.extra)) return 2;
            active=true;
        } else if (strcmp(argv[i],"--moment-probe")==0 && !floor.probe && i+1<argc) {
            if (!bv3_arg(argv[++i],UINT64_C(1)<<51,&floor.probe) || floor.probe<2u) return 2;
        } else if (strcmp(argv[i],"--moment-start")==0 && !floor.moment_start && i+1<argc) {
            if (!bv3_arg(argv[++i],41u,&floor.moment_start) || !floor.moment_start) return 2;
        } else if (strcmp(argv[i],"--refine-floor")==0 && !floor.refine && i+1<argc) {
            if (!bv3_arg(argv[++i],UINT64_C(1)<<50,&floor.refine) || !floor.refine) return 2;
        } else if (strcmp(argv[i],"--tilt")==0 && i+2<argc) {
            uint64_t k,v;
            if (!bv3_arg(argv[++i],40u,&k) || !k || floor.tilt[k]) return 2;
            const char *arg=argv[++i];
            const bool negative=arg[0]=='-';
            if (!bv3_arg(arg+(negative?1:0),UINT64_C(1)<<46,&v) || !v) return 2;
            floor.tilt[k]=negative?-(int64_t)v:(int64_t)v;
            floor.tilted=true;
        } else if (strcmp(argv[i],"--fixed-subdivision")==0 && !floor.fixed) {
            floor.fixed=true;
        } else if (strcmp(argv[i],"--color-window")==0 && !window && i+2<argc) {
            uint64_t l,r;
            if (!bv3_arg(argv[++i],1536,&l) || !bv3_arg(argv[++i],1536,&r) || l>=r) return 2;
            floor.left=(double)l*0x1p-10-1.0;
            floor.right=(double)r*0x1p-10-1.0;
            window=true;
        } else if (!cert_path && *argv[i]!='-') cert_path=argv[i];
        else return 2;
    }
    if (!cert_path || (window && !floor.extra) ||
        (floor.refine && (!floor.base || floor.fixed || floor.extra)) ||
        (floor.moment_start && floor.probe) ||
        ((floor.fixed || floor.moment_start || floor.probe || floor.tilted) && !active)) {
        fprintf(stderr,"Usage: verify-bv3-c11 --cert file [--expect-int K] [--triple-floor base bonus [--color-window l r] [--fixed-subdivision] [--moment-start k | --moment-probe N] [--tilt k units]... [--refine-floor slack]]\n");
        return 2;
    }
    BV3_TICK(begin_proof);
    const int rc=bv3_check_file(cert_path,expect_int,NULL,active?&floor:NULL);
    BV3_SPAN("verify",begin_proof);
#ifdef CNC_BV3_TIMING
    const char *request=getenv("CNC_TIMING");
    if (request && request[0]=='1') fprintf(stderr,"%s\n",cnc_timing_report());
#endif
    return rc;
}
#endif
#endif /* CNC_BV3_LDLT_ONLY */
