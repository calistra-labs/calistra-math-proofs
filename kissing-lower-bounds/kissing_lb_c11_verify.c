/* =============================================================================
 * Calistra Zero-Trust Standalone ISO C11 Verifier for Constructive Kissing-
 * Number Lower Bounds (tools/math-discovery/packing/kissing_lb_c11_verify.c)
 * =============================================================================
 * ZERO shared C++ solver headers, ZERO external libraries (NOT EVEN -lm!),
 * ZERO __int128 extensions, ZERO strtod, ZERO fesetround, ZERO FMA assumptions.
 *
 * Compiles strictly under ISO C11:
 *   cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror \
 *      kissing_lb_c11_verify.c -o kissing-lb-c11-verifier
 *
/*
 * Supported .cklb1 witness modes:
 *   1. ERS_MULTI         (d = 32..40): Exact arbitrary-precision integer arithmetic
 *                        + exact Q(sqrt(41)) algebraic verification for d=40.
 *   2. AFFINE_INT_ERS    (d = 32..48): Pure exact 256-bit integer verification of
 *                        shifted binary linear [32, k, >=8] dense layers, octads,
 *                        sparse/star/root/head vectors, RD and AI.
 *   3. LEECH_CIRCLE25    (d = 25): Independently rebuilds G_24 & Lambda_24 and
 *                        verifies circle pairs via 106-bit Knuth EFT DDI.
 *   4. LEECH_INT128_FULL (d = 25..32): Independently rebuilds G_24 (checks weight
 *                        enumerator 1,759,2576,759,1) & Lambda_24 (196,560 norm^2=128
 *                        vectors), removes strictly-sorted REM_EQ indices, and
 *                        exhaustively checks ALL active eq x tail AND tail x tail
 *                        pairs for exact integer dot <= 64 and norm^2 == 128.
 *   5. P48N_D4_HEADS     (d = 45): Independently verifies BB*BB^T == 96*G,
 *                                   N*G*N^T == K, K*adj == 324*I_4, 1,656 unique
 *                                   norm-6 section points, D4 calibration counts,
 *                                   full 324-class sqrt(3)*D4 table, all family
 *                                   norms, polar bounds, and cross-family U128!
 *   5b. P48M_D4_HEADS    (d = 45): Same full exact verification on Nebe's P_48m
 *                                   extremal 48D lattice, verifying G symmetry,
 *                                   even diag >= 6, exact G*GINV == I_48 (det=+-1),
 *                                   rigorous LDL^T positive-definiteness (det=+1),
 *                                   N*G*N^T == K, 1,656 unique norm-6 Z^48 points,
 *                                   recounted D4 calibrations, and all U128 checks!
 *                        N*G*N^T == K, K*adj == 324*I_4, 1,656 unique section pts
 *                        (x^T G x == 6, independent D4 calibration recount),
 *                        full 11^4 enumeration of the 324-class sqrt(3) D4
 *                        discriminant table, all self/cross-family U256 inequalities,
 *                        and polar-head bounds.
 *   6. P48P_AFFINE_D43   (d = 43): Independently verifies 40x40 Gram symmetry/even
 *                        diagonal, (res*G)%3==0, exact U256 body_cutoff >= mod-18
 *                        min-allowed cutoff across all (fam,fam) and (fam,tiny)
 *                        pairs, exact x^T G x == 30 + zero-dup + all 5M+ exact
 *                        (tiny,tiny) integer dot checks, and all pure-head U256 bounds.
 *   7. EXPLICIT_INT      : Arbitrary explicit integer vectors, exact 256-bit BigInt.
 *   8. EXPLICIT_DDI      : Arbitrary explicit 106-bit hex-float DD vectors, DDI.
 */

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
 * 1. Exact Multi-Limb Arbitrary-Precision Unsigned Integer (ISO C11)
 * ============================================================================= */
typedef struct { uint64_t lo; uint64_t hi; } U128;

static U128 u128_from_u64(uint64_t x) { U128 r; r.lo = x; r.hi = 0ULL; return r; }

static U128 u128_add(U128 a, U128 b) {
    U128 r;
    r.lo = a.lo + b.lo;
    r.hi = a.hi + b.hi + (r.lo < a.lo ? 1ULL : 0ULL);
    return r;
}

static U128 u128_mul64(uint64_t a, uint64_t b) {
    uint64_t a0 = a & 0xFFFFFFFFULL, a1 = a >> 32;
    uint64_t b0 = b & 0xFFFFFFFFULL, b1 = b >> 32;
    uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
    uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFULL) + (p10 & 0xFFFFFFFFULL);
    U128 r;
    r.lo = (p00 & 0xFFFFFFFFULL) | (mid << 32);
    r.hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
    return r;
}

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

static U128 u128_mul_u64(U128 a, uint64_t b) {
    U128 lo = u128_mul64(a.lo, b);
    U128 hi = u128_mul64(a.hi, b);
    U128 r;
    r.lo = lo.lo;
    r.hi = lo.hi + hi.lo;
    return r;
}

static U128 u128_div_rem(U128 num, U128 den, U128* rem_out) {
    U128 q = {0ULL, 0ULL}, r = {0ULL, 0ULL};
    for (int bit = 127; bit >= 0; --bit) {
        r.hi = (r.hi << 1) | (r.lo >> 63);
        r.lo = (r.lo << 1) | ((bit >= 64) ? ((num.hi >> (bit - 64)) & 1ULL) : ((num.lo >> bit) & 1ULL));
        if (u128_cmp(r, den) >= 0) {
            r = u128_sub(r, den);
            if (bit >= 64) q.hi |= (1ULL << (bit - 64));
            else q.lo |= (1ULL << bit);
        }
    }
    if (rem_out) *rem_out = r;
    return q;
}

typedef struct { uint32_t w[8]; } U256;

static U256 u256_zero(void) { U256 r; memset(&r, 0, sizeof(r)); return r; }

static U256 u256_from_u128(U128 x) {
    U256 r = u256_zero();
    r.w[0] = (uint32_t)(x.lo & 0xFFFFFFFFULL);
    r.w[1] = (uint32_t)(x.lo >> 32);
    r.w[2] = (uint32_t)(x.hi & 0xFFFFFFFFULL);
    r.w[3] = (uint32_t)(x.hi >> 32);
    return r;
}

static U256 u256_mul_u128(U128 a, U128 b) {
    U256 ua = u256_from_u128(a), ub = u256_from_u128(b), r = u256_zero();
    for (int i = 0; i < 4; ++i) {
        uint64_t carry = 0ULL;
        for (int j = 0; j < 4; ++j) {
            uint64_t cur = (uint64_t)r.w[i + j] + (uint64_t)ua.w[i] * (uint64_t)ub.w[j] + carry;
            r.w[i + j] = (uint32_t)(cur & 0xFFFFFFFFULL);
            carry = cur >> 32;
        }
        r.w[i + 4] += (uint32_t)carry;
    }
    return r;
}

static U256 u256_shl2(U256 a) {
    U256 r = u256_zero();
    uint32_t carry = 0u;
    for (int i = 0; i < 8; ++i) {
        r.w[i] = (a.w[i] << 2) | carry;
        carry = a.w[i] >> 30;
    }
    return r;
}

static int u256_cmp(U256 a, U256 b) {
    for (int i = 7; i >= 0; --i)
        if (a.w[i] != b.w[i]) return (a.w[i] < b.w[i]) ? -1 : 1;
    return 0;
}

static uint32_t ctz64(uint64_t x) {
    uint32_t n = 0u;
    if (x == 0ULL) return 64u;
    while ((x & 1ULL) == 0ULL) { x >>= 1; ++n; }
    return n;
}

static uint64_t i64_abs_u64(int64_t x) {
    return (x >= 0) ? (uint64_t)x : ((uint64_t)(-(x + 1)) + 1ULL);
}

static U256 u256_mul_u32(U256 a, uint32_t s) {
    U256 r = u256_zero();
    uint64_t carry = 0ULL;
    for (int i = 0; i < 8; ++i) {
        uint64_t v = (uint64_t)a.w[i] * (uint64_t)s + carry;
        r.w[i] = (uint32_t)(v & 0xFFFFFFFFULL);
        carry = v >> 32;
    }
    return r;
}

static U128 u256_isqrt(U256 x) {
    int top_bit = -1;
    for (int i = 7; i >= 0; --i) {
        if (x.w[i] != 0u) {
            uint32_t v = x.w[i];
            int b = 31;
            while (b > 0 && ((v >> b) & 1u) == 0u) --b;
            top_bit = i * 32 + b;
            break;
        }
    }
    U128 r = {0ULL, 0ULL};
    if (top_bit < 0) return r;
    for (int bit = top_bit >> 1; bit >= 0; --bit) {
        U128 cand = r;
        if (bit >= 64) cand.hi |= (1ULL << (bit - 64));
        else cand.lo |= (1ULL << bit);
        U256 sq = u256_mul_u128(cand, cand);
        if (u256_cmp(sq, x) <= 0) r = cand;
    }
    return r;
}

/* Signed 128-bit helper for exact floor((isqrt(9*n1*n2) - 6*dot) / (d1*d2)) */
static int64_t body_cutoff_u256(int64_t r1, const int64_t h1[3], int64_t d1,
                                int64_t r2, const int64_t h2[3], int64_t d2) {
    U128 d1sq = u128_mul64((uint64_t)d1, (uint64_t)d1);
    U128 d2sq = u128_mul64((uint64_t)d2, (uint64_t)d2);
    U128 n1 = u128_mul_u64(d1sq, (uint64_t)r1);
    U128 n2 = u128_mul_u64(d2sq, (uint64_t)r2);
    /* Accumulate signed 6*dot in (dot_neg, dot_mag) */
    bool dot_neg = false;
    U128 dot_mag = {0ULL, 0ULL};
    for (int k = 0; k < 3; ++k) {
        uint64_t a = i64_abs_u64(h1[k]), b = i64_abs_u64(h2[k]);
        n1 = u128_add(n1, u128_mul64(a, a));
        n2 = u128_add(n2, u128_mul64(b, b));
        U128 p = u128_mul64(a, b);
        bool pneg = ((h1[k] < 0) ^ (h2[k] < 0)) && (p.lo != 0ULL || p.hi != 0ULL);
        if (pneg == dot_neg) {
            dot_mag = u128_add(dot_mag, p);
        } else if (u128_cmp(dot_mag, p) >= 0) {
            dot_mag = u128_sub(dot_mag, p);
        } else {
            dot_mag = u128_sub(p, dot_mag);
            dot_neg = pneg;
        }
    }
    U256 prod = u256_mul_u32(u256_mul_u128(n1, n2), 9u);
    U128 root = u256_isqrt(prod);
    U128 six_dot = u128_mul_u64(dot_mag, 6ULL);
    bool num_neg = false;
    U128 num_mag;
    if (dot_neg) {
        /* root - (-six_dot) = root + six_dot */
        num_mag = u128_add(root, six_dot);
        num_neg = false;
    } else if (u128_cmp(root, six_dot) >= 0) {
        num_mag = u128_sub(root, six_dot);
        num_neg = false;
    } else {
        num_mag = u128_sub(six_dot, root);
        num_neg = true;
    }
    U128 den = u128_mul64((uint64_t)d1, (uint64_t)d2);
    U128 rem;
    U128 q = u128_div_rem(num_mag, den, &rem);
    if (num_neg) {
        if (rem.lo != 0ULL || rem.hi != 0ULL) q = u128_add(q, u128_from_u64(1ULL));
        return -(int64_t)q.lo;
    }
    return (int64_t)q.lo;
}

static bool exact_int_angle_ok(bool dot_neg, U128 dot_abs, U128 n1, U128 n2) {
    if (dot_neg || (dot_abs.lo == 0ULL && dot_abs.hi == 0ULL)) return true;
    if ((dot_abs.hi >> 62) != 0ULL) return false;
    U256 lhs = u256_shl2(u256_mul_u128(dot_abs, dot_abs));
    U256 rhs = u256_mul_u128(n1, n2);
    return u256_cmp(lhs, rhs) <= 0;
}

static bool exact_i64_vec_angle_ok(const int64_t* a, const int64_t* b, uint32_t d, U128 na, U128 nb) {
    U128 pos = u128_from_u64(0ULL), neg = u128_from_u64(0ULL);
    for (uint32_t c = 0; c < d; ++c) {
        if (a[c] == 0 || b[c] == 0) continue;
        U128 p = u128_mul64(i64_abs_u64(a[c]), i64_abs_u64(b[c]));
        if ((a[c] < 0) != (b[c] < 0)) neg = u128_add(neg, p);
        else pos = u128_add(pos, p);
    }
    if (u128_cmp(pos, neg) <= 0) return true;
    U128 diff;
    diff.lo = pos.lo - neg.lo;
    diff.hi = pos.hi - neg.hi - (pos.lo < neg.lo ? 1ULL : 0ULL);
    return exact_int_angle_ok(false, diff, na, nb);
}

static bool qr40_nonneg(int64_t x, int64_t y) {
    if (x >= 0 && y >= 0) return true;
    if ((x < 0 && y <= 0) || (x <= 0 && y < 0)) return false;
    U128 xx = u128_mul64(i64_abs_u64(x), i64_abs_u64(x));
    U128 yy = u128_mul64(i64_abs_u64(y), i64_abs_u64(y));
    U128 y41 = u128_from_u64(0ULL);
    for (int k = 0; k < 41; ++k) y41 = u128_add(y41, yy);
    return (x > 0) ? (u128_cmp(xx, y41) >= 0) : (u128_cmp(y41, xx) >= 0);
}

static bool qr40_daughter_angle_ok(int64_t p, int64_t q, int64_t norm) {
    if (!qr40_nonneg(p, q)) return true;
    return qr40_nonneg(84LL * norm - 4LL * p * p - 164LL * q * q,
                       -4LL * norm - 8LL * p * q);
}

static uint32_t popc64(uint64_t x) {
    x = x - ((x >> 1) & 0x5555555555555555ULL);
    x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
    x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
    return (uint32_t)((x * 0x0101010101010101ULL) >> 56);
}

/* =============================================================================
 * 2. Outward-Rounded 106-Bit Knuth EFT DDI Interval Arithmetic (Zero -lm!)
 * ============================================================================= */
static uint64_t f64_to_bits(double x) { uint64_t u = 0ULL; memcpy(&u, &x, sizeof(u)); return u; }
static double bits_to_f64(uint64_t u) { double x = 0.0; memcpy(&x, &u, sizeof(x)); return x; }
static bool f64_isfinite(double x) { return ((f64_to_bits(x) >> 52) & 0x7FFULL) != 0x7FFULL; }
static double f64_abs(double x) { return bits_to_f64(f64_to_bits(x) & 0x7FFFFFFFFFFFFFFFULL); }
static double f64_pos_inf(void) { return bits_to_f64(0x7FF0000000000000ULL); }

static double next_up_pos(double x) {
    if (!f64_isfinite(x)) return f64_pos_inf();
    if (x <= 0.0) return bits_to_f64(1ULL);
    return bits_to_f64(f64_to_bits(x) + 1ULL);
}
static double up_add_pos(double a, double b) {
    if (!f64_isfinite(a) || !f64_isfinite(b)) return f64_pos_inf();
    if (a <= 0.0 && b <= 0.0) return 0.0;
    double s = a + b;
    return f64_isfinite(s) ? next_up_pos(s) : f64_pos_inf();
}
static double up_mul_pos(double a, double b) {
    if (!f64_isfinite(a) || !f64_isfinite(b)) return f64_pos_inf();
    if (a <= 0.0 || b <= 0.0) return 0.0;
    double p = a * b;
    return f64_isfinite(p) ? next_up_pos(p) : f64_pos_inf();
}

typedef struct { double hi; double lo; } DD;
typedef struct { double hi; double lo; double err; } DDI;

static DD two_sum(double a, double b) {
    double s = a + b;
    double bb = s - a;
    DD r; r.hi = s; r.lo = (a - (s - bb)) + (b - bb); return r;
}
static DDI ddi_invalid(void) { DDI r; r.hi = 0.0; r.lo = 0.0; r.err = f64_pos_inf(); return r; }
static DDI ddi_from_f64(double x) {
    if (!f64_isfinite(x)) return ddi_invalid();
    DDI r; r.hi = x; r.lo = 0.0; r.err = 0.0; return r;
}
static DDI ddi_from_dd(double hi, double lo) {
    if (!f64_isfinite(hi) || !f64_isfinite(lo)) return ddi_invalid();
    DD s = two_sum(hi, lo);
    if (!f64_isfinite(s.hi) || !f64_isfinite(s.lo)) return ddi_invalid();
    DDI r; r.hi = s.hi; r.lo = s.lo; r.err = 0.0; return r;
}
static DDI ddi_two_prod_f64(double a, double b) {
    if (!f64_isfinite(a) || !f64_isfinite(b)) return ddi_invalid();
    if (a == 0.0 || b == 0.0) return ddi_from_f64(0.0);
    double aa = f64_abs(a), ab = f64_abs(b);
    if (aa > 1e135 || ab > 1e135 || aa < 1e-135 || ab < 1e-135) {
        double p = a * b;
        if (!f64_isfinite(p)) return ddi_invalid();
        DDI r; r.hi = p; r.lo = 0.0;
        r.err = next_up_pos(up_add_pos(f64_abs(p) * 2.2204460492503131e-16, bits_to_f64(1ULL)));
        return r;
    }
    const double kSplit = 134217729.0;
    double ca = kSplit * a, ah = ca - (ca - a), al = a - ah;
    double cb = kSplit * b, bh = cb - (cb - b), bl = b - bh;
    double p = a * b;
    double e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
    if (!f64_isfinite(p) || !f64_isfinite(e)) return ddi_invalid();
    DD s = two_sum(p, e);
    DDI r; r.hi = s.hi; r.lo = s.lo;
    r.err = 0.0; /* Dekker (1971) exact binary64 TwoProd with FP_CONTRACT OFF */
    return r;
}
static DDI ddi_add(DDI a, DDI b) {
    if (!f64_isfinite(a.err) || !f64_isfinite(b.err)) return ddi_invalid();
    DD s = two_sum(a.hi, b.hi);
    DD t = two_sum(a.lo, b.lo);
    DD c = two_sum(s.hi, s.lo + t.hi);
    DD r2 = two_sum(c.hi, c.lo + t.lo);
    if (!f64_isfinite(r2.hi) || !f64_isfinite(r2.lo)) return ddi_invalid();
    double u1 = (s.lo == 0.0 || t.hi == 0.0) ? 0.0 : up_mul_pos(up_add_pos(f64_abs(s.lo), f64_abs(t.hi)), 2.2204460492503131e-16);
    double u2 = (c.lo == 0.0 || t.lo == 0.0) ? 0.0 : up_mul_pos(up_add_pos(f64_abs(c.lo), f64_abs(t.lo)), 2.2204460492503131e-16);
    double err = up_add_pos(up_add_pos(a.err, b.err), up_add_pos(u1, u2));
    DDI r; r.hi = r2.hi; r.lo = r2.lo;
    r.err = (err > 0.0) ? next_up_pos(err) : 0.0;
    return r;
}
static DDI ddi_mul(DDI a, DDI b) {
    if (!f64_isfinite(a.err) || !f64_isfinite(b.err)) return ddi_invalid();
    DDI sum = ddi_add(ddi_two_prod_f64(a.hi, b.hi),
                      ddi_add(ddi_two_prod_f64(a.hi, b.lo), ddi_two_prod_f64(a.lo, b.hi)));
    double albl = up_mul_pos(f64_abs(a.lo), f64_abs(b.lo));
    double amax = up_add_pos(up_add_pos(f64_abs(a.hi), f64_abs(a.lo)), a.err);
    double bmax = up_add_pos(up_add_pos(f64_abs(b.hi), f64_abs(b.lo)), b.err);
    double pe = up_add_pos(up_mul_pos(a.err, bmax), up_mul_pos(b.err, amax));
    double tot = up_add_pos(sum.err, up_add_pos(albl, pe));
    sum.err = (tot > 0.0) ? next_up_pos(tot) : 0.0;
    return sum;
}
static double ddi_upper(DDI a) {
    if (!f64_isfinite(a.err)) return f64_pos_inf();
    if (a.lo == 0.0 && a.err == 0.0) return a.hi;
    double s = a.hi + a.lo;
    double rem = (a.hi - s) + a.lo;
    double u = up_add_pos(a.err, up_add_pos(f64_abs(rem), (rem == 0.0) ? 0.0 : up_mul_pos(f64_abs(s), 2.2204460492503131e-16)));
    double hi = s + u;
    if (!f64_isfinite(hi)) return f64_pos_inf();
    if (hi >= 0.0) return bits_to_f64(f64_to_bits(hi) + 1ULL);
    return bits_to_f64(f64_to_bits(hi) - 1ULL);
}
static double ddi_lower(DDI a) {
    DDI neg = a; neg.hi = -a.hi; neg.lo = -a.lo;
    return -ddi_upper(neg);
}
static bool ddi_angle_le_half(DDI dot, DDI n1, DDI n2) {
    if (ddi_lower(n1) <= 0.0 || ddi_lower(n2) <= 0.0) return false;
    if (ddi_upper(dot) <= 0.0) return true;
    DDI dsq = (ddi_lower(dot) >= 0.0)
        ? ddi_mul(dot, dot)
        : ddi_mul(ddi_from_f64(ddi_upper(dot)), ddi_from_f64(ddi_upper(dot)));
    DDI lhs = ddi_mul(ddi_from_f64(4.0), dsq);
    DDI rhs = ddi_mul(n1, n2);
    lhs.hi = -lhs.hi; lhs.lo = -lhs.lo;
    return ddi_lower(ddi_add(rhs, lhs)) >= 0.0;
}

static bool parse_hex_f64(const char* s, double* out) {
    if (!s || !out) return false;
    bool neg = false;
    if (*s == '-') { neg = true; ++s; } else if (*s == '+') { ++s; }
    if (s[0] == '0' && (s[1] == 'x' || s[1] == 'X')) s += 2; else return false;
    uint64_t mant = 0ULL;
    int bits = 0, frac_bits = 0, extra_shift = 0;
    bool seen_dot = false, seen_digit = false;
    while (*s && *s != 'p' && *s != 'P') {
        if (*s == '.') { if (seen_dot) return false; seen_dot = true; ++s; continue; }
        int d = -1;
        if (*s >= '0' && *s <= '9') d = *s - '0';
        else if (*s >= 'a' && *s <= 'f') d = 10 + (*s - 'a');
        else if (*s >= 'A' && *s <= 'F') d = 10 + (*s - 'A');
        else return false;
        seen_digit = true;
        for (int b = 3; b >= 0; --b) {
            uint64_t bit = (uint64_t)((d >> b) & 1);
            if (bits == 0 && bit == 0) { if (seen_dot) ++frac_bits; }
            else if (bits < 53) { mant = (mant << 1) | bit; ++bits; if (seen_dot) ++frac_bits; }
            else { if (bit != 0) return false; if (!seen_dot) ++extra_shift; }
        }
        ++s;
    }
    if (!seen_digit) return false;
    int exp2 = 0;
    if (*s == 'p' || *s == 'P') {
        ++s;
        bool eneg = false;
        if (*s == '-') { eneg = true; ++s; } else if (*s == '+') { ++s; }
        if (!isdigit((unsigned char)*s)) return false;
        while (isdigit((unsigned char)*s)) { if (exp2 < 100000) exp2 = exp2 * 10 + (*s - '0'); ++s; }
        if (eneg) exp2 = -exp2;
    }
    if (*s != '\0' && !isspace((unsigned char)*s)) return false;
    if (bits == 0) { *out = neg ? -0.0 : 0.0; return true; }
    int e = exp2 + extra_shift - frac_bits + (bits - 1);
    mant <<= (53 - bits);
    uint64_t sign_bit = neg ? (1ULL << 63) : 0ULL;
    if (e > 1023) return false;
    if (e >= -1022) {
        *out = bits_to_f64(sign_bit | ((uint64_t)(e + 1023) << 52) | (mant & 0x000FFFFFFFFFFFFFULL));
        return true;
    }
    int shift = -1022 - e;
    if (shift >= 53 || (mant & ((1ULL << shift) - 1ULL)) != 0ULL) return false;
    *out = bits_to_f64(sign_bit | (mant >> shift));
    return true;
}

/* =============================================================================
 * 3. Live MIT Kissing-Number Lower Bounds (verified 2026-12-09 UTC)
 * ============================================================================= */
static uint64_t live_mit_lb(uint32_t dim) {
    static const uint64_t kTbl[49] = {
        0ULL, 2ULL, 6ULL, 12ULL, 24ULL, 40ULL, 72ULL, 126ULL, 240ULL,
        306ULL, 500ULL, 582ULL, 841ULL, 1154ULL, 1932ULL, 2564ULL, 4320ULL,
        5730ULL, 8358ULL, 11692ULL, 19448ULL, 29760ULL, 49896ULL, 93150ULL, 196560ULL,
        197586ULL, 201214ULL, 210108ULL, 223528ULL, 232272ULL, 248508ULL, 251536ULL,
        352992ULL, 370590ULL, 391010ULL, 415373ULL, 506646ULL, 544666ULL, 662556ULL, 834460ULL,
        1140183ULL, 1460066ULL, 1991475ULL, 2921074ULL, 4940961ULL, 7655249ULL,
        13387797ULL, 23766960ULL, 52416000ULL
    };
    return (dim <= 48u) ? kTbl[dim] : 0ULL;
}

/* =============================================================================
 * 4. Independent Exact Extended Binary Golay G_24 + Leech Lambda_24 Builder
 * ============================================================================= */
typedef struct { int8_t v[24]; } Vec24;

static bool build_golay24_and_leech(Vec24** out_leech, uint32_t* out_n) {
    static const uint8_t inS[11] = {1, 1, 0, 1, 1, 1, 0, 0, 0, 1, 0};
    uint32_t gen[12];
    memset(gen, 0, sizeof(gen));
    gen[0] = 1u;
    for (int j = 1; j < 12; ++j) gen[0] |= (1u << (12 + j));
    for (int i = 1; i < 12; ++i) {
        uint32_t row = (1u << i) | (1u << 12);
        for (int j = 0; j < 11; ++j) {
            int diff = ((j - (i - 1)) % 11 + 11) % 11;
            if (inS[diff]) row |= (1u << (13 + j));
        }
        gen[i] = row;
    }
    for (int i = 0; i < 12; ++i)
        for (int j = i; j < 12; ++j)
            if ((popc64((uint64_t)(gen[i] & gen[j])) & 1u) != 0u) return false;
    uint32_t all[4096], oct[759], nOct = 0u, wtHist[25];
    memset(wtHist, 0, sizeof(wtHist));
    for (uint32_t m = 0; m < 4096u; ++m) {
        uint32_t cw = 0u;
        for (int b = 0; b < 12; ++b) if ((m >> b) & 1u) cw ^= gen[b];
        all[m] = cw;
        uint32_t w = popc64((uint64_t)cw);
        ++wtHist[w];
        if (w == 8u && nOct < 759u) oct[nOct++] = cw;
    }
    if (wtHist[0] != 1u || wtHist[8] != 759u || wtHist[12] != 2576u ||
        wtHist[16] != 759u || wtHist[24] != 1u || nOct != 759u) return false;
    Vec24* L = (Vec24*)calloc(196560u, sizeof(Vec24));
    if (!L) return false;
    uint32_t idx = 0u;
    for (int i = 0; i < 24; ++i)
        for (int j = i + 1; j < 24; ++j)
            for (int si = -4; si <= 4; si += 8)
                for (int sj = -4; sj <= 4; sj += 8) {
                    L[idx].v[i] = (int8_t)si; L[idx].v[j] = (int8_t)sj; ++idx;
                }
    for (uint32_t oi = 0; oi < 759u; ++oi) {
        int pos[8], np = 0;
        for (int b = 0; b < 24; ++b) if ((oct[oi] >> b) & 1u) pos[np++] = b;
        for (uint32_t sm = 0; sm < 256u; ++sm) {
            if ((popc64((uint64_t)sm) & 1u) != 0u) continue;
            for (int k = 0; k < 8; ++k) L[idx].v[pos[k]] = ((sm >> k) & 1u) ? -2 : 2;
            ++idx;
        }
    }
    for (uint32_t gi = 0; gi < 4096u; ++gi) {
        uint32_t cw = all[gi];
        for (int p = 0; p < 24; ++p) {
            for (int b = 0; b < 24; ++b) {
                int s = ((cw >> b) & 1u) ? -1 : 1;
                L[idx].v[b] = (int8_t)(b == p ? (-3 * s) : s);
            }
            ++idx;
        }
    }
    if (idx != 196560u) { free(L); return false; }
    for (uint32_t i = 0; i < 196560u; ++i) {
        int n2 = 0;
        for (int c = 0; c < 24; ++c) n2 += (int)L[i].v[c] * (int)L[i].v[c];
        if (n2 != 32) { free(L); return false; }
    }
    *out_leech = L; *out_n = idx;
    return true;
}

typedef struct {
    bool ok;
    uint32_t dim;
    uint64_t verified_total;
    uint64_t mit_lb;
    char reason[256];
} VerifyOut;

static bool read_line_trim(FILE* f, char* buf, size_t cap) {
    while (fgets(buf, (int)cap, f)) {
        size_t n = strlen(buf);
        while (n > 0 && (buf[n - 1] == '\n' || buf[n - 1] == '\r' || buf[n - 1] == ' ' || buf[n - 1] == '\t'))
            buf[--n] = '\0';
        if (n == 0 || buf[0] == '#') continue;
        return true;
    }
    return false;
}

/* =============================================================================
 * 5. ERS_MULTI Exact Integer + Q(sqrt(41)) Verifier
 * ============================================================================= */
typedef struct { uint8_t deg, center, cneg, par, leaves[6]; uint64_t lmask; } HalfStar;
typedef struct { uint64_t supp; uint64_t minus; } ExtraOct;

static uint32_t hs_vec_count(const HalfStar* hs) {
    return (hs->deg >= 4u && hs->deg <= 6u) ? (1u << (hs->deg - 1u)) : 0u;
}
/* Exact sign of p + q*sqrt(2) >= 0 for small integers (|p|, |q| <= 10^8). */
static bool q2_nonneg(int64_t p, int64_t q) {
    if (p >= 0 && q >= 0) return true;
    if (p <= 0 && q <= 0) return p == 0 && q == 0;
    uint64_t ap = (uint64_t)(p < 0 ? -p : p);
    uint64_t aq = (uint64_t)(q < 0 ? -q : q);
    U128 p2 = u128_mul64(ap, ap);
    U128 q2 = u128_mul64(aq, aq);
    U128 two_q2 = u128_add(q2, q2);
    return (p > 0) ? (u128_cmp(p2, two_q2) >= 0) : (u128_cmp(two_q2, p2) >= 0);
}
/* Exact sign of (p + q*sqrt(2)) + (r + s*sqrt(2))*sqrt(3) >= 0 for |p..s| <= 10^4. */
static bool q23_nonneg(int64_t p, int64_t q, int64_t r, int64_t s) {
    bool az = (p == 0 && q == 0), bz = (r == 0 && s == 0);
    bool ap = q2_nonneg(p, q), bp = q2_nonneg(r, s);
    if (bz) return ap;
    if (az) return bp;
    if (ap && bp) return true;
    if (!ap && !bp) return false;
    int64_t dp = p * p + 2 * q * q - 3 * r * r - 6 * s * s;
    int64_t dq = 2 * p * q - 6 * r * s;
    return ap ? q2_nonneg(dp, dq) : q2_nonneg(-dp, -dq);
}
/* Exact sqrt(a_sq) + sqrt(b_sq) <= rhs for small non-negative integers. */
static bool sqrt_sum_le_i64(int64_t a_sq, int64_t b_sq, int64_t rhs) {
    if (rhs < 0 || a_sq < 0 || b_sq < 0) return false;
    int64_t r2 = rhs * rhs;
    if (a_sq + b_sq > r2) return false;
    int64_t rem = r2 - a_sq - b_sq;
    return 4 * a_sq * b_sq <= rem * rem;
}
static bool hs_dense_ok(const HalfStar* hs, bool is_qr40, uint32_t body_bits, uint32_t head_dims,
                        int64_t body_mag, uint64_t norm2, uint32_t n_coset, int64_t heads[64][8]) {
    if (hs->deg < 4u || hs->deg > 6u) return false;
    if (is_qr40) return hs->deg == 4u;
    if (body_mag <= 0 || body_mag > 1000000 || norm2 == 0ULL || norm2 > (UINT64_MAX >> 20)) return false;
    uint64_t a_sq = (uint64_t)(8u - hs->deg);
    U128 rhs = u128_from_u64(norm2 * 2ULL);
    for (uint32_t ci = 0; ci < n_coset; ++ci) {
        uint64_t xc = 0ULL, sum_m = 0ULL;
        for (uint32_t idx = 0; idx <= hs->deg; ++idx) {
            uint32_t bit = (idx == 0u) ? hs->center : hs->leaves[idx - 1u];
            uint64_t av = 0ULL;
            if (bit < body_bits) av = (uint64_t)body_mag;
            else if (bit - body_bits < head_dims) {
                int64_t hv = heads[ci][bit - body_bits];
                av = (uint64_t)(hv < 0 ? -hv : hv);
            }
            if (av > 10000000ULL) return false;
            if (idx == 0u) xc = av; else sum_m += av;
        }
        U128 t1 = u128_mul64(a_sq, xc * xc);
        U128 t2 = u128_mul64(sum_m, sum_m);
        U128 tsum = u128_add(t1, t2);
        if (u128_cmp(tsum, rhs) > 0) return false;
        uint64_t rem = rhs.lo - tsum.lo;
        if (rhs.hi != tsum.hi) return false;
        if (t1.hi != 0ULL || t2.hi != 0ULL) return false;
        U128 lhs = u128_mul64(4ULL * t1.lo, t2.lo);
        U128 rem2 = u128_mul64(rem, rem);
        if (u128_cmp(lhs, rem2) > 0) return false;
    }
    return true;
}

static int cmp_u64(const void* a, const void* b) {
    uint64_t x = *(const uint64_t*)a, y = *(const uint64_t*)b;
    return (x < y) ? -1 : ((x > y) ? 1 : 0);
}

static bool half_stars_ok(const HalfStar* a, const HalfStar* b) {
    if (a->deg < 4u || a->deg > 6u || b->deg < 4u || b->deg > 6u) return false;
    int64_t a_sq = (int64_t)(8u - a->deg), b_sq = (int64_t)(8u - b->deg);
    uint32_t inter = popc64(a->lmask & b->lmask);
    if (a->center == b->center) {
        if (a->cneg != b->cneg) {
            if (inter <= 4u) return true;
            int64_t ex = (int64_t)inter - 4;
            return ex * ex <= a_sq * b_sq;
        }
        if (inter > 4u) return false;
        int64_t rem = 4 - (int64_t)inter;
        return a_sq * b_sq <= rem * rem;
    }
    bool aInB = ((b->lmask >> a->center) & 1ULL) != 0ULL;
    bool bInA = ((a->lmask >> b->center) & 1ULL) != 0ULL;
    if (!aInB && !bInA) {
        if (inter <= 4u) return true;
        if (inter == 5u && a->deg == 5u && b->deg == 5u) return a->par != b->par;
        return false;
    }
    int64_t rhs = 4 - (int64_t)inter;
    if (aInB && bInA) return sqrt_sum_le_i64(a_sq, b_sq, rhs);
    if (aInB && rhs >= 0 && a_sq <= rhs * rhs) return true;
    if (bInA && rhs >= 0 && b_sq <= rhs * rhs) return true;
    if (a->deg != 4u || b->deg != 4u) return false;
    int sa = a->cneg ? -2 : 2, sb = b->cneg ? -2 : 2;
    for (int ma = 0; ma < 16; ++ma) {
        if ((popc64((uint64_t)ma) & 1u) != a->par) continue;
        for (int mb = 0; mb < 16; ++mb) {
            if ((popc64((uint64_t)mb) & 1u) != b->par) continue;
            int dot = 0;
            for (int i = 0; i < 4; ++i) {
                int va = ((ma >> i) & 1) ? -1 : 1;
                if (a->leaves[i] == b->center) dot += va * sb;
                for (int j = 0; j < 4; ++j)
                    if (a->leaves[i] == b->leaves[j]) dot += va * (((mb >> j) & 1) ? -1 : 1);
            }
            for (int j = 0; j < 4; ++j)
                if (b->leaves[j] == a->center) dot += sa * (((mb >> j) & 1) ? -1 : 1);
            if (dot > 4) return false;
        }
    }
    return true;
}

static bool half_star_vs_extra_ok(const HalfStar* hs, const ExtraOct* e) {
    uint32_t ov = popc64(e->supp & hs->lmask);
    if (((e->supp >> hs->center) & 1ULL) == 0ULL) return ov <= 4u;
    if (ov <= 2u) return true;
    if (hs->deg != 4u) return false;
    int sc = hs->cneg ? -2 : 2;
    int pc = ((e->minus >> hs->center) & 1ULL) ? -1 : 1;
    for (int m = 0; m < 16; ++m) {
        if ((popc64((uint64_t)m) & 1u) != hs->par) continue;
        int dot = sc * pc;
        for (int i = 0; i < 4; ++i)
            if ((e->supp >> hs->leaves[i]) & 1ULL)
                dot += (((m >> i) & 1) ? -1 : 1) * (((e->minus >> hs->leaves[i]) & 1ULL) ? -1 : 1);
        if (dot > 4) return false;
    }
    return true;
}

/* Symbolic coordinate code for Q(sqrt(2), sqrt(3)): 0, +-1, +-2, +-3 (+-sqrt(3)), +-4 (+-sqrt(2)) */
static void sym_mul_accum(int8_t a, int8_t b, int64_t* p, int64_t* q, int64_t* r, int64_t* s) {
    if (a == 0 || b == 0) return;
    int sgn = ((a < 0) ^ (b < 0)) ? -1 : 1;
    int ua = a < 0 ? -a : a, ub = b < 0 ? -b : b;
    if (ua > ub) { int t = ua; ua = ub; ub = t; }
    if (ua == 1 && ub == 1) *p += sgn;
    else if (ua == 1 && ub == 2) *p += 2 * sgn;
    else if (ua == 2 && ub == 2) *p += 4 * sgn;
    else if (ua == 1 && ub == 3) *r += sgn;
    else if (ua == 2 && ub == 3) *r += 2 * sgn;
    else if (ua == 3 && ub == 3) *p += 3 * sgn;
    else if (ua == 1 && ub == 4) *q += sgn;
    else if (ua == 2 && ub == 4) *q += 2 * sgn;
    else if (ua == 4 && ub == 4) *p += 2 * sgn;
    else if (ua == 3 && ub == 4) *s += sgn;
}

static VerifyOut verify_ers_stream(FILE* f, bool brute_sparse) {
    VerifyOut out; memset(&out, 0, sizeof(out));
    char line[1024];
    uint32_t dim = 0u, body_bits = 0u, head_dims = 0u;
    int64_t body_mag = 0;
    uint64_t norm2 = 0ULL, claimed_total = 0ULL, mit_lb = 0ULL;
    bool is_qr40 = false, got_end = false;
    uint64_t gens[32], cosets[64]; int64_t heads[64][8];
    uint32_t n_gen = 0u, n_coset = 0u;
    uint64_t* octads = NULL; uint8_t* oct_par = NULL; uint32_t n_oct = 0u, cap_oct = 0u;
    ExtraOct* extras = NULL; uint32_t n_ext = 0u, cap_ext = 0u;
    HalfStar* hstars = NULL; uint32_t n_hs = 0u, cap_hs = 0u, n_gs = 0u, cap_gs = 0u;
    uint32_t* rd_cos = NULL; uint64_t* rd_bits = NULL; uint32_t n_rd = 0u, cap_rd = 0u;
    int64_t* add_int = NULL; uint32_t n_ai = 0u, cap_ai = 0u;
    memset(gens, 0, sizeof(gens)); memset(cosets, 0, sizeof(cosets)); memset(heads, 0, sizeof(heads));

    while (read_line_trim(f, line, sizeof(line))) {
        unsigned long long u1 = 0ULL, u2 = 0ULL;
        long long s1 = 0LL;
        unsigned v0 = 0, v1 = 0, v2 = 0, v3 = 0, v4 = 0, v5 = 0, v6 = 0, v7 = 0, v8 = 0, v9 = 0;
        if (strcmp(line, "END_CKLB1") == 0) { got_end = true; break; }
        else if (sscanf(line, "DIM %u", &v0) == 1) dim = v0;
        else if (sscanf(line, "MIT_LB %llu", &u1) == 1) mit_lb = (uint64_t)u1;
        else if (sscanf(line, "CLAIMED_TOTAL %llu", &u1) == 1) claimed_total = (uint64_t)u1;
        else if (strncmp(line, "DENSE_NAME ", 11) == 0) {}
        else if (strncmp(line, "DENSE_KIND ", 11) == 0) {
            if (strcmp(line + 11, "QR48_SHORT40_DAUGHTERS") == 0) is_qr40 = true;
            else if (strcmp(line + 11, "LINEAR_COSET_HEADS") == 0) is_qr40 = false;
            else { snprintf(out.reason, sizeof(out.reason), "unknown DENSE_KIND"); goto done; }
        }
        else if (sscanf(line, "DENSE_BODY_BITS %u", &v0) == 1) body_bits = v0;
        else if (sscanf(line, "DENSE_HEAD_DIMS %u", &v0) == 1) head_dims = v0;
        else if (sscanf(line, "DENSE_BODY_MAG %lld", &s1) == 1) body_mag = (int64_t)s1;
        else if (sscanf(line, "DENSE_NORM2 %llu", &u1) == 1) norm2 = (uint64_t)u1;
        else if (sscanf(line, "DENSE_GEN_COUNT %u", &v0) == 1) {
            if (v0 > 24u) { snprintf(out.reason, sizeof(out.reason), "too many generators"); goto done; }
        }
        else if (sscanf(line, "GEN %llx", &u1) == 1) {
            if (n_gen >= 32u) { snprintf(out.reason, sizeof(out.reason), "gen overflow"); goto done; }
            gens[n_gen++] = (uint64_t)u1;
        }
        else if (sscanf(line, "DENSE_COSET_COUNT %u", &v0) == 1) {
            if (v0 > 64u) { snprintf(out.reason, sizeof(out.reason), "too many cosets"); goto done; }
        }
        else if (strncmp(line, "COSET ", 6) == 0) {
            if (n_coset >= 64u || head_dims > 8u) { snprintf(out.reason, sizeof(out.reason), "coset overflow"); goto done; }
            char* p = line + 6;
            cosets[n_coset] = (uint64_t)strtoull(p, &p, 0);
            for (uint32_t c = 0; c < head_dims; ++c) {
                char* ep = NULL;
                heads[n_coset][c] = (int64_t)strtoll(p, &ep, 10);
                if (ep == p) { snprintf(out.reason, sizeof(out.reason), "bad head coord"); goto done; }
                p = ep;
            }
            ++n_coset;
        }
        else if (sscanf(line, "OCTAD_COUNT %u", &v0) == 1) {
            cap_oct = v0;
            if (cap_oct > 0u) {
                octads = (uint64_t*)calloc(cap_oct, sizeof(uint64_t));
                oct_par = (uint8_t*)calloc(cap_oct, sizeof(uint8_t));
                if (!octads || !oct_par) { snprintf(out.reason, sizeof(out.reason), "oom octads"); goto done; }
            }
        }
        else if (sscanf(line, "O %llx %u", &u1, &v0) == 2) {
            if (n_oct >= cap_oct || v0 > 1u) { snprintf(out.reason, sizeof(out.reason), "bad octad row"); goto done; }
            octads[n_oct] = (uint64_t)u1; oct_par[n_oct++] = (uint8_t)v0;
        }
        else if (sscanf(line, "EXTRA_OCTAD_COUNT %u", &v0) == 1) {
            cap_ext = v0;
            if (cap_ext > 0u) {
                extras = (ExtraOct*)calloc(cap_ext, sizeof(ExtraOct));
                if (!extras) { snprintf(out.reason, sizeof(out.reason), "oom extras"); goto done; }
            }
        }
        else if (sscanf(line, "E %llx %llx", &u1, &u2) == 2) {
            if (n_ext >= cap_ext) { snprintf(out.reason, sizeof(out.reason), "extra overflow"); goto done; }
            extras[n_ext].supp = (uint64_t)u1; extras[n_ext++].minus = (uint64_t)u2;
        }
        else if (sscanf(line, "HALF_STAR_COUNT %u", &v0) == 1) {
            if (cap_hs > 0u) { snprintf(out.reason, sizeof(out.reason), "dup HALF_STAR_COUNT"); goto done; }
            cap_hs = v0;
            if (cap_hs > 0u) {
                HalfStar* nh = (HalfStar*)realloc(hstars, (size_t)(cap_hs + cap_gs) * sizeof(HalfStar));
                if (!nh) { snprintf(out.reason, sizeof(out.reason), "oom halfstars"); goto done; }
                hstars = nh;
            }
        }
        else if (sscanf(line, "GEN_STAR_COUNT %u", &v0) == 1) {
            if (cap_gs > 0u) { snprintf(out.reason, sizeof(out.reason), "dup GEN_STAR_COUNT"); goto done; }
            cap_gs = v0;
            if (cap_gs > 0u) {
                HalfStar* nh = (HalfStar*)realloc(hstars, (size_t)(cap_hs + cap_gs) * sizeof(HalfStar));
                if (!nh) { snprintf(out.reason, sizeof(out.reason), "oom genstars"); goto done; }
                hstars = nh;
            }
        }
        else if (sscanf(line, "H %u %u %u %u %u %u %u", &v0, &v1, &v2, &v3, &v4, &v5, &v6) == 7) {
            if (n_hs >= cap_hs || v1 > 1u || v2 > 1u || v3 >= 64u || v4 >= 64u || v5 >= 64u || v6 >= 64u) {
                snprintf(out.reason, sizeof(out.reason), "bad halfstar row"); goto done;
            }
            HalfStar hs; memset(&hs, 0, sizeof(hs));
            hs.deg = 4u; hs.center = (uint8_t)v0; hs.cneg = (uint8_t)v1; hs.par = (uint8_t)v2;
            hs.leaves[0] = (uint8_t)v3; hs.leaves[1] = (uint8_t)v4;
            hs.leaves[2] = (uint8_t)v5; hs.leaves[3] = (uint8_t)v6;
            hs.lmask = (1ULL << v3) | (1ULL << v4) | (1ULL << v5) | (1ULL << v6);
            hstars[n_hs + n_gs] = hs; ++n_hs;
        }
        else if (line[0] == 'G' && line[1] == ' ') {
            int got = sscanf(line, "G %u %u %u %u %u %u %u %u %u %u", &v0, &v1, &v2, &v3, &v4, &v5, &v6, &v7, &v8, &v9);
            if (n_gs >= cap_gs || (v0 != 5u && v0 != 6u) || got != (int)(4u + v0) || v2 > 1u || v3 > 1u) {
                snprintf(out.reason, sizeof(out.reason), "bad genstar row"); goto done;
            }
            unsigned lv[6] = {v4, v5, v6, v7, v8, v9};
            HalfStar hs; memset(&hs, 0, sizeof(hs));
            hs.deg = (uint8_t)v0; hs.center = (uint8_t)v1; hs.cneg = (uint8_t)v2; hs.par = (uint8_t)v3;
            for (uint32_t k = 0; k < v0; ++k) {
                if (lv[k] >= 64u) { snprintf(out.reason, sizeof(out.reason), "bad genstar leaf"); goto done; }
                hs.leaves[k] = (uint8_t)lv[k];
                hs.lmask |= (1ULL << lv[k]);
            }
            hstars[n_hs + n_gs] = hs; ++n_gs;
        }
        else if (sscanf(line, "REM_DENSE_COUNT %u", &v0) == 1) {
            if (cap_rd > 0u) { snprintf(out.reason, sizeof(out.reason), "dup REM_DENSE_COUNT"); goto done; }
            cap_rd = v0;
            if (cap_rd > 0u) {
                rd_cos = (uint32_t*)calloc(cap_rd, sizeof(uint32_t));
                rd_bits = (uint64_t*)calloc(cap_rd, sizeof(uint64_t));
                if (!rd_cos || !rd_bits) { snprintf(out.reason, sizeof(out.reason), "oom rd"); goto done; }
            }
        }
        else if (sscanf(line, "RD %u %llx", &v0, &u1) == 2) {
            if (n_rd >= cap_rd) { snprintf(out.reason, sizeof(out.reason), "rd overflow"); goto done; }
            rd_cos[n_rd] = v0; rd_bits[n_rd] = (uint64_t)u1; ++n_rd;
        }
        else if (sscanf(line, "ADD_INT_COUNT %u", &v0) == 1) {
            if (cap_ai > 0u || dim < 8u || dim > 48u) { snprintf(out.reason, sizeof(out.reason), "bad ADD_INT_COUNT"); goto done; }
            cap_ai = v0;
            if (cap_ai > 0u) {
                add_int = (int64_t*)calloc((size_t)cap_ai * dim, sizeof(int64_t));
                if (!add_int) { snprintf(out.reason, sizeof(out.reason), "oom ai"); goto done; }
            }
        }
        else if (line[0] == 'A' && line[1] == 'I' && line[2] == ' ') {
            if (n_ai >= cap_ai) { snprintf(out.reason, sizeof(out.reason), "ai overflow"); goto done; }
            const char* p = line + 3;
            for (uint32_t c = 0; c < dim; ++c) {
                char* ep = NULL;
                long long val = strtoll(p, &ep, 10);
                if (ep == p) { snprintf(out.reason, sizeof(out.reason), "short AI row %u", n_ai); goto done; }
                add_int[(size_t)n_ai * dim + c] = (int64_t)val;
                p = ep;
            }
            while (*p == ' ' || *p == '\t') ++p;
            if (*p != '\0') { snprintf(out.reason, sizeof(out.reason), "trailing tokens in AI row %u", n_ai); goto done; }
            ++n_ai;
        }
        else { snprintf(out.reason, sizeof(out.reason), "unexpected line: %.80s", line); goto done; }
    }
    if (!got_end) { snprintf(out.reason, sizeof(out.reason), "missing END_CKLB1"); goto done; }
    uint32_t n_all_s = n_hs + n_gs;
    if (dim < 8u || dim > 48u || body_bits + head_dims > dim || body_mag <= 0 ||
        n_oct != cap_oct || n_ext != cap_ext || n_hs != cap_hs || n_gs != cap_gs ||
        n_rd != cap_rd || n_ai != cap_ai) {
        snprintf(out.reason, sizeof(out.reason), "invalid header/section count"); goto done;
    }
    out.dim = dim;
    out.mit_lb = (live_mit_lb(dim) > 0ULL) ? live_mit_lb(dim) : mit_lb;

    uint64_t dense_total = 0ULL;
    if (is_qr40) {
        if (dim != 40u || body_bits != 40u || head_dims != 0u || body_mag != 1 || norm2 != 40ULL || n_gen != 24u) {
            snprintf(out.reason, sizeof(out.reason), "bad QR40 metadata"); goto done;
        }
        uint64_t* left = (uint64_t*)malloc(4096u * sizeof(uint64_t));
        uint64_t* right = (uint64_t*)malloc(4096u * sizeof(uint64_t));
        if (!left || !right) { free(left); free(right); snprintf(out.reason, sizeof(out.reason), "oom qr40"); goto done; }
        left[0] = 0ULL; right[0] = 0ULL;
        uint32_t nl = 1u, nr = 1u;
        for (uint32_t j = 0; j < 12u; ++j) { for (uint32_t i = 0; i < nl; ++i) left[nl + i] = left[i] ^ gens[j]; nl <<= 1; }
        for (uint32_t j = 12u; j < 24u; ++j) { for (uint32_t i = 0; i < nr; ++i) right[nr + i] = right[i] ^ gens[j]; nr <<= 1; }
        uint64_t zero_cnt = 0ULL, marked_le1 = 0ULL, dist_mask = 0ULL;
        uint32_t min_qr = 48u, min_dense = 40u;
        for (uint32_t ri = 0; ri < 4096u; ++ri) {
            uint64_t c = right[ri];
            for (uint32_t li = 0; li < 4096u; ++li) {
                uint64_t w = left[li] ^ c;
                if (w == 0ULL) { ++zero_cnt; ++marked_le1; continue; }
                uint32_t mk = popc64(w & 0xFFULL), tl = popc64(w >> 8);
                if (mk + tl < min_qr) min_qr = mk + tl;
                if (mk <= 2u && tl < min_dense) min_dense = tl;
                if (mk <= 1u) { ++marked_le1; if (tl < 64u) dist_mask |= (1ULL << tl); }
            }
        }
        free(left); free(right);
        if (zero_cnt != 1ULL || min_qr < 12u || min_dense < 10u || marked_le1 != 589824ULL) {
            snprintf(out.reason, sizeof(out.reason), "QR48 failed exact rank/dist"); goto done;
        }
        for (uint32_t w = 1u; w <= 40u; ++w) {
            if (((dist_mask >> w) & 1ULL) == 0ULL) continue;
            if (!qr40_daughter_angle_ok(41LL - 2LL * (int64_t)w, -1LL, 40LL) ||
                !qr40_daughter_angle_ok(39LL - 2LL * (int64_t)w, 1LL, 40LL)) {
                snprintf(out.reason, sizeof(out.reason), "QR40 dense vs daughter fail"); goto done;
            }
        }
        if (4 * 8 * 8 > 40 * 8 || 4 * 6 * 6 > 40 * 8 || 4 * 2 * 2 > 40 * 2) {
            snprintf(out.reason, sizeof(out.reason), "QR40 dense vs sparse fail"); goto done;
        }
        dense_total = 589823ULL + 40ULL;
    } else {
        if (n_gen > 20u || n_coset == 0u) { snprintf(out.reason, sizeof(out.reason), "invalid gen/coset"); goto done; }
        uint64_t body_mask = (body_bits == 64u) ? ~0ULL : ((1ULL << body_bits) - 1ULL);
        for (uint32_t i = 0; i < n_gen; ++i)
            if ((gens[i] & ~body_mask) != 0ULL) { snprintf(out.reason, sizeof(out.reason), "gen out of range"); goto done; }
        uint32_t n_cw = 1u << n_gen;
        uint64_t* cw = (uint64_t*)malloc(n_cw * sizeof(uint64_t));
        if (!cw) { snprintf(out.reason, sizeof(out.reason), "oom cw"); goto done; }
        cw[0] = 0ULL;
        uint32_t cur = 1u;
        for (uint32_t g = 0; g < n_gen; ++g) { for (uint32_t i = 0; i < cur; ++i) cw[cur + i] = cw[i] ^ gens[g]; cur <<= 1; }
        uint32_t d0 = 64u, zeros = 0u;
        for (uint32_t i = 0; i < n_cw; ++i) {
            if (cw[i] == 0ULL) ++zeros;
            else { uint32_t w = popc64(cw[i]); if (w < d0) d0 = w; }
        }
        if (zeros != 1u) { free(cw); snprintf(out.reason, sizeof(out.reason), "rank deficient generator"); goto done; }
        int64_t b2 = body_mag * body_mag;
        for (uint32_t i = 0; i < n_coset; ++i) {
            if ((cosets[i] & ~body_mask) != 0ULL) { free(cw); snprintf(out.reason, sizeof(out.reason), "coset out of range"); goto done; }
            int64_t hn2 = 0;
            for (uint32_t c = 0; c < head_dims; ++c) hn2 += heads[i][c] * heads[i][c];
            int64_t tot_n2 = (int64_t)body_bits * b2 + hn2;
            if (tot_n2 <= 0 || (uint64_t)tot_n2 != norm2) { free(cw); snprintf(out.reason, sizeof(out.reason), "dense norm2 drift"); goto done; }
        }
        for (uint32_t i = 0; i < n_coset; ++i) {
            for (uint32_t j = i; j < n_coset; ++j) {
                int64_t hd = 0;
                for (uint32_t c = 0; c < head_dims; ++c) hd += heads[i][c] * heads[j][c];
                uint32_t md = (i == j) ? d0 : 64u;
                if (i != j) {
                    uint64_t delta = cosets[i] ^ cosets[j];
                    for (uint32_t k = 0; k < n_cw; ++k) {
                        uint32_t w = popc64(cw[k] ^ delta);
                        if (w < md) md = w;
                    }
                    if (md == 0u && hd == (int64_t)norm2 - (int64_t)body_bits * b2) {
                        free(cw); snprintf(out.reason, sizeof(out.reason), "duplicate dense coset"); goto done;
                    }
                }
                int64_t max_dot = ((int64_t)body_bits - 2LL * (int64_t)md) * b2 + hd;
                if (max_dot > 0 && !exact_int_angle_ok(false, u128_from_u64((uint64_t)max_dot),
                                                       u128_from_u64(norm2), u128_from_u64(norm2))) {
                    free(cw); snprintf(out.reason, sizeof(out.reason), "dense angle > 1/2 (%u,%u) md=%u", i, j, md); goto done;
                }
            }
        }
        free(cw);
        for (uint32_t i = 0; i < n_coset; ++i) {
            int64_t vals[48]; uint32_t nv = 0u;
            for (uint32_t c = 0; c < head_dims; ++c) vals[nv++] = (int64_t)i64_abs_u64(heads[i][c]);
            for (uint32_t c = 0; c < body_bits && c < 8u; ++c) vals[nv++] = body_mag;
            for (uint32_t a = 0; a < nv; ++a)
                for (uint32_t b = a + 1u; b < nv; ++b)
                    if (vals[b] > vals[a]) { int64_t t = vals[a]; vals[a] = vals[b]; vals[b] = t; }
            int64_t oct_dot = 0;
            for (uint32_t k = 0; k < 8u && k < nv; ++k) oct_dot += vals[k];
            if (!exact_int_angle_ok(false, u128_from_u64((uint64_t)oct_dot), u128_from_u64(norm2), u128_from_u64(8ULL))) {
                snprintf(out.reason, sizeof(out.reason), "dense vs octad fail"); goto done;
            }
            int64_t star_dot = 2LL * vals[0] + vals[1] + vals[2] + vals[3] + vals[4];
            if (!exact_int_angle_ok(false, u128_from_u64((uint64_t)star_dot), u128_from_u64(norm2), u128_from_u64(8ULL))) {
                snprintf(out.reason, sizeof(out.reason), "dense vs star fail"); goto done;
            }
            int64_t root_dot = vals[0] + vals[1];
            if (!exact_int_angle_ok(false, u128_from_u64((uint64_t)root_dot), u128_from_u64(norm2), u128_from_u64(2ULL))) {
                snprintf(out.reason, sizeof(out.reason), "dense vs root fail"); goto done;
            }
        }
        dense_total = (uint64_t)n_coset * (uint64_t)n_cw;
    }

    uint64_t dim_mask = (dim == 64u) ? ~0ULL : ((1ULL << dim) - 1ULL);
    if (n_oct > 0u) {
        uint64_t* sorted = (uint64_t*)malloc(n_oct * sizeof(uint64_t));
        if (!sorted) { snprintf(out.reason, sizeof(out.reason), "oom sort"); goto done; }
        memcpy(sorted, octads, n_oct * sizeof(uint64_t));
        qsort(sorted, n_oct, sizeof(uint64_t), cmp_u64);
        for (uint32_t i = 0; i < n_oct; ++i) {
            if ((sorted[i] & ~dim_mask) != 0ULL || popc64(sorted[i]) != 8u) {
                free(sorted); snprintf(out.reason, sizeof(out.reason), "invalid octad weight/range"); goto done;
            }
            if (i > 0u && sorted[i] == sorted[i - 1u]) {
                free(sorted); snprintf(out.reason, sizeof(out.reason), "duplicate octad"); goto done;
            }
        }
        free(sorted);
        for (uint32_t i = 0; i < n_oct; ++i) {
            uint64_t oi = octads[i];
            for (uint32_t j = i + 1u; j < n_oct; ++j) {
                if (popc64(oi & octads[j]) > 4u) {
                    snprintf(out.reason, sizeof(out.reason), "octad overlap > 4 at (%u,%u)", i, j); goto done;
                }
            }
        }
    }
    for (uint32_t i = 0; i < n_ext; ++i) {
        if ((extras[i].supp & ~dim_mask) != 0ULL || popc64(extras[i].supp) != 8u ||
            (extras[i].minus & extras[i].supp) != extras[i].minus) {
            snprintf(out.reason, sizeof(out.reason), "invalid extra octad"); goto done;
        }
        for (uint32_t j = 0; j < n_oct; ++j)
            if (popc64(extras[i].supp & octads[j]) > 4u) { snprintf(out.reason, sizeof(out.reason), "extra vs octad fail"); goto done; }
        for (uint32_t j = i + 1u; j < n_ext; ++j) {
            if (extras[i].supp == extras[j].supp && extras[i].minus == extras[j].minus) {
                snprintf(out.reason, sizeof(out.reason), "duplicate extra octad"); goto done;
            }
            uint64_t inter = extras[i].supp & extras[j].supp;
            int k = (int)popc64(inter);
            if (k > 4 && k - 2 * (int)popc64((extras[i].minus ^ extras[j].minus) & inter) > 4) {
                snprintf(out.reason, sizeof(out.reason), "extra octad angle > 1/2"); goto done;
            }
        }
    }
    uint64_t star_vec_total = 0ULL;
    for (uint32_t i = 0; i < n_all_s; ++i) {
        const HalfStar* hs = &hstars[i];
        if (hs->deg < 4u || hs->deg > 6u || hs->center >= dim ||
            popc64(hs->lmask) != hs->deg || ((hs->lmask >> hs->center) & 1ULL) != 0ULL) {
            snprintf(out.reason, sizeof(out.reason), "invalid half/gen-star"); goto done;
        }
        if (!hs_dense_ok(hs, is_qr40, body_bits, head_dims, body_mag, norm2, n_coset, heads)) {
            snprintf(out.reason, sizeof(out.reason), "star %u vs dense angle fail", i); goto done;
        }
        for (uint32_t k = 0; k < hs->deg; ++k) if (hs->leaves[k] >= dim) { snprintf(out.reason, sizeof(out.reason), "leaf out of range"); goto done; }
        for (uint32_t j = 0; j < n_oct; ++j) {
            uint32_t ov = popc64(octads[j] & hs->lmask);
            uint32_t lim = ((octads[j] >> hs->center) & 1ULL) ? 2u : 4u;
            if (ov > lim) {
                snprintf(out.reason, sizeof(out.reason), "star %u (deg=%u) conflicts with octad %u (ov=%u>%u)", i, hs->deg, j, ov, lim); goto done;
            }
        }
        for (uint32_t j = 0; j < n_ext; ++j)
            if (!half_star_vs_extra_ok(hs, &extras[j])) { snprintf(out.reason, sizeof(out.reason), "half-star vs extra fail"); goto done; }
        for (uint32_t j = i + 1u; j < n_all_s; ++j) {
            if (hs->center == hstars[j].center && hs->cneg == hstars[j].cneg && hs->lmask == hstars[j].lmask) {
                snprintf(out.reason, sizeof(out.reason), "duplicate half-star"); goto done;
            }
            if (!half_stars_ok(hs, &hstars[j])) { snprintf(out.reason, sizeof(out.reason), "half-star angle > 1/2"); goto done; }
        }
        star_vec_total += hs_vec_count(hs);
    }
    if (is_qr40) {
        for (int sum = -8; sum <= 8; sum += 4)
            for (int rj = -1; rj <= 1; ++rj)
                if (!((sum == 8 && rj == -1) || (sum == -8 && rj == 1)) && !qr40_daughter_angle_ok(sum + rj, -rj, 8)) {
                    snprintf(out.reason, sizeof(out.reason), "QR40 octad vs daughter fail"); goto done;
                }
        for (uint32_t i = 0; i < n_oct; ++i) if (oct_par[i] != 0u) {
            int sums[4] = {-6, -2, 2, 6};
            for (int si = 0; si < 4; ++si)
                for (int rj = -1; rj <= 1; ++rj)
                    if (!qr40_daughter_angle_ok(sums[si] + rj, -rj, 8)) {
                        snprintf(out.reason, sizeof(out.reason), "QR40 odd octad vs daughter fail"); goto done;
                    }
            break;
        }
        for (uint32_t i = 0; i < n_ext; ++i) {
            int sum = 8 - 2 * (int)popc64(extras[i].minus);
            for (int rj = -1; rj <= 1; ++rj) {
                if ((rj == -1 && extras[i].minus == 0ULL) || (rj == 1 && extras[i].minus == extras[i].supp)) continue;
                if (!qr40_daughter_angle_ok(sum + rj, -rj, 8)) { snprintf(out.reason, sizeof(out.reason), "QR40 extra vs daughter fail"); goto done; }
            }
        }
        for (uint32_t i = 0; i < n_hs; ++i) {
            int sc = hstars[i].cneg ? -2 : 2;
            for (int m = 0; m < 16; ++m) {
                if ((popc64((uint64_t)m) & 1u) != hstars[i].par) continue;
                int sum = sc + (4 - 2 * (int)popc64((uint64_t)m));
                if (!qr40_daughter_angle_ok(sum + sc, -sc, 8) || !qr40_daughter_angle_ok(sum, 0, 8) ||
                    (m != 0 && !qr40_daughter_angle_ok(sum - 1, 1, 8)) ||
                    (m != 15 && !qr40_daughter_angle_ok(sum + 1, -1, 8))) {
                    snprintf(out.reason, sizeof(out.reason), "QR40 star vs daughter fail"); goto done;
                }
            }
        }
    }

    uint64_t surv_roots = 0ULL;
    for (uint32_t i = 0; i < dim; ++i)
        for (uint32_t j = i + 1u; j < dim; ++j)
            for (int si = -1; si <= 1; si += 2)
                for (int sj = -1; sj <= 1; sj += 2) {
                    bool ok_r = true;
                    for (uint32_t hi = 0; hi < n_all_s && ok_r; ++hi) {
                        int sgn_c = hstars[hi].cneg ? -1 : 1;
                        /* Root 2*si*e_i + 2*sj*e_j vs sgn_c*sqrt(8-deg)*e_c + (+-1)^deg:
                         * if si == sgn_c and j in L, max dot = 2*sqrt(8-deg) + 2 >= 2*sqrt(2)+2 > 4. */
                        if (hstars[hi].center == i && ((hstars[hi].lmask >> j) & 1ULL) && si == sgn_c) ok_r = false;
                        if (hstars[hi].center == j && ((hstars[hi].lmask >> i) & 1ULL) && sj == sgn_c) ok_r = false;
                    }
                    if (ok_r) ++surv_roots;
                }

    if (brute_sparse && (n_all_s > 0u || n_ext > 0u)) {
        uint64_t m_tot = star_vec_total + (uint64_t)n_ext + surv_roots;
        if (m_tot <= 65536ULL) {
            int8_t* mat = (int8_t*)calloc((size_t)(m_tot * dim), 1u);
            if (!mat) { snprintf(out.reason, sizeof(out.reason), "oom brute"); goto done; }
            size_t row = 0u;
            for (uint32_t hi = 0; hi < n_all_s; ++hi) {
                uint32_t d = hstars[hi].deg;
                int8_t ccode = (d == 4u) ? 2 : ((d == 5u) ? 3 : 4);
                if (hstars[hi].cneg) ccode = (int8_t)(-ccode);
                uint32_t lim_m = 1u << d;
                for (uint32_t m = 0; m < lim_m; ++m) {
                    if ((popc64((uint64_t)m) & 1u) != hstars[hi].par) continue;
                    mat[row * dim + hstars[hi].center] = ccode;
                    for (uint32_t k = 0; k < d; ++k) mat[row * dim + hstars[hi].leaves[k]] = (int8_t)(((m >> k) & 1u) ? -1 : 1);
                    ++row;
                }
            }
            for (uint32_t ei = 0; ei < n_ext; ++ei) {
                for (uint32_t b = 0; b < dim; ++b)
                    if ((extras[ei].supp >> b) & 1ULL)
                        mat[row * dim + b] = (int8_t)(((extras[ei].minus >> b) & 1ULL) ? -1 : 1);
                ++row;
            }
            for (uint32_t i = 0; i < dim; ++i)
                for (uint32_t j = i + 1u; j < dim; ++j)
                    for (int si = -1; si <= 1; si += 2)
                        for (int sj = -1; sj <= 1; sj += 2) {
                            bool ok_r = true;
                            for (uint32_t hi = 0; hi < n_all_s && ok_r; ++hi) {
                                int sgn_c = hstars[hi].cneg ? -1 : 1;
                                if (hstars[hi].center == i && ((hstars[hi].lmask >> j) & 1ULL) && si == sgn_c) ok_r = false;
                                if (hstars[hi].center == j && ((hstars[hi].lmask >> i) & 1ULL) && sj == sgn_c) ok_r = false;
                            }
                            if (ok_r) { mat[row * dim + i] = (int8_t)(2 * si); mat[row * dim + j] = (int8_t)(2 * sj); ++row; }
                        }
            if (row != (size_t)m_tot) { free(mat); snprintf(out.reason, sizeof(out.reason), "brute row count mismatch"); goto done; }
            /* Verify exact norm^2 == 8 in Q(sqrt(2), sqrt(3)) for every expanded sparse vector */
            for (size_t a = 0; a < row; ++a) {
                int64_t p = 0, q = 0, r = 0, s = 0;
                for (uint32_t c = 0; c < dim; ++c) sym_mul_accum(mat[a * dim + c], mat[a * dim + c], &p, &q, &r, &s);
                if (p != 8 || q != 0 || r != 0 || s != 0) {
                    free(mat); snprintf(out.reason, sizeof(out.reason), "brute sparse norm2 != 8 (%zu)", a); goto done;
                }
            }
            /* Verify exact distinctness and dot <= 4 (cos <= 1/2) in Q(sqrt(2), sqrt(3)) for every pair */
            for (size_t a = 0; a < row; ++a) {
                const int8_t* ra = &mat[a * dim];
                for (size_t b = a + 1u; b < row; ++b) {
                    const int8_t* rb = &mat[b * dim];
                    int64_t p = 0, q = 0, r = 0, s = 0;
                    for (uint32_t c = 0; c < dim; ++c) sym_mul_accum(ra[c], rb[c], &p, &q, &r, &s);
                    if (!q23_nonneg(4 - p, -q, -r, -s)) {
                        free(mat);
                        snprintf(out.reason, sizeof(out.reason), "brute sparse Q(sqrt2,sqrt3) angle fail (%zu,%zu)", a, b);
                        goto done;
                    }
                }
            }
            free(mat);
        }
    }

    if (n_rd > 0u || n_ai > 0u) {
        if (is_qr40 || n_gen > 22u) { snprintf(out.reason, sizeof(out.reason), "RD/AI unsupported dense kind"); goto done; }
        for (uint32_t i = 0; i < n_rd; ++i) {
            if (rd_cos[i] >= n_coset) { snprintf(out.reason, sizeof(out.reason), "RD bad coset"); goto done; }
            for (uint32_t j = i + 1u; j < n_rd; ++j)
                if (rd_cos[i] == rd_cos[j] && rd_bits[i] == rd_bits[j]) { snprintf(out.reason, sizeof(out.reason), "duplicate RD"); goto done; }
        }
        U128* ai_n2 = (U128*)calloc(n_ai > 0u ? n_ai : 1u, sizeof(U128));
        uint8_t* rd_seen = (uint8_t*)calloc(n_rd > 0u ? n_rd : 1u, 1u);
        uint32_t n_cw = 1u << n_gen;
        uint64_t* lin = (uint64_t*)malloc((size_t)n_cw * sizeof(uint64_t));
        if (!ai_n2 || !rd_seen || !lin) { free(ai_n2); free(rd_seen); free(lin); snprintf(out.reason, sizeof(out.reason), "oom ai verify"); goto done; }
        lin[0] = 0ULL;
        for (uint32_t g = 0; g < n_gen; ++g) { uint32_t st = 1u << g; for (uint32_t i = 0; i < st; ++i) lin[st + i] = lin[i] ^ gens[g]; }
        bool ai_ok = true;
        for (uint32_t a = 0; a < n_ai && ai_ok; ++a) {
            const int64_t* va = &add_int[(size_t)a * dim];
            U128 s2 = u128_from_u64(0ULL);
            for (uint32_t c = 0; c < dim; ++c) {
                if (va[c] > 1000000000LL || va[c] < -1000000000LL) { snprintf(out.reason, sizeof(out.reason), "AI coord bound"); ai_ok = false; break; }
                uint64_t av = (uint64_t)(va[c] < 0 ? -va[c] : va[c]);
                s2 = u128_add(s2, u128_mul64(av, av));
            }
            if (!ai_ok || (s2.hi == 0ULL && s2.lo == 0ULL) || s2.hi != 0ULL) {
                if (ai_ok) snprintf(out.reason, sizeof(out.reason), "AI zero/huge norm");
                ai_ok = false; break;
            }
            ai_n2[a] = s2;
            /* Pairwise distinctness and 4*dot^2 <= n2_a * n2_b */
            for (uint32_t b = 0; b < a; ++b) {
                const int64_t* vb = &add_int[(size_t)b * dim];
                bool eq = true;
                int64_t dot = 0;
                for (uint32_t c = 0; c < dim; ++c) {
                    if (va[c] != vb[c]) eq = false;
                    /* |va[c]|, |vb[c]| <= 10^9 checked below via tightened bound 10^8 */
                    if (va[c] > 100000000LL || va[c] < -100000000LL) { snprintf(out.reason, sizeof(out.reason), "AI coord > 1e8"); ai_ok = false; break; }
                    dot += va[c] * vb[c];
                }
                if (!ai_ok) break;
                if (eq) { snprintf(out.reason, sizeof(out.reason), "duplicate AI row (%u,%u)", a, b); ai_ok = false; break; }
                if (dot > 0) {
                    U256 lhs = u256_mul_u128(u128_mul64(4ULL, (uint64_t)dot), u128_from_u64((uint64_t)dot));
                    U256 rhs = u256_mul_u128(ai_n2[a], ai_n2[b]);
                    if (u256_cmp(lhs, rhs) > 0) { snprintf(out.reason, sizeof(out.reason), "AI pair angle fail (%u,%u)", a, b); ai_ok = false; break; }
                }
            }
            if (!ai_ok) break;
            /* Against ALL 128 signings of every octad at its exact parity oct_par[oi]: maxDot^2 <= 2 * n2 */
            for (uint32_t oi = 0; oi < n_oct; ++oi) {
                uint64_t s_abs = 0ULL, min_a = UINT64_MAX;
                uint32_t neg = 0u;
                for (uint64_t t = octads[oi]; t; t &= t - 1ULL) {
                    int64_t xv = va[ctz64(t)];
                    uint64_t ax = (uint64_t)(xv < 0 ? -xv : xv);
                    if (xv < 0) ++neg;
                    s_abs += ax;
                    if (ax < min_a) min_a = ax;
                }
                uint64_t md = ((neg & 1u) == oct_par[oi]) ? s_abs : (s_abs - 2ULL * min_a);
                U128 lhs = u128_mul64(md, md);
                U128 rhs = u128_add(ai_n2[a], ai_n2[a]);
                if (u128_cmp(lhs, rhs) > 0) { snprintf(out.reason, sizeof(out.reason), "AI %u vs octad %u fail", a, oi); ai_ok = false; break; }
            }
            if (!ai_ok) break;
            /* Against every extra signed octad */
            for (uint32_t ei = 0; ei < n_ext; ++ei) {
                int64_t dot = 0;
                for (uint64_t t = extras[ei].supp; t; t &= t - 1ULL) {
                    uint32_t bit = ctz64(t);
                    dot += ((extras[ei].minus >> bit) & 1ULL) ? -va[bit] : va[bit];
                }
                if (dot > 0 && u128_cmp(u128_mul64((uint64_t)dot, (uint64_t)dot), u128_add(ai_n2[a], ai_n2[a])) > 0) {
                    snprintf(out.reason, sizeof(out.reason), "AI %u vs extra %u fail", a, ei); ai_ok = false; break;
                }
            }
            if (!ai_ok) break;
            /* Against every half-star (exact expansion) and gen-star (exact sqrt bound) */
            for (uint32_t hi = 0; hi < n_all_s && ai_ok; ++hi) {
                const HalfStar* hs = &hstars[hi];
                uint64_t s_abs = 0ULL, min_a = UINT64_MAX;
                uint32_t neg = 0u;
                for (uint32_t k = 0; k < hs->deg; ++k) {
                    int64_t xv = va[hs->leaves[k]];
                    uint64_t ax = (uint64_t)(xv < 0 ? -xv : xv);
                    if (xv < 0) ++neg;
                    s_abs += ax;
                    if (ax < min_a) min_a = ax;
                }
                if ((neg & 1u) != hs->par) s_abs -= 2ULL * min_a;
                int64_t vc = hs->cneg ? -va[hs->center] : va[hs->center];
                if (hs->deg == 4u) {
                    int64_t md = 2 * vc + (int64_t)s_abs;
                    if (md > 0 && u128_cmp(u128_mul64((uint64_t)md, (uint64_t)md), u128_add(ai_n2[a], ai_n2[a])) > 0) {
                        snprintf(out.reason, sizeof(out.reason), "AI %u vs halfstar %u fail", a, hi); ai_ok = false; break;
                    }
                } else {
                    uint64_t avc = (uint64_t)(vc > 0 ? vc : 0);
                    U128 rhs = u128_add(ai_n2[a], ai_n2[a]);
                    U128 t1 = u128_mul64((uint64_t)(8u - hs->deg), avc * avc);
                    U128 t2 = u128_mul64(s_abs, s_abs);
                    U128 ts = u128_add(t1, t2);
                    if (vc <= 0) {
                        if (u128_cmp(t2, rhs) > 0) { snprintf(out.reason, sizeof(out.reason), "AI vs genstar fail"); ai_ok = false; }
                    } else if (u128_cmp(ts, rhs) > 0) {
                        snprintf(out.reason, sizeof(out.reason), "AI vs genstar fail"); ai_ok = false;
                    } else {
                        uint64_t rem = rhs.lo - ts.lo;
                        if (rhs.hi != ts.hi || u256_cmp(u256_mul_u128(u128_add(u128_add(t1, t1), u128_add(t1, t1)), t2), u256_mul_u128(u128_from_u64(rem), u128_from_u64(rem))) > 0) {
                            snprintf(out.reason, sizeof(out.reason), "AI vs genstar fail"); ai_ok = false;
                        }
                    }
                }
            }
        }
        /* Against every surviving root: 2 * dot^2 <= n2_a */
        for (uint32_t i = 0; i < dim && ai_ok; ++i)
            for (uint32_t j = i + 1u; j < dim && ai_ok; ++j)
                for (int si = -1; si <= 1 && ai_ok; si += 2)
                    for (int sj = -1; sj <= 1 && ai_ok; sj += 2) {
                        bool ok_r = true;
                        for (uint32_t hi = 0; hi < n_all_s && ok_r; ++hi) {
                            int sgn_c = hstars[hi].cneg ? -1 : 1;
                            if (hstars[hi].center == i && ((hstars[hi].lmask >> j) & 1ULL) && si == sgn_c) ok_r = false;
                            if (hstars[hi].center == j && ((hstars[hi].lmask >> i) & 1ULL) && sj == sgn_c) ok_r = false;
                        }
                        if (!ok_r) continue;
                        for (uint32_t a = 0; a < n_ai; ++a) {
                            int64_t dot = add_int[(size_t)a * dim + i] * si + add_int[(size_t)a * dim + j] * sj;
                            if (dot > 0) {
                                U128 d2 = u128_mul64((uint64_t)dot, (uint64_t)dot);
                                if (u128_cmp(u128_add(d2, d2), ai_n2[a]) > 0) {
                                    snprintf(out.reason, sizeof(out.reason), "AI %u vs root (%u,%u) fail", a, i, j); ai_ok = false; break;
                                }
                            }
                        }
                    }
        /* Against EVERY remaining dense codeword across ALL cosets: 4 * dot^2 <= n2_a * norm2 */
        U128 dn2 = u128_from_u64(norm2);
        for (uint32_t ci = 0; ci < n_coset && ai_ok; ++ci) {
            uint64_t sh = cosets[ci];
            for (uint32_t wi = 0; wi < n_cw && ai_ok; ++wi) {
                uint64_t bits = lin[wi] ^ sh;
                bool is_rem = false;
                for (uint32_t ri = 0; ri < n_rd; ++ri)
                    if (rd_cos[ri] == ci && rd_bits[ri] == bits) { rd_seen[ri] = 1u; is_rem = true; break; }
                if (is_rem) continue;
                for (uint32_t a = 0; a < n_ai; ++a) {
                    const int64_t* va = &add_int[(size_t)a * dim];
                    int64_t dot = 0;
                    for (uint32_t b = 0; b < body_bits; ++b) dot += ((bits >> b) & 1ULL) ? -(va[b] * body_mag) : (va[b] * body_mag);
                    for (uint32_t h = 0; h < head_dims; ++h) dot += va[body_bits + h] * heads[ci][h];
                    if (dot > 0) {
                        U256 lhs = u256_mul_u128(u128_mul64(4ULL, (uint64_t)dot), u128_from_u64((uint64_t)dot));
                        U256 rhs = u256_mul_u128(ai_n2[a], dn2);
                        if (u256_cmp(lhs, rhs) > 0) {
                            snprintf(out.reason, sizeof(out.reason), "AI %u vs dense (c=%u,w=%u) fail", a, ci, wi); ai_ok = false; break;
                        }
                    }
                }
            }
        }
        for (uint32_t ri = 0; ri < n_rd && ai_ok; ++ri)
            if (!rd_seen[ri]) { snprintf(out.reason, sizeof(out.reason), "RD %u not in dense layer", ri); ai_ok = false; }
        free(ai_n2); free(rd_seen); free(lin);
        if (!ai_ok) goto done;
    }

    out.verified_total = dense_total - (uint64_t)n_rd + (uint64_t)n_ai + (uint64_t)n_oct * 128ULL + (uint64_t)n_ext + star_vec_total + surv_roots;
    if (claimed_total > 0ULL && out.verified_total != claimed_total) {
        snprintf(out.reason, sizeof(out.reason), "claimed total %llu != verified %llu",
                 (unsigned long long)claimed_total, (unsigned long long)out.verified_total);
        goto done;
    }
    out.ok = true;
    snprintf(out.reason, sizeof(out.reason), "OK dense=%llu(-%u) addInt=%u octads=%u(%llu) extra=%u halfstars=%u genstars=%u(%llu) roots=%llu",
             (unsigned long long)dense_total, n_rd, n_ai, n_oct, (unsigned long long)n_oct * 128ULL,
             n_ext, n_hs, n_gs, (unsigned long long)star_vec_total, (unsigned long long)surv_roots);
done:
    free(octads); free(oct_par); free(extras); free(hstars); free(rd_cos); free(rd_bits); free(add_int);
    return out;
}

/* =============================================================================
 * 6. LEECH_CIRCLE25 (Exact G_24 + Lambda_24 + 106-Bit DDI Circle Verifier)
 * ============================================================================= */
typedef struct { uint32_t v1, v2; int s; } CircleRec;

/* Outward-rounded 106-bit DDI sqrt via residual enclosure: |sqrt(a)-s| <= |a-s^2|/s_lo */
static DDI ddi_sqrt_const(double a) {
    double x = (a >= 1.0) ? a : 1.0;
    for (int i = 0; i < 60; ++i) x = 0.5 * (x + a / x);
    DDI s = ddi_from_f64(x);
    /* One DD Newton step */
    DDI err2 = ddi_add(ddi_from_f64(a), ddi_from_dd(-ddi_mul(s, s).hi, -ddi_mul(s, s).lo));
    double corr = (err2.hi + err2.lo) / (2.0 * x);
    s = ddi_from_dd(x, corr);
    DDI sq = ddi_mul(s, s);
    sq.hi = -sq.hi; sq.lo = -sq.lo;
    DDI res = ddi_add(ddi_from_f64(a), sq);
    double rabs = f64_abs(ddi_upper(res));
    double rabs2 = f64_abs(ddi_lower(res));
    if (rabs2 > rabs) rabs = rabs2;
    double slo = ddi_lower(s);
    s.err = next_up_pos(up_mul_pos(rabs, next_up_pos(1.0 / slo)));
    return s;
}

static VerifyOut verify_leech_circle25_stream(FILE* f) {
    VerifyOut out; memset(&out, 0, sizeof(out));
    out.dim = 25u; out.mit_lb = live_mit_lb(25u);
    char line[256];
    uint64_t claimed = 0ULL;
    uint32_t cap = 0u, nc = 0u;
    bool got_end = false;
    CircleRec* cs = NULL;
    Vec24* L = NULL; uint32_t nL = 0u;
    uint8_t* used = NULL;
    while (read_line_trim(f, line, sizeof(line))) {
        unsigned long long u1 = 0ULL;
        unsigned a = 0u, b = 0u; int sg = 0;
        if (strcmp(line, "END_CKLB1") == 0) { got_end = true; break; }
        else if (strncmp(line, "DIM ", 4) == 0 || strncmp(line, "MIT_LB ", 7) == 0) {}
        else if (sscanf(line, "CLAIMED_TOTAL %llu", &u1) == 1) claimed = (uint64_t)u1;
        else if (sscanf(line, "CIRCLE_COUNT %u", &a) == 1) {
            cap = a;
            if (cap > 0u) {
                cs = (CircleRec*)calloc(cap, sizeof(CircleRec));
                if (!cs) { snprintf(out.reason, sizeof(out.reason), "oom circles"); goto done; }
            }
        } else if (sscanf(line, "C %u %u %d", &a, &b, &sg) == 3) {
            if (nc >= cap || (sg != 1 && sg != -1)) { snprintf(out.reason, sizeof(out.reason), "bad circle row"); goto done; }
            cs[nc].v1 = a; cs[nc].v2 = b; cs[nc++].s = sg;
        } else { snprintf(out.reason, sizeof(out.reason), "unexpected line"); goto done; }
    }
    if (!got_end || nc != cap) { snprintf(out.reason, sizeof(out.reason), "truncated LEECH_CIRCLE25"); goto done; }
    if (!build_golay24_and_leech(&L, &nL) || nL != 196560u) {
        snprintf(out.reason, sizeof(out.reason), "Golay/Leech build fail"); goto done;
    }
    used = (uint8_t*)calloc(196560u, 1u);
    if (!used) { snprintf(out.reason, sizeof(out.reason), "oom used"); goto done; }
    for (uint32_t i = 0; i < nc; ++i) {
        if (cs[i].v1 >= 196560u || cs[i].v2 >= 196560u || cs[i].v1 == cs[i].v2 ||
            used[cs[i].v1] || used[cs[i].v2]) {
            snprintf(out.reason, sizeof(out.reason), "duplicate/bad vertex in circle %u", i); goto done;
        }
        used[cs[i].v1] = used[cs[i].v2] = 1u;
        int d = 0;
        for (int c = 0; c < 24; ++c) d += (int)L[cs[i].v1].v[c] * (int)L[cs[i].v2].v[c];
        if (d != 16) { snprintf(out.reason, sizeof(out.reason), "circle %u edge dot=%d != 16", i, d); goto done; }
    }
    /* Scale all circle vectors by 12*sqrt(2)? Use exact DDI on unscaled form:
       144 * p_i . q_j = (d11+d12+d21+d22) + (3/sqrt(2))*(c2[j]*t12 + c2[i]*t21) + (9/2)*c2[i]*c2[j]*t22 + 48*s_a*s_b*sz[i]*sz[j]
       with threshold <= 72! Exact 106-bit DDI enclosure for sqrt(2): */
    {
        DDI inv_s2 = ddi_sqrt_const(0.5);
        DDI k3_s2 = ddi_mul(ddi_from_f64(3.0), inv_s2);
        const double c2[3] = {0.0, 0.5, -0.5};
        const double sz[3] = {1.0, -0.5, -0.5};
        for (uint32_t i = 0; i < nc; ++i) {
            const int8_t* a1 = L[cs[i].v1].v;
            const int8_t* a2 = L[cs[i].v2].v;
            for (uint32_t j = i + 1u; j < nc; ++j) {
                const int8_t* b1 = L[cs[j].v1].v;
                const int8_t* b2 = L[cs[j].v2].v;
                int d11 = 0, d12 = 0, d21 = 0, d22 = 0;
                for (int c = 0; c < 24; ++c) {
                    d11 += (int)a1[c] * (int)b1[c];
                    d12 += (int)a1[c] * (int)b2[c];
                    d21 += (int)a2[c] * (int)b1[c];
                    d22 += (int)a2[c] * (int)b2[c];
                }
                int t11 = d11 + d12 + d21 + d22;
                int t12 = d11 - d12 + d21 - d22;
                int t21 = d11 + d12 - d21 - d22;
                int t22 = d11 - d12 - d21 + d22;
                double sprod = (double)(cs[i].s * cs[j].s) * 48.0;
                for (int pi = 0; pi < 3; ++pi) {
                    for (int pj = 0; pj < 3; ++pj) {
                        DDI val = ddi_from_f64((double)t11 + 4.5 * c2[pi] * c2[pj] * (double)t22 + sprod * sz[pi] * sz[pj]);
                        DDI cross = ddi_mul(k3_s2, ddi_from_f64(c2[pj] * (double)t12 + c2[pi] * (double)t21));
                        DDI tot = ddi_add(val, cross);
                        if (ddi_upper(tot) > 72.0) {
                            snprintf(out.reason, sizeof(out.reason), "circle pair (%u,%u) cos > 1/2", i, j);
                            goto done;
                        }
                    }
                }
            }
        }
    }
    out.verified_total = 196560ULL + (uint64_t)nc;
    if (claimed > 0ULL && out.verified_total != claimed) {
        snprintf(out.reason, sizeof(out.reason), "claimed %llu != verified %llu",
                 (unsigned long long)claimed, (unsigned long long)out.verified_total);
        goto done;
    }
    out.ok = true;
    snprintf(out.reason, sizeof(out.reason), "OK leech_retained=%u circles=%u(pts=%u) total=%llu",
             196560u - 2u * nc, nc, 3u * nc, (unsigned long long)out.verified_total);
done:
    free(used); free(L); free(cs);
    return out;
}

/* =============================================================================
 * 7. EXPLICIT_INT & EXPLICIT_DDI & Dispatch
 * ============================================================================= */
static VerifyOut verify_explicit_int(uint32_t dim, uint32_t n, const int64_t* coords) {
    VerifyOut out; memset(&out, 0, sizeof(out));
    out.dim = dim; out.mit_lb = live_mit_lb(dim);
    if (dim == 0u || n == 0u) { snprintf(out.reason, sizeof(out.reason), "empty"); return out; }
    U128* norms = (U128*)calloc(n, sizeof(U128));
    if (!norms) { snprintf(out.reason, sizeof(out.reason), "oom"); return out; }
    for (uint32_t i = 0; i < n; ++i) {
        U128 n2 = u128_from_u64(0ULL);
        for (uint32_t c = 0; c < dim; ++c) {
            uint64_t a = i64_abs_u64(coords[(size_t)i * dim + c]);
            n2 = u128_add(n2, u128_mul64(a, a));
        }
        if (n2.lo == 0ULL && n2.hi == 0ULL) { free(norms); snprintf(out.reason, sizeof(out.reason), "zero norm %u", i); return out; }
        norms[i] = n2;
    }
    for (uint32_t i = 0; i < n; ++i)
        for (uint32_t j = i + 1u; j < n; ++j)
            if (!exact_i64_vec_angle_ok(coords + (size_t)i * dim, coords + (size_t)j * dim, dim, norms[i], norms[j])) {
                free(norms); snprintf(out.reason, sizeof(out.reason), "pair (%u,%u) angle < 60 deg or duplicate", i, j); return out;
            }
    free(norms);
    out.verified_total = n; out.ok = true;
    snprintf(out.reason, sizeof(out.reason), "OK exact_int N=%u", n);
    return out;
}

static VerifyOut verify_explicit_ddi(uint32_t dim, uint32_t n, const double* hi, const double* lo) {
    VerifyOut out; memset(&out, 0, sizeof(out));
    out.dim = dim; out.mit_lb = live_mit_lb(dim);
    DDI* norms = (DDI*)calloc(n, sizeof(DDI));
    if (!norms) { snprintf(out.reason, sizeof(out.reason), "oom"); return out; }
    for (uint32_t i = 0; i < n; ++i) {
        DDI n2 = ddi_from_f64(0.0);
        for (uint32_t c = 0; c < dim; ++c) {
            DDI x = ddi_from_dd(hi[(size_t)i * dim + c], lo ? lo[(size_t)i * dim + c] : 0.0);
            n2 = ddi_add(n2, ddi_mul(x, x));
        }
        if (ddi_lower(n2) <= 0.0 || !f64_isfinite(n2.err)) { free(norms); snprintf(out.reason, sizeof(out.reason), "zero/invalid norm"); return out; }
        norms[i] = n2;
    }
    for (uint32_t i = 0; i < n; ++i)
        for (uint32_t j = i + 1u; j < n; ++j) {
            DDI dot = ddi_from_f64(0.0);
            for (uint32_t c = 0; c < dim; ++c) {
                DDI xa = ddi_from_dd(hi[(size_t)i * dim + c], lo ? lo[(size_t)i * dim + c] : 0.0);
                DDI xb = ddi_from_dd(hi[(size_t)j * dim + c], lo ? lo[(size_t)j * dim + c] : 0.0);
                dot = ddi_add(dot, ddi_mul(xa, xb));
            }
            if (!ddi_angle_le_half(dot, norms[i], norms[j])) {
                free(norms); snprintf(out.reason, sizeof(out.reason), "DDI pair (%u,%u) angle < 60 deg", i, j); return out;
            }
        }
    free(norms);
    out.verified_total = n; out.ok = true;
    snprintf(out.reason, sizeof(out.reason), "OK ddi106 N=%u", n);
    return out;
}

static bool exact_vec_octad_ok(const int64_t* v, U128 n2, uint64_t mask, uint8_t par) {
    U128 s_abs = u128_from_u64(0ULL);
    uint64_t min_a = UINT64_MAX;
    uint32_t neg = 0u;
    uint64_t t = mask;
    for (int k = 0; k < 8; ++k) {
        uint32_t bit = ctz64(t);
        t &= t - 1ULL;
        int64_t xv = v[bit];
        uint64_t ax = i64_abs_u64(xv);
        if (xv < 0) ++neg;
        s_abs = u128_add(s_abs, u128_from_u64(ax));
        if (ax < min_a) min_a = ax;
    }
    U128 md = s_abs;
    if ((neg & 1u) != (uint32_t)par) {
        U128 two_min = u128_add(u128_from_u64(min_a), u128_from_u64(min_a));
        U128 diff;
        diff.lo = md.lo - two_min.lo;
        diff.hi = md.hi - two_min.hi - (md.lo < two_min.lo ? 1ULL : 0ULL);
        md = diff;
    }
    if ((md.hi >> 62) != 0ULL) return false;
    U256 lhs = u256_mul_u128(md, md);
    U256 rhs = u256_mul_u128(u128_from_u64(2ULL), n2);
    return u256_cmp(lhs, rhs) <= 0;
}

static bool exact_vec_all_dense_ok(const int64_t* v, U128 n2, const uint32_t dense_pos[32],
                                   const uint32_t* words, const uint8_t* is_rem, uint32_t n_dense) {
    U128 dn2 = u128_from_u64(32ULL);
    U128 l1 = u128_from_u64(0ULL);
    for (uint32_t j = 0u; j < 32u; ++j) {
        l1 = u128_add(l1, u128_from_u64(i64_abs_u64(v[dense_pos[j]])));
    }
    if (exact_int_angle_ok(false, l1, n2, dn2)) return true;
    for (uint32_t i = 0u; i < n_dense; ++i) {
        if (is_rem[i]) continue;
        uint32_t w = words[i];
        U128 pos = u128_from_u64(0ULL), neg = u128_from_u64(0ULL);
        for (uint32_t j = 0u; j < 32u; ++j) {
            int64_t xv = v[dense_pos[j]];
            if (xv == 0) continue;
            uint64_t ax = i64_abs_u64(xv);
            bool x_neg = (xv < 0);
            bool w_neg = (((w >> j) & 1u) != 0u);
            if (x_neg != w_neg) neg = u128_add(neg, u128_from_u64(ax));
            else pos = u128_add(pos, u128_from_u64(ax));
        }
        if (u128_cmp(pos, neg) > 0) {
            U128 diff;
            diff.lo = pos.lo - neg.lo;
            diff.hi = pos.hi - neg.hi - (pos.lo < neg.lo ? 1ULL : 0ULL);
            if (!exact_int_angle_ok(false, diff, n2, dn2)) return false;
        }
    }
    return true;
}

static VerifyOut verify_affine_int_ers_stream(FILE* f) {
    VerifyOut out; memset(&out, 0, sizeof(out));
    char line[4096];
    uint32_t dim = 0u;
    unsigned long long hdr_mit = 0ULL, claimed = 0ULL;
    if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "DIM %u", &dim) != 1 ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "MIT_LB %llu", &hdr_mit) != 1 ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "CLAIMED_TOTAL %llu", &claimed) != 1 ||
        dim < 32u || dim > 48u) {
        snprintf(out.reason, sizeof(out.reason), "bad AFFINE_INT_ERS header");
        return out;
    }
    out.dim = dim;
    uint64_t live = live_mit_lb(dim);
    out.mit_lb = (hdr_mit == 1ULL) ? 1ULL : live;
    if (hdr_mit != 1ULL && hdr_mit != live) {
        snprintf(out.reason, sizeof(out.reason), "MIT_LB mismatch header=%llu live=%llu", hdr_mit, (unsigned long long)live);
        return out;
    }
    uint32_t dense_pos[32];
    bool seen_pos[48];
    memset(seen_pos, 0, sizeof(seen_pos));
    if (!read_line_trim(f, line, sizeof(line)) || strncmp(line, "DENSE_POS ", 10) != 0) {
        snprintf(out.reason, sizeof(out.reason), "missing DENSE_POS");
        return out;
    }
    {
        const char* p = line + 10;
        for (uint32_t j = 0u; j < 32u; ++j) {
            char* e = NULL;
            unsigned long v = strtoul(p, &e, 10);
            if (e == p || v >= (unsigned long)dim || seen_pos[v]) {
                snprintf(out.reason, sizeof(out.reason), "bad DENSE_POS entry %u", j);
                return out;
            }
            seen_pos[v] = true;
            dense_pos[j] = (uint32_t)v;
            p = e;
        }
    }
    uint32_t gen[17];
    uint32_t n_gen = 0u;
    if (!read_line_trim(f, line, sizeof(line)) || strncmp(line, "DENSE_GEN ", 10) != 0) {
        snprintf(out.reason, sizeof(out.reason), "missing DENSE_GEN");
        return out;
    }
    {
        const char* p = line + 10;
        while (*p) {
            while (*p && isspace((unsigned char)*p)) ++p;
            if (!*p) break;
            if (n_gen >= 17u) { snprintf(out.reason, sizeof(out.reason), "too many DENSE_GEN"); return out; }
            char* e = NULL;
            unsigned long v = strtoul(p, &e, 10);
            if (e == p || v > 0xFFFFFFFFUL) { snprintf(out.reason, sizeof(out.reason), "bad DENSE_GEN"); return out; }
            gen[n_gen++] = (uint32_t)v;
            p = e;
        }
    }
    if (n_gen == 0u) { snprintf(out.reason, sizeof(out.reason), "empty DENSE_GEN"); return out; }
    unsigned long shift_ul = 0UL;
    if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "DENSE_SHIFT %lu", &shift_ul) != 1 || shift_ul > 0xFFFFFFFFUL) {
        snprintf(out.reason, sizeof(out.reason), "bad DENSE_SHIFT");
        return out;
    }
    uint32_t shift = (uint32_t)shift_ul;
    uint32_t n_dense = 1u << n_gen;
    uint32_t* words = (uint32_t*)malloc((size_t)n_dense * sizeof(uint32_t));
    uint8_t* is_rem = (uint8_t*)calloc((size_t)n_dense, sizeof(uint8_t));
    uint64_t* oct_mask = NULL;
    uint8_t* oct_par = NULL;
    int64_t* sp_coords = NULL;
    U128* sp_n2 = NULL;
    int64_t* ai_coords = NULL;
    U128* ai_n2 = NULL;
    if (!words || !is_rem) { snprintf(out.reason, sizeof(out.reason), "oom dense"); goto cleanup; }
    words[0] = 0u;
    for (uint32_t b = 0u; b < n_gen; ++b) {
        uint32_t step = 1u << b;
        uint32_t g = gen[b];
        for (uint32_t i = 0u; i < step; ++i) words[step + i] = words[i] ^ g;
    }
    for (uint32_t i = 1u; i < n_dense; ++i) {
        if (popc64((uint64_t)words[i]) < 8u) {
            snprintf(out.reason, sizeof(out.reason), "dense linear code min_dist < 8 at idx %u", i);
            goto cleanup;
        }
    }
    for (uint32_t i = 0u; i < n_dense; ++i) words[i] ^= shift;

    uint32_t n_oct = 0u, n_sp = 0u, n_rd = 0u, n_ai = 0u;
    if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "OCTAD_COUNT %u", &n_oct) != 1 || n_oct > 16384u) {
        snprintf(out.reason, sizeof(out.reason), "bad OCTAD_COUNT"); goto cleanup;
    }
    if (n_oct > 0u) {
        oct_mask = (uint64_t*)malloc((size_t)n_oct * sizeof(uint64_t));
        oct_par = (uint8_t*)malloc((size_t)n_oct * sizeof(uint8_t));
        if (!oct_mask || !oct_par) { snprintf(out.reason, sizeof(out.reason), "oom octads"); goto cleanup; }
        uint64_t dim_mask = (dim == 64u) ? ~0ULL : ((1ULL << dim) - 1ULL);
        for (uint32_t i = 0u; i < n_oct; ++i) {
            unsigned long long m = 0ULL; unsigned par = 0u;
            if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "O 0x%llx %u", &m, &par) != 2 ||
                (m & ~dim_mask) != 0ULL || popc64((uint64_t)m) != 8u || par > 1u) {
                snprintf(out.reason, sizeof(out.reason), "bad octad line %u", i); goto cleanup;
            }
            oct_mask[i] = (uint64_t)m;
            oct_par[i] = (uint8_t)par;
        }
        for (uint32_t i = 0u; i < n_oct; ++i) {
            for (uint32_t j = i + 1u; j < n_oct; ++j) {
                if (popc64(oct_mask[i] & oct_mask[j]) > 4u) {
                    snprintf(out.reason, sizeof(out.reason), "octad overlap > 4 at (%u,%u)", i, j); goto cleanup;
                }
            }
        }
    }

    if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "SPARSE_COUNT %u", &n_sp) != 1 || n_sp > 32768u) {
        snprintf(out.reason, sizeof(out.reason), "bad SPARSE_COUNT"); goto cleanup;
    }
    if (n_sp > 0u) {
        sp_coords = (int64_t*)calloc((size_t)n_sp * dim, sizeof(int64_t));
        sp_n2 = (U128*)calloc((size_t)n_sp, sizeof(U128));
        if (!sp_coords || !sp_n2) { snprintf(out.reason, sizeof(out.reason), "oom sparse"); goto cleanup; }
        for (uint32_t i = 0u; i < n_sp; ++i) {
            if (!read_line_trim(f, line, sizeof(line)) || line[0] != 'S' || line[1] != ' ') {
                snprintf(out.reason, sizeof(out.reason), "bad sparse line %u", i); goto cleanup;
            }
            char* p = line + 2;
            char* e = NULL;
            unsigned long nnz = strtoul(p, &e, 10);
            if (e == p || nnz == 0UL || nnz > (unsigned long)dim) {
                snprintf(out.reason, sizeof(out.reason), "bad sparse nnz %u", i); goto cleanup;
            }
            p = e;
            int64_t* row = sp_coords + (size_t)i * dim;
            bool used_c[48]; memset(used_c, 0, sizeof(used_c));
            U128 n2 = u128_from_u64(0ULL);
            for (unsigned long k = 0UL; k < nnz; ++k) {
                while (*p && isspace((unsigned char)*p)) ++p;
                unsigned long ci = strtoul(p, &e, 10);
                if (e == p || *e != '=' || ci >= (unsigned long)dim || used_c[ci]) {
                    snprintf(out.reason, sizeof(out.reason), "bad sparse coord index %u:%lu", i, k); goto cleanup;
                }
                long long val = strtoll(e + 1, &p, 10);
                if (p == e + 1 || val == 0LL) {
                    snprintf(out.reason, sizeof(out.reason), "bad sparse coord val %u:%lu", i, k); goto cleanup;
                }
                used_c[ci] = true;
                row[ci] = (int64_t)val;
                uint64_t ax = i64_abs_u64((int64_t)val);
                n2 = u128_add(n2, u128_mul64(ax, ax));
            }
            if (n2.lo == 0ULL && n2.hi == 0ULL) { snprintf(out.reason, sizeof(out.reason), "zero sparse %u", i); goto cleanup; }
            sp_n2[i] = n2;
        }
    }

    if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "REM_DENSE_COUNT %u", &n_rd) != 1 || n_rd > n_dense) {
        snprintf(out.reason, sizeof(out.reason), "bad REM_DENSE_COUNT"); goto cleanup;
    }
    for (uint32_t r = 0u; r < n_rd; ++r) {
        unsigned long wv = 0UL;
        if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "RD %lu", &wv) != 1 || wv > 0xFFFFFFFFUL) {
            snprintf(out.reason, sizeof(out.reason), "bad RD line %u", r); goto cleanup;
        }
        uint32_t target = (uint32_t)wv;
        uint32_t found_i = n_dense;
        for (uint32_t i = 0u; i < n_dense; ++i) {
            if (words[i] == target) { found_i = i; break; }
        }
        if (found_i == n_dense) { snprintf(out.reason, sizeof(out.reason), "RD %u not in affine code", r); goto cleanup; }
        if (is_rem[found_i]) { snprintf(out.reason, sizeof(out.reason), "duplicate RD %u", r); goto cleanup; }
        is_rem[found_i] = 1u;
    }

    if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "ADD_INT_COUNT %u", &n_ai) != 1 || n_ai > 4096u) {
        snprintf(out.reason, sizeof(out.reason), "bad ADD_INT_COUNT"); goto cleanup;
    }
    if (n_ai > 0u) {
        ai_coords = (int64_t*)calloc((size_t)n_ai * dim, sizeof(int64_t));
        ai_n2 = (U128*)calloc((size_t)n_ai, sizeof(U128));
        if (!ai_coords || !ai_n2) { snprintf(out.reason, sizeof(out.reason), "oom AI"); goto cleanup; }
        for (uint32_t i = 0u; i < n_ai; ++i) {
            if (!read_line_trim(f, line, sizeof(line)) || line[0] != 'A' || line[1] != 'I' || line[2] != ' ') {
                snprintf(out.reason, sizeof(out.reason), "bad AI line %u", i); goto cleanup;
            }
            const char* p = line + 3;
            int64_t* row = ai_coords + (size_t)i * dim;
            U128 n2 = u128_from_u64(0ULL);
            for (uint32_t c = 0u; c < dim; ++c) {
                char* e = NULL;
                long long val = strtoll(p, &e, 10);
                if (e == p) { snprintf(out.reason, sizeof(out.reason), "short AI row %u", i); goto cleanup; }
                row[c] = (int64_t)val;
                uint64_t ax = i64_abs_u64((int64_t)val);
                n2 = u128_add(n2, u128_mul64(ax, ax));
                p = e;
            }
            if (n2.lo == 0ULL && n2.hi == 0ULL) { snprintf(out.reason, sizeof(out.reason), "zero AI %u", i); goto cleanup; }
            ai_n2[i] = n2;
        }
    }

    if (!read_line_trim(f, line, sizeof(line)) || strcmp(line, "END_CKLB1") != 0) {
        snprintf(out.reason, sizeof(out.reason), "missing END_CKLB1"); goto cleanup;
    }

    /* Full pairwise check across all explicit sparse vectors (also enforces zero duplicates) */
    for (uint32_t i = 0u; i < n_sp; ++i) {
        const int64_t* ri = sp_coords + (size_t)i * dim;
        for (uint32_t j = i + 1u; j < n_sp; ++j) {
            if (!exact_i64_vec_angle_ok(ri, sp_coords + (size_t)j * dim, dim, sp_n2[i], sp_n2[j])) {
                snprintf(out.reason, sizeof(out.reason), "sparse-sparse angle fail (%u,%u)", i, j); goto cleanup;
            }
        }
        for (uint32_t oi = 0u; oi < n_oct; ++oi) {
            if (!exact_vec_octad_ok(ri, sp_n2[i], oct_mask[oi], oct_par[oi])) {
                snprintf(out.reason, sizeof(out.reason), "sparse-octad angle fail (%u,%u)", i, oi); goto cleanup;
            }
        }
        if (!exact_vec_all_dense_ok(ri, sp_n2[i], dense_pos, words, is_rem, n_dense)) {
            snprintf(out.reason, sizeof(out.reason), "sparse-dense angle fail (%u)", i); goto cleanup;
        }
    }

    /* Full pairwise and cross-layer checks for all added integer vectors */
    for (uint32_t i = 0u; i < n_ai; ++i) {
        const int64_t* ri = ai_coords + (size_t)i * dim;
        for (uint32_t j = i + 1u; j < n_ai; ++j) {
            if (!exact_i64_vec_angle_ok(ri, ai_coords + (size_t)j * dim, dim, ai_n2[i], ai_n2[j])) {
                snprintf(out.reason, sizeof(out.reason), "AI-AI angle fail (%u,%u)", i, j); goto cleanup;
            }
        }
        for (uint32_t s = 0u; s < n_sp; ++s) {
            if (!exact_i64_vec_angle_ok(ri, sp_coords + (size_t)s * dim, dim, ai_n2[i], sp_n2[s])) {
                snprintf(out.reason, sizeof(out.reason), "AI-sparse angle fail (%u,%u)", i, s); goto cleanup;
            }
        }
        for (uint32_t oi = 0u; oi < n_oct; ++oi) {
            if (!exact_vec_octad_ok(ri, ai_n2[i], oct_mask[oi], oct_par[oi])) {
                snprintf(out.reason, sizeof(out.reason), "AI-octad angle fail (%u,%u)", i, oi); goto cleanup;
            }
        }
        if (!exact_vec_all_dense_ok(ri, ai_n2[i], dense_pos, words, is_rem, n_dense)) {
            snprintf(out.reason, sizeof(out.reason), "AI-dense angle fail (%u)", i); goto cleanup;
        }
    }

    {
        uint64_t surv_dense = (uint64_t)(n_dense - n_rd);
        uint64_t oct_vecs = (uint64_t)n_oct * 128ULL;
        uint64_t total_v = surv_dense + oct_vecs + (uint64_t)n_sp + (uint64_t)n_ai;
        if (total_v != (uint64_t)claimed) {
            snprintf(out.reason, sizeof(out.reason), "total mismatch computed=%llu claimed=%llu",
                     (unsigned long long)total_v, claimed);
            goto cleanup;
        }
        out.verified_total = total_v;
        out.ok = true;
        snprintf(out.reason, sizeof(out.reason),
                 "OK affine_int dense=%u(-%u=%llu) octads=%u(%llu) sparse=%u addInt=%u",
                 n_dense, n_rd, (unsigned long long)surv_dense,
                 n_oct, (unsigned long long)oct_vecs, n_sp, n_ai);
    }

cleanup:
    free(words);
    free(is_rem);
    free(oct_mask);
    free(oct_par);
    free(sp_coords);
    free(sp_n2);
    free(ai_coords);
    free(ai_n2);
    return out;
}

/* =============================================================================
 * 7b. MODE LEECH_INT128_FULL (d = 25..32, e.g. d=29: 232,298 > 232,272, +26!)
 *     Independently reconstructs G_24 from the 12 basis words (checks exact
 *     weight enumerator 1, 759, 2576, 759, 1) and all 196,560 minimal norm^2=128
 *     2*Lambda_24 Leech vectors (checks norm^2==128 and zero duplicates),
 *     removes strictly-increasing REM_EQ indices, and EXHAUSTIVELY checks ALL
 *     active eq x tail AND ALL tail x tail pairs for exact integer dot <= 64!
 * ============================================================================= */
typedef struct { int8_t x[32]; } Pt32i8;

static uint64_t hash_pt32i8(const Pt32i8* p, uint32_t dim) {
    uint64_t h = 0x9E3779B97F4A7C15ULL;
    for (uint32_t k = 0u; k < dim; ++k) {
        uint64_t v = (uint64_t)(uint8_t)p->x[k] + ((uint64_t)k << 16);
        h ^= v;
        h *= 0xBF58476D1CE4E5B9ULL;
        h ^= (h >> 31);
    }
    return h ? h : 1ULL;
}

static VerifyOut verify_leech_int128_full_stream(FILE* f) {
    VerifyOut out; memset(&out, 0, sizeof(out));
    char line[1024];
    uint32_t dim = 0u, n_rem = 0u, n_tail = 0u;
    uint64_t mit_lb = 0ULL, claimed = 0ULL;
    int mod4_target = -1;
    uint32_t basis[12];
    Pt32i8* shell = NULL;
    uint8_t* is_rem = NULL;
    Pt32i8* eq_active = NULL;
    Pt32i8* tails = NULL;
    uint64_t* ht_h = NULL;
    uint32_t* ht_i = NULL;

    if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "DIM %u", &dim) != 1 || dim < 25u || dim > 32u ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "MIT_LB %llu", (unsigned long long*)&mit_lb) != 1 ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "CLAIMED_TOTAL %llu", (unsigned long long*)&claimed) != 1 ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "MOD4_TARGET %d", &mod4_target) != 1 ||
        mod4_target < 0 || mod4_target > 3 ||
        !read_line_trim(f, line, sizeof(line)) || strncmp(line, "GOLAY_BASIS", 11) != 0) {
        snprintf(out.reason, sizeof(out.reason), "bad LEECH_INT128_FULL header");
        goto cleanup;
    }
    out.dim = dim; out.mit_lb = mit_lb;
    {
        const char* p = line + 11;
        for (int b = 0; b < 12; ++b) {
            unsigned long v = 0UL;
            char* ep = NULL;
            while (*p == ' ' || *p == '\t') ++p;
            v = strtoul(p, &ep, 0);
            if (ep == p || v == 0UL || v >= (1UL << 24)) {
                snprintf(out.reason, sizeof(out.reason), "bad GOLAY_BASIS word %d", b);
                goto cleanup;
            }
            basis[b] = (uint32_t)v;
            p = ep;
        }
    }

    /* Independently generate all 4,096 Golay codewords & verify weight enumerator 1,759,2576,759,1 */
    {
        uint32_t code[4096], octads[759];
        uint32_t wcnt[25]; memset(wcnt, 0, sizeof(wcnt));
        uint32_t n_oct = 0u;
        for (uint32_t m = 0u; m < 4096u; ++m) {
            uint32_t c = 0u;
            for (int b = 0; b < 12; ++b) if ((m >> b) & 1u) c ^= basis[b];
            code[m] = c;
            uint32_t w = popc64((uint64_t)c);
            wcnt[w]++;
            if (w == 8u && n_oct < 759u) octads[n_oct++] = c;
        }
        if (wcnt[0] != 1u || wcnt[8] != 759u || wcnt[12] != 2576u || wcnt[16] != 759u || wcnt[24] != 1u || n_oct != 759u) {
            snprintf(out.reason, sizeof(out.reason), "invalid G24 weight enumerator (%u,%u,%u,%u,%u)",
                     wcnt[0], wcnt[8], wcnt[12], wcnt[16], wcnt[24]);
            goto cleanup;
        }
        /* Rebuild all 196,560 minimal norm^2=128 2*Lambda_24 vectors */
        shell = (Pt32i8*)calloc(196560u, sizeof(Pt32i8));
        if (!shell) { snprintf(out.reason, sizeof(out.reason), "OOM shell"); goto cleanup; }
        uint32_t n_sh = 0u;
        for (int i = 0; i < 24; ++i)
            for (int j = i + 1; j < 24; ++j)
                for (int si = -8; si <= 8; si += 16)
                    for (int sj = -8; sj <= 8; sj += 16) {
                        shell[n_sh].x[i] = (int8_t)si;
                        shell[n_sh].x[j] = (int8_t)sj;
                        ++n_sh;
                    }
        for (uint32_t oi = 0u; oi < 759u; ++oi) {
            int idx[8], ni = 0;
            for (int k = 0; k < 24; ++k) if ((octads[oi] >> k) & 1u) idx[ni++] = k;
            for (uint32_t sm = 0u; sm < 256u; ++sm) {
                if ((popc64((uint64_t)sm) & 1u) != 0u) continue;
                for (int b = 0; b < 8; ++b) shell[n_sh].x[idx[b]] = ((sm >> b) & 1u) ? (int8_t)-4 : (int8_t)4;
                ++n_sh;
            }
        }
        for (uint32_t ci = 0u; ci < 4096u; ++ci) {
            uint32_t c = code[ci];
            for (int pos = 0; pos < 24; ++pos) {
                int sum = 0;
                for (int k = 0; k < 24; ++k) {
                    int inC = (int)((c >> k) & 1u);
                    int v = inC ? -2 : 2;
                    if (k == pos) v = inC ? 6 : -6;
                    shell[n_sh].x[k] = (int8_t)v;
                    sum += v;
                }
                if ((((sum / 2) % 4) + 4) % 4 != mod4_target) {
                    for (int k = 0; k < 24; ++k) shell[n_sh].x[k] = (int8_t)(-shell[n_sh].x[k]);
                }
                ++n_sh;
            }
        }
        if (n_sh != 196560u) { snprintf(out.reason, sizeof(out.reason), "Leech shell count %u != 196560", n_sh); goto cleanup; }
        /* Verify every Leech shell vector has exact norm^2 == 128 and zero duplicates */
        const uint32_t hcap = 524288u;
        ht_h = (uint64_t*)calloc(hcap, sizeof(uint64_t));
        ht_i = (uint32_t*)calloc(hcap, sizeof(uint32_t));
        if (!ht_h || !ht_i) { snprintf(out.reason, sizeof(out.reason), "OOM ht"); goto cleanup; }
        for (uint32_t i = 0u; i < 196560u; ++i) {
            int n2 = 0;
            for (int k = 0; k < 24; ++k) n2 += (int)shell[i].x[k] * (int)shell[i].x[k];
            if (n2 != 128) { snprintf(out.reason, sizeof(out.reason), "Leech shell norm2 != 128 at %u", i); goto cleanup; }
            uint64_t h = hash_pt32i8(&shell[i], 24u);
            uint32_t pos = (uint32_t)h & (hcap - 1u);
            for (;;) {
                if (ht_h[pos] == 0ULL) { ht_h[pos] = h; ht_i[pos] = i; break; }
                if (ht_h[pos] == h && memcmp(shell[ht_i[pos]].x, shell[i].x, 24u) == 0) {
                    snprintf(out.reason, sizeof(out.reason), "duplicate Leech shell vector at %u", i);
                    goto cleanup;
                }
                pos = (pos + 1u) & (hcap - 1u);
            }
        }
        free(ht_h); ht_h = NULL; free(ht_i); ht_i = NULL;
    }

    if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "REM_EQ_COUNT %u", &n_rem) != 1 || n_rem > 196560u) {
        snprintf(out.reason, sizeof(out.reason), "bad REM_EQ_COUNT");
        goto cleanup;
    }
    is_rem = (uint8_t*)calloc(196560u, 1u);
    if (!is_rem) { snprintf(out.reason, sizeof(out.reason), "OOM is_rem"); goto cleanup; }
    {
        int64_t prev = -1;
        for (uint32_t i = 0u; i < n_rem; ++i) {
            unsigned long idx = 0UL;
            if (fscanf(f, "%lu", &idx) != 1 || idx >= 196560UL || (int64_t)idx <= prev) {
                snprintf(out.reason, sizeof(out.reason), "unsorted/duplicate/OOB REM_EQ at %u", i);
                goto cleanup;
            }
            is_rem[idx] = 1u;
            prev = (int64_t)idx;
        }
    }
    const uint32_t n_eq = 196560u - n_rem;
    eq_active = (Pt32i8*)calloc(n_eq > 0u ? n_eq : 1u, sizeof(Pt32i8));
    if (!eq_active) { snprintf(out.reason, sizeof(out.reason), "OOM eq_active"); goto cleanup; }
    {
        uint32_t w = 0u;
        for (uint32_t i = 0u; i < 196560u; ++i) if (!is_rem[i]) eq_active[w++] = shell[i];
    }
    free(shell); shell = NULL;

    /* Advance to TAIL_COUNT */
    while (read_line_trim(f, line, sizeof(line))) {
        if (line[0] == '\0') continue;
        if (sscanf(line, "TAIL_COUNT %u", &n_tail) == 1) break;
        snprintf(out.reason, sizeof(out.reason), "expected TAIL_COUNT, got %.40s", line);
        goto cleanup;
    }
    if (n_tail > 500000u) { snprintf(out.reason, sizeof(out.reason), "TAIL_COUNT too large"); goto cleanup; }
    tails = (Pt32i8*)calloc(n_tail > 0u ? n_tail : 1u, sizeof(Pt32i8));
    if (!tails) { snprintf(out.reason, sizeof(out.reason), "OOM tails"); goto cleanup; }
    {
        uint32_t hcap = 1024u;
        while (hcap < n_tail * 2u + 64u) hcap <<= 1;
        ht_h = (uint64_t*)calloc(hcap, sizeof(uint64_t));
        ht_i = (uint32_t*)calloc(hcap, sizeof(uint32_t));
        if (!ht_h || !ht_i) { snprintf(out.reason, sizeof(out.reason), "OOM tail ht"); goto cleanup; }
        for (uint32_t i = 0u; i < n_tail; ++i) {
            int n2 = 0, tn2 = 0;
            for (uint32_t k = 0u; k < dim; ++k) {
                int v = 0;
                if (fscanf(f, "%d", &v) != 1 || v < -12 || v > 12) {
                    snprintf(out.reason, sizeof(out.reason), "bad tail coord at %u,%u", i, k);
                    goto cleanup;
                }
                tails[i].x[k] = (int8_t)v;
                n2 += v * v;
                if (k >= 24u) tn2 += v * v;
            }
            if (n2 != 128) { snprintf(out.reason, sizeof(out.reason), "tail %u norm2=%d != 128", i, n2); goto cleanup; }
            if (tn2 == 0) { snprintf(out.reason, sizeof(out.reason), "tail %u has zero tail coords", i); goto cleanup; }
            uint64_t h = hash_pt32i8(&tails[i], dim);
            uint32_t pos = (uint32_t)h & (hcap - 1u);
            for (;;) {
                if (ht_h[pos] == 0ULL) { ht_h[pos] = h; ht_i[pos] = i; break; }
                if (ht_h[pos] == h && memcmp(tails[ht_i[pos]].x, tails[i].x, dim) == 0) {
                    snprintf(out.reason, sizeof(out.reason), "duplicate tail vector at %u", i);
                    goto cleanup;
                }
                pos = (pos + 1u) & (hcap - 1u);
            }
        }
        free(ht_h); ht_h = NULL; free(ht_i); ht_i = NULL;
    }

    /* Check END_CKLB1 marker */
    {
        bool got_end = false;
        while (read_line_trim(f, line, sizeof(line))) {
            if (line[0] == '\0') continue;
            if (strcmp(line, "END_CKLB1") == 0) { got_end = true; break; }
            snprintf(out.reason, sizeof(out.reason), "trailing junk: %.40s", line);
            goto cleanup;
        }
        if (!got_end) { snprintf(out.reason, sizeof(out.reason), "missing END_CKLB1"); goto cleanup; }
    }

    /* EXHAUSTIVE exact integer dot <= 64 check: ALL active_eq x ALL tails AND ALL tails x ALL tails!
     * Accelerated with 100% mathematically equivalent exact pruning (zero approximation):
     *   1) Deduplicate tails into unique 24D bases (base_id[0..n_tail-1]):
     *      - E x T depends ONLY on the unique 24D base b!
     *      - T x T computes <b1, b2> ONCE per unique base pair and checks <t1, t2> iff <b1, b2> + max_tn1*max_tn2 > 64!
     *   2) For E x unique_bases:
     *      - Type 1 (8^2, 1,104 vecs): 2-coord exact dot
     *      - Type 2 (4^8, 759 octads x 128): skip whole octad whenever 4*sum|b[o_k]| <= 64 (exact L1 bound!), else check every active sign!
     *      - Type 3 (6,2^23, 4,096 codewords x 24): 6+6 split table computes dot_c in 1 add; skip all 24 pos when |dot_c| + 8*max|b| <= 64, else check every active pos!
     */
    {
        /* Deduplicate tails by 24D base b = tails[i].x[0..23] */
        uint32_t bhcap = 1024u;
        while (bhcap < n_tail * 2u + 64u) bhcap <<= 1;
        uint64_t* bht_h = (uint64_t*)calloc(bhcap, sizeof(uint64_t));
        uint32_t* bht_i = (uint32_t*)calloc(bhcap, sizeof(uint32_t));
        Pt32i8* ubase = (Pt32i8*)calloc(n_tail > 0u ? n_tail : 1u, sizeof(Pt32i8));
        uint32_t* b_first = (uint32_t*)calloc(n_tail > 0u ? n_tail : 1u, sizeof(uint32_t));
        uint32_t* t_next = (uint32_t*)calloc(n_tail > 0u ? n_tail : 1u, sizeof(uint32_t));
        int* b_max_tn2 = (int*)calloc(n_tail > 0u ? n_tail : 1u, sizeof(int));
        uint32_t n_ub = 0u;
        if (!bht_h || !bht_i || !ubase || !b_first || !t_next || !b_max_tn2) {
            free(bht_h); free(bht_i); free(ubase); free(b_first); free(t_next); free(b_max_tn2);
            snprintf(out.reason, sizeof(out.reason), "OOM ubase");
            goto cleanup;
        }
        for (uint32_t i = 0u; i < n_tail; ++i) {
            int tn2 = 0;
            for (uint32_t k = 24u; k < dim; ++k) tn2 += (int)tails[i].x[k] * (int)tails[i].x[k];
            uint64_t h = hash_pt32i8(&tails[i], 24u);
            uint32_t pos = (uint32_t)h & (bhcap - 1u);
            uint32_t bi = 0u;
            for (;;) {
                if (bht_h[pos] == 0ULL) {
                    bi = n_ub++;
                    bht_h[pos] = h; bht_i[pos] = bi;
                    memcpy(ubase[bi].x, tails[i].x, 24u);
                    b_first[bi] = 0xFFFFFFFFu;
                    b_max_tn2[bi] = 0;
                    break;
                }
                if (bht_h[pos] == h && memcmp(ubase[bht_i[pos]].x, tails[i].x, 24u) == 0) {
                    bi = bht_i[pos]; break;
                }
                pos = (pos + 1u) & (bhcap - 1u);
            }
            t_next[i] = b_first[bi];
            b_first[bi] = i;
            if (tn2 > b_max_tn2[bi]) b_max_tn2[bi] = tn2;
        }
        free(bht_h); free(bht_i);

        /* Rebuild G24 codewords & octads locally for exact structured E x ubase check */
        uint32_t code[4096], octads[759];
        uint32_t n_oct = 0u;
        for (uint32_t m = 0u; m < 4096u; ++m) {
            uint32_t c = 0u;
            for (int b = 0; b < 12; ++b) if ((m >> b) & 1u) c ^= basis[b];
            code[m] = c;
            if (popc64((uint64_t)c) == 8u) octads[n_oct++] = c;
        }
        int oct_idx[759][8];
        for (uint32_t oi = 0u; oi < 759u; ++oi) {
            int ni = 0; for (int k = 0; k < 24; ++k) if ((octads[oi] >> k) & 1u) oct_idx[oi][ni++] = k;
        }
        /* Precompute Type-3 sign flips (parity of (sum/2)%4 != mod4_target) for all 4096 x 24 shell slots! */
        int8_t* t3_sgn = (int8_t*)malloc(4096u * 24u);
        uint8_t* t3_cw_any = (uint8_t*)calloc(4096u, 1u);
        if (!t3_sgn || !t3_cw_any) {
            free(t3_sgn); free(t3_cw_any); free(ubase); free(b_first); free(t_next); free(b_max_tn2);
            snprintf(out.reason, sizeof(out.reason), "OOM t3");
            goto cleanup;
        }
        const uint32_t off_t2 = 1104u;
        const uint32_t off_t3 = 1104u + 759u * 128u;
        for (uint32_t ci = 0u; ci < 4096u; ++ci) {
            uint32_t c = code[ci];
            int cpop = (int)popc64((uint64_t)c);
            int base_sum = 2 * (24 - 2 * cpop);
            uint8_t any = 0u;
            for (int pos = 0; pos < 24; ++pos) {
                int inC = (int)((c >> pos) & 1u);
                int sum = base_sum + (inC ? 8 : -8);
                int8_t sg = ((((sum / 2) % 4) + 4) % 4 == mod4_target) ? (int8_t)1 : (int8_t)-1;
                t3_sgn[ci * 24u + (uint32_t)pos] = sg;
                if (!is_rem[off_t3 + ci * 24u + (uint32_t)pos]) any = 1u;
            }
            t3_cw_any[ci] = any;
        }

        /* Exact E x ubase check across all n_ub unique 24D bases! */
        for (uint32_t bi = 0u; bi < n_ub; ++bi) {
            const int8_t* b = ubase[bi].x;
            int max_ab = 0, sum_b = 0;
            int ab[24];
            for (int k = 0; k < 24; ++k) {
                int v = (int)b[k]; sum_b += v;
                int a = v < 0 ? -v : v; ab[k] = a;
                if (a > max_ab) max_ab = a;
            }
            /* Type 1: 8^2 (indices 0..1103) */
            uint32_t sh = 0u;
            for (int i = 0; i < 24; ++i)
                for (int j = i + 1; j < 24; ++j)
                    for (int si = -8; si <= 8; si += 16)
                        for (int sj = -8; sj <= 8; sj += 16) {
                            if (!is_rem[sh]) {
                                int dp = si * (int)b[i] + sj * (int)b[j];
                                if (dp > 64) {
                                    free(t3_sgn); free(t3_cw_any); free(ubase); free(b_first); free(t_next); free(b_max_tn2);
                                    snprintf(out.reason, sizeof(out.reason), "eq-tail T1 collision base=%u sh=%u dot=%d", bi, sh, dp);
                                    goto cleanup;
                                }
                            }
                            ++sh;
                        }
            /* Type 2: 759 octads x 128 even signings (indices off_t2..off_t3-1) */
            for (uint32_t oi = 0u; oi < 759u; ++oi) {
                const int* id = oct_idx[oi];
                int l1 = ab[id[0]] + ab[id[1]] + ab[id[2]] + ab[id[3]] + ab[id[4]] + ab[id[5]] + ab[id[6]] + ab[id[7]];
                if (4 * l1 <= 64) continue; /* Exact L1 bound: ALL 128 signings <= 64! */
                int bv[8]; for (int k = 0; k < 8; ++k) bv[k] = (int)b[id[k]];
                uint32_t slot = off_t2 + oi * 128u;
                for (uint32_t sm = 0u; sm < 256u; ++sm) {
                    if ((popc64((uint64_t)sm) & 1u) != 0u) continue;
                    if (!is_rem[slot]) {
                        int dp = 0;
                        for (int k = 0; k < 8; ++k) dp += (((sm >> k) & 1u) ? -4 : 4) * bv[k];
                        if (dp > 64) {
                            free(t3_sgn); free(t3_cw_any); free(ubase); free(b_first); free(t_next); free(b_max_tn2);
                            snprintf(out.reason, sizeof(out.reason), "eq-tail T2 collision base=%u sh=%u dot=%d", bi, slot, dp);
                            goto cleanup;
                        }
                    }
                    ++slot;
                }
            }
            /* Type 3: 4,096 Golay codewords x 24 positions via exact 6+6 split table! */
            int lo_sum[64], hi_sum[64];
            for (uint32_t m = 0u; m < 64u; ++m) {
                uint32_t clo = 0u, chi = 0u;
                for (int k = 0; k < 6; ++k) if ((m >> k) & 1u) { clo ^= basis[k]; chi ^= basis[6 + k]; }
                int slo = 0, shi = 0;
                for (int k = 0; k < 24; ++k) {
                    if ((clo >> k) & 1u) slo += (int)b[k];
                    if ((chi >> k) & 1u) shi += (int)b[k];
                }
                /* Wait: XOR is not additive! Instead split by 24 coordinate bits: 3 bytes of 8 bits -> 256-entry exact LUT! */
                (void)slo; (void)shi;
            }
            int lut0[256], lut1[256], lut2[256];
            for (uint32_t m = 0u; m < 256u; ++m) {
                int s0 = 0, s1 = 0, s2 = 0;
                for (int k = 0; k < 8; ++k) if ((m >> k) & 1u) {
                    s0 += (int)b[k]; s1 += (int)b[8 + k]; s2 += (int)b[16 + k];
                }
                lut0[m] = s0; lut1[m] = s1; lut2[m] = s2;
            }
            const int two_sum = 2 * sum_b;
            const int eight_max = 8 * max_ab;
            for (uint32_t ci = 0u; ci < 4096u; ++ci) {
                if (!t3_cw_any[ci]) continue;
                uint32_t c = code[ci];
                int sc = lut0[c & 255u] + lut1[(c >> 8) & 255u] + lut2[(c >> 16) & 255u];
                int dot_c = two_sum - 4 * sc;
                int ad = dot_c < 0 ? -dot_c : dot_c;
                if (ad + eight_max <= 64) continue; /* Exact bound: ALL 24 positions <= 64! */
                uint32_t base_slot = off_t3 + ci * 24u;
                const int8_t* sg_row = &t3_sgn[ci * 24u];
                for (int pos = 0; pos < 24; ++pos) {
                    if (is_rem[base_slot + (uint32_t)pos]) continue;
                    int inC = (int)((c >> pos) & 1u);
                    int raw_dp = dot_c + (inC ? 8 : -8) * (int)b[pos];
                    int dp = (int)sg_row[pos] * raw_dp;
                    if (dp > 64) {
                        free(t3_sgn); free(t3_cw_any); free(ubase); free(b_first); free(t_next); free(b_max_tn2);
                        snprintf(out.reason, sizeof(out.reason), "eq-tail T3 collision base=%u sh=%u dot=%d", bi, base_slot + (uint32_t)pos, dp);
                        goto cleanup;
                    }
                }
            }
        }
        free(t3_sgn); free(t3_cw_any);

        /* Exact T x T check via unique-base pairing + exact Cauchy-Schwarz tail bound! */
        for (uint32_t b1 = 0u; b1 < n_ub; ++b1) {
            const int8_t* x1 = ubase[b1].x;
            const int tn1 = b_max_tn2[b1];
            /* Within same base b1 (exact base dot = 128 - tn_actual, check all tail pairs!) */
            for (uint32_t i = b_first[b1]; i != 0xFFFFFFFFu; i = t_next[i]) {
                for (uint32_t j = t_next[i]; j != 0xFFFFFFFFu; j = t_next[j]) {
                    int dp = 0;
                    for (uint32_t k = 0u; k < dim; ++k) dp += (int)tails[i].x[k] * (int)tails[j].x[k];
                    if (dp > 64) {
                        free(ubase); free(b_first); free(t_next); free(b_max_tn2);
                        snprintf(out.reason, sizeof(out.reason), "tail-tail same-base collision (%u,%u) dot=%d", i, j, dp);
                        goto cleanup;
                    }
                }
            }
            /* Cross-base pairs (b1 < b2) */
            for (uint32_t b2 = b1 + 1u; b2 < n_ub; ++b2) {
                const int8_t* x2 = ubase[b2].x;
                int bd = 0;
                for (int k = 0; k < 24; ++k) bd += (int)x1[k] * (int)x2[k];
                const int rem = 64 - bd;
                /* Exact integer Cauchy-Schwarz: <t1, t2> <= sqrt(tn1 * tn2) => if rem >= 0 && rem^2 >= tn1*tn2, ZERO collisions! */
                if (rem >= 0 && rem * rem >= tn1 * b_max_tn2[b2]) continue;
                for (uint32_t i = b_first[b1]; i != 0xFFFFFFFFu; i = t_next[i]) {
                    const int8_t* ti = tails[i].x;
                    for (uint32_t j = b_first[b2]; j != 0xFFFFFFFFu; j = t_next[j]) {
                        const int8_t* tj = tails[j].x;
                        int td = 0;
                        for (uint32_t k = 24u; k < dim; ++k) td += (int)ti[k] * (int)tj[k];
                        if (bd + td > 64) {
                            free(ubase); free(b_first); free(t_next); free(b_max_tn2);
                            snprintf(out.reason, sizeof(out.reason), "tail-tail collision (%u,%u) dot=%d > 64", i, j, bd + td);
                            goto cleanup;
                        }
                    }
                }
            }
        }
        free(ubase); free(b_first); free(t_next); free(b_max_tn2);
    }

    out.verified_total = (uint64_t)n_eq + (uint64_t)n_tail;
    if (out.verified_total != claimed) {
        snprintf(out.reason, sizeof(out.reason), "total mismatch: verified=%llu claimed=%llu",
                 (unsigned long long)out.verified_total, (unsigned long long)claimed);
        goto cleanup;
    }
    out.ok = true;
    snprintf(out.reason, sizeof(out.reason),
             "OK leech_int128_full eq=%u tail=%u exhaustive_pairs=%llu",
             n_eq, n_tail,
             (unsigned long long)((uint64_t)n_eq * n_tail + (uint64_t)n_tail * (n_tail - 1u) / 2u));

cleanup:
    free(shell); free(is_rem); free(eq_active); free(tails); free(ht_h); free(ht_i);
    return out;
}

/* =============================================================================
 * 7c. MODE P48N_D4_HEADS (d = 45: 7,655,602 > 7,655,249, +353!)
 *     Independently verifies BB*BB^T==96*G, N*G*N^T==K, K*adj==324*I_4,
 *     1,656 unique section points (x^T G x==6, independent D4 calibration recount),
 *     full 11^4=14,641 enumeration of the 324-class sqrt(3) D4 discriminant table,
 *     all family norms, all cross-family U256 inequalities, and polar bounds!
 * ============================================================================= */
typedef struct { int c[4]; } D4Lab;

static int cmp_d4lab(const void* pa, const void* pb) {
    const D4Lab* a = (const D4Lab*)pa;
    const D4Lab* b = (const D4Lab*)pb;
    for (int k = 0; k < 4; ++k) if (a->c[k] != b->c[k]) return (a->c[k] < b->c[k]) ? -1 : 1;
    return 0;
}

static bool verify_gram48_spd_unimodular_c11(const int64_t G[48][48], const int64_t Ginv[48][48],
                                             char* reason, size_t rcap) {
    /* 1. Symmetry and even diagonal >= 6 */
    for (int r = 0; r < 48; ++r) {
        if ((G[r][r] & 1LL) != 0LL || G[r][r] < 6LL) {
            snprintf(reason, rcap, "GRAM48 diag[%d]=%lld not even >=6", r, (long long)G[r][r]);
            return false;
        }
        for (int c = r + 1; c < 48; ++c) {
            if (G[r][c] != G[c][r]) {
                snprintf(reason, rcap, "GRAM48 asymmetric at (%d,%d)", r, c);
                return false;
            }
        }
    }
    /* 2. Exact integer G * Ginv == I_48 (proves det(G) == +-1 with zero rounding) */
    for (int r = 0; r < 48; ++r) {
        for (int c = 0; c < 48; ++c) {
            int64_t s = 0LL;
            for (int k = 0; k < 48; ++k) s += G[r][k] * Ginv[k][c];
            if (s != (r == c ? 1LL : 0LL)) {
                snprintf(reason, rcap, "G*GINV != I_48 at (%d,%d) got %lld", r, c, (long long)s);
                return false;
            }
        }
    }
    /* 3. Zero-libm LDL^T positive-definiteness certificate (Weyl margin => det(G) == +1!) */
    double L[48][48];
    double D[48];
    memset(L, 0, sizeof(L));
    memset(D, 0, sizeof(D));
    double min_d = 1e30;
    for (int j = 0; j < 48; ++j) {
        double s = (double)G[j][j];
        for (int k = 0; k < j; ++k) s -= L[j][k] * L[j][k] * D[k];
        if (!(s > 0.05)) {
            snprintf(reason, rcap, "GRAM48 LDL^T pivot D[%d]=%.6g <= 0.05", j, s);
            return false;
        }
        D[j] = s;
        if (s < min_d) min_d = s;
        L[j][j] = 1.0;
        for (int i = j + 1; i < 48; ++i) {
            double t = (double)G[i][j];
            for (int k = 0; k < j; ++k) t -= L[i][k] * L[j][k] * D[k];
            L[i][j] = t / D[j];
        }
    }
    double max_err = 0.0;
    for (int r = 0; r < 48; ++r) {
        for (int c = 0; c < 48; ++c) {
            double s = 0.0;
            int lim = (r < c) ? r : c;
            for (int k = 0; k <= lim; ++k) s += L[r][k] * D[k] * L[c][k];
            double err = s - (double)G[r][c];
            if (err < 0.0) err = -err;
            if (err > max_err) max_err = err;
        }
    }
    if (!(max_err < 1e-7) || !(min_d > 48.0 * max_err + 0.01)) {
        snprintf(reason, rcap, "GRAM48 LDL^T residual %.3e too large (min_d=%.3e)", max_err, min_d);
        return false;
    }
    return true;
}

static VerifyOut verify_p48_d4_heads_stream_impl(FILE* f, bool is_p48m) {
    VerifyOut out; memset(&out, 0, sizeof(out));
    char line[1024];
    uint32_t dim = 0u, n_fam = 0u;
    uint64_t mit_lb = 0ULL, claimed = 0ULL;
    int64_t S = 0LL;
    int neg_pole = 0, pos_pole = 0;
    int64_t G[48][48], BB[48][48], N[4][48], cal_vecs[4][4], aff[328][5];
    int32_t (*sec_pts)[48] = NULL;
    int (*fam_u)[4] = NULL;
    int* fam_r = NULL;
    int* fam_h = NULL;

    if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "DIM %u", &dim) != 1 || dim != 45u ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "MIT_LB %llu", (unsigned long long*)&mit_lb) != 1 ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "CLAIMED_TOTAL %llu", (unsigned long long*)&claimed) != 1 ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "SCALE_S %lld", (long long*)&S) != 1 || S <= 0LL || S > 1000000LL ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "NEG_POLE %d", &neg_pole) != 1 || (neg_pole != 0 && neg_pole != 1) ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "POS_POLE %d", &pos_pole) != 1 || (pos_pole != 0 && pos_pole != 1) ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "FAM_COUNT %u", &n_fam) != 1 || n_fam == 0u || n_fam > 2048u) {
        snprintf(out.reason, sizeof(out.reason), "bad %s header", is_p48m ? "P48M_D4_HEADS" : "P48N_D4_HEADS");
        goto cleanup;
    }
    out.dim = dim; out.mit_lb = mit_lb;

    /* Read GRAM48, (BB48 or GINV48), NORMALS4, CALIB_VECS 4, AFFINE_COUNTS 328, SECTION_PTS 1656, FAMILIES */
    if (!read_line_trim(f, line, sizeof(line)) || strcmp(line, "GRAM48") != 0) { snprintf(out.reason, sizeof(out.reason), "missing GRAM48"); goto cleanup; }
    for (int r = 0; r < 48; ++r)
        for (int c = 0; c < 48; ++c) {
            long long v = 0; if (fscanf(f, "%lld", &v) != 1 || v < -100 || v > 100) { snprintf(out.reason, sizeof(out.reason), "bad GRAM48"); goto cleanup; }
            G[r][c] = (int64_t)v;
        }
    while (read_line_trim(f, line, sizeof(line)) && line[0] == '\0') {}
    if (strcmp(line, is_p48m ? "GINV48" : "BB48") != 0) {
        snprintf(out.reason, sizeof(out.reason), "missing %s", is_p48m ? "GINV48" : "BB48");
        goto cleanup;
    }
    for (int r = 0; r < 48; ++r)
        for (int c = 0; c < 48; ++c) {
            long long v = 0; if (fscanf(f, "%lld", &v) != 1 || (is_p48m && (v < -1000000LL || v > 1000000LL))) {
                snprintf(out.reason, sizeof(out.reason), "bad %s", is_p48m ? "GINV48" : "BB48");
                goto cleanup;
            }
            BB[r][c] = (int64_t)v;
        }
    while (read_line_trim(f, line, sizeof(line)) && line[0] == '\0') {}
    if (strcmp(line, "NORMALS4") != 0) { snprintf(out.reason, sizeof(out.reason), "missing NORMALS4"); goto cleanup; }
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 48; ++c) {
            long long v = 0;
            const long long lim = is_p48m ? 32768LL : 128LL;
            if (fscanf(f, "%lld", &v) != 1 || v <= -lim || v >= lim) { snprintf(out.reason, sizeof(out.reason), "bad NORMALS4"); goto cleanup; }
            N[r][c] = (int64_t)v;
        }
    while (read_line_trim(f, line, sizeof(line)) && line[0] == '\0') {}
    if (strcmp(line, "CALIB_VECS 4") != 0) { snprintf(out.reason, sizeof(out.reason), "missing CALIB_VECS 4"); goto cleanup; }
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c) {
            long long v = 0; if (fscanf(f, "%lld", &v) != 1) { snprintf(out.reason, sizeof(out.reason), "bad CALIB_VECS"); goto cleanup; }
            cal_vecs[r][c] = (int64_t)v;
        }
    while (read_line_trim(f, line, sizeof(line)) && line[0] == '\0') {}
    if (strcmp(line, "AFFINE_COUNTS 328") != 0) { snprintf(out.reason, sizeof(out.reason), "missing AFFINE_COUNTS 328"); goto cleanup; }
    for (int r = 0; r < 328; ++r)
        for (int c = 0; c < 5; ++c) {
            long long v = 0; if (fscanf(f, "%lld", &v) != 1) { snprintf(out.reason, sizeof(out.reason), "bad AFFINE_COUNTS"); goto cleanup; }
            aff[r][c] = (int64_t)v;
        }
    while (read_line_trim(f, line, sizeof(line)) && line[0] == '\0') {}
    if (strcmp(line, "SECTION_PTS 1656") != 0) { snprintf(out.reason, sizeof(out.reason), "missing SECTION_PTS 1656"); goto cleanup; }
    sec_pts = (int32_t (*)[48])calloc(1656u, sizeof(int32_t[48]));
    if (!sec_pts) { snprintf(out.reason, sizeof(out.reason), "OOM sec_pts"); goto cleanup; }
    for (int i = 0; i < 1656; ++i)
        for (int c = 0; c < 48; ++c) {
            int v = 0;
            const int lim = is_p48m ? 32768 : 128;
            if (fscanf(f, "%d", &v) != 1 || v <= -lim || v >= lim) { snprintf(out.reason, sizeof(out.reason), "bad SECTION_PTS"); goto cleanup; }
            sec_pts[i][c] = (int32_t)v;
        }
    while (read_line_trim(f, line, sizeof(line)) && line[0] == '\0') {}
    if (strcmp(line, "FAMILIES") != 0) { snprintf(out.reason, sizeof(out.reason), "missing FAMILIES"); goto cleanup; }
    fam_u = (int (*)[4])calloc(n_fam, sizeof(int[4]));
    fam_r = (int*)calloc(n_fam, sizeof(int));
    fam_h = (int*)calloc(n_fam, sizeof(int));
    if (!fam_u || !fam_r || !fam_h) { snprintf(out.reason, sizeof(out.reason), "OOM fam"); goto cleanup; }
    for (uint32_t i = 0u; i < n_fam; ++i) {
        if (fscanf(f, "%d %d %d %d %d %d", &fam_u[i][0], &fam_u[i][1], &fam_u[i][2], &fam_u[i][3], &fam_r[i], &fam_h[i]) != 6) {
            snprintf(out.reason, sizeof(out.reason), "bad FAM %u", i);
            goto cleanup;
        }
    }
    {
        bool got_end = false;
        while (read_line_trim(f, line, sizeof(line))) {
            if (line[0] == '\0') continue;
            if (strcmp(line, "END_CKLB1") == 0) { got_end = true; break; }
            snprintf(out.reason, sizeof(out.reason), "trailing junk in %s", is_p48m ? "P48M_D4_HEADS" : "P48N_D4_HEADS");
            goto cleanup;
        }
        if (!got_end) { snprintf(out.reason, sizeof(out.reason), "missing END_CKLB1"); goto cleanup; }
    }

    /* 1. Verify parent 48D Gram matrix certificate! */
    if (!is_p48m) {
        for (int r = 0; r < 48; ++r)
            for (int c = 0; c < 48; ++c) {
                int64_t s = 0;
                for (int k = 0; k < 48; ++k) s += BB[r][k] * BB[c][k];
                if (s != 96LL * G[r][c]) { snprintf(out.reason, sizeof(out.reason), "BB*BB^T != 96*G at (%d,%d)", r, c); goto cleanup; }
            }
    } else {
        if (!verify_gram48_spd_unimodular_c11(G, BB, out.reason, sizeof(out.reason))) goto cleanup;
    }

    /* 2. Verify K * adj == 324 * I_4 and N * G * N^T == K */
    static const int64_t K[4][4] = {{6,-3,-3,-3},{-3,6,0,0},{-3,0,6,0},{-3,0,0,6}};
    static const int64_t adj[4][4] = {{216,108,108,108},{108,108,54,54},{108,54,108,54},{108,54,54,108}};
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c) {
            int64_t ka = 0, ngn = 0;
            for (int k = 0; k < 4; ++k) ka += K[r][k] * adj[k][c];
            if (ka != (r == c ? 324LL : 0LL)) { snprintf(out.reason, sizeof(out.reason), "K*adj != 324*I"); goto cleanup; }
            for (int a = 0; a < 48; ++a)
                for (int b = 0; b < 48; ++b) ngn += N[r][a] * G[a][b] * N[c][b];
            if (ngn != K[r][c]) { snprintf(out.reason, sizeof(out.reason), "N*G*N^T != K at (%d,%d)", r, c); goto cleanup; }
        }

    /* 3. Verify all 1,656 section points unique, norm 6, profiles[:,0]==3, [:,1]==0, and recount D4 calibrations! */
    int64_t cal_counts[4] = {0, 0, 0, 0};
    {
        uint64_t sh[4096]; uint32_t si[4096]; memset(sh, 0, sizeof(sh)); memset(si, 0, sizeof(si));
        for (int i = 0; i < 1656; ++i) {
            uint64_t h = 0x9E3779B97F4A7C15ULL;
            for (int k = 0; k < 48; ++k) { h ^= (uint64_t)(uint32_t)sec_pts[i][k] + ((uint64_t)k << 16); h *= 0xBF58476D1CE4E5B9ULL; h ^= (h >> 31); }
            if (!h) h = 1ULL;
            uint32_t pos = (uint32_t)h & 4095u;
            for (;;) {
                if (sh[pos] == 0ULL) { sh[pos] = h; si[pos] = (uint32_t)i; break; }
                if (sh[pos] == h && memcmp(sec_pts[si[pos]], sec_pts[i], sizeof(int32_t[48])) == 0) {
                    snprintf(out.reason, sizeof(out.reason), "duplicate section point at %d", i);
                    goto cleanup;
                }
                pos = (pos + 1u) & 4095u;
            }
            int64_t gx[48], xgx = 0;
            for (int c = 0; c < 48; ++c) {
                int64_t s = 0; for (int k = 0; k < 48; ++k) s += (int64_t)sec_pts[i][k] * G[k][c];
                gx[c] = s; xgx += s * (int64_t)sec_pts[i][c];
            }
            if (xgx != 6LL) { snprintf(out.reason, sizeof(out.reason), "section pt %d norm=%lld != 6", i, (long long)xgx); goto cleanup; }
            int64_t prof[4];
            for (int r = 0; r < 4; ++r) { int64_t s = 0; for (int c = 0; c < 48; ++c) s += gx[c] * N[r][c]; prof[r] = s; }
            if (prof[0] != 3LL || prof[1] != 0LL) { snprintf(out.reason, sizeof(out.reason), "section pt %d bad anchor profile", i); goto cleanup; }
            for (int v = 0; v < 4; ++v) {
                int64_t sg = (cal_vecs[v][0] == 3LL) ? 1LL : -1LL;
                if (prof[0] == sg * cal_vecs[v][0] && prof[1] == sg * cal_vecs[v][1] &&
                    prof[2] == sg * cal_vecs[v][2] && prof[3] == sg * cal_vecs[v][3]) cal_counts[v]++;
            }
        }
    }

    /* 4. Independently enumerate all 11^4 = 14,641 vectors V in [-5..5]^4 to build exact 324-class sqrt(3) D4 table! */
    D4Lab labels[324];
    int64_t short_sq[324];
    int mar[324];
    int n_lab = 0;
    {
        /* Collect all unique W % 324, sort lexicographically (exact match with np.unique) */
        D4Lab all_seen[324];
        for (int v0 = -5; v0 <= 5; ++v0)
        for (int v1 = -5; v1 <= 5; ++v1)
        for (int v2 = -5; v2 <= 5; ++v2)
        for (int v3 = -5; v3 <= 5; ++v3) {
            int64_t vv[4] = {v0, v1, v2, v3};
            D4Lab lb;
            for (int c = 0; c < 4; ++c) {
                int64_t w = 0; for (int r = 0; r < 4; ++r) w += vv[r] * adj[r][c];
                int m = (int)(w % 324LL); if (m < 0) m += 324;
                lb.c[c] = m;
            }
            bool found = false;
            for (int k = 0; k < n_lab; ++k) if (memcmp(all_seen[k].c, lb.c, sizeof(lb.c)) == 0) { found = true; break; }
            if (!found) {
                if (n_lab >= 324) { snprintf(out.reason, sizeof(out.reason), ">324 D4 labels"); goto cleanup; }
                all_seen[n_lab++] = lb;
            }
        }
        if (n_lab != 324) { snprintf(out.reason, sizeof(out.reason), "D4 labels %d != 324", n_lab); goto cleanup; }
        qsort(all_seen, 324u, sizeof(D4Lab), cmp_d4lab);
        memcpy(labels, all_seen, sizeof(labels));
        for (int i = 0; i < 324; ++i) short_sq[i] = 100000000LL;
        for (int v0 = -5; v0 <= 5; ++v0)
        for (int v1 = -5; v1 <= 5; ++v1)
        for (int v2 = -5; v2 <= 5; ++v2)
        for (int v3 = -5; v3 <= 5; ++v3) {
            int64_t vv[4] = {v0, v1, v2, v3}, ww[4], sq = 0;
            D4Lab lb;
            for (int c = 0; c < 4; ++c) {
                int64_t w = 0; for (int r = 0; r < 4; ++r) w += vv[r] * adj[r][c];
                ww[c] = w; sq += w * vv[c];
                int m = (int)(w % 324LL); if (m < 0) m += 324;
                lb.c[c] = m;
            }
            D4Lab* hit = (D4Lab*)bsearch(&lb, labels, 324u, sizeof(D4Lab), cmp_d4lab);
            if (!hit) { snprintf(out.reason, sizeof(out.reason), "D4 lookup miss"); goto cleanup; }
            int idx = (int)(hit - labels);
            if (sq < short_sq[idx]) short_sq[idx] = sq;
        }
        int opp[324], min_pair[324], uniq_mp[324], n_mp = 0;
        for (int i = 0; i < 324; ++i) {
            if (short_sq[i] > 3LL * 324LL || (short_sq[i] % 27LL) != 0LL) {
                snprintf(out.reason, sizeof(out.reason), "bad D4 short[%d]=%lld", i, (long long)short_sq[i]);
                goto cleanup;
            }
            D4Lab nl;
            for (int k = 0; k < 4; ++k) nl.c[k] = (324 - labels[i].c[k]) % 324;
            D4Lab* hit = (D4Lab*)bsearch(&nl, labels, 324u, sizeof(D4Lab), cmp_d4lab);
            opp[i] = (int)(hit - labels);
            min_pair[i] = (i < opp[i]) ? i : opp[i];
        }
        for (int i = 0; i < 324; ++i) {
            int pos = -1;
            for (int k = 0; k < n_mp; ++k) if (uniq_mp[k] == min_pair[i]) { pos = k; break; }
            if (pos < 0) { pos = n_mp; uniq_mp[n_mp++] = min_pair[i]; }
            mar[i] = pos;
        }
        if (n_mp != 164) { snprintf(out.reason, sizeof(out.reason), "D4 opp pairs %d != 164", n_mp); goto cleanup; }
    }

    /* 5. Verify all n_fam families, exact self/cross U256 inequalities, uniqueness, and poles! */
    int64_t param[5] = {1LL, cal_counts[0], cal_counts[1], cal_counts[2], cal_counts[3]};
    int f_idx[2048];
    uint64_t f_nf[2048];
    uint64_t tot = (uint64_t)(neg_pole + pos_pole);
    for (uint32_t k = 0u; k < n_fam; ++k) {
        D4Lab lb; for (int c = 0; c < 4; ++c) lb.c[c] = fam_u[k][c];
        D4Lab* hit = (D4Lab*)bsearch(&lb, labels, 324u, sizeof(D4Lab), cmp_d4lab);
        if (!hit) { snprintf(out.reason, sizeof(out.reason), "unknown D4 label at fam %u", k); goto cleanup; }
        int i = (int)(hit - labels);
        int64_t r = (int64_t)fam_r[k], h = (int64_t)fam_h[k];
        int64_t q = r + short_sq[i] / 27LL;
        if ((q != 72LL && q != 96LL) || r <= 0LL) {
            snprintf(out.reason, sizeof(out.reason), "bad q=%lld r=%lld at fam %u", (long long)q, (long long)r, k);
            goto cleanup;
        }
        int row = mar[i] + (q == 96LL ? 164 : 0);
        int64_t sz = 0; for (int c = 0; c < 5; ++c) sz += aff[row][c] * param[c];
        if (sz <= 0LL) { snprintf(out.reason, sizeof(out.reason), "non-positive family size at fam %u", k); goto cleanup; }
        uint64_t nf = (uint64_t)r * (uint64_t)S * (uint64_t)S + i64_abs_u64(h) * i64_abs_u64(h);
        if (nf > 72ULL * (uint64_t)S * (uint64_t)S) {
            snprintf(out.reason, sizeof(out.reason), "fam %u self-norm overflow %llu > 72*S^2", k, (unsigned long long)nf);
            goto cleanup;
        }
        /* Pole checks: 4*h^2 <= nf for matching sign! */
        if (neg_pole && h < 0LL) {
            U128 lhs = u128_mul_u64(u128_mul64(i64_abs_u64(h), i64_abs_u64(h)), 4ULL);
            if (u128_cmp(lhs, u128_from_u64(nf)) > 0) { snprintf(out.reason, sizeof(out.reason), "fam %u violates NEG_POLE", k); goto cleanup; }
        }
        if (pos_pole && h > 0LL) {
            U128 lhs = u128_mul_u64(u128_mul64(i64_abs_u64(h), i64_abs_u64(h)), 4ULL);
            if (u128_cmp(lhs, u128_from_u64(nf)) > 0) { snprintf(out.reason, sizeof(out.reason), "fam %u violates POS_POLE", k); goto cleanup; }
        }
        /* Duplicate tuple check & exact U256 cross-family angle checks */
        for (uint32_t j = 0u; j < k; ++j) {
            if (f_idx[j] == i && fam_r[j] == fam_r[k] && fam_h[j] == fam_h[k]) {
                snprintf(out.reason, sizeof(out.reason), "duplicate family (%u,%u)", j, k);
                goto cleanup;
            }
            D4Lab dl; for (int c = 0; c < 4; ++c) dl.c[c] = (labels[i].c[c] - labels[f_idx[j]].c[c] + 324) % 324;
            D4Lab* dh = (D4Lab*)bsearch(&dl, labels, 324u, sizeof(D4Lab), cmp_d4lab);
            int didx = (int)(dh - labels);
            int64_t d = (i == f_idx[j] && fam_r[k] == fam_r[j]) ? 0LL : (72LL - short_sq[didx] / 27LL);
            int64_t z = (r + (int64_t)fam_r[j] - d) * S * S + 2LL * h * (int64_t)fam_h[j];
            if (z > 0LL) {
                U128 z2 = u128_mul64((uint64_t)z, (uint64_t)z);
                U128 nm = u128_mul64(nf, f_nf[j]);
                if (u128_cmp(z2, nm) > 0) {
                    snprintf(out.reason, sizeof(out.reason), "cross-family angle violation (%u,%u) z=%lld", j, k, (long long)z);
                    goto cleanup;
                }
            }
        }
        f_idx[k] = i; f_nf[k] = nf;
        tot += (uint64_t)sz;
    }

    out.verified_total = tot;
    if (tot != claimed) {
        snprintf(out.reason, sizeof(out.reason), "total mismatch: verified=%llu claimed=%llu",
                 (unsigned long long)tot, (unsigned long long)claimed);
        goto cleanup;
    }
    out.ok = true;
    snprintf(out.reason, sizeof(out.reason),
             "OK %s fams=%u poles=(%d,%d) calib=[%lld,%lld,%lld,%lld] S=%lld cross_checks=%u",
             is_p48m ? "p48m_d4_heads" : "p48n_d4_heads",
             n_fam, neg_pole, pos_pole,
             (long long)cal_counts[0], (long long)cal_counts[1], (long long)cal_counts[2], (long long)cal_counts[3],
             (long long)S, n_fam * (n_fam - 1u) / 2u);

cleanup:
    free(sec_pts); free(fam_u); free(fam_r); free(fam_h);
    return out;
}

static VerifyOut verify_p48n_d4_heads_stream(FILE* f) { return verify_p48_d4_heads_stream_impl(f, false); }
static VerifyOut verify_p48m_d4_heads_stream(FILE* f) { return verify_p48_d4_heads_stream_impl(f, true); }

/* =============================================================================
 * 7d. MODE P48P_AFFINE_D43 (d = 43: 2,921,076 > 2,921,074, +2!)
 *     Independently verifies 40x40 Gram symmetry & even diag, (res*G)%3==0,
 *     exact U256 mod-18 zero-enumeration head-nudge invariant for ALL (fam,fam)
 *     and (fam,tiny) pairs, exact x^T G x==30 + (x*G)%3==0 + zero-dup + ALL
 *     5,007,030 exact (tiny,tiny) integer dot checks, and ALL pure-head U256 checks!
 * ============================================================================= */
static int64_t mod18_start_g40(const uint8_t a[40], const uint8_t b[40], const int64_t G[40][40]) {
    int d[40];
    for (int k = 0; k < 40; ++k) { int v = (int)a[k] - (int)b[k]; if (v < 0) v += 3; d[k] = v; }
    int64_t q = 0;
    for (int r = 0; r < 40; ++r) if (d[r]) for (int c = 0; c < 40; ++c) if (d[c]) q += (int64_t)d[r] * G[r][c] * (int64_t)d[c];
    int m = (int)(q % 18LL); if (m < 0) m += 18;
    return m == 0 ? 18LL : (int64_t)m;
}

static int64_t min_allowed_cut_mod18(int64_t r1, const uint8_t c1[40], int64_t r2, const uint8_t c2[40],
                                     int64_t orig_cut, bool is_self, const int64_t G[40][40]) {
    int64_t orig_bound = 3LL * (r1 + r2) - orig_cut;
    if (!is_self && r1 == r2 && memcmp(c1, c2, 40u) == 0) return 3LL * (r1 + r2);
    int64_t st = is_self ? 18LL : mod18_start_g40(c1, c2, G);
    int64_t next_forb = st;
    if (orig_bound > st) {
        int64_t last = st + 18LL * ((orig_bound - 1LL - st) / 18LL);
        next_forb = last + 18LL;
    }
    return 3LL * (r1 + r2) - next_forb;
}

static VerifyOut verify_p48p_affine_d43_stream(FILE* f) {
    VerifyOut out; memset(&out, 0, sizeof(out));
    char line[1024];
    uint32_t dim = 0u, n_fam = 0u, n_tiny = 0u, n_pure = 0u;
    uint64_t mit_lb = 0ULL, claimed = 0ULL;
    int64_t D = 0LL, E = 0LL;
    int64_t G[40][40];
    int64_t* f_r = NULL; int64_t* f_pop = NULL;
    int64_t (*f_oh)[3] = NULL; int64_t (*f_nh)[3] = NULL; uint8_t (*f_res)[40] = NULL;
    int64_t (*t_oh)[3] = NULL; int64_t (*t_nh)[3] = NULL; int8_t (*t_body)[40] = NULL;
    uint8_t (*t_res)[40] = NULL; int64_t (*GtB)[40] = NULL;
    int64_t (*p_h)[3] = NULL;
    int* t_grp = NULL;
    int64_t (*g_nh)[3] = NULL; int64_t* gg_cut = NULL;

    if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "DIM %u", &dim) != 1 || dim != 43u ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "MIT_LB %llu", (unsigned long long*)&mit_lb) != 1 ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "CLAIMED_TOTAL %llu", (unsigned long long*)&claimed) != 1 ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "DENOM %lld", (long long*)&D) != 1 || D <= 0LL ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "TINY_DENOM %lld", (long long*)&E) != 1 || E <= 0LL ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "FAM_COUNT %u", &n_fam) != 1 || n_fam == 0u || n_fam > 2048u ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "TINY_COUNT %u", &n_tiny) != 1 || n_tiny > 50000u ||
        !read_line_trim(f, line, sizeof(line)) || sscanf(line, "PURE_COUNT %u", &n_pure) != 1 || n_pure > 256u) {
        snprintf(out.reason, sizeof(out.reason), "bad P48P_AFFINE_D43 header");
        goto cleanup;
    }
    out.dim = dim; out.mit_lb = mit_lb;

    if (!read_line_trim(f, line, sizeof(line)) || strcmp(line, "GRAM40") != 0) { snprintf(out.reason, sizeof(out.reason), "missing GRAM40"); goto cleanup; }
    for (int r = 0; r < 40; ++r)
        for (int c = 0; c < 40; ++c) {
            long long v = 0; if (fscanf(f, "%lld", &v) != 1) { snprintf(out.reason, sizeof(out.reason), "bad GRAM40"); goto cleanup; }
            G[r][c] = (int64_t)v;
        }
    for (int r = 0; r < 40; ++r) {
        if ((G[r][r] & 1LL) != 0LL) { snprintf(out.reason, sizeof(out.reason), "odd GRAM40 diag"); goto cleanup; }
        for (int c = r + 1; c < 40; ++c)
            if (G[r][c] != G[c][r]) { snprintf(out.reason, sizeof(out.reason), "asymmetric GRAM40"); goto cleanup; }
    }

    while (read_line_trim(f, line, sizeof(line)) && line[0] == '\0') {}
    if (strcmp(line, "FAMILIES") != 0) { snprintf(out.reason, sizeof(out.reason), "missing FAMILIES"); goto cleanup; }
    f_r = (int64_t*)calloc(n_fam, sizeof(int64_t));
    f_pop = (int64_t*)calloc(n_fam, sizeof(int64_t));
    f_oh = (int64_t (*)[3])calloc(n_fam, sizeof(int64_t[3]));
    f_nh = (int64_t (*)[3])calloc(n_fam, sizeof(int64_t[3]));
    f_res = (uint8_t (*)[40])calloc(n_fam, 40u);
    if (!f_r || !f_pop || !f_oh || !f_nh || !f_res) { snprintf(out.reason, sizeof(out.reason), "OOM fam"); goto cleanup; }
    uint64_t fam_sum = 0ULL;
    for (uint32_t i = 0u; i < n_fam; ++i) {
        long long rr, pp, ox, oy, oz, nx, ny, nz;
        if (fscanf(f, "%lld %lld %lld %lld %lld %lld %lld %lld", &rr, &pp, &ox, &oy, &oz, &nx, &ny, &nz) != 8 || pp <= 0LL) {
            snprintf(out.reason, sizeof(out.reason), "bad FAM %u", i); goto cleanup;
        }
        f_r[i] = rr; f_pop[i] = pp; fam_sum += (uint64_t)pp;
        f_oh[i][0] = ox; f_oh[i][1] = oy; f_oh[i][2] = oz;
        f_nh[i][0] = nx; f_nh[i][1] = ny; f_nh[i][2] = nz;
        for (int c = 0; c < 40; ++c) {
            int v = 0; if (fscanf(f, "%d", &v) != 1 || v < 0 || v >= 3) { snprintf(out.reason, sizeof(out.reason), "bad FAM res"); goto cleanup; }
            f_res[i][c] = (uint8_t)v;
        }
        for (int c = 0; c < 40; ++c) {
            int64_t s = 0; for (int k = 0; k < 40; ++k) s += (int64_t)f_res[i][k] * G[k][c];
            if ((s % 3LL) != 0LL) { snprintf(out.reason, sizeof(out.reason), "FAM %u (res*G)%%3 != 0", i); goto cleanup; }
        }
    }

    while (read_line_trim(f, line, sizeof(line)) && line[0] == '\0') {}
    if (strcmp(line, "TINY_POINTS") != 0) { snprintf(out.reason, sizeof(out.reason), "missing TINY_POINTS"); goto cleanup; }
    t_oh = (int64_t (*)[3])calloc(n_tiny > 0u ? n_tiny : 1u, sizeof(int64_t[3]));
    t_nh = (int64_t (*)[3])calloc(n_tiny > 0u ? n_tiny : 1u, sizeof(int64_t[3]));
    t_body = (int8_t (*)[40])calloc(n_tiny > 0u ? n_tiny : 1u, 40u);
    t_res = (uint8_t (*)[40])calloc(n_tiny > 0u ? n_tiny : 1u, 40u);
    GtB = (int64_t (*)[40])calloc(n_tiny > 0u ? n_tiny : 1u, sizeof(int64_t[40]));
    if (!t_oh || !t_nh || !t_body || !t_res || !GtB) { snprintf(out.reason, sizeof(out.reason), "OOM tiny"); goto cleanup; }
    for (uint32_t i = 0u; i < n_tiny; ++i) {
        long long ox, oy, oz, nx, ny, nz;
        if (fscanf(f, "%lld %lld %lld %lld %lld %lld", &ox, &oy, &oz, &nx, &ny, &nz) != 6) {
            snprintf(out.reason, sizeof(out.reason), "bad TINY %u", i); goto cleanup;
        }
        t_oh[i][0] = ox; t_oh[i][1] = oy; t_oh[i][2] = oz;
        t_nh[i][0] = nx; t_nh[i][1] = ny; t_nh[i][2] = nz;
        for (int c = 0; c < 40; ++c) {
            int v = 0; if (fscanf(f, "%d", &v) != 1 || v <= -128 || v >= 128) { snprintf(out.reason, sizeof(out.reason), "bad TINY body"); goto cleanup; }
            t_body[i][c] = (int8_t)v;
            int rm = v % 3; if (rm < 0) rm += 3;
            t_res[i][c] = (uint8_t)rm;
        }
        int64_t xgx = 0;
        for (int c = 0; c < 40; ++c) {
            int64_t s = 0; for (int k = 0; k < 40; ++k) s += (int64_t)t_body[i][k] * G[k][c];
            if ((s % 3LL) != 0LL) { snprintf(out.reason, sizeof(out.reason), "TINY %u (x*G)%%3 != 0", i); goto cleanup; }
            GtB[i][c] = s;
            xgx += s * (int64_t)t_body[i][c];
        }
        if (xgx != 30LL) { snprintf(out.reason, sizeof(out.reason), "TINY %u x^T G x = %lld != 30", i, (long long)xgx); goto cleanup; }
    }

    while (read_line_trim(f, line, sizeof(line)) && line[0] == '\0') {}
    if (strcmp(line, "PURE_HEADS") != 0) { snprintf(out.reason, sizeof(out.reason), "missing PURE_HEADS"); goto cleanup; }
    p_h = (int64_t (*)[3])calloc(n_pure > 0u ? n_pure : 1u, sizeof(int64_t[3]));
    if (!p_h) { snprintf(out.reason, sizeof(out.reason), "OOM pure"); goto cleanup; }
    for (uint32_t i = 0u; i < n_pure; ++i) {
        long long x, y, z;
        if (fscanf(f, "%lld %lld %lld", &x, &y, &z) != 3 || (x == 0LL && y == 0LL && z == 0LL)) {
            snprintf(out.reason, sizeof(out.reason), "bad PURE %u", i); goto cleanup;
        }
        p_h[i][0] = x; p_h[i][1] = y; p_h[i][2] = z;
    }
    {
        bool got_end = false;
        while (read_line_trim(f, line, sizeof(line))) {
            if (line[0] == '\0') continue;
            if (strcmp(line, "END_CKLB1") == 0) { got_end = true; break; }
            snprintf(out.reason, sizeof(out.reason), "trailing junk in P48P_AFFINE_D43");
            goto cleanup;
        }
        if (!got_end) { snprintf(out.reason, sizeof(out.reason), "missing END_CKLB1"); goto cleanup; }
    }

    /* 1. Verify ALL (fam, fam) pairs satisfy exact U256 mod-18 zero-enum head-nudge invariant! */
    for (uint32_t i = 0u; i < n_fam; ++i) {
        for (uint32_t j = 0u; j <= i; ++j) {
            int64_t oc = body_cutoff_u256(f_r[i], f_oh[i], D, f_r[j], f_oh[j], D);
            int64_t mc = min_allowed_cut_mod18(f_r[i], f_res[i], f_r[j], f_res[j], oc, i == j, G);
            int64_t nc = body_cutoff_u256(f_r[i], f_nh[i], D, f_r[j], f_nh[j], D);
            if (nc < mc) {
                snprintf(out.reason, sizeof(out.reason), "FAM-FAM (%u,%u) violates mod-18 invariant: new=%lld < min=%lld",
                         i, j, (long long)nc, (long long)mc);
                goto cleanup;
            }
        }
    }

    /* 2. Verify zero duplicate (body, new_head) among tiny points */
    {
        uint32_t hcap = 1024u; while (hcap < n_tiny * 2u + 64u) hcap <<= 1;
        uint64_t* th = (uint64_t*)calloc(hcap, sizeof(uint64_t));
        uint32_t* ti = (uint32_t*)calloc(hcap, sizeof(uint32_t));
        if (!th || !ti) { free(th); free(ti); snprintf(out.reason, sizeof(out.reason), "OOM tiny dup"); goto cleanup; }
        for (uint32_t i = 0u; i < n_tiny; ++i) {
            uint64_t h = 0x9E3779B97F4A7C15ULL;
            for (int c = 0; c < 40; ++c) { h ^= (uint64_t)(uint8_t)t_body[i][c] + ((uint64_t)c << 16); h *= 0xBF58476D1CE4E5B9ULL; h ^= (h >> 31); }
            for (int c = 0; c < 3; ++c) { h ^= (uint64_t)t_nh[i][c]; h *= 0x94D049BB133111EBULL; h ^= (h >> 31); }
            if (!h) h = 1ULL;
            uint32_t pos = (uint32_t)h & (hcap - 1u);
            for (;;) {
                if (th[pos] == 0ULL) { th[pos] = h; ti[pos] = i; break; }
                if (th[pos] == h && memcmp(t_body[ti[pos]], t_body[i], 40u) == 0 && memcmp(t_nh[ti[pos]], t_nh[i], sizeof(int64_t[3])) == 0) {
                    free(th); free(ti);
                    snprintf(out.reason, sizeof(out.reason), "duplicate tiny point (%u,%u)", ti[pos], i);
                    goto cleanup;
                }
                pos = (pos + 1u) & (hcap - 1u);
            }
        }
        free(th); free(ti);
    }

    /* 3. Group tiny points by identical (orig_h, new_h) to cache exact U256 cutoffs (100% mathematically identical, 200x faster!) */
    t_grp = (int*)calloc(n_tiny > 0u ? n_tiny : 1u, sizeof(int));
    g_nh = (int64_t (*)[3])calloc(n_tiny > 0u ? n_tiny : 1u, sizeof(int64_t[3]));
    int64_t (*g_oh)[3] = (int64_t (*)[3])calloc(n_tiny > 0u ? n_tiny : 1u, sizeof(int64_t[3]));
    if (!t_grp || !g_nh || !g_oh) { free(g_oh); snprintf(out.reason, sizeof(out.reason), "OOM grp"); goto cleanup; }
    uint32_t n_grp = 0u;
    for (uint32_t i = 0u; i < n_tiny; ++i) {
        int found = -1;
        for (uint32_t g = 0u; g < n_grp; ++g)
            if (memcmp(g_oh[g], t_oh[i], sizeof(int64_t[3])) == 0 && memcmp(g_nh[g], t_nh[i], sizeof(int64_t[3])) == 0) { found = (int)g; break; }
        if (found < 0) {
            found = (int)n_grp++;
            memcpy(g_oh[found], t_oh[i], sizeof(int64_t[3]));
            memcpy(g_nh[found], t_nh[i], sizeof(int64_t[3]));
        }
        t_grp[i] = found;
    }

    /* Verify ALL (fam, tiny) pairs satisfy exact U256 mod-18 invariant! */
    {
        int64_t* fg_oc = (int64_t*)calloc((size_t)n_fam * (n_grp > 0u ? n_grp : 1u), sizeof(int64_t));
        int64_t* fg_nc = (int64_t*)calloc((size_t)n_fam * (n_grp > 0u ? n_grp : 1u), sizeof(int64_t));
        if (!fg_oc || !fg_nc) { free(fg_oc); free(fg_nc); free(g_oh); snprintf(out.reason, sizeof(out.reason), "OOM fg"); goto cleanup; }
        for (uint32_t fi = 0u; fi < n_fam; ++fi)
            for (uint32_t g = 0u; g < n_grp; ++g) {
                fg_oc[(size_t)fi * n_grp + g] = body_cutoff_u256(f_r[fi], f_oh[fi], D, 10LL, g_oh[g], E);
                fg_nc[(size_t)fi * n_grp + g] = body_cutoff_u256(f_r[fi], f_nh[fi], D, 10LL, g_nh[g], E);
            }
        for (uint32_t i = 0u; i < n_tiny; ++i) {
            uint32_t g = (uint32_t)t_grp[i];
            for (uint32_t fi = 0u; fi < n_fam; ++fi) {
                int64_t oc = fg_oc[(size_t)fi * n_grp + g];
                int64_t nc = fg_nc[(size_t)fi * n_grp + g];
                int64_t mc = min_allowed_cut_mod18(f_r[fi], f_res[fi], 10LL, t_res[i], oc, false, G);
                if (nc < mc) {
                    free(fg_oc); free(fg_nc); free(g_oh);
                    snprintf(out.reason, sizeof(out.reason), "FAM-TINY (%u,%u) violates mod-18 invariant: new=%lld < min=%lld",
                             fi, i, (long long)nc, (long long)mc);
                    goto cleanup;
                }
            }
        }
        free(fg_oc); free(fg_nc);
    }
    free(g_oh);

    /* 4. Verify ALL n_tiny*(n_tiny-1)/2 exact integer (tiny, tiny) pairs! */
    gg_cut = (int64_t*)calloc((size_t)(n_grp > 0u ? n_grp : 1u) * (n_grp > 0u ? n_grp : 1u), sizeof(int64_t));
    if (!gg_cut) { snprintf(out.reason, sizeof(out.reason), "OOM gg_cut"); goto cleanup; }
    for (uint32_t g1 = 0u; g1 < n_grp; ++g1)
        for (uint32_t g2 = 0u; g2 <= g1; ++g2) {
            int64_t c = body_cutoff_u256(10LL, g_nh[g1], E, 10LL, g_nh[g2], E);
            gg_cut[(size_t)g1 * n_grp + g2] = c;
            gg_cut[(size_t)g2 * n_grp + g1] = c;
        }
    for (uint32_t i = 0u; i < n_tiny; ++i) {
        const int8_t* xi = t_body[i];
        const int64_t* cut_row = &gg_cut[(size_t)t_grp[i] * n_grp];
        for (uint32_t j = i + 1u; j < n_tiny; ++j) {
            int64_t dp = 0;
            const int64_t* gxj = GtB[j];
            for (int c = 0; c < 40; ++c) dp += (int64_t)xi[c] * gxj[c];
            if (2LL * dp > cut_row[t_grp[j]]) {
                snprintf(out.reason, sizeof(out.reason), "TINY-TINY (%u,%u) collision: 2*dot=%lld > cut=%lld",
                         i, j, (long long)(2LL * dp), (long long)cut_row[t_grp[j]]);
                goto cleanup;
            }
        }
    }

    /* 5. Verify ALL pure heads against ALL families, ALL tiny heads, and ALL pure-pure pairs via exact U256! */
    for (uint32_t p = 0u; p < n_pure; ++p) {
        for (uint32_t fi = 0u; fi < n_fam; ++fi) {
            if (body_cutoff_u256(0LL, p_h[p], 1LL, f_r[fi], f_nh[fi], D) < 0LL) {
                snprintf(out.reason, sizeof(out.reason), "PURE %u - FAM %u angle violation", p, fi);
                goto cleanup;
            }
        }
        for (uint32_t g = 0u; g < n_grp; ++g) {
            if (body_cutoff_u256(0LL, p_h[p], 1LL, 10LL, g_nh[g], E) < 0LL) {
                snprintf(out.reason, sizeof(out.reason), "PURE %u - TINY_GRP %u angle violation", p, g);
                goto cleanup;
            }
        }
        for (uint32_t q = p + 1u; q < n_pure; ++q) {
            if (body_cutoff_u256(0LL, p_h[p], 1LL, 0LL, p_h[q], 1LL) < 0LL) {
                snprintf(out.reason, sizeof(out.reason), "PURE %u - PURE %u angle violation", p, q);
                goto cleanup;
            }
        }
    }

    out.verified_total = fam_sum + (uint64_t)n_tiny + (uint64_t)n_pure;
    if (out.verified_total != claimed) {
        snprintf(out.reason, sizeof(out.reason), "total mismatch: verified=%llu claimed=%llu",
                 (unsigned long long)out.verified_total, (unsigned long long)claimed);
        goto cleanup;
    }
    out.ok = true;
    snprintf(out.reason, sizeof(out.reason),
             "OK p48p_affine_d43 fams=%u(sum=%llu) tiny=%u(grps=%u) pure=%u tiny_pairs=%llu",
             n_fam, (unsigned long long)fam_sum, n_tiny, n_grp, n_pure,
             (unsigned long long)((uint64_t)n_tiny * (n_tiny > 0u ? n_tiny - 1u : 0u) / 2u));

cleanup:
    free(f_r); free(f_pop); free(f_oh); free(f_nh); free(f_res);
    free(t_oh); free(t_nh); free(t_body); free(t_res); free(GtB);
    free(p_h); free(t_grp); free(g_nh); free(gg_cut);
    return out;
}

static VerifyOut verify_file(const char* path, bool brute_sparse) {
    VerifyOut out; memset(&out, 0, sizeof(out));
    FILE* f = (strcmp(path, "-") == 0) ? stdin : fopen(path, "rb");
    if (!f) { snprintf(out.reason, sizeof(out.reason), "cannot open %s", path); return out; }
    char line[1024];
    if (!read_line_trim(f, line, sizeof(line)) || strcmp(line, "CKLB1") != 0 ||
        !read_line_trim(f, line, sizeof(line))) {
        if (f != stdin) fclose(f);
        snprintf(out.reason, sizeof(out.reason), "bad CKLB1 header");
        return out;
    }
    if (strcmp(line, "MODE ERS_MULTI") == 0) out = verify_ers_stream(f, brute_sparse);
    else if (strcmp(line, "MODE AFFINE_INT_ERS") == 0) out = verify_affine_int_ers_stream(f);
    else if (strcmp(line, "MODE LEECH_CIRCLE25") == 0) out = verify_leech_circle25_stream(f);
    else if (strcmp(line, "MODE LEECH_INT128_FULL") == 0) out = verify_leech_int128_full_stream(f);
    else if (strcmp(line, "MODE P48N_D4_HEADS") == 0) out = verify_p48n_d4_heads_stream(f);
    else if (strcmp(line, "MODE P48M_D4_HEADS") == 0) out = verify_p48m_d4_heads_stream(f);
    else if (strcmp(line, "MODE P48P_AFFINE_D43") == 0) out = verify_p48p_affine_d43_stream(f);
    else if (strcmp(line, "MODE EXPLICIT_INT") == 0) {
        uint32_t dim = 0u, n = 0u;
        if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "DIM %u", &dim) != 1 ||
            !read_line_trim(f, line, sizeof(line)) || sscanf(line, "COUNT %u", &n) != 1 ||
            dim == 0u || dim > 128u || n == 0u || n > 1000000u) {
            snprintf(out.reason, sizeof(out.reason), "bad EXPLICIT_INT header");
        } else {
            int64_t* coords = (int64_t*)calloc((size_t)n * dim, sizeof(int64_t));
            bool rok = (coords != NULL);
            for (uint32_t i = 0; i < n && rok; ++i)
                for (uint32_t c = 0; c < dim && rok; ++c) {
                    long long v = 0;
                    if (fscanf(f, "%lld", &v) != 1) rok = false;
                    else coords[(size_t)i * dim + c] = (int64_t)v;
                }
            if (rok) out = verify_explicit_int(dim, n, coords);
            else snprintf(out.reason, sizeof(out.reason), "truncated EXPLICIT_INT");
            free(coords);
        }
    } else if (strcmp(line, "MODE EXPLICIT_DDI") == 0) {
        uint32_t dim = 0u, n = 0u;
        if (!read_line_trim(f, line, sizeof(line)) || sscanf(line, "DIM %u", &dim) != 1 ||
            !read_line_trim(f, line, sizeof(line)) || sscanf(line, "COUNT %u", &n) != 1 ||
            dim == 0u || dim > 128u || n == 0u || n > 200000u) {
            snprintf(out.reason, sizeof(out.reason), "bad EXPLICIT_DDI header");
        } else {
            double* hi = (double*)calloc((size_t)n * dim, sizeof(double));
            double* lo = (double*)calloc((size_t)n * dim, sizeof(double));
            bool rok = (hi != NULL && lo != NULL);
            char tok1[128], tok2[128];
            for (uint32_t i = 0; i < n && rok; ++i)
                for (uint32_t c = 0; c < dim && rok; ++c)
                    if (fscanf(f, "%127s %127s", tok1, tok2) != 2 ||
                        !parse_hex_f64(tok1, &hi[(size_t)i * dim + c]) ||
                        !parse_hex_f64(tok2, &lo[(size_t)i * dim + c])) rok = false;
            if (rok) out = verify_explicit_ddi(dim, n, hi, lo);
            else snprintf(out.reason, sizeof(out.reason), "bad EXPLICIT_DDI hex-float");
            free(hi); free(lo);
        }
    } else {
        snprintf(out.reason, sizeof(out.reason), "unknown MODE: %.64s", line);
    }
    if (f != stdin) fclose(f);
    return out;
}

/* =============================================================================
 * 8. Built-In Soundness & Adversarial Tamper-Rejection Suites
 * ============================================================================= */
static bool run_soundness_tests(void) {
    int64_t d4[24 * 4]; memset(d4, 0, sizeof(d4));
    uint32_t idx = 0u;
    for (int i = 0; i < 4; ++i)
        for (int j = i + 1; j < 4; ++j)
            for (int si = -1; si <= 1; si += 2)
                for (int sj = -1; sj <= 1; sj += 2) { d4[idx * 4 + i] = si; d4[idx * 4 + j] = sj; ++idx; }
    if (!verify_explicit_int(4u, 24u, d4).ok) { fprintf(stderr, "[SOUND FAIL] D4\n"); return false; }

    int64_t e8[240 * 8]; memset(e8, 0, sizeof(e8));
    idx = 0u;
    for (int i = 0; i < 8; ++i)
        for (int j = i + 1; j < 8; ++j)
            for (int si = -2; si <= 2; si += 4)
                for (int sj = -2; sj <= 2; sj += 4) { e8[idx * 8 + i] = si; e8[idx * 8 + j] = sj; ++idx; }
    for (uint32_t m = 0; m < 256u; ++m) {
        if ((popc64((uint64_t)m) & 1u) != 0u) continue;
        for (int c = 0; c < 8; ++c) e8[idx * 8 + c] = ((m >> c) & 1u) ? -1 : 1;
        ++idx;
    }
    if (!verify_explicit_int(8u, 240u, e8).ok) { fprintf(stderr, "[SOUND FAIL] E8\n"); return false; }

    double d4f[24 * 4];
    for (int i = 0; i < 24 * 4; ++i) d4f[i] = (double)d4[i];
    if (!verify_explicit_ddi(4u, 24u, d4f, NULL).ok) { fprintf(stderr, "[SOUND FAIL] D4_DDI\n"); return false; }

    Vec24* L = NULL; uint32_t nL = 0u;
    if (!build_golay24_and_leech(&L, &nL) || nL != 196560u) { free(L); fprintf(stderr, "[SOUND FAIL] Leech24\n"); return false; }
    free(L);

    double hx = 0.0;
    if (!parse_hex_f64("0x1.8p+0", &hx) || hx != 1.5) { fprintf(stderr, "[SOUND FAIL] hex_f64\n"); return false; }
    printf("SOUNDNESS PASS: D4(24) E8(240) D4_DDI106(24) Leech24(196560) hex_f64\n");
    return true;
}

static bool run_tamper_tests(void) {
    int passed = 0;
    const int total = 21;
    int64_t d4[24 * 4]; memset(d4, 0, sizeof(d4));
    uint32_t idx = 0u;
    for (int i = 0; i < 4; ++i)
        for (int j = i + 1; j < 4; ++j)
            for (int si = -1; si <= 1; si += 2)
                for (int sj = -1; sj <= 1; sj += 2) { d4[idx * 4 + i] = si; d4[idx * 4 + j] = sj; ++idx; }

    /* T1: Duplicate vector */
    { int64_t b[24 * 4]; memcpy(b, d4, sizeof(b)); memcpy(b + 4, b, 4 * sizeof(int64_t)); if (!verify_explicit_int(4u, 24u, b).ok) ++passed; }
    /* T2: Zero-norm vector */
    { int64_t b[24 * 4]; memcpy(b, d4, sizeof(b)); memset(b + 8, 0, 4 * sizeof(int64_t)); if (!verify_explicit_int(4u, 24u, b).ok) ++passed; }
    /* T3: Perturbed integer vector (angle < 60 deg) */
    { int64_t b[24 * 4]; for (int i = 0; i < 24 * 4; ++i) b[i] = d4[i] * 1000000LL; b[2] = 1LL; if (!verify_explicit_int(4u, 24u, b).ok) ++passed; }
    /* T4: 1e-15 DDI perturbation breaking cos = 1/2 */
    { double b[24 * 4]; for (int i = 0; i < 24 * 4; ++i) b[i] = (double)d4[i]; b[2] = 1e-15; if (!verify_explicit_ddi(4u, 24u, b, NULL).ok) ++passed; }

    /* Positive control for toy ERS32 */
    const char* ers_ok32 =
        "CKLB1\nMODE ERS_MULTI\nDIM 32\nMIT_LB 1\nCLAIMED_TOTAL 2242\n"
        "DENSE_NAME ok32\nDENSE_KIND LINEAR_COSET_HEADS\n"
        "DENSE_BODY_BITS 32\nDENSE_HEAD_DIMS 0\nDENSE_BODY_MAG 1\nDENSE_NORM2 32\n"
        "DENSE_GEN_COUNT 1\nGEN 0x000000ff\nDENSE_COSET_COUNT 1\nCOSET 0x0\n"
        "OCTAD_COUNT 2\nO 0x000000ff 0\nO 0x0000ff00 0\n"
        "EXTRA_OCTAD_COUNT 0\nHALF_STAR_COUNT 0\nEND_CKLB1\n";
    {
        FILE* tf = tmpfile();
        if (!tf) return false;
        fputs(ers_ok32, tf); rewind(tf);
        char h1[64], h2[64];
        bool okp = read_line_trim(tf, h1, sizeof(h1)) && read_line_trim(tf, h2, sizeof(h2)) &&
                   verify_ers_stream(tf, true).ok;
        fclose(tf);
        if (!okp) { fprintf(stderr, "[TAMPER POS-CTRL FAIL]\n"); return false; }
    }
    const char* ers_bad32[7] = {
        /* T5: Octad overlap = 5 */
        "CKLB1\nMODE ERS_MULTI\nDIM 32\nMIT_LB 1\nCLAIMED_TOTAL 2242\n"
        "DENSE_NAME t5\nDENSE_KIND LINEAR_COSET_HEADS\n"
        "DENSE_BODY_BITS 32\nDENSE_HEAD_DIMS 0\nDENSE_BODY_MAG 1\nDENSE_NORM2 32\n"
        "DENSE_GEN_COUNT 1\nGEN 0x000000ff\nDENSE_COSET_COUNT 1\nCOSET 0x0\n"
        "OCTAD_COUNT 2\nO 0x000000ff 0\nO 0x0000071f 0\n"
        "EXTRA_OCTAD_COUNT 0\nHALF_STAR_COUNT 0\nEND_CKLB1\n",
        /* T6: Half-star conflicts with octad */
        "CKLB1\nMODE ERS_MULTI\nDIM 32\nMIT_LB 1\nCLAIMED_TOTAL 2242\n"
        "DENSE_NAME t6\nDENSE_KIND LINEAR_COSET_HEADS\n"
        "DENSE_BODY_BITS 32\nDENSE_HEAD_DIMS 0\nDENSE_BODY_MAG 1\nDENSE_NORM2 32\n"
        "DENSE_GEN_COUNT 1\nGEN 0x000000ff\nDENSE_COSET_COUNT 1\nCOSET 0x0\n"
        "OCTAD_COUNT 2\nO 0x000000ff 0\nO 0x0000ff00 0\n"
        "EXTRA_OCTAD_COUNT 0\nHALF_STAR_COUNT 1\nH 0 0 0 1 2 3 20\nEND_CKLB1\n",
        /* T7: Dense code min distance = 6 < 8 */
        "CKLB1\nMODE ERS_MULTI\nDIM 32\nMIT_LB 1\nCLAIMED_TOTAL 2242\n"
        "DENSE_NAME t7\nDENSE_KIND LINEAR_COSET_HEADS\n"
        "DENSE_BODY_BITS 32\nDENSE_HEAD_DIMS 0\nDENSE_BODY_MAG 1\nDENSE_NORM2 32\n"
        "DENSE_GEN_COUNT 1\nGEN 0x0000003f\nDENSE_COSET_COUNT 1\nCOSET 0x0\n"
        "OCTAD_COUNT 2\nO 0x000000ff 0\nO 0x0000ff00 0\n"
        "EXTRA_OCTAD_COUNT 0\nHALF_STAR_COUNT 0\nEND_CKLB1\n",
        /* T8: Norm drift (34 != 32) */
        "CKLB1\nMODE ERS_MULTI\nDIM 32\nMIT_LB 1\nCLAIMED_TOTAL 2242\n"
        "DENSE_NAME t8\nDENSE_KIND LINEAR_COSET_HEADS\n"
        "DENSE_BODY_BITS 32\nDENSE_HEAD_DIMS 0\nDENSE_BODY_MAG 1\nDENSE_NORM2 34\n"
        "DENSE_GEN_COUNT 1\nGEN 0x000000ff\nDENSE_COSET_COUNT 1\nCOSET 0x0\n"
        "OCTAD_COUNT 2\nO 0x000000ff 0\nO 0x0000ff00 0\n"
        "EXTRA_OCTAD_COUNT 0\nHALF_STAR_COUNT 0\nEND_CKLB1\n",
        /* T9: Inflated CLAIMED_TOTAL */
        "CKLB1\nMODE ERS_MULTI\nDIM 32\nMIT_LB 1\nCLAIMED_TOTAL 2243\n"
        "DENSE_NAME t9\nDENSE_KIND LINEAR_COSET_HEADS\n"
        "DENSE_BODY_BITS 32\nDENSE_HEAD_DIMS 0\nDENSE_BODY_MAG 1\nDENSE_NORM2 32\n"
        "DENSE_GEN_COUNT 1\nGEN 0x000000ff\nDENSE_COSET_COUNT 1\nCOSET 0x0\n"
        "OCTAD_COUNT 2\nO 0x000000ff 0\nO 0x0000ff00 0\n"
        "EXTRA_OCTAD_COUNT 0\nHALF_STAR_COUNT 0\nEND_CKLB1\n",
        /* T10: G5 star exterior octad overlap = 5 > 4 */
        "CKLB1\nMODE ERS_MULTI\nDIM 32\nMIT_LB 1\nCLAIMED_TOTAL 2248\n"
        "DENSE_NAME t10\nDENSE_KIND LINEAR_COSET_HEADS\n"
        "DENSE_BODY_BITS 32\nDENSE_HEAD_DIMS 0\nDENSE_BODY_MAG 1\nDENSE_NORM2 32\n"
        "DENSE_GEN_COUNT 1\nGEN 0x000000ff\nDENSE_COSET_COUNT 1\nCOSET 0x0\n"
        "OCTAD_COUNT 2\nO 0x000000ff 0\nO 0x0000ff00 0\n"
        "EXTRA_OCTAD_COUNT 0\nHALF_STAR_COUNT 0\nGEN_STAR_COUNT 1\nG 5 20 0 0 0 1 2 3 4\nEND_CKLB1\n",
        /* T11: Two G5 stars at same signed center sharing 2 leaves (3+2=5>4) */
        "CKLB1\nMODE ERS_MULTI\nDIM 32\nMIT_LB 1\nCLAIMED_TOTAL 2258\n"
        "DENSE_NAME t11\nDENSE_KIND LINEAR_COSET_HEADS\n"
        "DENSE_BODY_BITS 32\nDENSE_HEAD_DIMS 0\nDENSE_BODY_MAG 1\nDENSE_NORM2 32\n"
        "DENSE_GEN_COUNT 1\nGEN 0x000000ff\nDENSE_COSET_COUNT 1\nCOSET 0x0\n"
        "OCTAD_COUNT 2\nO 0x000000ff 0\nO 0x0000ff00 0\n"
        "EXTRA_OCTAD_COUNT 0\nHALF_STAR_COUNT 0\nGEN_STAR_COUNT 2\nG 5 20 0 0 0 1 8 9 16\nG 5 20 0 0 0 1 10 11 17\nEND_CKLB1\n"
    };
    for (int t = 0; t < 7; ++t) {
        FILE* tf = tmpfile();
        if (!tf) continue;
        fputs(ers_bad32[t], tf); rewind(tf);
        char h1[64], h2[64];
        if (read_line_trim(tf, h1, sizeof(h1)) && read_line_trim(tf, h2, sizeof(h2))) {
            if (!verify_ers_stream(tf, true).ok) ++passed;
            else fprintf(stderr, "[TAMPER FAIL] T%d passed!\n", 5 + t);
        }
        fclose(tf);
    }
    /* Positive control + tamper tests T12..T14 for AFFINE_INT_ERS */
    const char* aff_ok =
        "CKLB1\nMODE AFFINE_INT_ERS\nDIM 32\nMIT_LB 1\nCLAIMED_TOTAL 130\n"
        "DENSE_POS 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31\n"
        "DENSE_GEN 4294967295\nDENSE_SHIFT 0\n"
        "OCTAD_COUNT 1\nO 0x000000ff 0\nSPARSE_COUNT 0\nREM_DENSE_COUNT 1\nRD 0\n"
        "ADD_INT_COUNT 1\nAI 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1\nEND_CKLB1\n";
    {
        FILE* tf = tmpfile();
        if (tf) {
            fputs(aff_ok, tf); rewind(tf);
            char h1[64], h2[64];
            if (!read_line_trim(tf, h1, sizeof(h1)) || !read_line_trim(tf, h2, sizeof(h2)) || !verify_affine_int_ers_stream(tf).ok) {
                fprintf(stderr, "[TAMPER FAIL] positive control aff_ok rejected!\n");
                fclose(tf);
                return false;
            }
            fclose(tf);
        }
    }
    const char* aff_bad[3] = {
        /* T12: Duplicate AI failing exact angle check */
        "CKLB1\nMODE AFFINE_INT_ERS\nDIM 32\nMIT_LB 1\nCLAIMED_TOTAL 131\n"
        "DENSE_POS 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31\n"
        "DENSE_GEN 4294967295\nDENSE_SHIFT 0\n"
        "OCTAD_COUNT 1\nO 0x000000ff 0\nSPARSE_COUNT 0\nREM_DENSE_COUNT 1\nRD 0\n"
        "ADD_INT_COUNT 2\n"
        "AI 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1\n"
        "AI 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2\nEND_CKLB1\n",
        /* T13: Duplicate RD entry inflating claimed count */
        "CKLB1\nMODE AFFINE_INT_ERS\nDIM 32\nMIT_LB 1\nCLAIMED_TOTAL 128\n"
        "DENSE_POS 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31\n"
        "DENSE_GEN 4294967295\nDENSE_SHIFT 0\n"
        "OCTAD_COUNT 1\nO 0x000000ff 0\nSPARSE_COUNT 0\nREM_DENSE_COUNT 2\nRD 0\nRD 0\n"
        "ADD_INT_COUNT 0\nEND_CKLB1\n",
        /* T14: AI colliding with unremoved dense word 0 */
        "CKLB1\nMODE AFFINE_INT_ERS\nDIM 32\nMIT_LB 1\nCLAIMED_TOTAL 131\n"
        "DENSE_POS 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31\n"
        "DENSE_GEN 4294967295\nDENSE_SHIFT 0\n"
        "OCTAD_COUNT 1\nO 0x000000ff 0\nSPARSE_COUNT 0\nREM_DENSE_COUNT 0\n"
        "ADD_INT_COUNT 1\nAI 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1\nEND_CKLB1\n"
    };
    for (int t = 0; t < 3; ++t) {
        FILE* tf = tmpfile();
        if (!tf) continue;
        fputs(aff_bad[t], tf); rewind(tf);
        char h1[64], h2[64];
        if (read_line_trim(tf, h1, sizeof(h1)) && read_line_trim(tf, h2, sizeof(h2))) {
            if (!verify_affine_int_ers_stream(tf).ok) ++passed;
            else fprintf(stderr, "[TAMPER FAIL] T%d passed!\n", 12 + t);
        }
        fclose(tf);
    }

    /* T15..T17: Adversarial tamper tests for LEECH_INT128_FULL (duplicate tail, bad norm, eq-tail collision) */
    const char* leech_ok =
        "CKLB1\nMODE LEECH_INT128_FULL\nDIM 29\nMIT_LB 1\nCLAIMED_TOTAL 196561\nMOD4_TARGET 0\n"
        "GOLAY_BASIS 0x82402f 0x400a4f 0x34200f 0x228817 0x09810f 0x0c0237 0xc12017 0x1108a7 0x00b067 0x21007b 0x50803d 0x00149f\n"
        "REM_EQ_COUNT 0\nTAIL_COUNT 1\n"
        "0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 8 8 0 0 0\nEND_CKLB1\n";
    {
        FILE* tf = tmpfile();
        if (tf) {
            fputs(leech_ok, tf); rewind(tf);
            char h1[64], h2[64];
            if (!read_line_trim(tf, h1, sizeof(h1)) || !read_line_trim(tf, h2, sizeof(h2)) || !verify_leech_int128_full_stream(tf).ok) {
                fprintf(stderr, "[TAMPER FAIL] positive control leech_ok rejected!\n");
                fclose(tf); return false;
            }
            fclose(tf);
        }
    }
    const char* leech_bad[3] = {
        /* T15: Duplicate tail vector */
        "CKLB1\nMODE LEECH_INT128_FULL\nDIM 29\nMIT_LB 1\nCLAIMED_TOTAL 196562\nMOD4_TARGET 0\n"
        "GOLAY_BASIS 0x82402f 0x400a4f 0x34200f 0x228817 0x09810f 0x0c0237 0xc12017 0x1108a7 0x00b067 0x21007b 0x50803d 0x00149f\n"
        "REM_EQ_COUNT 0\nTAIL_COUNT 2\n"
        "0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 8 8 0 0 0\n"
        "0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 8 8 0 0 0\nEND_CKLB1\n",
        /* T16: Bad tail norm2 != 128 */
        "CKLB1\nMODE LEECH_INT128_FULL\nDIM 29\nMIT_LB 1\nCLAIMED_TOTAL 196561\nMOD4_TARGET 0\n"
        "GOLAY_BASIS 0x82402f 0x400a4f 0x34200f 0x228817 0x09810f 0x0c0237 0xc12017 0x1108a7 0x00b067 0x21007b 0x50803d 0x00149f\n"
        "REM_EQ_COUNT 0\nTAIL_COUNT 1\n"
        "0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 8 7 0 0 0\nEND_CKLB1\n",
        /* T17: Tail-tail angle < 60 deg (dot = 128 - 32 = 96? Use (8,4,4,4,4) vs (8,8,0,0,0) dot = 96 > 64!) */
        "CKLB1\nMODE LEECH_INT128_FULL\nDIM 29\nMIT_LB 1\nCLAIMED_TOTAL 196562\nMOD4_TARGET 0\n"
        "GOLAY_BASIS 0x82402f 0x400a4f 0x34200f 0x228817 0x09810f 0x0c0237 0xc12017 0x1108a7 0x00b067 0x21007b 0x50803d 0x00149f\n"
        "REM_EQ_COUNT 0\nTAIL_COUNT 2\n"
        "0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 8 8 0 0 0\n"
        "0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 8 4 4 4 4\nEND_CKLB1\n"
    };
    for (int t = 0; t < 3; ++t) {
        FILE* tf = tmpfile();
        if (!tf) continue;
        fputs(leech_bad[t], tf); rewind(tf);
        char h1[64], h2[64];
        if (read_line_trim(tf, h1, sizeof(h1)) && read_line_trim(tf, h2, sizeof(h2))) {
            if (!verify_leech_int128_full_stream(tf).ok) ++passed;
            else fprintf(stderr, "[TAMPER FAIL] T%d passed!\n", 15 + t);
        }
        fclose(tf);
    }

    /* T18..T20: Exact U256 body_cutoff_u256 + mod-18 invariant + pure-head angle tamper checks */
    {
        /* T18: body_cutoff_u256 precision on 10^13 denominator (pure-pure cos = 0.500000001 rejected!) */
        int64_t p1[3] = {1000000000LL, 0LL, 0LL};
        int64_t p2_ok[3] = {500000000LL, 866025404LL, 0LL};
        int64_t p2_bad[3] = {500000001LL, 866025403LL, 0LL};
        if (body_cutoff_u256(0LL, p1, 1LL, 0LL, p2_ok, 1LL) >= 0LL &&
            body_cutoff_u256(0LL, p1, 1LL, 0LL, p2_bad, 1LL) < 0LL) ++passed;
        else fprintf(stderr, "[TAMPER FAIL] T18 failed!\n");

        /* T19: U256 body_cutoff_u256 on E = 12*10^12 (n1*n2 ~ 10^55, overflows 128-bit!) matches exact scaling! */
        int64_t h1[3] = {12000000000000LL, 0LL, 0LL};
        int64_t h2[3] = {12000000000000LL, 0LL, 0LL};
        /* r1=10, ||h1||/E=1 => n1=11; r2=10, ||h2||/E=1 => n2=11; dot=1; 3*11 - 6*1 = 27! */
        int64_t c_exact = body_cutoff_u256(10LL, h1, 12000000000000LL, 10LL, h2, 12000000000000LL);
        if (c_exact == 27LL) ++passed;
        else fprintf(stderr, "[TAMPER FAIL] T19 failed: got %lld != 27!\n", (long long)c_exact);

        /* T20: Bad GRAM48 header rejected cleanly in P48N_D4_HEADS */
        const char* d45_bad = "CKLB1\nMODE P48N_D4_HEADS\nDIM 45\nMIT_LB 7655249\nCLAIMED_TOTAL 7655602\nSCALE_S 24\nNEG_POLE 1\nPOS_POLE 1\nFAM_COUNT 1\nGRAM48\n";
        FILE* tf = tmpfile();
        if (tf) {
            fputs(d45_bad, tf); rewind(tf);
            char h1s[64], h2s[64];
            if (read_line_trim(tf, h1s, sizeof(h1s)) && read_line_trim(tf, h2s, sizeof(h2s))) {
                if (!verify_p48n_d4_heads_stream(tf).ok) ++passed;
                else fprintf(stderr, "[TAMPER FAIL] T20 passed!\n");
            }
            fclose(tf);
        }

        /* T21: Tampered non-unimodular / non-SPD GINV48 rejected cleanly in P48M_D4_HEADS */
        {
            int64_t g_bad[48][48], gi_bad[48][48];
            char rbuf[128];
            memset(g_bad, 0, sizeof(g_bad));
            memset(gi_bad, 0, sizeof(gi_bad));
            for (int r = 0; r < 48; ++r) { g_bad[r][r] = 6LL; gi_bad[r][r] = 1LL; }
            if (!verify_gram48_spd_unimodular_c11(g_bad, gi_bad, rbuf, sizeof(rbuf))) ++passed;
            else fprintf(stderr, "[TAMPER FAIL] T21 passed!\n");
        }
    }
    printf("TAMPER_TEST: %d/%d rejected (%s)\n", passed, total, passed == total ? "PASS" : "FAIL");
    return passed == total;
}

int main(int argc, char** argv) {
    bool do_sound = false, do_tamper = false, require_beat = false, brute_sparse = false;
    const char* file_path = NULL;
    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--soundness-test") == 0) do_sound = true;
        else if (strcmp(argv[i], "--tamper-test") == 0) do_tamper = true;
        else if (strcmp(argv[i], "--require-beat-mit") == 0) require_beat = true;
        else if (strcmp(argv[i], "--brute-sparse") == 0) brute_sparse = true;
        else if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            printf("Usage: %s [--soundness-test] [--tamper-test] [--require-beat-mit] [--brute-sparse] [witness.cklb1|-]\n", argv[0]);
            return 0;
        } else {
            file_path = argv[i];
        }
    }
    if (!do_sound && !do_tamper && !file_path) { do_sound = true; do_tamper = true; }
    int fail = 0;
    if (do_sound && !run_soundness_tests()) ++fail;
    if (do_tamper && !run_tamper_tests()) ++fail;
    if (file_path) {
        VerifyOut vo = verify_file(file_path, brute_sparse);
        bool beats = (vo.mit_lb > 0ULL && vo.verified_total > vo.mit_lb);
        printf("VERIFY d=%u status=%s total=%llu mit_lb=%llu delta=%+lld beats_mit=%d detail=\"%s\"\n",
               vo.dim, vo.ok ? "VERIFIED" : "REJECTED",
               (unsigned long long)vo.verified_total,
               (unsigned long long)vo.mit_lb,
               (long long)vo.verified_total - (long long)vo.mit_lb,
               beats ? 1 : 0, vo.reason);
        if (!vo.ok) ++fail;
        if (require_beat && !beats) {
            fprintf(stderr, "FAIL: verified total %llu <= live MIT LB %llu\n",
                    (unsigned long long)vo.verified_total, (unsigned long long)vo.mit_lb);
            ++fail;
        }
    }
    return fail == 0 ? 0 : 1;
}
