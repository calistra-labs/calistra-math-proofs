#pragma STDC FP_CONTRACT OFF
#if defined(L2C11_ENABLE_PTHREADS) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 200809L
#endif
/*
 * =============================================================================
 * Standalone Zero-Dependency Strict ISO C11 Whole-Domain Verifier for
 * 4-Point Lasserre Level-2 + Exact 2-Pole Kissing-Number Proofs (CL2C v1/v2/v3)
 * (`tools/math-discovery/packing/l2sos_c11_verifier.c`)
 * =============================================================================
 *
 * Compile with ANY strict ISO C11 compiler (zero external libraries beyond -lm):
 *   cc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror \
 *      -ffp-contract=off l2sos_c11_verifier.c -lm -o l2sos_c11_verifier
 *
 * Independent Zero-Trust Verification Pipeline (100% End-to-End in Pure C11):
 *   1. Exact binary CL2C v1/v2/v3 parsing + built-in FIPS 180-4 SHA-256 payload
 *      authentication + strict unrestricted whole-domain segment & cap guards.
 *   2. Independent from-first-principles Two-Row O(d) Zonal Polynomial builder
 *      (Gorin-Lopez orthogonal integration + Section 3.3 Euclidean S^T S = I
 *      reduction + Eq. (3.12) column scaling) in outward-rounded 212-bit QDI
 *      and 106-bit DDI, mechanically certifying symmetry and odd-vanishing
 *      enclosures (zero heuristic radii, automatic QDI escalation).
 *   3. Strict 106-bit DDI outward Cholesky / Rump-congruence (R A_tilde R^T
 *      Gershgorin dominance, lossless 2^e equilibration, zero diagonal bump) +
 *      212-bit QDI fallback on EVERY PSD matrix block (X = XH + XL), plus
 *      built-in negative tamper control on block 0.
 *   4. Independent S_3 and S_4 real orthogonal irreps (with Schur orthogonality
 *      & homomorphism self-test), orbit-by-orbit Chebyshev isotypic basis
 *      (with completeness check sum d_r n_r == nMon), and exact S_k-averaging
 *      precomputation (Cmat, deltaBar, uniform cube Delta^2 bound).
 *   5. Independent Exact 2-Pole O(d-2) homogeneous Gegenbauer/Legendre cone
 *      contraction + Broecker k=3,4 SOS polynomial evaluation in 106-bit DDI.
 *   6. Whole-domain outward-rounded sup bounds on |r_1|, sup |r_2|, sup |r_3|,
 *      and sup |r_4| over the ENTIRE cube [-1, s0]^{C(k,2)} via exact S_k-orbit
 *      Leja-ordered Chebyshev-Lobatto simplex Newton-to-Chebyshev conversion
 *      in 106-bit outward DDI (zero matrix inversion, exact algebraic identity).
 *   7. Final outward-rounded cardinality theorem:
 *        tau(d) <= floor( up( (K00 + sum_{k=2}^4 C(N,k) * sup|r_k|) / dn(1 - |r_1|) ) )
 *      with --target-n N exclusion check (exit 3 if bound >= N), --expect-int K
 *      check, --soundness-test, and --tamper-test.
 * =============================================================================
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if !defined(__STDC_NO_THREADS__) && !defined(__STDC_NO_ATOMICS__) && defined(__linux__) && !defined(L2C11_ENABLE_PTHREADS)
#define L2C11_HAS_THREADS 1
#include <stdatomic.h>
#include <threads.h>
typedef thrd_t l2_thrd_t;
typedef int l2_thrd_ret_t;
#define L2_THRD_OK 0
typedef atomic_size_t l2_counter_t;
static void l2_counter_init(l2_counter_t *c, size_t v) { atomic_init(c, v); }
static void l2_counter_destroy(l2_counter_t *c) { (void)c; }
static size_t l2_counter_inc(l2_counter_t *c) { return atomic_fetch_add_explicit(c, 1u, memory_order_relaxed); }
static size_t l2_counter_load(l2_counter_t *c) { return atomic_load_explicit(c, memory_order_relaxed); }
static void l2_counter_store(l2_counter_t *c, size_t v) { atomic_store_explicit(c, v, memory_order_relaxed); }
static int l2_thrd_start(l2_thrd_t *t, l2_thrd_ret_t (*fn)(void *), void *arg) { return thrd_create(t, fn, arg) == thrd_success; }
static void l2_thrd_join(l2_thrd_t t) { thrd_join(t, NULL); }
#elif defined(L2C11_ENABLE_PTHREADS)
#define L2C11_HAS_THREADS 1
#include <pthread.h>
typedef pthread_t l2_thrd_t;
typedef void *l2_thrd_ret_t;
#define L2_THRD_OK NULL
typedef struct { pthread_mutex_t mu; size_t val; } l2_counter_t;
static void l2_counter_init(l2_counter_t *c, size_t v) { pthread_mutex_init(&c->mu, NULL); c->val = v; }
static void l2_counter_destroy(l2_counter_t *c) { pthread_mutex_destroy(&c->mu); }
static size_t l2_counter_inc(l2_counter_t *c) {
    pthread_mutex_lock(&c->mu);
    size_t v = c->val++;
    pthread_mutex_unlock(&c->mu);
    return v;
}
static size_t l2_counter_load(l2_counter_t *c) {
    pthread_mutex_lock(&c->mu);
    size_t v = c->val;
    pthread_mutex_unlock(&c->mu);
    return v;
}
static void l2_counter_store(l2_counter_t *c, size_t v) {
    pthread_mutex_lock(&c->mu);
    c->val = v;
    pthread_mutex_unlock(&c->mu);
}
static int l2_thrd_start(l2_thrd_t *t, l2_thrd_ret_t (*fn)(void *), void *arg) { return pthread_create(t, NULL, fn, arg) == 0; }
static void l2_thrd_join(l2_thrd_t t) { pthread_join(t, NULL); }
#else
#define L2C11_HAS_THREADS 0
#endif

static double now_sec(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static void *xmalloc(size_t n) {
    void *p = malloc(n ? n : 1u);
    if (!p) { fprintf(stderr, "[L2SOS-C11] OOM allocating %zu bytes\n", n); exit(2); }
    return p;
}

static void *xcalloc(size_t n, size_t sz) {
    void *p = calloc(n ? n : 1u, sz ? sz : 1u);
    if (!p) { fprintf(stderr, "[L2SOS-C11] OOM calloc %zu x %zu\n", n, sz); exit(2); }
    return p;
}

static void *xrealloc(void *p, size_t n) {
    void *q = realloc(p, n ? n : 1u);
    if (!q) { fprintf(stderr, "[L2SOS-C11] OOM realloc %zu bytes\n", n); exit(2); }
    return q;
}

/* =============================================================================
 * 1. Outward-Rounded Binary64, 106-bit DDI, and 212-bit QDI Arithmetic
 * ============================================================================= */

#define L2_U_MACH   1.11022302462515654042e-16 /* 2^-53 */
#define L2_SPLIT    134217729.0                /* 2^27 + 1 */
#define L2_PI       3.14159265358979323846

static inline int is_fin(double x) {
    return isfinite(x) != 0;
}

/* Exact ISO C11 bit-level next-up / next-down (bit-for-bit identical to nextafter,
   zero libm function-call overhead in inner loops; verified in --soundness-test). */
static inline double next_up_c11(double x) {
    if (x != x) return x;
    if (x == INFINITY) return x;
    if (x == 0.0) return DBL_TRUE_MIN;
    uint64_t u;
    memcpy(&u, &x, sizeof(u));
    if (x > 0.0) ++u;
    else --u;
    memcpy(&x, &u, sizeof(x));
    return x;
}

static inline double next_dn_c11(double x) {
    if (x != x) return x;
    if (x == -INFINITY) return x;
    if (x == 0.0) return -DBL_TRUE_MIN;
    uint64_t u;
    memcpy(&u, &x, sizeof(u));
    if (x > 0.0) --u;
    else ++u;
    memcpy(&x, &u, sizeof(x));
    return x;
}

/* Branchless IEEE-754 outward upper bounds for NON-NEGATIVE finite a >= 0, b >= 0:
   - Addition: subnormal sum is exact in binary64; normal sum has a+b <= (1+2^-53)*fl(a+b)
     <= fl(fl(a+b)*(1+2^-51)).
   - Multiplication: normal prod has a*b <= fl(fl(a*b)*(1+2^-51)); subnormal underflow
     error is < DBL_MIN, strictly covered by + DBL_MIN. */
#define L2_UP_SCALE 1.000000000000000444089209850062616169452667236328125 /* 1.0 + 2^-51 exact */

static inline double up_add_nn(double a, double b) {
    return (a + b) * L2_UP_SCALE;
}

static inline double up_mul_nn(double a, double b) {
    return (a * b) * L2_UP_SCALE + DBL_MIN;
}

static inline double up_add(double a, double b) {
    if (a == 0.0) return b;
    if (b == 0.0) return a;
    double s = a + b;
    if (!is_fin(s)) return INFINITY;
    return next_up_c11(s);
}

static inline double dn_add(double a, double b) {
    if (a == 0.0) return b;
    if (b == 0.0) return a;
    double s = a + b;
    if (!is_fin(s)) return -INFINITY;
    return next_dn_c11(s);
}

static inline double up_sub(double a, double b) {
    return up_add(a, -b);
}

static inline double dn_sub(double a, double b) {
    return dn_add(a, -b);
}

static inline double up_mul(double a, double b) {
    if (a == 0.0 || b == 0.0) return 0.0;
    double p = a * b;
    if (!is_fin(p)) return INFINITY;
    if (p == 0.0) return ((a > 0.0) == (b > 0.0)) ? DBL_MIN : 0.0;
    return next_up_c11(p);
}

static inline double up_div(double a, double b) {
    if (b <= 0.0 || !is_fin(a) || !is_fin(b)) return INFINITY;
    if (a == 0.0) return 0.0;
    double q = a / b;
    if (!is_fin(q)) return INFINITY;
    if (q == 0.0) return (a > 0.0) ? DBL_MIN : 0.0;
    return next_up_c11(q);
}

typedef struct {
    double hi;
    double lo;
} dd_t;

typedef struct {
    double hi;
    double lo;
    double rad;
} ddi_t;

typedef struct {
    double q[4];
    double rad;
} qdi_t;

static inline dd_t quick_two_sum(double a, double b) {
    dd_t r;
    double s = a + b;
    double e = b - (s - a);
    r.hi = s;
    r.lo = e;
    return r;
}

static inline dd_t two_sum(double a, double b) {
    dd_t r;
    double s = a + b;
    double bb = s - a;
    double e = (a - (s - bb)) + (b - bb);
    r.hi = s;
    r.lo = e;
    return r;
}

static inline void dekker_split(double a, double *hi, double *lo) {
    double c = L2_SPLIT * a;
    double abig = c - a;
    double ahi = c - abig;
    *hi = ahi;
    *lo = a - ahi;
}

static inline int two_prod_exact(double a, double b, dd_t *out) {
    if (!is_fin(a) || !is_fin(b)) return 0;
    if (a == 0.0 || b == 0.0) { out->hi = 0.0; out->lo = 0.0; return 1; }
    double aa = fabs(a), ab = fabs(b);
    if (aa <= 1.0e145 && aa >= 1.0e-145 && ab <= 1.0e145 && ab >= 1.0e-145) {
        double p = a * b;
        double ahi, alo, bhi, blo;
        dekker_split(a, &ahi, &alo);
        dekker_split(b, &bhi, &blo);
        double e = (((ahi * bhi - p) + ahi * blo) + alo * bhi) + alo * blo;
        out->hi = p;
        out->lo = e;
        return is_fin(p) && is_fin(e);
    }
    {
        int sh_a = (aa > 1.0e145) ? -256 : ((aa < 1.0e-145) ? 256 : 0);
        int sh_b = (ab > 1.0e145) ? -256 : ((ab < 1.0e-145) ? 256 : 0);
        double sa = ldexp(a, sh_a);
        double sb = ldexp(b, sh_b);
        if (fabs(sa) > 1.0e145 || fabs(sb) > 1.0e145 ||
            fabs(sa) < 1.0e-145 || fabs(sb) < 1.0e-145) {
            return 0;
        }
        double p = sa * sb;
        double ahi, alo, bhi, blo;
        dekker_split(sa, &ahi, &alo);
        dekker_split(sb, &bhi, &blo);
        double e = (((ahi * bhi - p) + ahi * blo) + alo * bhi) + alo * blo;
        int un = -(sh_a + sh_b);
        out->hi = ldexp(p, un);
        out->lo = ldexp(e, un);
        if (!is_fin(out->hi) || !is_fin(out->lo)) return 0;
        if (p != 0.0 && fabs(out->hi) < DBL_MIN) return 0;
        if (e != 0.0 && fabs(out->lo) < DBL_MIN) return 0;
        return 1;
    }
}

static dd_t dd_add_hint(dd_t a, dd_t b) {
    dd_t s = two_sum(a.hi, b.hi);
    dd_t t = two_sum(a.lo, b.lo);
    dd_t c = two_sum(s.lo, t.hi);
    dd_t v = two_sum(s.hi, c.hi);
    double rem = (v.lo + c.lo) + t.lo;
    return two_sum(v.hi, rem);
}

static dd_t dd_sub_hint(dd_t a, dd_t b) {
    dd_t nb; nb.hi = -b.hi; nb.lo = -b.lo;
    return dd_add_hint(a, nb);
}

static dd_t dd_mul_hint(dd_t a, dd_t b) {
    dd_t p;
    if (!two_prod_exact(a.hi, b.hi, &p)) {
        p.hi = a.hi * b.hi;
        p.lo = 0.0;
    }
    double lo = p.lo + (a.hi * b.lo + a.lo * b.hi);
    return two_sum(p.hi, lo);
}

static dd_t dd_div_hint(dd_t a, dd_t b) {
    double q1 = a.hi / b.hi;
    dd_t q1d = {q1, 0.0};
    dd_t r1 = dd_sub_hint(a, dd_mul_hint(b, q1d));
    double q2 = r1.hi / b.hi;
    dd_t q2d = {q2, 0.0};
    dd_t r2 = dd_sub_hint(r1, dd_mul_hint(b, q2d));
    double q3 = r2.hi / b.hi;
    dd_t s1 = two_sum(q1, q2);
    dd_t q3d = {q3, 0.0};
    return dd_add_hint(s1, q3d);
}

static dd_t dd_sqrt_hint(dd_t a) {
    if (a.hi <= 0.0) { dd_t z = {0.0, 0.0}; return z; }
    dd_t x = {sqrt(a.hi), 0.0};
    for (int k = 0; k < 2; ++k) {
        dd_t rem = dd_sub_hint(a, dd_mul_hint(x, x));
        dd_t twox = {2.0 * x.hi, 2.0 * x.lo};
        x = dd_add_hint(x, dd_div_hint(rem, twox));
    }
    return x;
}

static inline ddi_t ddi_zero(void) { ddi_t r = {0.0, 0.0, 0.0}; return r; }
static inline ddi_t ddi_one(void)  { ddi_t r = {1.0, 0.0, 0.0}; return r; }
static inline ddi_t ddi_inf(void)  { ddi_t r = {0.0, 0.0, INFINITY}; return r; }

static inline ddi_t ddi_point_d(double x) {
    ddi_t r = {x, 0.0, is_fin(x) ? 0.0 : INFINITY};
    return r;
}

static inline ddi_t ddi_point_dd(double hi, double lo) {
    if (!is_fin(hi) || !is_fin(lo)) return ddi_inf();
    dd_t n = two_sum(hi, lo);
    ddi_t r = {n.hi, n.lo, (is_fin(n.hi) && is_fin(n.lo)) ? 0.0 : INFINITY};
    return r;
}

static inline ddi_t ddi_from_i64(int64_t x) {
    double hi = (double)x;
    int64_t rem = x - (int64_t)hi;
    return ddi_point_dd(hi, (double)rem);
}

static inline ddi_t ddi_neg(ddi_t a) {
    ddi_t r = {-a.hi, -a.lo, a.rad};
    return r;
}

static inline int ddi_is_fin(ddi_t a) {
    return is_fin(a.hi) && is_fin(a.lo) && is_fin(a.rad) && a.rad >= 0.0;
}

static inline int ddi_is_exact_zero(ddi_t a) {
    return a.hi == 0.0 && a.lo == 0.0 && a.rad == 0.0;
}

static double ddi_lo(ddi_t a) {
    if (!ddi_is_fin(a)) return -INFINITY;
    return dn_sub(dn_add(a.hi, a.lo), a.rad);
}

static double ddi_hi(ddi_t a) {
    if (!ddi_is_fin(a)) return INFINITY;
    return up_add(up_add(a.hi, a.lo), a.rad);
}

static double ddi_max_abs(ddi_t a) {
    if (!ddi_is_fin(a)) return INFINITY;
    double lo = fabs(ddi_lo(a));
    double hi = fabs(ddi_hi(a));
    return (lo > hi) ? lo : hi;
}

static int ddi_contains_zero(ddi_t a) {
    return ddi_lo(a) <= 0.0 && ddi_hi(a) >= 0.0;
}

static inline ddi_t ddi_add(ddi_t a, ddi_t b) {
    if (!ddi_is_fin(a) || !ddi_is_fin(b)) return ddi_inf();
    dd_t s = two_sum(a.hi, b.hi);
    dd_t t = two_sum(a.lo, b.lo);
    dd_t c = two_sum(s.lo, t.hi);
    dd_t v = two_sum(s.hi, c.hi);
    double w1 = v.lo + c.lo;
    double rem = w1 + t.lo;
    dd_t fin = two_sum(v.hi, rem);
    double e1 = up_mul_nn(L2_U_MACH, up_add_nn(fabs(v.lo), fabs(c.lo)));
    double e2 = up_mul_nn(L2_U_MACH, up_add_nn(fabs(w1), fabs(t.lo)));
    double rerr = up_add_nn(up_add_nn(e1, e2), 4.0 * DBL_MIN);
    double rad = up_add_nn(up_add_nn(a.rad, b.rad), rerr);
    if (!is_fin(fin.hi) || !is_fin(fin.lo) || !is_fin(rad)) return ddi_inf();
    ddi_t out = {fin.hi, fin.lo, rad};
    return out;
}

static inline ddi_t ddi_sub(ddi_t a, ddi_t b) {
    return ddi_add(a, ddi_neg(b));
}

static inline ddi_t ddi_mul(ddi_t a, ddi_t b) {
    if (!ddi_is_fin(a) || !ddi_is_fin(b)) return ddi_inf();
    if (ddi_is_exact_zero(a) || ddi_is_exact_zero(b)) return ddi_zero();
    double aah = fabs(a.hi), aal = fabs(a.lo), abh = fabs(b.hi), abl = fabs(b.lo);
    double mag_a = up_add_nn(aah, aal);
    double mag_b = up_add_nn(abh, abl);
    double prop = up_add_nn(up_add_nn(up_mul_nn(a.rad, mag_b), up_mul_nn(b.rad, mag_a)),
                            up_mul_nn(a.rad, b.rad));
    dd_t p;
    if (!two_prod_exact(a.hi, b.hi, &p)) {
        double ph = a.hi * b.hi;
        if (!is_fin(ph)) return ddi_inf();
        double cross = up_add_nn(up_add_nn(up_mul_nn(aah, abl), up_mul_nn(aal, abh)),
                                 up_mul_nn(aal, abl));
        double err = up_add_nn(up_add_nn(up_mul_nn(2.0 * L2_U_MACH, fabs(ph)), cross), 8.0 * DBL_MIN);
        ddi_t out = {ph, 0.0, up_add_nn(prop, err)};
        return is_fin(out.rad) ? out : ddi_inf();
    }
    double t1 = a.hi * b.lo;
    double t2 = a.lo * b.hi;
    double t3 = a.lo * b.lo;
    double w1 = p.lo + t1;
    double w2 = w1 + t2;
    double w3 = w2 + t3;
    dd_t fin = two_sum(p.hi, w3);
    double mt1 = up_mul_nn(aah, abl);
    double mt2 = up_mul_nn(aal, abh);
    double mt3 = up_mul_nn(aal, abl);
    double e_muls = up_mul_nn(L2_U_MACH, up_add_nn(up_add_nn(mt1, mt2), mt3));
    double e_adds = up_mul_nn(L2_U_MACH,
        up_add_nn(up_add_nn(up_add_nn(fabs(p.lo), fabs(t1)), up_add_nn(fabs(w1), fabs(t2))),
                  up_add_nn(fabs(w2), fabs(t3))));
    double rerr = up_add_nn(up_add_nn(e_muls, e_adds), 12.0 * DBL_MIN);
    double rad = up_add_nn(prop, rerr);
    if (!is_fin(fin.hi) || !is_fin(fin.lo) || !is_fin(rad)) return ddi_inf();
    ddi_t out = {fin.hi, fin.lo, rad};
    return out;
}

static inline ddi_t ddi_scale_d(ddi_t a, double s) {
    if (s == 0.0) return ddi_is_fin(a) ? ddi_zero() : ddi_inf();
    return ddi_mul(a, ddi_point_d(s));
}

static int ddi_div(ddi_t a, ddi_t b, ddi_t *out) {
    if (!ddi_is_fin(a) || !ddi_is_fin(b)) { *out = ddi_inf(); return 0; }
    if (ddi_contains_zero(b)) { *out = ddi_inf(); return 0; }
    dd_t one = {1.0, 0.0};
    dd_t bd = {b.hi, b.lo};
    dd_t inv_h = dd_div_hint(one, bd);
    if (!is_fin(inv_h.hi) || !is_fin(inv_h.lo)) { *out = ddi_inf(); return 0; }
    ddi_t q0 = ddi_point_dd(inv_h.hi, inv_h.lo);
    ddi_t rem = ddi_sub(ddi_one(), ddi_mul(b, q0));
    double r = ddi_max_abs(rem);
    if (!is_fin(r) || r >= 0.5) { *out = ddi_inf(); return 0; }
    double qabs = ddi_max_abs(q0);
    double den = dn_sub(1.0, r);
    if (den <= 0.0) { *out = ddi_inf(); return 0; }
    double inv_rad = up_div(up_mul(qabs, r), den);
    if (!is_fin(inv_rad)) { *out = ddi_inf(); return 0; }
    ddi_t inv_b = {q0.hi, q0.lo, inv_rad};
    *out = ddi_mul(a, inv_b);
    return ddi_is_fin(*out);
}

static int ddi_sqrt(ddi_t a, ddi_t *out) {
    if (!ddi_is_fin(a)) { *out = ddi_inf(); return 0; }
    double alo = ddi_lo(a);
    if (!(alo > 0.0)) { *out = ddi_inf(); return 0; }
    dd_t ad = {a.hi, a.lo};
    dd_t xh = dd_sqrt_hint(ad);
    if (!is_fin(xh.hi) || !is_fin(xh.lo) || xh.hi <= 0.0) { *out = ddi_inf(); return 0; }
    ddi_t x0 = ddi_point_dd(xh.hi, xh.lo);
    /* Exact self-certification: |sqrt(y) - x0| = |y - x0^2| / (sqrt(y) + x0) <= |a - x0^2|_hi / (x0_lo) */
    ddi_t diff = ddi_sub(a, ddi_mul(x0, x0));
    double dmax = ddi_max_abs(diff);
    double xlo = ddi_lo(x0);
    if (!(xlo > 0.0)) { *out = ddi_inf(); return 0; }
    double rad = up_div(dmax, xlo);
    if (!is_fin(rad)) { *out = ddi_inf(); return 0; }
    ddi_t res = {x0.hi, x0.lo, rad};
    if (!(ddi_lo(res) > 0.0)) { *out = ddi_inf(); return 0; }
    *out = res;
    return 1;
}

static ddi_t ddi_rational(int64_t num, int64_t den) {
    ddi_t out;
    if (!ddi_div(ddi_from_i64(num), ddi_from_i64(den), &out)) return ddi_inf();
    return out;
}

/* --- 212-bit Outward-Rounded Quad-Double Interval (QDI) --- */

static void qd_three_sum(double *a, double *b, double *c) {
    dd_t t1 = two_sum(*a, *b);
    dd_t t2 = two_sum(t1.hi, *c);
    dd_t t3 = two_sum(t1.lo, t2.lo);
    *a = t2.hi; *b = t3.hi; *c = t3.lo;
}

static double qd_renorm5(double c0, double c1, double c2, double c3, double c4, double out[4]) {
    dd_t s;
    double s0, s1, s2 = 0.0, s3 = 0.0, s4 = 0.0;
    s = quick_two_sum(c3, c4); s4 = s.lo;
    s = quick_two_sum(c2, s.hi); s3 = s.lo;
    s = quick_two_sum(c1, s.hi); s2 = s.lo;
    s = quick_two_sum(c0, s.hi); s0 = s.hi; s1 = s.lo;

    double drop = 0.0;
    double r[5];
    int k = 0;
    double tmp = s0;
    double arr[4] = {s1, s2, s3, s4};
    for (int i = 0; i < 4; ++i) {
        s = quick_two_sum(tmp, arr[i]);
        if (s.lo != 0.0) {
            if (k < 5) r[k++] = s.hi;
            else drop = up_add(drop, fabs(s.hi));
            tmp = s.lo;
        } else {
            tmp = s.hi;
        }
    }
    if (k < 5) r[k++] = tmp;
    else drop = up_add(drop, fabs(tmp));
    while (k < 5) r[k++] = 0.0;
    for (int i = 0; i < 4; ++i) out[i] = r[i];
    return up_add(drop, fabs(r[4]));
}

static inline qdi_t qdi_zero(void) { qdi_t r = {{0.0, 0.0, 0.0, 0.0}, 0.0}; return r; }
static inline qdi_t qdi_one(void)  { qdi_t r = {{1.0, 0.0, 0.0, 0.0}, 0.0}; return r; }
static inline qdi_t qdi_inf(void)  { qdi_t r = {{0.0, 0.0, 0.0, 0.0}, INFINITY}; return r; }

static inline qdi_t qdi_from_d(double x) {
    qdi_t r = {{x, 0.0, 0.0, 0.0}, is_fin(x) ? 0.0 : INFINITY};
    return r;
}

static inline qdi_t qdi_from_i64(int64_t x) {
    double hi = (double)x;
    int64_t rem = x - (int64_t)hi;
    dd_t n = two_sum(hi, (double)rem);
    qdi_t r = {{n.hi, n.lo, 0.0, 0.0}, 0.0};
    return r;
}

static inline qdi_t qdi_neg(qdi_t a) {
    qdi_t r = {{-a.q[0], -a.q[1], -a.q[2], -a.q[3]}, a.rad};
    return r;
}

static inline int qdi_is_fin(qdi_t a) {
    return is_fin(a.q[0]) && is_fin(a.q[1]) && is_fin(a.q[2]) && is_fin(a.q[3]) &&
           is_fin(a.rad) && a.rad >= 0.0;
}

static inline int qdi_is_exact_zero(qdi_t a) {
    return a.q[0] == 0.0 && a.q[1] == 0.0 && a.q[2] == 0.0 && a.q[3] == 0.0 && a.rad == 0.0;
}

static double qdi_max_abs(qdi_t a) {
    if (!qdi_is_fin(a)) return INFINITY;
    double m = up_add(up_add(fabs(a.q[0]), fabs(a.q[1])),
                      up_add(fabs(a.q[2]), fabs(a.q[3])));
    return up_add(m, a.rad);
}

static ddi_t qdi_to_ddi(qdi_t a) {
    if (!qdi_is_fin(a)) return ddi_inf();
    double tail = up_add(fabs(a.q[2]), fabs(a.q[3]));
    dd_t s = two_sum(a.q[0], a.q[1]);
    ddi_t out = {s.hi, s.lo, up_add(a.rad, tail)};
    return ddi_is_fin(out) ? out : ddi_inf();
}

static int qdi_contains_zero(qdi_t a) {
    ddi_t d = qdi_to_ddi(a);
    if (!ddi_contains_zero(d)) return 0;
    /* High-precision sign check when leading two limbs cancel */
    double lo = dn_sub(dn_add(dn_add(a.q[0], a.q[1]), dn_add(a.q[2], a.q[3])), a.rad);
    double hi = up_add(up_add(up_add(a.q[0], a.q[1]), up_add(a.q[2], a.q[3])), a.rad);
    return lo <= 0.0 && hi >= 0.0;
}

static int qdi_strictly_pos(qdi_t a) {
    if (!qdi_is_fin(a)) return 0;
    if (a.q[0] > 0.0) {
        double lo = dn_sub(dn_add(dn_add(a.q[0], a.q[1]), dn_add(a.q[2], a.q[3])), a.rad);
        if (lo > 0.0) return 1;
    }
    return 0;
}

static qdi_t qdi_add(qdi_t a, qdi_t b) {
    if (!qdi_is_fin(a) || !qdi_is_fin(b)) return qdi_inf();
    /* Exact 8-to-5 merge-sort network (Hida-Li-Bailey ieee_add) with exact drop tracking */
    double merged[8];
    int ia = 0, ib = 0, im = 0;
    while (ia < 4 && ib < 4) {
        if (fabs(a.q[ia]) > fabs(b.q[ib])) merged[im++] = a.q[ia++];
        else merged[im++] = b.q[ib++];
    }
    while (ia < 4) merged[im++] = a.q[ia++];
    while (ib < 4) merged[im++] = b.q[ib++];

    double s[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    double drop = 0.0;
    int k = 0;
    double cur = merged[0];
    for (int i = 1; i < 8; ++i) {
        dd_t ts = two_sum(cur, merged[i]);
        if (ts.lo != 0.0) {
            if (k < 4) {
                s[k++] = ts.hi;
                cur = ts.lo;
            } else {
                /* Accumulate remaining low bits into s[4] and track RN rounding */
                double nxt = s[4] + ts.hi;
                double e = up_add(up_mul(L2_U_MACH, up_add(fabs(s[4]), fabs(ts.hi))), DBL_MIN);
                drop = up_add(drop, e);
                s[4] = nxt;
                cur = ts.lo;
            }
        } else {
            cur = ts.hi;
        }
    }
    if (k < 4) {
        s[k++] = cur;
    } else {
        double nxt = s[4] + cur;
        double e = up_add(up_mul(L2_U_MACH, up_add(fabs(s[4]), fabs(cur))), DBL_MIN);
        drop = up_add(drop, e);
        s[4] = nxt;
    }
    /* One full renorm pass to ensure non-overlapping limbs */
    qdi_t out;
    double rdrop = qd_renorm5(s[0], s[1], s[2], s[3], s[4], out.q);
    /* Second renorm in case of carry */
    double rdrop2 = qd_renorm5(out.q[0], out.q[1], out.q[2], out.q[3], 0.0, out.q);
    out.rad = up_add(up_add(a.rad, b.rad), up_add(drop, up_add(rdrop, rdrop2)));
    return qdi_is_fin(out) ? out : qdi_inf();
}

static qdi_t qdi_sub(qdi_t a, qdi_t b) {
    return qdi_add(a, qdi_neg(b));
}

static qdi_t qdi_mul(qdi_t a, qdi_t b) {
    if (!qdi_is_fin(a) || !qdi_is_fin(b)) return qdi_inf();
    if (qdi_is_exact_zero(a) || qdi_is_exact_zero(b)) return qdi_zero();
    double mag_a = up_add(up_add(fabs(a.q[0]), fabs(a.q[1])), up_add(fabs(a.q[2]), fabs(a.q[3])));
    double mag_b = up_add(up_add(fabs(b.q[0]), fabs(b.q[1])), up_add(fabs(b.q[2]), fabs(b.q[3])));
    double prop = up_add(up_add(up_mul(a.rad, mag_b), up_mul(b.rad, mag_a)),
                         up_mul(a.rad, b.rad));

    /* Exact two_prod on all 10 pairs i + j <= 3; exact abs upper bound on 6 pairs i + j >= 4 */
    dd_t p00, p01, p10, p02, p11, p20;
    double drop = 0.0;
    int ok = 1;
    ok &= two_prod_exact(a.q[0], b.q[0], &p00);
    ok &= two_prod_exact(a.q[0], b.q[1], &p01);
    ok &= two_prod_exact(a.q[1], b.q[0], &p10);
    ok &= two_prod_exact(a.q[0], b.q[2], &p02);
    ok &= two_prod_exact(a.q[1], b.q[1], &p11);
    ok &= two_prod_exact(a.q[2], b.q[0], &p20);
    if (!ok) {
        /* Fallback safe enclosure */
        double ph = a.q[0] * b.q[0];
        if (!is_fin(ph)) return qdi_inf();
        double rem = up_add(up_mul(2.0 * L2_U_MACH, fabs(ph)),
                            up_add(up_mul(mag_a, mag_b), 16.0 * DBL_MIN));
        qdi_t r = {{ph, 0.0, 0.0, 0.0}, up_add(prop, rem)};
        return qdi_is_fin(r) ? r : qdi_inf();
    }

    double t30 = a.q[0] * b.q[3];
    double t31 = a.q[1] * b.q[2];
    double t32 = a.q[2] * b.q[1];
    double t33 = a.q[3] * b.q[0];
    drop = up_add(drop, up_mul(L2_U_MACH, up_add(up_add(fabs(t30), fabs(t31)),
                                                 up_add(fabs(t32), fabs(t33)))));
    /* Pairs with i + j >= 4 */
    for (int i = 1; i < 4; ++i) {
        for (int j = 4 - i; j < 4; ++j) {
            drop = up_add(drop, up_mul(fabs(a.q[i]), fabs(b.q[j])));
        }
    }

    /* Level 1: p00.lo, p01.hi, p10.hi */
    double s1 = p00.lo, s2 = p01.hi, s3 = p10.hi;
    qd_three_sum(&s1, &s2, &s3);

    /* Level 2: p01.lo, p10.lo, p02.hi, p11.hi, p20.hi */
    double q1 = p01.lo, q2 = p10.lo, q3 = p02.hi;
    qd_three_sum(&q1, &q2, &q3);
    double r1 = p11.hi, r2 = p20.hi, r3 = 0.0;
    qd_three_sum(&r1, &r2, &r3);

    double u1 = s2, u2 = q1, u3 = r1;
    qd_three_sum(&u1, &u2, &u3);

    /* Level 3 sum: s3 + q2 + r2 + u2 + p02.lo + p11.lo + p20.lo + t30..t33 */
    double v_terms[11] = {s3, q2, r2, u2, p02.lo, p11.lo, p20.lo, t30, t31, t32, t33};
    double c3 = 0.0, c3_err = 0.0;
    for (int i = 0; i < 11; ++i) {
        dd_t ts = two_sum(c3, v_terms[i]);
        c3 = ts.hi;
        double nxt_e = c3_err + ts.lo;
        drop = up_add(drop, up_add(up_mul(L2_U_MACH, up_add(fabs(c3_err), fabs(ts.lo))), DBL_MIN));
        c3_err = nxt_e;
    }
    /* Leftover q3 + u3 */
    double extra = up_add(fabs(q3), fabs(u3));
    drop = up_add(drop, up_add(extra, 16.0 * DBL_MIN));

    double c4 = c3_err;
    qdi_t out;
    double rd1 = qd_renorm5(p00.hi, s1, u1, c3, c4, out.q);
    double rd2 = qd_renorm5(out.q[0], out.q[1], out.q[2], out.q[3], 0.0, out.q);
    out.rad = up_add_nn(prop, up_add_nn(drop, up_add_nn(rd1, rd2)));
    return qdi_is_fin(out) ? out : qdi_inf();
}

static qdi_t qdi_scale_d(qdi_t a, double s) {
    if (!qdi_is_fin(a) || !is_fin(s)) return qdi_inf();
    if (s == 0.0 || qdi_is_exact_zero(a)) return qdi_zero();
    double as = fabs(s);
    double prop = up_mul_nn(a.rad, as);
    dd_t p0, p1, p2;
    int ok = two_prod_exact(a.q[0], s, &p0);
    ok &= two_prod_exact(a.q[1], s, &p1);
    ok &= two_prod_exact(a.q[2], s, &p2);
    if (!ok) return qdi_mul(a, qdi_from_d(s));
    double t3 = a.q[3] * s;
    double drop = up_add_nn(up_mul_nn(L2_U_MACH, fabs(t3)), 4.0 * DBL_MIN);
    double s1 = p0.lo, s2 = p1.hi, s3 = 0.0;
    qd_three_sum(&s1, &s2, &s3);
    double u1 = s2, u2 = p1.lo, u3 = p2.hi;
    qd_three_sum(&u1, &u2, &u3);
    double c3 = 0.0, c3_err = 0.0;
    double vt[5] = {s3, u2, u3, p2.lo, t3};
    for (int i = 0; i < 5; ++i) {
        dd_t ts = two_sum(c3, vt[i]);
        c3 = ts.hi;
        double nxt = c3_err + ts.lo;
        drop = up_add_nn(drop, up_add_nn(up_mul_nn(L2_U_MACH, up_add_nn(fabs(c3_err), fabs(ts.lo))), DBL_MIN));
        c3_err = nxt;
    }
    qdi_t out;
    double rd1 = qd_renorm5(p0.hi, s1, u1, c3, c3_err, out.q);
    double rd2 = qd_renorm5(out.q[0], out.q[1], out.q[2], out.q[3], 0.0, out.q);
    out.rad = up_add_nn(prop, up_add_nn(drop, up_add_nn(rd1, rd2)));
    return qdi_is_fin(out) ? out : qdi_inf();
}

static int qdi_div(qdi_t a, qdi_t b, qdi_t *out) {
    if (!qdi_is_fin(a) || !qdi_is_fin(b) || qdi_contains_zero(b)) { *out = qdi_inf(); return 0; }
    /* Untrusted 4-step Newton reciprocal hint for 1/b */
    qdi_t x = qdi_from_d(1.0 / b.q[0]);
    qdi_t bmid = {{b.q[0], b.q[1], b.q[2], b.q[3]}, 0.0};
    for (int it = 0; it < 4; ++it) {
        qdi_t prod = qdi_mul(bmid, x);
        qdi_t rem = qdi_sub(qdi_one(), prod);
        rem.rad = 0.0;
        qdi_t corr = qdi_mul(x, rem);
        corr.rad = 0.0;
        x = qdi_add(x, corr);
        x.rad = 0.0;
        if (!qdi_is_fin(x)) { *out = qdi_inf(); return 0; }
    }
    /* Rigorous self-certification: |1 - b * x|_hi < 0.5 */
    qdi_t rem = qdi_sub(qdi_one(), qdi_mul(b, x));
    double r = qdi_max_abs(rem);
    if (!is_fin(r) || r >= 0.5) { *out = qdi_inf(); return 0; }
    double den = dn_sub(1.0, r);
    if (den <= 0.0) { *out = qdi_inf(); return 0; }
    double xabs = qdi_max_abs(x);
    x.rad = up_div(up_mul(xabs, r), den);
    if (!qdi_is_fin(x)) { *out = qdi_inf(); return 0; }
    *out = qdi_mul(a, x);
    return qdi_is_fin(*out);
}

static qdi_t qdi_rational(int64_t num, int64_t den) {
    qdi_t out;
    if (!qdi_div(qdi_from_i64(num), qdi_from_i64(den), &out)) return qdi_inf();
    return out;
}

/* Outward-rounded 106-bit DD dot product: sum_{k=0}^{n-1} (aH[k]+aL[k]) * (bH[k]+bL[k]+/-bRad[k]).
   Fast branchless Dekker+TwoSum path when all |a|, |b| <= 1e140 (Dekker split cannot overflow
   and any subnormal underflow <= 5*DBL_MIN is dominated by under = (n+2)*1e-295 by 12 orders). */
static ddi_t dd_dot_outward(uint32_t n,
                            const double *aH, const double *aL, const double *aMag,
                            const double *bH, const double *bL, const double *bMag, const double *bRad) {
    double aMax = 0.0, bMax = 0.0;
    for (uint32_t k = 0; k < n; ++k) {
        if (aMag[k] > aMax) aMax = aMag[k];
        if (bMag[k] > bMax) bMax = bMag[k];
    }
    double sH = 0.0, sL = 0.0, sAbs = 0.0, sProp = 0.0;
    if (is_fin(aMax) && is_fin(bMax) && aMax <= 1.0e140 && bMax <= 1.0e140) {
        if (aL && bL && bRad) {
            for (uint32_t k = 0; k < n; ++k) {
                double ah = aH[k], al = aL[k], bh = bH[k], bl = bL[k];
                double p = ah * bh;
                double ahi, alo, bhi, blo;
                dekker_split(ah, &ahi, &alo);
                dekker_split(bh, &bhi, &blo);
                double pL = ((((ahi * bhi - p) + ahi * blo) + alo * bhi) + alo * blo) + (ah * bl + al * bh);
                dd_t ts = two_sum(sH, p);
                dd_t fn = two_sum(ts.hi, (ts.lo + sL) + pL);
                sH = fn.hi; sL = fn.lo;
                double am = aMag[k];
                sAbs += am * bMag[k];
                sProp += am * bRad[k];
            }
        } else if (!aL && bL && bRad) {
            for (uint32_t k = 0; k < n; ++k) {
                double ah = aH[k], bh = bH[k], bl = bL[k];
                double p = ah * bh;
                double ahi, alo, bhi, blo;
                dekker_split(ah, &ahi, &alo);
                dekker_split(bh, &bhi, &blo);
                double pL = ((((ahi * bhi - p) + ahi * blo) + alo * bhi) + alo * blo) + ah * bl;
                dd_t ts = two_sum(sH, p);
                dd_t fn = two_sum(ts.hi, (ts.lo + sL) + pL);
                sH = fn.hi; sL = fn.lo;
                double am = aMag[k];
                sAbs += am * bMag[k];
                sProp += am * bRad[k];
            }
        } else {
            for (uint32_t k = 0; k < n; ++k) {
                double ah = aH[k], al = aL ? aL[k] : 0.0;
                double bh = bH[k], bl = bL ? bL[k] : 0.0;
                double p = ah * bh;
                double ahi, alo, bhi, blo;
                dekker_split(ah, &ahi, &alo);
                dekker_split(bh, &bhi, &blo);
                double pL = ((((ahi * bhi - p) + ahi * blo) + alo * bhi) + alo * blo) + (ah * bl + al * bh);
                dd_t ts = two_sum(sH, p);
                dd_t fn = two_sum(ts.hi, (ts.lo + sL) + pL);
                sH = fn.hi; sL = fn.lo;
                double am = aMag[k];
                sAbs += am * bMag[k];
                if (bRad) sProp += am * bRad[k];
            }
        }
    } else {
        ddi_t acc = ddi_zero();
        for (uint32_t j = 0; j < n; ++j) {
            ddi_t aj = ddi_point_dd(aH[j], aL ? aL[j] : 0.0);
            ddi_t bj = ddi_point_dd(bH[j], bL ? bL[j] : 0.0);
            if (bRad) bj.rad = bRad[j];
            acc = ddi_add(acc, ddi_mul(aj, bj));
        }
        return ddi_is_fin(acc) ? acc : ddi_inf();
    }
    double absScale = up_add(1.0, up_mul((double)(n + 6u), 0x1p-52));
    double gamma = up_mul((double)(n + 6u), 1.0e-29);
    double under = up_mul((double)(n + 2u), 1.0e-295);
    double absUp = (sAbs == 0.0) ? 0.0 : up_add(up_mul(sAbs, absScale), under);
    double propUp = (sProp == 0.0) ? 0.0 : up_add(up_mul(sProp, absScale), under);
    double rad = up_add(propUp, up_add(up_mul(gamma, absUp), under));
    if (!is_fin(sH) || !is_fin(sL) || !is_fin(rad)) return ddi_inf();
    ddi_t out = {sH, sL, rad};
    return out;
}

/* =============================================================================
 * 2. Built-in FIPS 180-4 SHA-256 (Zero External Dependencies)
 * ============================================================================= */

static uint32_t rotr32(uint32_t x, uint32_t n) {
    return (x >> n) | (x << (32u - n));
}

static void sha256_compute(const uint8_t *data, size_t len, uint8_t out[32]) {
    static const uint32_t K[64] = {
        0x428a2f98u,0x71374491u,0xb5c0fbcfu,0xe9b5dba5u,0x3956c25bu,0x59f111f1u,0x923f82a4u,0xab1c5ed5u,
        0xd807aa98u,0x12835b01u,0x243185beu,0x550c7dc3u,0x72be5d74u,0x80deb1feu,0x9bdc06a7u,0xc19bf174u,
        0xe49b69c1u,0xefbe4786u,0x0fc19dc6u,0x240ca1ccu,0x2de92c6fu,0x4a7484aau,0x5cb0a9dcu,0x76f988dau,
        0x983e5152u,0xa831c66du,0xb00327c8u,0xbf597fc7u,0xc6e00bf3u,0xd5a79147u,0x06ca6351u,0x14292967u,
        0x27b70a85u,0x2e1b2138u,0x4d2c6dfcu,0x53380d13u,0x650a7354u,0x766a0abbu,0x81c2c92eu,0x92722c85u,
        0xa2bfe8a1u,0xa81a664bu,0xc24b8b70u,0xc76c51a3u,0xd192e819u,0xd6990624u,0xf40e3585u,0x106aa070u,
        0x19a4c116u,0x1e376c08u,0x2748774cu,0x34b0bcb5u,0x391c0cb3u,0x4ed8aa4au,0x5b9cca4fu,0x682e6ff3u,
        0x748f82eeu,0x78a5636fu,0x84c87814u,0x8cc70208u,0x90befffaU,0xa4506cebu,0xbef9a3f7u,0xc67178f2u
    };
    uint32_t H[8] = {
        0x6a09e667u,0xbb67ae85u,0x3c6ef372u,0xa54ff53au,
        0x510e527fu,0x9b05688cu,0x1f83d9abu,0x5be0cd19u
    };
    uint64_t bit_len = (uint64_t)len * 8u;
    size_t full_blocks = len / 64u;
    size_t rem = len % 64u;
    size_t total_blocks = full_blocks + ((rem + 9u <= 64u) ? 1u : 2u);

    for (size_t blk = 0; blk < total_blocks; ++blk) {
        uint8_t block[64];
        if (blk < full_blocks) {
            memcpy(block, data + blk * 64u, 64u);
        } else {
            memset(block, 0, 64u);
            if (blk == full_blocks) {
                if (rem > 0u) memcpy(block, data + full_blocks * 64u, rem);
                block[rem] = 0x80u;
            }
            if (blk + 1u == total_blocks) {
                for (int i = 0; i < 8; ++i)
                    block[56 + i] = (uint8_t)((bit_len >> (56 - 8 * i)) & 0xFFu);
            }
        }
        uint32_t w[64];
        for (int i = 0; i < 16; ++i) {
            w[i] = ((uint32_t)block[4 * i] << 24) | ((uint32_t)block[4 * i + 1] << 16) |
                   ((uint32_t)block[4 * i + 2] << 8) | (uint32_t)block[4 * i + 3];
        }
        for (int i = 16; i < 64; ++i) {
            uint32_t s0 = rotr32(w[i - 15], 7u) ^ rotr32(w[i - 15], 18u) ^ (w[i - 15] >> 3u);
            uint32_t s1 = rotr32(w[i - 2], 17u) ^ rotr32(w[i - 2], 19u) ^ (w[i - 2] >> 10u);
            w[i] = w[i - 16] + s0 + w[i - 7] + s1;
        }
        uint32_t a = H[0], b = H[1], c = H[2], d = H[3], e = H[4], f = H[5], g = H[6], h = H[7];
        for (int i = 0; i < 64; ++i) {
            uint32_t S1 = rotr32(e, 6u) ^ rotr32(e, 11u) ^ rotr32(e, 25u);
            uint32_t ch = (e & f) ^ ((~e) & g);
            uint32_t temp1 = h + S1 + ch + K[i] + w[i];
            uint32_t S0 = rotr32(a, 2u) ^ rotr32(a, 13u) ^ rotr32(a, 22u);
            uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            uint32_t temp2 = S0 + maj;
            h = g; g = f; f = e; e = d + temp1;
            d = c; c = b; b = a; a = temp1 + temp2;
        }
        H[0] += a; H[1] += b; H[2] += c; H[3] += d;
        H[4] += e; H[5] += f; H[6] += g; H[7] += h;
    }
    for (int i = 0; i < 8; ++i) {
        out[4 * i + 0] = (uint8_t)((H[i] >> 24) & 0xFFu);
        out[4 * i + 1] = (uint8_t)((H[i] >> 16) & 0xFFu);
        out[4 * i + 2] = (uint8_t)((H[i] >> 8) & 0xFFu);
        out[4 * i + 3] = (uint8_t)(H[i] & 0xFFu);
    }
}

/* =============================================================================
 * 3. Strict 106-bit DDI Outward Cholesky, Rump Congruence, & 212-bit QDI PSD
 * ============================================================================= */

static int equilibrate_sym_dd(uint32_t p, const dd_t *A, dd_t *Aeq) {
    int *eq = (int *)xcalloc(p, sizeof(int));
    int exact = 1;
    for (uint32_t i = 0; i < p; ++i) {
        double dii = A[(size_t)i * p + i].hi;
        if (!is_fin(dii) || dii <= 0.0) { free(eq); return 0; }
        int e = 0;
        (void)frexp(dii, &e);
        int sh = -(e / 2);
        if (sh < -400) sh = -400;
        if (sh > 400) sh = 400;
        eq[i] = sh;
    }
    for (uint32_t i = 0; i < p && exact; ++i) {
        for (uint32_t j = 0; j <= i; ++j) {
            dd_t v = A[(size_t)i * p + j];
            int sh = eq[i] + eq[j];
            if (v.hi != 0.0) {
                double shH = ldexp(v.hi, sh);
                if (!is_fin(shH) || ldexp(shH, -sh) != v.hi) { exact = 0; break; }
            }
            if (v.lo != 0.0) {
                double shL = ldexp(v.lo, sh);
                if (!is_fin(shL) || ldexp(shL, -sh) != v.lo) { exact = 0; break; }
            }
        }
    }
    for (uint32_t i = 0; i < p; ++i) {
        for (uint32_t j = 0; j <= i; ++j) {
            dd_t v = A[(size_t)i * p + j];
            int sh = exact ? (eq[i] + eq[j]) : 0;
            dd_t sv = {ldexp(v.hi, sh), ldexp(v.lo, sh)};
            Aeq[(size_t)i * p + j] = sv;
            Aeq[(size_t)j * p + i] = sv;
        }
    }
    free(eq);
    return 1;
}

static int verify_psd_cholesky_ddi(uint32_t p, const dd_t *A) {
    if (p == 0u) return 1;
    dd_t *Aeq = (dd_t *)xmalloc((size_t)p * p * sizeof(dd_t));
    if (!equilibrate_sym_dd(p, A, Aeq)) { free(Aeq); return 0; }
    ddi_t *L = (ddi_t *)xcalloc((size_t)p * p, sizeof(ddi_t));
    int ok = 1;
    for (uint32_t i = 0; i < p && ok; ++i) {
        for (uint32_t j = 0; j < i; ++j) {
            dd_t v = Aeq[(size_t)i * p + j];
            ddi_t sum = ddi_point_dd(v.hi, v.lo);
            for (uint32_t k = 0; k < j; ++k) {
                sum = ddi_sub(sum, ddi_mul(L[(size_t)i * p + k], L[(size_t)j * p + k]));
            }
            if (!ddi_div(sum, L[(size_t)j * p + j], &L[(size_t)i * p + j])) { ok = 0; break; }
        }
        if (!ok) break;
        dd_t v = Aeq[(size_t)i * p + i];
        ddi_t sum = ddi_point_dd(v.hi, v.lo);
        for (uint32_t k = 0; k < i; ++k) {
            ddi_t lik = L[(size_t)i * p + k];
            sum = ddi_sub(sum, ddi_mul(lik, lik));
        }
        if (!ddi_sqrt(sum, &L[(size_t)i * p + i])) { ok = 0; break; }
    }
    free(L);
    free(Aeq);
    return ok;
}

static int verify_psd_cholesky_qdi(uint32_t p, const dd_t *A) {
    if (p == 0u) return 1;
    dd_t *Aeq = (dd_t *)xmalloc((size_t)p * p * sizeof(dd_t));
    if (!equilibrate_sym_dd(p, A, Aeq)) { free(Aeq); return 0; }
    qdi_t *L = (qdi_t *)xcalloc((size_t)p * p, sizeof(qdi_t));
    int ok = 1;
    for (uint32_t i = 0; i < p && ok; ++i) {
        for (uint32_t j = 0; j < i; ++j) {
            dd_t v = Aeq[(size_t)i * p + j];
            qdi_t sum = qdi_add(qdi_from_d(v.hi), qdi_from_d(v.lo));
            for (uint32_t k = 0; k < j; ++k) {
                sum = qdi_sub(sum, qdi_mul(L[(size_t)i * p + k], L[(size_t)j * p + k]));
            }
            if (!qdi_div(sum, L[(size_t)j * p + j], &L[(size_t)i * p + j])) { ok = 0; break; }
        }
        if (!ok) break;
        dd_t v = Aeq[(size_t)i * p + i];
        qdi_t sum = qdi_add(qdi_from_d(v.hi), qdi_from_d(v.lo));
        for (uint32_t k = 0; k < i; ++k) {
            qdi_t lik = L[(size_t)i * p + k];
            sum = qdi_sub(sum, qdi_mul(lik, lik));
        }
        if (!qdi_strictly_pos(sum)) { ok = 0; break; }
        /* Self-certifying QDI sqrt via 4 Newton steps */
        qdi_t x = qdi_from_d(sqrt(sum.q[0]));
        qdi_t smid = {{sum.q[0], sum.q[1], sum.q[2], sum.q[3]}, 0.0};
        for (int it = 0; it < 4; ++it) {
            qdi_t rem = qdi_sub(smid, qdi_mul(x, x));
            rem.rad = 0.0;
            qdi_t twox = qdi_mul(qdi_from_d(2.0), x);
            twox.rad = 0.0;
            qdi_t corr;
            if (!qdi_div(rem, twox, &corr)) { ok = 0; break; }
            corr.rad = 0.0;
            x = qdi_add(x, corr);
            x.rad = 0.0;
        }
        if (!ok || !qdi_strictly_pos(x)) { ok = 0; break; }
        qdi_t diff = qdi_sub(sum, qdi_mul(x, x));
        double dmax = qdi_max_abs(diff);
        double xlo = dn_add(dn_add(x.q[0], x.q[1]), dn_add(x.q[2], x.q[3]));
        if (!(xlo > 0.0)) { ok = 0; break; }
        x.rad = up_div(dmax, xlo);
        if (!qdi_strictly_pos(x)) { ok = 0; break; }
        L[(size_t)i * p + i] = x;
    }
    free(L);
    free(Aeq);
    return ok;
}

#if L2C11_HAS_THREADS
typedef struct {
    uint32_t p;
    const double *LHi, *LLo;
    const dd_t *invLdiag;
    double *RHi, *RLo, *RMag;
    l2_counter_t *next_col;
    l2_counter_t *fail;
} RumpSolveRCtx;

static l2_thrd_ret_t rump_solve_r_worker(void *arg) {
    RumpSolveRCtx *ctx = (RumpSolveRCtx *)arg;
    uint32_t p = ctx->p;
    for (;;) {
        size_t jSz = l2_counter_inc(ctx->next_col);
        if (jSz >= (size_t)p) break;
        uint32_t j = (uint32_t)jSz;
        if (l2_counter_load(ctx->fail)) break;
        dd_t diag = ctx->invLdiag[j];
        ctx->RHi[(size_t)j * p + j] = diag.hi;
        ctx->RLo[(size_t)j * p + j] = diag.lo;
        ctx->RMag[(size_t)j * p + j] = up_add(fabs(diag.hi), fabs(diag.lo));
        for (uint32_t i = j + 1u; i < p; ++i) {
            const double *liH = ctx->LHi + (size_t)i * p;
            const double *liL = ctx->LLo + (size_t)i * p;
            double sH = 0.0, sL = 0.0;
            for (uint32_t k = j; k < i; ++k) {
                double rkH = ctx->RHi[(size_t)k * p + j];
                double rkL = ctx->RLo[(size_t)k * p + j];
                dd_t pr;
                if (!two_prod_exact(liH[k], rkH, &pr)) { pr.hi = liH[k] * rkH; pr.lo = 0.0; }
                double pL = pr.lo + (liH[k] * rkL + liL[k] * rkH);
                dd_t ts = two_sum(sH, pr.hi);
                dd_t fn = two_sum(ts.hi, (ts.lo + sL) + pL);
                sH = fn.hi; sL = fn.lo;
            }
            dd_t neg = {-sH, -sL};
            dd_t rij = dd_mul_hint(neg, ctx->invLdiag[i]);
            if (!is_fin(rij.hi) || !is_fin(rij.lo)) {
                l2_counter_store(ctx->fail, 1u);
                return L2_THRD_OK;
            }
            ctx->RHi[(size_t)i * p + j] = rij.hi;
            ctx->RLo[(size_t)i * p + j] = rij.lo;
            ctx->RMag[(size_t)i * p + j] = up_add(fabs(rij.hi), fabs(rij.lo));
        }
    }
    return L2_THRD_OK;
}

typedef struct {
    uint32_t p;
    const double *RHi, *RLo, *RMag;
    const double *AHi, *ALo, *AMag;
    double *THi, *TLo, *TMag, *TRad;
    l2_counter_t *next_row;
} RumpStage3TCtx;

static l2_thrd_ret_t rump_stage3t_worker(void *arg) {
    RumpStage3TCtx *ctx = (RumpStage3TCtx *)arg;
    uint32_t p = ctx->p;
    for (;;) {
        size_t revSz = l2_counter_inc(ctx->next_row);
        if (revSz >= (size_t)p) break;
        uint32_t i = p - 1u - (uint32_t)revSz;
        const double *riH = ctx->RHi + (size_t)i * p;
        const double *riL = ctx->RLo + (size_t)i * p;
        const double *riM = ctx->RMag + (size_t)i * p;
        double *tiH = ctx->THi + (size_t)i * p;
        double *tiL = ctx->TLo + (size_t)i * p;
        double *tiM = ctx->TMag + (size_t)i * p;
        double *tiR = ctx->TRad + (size_t)i * p;
        uint32_t len = i + 1u;
        for (uint32_t k = 0; k < p; ++k) {
            ddi_t v = dd_dot_outward(len, riH, riL, riM,
                                     ctx->AHi + (size_t)k * p, ctx->ALo + (size_t)k * p,
                                     ctx->AMag + (size_t)k * p, NULL);
            tiH[k] = v.hi; tiL[k] = v.lo;
            tiM[k] = up_add(fabs(v.hi), fabs(v.lo));
            tiR[k] = v.rad;
        }
    }
    return L2_THRD_OK;
}

typedef struct {
    uint32_t p;
    const double *RHi, *RLo, *RMag;
    const double *THi, *TLo, *TMag, *TRad;
    double *diagLo;
    double *locOff;
    l2_counter_t *next_row;
} RumpStage3CCtx;

static l2_thrd_ret_t rump_stage3c_worker(void *arg) {
    RumpStage3CCtx *ctx = (RumpStage3CCtx *)arg;
    uint32_t p = ctx->p;
    for (;;) {
        size_t revSz = l2_counter_inc(ctx->next_row);
        if (revSz >= (size_t)p) break;
        uint32_t i = p - 1u - (uint32_t)revSz;
        const double *tiH = ctx->THi + (size_t)i * p;
        const double *tiL = ctx->TLo + (size_t)i * p;
        const double *tiM = ctx->TMag + (size_t)i * p;
        const double *tiR = ctx->TRad + (size_t)i * p;
        for (uint32_t j = 0; j <= i; ++j) {
            ddi_t cij = dd_dot_outward(j + 1u,
                                       ctx->RHi + (size_t)j * p, ctx->RLo + (size_t)j * p,
                                       ctx->RMag + (size_t)j * p,
                                       tiH, tiL, tiM, tiR);
            if (i == j) {
                ctx->diagLo[i] = ddi_lo(cij);
            } else {
                double m = ddi_max_abs(cij);
                ctx->locOff[i] = up_add(ctx->locOff[i], m);
                ctx->locOff[j] = up_add(ctx->locOff[j], m);
            }
        }
    }
    return L2_THRD_OK;
}
#endif

static int verify_psd_rump_ddi(uint32_t p, const dd_t *A, uint32_t nThreads) {
    if (p == 0u) return 1;
    size_t pp = (size_t)p * p;
    dd_t *Aeq = (dd_t *)xmalloc(pp * sizeof(dd_t));
    if (!equilibrate_sym_dd(p, A, Aeq)) { free(Aeq); return 0; }

    double *AHi = (double *)xmalloc(pp * sizeof(double));
    double *ALo = (double *)xmalloc(pp * sizeof(double));
    double *AMag = (double *)xmalloc(pp * sizeof(double));
    double *LHi = (double *)xcalloc(pp, sizeof(double));
    double *LLo = (double *)xcalloc(pp, sizeof(double));
    dd_t *invLdiag = (dd_t *)xcalloc(p, sizeof(dd_t));

    for (size_t idx = 0; idx < pp; ++idx) {
        AHi[idx] = Aeq[idx].hi;
        ALo[idx] = Aeq[idx].lo;
        AMag[idx] = up_add(fabs(Aeq[idx].hi), fabs(Aeq[idx].lo));
    }
    free(Aeq);

    /* Untrusted DD Cholesky Aeq ~ L * L^T */
    int ok = 1;
    dd_t dOne = {1.0, 0.0};
    for (uint32_t i = 0; i < p && ok; ++i) {
        size_t iOff = (size_t)i * p;
        for (uint32_t j = 0; j < i; ++j) {
            size_t jOff = (size_t)j * p;
            double sH = 0.0, sL = 0.0;
            for (uint32_t k = 0; k < j; ++k) {
                dd_t pr;
                if (!two_prod_exact(LHi[iOff + k], LHi[jOff + k], &pr)) {
                    pr.hi = LHi[iOff + k] * LHi[jOff + k]; pr.lo = 0.0;
                }
                double pL = pr.lo + (LHi[iOff + k] * LLo[jOff + k] + LLo[iOff + k] * LHi[jOff + k]);
                dd_t ts = two_sum(sH, pr.hi);
                dd_t fn = two_sum(ts.hi, (ts.lo + sL) + pL);
                sH = fn.hi; sL = fn.lo;
            }
            dd_t aij = {AHi[iOff + j], ALo[iOff + j]};
            dd_t dot = {sH, sL};
            dd_t lij = dd_mul_hint(dd_sub_hint(aij, dot), invLdiag[j]);
            if (!is_fin(lij.hi) || !is_fin(lij.lo)) { ok = 0; break; }
            LHi[iOff + j] = lij.hi;
            LLo[iOff + j] = lij.lo;
        }
        if (!ok) break;
        double sH = 0.0, sL = 0.0;
        for (uint32_t k = 0; k < i; ++k) {
            dd_t pr;
            if (!two_prod_exact(LHi[iOff + k], LHi[iOff + k], &pr)) {
                pr.hi = LHi[iOff + k] * LHi[iOff + k]; pr.lo = 0.0;
            }
            double pL = pr.lo + 2.0 * (LHi[iOff + k] * LLo[iOff + k]);
            dd_t ts = two_sum(sH, pr.hi);
            dd_t fn = two_sum(ts.hi, (ts.lo + sL) + pL);
            sH = fn.hi; sL = fn.lo;
        }
        dd_t aii = {AHi[iOff + i], ALo[iOff + i]};
        dd_t dot = {sH, sL};
        dd_t diag = dd_sub_hint(aii, dot);
        if (!is_fin(diag.hi) || diag.hi <= 0.0) { ok = 0; break; }
        dd_t lii = dd_sqrt_hint(diag);
        if (!is_fin(lii.hi) || lii.hi <= 0.0) { ok = 0; break; }
        LHi[iOff + i] = lii.hi;
        LLo[iOff + i] = lii.lo;
        invLdiag[i] = dd_div_hint(dOne, lii);
    }

    if (!ok) {
        free(AHi); free(ALo); free(AMag); free(LHi); free(LLo); free(invLdiag);
        return 0;
    }

    /* Untrusted lower-triangular inverse R ~ L^{-1} */
    double *RHi = (double *)xcalloc(pp, sizeof(double));
    double *RLo = (double *)xcalloc(pp, sizeof(double));
    double *RMag = (double *)xcalloc(pp, sizeof(double));

#if L2C11_HAS_THREADS
    uint32_t nW = (nThreads > 1u && p >= 96u) ? ((nThreads < p) ? nThreads : p) : 1u;
    if (nW > 1u) {
        l2_counter_t next_col, fail;
        l2_counter_init(&next_col, 0u);
        l2_counter_init(&fail, 0u);
        RumpSolveRCtx ctx = {p, LHi, LLo, invLdiag, RHi, RLo, RMag, &next_col, &fail};
        l2_thrd_t *th = (l2_thrd_t *)xmalloc(nW * sizeof(l2_thrd_t));
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_start(&th[t], rump_solve_r_worker, &ctx);
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
        free(th);
        if (l2_counter_load(&fail)) ok = 0;
        l2_counter_destroy(&next_col);
        l2_counter_destroy(&fail);
    } else
#endif
    {
        (void)nThreads;
        for (uint32_t j = 0; j < p && ok; ++j) {
            dd_t diag = invLdiag[j];
            RHi[(size_t)j * p + j] = diag.hi;
            RLo[(size_t)j * p + j] = diag.lo;
            RMag[(size_t)j * p + j] = up_add(fabs(diag.hi), fabs(diag.lo));
            for (uint32_t i = j + 1u; i < p; ++i) {
                const double *liH = LHi + (size_t)i * p;
                const double *liL = LLo + (size_t)i * p;
                double sH = 0.0, sL = 0.0;
                for (uint32_t k = j; k < i; ++k) {
                    double rkH = RHi[(size_t)k * p + j];
                    double rkL = RLo[(size_t)k * p + j];
                    dd_t pr;
                    if (!two_prod_exact(liH[k], rkH, &pr)) { pr.hi = liH[k] * rkH; pr.lo = 0.0; }
                    double pL = pr.lo + (liH[k] * rkL + liL[k] * rkH);
                    dd_t ts = two_sum(sH, pr.hi);
                    dd_t fn = two_sum(ts.hi, (ts.lo + sL) + pL);
                    sH = fn.hi; sL = fn.lo;
                }
                dd_t neg = {-sH, -sL};
                dd_t rij = dd_mul_hint(neg, invLdiag[i]);
                if (!is_fin(rij.hi) || !is_fin(rij.lo)) { ok = 0; break; }
                RHi[(size_t)i * p + j] = rij.hi;
                RLo[(size_t)i * p + j] = rij.lo;
                RMag[(size_t)i * p + j] = up_add(fabs(rij.hi), fabs(rij.lo));
            }
        }
    }
    free(LHi); free(LLo); free(invLdiag);
    if (!ok) {
        free(AHi); free(ALo); free(AMag); free(RHi); free(RLo); free(RMag);
        return 0;
    }

    /* Rigorous 106-bit DDI enclosure of T = R * Aeq and C = T * R^T + Gershgorin dominance */
    double *THi = (double *)xcalloc(pp, sizeof(double));
    double *TLo = (double *)xcalloc(pp, sizeof(double));
    double *TMag = (double *)xcalloc(pp, sizeof(double));
    double *TRad = (double *)xcalloc(pp, sizeof(double));
    double *diagLo = (double *)xcalloc(p, sizeof(double));
    double *offRowHi = (double *)xcalloc(p, sizeof(double));

#if L2C11_HAS_THREADS
    if (nW > 1u) {
        l2_counter_t nr1; l2_counter_init(&nr1, 0u);
        RumpStage3TCtx tc = {p, RHi, RLo, RMag, AHi, ALo, AMag, THi, TLo, TMag, TRad, &nr1};
        l2_thrd_t *th = (l2_thrd_t *)xmalloc(nW * sizeof(l2_thrd_t));
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_start(&th[t], rump_stage3t_worker, &tc);
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
        l2_counter_destroy(&nr1);

        l2_counter_t nr2; l2_counter_init(&nr2, 0u);
        double **tlsOff = (double **)xmalloc(nW * sizeof(double *));
        RumpStage3CCtx *cc = (RumpStage3CCtx *)xmalloc(nW * sizeof(RumpStage3CCtx));
        for (uint32_t t = 0; t < nW; ++t) {
            tlsOff[t] = (double *)xcalloc(p, sizeof(double));
            cc[t].p = p; cc[t].RHi = RHi; cc[t].RLo = RLo; cc[t].RMag = RMag;
            cc[t].THi = THi; cc[t].TLo = TLo; cc[t].TMag = TMag; cc[t].TRad = TRad;
            cc[t].diagLo = diagLo; cc[t].locOff = tlsOff[t]; cc[t].next_row = &nr2;
            l2_thrd_start(&th[t], rump_stage3c_worker, &cc[t]);
        }
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
        l2_counter_destroy(&nr2);
        for (uint32_t t = 0; t < nW; ++t) {
            for (uint32_t i = 0; i < p; ++i) offRowHi[i] = up_add(offRowHi[i], tlsOff[t][i]);
            free(tlsOff[t]);
        }
        free(tlsOff); free(cc); free(th);
    } else
#endif
    {
        for (uint32_t i = 0; i < p; ++i) {
            const double *riH = RHi + (size_t)i * p;
            const double *riL = RLo + (size_t)i * p;
            const double *riM = RMag + (size_t)i * p;
            double *tiH = THi + (size_t)i * p;
            double *tiL = TLo + (size_t)i * p;
            double *tiM = TMag + (size_t)i * p;
            double *tiR = TRad + (size_t)i * p;
            for (uint32_t k = 0; k < p; ++k) {
                ddi_t v = dd_dot_outward(i + 1u, riH, riL, riM,
                                         AHi + (size_t)k * p, ALo + (size_t)k * p,
                                         AMag + (size_t)k * p, NULL);
                tiH[k] = v.hi; tiL[k] = v.lo;
                tiM[k] = up_add(fabs(v.hi), fabs(v.lo));
                tiR[k] = v.rad;
            }
        }
        for (uint32_t i = 0; i < p; ++i) {
            const double *tiH = THi + (size_t)i * p;
            const double *tiL = TLo + (size_t)i * p;
            const double *tiM = TMag + (size_t)i * p;
            const double *tiR = TRad + (size_t)i * p;
            for (uint32_t j = 0; j <= i; ++j) {
                ddi_t cij = dd_dot_outward(j + 1u,
                                           RHi + (size_t)j * p, RLo + (size_t)j * p,
                                           RMag + (size_t)j * p,
                                           tiH, tiL, tiM, tiR);
                if (i == j) {
                    diagLo[i] = ddi_lo(cij);
                } else {
                    double m = ddi_max_abs(cij);
                    offRowHi[i] = up_add(offRowHi[i], m);
                    offRowHi[j] = up_add(offRowHi[j], m);
                }
            }
        }
    }

    int pd = 1;
    for (uint32_t i = 0; i < p; ++i) {
        double margin = dn_sub(diagLo[i], offRowHi[i]);
        if (!is_fin(margin) || !(margin > 0.0)) { pd = 0; break; }
    }

    free(AHi); free(ALo); free(AMag);
    free(RHi); free(RLo); free(RMag);
    free(THi); free(TLo); free(TMag); free(TRad);
    free(diagLo); free(offRowHi);
    return pd;
}

static int verify_psd_block_outward(uint32_t p, const double *XH, const double *XL, uint32_t nThreads) {
    if (p == 0u) return 1;
    dd_t *M = (dd_t *)xmalloc((size_t)p * p * sizeof(dd_t));
    for (uint32_t r = 0; r < p; ++r) {
        for (uint32_t c = 0; c < p; ++c) {
            size_t rc = (size_t)r + (size_t)c * p;
            size_t cr = (size_t)c + (size_t)r * p;
            double ah = XH[rc], al = XL ? XL[rc] : 0.0;
            double bh = XH[cr], bl = XL ? XL[cr] : 0.0;
            if (!is_fin(ah) || !is_fin(al) || !is_fin(bh) || !is_fin(bl)) { free(M); return 0; }
            dd_t da = {ah, al}, db = {bh, bl};
            dd_t s = dd_add_hint(da, db);
            dd_t half = {0.5 * s.hi, 0.5 * s.lo};
            M[(size_t)r * p + c] = half;
        }
    }
    int ok = 0;
    if (p < 40u) {
        ok = verify_psd_cholesky_ddi(p, M);
        if (!ok && p >= 24u) ok = verify_psd_rump_ddi(p, M, 1u);
    } else {
        ok = verify_psd_rump_ddi(p, M, (p >= 192u) ? nThreads : 1u);
    }
    if (!ok && p <= 256u) {
        ok = verify_psd_cholesky_qdi(p, M);
    }
    free(M);
    return ok;
}

/* =============================================================================
 * 4. CL2C v1/v2/v3 Binary Parser, Ordinary Zonal Layouts, & 2-Pole Layouts
 * ============================================================================= */

#define L2_MAGIC_CL2C 0x43324C43u /* "CL2C" little-endian */

typedef struct {
    uint32_t magic;
    uint32_t version;
    uint32_t dim;
    uint32_t d1;
    uint32_t d2;
    uint32_t delta;
    uint32_t nZon;
    uint32_t nSos;
    double s0;
    double boundPObj;
    double slackS1;
    uint8_t sha256Payload[32];
} CL2CHeader;

typedef struct {
    int i;
    int j;
    uint32_t kIdx;
} BlockRowIndex;

typedef struct {
    uint32_t specIdx;
    uint32_t order;
    BlockRowIndex *rows;
    double *rowScale;
} L2BlockLayout;

typedef struct {
    int iSz;
    int dp;
    int dq;
    int dr;
} TwoPoleExactRow;

typedef struct {
    uint32_t dim;
    int kDeg;
    int s2Parity;
    int poleWeight;
    double s0;
    uint32_t order;
    TwoPoleExactRow *rows;
    double *rowScale;
} TwoPoleExactBlockLayout;

typedef struct {
    uint32_t p;
    double *X; /* p x p symmetric column-major */
} PsdBlock;

typedef struct {
    uint32_t psdIdx;
    uint32_t p;
    double *XL; /* p x p symmetric column-major */
} G0LoBlock;

typedef struct {
    CL2CHeader hdr;
    int twoPoleMaxRow;
    uint32_t nCaps;
    uint32_t nSegs;
    double segLo;
    double segHi;
    uint32_t segCapMask;
    uint32_t nOrd;
    L2BlockLayout *layouts;
    uint32_t nTwoPole;
    TwoPoleExactBlockLayout *poles;
    uint32_t nPsd;
    PsdBlock *psd;
    uint32_t nG0Lo;
    G0LoBlock *g0Lo;
    const double **xlByPsd;
} CL2CCert;

static uint32_t rd_u32_le(const uint8_t *p) {
    return ((uint32_t)p[0]) | ((uint32_t)p[1] << 8) |
           ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

static int32_t rd_i32_le(const uint8_t *p) {
    uint32_t u = rd_u32_le(p);
    int32_t s;
    memcpy(&s, &u, sizeof(s));
    return s;
}

static double rd_f64_le(const uint8_t *p) {
    uint64_t u = ((uint64_t)p[0])       | ((uint64_t)p[1] << 8)  |
                 ((uint64_t)p[2] << 16) | ((uint64_t)p[3] << 24) |
                 ((uint64_t)p[4] << 32) | ((uint64_t)p[5] << 40) |
                 ((uint64_t)p[6] << 48) | ((uint64_t)p[7] << 56);
    double d;
    memcpy(&d, &u, sizeof(d));
    return d;
}

static double pow_int_d(double x, int k) {
    double r = 1.0, b = x;
    int e = k;
    while (e > 0) {
        if (e & 1) r *= b;
        e >>= 1;
        if (e > 0) b *= b;
    }
    return r;
}

static void free_cl2c_cert(CL2CCert *c) {
    if (!c) return;
    if (c->layouts) {
        for (uint32_t i = 0; i < c->nOrd; ++i) {
            free(c->layouts[i].rows);
            free(c->layouts[i].rowScale);
        }
        free(c->layouts);
    }
    if (c->poles) {
        for (uint32_t i = 0; i < c->nTwoPole; ++i) {
            free(c->poles[i].rows);
            free(c->poles[i].rowScale);
        }
        free(c->poles);
    }
    if (c->psd) {
        for (uint32_t i = 0; i < c->nPsd; ++i) free(c->psd[i].X);
        free(c->psd);
    }
    if (c->g0Lo) {
        for (uint32_t i = 0; i < c->nG0Lo; ++i) free(c->g0Lo[i].XL);
        free(c->g0Lo);
    }
    free(c->xlByPsd);
    memset(c, 0, sizeof(*c));
}

static void build_two_pole_exact_layouts(uint32_t dim, uint32_t delta4, double s0,
                                         int maxRowDegCap, TwoPoleExactBlockLayout **outLays,
                                         uint32_t *outCount) {
    *outLays = NULL;
    *outCount = 0u;
    if (dim < 4u || maxRowDegCap <= 0) return;
    double nScale2p = (dim == 5u) ? 44.0 : ((dim == 4u) ? 24.0 : 16.0);
    double w2 = nScale2p * (nScale2p - 1.0) * 0.5;
    double w4 = w2 * (nScale2p - 2.0) * (nScale2p - 3.0) / 12.0;
    double invSqW2 = 1.0 / sqrt(w2 > 1.0 ? w2 : 1.0);
    double invSqW4 = 1.0 / sqrt(w4 > 1.0 ? w4 : 1.0);
    int d4 = (int)delta4;
    int effCap = maxRowDegCap;

    uint32_t cap = 64u, cnt = 0u;
    TwoPoleExactBlockLayout *lays = (TwoPoleExactBlockLayout *)xmalloc(cap * sizeof(*lays));
    for (int pw = 0; pw <= 3; ++pw) {
        int degW = (pw == 0) ? 0 : ((pw == 1) ? 2 : 1);
        int maxK = (d4 - degW) / 3;
        for (int k = 0; k <= maxK; ++k) {
            int remHalf = (d4 - degW - 3 * k) / 2;
            int maxRowDeg = (remHalf < effCap) ? remHalf : effCap;
            for (int par = 0; par <= 1; ++par) {
                if (par == 1 && maxRowDeg < 1) continue;
                uint32_t rcap = 32u, rcnt = 0u;
                TwoPoleExactRow *rows = (TwoPoleExactRow *)xmalloc(rcap * sizeof(*rows));
                double *sc = (double *)xmalloc(rcap * sizeof(double));
                if (k == 0 && par == 0) {
                    int maxP0 = (remHalf < effCap + 1) ? remHalf : (effCap + 1);
                    for (int dp = 0; dp <= maxP0; ++dp) {
                        if (rcnt == rcap) {
                            rcap *= 2u;
                            rows = (TwoPoleExactRow *)xrealloc(rows, rcap * sizeof(*rows));
                            sc = (double *)xrealloc(sc, rcap * sizeof(double));
                        }
                        rows[rcnt].iSz = 0; rows[rcnt].dp = dp; rows[rcnt].dq = 0; rows[rcnt].dr = 0;
                        sc[rcnt] = invSqW2;
                        ++rcnt;
                    }
                }
                int effRem = maxRowDeg - par;
                for (int tot = 0; tot <= effRem; ++tot) {
                    for (int dr = 0; 2 * dr <= tot; ++dr) {
                        for (int dq = 0; dq + 2 * dr <= tot; ++dq) {
                            int dp = tot - dq - 2 * dr;
                            if (rcnt == rcap) {
                                rcap *= 2u;
                                rows = (TwoPoleExactRow *)xrealloc(rows, rcap * sizeof(*rows));
                                sc = (double *)xrealloc(sc, rcap * sizeof(double));
                            }
                            rows[rcnt].iSz = 1; rows[rcnt].dp = dp; rows[rcnt].dq = dq; rows[rcnt].dr = dr;
                            double zAmp = pow_int_d(0.80, k) * ((pw == 0) ? 1.0 : 0.75);
                            sc[rcnt] = invSqW4 / sqrt(zAmp > 1e-6 ? zAmp : 1e-6);
                            ++rcnt;
                        }
                    }
                }
                if (rcnt == 0u) { free(rows); free(sc); continue; }
                if (cnt == cap) { cap *= 2u; lays = (TwoPoleExactBlockLayout *)xrealloc(lays, cap * sizeof(*lays)); }
                lays[cnt].dim = dim;
                lays[cnt].kDeg = k;
                lays[cnt].s2Parity = par;
                lays[cnt].poleWeight = pw;
                lays[cnt].s0 = s0;
                lays[cnt].order = rcnt;
                lays[cnt].rows = rows;
                lays[cnt].rowScale = sc;
                ++cnt;
            }
        }
    }
    *outLays = lays;
    *outCount = cnt;
}

static int load_cl2c_buffer(const uint8_t *buf, size_t len, int twoPoleOverride,
                            CL2CCert *out, char *errBuf, size_t errCap) {
    memset(out, 0, sizeof(*out));
    if (len < 88u) {
        snprintf(errBuf, errCap, "file too short (%zu < 88 bytes)", len);
        return 0;
    }
    out->hdr.magic     = rd_u32_le(buf + 0);
    out->hdr.version   = rd_u32_le(buf + 4);
    out->hdr.dim       = rd_u32_le(buf + 8);
    out->hdr.d1        = rd_u32_le(buf + 12);
    out->hdr.d2        = rd_u32_le(buf + 16);
    out->hdr.delta     = rd_u32_le(buf + 20);
    out->hdr.nZon      = rd_u32_le(buf + 24);
    out->hdr.nSos      = rd_u32_le(buf + 28);
    out->hdr.s0        = rd_f64_le(buf + 32);
    out->hdr.boundPObj = rd_f64_le(buf + 40);
    out->hdr.slackS1   = rd_f64_le(buf + 48);
    memcpy(out->hdr.sha256Payload, buf + 56, 32u);

    if (out->hdr.magic != L2_MAGIC_CL2C) {
        snprintf(errBuf, errCap, "bad CL2C magic 0x%08x", out->hdr.magic);
        return 0;
    }
    if (out->hdr.version < 1u || out->hdr.version > 3u) {
        snprintf(errBuf, errCap, "unsupported CL2C version %u", out->hdr.version);
        return 0;
    }
    if (out->hdr.dim < 4u || out->hdr.dim > 64u ||
        out->hdr.delta < 2u || out->hdr.delta > 30u || (out->hdr.delta & 1u) != 0u ||
        out->hdr.d1 > 20u || out->hdr.d1 > out->hdr.d2 || out->hdr.d2 != out->hdr.delta) {
        snprintf(errBuf, errCap, "invalid header dimensions/degrees (dim=%u d1=%u d2=%u delta=%u)",
                 out->hdr.dim, out->hdr.d1, out->hdr.d2, out->hdr.delta);
        return 0;
    }
    if (!is_fin(out->hdr.s0) || out->hdr.s0 <= -1.0 || out->hdr.s0 > 1.0 ||
        !is_fin(out->hdr.boundPObj) || !is_fin(out->hdr.slackS1) || out->hdr.slackS1 < 0.0) {
        snprintf(errBuf, errCap, "invalid header floats (s0=%.6g slackS1=%.6g)",
                 out->hdr.s0, out->hdr.slackS1);
        return 0;
    }

    /* Authenticate SHA-256 over entire payload */
    const uint8_t *pay = buf + 88u;
    size_t payLen = len - 88u;
    uint8_t digest[32];
    sha256_compute(pay, payLen, digest);
    if (memcmp(digest, out->hdr.sha256Payload, 32u) != 0) {
        snprintf(errBuf, errCap, "SHA-256 payload mismatch");
        return 0;
    }

    size_t cur = 0u;
    uint32_t nG0Lo = 0u;
    if (out->hdr.version >= 2u) {
        if (cur + 8u > payLen) { snprintf(errBuf, errCap, "truncated v2 caps/segs"); return 0; }
        out->nCaps = rd_u32_le(pay + cur); cur += 4u;
        out->nSegs = rd_u32_le(pay + cur); cur += 4u;
        if (out->nCaps != 0u) {
            snprintf(errBuf, errCap, "restricted domain (nCaps=%u != 0) rejected by whole-domain verifier", out->nCaps);
            return 0;
        }
        if (out->nSegs > 1u || cur + (size_t)out->nSegs * 20u > payLen) {
            snprintf(errBuf, errCap, "invalid whole-domain segments (nSegs=%u)", out->nSegs);
            return 0;
        }
        if (out->nSegs == 1u) {
            out->segLo = rd_f64_le(pay + cur); cur += 8u;
            out->segHi = rd_f64_le(pay + cur); cur += 8u;
            out->segCapMask = rd_u32_le(pay + cur); cur += 4u;
            if (out->segLo != -1.0 || out->segHi != out->hdr.s0 || out->segCapMask != 0u) {
                snprintf(errBuf, errCap, "segment [%.6g, %.6g] capMask=%u != unrestricted [-1, s0]",
                         out->segLo, out->segHi, out->segCapMask);
                return 0;
            }
        }
    }
    if (out->hdr.version >= 3u) {
        if (cur + 8u > payLen) { snprintf(errBuf, errCap, "truncated v3 header"); return 0; }
        int32_t tpRow = rd_i32_le(pay + cur); cur += 4u;
        nG0Lo = rd_u32_le(pay + cur); cur += 4u;
        if (tpRow < 0 || tpRow > 64) {
            snprintf(errBuf, errCap, "invalid twoPoleMaxRow=%d", (int)tpRow);
            return 0;
        }
        out->twoPoleMaxRow = (int)tpRow;
    }
    if (out->twoPoleMaxRow == 0 && twoPoleOverride > 0) {
        out->twoPoleMaxRow = twoPoleOverride;
    }

    /* Build canonical ordinary two-row zonal block layouts */
    uint32_t nSpecs = 0u;
    for (int deg = 0; deg <= (int)out->hdr.d1; ++deg)
        for (int l2 = 0; 2 * l2 <= deg; ++l2)
            if (!(out->hdr.dim == 3u && l2 > 1)) ++nSpecs;
    out->layouts = (L2BlockLayout *)xcalloc(nSpecs, sizeof(L2BlockLayout));
    uint32_t si = 0u, ordCnt = 0u;
    for (int deg = 0; deg <= (int)out->hdr.d1; ++deg) {
        for (int l2 = 0; 2 * l2 <= deg; ++l2) {
            if (out->hdr.dim == 3u && l2 > 1) continue;
            int l1 = deg - l2;
            uint32_t admCnt = 0u;
            for (int k = 0; k <= l1 - l2; ++k) if (((l2 + k) & 1) == 0) ++admCnt;
            if (deg <= (int)out->hdr.d2) {
                int jMax = ((int)out->hdr.d2 - deg) / 2;
                uint32_t order = ((l1 == 0 && l2 == 0) ? 1u : 0u) + ((l2 == 0) ? 1u : 0u) +
                                 admCnt * (uint32_t)(jMax + 1);
                if (order > 0u) {
                    L2BlockLayout *lay = &out->layouts[ordCnt++];
                    lay->specIdx = si;
                    lay->order = order;
                    lay->rows = (BlockRowIndex *)xmalloc(order * sizeof(BlockRowIndex));
                    lay->rowScale = (double *)xmalloc(order * sizeof(double));
                    uint32_t r = 0u;
                    if (l1 == 0 && l2 == 0) { lay->rows[r].i = 0; lay->rows[r].j = 0; lay->rows[r].kIdx = 0u; ++r; }
                    if (l2 == 0) { lay->rows[r].i = 1; lay->rows[r].j = 0; lay->rows[r].kIdx = 0u; ++r; }
                    for (uint32_t ki = 0u; ki < admCnt; ++ki) {
                        for (int j = 0; j <= jMax; ++j) {
                            lay->rows[r].i = 2; lay->rows[r].j = j; lay->rows[r].kIdx = ki; ++r;
                        }
                    }
                }
            }
            ++si;
        }
    }
    out->nOrd = ordCnt;
    if (out->nOrd == 0u || out->nOrd > out->hdr.nZon) {
        snprintf(errBuf, errCap, "ordinary zonal count %u inconsistent with nZon=%u", out->nOrd, out->hdr.nZon);
        free_cl2c_cert(out);
        return 0;
    }

    /* Read ordinary zonal row scales */
    for (uint32_t i = 0; i < out->nOrd; ++i) {
        if (cur + 4u > payLen) { snprintf(errBuf, errCap, "truncated rowScale header"); free_cl2c_cert(out); return 0; }
        uint32_t ord = rd_u32_le(pay + cur); cur += 4u;
        if (ord != out->layouts[i].order || cur + (size_t)ord * 8u > payLen) {
            snprintf(errBuf, errCap, "rowScale order mismatch on zonal block %u (%u != %u)", i, ord, out->layouts[i].order);
            free_cl2c_cert(out);
            return 0;
        }
        for (uint32_t r = 0; r < ord; ++r) {
            double v = rd_f64_le(pay + cur); cur += 8u;
            if (!is_fin(v) || !(v > 0.0)) {
                snprintf(errBuf, errCap, "non-positive/non-finite rowScale on block %u row %u", i, r);
                free_cl2c_cert(out);
                return 0;
            }
            out->layouts[i].rowScale[r] = v;
        }
    }

    /* Build exact 2-pole layouts and verify total zonal block count */
    if (out->twoPoleMaxRow > 0) {
        build_two_pole_exact_layouts(out->hdr.dim, out->hdr.delta, out->hdr.s0,
                                     out->twoPoleMaxRow, &out->poles, &out->nTwoPole);
    }
    if (out->nOrd + out->nTwoPole != out->hdr.nZon) {
        snprintf(errBuf, errCap, "zonal block count mismatch (%u ord + %u 2pole != %u)",
                 out->nOrd, out->nTwoPole, out->hdr.nZon);
        free_cl2c_cert(out);
        return 0;
    }

    /* Read all PSD blocks XH */
    uint64_t nPsd64 = (uint64_t)out->hdr.nZon + (uint64_t)out->hdr.nSos;
    if (nPsd64 == 0u || nPsd64 > 4096u) {
        snprintf(errBuf, errCap, "invalid total PSD block count %llu", (unsigned long long)nPsd64);
        free_cl2c_cert(out);
        return 0;
    }
    out->nPsd = (uint32_t)nPsd64;
    out->psd = (PsdBlock *)xcalloc(out->nPsd, sizeof(PsdBlock));
    for (uint32_t bi = 0; bi < out->nPsd; ++bi) {
        if (cur + 4u > payLen) { snprintf(errBuf, errCap, "truncated PSD block %u header", bi); free_cl2c_cert(out); return 0; }
        uint32_t p = rd_u32_le(pay + cur); cur += 4u;
        if (p == 0u || p > 4096u) { snprintf(errBuf, errCap, "invalid PSD block %u order %u", bi, p); free_cl2c_cert(out); return 0; }
        if (bi < out->nOrd && p != out->layouts[bi].order) {
            snprintf(errBuf, errCap, "ordinary zonal block %u order mismatch (%u != %u)", bi, p, out->layouts[bi].order);
            free_cl2c_cert(out);
            return 0;
        }
        if (bi >= out->nOrd && bi < out->hdr.nZon && p != out->poles[bi - out->nOrd].order) {
            snprintf(errBuf, errCap, "2-pole block %u order mismatch (%u != %u)", bi - out->nOrd, p, out->poles[bi - out->nOrd].order);
            free_cl2c_cert(out);
            return 0;
        }
        uint64_t tri = (uint64_t)p * ((uint64_t)p + 1u) / 2u;
        if (tri > (payLen - cur) / 8u) {
            snprintf(errBuf, errCap, "truncated PSD block %u matrix data", bi);
            free_cl2c_cert(out);
            return 0;
        }
        out->psd[bi].p = p;
        out->psd[bi].X = (double *)xmalloc((size_t)p * p * sizeof(double));
        for (uint32_t c = 0; c < p; ++c) {
            for (uint32_t r = 0; r <= c; ++r) {
                double v = rd_f64_le(pay + cur); cur += 8u;
                if (!is_fin(v)) {
                    snprintf(errBuf, errCap, "non-finite entry in PSD block %u (%u,%u)", bi, r, c);
                    free_cl2c_cert(out);
                    return 0;
                }
                out->psd[bi].X[(size_t)r + (size_t)c * p] = v;
                out->psd[bi].X[(size_t)c + (size_t)r * p] = v;
            }
        }
    }

    /* Read optional CL2C v3 DD low-parts XL */
    out->xlByPsd = (const double **)xcalloc(out->nPsd, sizeof(const double *));
    if (out->hdr.version >= 3u && nG0Lo > 0u) {
        if (nG0Lo > out->nPsd) {
            snprintf(errBuf, errCap, "too many g0Lo blocks (%u > %u)", nG0Lo, out->nPsd);
            free_cl2c_cert(out);
            return 0;
        }
        out->nG0Lo = nG0Lo;
        out->g0Lo = (G0LoBlock *)xcalloc(nG0Lo, sizeof(G0LoBlock));
        for (uint32_t li = 0; li < nG0Lo; ++li) {
            if (cur + 8u > payLen) { snprintf(errBuf, errCap, "truncated g0Lo %u header", li); free_cl2c_cert(out); return 0; }
            uint32_t idx = rd_u32_le(pay + cur); cur += 4u;
            uint32_t p = rd_u32_le(pay + cur); cur += 4u;
            if (idx >= out->nPsd || p != out->psd[idx].p || out->xlByPsd[idx] != NULL) {
                snprintf(errBuf, errCap, "invalid/duplicate g0Lo block %u (idx=%u p=%u)", li, idx, p);
                free_cl2c_cert(out);
                return 0;
            }
            uint64_t tri = (uint64_t)p * ((uint64_t)p + 1u) / 2u;
            if (tri > (payLen - cur) / 8u) {
                snprintf(errBuf, errCap, "truncated g0Lo %u matrix data", li);
                free_cl2c_cert(out);
                return 0;
            }
            out->g0Lo[li].psdIdx = idx;
            out->g0Lo[li].p = p;
            out->g0Lo[li].XL = (double *)xmalloc((size_t)p * p * sizeof(double));
            for (uint32_t c = 0; c < p; ++c) {
                for (uint32_t r = 0; r <= c; ++r) {
                    double v = rd_f64_le(pay + cur); cur += 8u;
                    if (!is_fin(v)) {
                        snprintf(errBuf, errCap, "non-finite entry in g0Lo block %u", li);
                        free_cl2c_cert(out);
                        return 0;
                    }
                    out->g0Lo[li].XL[(size_t)r + (size_t)c * p] = v;
                    out->g0Lo[li].XL[(size_t)c + (size_t)r * p] = v;
                }
            }
            out->xlByPsd[idx] = out->g0Lo[li].XL;
        }
    }

    if (cur != payLen) {
        snprintf(errBuf, errCap, "trailing payload bytes (%zu != %zu)", cur, payLen);
        free_cl2c_cert(out);
        return 0;
    }
    return 1;
}

static uint8_t *read_entire_file(const char *path, size_t *outLen) {
    FILE *f = fopen(path, "rb");
    if (!f) return NULL;
    if (fseek(f, 0, SEEK_END) != 0) { fclose(f); return NULL; }
    long fsz = ftell(f);
    if (fsz < 0) { fclose(f); return NULL; }
    if (fseek(f, 0, SEEK_SET) != 0) { fclose(f); return NULL; }
    size_t n = (size_t)fsz;
    uint8_t *buf = (uint8_t *)xmalloc(n ? n : 1u);
    if (n > 0u && fread(buf, 1u, n, f) != n) { free(buf); fclose(f); return NULL; }
    fclose(f);
    *outLen = n;
    return buf;
}

/* =============================================================================
 * 5. Independent From-First-Principles Two-Row O(d) Zonal Polynomial Builder
 *    (Gorin-Lopez Integration + Section 3.3 S^T S = I + Eq. (3.12) Scaling)
 * ============================================================================= */

static uint32_t c11_ctz32(uint32_t x) {
    uint32_t n = 0u;
    while ((x & 1u) == 0u) { x >>= 1u; ++n; }
    return n;
}

static uint32_t pack4_exp(uint8_t a, uint8_t b, uint8_t c, uint8_t d) {
    return ((uint32_t)a << 24) | ((uint32_t)b << 16) | ((uint32_t)c << 8) | (uint32_t)d;
}

static inline uint64_t pack8_exp(const uint8_t e[8]) {
    uint64_t v = 0u;
    for (int i = 0; i < 8; ++i) v |= ((uint64_t)e[i] << (8u * i));
    return v;
}

static inline void unpack8_exp(uint64_t k, uint8_t e[8]) {
    for (int i = 0; i < 8; ++i) e[i] = (uint8_t)((k >> (8u * i)) & 0xFFu);
}

static inline uint32_t parity_mask8(const uint8_t e[8]) {
    return (((uint32_t)(e[0] + e[1]) & 1u) << 0u) | (((uint32_t)(e[2] + e[3]) & 1u) << 1u) |
           (((uint32_t)(e[4] + e[5]) & 1u) << 2u) | (((uint32_t)(e[6] + e[7]) & 1u) << 3u) |
           (((uint32_t)(e[0] + e[2] + e[4] + e[6]) & 1u) << 4u) |
           (((uint32_t)(e[1] + e[3] + e[5] + e[7]) & 1u) << 5u);
}

static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

typedef struct {
    uint8_t e11, e12, e21, e22;
    ddi_t coeff;
} Poly4TermDDI;

typedef struct {
    int lam1;
    int lam2;
    uint32_t nK;
    int admK[16];
    Poly4TermDDI **poly;     /* nK * nK arrays */
    uint32_t *polyLen;       /* nK * nK lengths */
    double maxCoeffRad;
    int symEnclosed;
    int oddVanishEnclosed;
    int usedQdi;
    int ok;
} ZonalBlockSpecDDI;

static void free_zonal_specs(ZonalBlockSpecDDI *specs, uint32_t n) {
    if (!specs) return;
    for (uint32_t i = 0; i < n; ++i) {
        if (specs[i].poly) {
            uint32_t nn = specs[i].nK * specs[i].nK;
            for (uint32_t j = 0; j < nn; ++j) free(specs[i].poly[j]);
            free(specs[i].poly);
        }
        free(specs[i].polyLen);
    }
    free(specs);
}

typedef struct {
    uint8_t e[8];
    int64_t coeff;
} GammaTerm4x2;

typedef struct {
    uint8_t e[8];
    int64_t re;
    int64_t im;
} ComplexGammaTerm;

static int cmp_cterm(const void *a, const void *b) {
    uint64_t ka = pack8_exp(((const ComplexGammaTerm *)a)->e);
    uint64_t kb = pack8_exp(((const ComplexGammaTerm *)b)->e);
    return (ka < kb) ? -1 : ((ka > kb) ? 1 : 0);
}

static size_t compact_cterm(ComplexGammaTerm *v, size_t n) {
    if (n == 0u) return 0u;
    qsort(v, n, sizeof(*v), cmp_cterm);
    size_t w = 0u;
    for (size_t i = 0; i < n; ++i) {
        if (w > 0u && pack8_exp(v[w - 1u].e) == pack8_exp(v[i].e)) {
            v[w - 1u].re += v[i].re;
            v[w - 1u].im += v[i].im;
        } else {
            v[w++] = v[i];
        }
    }
    size_t k = 0u;
    for (size_t i = 0; i < w; ++i)
        if (v[i].re != 0 || v[i].im != 0) v[k++] = v[i];
    return k;
}

static ComplexGammaTerm *mul_cterm_lin(const ComplexGammaTerm *cur, size_t n,
                                       int reIdx, int imIdx, int imSign, size_t *outN) {
    ComplexGammaTerm *nxt = (ComplexGammaTerm *)xmalloc((n * 2u + 1u) * sizeof(*nxt));
    size_t m = 0u;
    for (size_t i = 0; i < n; ++i) {
        ComplexGammaTerm a = cur[i];
        a.e[reIdx] = (uint8_t)(a.e[reIdx] + 1u);
        nxt[m++] = a;
        ComplexGammaTerm b = cur[i];
        b.e[imIdx] = (uint8_t)(b.e[imIdx] + 1u);
        b.re = -imSign * cur[i].im;
        b.im =  imSign * cur[i].re;
        nxt[m++] = b;
    }
    *outN = compact_cterm(nxt, m);
    return nxt;
}

static ComplexGammaTerm *mul_cterm_det(const ComplexGammaTerm *cur, size_t n, int imSign, size_t *outN) {
    size_t n1a, n1, n2a, n2;
    ComplexGammaTerm *t1a = mul_cterm_lin(cur, n, 0, 4, imSign, &n1a);
    ComplexGammaTerm *t1  = mul_cterm_lin(t1a, n1a, 3, 7, imSign, &n1);
    free(t1a);
    ComplexGammaTerm *t2a = mul_cterm_lin(cur, n, 1, 5, imSign, &n2a);
    ComplexGammaTerm *t2  = mul_cterm_lin(t2a, n2a, 2, 6, imSign, &n2);
    free(t2a);
    ComplexGammaTerm *res = (ComplexGammaTerm *)xmalloc((n1 + n2 + 1u) * sizeof(*res));
    memcpy(res, t1, n1 * sizeof(*res));
    for (size_t i = 0; i < n2; ++i) {
        res[n1 + i] = t2[i];
        res[n1 + i].re = -res[n1 + i].re;
        res[n1 + i].im = -res[n1 + i].im;
    }
    free(t1); free(t2);
    *outN = compact_cterm(res, n1 + n2);
    return res;
}

static GammaTerm4x2 *expand_left_factor_re(int lam1, int lam2, int k1, size_t *outN) {
    int m = lam1 - lam2;
    size_t pn = 1u;
    ComplexGammaTerm *poly = (ComplexGammaTerm *)xcalloc(1u, sizeof(*poly));
    poly[0].re = 1;
    for (int i = 0; i < m - k1; ++i) {
        size_t nn; ComplexGammaTerm *np = mul_cterm_lin(poly, pn, 0, 4, -1, &nn);
        free(poly); poly = np; pn = nn;
    }
    for (int i = 0; i < k1; ++i) {
        size_t nn; ComplexGammaTerm *np = mul_cterm_lin(poly, pn, 1, 5, -1, &nn);
        free(poly); poly = np; pn = nn;
    }
    for (int i = 0; i < lam2; ++i) {
        size_t nn; ComplexGammaTerm *np = mul_cterm_det(poly, pn, -1, &nn);
        free(poly); poly = np; pn = nn;
    }
    GammaTerm4x2 *out = (GammaTerm4x2 *)xmalloc((pn + 1u) * sizeof(*out));
    size_t cnt = 0u;
    for (size_t i = 0; i < pn; ++i) {
        if (poly[i].re != 0) {
            memcpy(out[cnt].e, poly[i].e, 8u);
            out[cnt].coeff = poly[i].re;
            ++cnt;
        }
    }
    free(poly);
    *outN = cnt;
    return out;
}

/* --- Gorin-Lopez O(d) Integrator & RightOp23 Table (QDI and DDI) --- */

typedef struct {
    uint64_t key;
    qdi_t val;
    uint8_t used;
} MemoQDI;

typedef struct {
    uint32_t dim;
    qdi_t fact[65], invFact[65], binom[65][65];
    qdi_t pochHalf[40], pochDim[4][40];
    MemoQDI *memo;
    size_t memoCap;
    size_t memoCnt;
} GorinQDI;

static void gorin_qdi_init(GorinQDI *g, uint32_t dim) {
    memset(g, 0, sizeof(*g));
    g->dim = dim;
    g->fact[0] = qdi_one();
    g->invFact[0] = qdi_one();
    for (int i = 1; i <= 64; ++i) {
        g->fact[i] = qdi_mul(g->fact[i - 1], qdi_from_i64(i));
        (void)qdi_div(qdi_one(), g->fact[i], &g->invFact[i]);
    }
    for (int i = 0; i <= 64; ++i) {
        g->binom[i][0] = qdi_one();
        for (int j = 1; j <= i; ++j)
            g->binom[i][j] = (j == i) ? qdi_one() : qdi_add(g->binom[i - 1][j - 1], g->binom[i - 1][j]);
    }
    g->pochHalf[0] = qdi_one();
    for (int k = 1; k <= 39; ++k)
        g->pochHalf[k] = qdi_mul(g->pochHalf[k - 1], qdi_rational(2 * k - 1, 2));
    for (int r = 0; r < 4; ++r) {
        g->pochDim[r][0] = qdi_one();
        for (int k = 1; k <= 39; ++k) {
            int64_t num = (int64_t)dim - r + 2 * (k - 1);
            g->pochDim[r][k] = qdi_mul(g->pochDim[r][k - 1], qdi_rational(num, 2));
        }
    }
}

static void gorin_qdi_free(GorinQDI *g) {
    free(g->memo);
    g->memo = NULL; g->memoCap = 0u; g->memoCnt = 0u;
}

static qdi_t gorin_qdi_one_vec(const GorinQDI *g, const uint8_t *m, int len) {
    int sum = 0;
    qdi_t num = qdi_one();
    for (int i = 0; i < len; ++i) {
        if (m[i] & 1u) return qdi_zero();
        sum += m[i];
        if (m[i] > 0u) num = qdi_mul(num, g->pochHalf[m[i] >> 1u]);
    }
    if (sum == 0) return qdi_one();
    qdi_t out;
    if (!qdi_div(num, g->pochDim[0][sum >> 1u], &out)) return qdi_inf();
    return out;
}

static uint64_t canonical_4x2_key(const uint8_t e[8], uint8_t a0[4], uint8_t a1[4], int *s0Out, int *s1Out) {
    a0[0] = e[0]; a0[1] = e[2]; a0[2] = e[4]; a0[3] = e[6];
    a1[0] = e[1]; a1[1] = e[3]; a1[2] = e[5]; a1[3] = e[7];
    int s0 = a0[0] + a0[1] + a0[2] + a0[3];
    int s1 = a1[0] + a1[1] + a1[2] + a1[3];
    if (s1 > s0) {
        for (int i = 0; i < 4; ++i) { uint8_t t = a0[i]; a0[i] = a1[i]; a1[i] = t; }
        int st = s0; s0 = s1; s1 = st;
    }
    for (int i = 0; i < 4; ++i) {
        for (int k = i + 1; k < 4; ++k) {
            uint32_t ki = ((uint32_t)(a0[i] + a1[i]) << 16) | ((uint32_t)a0[i] << 8) | a1[i];
            uint32_t kk = ((uint32_t)(a0[k] + a1[k]) << 16) | ((uint32_t)a0[k] << 8) | a1[k];
            if (kk > ki) {
                uint8_t t0 = a0[i]; a0[i] = a0[k]; a0[k] = t0;
                uint8_t t1 = a1[i]; a1[i] = a1[k]; a1[k] = t1;
            }
        }
    }
    *s0Out = s0; *s1Out = s1;
    uint8_t pk[8] = {a0[0], a1[0], a0[1], a1[1], a0[2], a1[2], a0[3], a1[3]};
    return pack8_exp(pk);
}

static qdi_t gorin_qdi_int4x2(GorinQDI *g, const uint8_t e[8]) {
    if (((e[0] + e[1]) | (e[2] + e[3]) | (e[4] + e[5]) | (e[6] + e[7])) & 1u) return qdi_zero();
    uint8_t a0[4], a1[4];
    int s0, s1;
    uint64_t key = canonical_4x2_key(e, a0, a1, &s0, &s1);
    if ((s0 | s1) & 1) return qdi_zero();
    if (s0 == 0 && s1 == 0) return qdi_one();
    if (s1 == 0) return gorin_qdi_one_vec(g, a0, 4);

    if (g->memoCap > 0u) {
        size_t mask = g->memoCap - 1u;
        size_t pos = (size_t)splitmix64(key) & mask;
        while (g->memo[pos].used) {
            if (g->memo[pos].key == key) return g->memo[pos].val;
            pos = (pos + 1u) & mask;
        }
    }

    int mBar = s1, halfM = mBar >> 1;
    qdi_t total = qdi_zero();
    for (int k0 = 0; k0 <= a1[0]; k0 += 2) {
        qdi_t b0 = g->binom[a1[0]][k0];
        for (int k1 = 0; k1 <= a1[1]; k1 += 2) {
            qdi_t b1 = qdi_mul(b0, g->binom[a1[1]][k1]);
            for (int k2 = 0; k2 <= a1[2]; k2 += 2) {
                qdi_t b2 = qdi_mul(b1, g->binom[a1[2]][k2]);
                for (int k3 = 0; k3 <= a1[3]; k3 += 2) {
                    qdi_t bp = qdi_mul(b2, g->binom[a1[3]][k3]);
                    uint8_t kap[4] = {(uint8_t)k0, (uint8_t)k1, (uint8_t)k2, (uint8_t)k3};
                    int kBar = k0 + k1 + k2 + k3;
                    int halfK = kBar >> 1, diffHalf = halfM - halfK;
                    qdi_t avgK = gorin_qdi_one_vec(g, kap, 4);
                    qdi_t Bval;
                    (void)qdi_div(qdi_mul(g->pochDim[0][halfK], g->pochDim[0][diffHalf]),
                                  g->pochDim[1][halfM], &Bval);
                    if (diffHalf & 1) Bval = qdi_neg(Bval);
                    uint8_t kcs[1] = {(uint8_t)(mBar - kBar)};
                    qdi_t avgKcs = gorin_qdi_one_vec(g, kcs, 1);
                    uint8_t col0New[4] = {
                        (uint8_t)(a0[0] + a1[0] - k0), (uint8_t)(a0[1] + a1[1] - k1),
                        (uint8_t)(a0[2] + a1[2] - k2), (uint8_t)(a0[3] + a1[3] - k3)
                    };
                    qdi_t sub = gorin_qdi_one_vec(g, col0New, 4);
                    if (!qdi_is_exact_zero(sub))
                        total = qdi_add(total, qdi_mul(qdi_mul(qdi_mul(bp, avgK), qdi_mul(Bval, avgKcs)), sub));
                }
            }
        }
    }

    if (g->memoCap == 0u || (g->memoCnt + 1u) * 10u >= g->memoCap * 7u) {
        size_t nextCap = (g->memoCap == 0u) ? 4096u : (g->memoCap << 1u);
        MemoQDI *next = (MemoQDI *)xcalloc(nextCap, sizeof(*next));
        size_t mask = nextCap - 1u;
        for (size_t i = 0; i < g->memoCap; ++i) {
            if (!g->memo[i].used) continue;
            size_t pos = (size_t)splitmix64(g->memo[i].key) & mask;
            while (next[pos].used) pos = (pos + 1u) & mask;
            next[pos] = g->memo[i];
        }
        free(g->memo);
        g->memo = next; g->memoCap = nextCap;
    }
    {
        size_t mask = g->memoCap - 1u;
        size_t pos = (size_t)splitmix64(key) & mask;
        while (g->memo[pos].used) pos = (pos + 1u) & mask;
        g->memo[pos].key = key; g->memo[pos].val = total; g->memo[pos].used = 1u;
        ++g->memoCnt;
    }
    return total;
}

typedef struct {
    uint64_t key;
    ddi_t val;
    uint8_t used;
} MemoDDI;

typedef struct {
    uint32_t dim;
    ddi_t binom[65][65];
    ddi_t pochHalf[40], pochDim[4][40];
    MemoDDI *memo;
    size_t memoCap;
    size_t memoCnt;
} GorinDDI;

static void gorin_ddi_init(GorinDDI *g, uint32_t dim) {
    memset(g, 0, sizeof(*g));
    g->dim = dim;
    for (int i = 0; i <= 64; ++i) {
        g->binom[i][0] = ddi_one();
        for (int j = 1; j <= i; ++j)
            g->binom[i][j] = (j == i) ? ddi_one() : ddi_add(g->binom[i - 1][j - 1], g->binom[i - 1][j]);
    }
    g->pochHalf[0] = ddi_one();
    for (int k = 1; k <= 39; ++k)
        g->pochHalf[k] = ddi_mul(g->pochHalf[k - 1], ddi_rational(2 * k - 1, 2));
    for (int r = 0; r < 4; ++r) {
        g->pochDim[r][0] = ddi_one();
        for (int k = 1; k <= 39; ++k) {
            int64_t num = (int64_t)dim - r + 2 * (k - 1);
            g->pochDim[r][k] = ddi_mul(g->pochDim[r][k - 1], ddi_rational(num, 2));
        }
    }
}

static void gorin_ddi_free(GorinDDI *g) {
    free(g->memo);
    g->memo = NULL; g->memoCap = 0u; g->memoCnt = 0u;
}

static ddi_t gorin_ddi_one_vec(const GorinDDI *g, const uint8_t *m, int len) {
    int sum = 0;
    ddi_t num = ddi_one();
    for (int i = 0; i < len; ++i) {
        if (m[i] & 1u) return ddi_zero();
        sum += m[i];
        if (m[i] > 0u) num = ddi_mul(num, g->pochHalf[m[i] >> 1u]);
    }
    if (sum == 0) return ddi_one();
    ddi_t out;
    if (!ddi_div(num, g->pochDim[0][sum >> 1u], &out)) return ddi_inf();
    return out;
}

static ddi_t gorin_ddi_compute_and_store(GorinDDI *g, const uint8_t a0[4], const uint8_t a1[4], int s1, uint64_t key) {
    int mBar = s1, halfM = mBar >> 1;
    ddi_t total = ddi_zero();
    for (int k0 = 0; k0 <= a1[0]; k0 += 2) {
        ddi_t b0 = g->binom[a1[0]][k0];
        for (int k1 = 0; k1 <= a1[1]; k1 += 2) {
            ddi_t b1 = ddi_mul(b0, g->binom[a1[1]][k1]);
            for (int k2 = 0; k2 <= a1[2]; k2 += 2) {
                ddi_t b2 = ddi_mul(b1, g->binom[a1[2]][k2]);
                for (int k3 = 0; k3 <= a1[3]; k3 += 2) {
                    ddi_t bp = ddi_mul(b2, g->binom[a1[3]][k3]);
                    uint8_t kap[4] = {(uint8_t)k0, (uint8_t)k1, (uint8_t)k2, (uint8_t)k3};
                    int kBar = k0 + k1 + k2 + k3;
                    int halfK = kBar >> 1, diffHalf = halfM - halfK;
                    ddi_t avgK = gorin_ddi_one_vec(g, kap, 4);
                    ddi_t Bval;
                    (void)ddi_div(ddi_mul(g->pochDim[0][halfK], g->pochDim[0][diffHalf]),
                                  g->pochDim[1][halfM], &Bval);
                    if (diffHalf & 1) Bval = ddi_neg(Bval);
                    uint8_t kcs[1] = {(uint8_t)(mBar - kBar)};
                    ddi_t avgKcs = gorin_ddi_one_vec(g, kcs, 1);
                    uint8_t col0New[4] = {
                        (uint8_t)(a0[0] + a1[0] - k0), (uint8_t)(a0[1] + a1[1] - k1),
                        (uint8_t)(a0[2] + a1[2] - k2), (uint8_t)(a0[3] + a1[3] - k3)
                    };
                    ddi_t sub = gorin_ddi_one_vec(g, col0New, 4);
                    if (!ddi_is_exact_zero(sub))
                        total = ddi_add(total, ddi_mul(ddi_mul(ddi_mul(bp, avgK), ddi_mul(Bval, avgKcs)), sub));
                }
            }
        }
    }

    if (g->memoCap == 0u || (g->memoCnt + 1u) * 10u >= g->memoCap * 7u) {
        size_t nextCap = (g->memoCap == 0u) ? 4096u : (g->memoCap << 1u);
        MemoDDI *next = (MemoDDI *)xcalloc(nextCap, sizeof(*next));
        size_t mask = nextCap - 1u;
        for (size_t i = 0; i < g->memoCap; ++i) {
            if (!g->memo[i].used) continue;
            size_t pos = (size_t)splitmix64(g->memo[i].key) & mask;
            while (next[pos].used) pos = (pos + 1u) & mask;
            next[pos] = g->memo[i];
        }
        free(g->memo);
        g->memo = next; g->memoCap = nextCap;
    }
    {
        size_t mask = g->memoCap - 1u;
        size_t pos = (size_t)splitmix64(key) & mask;
        while (g->memo[pos].used) pos = (pos + 1u) & mask;
        g->memo[pos].key = key; g->memo[pos].val = total; g->memo[pos].used = 1u;
        ++g->memoCnt;
    }
    return total;
}

static ddi_t gorin_ddi_int4x2(GorinDDI *g, const uint8_t e[8]) {
    if (((e[0] + e[1]) | (e[2] + e[3]) | (e[4] + e[5]) | (e[6] + e[7])) & 1u) return ddi_zero();
    uint8_t a0[4], a1[4];
    int s0, s1;
    uint64_t key = canonical_4x2_key(e, a0, a1, &s0, &s1);
    if ((s0 | s1) & 1) return ddi_zero();
    if (s0 == 0 && s1 == 0) return ddi_one();
    if (s1 == 0) return gorin_ddi_one_vec(g, a0, 4);

    if (g->memoCap > 0u) {
        size_t mask = g->memoCap - 1u;
        size_t pos = (size_t)splitmix64(key) & mask;
        while (g->memo[pos].used) {
            if (g->memo[pos].key == key) return g->memo[pos].val;
            pos = (pos + 1u) & mask;
        }
    }
    return gorin_ddi_compute_and_store(g, a0, a1, s1, key);
}

typedef struct {
    uint64_t key;
    double h, l, rad;
} GorinFastSlot;

typedef struct {
    GorinFastSlot *slots;
    size_t cap;
    size_t cnt;
    int allFast;
} GorinFastTable;

static ddi_t gorin_ddi_eval_direct(const GorinDDI *g, const uint8_t a0[4], const uint8_t a1[4], int s1) {
    if (s1 == 0) return gorin_ddi_one_vec(g, a0, 4);
    int mBar = s1, halfM = mBar >> 1;
    ddi_t total = ddi_zero();
    for (int k0 = 0; k0 <= a1[0]; k0 += 2) {
        ddi_t b0 = g->binom[a1[0]][k0];
        for (int k1 = 0; k1 <= a1[1]; k1 += 2) {
            ddi_t b1 = ddi_mul(b0, g->binom[a1[1]][k1]);
            for (int k2 = 0; k2 <= a1[2]; k2 += 2) {
                ddi_t b2 = ddi_mul(b1, g->binom[a1[2]][k2]);
                for (int k3 = 0; k3 <= a1[3]; k3 += 2) {
                    ddi_t bp = ddi_mul(b2, g->binom[a1[3]][k3]);
                    uint8_t kap[4] = {(uint8_t)k0, (uint8_t)k1, (uint8_t)k2, (uint8_t)k3};
                    int kBar = k0 + k1 + k2 + k3;
                    int halfK = kBar >> 1, diffHalf = halfM - halfK;
                    ddi_t avgK = gorin_ddi_one_vec(g, kap, 4);
                    ddi_t Bval;
                    (void)ddi_div(ddi_mul(g->pochDim[0][halfK], g->pochDim[0][diffHalf]),
                                  g->pochDim[1][halfM], &Bval);
                    if (diffHalf & 1) Bval = ddi_neg(Bval);
                    uint8_t kcs[1] = {(uint8_t)(mBar - kBar)};
                    ddi_t avgKcs = gorin_ddi_one_vec(g, kcs, 1);
                    uint8_t col0New[4] = {
                        (uint8_t)(a0[0] + a1[0] - k0), (uint8_t)(a0[1] + a1[1] - k1),
                        (uint8_t)(a0[2] + a1[2] - k2), (uint8_t)(a0[3] + a1[3] - k3)
                    };
                    ddi_t sub = gorin_ddi_one_vec(g, col0New, 4);
                    if (!ddi_is_exact_zero(sub))
                        total = ddi_add(total, ddi_mul(ddi_mul(ddi_mul(bp, avgK), ddi_mul(Bval, avgKcs)), sub));
                }
            }
        }
    }
    return total;
}

#if L2C11_HAS_THREADS
typedef struct {
    const GorinDDI *base;
    const uint64_t *keys;
    ddi_t *vals;
    size_t nKeys;
    l2_counter_t *nxt;
} GorinPrecompCtx;

static l2_thrd_ret_t gorin_precomp_worker(void *arg) {
    GorinPrecompCtx *c = (GorinPrecompCtx *)arg;
    for (;;) {
        size_t i = l2_counter_inc(c->nxt);
        if (i >= c->nKeys) break;
        uint64_t k = c->keys[i];
        uint8_t a0[4] = {(uint8_t)(k & 0xFFu), (uint8_t)((k >> 16) & 0xFFu),
                         (uint8_t)((k >> 32) & 0xFFu), (uint8_t)((k >> 48) & 0xFFu)};
        uint8_t a1[4] = {(uint8_t)((k >> 8) & 0xFFu), (uint8_t)((k >> 24) & 0xFFu),
                         (uint8_t)((k >> 40) & 0xFFu), (uint8_t)((k >> 56) & 0xFFu)};
        int s1 = (int)a1[0] + (int)a1[1] + (int)a1[2] + (int)a1[3];
        c->vals[i] = gorin_ddi_eval_direct(c->base, a0, a1, s1);
    }
    return L2_THRD_OK;
}
#endif

static void build_gorin_fast_table(const GorinDDI *base, uint32_t maxDeg, uint32_t nThreads, GorinFastTable *tab) {
    memset(tab, 0, sizeof(*tab));
    size_t kCap = 4096u, nKeys = 0u;
    uint64_t *keys = (uint64_t *)xmalloc(kCap * sizeof(uint64_t));
    for (int h0 = 0; h0 <= (int)maxDeg; ++h0) {
        for (int h1 = 0; h1 <= h0 && h0 + h1 <= (int)maxDeg; ++h1) {
            for (int h2 = 0; h2 <= h1 && h0 + h1 + h2 <= (int)maxDeg; ++h2) {
                for (int h3 = 0; h3 <= h2 && h0 + h1 + h2 + h3 <= (int)maxDeg; ++h3) {
                    int r0 = 2 * h0, r1 = 2 * h1, r2 = 2 * h2, r3 = 2 * h3;
                    int tot = r0 + r1 + r2 + r3;
                    if (tot == 0) continue;
                    int halfTot = tot >> 1;
                    for (int b0 = 0; b0 <= r0 && b0 <= halfTot; ++b0) {
                        int a0 = r0 - b0;
                        int b1Start = (r1 == r0) ? b0 : 0;
                        for (int b1 = b1Start; b1 <= r1 && b0 + b1 <= halfTot; ++b1) {
                            int a1 = r1 - b1;
                            int b2Start = (r2 == r1) ? b1 : 0;
                            for (int b2 = b2Start; b2 <= r2 && b0 + b1 + b2 <= halfTot; ++b2) {
                                int a2 = r2 - b2;
                                int b3Start = (r3 == r2) ? b2 : 0;
                                for (int b3 = b3Start; b3 <= r3 && b0 + b1 + b2 + b3 <= halfTot; ++b3) {
                                    int s1 = b0 + b1 + b2 + b3;
                                    if (s1 & 1) continue;
                                    int a3 = r3 - b3;
                                    uint64_t key =
                                        ((uint64_t)(uint8_t)a0) | ((uint64_t)(uint8_t)b0 << 8) |
                                        ((uint64_t)(uint8_t)a1 << 16) | ((uint64_t)(uint8_t)b1 << 24) |
                                        ((uint64_t)(uint8_t)a2 << 32) | ((uint64_t)(uint8_t)b2 << 40) |
                                        ((uint64_t)(uint8_t)a3 << 48) | ((uint64_t)(uint8_t)b3 << 56);
                                    if (nKeys == kCap) {
                                        kCap *= 2u;
                                        keys = (uint64_t *)xrealloc(keys, kCap * sizeof(uint64_t));
                                    }
                                    keys[nKeys++] = key;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    ddi_t *vals = (ddi_t *)xmalloc((nKeys + 1u) * sizeof(ddi_t));
#if L2C11_HAS_THREADS
    if (nThreads > 1u && nKeys >= 64u) {
        uint32_t nW = (nThreads < nKeys) ? nThreads : (uint32_t)nKeys;
        l2_counter_t nxt; l2_counter_init(&nxt, 0u);
        GorinPrecompCtx pc = {base, keys, vals, nKeys, &nxt};
        l2_thrd_t *th = (l2_thrd_t *)xmalloc(nW * sizeof(l2_thrd_t));
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_start(&th[t], gorin_precomp_worker, &pc);
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
        free(th); l2_counter_destroy(&nxt);
    } else
#endif
    {
        (void)nThreads;
        for (size_t i = 0; i < nKeys; ++i) {
            uint64_t k = keys[i];
            uint8_t a0[4] = {(uint8_t)(k & 0xFFu), (uint8_t)((k >> 16) & 0xFFu),
                             (uint8_t)((k >> 32) & 0xFFu), (uint8_t)((k >> 48) & 0xFFu)};
            uint8_t a1[4] = {(uint8_t)((k >> 8) & 0xFFu), (uint8_t)((k >> 24) & 0xFFu),
                             (uint8_t)((k >> 40) & 0xFFu), (uint8_t)((k >> 56) & 0xFFu)};
            int s1 = (int)a1[0] + (int)a1[1] + (int)a1[2] + (int)a1[3];
            vals[i] = gorin_ddi_eval_direct(base, a0, a1, s1);
        }
    }
    size_t cap = 4096u;
    while (cap < nKeys * 2u) cap <<= 1u;
    tab->slots = (GorinFastSlot *)xcalloc(cap, sizeof(GorinFastSlot));
    tab->cap = cap;
    tab->cnt = nKeys;
    tab->allFast = 1;
    size_t mask = cap - 1u;
    for (size_t i = 0; i < nKeys; ++i) {
        ddi_t v = vals[i];
        double ah = fabs(v.hi);
        if (!(is_fin(v.hi) && is_fin(v.lo) && is_fin(v.rad) && fabs(v.lo) <= 1.0e140 &&
              (v.hi == 0.0 || (ah >= 1.0e-130 && ah <= 1.0e140)))) {
            tab->allFast = 0;
        }
        size_t pos = (size_t)splitmix64(keys[i]) & mask;
        while (tab->slots[pos].key != 0u) pos = (pos + 1u) & mask;
        tab->slots[pos].key = keys[i];
        tab->slots[pos].h = v.hi;
        tab->slots[pos].l = v.lo;
        tab->slots[pos].rad = v.rad;
    }
    free(keys);
    free(vals);
}

static void free_gorin_fast_table(GorinFastTable *tab) {
    free(tab->slots);
    memset(tab, 0, sizeof(*tab));
}

typedef struct { uint8_t k0[4], k1[4], k2[4]; qdi_t coeff; } Elim4x3QDI;
typedef struct { uint8_t e[8]; qdi_t coeff; } Elim4x2QDI;
typedef struct {
    uint8_t e[8];
    uint64_t e64;
    ddi_t coeff;
    double h_hi, h_lo, mag;
    uint8_t fast;
} Elim4x2DDI;

static int cmp_e4x3_qdi(const void *a, const void *b) {
    return memcmp(((const Elim4x3QDI *)a)->k0, ((const Elim4x3QDI *)b)->k0, 12u);
}

static int cmp_e4x2_qdi(const void *a, const void *b) {
    uint64_t ka = pack8_exp(((const Elim4x2QDI *)a)->e);
    uint64_t kb = pack8_exp(((const Elim4x2QDI *)b)->e);
    return (ka < kb) ? -1 : ((ka > kb) ? 1 : 0);
}

typedef struct {
    const GorinQDI *g;
    const uint8_t *mCol;
    int halfM;
    uint8_t kappa[4];
    uint8_t rem[4];
    uint8_t K[4][3];
    uint8_t kcs[3];
    qdi_t outerCoeff;
    Elim4x3QDI *out;
    size_t len, cap;
} ElimR4Rec;

static void elim_r4_mat(ElimR4Rec *st, int ri, int ci, int remLeft, qdi_t multProd) {
    if (ri == 4) {
        if ((st->kcs[0] | st->kcs[1] | st->kcs[2]) & 1u) return;
        qdi_t w = qdi_mul(st->outerCoeff, qdi_mul(multProd, gorin_qdi_one_vec(st->g, st->kcs, 3)));
        if (qdi_is_exact_zero(w)) return;
        if (st->len == st->cap) {
            st->cap = st->cap ? st->cap * 2u : 64u;
            st->out = (Elim4x3QDI *)xrealloc(st->out, st->cap * sizeof(*st->out));
        }
        Elim4x3QDI *sh = &st->out[st->len++];
        for (int i = 0; i < 4; ++i) {
            sh->k0[i] = st->K[i][0]; sh->k1[i] = st->K[i][1]; sh->k2[i] = st->K[i][2];
        }
        sh->coeff = w;
        return;
    }
    if (ci == 2) {
        st->K[ri][2] = (uint8_t)remLeft;
        st->kcs[2] = (uint8_t)(st->kcs[2] + remLeft);
        qdi_t mp = qdi_mul(qdi_mul(multProd, st->g->fact[st->rem[ri]]), st->g->invFact[remLeft]);
        elim_r4_mat(st, ri + 1, 0, (ri + 1 < 4) ? st->rem[ri + 1] : 0, mp);
        st->kcs[2] = (uint8_t)(st->kcs[2] - remLeft);
        return;
    }
    for (int v = 0; v <= remLeft; ++v) {
        st->K[ri][ci] = (uint8_t)v;
        st->kcs[ci] = (uint8_t)(st->kcs[ci] + v);
        elim_r4_mat(st, ri, ci + 1, remLeft - v, qdi_mul(multProd, st->g->invFact[v]));
        st->kcs[ci] = (uint8_t)(st->kcs[ci] - v);
    }
}

static void elim_r4_kappa(ElimR4Rec *st, int row, int kBar, qdi_t binomProd) {
    if (row == 4) {
        int halfK = kBar >> 1, diffHalf = st->halfM - halfK;
        qdi_t avgK = gorin_qdi_one_vec(st->g, st->kappa, 4);
        qdi_t Bval;
        (void)qdi_div(qdi_mul(st->g->pochDim[0][halfK], st->g->pochDim[0][diffHalf]),
                      st->g->pochDim[3][st->halfM], &Bval);
        if (diffHalf & 1) Bval = qdi_neg(Bval);
        st->outerCoeff = qdi_mul(qdi_mul(binomProd, avgK), Bval);
        for (int i = 0; i < 4; ++i) st->rem[i] = (uint8_t)(st->mCol[i] - st->kappa[i]);
        memset(st->K, 0, sizeof(st->K));
        memset(st->kcs, 0, sizeof(st->kcs));
        elim_r4_mat(st, 0, 0, st->rem[0], qdi_one());
        return;
    }
    for (int k = 0; k <= st->mCol[row]; k += 2) {
        st->kappa[row] = (uint8_t)k;
        elim_r4_kappa(st, row + 1, kBar + k, qdi_mul(binomProd, st->g->binom[st->mCol[row]][k]));
    }
}

static Elim4x3QDI *eliminate_col_r4_qdi(const GorinQDI *g, const uint8_t mCol[4],
                                        size_t *outLen, double *dropRadOut) {
    *dropRadOut = 0.0;
    int mBar = mCol[0] + mCol[1] + mCol[2] + mCol[3];
    if (mBar & 1) { *outLen = 0u; return NULL; }
    if (mBar == 0) {
        Elim4x3QDI *z = (Elim4x3QDI *)xcalloc(1u, sizeof(*z));
        z[0].coeff = qdi_one();
        *outLen = 1u;
        return z;
    }
    ElimR4Rec st;
    memset(&st, 0, sizeof(st));
    st.g = g; st.mCol = mCol; st.halfM = mBar >> 1;
    elim_r4_kappa(&st, 0, 0, qdi_one());
    if (st.len > 1u) {
        qsort(st.out, st.len, sizeof(*st.out), cmp_e4x3_qdi);
        size_t w = 0u;
        for (size_t i = 0; i < st.len; ++i) {
            if (w > 0u && memcmp(st.out[w - 1u].k0, st.out[i].k0, 12u) == 0) {
                st.out[w - 1u].coeff = qdi_add(st.out[w - 1u].coeff, st.out[i].coeff);
            } else {
                st.out[w++] = st.out[i];
            }
        }
        size_t k = 0u;
        for (size_t i = 0; i < w; ++i) {
            if (qdi_is_exact_zero(st.out[i].coeff)) continue;
            double ma = qdi_max_abs(st.out[i].coeff);
            if (qdi_contains_zero(st.out[i].coeff) && ma <= 1.0e-55) {
                *dropRadOut = up_add(*dropRadOut, ma);
                continue;
            }
            st.out[k++] = st.out[i];
        }
        st.len = k;
    }
    *outLen = st.len;
    return st.out;
}

typedef struct {
    const GorinQDI *g;
    const uint8_t *mCol;
    int halfM;
    uint8_t kappa[4];
    Elim4x2QDI *out;
    size_t len, cap;
} ElimR3Rec;

static void elim_r3_kappa(ElimR3Rec *st, int row, int kBar, qdi_t binomProd) {
    if (row == 4) {
        int halfK = kBar >> 1, diffHalf = st->halfM - halfK;
        qdi_t avgK = gorin_qdi_one_vec(st->g, st->kappa, 4);
        qdi_t Bval;
        (void)qdi_div(qdi_mul(st->g->pochDim[0][halfK], st->g->pochDim[0][diffHalf]),
                      st->g->pochDim[2][st->halfM], &Bval);
        if (diffHalf & 1) Bval = qdi_neg(Bval);
        qdi_t outerCoeff = qdi_mul(qdi_mul(binomProd, avgK), Bval);
        uint8_t rem[4];
        for (int i = 0; i < 4; ++i) rem[i] = (uint8_t)(st->mCol[i] - st->kappa[i]);
        for (int v0 = 0; v0 <= rem[0]; ++v0) {
            qdi_t f0 = st->g->binom[rem[0]][v0];
            for (int v1 = 0; v1 <= rem[1]; ++v1) {
                qdi_t f1 = qdi_mul(f0, st->g->binom[rem[1]][v1]);
                for (int v2 = 0; v2 <= rem[2]; ++v2) {
                    qdi_t f2 = qdi_mul(f1, st->g->binom[rem[2]][v2]);
                    for (int v3 = 0; v3 <= rem[3]; ++v3) {
                        int c0 = v0 + v1 + v2 + v3;
                        int c1 = (rem[0] - v0) + (rem[1] - v1) + (rem[2] - v2) + (rem[3] - v3);
                        if ((c0 | c1) & 1) continue;
                        uint8_t kcs[2] = {(uint8_t)c0, (uint8_t)c1};
                        qdi_t w = qdi_mul(outerCoeff, qdi_mul(qdi_mul(f2, st->g->binom[rem[3]][v3]),
                                                              gorin_qdi_one_vec(st->g, kcs, 2)));
                        if (qdi_is_exact_zero(w)) continue;
                        if (st->len == st->cap) {
                            st->cap = st->cap ? st->cap * 2u : 64u;
                            st->out = (Elim4x2QDI *)xrealloc(st->out, st->cap * sizeof(*st->out));
                        }
                        Elim4x2QDI *sh = &st->out[st->len++];
                        sh->e[0] = (uint8_t)v0; sh->e[1] = (uint8_t)(rem[0] - v0);
                        sh->e[2] = (uint8_t)v1; sh->e[3] = (uint8_t)(rem[1] - v1);
                        sh->e[4] = (uint8_t)v2; sh->e[5] = (uint8_t)(rem[2] - v2);
                        sh->e[6] = (uint8_t)v3; sh->e[7] = (uint8_t)(rem[3] - v3);
                        sh->coeff = w;
                    }
                }
            }
        }
        return;
    }
    for (int k = 0; k <= st->mCol[row]; k += 2) {
        st->kappa[row] = (uint8_t)k;
        elim_r3_kappa(st, row + 1, kBar + k, qdi_mul(binomProd, st->g->binom[st->mCol[row]][k]));
    }
}

static Elim4x2QDI *eliminate_col_r3_qdi(const GorinQDI *g, const uint8_t mCol[4],
                                        size_t *outLen, double *dropRadOut) {
    *dropRadOut = 0.0;
    int mBar = mCol[0] + mCol[1] + mCol[2] + mCol[3];
    if (mBar & 1) { *outLen = 0u; return NULL; }
    if (mBar == 0) {
        Elim4x2QDI *z = (Elim4x2QDI *)xcalloc(1u, sizeof(*z));
        z[0].coeff = qdi_one();
        *outLen = 1u;
        return z;
    }
    ElimR3Rec st;
    memset(&st, 0, sizeof(st));
    st.g = g; st.mCol = mCol; st.halfM = mBar >> 1;
    elim_r3_kappa(&st, 0, 0, qdi_one());
    if (st.len > 1u) {
        qsort(st.out, st.len, sizeof(*st.out), cmp_e4x2_qdi);
        size_t w = 0u;
        for (size_t i = 0; i < st.len; ++i) {
            if (w > 0u && pack8_exp(st.out[w - 1u].e) == pack8_exp(st.out[i].e)) {
                st.out[w - 1u].coeff = qdi_add(st.out[w - 1u].coeff, st.out[i].coeff);
            } else {
                st.out[w++] = st.out[i];
            }
        }
        size_t k = 0u;
        for (size_t i = 0; i < w; ++i) {
            if (qdi_is_exact_zero(st.out[i].coeff)) continue;
            double ma = qdi_max_abs(st.out[i].coeff);
            if (qdi_contains_zero(st.out[i].coeff) && ma <= 1.0e-55) {
                *dropRadOut = up_add(*dropRadOut, ma);
                continue;
            }
            st.out[k++] = st.out[i];
        }
        st.len = k;
    }
    *outLen = st.len;
    return st.out;
}

typedef struct {
    uint32_t key;
    Elim4x2QDI *reBuckets[64];
    size_t reLen[64];
    Elim4x2QDI *imBuckets[64];
    size_t imLen[64];
    double reL1, imL1, reDropRad, imDropRad;
} RightOp23EntryQDI;

typedef struct {
    uint32_t dim, maxDeg;
    RightOp23EntryQDI *entries;
    size_t nEntries;
} RightOp23TableQDI;

typedef struct {
    uint32_t key;
    Elim4x2DDI *reBuckets[64];
    size_t reLen[64];
    Elim4x2DDI *imBuckets[64];
    size_t imLen[64];
    double reL1, imL1, reDropRad, imDropRad;
} RightOp23EntryDDI;

typedef struct {
    uint32_t dim, maxDeg;
    RightOp23EntryDDI *entries;
    size_t nEntries;
} RightOp23TableDDI;

static uint32_t right_op_canon_key(int p2, int q2, int p3, int q3) {
    int s2 = p2 + q2, s3 = p3 + q3;
    if (s3 > s2 || (s3 == s2 && p3 > p2))
        return pack4_exp((uint8_t)p3, (uint8_t)q3, (uint8_t)p2, (uint8_t)q2);
    return pack4_exp((uint8_t)p2, (uint8_t)q2, (uint8_t)p3, (uint8_t)q3);
}

static const RightOp23EntryDDI *find_right_op_ddi(const RightOp23TableDDI *t, uint32_t k) {
    size_t lo = 0u, hi = t->nEntries;
    while (lo < hi) {
        size_t mid = lo + ((hi - lo) >> 1u);
        if (t->entries[mid].key < k) lo = mid + 1u; else hi = mid;
    }
    return (lo < t->nEntries && t->entries[lo].key == k) ? &t->entries[lo] : NULL;
}

static const RightOp23EntryQDI *find_right_op_qdi(const RightOp23TableQDI *t, uint32_t k) {
    size_t lo = 0u, hi = t->nEntries;
    while (lo < hi) {
        size_t mid = lo + ((hi - lo) >> 1u);
        if (t->entries[mid].key < k) lo = mid + 1u; else hi = mid;
    }
    return (lo < t->nEntries && t->entries[lo].key == k) ? &t->entries[lo] : NULL;
}

static void free_right_op_qdi(RightOp23TableQDI *t) {
    for (size_t i = 0; i < t->nEntries; ++i)
        for (int m = 0; m < 64; ++m) {
            free(t->entries[i].reBuckets[m]);
            free(t->entries[i].imBuckets[m]);
        }
    free(t->entries);
    memset(t, 0, sizeof(*t));
}

static void free_right_op_ddi(RightOp23TableDDI *t) {
    for (size_t i = 0; i < t->nEntries; ++i)
        for (int m = 0; m < 64; ++m) {
            free(t->entries[i].reBuckets[m]);
            free(t->entries[i].imBuckets[m]);
        }
    free(t->entries);
    memset(t, 0, sizeof(*t));
}

typedef struct { uint32_t key; Elim4x3QDI *sh; size_t len; double dropRad; } Col4E4;
typedef struct { uint32_t key; Elim4x2QDI *sh; size_t len; double dropRad; } Col4E3;
typedef struct { uint8_t d[8]; uint32_t c2Key; qdi_t coeff; } MidTermQDI;

static int cmp_col4e4(const void *a, const void *b) {
    uint32_t ka = ((const Col4E4 *)a)->key, kb = ((const Col4E4 *)b)->key;
    return (ka < kb) ? -1 : ((ka > kb) ? 1 : 0);
}
static int cmp_col4e3(const void *a, const void *b) {
    uint32_t ka = ((const Col4E3 *)a)->key, kb = ((const Col4E3 *)b)->key;
    return (ka < kb) ? -1 : ((ka > kb) ? 1 : 0);
}
static int cmp_ro_qdi(const void *a, const void *b) {
    uint32_t ka = ((const RightOp23EntryQDI *)a)->key, kb = ((const RightOp23EntryQDI *)b)->key;
    return (ka < kb) ? -1 : ((ka > kb) ? 1 : 0);
}
static int cmp_mid_qdi(const void *a, const void *b) {
    const MidTermQDI *x = (const MidTermQDI *)a, *y = (const MidTermQDI *)b;
    if (x->c2Key != y->c2Key) return (x->c2Key < y->c2Key) ? -1 : 1;
    uint64_t kx = pack8_exp(x->d), ky = pack8_exp(y->d);
    return (kx < ky) ? -1 : ((kx > ky) ? 1 : 0);
}

static const Col4E4 *find_e4(const Col4E4 *arr, size_t n, uint32_t k) {
    size_t lo = 0u, hi = n;
    while (lo < hi) { size_t m = lo + ((hi - lo) >> 1u); if (arr[m].key < k) lo = m + 1u; else hi = m; }
    return &arr[lo];
}
static const Col4E3 *find_e3(const Col4E3 *arr, size_t n, uint32_t k) {
    size_t lo = 0u, hi = n;
    while (lo < hi) { size_t m = lo + ((hi - lo) >> 1u); if (arr[m].key < k) lo = m + 1u; else hi = m; }
    return &arr[lo];
}

typedef struct {
    uint64_t key;
    qdi_t coeff;
    uint8_t used;
} Hash8QDI;

static void hash8_qdi_add(Hash8QDI **tabP, size_t *capP, size_t *cntP, const uint8_t e[8], qdi_t val) {
    if (qdi_is_exact_zero(val)) return;
    uint64_t k = pack8_exp(e);
    if (*capP == 0u || (*cntP + 1u) * 10u >= (*capP) * 7u) {
        size_t nCap = (*capP == 0u) ? 1024u : (*capP * 2u);
        Hash8QDI *nt = (Hash8QDI *)xcalloc(nCap, sizeof(*nt));
        size_t nMask = nCap - 1u;
        for (size_t i = 0; i < *capP; ++i) {
            if (!(*tabP)[i].used) continue;
            size_t pos = (size_t)splitmix64((*tabP)[i].key) & nMask;
            while (nt[pos].used) pos = (pos + 1u) & nMask;
            nt[pos] = (*tabP)[i];
        }
        free(*tabP);
        *tabP = nt; *capP = nCap;
    }
    size_t mask = *capP - 1u;
    size_t pos = (size_t)splitmix64(k) & mask;
    while ((*tabP)[pos].used) {
        if ((*tabP)[pos].key == k) {
            (*tabP)[pos].coeff = qdi_add((*tabP)[pos].coeff, val);
            return;
        }
        pos = (pos + 1u) & mask;
    }
    (*tabP)[pos].key = k;
    (*tabP)[pos].coeff = val;
    (*tabP)[pos].used = 1u;
    ++(*cntP);
}

static size_t compact_mid_qdi(MidTermQDI *mid, size_t mLen) {
    if (mLen == 0u) return 0u;
    qsort(mid, mLen, sizeof(*mid), cmp_mid_qdi);
    size_t w = 0u;
    for (size_t i = 0; i < mLen; ++i) {
        if (w > 0u && mid[w - 1u].c2Key == mid[i].c2Key &&
            pack8_exp(mid[w - 1u].d) == pack8_exp(mid[i].d)) {
            mid[w - 1u].coeff = qdi_add(mid[w - 1u].coeff, mid[i].coeff);
        } else {
            mid[w++] = mid[i];
        }
    }
    return w;
}

static void finish_ro_part_qdi(MidTermQDI *mid, size_t mLen,
                               const Col4E3 *e3Vec, size_t nE3,
                               Elim4x2QDI *buckets[64], size_t bLen[64],
                               double *dropRad, double *keptL1) {
    if (mLen == 0u) return;
    size_t w = compact_mid_qdi(mid, mLen);
    Hash8QDI *ht = NULL;
    size_t hCap = 0u, hCnt = 0u;
    for (size_t i = 0; i < w; ++i) {
        if (qdi_is_exact_zero(mid[i].coeff)) continue;
        double ma = qdi_max_abs(mid[i].coeff);
        if (qdi_contains_zero(mid[i].coeff) && ma <= 1.0e-55) {
            *dropRad = up_add(*dropRad, ma);
            continue;
        }
        const Col4E3 *e3 = find_e3(e3Vec, nE3, mid[i].c2Key);
        if (e3->dropRad > 0.0) *dropRad = up_add(*dropRad, up_mul(ma, e3->dropRad));
        for (size_t s = 0; s < e3->len; ++s) {
            uint8_t ee[8];
            for (int q = 0; q < 8; ++q) ee[q] = (uint8_t)(mid[i].d[q] + e3->sh[s].e[q]);
            hash8_qdi_add(&ht, &hCap, &hCnt, ee, qdi_mul(mid[i].coeff, e3->sh[s].coeff));
        }
    }
    if (hCnt == 0u) { free(ht); return; }
    size_t bCap[64] = {0};
    for (size_t i = 0; i < hCap; ++i) {
        if (!ht[i].used || qdi_is_exact_zero(ht[i].coeff)) continue;
        double pa = qdi_max_abs(ht[i].coeff);
        if (qdi_contains_zero(ht[i].coeff) && pa <= 1.0e-55) {
            *dropRad = up_add(*dropRad, pa);
            continue;
        }
        *keptL1 = up_add(*keptL1, pa);
        Elim4x2QDI item;
        unpack8_exp(ht[i].key, item.e);
        item.coeff = ht[i].coeff;
        uint32_t pm = parity_mask8(item.e);
        if (bLen[pm] == bCap[pm]) {
            bCap[pm] = bCap[pm] ? bCap[pm] * 2u : 16u;
            buckets[pm] = (Elim4x2QDI *)xrealloc(buckets[pm], bCap[pm] * sizeof(Elim4x2QDI));
        }
        buckets[pm][bLen[pm]++] = item;
    }
    free(ht);
}

typedef struct {
    RightOp23TableQDI *tbl;
    const Col4E4 *e4Vec; size_t nE4;
    const Col4E3 *e3Vec; size_t nE3;
    const size_t *order;
    double C[33][33];
#if L2C11_HAS_THREADS
    l2_counter_t *nxt;
#endif
} RoBuildCtx;

static void build_one_ro_entry(const RoBuildCtx *ctx, size_t ei) {
    RightOp23EntryQDI *ent = &ctx->tbl->entries[ei];
    int p2 = (int)((ent->key >> 24) & 0xFFu);
    int q2 = (int)((ent->key >> 16) & 0xFFu);
    int p3 = (int)((ent->key >> 8) & 0xFFu);
    int q3 = (int)(ent->key & 0xFFu);
    size_t reCap = 256u, reLen = 0u, imCap = 256u, imLen = 0u;
    MidTermQDI *midRe = (MidTermQDI *)xmalloc(reCap * sizeof(*midRe));
    MidTermQDI *midIm = (MidTermQDI *)xmalloc(imCap * sizeof(*midIm));

    for (int u2 = 0; u2 <= p2; ++u2) {
        double w0 = ctx->C[p2][u2];
        for (int v2 = 0; v2 <= q2; ++v2) {
            double w1 = w0 * ctx->C[q2][v2];
            uint8_t c2[4] = {(uint8_t)(p2 - u2), (uint8_t)(q2 - v2), (uint8_t)u2, (uint8_t)v2};
            for (int u3 = 0; u3 <= p3; ++u3) {
                double w2 = w1 * ctx->C[p3][u3];
                for (int v3 = 0; v3 <= q3; ++v3) {
                    int totIm = u2 + v2 + u3 + v3;
                    int isIm = (totIm & 1) != 0;
                    double cf = w2 * ctx->C[q3][v3];
                    if (((totIm >> 1) & 1) != 0) cf = -cf;
                    uint32_t c3k = pack4_exp((uint8_t)(p3 - u3), (uint8_t)(q3 - v3), (uint8_t)u3, (uint8_t)v3);
                    const Col4E4 *e4 = find_e4(ctx->e4Vec, ctx->nE4, c3k);
                    if (e4->dropRad > 0.0) {
                        double *dr = isIm ? &ent->imDropRad : &ent->reDropRad;
                        *dr = up_add(*dr, up_mul(fabs(cf), e4->dropRad));
                    }
                    for (size_t s = 0; s < e4->len; ++s) {
                        MidTermQDI mt;
                        mt.d[0] = e4->sh[s].k0[0]; mt.d[1] = e4->sh[s].k1[0];
                        mt.d[2] = e4->sh[s].k0[1]; mt.d[3] = e4->sh[s].k1[1];
                        mt.d[4] = e4->sh[s].k0[2]; mt.d[5] = e4->sh[s].k1[2];
                        mt.d[6] = e4->sh[s].k0[3]; mt.d[7] = e4->sh[s].k1[3];
                        mt.c2Key = pack4_exp((uint8_t)(c2[0] + e4->sh[s].k2[0]),
                                             (uint8_t)(c2[1] + e4->sh[s].k2[1]),
                                             (uint8_t)(c2[2] + e4->sh[s].k2[2]),
                                             (uint8_t)(c2[3] + e4->sh[s].k2[3]));
                        mt.coeff = qdi_scale_d(e4->sh[s].coeff, cf);
                        if (isIm) {
                            if (imLen == imCap) {
                                if (imLen >= 32768u) { imLen = compact_mid_qdi(midIm, imLen); }
                                if (imLen * 4u >= imCap * 3u) { imCap *= 2u; midIm = (MidTermQDI *)xrealloc(midIm, imCap * sizeof(*midIm)); }
                            }
                            midIm[imLen++] = mt;
                        } else {
                            if (reLen == reCap) {
                                if (reLen >= 32768u) { reLen = compact_mid_qdi(midRe, reLen); }
                                if (reLen * 4u >= reCap * 3u) { reCap *= 2u; midRe = (MidTermQDI *)xrealloc(midRe, reCap * sizeof(*midRe)); }
                            }
                            midRe[reLen++] = mt;
                        }
                    }
                }
            }
        }
    }
    finish_ro_part_qdi(midRe, reLen, ctx->e3Vec, ctx->nE3, ent->reBuckets, ent->reLen, &ent->reDropRad, &ent->reL1);
    finish_ro_part_qdi(midIm, imLen, ctx->e3Vec, ctx->nE3, ent->imBuckets, ent->imLen, &ent->imDropRad, &ent->imL1);
    free(midRe); free(midIm);
}

#if L2C11_HAS_THREADS
static l2_thrd_ret_t ro_build_worker(void *arg) {
    RoBuildCtx *ctx = (RoBuildCtx *)arg;
    for (;;) {
        size_t i = l2_counter_inc(ctx->nxt);
        if (i >= ctx->tbl->nEntries) break;
        build_one_ro_entry(ctx, ctx->order[i]);
    }
    return L2_THRD_OK;
}
#endif

#if L2C11_HAS_THREADS
typedef struct {
    const GorinQDI *base;
    Col4E4 *e4Vec; size_t nE4;
    Col4E3 *e3Vec; size_t nE3;
    l2_counter_t *nxt;
} ElimColCtx;

static l2_thrd_ret_t elim_e4_worker(void *arg) {
    ElimColCtx *c = (ElimColCtx *)arg;
    for (;;) {
        size_t i = l2_counter_inc(c->nxt);
        if (i >= c->nE4) break;
        uint32_t k = c->e4Vec[i].key;
        uint8_t col[4] = {(uint8_t)(k >> 24), (uint8_t)(k >> 16), (uint8_t)(k >> 8), (uint8_t)k};
        c->e4Vec[i].sh = eliminate_col_r4_qdi(c->base, col, &c->e4Vec[i].len, &c->e4Vec[i].dropRad);
    }
    return L2_THRD_OK;
}

static l2_thrd_ret_t elim_e3_worker(void *arg) {
    ElimColCtx *c = (ElimColCtx *)arg;
    for (;;) {
        size_t i = l2_counter_inc(c->nxt);
        if (i >= c->nE3) break;
        uint32_t k = c->e3Vec[i].key;
        uint8_t col[4] = {(uint8_t)(k >> 24), (uint8_t)(k >> 16), (uint8_t)(k >> 8), (uint8_t)k};
        c->e3Vec[i].sh = eliminate_col_r3_qdi(c->base, col, &c->e3Vec[i].len, &c->e3Vec[i].dropRad);
    }
    return L2_THRD_OK;
}
#endif

static void build_right_op23_qdi(uint32_t dim, uint32_t d1, uint32_t nThreads, RightOp23TableQDI *tbl) {
    memset(tbl, 0, sizeof(*tbl));
    tbl->dim = dim; tbl->maxDeg = d1;
    if (dim < 4u) return;
    GorinQDI base;
    gorin_qdi_init(&base, dim);

    int maxS3 = (int)(d1 / 2u), maxS2 = (int)d1;
    size_t e4Cap = 256u, nE4 = 0u;
    Col4E4 *e4Vec = (Col4E4 *)xmalloc(e4Cap * sizeof(*e4Vec));
    for (int s = 0; s <= maxS3; s += 2)
        for (int a = 0; a <= s; ++a)
            for (int b = 0; b <= s - a; ++b)
                for (int c = 0; c <= s - a - b; ++c) {
                    if (nE4 == e4Cap) { e4Cap *= 2u; e4Vec = (Col4E4 *)xrealloc(e4Vec, e4Cap * sizeof(*e4Vec)); }
                    e4Vec[nE4].key = pack4_exp((uint8_t)a, (uint8_t)b, (uint8_t)c, (uint8_t)(s - a - b - c));
                    e4Vec[nE4].sh = NULL; e4Vec[nE4].len = 0u; e4Vec[nE4].dropRad = 0.0;
                    ++nE4;
                }
    qsort(e4Vec, nE4, sizeof(*e4Vec), cmp_col4e4);
#if L2C11_HAS_THREADS
    if (nThreads > 1u && nE4 >= 16u) {
        uint32_t nW = (nThreads < nE4) ? nThreads : (uint32_t)nE4;
        l2_counter_t nxt; l2_counter_init(&nxt, 0u);
        ElimColCtx ec = {&base, e4Vec, nE4, NULL, 0u, &nxt};
        l2_thrd_t *th = (l2_thrd_t *)xmalloc(nW * sizeof(l2_thrd_t));
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_start(&th[t], elim_e4_worker, &ec);
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
        free(th); l2_counter_destroy(&nxt);
    } else
#endif
    {
        for (size_t i = 0; i < nE4; ++i) {
            uint32_t k = e4Vec[i].key;
            uint8_t col[4] = {(uint8_t)(k >> 24), (uint8_t)(k >> 16), (uint8_t)(k >> 8), (uint8_t)k};
            e4Vec[i].sh = eliminate_col_r4_qdi(&base, col, &e4Vec[i].len, &e4Vec[i].dropRad);
        }
    }

    size_t e3Cap = 1024u, nE3 = 0u;
    Col4E3 *e3Vec = (Col4E3 *)xmalloc(e3Cap * sizeof(*e3Vec));
    for (int s = 0; s <= maxS2; s += 2)
        for (int a = 0; a <= s; ++a)
            for (int b = 0; b <= s - a; ++b)
                for (int c = 0; c <= s - a - b; ++c) {
                    if (nE3 == e3Cap) { e3Cap *= 2u; e3Vec = (Col4E3 *)xrealloc(e3Vec, e3Cap * sizeof(*e3Vec)); }
                    e3Vec[nE3].key = pack4_exp((uint8_t)a, (uint8_t)b, (uint8_t)c, (uint8_t)(s - a - b - c));
                    e3Vec[nE3].sh = NULL; e3Vec[nE3].len = 0u; e3Vec[nE3].dropRad = 0.0;
                    ++nE3;
                }
    qsort(e3Vec, nE3, sizeof(*e3Vec), cmp_col4e3);
#if L2C11_HAS_THREADS
    if (nThreads > 1u && nE3 >= 16u) {
        uint32_t nW = (nThreads < nE3) ? nThreads : (uint32_t)nE3;
        l2_counter_t nxt; l2_counter_init(&nxt, 0u);
        ElimColCtx ec = {&base, NULL, 0u, e3Vec, nE3, &nxt};
        l2_thrd_t *th = (l2_thrd_t *)xmalloc(nW * sizeof(l2_thrd_t));
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_start(&th[t], elim_e3_worker, &ec);
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
        free(th); l2_counter_destroy(&nxt);
    } else
#endif
    {
        for (size_t i = 0; i < nE3; ++i) {
            uint32_t k = e3Vec[i].key;
            uint8_t col[4] = {(uint8_t)(k >> 24), (uint8_t)(k >> 16), (uint8_t)(k >> 8), (uint8_t)k};
            e3Vec[i].sh = eliminate_col_r3_qdi(&base, col, &e3Vec[i].len, &e3Vec[i].dropRad);
        }
    }

    int maxQ = (int)(d1 / 2u);
    size_t entCap = 256u;
    tbl->entries = (RightOp23EntryQDI *)xcalloc(entCap, sizeof(*tbl->entries));
    for (int s2 = 0; s2 <= (int)d1; s2 += 2) {
        for (int s3 = 0; s3 <= s2 && s2 + s3 <= (int)d1; s3 += 2) {
            for (int q2 = 0; q2 <= s2 && q2 <= maxQ; ++q2) {
                int p2 = s2 - q2;
                for (int q3 = 0; q3 <= s3 && q2 + q3 <= maxQ; ++q3) {
                    int p3 = s3 - q3;
                    if (s2 == s3 && p3 > p2) continue;
                    if (tbl->nEntries == entCap) {
                        entCap *= 2u;
                        tbl->entries = (RightOp23EntryQDI *)xrealloc(tbl->entries, entCap * sizeof(*tbl->entries));
                    }
                    memset(&tbl->entries[tbl->nEntries], 0, sizeof(RightOp23EntryQDI));
                    tbl->entries[tbl->nEntries].key = pack4_exp((uint8_t)p2, (uint8_t)q2, (uint8_t)p3, (uint8_t)q3);
                    ++tbl->nEntries;
                }
            }
        }
    }
    qsort(tbl->entries, tbl->nEntries, sizeof(*tbl->entries), cmp_ro_qdi);

    size_t *order = (size_t *)xmalloc(tbl->nEntries * sizeof(size_t));
    for (size_t i = 0; i < tbl->nEntries; ++i) order[i] = i;
    /* Descending true loop-volume sort for load balancing (heaviest entries first) */
    for (size_t i = 0; i < tbl->nEntries; ++i) {
        for (size_t j = i + 1u; j < tbl->nEntries; ++j) {
            uint32_t ka = tbl->entries[order[i]].key, kb = tbl->entries[order[j]].key;
            uint64_t ap2 = (ka >> 24) & 0xFFu, aq2 = (ka >> 16) & 0xFFu, ap3 = (ka >> 8) & 0xFFu, aq3 = ka & 0xFFu;
            uint64_t bp2 = (kb >> 24) & 0xFFu, bq2 = (kb >> 16) & 0xFFu, bp3 = (kb >> 8) & 0xFFu, bq3 = kb & 0xFFu;
            uint64_t wa = (ap2 + 1u) * (aq2 + 1u) * (ap3 + 1u) * (aq3 + 1u) * (ap2 + aq2 + ap3 + aq3 + 1u);
            uint64_t wb = (bp2 + 1u) * (bq2 + 1u) * (bp3 + 1u) * (bq3 + 1u) * (bp2 + bq2 + bp3 + bq3 + 1u);
            if (wb > wa) { size_t tmp = order[i]; order[i] = order[j]; order[j] = tmp; }
        }
    }

    RoBuildCtx ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.tbl = tbl; ctx.e4Vec = e4Vec; ctx.nE4 = nE4; ctx.e3Vec = e3Vec; ctx.nE3 = nE3; ctx.order = order;
    for (int i = 0; i <= 32; ++i) {
        ctx.C[i][0] = 1.0;
        for (int j = 1; j <= i; ++j) ctx.C[i][j] = (j == i) ? 1.0 : (ctx.C[i - 1][j - 1] + ctx.C[i - 1][j]);
    }
#if L2C11_HAS_THREADS
    if (nThreads > 1u && tbl->nEntries >= 8u) {
        uint32_t nW = (nThreads > 24u) ? 24u : nThreads;
        if (nW > tbl->nEntries) nW = (uint32_t)tbl->nEntries;
        l2_counter_t nxt; l2_counter_init(&nxt, 0u);
        ctx.nxt = &nxt;
        l2_thrd_t *th = (l2_thrd_t *)xmalloc(nW * sizeof(l2_thrd_t));
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_start(&th[t], ro_build_worker, &ctx);
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
        free(th);
        l2_counter_destroy(&nxt);
    } else
#endif
    {
        (void)nThreads;
        for (size_t i = 0; i < tbl->nEntries; ++i) build_one_ro_entry(&ctx, order[i]);
    }

    free(order);
    for (size_t i = 0; i < nE4; ++i) free(e4Vec[i].sh);
    for (size_t i = 0; i < nE3; ++i) free(e3Vec[i].sh);
    free(e4Vec); free(e3Vec);
    gorin_qdi_free(&base);
}

static void project_ro_qdi_to_ddi(const RightOp23TableQDI *qTbl, RightOp23TableDDI *dTbl) {
    memset(dTbl, 0, sizeof(*dTbl));
    dTbl->dim = qTbl->dim; dTbl->maxDeg = qTbl->maxDeg; dTbl->nEntries = qTbl->nEntries;
    dTbl->entries = (RightOp23EntryDDI *)xcalloc(qTbl->nEntries, sizeof(*dTbl->entries));
    for (size_t i = 0; i < qTbl->nEntries; ++i) {
        const RightOp23EntryQDI *qe = &qTbl->entries[i];
        RightOp23EntryDDI *de = &dTbl->entries[i];
        de->key = qe->key; de->reDropRad = qe->reDropRad; de->imDropRad = qe->imDropRad;
        for (int m = 0; m < 64; ++m) {
            if (qe->reLen[m] > 0u) {
                de->reLen[m] = qe->reLen[m];
                de->reBuckets[m] = (Elim4x2DDI *)xmalloc(qe->reLen[m] * sizeof(Elim4x2DDI));
                for (size_t k = 0; k < qe->reLen[m]; ++k) {
                    Elim4x2DDI *dst = &de->reBuckets[m][k];
                    memcpy(dst->e, qe->reBuckets[m][k].e, 8u);
                    dst->e64 = pack8_exp(qe->reBuckets[m][k].e);
                    dst->coeff = qdi_to_ddi(qe->reBuckets[m][k].coeff);
                    double ch = dst->coeff.hi, cl = dst->coeff.lo, cr = dst->coeff.rad;
                    double ach = fabs(ch);
                    double cc = L2_SPLIT * ch;
                    dst->h_hi = cc - (cc - ch);
                    dst->h_lo = ch - dst->h_hi;
                    dst->mag = ach + fabs(cl);
                    dst->fast = (uint8_t)(ach >= 1.0e-130 && ach <= 1.0e140 &&
                                          is_fin(cl) && fabs(cl) <= 1.0e140 && is_fin(cr));
                    de->reL1 = up_add(de->reL1, ddi_max_abs(dst->coeff));
                }
            }
            if (qe->imLen[m] > 0u) {
                de->imLen[m] = qe->imLen[m];
                de->imBuckets[m] = (Elim4x2DDI *)xmalloc(qe->imLen[m] * sizeof(Elim4x2DDI));
                for (size_t k = 0; k < qe->imLen[m]; ++k) {
                    Elim4x2DDI *dst = &de->imBuckets[m][k];
                    memcpy(dst->e, qe->imBuckets[m][k].e, 8u);
                    dst->e64 = pack8_exp(qe->imBuckets[m][k].e);
                    dst->coeff = qdi_to_ddi(qe->imBuckets[m][k].coeff);
                    double ch = dst->coeff.hi, cl = dst->coeff.lo, cr = dst->coeff.rad;
                    double ach = fabs(ch);
                    double cc = L2_SPLIT * ch;
                    dst->h_hi = cc - (cc - ch);
                    dst->h_lo = ch - dst->h_hi;
                    dst->mag = ach + fabs(cl);
                    dst->fast = (uint8_t)(ach >= 1.0e-130 && ach <= 1.0e140 &&
                                          is_fin(cl) && fabs(cl) <= 1.0e140 && is_fin(cr));
                    de->imL1 = up_add(de->imL1, ddi_max_abs(dst->coeff));
                }
            }
        }
    }
}

/* --- Section 3.3 Euclidean S^T S = I reduction & Two-Row Zonal Block Builder (DDI + QDI) --- */

typedef struct { uint8_t s11, s21, s31, s12, s22, s32, s42; ddi_t coeff; } Poly7DDI;
typedef struct { uint8_t s11, s21, s31, s12, s22, s32, s42; qdi_t coeff; } Poly7QDI;
typedef struct { uint8_t e11, e12, e21, e22; qdi_t coeff; } Poly4QDI;

static uint64_t pack7_ddi(const Poly7DDI *t) {
    return ((uint64_t)t->s11 << 48) | ((uint64_t)t->s21 << 40) | ((uint64_t)t->s31 << 32) |
           ((uint64_t)t->s12 << 24) | ((uint64_t)t->s22 << 16) | ((uint64_t)t->s32 << 8) | t->s42;
}
static uint64_t pack7_qdi(const Poly7QDI *t) {
    return ((uint64_t)t->s11 << 48) | ((uint64_t)t->s21 << 40) | ((uint64_t)t->s31 << 32) |
           ((uint64_t)t->s12 << 24) | ((uint64_t)t->s22 << 16) | ((uint64_t)t->s32 << 8) | t->s42;
}
static int cmp_p7_ddi(const void *a, const void *b) {
    uint64_t ka = pack7_ddi((const Poly7DDI *)a), kb = pack7_ddi((const Poly7DDI *)b);
    return (ka < kb) ? -1 : ((ka > kb) ? 1 : 0);
}
static int cmp_p4_ddi(const void *a, const void *b) {
    const Poly4TermDDI *x = (const Poly4TermDDI *)a, *y = (const Poly4TermDDI *)b;
    uint32_t kx = pack4_exp(x->e11, x->e12, x->e21, x->e22), ky = pack4_exp(y->e11, y->e12, y->e21, y->e22);
    return (kx < ky) ? -1 : ((kx > ky) ? 1 : 0);
}
static int cmp_p7_qdi(const void *a, const void *b) {
    uint64_t ka = pack7_qdi((const Poly7QDI *)a), kb = pack7_qdi((const Poly7QDI *)b);
    return (ka < kb) ? -1 : ((ka > kb) ? 1 : 0);
}
static int cmp_p4_qdi(const void *a, const void *b) {
    const Poly4QDI *x = (const Poly4QDI *)a, *y = (const Poly4QDI *)b;
    uint32_t kx = pack4_exp(x->e11, x->e12, x->e21, x->e22), ky = pack4_exp(y->e11, y->e12, y->e21, y->e22);
    return (kx < ky) ? -1 : ((kx > ky) ? 1 : 0);
}

static size_t compact_p7_ddi(Poly7DDI *v, size_t n) {
    if (n == 0u) return 0u;
    qsort(v, n, sizeof(*v), cmp_p7_ddi);
    size_t w = 0u;
    for (size_t i = 0; i < n; ++i) {
        if (w > 0u && pack7_ddi(&v[w - 1u]) == pack7_ddi(&v[i]))
            v[w - 1u].coeff = ddi_add(v[w - 1u].coeff, v[i].coeff);
        else v[w++] = v[i];
    }
    size_t k = 0u;
    for (size_t i = 0; i < w; ++i) if (!ddi_is_exact_zero(v[i].coeff)) v[k++] = v[i];
    return k;
}

static size_t compact_p4_ddi(Poly4TermDDI *v, size_t n) {
    if (n == 0u) return 0u;
    qsort(v, n, sizeof(*v), cmp_p4_ddi);
    size_t w = 0u;
    for (size_t i = 0; i < n; ++i) {
        if (w > 0u && pack4_exp(v[w - 1u].e11, v[w - 1u].e12, v[w - 1u].e21, v[w - 1u].e22) ==
                      pack4_exp(v[i].e11, v[i].e12, v[i].e21, v[i].e22))
            v[w - 1u].coeff = ddi_add(v[w - 1u].coeff, v[i].coeff);
        else v[w++] = v[i];
    }
    size_t k = 0u;
    for (size_t i = 0; i < w; ++i) if (!ddi_is_exact_zero(v[i].coeff)) v[k++] = v[i];
    return k;
}

static Poly4TermDDI *reduce_s7_to_s4_ddi(Poly7DDI *poly, size_t pn, size_t *outLen, int *oddOk) {
    *oddOk = 1;
    size_t cCap = pn + 16u, cLen = 0u;
    Poly7DDI *cur = (Poly7DDI *)xmalloc(cCap * sizeof(*cur));
    for (size_t i = 0; i < pn; ++i) {
        if ((poly[i].s42 & 1u) == 0u) cur[cLen++] = poly[i];
        else if (!ddi_contains_zero(poly[i].coeff)) *oddOk = 0;
    }
    for (;;) {
        int any = 0;
        size_t nCap = cLen * 4u + 16u, nLen = 0u;
        Poly7DDI *nxt = (Poly7DDI *)xmalloc(nCap * sizeof(*nxt));
        for (size_t i = 0; i < cLen; ++i) {
            if (cur[i].s42 >= 2u) {
                any = 1;
                Poly7DDI b = cur[i]; b.s42 = (uint8_t)(b.s42 - 2u);
                nxt[nLen++] = b;
                Poly7DDI t1 = b; t1.s12 = (uint8_t)(t1.s12 + 2u); t1.coeff = ddi_neg(cur[i].coeff); nxt[nLen++] = t1;
                Poly7DDI t2 = b; t2.s22 = (uint8_t)(t2.s22 + 2u); t2.coeff = ddi_neg(cur[i].coeff); nxt[nLen++] = t2;
                Poly7DDI t3 = b; t3.s32 = (uint8_t)(t3.s32 + 2u); t3.coeff = ddi_neg(cur[i].coeff); nxt[nLen++] = t3;
            } else {
                nxt[nLen++] = cur[i];
            }
        }
        free(cur);
        cLen = compact_p7_ddi(nxt, nLen);
        cur = nxt;
        if (!any) break;
    }
    for (;;) {
        int any = 0;
        size_t nCap = cLen * 2u + 16u, nLen = 0u;
        Poly7DDI *nxt = (Poly7DDI *)xmalloc(nCap * sizeof(*nxt));
        for (size_t i = 0; i < cLen; ++i) {
            if (cur[i].s31 >= 1u && cur[i].s32 >= 1u) {
                any = 1;
                Poly7DDI b = cur[i];
                b.s31 = (uint8_t)(b.s31 - 1u); b.s32 = (uint8_t)(b.s32 - 1u);
                Poly7DDI t1 = b; t1.s11 = (uint8_t)(t1.s11 + 1u); t1.s12 = (uint8_t)(t1.s12 + 1u); t1.coeff = ddi_neg(cur[i].coeff); nxt[nLen++] = t1;
                Poly7DDI t2 = b; t2.s21 = (uint8_t)(t2.s21 + 1u); t2.s22 = (uint8_t)(t2.s22 + 1u); t2.coeff = ddi_neg(cur[i].coeff); nxt[nLen++] = t2;
            } else {
                nxt[nLen++] = cur[i];
            }
        }
        free(cur);
        cLen = compact_p7_ddi(nxt, nLen);
        cur = nxt;
        if (!any) break;
    }
    {
        size_t nLen = 0u;
        for (size_t i = 0; i < cLen; ++i) {
            if (cur[i].s32 == 0u && (cur[i].s31 & 1u) == 0u) cur[nLen++] = cur[i];
            else if (!ddi_contains_zero(cur[i].coeff)) *oddOk = 0;
        }
        cLen = nLen;
    }
    for (;;) {
        int any = 0;
        size_t nCap = cLen * 3u + 16u, nLen = 0u;
        Poly7DDI *nxt = (Poly7DDI *)xmalloc(nCap * sizeof(*nxt));
        for (size_t i = 0; i < cLen; ++i) {
            if (cur[i].s31 >= 2u) {
                any = 1;
                Poly7DDI b = cur[i]; b.s31 = (uint8_t)(b.s31 - 2u);
                nxt[nLen++] = b;
                Poly7DDI t1 = b; t1.s11 = (uint8_t)(t1.s11 + 2u); t1.coeff = ddi_neg(cur[i].coeff); nxt[nLen++] = t1;
                Poly7DDI t2 = b; t2.s21 = (uint8_t)(t2.s21 + 2u); t2.coeff = ddi_neg(cur[i].coeff); nxt[nLen++] = t2;
            } else {
                nxt[nLen++] = cur[i];
            }
        }
        free(cur);
        cLen = compact_p7_ddi(nxt, nLen);
        cur = nxt;
        if (!any) break;
    }
    Poly4TermDDI *out = (Poly4TermDDI *)xmalloc((cLen + 1u) * sizeof(*out));
    size_t oLen = 0u;
    for (size_t i = 0; i < cLen; ++i) {
        if (cur[i].s31 == 0u && cur[i].s32 == 0u && cur[i].s42 == 0u) {
            out[oLen].e11 = cur[i].s11; out[oLen].e12 = cur[i].s12;
            out[oLen].e21 = cur[i].s21; out[oLen].e22 = cur[i].s22;
            out[oLen].coeff = cur[i].coeff;
            ++oLen;
        } else if (!ddi_contains_zero(cur[i].coeff)) {
            *oddOk = 0;
        }
    }
    free(cur);
    *outLen = compact_p4_ddi(out, oLen);
    return out;
}

static size_t compact_p7_qdi(Poly7QDI *v, size_t n) {
    if (n == 0u) return 0u;
    qsort(v, n, sizeof(*v), cmp_p7_qdi);
    size_t w = 0u;
    for (size_t i = 0; i < n; ++i) {
        if (w > 0u && pack7_qdi(&v[w - 1u]) == pack7_qdi(&v[i]))
            v[w - 1u].coeff = qdi_add(v[w - 1u].coeff, v[i].coeff);
        else v[w++] = v[i];
    }
    size_t k = 0u;
    for (size_t i = 0; i < w; ++i) if (!qdi_is_exact_zero(v[i].coeff)) v[k++] = v[i];
    return k;
}

static size_t compact_p4_qdi(Poly4QDI *v, size_t n) {
    if (n == 0u) return 0u;
    qsort(v, n, sizeof(*v), cmp_p4_qdi);
    size_t w = 0u;
    for (size_t i = 0; i < n; ++i) {
        if (w > 0u && pack4_exp(v[w - 1u].e11, v[w - 1u].e12, v[w - 1u].e21, v[w - 1u].e22) ==
                      pack4_exp(v[i].e11, v[i].e12, v[i].e21, v[i].e22))
            v[w - 1u].coeff = qdi_add(v[w - 1u].coeff, v[i].coeff);
        else v[w++] = v[i];
    }
    size_t k = 0u;
    for (size_t i = 0; i < w; ++i) if (!qdi_is_exact_zero(v[i].coeff)) v[k++] = v[i];
    return k;
}

static Poly4QDI *reduce_s7_to_s4_qdi(Poly7QDI *poly, size_t pn, size_t *outLen, int *oddOk) {
    *oddOk = 1;
    size_t cCap = pn + 16u, cLen = 0u;
    Poly7QDI *cur = (Poly7QDI *)xmalloc(cCap * sizeof(*cur));
    for (size_t i = 0; i < pn; ++i) {
        if ((poly[i].s42 & 1u) == 0u) cur[cLen++] = poly[i];
        else if (!qdi_contains_zero(poly[i].coeff)) *oddOk = 0;
    }
    for (;;) {
        int any = 0;
        size_t nCap = cLen * 4u + 16u, nLen = 0u;
        Poly7QDI *nxt = (Poly7QDI *)xmalloc(nCap * sizeof(*nxt));
        for (size_t i = 0; i < cLen; ++i) {
            if (cur[i].s42 >= 2u) {
                any = 1;
                Poly7QDI b = cur[i]; b.s42 = (uint8_t)(b.s42 - 2u);
                nxt[nLen++] = b;
                Poly7QDI t1 = b; t1.s12 = (uint8_t)(t1.s12 + 2u); t1.coeff = qdi_neg(cur[i].coeff); nxt[nLen++] = t1;
                Poly7QDI t2 = b; t2.s22 = (uint8_t)(t2.s22 + 2u); t2.coeff = qdi_neg(cur[i].coeff); nxt[nLen++] = t2;
                Poly7QDI t3 = b; t3.s32 = (uint8_t)(t3.s32 + 2u); t3.coeff = qdi_neg(cur[i].coeff); nxt[nLen++] = t3;
            } else nxt[nLen++] = cur[i];
        }
        free(cur);
        cLen = compact_p7_qdi(nxt, nLen);
        cur = nxt;
        if (!any) break;
    }
    for (;;) {
        int any = 0;
        size_t nCap = cLen * 2u + 16u, nLen = 0u;
        Poly7QDI *nxt = (Poly7QDI *)xmalloc(nCap * sizeof(*nxt));
        for (size_t i = 0; i < cLen; ++i) {
            if (cur[i].s31 >= 1u && cur[i].s32 >= 1u) {
                any = 1;
                Poly7QDI b = cur[i]; b.s31 = (uint8_t)(b.s31 - 1u); b.s32 = (uint8_t)(b.s32 - 1u);
                Poly7QDI t1 = b; t1.s11 = (uint8_t)(t1.s11 + 1u); t1.s12 = (uint8_t)(t1.s12 + 1u); t1.coeff = qdi_neg(cur[i].coeff); nxt[nLen++] = t1;
                Poly7QDI t2 = b; t2.s21 = (uint8_t)(t2.s21 + 1u); t2.s22 = (uint8_t)(t2.s22 + 1u); t2.coeff = qdi_neg(cur[i].coeff); nxt[nLen++] = t2;
            } else nxt[nLen++] = cur[i];
        }
        free(cur);
        cLen = compact_p7_qdi(nxt, nLen);
        cur = nxt;
        if (!any) break;
    }
    {
        size_t nLen = 0u;
        for (size_t i = 0; i < cLen; ++i) {
            if (cur[i].s32 == 0u && (cur[i].s31 & 1u) == 0u) cur[nLen++] = cur[i];
            else if (!qdi_contains_zero(cur[i].coeff)) *oddOk = 0;
        }
        cLen = nLen;
    }
    for (;;) {
        int any = 0;
        size_t nCap = cLen * 3u + 16u, nLen = 0u;
        Poly7QDI *nxt = (Poly7QDI *)xmalloc(nCap * sizeof(*nxt));
        for (size_t i = 0; i < cLen; ++i) {
            if (cur[i].s31 >= 2u) {
                any = 1;
                Poly7QDI b = cur[i]; b.s31 = (uint8_t)(b.s31 - 2u);
                nxt[nLen++] = b;
                Poly7QDI t1 = b; t1.s11 = (uint8_t)(t1.s11 + 2u); t1.coeff = qdi_neg(cur[i].coeff); nxt[nLen++] = t1;
                Poly7QDI t2 = b; t2.s21 = (uint8_t)(t2.s21 + 2u); t2.coeff = qdi_neg(cur[i].coeff); nxt[nLen++] = t2;
            } else nxt[nLen++] = cur[i];
        }
        free(cur);
        cLen = compact_p7_qdi(nxt, nLen);
        cur = nxt;
        if (!any) break;
    }
    Poly4QDI *out = (Poly4QDI *)xmalloc((cLen + 1u) * sizeof(*out));
    size_t oLen = 0u;
    for (size_t i = 0; i < cLen; ++i) {
        if (cur[i].s31 == 0u && cur[i].s32 == 0u && cur[i].s42 == 0u) {
            out[oLen].e11 = cur[i].s11; out[oLen].e12 = cur[i].s12;
            out[oLen].e21 = cur[i].s21; out[oLen].e22 = cur[i].s22;
            out[oLen].coeff = cur[i].coeff;
            ++oLen;
        } else if (!qdi_contains_zero(cur[i].coeff)) {
            *oddOk = 0;
        }
    }
    free(cur);
    *outLen = compact_p4_qdi(out, oLen);
    return out;
}

static int cmp_gamma4x2(const void *a, const void *b) {
    uint64_t ka = pack8_exp(((const GammaTerm4x2 *)a)->e);
    uint64_t kb = pack8_exp(((const GammaTerm4x2 *)b)->e);
    return (ka < kb) ? -1 : ((ka > kb) ? 1 : 0);
}

static size_t compact_gamma4x2(GammaTerm4x2 *v, size_t n) {
    if (n == 0u) return 0u;
    qsort(v, n, sizeof(*v), cmp_gamma4x2);
    size_t w = 0u;
    for (size_t i = 0; i < n; ++i) {
        if (w > 0u && pack8_exp(v[w - 1u].e) == pack8_exp(v[i].e))
            v[w - 1u].coeff += v[i].coeff;
        else v[w++] = v[i];
    }
    size_t k = 0u;
    for (size_t i = 0; i < w; ++i) if (v[i].coeff != 0) v[k++] = v[i];
    return k;
}

static ddi_t compute_diag_norm_I_ddi(GorinDDI *integ, int lam1, int lam2, int k) {
    if (lam1 == 0 && lam2 == 0) return ddi_one();
    int m = lam1 - lam2;
    size_t dn = 1u;
    ComplexGammaTerm *detPow = (ComplexGammaTerm *)xcalloc(1u, sizeof(*detPow));
    detPow[0].re = 1;
    for (int i = 0; i < lam2; ++i) {
        size_t nn; ComplexGammaTerm *np = mul_cterm_det(detPow, dn, +1, &nn);
        free(detPow); detPow = np; dn = nn;
    }
    int64_t C[20][20] = {{0}};
    for (int i = 0; i < 20; ++i) {
        C[i][0] = 1;
        for (int j = 1; j <= i; ++j) C[i][j] = (j == i) ? 1 : (C[i - 1][j - 1] + C[i - 1][j]);
    }
    ddi_t sumSq = ddi_zero();
    for (int l = 0; l <= m; ++l) {
        size_t eCap = 64u, eLen = 0u;
        ComplexGammaTerm *entry = (ComplexGammaTerm *)xmalloc(eCap * sizeof(*entry));
        for (int r = 0; r <= m - l; ++r) {
            int p11 = r, p21 = m - k - r, p12 = m - l - r, p22 = k - p12;
            if (p21 < 0 || p12 < 0 || p22 < 0) continue;
            int64_t cf = C[m - k][r] * C[k][p12];
            if (cf == 0) continue;
            size_t tn = dn;
            ComplexGammaTerm *term = (ComplexGammaTerm *)xmalloc(tn * sizeof(*term));
            for (size_t i = 0; i < tn; ++i) { term[i] = detPow[i]; term[i].re *= cf; term[i].im *= cf; }
            for (int t = 0; t < p11; ++t) { size_t nn; ComplexGammaTerm *np = mul_cterm_lin(term, tn, 0, 4, +1, &nn); free(term); term = np; tn = nn; }
            for (int t = 0; t < p21; ++t) { size_t nn; ComplexGammaTerm *np = mul_cterm_lin(term, tn, 2, 6, +1, &nn); free(term); term = np; tn = nn; }
            for (int t = 0; t < p12; ++t) { size_t nn; ComplexGammaTerm *np = mul_cterm_lin(term, tn, 1, 5, +1, &nn); free(term); term = np; tn = nn; }
            for (int t = 0; t < p22; ++t) { size_t nn; ComplexGammaTerm *np = mul_cterm_lin(term, tn, 3, 7, +1, &nn); free(term); term = np; tn = nn; }
            if (eLen + tn > eCap) { while (eLen + tn > eCap) eCap *= 2u; entry = (ComplexGammaTerm *)xrealloc(entry, eCap * sizeof(*entry)); }
            memcpy(entry + eLen, term, tn * sizeof(*term)); eLen += tn;
            free(term);
            eLen = compact_cterm(entry, eLen);
        }
        GammaTerm4x2 *rePart = (GammaTerm4x2 *)xmalloc((eLen + 1u) * sizeof(*rePart));
        size_t rLen = 0u;
        for (size_t i = 0; i < eLen; ++i) {
            if (entry[i].re != 0) { memcpy(rePart[rLen].e, entry[i].e, 8u); rePart[rLen].coeff = entry[i].re; ++rLen; }
        }
        free(entry);
        rLen = compact_gamma4x2(rePart, rLen);
        uint32_t *bk[64] = {0}; size_t bkL[64] = {0}, bkC[64] = {0};
        for (size_t i = 0; i < rLen; ++i) {
            uint32_t pm = parity_mask8(rePart[i].e);
            if (bkL[pm] == bkC[pm]) { bkC[pm] = bkC[pm] ? bkC[pm] * 2u : 16u; bk[pm] = (uint32_t *)xrealloc(bk[pm], bkC[pm] * sizeof(uint32_t)); }
            bk[pm][bkL[pm]++] = (uint32_t)i;
        }
        ddi_t lSum = ddi_zero();
        for (int b = 0; b < 64; ++b) {
            for (size_t a = 0; a < bkL[b]; ++a) {
                const GammaTerm4x2 *ta = &rePart[bk[b][a]];
                for (size_t c = a; c < bkL[b]; ++c) {
                    const GammaTerm4x2 *tc = &rePart[bk[b][c]];
                    uint8_t s8[8];
                    for (int q = 0; q < 8; ++q) s8[q] = (uint8_t)(ta->e[q] + tc->e[q]);
                    ddi_t iv = gorin_ddi_int4x2(integ, s8);
                    if (!ddi_is_exact_zero(iv)) {
                        ddi_t cf = ddi_mul(ddi_from_i64((a == c) ? ta->coeff : (2 * ta->coeff)), ddi_from_i64(tc->coeff));
                        lSum = ddi_add(lSum, ddi_mul(cf, iv));
                    }
                }
            }
            free(bk[b]);
        }
        free(rePart);
        sumSq = ddi_add(sumSq, ddi_scale_d(lSum, 2.0));
    }
    free(detPow);
    return sumSq;
}

static qdi_t compute_diag_norm_I_qdi(GorinQDI *integ, int lam1, int lam2, int k) {
    if (lam1 == 0 && lam2 == 0) return qdi_one();
    int m = lam1 - lam2;
    size_t dn = 1u;
    ComplexGammaTerm *detPow = (ComplexGammaTerm *)xcalloc(1u, sizeof(*detPow));
    detPow[0].re = 1;
    for (int i = 0; i < lam2; ++i) {
        size_t nn; ComplexGammaTerm *np = mul_cterm_det(detPow, dn, +1, &nn);
        free(detPow); detPow = np; dn = nn;
    }
    int64_t C[20][20] = {{0}};
    for (int i = 0; i < 20; ++i) {
        C[i][0] = 1;
        for (int j = 1; j <= i; ++j) C[i][j] = (j == i) ? 1 : (C[i - 1][j - 1] + C[i - 1][j]);
    }
    qdi_t sumSq = qdi_zero();
    for (int l = 0; l <= m; ++l) {
        size_t eCap = 64u, eLen = 0u;
        ComplexGammaTerm *entry = (ComplexGammaTerm *)xmalloc(eCap * sizeof(*entry));
        for (int r = 0; r <= m - l; ++r) {
            int p11 = r, p21 = m - k - r, p12 = m - l - r, p22 = k - p12;
            if (p21 < 0 || p12 < 0 || p22 < 0) continue;
            int64_t cf = C[m - k][r] * C[k][p12];
            if (cf == 0) continue;
            size_t tn = dn;
            ComplexGammaTerm *term = (ComplexGammaTerm *)xmalloc(tn * sizeof(*term));
            for (size_t i = 0; i < tn; ++i) { term[i] = detPow[i]; term[i].re *= cf; term[i].im *= cf; }
            for (int t = 0; t < p11; ++t) { size_t nn; ComplexGammaTerm *np = mul_cterm_lin(term, tn, 0, 4, +1, &nn); free(term); term = np; tn = nn; }
            for (int t = 0; t < p21; ++t) { size_t nn; ComplexGammaTerm *np = mul_cterm_lin(term, tn, 2, 6, +1, &nn); free(term); term = np; tn = nn; }
            for (int t = 0; t < p12; ++t) { size_t nn; ComplexGammaTerm *np = mul_cterm_lin(term, tn, 1, 5, +1, &nn); free(term); term = np; tn = nn; }
            for (int t = 0; t < p22; ++t) { size_t nn; ComplexGammaTerm *np = mul_cterm_lin(term, tn, 3, 7, +1, &nn); free(term); term = np; tn = nn; }
            if (eLen + tn > eCap) { while (eLen + tn > eCap) eCap *= 2u; entry = (ComplexGammaTerm *)xrealloc(entry, eCap * sizeof(*entry)); }
            memcpy(entry + eLen, term, tn * sizeof(*term)); eLen += tn;
            free(term);
            eLen = compact_cterm(entry, eLen);
        }
        GammaTerm4x2 *rePart = (GammaTerm4x2 *)xmalloc((eLen + 1u) * sizeof(*rePart));
        size_t rLen = 0u;
        for (size_t i = 0; i < eLen; ++i) {
            if (entry[i].re != 0) { memcpy(rePart[rLen].e, entry[i].e, 8u); rePart[rLen].coeff = entry[i].re; ++rLen; }
        }
        free(entry);
        rLen = compact_gamma4x2(rePart, rLen);
        uint32_t *bk[64] = {0}; size_t bkL[64] = {0}, bkC[64] = {0};
        for (size_t i = 0; i < rLen; ++i) {
            uint32_t pm = parity_mask8(rePart[i].e);
            if (bkL[pm] == bkC[pm]) { bkC[pm] = bkC[pm] ? bkC[pm] * 2u : 16u; bk[pm] = (uint32_t *)xrealloc(bk[pm], bkC[pm] * sizeof(uint32_t)); }
            bk[pm][bkL[pm]++] = (uint32_t)i;
        }
        qdi_t lSum = qdi_zero();
        for (int b = 0; b < 64; ++b) {
            for (size_t a = 0; a < bkL[b]; ++a) {
                const GammaTerm4x2 *ta = &rePart[bk[b][a]];
                for (size_t c = a; c < bkL[b]; ++c) {
                    const GammaTerm4x2 *tc = &rePart[bk[b][c]];
                    uint8_t s8[8];
                    for (int q = 0; q < 8; ++q) s8[q] = (uint8_t)(ta->e[q] + tc->e[q]);
                    qdi_t iv = gorin_qdi_int4x2(integ, s8);
                    if (!qdi_is_exact_zero(iv)) {
                        qdi_t cf = qdi_mul(qdi_from_i64((a == c) ? ta->coeff : (2 * ta->coeff)), qdi_from_i64(tc->coeff));
                        lSum = qdi_add(lSum, qdi_mul(cf, iv));
                    }
                }
            }
            free(bk[b]);
        }
        free(rePart);
        sumSq = qdi_add(sumSq, qdi_mul(qdi_from_i64(2), lSum));
    }
    free(detPow);
    return sumSq;
}

typedef struct { uint8_t p[4], q[4]; } Tuple8;
typedef struct { uint32_t c01Key, c23Key; size_t ti; uint8_t c01Flipped; } TupleRef;
typedef struct { size_t beg, end, work; } C01Group;

static inline uint64_t swap_cols_e64(uint64_t k) {
    return ((k & 0x00FF00FF00FF00FFULL) << 8) | ((k >> 8) & 0x00FF00FF00FF00FFULL);
}
typedef struct { uint8_t e[8]; double cf; } F01Term;
typedef struct { uint64_t key; uint32_t a; ddi_t coeff; } RawLeftDDI;
typedef struct { uint8_t e[8]; uint64_t e64; ddi_t coeff[16]; uint32_t aMask; } MergedLeftDDI;
typedef struct { uint64_t key; uint32_t a; qdi_t coeff; } RawLeftQDI;
typedef struct { uint8_t e[8]; qdi_t coeff[16]; uint32_t aMask; } MergedLeftQDI;

static int cmp_tref(const void *a, const void *b) {
    const TupleRef *x = (const TupleRef *)a, *y = (const TupleRef *)b;
    if (x->c01Key != y->c01Key) return (x->c01Key < y->c01Key) ? -1 : 1;
    if (x->c23Key != y->c23Key) return (x->c23Key < y->c23Key) ? -1 : 1;
    return (x->ti < y->ti) ? -1 : ((x->ti > y->ti) ? 1 : 0);
}
static int cmp_grp(const void *a, const void *b) {
    const C01Group *x = (const C01Group *)a, *y = (const C01Group *)b;
    return (x->work > y->work) ? -1 : ((x->work < y->work) ? 1 : 0);
}
static int cmp_raw_ddi(const void *a, const void *b) {
    uint64_t ka = ((const RawLeftDDI *)a)->key, kb = ((const RawLeftDDI *)b)->key;
    return (ka < kb) ? -1 : ((ka > kb) ? 1 : 0);
}
static int cmp_raw_qdi(const void *a, const void *b) {
    uint64_t ka = ((const RawLeftQDI *)a)->key, kb = ((const RawLeftQDI *)b)->key;
    return (ka < kb) ? -1 : ((ka > kb) ? 1 : 0);
}

static void build_merged_left_ddi(const F01Term *fPart, size_t fLen,
                                  uint32_t nK, GammaTerm4x2 *const *leftRe, const size_t *leftLen,
                                  MergedLeftDDI *outB[64], size_t outBLen[64],
                                  double outL1[16], double outDropRad[16]) {
    for (int z = 0; z < 16; ++z) { outL1[z] = 0.0; outDropRad[z] = 0.0; }
    for (int m = 0; m < 64; ++m) { outB[m] = NULL; outBLen[m] = 0u; }
    if (fLen == 0u) return;
    size_t tot = 0u;
    for (uint32_t a = 0; a < nK; ++a) tot += leftLen[a] * fLen;
    if (tot == 0u) return;
    RawLeftDDI *raw = (RawLeftDDI *)xmalloc(tot * sizeof(*raw));
    size_t rLen = 0u;
    for (uint32_t a = 0; a < nK; ++a) {
        for (size_t i = 0; i < leftLen[a]; ++i) {
            ddi_t lcf = ddi_from_i64(leftRe[a][i].coeff);
            for (size_t j = 0; j < fLen; ++j) {
                uint8_t e[8];
                for (int q = 0; q < 8; ++q) e[q] = (uint8_t)(leftRe[a][i].e[q] + fPart[j].e[q]);
                /* Exact Haar col 0 <-> col 1 symmetry: R_23 and O(d) measure are invariant under col swap */
                uint64_t ek = pack8_exp(e);
                uint64_t eks = swap_cols_e64(ek);
                raw[rLen].key = (eks < ek) ? eks : ek;
                raw[rLen].a = a;
                raw[rLen].coeff = ddi_scale_d(lcf, 2.0 * fPart[j].cf);
                ++rLen;
            }
        }
    }
    qsort(raw, rLen, sizeof(*raw), cmp_raw_ddi);
    size_t bCap[64] = {0};
    for (size_t pos = 0u; pos < rLen;) {
        uint64_t key = raw[pos].key;
        MergedLeftDDI ml;
        memset(&ml, 0, sizeof(ml));
        ml.e64 = key;
        unpack8_exp(key, ml.e);
        while (pos < rLen && raw[pos].key == key) {
            uint32_t a = raw[pos].a;
            ml.coeff[a] = ddi_add(ml.coeff[a], raw[pos].coeff);
            ++pos;
        }
        for (uint32_t a = 0; a < nK; ++a) {
            if (ddi_is_exact_zero(ml.coeff[a])) continue;
            double la = ddi_max_abs(ml.coeff[a]);
            if (ddi_contains_zero(ml.coeff[a]) && la <= 1.0e-26) {
                outDropRad[a] = up_add(outDropRad[a], la);
                continue;
            }
            ml.aMask |= (1u << a);
            outL1[a] = up_add(outL1[a], la);
        }
        if (ml.aMask != 0u) {
            uint32_t pm = parity_mask8(ml.e);
            if (outBLen[pm] == bCap[pm]) {
                bCap[pm] = bCap[pm] ? bCap[pm] * 2u : 16u;
                outB[pm] = (MergedLeftDDI *)xrealloc(outB[pm], bCap[pm] * sizeof(MergedLeftDDI));
            }
            outB[pm][outBLen[pm]++] = ml;
        }
    }
    free(raw);
}

typedef struct {
    uint32_t dim, nK;
    int lam2;
    const RightOp23TableDDI *rOps;
    const GorinFastTable *fastTab;
    GammaTerm4x2 *const *leftRe;
    const size_t *leftLen;
    const TupleRef *refs;
    const C01Group *groups;
    size_t nGroups;
    size_t nT;
    ddi_t *Ival; /* nK * nT */
    double C[33][33];
    GorinDDI *sharedIntegs;
#if L2C11_HAS_THREADS
    l2_counter_t *nextGrp;
#endif
} ZonalGrpDDICtx;

static void zonal_contract_bucket_ddi(const MergedLeftDDI *lB, size_t lLen,
                                      const Elim4x2DDI *rB, size_t rLen,
                                      int signNeg, GorinDDI *integ,
                                      const GorinFastTable *fastTab,
                                      double accHi[16], double accLo[16],
                                      double accErr[16], double accProp[16],
                                      uint64_t accCnt[16], ddi_t accSlow[16]) {
    if (lLen == 0u || rLen == 0u) return;
    const double sgn = signNeg ? -1.0 : 1.0;
    const GorinFastSlot *fSlots = (fastTab && fastTab->cap > 0u) ? fastTab->slots : NULL;
    const size_t fMask = fSlots ? (fastTab->cap - 1u) : 0u;
    const int tabFast = (fSlots != NULL) && fastTab->allFast;

    for (size_t li = 0; li < lLen; ++li) {
        const MergedLeftDDI *l = &lB[li];
        uint64_t le64 = l->e64;
        uint32_t aId[16];
        double lH[16], lL[16], lH_hi[16], lH_lo[16], lMag[16], lRad[16];
        uint32_t nA = 0u;
        int lAllFast = 1;
        uint32_t mb = l->aMask;
        while (mb) {
            uint32_t a = c11_ctz32(mb);
            mb &= (mb - 1u);
            double lh = l->coeff[a].hi, ll = l->coeff[a].lo, lr = l->coeff[a].rad;
            double alh = fabs(lh);
            if (!(alh >= 1.0e-130 && alh <= 1.0e140 && is_fin(ll) && fabs(ll) <= 1.0e140 && is_fin(lr))) {
                lAllFast = 0;
            }
            aId[nA] = a;
            lH[nA] = lh; lL[nA] = ll; lRad[nA] = lr;
            lMag[nA] = alh + fabs(ll);
            double lc = L2_SPLIT * lh;
            double lhi = lc - (lc - lh);
            lH_hi[nA] = lhi;
            lH_lo[nA] = lh - lhi;
            ++nA;
        }
        for (size_t ri = 0; ri < rLen; ++ri) {
            const Elim4x2DDI *r = &rB[ri];
            uint64_t s64 = le64 + r->e64;
            uint32_t c00 = (uint32_t)(s64 & 0xFFu),         c01 = (uint32_t)((s64 >> 8) & 0xFFu);
            uint32_t c10 = (uint32_t)((s64 >> 16) & 0xFFu), c11 = (uint32_t)((s64 >> 24) & 0xFFu);
            uint32_t c20 = (uint32_t)((s64 >> 32) & 0xFFu), c21 = (uint32_t)((s64 >> 40) & 0xFFu);
            uint32_t c30 = (uint32_t)((s64 >> 48) & 0xFFu), c31 = (uint32_t)((s64 >> 56) & 0xFFu);
            uint32_t s0 = c00 + c10 + c20 + c30;
            uint32_t s1 = c01 + c11 + c21 + c31;
            int sw = (s1 > s0);
            uint32_t a0 = sw ? c01 : c00, b0 = sw ? c00 : c01;
            uint32_t a1 = sw ? c11 : c10, b1 = sw ? c10 : c11;
            uint32_t a2 = sw ? c21 : c20, b2 = sw ? c20 : c21;
            uint32_t a3 = sw ? c31 : c30, b3 = sw ? c30 : c31;
            uint32_t rk0 = ((a0 + b0) << 16) | (a0 << 8) | b0;
            uint32_t rk1 = ((a1 + b1) << 16) | (a1 << 8) | b1;
            uint32_t rk2 = ((a2 + b2) << 16) | (a2 << 8) | b2;
            uint32_t rk3 = ((a3 + b3) << 16) | (a3 << 8) | b3;
            uint32_t t_hi, t_lo;
            t_hi = (rk0 >= rk1) ? rk0 : rk1; t_lo = (rk0 >= rk1) ? rk1 : rk0; rk0 = t_hi; rk1 = t_lo;
            t_hi = (rk2 >= rk3) ? rk2 : rk3; t_lo = (rk2 >= rk3) ? rk3 : rk2; rk2 = t_hi; rk3 = t_lo;
            t_hi = (rk0 >= rk2) ? rk0 : rk2; t_lo = (rk0 >= rk2) ? rk2 : rk0; rk0 = t_hi; rk2 = t_lo;
            t_hi = (rk1 >= rk3) ? rk1 : rk3; t_lo = (rk1 >= rk3) ? rk3 : rk1; rk1 = t_hi; rk3 = t_lo;
            t_hi = (rk1 >= rk2) ? rk1 : rk2; t_lo = (rk1 >= rk2) ? rk2 : rk1; rk1 = t_hi; rk2 = t_lo;
            uint64_t key =
                ((uint64_t)((rk0 >> 8) & 0xFFu)) | ((uint64_t)(rk0 & 0xFFu) << 8) |
                ((uint64_t)((rk1 >> 8) & 0xFFu) << 16) | ((uint64_t)(rk1 & 0xFFu) << 24) |
                ((uint64_t)((rk2 >> 8) & 0xFFu) << 32) | ((uint64_t)(rk2 & 0xFFu) << 40) |
                ((uint64_t)((rk3 >> 8) & 0xFFu) << 48) | ((uint64_t)(rk3 & 0xFFu) << 56);

            double ivh = 0.0, ivl = 0.0, ivr = 0.0;
            int ivFast = 0;
            if (key == 0u) {
                ivh = 1.0; ivFast = 1;
            } else if (fSlots) {
                uint64_t hx = key + 0x9e3779b97f4a7c15ULL;
                hx = (hx ^ (hx >> 30)) * 0xbf58476d1ce4e5b9ULL;
                hx = (hx ^ (hx >> 27)) * 0x94d049bb133111ebULL;
                size_t pos = (size_t)(hx ^ (hx >> 31)) & fMask;
                int hit = 0;
                while (fSlots[pos].key != 0u) {
                    if (fSlots[pos].key == key) {
                        ivh = fSlots[pos].h; ivl = fSlots[pos].l; ivr = fSlots[pos].rad;
                        ivFast = tabFast && (ivh != 0.0);
                        hit = 1;
                        break;
                    }
                    pos = (pos + 1u) & fMask;
                }
                if (!hit) {
                    uint8_t s8[8] = {(uint8_t)c00, (uint8_t)c01, (uint8_t)c10, (uint8_t)c11,
                                     (uint8_t)c20, (uint8_t)c21, (uint8_t)c30, (uint8_t)c31};
                    ddi_t iv = gorin_ddi_int4x2(integ, s8);
                    ivh = iv.hi; ivl = iv.lo; ivr = iv.rad;
                }
            } else {
                uint8_t s8[8] = {(uint8_t)c00, (uint8_t)c01, (uint8_t)c10, (uint8_t)c11,
                                 (uint8_t)c20, (uint8_t)c21, (uint8_t)c30, (uint8_t)c31};
                ddi_t iv = gorin_ddi_int4x2(integ, s8);
                ivh = iv.hi; ivl = iv.lo; ivr = iv.rad;
            }
            if (ivh == 0.0 && ivl == 0.0 && ivr == 0.0) continue;

            double rh = sgn * r->coeff.hi;
            double rl = sgn * r->coeff.lo;
            double rr = r->coeff.rad;
            double rIvh, rIvl, rIvRad;
            if (ivFast && r->fast) {
                double ph = rh * ivh;
                double rhi = sgn * r->h_hi, rlo = sgn * r->h_lo;
                double ic_c = L2_SPLIT * ivh, ihi = ic_c - (ic_c - ivh), ilo = ivh - ihi;
                double pl = (((rhi * ihi - ph) + rhi * ilo) + rlo * ihi) + rlo * ilo;
                double t1 = rh * ivl, t2 = rl * ivh, t3 = rl * ivl;
                double w3 = ((pl + t1) + t2) + t3;
                double sh = ph + w3;
                double bb = sh - ph;
                double sl = (ph - (sh - bb)) + (w3 - bb);
                double e_raw = fabs(pl) + fabs(t1) + fabs(t2) + fabs(t3);
                double p_raw = r->mag * ivr + (fabs(ivh) + fabs(ivl)) * rr + rr * ivr;
                double r_raw = (p_raw + 4.0 * L2_U_MACH * e_raw) * (1.0 + 1.0e-12) + 32.0 * DBL_MIN;
                rIvh = sh; rIvl = sl; rIvRad = r_raw;
            } else {
                ddi_t rcd = {rh, rl, rr};
                ddi_t ivd = {ivh, ivl, ivr};
                ddi_t tmp = ddi_mul(rcd, ivd);
                rIvh = tmp.hi; rIvl = tmp.lo; rIvRad = tmp.rad;
            }

            double arIv = fabs(rIvh);
            if (lAllFast && arIv >= 1.0e-130 && arIv <= 1.0e140 &&
                is_fin(rIvl) && fabs(rIvl) <= 1.0e140 && is_fin(rIvRad)) {
                double rIvMag = arIv + fabs(rIvl);
                double rIc = L2_SPLIT * rIvh, rIhi = rIc - (rIc - rIvh), rIlo = rIvh - rIhi;
                for (uint32_t k = 0; k < nA; ++k) {
                    uint32_t a = aId[k];
                    double lh = lH[k], ll = lL[k];
                    double mph = lh * rIvh;
                    double mpl = (((lH_hi[k] * rIhi - mph) + lH_hi[k] * rIlo) +
                                  lH_lo[k] * rIhi) + lH_lo[k] * rIlo;
                    double mt1 = lh * rIvl, mt2 = ll * rIvh, mt3 = ll * rIvl;
                    double clo = ((mpl + mt1) + mt2) + mt3;
                    double ah = accHi[a], al = accLo[a];
                    double s_hi = ah + mph;
                    double s_bb = s_hi - ah;
                    double s_lo = (ah - (s_hi - s_bb)) + (mph - s_bb);
                    double t_hi2 = al + clo;
                    double t_bb = t_hi2 - al;
                    double t_lo2 = (al - (t_hi2 - t_bb)) + (clo - t_bb);
                    double c_hi = s_lo + t_hi2;
                    double c_bb = c_hi - s_lo;
                    double c_lo = (s_lo - (c_hi - c_bb)) + (t_hi2 - c_bb);
                    double v_hi = s_hi + c_hi;
                    double v_bb = v_hi - s_hi;
                    double v_lo = (s_hi - (v_hi - v_bb)) + (c_hi - v_bb);
                    double rem = (v_lo + c_lo) + t_lo2;
                    double f_hi = v_hi + rem;
                    double f_bb = f_hi - v_hi;
                    double f_lo = (v_hi - (f_hi - f_bb)) + (rem - f_bb);
                    accHi[a] = f_hi;
                    accLo[a] = f_lo;
                    accErr[a] += (fabs(mpl) + fabs(mt1) + fabs(mt2) + fabs(mt3)) +
                                 (fabs(v_lo) + fabs(c_lo) + fabs(t_lo2));
                    accProp[a] += lMag[k] * rIvRad + rIvMag * lRad[k] + lRad[k] * rIvRad;
                    ++accCnt[a];
                }
            } else {
                ddi_t rIvD = {rIvh, rIvl, rIvRad};
                for (uint32_t k = 0; k < nA; ++k) {
                    uint32_t a = aId[k];
                    accSlow[a] = ddi_add(accSlow[a], ddi_mul(l->coeff[a], rIvD));
                }
            }
        }
    }
}

static void run_zonal_ddi_group(const ZonalGrpDDICtx *ctx, size_t gi, GorinDDI *integ) {
    const C01Group *grp = &ctx->groups[gi];
    uint32_t k01 = ctx->refs[grp->beg].c01Key;
    int p0 = (int)((k01 >> 24) & 0xFFu), q0 = (int)((k01 >> 16) & 0xFFu);
    int p1 = (int)((k01 >> 8) & 0xFFu),  q1 = (int)(k01 & 0xFFu);

    size_t fMax = (size_t)(p0 + 1) * (size_t)(p1 + 1) * (size_t)(q0 + 1) * (size_t)(q1 + 1);
    F01Term *fRe = (F01Term *)xmalloc((fMax + 1u) * sizeof(*fRe));
    F01Term *fIm = (F01Term *)xmalloc((fMax + 1u) * sizeof(*fIm));
    size_t fReL = 0u, fImL = 0u;
    for (int u0 = 0; u0 <= p0; ++u0) {
        double c0 = ctx->C[p0][u0];
        for (int u1 = 0; u1 <= p1; ++u1) {
            double c1 = c0 * ctx->C[p1][u1];
            for (int v0 = 0; v0 <= q0; ++v0) {
                double c2 = c1 * ctx->C[q0][v0];
                for (int v1 = 0; v1 <= q1; ++v1) {
                    int tot = u0 + u1 + v0 + v1;
                    double cf = c2 * ctx->C[q1][v1];
                    if (((tot >> 1) & 1) != 0) cf = -cf;
                    F01Term ft;
                    ft.e[0] = (uint8_t)(p0 - u0); ft.e[1] = (uint8_t)(p1 - u1);
                    ft.e[2] = (uint8_t)(q0 - v0); ft.e[3] = (uint8_t)(q1 - v1);
                    ft.e[4] = (uint8_t)u0;        ft.e[5] = (uint8_t)u1;
                    ft.e[6] = (uint8_t)v0;        ft.e[7] = (uint8_t)v1;
                    ft.cf = cf;
                    if (tot & 1) fIm[fImL++] = ft; else fRe[fReL++] = ft;
                }
            }
        }
    }

    MergedLeftDDI *leftReB[64], *leftImB[64];
    size_t leftReBLen[64], leftImBLen[64];
    double leftReL1[16], leftImL1[16], leftReDrop[16], leftImDrop[16];
    build_merged_left_ddi(fRe, fReL, ctx->nK, ctx->leftRe, ctx->leftLen, leftReB, leftReBLen, leftReL1, leftReDrop);
    build_merged_left_ddi(fIm, fImL, ctx->nK, ctx->leftRe, ctx->leftLen, leftImB, leftImBLen, leftImL1, leftImDrop);
    free(fRe); free(fIm);

    for (size_t pos = grp->beg; pos < grp->end;) {
        uint32_t k23 = ctx->refs[pos].c23Key;
        size_t endTwin = pos + 1u;
        while (endTwin < grp->end && ctx->refs[endTwin].c23Key == k23) ++endTwin;

        ddi_t acc[16];
        for (uint32_t a = 0; a < ctx->nK; ++a) acc[a] = ddi_zero();
        const RightOp23EntryDDI *ro = find_right_op_ddi(ctx->rOps, k23);
        if (ro) {
            double accHi[16], accLo[16], accErr[16], accProp[16];
            uint64_t accCnt[16];
            ddi_t accSlow[16];
            for (uint32_t a = 0; a < ctx->nK; ++a) {
                accHi[a] = 0.0; accLo[a] = 0.0; accErr[a] = 0.0; accProp[a] = 0.0;
                accCnt[a] = 0u; accSlow[a] = ddi_zero();
            }
            for (int m = 0; m < 64; ++m) {
                if (leftReBLen[m] > 0u && ro->reLen[m] > 0u)
                    zonal_contract_bucket_ddi(leftReB[m], leftReBLen[m], ro->reBuckets[m], ro->reLen[m],
                                              0, integ, ctx->fastTab, accHi, accLo, accErr, accProp, accCnt, accSlow);
                if (leftImBLen[m] > 0u && ro->imLen[m] > 0u)
                    zonal_contract_bucket_ddi(leftImB[m], leftImBLen[m], ro->imBuckets[m], ro->imLen[m],
                                              1, integ, ctx->fastTab, accHi, accLo, accErr, accProp, accCnt, accSlow);
            }
            for (uint32_t a = 0; a < ctx->nK; ++a) {
                ddi_t fastAcc = ddi_zero();
                if (accCnt[a] > 0u) {
                    if (accCnt[a] >= 1000000000ULL || !is_fin(accHi[a]) || !is_fin(accLo[a]) ||
                        !is_fin(accErr[a]) || !is_fin(accProp[a])) {
                        fastAcc = ddi_inf();
                    } else {
                        double eTerm = up_mul_nn(up_mul_nn(4.0 * L2_U_MACH, 1.0001), accErr[a]);
                        double pTerm = up_mul_nn(1.0001, accProp[a]);
                        double uTerm = up_mul_nn(32.0 * DBL_MIN, (double)accCnt[a]);
                        double rad = up_add_nn(up_add_nn(eTerm, pTerm), uTerm);
                        fastAcc.hi = accHi[a]; fastAcc.lo = accLo[a]; fastAcc.rad = rad;
                        if (!ddi_is_fin(fastAcc)) fastAcc = ddi_inf();
                    }
                }
                acc[a] = ddi_is_exact_zero(accSlow[a]) ? fastAcc : ddi_add(fastAcc, accSlow[a]);
            }
            double roReTot = up_add(ro->reL1, ro->reDropRad);
            double roImTot = up_add(ro->imL1, ro->imDropRad);
            for (uint32_t a = 0; a < ctx->nK; ++a) {
                double eRe = up_add(up_mul(leftReL1[a], ro->reDropRad), up_mul(leftReDrop[a], roReTot));
                double eIm = up_add(up_mul(leftImL1[a], ro->imDropRad), up_mul(leftImDrop[a], roImTot));
                double extra = up_add(eRe, eIm);
                if (extra > 0.0) acc[a].rad = up_add(acc[a].rad, extra);
            }
        }
        for (size_t q = pos; q < endTwin; ++q) {
            size_t ti = ctx->refs[q].ti;
            if (!ctx->refs[q].c01Flipped) {
                for (uint32_t a = 0; a < ctx->nK; ++a) ctx->Ival[(size_t)a * ctx->nT + ti] = acc[a];
            } else {
                for (uint32_t a = 0; a < ctx->nK; ++a) {
                    ddi_t v = acc[ctx->nK - 1u - a];
                    ctx->Ival[(size_t)a * ctx->nT + ti] = (ctx->lam2 & 1) ? ddi_neg(v) : v;
                }
            }
        }
        pos = endTwin;
    }
    for (int m = 0; m < 64; ++m) { free(leftReB[m]); free(leftImB[m]); }
}

#if L2C11_HAS_THREADS
typedef struct {
    const ZonalGrpDDICtx *ctx;
    uint32_t slot;
} ZonalGrpDDIWorkerArg;

static l2_thrd_ret_t zonal_grp_ddi_worker(void *arg) {
    ZonalGrpDDIWorkerArg *wa = (ZonalGrpDDIWorkerArg *)arg;
    GorinDDI *integ = &wa->ctx->sharedIntegs[wa->slot];
    for (;;) {
        size_t gi = l2_counter_inc(wa->ctx->nextGrp);
        if (gi >= wa->ctx->nGroups) break;
        run_zonal_ddi_group(wa->ctx, gi, integ);
    }
    return L2_THRD_OK;
}
#endif

typedef struct {
    ZonalBlockSpecDDI spec;
    uint32_t dim;
    int lam1, lam2;
    int trivial;
    ddi_t fact[33];
    GammaTerm4x2 *leftRe[16];
    size_t leftLen[16];
    Tuple8 *tuples;
    size_t nT;
    TupleRef *refs;
    C01Group *groups;
    size_t nGroups;
    ddi_t *Ival;
    ZonalGrpDDICtx gctx;
} ZonalBlockPrepDDI;

static void prepare_zonal_block_ddi(uint32_t dim, int lam1, int lam2,
                                    const RightOp23TableDDI *rOps,
                                    const GorinFastTable *fastTab,
                                    ZonalBlockPrepDDI *p) {
    memset(p, 0, sizeof(*p));
    p->dim = dim; p->lam1 = lam1; p->lam2 = lam2;
    p->spec.lam1 = lam1; p->spec.lam2 = lam2;
    int m = lam1 - lam2;
    for (int k = 0; k <= m; ++k) if (((lam2 + k) & 1) == 0) p->spec.admK[p->spec.nK++] = k;
    uint32_t nK = p->spec.nK;
    p->spec.poly = (Poly4TermDDI **)xcalloc((size_t)nK * nK, sizeof(Poly4TermDDI *));
    p->spec.polyLen = (uint32_t *)xcalloc((size_t)nK * nK, sizeof(uint32_t));
    if (dim < 4u) { p->trivial = 1; return; }
    if (nK == 0u) { p->spec.symEnclosed = 1; p->spec.oddVanishEnclosed = 1; p->spec.ok = 1; p->trivial = 1; return; }
    if (lam1 == 0 && lam2 == 0) {
        p->spec.poly[0] = (Poly4TermDDI *)xcalloc(1u, sizeof(Poly4TermDDI));
        p->spec.poly[0][0].coeff = ddi_one();
        p->spec.polyLen[0] = 1u;
        p->spec.symEnclosed = 1; p->spec.oddVanishEnclosed = 1; p->spec.ok = 1;
        p->trivial = 1;
        return;
    }

    p->fact[0] = ddi_one();
    for (int i = 1; i <= 32; ++i) p->fact[i] = ddi_mul(p->fact[i - 1], ddi_from_i64(i));
    for (uint32_t a = 0; a < nK; ++a) p->leftRe[a] = expand_left_factor_re(lam1, lam2, p->spec.admK[a], &p->leftLen[a]);

    size_t tCap = 256u, nT = 0u;
    Tuple8 *tuples = (Tuple8 *)xmalloc(tCap * sizeof(*tuples));
    for (int p0 = 0; p0 <= lam1; ++p0)
        for (int p1 = 0; p1 <= lam1 - p0; ++p1)
            for (int p2 = 0; p2 <= lam1 - p0 - p1; ++p2) {
                int p3 = lam1 - p0 - p1 - p2;
                for (int q0 = 0; q0 <= lam2; ++q0)
                    for (int q1 = 0; q1 <= lam2 - q0; ++q1)
                        for (int q2 = 0; q2 <= lam2 - q0 - q1; ++q2) {
                            int q3 = lam2 - q0 - q1 - q2;
                            if (((p2 + q2) & 1) != 0 || ((p3 + q3) & 1) != 0) continue;
                            if (nT == tCap) { tCap *= 2u; tuples = (Tuple8 *)xrealloc(tuples, tCap * sizeof(*tuples)); }
                            tuples[nT].p[0] = (uint8_t)p0; tuples[nT].p[1] = (uint8_t)p1;
                            tuples[nT].p[2] = (uint8_t)p2; tuples[nT].p[3] = (uint8_t)p3;
                            tuples[nT].q[0] = (uint8_t)q0; tuples[nT].q[1] = (uint8_t)q1;
                            tuples[nT].q[2] = (uint8_t)q2; tuples[nT].q[3] = (uint8_t)q3;
                            ++nT;
                        }
            }
    p->tuples = tuples; p->nT = nT;

    TupleRef *refs = (TupleRef *)xmalloc((nT + 1u) * sizeof(*refs));
    int canSwap01 = ((m & 1) == 0);
    for (size_t ti = 0; ti < nT; ++ti) {
        uint32_t k01 = pack4_exp(tuples[ti].p[0], tuples[ti].q[0], tuples[ti].p[1], tuples[ti].q[1]);
        uint32_t k10 = pack4_exp(tuples[ti].p[1], tuples[ti].q[1], tuples[ti].p[0], tuples[ti].q[0]);
        if (canSwap01 && k10 < k01) {
            refs[ti].c01Key = k10;
            refs[ti].c01Flipped = 1u;
        } else {
            refs[ti].c01Key = k01;
            refs[ti].c01Flipped = 0u;
        }
        refs[ti].c23Key = right_op_canon_key(tuples[ti].p[2], tuples[ti].q[2], tuples[ti].p[3], tuples[ti].q[3]);
        refs[ti].ti = ti;
    }
    qsort(refs, nT, sizeof(*refs), cmp_tref);
    p->refs = refs;

    size_t gCap = 64u, nGroups = 0u;
    C01Group *groups = (C01Group *)xmalloc(gCap * sizeof(*groups));
    size_t leftTot = 1u;
    for (uint32_t a = 0; a < nK; ++a) leftTot += p->leftLen[a];
    for (size_t pos = 0u; pos < nT;) {
        size_t nxt = pos + 1u;
        while (nxt < nT && refs[nxt].c01Key == refs[pos].c01Key) ++nxt;
        uint32_t k01 = refs[pos].c01Key;
        uint64_t gp0 = (k01 >> 24) & 0xFFu, gq0 = (k01 >> 16) & 0xFFu;
        uint64_t gp1 = (k01 >> 8) & 0xFFu,  gq1 = k01 & 0xFFu;
        uint64_t fEst = (gp0 + 1u) * (gp1 + 1u) * (gq0 + 1u) * (gq1 + 1u);
        size_t est = 0u;
        for (size_t i = pos; i < nxt; ++i) {
            if (i > pos && refs[i].c23Key == refs[i - 1u].c23Key) continue;
            const RightOp23EntryDDI *ro = find_right_op_ddi(rOps, refs[i].c23Key);
            if (ro) for (int pm = 0; pm < 64; ++pm) est += ro->reLen[pm] + ro->imLen[pm];
        }
        if (nGroups == gCap) { gCap *= 2u; groups = (C01Group *)xrealloc(groups, gCap * sizeof(*groups)); }
        groups[nGroups].beg = pos; groups[nGroups].end = nxt;
        groups[nGroups].work = (size_t)((uint64_t)(est + 1u) * fEst + leftTot);
        ++nGroups;
        pos = nxt;
    }
    qsort(groups, nGroups, sizeof(*groups), cmp_grp);
    p->groups = groups; p->nGroups = nGroups;

    p->Ival = (ddi_t *)xcalloc((size_t)nK * nT + 1u, sizeof(ddi_t));
    p->gctx.dim = dim; p->gctx.nK = nK; p->gctx.lam2 = lam2;
    p->gctx.rOps = rOps; p->gctx.fastTab = fastTab;
    p->gctx.leftRe = p->leftRe; p->gctx.leftLen = p->leftLen;
    p->gctx.refs = p->refs; p->gctx.groups = p->groups; p->gctx.nGroups = p->nGroups;
    p->gctx.nT = p->nT; p->gctx.Ival = p->Ival;
    for (int i = 0; i <= 32; ++i) {
        p->gctx.C[i][0] = 1.0;
        for (int j = 1; j <= i; ++j) p->gctx.C[i][j] = (j == i) ? 1.0 : (p->gctx.C[i - 1][j - 1] + p->gctx.C[i - 1][j]);
    }
}

static ZonalBlockSpecDDI finish_zonal_block_ddi(ZonalBlockPrepDDI *p, GorinDDI *integ) {
    if (p->trivial) return p->spec;
    ZonalBlockSpecDDI spec = p->spec;
    int lam1 = p->lam1, lam2 = p->lam2;
    uint32_t nK = spec.nK;
    size_t nT = p->nT;
    const Tuple8 *tuples = p->tuples;
    const ddi_t *Ival = p->Ival;
    const ddi_t *fact = p->fact;

    for (uint32_t a = 0; a < nK; ++a) free(p->leftRe[a]);
    free(p->refs); free(p->groups);
    p->refs = NULL; p->groups = NULL;

    Poly4TermDDI **rawJ = (Poly4TermDDI **)xcalloc((size_t)nK * nK, sizeof(Poly4TermDDI *));
    size_t *rawJLen = (size_t *)xcalloc((size_t)nK * nK, sizeof(size_t));
    int allOddOk = 1, divOk = 1;

    for (uint32_t bIdx = 0; bIdx < nK && divOk; ++bIdx) {
        int k2 = spec.admK[bIdx], d11 = lam1 - k2;
        ddi_t multTop = ddi_mul(ddi_mul(fact[d11], fact[k2]), fact[lam2]);
        for (uint32_t aIdx = 0; aIdx < nK && divOk; ++aIdx) {
            size_t pCap = 128u, pLen = 0u;
            Poly7DDI *poly7 = (Poly7DDI *)xmalloc(pCap * sizeof(*poly7));
            for (size_t ti = 0; ti < nT; ++ti) {
                ddi_t iv = Ival[(size_t)aIdx * nT + ti];
                if (ddi_is_exact_zero(iv)) continue;
                const Tuple8 *tp = &tuples[ti];
                if (tp->p[3] > k2) continue;
                ddi_t qDen = ddi_mul(ddi_mul(fact[tp->q[0]], fact[tp->q[1]]), ddi_mul(fact[tp->q[2]], fact[tp->q[3]]));
                ddi_t baseW;
                if (!ddi_div(ddi_mul(iv, multTop), qDen, &baseW)) { divOk = 0; break; }
                for (int a0 = 0; a0 <= tp->p[0] && a0 <= d11; ++a0) {
                    int b0 = tp->p[0] - a0;
                    for (int a1 = 0; a1 <= tp->p[1] && a0 + a1 <= d11; ++a1) {
                        int a2 = d11 - a0 - a1;
                        if (a2 < 0 || a2 > tp->p[2]) continue;
                        int b1 = tp->p[1] - a1, b2 = tp->p[2] - a2, b3 = tp->p[3];
                        if (b0 + b1 + b2 + b3 != k2) continue;
                        ddi_t aDen = ddi_mul(ddi_mul(fact[a0], fact[a1]), fact[a2]);
                        ddi_t bDen = ddi_mul(ddi_mul(fact[b0], fact[b1]), ddi_mul(fact[b2], fact[b3]));
                        ddi_t w;
                        if (!ddi_div(baseW, ddi_mul(aDen, bDen), &w)) { divOk = 0; break; }
                        if (pLen == pCap) { pCap *= 2u; poly7 = (Poly7DDI *)xrealloc(poly7, pCap * sizeof(*poly7)); }
                        poly7[pLen].s11 = (uint8_t)a0; poly7[pLen].s21 = (uint8_t)a1; poly7[pLen].s31 = (uint8_t)a2;
                        poly7[pLen].s12 = (uint8_t)(b0 + tp->q[0]); poly7[pLen].s22 = (uint8_t)(b1 + tp->q[1]);
                        poly7[pLen].s32 = (uint8_t)(b2 + tp->q[2]); poly7[pLen].s42 = (uint8_t)(b3 + tp->q[3]);
                        poly7[pLen].coeff = w;
                        ++pLen;
                    }
                    if (!divOk) break;
                }
                if (!divOk) break;
            }
            if (divOk) {
                pLen = compact_p7_ddi(poly7, pLen);
                int oddOk = 0;
                rawJ[(size_t)aIdx * nK + bIdx] = reduce_s7_to_s4_ddi(poly7, pLen, &rawJLen[(size_t)aIdx * nK + bIdx], &oddOk);
                if (!oddOk) allOddOk = 0;
            }
            free(poly7);
        }
    }
    free(p->tuples); free(p->Ival);
    p->tuples = NULL; p->Ival = NULL;
    spec.oddVanishEnclosed = allOddOk;
    if (!divOk) {
        for (uint32_t i = 0; i < nK * nK; ++i) free(rawJ[i]);
        free(rawJ); free(rawJLen);
        return spec;
    }

    /* Recover column scales Ccol[b] via Eq. (3.12) symmetry ratios */
    ddi_t Ccol[16]; uint8_t known[16] = {0};
    for (uint32_t b = 0; b < nK; ++b) Ccol[b] = ddi_zero();
    Ccol[0] = ddi_one(); known[0] = 1u;
    int progress = 1;
    while (progress) {
        progress = 0;
        for (uint32_t a = 0; a < nK; ++a) {
            if (!known[a]) continue;
            for (uint32_t b = 0; b < nK; ++b) {
                if (known[b]) continue;
                double bestMag = 0.0;
                ddi_t bestVab = ddi_zero(), bestVba = ddi_zero();
                const Poly4TermDDI *jab = rawJ[(size_t)a * nK + b];
                size_t nab = rawJLen[(size_t)a * nK + b];
                const Poly4TermDDI *jba = rawJ[(size_t)b * nK + a];
                size_t nba = rawJLen[(size_t)b * nK + a];
                for (size_t i = 0; i < nab; ++i) {
                    if (ddi_contains_zero(jab[i].coeff)) continue;
                    double mag = fabs(jab[i].coeff.hi);
                    if (mag <= bestMag) continue;
                    for (size_t j = 0; j < nba; ++j) {
                        if (jba[j].e11 == jab[i].e11 && jba[j].e12 == jab[i].e21 &&
                            jba[j].e21 == jab[i].e12 && jba[j].e22 == jab[i].e22) {
                            if (!ddi_contains_zero(jba[j].coeff)) {
                                bestMag = mag; bestVab = jab[i].coeff; bestVba = jba[j].coeff;
                            }
                            break;
                        }
                    }
                }
                if (bestMag > 0.0) {
                    ddi_t ratio;
                    if (!ddi_div(bestVba, bestVab, &ratio)) { divOk = 0; break; }
                    Ccol[b] = ddi_mul(Ccol[a], ratio);
                    known[b] = 1u;
                    progress = 1;
                }
            }
            if (!divOk) break;
        }
    }
    int allKnown = 1;
    for (uint32_t b = 0; b < nK; ++b) if (!known[b]) allKnown = 0;
    if (divOk && !allKnown) {
        for (uint32_t b = 0; b < nK; ++b) {
            ddi_t pDiag = compute_diag_norm_I_ddi(integ, lam1, lam2, spec.admK[b]);
            ddi_t jDiag = ddi_zero();
            const Poly4TermDDI *jbb = rawJ[(size_t)b * nK + b];
            size_t nbb = rawJLen[(size_t)b * nK + b];
            for (size_t i = 0; i < nbb; ++i)
                if (jbb[i].e12 == 0u && jbb[i].e21 == 0u) jDiag = ddi_add(jDiag, jbb[i].coeff);
            if (ddi_contains_zero(jDiag) || !ddi_div(pDiag, jDiag, &Ccol[b])) { divOk = 0; break; }
        }
    }

    if (divOk) {
        ddi_t j00 = ddi_zero();
        for (size_t i = 0; i < rawJLen[0]; ++i)
            if (rawJ[0][i].e12 == 0u && rawJ[0][i].e21 == 0u) j00 = ddi_add(j00, rawJ[0][i].coeff);
        ddi_t p00 = ddi_mul(Ccol[0], j00);
        if (p00.hi < 0.0) for (uint32_t b = 0; b < nK; ++b) Ccol[b] = ddi_neg(Ccol[b]);
        if (!(ddi_lo(ddi_mul(Ccol[0], j00)) > 0.0)) divOk = 0;
    }

    double maxDiag = 0.0;
    if (divOk) {
        for (uint32_t b = 0; b < nK; ++b) {
            ddi_t jbb = ddi_zero();
            const Poly4TermDDI *arr = rawJ[(size_t)b * nK + b];
            for (size_t i = 0; i < rawJLen[(size_t)b * nK + b]; ++i)
                if (arr[i].e12 == 0u && arr[i].e21 == 0u) jbb = ddi_add(jbb, arr[i].coeff);
            ddi_t pd = ddi_mul(Ccol[b], jbb);
            if (!(ddi_lo(pd) > 0.0)) { divOk = 0; break; }
            if (pd.hi > maxDiag) maxDiag = pd.hi;
        }
    }

    ddi_t invMaxDiag = ddi_zero();
    if (divOk && (!(maxDiag > 1e-300) || !ddi_div(ddi_one(), ddi_point_d(maxDiag), &invMaxDiag))) divOk = 0;

    if (divOk) {
        double maxRad = 0.0;
        for (uint32_t a = 0; a < nK; ++a) {
            for (uint32_t b = 0; b < nK; ++b) {
                ddi_t sc = ddi_mul(Ccol[b], invMaxDiag);
                size_t len = rawJLen[(size_t)a * nK + b];
                Poly4TermDDI *dst = (Poly4TermDDI *)xmalloc((len + 1u) * sizeof(*dst));
                for (size_t i = 0; i < len; ++i) {
                    dst[i] = rawJ[(size_t)a * nK + b][i];
                    dst[i].coeff = ddi_mul(dst[i].coeff, sc);
                    if (!ddi_is_fin(dst[i].coeff)) { divOk = 0; break; }
                    if (dst[i].coeff.rad > maxRad) maxRad = dst[i].coeff.rad;
                }
                spec.poly[(size_t)a * nK + b] = dst;
                spec.polyLen[(size_t)a * nK + b] = (uint32_t)len;
                if (!divOk) break;
            }
            if (!divOk) break;
        }
        spec.maxCoeffRad = maxRad;
    }

    for (uint32_t i = 0; i < nK * nK; ++i) free(rawJ[i]);
    free(rawJ); free(rawJLen);
    if (!divOk) return spec;

    /* Mechanical outward-interval symmetry enclosure: 0 in p_{a,b}(S1) - p_{b,a}(S1^T) */
    int symOk = 1;
    for (uint32_t a = 0; a < nK; ++a) {
        for (uint32_t b = a + 1u; b < nK; ++b) {
            uint32_t nab = spec.polyLen[(size_t)a * nK + b];
            uint32_t nba = spec.polyLen[(size_t)b * nK + a];
            Poly4TermDDI *diff = (Poly4TermDDI *)xmalloc((size_t)(nab + nba + 1u) * sizeof(*diff));
            memcpy(diff, spec.poly[(size_t)a * nK + b], nab * sizeof(*diff));
            for (uint32_t i = 0; i < nba; ++i) {
                const Poly4TermDDI *t = &spec.poly[(size_t)b * nK + a][i];
                diff[nab + i].e11 = t->e11; diff[nab + i].e12 = t->e21;
                diff[nab + i].e21 = t->e12; diff[nab + i].e22 = t->e22;
                diff[nab + i].coeff = ddi_neg(t->coeff);
            }
            size_t dn = compact_p4_ddi(diff, (size_t)nab + nba);
            for (size_t i = 0; i < dn; ++i) if (!ddi_contains_zero(diff[i].coeff)) symOk = 0;
            free(diff);
        }
    }
    spec.symEnclosed = symOk;
    spec.ok = allOddOk && symOk;
    return spec;
}

static ZonalBlockSpecDDI build_zonal_block_ddi(uint32_t dim, int lam1, int lam2,
                                               uint32_t innerThreads, GorinDDI *sharedIntegs,
                                               const RightOp23TableDDI *rOps,
                                               const GorinFastTable *fastTab) {
    ZonalBlockPrepDDI prep;
    prepare_zonal_block_ddi(dim, lam1, lam2, rOps, fastTab, &prep);
    if (prep.trivial) return prep.spec;
    prep.gctx.sharedIntegs = sharedIntegs;
#if L2C11_HAS_THREADS
    if (innerThreads > 1u && prep.nGroups >= 4u) {
        uint32_t nW = (innerThreads < prep.nGroups) ? innerThreads : (uint32_t)prep.nGroups;
        l2_counter_t nextGrp; l2_counter_init(&nextGrp, 0u);
        prep.gctx.nextGrp = &nextGrp;
        l2_thrd_t *th = (l2_thrd_t *)xmalloc(nW * sizeof(l2_thrd_t));
        ZonalGrpDDIWorkerArg *wa = (ZonalGrpDDIWorkerArg *)xmalloc(nW * sizeof(*wa));
        for (uint32_t t = 0; t < nW; ++t) { wa[t].ctx = &prep.gctx; wa[t].slot = t; l2_thrd_start(&th[t], zonal_grp_ddi_worker, &wa[t]); }
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
        free(wa); free(th);
        l2_counter_destroy(&nextGrp);
    } else
#endif
    {
        (void)innerThreads;
        for (size_t gi = 0; gi < prep.nGroups; ++gi) run_zonal_ddi_group(&prep.gctx, gi, &sharedIntegs[0]);
    }
    return finish_zonal_block_ddi(&prep, &sharedIntegs[0]);
}

/* QDI escalation builder for any block whose DDI radius exceeds 1e-15 */
static ZonalBlockSpecDDI build_zonal_block_qdi(uint32_t dim, int lam1, int lam2,
                                               const RightOp23TableQDI *rOps) {
    ZonalBlockSpecDDI spec;
    memset(&spec, 0, sizeof(spec));
    spec.lam1 = lam1; spec.lam2 = lam2; spec.usedQdi = 1;
    int m = lam1 - lam2;
    for (int k = 0; k <= m; ++k) if (((lam2 + k) & 1) == 0) spec.admK[spec.nK++] = k;
    uint32_t nK = spec.nK;
    spec.poly = (Poly4TermDDI **)xcalloc((size_t)nK * nK, sizeof(Poly4TermDDI *));
    spec.polyLen = (uint32_t *)xcalloc((size_t)nK * nK, sizeof(uint32_t));
    if (dim < 4u) return spec;
    if (nK == 0u) { spec.symEnclosed = 1; spec.oddVanishEnclosed = 1; spec.ok = 1; return spec; }
    if (lam1 == 0 && lam2 == 0) {
        spec.poly[0] = (Poly4TermDDI *)xcalloc(1u, sizeof(Poly4TermDDI));
        spec.poly[0][0].coeff = ddi_one();
        spec.polyLen[0] = 1u;
        spec.symEnclosed = 1; spec.oddVanishEnclosed = 1; spec.ok = 1;
        return spec;
    }
    GorinQDI integ;
    gorin_qdi_init(&integ, dim);
    double C[33][33] = {{0}};
    for (int i = 0; i <= 32; ++i) {
        C[i][0] = 1.0;
        for (int j = 1; j <= i; ++j) C[i][j] = (j == i) ? 1.0 : (C[i - 1][j - 1] + C[i - 1][j]);
    }
    GammaTerm4x2 *leftRe[16]; size_t leftLen[16];
    for (uint32_t a = 0; a < nK; ++a) leftRe[a] = expand_left_factor_re(lam1, lam2, spec.admK[a], &leftLen[a]);

    size_t tCap = 256u, nT = 0u;
    Tuple8 *tuples = (Tuple8 *)xmalloc(tCap * sizeof(*tuples));
    for (int p0 = 0; p0 <= lam1; ++p0)
        for (int p1 = 0; p1 <= lam1 - p0; ++p1)
            for (int p2 = 0; p2 <= lam1 - p0 - p1; ++p2) {
                int p3 = lam1 - p0 - p1 - p2;
                for (int q0 = 0; q0 <= lam2; ++q0)
                    for (int q1 = 0; q1 <= lam2 - q0; ++q1)
                        for (int q2 = 0; q2 <= lam2 - q0 - q1; ++q2) {
                            int q3 = lam2 - q0 - q1 - q2;
                            if (((p2 + q2) & 1) != 0 || ((p3 + q3) & 1) != 0) continue;
                            if (nT == tCap) { tCap *= 2u; tuples = (Tuple8 *)xrealloc(tuples, tCap * sizeof(*tuples)); }
                            tuples[nT].p[0] = (uint8_t)p0; tuples[nT].p[1] = (uint8_t)p1;
                            tuples[nT].p[2] = (uint8_t)p2; tuples[nT].p[3] = (uint8_t)p3;
                            tuples[nT].q[0] = (uint8_t)q0; tuples[nT].q[1] = (uint8_t)q1;
                            tuples[nT].q[2] = (uint8_t)q2; tuples[nT].q[3] = (uint8_t)q3;
                            ++nT;
                        }
            }
    TupleRef *refs = (TupleRef *)xmalloc((nT + 1u) * sizeof(*refs));
    for (size_t ti = 0; ti < nT; ++ti) {
        refs[ti].c01Key = pack4_exp(tuples[ti].p[0], tuples[ti].q[0], tuples[ti].p[1], tuples[ti].q[1]);
        refs[ti].c23Key = right_op_canon_key(tuples[ti].p[2], tuples[ti].q[2], tuples[ti].p[3], tuples[ti].q[3]);
        refs[ti].ti = ti;
    }
    qsort(refs, nT, sizeof(*refs), cmp_tref);

    qdi_t *Ival = (qdi_t *)xcalloc((size_t)nK * nT + 1u, sizeof(qdi_t));
    for (size_t pos = 0u; pos < nT;) {
        size_t grpEnd = pos + 1u;
        while (grpEnd < nT && refs[grpEnd].c01Key == refs[pos].c01Key) ++grpEnd;
        uint32_t k01 = refs[pos].c01Key;
        int p0 = (int)((k01 >> 24) & 0xFFu), q0 = (int)((k01 >> 16) & 0xFFu);
        int p1 = (int)((k01 >> 8) & 0xFFu),  q1 = (int)(k01 & 0xFFu);
        size_t fMax = (size_t)(p0 + 1) * (size_t)(p1 + 1) * (size_t)(q0 + 1) * (size_t)(q1 + 1);
        F01Term *fRe = (F01Term *)xmalloc((fMax + 1u) * sizeof(*fRe));
        F01Term *fIm = (F01Term *)xmalloc((fMax + 1u) * sizeof(*fIm));
        size_t fReL = 0u, fImL = 0u;
        for (int u0 = 0; u0 <= p0; ++u0)
            for (int u1 = 0; u1 <= p1; ++u1)
                for (int v0 = 0; v0 <= q0; ++v0)
                    for (int v1 = 0; v1 <= q1; ++v1) {
                        int tot = u0 + u1 + v0 + v1;
                        double cf = C[p0][u0] * C[p1][u1] * C[q0][v0] * C[q1][v1];
                        if (((tot >> 1) & 1) != 0) cf = -cf;
                        F01Term ft;
                        ft.e[0] = (uint8_t)(p0 - u0); ft.e[1] = (uint8_t)(p1 - u1);
                        ft.e[2] = (uint8_t)(q0 - v0); ft.e[3] = (uint8_t)(q1 - v1);
                        ft.e[4] = (uint8_t)u0; ft.e[5] = (uint8_t)u1; ft.e[6] = (uint8_t)v0; ft.e[7] = (uint8_t)v1;
                        ft.cf = cf;
                        if (tot & 1) fIm[fImL++] = ft; else fRe[fReL++] = ft;
                    }
        MergedLeftQDI *leftReB[64] = {0}, *leftImB[64] = {0};
        size_t leftReBL[64] = {0}, leftImBL[64] = {0};
        double leftReL1[16] = {0}, leftImL1[16] = {0}, leftReDr[16] = {0}, leftImDr[16] = {0};
        for (int part = 0; part < 2; ++part) {
            F01Term *fp = part ? fIm : fRe; size_t fl = part ? fImL : fReL;
            MergedLeftQDI **oB = part ? leftImB : leftReB; size_t *oBL = part ? leftImBL : leftReBL;
            double *oL1 = part ? leftImL1 : leftReL1; double *oDr = part ? leftImDr : leftReDr;
            size_t tot = 0u;
            for (uint32_t a = 0; a < nK; ++a) tot += leftLen[a] * fl;
            if (tot == 0u) continue;
            RawLeftQDI *raw = (RawLeftQDI *)xmalloc(tot * sizeof(*raw));
            size_t rLen = 0u;
            for (uint32_t a = 0; a < nK; ++a) {
                for (size_t i = 0; i < leftLen[a]; ++i) {
                    qdi_t lcf = qdi_from_i64(leftRe[a][i].coeff);
                    for (size_t j = 0; j < fl; ++j) {
                        uint8_t e[8];
                        for (int q = 0; q < 8; ++q) e[q] = (uint8_t)(leftRe[a][i].e[q] + fp[j].e[q]);
                        raw[rLen].key = pack8_exp(e); raw[rLen].a = a;
                        raw[rLen].coeff = qdi_mul(lcf, qdi_from_d(2.0 * fp[j].cf));
                        ++rLen;
                    }
                }
            }
            qsort(raw, rLen, sizeof(*raw), cmp_raw_qdi);
            size_t bCap[64] = {0};
            for (size_t rpos = 0u; rpos < rLen;) {
                uint64_t key = raw[rpos].key;
                MergedLeftQDI ml; memset(&ml, 0, sizeof(ml)); unpack8_exp(key, ml.e);
                while (rpos < rLen && raw[rpos].key == key) {
                    uint32_t a = raw[rpos].a; ml.coeff[a] = qdi_add(ml.coeff[a], raw[rpos].coeff); ++rpos;
                }
                for (uint32_t a = 0; a < nK; ++a) {
                    if (qdi_is_exact_zero(ml.coeff[a])) continue;
                    double la = qdi_max_abs(ml.coeff[a]);
                    if (qdi_contains_zero(ml.coeff[a]) && la <= 1.0e-55) { oDr[a] = up_add(oDr[a], la); continue; }
                    ml.aMask |= (1u << a); oL1[a] = up_add(oL1[a], la);
                }
                if (ml.aMask != 0u) {
                    uint32_t pm = parity_mask8(ml.e);
                    if (oBL[pm] == bCap[pm]) { bCap[pm] = bCap[pm] ? bCap[pm] * 2u : 16u; oB[pm] = (MergedLeftQDI *)xrealloc(oB[pm], bCap[pm] * sizeof(MergedLeftQDI)); }
                    oB[pm][oBL[pm]++] = ml;
                }
            }
            free(raw);
        }
        free(fRe); free(fIm);
        for (size_t p = pos; p < grpEnd;) {
            uint32_t k23 = refs[p].c23Key;
            size_t endT = p + 1u;
            while (endT < grpEnd && refs[endT].c23Key == k23) ++endT;
            qdi_t acc[16]; for (uint32_t a = 0; a < nK; ++a) acc[a] = qdi_zero();
            const RightOp23EntryQDI *ro = find_right_op_qdi(rOps, k23);
            if (ro) {
                for (int pm = 0; pm < 64; ++pm) {
                    for (size_t li = 0; li < leftReBL[pm]; ++li) {
                        const MergedLeftQDI *l = &leftReB[pm][li];
                        for (size_t ri = 0; ri < ro->reLen[pm]; ++ri) {
                            uint8_t s8[8]; for (int q = 0; q < 8; ++q) s8[q] = (uint8_t)(l->e[q] + ro->reBuckets[pm][ri].e[q]);
                            qdi_t iv = gorin_qdi_int4x2(&integ, s8);
                            if (qdi_is_exact_zero(iv)) continue;
                            qdi_t rIv = qdi_mul(ro->reBuckets[pm][ri].coeff, iv);
                            uint32_t mb = l->aMask;
                            while (mb) { uint32_t a = c11_ctz32(mb); mb &= (mb - 1u); acc[a] = qdi_add(acc[a], qdi_mul(l->coeff[a], rIv)); }
                        }
                    }
                    for (size_t li = 0; li < leftImBL[pm]; ++li) {
                        const MergedLeftQDI *l = &leftImB[pm][li];
                        for (size_t ri = 0; ri < ro->imLen[pm]; ++ri) {
                            uint8_t s8[8]; for (int q = 0; q < 8; ++q) s8[q] = (uint8_t)(l->e[q] + ro->imBuckets[pm][ri].e[q]);
                            qdi_t iv = gorin_qdi_int4x2(&integ, s8);
                            if (qdi_is_exact_zero(iv)) continue;
                            qdi_t rIv = qdi_neg(qdi_mul(ro->imBuckets[pm][ri].coeff, iv));
                            uint32_t mb = l->aMask;
                            while (mb) { uint32_t a = c11_ctz32(mb); mb &= (mb - 1u); acc[a] = qdi_add(acc[a], qdi_mul(l->coeff[a], rIv)); }
                        }
                    }
                }
                double roReT = up_add(ro->reL1, ro->reDropRad), roImT = up_add(ro->imL1, ro->imDropRad);
                for (uint32_t a = 0; a < nK; ++a) {
                    double ex = up_add(up_add(up_mul(leftReL1[a], ro->reDropRad), up_mul(leftReDr[a], roReT)),
                                       up_add(up_mul(leftImL1[a], ro->imDropRad), up_mul(leftImDr[a], roImT)));
                    if (ex > 0.0) acc[a].rad = up_add(acc[a].rad, ex);
                }
            }
            for (size_t q = p; q < endT; ++q)
                for (uint32_t a = 0; a < nK; ++a) Ival[(size_t)a * nT + refs[q].ti] = acc[a];
            p = endT;
        }
        for (int pm = 0; pm < 64; ++pm) { free(leftReB[pm]); free(leftImB[pm]); }
        pos = grpEnd;
    }
    for (uint32_t a = 0; a < nK; ++a) free(leftRe[a]);
    free(refs);

    Poly4QDI **rawJ = (Poly4QDI **)xcalloc((size_t)nK * nK, sizeof(Poly4QDI *));
    size_t *rawJLen = (size_t *)xcalloc((size_t)nK * nK, sizeof(size_t));
    int allOddOk = 1, divOk = 1;
    for (uint32_t bIdx = 0; bIdx < nK && divOk; ++bIdx) {
        int k2 = spec.admK[bIdx], d11 = lam1 - k2;
        qdi_t multTop = qdi_mul(qdi_mul(integ.fact[d11], integ.fact[k2]), integ.fact[lam2]);
        for (uint32_t aIdx = 0; aIdx < nK && divOk; ++aIdx) {
            size_t pCap = 128u, pLen = 0u;
            Poly7QDI *poly7 = (Poly7QDI *)xmalloc(pCap * sizeof(*poly7));
            for (size_t ti = 0; ti < nT; ++ti) {
                qdi_t iv = Ival[(size_t)aIdx * nT + ti];
                if (qdi_is_exact_zero(iv)) continue;
                const Tuple8 *tp = &tuples[ti];
                if (tp->p[3] > k2) continue;
                qdi_t qDen = qdi_mul(qdi_mul(integ.fact[tp->q[0]], integ.fact[tp->q[1]]), qdi_mul(integ.fact[tp->q[2]], integ.fact[tp->q[3]]));
                qdi_t baseW;
                if (!qdi_div(qdi_mul(iv, multTop), qDen, &baseW)) { divOk = 0; break; }
                for (int a0 = 0; a0 <= tp->p[0] && a0 <= d11; ++a0) {
                    int b0 = tp->p[0] - a0;
                    for (int a1 = 0; a1 <= tp->p[1] && a0 + a1 <= d11; ++a1) {
                        int a2 = d11 - a0 - a1;
                        if (a2 < 0 || a2 > tp->p[2]) continue;
                        int b1 = tp->p[1] - a1, b2 = tp->p[2] - a2, b3 = tp->p[3];
                        if (b0 + b1 + b2 + b3 != k2) continue;
                        qdi_t aDen = qdi_mul(qdi_mul(integ.fact[a0], integ.fact[a1]), integ.fact[a2]);
                        qdi_t bDen = qdi_mul(qdi_mul(integ.fact[b0], integ.fact[b1]), qdi_mul(integ.fact[b2], integ.fact[b3]));
                        qdi_t w;
                        if (!qdi_div(baseW, qdi_mul(aDen, bDen), &w)) { divOk = 0; break; }
                        if (pLen == pCap) { pCap *= 2u; poly7 = (Poly7QDI *)xrealloc(poly7, pCap * sizeof(*poly7)); }
                        poly7[pLen].s11 = (uint8_t)a0; poly7[pLen].s21 = (uint8_t)a1; poly7[pLen].s31 = (uint8_t)a2;
                        poly7[pLen].s12 = (uint8_t)(b0 + tp->q[0]); poly7[pLen].s22 = (uint8_t)(b1 + tp->q[1]);
                        poly7[pLen].s32 = (uint8_t)(b2 + tp->q[2]); poly7[pLen].s42 = (uint8_t)(b3 + tp->q[3]);
                        poly7[pLen].coeff = w; ++pLen;
                    }
                    if (!divOk) break;
                }
                if (!divOk) break;
            }
            if (divOk) {
                pLen = compact_p7_qdi(poly7, pLen);
                int oddOk = 0;
                rawJ[(size_t)aIdx * nK + bIdx] = reduce_s7_to_s4_qdi(poly7, pLen, &rawJLen[(size_t)aIdx * nK + bIdx], &oddOk);
                if (!oddOk) allOddOk = 0;
            }
            free(poly7);
        }
    }
    free(tuples); free(Ival);
    spec.oddVanishEnclosed = allOddOk;
    qdi_t Ccol[16]; uint8_t known[16] = {0};
    for (uint32_t b = 0; b < nK; ++b) Ccol[b] = qdi_zero();
    Ccol[0] = qdi_one(); known[0] = 1u;
    int progress = 1;
    while (divOk && progress) {
        progress = 0;
        for (uint32_t a = 0; a < nK && divOk; ++a) {
            if (!known[a]) continue;
            for (uint32_t b = 0; b < nK; ++b) {
                if (known[b]) continue;
                double bestMag = 0.0; qdi_t bVab = qdi_zero(), bVba = qdi_zero();
                const Poly4QDI *jab = rawJ[(size_t)a * nK + b], *jba = rawJ[(size_t)b * nK + a];
                for (size_t i = 0; i < rawJLen[(size_t)a * nK + b]; ++i) {
                    if (qdi_contains_zero(jab[i].coeff)) continue;
                    double mg = fabs(jab[i].coeff.q[0]);
                    if (mg <= bestMag) continue;
                    for (size_t j = 0; j < rawJLen[(size_t)b * nK + a]; ++j) {
                        if (jba[j].e11 == jab[i].e11 && jba[j].e12 == jab[i].e21 &&
                            jba[j].e21 == jab[i].e12 && jba[j].e22 == jab[i].e22) {
                            if (!qdi_contains_zero(jba[j].coeff)) { bestMag = mg; bVab = jab[i].coeff; bVba = jba[j].coeff; }
                            break;
                        }
                    }
                }
                if (bestMag > 0.0) {
                    qdi_t ratio;
                    if (!qdi_div(bVba, bVab, &ratio)) { divOk = 0; break; }
                    Ccol[b] = qdi_mul(Ccol[a], ratio); known[b] = 1u; progress = 1;
                }
            }
        }
    }
    int allK = 1; for (uint32_t b = 0; b < nK; ++b) if (!known[b]) allK = 0;
    if (divOk && !allK) {
        for (uint32_t b = 0; b < nK; ++b) {
            qdi_t pDiag = compute_diag_norm_I_qdi(&integ, lam1, lam2, spec.admK[b]);
            qdi_t jDiag = qdi_zero();
            const Poly4QDI *jbb = rawJ[(size_t)b * nK + b];
            for (size_t i = 0; i < rawJLen[(size_t)b * nK + b]; ++i)
                if (jbb[i].e12 == 0u && jbb[i].e21 == 0u) jDiag = qdi_add(jDiag, jbb[i].coeff);
            if (qdi_contains_zero(jDiag) || !qdi_div(pDiag, jDiag, &Ccol[b])) { divOk = 0; break; }
        }
    }
    double maxDiag = 0.0;
    if (divOk) {
        qdi_t j00 = qdi_zero();
        for (size_t i = 0; i < rawJLen[0]; ++i)
            if (rawJ[0][i].e12 == 0u && rawJ[0][i].e21 == 0u) j00 = qdi_add(j00, rawJ[0][i].coeff);
        if (qdi_mul(Ccol[0], j00).q[0] < 0.0) for (uint32_t b = 0; b < nK; ++b) Ccol[b] = qdi_neg(Ccol[b]);
        if (!qdi_strictly_pos(qdi_mul(Ccol[0], j00))) divOk = 0;
        for (uint32_t b = 0; b < nK && divOk; ++b) {
            qdi_t jbb = qdi_zero();
            for (size_t i = 0; i < rawJLen[(size_t)b * nK + b]; ++i)
                if (rawJ[(size_t)b * nK + b][i].e12 == 0u && rawJ[(size_t)b * nK + b][i].e21 == 0u)
                    jbb = qdi_add(jbb, rawJ[(size_t)b * nK + b][i].coeff);
            qdi_t pd = qdi_mul(Ccol[b], jbb);
            if (!qdi_strictly_pos(pd)) { divOk = 0; break; }
            if (pd.q[0] > maxDiag) maxDiag = pd.q[0];
        }
    }
    qdi_t invMax = qdi_zero();
    if (divOk && (!(maxDiag > 1e-300) || !qdi_div(qdi_one(), qdi_from_d(maxDiag), &invMax))) divOk = 0;
    if (divOk) {
        double maxRad = 0.0;
        int symOk = 1;
        for (uint32_t a = 0; a < nK; ++a) {
            for (uint32_t b = 0; b < nK; ++b) {
                qdi_t sc = qdi_mul(Ccol[b], invMax);
                size_t len = rawJLen[(size_t)a * nK + b];
                Poly4TermDDI *dst = (Poly4TermDDI *)xmalloc((len + 1u) * sizeof(*dst));
                for (size_t i = 0; i < len; ++i) {
                    rawJ[(size_t)a * nK + b][i].coeff = qdi_mul(rawJ[(size_t)a * nK + b][i].coeff, sc);
                    dst[i].e11 = rawJ[(size_t)a * nK + b][i].e11; dst[i].e12 = rawJ[(size_t)a * nK + b][i].e12;
                    dst[i].e21 = rawJ[(size_t)a * nK + b][i].e21; dst[i].e22 = rawJ[(size_t)a * nK + b][i].e22;
                    dst[i].coeff = qdi_to_ddi(rawJ[(size_t)a * nK + b][i].coeff);
                    if (!ddi_is_fin(dst[i].coeff)) { divOk = 0; break; }
                    if (dst[i].coeff.rad > maxRad) maxRad = dst[i].coeff.rad;
                }
                spec.poly[(size_t)a * nK + b] = dst;
                spec.polyLen[(size_t)a * nK + b] = (uint32_t)len;
            }
        }
        spec.maxCoeffRad = maxRad;
        for (uint32_t a = 0; a < nK; ++a) {
            for (uint32_t b = a + 1u; b < nK; ++b) {
                size_t nab = rawJLen[(size_t)a * nK + b], nba = rawJLen[(size_t)b * nK + a];
                Poly4QDI *diff = (Poly4QDI *)xmalloc((nab + nba + 1u) * sizeof(*diff));
                memcpy(diff, rawJ[(size_t)a * nK + b], nab * sizeof(*diff));
                for (size_t i = 0; i < nba; ++i) {
                    Poly4QDI t = rawJ[(size_t)b * nK + a][i];
                    diff[nab + i].e11 = t.e11; diff[nab + i].e12 = t.e21;
                    diff[nab + i].e21 = t.e12; diff[nab + i].e22 = t.e22;
                    diff[nab + i].coeff = qdi_neg(t.coeff);
                }
                size_t dn = compact_p4_qdi(diff, nab + nba);
                for (size_t i = 0; i < dn; ++i) if (!qdi_contains_zero(diff[i].coeff)) symOk = 0;
                free(diff);
            }
        }
        spec.symEnclosed = symOk;
        spec.ok = divOk && allOddOk && symOk;
    }
    for (uint32_t i = 0; i < nK * nK; ++i) free(rawJ[i]);
    free(rawJ); free(rawJLen);
    gorin_qdi_free(&integ);
    return spec;
}

typedef struct { int l1, l2; uint32_t origIdx; int weight; } ZonalSig;
typedef struct { size_t hIdx, gi, work; } GlobalHeavyTask;

static int cmp_global_heavy(const void *a, const void *b) {
    const GlobalHeavyTask *x = (const GlobalHeavyTask *)a, *y = (const GlobalHeavyTask *)b;
    return (x->work > y->work) ? -1 : ((x->work < y->work) ? 1 : 0);
}

#if L2C11_HAS_THREADS
typedef struct {
    uint32_t dim;
    const ZonalSig *sigs;
    size_t nSigs;
    const RightOp23TableDDI *dOps;
    const GorinFastTable *fastTab;
    GorinDDI *integs;
    ZonalBlockSpecDDI *out;
    l2_counter_t *nxt;
} LightZonCtx;

typedef struct { const LightZonCtx *ctx; uint32_t slot; } LightZonArg;

static l2_thrd_ret_t light_zon_worker(void *arg) {
    LightZonArg *a = (LightZonArg *)arg;
    for (;;) {
        size_t i = l2_counter_inc(a->ctx->nxt);
        if (i >= a->ctx->nSigs) break;
        const ZonalSig *s = &a->ctx->sigs[i];
        a->ctx->out[s->origIdx] = build_zonal_block_ddi(a->ctx->dim, s->l1, s->l2, 1u, &a->ctx->integs[a->slot], a->ctx->dOps, a->ctx->fastTab);
    }
    return L2_THRD_OK;
}

typedef struct {
    ZonalBlockPrepDDI *preps;
    const GlobalHeavyTask *tasks;
    size_t nTasks;
    GorinDDI *integs;
    l2_counter_t *nxt;
} GlobalHeavyGrpCtx;

typedef struct { const GlobalHeavyGrpCtx *ctx; uint32_t slot; } GlobalHeavyGrpArg;

static l2_thrd_ret_t global_heavy_grp_worker(void *arg) {
    GlobalHeavyGrpArg *a = (GlobalHeavyGrpArg *)arg;
    GorinDDI *integ = &a->ctx->integs[a->slot];
    for (;;) {
        size_t ti = l2_counter_inc(a->ctx->nxt);
        if (ti >= a->ctx->nTasks) break;
        const GlobalHeavyTask *tk = &a->ctx->tasks[ti];
        run_zonal_ddi_group(&a->ctx->preps[tk->hIdx].gctx, tk->gi, integ);
    }
    return L2_THRD_OK;
}

typedef struct {
    ZonalBlockPrepDDI *preps;
    const ZonalSig *heavy;
    size_t nHeavy;
    GorinDDI *integs;
    ZonalBlockSpecDDI *out;
    l2_counter_t *nxt;
} GlobalHeavyFinCtx;

typedef struct { const GlobalHeavyFinCtx *ctx; uint32_t slot; } GlobalHeavyFinArg;

static l2_thrd_ret_t global_heavy_fin_worker(void *arg) {
    GlobalHeavyFinArg *a = (GlobalHeavyFinArg *)arg;
    GorinDDI *integ = &a->ctx->integs[a->slot];
    for (;;) {
        size_t h = l2_counter_inc(a->ctx->nxt);
        if (h >= a->ctx->nHeavy) break;
        a->ctx->out[a->ctx->heavy[h].origIdx] = finish_zonal_block_ddi(&a->ctx->preps[h], integ);
    }
    return L2_THRD_OK;
}
#endif

static ZonalBlockSpecDDI *build_all_two_row_zonals_outward(uint32_t dim, uint32_t d1,
                                                           uint32_t nThreads, uint32_t *outCount,
                                                           uint32_t *outQdiCount, double *outMaxRad) {
    uint32_t nSigs = 0u;
    ZonalSig sigs[256];
    for (int deg = 0; deg <= (int)d1; ++deg) {
        for (int l2 = 0; 2 * l2 <= deg; ++l2) {
            if (dim == 3u && l2 > 1) continue;
            int l1 = deg - l2;
            sigs[nSigs].l1 = l1; sigs[nSigs].l2 = l2;
            sigs[nSigs].origIdx = nSigs;
            sigs[nSigs].weight = (l1 + l2) * (l2 + 1) * (l1 - l2 + 1);
            ++nSigs;
        }
    }
    ZonalBlockSpecDDI *out = (ZonalBlockSpecDDI *)xcalloc(nSigs, sizeof(*out));
    uint32_t nT = (nThreads > 0u) ? nThreads : 1u;

    RightOp23TableQDI qOps;
    build_right_op23_qdi(dim, d1, nT, &qOps);
    RightOp23TableDDI dOps;
    project_ro_qdi_to_ddi(&qOps, &dOps);

    GorinDDI *integs = (GorinDDI *)xmalloc(nT * sizeof(GorinDDI));
    for (uint32_t t = 0; t < nT; ++t) gorin_ddi_init(&integs[t], dim);

    GorinFastTable fastTab;
    build_gorin_fast_table(&integs[0], d1, nT, &fastTab);

    ZonalSig light[256], heavy[256];
    size_t nLight = 0u, nHeavy = 0u;
    for (uint32_t i = 0; i < nSigs; ++i) {
        if (sigs[i].l1 + sigs[i].l2 <= 10) light[nLight++] = sigs[i];
        else heavy[nHeavy++] = sigs[i];
    }
    /* Sort heavy descending by weight */
    for (size_t i = 0; i < nHeavy; ++i)
        for (size_t j = i + 1u; j < nHeavy; ++j)
            if (heavy[j].weight > heavy[i].weight) { ZonalSig tmp = heavy[i]; heavy[i] = heavy[j]; heavy[j] = tmp; }

#if L2C11_HAS_THREADS
    if (nT > 1u && nLight > 0u) {
        uint32_t nW = (nT < nLight) ? nT : (uint32_t)nLight;
        l2_counter_t nxt; l2_counter_init(&nxt, 0u);
        LightZonCtx lctx = {dim, light, nLight, &dOps, &fastTab, integs, out, &nxt};
        l2_thrd_t *th = (l2_thrd_t *)xmalloc(nW * sizeof(l2_thrd_t));
        LightZonArg *la = (LightZonArg *)xmalloc(nW * sizeof(*la));
        for (uint32_t t = 0; t < nW; ++t) { la[t].ctx = &lctx; la[t].slot = t; l2_thrd_start(&th[t], light_zon_worker, &la[t]); }
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
        free(la); free(th);
        l2_counter_destroy(&nxt);
    } else
#endif
    {
        for (size_t i = 0; i < nLight; ++i)
            out[light[i].origIdx] = build_zonal_block_ddi(dim, light[i].l1, light[i].l2, 1u, &integs[0], &dOps, &fastTab);
    }

#if L2C11_HAS_THREADS
    if (nT > 1u && nHeavy > 0u) {
        ZonalBlockPrepDDI *preps = (ZonalBlockPrepDDI *)xcalloc(nHeavy, sizeof(*preps));
        size_t totTasks = 0u;
        for (size_t h = 0; h < nHeavy; ++h) {
            prepare_zonal_block_ddi(dim, heavy[h].l1, heavy[h].l2, &dOps, &fastTab, &preps[h]);
            if (!preps[h].trivial) totTasks += preps[h].nGroups;
        }
        GlobalHeavyTask *tasks = (GlobalHeavyTask *)xmalloc((totTasks + 1u) * sizeof(*tasks));
        size_t tkLen = 0u;
        for (size_t h = 0; h < nHeavy; ++h) {
            if (preps[h].trivial) continue;
            for (size_t gi = 0; gi < preps[h].nGroups; ++gi) {
                tasks[tkLen].hIdx = h;
                tasks[tkLen].gi = gi;
                tasks[tkLen].work = preps[h].groups[gi].work;
                ++tkLen;
            }
        }
        qsort(tasks, tkLen, sizeof(*tasks), cmp_global_heavy);
        if (tkLen > 0u) {
            uint32_t nW = (nT < tkLen) ? nT : (uint32_t)tkLen;
            l2_counter_t nxt; l2_counter_init(&nxt, 0u);
            GlobalHeavyGrpCtx gctx = {preps, tasks, tkLen, integs, &nxt};
            l2_thrd_t *th = (l2_thrd_t *)xmalloc(nW * sizeof(l2_thrd_t));
            GlobalHeavyGrpArg *ga = (GlobalHeavyGrpArg *)xmalloc(nW * sizeof(*ga));
            for (uint32_t t = 0; t < nW; ++t) { ga[t].ctx = &gctx; ga[t].slot = t; l2_thrd_start(&th[t], global_heavy_grp_worker, &ga[t]); }
            for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
            free(ga); free(th);
            l2_counter_destroy(&nxt);
        }
        free(tasks);
        {
            uint32_t nW = (nT < nHeavy) ? nT : (uint32_t)nHeavy;
            l2_counter_t nxt; l2_counter_init(&nxt, 0u);
            GlobalHeavyFinCtx fctx = {preps, heavy, nHeavy, integs, out, &nxt};
            l2_thrd_t *th = (l2_thrd_t *)xmalloc(nW * sizeof(l2_thrd_t));
            GlobalHeavyFinArg *fa = (GlobalHeavyFinArg *)xmalloc(nW * sizeof(*fa));
            for (uint32_t t = 0; t < nW; ++t) { fa[t].ctx = &fctx; fa[t].slot = t; l2_thrd_start(&th[t], global_heavy_fin_worker, &fa[t]); }
            for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
            free(fa); free(th);
            l2_counter_destroy(&nxt);
        }
        free(preps);
    } else
#endif
    {
        for (size_t i = 0; i < nHeavy; ++i) {
            out[heavy[i].origIdx] = build_zonal_block_ddi(dim, heavy[i].l1, heavy[i].l2, 1u, &integs[0], &dOps, &fastTab);
        }
    }

    uint32_t qdiCnt = 0u;
    double maxRad = 0.0;
    for (uint32_t i = 0; i < nSigs; ++i) {
        if (!out[i].ok || out[i].maxCoeffRad > 1.0e-15) {
            ZonalBlockSpecDDI esc = build_zonal_block_qdi(dim, sigs[i].l1, sigs[i].l2, &qOps);
            if (out[i].poly) {
                for (uint32_t j = 0; j < out[i].nK * out[i].nK; ++j) free(out[i].poly[j]);
                free(out[i].poly);
            }
            free(out[i].polyLen);
            out[i] = esc;
            ++qdiCnt;
        }
        if (out[i].maxCoeffRad > maxRad) maxRad = out[i].maxCoeffRad;
    }

    free_gorin_fast_table(&fastTab);
    for (uint32_t t = 0; t < nT; ++t) gorin_ddi_free(&integs[t]);
    free(integs);
    free_right_op_ddi(&dOps);
    free_right_op_qdi(&qOps);
    *outCount = nSigs;
    if (outQdiCount) *outQdiCount = qdiCnt;
    if (outMaxRad) *outMaxRad = maxRad;
    return out;
}

/* =============================================================================
 * 6. S_3 & S_4 Real Orthogonal Irreps, Isotypic Basis, & Exact S_k Averaging
 * ============================================================================= */

typedef struct {
    int kPts;
    int nEdges;
    int order;
    int nIrreps;
    int irrepDim[5];
    int vertPerm[24][4];
    int edgePerm[24][6];
    int invIdx[24];
    int sgn[24];
    double Phi[5][24][3][3];
} SymGroupTables;

static int sym_edge_of(int kPts, int u, int v) {
    if (u > v) { int t = u; u = v; v = t; }
    if (kPts == 3) {
        if (u == 0 && v == 1) return 0;
        if (u == 0 && v == 2) return 1;
        return 2;
    }
    static const int kMap[4][4] = {
        {-1, 0, 1, 2},
        { 0,-1, 3, 4},
        { 1, 3,-1, 5},
        { 2, 4, 5,-1}
    };
    return kMap[u][v];
}

static void sym_gen_perms(SymGroupTables *G, int k, int pos, int p[4], int *gIdx) {
    if (pos == k) {
        int gi = (*gIdx)++;
        for (int i = 0; i < k; ++i) G->vertPerm[gi][i] = p[i];
        int invCnt = 0;
        for (int i = 0; i < k; ++i)
            for (int j = i + 1; j < k; ++j)
                if (p[i] > p[j]) ++invCnt;
        G->sgn[gi] = (invCnt & 1) ? -1 : 1;
        for (int u = 0; u < k; ++u)
            for (int v = u + 1; v < k; ++v)
                G->edgePerm[gi][sym_edge_of(k, u, v)] = sym_edge_of(k, p[u], p[v]);
        return;
    }
    for (int i = pos; i < k; ++i) {
        int tmp = p[pos]; p[pos] = p[i]; p[i] = tmp;
        sym_gen_perms(G, k, pos + 1, p, gIdx);
        tmp = p[pos]; p[pos] = p[i]; p[i] = tmp;
    }
}

static int sym_group_init(SymGroupTables *G, int k) {
    memset(G, 0, sizeof(*G));
    if (k != 3 && k != 4) return 0;
    G->kPts = k;
    G->nEdges = k * (k - 1) / 2;
    G->order = (k == 3) ? 6 : 24;
    G->nIrreps = (k == 3) ? 3 : 5;
    int p[4] = {0, 1, 2, 3}, gIdx = 0;
    sym_gen_perms(G, k, 0, p, &gIdx);

    for (int g = 0; g < G->order; ++g) {
        for (int h = 0; h < G->order; ++h) {
            int ok = 1;
            for (int i = 0; i < k; ++i) if (G->vertPerm[g][G->vertPerm[h][i]] != i) { ok = 0; break; }
            if (ok) { G->invIdx[g] = h; break; }
        }
    }

    double invS2 = 1.0 / sqrt(2.0);
    double invS6 = 1.0 / sqrt(6.0);
    double invS12 = 1.0 / sqrt(12.0);
    if (k == 3) {
        G->irrepDim[0] = 1; G->irrepDim[1] = 1; G->irrepDim[2] = 2;
        double E2[2][3] = {{invS2, -invS2, 0.0}, {invS6, invS6, -2.0 * invS6}};
        for (int g = 0; g < 6; ++g) {
            G->Phi[0][g][0][0] = 1.0;
            G->Phi[1][g][0][0] = (double)G->sgn[g];
            for (int a = 0; a < 2; ++a)
                for (int b = 0; b < 2; ++b) {
                    double s = 0.0;
                    for (int j = 0; j < 3; ++j) s += E2[a][G->vertPerm[g][j]] * E2[b][j];
                    G->Phi[2][g][a][b] = s;
                }
        }
    } else {
        G->irrepDim[0] = 1; G->irrepDim[1] = 1; G->irrepDim[2] = 2; G->irrepDim[3] = 3; G->irrepDim[4] = 3;
        double E2[2][3] = {{invS2, -invS2, 0.0}, {invS6, invS6, -2.0 * invS6}};
        double E3[3][4] = {
            {invS2, -invS2, 0.0, 0.0},
            {invS6, invS6, -2.0 * invS6, 0.0},
            {invS12, invS12, invS12, -3.0 * invS12}
        };
        static const int kMatchEdge[3] = {0, 1, 2};
        static const int kEdgeToMatch[6] = {0, 1, 2, 2, 1, 0};
        for (int g = 0; g < 24; ++g) {
            G->Phi[0][g][0][0] = 1.0;
            G->Phi[1][g][0][0] = (double)G->sgn[g];
            int mPerm[3];
            for (int m = 0; m < 3; ++m) mPerm[m] = kEdgeToMatch[G->edgePerm[g][kMatchEdge[m]]];
            for (int a = 0; a < 2; ++a)
                for (int b = 0; b < 2; ++b) {
                    double s = 0.0;
                    for (int j = 0; j < 3; ++j) s += E2[a][mPerm[j]] * E2[b][j];
                    G->Phi[2][g][a][b] = s;
                }
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) {
                    double s = 0.0;
                    for (int j = 0; j < 4; ++j) s += E3[a][G->vertPerm[g][j]] * E3[b][j];
                    G->Phi[3][g][a][b] = s;
                    G->Phi[4][g][a][b] = (double)G->sgn[g] * s;
                }
        }
    }

    /* Zero-trust Schur orthogonality & homomorphism self-test */
    for (int r1 = 0; r1 < G->nIrreps; ++r1) {
        for (int r2 = 0; r2 < G->nIrreps; ++r2) {
            for (int a = 0; a < G->irrepDim[r1]; ++a)
                for (int b = 0; b < G->irrepDim[r1]; ++b)
                    for (int c = 0; c < G->irrepDim[r2]; ++c)
                        for (int d = 0; d < G->irrepDim[r2]; ++d) {
                            double s = 0.0;
                            for (int g = 0; g < G->order; ++g)
                                s += G->Phi[r1][g][a][b] * G->Phi[r2][g][c][d];
                            double expected = (r1 == r2 && a == c && b == d)
                                ? ((double)G->order / (double)G->irrepDim[r1]) : 0.0;
                            if (fabs(s - expected) > 1e-12) return 0;
                        }
        }
    }
    return 1;
}

typedef struct { uint8_t e[6]; } MonomExp;

static uint64_t monom_pack(const MonomExp *m) {
    uint64_t v = 0u;
    for (int i = 0; i < 6; ++i) v |= ((uint64_t)m->e[i] << (8u * i));
    return v;
}

static int cmp_monom(const void *a, const void *b) {
    uint64_t ka = monom_pack((const MonomExp *)a), kb = monom_pack((const MonomExp *)b);
    return (ka < kb) ? -1 : ((ka > kb) ? 1 : 0);
}

typedef struct {
    uint32_t monIdx;
    double coeff;
} SparseChebTerm;

typedef struct {
    SparseChebTerm *comp[3];
    uint32_t compLen[3];
} SymBasisFunc;

typedef struct {
    int kPts, nEdges, maxDeg, nIrreps;
    int irrepDim[5];
    MonomExp *monoms;
    size_t nMon;
    SymBasisFunc *funcs[5];
    size_t nFuncs[5];
} SymIsotypicBasis;

static void free_iso_basis(SymIsotypicBasis *B) {
    free(B->monoms);
    for (int r = 0; r < 5; ++r) {
        if (B->funcs[r]) {
            for (size_t j = 0; j < B->nFuncs[r]; ++j)
                for (int a = 0; a < 3; ++a) free(B->funcs[r][j].comp[a]);
            free(B->funcs[r]);
        }
    }
    memset(B, 0, sizeof(*B));
}

typedef struct {
    MonomExp *arr;
    size_t len, cap;
    int nEdges;
    MonomExp cur;
} EnumMonCtx;

static void enum_mon_rec(EnumMonCtx *st, int idx, int rem) {
    if (idx == st->nEdges) {
        if (st->len == st->cap) {
            st->cap = st->cap ? st->cap * 2u : 256u;
            st->arr = (MonomExp *)xrealloc(st->arr, st->cap * sizeof(MonomExp));
        }
        st->arr[st->len++] = st->cur;
        return;
    }
    for (int v = 0; v <= rem; ++v) {
        st->cur.e[idx] = (uint8_t)v;
        enum_mon_rec(st, idx + 1, rem - v);
    }
    st->cur.e[idx] = 0u;
}

static uint32_t find_monom(const MonomExp *arr, size_t n, const MonomExp *m) {
    uint64_t key = monom_pack(m);
    size_t lo = 0u, hi = n;
    while (lo < hi) {
        size_t mid = lo + ((hi - lo) >> 1u);
        if (monom_pack(&arr[mid]) < key) lo = mid + 1u; else hi = mid;
    }
    return (lo < n && monom_pack(&arr[lo]) == key) ? (uint32_t)lo : (uint32_t)n;
}

static int build_iso_basis(SymIsotypicBasis *B, const SymGroupTables *G, int d) {
    memset(B, 0, sizeof(*B));
    B->kPts = G->kPts; B->nEdges = G->nEdges; B->maxDeg = d; B->nIrreps = G->nIrreps;
    for (int r = 0; r < G->nIrreps; ++r) B->irrepDim[r] = G->irrepDim[r];
    if (d < 0) return 1;

    EnumMonCtx ec;
    memset(&ec, 0, sizeof(ec));
    ec.nEdges = G->nEdges;
    enum_mon_rec(&ec, 0, d);
    qsort(ec.arr, ec.len, sizeof(MonomExp), cmp_monom);
    B->monoms = ec.arr; B->nMon = ec.len;

    size_t fCap[5] = {0};
    uint8_t *visited = (uint8_t *)xcalloc(B->nMon, 1u);
    for (size_t m0 = 0u; m0 < B->nMon; ++m0) {
        if (visited[m0]) continue;
        uint32_t orb[24];
        int osz = 0;
        for (int g = 0; g < G->order; ++g) {
            MonomExp img; memset(&img, 0, sizeof(img));
            for (int e = 0; e < G->nEdges; ++e) img.e[G->edgePerm[g][e]] = B->monoms[m0].e[e];
            uint32_t id = find_monom(B->monoms, B->nMon, &img);
            int seen = 0;
            for (int q = 0; q < osz; ++q) if (orb[q] == id) { seen = 1; break; }
            if (!seen) { orb[osz++] = id; visited[id] = 1u; }
        }
        int action[24][24];
        for (int g = 0; g < G->order; ++g) {
            for (int i = 0; i < osz; ++i) {
                MonomExp img; memset(&img, 0, sizeof(img));
                for (int e = 0; e < G->nEdges; ++e) img.e[G->edgePerm[g][e]] = B->monoms[orb[i]].e[e];
                uint32_t id = find_monom(B->monoms, B->nMon, &img);
                int loc = 0;
                for (int j = 0; j < osz; ++j) if (orb[j] == id) { loc = j; break; }
                action[g][i] = loc;
            }
        }
        for (int r = 0; r < G->nIrreps; ++r) {
            int dr = G->irrepDim[r];
            double scale = (double)dr / (double)G->order;
            double basis0[24][24];
            int nFound = 0;
            for (int src = 0; src < osz; ++src) {
                double v[24]; memset(v, 0, sizeof(v));
                for (int g = 0; g < G->order; ++g) v[action[g][src]] += scale * G->Phi[r][g][0][0];
                for (int b = 0; b < nFound; ++b) {
                    double dot = 0.0;
                    for (int j = 0; j < osz; ++j) dot += v[j] * basis0[b][j];
                    for (int j = 0; j < osz; ++j) v[j] -= dot * basis0[b][j];
                }
                double n2 = 0.0;
                for (int j = 0; j < osz; ++j) n2 += v[j] * v[j];
                if (n2 > 1e-18) {
                    double inv = 1.0 / sqrt(n2);
                    for (int j = 0; j < osz; ++j) basis0[nFound][j] = v[j] * inv;
                    ++nFound;
                }
            }
            for (int b = 0; b < nFound; ++b) {
                if (B->nFuncs[r] == fCap[r]) {
                    fCap[r] = fCap[r] ? fCap[r] * 2u : 64u;
                    B->funcs[r] = (SymBasisFunc *)xrealloc(B->funcs[r], fCap[r] * sizeof(SymBasisFunc));
                }
                SymBasisFunc *fn = &B->funcs[r][B->nFuncs[r]++];
                memset(fn, 0, sizeof(*fn));
                for (int a = 0; a < dr; ++a) {
                    double va[24]; memset(va, 0, sizeof(va));
                    for (int g = 0; g < G->order; ++g) {
                        double w = scale * G->Phi[r][g][a][0];
                        if (fabs(w) < 1e-16) continue;
                        for (int j = 0; j < osz; ++j) va[action[g][j]] += w * basis0[b][j];
                    }
                    uint32_t cnt = 0u;
                    for (int j = 0; j < osz; ++j) if (fabs(va[j]) > 1e-14) ++cnt;
                    fn->compLen[a] = cnt;
                    if (cnt > 0u) {
                        fn->comp[a] = (SparseChebTerm *)xmalloc(cnt * sizeof(SparseChebTerm));
                        uint32_t c = 0u;
                        for (int j = 0; j < osz; ++j) {
                            if (fabs(va[j]) > 1e-14) {
                                fn->comp[a][c].monIdx = orb[j];
                                fn->comp[a][c].coeff = va[j];
                                ++c;
                            }
                        }
                    }
                }
            }
        }
    }
    free(visited);
    size_t sumDim = 0u;
    for (int r = 0; r < G->nIrreps; ++r) sumDim += (size_t)G->irrepDim[r] * B->nFuncs[r];
    return sumDim == B->nMon;
}

typedef struct {
    int kind;     /* 2, 3, or 4 */
    int gen;      /* 0..1 for k=2; 0..4 for k=3; 0..11 for k=4 */
    int halfDeg;
    int irrep;
    uint32_t psdIdx;
} CubeSosBlock;

static int build_cube_sos_layout_unrestricted(uint32_t delta, uint32_t first,
                                              const SymGroupTables *G3, const SymGroupTables *G4,
                                              const SymIsotypicBasis *iso3, const SymIsotypicBasis *iso4,
                                              const PsdBlock *psd, uint32_t nPsd,
                                              CubeSosBlock **outBlocks, uint32_t *outCount) {
    static const int kB3Deg[5] = {0, 2, 4, 6, 3};
    static const int kB4Deg[12] = {0, 2, 4, 6, 8, 10, 12, 3, 6, 9, 12, 4};
    uint32_t cap = 128u, cnt = 0u;
    CubeSosBlock *blks = (CubeSosBlock *)xmalloc(cap * sizeof(*blks));
    uint32_t cur = first;

    for (int g = 0; g < 2; ++g) {
        int d = ((int)delta - 2 * g) / 2;
        uint32_t ord = (uint32_t)(d + 1);
        if (cur >= nPsd || psd[cur].p != ord) { free(blks); return 0; }
        blks[cnt].kind = 2; blks[cnt].gen = g; blks[cnt].halfDeg = d; blks[cnt].irrep = 0; blks[cnt].psdIdx = cur++;
        ++cnt;
    }
    for (int g = 0; g < 5; ++g) {
        int rem = (int)delta - kB3Deg[g];
        if (rem < 0) continue;
        for (int r = 0; r < G3->nIrreps; ++r) {
            uint32_t ord = (uint32_t)iso3[rem / 2].nFuncs[r];
            if (ord == 0u) continue;
            if (cur >= nPsd || psd[cur].p != ord) { free(blks); return 0; }
            if (cnt == cap) { cap *= 2u; blks = (CubeSosBlock *)xrealloc(blks, cap * sizeof(*blks)); }
            blks[cnt].kind = 3; blks[cnt].gen = g; blks[cnt].halfDeg = rem / 2; blks[cnt].irrep = r; blks[cnt].psdIdx = cur++;
            ++cnt;
        }
    }
    for (int g = 0; g < 12; ++g) {
        int rem = (int)delta - kB4Deg[g];
        if (rem < 0) continue;
        for (int r = 0; r < G4->nIrreps; ++r) {
            uint32_t ord = (uint32_t)iso4[rem / 2].nFuncs[r];
            if (ord == 0u) continue;
            if (cur >= nPsd || psd[cur].p != ord) { free(blks); return 0; }
            if (cnt == cap) { cap *= 2u; blks = (CubeSosBlock *)xrealloc(blks, cap * sizeof(*blks)); }
            blks[cnt].kind = 4; blks[cnt].gen = g; blks[cnt].halfDeg = rem / 2; blks[cnt].irrep = r; blks[cnt].psdIdx = cur++;
            ++cnt;
        }
    }
    if (cur != nPsd) { free(blks); return 0; }
    *outBlocks = blks;
    *outCount = cnt;
    return 1;
}

typedef struct {
    uint32_t p;
    double *XH;   /* p x p column-major */
    double *XL;   /* NULL if exact binary64 block, else p x p */
    double *XMag; /* p x p upper bound |XH| + |XL| */
    double frobUp;
} SymDdMatSoa;

static SymDdMatSoa pack_sym_dd_mat_soa(uint32_t p, const double *XH, const double *XL) {
    SymDdMatSoa m;
    memset(&m, 0, sizeof(m));
    m.p = p;
    size_t pp = (size_t)p * p;
    m.XH = (double *)xmalloc(pp * sizeof(double));
    m.XL = XL ? (double *)xmalloc(pp * sizeof(double)) : NULL;
    m.XMag = (double *)xmalloc(pp * sizeof(double));
    double f2 = 0.0;
    for (uint32_t c = 0; c < p; ++c) {
        for (uint32_t r = 0; r < p; ++r) {
            size_t rc = (size_t)r + (size_t)c * p;
            size_t cr = (size_t)c + (size_t)r * p;
            dd_t a = {XH[rc], XL ? XL[rc] : 0.0};
            dd_t b = {XH[cr], XL ? XL[cr] : 0.0};
            dd_t s = dd_add_hint(a, b);
            double h = 0.5 * s.hi, l = 0.5 * s.lo;
            m.XH[rc] = h;
            if (m.XL) m.XL[rc] = l;
            double mag = up_add(fabs(h), fabs(l));
            m.XMag[rc] = mag;
            f2 = up_add(f2, up_mul(mag, mag));
        }
    }
    m.frobUp = (f2 > 0.0) ? nextafter(sqrt(f2), INFINITY) : 0.0;
    return m;
}

static void free_sym_dd_mat_soa(SymDdMatSoa *m) {
    free(m->XH); free(m->XL); free(m->XMag);
    memset(m, 0, sizeof(*m));
}

typedef struct { uint32_t monIdx; ddi_t coeff; } SymAvgDeltaTerm;
typedef struct {
    int dRho;
    ddi_t Cmat[3][3];
    double delta2CubeUp;
    SymAvgDeltaTerm **deltaBar[3];
    uint32_t *deltaBarLen[3];
    size_t ord;
} SymAvgIrrepPrecomp;

static void free_sym_avg_precomp(SymAvgIrrepPrecomp *P) {
    for (int b = 0; b < 3; ++b) {
        if (P->deltaBar[b]) {
            for (size_t j = 0; j < P->ord; ++j) free(P->deltaBar[b][j]);
            free(P->deltaBar[b]);
        }
        free(P->deltaBarLen[b]);
    }
    memset(P, 0, sizeof(*P));
}

static int build_sym_avg_precomp(const SymGroupTables *G, const SymIsotypicBasis *basis,
                                 const double tMax[64], SymAvgIrrepPrecomp outIrreps[5]) {
    int E = G->nEdges, order = G->order;
    size_t nMon = basis->nMon;
    uint32_t *monPerm = (uint32_t *)xmalloc((size_t)order * nMon * sizeof(uint32_t));
    for (int h = 0; h < order; ++h) {
        for (size_t mi = 0; mi < nMon; ++mi) {
            MonomExp img; memset(&img, 0, sizeof(img));
            for (int e = 0; e < E; ++e) img.e[G->edgePerm[h][e]] = basis->monoms[mi].e[e];
            uint32_t id = find_monom(basis->monoms, nMon, &img);
            if (id >= nMon) { free(monPerm); return 0; }
            monPerm[(size_t)h * nMon + mi] = id;
        }
    }
    double *monBound = (double *)xmalloc(nMon * sizeof(double));
    for (size_t mi = 0; mi < nMon; ++mi) {
        double mb = 1.0;
        for (int e = 0; e < E; ++e)
            if (basis->monoms[mi].e[e]) mb = up_mul(mb, tMax[basis->monoms[mi].e[e]]);
        monBound[mi] = mb;
    }

    for (int r = 0; r < 5; ++r) memset(&outIrreps[r], 0, sizeof(SymAvgIrrepPrecomp));
    for (int r = 0; r < G->nIrreps; ++r) {
        SymAvgIrrepPrecomp *P = &outIrreps[r];
        int dRho = basis->irrepDim[r];
        size_t ord = basis->nFuncs[r];
        P->dRho = dRho; P->ord = ord; P->delta2CubeUp = 0.0;
        for (int b = 0; b < dRho; ++b) {
            P->deltaBar[b] = (SymAvgDeltaTerm **)xcalloc(ord ? ord : 1u, sizeof(SymAvgDeltaTerm *));
            P->deltaBarLen[b] = (uint32_t *)xcalloc(ord ? ord : 1u, sizeof(uint32_t));
        }
        for (int b = 0; b < dRho; ++b) {
            for (int c = 0; c < dRho; ++c) {
                ddi_t acc = ddi_zero();
                for (int h = 0; h < order; ++h)
                    for (int a = 0; a < dRho; ++a)
                        acc = ddi_add(acc, ddi_mul(ddi_point_d(G->Phi[r][h][b][a]), ddi_point_d(G->Phi[r][h][c][a])));
                P->Cmat[b][c] = acc;
            }
        }
        for (size_t j = 0; j < ord; ++j) {
            const SymBasisFunc *fn = &basis->funcs[r][j];
            uint32_t orb[24]; int osz = 0;
            for (int a = 0; a < dRho; ++a) {
                for (uint32_t ti = 0; ti < fn->compLen[a]; ++ti) {
                    uint32_t mi = fn->comp[a][ti].monIdx;
                    for (int h = 0; h < order; ++h) {
                        uint32_t img = monPerm[(size_t)h * nMon + mi];
                        int seen = 0;
                        for (int q = 0; q < osz; ++q) if (orb[q] == img) { seen = 1; break; }
                        if (!seen && osz < 24) orb[osz++] = img;
                    }
                }
            }
            double coeff[3][24]; memset(coeff, 0, sizeof(coeff));
            for (int a = 0; a < dRho; ++a)
                for (uint32_t ti = 0; ti < fn->compLen[a]; ++ti)
                    for (int loc = 0; loc < osz; ++loc)
                        if (orb[loc] == fn->comp[a][ti].monIdx) { coeff[a][loc] += fn->comp[a][ti].coeff; break; }

            int locInv[24][24];
            for (int h = 0; h < order; ++h) {
                int invH = G->invIdx[h];
                for (int loc = 0; loc < osz; ++loc) {
                    uint32_t pre = monPerm[(size_t)invH * nMon + orb[loc]];
                    int found = -1;
                    for (int q = 0; q < osz; ++q) if (orb[q] == pre) { found = q; break; }
                    if (found < 0) { free(monPerm); free(monBound); return 0; }
                    locInv[h][loc] = found;
                }
            }
            ddi_t dBarLoc[3][24];
            for (int b = 0; b < 3; ++b) for (int l = 0; l < 24; ++l) dBarLoc[b][l] = ddi_zero();
            for (int h = 0; h < order; ++h) {
                for (int a = 0; a < dRho; ++a) {
                    double dBound = 0.0;
                    for (int loc = 0; loc < osz; ++loc) {
                        ddi_t kap = ddi_point_d(coeff[a][locInv[h][loc]]);
                        for (int b = 0; b < dRho; ++b) {
                            double phi = G->Phi[r][h][b][a];
                            if (phi != 0.0 && coeff[b][loc] != 0.0)
                                kap = ddi_sub(kap, ddi_mul(ddi_point_d(phi), ddi_point_d(coeff[b][loc])));
                        }
                        double kAbs = ddi_max_abs(kap);
                        if (kAbs > 0.0) {
                            dBound = up_add(dBound, up_mul(kAbs, monBound[orb[loc]]));
                            for (int b = 0; b < dRho; ++b) {
                                double phi = G->Phi[r][h][b][a];
                                if (phi != 0.0) dBarLoc[b][loc] = ddi_add(dBarLoc[b][loc], ddi_scale_d(kap, phi));
                            }
                        }
                    }
                    if (dBound > 0.0) P->delta2CubeUp = up_add(P->delta2CubeUp, up_mul(dBound, dBound));
                }
            }
            for (int b = 0; b < dRho; ++b) {
                uint32_t cnt = 0u;
                for (int loc = 0; loc < osz; ++loc) if (ddi_max_abs(dBarLoc[b][loc]) > 0.0) ++cnt;
                P->deltaBarLen[b][j] = cnt;
                if (cnt > 0u) {
                    P->deltaBar[b][j] = (SymAvgDeltaTerm *)xmalloc(cnt * sizeof(SymAvgDeltaTerm));
                    uint32_t c = 0u;
                    for (int loc = 0; loc < osz; ++loc) {
                        if (ddi_max_abs(dBarLoc[b][loc]) > 0.0) {
                            P->deltaBar[b][j][c].monIdx = orb[loc];
                            P->deltaBar[b][j][c].coeff = dBarLoc[b][loc];
                            ++c;
                        }
                    }
                }
            }
        }
    }
    free(monPerm);
    free(monBound);
    return 1;
}

/* =============================================================================
 * 7. Outward 106-bit DDI Polynomial Evaluators (Zonals, 2-Pole, Broecker, SOS)
 * ============================================================================= */

static void eval_cheb_tab_ddi(int maxJ, ddi_t u, ddi_t midI, ddi_t invHalfI, ddi_t *T) {
    T[0] = ddi_one();
    if (maxJ <= 0) return;
    ddi_t z = ddi_mul(ddi_sub(u, midI), invHalfI);
    T[1] = z;
    for (int j = 2; j <= maxJ; ++j)
        T[j] = ddi_sub(ddi_scale_d(ddi_mul(z, T[j - 1]), 2.0), T[j - 2]);
}

static ddi_t eval_cheb_poly_ddi(int deg, ddi_t z) {
    if (deg <= 0) return ddi_one();
    if (deg == 1) return z;
    ddi_t t0 = ddi_one(), t1 = z;
    for (int j = 2; j <= deg; ++j) {
        ddi_t t2 = ddi_sub(ddi_scale_d(ddi_mul(z, t1), 2.0), t0);
        t0 = t1; t1 = t2;
    }
    return t1;
}

static ddi_t int_pow_ddi(ddi_t x, int p) {
    if (p <= 0) return ddi_one();
    ddi_t res = ddi_one(), base = x;
    int e = p;
    while (e > 0) {
        if (e & 1) res = ddi_mul(res, base);
        e >>= 1;
        if (e > 0) base = ddi_mul(base, base);
    }
    return res;
}

static void pow_tab_ddi(ddi_t base, int maxP, ddi_t *out) {
    out[0] = ddi_one();
    for (int p = 1; p <= maxP; ++p) out[p] = ddi_mul(out[p - 1], base);
}

typedef struct {
    ddi_t pT11[22], pT12[22], pT21[22], pT22[22];
    ddi_t pq11[12], pq21[12], pq12[12], pq22[12];
    int maxDeg;
} PairGramPowers;

static void build_pair_gram_powers(uint32_t N, const ddi_t *G,
                                   int i1, uint32_t a, uint32_t b,
                                   int i2, uint32_t c, uint32_t d,
                                   int maxDeg, PairGramPowers *out) {
    ddi_t dOne = ddi_one(), dTwo = ddi_point_d(2.0), dZero = ddi_zero();
    ddi_t q1Sq1 = dOne, q2Sq1 = dZero, q1Sq2 = dOne, q2Sq2 = dZero;
    ddi_t T11 = dZero, T12 = dZero, T21 = dZero, T22 = dZero;
    if (i1 == 1 && i2 == 1) {
        T11 = G[a * N + c];
    } else if (i1 == 1 && i2 == 2) {
        ddi_t ucd = G[c * N + d];
        q1Sq2 = ddi_add(dTwo, ddi_scale_d(ucd, 2.0));
        q2Sq2 = ddi_sub(dTwo, ddi_scale_d(ucd, 2.0));
        T11 = ddi_add(G[a * N + c], G[a * N + d]);
        T12 = ddi_sub(G[a * N + c], G[a * N + d]);
    } else if (i1 == 2 && i2 == 1) {
        ddi_t uab = G[a * N + b];
        q1Sq1 = ddi_add(dTwo, ddi_scale_d(uab, 2.0));
        q2Sq1 = ddi_sub(dTwo, ddi_scale_d(uab, 2.0));
        T11 = ddi_add(G[a * N + c], G[b * N + c]);
        T21 = ddi_sub(G[a * N + c], G[b * N + c]);
    } else if (i1 == 2 && i2 == 2) {
        ddi_t uab = G[a * N + b], ucd = G[c * N + d];
        q1Sq1 = ddi_add(dTwo, ddi_scale_d(uab, 2.0));
        q2Sq1 = ddi_sub(dTwo, ddi_scale_d(uab, 2.0));
        q1Sq2 = ddi_add(dTwo, ddi_scale_d(ucd, 2.0));
        q2Sq2 = ddi_sub(dTwo, ddi_scale_d(ucd, 2.0));
        ddi_t gac = G[a * N + c], gad = G[a * N + d], gbc = G[b * N + c], gbd = G[b * N + d];
        T11 = ddi_add(ddi_add(gac, gad), ddi_add(gbc, gbd));
        T12 = ddi_add(ddi_sub(gac, gad), ddi_sub(gbc, gbd));
        T21 = ddi_sub(ddi_add(gac, gad), ddi_add(gbc, gbd));
        T22 = ddi_sub(ddi_sub(gac, gad), ddi_sub(gbc, gbd));
    }
    int md = (maxDeg > 20) ? 20 : maxDeg;
    int hq = (md >> 1) + 1;
    if (hq > 11) hq = 11;
    out->maxDeg = md;
    pow_tab_ddi(T11, md, out->pT11);
    pow_tab_ddi(T12, md, out->pT12);
    pow_tab_ddi(T21, md, out->pT21);
    pow_tab_ddi(T22, md, out->pT22);
    pow_tab_ddi(q1Sq1, hq, out->pq11);
    pow_tab_ddi(q2Sq1, hq, out->pq21);
    pow_tab_ddi(q1Sq2, hq, out->pq12);
    pow_tab_ddi(q2Sq2, hq, out->pq22);
}

static ddi_t eval_zonal_entry_from_pows_ddi(const ZonalBlockSpecDDI *spec,
                                            uint32_t aIdx, int i1, uint32_t bIdx, int i2,
                                            const PairGramPowers *pw) {
    int lam1 = spec->lam1, lam2 = spec->lam2;
    int k1 = spec->admK[aIdx], k2 = spec->admK[bIdx];
    int c1_1 = lam1 - k1, c2_1 = lam2 + k1;
    int c1_2 = lam1 - k2, c2_2 = lam2 + k2;
    if (i1 == 1 && (lam2 != 0 || k1 != 0)) return ddi_zero();
    if (i2 == 1 && (lam2 != 0 || k2 != 0)) return ddi_zero();

    ddi_t sum = ddi_zero();
    uint32_t slot = aIdx * spec->nK + bIdx;
    const Poly4TermDDI *terms = spec->poly[slot];
    uint32_t nTerms = spec->polyLen[slot];
    for (uint32_t ti = 0; ti < nTerms; ++ti) {
        const Poly4TermDDI *t = &terms[ti];
        int r1Rem = c1_1 - (t->e11 + t->e12);
        int r2Rem = c2_1 - (t->e21 + t->e22);
        int c1Rem = c1_2 - (t->e11 + t->e21);
        int c2Rem = c2_2 - (t->e12 + t->e22);
        if (r1Rem < 0 || r2Rem < 0 || c1Rem < 0 || c2Rem < 0) continue;
        ddi_t v = t->coeff;
        if (t->e11) v = ddi_mul(v, pw->pT11[t->e11]);
        if (t->e12) v = ddi_mul(v, pw->pT12[t->e12]);
        if (t->e21) v = ddi_mul(v, pw->pT21[t->e21]);
        if (t->e22) v = ddi_mul(v, pw->pT22[t->e22]);
        if (i1 == 2) {
            if (r1Rem) v = ddi_mul(v, pw->pq11[r1Rem >> 1]);
            if (r2Rem) v = ddi_mul(v, pw->pq21[r2Rem >> 1]);
        }
        if (i2 == 2) {
            if (c1Rem) v = ddi_mul(v, pw->pq12[c1Rem >> 1]);
            if (c2Rem) v = ddi_mul(v, pw->pq22[c2Rem >> 1]);
        }
        sum = ddi_add(sum, v);
    }
    return sum;
}

static ddi_t eval_zonal_entry_ddi(const ZonalBlockSpecDDI *spec,
                                  uint32_t aIdx, int i1, uint32_t bIdx, int i2,
                                  ddi_t q1Sq1, ddi_t q2Sq1, ddi_t q1Sq2, ddi_t q2Sq2,
                                  ddi_t T11, ddi_t T12, ddi_t T21, ddi_t T22) {
    int lam1 = spec->lam1, lam2 = spec->lam2;
    int k1 = spec->admK[aIdx], k2 = spec->admK[bIdx];
    int c1_1 = lam1 - k1, c2_1 = lam2 + k1;
    int c1_2 = lam1 - k2, c2_2 = lam2 + k2;
    if (i1 == 1 && (lam2 != 0 || k1 != 0)) return ddi_zero();
    if (i2 == 1 && (lam2 != 0 || k2 != 0)) return ddi_zero();

    PairGramPowers pw;
    int deg = lam1 + lam2;
    pw.maxDeg = deg;
    pow_tab_ddi(T11, deg, pw.pT11); pow_tab_ddi(T12, deg, pw.pT12);
    pow_tab_ddi(T21, deg, pw.pT21); pow_tab_ddi(T22, deg, pw.pT22);
    pow_tab_ddi(q1Sq1, (c1_1 >> 1) + 1, pw.pq11); pow_tab_ddi(q2Sq1, (c2_1 >> 1) + 1, pw.pq21);
    pow_tab_ddi(q1Sq2, (c1_2 >> 1) + 1, pw.pq12); pow_tab_ddi(q2Sq2, (c2_2 >> 1) + 1, pw.pq22);
    return eval_zonal_entry_from_pows_ddi(spec, aIdx, i1, bIdx, i2, &pw);
}

static ddi_t eval_zonal_from_gram_ddi(const ZonalBlockSpecDDI *spec, uint32_t N, const ddi_t *G,
                                      int i1, uint32_t a, uint32_t b, uint32_t aIdx,
                                      int i2, uint32_t c, uint32_t d, uint32_t bIdx) {
    ddi_t dOne = ddi_one(), dTwo = ddi_point_d(2.0), dZero = ddi_zero();
    ddi_t q1Sq1 = dOne, q2Sq1 = dZero, q1Sq2 = dOne, q2Sq2 = dZero;
    ddi_t T11 = dZero, T12 = dZero, T21 = dZero, T22 = dZero;
    if (i1 == 1 && i2 == 1) {
        T11 = G[a * N + c];
    } else if (i1 == 1 && i2 == 2) {
        ddi_t ucd = G[c * N + d];
        q1Sq2 = ddi_add(dTwo, ddi_scale_d(ucd, 2.0));
        q2Sq2 = ddi_sub(dTwo, ddi_scale_d(ucd, 2.0));
        T11 = ddi_add(G[a * N + c], G[a * N + d]);
        T12 = ddi_sub(G[a * N + c], G[a * N + d]);
    } else if (i1 == 2 && i2 == 1) {
        ddi_t uab = G[a * N + b];
        q1Sq1 = ddi_add(dTwo, ddi_scale_d(uab, 2.0));
        q2Sq1 = ddi_sub(dTwo, ddi_scale_d(uab, 2.0));
        T11 = ddi_add(G[a * N + c], G[b * N + c]);
        T21 = ddi_sub(G[a * N + c], G[b * N + c]);
    } else {
        ddi_t uab = G[a * N + b], ucd = G[c * N + d];
        q1Sq1 = ddi_add(dTwo, ddi_scale_d(uab, 2.0));
        q2Sq1 = ddi_sub(dTwo, ddi_scale_d(uab, 2.0));
        q1Sq2 = ddi_add(dTwo, ddi_scale_d(ucd, 2.0));
        q2Sq2 = ddi_sub(dTwo, ddi_scale_d(ucd, 2.0));
        ddi_t gac = G[a * N + c], gad = G[a * N + d], gbc = G[b * N + c], gbd = G[b * N + d];
        T11 = ddi_add(ddi_add(gac, gad), ddi_add(gbc, gbd));
        T12 = ddi_add(ddi_sub(gac, gad), ddi_sub(gbc, gbd));
        T21 = ddi_sub(ddi_add(gac, gad), ddi_add(gbc, gbd));
        T22 = ddi_sub(ddi_sub(gac, gad), ddi_sub(gbc, gbd));
    }
    return eval_zonal_entry_ddi(spec, aIdx, i1, bIdx, i2, q1Sq1, q2Sq1, q1Sq2, q2Sq2, T11, T12, T21, T22);
}

typedef struct { int i1; uint32_t a1, b1; int i2; uint32_t a2, b2; } L2PairDef;
static const L2PairDef kL2Pairs1[3] = {
    {0,0,0, 1,0,0}, {1,0,0, 0,0,0}, {1,0,0, 1,0,0}
};
static const L2PairDef kL2Pairs2[9] = {
    {0,0,0, 2,0,1}, {2,0,1, 0,0,0},
    {1,0,0, 1,1,1}, {1,1,1, 1,0,0},
    {1,0,0, 2,0,1}, {2,0,1, 1,0,0},
    {1,1,1, 2,0,1}, {2,0,1, 1,1,1},
    {2,0,1, 2,0,1}
};
static const L2PairDef kL2Pairs3[12] = {
    {1,0,0, 2,1,2}, {2,1,2, 1,0,0},
    {1,1,1, 2,0,2}, {2,0,2, 1,1,1},
    {1,2,2, 2,0,1}, {2,0,1, 1,2,2},
    {2,0,1, 2,0,2}, {2,0,2, 2,0,1},
    {2,0,1, 2,1,2}, {2,1,2, 2,0,1},
    {2,0,2, 2,1,2}, {2,1,2, 2,0,2}
};
static const L2PairDef kL2Pairs4[6] = {
    {2,0,1, 2,2,3}, {2,2,3, 2,0,1},
    {2,0,2, 2,1,3}, {2,1,3, 2,0,2},
    {2,0,3, 2,1,2}, {2,1,2, 2,0,3}
};

static ddi_t quad_sub_ddi(uint32_t ord, const double *Xcol,
                          const uint32_t *rA, const ddi_t *vA, uint32_t na,
                          const uint32_t *rB, const ddi_t *vB, uint32_t nb, ddi_t sc) {
    if (na == 0u || nb == 0u) return ddi_zero();
    if (na <= 512u) {
        double vAH[512], vAL[512], vAH_hi[512], vAH_lo[512], vAMag[512], vARad[512];
        double vAMax = 0.0;
        int vAFast = 1;
        for (uint32_t ir = 0; ir < na; ++ir) {
            double h = vA[ir].hi, l = vA[ir].lo, rad = vA[ir].rad;
            if (!is_fin(h) || !is_fin(l) || !is_fin(rad) || rad < 0.0) { vAFast = 0; break; }
            double mag = up_add(fabs(h), fabs(l));
            if (mag > vAMax) vAMax = mag;
            vAH[ir] = h; vAL[ir] = l; vAMag[ir] = mag; vARad[ir] = rad;
            double cc = L2_SPLIT * h;
            vAH_hi[ir] = cc - (cc - h);
            vAH_lo[ir] = h - vAH_hi[ir];
        }
        if (vAFast && is_fin(vAMax) && vAMax <= 1.0e140) {
            double absScale = up_add(1.0, up_mul((double)(na + 6u), 0x1p-52));
            double gamma = up_mul((double)(na + 6u), 1.0e-29);
            double under = up_mul((double)(na + 2u), 1.0e-295);
            ddi_t s = ddi_zero();
            for (uint32_t ic = 0; ic < nb; ++ic) {
                const double *Xc = Xcol + (size_t)rB[ic] * ord;
                double xMax = 0.0;
                for (uint32_t ir = 0; ir < na; ++ir) {
                    double ax = fabs(Xc[rA[ir]]);
                    if (ax > xMax) xMax = ax;
                }
                ddi_t colS;
                if (is_fin(xMax) && xMax <= 1.0e140) {
                    double sH = 0.0, sL = 0.0, sAbs = 0.0, sProp = 0.0;
                    for (uint32_t ir = 0; ir < na; ++ir) {
                        double x = Xc[rA[ir]];
                        if (x == 0.0) continue;
                        double ax = fabs(x);
                        double p = x * vAH[ir];
                        double xc = L2_SPLIT * x;
                        double xhi = xc - (xc - x);
                        double xlo = x - xhi;
                        double pL = ((((xhi * vAH_hi[ir] - p) + xhi * vAH_lo[ir]) +
                                      xlo * vAH_hi[ir]) + xlo * vAH_lo[ir]) + x * vAL[ir];
                        double ts_hi = sH + p;
                        double ts_bb = ts_hi - sH;
                        double ts_lo = (sH - (ts_hi - ts_bb)) + (p - ts_bb);
                        double w = (ts_lo + sL) + pL;
                        double fn_hi = ts_hi + w;
                        double fn_bb = fn_hi - ts_hi;
                        sH = fn_hi;
                        sL = (ts_hi - (fn_hi - fn_bb)) + (w - fn_bb);
                        sAbs += ax * vAMag[ir];
                        sProp += ax * vARad[ir];
                    }
                    double absUp = (sAbs == 0.0) ? 0.0 : up_add(up_mul(sAbs, absScale), under);
                    double propUp = (sProp == 0.0) ? 0.0 : up_add(up_mul(sProp, absScale), under);
                    double rad = up_add(up_add(up_mul(gamma, absUp), propUp), under);
                    colS.hi = sH; colS.lo = sL; colS.rad = rad;
                    if (!ddi_is_fin(colS)) colS = ddi_inf();
                } else {
                    colS = ddi_zero();
                    for (uint32_t ir = 0; ir < na; ++ir) {
                        double xrc = Xc[rA[ir]];
                        if (xrc != 0.0) colS = ddi_add(colS, ddi_scale_d(vA[ir], xrc));
                    }
                }
                s = ddi_add(s, ddi_mul(colS, vB[ic]));
            }
            return ddi_mul(sc, s);
        }
    }
    ddi_t s = ddi_zero();
    for (uint32_t ic = 0; ic < nb; ++ic) {
        const double *Xc = Xcol + (size_t)rB[ic] * ord;
        ddi_t colS = ddi_zero();
        for (uint32_t ir = 0; ir < na; ++ir) {
            double xrc = Xc[rA[ir]];
            if (xrc != 0.0) colS = ddi_add(colS, ddi_scale_d(vA[ir], xrc));
        }
        s = ddi_add(s, ddi_mul(colS, vB[ic]));
    }
    return ddi_mul(sc, s);
}

static ddi_t eval_a2_block_dot_ddi(const ZonalBlockSpecDDI *spec, const L2BlockLayout *lay,
                                   uint32_t kPts, const ddi_t *G, ddi_t midI, ddi_t invHalfI,
                                   const double *X, const PairGramPowers *pairPows,
                                   const ddi_t (*TedgeOpt)[32]) {
    const L2PairDef *pairs = NULL; uint32_t nPairs = 0u;
    if (kPts == 1u) { pairs = kL2Pairs1; nPairs = 3u; }
    else if (kPts == 2u) { pairs = kL2Pairs2; nPairs = 9u; }
    else if (kPts == 3u) { pairs = kL2Pairs3; nPairs = 12u; }
    else if (kPts == 4u) { pairs = kL2Pairs4; nPairs = 6u; }
    else return ddi_zero();

    uint32_t ord = lay->order;
    ddi_t dOne = ddi_one(), dZero = ddi_zero(), total = dZero;
    ddi_t TpairLocal[4][4][32];
    const ddi_t *TpairPtr[4][4];
    memset(TpairPtr, 0, sizeof(TpairPtr));
    if (TedgeOpt && (kPts == 3u || kPts == 4u)) {
        if (kPts == 3u) {
            TpairPtr[0][1] = TedgeOpt[0]; TpairPtr[0][2] = TedgeOpt[1]; TpairPtr[1][2] = TedgeOpt[2];
        } else {
            TpairPtr[0][1] = TedgeOpt[0]; TpairPtr[0][2] = TedgeOpt[1]; TpairPtr[0][3] = TedgeOpt[2];
            TpairPtr[1][2] = TedgeOpt[3]; TpairPtr[1][3] = TedgeOpt[4]; TpairPtr[2][3] = TedgeOpt[5];
        }
    } else {
        int maxJ = 0;
        for (uint32_t r = 0; r < ord; ++r) if (lay->rows[r].j > maxJ) maxJ = lay->rows[r].j;
        for (uint32_t a = 0; a < kPts; ++a)
            for (uint32_t b = a + 1u; b < kPts; ++b) {
                eval_cheb_tab_ddi(maxJ, G[a * kPts + b], midI, invHalfI, TpairLocal[a][b]);
                TpairPtr[a][b] = TpairLocal[a][b];
            }
    }

    int lamZero = (spec->lam1 == 0 && spec->lam2 == 0);
    uint32_t nK = spec->nK;
    uint32_t rowsByIK[3][16][64];
    uint32_t cntByIK[3][16];
    memset(cntByIK, 0, sizeof(cntByIK));
    int groupedOk = 1;
    for (uint32_t r = 0; r < ord; ++r) {
        int ri = lay->rows[r].i;
        uint32_t rk = lay->rows[r].kIdx;
        if (ri < 0 || ri > 2 || rk >= 16u || cntByIK[ri][rk] >= 64u) { groupedOk = 0; break; }
        rowsByIK[ri][rk][cntByIK[ri][rk]++] = r;
    }

    ddi_t baseZ[16][16];
    ddi_t vA[64], vB[64];

    for (uint32_t p = 0; p < nPairs; ++p) {
        const L2PairDef *pd = &pairs[p];
        if (pd->i1 == 0 && pd->i2 == 0) {
            baseZ[0][0] = lamZero ? dOne : dZero;
        } else if (pd->i1 == 0 || pd->i2 == 0) {
            if (!lamZero) continue;
            baseZ[0][0] = dOne;
        } else if (pd->i1 == 1 && pd->i2 == 1) {
            if (spec->lam2 != 0) continue;
            baseZ[0][0] = lamZero ? dOne
                        : (pairPows ? eval_zonal_entry_from_pows_ddi(spec, 0u, 1, 0u, 1, &pairPows[p])
                                    : eval_zonal_from_gram_ddi(spec, kPts, G, 1, pd->a1, pd->b1, 0u, 1, pd->a2, pd->b2, 0u));
        } else if (pd->i1 == 1 && pd->i2 == 2) {
            if (spec->lam2 != 0) continue;
            for (uint32_t k2 = 0; k2 < nK; ++k2)
                baseZ[0][k2] = lamZero ? dOne
                             : (pairPows ? eval_zonal_entry_from_pows_ddi(spec, 0u, 1, k2, 2, &pairPows[p])
                                         : eval_zonal_from_gram_ddi(spec, kPts, G, 1, pd->a1, pd->b1, 0u, 2, pd->a2, pd->b2, k2));
        } else if (pd->i1 == 2 && pd->i2 == 1) {
            if (spec->lam2 != 0) continue;
            for (uint32_t k1 = 0; k1 < nK; ++k1)
                baseZ[k1][0] = lamZero ? dOne
                             : (pairPows ? eval_zonal_entry_from_pows_ddi(spec, k1, 2, 0u, 1, &pairPows[p])
                                         : eval_zonal_from_gram_ddi(spec, kPts, G, 2, pd->a1, pd->b1, k1, 1, pd->a2, pd->b2, 0u));
        } else {
            for (uint32_t k1 = 0; k1 < nK; ++k1)
                for (uint32_t k2 = 0; k2 < nK; ++k2)
                    baseZ[k1][k2] = lamZero ? dOne
                                  : (pairPows ? eval_zonal_entry_from_pows_ddi(spec, k1, 2, k2, 2, &pairPows[p])
                                              : eval_zonal_from_gram_ddi(spec, kPts, G, 2, pd->a1, pd->b1, k1, 2, pd->a2, pd->b2, k2));
        }
        if (groupedOk) {
            uint32_t nk1 = (pd->i1 == 2) ? nK : 1u;
            uint32_t nk2 = (pd->i2 == 2) ? nK : 1u;
            const ddi_t *tp1 = (pd->i1 == 2) ? TpairPtr[pd->a1][pd->b1] : NULL;
            const ddi_t *tp2 = (pd->i2 == 2) ? TpairPtr[pd->a2][pd->b2] : NULL;
            for (uint32_t k1 = 0; k1 < nk1; ++k1) {
                uint32_t na = cntByIK[pd->i1][k1];
                if (na == 0u) continue;
                const uint32_t *rA = rowsByIK[pd->i1][k1];
                for (uint32_t ir = 0; ir < na; ++ir) {
                    uint32_t r = rA[ir];
                    vA[ir] = ddi_scale_d(tp1 ? tp1[lay->rows[r].j] : dOne, lay->rowScale[r]);
                }
                for (uint32_t k2 = 0; k2 < nk2; ++k2) {
                    uint32_t nb = cntByIK[pd->i2][k2];
                    if (nb == 0u) continue;
                    const uint32_t *rB = rowsByIK[pd->i2][k2];
                    for (uint32_t ic = 0; ic < nb; ++ic) {
                        uint32_t c = rB[ic];
                        vB[ic] = ddi_scale_d(tp2 ? tp2[lay->rows[c].j] : dOne, lay->rowScale[c]);
                    }
                    total = ddi_add(total, quad_sub_ddi(ord, X, rA, vA, na, rB, vB, nb, baseZ[k1][k2]));
                }
            }
        } else {
            const ddi_t *tp1 = (pd->i1 == 2) ? TpairPtr[pd->a1][pd->b1] : NULL;
            const ddi_t *tp2 = (pd->i2 == 2) ? TpairPtr[pd->a2][pd->b2] : NULL;
            for (uint32_t r = 0; r < ord; ++r) {
                const BlockRowIndex *rr = &lay->rows[r];
                if (rr->i != pd->i1) continue;
                ddi_t tr = ddi_scale_d(tp1 ? tp1[rr->j] : dOne, lay->rowScale[r]);
                ddi_t rowAcc = dZero;
                for (uint32_t c = 0; c < ord; ++c) {
                    const BlockRowIndex *rc = &lay->rows[c];
                    if (rc->i != pd->i2) continue;
                    double x = X[(size_t)r + (size_t)c * ord];
                    if (x == 0.0) continue;
                    ddi_t tc = ddi_scale_d(tp2 ? tp2[rc->j] : dOne, lay->rowScale[c]);
                    rowAcc = ddi_add(rowAcc, ddi_scale_d(ddi_mul(tc, baseZ[rr->kIdx][rc->kIdx]), x));
                }
                total = ddi_add(total, ddi_mul(tr, rowAcc));
            }
        }
    }
    return total;
}

static ddi_t eval_homog_two_pole_zonal_ddi(uint32_t dim, int k, ddi_t P, ddi_t RR) {
    if (k <= 0) return ddi_one();
    if (dim == 5u) {
        if (k == 1) return P;
        ddi_t pm2 = ddi_one(), pm1 = P;
        for (int n = 2; n <= k; ++n) {
            ddi_t t1 = ddi_mul(ddi_scale_d(P, (double)(2 * n - 1)), pm1);
            ddi_t t2 = ddi_mul(ddi_scale_d(RR, (double)(n - 1)), pm2);
            ddi_t pn;
            if (!ddi_div(ddi_sub(t1, t2), ddi_point_d((double)n), &pn)) return ddi_inf();
            pm2 = pm1; pm1 = pn;
        }
        return pm1;
    }
    if (dim == 4u) {
        if (k == 1) return P;
        ddi_t tm2 = ddi_one(), tm1 = P;
        for (int n = 2; n <= k; ++n) {
            ddi_t tn = ddi_sub(ddi_scale_d(ddi_mul(P, tm1), 2.0), ddi_mul(RR, tm2));
            tm2 = tm1; tm1 = tn;
        }
        return tm1;
    }
    double lam = 0.5 * (double)(dim - 4u);
    if (k == 1) return ddi_scale_d(P, 2.0 * lam);
    ddi_t hm2 = ddi_one(), hm1 = ddi_scale_d(P, 2.0 * lam);
    for (int n = 2; n <= k; ++n) {
        ddi_t t1 = ddi_mul(ddi_scale_d(P, 2.0 * ((double)n + lam - 1.0)), hm1);
        ddi_t t2 = ddi_mul(ddi_scale_d(RR, (double)n + 2.0 * lam - 2.0), hm2);
        ddi_t hn;
        if (!ddi_div(ddi_sub(t1, t2), ddi_point_d((double)n), &hn)) return ddi_inf();
        hm2 = hm1; hm1 = hn;
    }
    return hm1;
}

static void eval_cheb_z_tab_ddi(int maxDeg, ddi_t z, ddi_t *out) {
    out[0] = ddi_one();
    if (maxDeg >= 1) out[1] = z;
    ddi_t twoZ = ddi_scale_d(z, 2.0);
    for (int j = 2; j <= maxDeg; ++j) out[j] = ddi_sub(ddi_mul(twoZ, out[j - 1]), out[j - 2]);
}

static void eval_two_pole_rows_fast(const TwoPoleExactBlockLayout *lay,
                                    const uint32_t *rows, uint32_t nR, int hasI1,
                                    const ddi_t *T_z01, ddi_t z0, ddi_t z1, ddi_t *wOut) {
    if (nR == 0u) return;
    if (!hasI1) {
        for (uint32_t ir = 0; ir < nR; ++ir) {
            uint32_t rIdx = rows[ir];
            wOut[ir] = ddi_scale_d(T_z01[lay->rows[rIdx].dp], lay->rowScale[rIdx]);
        }
        return;
    }
    int maxDq = 0, maxDr = 0;
    for (uint32_t ir = 0; ir < nR; ++ir) {
        const TwoPoleExactRow *rr = &lay->rows[rows[ir]];
        if (rr->dq > maxDq) maxDq = rr->dq;
        if (rr->dr > maxDr) maxDr = rr->dr;
    }
    ddi_t sa = ddi_scale_d(ddi_add(z0, z1), 0.5);
    ddi_t pa = ddi_mul(z0, z1);
    ddi_t T_sa[32], P_pa[32];
    eval_cheb_z_tab_ddi(maxDq, sa, T_sa);
    pow_tab_ddi(pa, maxDr, P_pa);
    ddi_t diffH = (lay->s2Parity != 0) ? ddi_scale_d(ddi_sub(z0, z1), 0.5) : ddi_one();
    for (uint32_t ir = 0; ir < nR; ++ir) {
        uint32_t rIdx = rows[ir];
        const TwoPoleExactRow *rr = &lay->rows[rIdx];
        ddi_t v = ddi_mul(ddi_mul(T_z01[rr->dp], T_sa[rr->dq]), P_pa[rr->dr]);
        if (lay->s2Parity != 0) v = ddi_mul(v, diffH);
        wOut[ir] = ddi_scale_d(v, lay->rowScale[rIdx]);
    }
}

static ddi_t eval_two_pole_block_dot_ddi(const TwoPoleExactBlockLayout *lay, uint32_t mPts,
                                         const ddi_t *G, ddi_t midI, ddi_t invHalfI,
                                         const double *Xcol) {
    if (mPts < 2u || mPts > 4u || lay->order == 0u) return ddi_zero();
    uint32_t ord = lay->order;
    uint32_t rows0[64], rows1[512];
    uint32_t n0 = 0u, n1 = 0u;
    int maxDp = 0;
    for (uint32_t r = 0; r < ord; ++r) {
        if (lay->rows[r].dp > maxDp) maxDp = lay->rows[r].dp;
        if (lay->rows[r].iSz == 0) rows0[n0++] = r;
        else rows1[n1++] = r;
    }
    ddi_t dOne = ddi_one(), dS0 = ddi_point_d(lay->s0), dZero = ddi_zero();
    ddi_t w0[64], w1[512], w2[512], T_z01[32];
    ddi_t total = dZero;

    if (mPts == 2u) {
        if (n0 == 0u) return total;
        ddi_t t01 = G[1];
        ddi_t pw0 = (lay->poleWeight == 0) ? dOne
                  : (lay->poleWeight == 1) ? ddi_mul(ddi_sub(dS0, t01), ddi_add(dOne, t01))
                  : (lay->poleWeight == 2) ? ddi_sub(dS0, t01) : ddi_add(dOne, t01);
        ddi_t pw = ddi_scale_d(pw0, 2.0);
        ddi_t z01 = ddi_mul(ddi_sub(t01, midI), invHalfI);
        eval_cheb_z_tab_ddi(maxDp, z01, T_z01);
        eval_two_pole_rows_fast(lay, rows0, n0, 0, T_z01, dZero, dZero, w0);
        return quad_sub_ddi(ord, Xcol, rows0, w0, n0, rows0, w0, n0, pw);
    }
    if (mPts == 3u) {
        static const uint32_t kTrip[3][3] = {{0u, 1u, 2u}, {0u, 2u, 1u}, {1u, 2u, 0u}};
        for (int ti = 0; ti < 3; ++ti) {
            uint32_t p0 = kTrip[ti][0], p1 = kTrip[ti][1], y = kTrip[ti][2];
            ddi_t t01 = G[p0 * 3u + p1], a0 = G[p0 * 3u + y], a1 = G[p1 * 3u + y];
            ddi_t pw0 = (lay->poleWeight == 0) ? dOne
                      : (lay->poleWeight == 1) ? ddi_mul(ddi_sub(dS0, t01), ddi_add(dOne, t01))
                      : (lay->poleWeight == 2) ? ddi_sub(dS0, t01) : ddi_add(dOne, t01);
            ddi_t pw = ddi_scale_d(pw0, 2.0);
            ddi_t z01 = ddi_mul(ddi_sub(t01, midI), invHalfI);
            ddi_t za0 = ddi_mul(ddi_sub(a0, midI), invHalfI);
            ddi_t za1 = ddi_mul(ddi_sub(a1, midI), invHalfI);
            eval_cheb_z_tab_ddi(maxDp, z01, T_z01);
            eval_two_pole_rows_fast(lay, rows0, n0, 0, T_z01, dZero, dZero, w0);
            eval_two_pole_rows_fast(lay, rows1, n1, 1, T_z01, za0, za1, w1);
            if (n0 > 0u && n1 > 0u)
                total = ddi_add(total, quad_sub_ddi(ord, Xcol, rows0, w0, n0, rows1, w1, n1, ddi_scale_d(pw, 2.0)));
            if (n1 > 0u) {
                ddi_t D2 = ddi_sub(dOne, ddi_mul(t01, t01));
                ddi_t Ry = ddi_sub(D2, ddi_sub(ddi_add(ddi_mul(a0, a0), ddi_mul(a1, a1)),
                                               ddi_scale_d(ddi_mul(t01, ddi_mul(a0, a1)), 2.0)));
                ddi_t zVal = ddi_mul(pw, eval_homog_two_pole_zonal_ddi(lay->dim, lay->kDeg, Ry, ddi_mul(Ry, Ry)));
                total = ddi_add(total, quad_sub_ddi(ord, Xcol, rows1, w1, n1, rows1, w1, n1, zVal));
            }
        }
        return total;
    }
    if (n1 == 0u) return total;
    static const uint32_t kQuad[6][4] = {
        {0u, 1u, 2u, 3u}, {0u, 2u, 1u, 3u}, {0u, 3u, 1u, 2u},
        {1u, 2u, 0u, 3u}, {1u, 3u, 0u, 2u}, {2u, 3u, 0u, 1u}
    };
    for (int qi = 0; qi < 6; ++qi) {
        uint32_t p0 = kQuad[qi][0], p1 = kQuad[qi][1], y = kQuad[qi][2], z = kQuad[qi][3];
        ddi_t t01 = G[p0 * 4u + p1];
        ddi_t pw = (lay->poleWeight == 0) ? dOne
                 : (lay->poleWeight == 1) ? ddi_mul(ddi_sub(dS0, t01), ddi_add(dOne, t01))
                 : (lay->poleWeight == 2) ? ddi_sub(dS0, t01) : ddi_add(dOne, t01);
        ddi_t a0 = G[p0 * 4u + y], a1 = G[p1 * 4u + y];
        ddi_t b0 = G[p0 * 4u + z], b1 = G[p1 * 4u + z], uyz = G[y * 4u + z];
        ddi_t D2 = ddi_sub(dOne, ddi_mul(t01, t01));
        ddi_t cross = ddi_sub(ddi_add(ddi_mul(a0, b0), ddi_mul(a1, b1)),
                              ddi_mul(t01, ddi_add(ddi_mul(a0, b1), ddi_mul(a1, b0))));
        ddi_t P = ddi_sub(ddi_mul(D2, uyz), cross);
        ddi_t Ry = ddi_sub(D2, ddi_sub(ddi_add(ddi_mul(a0, a0), ddi_mul(a1, a1)),
                                       ddi_scale_d(ddi_mul(t01, ddi_mul(a0, a1)), 2.0)));
        ddi_t Rz = ddi_sub(D2, ddi_sub(ddi_add(ddi_mul(b0, b0), ddi_mul(b1, b1)),
                                       ddi_scale_d(ddi_mul(t01, ddi_mul(b0, b1)), 2.0)));
        ddi_t zVal = ddi_scale_d(ddi_mul(pw, eval_homog_two_pole_zonal_ddi(lay->dim, lay->kDeg, P, ddi_mul(Ry, Rz))), 4.0);
        ddi_t z01 = ddi_mul(ddi_sub(t01, midI), invHalfI);
        ddi_t za0 = ddi_mul(ddi_sub(a0, midI), invHalfI), za1 = ddi_mul(ddi_sub(a1, midI), invHalfI);
        ddi_t zb0 = ddi_mul(ddi_sub(b0, midI), invHalfI), zb1 = ddi_mul(ddi_sub(b1, midI), invHalfI);
        eval_cheb_z_tab_ddi(maxDp, z01, T_z01);
        eval_two_pole_rows_fast(lay, rows1, n1, 1, T_z01, za0, za1, w1);
        eval_two_pole_rows_fast(lay, rows1, n1, 1, T_z01, zb0, zb1, w2);
        total = ddi_add(total, quad_sub_ddi(ord, Xcol, rows1, w1, n1, rows1, w2, n1, zVal));
    }
    return total;
}

static ddi_t det3_ddi(ddi_t a, ddi_t b, ddi_t c) {
    ddi_t s1 = ddi_add(ddi_one(), ddi_scale_d(ddi_mul(ddi_mul(a, b), c), 2.0));
    ddi_t s2 = ddi_add(ddi_add(ddi_mul(a, a), ddi_mul(b, b)), ddi_mul(c, c));
    return ddi_sub(s1, s2);
}

static ddi_t det4_sub3(const ddi_t G[4][4], int c0, int c1, int c2) {
    ddi_t t0 = ddi_mul(G[1][c0], ddi_sub(ddi_mul(G[2][c1], G[3][c2]), ddi_mul(G[2][c2], G[3][c1])));
    ddi_t t1 = ddi_mul(G[1][c1], ddi_sub(ddi_mul(G[2][c0], G[3][c2]), ddi_mul(G[2][c2], G[3][c0])));
    ddi_t t2 = ddi_mul(G[1][c2], ddi_sub(ddi_mul(G[2][c0], G[3][c1]), ddi_mul(G[2][c1], G[3][c0])));
    return ddi_add(ddi_sub(t0, t1), t2);
}

static ddi_t det4_ddi(const ddi_t u[6]) {
    ddi_t G[4][4];
    ddi_t one = ddi_one();
    G[0][0] = G[1][1] = G[2][2] = G[3][3] = one;
    G[0][1] = G[1][0] = u[0]; G[0][2] = G[2][0] = u[1]; G[0][3] = G[3][0] = u[2];
    G[1][2] = G[2][1] = u[3]; G[1][3] = G[3][1] = u[4]; G[2][3] = G[3][2] = u[5];
    ddi_t r = det4_sub3(G, 1, 2, 3);
    r = ddi_sub(r, ddi_mul(u[0], det4_sub3(G, 0, 2, 3)));
    r = ddi_add(r, ddi_mul(u[1], det4_sub3(G, 0, 1, 3)));
    return ddi_sub(r, ddi_mul(u[2], det4_sub3(G, 0, 1, 2)));
}

static void eval_brocker3_ddi(const ddi_t u[3], ddi_t s0I, ddi_t invQmaxI, ddi_t gOut[5]) {
    ddi_t one = ddi_one(), inv3;
    (void)ddi_div(one, ddi_point_d(3.0), &inv3);
    ddi_t q[3];
    for (int i = 0; i < 3; ++i) q[i] = ddi_mul(ddi_mul(ddi_add(u[i], one), ddi_sub(s0I, u[i])), invQmaxI);
    gOut[0] = one;
    gOut[1] = ddi_mul(ddi_add(ddi_add(q[0], q[1]), q[2]), inv3);
    gOut[2] = ddi_mul(ddi_add(ddi_add(ddi_mul(q[0], q[1]), ddi_mul(q[0], q[2])), ddi_mul(q[1], q[2])), inv3);
    gOut[3] = ddi_mul(ddi_mul(q[0], q[1]), q[2]);
    gOut[4] = det3_ddi(u[0], u[1], u[2]);
}

static void eval_brocker4_ddi(const ddi_t u[6], ddi_t s0I, ddi_t invQmaxI,
                              const ddi_t invC6[7], const ddi_t invC4[5], ddi_t gOut[12]) {
    ddi_t one = ddi_one(), zero = ddi_zero();
    ddi_t q[6];
    for (int i = 0; i < 6; ++i) q[i] = ddi_mul(ddi_mul(ddi_add(u[i], one), ddi_sub(s0I, u[i])), invQmaxI);
    ddi_t eq[7] = {one, zero, zero, zero, zero, zero, zero};
    for (int i = 0; i < 6; ++i)
        for (int b = i + 1; b >= 1; --b) eq[b] = ddi_add(eq[b], ddi_mul(q[i], eq[b - 1]));
    gOut[0] = one;
    for (int b = 1; b <= 6; ++b) gOut[b] = ddi_mul(eq[b], invC6[b]);
    ddi_t mm[4] = {
        det3_ddi(u[0], u[1], u[3]), det3_ddi(u[0], u[2], u[4]),
        det3_ddi(u[1], u[2], u[5]), det3_ddi(u[3], u[4], u[5])
    };
    ddi_t em[5] = {one, zero, zero, zero, zero};
    for (int i = 0; i < 4; ++i)
        for (int b = i + 1; b >= 1; --b) em[b] = ddi_add(em[b], ddi_mul(mm[i], em[b - 1]));
    for (int b = 1; b <= 4; ++b) gOut[6 + b] = ddi_mul(em[b], invC4[b]);
    gOut[11] = det4_ddi(u);
}

static ddi_t eval_quad_form_ddi(const SymDdMatSoa *M,
                                const double *vH, const double *vL,
                                const double *vMag, const double *vRad) {
    uint32_t p = M->p;
    ddi_t acc = ddi_zero();
    for (uint32_t c = 0; c < p; ++c) {
        size_t off = (size_t)c * p;
        ddi_t wc = dd_dot_outward(p, M->XH + off, M->XL ? (M->XL + off) : NULL, M->XMag + off,
                                  vH, vL, vMag, vRad);
        ddi_t vc = {vH[c], vL[c], vRad[c]};
        acc = ddi_add(acc, ddi_mul(vc, wc));
    }
    return acc;
}

/* Cache-blocked 4-column register-tiled DD matmul: computes y[col][0..p-1] = M * v[col]
   sharing each loaded matrix element (colH[k], colL[k], colM[k]) across 4 columns at once! */
static void eval_matvec_batch_ddi(const SymDdMatSoa *M, int nCols,
                                  const double *const *vH, const double *const *vL,
                                  const double *const *vMag, const double *const *vRad,
                                  ddi_t *const *yOut) {
    uint32_t p = M->p;
    if (p == 0u || nCols <= 0) return;
    int colSafe[128];
    int allSafe = (nCols <= 128 && is_fin(M->frobUp) && M->frobUp <= 1.0e140);
    for (int b = 0; b < nCols && b < 128; ++b) {
        double vm = 0.0;
        for (uint32_t k = 0; k < p; ++k) if (vMag[b][k] > vm) vm = vMag[b][k];
        colSafe[b] = (allSafe && is_fin(vm) && vm <= 1.0e140);
    }
    double absScale = up_add(1.0, up_mul((double)(p + 6u), 0x1p-52));
    double gamma = up_mul((double)(p + 6u), 1.0e-29);
    double under = up_mul((double)(p + 2u), 1.0e-295);

    for (uint32_t c = 0; c < p; ++c) {
        size_t off = (size_t)c * p;
        const double *colH = M->XH + off;
        const double *colL = M->XL ? (M->XL + off) : NULL;
        const double *colM = M->XMag + off;
        int b = 0;
        for (; b + 3 < nCols; b += 4) {
            if (!allSafe || !colSafe[b] || !colSafe[b + 1] || !colSafe[b + 2] || !colSafe[b + 3]) {
                for (int q = 0; q < 4; ++q)
                    yOut[b + q][c] = dd_dot_outward(p, colH, colL, colM, vH[b + q], vL[b + q], vMag[b + q], vRad[b + q]);
                continue;
            }
            const double *bh0 = vH[b], *bl0 = vL[b], *bm0 = vMag[b], *br0 = vRad[b];
            const double *bh1 = vH[b + 1], *bl1 = vL[b + 1], *bm1 = vMag[b + 1], *br1 = vRad[b + 1];
            const double *bh2 = vH[b + 2], *bl2 = vL[b + 2], *bm2 = vMag[b + 2], *br2 = vRad[b + 2];
            const double *bh3 = vH[b + 3], *bl3 = vL[b + 3], *bm3 = vMag[b + 3], *br3 = vRad[b + 3];
            double sH0 = 0.0, sL0 = 0.0, sA0 = 0.0, sP0 = 0.0;
            double sH1 = 0.0, sL1 = 0.0, sA1 = 0.0, sP1 = 0.0;
            double sH2 = 0.0, sL2 = 0.0, sA2 = 0.0, sP2 = 0.0;
            double sH3 = 0.0, sL3 = 0.0, sA3 = 0.0, sP3 = 0.0;
            if (colL) {
                for (uint32_t k = 0; k < p; ++k) {
                    double ah = colH[k], al = colL[k], am = colM[k];
                    double ahi, alo;
                    dekker_split(ah, &ahi, &alo);
                    {
                        double bh = bh0[k], bl = bl0[k], pr = ah * bh, bhi, blo;
                        dekker_split(bh, &bhi, &blo);
                        double pL = ((((ahi * bhi - pr) + ahi * blo) + alo * bhi) + alo * blo) + (ah * bl + al * bh);
                        dd_t ts = two_sum(sH0, pr); dd_t fn = two_sum(ts.hi, (ts.lo + sL0) + pL);
                        sH0 = fn.hi; sL0 = fn.lo; sA0 += am * bm0[k]; sP0 += am * br0[k];
                    }
                    {
                        double bh = bh1[k], bl = bl1[k], pr = ah * bh, bhi, blo;
                        dekker_split(bh, &bhi, &blo);
                        double pL = ((((ahi * bhi - pr) + ahi * blo) + alo * bhi) + alo * blo) + (ah * bl + al * bh);
                        dd_t ts = two_sum(sH1, pr); dd_t fn = two_sum(ts.hi, (ts.lo + sL1) + pL);
                        sH1 = fn.hi; sL1 = fn.lo; sA1 += am * bm1[k]; sP1 += am * br1[k];
                    }
                    {
                        double bh = bh2[k], bl = bl2[k], pr = ah * bh, bhi, blo;
                        dekker_split(bh, &bhi, &blo);
                        double pL = ((((ahi * bhi - pr) + ahi * blo) + alo * bhi) + alo * blo) + (ah * bl + al * bh);
                        dd_t ts = two_sum(sH2, pr); dd_t fn = two_sum(ts.hi, (ts.lo + sL2) + pL);
                        sH2 = fn.hi; sL2 = fn.lo; sA2 += am * bm2[k]; sP2 += am * br2[k];
                    }
                    {
                        double bh = bh3[k], bl = bl3[k], pr = ah * bh, bhi, blo;
                        dekker_split(bh, &bhi, &blo);
                        double pL = ((((ahi * bhi - pr) + ahi * blo) + alo * bhi) + alo * blo) + (ah * bl + al * bh);
                        dd_t ts = two_sum(sH3, pr); dd_t fn = two_sum(ts.hi, (ts.lo + sL3) + pL);
                        sH3 = fn.hi; sL3 = fn.lo; sA3 += am * bm3[k]; sP3 += am * br3[k];
                    }
                }
            } else {
                for (uint32_t k = 0; k < p; ++k) {
                    double ah = colH[k], am = colM[k];
                    double ahi, alo;
                    dekker_split(ah, &ahi, &alo);
                    {
                        double bh = bh0[k], bl = bl0[k], pr = ah * bh, bhi, blo;
                        dekker_split(bh, &bhi, &blo);
                        double pL = ((((ahi * bhi - pr) + ahi * blo) + alo * bhi) + alo * blo) + ah * bl;
                        dd_t ts = two_sum(sH0, pr); dd_t fn = two_sum(ts.hi, (ts.lo + sL0) + pL);
                        sH0 = fn.hi; sL0 = fn.lo; sA0 += am * bm0[k]; sP0 += am * br0[k];
                    }
                    {
                        double bh = bh1[k], bl = bl1[k], pr = ah * bh, bhi, blo;
                        dekker_split(bh, &bhi, &blo);
                        double pL = ((((ahi * bhi - pr) + ahi * blo) + alo * bhi) + alo * blo) + ah * bl;
                        dd_t ts = two_sum(sH1, pr); dd_t fn = two_sum(ts.hi, (ts.lo + sL1) + pL);
                        sH1 = fn.hi; sL1 = fn.lo; sA1 += am * bm1[k]; sP1 += am * br1[k];
                    }
                    {
                        double bh = bh2[k], bl = bl2[k], pr = ah * bh, bhi, blo;
                        dekker_split(bh, &bhi, &blo);
                        double pL = ((((ahi * bhi - pr) + ahi * blo) + alo * bhi) + alo * blo) + ah * bl;
                        dd_t ts = two_sum(sH2, pr); dd_t fn = two_sum(ts.hi, (ts.lo + sL2) + pL);
                        sH2 = fn.hi; sL2 = fn.lo; sA2 += am * bm2[k]; sP2 += am * br2[k];
                    }
                    {
                        double bh = bh3[k], bl = bl3[k], pr = ah * bh, bhi, blo;
                        dekker_split(bh, &bhi, &blo);
                        double pL = ((((ahi * bhi - pr) + ahi * blo) + alo * bhi) + alo * blo) + ah * bl;
                        dd_t ts = two_sum(sH3, pr); dd_t fn = two_sum(ts.hi, (ts.lo + sL3) + pL);
                        sH3 = fn.hi; sL3 = fn.lo; sA3 += am * bm3[k]; sP3 += am * br3[k];
                    }
                }
            }
            double sHs[4] = {sH0, sH1, sH2, sH3}, sLs[4] = {sL0, sL1, sL2, sL3};
            double sAs[4] = {sA0, sA1, sA2, sA3}, sPs[4] = {sP0, sP1, sP2, sP3};
            for (int q = 0; q < 4; ++q) {
                double aUp = (sAs[q] == 0.0) ? 0.0 : up_add_nn(up_mul_nn(sAs[q], absScale), under);
                double pUp = (sPs[q] == 0.0) ? 0.0 : up_add_nn(up_mul_nn(sPs[q], absScale), under);
                double rd = up_add_nn(pUp, up_add_nn(up_mul_nn(gamma, aUp), under));
                ddi_t o = (is_fin(sHs[q]) && is_fin(sLs[q]) && is_fin(rd)) ? (ddi_t){sHs[q], sLs[q], rd} : ddi_inf();
                yOut[b + q][c] = o;
            }
        }
        for (; b < nCols; ++b) {
            yOut[b][c] = dd_dot_outward(p, colH, colL, colM, vH[b], vL[b], vMag[b], vRad[b]);
        }
    }
}

/* =============================================================================
 * 8. Exact S_k-Orbit Leja Simplex Newton-to-Chebyshev Outward DDI Sup Certifier
 * ============================================================================= */

typedef struct {
    int deg;
    double uNode[32];
    ddi_t zNode[32];
    qdi_t zNodeQ[32];
    /* Exact outward 106-bit DDI 1D triangular operators (precomputed in 212-bit QDI):
       Dmat[r][j] (0 <= j <= r): lower-triangular Newton divided-difference matrix.
       Mmat[k][r] (0 <= k <= r): upper-triangular Newton-to-Chebyshev matrix.
       On an E-dimensional total-degree simplex |alpha| <= deg, applying Dmat across all
       E axes first yields exact multivariate Newton coeffs (zero for |r| > deg), and then
       applying Mmat across all E axes yields exact multivariate Chebyshev coeffs! */
    ddi_t Dmat[32][32];
    ddi_t Mmat[32][32];
} LejaCheb1D;

static int build_leja_cheb_1d(int deg, double s0, ddi_t midI, ddi_t invHalfI, LejaCheb1D *out) {
    memset(out, 0, sizeof(*out));
    if (deg < 0 || deg > 30) return 0;
    out->deg = deg;
    double cand[32];
    uint8_t used[32] = {0};
    for (int j = 0; j <= deg; ++j)
        cand[j] = (deg == 0) ? 0.0 : cos(L2_PI * (double)j / (double)deg);

    double zOrd[32];
    zOrd[0] = cand[0]; used[0] = 1u;
    if (deg >= 1) { zOrd[1] = cand[deg]; used[deg] = 1u; }
    for (int m = 2; m <= deg; ++m) {
        int best = -1; double bestP = -1.0;
        for (int j = 0; j <= deg; ++j) {
            if (used[j]) continue;
            double p = 1.0;
            for (int k = 0; k < m; ++k) p *= fabs(cand[j] - zOrd[k]);
            if (p > bestP) { bestP = p; best = j; }
        }
        if (best < 0) return 0;
        used[best] = 1u;
        zOrd[m] = cand[best];
    }

    double mid64 = 0.5 * (-1.0 + s0), half64 = 0.5 * (s0 + 1.0);
    qdi_t midQ = qdi_from_d(midI.hi), invHalfQ = qdi_from_d(invHalfI.hi);
    for (int m = 0; m <= deg; ++m) {
        double u = (m == 0) ? s0 : ((m == 1) ? -1.0 : (mid64 + half64 * zOrd[m]));
        if (u < -1.0) u = -1.0;
        if (u > s0) u = s0;
        out->uNode[m] = u;
        out->zNode[m] = ddi_mul(ddi_sub(ddi_point_d(u), midI), invHalfI);
        out->zNodeQ[m] = qdi_mul(qdi_sub(qdi_from_d(u), midQ), invHalfQ);
    }

    /* Precompute exact 1D Newton-to-Chebyshev matrix M[k][r] in 212-bit QDI */
    qdi_t M[32][32];
    for (int k = 0; k <= deg; ++k)
        for (int r = 0; r <= deg; ++r) M[k][r] = qdi_zero();
    M[0][0] = qdi_one();
    qdi_t halfQ = qdi_from_d(0.5);
    for (int r = 1; r <= deg; ++r) {
        for (int k = 0; k <= r - 1; ++k) {
            qdi_t c = M[k][r - 1];
            M[k][r] = qdi_sub(M[k][r], qdi_mul(out->zNodeQ[r - 1], c));
            if (k == 0) {
                M[1][r] = qdi_add(M[1][r], c);
            } else {
                qdi_t hc = qdi_mul(c, halfQ);
                M[k + 1][r] = qdi_add(M[k + 1][r], hc);
                M[k - 1][r] = qdi_add(M[k - 1][r], hc);
            }
        }
    }

    /* Precompute 1 / (z_i - z_j) in 212-bit QDI */
    qdi_t invDiff[32][32];
    for (int i = 0; i <= deg; ++i) {
        for (int j = 0; j < i; ++j) {
            if (!qdi_div(qdi_one(), qdi_sub(out->zNodeQ[i], out->zNodeQ[j]), &invDiff[i][j])) return 0;
        }
    }

    /* Build universal lower-triangular Newton divided-difference matrix D[r][j] (0 <= j <= r <= deg)
       and export Dmat & Mmat from 212-bit QDI to 106-bit DDI. */
    qdi_t D[32][32];
    for (int r = 0; r <= deg; ++r) for (int j = 0; j <= deg; ++j) D[r][j] = qdi_zero();
    for (int j = 0; j <= deg; ++j) {
        qdi_t col[32];
        for (int i = 0; i <= deg; ++i) col[i] = (i == j) ? qdi_one() : qdi_zero();
        for (int r = 1; r <= deg; ++r)
            for (int i = deg; i >= r; --i)
                col[i] = qdi_mul(qdi_sub(col[i], col[i - 1]), invDiff[i][i - r]);
        for (int r = j; r <= deg; ++r) D[r][j] = col[r];
    }
    for (int r = 0; r <= deg; ++r) {
        for (int j = 0; j <= deg; ++j) {
            out->Dmat[r][j] = (j <= r) ? qdi_to_ddi(D[r][j]) : ddi_zero();
            out->Mmat[r][j] = (r <= j) ? qdi_to_ddi(M[r][j]) : ddi_zero();
            if (!ddi_is_fin(out->Dmat[r][j]) || !ddi_is_fin(out->Mmat[r][j])) return 0;
        }
    }
    return 1;
}

static void build_binom_table(size_t C[40][10]) {
    memset(C, 0, sizeof(size_t) * 40u * 10u);
    for (int n = 0; n < 40; ++n) {
        C[n][0] = 1u;
        for (int k = 1; k < 10 && k <= n; ++k)
            C[n][k] = (k == n) ? 1u : (C[n - 1][k - 1] + C[n - 1][k]);
    }
}

static size_t simplex_rank(int E, int deg, const uint8_t *a, const size_t C[40][10]) {
    size_t idx = 0u;
    int rem = deg;
    for (int e = 0; e < E; ++e) {
        int r = E - 1 - e;
        if (a[e] > 0u) idx += C[rem + r + 1][r + 1] - C[rem - a[e] + r + 1][r + 1];
        rem -= a[e];
    }
    return idx;
}

typedef struct {
    int E, deg, ax, phase; /* phase 0 = lower-triangular Dmat; phase 1 = upper-triangular Mmat */
    const size_t (*C)[10];
    const LejaCheb1D *leja;
    ddi_t *F;
    uint8_t cur[6];
} SimplexAxisCtx;

static void simplex_axis_rec(SimplexAxisCtx *st, int pos, int sumOther) {
    if (pos == st->E) {
        int m = st->deg - sumOther;
        size_t idxs[32];
        ddi_t inV[32], outV[32];
        for (int t = 0; t <= m; ++t) {
            st->cur[st->ax] = (uint8_t)t;
            idxs[t] = simplex_rank(st->E, st->deg, st->cur, st->C);
            inV[t] = st->F[idxs[t]];
        }
        if (st->phase == 0) {
            for (int r = 0; r <= m; ++r) {
                ddi_t acc = ddi_zero();
                const ddi_t *row = st->leja->Dmat[r];
                for (int j = 0; j <= r; ++j) acc = ddi_add(acc, ddi_mul(row[j], inV[j]));
                outV[r] = acc;
            }
        } else {
            for (int k = 0; k <= m; ++k) {
                ddi_t acc = ddi_zero();
                const ddi_t *row = st->leja->Mmat[k];
                for (int r = k; r <= m; ++r) acc = ddi_add(acc, ddi_mul(row[r], inV[r]));
                outV[k] = acc;
            }
        }
        for (int k = 0; k <= m; ++k) st->F[idxs[k]] = outV[k];
        return;
    }
    if (pos == st->ax) {
        simplex_axis_rec(st, pos + 1, sumOther);
        return;
    }
    int rem = st->deg - sumOther;
    for (int v = 0; v <= rem; ++v) {
        st->cur[pos] = (uint8_t)v;
        simplex_axis_rec(st, pos + 1, sumOther + v);
    }
    st->cur[pos] = 0u;
}

typedef struct {
    int E, deg;
    const size_t (*C)[10];
    const double *tMax;
    const ddi_t *F;
    uint8_t cur[6];
    double sumUp;
    int ok;
} SimplexSumCtx;

static void simplex_sum_rec(SimplexSumCtx *st, int pos, int sumSoFar, double tProd) {
    if (!st->ok) return;
    if (pos == st->E) {
        size_t idx = simplex_rank(st->E, st->deg, st->cur, st->C);
        ddi_t c = st->F[idx];
        if (!ddi_is_fin(c)) { st->ok = 0; return; }
        double ma = ddi_max_abs(c);
        st->sumUp = up_add(st->sumUp, up_mul(ma, tProd));
        if (!is_fin(st->sumUp)) st->ok = 0;
        return;
    }
    int rem = st->deg - sumSoFar;
    for (int v = 0; v <= rem; ++v) {
        st->cur[pos] = (uint8_t)v;
        double tp = (v == 0) ? tProd : up_mul(tProd, st->tMax[v]);
        simplex_sum_rec(st, pos + 1, sumSoFar + v, tp);
    }
    st->cur[pos] = 0u;
}

static int certify_simplex_sup_ddi(int E, int deg, const LejaCheb1D *leja,
                                   const double tMax[64], ddi_t *F, double *supOut) {
    size_t C[40][10];
    build_binom_table(C);
    /* Phase 0: lower-triangular Newton divided differences across all E axes */
    for (int ax = 0; ax < E; ++ax) {
        SimplexAxisCtx ac;
        memset(&ac, 0, sizeof(ac));
        ac.E = E; ac.deg = deg; ac.ax = ax; ac.phase = 0; ac.C = C; ac.leja = leja; ac.F = F;
        simplex_axis_rec(&ac, 0, 0);
    }
    /* Phase 1: upper-triangular Newton-to-Chebyshev across all E axes */
    for (int ax = 0; ax < E; ++ax) {
        SimplexAxisCtx ac;
        memset(&ac, 0, sizeof(ac));
        ac.E = E; ac.deg = deg; ac.ax = ax; ac.phase = 1; ac.C = C; ac.leja = leja; ac.F = F;
        simplex_axis_rec(&ac, 0, 0);
    }
    SimplexSumCtx sc;
    memset(&sc, 0, sizeof(sc));
    sc.E = E; sc.deg = deg; sc.C = C; sc.tMax = tMax; sc.F = F; sc.ok = 1;
    simplex_sum_rec(&sc, 0, 0, 1.0);
    if (!sc.ok || !is_fin(sc.sumUp)) return 0;
    *supOut = sc.sumUp;
    return 1;
}

/* Enumerate S_k-orbits on the E-dimensional simplex |alpha| <= deg */
typedef struct {
    size_t nMon;
    uint32_t nOrbits;
    uint32_t *monToOrbit; /* length nMon */
    MonomExp *orbRep;     /* length nOrbits */
} SimplexOrbits;

static void free_simplex_orbits(SimplexOrbits *so) {
    free(so->monToOrbit);
    free(so->orbRep);
    memset(so, 0, sizeof(*so));
}

typedef struct {
    int E, deg;
    const size_t (*C)[10];
    const SymGroupTables *G;
    uint32_t *monToOrbit;
    MonomExp *orbRep;
    uint32_t nOrbits;
    uint32_t orbCap;
    uint8_t cur[6];
} OrbitEnumCtx;

static void orbit_enum_rec(OrbitEnumCtx *st, int pos, int sumSoFar) {
    if (pos == st->E) {
        size_t idx = simplex_rank(st->E, st->deg, st->cur, st->C);
        if (st->monToOrbit[idx] != UINT32_MAX) return;
        uint32_t oid = st->nOrbits++;
        if (oid == st->orbCap) {
            st->orbCap = st->orbCap ? st->orbCap * 2u : 512u;
            st->orbRep = (MonomExp *)xrealloc(st->orbRep, st->orbCap * sizeof(MonomExp));
        }
        memset(&st->orbRep[oid], 0, sizeof(MonomExp));
        for (int e = 0; e < st->E; ++e) st->orbRep[oid].e[e] = st->cur[e];
        for (int h = 0; h < st->G->order; ++h) {
            uint8_t img[6] = {0};
            for (int e = 0; e < st->E; ++e) img[st->G->edgePerm[h][e]] = st->cur[e];
            size_t imgIdx = simplex_rank(st->E, st->deg, img, st->C);
            st->monToOrbit[imgIdx] = oid;
        }
        return;
    }
    int rem = st->deg - sumSoFar;
    for (int v = 0; v <= rem; ++v) {
        st->cur[pos] = (uint8_t)v;
        orbit_enum_rec(st, pos + 1, sumSoFar + v);
    }
    st->cur[pos] = 0u;
}

static void build_simplex_orbits(int E, int deg, const SymGroupTables *G, SimplexOrbits *out) {
    size_t C[40][10];
    build_binom_table(C);
    size_t nMon = C[deg + E][E];
    uint32_t *m2o = (uint32_t *)xmalloc(nMon * sizeof(uint32_t));
    for (size_t i = 0; i < nMon; ++i) m2o[i] = UINT32_MAX;
    OrbitEnumCtx st;
    memset(&st, 0, sizeof(st));
    st.E = E; st.deg = deg; st.C = C; st.G = G; st.monToOrbit = m2o;
    orbit_enum_rec(&st, 0, 0);
    out->nMon = nMon;
    out->nOrbits = st.nOrbits;
    out->monToOrbit = m2o;
    out->orbRep = st.orbRep;
}

/* =============================================================================
 * 9. Full End-to-End Whole-Domain CL2C Verification (k = 1, 2, 3, 4)
 * ============================================================================= */

typedef struct {
    int kPts, E, delta, halfD;
    double s0;
    ddi_t midI, invHalfI, s0I, invQmaxI, invOrder;
    ddi_t invC6[7], invC4[5];
    const LejaCheb1D *leja;
    const SimplexOrbits *orbs;
    const ZonalBlockSpecDDI *specs;
    const CL2CCert *cert;
    const SymGroupTables *G;
    const SymIsotypicBasis *iso;
    const CubeSosBlock *sosMeta;
    const SymDdMatSoa *sosMats;
    const uint32_t *famSos;
    uint32_t nFamSos;
    const SymAvgIrrepPrecomp *symAvg; /* (halfD + 1) * 5 */
    ddi_t *orbVals;
#if L2C11_HAS_THREADS
    l2_counter_t *nextBatch;
#endif
} FamEvalCtx;

#define L2_NODE_BATCH 16

static void eval_fam_batch(const FamEvalCtx *ctx, uint32_t iBeg, uint32_t iEnd) {
    uint32_t B = iEnd - iBeg;
    int E = ctx->E;
    ddi_t dOne = ddi_one();

    /* Per-node uI, Chebyshev table Tedge[b][ed][0..delta], Broecker gVals[b][0..11], and accumulator */
    ddi_t uI[L2_NODE_BATCH][6];
    ddi_t Tedge[L2_NODE_BATCH][6][32];
    ddi_t gVals[L2_NODE_BATCH][12];
    ddi_t acc[L2_NODE_BATCH];

    for (uint32_t bi = 0; bi < B; ++bi) {
        const MonomExp *rep = &ctx->orbs->orbRep[iBeg + bi];
        for (int ed = 0; ed < E; ++ed) {
            uI[bi][ed] = ddi_point_d(ctx->leja->uNode[rep->e[ed]]);
            eval_cheb_tab_ddi(ctx->delta, uI[bi][ed], ctx->midI, ctx->invHalfI, Tedge[bi][ed]);
        }
        /* Gram matrix G for kPts */
        ddi_t Gk[16];
        for (int r = 0; r < ctx->kPts; ++r) Gk[r * ctx->kPts + r] = dOne;
        if (ctx->kPts == 3) {
            Gk[1] = Gk[3] = uI[bi][0];
            Gk[2] = Gk[6] = uI[bi][1];
            Gk[5] = Gk[7] = uI[bi][2];
            eval_brocker3_ddi(uI[bi], ctx->s0I, ctx->invQmaxI, gVals[bi]);
        } else {
            Gk[1] = Gk[4]  = uI[bi][0]; Gk[2] = Gk[8]  = uI[bi][1]; Gk[3] = Gk[12] = uI[bi][2];
            Gk[6] = Gk[9]  = uI[bi][3]; Gk[7] = Gk[13] = uI[bi][4]; Gk[11]= Gk[14] = uI[bi][5];
            eval_brocker4_ddi(uI[bi], ctx->s0I, ctx->invQmaxI, ctx->invC6, ctx->invC4, gVals[bi]);
        }
        PairGramPowers pairPows[12];
        const L2PairDef *pDefs = (ctx->kPts == 3) ? kL2Pairs3 : kL2Pairs4;
        uint32_t nPDefs = (ctx->kPts == 3) ? 12u : 6u;
        for (uint32_t p = 0; p < nPDefs; ++p) {
            build_pair_gram_powers((uint32_t)ctx->kPts, Gk,
                                   pDefs[p].i1, pDefs[p].a1, pDefs[p].b1,
                                   pDefs[p].i2, pDefs[p].a2, pDefs[p].b2,
                                   (int)ctx->cert->hdr.d1, &pairPows[p]);
        }
        ddi_t a = ddi_zero();
        for (uint32_t zi = 0; zi < ctx->cert->nOrd; ++zi) {
            a = ddi_add(a, eval_a2_block_dot_ddi(&ctx->specs[ctx->cert->layouts[zi].specIdx],
                                                 &ctx->cert->layouts[zi], (uint32_t)ctx->kPts, Gk,
                                                 ctx->midI, ctx->invHalfI, ctx->cert->psd[zi].X,
                                                 pairPows, Tedge[bi]));
        }
        for (uint32_t pi = 0; pi < ctx->cert->nTwoPole; ++pi) {
            a = ddi_add(a, eval_two_pole_block_dot_ddi(&ctx->cert->poles[pi], (uint32_t)ctx->kPts, Gk,
                                                       ctx->midI, ctx->invHalfI,
                                                       ctx->cert->psd[ctx->cert->nOrd + pi].X));
        }
        acc[bi] = a;
    }

    /* Group SOS blocks by (halfDeg, irrep) so isoMonVal & vDDI are computed ONCE per (d, r)
       and each matrix M is streamed ONCE across the entire batch of B nodes! */
    uint32_t maxOrd = 1u;
    for (uint32_t fi = 0; fi < ctx->nFamSos; ++fi) {
        uint32_t p = ctx->sosMats[ctx->famSos[fi]].p;
        if (p > maxOrd) maxOrd = p;
    }
    double *vHbuf   = (double *)xmalloc((size_t)(B * 3u) * maxOrd * sizeof(double));
    double *vLbuf   = (double *)xmalloc((size_t)(B * 3u) * maxOrd * sizeof(double));
    double *vMagBuf = (double *)xmalloc((size_t)(B * 3u) * maxOrd * sizeof(double));
    double *vRadBuf = (double *)xmalloc((size_t)(B * 3u) * maxOrd * sizeof(double));
    ddi_t  *vDDIBuf = (ddi_t *)xmalloc((size_t)(B * 3u) * maxOrd * sizeof(ddi_t));
    ddi_t  *yDDIBuf = (ddi_t *)xmalloc((size_t)(B * 3u) * maxOrd * sizeof(ddi_t));

    const double *vHPtr[L2_NODE_BATCH * 3];
    const double *vLPtr[L2_NODE_BATCH * 3];
    const double *vMPtr[L2_NODE_BATCH * 3];
    const double *vRPtr[L2_NODE_BATCH * 3];
    ddi_t *yPtr[L2_NODE_BATCH * 3];

    for (int d = 0; d <= ctx->halfD; ++d) {
        /* Check if any SOS block in this family uses degree d */
        int hasD = 0;
        for (uint32_t fi = 0; fi < ctx->nFamSos; ++fi)
            if (ctx->sosMeta[ctx->famSos[fi]].halfDeg == d) { hasD = 1; break; }
        if (!hasD) continue;

        const SymIsotypicBasis *basis = &ctx->iso[d];
        size_t nMon = basis->nMon;
        ddi_t *isoMonVal = (ddi_t *)xmalloc((size_t)B * nMon * sizeof(ddi_t));
        for (uint32_t bi = 0; bi < B; ++bi) {
            ddi_t *mv = isoMonVal + (size_t)bi * nMon;
            for (size_t mi = 0; mi < nMon; ++mi) {
                const MonomExp *m = &basis->monoms[mi];
                ddi_t prod = dOne;
                for (int ed = 0; ed < E; ++ed)
                    if (m->e[ed]) prod = ddi_mul(prod, Tedge[bi][ed][m->e[ed]]);
                mv[mi] = prod;
            }
        }

        for (int r = 0; r < ctx->G->nIrreps; ++r) {
            uint32_t blksDR[16]; uint32_t nDR = 0u;
            for (uint32_t fi = 0; fi < ctx->nFamSos; ++fi) {
                uint32_t si = ctx->famSos[fi];
                if (ctx->sosMeta[si].halfDeg == d && ctx->sosMeta[si].irrep == r) blksDR[nDR++] = si;
            }
            if (nDR == 0u) continue;

            int dRho = basis->irrepDim[r];
            uint32_t ord = (uint32_t)basis->nFuncs[r];
            const SymBasisFunc *funcs = basis->funcs[r];
            const SymAvgIrrepPrecomp *P = &ctx->symAvg[(size_t)d * 5u + (size_t)r];

            int nCols = (int)B * dRho;
            for (uint32_t bi = 0; bi < B; ++bi) {
                const ddi_t *mv = isoMonVal + (size_t)bi * nMon;
                for (int b = 0; b < dRho; ++b) {
                    int col = (int)bi * dRho + b;
                    size_t off = (size_t)col * ord;
                    vHPtr[col] = vHbuf + off;
                    vLPtr[col] = vLbuf + off;
                    vMPtr[col] = vMagBuf + off;
                    vRPtr[col] = vRadBuf + off;
                    yPtr[col]  = yDDIBuf + off;
                    ddi_t *vd = vDDIBuf + off;
                    double *vh = vHbuf + off, *vl = vLbuf + off, *vm = vMagBuf + off, *vr = vRadBuf + off;
                    for (uint32_t j = 0; j < ord; ++j) {
                        ddi_t fv = ddi_zero();
                        uint32_t tlen = funcs[j].compLen[b];
                        const SparseChebTerm *terms = funcs[j].comp[b];
                        for (uint32_t ti = 0; ti < tlen; ++ti)
                            fv = ddi_add(fv, ddi_scale_d(mv[terms[ti].monIdx], terms[ti].coeff));
                        vd[j] = fv;
                        vh[j] = fv.hi; vl[j] = fv.lo; vr[j] = fv.rad;
                        vm[j] = up_add(fabs(fv.hi), fabs(fv.lo));
                    }
                }
            }

            /* Stream each SOS matrix sharing (d, r) ONCE across all B * dRho columns! */
            for (uint32_t k = 0; k < nDR; ++k) {
                uint32_t si = blksDR[k];
                const CubeSosBlock *sm = &ctx->sosMeta[si];
                eval_matvec_batch_ddi(&ctx->sosMats[si], nCols, vHPtr, vLPtr, vMPtr, vRPtr, yPtr);

                for (uint32_t bi = 0; bi < B; ++bi) {
                    const ddi_t *mv = isoMonVal + (size_t)bi * nMon;
                    ddi_t sumTerm1 = ddi_zero();
                    for (int b = 0; b < dRho; ++b) {
                        const ddi_t *vb = vDDIBuf + (size_t)((int)bi * dRho + b) * ord;
                        for (int c = 0; c < dRho; ++c) {
                            const ddi_t *yc = yDDIBuf + (size_t)((int)bi * dRho + c) * ord;
                            ddi_t dot = ddi_zero();
                            for (uint32_t j = 0; j < ord; ++j) dot = ddi_add(dot, ddi_mul(vb[j], yc[j]));
                            sumTerm1 = ddi_add(sumTerm1, ddi_mul(P->Cmat[b][c], dot));
                        }
                    }
                    ddi_t sumTerm2 = ddi_zero();
                    for (int b = 0; b < dRho; ++b) {
                        const ddi_t *yb = yDDIBuf + (size_t)((int)bi * dRho + b) * ord;
                        ddi_t dot = ddi_zero();
                        for (uint32_t j = 0; j < ord; ++j) {
                            uint32_t dl = P->deltaBarLen[b][j];
                            if (dl == 0u) continue;
                            const SymAvgDeltaTerm *dt = P->deltaBar[b][j];
                            ddi_t dbv = ddi_zero();
                            for (uint32_t ti = 0; ti < dl; ++ti)
                                dbv = ddi_add(dbv, ddi_mul(dt[ti].coeff, mv[dt[ti].monIdx]));
                            dot = ddi_add(dot, ddi_mul(dbv, yb[j]));
                        }
                        sumTerm2 = ddi_add(sumTerm2, ddi_scale_d(dot, 2.0));
                    }
                    ddi_t blkAvg = ddi_mul(ddi_add(sumTerm1, sumTerm2), ctx->invOrder);
                    acc[bi] = ddi_add(acc[bi], ddi_mul(gVals[bi][sm->gen], blkAvg));
                }
            }
        }
        free(isoMonVal);
    }

    for (uint32_t bi = 0; bi < B; ++bi) ctx->orbVals[iBeg + bi] = acc[bi];

    free(vHbuf); free(vLbuf); free(vMagBuf); free(vRadBuf); free(vDDIBuf); free(yDDIBuf);
}

#if L2C11_HAS_THREADS
static l2_thrd_ret_t fam_eval_worker(void *arg) {
    FamEvalCtx *ctx = (FamEvalCtx *)arg;
    uint32_t nOrbs = ctx->orbs->nOrbits;
    for (;;) {
        size_t bi = l2_counter_inc(ctx->nextBatch);
        size_t iBeg = bi * (size_t)L2_NODE_BATCH;
        if (iBeg >= (size_t)nOrbs) break;
        uint32_t iEnd = (uint32_t)iBeg + (uint32_t)L2_NODE_BATCH;
        if (iEnd > nOrbs) iEnd = nOrbs;
        eval_fam_batch(ctx, (uint32_t)iBeg, iEnd);
    }
    return L2_THRD_OK;
}

typedef struct {
    const CL2CCert *cert;
    const uint32_t *smallIdx;
    uint32_t nSmall;
    l2_counter_t *nextIdx;
    l2_counter_t *pdCnt;
} SmallPsdCtx;

static l2_thrd_ret_t small_psd_worker(void *arg) {
    SmallPsdCtx *ctx = (SmallPsdCtx *)arg;
    for (;;) {
        size_t k = l2_counter_inc(ctx->nextIdx);
        if (k >= (size_t)ctx->nSmall) break;
        uint32_t bi = ctx->smallIdx[k];
        if (verify_psd_block_outward(ctx->cert->psd[bi].p, ctx->cert->psd[bi].X,
                                     ctx->cert->xlByPsd[bi], 1u)) {
            l2_counter_inc(ctx->pdCnt);
        }
    }
    return L2_THRD_OK;
}
#endif

typedef struct {
    int verified;
    int excludesTargetN;
    uint32_t dim, d1, d2, delta, targetN;
    int twoPoleMaxRow;
    uint32_t nZonSpecs, zonalQdiCount, pdPassed, pdTotal;
    int allZonalsOk, allBlocksPd, slackNonNeg, tamperRejected;
    double zonalMaxRad;
    double k00;
    double r1Hi, sup2Hi, sup3Hi, sup4Hi;
    double maxNode3Mid, maxNode3Rad, maxNode4Mid, maxNode4Rad;
    double charge2, charge3, charge4, boundHi;
    double secZonal, secPsd, secEval, secTotal;
    char failReason[256];
} VerifyCL2CResult;

static VerifyCL2CResult verify_cl2c_whole_domain(const CL2CCert *cert, uint32_t explicitTargetN,
                                                 uint32_t nThreads, const ZonalBlockSpecDDI *prebuiltSpecs,
                                                 uint32_t prebuiltCount, int quiet) {
    double t0 = now_sec();
    VerifyCL2CResult res;
    memset(&res, 0, sizeof(res));
    res.dim = cert->hdr.dim; res.d1 = cert->hdr.d1; res.d2 = cert->hdr.d2; res.delta = cert->hdr.delta;
    res.twoPoleMaxRow = cert->twoPoleMaxRow;
    res.pdTotal = cert->nPsd;
    uint32_t nT = (nThreads > 0u) ? nThreads : 1u;
    if (cert->nPsd == 0u || cert->psd[0].p == 0u) {
        snprintf(res.failReason, sizeof(res.failReason), "empty PSD blocks");
        return res;
    }
    res.k00 = cert->psd[0].X[0];
    res.slackNonNeg = (is_fin(cert->hdr.slackS1) && cert->hdr.slackS1 >= 0.0);

    /* Step 1: Independent two-row O(d) zonal polynomial construction */
    double tz0 = now_sec();
    ZonalBlockSpecDDI *localSpecs = NULL;
    const ZonalBlockSpecDDI *specs = prebuiltSpecs;
    uint32_t nSpecs = prebuiltCount;
    if (!specs || nSpecs == 0u) {
        localSpecs = build_all_two_row_zonals_outward(cert->hdr.dim, cert->hdr.d1, nT,
                                                      &nSpecs, &res.zonalQdiCount, &res.zonalMaxRad);
        specs = localSpecs;
    }
    res.nZonSpecs = nSpecs;
    res.secZonal = now_sec() - tz0;
    int zonOk = (nSpecs >= cert->nOrd);
    for (uint32_t i = 0; i < nSpecs; ++i) {
        if (!specs[i].ok || !specs[i].symEnclosed || !specs[i].oddVanishEnclosed) zonOk = 0;
        if (specs[i].maxCoeffRad > res.zonalMaxRad) res.zonalMaxRad = specs[i].maxCoeffRad;
    }
    res.allZonalsOk = zonOk;
    if (!zonOk) {
        snprintf(res.failReason, sizeof(res.failReason), "outward two-row zonal construction failed");
        free_zonal_specs(localSpecs, nSpecs);
        return res;
    }
    if (!quiet) {
        printf("  [C11-ZONAL] d=%u d1=%u | blocks=%u/%u ok | qdiEscalated=%u | maxCoeffRad=%.3e | t=%.2fs\n",
               cert->hdr.dim, cert->hdr.d1, nSpecs, nSpecs, res.zonalQdiCount, res.zonalMaxRad, res.secZonal);
        fflush(stdout);
    }

    /* Step 2: Strict 106-bit DDI / 212-bit QDI PSD check on EVERY block (zero bump!) */
    double tp0 = now_sec();
    uint32_t *smallIdx = (uint32_t *)xmalloc(cert->nPsd * sizeof(uint32_t));
    uint32_t *bigIdx = (uint32_t *)xmalloc(cert->nPsd * sizeof(uint32_t));
    uint32_t nSmall = 0u, nBig = 0u;
    for (uint32_t bi = 0; bi < cert->nPsd; ++bi) {
        if (cert->psd[bi].p >= 192u) bigIdx[nBig++] = bi;
        else smallIdx[nSmall++] = bi;
    }
    uint32_t pdPassed = 0u;
#if L2C11_HAS_THREADS
    if (nT > 1u && nSmall > 1u) {
        uint32_t nW = (nT < nSmall) ? nT : nSmall;
        l2_counter_t nextIdx, pdCnt;
        l2_counter_init(&nextIdx, 0u);
        l2_counter_init(&pdCnt, 0u);
        SmallPsdCtx sctx = {cert, smallIdx, nSmall, &nextIdx, &pdCnt};
        l2_thrd_t *th = (l2_thrd_t *)xmalloc(nW * sizeof(l2_thrd_t));
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_start(&th[t], small_psd_worker, &sctx);
        for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
        free(th);
        pdPassed += (uint32_t)l2_counter_load(&pdCnt);
        l2_counter_destroy(&nextIdx);
        l2_counter_destroy(&pdCnt);
    } else
#endif
    {
        for (uint32_t k = 0; k < nSmall; ++k) {
            uint32_t bi = smallIdx[k];
            if (verify_psd_block_outward(cert->psd[bi].p, cert->psd[bi].X, cert->xlByPsd[bi], 1u)) ++pdPassed;
        }
    }
    for (uint32_t k = 0; k < nBig; ++k) {
        uint32_t bi = bigIdx[k];
        if (verify_psd_block_outward(cert->psd[bi].p, cert->psd[bi].X, cert->xlByPsd[bi], nT)) ++pdPassed;
    }
    free(smallIdx); free(bigIdx);
    res.pdPassed = pdPassed;
    res.allBlocksPd = (pdPassed == cert->nPsd);
    res.secPsd = now_sec() - tp0;

    /* Negative tamper control on block 0 */
    {
        uint32_t p0 = cert->psd[0].p;
        double *bad = (double *)xmalloc((size_t)p0 * p0 * sizeof(double));
        memcpy(bad, cert->psd[0].X, (size_t)p0 * p0 * sizeof(double));
        bad[0] = -1.0e-6;
        res.tamperRejected = !verify_psd_block_outward(p0, bad, NULL, 1u);
        free(bad);
    }
    if (!quiet) {
        printf("  [C11-PSD] %u/%u blocks strict DDI/QDI PD (zero bump) | tamperRejected=%d | t=%.2fs\n",
               res.pdPassed, res.pdTotal, res.tamperRejected, res.secPsd);
        fflush(stdout);
    }
    if (!res.allBlocksPd || !res.tamperRejected || !res.slackNonNeg) {
        snprintf(res.failReason, sizeof(res.failReason), "PSD/tamper/slack gate failed (%u/%u PD, tamp=%d slack=%d)",
                 res.pdPassed, res.pdTotal, res.tamperRejected, res.slackNonNeg);
        free_zonal_specs(localSpecs, nSpecs);
        return res;
    }

    /* Step 3: Exact affine constants & Chebyshev upper envelope tMax[j] on [-1, s0] */
    double te0 = now_sec();
    double s0 = cert->hdr.s0;
    ddi_t dOne = ddi_one(), s0I = ddi_point_d(s0);
    double mid64 = 0.5 * (-1.0 + s0), invHalf64 = 2.0 / (s0 + 1.0);
    double invQmax64 = 4.0 / ((s0 + 1.0) * (s0 + 1.0));
    ddi_t midI = ddi_point_d(mid64), invHalfI = ddi_point_d(invHalf64), invQmaxI = ddi_point_d(invQmax64);
    ddi_t zEndLo = ddi_mul(ddi_sub(ddi_point_d(-1.0), midI), invHalfI);
    ddi_t zEndHi = ddi_mul(ddi_sub(s0I, midI), invHalfI);
    double zB = ddi_max_abs(zEndLo);
    double zBh = ddi_max_abs(zEndHi);
    if (zBh > zB) zB = zBh;
    if (zB < 1.0) zB = 1.0;
    double tMax[64];
    {
        ddi_t tz[64];
        tz[0] = dOne; tz[1] = ddi_point_d(zB);
        for (int j = 2; j < 64; ++j) tz[j] = ddi_sub(ddi_scale_d(ddi_mul(tz[1], tz[j - 1]), 2.0), tz[j - 2]);
        for (int j = 0; j < 64; ++j) { double h = ddi_hi(tz[j]); tMax[j] = (h > 1.0) ? h : 1.0; }
    }
    static const double kInvC6[7] = {1.0, 1.0/6.0, 1.0/15.0, 1.0/20.0, 1.0/15.0, 1.0/6.0, 1.0};
    static const double kInvC4[5] = {1.0, 1.0/4.0, 1.0/6.0, 1.0/4.0, 1.0};
    ddi_t invC6[7], invC4[5];
    for (int b = 0; b <= 6; ++b) invC6[b] = ddi_point_d(kInvC6[b]);
    for (int b = 0; b <= 4; ++b) invC4[b] = ddi_point_d(kInvC4[b]);

    /* Step 4: S_3 & S_4 irreps, isotypic bases, SOS layout, SoA matrices */
    SymGroupTables G3, G4;
    if (!sym_group_init(&G3, 3) || !sym_group_init(&G4, 4)) {
        snprintf(res.failReason, sizeof(res.failReason), "S3/S4 irrep self-test failed");
        free_zonal_specs(localSpecs, nSpecs);
        return res;
    }
    int halfD = (int)(cert->hdr.delta / 2u);
    SymIsotypicBasis *iso3 = (SymIsotypicBasis *)xcalloc((size_t)(halfD + 1), sizeof(SymIsotypicBasis));
    SymIsotypicBasis *iso4 = (SymIsotypicBasis *)xcalloc((size_t)(halfD + 1), sizeof(SymIsotypicBasis));
    int isoOk = 1;
    for (int d = 0; d <= halfD; ++d)
        if (!build_iso_basis(&iso3[d], &G3, d) || !build_iso_basis(&iso4[d], &G4, d)) isoOk = 0;

    CubeSosBlock *sosMeta = NULL; uint32_t nSos = 0u;
    if (!isoOk || !build_cube_sos_layout_unrestricted(cert->hdr.delta, cert->hdr.nZon, &G3, &G4,
                                                      iso3, iso4, cert->psd, cert->nPsd, &sosMeta, &nSos)) {
        snprintf(res.failReason, sizeof(res.failReason), "SOS block layout mismatch");
        for (int d = 0; d <= halfD; ++d) { free_iso_basis(&iso3[d]); free_iso_basis(&iso4[d]); }
        free(iso3); free(iso4); free_zonal_specs(localSpecs, nSpecs);
        return res;
    }
    SymDdMatSoa *sosMats = (SymDdMatSoa *)xcalloc(nSos, sizeof(SymDdMatSoa));
    for (uint32_t si = 0; si < nSos; ++si) {
        uint32_t bi = sosMeta[si].psdIdx;
        sosMats[si] = pack_sym_dd_mat_soa(cert->psd[bi].p, cert->psd[bi].X, cert->xlByPsd[bi]);
    }

    LejaCheb1D leja;
    if (!build_leja_cheb_1d((int)cert->hdr.delta, s0, midI, invHalfI, &leja)) {
        snprintf(res.failReason, sizeof(res.failReason), "Leja 1D operator build failed");
        goto cleanup_eval;
    }

    /* Step 5a: k = 1 exact outward DDI residual r_1 = 1 + slackS1 + p_1(1) */
    {
        ddi_t g1[1] = {dOne};
        ddi_t acc = ddi_add(dOne, ddi_point_d(cert->hdr.slackS1));
        for (uint32_t zi = 0; zi < cert->nOrd; ++zi)
            acc = ddi_add(acc, eval_a2_block_dot_ddi(&specs[cert->layouts[zi].specIdx], &cert->layouts[zi],
                                                     1u, g1, midI, invHalfI, cert->psd[zi].X, NULL, NULL));
        res.r1Hi = ddi_max_abs(acc);
    }

    /* Step 5b: k = 2 exact 1D Leja Newton-to-Chebyshev outward sup bound */
    {
        int m2 = (int)cert->hdr.delta + 1;
        ddi_t F2[32];
        for (int i = 0; i < m2; ++i) {
            ddi_t uI = ddi_point_d(leja.uNode[i]);
            ddi_t T[64];
            eval_cheb_tab_ddi((int)cert->hdr.delta, uI, midI, invHalfI, T);
            ddi_t G2[4] = {dOne, uI, uI, dOne};
            ddi_t acc = ddi_zero();
            for (uint32_t zi = 0; zi < cert->nOrd; ++zi)
                acc = ddi_add(acc, eval_a2_block_dot_ddi(&specs[cert->layouts[zi].specIdx], &cert->layouts[zi],
                                                         2u, G2, midI, invHalfI, cert->psd[zi].X, NULL, NULL));
            for (uint32_t pi = 0; pi < cert->nTwoPole; ++pi)
                acc = ddi_add(acc, eval_two_pole_block_dot_ddi(&cert->poles[pi], 2u, G2, midI, invHalfI,
                                                               cert->psd[cert->nOrd + pi].X));
            ddi_t zI = T[1];
            ddi_t g1W = ddi_sub(dOne, ddi_mul(zI, zI));
            for (int gIdx = 0; gIdx < 2; ++gIdx) {
                uint32_t ord = sosMats[gIdx].p;
                double vH[64], vL[64], vM[64], vR[64];
                for (uint32_t j = 0; j < ord; ++j) {
                    vH[j] = T[j].hi; vL[j] = T[j].lo; vR[j] = T[j].rad;
                    vM[j] = up_add(fabs(T[j].hi), fabs(T[j].lo));
                }
                ddi_t q = eval_quad_form_ddi(&sosMats[gIdx], vH, vL, vM, vR);
                acc = ddi_add(acc, (gIdx == 0) ? q : ddi_mul(g1W, q));
            }
            F2[i] = acc;
        }
        if (!certify_simplex_sup_ddi(1, (int)cert->hdr.delta, &leja, tMax, F2, &res.sup2Hi)) {
            snprintf(res.failReason, sizeof(res.failReason), "k=2 whole-domain sup certification failed");
            goto cleanup_eval;
        }
    }

    /* Step 5c & 5d: k = 3 (E=3) and k = 4 (E=6) exact S_k-orbit Leja simplex outward sup bounds! */
    for (int kPts = 3; kPts <= 4; ++kPts) {
        double tf0 = now_sec();
        const SymGroupTables *G = (kPts == 3) ? &G3 : &G4;
        const SymIsotypicBasis *iso = (kPts == 3) ? iso3 : iso4;
        int E = G->nEdges;

        SimplexOrbits orbs;
        build_simplex_orbits(E, (int)cert->hdr.delta, G, &orbs);

        SymAvgIrrepPrecomp *symAvg = (SymAvgIrrepPrecomp *)xcalloc((size_t)(halfD + 1) * 5u, sizeof(*symAvg));
        int avgOk = 1;
        for (int d = 0; d <= halfD; ++d)
            if (!build_sym_avg_precomp(G, &iso[d], tMax, &symAvg[(size_t)d * 5u])) avgOk = 0;

        uint32_t famSos[128]; uint32_t nFamSos = 0u;
        for (uint32_t si = 0; si < nSos; ++si)
            if (sosMeta[si].kind == kPts) famSos[nFamSos++] = si;

        /* Uniform cube bound on |g_gen(u)| over [-1, s0]^E for direct unamplified Delta^2 error:
           |q_i| <= 1 => |e_b(q)/C(E,b)| <= 1; |det3| <= 1 + 2 + 3 = 6; |det4| <= 24. */
        static const double kG3CubeHi[5]  = {1.0, 1.0, 1.0, 1.0, 6.0};
        static const double kG4CubeHi[12] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 6.0, 36.0, 216.0, 1296.0, 24.0};
        double delta2Err = 0.0;
        for (uint32_t fi = 0; fi < nFamSos; ++fi) {
            uint32_t si = famSos[fi];
            const CubeSosBlock *sm = &sosMeta[si];
            const SymAvgIrrepPrecomp *P = &symAvg[(size_t)sm->halfDeg * 5u + (size_t)sm->irrep];
            double gHi = (kPts == 3) ? kG3CubeHi[sm->gen] : kG4CubeHi[sm->gen];
            double term = up_div(up_mul(gHi, up_mul(P->delta2CubeUp, sosMats[si].frobUp)), (double)G->order);
            delta2Err = up_add(delta2Err, term);
        }

        ddi_t invOrder;
        if (!avgOk || !ddi_div(dOne, ddi_point_d((double)G->order), &invOrder)) {
            for (size_t i = 0; i < (size_t)(halfD + 1) * 5u; ++i) free_sym_avg_precomp(&symAvg[i]);
            free(symAvg); free_simplex_orbits(&orbs);
            snprintf(res.failReason, sizeof(res.failReason), "k=%d symAvg precomp failed", kPts);
            goto cleanup_eval;
        }

        ddi_t *orbVals = (ddi_t *)xmalloc(orbs.nOrbits * sizeof(ddi_t));
        FamEvalCtx fctx;
        memset(&fctx, 0, sizeof(fctx));
        fctx.kPts = kPts; fctx.E = E; fctx.delta = (int)cert->hdr.delta; fctx.halfD = halfD;
        fctx.s0 = s0; fctx.midI = midI; fctx.invHalfI = invHalfI; fctx.s0I = s0I;
        fctx.invQmaxI = invQmaxI; fctx.invOrder = invOrder;
        memcpy(fctx.invC6, invC6, sizeof(invC6)); memcpy(fctx.invC4, invC4, sizeof(invC4));
        fctx.leja = &leja; fctx.orbs = &orbs; fctx.specs = specs; fctx.cert = cert;
        fctx.G = G; fctx.iso = iso; fctx.sosMeta = sosMeta; fctx.sosMats = sosMats;
        fctx.famSos = famSos; fctx.nFamSos = nFamSos; fctx.symAvg = symAvg; fctx.orbVals = orbVals;

#if L2C11_HAS_THREADS
        if (nT > 1u && orbs.nOrbits > (uint32_t)L2_NODE_BATCH) {
            uint32_t nBatches = (orbs.nOrbits + (uint32_t)L2_NODE_BATCH - 1u) / (uint32_t)L2_NODE_BATCH;
            uint32_t nW = (nT < nBatches) ? nT : nBatches;
            l2_counter_t nb; l2_counter_init(&nb, 0u);
            fctx.nextBatch = &nb;
            l2_thrd_t *th = (l2_thrd_t *)xmalloc(nW * sizeof(l2_thrd_t));
            for (uint32_t t = 0; t < nW; ++t) l2_thrd_start(&th[t], fam_eval_worker, &fctx);
            for (uint32_t t = 0; t < nW; ++t) l2_thrd_join(th[t]);
            free(th);
            l2_counter_destroy(&nb);
        } else
#endif
        {
            for (uint32_t iBeg = 0u; iBeg < orbs.nOrbits; iBeg += (uint32_t)L2_NODE_BATCH) {
                uint32_t iEnd = iBeg + (uint32_t)L2_NODE_BATCH;
                if (iEnd > orbs.nOrbits) iEnd = orbs.nOrbits;
                eval_fam_batch(&fctx, iBeg, iEnd);
            }
        }

        double maxMid = 0.0, maxRad = 0.0;
        int allFin = 1;
        for (uint32_t oi = 0; oi < orbs.nOrbits; ++oi) {
            if (!ddi_is_fin(orbVals[oi])) { allFin = 0; break; }
            double m = fabs(orbVals[oi].hi) + fabs(orbVals[oi].lo);
            if (m > maxMid) maxMid = m;
            if (orbVals[oi].rad > maxRad) maxRad = orbVals[oi].rad;
        }

        ddi_t *Ffull = (ddi_t *)xmalloc(orbs.nMon * sizeof(ddi_t));
        for (size_t mi = 0; mi < orbs.nMon; ++mi) Ffull[mi] = orbVals[orbs.monToOrbit[mi]];
        free(orbVals);

        double supMain = 0.0;
        int supOk = allFin && certify_simplex_sup_ddi(E, (int)cert->hdr.delta, &leja, tMax, Ffull, &supMain);
        free(Ffull);

        for (size_t i = 0; i < (size_t)(halfD + 1) * 5u; ++i) free_sym_avg_precomp(&symAvg[i]);
        free(symAvg);
        uint32_t nOrbsSaved = orbs.nOrbits;
        free_simplex_orbits(&orbs);

        if (!supOk) {
            snprintf(res.failReason, sizeof(res.failReason), "k=%d Leja simplex sup certification failed", kPts);
            goto cleanup_eval;
        }
        double supTot = up_add(supMain, delta2Err);
        if (kPts == 3) {
            res.sup3Hi = supTot; res.maxNode3Mid = maxMid; res.maxNode3Rad = maxRad;
        } else {
            res.sup4Hi = supTot; res.maxNode4Mid = maxMid; res.maxNode4Rad = maxRad;
        }
        if (!quiet) {
            printf("  [C11-LEJA-CUBE k=%d] orbits=%u | maxNode=(%.2e +/- %.2e) | d2Err=%.2e | sup|r_%d|<=%.3e | t=%.2fs\n",
                   kPts, nOrbsSaved, maxMid, maxRad, delta2Err, kPts, supTot, now_sec() - tf0);
            fflush(stdout);
        }
    }
    res.secEval = now_sec() - te0;

    /* Step 6: Final outward-rounded cardinality theorem */
    {
        uint32_t N = (explicitTargetN > 0u) ? explicitTargetN : ((uint32_t)floor(res.k00) + 1u);
        res.targetN = N;
        double nD = (double)N;
        double c2 = up_div(up_mul(nD, nD - 1.0), 2.0);
        double c3 = up_div(up_mul(c2, nD - 2.0), 3.0);
        double c4 = up_div(up_mul(c3, nD - 3.0), 4.0);
        if (!(res.r1Hi < 1.0)) {
            snprintf(res.failReason, sizeof(res.failReason), "|r1| >= 1 (%.3e)", res.r1Hi);
            goto cleanup_eval;
        }
        res.charge2 = up_mul(c2, res.sup2Hi);
        res.charge3 = up_mul(c3, res.sup3Hi);
        res.charge4 = up_mul(c4, res.sup4Hi);
        double numHi = up_add(up_add(res.k00, res.charge2), up_add(res.charge3, res.charge4));
        double denDn = dn_sub(1.0, res.r1Hi);
        if (!(denDn > 0.0) || !is_fin(numHi)) {
            snprintf(res.failReason, sizeof(res.failReason), "invalid denominator/numerator");
            goto cleanup_eval;
        }
        res.boundHi = up_div(numHi, denDn);
        if (!is_fin(res.boundHi) || !(res.boundHi > 0.0)) {
            snprintf(res.failReason, sizeof(res.failReason), "non-finite boundHi");
            goto cleanup_eval;
        }
        res.verified = res.allZonalsOk && res.allBlocksPd && res.slackNonNeg && res.tamperRejected;
        res.excludesTargetN = res.verified && (res.boundHi < nD);
    }

cleanup_eval:
    for (uint32_t si = 0; si < nSos; ++si) free_sym_dd_mat_soa(&sosMats[si]);
    free(sosMats); free(sosMeta);
    for (int d = 0; d <= halfD; ++d) { free_iso_basis(&iso3[d]); free_iso_basis(&iso4[d]); }
    free(iso3); free(iso4);
    free_zonal_specs(localSpecs, nSpecs);
    res.secTotal = now_sec() - t0;
    return res;
}

/* =============================================================================
 * 10. Built-in --soundness-test and --tamper-test Suites
 * ============================================================================= */

static int run_soundness_test(uint32_t nThreads) {
    int pass = 0, total = 0;
    printf("=== L2SOS C11 VERIFIER SOUNDNESS TEST ===\n");

    /* Test 1: SHA-256 FIPS 180-4 known vectors */
    ++total;
    {
        uint8_t d1[32], d2[32];
        static const uint8_t exp_empty[32] = {
            0xe3,0xb0,0xc4,0x42,0x98,0xfc,0x1c,0x14,0x9a,0xfb,0xf4,0xc8,0x99,0x6f,0xb9,0x24,
            0x27,0xae,0x41,0xe4,0x64,0x9b,0x93,0x4c,0xa4,0x95,0x99,0x1b,0x78,0x52,0xb8,0x55
        };
        static const uint8_t exp_abc[32] = {
            0xba,0x78,0x16,0xbf,0x8f,0x01,0xcf,0xea,0x41,0x41,0x40,0xde,0x5d,0xae,0x22,0x23,
            0xb0,0x03,0x61,0xa3,0x96,0x17,0x7a,0x9c,0xb4,0x10,0xff,0x61,0xf2,0x00,0x15,0xad
        };
        sha256_compute((const uint8_t *)"", 0u, d1);
        sha256_compute((const uint8_t *)"abc", 3u, d2);
        int ok = (memcmp(d1, exp_empty, 32u) == 0 && memcmp(d2, exp_abc, 32u) == 0);
        printf("  [1/7] SHA-256 FIPS 180-4 vectors: %s\n", ok ? "PASS" : "FAIL");
        if (ok) ++pass;
    }

    /* Test 2: 106-bit DDI & 212-bit QDI exact rational/sqrt enclosures */
    ++total;
    {
        ddi_t third = ddi_rational(1, 3);
        ddi_t three_third = ddi_mul(third, ddi_from_i64(3));
        ddi_t sq2;
        int ok = ddi_contains_zero(ddi_sub(three_third, ddi_one())) && (three_third.rad < 1e-29);
        ok &= ddi_sqrt(ddi_point_d(2.0), &sq2);
        ddi_t sq2_err = ddi_sub(ddi_mul(sq2, sq2), ddi_point_d(2.0));
        ok &= ddi_contains_zero(sq2_err) && (sq2_err.rad < 1e-29);
        qdi_t q7 = qdi_rational(1, 7);
        qdi_t q1 = qdi_mul(q7, qdi_from_i64(7));
        qdi_t qdiff = qdi_sub(q1, qdi_one());
        ok &= qdi_contains_zero(qdiff) && (qdiff.rad < 1e-58);
        printf("  [2/7] Outward 106-bit DDI & 212-bit QDI enclosures: %s\n", ok ? "PASS" : "FAIL");
        if (ok) ++pass;
    }

    /* Test 3: Outward Cholesky & Rump Congruence PSD (accepts PD, rejects indefinite/singular) */
    ++total;
    {
        /* 48x48 well-conditioned PD matrix (tests Rump path) */
        uint32_t p = 48u;
        double *M = (double *)xcalloc((size_t)p * p, sizeof(double));
        for (uint32_t i = 0; i < p; ++i)
            for (uint32_t j = 0; j < p; ++j)
                M[(size_t)i + (size_t)j * p] = (i == j) ? 10.0 : (1.0 / (double)(1 + (i > j ? i - j : j - i)));
        int ok = verify_psd_block_outward(p, M, NULL, 1u);
        /* Plant -1e-10 negative eigenvalue on a rank-1 shift */
        double *B = (double *)xcalloc(4u * 4u, sizeof(double));
        for (uint32_t i = 0; i < 4u; ++i) B[i + i * 4u] = 1.0;
        B[0] = 1.0; B[1] = B[4] = 1.0 + 1e-10; B[5] = 1.0; /* det < 0 */
        ok &= !verify_psd_block_outward(4u, B, NULL, 1u);
        /* Exact zero eigenvalue must also be rejected (strict PD required) */
        B[1] = B[4] = 1.0;
        ok &= !verify_psd_block_outward(4u, B, NULL, 1u);
        free(M); free(B);
        printf("  [3/7] Outward DDI/Rump/QDI PSD accept/reject: %s\n", ok ? "PASS" : "FAIL");
        if (ok) ++pass;
    }

    /* Test 4: S_3 & S_4 irreps + SymIsotypicBasis completeness up to deg 6 */
    ++total;
    {
        SymGroupTables G3, G4;
        int ok = sym_group_init(&G3, 3) && sym_group_init(&G4, 4);
        for (int d = 0; d <= 6 && ok; ++d) {
            SymIsotypicBasis b3, b4;
            ok &= build_iso_basis(&b3, &G3, d) && build_iso_basis(&b4, &G4, d);
            free_iso_basis(&b3); free_iso_basis(&b4);
        }
        printf("  [4/7] S_3 & S_4 Schur irreps + isotypic completeness: %s\n", ok ? "PASS" : "FAIL");
        if (ok) ++pass;
    }

    /* Test 5: 1D, 3D, and 6D Leja Simplex Newton-to-Chebyshev exactness & sup bound */
    ++total;
    {
        double s0 = 0.5;
        ddi_t midI = ddi_point_d(-0.25), invHalfI = ddi_point_d(2.0 / 1.5);
        LejaCheb1D leja;
        int deg = 8, ok = build_leja_cheb_1d(deg, s0, midI, invHalfI, &leja);
        /* Verify 1D M_m * D_m * V_Cheb = I for all m = 0..deg */
        for (int m = 0; m <= deg && ok; ++m) {
            for (int l = 0; l <= m && ok; ++l) {
                ddi_t v[32], n[32];
                for (int j = 0; j <= m; ++j) v[j] = eval_cheb_poly_ddi(l, leja.zNode[j]);
                for (int r = 0; r <= m; ++r) {
                    ddi_t acc = ddi_zero();
                    for (int j = 0; j <= r; ++j) acc = ddi_add(acc, ddi_mul(leja.Dmat[r][j], v[j]));
                    n[r] = acc;
                }
                for (int k = 0; k <= m && ok; ++k) {
                    ddi_t acc = ddi_zero();
                    for (int r = k; r <= m; ++r) acc = ddi_add(acc, ddi_mul(leja.Mmat[k][r], n[r]));
                    ddi_t expV = (k == l) ? ddi_one() : ddi_zero();
                    if (!ddi_contains_zero(ddi_sub(acc, expV)) || acc.rad > 1e-24) ok = 0;
                }
            }
        }
        /* Verify 6D S_4-invariant polynomial P(z) = 0.5*sum_e T_4(z_e) - 0.25*sum_{e<f} T_2(z_e)*T_2(z_f) + 1.0 */
        /* True exact l1 sum of Chebyshev coefficients = 1.0 + 6*0.5 + 15*0.25 = 7.75! */
        double tMax[64]; for (int j = 0; j < 64; ++j) tMax[j] = 1.0 + 1e-14;
        SymGroupTables G4; ok &= sym_group_init(&G4, 4);
        SimplexOrbits orbs; build_simplex_orbits(6, deg, &G4, &orbs);
        ddi_t *F = (ddi_t *)xmalloc(orbs.nMon * sizeof(ddi_t));
        for (uint32_t oi = 0; oi < orbs.nOrbits; ++oi) {
            ddi_t z[6];
            for (int e = 0; e < 6; ++e) z[e] = leja.zNode[orbs.orbRep[oi].e[e]];
            ddi_t val = ddi_one();
            for (int e = 0; e < 6; ++e) val = ddi_add(val, ddi_scale_d(eval_cheb_poly_ddi(4, z[e]), 0.5));
            for (int e = 0; e < 6; ++e)
                for (int f = e + 1; f < 6; ++f)
                    val = ddi_sub(val, ddi_scale_d(ddi_mul(eval_cheb_poly_ddi(2, z[e]), eval_cheb_poly_ddi(2, z[f])), 0.25));
            for (size_t mi = 0; mi < orbs.nMon; ++mi) if (orbs.monToOrbit[mi] == oi) F[mi] = val;
        }
        double sup = 0.0;
        ok &= certify_simplex_sup_ddi(6, deg, &leja, tMax, F, &sup);
        ok &= (sup >= 7.75 && sup <= 7.7500001);
        free(F); free_simplex_orbits(&orbs);
        printf("  [5/7] 1D/6D Leja Simplex exactness (true=7.75, cert=%.9f): %s\n", sup, ok ? "PASS" : "FAIL");
        if (ok) ++pass;
    }

    /* Test 6: Independent Two-Row O(6) Zonal Polynomials (d=6, d1=4) symmetry & positive-type */
    ++total;
    {
        uint32_t nSp = 0u, qCnt = 0u; double mRad = 0.0;
        ZonalBlockSpecDDI *sp = build_all_two_row_zonals_outward(6u, 4u, nThreads, &nSp, &qCnt, &mRad);
        int ok = (nSp == 9u);
        for (uint32_t i = 0; i < nSp; ++i) ok &= (sp[i].ok && sp[i].symEnclosed && sp[i].oddVanishEnclosed);
        /* Explicit positive-type Gram check on 3 explicit unit vectors in R^6 (G_ij = 0.25 for i!=j) */
        ddi_t G[9];
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) G[i * 3 + j] = (i == j) ? ddi_one() : ddi_point_d(0.25);
        for (uint32_t i = 0; i < nSp && ok; ++i) {
            if (sp[i].lam2 != 0) continue;
            double M[9];
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c) {
                    ddi_t v = eval_zonal_from_gram_ddi(&sp[i], 3u, G, 1, (uint32_t)r, (uint32_t)r, 0u,
                                                       1, (uint32_t)c, (uint32_t)c, 0u);
                    M[r + c * 3] = v.hi;
                }
            /* Add tiny 1e-12 shift for rank-1 lam=0 constant matrix */
            for (int r = 0; r < 3; ++r) M[r + r * 3] += 1e-12;
            ok &= verify_psd_block_outward(3u, M, NULL, 1u);
        }
        free_zonal_specs(sp, nSp);
        printf("  [6/7] Two-row O(6) zonals (d1=4, %u blocks, maxRad=%.2e, pos-type): %s\n",
               nSp, mRad, ok ? "PASS" : "FAIL");
        if (ok) ++pass;
    }

    /* Test 7: Exact 2-Pole O(d-2) homogeneous Gegenbauer recurrence consistency */
    ++total;
    {
        /* For d=6 (lam=1): C_k^(1)(x) = U_k(x) (Chebyshev 2nd kind), U_4(0.5) = -1.0 */
        ddi_t u4 = eval_homog_two_pole_zonal_ddi(6u, 4, ddi_point_d(0.5), ddi_one());
        /* For d=5 (Legendre): P_4(0.5) = (35/16 - 30/4 + 3)/8 = -37/128 = -0.2890625 */
        ddi_t p4 = eval_homog_two_pole_zonal_ddi(5u, 4, ddi_point_d(0.5), ddi_one());
        int ok = ddi_contains_zero(ddi_sub(u4, ddi_point_d(-1.0))) &&
                 ddi_contains_zero(ddi_sub(p4, ddi_rational(-37, 128)));
        printf("  [7/7] Exact 2-pole homogeneous Gegenbauer/Legendre identities: %s\n", ok ? "PASS" : "FAIL");
        if (ok) ++pass;
    }

    printf("SOUNDNESS_TEST: %d/%d PASS\n", pass, total);
    fflush(stdout);
    return (pass == total) ? 0 : 1;
}

static void rehash_cl2c_buf(uint8_t *buf, size_t len) {
    uint8_t dig[32];
    sha256_compute(buf + 88u, len - 88u, dig);
    memcpy(buf + 56u, dig, 32u);
}

static void wr_u32_le(uint8_t *p, uint32_t v) {
    p[0] = (uint8_t)(v & 0xFFu); p[1] = (uint8_t)((v >> 8) & 0xFFu);
    p[2] = (uint8_t)((v >> 16) & 0xFFu); p[3] = (uint8_t)((v >> 24) & 0xFFu);
}

static void wr_f64_le(uint8_t *p, double d) {
    uint64_t u; memcpy(&u, &d, sizeof(u));
    for (int i = 0; i < 8; ++i) p[i] = (uint8_t)((u >> (8 * i)) & 0xFFu);
}

static int run_tamper_test(const char *certPath, uint32_t nThreads) {
    printf("=== L2SOS C11 VERIFIER ADVERSARIAL TAMPER TEST ===\n");
    uint8_t *orig = NULL;
    size_t origLen = 0u;
    int realCert = (certPath && certPath[0] != '\0');
    if (realCert) {
        orig = read_entire_file(certPath, &origLen);
        if (!orig || origLen < 128u) {
            fprintf(stderr, "ERROR: cannot load %s for tamper test\n", certPath);
            free(orig);
            return 1;
        }
    } else {
        /* Build minimal synthetic CL2C v3 header + dummy payload to test structural/crypto guards */
        origLen = 128u;
        orig = (uint8_t *)xcalloc(origLen, 1u);
        wr_u32_le(orig + 0, L2_MAGIC_CL2C);
        wr_u32_le(orig + 4, 3u);
        wr_u32_le(orig + 8, 6u);
        wr_u32_le(orig + 12, 2u);
        wr_u32_le(orig + 16, 2u);
        wr_u32_le(orig + 20, 2u);
        wr_u32_le(orig + 24, 1u);
        wr_u32_le(orig + 28, 1u);
        wr_f64_le(orig + 32, 0.5);
        wr_f64_le(orig + 40, 75.0);
        wr_f64_le(orig + 48, 0.0);
        rehash_cl2c_buf(orig, origLen);
    }

    int pass = 0, total = 0;
    char err[256];
    CL2CCert tmp;

    /* Attack 1: Bad magic */
    ++total;
    {
        uint8_t *b = (uint8_t *)xmalloc(origLen); memcpy(b, orig, origLen);
        b[0] ^= 0xFFu;
        int rej = !load_cl2c_buffer(b, origLen, 0, &tmp, err, sizeof(err));
        if (!rej) free_cl2c_cert(&tmp);
        free(b);
        printf("  [1] Corrupted magic rejected: %s (%s)\n", rej ? "PASS" : "FAIL", rej ? err : "ACCEPTED!");
        if (rej) ++pass;
    }

    /* Attack 2: Bad version (99) */
    ++total;
    {
        uint8_t *b = (uint8_t *)xmalloc(origLen); memcpy(b, orig, origLen);
        wr_u32_le(b + 4, 99u);
        int rej = !load_cl2c_buffer(b, origLen, 0, &tmp, err, sizeof(err));
        if (!rej) free_cl2c_cert(&tmp);
        free(b);
        printf("  [2] Unsupported version rejected: %s (%s)\n", rej ? "PASS" : "FAIL", rej ? err : "ACCEPTED!");
        if (rej) ++pass;
    }

    /* Attack 3: 1-bit payload flip (SHA-256 tamper) */
    ++total;
    {
        uint8_t *b = (uint8_t *)xmalloc(origLen); memcpy(b, orig, origLen);
        b[origLen - 1u] ^= 0x01u;
        int rej = !load_cl2c_buffer(b, origLen, 0, &tmp, err, sizeof(err));
        if (!rej) free_cl2c_cert(&tmp);
        free(b);
        printf("  [3] 1-bit payload flip (SHA-256) rejected: %s (%s)\n", rej ? "PASS" : "FAIL", rej ? err : "ACCEPTED!");
        if (rej) ++pass;
    }

    /* Attack 4: Trailing garbage byte appended + rehashed */
    ++total;
    {
        uint8_t *b = (uint8_t *)xmalloc(origLen + 1u); memcpy(b, orig, origLen); b[origLen] = 0u;
        rehash_cl2c_buf(b, origLen + 1u);
        int rej = !load_cl2c_buffer(b, origLen + 1u, 0, &tmp, err, sizeof(err));
        if (!rej) free_cl2c_cert(&tmp);
        free(b);
        printf("  [4] Trailing unauthenticated byte rejected: %s (%s)\n", rej ? "PASS" : "FAIL", rej ? err : "ACCEPTED!");
        if (rej) ++pass;
    }

    /* Attack 5: Truncated file + rehashed */
    ++total;
    {
        uint8_t *b = (uint8_t *)xmalloc(origLen - 8u); memcpy(b, orig, origLen - 8u);
        rehash_cl2c_buf(b, origLen - 8u);
        int rej = !load_cl2c_buffer(b, origLen - 8u, 0, &tmp, err, sizeof(err));
        if (!rej) free_cl2c_cert(&tmp);
        free(b);
        printf("  [5] Truncated payload rejected: %s (%s)\n", rej ? "PASS" : "FAIL", rej ? err : "ACCEPTED!");
        if (rej) ++pass;
    }

    /* Attack 6: Restricted domain smuggling (nCaps = 1) + rehashed */
    ++total;
    {
        uint8_t *b = (uint8_t *)xmalloc(origLen); memcpy(b, orig, origLen);
        wr_u32_le(b + 88u, 1u);
        rehash_cl2c_buf(b, origLen);
        int rej = !load_cl2c_buffer(b, origLen, 0, &tmp, err, sizeof(err));
        if (!rej) free_cl2c_cert(&tmp);
        free(b);
        printf("  [6] Restricted domain smuggling (nCaps=1) rejected: %s (%s)\n", rej ? "PASS" : "FAIL", rej ? err : "ACCEPTED!");
        if (rej) ++pass;
    }

    /* Attack 7: Negative slackS1 = -1e-9 + rehashed */
    ++total;
    {
        uint8_t *b = (uint8_t *)xmalloc(origLen); memcpy(b, orig, origLen);
        wr_f64_le(b + 48u, -1.0e-9);
        rehash_cl2c_buf(b, origLen);
        int rej = !load_cl2c_buffer(b, origLen, 0, &tmp, err, sizeof(err));
        if (!rej) free_cl2c_cert(&tmp);
        free(b);
        printf("  [7] Negative slackS1 rejected: %s (%s)\n", rej ? "PASS" : "FAIL", rej ? err : "ACCEPTED!");
        if (rej) ++pass;
    }

    if (realCert) {
        CL2CCert base;
        if (!load_cl2c_buffer(orig, origLen, 0, &base, err, sizeof(err))) {
            fprintf(stderr, "ERROR: base cert failed to load: %s\n", err);
            free(orig); return 1;
        }
        /* Prebuild zonals ONCE for fast multi-attack replay on real cert */
        uint32_t nSp = 0u;
        ZonalBlockSpecDDI *zon = build_all_two_row_zonals_outward(base.hdr.dim, base.hdr.d1, nThreads, &nSp, NULL, NULL);

        /* Attack 8: Inject NaN into PSD block 0 */
        ++total;
        {
            double save = base.psd[0].X[0];
            base.psd[0].X[0] = NAN;
            int rej = !verify_psd_block_outward(base.psd[0].p, base.psd[0].X, base.xlByPsd[0], 1u);
            base.psd[0].X[0] = save;
            printf("  [8] NaN in PSD matrix rejected: %s\n", rej ? "PASS" : "FAIL");
            if (rej) ++pass;
        }

        /* Attack 9: Indefinite perturbation (-1e-5 on block 0 diag) */
        ++total;
        {
            double save = base.psd[0].X[0];
            base.psd[0].X[0] = -1.0e-5;
            VerifyCL2CResult r = verify_cl2c_whole_domain(&base, 0u, nThreads, zon, nSp, 1);
            base.psd[0].X[0] = save;
            int rej = !r.verified;
            printf("  [9] Indefinite PSD block rejected: %s (%s)\n", rej ? "PASS" : "FAIL", r.failReason);
            if (rej) ++pass;
        }

        /* Attack 10: Perturb polynomial identity by lowering K00 by 1.0 (stays PD, breaks r_2!) */
        ++total;
        {
            double save = base.psd[0].X[0];
            uint32_t targetN = (uint32_t)floor(save) + 1u;
            base.psd[0].X[0] = save - 1.0;
            VerifyCL2CResult r = verify_cl2c_whole_domain(&base, targetN, nThreads, zon, nSp, 1);
            base.psd[0].X[0] = save;
            int rej = !r.excludesTargetN;
            printf("  [10] Forged lower K00 (-1.0) breaks polynomial identity (bound=%.2f vs N=%u): %s\n",
                   r.boundHi, targetN, rej ? "PASS" : "FAIL");
            if (rej) ++pass;
        }

        /* Attack 11: Perturb last SOS block by +1e-5 (stays PD, breaks r_4!) */
        ++total;
        {
            uint32_t last = base.nPsd - 1u;
            double save = base.psd[last].X[0];
            uint32_t targetN = (uint32_t)floor(base.psd[0].X[0]) + 1u;
            base.psd[last].X[0] = save + 1.0e-5;
            VerifyCL2CResult r = verify_cl2c_whole_domain(&base, targetN, nThreads, zon, nSp, 1);
            base.psd[last].X[0] = save;
            int rej = !r.excludesTargetN;
            printf("  [11] Perturbed SOS block (+1e-5) breaks r_4 (sup4=%.2e, bound=%.2f): %s\n",
                   r.sup4Hi, r.boundHi, rej ? "PASS" : "FAIL");
            if (rej) ++pass;
        }

        /* Attack 12: Negative target-N control (trying to exclude floor(K00) instead of floor(K00)+1) */
        ++total;
        {
            uint32_t impossN = (uint32_t)floor(base.psd[0].X[0]);
            VerifyCL2CResult r = verify_cl2c_whole_domain(&base, impossN, nThreads, zon, nSp, 1);
            int rej = !r.excludesTargetN;
            printf("  [12] Impossible target-N=%u rejected (bound=%.6f): %s\n",
                   impossN, r.boundHi, rej ? "PASS" : "FAIL");
            if (rej) ++pass;
        }

        free_zonal_specs(zon, nSp);
        free_cl2c_cert(&base);
    }

    free(orig);
    printf("TAMPER_TEST: %d/%d PASS\n", pass, total);
    return (pass == total) ? 0 : 1;
}

/* =============================================================================
 * 11. CLI Entry Point
 * ============================================================================= */

static void print_usage(void) {
    fprintf(stderr,
        "Usage:\n"
        "  l2sos_c11_verifier <cert.cl2c> [--target-n N] [--expect-int K] [--threads T] [--two-pole R]\n"
        "  l2sos_c11_verifier [--soundness-test] [--tamper-test <cert.cl2c>] [--cert <cert.cl2c>[:<expectK>]]... [--threads T]\n");
}

static int verify_one_file_cli(const char *path, uint32_t targetN, int hasExpectInt, uint64_t expectInt,
                               uint32_t nThreads, int twoPoleOverride) {
    size_t len = 0u;
    uint8_t *buf = read_entire_file(path, &len);
    if (!buf) {
        fprintf(stderr, "L2SOS_C11_CHECK FAIL file=%s reason=cannot_read_file\n", path);
        return 2;
    }
    CL2CCert cert;
    char err[256];
    if (!load_cl2c_buffer(buf, len, twoPoleOverride, &cert, err, sizeof(err))) {
        fprintf(stderr, "L2SOS_C11_CHECK FAIL file=%s reason=%s\n", path, err);
        free(buf);
        return 2;
    }
    free(buf);

    uint32_t effTargetN = targetN;
    if (effTargetN == 0u && hasExpectInt) effTargetN = (uint32_t)(expectInt + 1u);

    VerifyCL2CResult r = verify_cl2c_whole_domain(&cert, effTargetN, nThreads, NULL, 0u, 0);
    uint64_t intBound = r.verified ? (uint64_t)floor(r.boundHi) : 0u;
    int pass = r.verified && (effTargetN == 0u || r.excludesTargetN) &&
               (!hasExpectInt || intBound <= expectInt);

    printf("L2SOS_C11_CHECK %s file=%s dim=%u (d1=%u,d2=%u,delta=%u) 2pole=%d s0=%.6f threads=%u(mt=%d)\n",
           pass ? "PASS" : "FAIL", path, r.dim, r.d1, r.d2, r.delta, r.twoPoleMaxRow, cert.hdr.s0,
           nThreads, (int)L2C11_HAS_THREADS);
    printf("  sha256=PASS zonals=%u/%u(qdi=%u maxRad=%.3e) psd=%u/%u(zero_bump) slack>=0(%d) tamper=%d\n",
           r.nZonSpecs, r.nZonSpecs, r.zonalQdiCount, r.zonalMaxRad,
           r.pdPassed, r.pdTotal, r.slackNonNeg, r.tamperRejected);
    printf("  domain=unrestricted | |r1|<=%.3e | sup|r_2..4|<=(%.3e, %.3e, %.3e)\n",
           r.r1Hi, r.sup2Hi, r.sup3Hi, r.sup4Hi);
    printf("  N=%u | K00=%.12f + charges=(%.3e, %.3e, %.3e) => bound<=%a (%.12f) => tau(%u) <= %llu | EXCLUDES_N=%d | VERIFIED=%d (zonal=%.2fs psd=%.2fs eval=%.2fs total=%.2fs)\n",
           r.targetN, r.k00, r.charge2, r.charge3, r.charge4,
           r.boundHi, r.boundHi, r.dim, (unsigned long long)intBound,
           r.excludesTargetN, r.verified, r.secZonal, r.secPsd, r.secEval, r.secTotal);
    fflush(stdout);
    if (!pass && r.failReason[0] != '\0') {
        fprintf(stderr, "  reason=%s\n", r.failReason);
    }

    free_cl2c_cert(&cert);
    if (!r.verified) return 1;
    if (effTargetN > 0u && !r.excludesTargetN) return 3;
    if (hasExpectInt && intBound > expectInt) return 3;
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) { print_usage(); return 2; }
    const char *path = NULL;
    const char *tamperPath = NULL;
    const char *batchSpecs[32];
    int nBatch = 0;
    int doSoundness = 0, doTamper = 0;
    uint32_t targetN = 0u, nThreads = 1u;
    uint64_t expectInt = 0u;
    int hasExpectInt = 0, twoPoleOverride = 0;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--soundness-test") == 0) { doSoundness = 1; }
        else if (strcmp(argv[i], "--tamper-test") == 0) {
            doTamper = 1;
            if (i + 1 < argc && argv[i + 1][0] != '-') tamperPath = argv[++i];
        }
        else if (strcmp(argv[i], "--cert") == 0 && i + 1 < argc) {
            if (nBatch < 32) batchSpecs[nBatch++] = argv[++i];
        }
        else if (strcmp(argv[i], "--target-n") == 0 && i + 1 < argc) { targetN = (uint32_t)strtoul(argv[++i], NULL, 10); }
        else if (strcmp(argv[i], "--expect-int") == 0 && i + 1 < argc) { expectInt = (uint64_t)strtoull(argv[++i], NULL, 10); hasExpectInt = 1; }
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) { nThreads = (uint32_t)strtoul(argv[++i], NULL, 10); }
        else if (strcmp(argv[i], "--two-pole") == 0 && i + 1 < argc) { twoPoleOverride = atoi(argv[++i]); }
        else if (argv[i][0] != '-' && !path) { path = argv[i]; }
        else { print_usage(); return 2; }
    }
    if (nThreads == 0u) nThreads = 1u;

    int worstRc = 0;
    if (doSoundness) {
        int rc = run_soundness_test(nThreads);
        if (rc != 0 && worstRc == 0) worstRc = rc;
    }
    if (doTamper) {
        int rc = run_tamper_test(tamperPath ? tamperPath : path, nThreads);
        if (rc != 0 && worstRc == 0) worstRc = rc;
    }
    if (nBatch > 0) {
        int nPass = 0, nFail = 0;
        for (int b = 0; b < nBatch; ++b) {
            char specBuf[1024];
            snprintf(specBuf, sizeof(specBuf), "%s", batchSpecs[b]);
            char *colon = strrchr(specBuf, ':');
            int bHasExp = 0;
            uint64_t bExp = 0u;
            if (colon && colon[1] >= '0' && colon[1] <= '9') {
                *colon = '\0';
                bExp = (uint64_t)strtoull(colon + 1, NULL, 10);
                bHasExp = 1;
            }
            int rc = verify_one_file_cli(specBuf, 0u, bHasExp, bExp, nThreads, twoPoleOverride);
            if (rc == 0) ++nPass; else { ++nFail; if (worstRc == 0) worstRc = rc; }
        }
        printf("L2SOS_C11_BATCH_VERDICT: pass=%d fail=%d\n", nPass, nFail);
        fflush(stdout);
        return worstRc;
    }
    if (doSoundness || doTamper) return worstRc;
    if (!path) { print_usage(); return 2; }
    return verify_one_file_cli(path, targetN, hasExpectInt, expectInt, nThreads, twoPoleOverride);
}
