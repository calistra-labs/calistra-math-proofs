/*
 * Standalone Zero-Dependency Strict ISO C11 Verifier for Grassmannian Subspace
 * Packing Certificates (`calistra-grassmannian-v1`).
 *
 * Compile with ANY strict ISO C11 compiler (zero dependencies beyond -lm):
 *   cnc-cc -std=c11 -pedantic-errors -Wall -Wextra -Werror grassmannian_c11_verifier.c -lm -o verify_grassmannian
 *   gcc -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror grassmannian_c11_verifier.c -lm -o verify_grassmannian
 *   clang -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror grassmannian_c11_verifier.c -lm -o verify_grassmannian
 *
 * Mathematical Proof Verified Independently From Scratch (ZERO trust in solver):
 *   Given raw IEEE-754 hex-float Double-Double frames U_1, ..., U_N in R^{m x n}:
 *   1. Exact 106-bit Error-Free Transform (Knuth TwoSum + C11 fma TwoProd)
 *      rigorous Double-Double Ball arithmetic (ddi_t = {hi, lo, rad}), completely
 *      independent of compiler rounding-mode pragmas (sound under -O2!).
 *   2. For every frame i = 0..N-1, rigorously enclose E_i = U_i^T U_i - I_n and
 *      certify delta_i >= ||E_i||_F with delta_i < 0.25 (proving full column
 *      rank n and existence of unique exact polar orthonormal factor
 *      Q_i = U_i (U_i^T U_i)^{-1/2} in St(n, m) with Q_i^T Q_i = I_n EXACTLY).
 *   3. Exact Polar Factor Perturbation Theorem:
 *        ||Q_i - U_i||_F <= eta_i := delta_i / (1 + sqrt(1 - delta_i)),
 *        ||U_i||_2       <= u2_i  := sqrt(1 + delta_i).
 *   4. For every pair 0 <= i < j < N, rigorously enclose S_ij = ||U_i^T U_j||_F^2
 *      and apply the exact Frobenius perturbation bound:
 *        ||Q_i^T Q_j - U_i^T U_j||_F <= Delta_ij := min(eta_i + u2_i * eta_j,
 *                                                       eta_j + u2_j * eta_i),
 *        ||Q_i^T Q_j||_F^2 <= S_ij_up + 2 * sqrt(S_ij_up) * Delta_ij + Delta_ij^2.
 *   5. Certify rigorous LOWER bound on exact minimum squared chordal distance:
 *        d_c^2(Q_i, Q_j) = n - ||Q_i^T Q_j||_F^2 >= d_c^2_lo > d_c^2_MIT.
 *
 * Includes built-in exact algebraic soundness controls (`--self-test`) and
 * 4/4 active adversarial tamper rejection tests (`--tamper-test`).
 */

#pragma STDC FP_CONTRACT OFF

#include <ctype.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* =========================================================================
 * Rigorous Compiler-Independent 106-Bit Double-Double Ball Arithmetic
 * =========================================================================
 * Invariant: exact real x lies in [(hi + lo) - rad, (hi + lo) + rad], rad >= 0.
 * All rounding errors from Knuth TwoSum and IEEE-754 fma TwoProd are captured
 * explicitly and upper-bounded into rad using conservative RN error factors.
 */

#define DD_EPS_SAFE  (0x1p-50)      /* 4x binary64 unit roundoff margin */
#define DD_TINY_SAFE (0x1p-960)     /* Strict guard above binary64 subnormal zone */
#define DD_MAX_MAG   (0x1p+400)     /* Overflow guard for squared/product EFTs */

typedef struct {
    double hi;
    double lo;
    double rad;
} ddi_t;

static int is_safe_finite(double x) {
    return isfinite(x) && (fabs(x) < DD_MAX_MAG);
}

static void two_sum(double a, double b, double *s, double *e) {
    volatile double va = a;
    volatile double vb = b;
    double sv = (double)(va + vb);
    double bb = (double)(sv - va);
    double ev = (double)((va - (sv - bb)) + (vb - bb));
    *s = sv;
    *e = ev;
}

static void two_prod(double a, double b, double *p, double *e) {
    double pv = a * b;
    double ev = fma(a, b, -pv);
    *p = pv;
    *e = ev;
}

static double up_add(double a, double b) {
    /* Strictly upper-bounds a + b for non-negative finite a, b */
    if (!isfinite(a) || !isfinite(b) || a < 0.0 || b < 0.0) return INFINITY;
    double s = a + b;
    if (!isfinite(s)) return INFINITY;
    double r = s * (1.0 + DD_EPS_SAFE) + DD_TINY_SAFE;
    return isfinite(r) ? r : INFINITY;
}

static double up_mul(double a, double b) {
    if (!isfinite(a) || !isfinite(b) || a < 0.0 || b < 0.0) return INFINITY;
    if (a == 0.0 || b == 0.0) return 0.0;
    double p = a * b;
    if (!isfinite(p)) return INFINITY;
    double r = p * (1.0 + DD_EPS_SAFE) + DD_TINY_SAFE;
    return isfinite(r) ? r : INFINITY;
}

/* Algebraically self-checked rigorous upper bound s >= sqrt(x) for x >= 0 */
static double up_sqrt(double x) {
    if (!isfinite(x) || x < 0.0) return INFINITY;
    if (x == 0.0) return 0.0;
    double s = sqrt(x) * (1.0 + DD_EPS_SAFE);
    if (s < 0x1p-500) s = 0x1p-500;
    int guard = 0;
    while (fma(s, s, -x) < 0.0 && guard < 16) {
        s = nextafter(s, INFINITY);
        ++guard;
    }
    return (fma(s, s, -x) >= 0.0 && isfinite(s)) ? s : INFINITY;
}

/* Algebraically self-checked rigorous lower bound 0 <= s <= sqrt(x) for x >= 0 */
static double dn_sqrt(double x) {
    if (!isfinite(x) || x <= 0.0) return 0.0;
    double s = sqrt(x) * (1.0 - DD_EPS_SAFE);
    if (s <= 0.0) return 0.0;
    int guard = 0;
    while (s > 0.0 && fma(s, s, -x) > 0.0 && guard < 16) {
        s = nextafter(s, 0.0);
        ++guard;
    }
    return (fma(s, s, -x) <= 0.0) ? s : 0.0;
}

/* Algebraically self-checked rigorous upper bound q >= num / den (num >= 0, den > 0) */
static double up_div(double num, double den) {
    if (!isfinite(num) || !isfinite(den) || num < 0.0 || den <= 0.0) return INFINITY;
    if (num == 0.0) return 0.0;
    double q = (num / den) * (1.0 + DD_EPS_SAFE) + DD_TINY_SAFE;
    int guard = 0;
    while (fma(q, den, -num) < 0.0 && guard < 16) {
        q = nextafter(q, INFINITY);
        ++guard;
    }
    return (fma(q, den, -num) >= 0.0 && isfinite(q)) ? q : INFINITY;
}

static ddi_t ddi_invalid(void) {
    ddi_t z;
    z.hi = 0.0;
    z.lo = 0.0;
    z.rad = INFINITY;
    return z;
}

static ddi_t ddi_point(double hi, double lo) {
    ddi_t z;
    if (!is_safe_finite(hi) || !is_safe_finite(lo)) return ddi_invalid();
    two_sum(hi, lo, &z.hi, &z.lo);
    z.rad = 0.0;
    return z;
}

static ddi_t ddi_neg(ddi_t a) {
    ddi_t z;
    z.hi = -a.hi;
    z.lo = -a.lo;
    z.rad = a.rad;
    return z;
}

static ddi_t ddi_add(ddi_t a, ddi_t b) {
    double s1, s2, t1, t2, c1, c2, u1, u2, v1, v2, w1, w2;
    ddi_t out;
    if (!is_safe_finite(a.hi) || !is_safe_finite(a.lo) || !isfinite(a.rad) ||
        !is_safe_finite(b.hi) || !is_safe_finite(b.lo) || !isfinite(b.rad)) {
        return ddi_invalid();
    }
    /* Exact EFT chain: a.hi + b.hi + a.lo + b.lo = out.hi + out.lo + (u2 + v2 + w2) */
    two_sum(a.hi, b.hi, &s1, &s2);
    two_sum(a.lo, b.lo, &t1, &t2);
    two_sum(s2, t1, &c1, &c2);
    two_sum(s1, c1, &u1, &u2);
    two_sum(c2, t2, &v1, &v2);
    two_sum(u2, v1, &w1, &w2);
    two_sum(u1, w1, &out.hi, &out.lo);
    if (!is_safe_finite(out.hi) || !is_safe_finite(out.lo)) return ddi_invalid();
    {
        double tail = up_add(fabs(v2), fabs(w2));
        out.rad = up_add(up_add(a.rad, b.rad), tail);
    }
    return out;
}

static ddi_t ddi_sub(ddi_t a, ddi_t b) {
    return ddi_add(a, ddi_neg(b));
}

static ddi_t ddi_mul(ddi_t a, ddi_t b) {
    double p0, e0, p1, e1, p2, e2, p3, e3;
    ddi_t sum01, sum23, prod, out;
    if (!is_safe_finite(a.hi) || !is_safe_finite(a.lo) || !isfinite(a.rad) ||
        !is_safe_finite(b.hi) || !is_safe_finite(b.lo) || !isfinite(b.rad)) {
        return ddi_invalid();
    }
    /* Exact identity: (a.hi + a.lo)(b.hi + b.lo) = sum of 4 exact TwoProds! */
    two_prod(a.hi, b.hi, &p0, &e0);
    two_prod(a.hi, b.lo, &p1, &e1);
    two_prod(a.lo, b.hi, &p2, &e2);
    two_prod(a.lo, b.lo, &p3, &e3);

    sum01 = ddi_add(ddi_point(p0, e0), ddi_point(p1, e1));
    sum23 = ddi_add(ddi_point(p2, e2), ddi_point(p3, e3));
    prod = ddi_add(sum01, sum23);
    if (!isfinite(prod.rad)) return ddi_invalid();

    /* Propagate ball radii rigorously: |a|*rad_b + |b|*rad_a + rad_a*rad_b */
    {
        double magA = up_add(fabs(a.hi), fabs(a.lo));
        double magB = up_add(fabs(b.hi), fabs(b.lo));
        double r1 = up_mul(magA, b.rad);
        double r2 = up_mul(magB, a.rad);
        double r3 = up_mul(a.rad, b.rad);
        double rProp = up_add(up_add(r1, r2), r3);
        /* Add tiny subnormal guard for the 4 TwoProd calls */
        out.hi = prod.hi;
        out.lo = prod.lo;
        out.rad = up_add(up_add(prod.rad, rProp), 4.0 * DD_TINY_SAFE);
    }
    return out;
}

/* Rigorous upper bound on ddi_t value: >= (a.hi + a.lo) + a.rad (within 2 binary64 ulps) */
static double ddi_upper_double(ddi_t a) {
    double s, e, u;
    if (!is_safe_finite(a.hi) || !is_safe_finite(a.lo) || !isfinite(a.rad)) return INFINITY;
    two_sum(a.hi, a.lo, &s, &e);
    {
        double rem = nextafter(e + a.rad, INFINITY);
        u = nextafter(s + rem, INFINITY);
    }
    return isfinite(u) ? u : INFINITY;
}

/* Rigorous lower bound on ddi_t value: <= (a.hi + a.lo) - a.rad (within 2 binary64 ulps) */
static double ddi_lower_double(ddi_t a) {
    double s, e, l;
    if (!is_safe_finite(a.hi) || !is_safe_finite(a.lo) || !isfinite(a.rad)) return -INFINITY;
    two_sum(a.hi, a.lo, &s, &e);
    {
        double rem = nextafter(e - a.rad, -INFINITY);
        l = nextafter(s + rem, -INFINITY);
    }
    return isfinite(l) ? l : -INFINITY;
}

/* Exact sign test: returns 1 iff exact real (a.hi + a.lo - a.rad) > 0 */
static int ddi_strictly_positive(ddi_t a) {
    double s, e, t1, t2, r1, r2, f1, f2;
    if (!is_safe_finite(a.hi) || !is_safe_finite(a.lo) || !isfinite(a.rad) || a.rad < 0.0) {
        return 0;
    }
    two_sum(a.hi, a.lo, &s, &e);
    two_sum(s, -a.rad, &t1, &t2);
    two_sum(t2, e, &r1, &r2);
    two_sum(t1, r1, &f1, &f2);
    if (f1 > 0.0) return 1;
    if (f1 < 0.0) return 0;
    if (f2 > 0.0) return 1;
    if (f2 < 0.0) return 0;
    return (r2 > 0.0) ? 1 : 0;
}

/* Exact comparison: returns 1 iff certified lower bound of a is strictly > b_exact */
static int ddi_lower_gt_double(ddi_t a, double b_exact) {
    ddi_t diff = ddi_sub(a, ddi_point(b_exact, 0.0));
    return ddi_strictly_positive(diff);
}

/* =========================================================================
 * Certificate Data Structure & Zero-Trust Verification Core
 * ========================================================================= */

typedef struct {
    uint32_t m;
    uint32_t n;
    uint32_t N;
    double mit_dc2;
    double mit_bound;
    double *u_hi; /* [N * n * m] */
    double *u_lo; /* [N * n * m] */
} grassmann_cert_t;

typedef struct {
    int passed;
    int beat_mit;
    double dc2_lo;
    double dc2_hi;
    ddi_t min_dc2_iv;
    double max_ortho_err;
    double max_polar_shift;
    uint32_t worst_i;
    uint32_t worst_j;
    char reason[256];
} verify_result_t;

static void free_cert(grassmann_cert_t *c) {
    free(c->u_hi);
    free(c->u_lo);
    c->u_hi = NULL;
    c->u_lo = NULL;
}

static verify_result_t verify_grassmann_cert(const grassmann_cert_t *cert, int require_beat_mit) {
    verify_result_t res;
    memset(&res, 0, sizeof(res));
    res.min_dc2_iv = ddi_invalid();

    if (!cert || cert->m < 2u || cert->m > 16u || cert->n < 1u ||
        cert->n >= cert->m || cert->n > 8u || cert->N < 2u || cert->N > 512u ||
        !cert->u_hi || !cert->u_lo) {
        snprintf(res.reason, sizeof(res.reason), "Invalid dimensions or null frame buffers");
        return res;
    }
    if (!isfinite(cert->mit_dc2)) {
        snprintf(res.reason, sizeof(res.reason), "Non-finite mit_dc2 target");
        return res;
    }

    const uint32_t m = cert->m;
    const uint32_t n = cert->n;
    const uint32_t N = cert->N;
    const size_t stride = (size_t)m * (size_t)n;
    const size_t total = (size_t)N * stride;

    for (size_t k = 0u; k < total; ++k) {
        if (!is_safe_finite(cert->u_hi[k]) || !is_safe_finite(cert->u_lo[k])) {
            snprintf(res.reason, sizeof(res.reason), "Non-finite or out-of-range coordinate at index %zu", k);
            return res;
        }
    }

    double *delta_up = (double *)calloc(N, sizeof(double));
    double *eta_up = (double *)calloc(N, sizeof(double));
    double *u2_up = (double *)calloc(N, sizeof(double));
    if (!delta_up || !eta_up || !u2_up) {
        free(delta_up);
        free(eta_up);
        free(u2_up);
        snprintf(res.reason, sizeof(res.reason), "Out of memory");
        return res;
    }

    /* Step 1: Zero-trust orthogonality enclosure & exact polar perturbation bound */
    for (uint32_t i = 0u; i < N; ++i) {
        const size_t base = (size_t)i * stride;
        ddi_t e2 = ddi_point(0.0, 0.0);
        for (uint32_t a = 0u; a < n; ++a) {
            for (uint32_t b = 0u; b < n; ++b) {
                ddi_t dot = ddi_point(0.0, 0.0);
                for (uint32_t r = 0u; r < m; ++r) {
                    const size_t ia = base + (size_t)a * m + r;
                    const size_t ib = base + (size_t)b * m + r;
                    ddi_t xa = ddi_point(cert->u_hi[ia], cert->u_lo[ia]);
                    ddi_t xb = ddi_point(cert->u_hi[ib], cert->u_lo[ib]);
                    dot = ddi_add(dot, ddi_mul(xa, xb));
                }
                if (a == b) {
                    dot = ddi_sub(dot, ddi_point(1.0, 0.0));
                }
                e2 = ddi_add(e2, ddi_mul(dot, dot));
            }
        }
        double e2_hi = ddi_upper_double(e2);
        if (!isfinite(e2_hi) || e2_hi < 0.0) {
            snprintf(res.reason, sizeof(res.reason), "Frame %u orthogonality enclosure non-finite", i);
            goto cleanup;
        }
        double d_up = up_sqrt(e2_hi);
        if (!(d_up < 0.25)) {
            snprintf(res.reason, sizeof(res.reason),
                     "REJECTED: Frame %u orthogonality defect ||U_i^T U_i - I||_F <= %.6e >= 0.25",
                     i, d_up);
            goto cleanup;
        }
        delta_up[i] = d_up;
        if (d_up > res.max_ortho_err) res.max_ortho_err = d_up;

        /* Rigorous lower bound on 1 - delta_i */
        double one_minus_lo = (1.0 - d_up) * (1.0 - DD_EPS_SAFE);
        if (one_minus_lo <= 0.0) {
            snprintf(res.reason, sizeof(res.reason), "Frame %u near-singular", i);
            goto cleanup;
        }
        double sqrt_1md_lo = dn_sqrt(one_minus_lo);
        double denom_lo = (1.0 + sqrt_1md_lo) * (1.0 - DD_EPS_SAFE);
        double eta = up_div(d_up, denom_lo);
        if (!isfinite(eta)) {
            snprintf(res.reason, sizeof(res.reason), "Frame %u polar shift overflow", i);
            goto cleanup;
        }
        eta_up[i] = eta;
        if (eta > res.max_polar_shift) res.max_polar_shift = eta;

        double one_plus_hi = up_add(1.0, d_up);
        u2_up[i] = up_sqrt(one_plus_hi);
    }

    /* Step 2: Enclose all N*(N-1)/2 pairs & apply exact polar perturbation theorem */
    {
        const ddi_t ddi_n = ddi_point((double)n, 0.0);
        int has_min = 0;
        ddi_t min_iv = ddi_invalid();
        double min_lo_d = (double)n + 1.0;
        double min_hi_d = (double)n + 1.0;

        for (uint32_t i = 0u; i < N; ++i) {
            const size_t baseI = (size_t)i * stride;
            for (uint32_t j = i + 1u; j < N; ++j) {
                const size_t baseJ = (size_t)j * stride;
                ddi_t s_ij = ddi_point(0.0, 0.0);
                for (uint32_t a = 0u; a < n; ++a) {
                    for (uint32_t b = 0u; b < n; ++b) {
                        ddi_t dot = ddi_point(0.0, 0.0);
                        for (uint32_t r = 0u; r < m; ++r) {
                            const size_t ia = baseI + (size_t)a * m + r;
                            const size_t jb = baseJ + (size_t)b * m + r;
                            ddi_t xa = ddi_point(cert->u_hi[ia], cert->u_lo[ia]);
                            ddi_t xb = ddi_point(cert->u_hi[jb], cert->u_lo[jb]);
                            dot = ddi_add(dot, ddi_mul(xa, xb));
                        }
                        s_ij = ddi_add(s_ij, ddi_mul(dot, dot));
                    }
                }

                /* Delta_ij >= ||Q_i^T Q_j - U_i^T U_j||_F */
                double p1 = up_add(eta_up[i], up_mul(u2_up[i], eta_up[j]));
                double p2 = up_add(eta_up[j], up_mul(u2_up[j], eta_up[i]));
                double delta_ij = (p1 < p2) ? p1 : p2;

                double s_up = ddi_upper_double(s_ij);
                if (!isfinite(s_up)) {
                    snprintf(res.reason, sizeof(res.reason), "Non-finite overlap for pair (%u,%u)", i, j);
                    goto cleanup;
                }
                double sqrt_s = (s_up > 0.0) ? up_sqrt(s_up) : 0.0;
                double shift_up = up_add(up_mul(2.0, up_mul(sqrt_s, delta_ij)),
                                         up_mul(delta_ij, delta_ij));
                ddi_t s_exact;
                s_exact.hi = s_ij.hi;
                s_exact.lo = s_ij.lo;
                s_exact.rad = up_add(s_ij.rad, shift_up);

                ddi_t dc2_iv = ddi_sub(ddi_n, s_exact);
                double lo_d = ddi_lower_double(dc2_iv);
                double hi_d = ddi_upper_double(dc2_iv);
                if (!isfinite(lo_d) || !isfinite(hi_d)) {
                    snprintf(res.reason, sizeof(res.reason), "Non-finite distance for pair (%u,%u)", i, j);
                    goto cleanup;
                }

                /* Compare exact lower bounds: dc2_iv.lo < min_iv.lo */
                if (!has_min || ddi_strictly_positive(ddi_sub(min_iv, dc2_iv)) || lo_d < min_lo_d) {
                    /* Track strictly smallest certified lower bound */
                    if (!has_min) {
                        has_min = 1;
                        min_iv = dc2_iv;
                        min_lo_d = lo_d;
                        min_hi_d = hi_d;
                        res.worst_i = i;
                        res.worst_j = j;
                    } else {
                        /* Compare exact lower endpoint of dc2_iv vs min_iv */
                        ddi_t lo_cur = ddi_sub(ddi_point(dc2_iv.hi, dc2_iv.lo), ddi_point(dc2_iv.rad, 0.0));
                        ddi_t lo_best = ddi_sub(ddi_point(min_iv.hi, min_iv.lo), ddi_point(min_iv.rad, 0.0));
                        if (ddi_strictly_positive(ddi_sub(lo_best, lo_cur))) {
                            min_iv = dc2_iv;
                            min_lo_d = lo_d;
                            min_hi_d = hi_d;
                            res.worst_i = i;
                            res.worst_j = j;
                        }
                    }
                }
            }
        }

        res.min_dc2_iv = min_iv;
        res.dc2_lo = min_lo_d;
        res.dc2_hi = min_hi_d;
        res.beat_mit = ddi_lower_gt_double(min_iv, cert->mit_dc2);
        if (require_beat_mit && !res.beat_mit) {
            snprintf(res.reason, sizeof(res.reason),
                     "REJECTED: certified dc2_lo=%.15f does NOT strictly exceed mit_dc2=%.15f",
                     res.dc2_lo, cert->mit_dc2);
            res.passed = 0;
        } else {
            res.passed = 1;
            snprintf(res.reason, sizeof(res.reason), "VERIFIED");
        }
    }

cleanup:
    free(delta_up);
    free(eta_up);
    free(u2_up);
    return res;
}

/* =========================================================================
 * Minimal Zero-Dependency JSON Parser for `calistra-grassmannian-v1`
 * ========================================================================= */

static const char *find_json_key(const char *buf, const char *key) {
    char pat[128];
    snprintf(pat, sizeof(pat), "\"%s\"", key);
    const char *p = strstr(buf, pat);
    if (!p) return NULL;
    p += strlen(pat);
    while (*p && (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n')) ++p;
    if (*p != ':') return NULL;
    ++p;
    while (*p && (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n')) ++p;
    return p;
}

static int parse_json_uint(const char *buf, const char *key, uint32_t *out) {
    const char *p = find_json_key(buf, key);
    if (!p) return 0;
    char *endp = NULL;
    unsigned long v = strtoul(p, &endp, 10);
    if (endp == p) return 0;
    *out = (uint32_t)v;
    return 1;
}

static int parse_json_double(const char *buf, const char *key, double *out) {
    const char *p = find_json_key(buf, key);
    if (!p) return 0;
    if (*p == '"') ++p;
    char *endp = NULL;
    double v = strtod(p, &endp);
    if (endp == p) return 0;
    *out = v;
    return 1;
}

static int load_cert_json(const char *path, grassmann_cert_t *out, char *err, size_t err_sz) {
    memset(out, 0, sizeof(*out));
    FILE *fp = fopen(path, "rb");
    if (!fp) {
        snprintf(err, err_sz, "Cannot open file: %s", path);
        return 0;
    }
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return 0; }
    long sz = ftell(fp);
    if (sz <= 0 || sz > 64L * 1024L * 1024L) {
        fclose(fp);
        snprintf(err, err_sz, "Invalid certificate size: %ld", sz);
        return 0;
    }
    rewind(fp);
    char *buf = (char *)malloc((size_t)sz + 1u);
    if (!buf) { fclose(fp); return 0; }
    if (fread(buf, 1u, (size_t)sz, fp) != (size_t)sz) {
        free(buf);
        fclose(fp);
        return 0;
    }
    buf[sz] = '\0';
    fclose(fp);

    if (!strstr(buf, "\"calistra-grassmannian-v1\"")) {
        snprintf(err, err_sz, "Missing format tag calistra-grassmannian-v1");
        free(buf);
        return 0;
    }
    if (!parse_json_uint(buf, "m", &out->m) ||
        !parse_json_uint(buf, "n", &out->n) ||
        !parse_json_uint(buf, "N", &out->N)) {
        snprintf(err, err_sz, "Missing m, n, or N");
        free(buf);
        return 0;
    }
    if (!parse_json_double(buf, "mit_dc2_hex", &out->mit_dc2) &&
        !parse_json_double(buf, "mit_dc2", &out->mit_dc2)) {
        out->mit_dc2 = 0.0;
    }
    if (!parse_json_double(buf, "mit_bound", &out->mit_bound)) {
        out->mit_bound = -1.0;
    }

    if (out->m < 2u || out->m > 16u || out->n < 1u || out->n >= out->m || out->n > 8u ||
        out->N < 2u || out->N > 512u) {
        snprintf(err, err_sz, "Out-of-range dimensions m=%u n=%u N=%u", out->m, out->n, out->N);
        free(buf);
        return 0;
    }

    const size_t total = (size_t)out->N * (size_t)out->n * (size_t)out->m;
    out->u_hi = (double *)calloc(total, sizeof(double));
    out->u_lo = (double *)calloc(total, sizeof(double));
    if (!out->u_hi || !out->u_lo) {
        free_cert(out);
        free(buf);
        snprintf(err, err_sz, "Out of memory allocating frames");
        return 0;
    }

    const char *p = find_json_key(buf, "frames");
    if (!p) {
        free_cert(out);
        free(buf);
        snprintf(err, err_sz, "Missing frames array");
        return 0;
    }

    size_t idx = 0u;
    while (*p && idx < total) {
        const char *q1 = strchr(p, '"');
        if (!q1) break;
        const char *q2 = strchr(q1 + 1, '"');
        if (!q2) break;
        const char *q3 = strchr(q2 + 1, '"');
        if (!q3) break;
        const char *q4 = strchr(q3 + 1, '"');
        if (!q4) break;

        char tok1[96], tok2[96];
        size_t l1 = (size_t)(q2 - (q1 + 1));
        size_t l2 = (size_t)(q4 - (q3 + 1));
        if (l1 == 0u || l1 >= sizeof(tok1) || l2 == 0u || l2 >= sizeof(tok2)) {
            snprintf(err, err_sz, "Malformed coordinate token at index %zu", idx);
            free_cert(out);
            free(buf);
            return 0;
        }
        memcpy(tok1, q1 + 1, l1);
        tok1[l1] = '\0';
        memcpy(tok2, q3 + 1, l2);
        tok2[l2] = '\0';

        char *e1 = NULL, *e2 = NULL;
        out->u_hi[idx] = strtod(tok1, &e1);
        out->u_lo[idx] = strtod(tok2, &e2);
        if (e1 != tok1 + l1 || e2 != tok2 + l2) {
            snprintf(err, err_sz, "Failed parsing float pair ('%s','%s') at index %zu", tok1, tok2, idx);
            free_cert(out);
            free(buf);
            return 0;
        }
        ++idx;
        p = q4 + 1;
    }

    free(buf);
    if (idx != total) {
        snprintf(err, err_sz, "Expected %zu DD coordinates, found %zu", total, idx);
        free_cert(out);
        return 0;
    }
    return 1;
}

/* =========================================================================
 * Built-In Exact Algebraic Soundness Controls (106-bit DD) & 4/4 Tamper Suite
 * ========================================================================= */

static void dd_sqrt_raw(double x_hi, double x_lo, double *o_hi, double *o_lo) {
    double r = sqrt(x_hi);
    double p, e, s1, s2, d1, d2;
    two_prod(r, r, &p, &e);
    two_sum(x_hi, -p, &s1, &s2);
    double rem = (s1 + (s2 + x_lo - e));
    double dr = rem / (2.0 * r);
    two_sum(r, dr, &d1, &d2);
    /* Second Newton polish */
    two_prod(d1, d1, &p, &e);
    double rem2 = (x_hi - p) + (x_lo - e - 2.0 * d1 * d2 - d2 * d2);
    double dr2 = rem2 / (2.0 * d1);
    two_sum(d1, d2 + dr2, o_hi, o_lo);
}

static void dd_div_raw(double a_hi, double a_lo, double b_hi, double b_lo, double *o_hi, double *o_lo) {
    double q1 = a_hi / b_hi;
    double p, e;
    two_prod(b_hi, q1, &p, &e);
    double r1 = (a_hi - p) + (a_lo - e - b_lo * q1);
    double q2 = r1 / b_hi;
    double s1, s2;
    two_sum(q1, q2, &s1, &s2);
    two_prod(b_hi, s1, &p, &e);
    double r2 = (a_hi - p) + (a_lo - e - b_hi * s2 - b_lo * s1);
    double q3 = r2 / b_hi;
    two_sum(s1, s2 + q3, o_hi, o_lo);
}

static void build_control_icosahedron(grassmann_cert_t *c) {
    memset(c, 0, sizeof(*c));
    c->m = 3u; c->n = 1u; c->N = 6u;
    c->mit_dc2 = 0.7999999999;
    c->mit_bound = 0.8;
    c->u_hi = (double *)calloc(18u, sizeof(double));
    c->u_lo = (double *)calloc(18u, sizeof(double));

    double s5h, s5l, ph, pl, p2h, p2l, p2e, dh, dl, inh, inl, bh, bl;
    dd_sqrt_raw(5.0, 0.0, &s5h, &s5l);
    two_sum(1.0, s5h, &ph, &pl);
    pl += s5l;
    ph *= 0.5;
    pl *= 0.5;
    two_sum(ph, pl, &ph, &pl);
    /* 1 + phi^2 */
    two_prod(ph, ph, &p2h, &p2e);
    two_sum(p2h, p2e + 2.0 * ph * pl + pl * pl, &p2h, &p2l);
    two_sum(1.0, p2h, &dh, &dl);
    two_sum(dh, dl + p2l, &dh, &dl);
    double rdh, rdl;
    dd_sqrt_raw(dh, dl, &rdh, &rdl);
    dd_div_raw(1.0, 0.0, rdh, rdl, &inh, &inl);
    /* b = phi * inv */
    two_prod(ph, inh, &bh, &p2e);
    two_sum(bh, p2e + ph * inl + pl * inh, &bh, &bl);

    const double H[18] = {
        0.0, inh, bh,   0.0, -inh, bh,
        inh, bh, 0.0,   -inh, bh, 0.0,
        bh, 0.0, inh,   bh, 0.0, -inh
    };
    const double L[18] = {
        0.0, inl, bl,   0.0, -inl, bl,
        inl, bl, 0.0,   -inl, bl, 0.0,
        bl, 0.0, inl,   bl, 0.0, -inl
    };
    memcpy(c->u_hi, H, sizeof(H));
    memcpy(c->u_lo, L, sizeof(L));
}

static void build_control_equiisoclinic_4_2_4(grassmann_cert_t *c) {
    memset(c, 0, sizeof(*c));
    c->m = 4u; c->n = 2u; c->N = 4u;
    c->mit_dc2 = 1.3333333333;
    c->mit_bound = 4.0 / 3.0;
    c->u_hi = (double *)calloc(32u, sizeof(double));
    c->u_lo = (double *)calloc(32u, sizeof(double));

    double s3h, s3l, c0h, c0l, r23h, r23l, c1h, c1l, sh, sl, cch, ccl, csh, csl, pe;
    dd_sqrt_raw(3.0, 0.0, &s3h, &s3l);
    dd_div_raw(1.0, 0.0, s3h, s3l, &c0h, &c0l);
    dd_div_raw(2.0, 0.0, 3.0, 0.0, &r23h, &r23l);
    dd_sqrt_raw(r23h, r23l, &c1h, &c1l);
    sh = 0.5 * s3h; sl = 0.5 * s3l;
    /* cc = -0.5 * c1, cs = c1 * (sqrt(3)/2) */
    cch = -0.5 * c1h; ccl = -0.5 * c1l;
    two_prod(c1h, sh, &csh, &pe);
    two_sum(csh, pe + c1h * sl + c1l * sh, &csh, &csl);

    const double H[32] = {
        1.0, 0.0, 0.0, 0.0,   0.0, 1.0, 0.0, 0.0,
        c0h, 0.0, c1h, 0.0,   0.0, c0h, 0.0, c1h,
        c0h, 0.0, cch, csh,   0.0, c0h, -csh, cch,
        c0h, 0.0, cch, -csh,  0.0, c0h, csh, cch
    };
    const double L[32] = {
        0.0, 0.0, 0.0, 0.0,   0.0, 0.0, 0.0, 0.0,
        c0l, 0.0, c1l, 0.0,   0.0, c0l, 0.0, c1l,
        c0l, 0.0, ccl, csl,   0.0, c0l, -csl, ccl,
        c0l, 0.0, ccl, -csl,  0.0, c0l, csl, ccl
    };
    memcpy(c->u_hi, H, sizeof(H));
    memcpy(c->u_lo, L, sizeof(L));
}

static void build_control_orthogonal_6_2_3(grassmann_cert_t *c) {
    memset(c, 0, sizeof(*c));
    c->m = 6u; c->n = 2u; c->N = 3u;
    c->mit_dc2 = 1.9999999999;
    c->mit_bound = 2.0;
    c->u_hi = (double *)calloc(36u, sizeof(double));
    c->u_lo = (double *)calloc(36u, sizeof(double));
    c->u_hi[0] = 1.0;  c->u_hi[7] = 1.0;
    c->u_hi[14] = 1.0; c->u_hi[21] = 1.0;
    c->u_hi[28] = 1.0; c->u_hi[35] = 1.0;
}

static grassmann_cert_t clone_cert(const grassmann_cert_t *src) {
    grassmann_cert_t dst = *src;
    size_t total = (size_t)src->N * (size_t)src->n * (size_t)src->m;
    dst.u_hi = (double *)malloc(total * sizeof(double));
    dst.u_lo = (double *)malloc(total * sizeof(double));
    memcpy(dst.u_hi, src->u_hi, total * sizeof(double));
    memcpy(dst.u_lo, src->u_lo, total * sizeof(double));
    return dst;
}

static int run_tamper_suite(const grassmann_cert_t *base) {
    int rejected = 0;
    const size_t stride = (size_t)base->m * (size_t)base->n;

    /* Tamper 1: Orthogonality shrink attack (scale U_0 by 0.92 -> raw overlap shrinks, polar penalty catches it!) */
    {
        grassmann_cert_t t = clone_cert(base);
        for (size_t k = 0u; k < stride; ++k) {
            t.u_hi[k] *= 0.92;
            t.u_lo[k] *= 0.92;
        }
        verify_result_t r = verify_grassmann_cert(&t, 1);
        int ok = !r.passed;
        if (ok) ++rejected;
        printf("  [TAMPER-1 ortho-shrink 0.92x] %s (%s)\n", ok ? "REJECTED (PASS)" : "ESCAPED (FAIL)", r.reason);
        free_cert(&t);
    }

    /* Tamper 2: Singular / rank-deficient frame (zero out U_0 or make col 1 == col 0) */
    {
        grassmann_cert_t t = clone_cert(base);
        if (base->n >= 2u) {
            for (uint32_t r = 0u; r < base->m; ++r) {
                t.u_hi[base->m + r] = t.u_hi[r];
                t.u_lo[base->m + r] = t.u_lo[r];
            }
        } else {
            for (size_t k = 0u; k < stride; ++k) {
                t.u_hi[k] = 0.0;
                t.u_lo[k] = 0.0;
            }
        }
        verify_result_t r = verify_grassmann_cert(&t, 1);
        int ok = !r.passed;
        if (ok) ++rejected;
        printf("  [TAMPER-2 rank-deficient/singular] %s (%s)\n", ok ? "REJECTED (PASS)" : "ESCAPED (FAIL)", r.reason);
        free_cert(&t);
    }

    /* Tamper 3: Subspace distance collision (copy U_0 into U_1 -> exact d_c^2 = 0!) */
    {
        grassmann_cert_t t = clone_cert(base);
        for (size_t k = 0u; k < stride; ++k) {
            t.u_hi[stride + k] = t.u_hi[k];
            t.u_lo[stride + k] = t.u_lo[k];
        }
        verify_result_t r = verify_grassmann_cert(&t, 1);
        int ok = !r.passed;
        if (ok) ++rejected;
        printf("  [TAMPER-3 subspace collision] %s (%s)\n", ok ? "REJECTED (PASS)" : "ESCAPED (FAIL)", r.reason);
        free_cert(&t);
    }

    /* Tamper 4: Forged MIT target raised above certified dc2_lo by +1e-11 */
    {
        verify_result_t clean = verify_grassmann_cert(base, 0);
        grassmann_cert_t t = clone_cert(base);
        t.mit_dc2 = clean.dc2_hi + 1e-11;
        verify_result_t r = verify_grassmann_cert(&t, 1);
        int ok = !r.passed;
        if (ok) ++rejected;
        printf("  [TAMPER-4 forged baseline +1e-11] %s (%s)\n", ok ? "REJECTED (PASS)" : "ESCAPED (FAIL)", r.reason);
        free_cert(&t);
    }

    printf("[TAMPER-SUMMARY] %d / 4 attacks REJECTED\n", rejected);
    return (rejected == 4) ? 0 : 1;
}

static int run_self_test(void) {
    int fails = 0;
    printf("=== Standalone Strict ISO C11 Grassmannian Verifier Self-Test ===\n");

    {
        grassmann_cert_t ico;
        build_control_icosahedron(&ico);
        verify_result_t r = verify_grassmann_cert(&ico, 1);
        double err = fabs(r.dc2_lo - 0.8);
        int ok = r.passed && r.beat_mit && (err < 1e-15) && (r.max_ortho_err < 1e-29);
        printf("[CONTROL-1] Gr(1,3) N=6 icosahedron (exact 4/5): dc2=[%.16f, %.16f] ortho<=%.2e -> %s\n",
               r.dc2_lo, r.dc2_hi, r.max_ortho_err, ok ? "PASS" : "FAIL");
        if (!ok) ++fails;
        free_cert(&ico);
    }

    {
        grassmann_cert_t eq4;
        build_control_equiisoclinic_4_2_4(&eq4);
        verify_result_t r = verify_grassmann_cert(&eq4, 1);
        double err = fabs(r.dc2_lo - (4.0 / 3.0));
        int ok = r.passed && r.beat_mit && (err < 1e-15) && (r.max_ortho_err < 1e-29);
        printf("[CONTROL-2] Gr(2,4) N=4 equiisoclinic (exact 4/3): dc2=[%.16f, %.16f] ortho<=%.2e -> %s\n",
               r.dc2_lo, r.dc2_hi, r.max_ortho_err, ok ? "PASS" : "FAIL");
        if (!ok) ++fails;
        printf("[TAMPER-SUITE on Gr(2,4) N=4]\n");
        if (run_tamper_suite(&eq4) != 0) ++fails;
        free_cert(&eq4);
    }

    {
        grassmann_cert_t orth;
        build_control_orthogonal_6_2_3(&orth);
        verify_result_t r = verify_grassmann_cert(&orth, 1);
        int ok = r.passed && r.beat_mit && (fabs(r.dc2_lo - 2.0) < 1e-15) && (r.max_ortho_err < 1e-30);
        printf("[CONTROL-3] Gr(2,6) N=3 mutually orthogonal (exact 2): dc2=[%.16f, %.16f] ortho<=%.2e -> %s\n",
               r.dc2_lo, r.dc2_hi, r.max_ortho_err, ok ? "PASS" : "FAIL");
        if (!ok) ++fails;
        free_cert(&orth);
    }

    printf("=== SELF-TEST %s ===\n", (fails == 0) ? "ALL PASS" : "FAILED");
    return (fails == 0) ? 0 : 1;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr,
                "Usage:\n"
                "  %s --self-test\n"
                "  %s --tamper-test [<cert.json>]\n"
                "  %s <cert.json> [--no-beat-check]\n",
                argv[0], argv[0], argv[0]);
        return 1;
    }

    if (strcmp(argv[1], "--self-test") == 0) {
        return run_self_test();
    }

    if (strcmp(argv[1], "--tamper-test") == 0) {
        if (argc >= 3) {
            grassmann_cert_t c;
            char err[256] = {0};
            if (!load_cert_json(argv[2], &c, err, sizeof(err))) {
                fprintf(stderr, "LOAD ERROR: %s\n", err);
                return 1;
            }
            printf("=== Active 4/4 Tamper Test on %s ===\n", argv[2]);
            int rc = run_tamper_suite(&c);
            free_cert(&c);
            return rc;
        } else {
            grassmann_cert_t eq4;
            build_control_equiisoclinic_4_2_4(&eq4);
            printf("=== Active 4/4 Tamper Test on Built-In Control Gr(2,4) N=4 ===\n");
            int rc = run_tamper_suite(&eq4);
            free_cert(&eq4);
            return rc;
        }
    }

    int require_beat = 1;
    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "--no-beat-check") == 0) require_beat = 0;
    }

    grassmann_cert_t cert;
    char err[256] = {0};
    if (!load_cert_json(argv[1], &cert, err, sizeof(err))) {
        fprintf(stderr, "LOAD ERROR (%s): %s\n", argv[1], err);
        return 1;
    }

    verify_result_t r = verify_grassmann_cert(&cert, require_beat);
    printf("[%s] Gr(%u,%u) N=%u | dc2_lo=%.16f dc2_hi=%.16f | MIT=%.10f (delta=%+.12f) | ortho<=%.2e polar<=%.2e worst=(%u,%u) | %s\n",
           r.passed ? "PASS" : "FAIL",
           cert.n, cert.m, cert.N,
           r.dc2_lo, r.dc2_hi,
           cert.mit_dc2, r.dc2_lo - cert.mit_dc2,
           r.max_ortho_err, r.max_polar_shift,
           r.worst_i, r.worst_j,
           r.reason);
    free_cert(&cert);
    return r.passed ? 0 : 1;
}
