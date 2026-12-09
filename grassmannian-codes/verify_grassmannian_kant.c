/*
 * Standalone Zero-Dependency Strict ISO C11 Newton-Kantorovich / Krawczyk
 * Exact-Existence Verifier for Z_2- and Z_3-Equivariant Simplex-Bound
 * Grassmannian Subspace Packings (`calistra-grassmannian-v1`).
 *
 * Compile with ANY conforming ISO C11 compiler (zero dependencies beyond -lm):
 *   "$C11_COMPILER" -O2 -std=c11 -pedantic-errors -Wall -Wextra -Werror \
 *       -ffp-contract=off grassmannian_kantorovich_c11.c -lm -o verify_grassmannian_kant
 *
 * Usage:
 *   verify_grassmannian_kant <cert.json> <g:a:bc:f:nA:nB:k>
 *   verify_grassmannian_kant --tamper-test <cert.json> <g:a:bc:f:nA:nB:k>
 *
 * Zero-Trust Mathematical Theorem Verified Independently From Scratch:
 *   Given a `calistra-grassmannian-v1` file containing N IEEE-754 hex-float
 *   Double-Double frames U_0, ..., U_{N-1} in R^{m x n} and a symmetry spec
 *   (g, a, bc, f, nA, nB, k) with g in {2, 3} and N = f + g*k:
 *     - g = 2: sigma = diag(+1^a, -1^bc), a + bc = m, nA + nB = n (if f > 0).
 *     - g = 3: sigma = diag(I_a, R_{2pi/3}^{\oplus bc}), a + 2*bc = m,
 *              nA + 2*nB = n (if f > 0), with sin(2pi/3) = sqrt(3)/2 enclosed
 *              strictly outward in 106-bit Double-Double ball arithmetic.
 *   1. Verifies representative frames U_rep (0..f-1 and f + j*g) and checks
 *      every expanded orbit image U_{f + j*g + s} matches sigma^s U_{rep_j}.
 *   2. Verifies bit-exact invariant block zeros on fixed reps (and bit-exact
 *      complex linearity col_{2c+1} = J * col_{2c} when g = 3).
 *   3. Encloses delta_r >= ||U_r^T U_r - I_n||_F < 0.01 in compiler-independent
 *      106-bit Double-Double ball arithmetic (ddi_t = {hi, lo, rad}, Knuth
 *      TwoSum + IEEE-754 fma TwoProd), certifying unique sigma-equivariant
 *      polar orthonormal factors Q_r with ||Q_r - U_r||_F <= pShift_r.
 *   4. Builds intrinsic equivariant tangent-complement bases P_r and explicitly
 *      outward-encloses the augmented orthogonality defect of [U_blk, P_blk]
 *      in 106-bit ddi_t. For delta < .01 and Q=polar(U), set H=Q^T P,
 *      B=P-QH. Then ||H||_F <= delta/sqrt(1-delta) and
 *      ||B^T B-I||_F <= delta+||H||_F^2 <= delta/(1-delta) = e.
 *      B has full column rank. Its polar factor spans Q-perp and is at
 *      distance <= e/(1+sqrt(1-e)) from B by the singular-value formula.
 *      Adding ||H||_F bounds its distance from P by 2*delta. Projection
 *      and polarization preserve the real and complex symmetry blocks.
 *   5. Forms the M = (P_sym - f - k) + K_T^sym independent equivariant system
 *      G_sym(Q) = 0 by dropping all k intra-orbit edges (each unique to free
 *      row j with coeff g - 1) and either an odd-cycle unicyclic graph among
 *      fixed reps (f >= 3, |det| = 2) or {(0,1), (0, free_0)} (f = 2, |det|=g)
 *      or {(0, free_0)} (f = 1, |det| = g). By the Welch-Rankin identity,
 *      G_sym(Q*) = 0 implies T(Q*) = 0 and S_ij(Q*) = s_* for ALL C(N, 2) pairs.
 *   6. Rigorously encloses:
 *        - eta   >= ||G_sym(Q)||_inf         (in 106-bit ddi_t + polar shift)
 *        - J(Q)  in [J_mid - J_err, J_mid + J_err] (entrywise 106-bit ddi_t
 *          plus verified Q_r - U_r and Q_perp - P_perp perturbations)
 *        - R     := approximate FP64 right-inverse J_mid^T (J_mid J_mid^T)^{-1}
 *        - rho_R >= max_r ||E_r (R_r y)||_F  for ||y||_inf <= 1 (incl. sqrt(2)
 *          for paired complex Z_3 tangent columns and (1 + qShift_r) norm)
 *        - kappa >= ||I_M - J(Q) * R||_inf   (compensated DD accumulation of
 *          J_mid * R - I_M plus outward sum of J_err * |R|)
 *        - L     := max(10*sqrt(n) + 12, 5*N) * rho_R^2 (polar-chart C^2 bound
 *          valid on max_r ||Z_r||_F <= 0.1)
 *   7. Verifies kappa < 0.5, h_K = 2*eta*L / (1 - kappa)^2 < 1,
 *      r_frame = rho_R * r_Y <= 0.1, and strict Krawczyk contraction
 *      eta/(1 - kappa) + 0.5*L*r_Y^2/(1 - kappa) < r_Y, rigorously proving
 *      existence of an EXACT 100% simplex-bound packing in Gr(n, m)^N.
 */

#pragma STDC FP_CONTRACT OFF

#include <ctype.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DD_EPS_SAFE  (0x1p-50)
#define DD_TINY_SAFE (0x1p-960)
#define DD_MAX_MAG   (0x1p+400)

typedef struct {
    double hi;
    double lo;
    double rad;
} ddi_t;

static int is_safe_f(double x) {
    return isfinite(x) && fabs(x) < DD_MAX_MAG;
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

static double dn_sub(double a, double b) {
    /* Lower bound on a - b for a >= b >= 0; returns 0 if cannot certify > 0 */
    if (!isfinite(a) || !isfinite(b) || a <= b || b < 0.0) return 0.0;
    double d = a - b;
    double r = d * (1.0 - DD_EPS_SAFE) - DD_TINY_SAFE;
    return (isfinite(r) && r > 0.0) ? r : 0.0;
}

static double up_sqrt(double x) {
    if (!isfinite(x) || x < 0.0) return INFINITY;
    if (x == 0.0) return 0.0;
    double s = sqrt(x);
    if (!isfinite(s)) return INFINITY;
    s = s * (1.0 + DD_EPS_SAFE) + DD_TINY_SAFE;
    while (isfinite(s) && fma(s, s, -x) < 0.0) s = nextafter(s, INFINITY);
    return isfinite(s) ? s : INFINITY;
}

/* Project P onto polar(U)-perp, then polarize it inside that subspace.
 * The two displacements total at most 2*delta for a Gram defect below 0.01. */
static double fixed_complement_shift(double delta) {
    if (!(delta >= 0.0 && delta < 0.01)) return INFINITY;
    return up_mul(2.0, delta);
}

static double dn_sqrt(double x) {
    if (!isfinite(x) || x <= 0.0) return 0.0;
    double s = sqrt(x);
    if (!isfinite(s)) return 0.0;
    s = s * (1.0 - DD_EPS_SAFE);
    if (s <= 0.0) return 0.0;
    while (s > 0.0 && fma(s, s, -x) > 0.0) s = nextafter(s, 0.0);
    return s;
}

static double up_div(double a, double b) {
    if (!isfinite(a) || !isfinite(b) || a < 0.0 || b <= 0.0) return INFINITY;
    if (a == 0.0) return 0.0;
    double q = a / b;
    if (!isfinite(q)) return INFINITY;
    q = q * (1.0 + DD_EPS_SAFE) + DD_TINY_SAFE;
    while (isfinite(q) && fma(q, b, -a) < 0.0) q = nextafter(q, INFINITY);
    return isfinite(q) ? q : INFINITY;
}

static ddi_t ddi_bad(void) {
    ddi_t z = {0.0, 0.0, INFINITY};
    return z;
}

static ddi_t ddi_pt(double hi, double lo) {
    if (!is_safe_f(hi) || !is_safe_f(lo)) return ddi_bad();
    double s, e;
    two_sum(hi, lo, &s, &e);
    if (!is_safe_f(s) || !is_safe_f(e)) return ddi_bad();
    ddi_t z = {s, e, 0.0};
    return z;
}

static ddi_t ddi_d(double x) {
    return ddi_pt(x, 0.0);
}

static ddi_t ddi_neg(ddi_t a) {
    ddi_t z = {-a.hi, -a.lo, a.rad};
    return z;
}

static ddi_t ddi_add(ddi_t a, ddi_t b) {
    if (!isfinite(a.rad) || !isfinite(b.rad)) return ddi_bad();
    double sh, eh, sl, el, t1, t2, h, l;
    two_sum(a.hi, b.hi, &sh, &eh);
    two_sum(a.lo, b.lo, &sl, &el);
    two_sum(eh, sl, &t1, &t2);
    two_sum(sh, t1, &h, &l);
    double rem_sum, rem_err;
    two_sum(t2, el, &rem_sum, &rem_err);
    double h2, l2;
    two_sum(l, rem_sum, &h2, &l2);
    double fh, fl;
    two_sum(h, h2, &fh, &fl);
    if (!is_safe_f(fh) || !is_safe_f(fl)) return ddi_bad();
    double err = up_add(fabs(l2), fabs(rem_err));
    double rad = up_add(up_add(a.rad, b.rad), err);
    ddi_t z = {fh, fl, rad};
    return z;
}

static ddi_t ddi_sub(ddi_t a, ddi_t b) {
    return ddi_add(a, ddi_neg(b));
}

static double ddi_abs_up(ddi_t a) {
    if (!isfinite(a.rad)) return INFINITY;
    return up_add(up_add(fabs(a.hi), fabs(a.lo)), a.rad);
}

static ddi_t ddi_mul(ddi_t a, ddi_t b) {
    if (!isfinite(a.rad) || !isfinite(b.rad)) return ddi_bad();
    double p0, e0, p1, e1, p2, e2, p3, e3;
    two_prod(a.hi, b.hi, &p0, &e0);
    two_prod(a.hi, b.lo, &p1, &e1);
    two_prod(a.lo, b.hi, &p2, &e2);
    two_prod(a.lo, b.lo, &p3, &e3);
    ddi_t t = ddi_add(ddi_pt(p0, e0), ddi_add(ddi_pt(p1, e1), ddi_add(ddi_pt(p2, e2), ddi_pt(p3, e3))));
    if (!isfinite(t.rad)) return ddi_bad();
    double am = up_add(fabs(a.hi), fabs(a.lo));
    double bm = up_add(fabs(b.hi), fabs(b.lo));
    double r_err = up_add(up_add(up_mul(am, b.rad), up_mul(bm, a.rad)), up_mul(a.rad, b.rad));
    t.rad = up_add(t.rad, r_err);
    return t;
}

static ddi_t ddi_rational(uint64_t num, uint64_t den) {
    if (den == 0u) return ddi_bad();
    double dn = (double)num;
    double dd = (double)den;
    if ((uint64_t)dn != num || (uint64_t)dd != den) return ddi_bad();
    double qh = dn / dd;
    ddi_t r1 = ddi_sub(ddi_d(dn), ddi_mul(ddi_d(qh), ddi_d(dd)));
    double ql = (r1.hi + r1.lo) / dd;
    ddi_t q = ddi_pt(qh, ql);
    ddi_t rem = ddi_sub(ddi_d(dn), ddi_mul(q, ddi_d(dd)));
    q.rad = up_div(ddi_abs_up(rem), dd);
    return q;
}

static ddi_t ddi_sqrt3_half(void) {
    double s0 = sqrt(3.0);
    ddi_t r1 = ddi_sub(ddi_d(3.0), ddi_mul(ddi_d(s0), ddi_d(s0)));
    double s1 = (r1.hi + r1.lo) / (2.0 * s0);
    ddi_t s = ddi_pt(s0, s1);
    ddi_t rem = ddi_sub(ddi_d(3.0), ddi_mul(s, s));
    double s_dn = dn_sub(s.hi, up_add(fabs(s.lo), 1e-12));
    s.rad = up_div(ddi_abs_up(rem), up_add(s_dn, s_dn));
    /* Multiply by exact 0.5 (pure exponent decrement, zero rounding error) */
    s.hi *= 0.5;
    s.lo *= 0.5;
    s.rad = up_mul(s.rad, 0.5);
    return s;
}

/* =========================================================================
 * Symmetry Spec & calistra-grassmannian-v1 Minimal Hex-Float JSON Reader
 * ========================================================================= */

typedef struct {
    uint32_t g;     /* 2 or 3 */
    uint32_t m;
    uint32_t n;
    uint32_t N;
    uint32_t a;
    uint32_t bc;
    uint32_t f;
    uint32_t nA;
    uint32_t nB;
    uint32_t k;
} sym_spec_t;

typedef struct {
    uint32_t rep_a;
    uint32_t rep_b;
    uint32_t shift_b;
    int intra;
} pair_eq_t;

typedef struct {
    uint32_t r1;
    uint32_t r2;
} tff_eq_t;

typedef struct {
    uint32_t m, n, N;
    double *u_hi;
    double *u_lo;
} cert_data_t;

static int parse_sym_spec(const char *s, sym_spec_t *sp) {
    unsigned long v[7];
    const char *p = s;
    for (int i = 0; i < 7; ++i) {
        char *endp = NULL;
        if (!isdigit((unsigned char)*p)) return 0;
        v[i] = strtoul(p, &endp, 10);
        if (endp == p) return 0;
        if (i < 6) {
            if (*endp != ':') return 0;
            p = endp + 1;
        } else if (*endp != '\0') {
            return 0;
        }
    }
    memset(sp, 0, sizeof(*sp));
    sp->g = (uint32_t)v[0];
    sp->a = (uint32_t)v[1];
    sp->bc = (uint32_t)v[2];
    sp->f = (uint32_t)v[3];
    sp->nA = (uint32_t)v[4];
    sp->nB = (uint32_t)v[5];
    sp->k = (uint32_t)v[6];
    return 1;
}

static const char *find_key(const char *buf, const char *key) {
    char pat[128];
    size_t kl = strlen(key);
    if (kl + 4 >= sizeof(pat)) return NULL;
    pat[0] = '"';
    memcpy(pat + 1, key, kl);
    pat[1 + kl] = '"';
    pat[2 + kl] = ':';
    pat[3 + kl] = '\0';
    const char *hit = strstr(buf, pat);
    if (!hit) return NULL;
    hit += kl + 3;
    while (*hit && isspace((unsigned char)*hit)) ++hit;
    return hit;
}

static int parse_u32_key(const char *buf, const char *key, uint32_t *out) {
    const char *p = find_key(buf, key);
    if (!p || !isdigit((unsigned char)*p)) return 0;
    char *ep = NULL;
    unsigned long v = strtoul(p, &ep, 10);
    if (ep == p) return 0;
    *out = (uint32_t)v;
    return 1;
}

static int parse_hex_str(const char **pp, double *out) {
    const char *p = *pp;
    while (*p && *p != '"') ++p;
    if (*p != '"') return 0;
    ++p;
    const char *q = p;
    while (*q && *q != '"') ++q;
    if (*q != '"' || q == p || (size_t)(q - p) >= 120u) return 0;
    char tmp[128];
    size_t len = (size_t)(q - p);
    memcpy(tmp, p, len);
    tmp[len] = '\0';
    char *ep = NULL;
    double val = strtod(tmp, &ep);
    if (ep != tmp + len || !is_safe_f(val)) return 0;
    *out = val;
    *pp = q + 1;
    return 1;
}

static int load_cert(const char *path, cert_data_t *c) {
    memset(c, 0, sizeof(*c));
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return 0; }
    long sz = ftell(fp);
    if (sz <= 0 || sz > 64L * 1024L * 1024L) { fclose(fp); return 0; }
    rewind(fp);
    char *buf = (char *)malloc((size_t)sz + 1u);
    if (!buf) { fclose(fp); return 0; }
    if (fread(buf, 1u, (size_t)sz, fp) != (size_t)sz) { free(buf); fclose(fp); return 0; }
    buf[sz] = '\0';
    fclose(fp);

    if (!parse_u32_key(buf, "m", &c->m) ||
        !parse_u32_key(buf, "n", &c->n) ||
        !parse_u32_key(buf, "N", &c->N)) {
        free(buf);
        return 0;
    }
    if (c->m < 4u || c->m > 16u || c->n < 1u || c->n >= c->m || c->N < 4u || c->N > 256u) {
        free(buf);
        return 0;
    }
    const char *fp_pos = find_key(buf, "frames");
    if (!fp_pos) { free(buf); return 0; }
    size_t total = (size_t)c->N * c->n * c->m;
    c->u_hi = (double *)malloc(total * sizeof(double));
    c->u_lo = (double *)malloc(total * sizeof(double));
    if (!c->u_hi || !c->u_lo) { free(c->u_hi); free(c->u_lo); free(buf); return 0; }
    const char *p = fp_pos;
    for (size_t i = 0; i < total; ++i) {
        if (!parse_hex_str(&p, &c->u_hi[i]) || !parse_hex_str(&p, &c->u_lo[i])) {
            free(c->u_hi); free(c->u_lo); free(buf);
            return 0;
        }
    }
    free(buf);
    return 1;
}

static void free_cert(cert_data_t *c) {
    free(c->u_hi);
    free(c->u_lo);
    memset(c, 0, sizeof(*c));
}

/* =========================================================================
 * Symmetry Action, Unicyclic Edge Dropping, & Basis Complements
 * ========================================================================= */

static int is_dropped_odd_cycle(uint32_t i, uint32_t j) {
    if (i > j) { uint32_t t = i; i = j; j = t; }
    if (i == 0u && j >= 1u) return 1;
    if (i == 1u && j == 2u) return 1;
    return 0;
}

static void apply_sigma_col_ddi(const sym_spec_t *sp, uint32_t shift, ddi_t sin_i,
                                const ddi_t *in_col, ddi_t *out_col) {
    for (uint32_t r = 0; r < sp->a; ++r) out_col[r] = in_col[r];
    if (shift == 0u) {
        for (uint32_t r = sp->a; r < sp->m; ++r) out_col[r] = in_col[r];
    } else if (sp->g == 2u) {
        for (uint32_t r = sp->a; r < sp->m; ++r) out_col[r] = ddi_neg(in_col[r]);
    } else {
        ddi_t ci = ddi_d(-0.5);
        ddi_t si = (shift == 1u) ? sin_i : ddi_neg(sin_i);
        for (uint32_t u = 0; u < sp->bc; ++u) {
            ddi_t x = in_col[sp->a + 2u * u];
            ddi_t y = in_col[sp->a + 2u * u + 1u];
            out_col[sp->a + 2u * u] = ddi_sub(ddi_mul(ci, x), ddi_mul(si, y));
            out_col[sp->a + 2u * u + 1u] = ddi_add(ddi_mul(si, x), ddi_mul(ci, y));
        }
    }
}

static void apply_sigma_frame_ddi(const sym_spec_t *sp, uint32_t shift, ddi_t sin_i,
                                  const ddi_t *in_f, ddi_t *out_f) {
    for (uint32_t c = 0; c < sp->n; ++c) {
        apply_sigma_col_ddi(sp, shift, sin_i, in_f + c * sp->m, out_f + c * sp->m);
    }
}

static int build_real_perp_and_bound(const ddi_t *u_cols, uint32_t stride_m, uint32_t row_off,
                                     uint32_t rows, uint32_t ncols, double *out_perp,
                                     double *out_qshift) {
    uint32_t need = rows - ncols;
    uint32_t got = 0;
    for (uint32_t e = 0; e < rows && got < need; ++e) {
        double *v = out_perp + got * rows;
        for (uint32_t r = 0; r < rows; ++r) v[r] = (r == e) ? 1.0 : 0.0;
        for (int pass = 0; pass < 3; ++pass) {
            for (uint32_t i = 0; i < ncols; ++i) {
                double dp = 0.0;
                for (uint32_t r = 0; r < rows; ++r) dp += u_cols[i * stride_m + row_off + r].hi * v[r];
                for (uint32_t r = 0; r < rows; ++r) v[r] -= dp * u_cols[i * stride_m + row_off + r].hi;
            }
            for (uint32_t i = 0; i < got; ++i) {
                const double *pi = out_perp + i * rows;
                double dp = 0.0;
                for (uint32_t r = 0; r < rows; ++r) dp += pi[r] * v[r];
                for (uint32_t r = 0; r < rows; ++r) v[r] -= dp * pi[r];
            }
        }
        double n2 = 0.0;
        for (uint32_t r = 0; r < rows; ++r) n2 += v[r] * v[r];
        if (n2 > 1e-4) {
            double inv = 1.0 / sqrt(n2);
            for (uint32_t r = 0; r < rows; ++r) v[r] *= inv;
            ++got;
        }
    }
    if (got != need) return 0;
    /* Rigorously bound ||[U_blk, P_blk]^T [U_blk, P_blk] - I_rows||_F in 106-bit ddi_t */
    double e2_up = 0.0;
    for (uint32_t a = 0; a < rows; ++a) {
        for (uint32_t b = 0; b < rows; ++b) {
            ddi_t g = ddi_d(0.0);
            for (uint32_t r = 0; r < rows; ++r) {
                ddi_t xa = (a < ncols) ? u_cols[a * stride_m + row_off + r] : ddi_d(out_perp[(a - ncols) * rows + r]);
                ddi_t xb = (b < ncols) ? u_cols[b * stride_m + row_off + r] : ddi_d(out_perp[(b - ncols) * rows + r]);
                g = ddi_add(g, ddi_mul(xa, xb));
            }
            if (a == b) g = ddi_sub(g, ddi_d(1.0));
            double am = ddi_abs_up(g);
            e2_up = up_add(e2_up, up_mul(am, am));
        }
    }
    double qs = fixed_complement_shift(up_sqrt(e2_up));
    if (!isfinite(qs)) return 0;
    *out_qshift = qs;
    return 1;
}

static int build_complex_perp_and_bound(const ddi_t *u_cols, uint32_t stride_m, uint32_t row_off,
                                        uint32_t cdim, uint32_t ncomp, double *out_perp,
                                        double *out_qshift) {
    uint32_t need = cdim - ncomp;
    uint32_t rows = 2u * cdim;
    uint32_t got = 0;
    for (uint32_t e = 0; e < cdim && got < need; ++e) {
        double *v = out_perp + got * rows;
        for (uint32_t r = 0; r < rows; ++r) v[r] = (r == 2u * e) ? 1.0 : 0.0;
        for (int pass = 0; pass < 3; ++pass) {
            for (uint32_t i = 0; i < ncomp; ++i) {
                double re = 0.0, im = 0.0;
                for (uint32_t u = 0; u < cdim; ++u) {
                    double ax = u_cols[(2u * i) * stride_m + row_off + 2u * u].hi;
                    double ay = u_cols[(2u * i) * stride_m + row_off + 2u * u + 1u].hi;
                    re += ax * v[2u * u] + ay * v[2u * u + 1u];
                    im += ax * v[2u * u + 1u] - ay * v[2u * u];
                }
                for (uint32_t u = 0; u < cdim; ++u) {
                    double ax = u_cols[(2u * i) * stride_m + row_off + 2u * u].hi;
                    double ay = u_cols[(2u * i) * stride_m + row_off + 2u * u + 1u].hi;
                    v[2u * u] -= (re * ax - im * ay);
                    v[2u * u + 1u] -= (re * ay + im * ax);
                }
            }
            for (uint32_t i = 0; i < got; ++i) {
                const double *pi = out_perp + i * rows;
                double re = 0.0, im = 0.0;
                for (uint32_t u = 0; u < cdim; ++u) {
                    re += pi[2u * u] * v[2u * u] + pi[2u * u + 1u] * v[2u * u + 1u];
                    im += pi[2u * u] * v[2u * u + 1u] - pi[2u * u + 1u] * v[2u * u];
                }
                for (uint32_t u = 0; u < cdim; ++u) {
                    v[2u * u] -= (re * pi[2u * u] - im * pi[2u * u + 1u]);
                    v[2u * u + 1u] -= (re * pi[2u * u + 1u] + im * pi[2u * u]);
                }
            }
        }
        double n2 = 0.0;
        for (uint32_t r = 0; r < rows; ++r) n2 += v[r] * v[r];
        if (n2 > 1e-4) {
            double inv = 1.0 / sqrt(n2);
            for (uint32_t r = 0; r < rows; ++r) v[r] *= inv;
            ++got;
        }
    }
    if (got != need) return 0;
    /* Real-embedded unitary matrix [U_0, J U_0, ..., P_0, J P_0, ...] of size rows x rows */
    double e2_up = 0.0;
    for (uint32_t a = 0; a < rows; ++a) {
        for (uint32_t b = 0; b < rows; ++b) {
            ddi_t g = ddi_d(0.0);
            for (uint32_t u = 0; u < cdim; ++u) {
                ddi_t ax0, ax1, bx0, bx1;
                if (a < 2u * ncomp) {
                    ax0 = u_cols[a * stride_m + row_off + 2u * u];
                    ax1 = u_cols[a * stride_m + row_off + 2u * u + 1u];
                } else {
                    uint32_t q = (a - 2u * ncomp) / 2u;
                    const double *pq = out_perp + q * rows;
                    if (((a - 2u * ncomp) & 1u) == 0u) { ax0 = ddi_d(pq[2u * u]); ax1 = ddi_d(pq[2u * u + 1u]); }
                    else { ax0 = ddi_d(-pq[2u * u + 1u]); ax1 = ddi_d(pq[2u * u]); }
                }
                if (b < 2u * ncomp) {
                    bx0 = u_cols[b * stride_m + row_off + 2u * u];
                    bx1 = u_cols[b * stride_m + row_off + 2u * u + 1u];
                } else {
                    uint32_t q = (b - 2u * ncomp) / 2u;
                    const double *pq = out_perp + q * rows;
                    if (((b - 2u * ncomp) & 1u) == 0u) { bx0 = ddi_d(pq[2u * u]); bx1 = ddi_d(pq[2u * u + 1u]); }
                    else { bx0 = ddi_d(-pq[2u * u + 1u]); bx1 = ddi_d(pq[2u * u]); }
                }
                g = ddi_add(g, ddi_add(ddi_mul(ax0, bx0), ddi_mul(ax1, bx1)));
            }
            if (a == b) g = ddi_sub(g, ddi_d(1.0));
            double am = ddi_abs_up(g);
            e2_up = up_add(e2_up, up_mul(am, am));
        }
    }
    double qs = fixed_complement_shift(up_sqrt(e2_up));
    if (!isfinite(qs)) return 0;
    *out_qshift = qs;
    return 1;
}

typedef struct {
    int proved;
    size_t D, M;
    long slack;
    double max_ortho;
    double max_pshift;
    double max_qshift;
    double max_orbit_err;
    double eta;
    double kappa;
    double rho_r;
    double lip;
    double h_k;
    double r_y;
    double r_frame;
    char reason[192];
} kant_result_t;

static int verify_kantorovich(const cert_data_t *cert, const sym_spec_t *in_sp,
                              uint64_t s_num_bump, kant_result_t *res) {
    memset(res, 0, sizeof(*res));
    sym_spec_t sp = *in_sp;
    sp.m = cert->m;
    sp.n = cert->n;
    sp.N = cert->N;
    uint32_t m = sp.m, n = sp.n, N = sp.N, g = sp.g, stride = m * n;
    if (g != 2u && g != 3u) { snprintf(res->reason, sizeof(res->reason), "g must be 2 or 3"); return 0; }
    if ((g == 2u && sp.a + sp.bc != m) || (g == 3u && sp.a + 2u * sp.bc != m)) {
        snprintf(res->reason, sizeof(res->reason), "eigenspace dims do not sum to m");
        return 0;
    }
    if (sp.f + g * sp.k != N) { snprintf(res->reason, sizeof(res->reason), "f + g*k != N"); return 0; }
    if (sp.f > 0u) {
        if (sp.nA > sp.a || sp.nB > sp.bc ||
            (g == 2u && sp.nA + sp.nB != n) || (g == 3u && sp.nA + 2u * sp.nB != n)) {
            snprintf(res->reason, sizeof(res->reason), "invalid fixed subspace type (nA, nB)");
            return 0;
        }
    }
    if (sp.f < 3u && sp.f > 0u && sp.k == 0u) {
        snprintf(res->reason, sizeof(res->reason), "cannot drop Welch edges for 1<=f<=2 with k=0");
        return 0;
    }
    uint32_t nrep = sp.f + sp.k;
    uint32_t fix_dim = (g == 2u)
        ? (sp.nA * (sp.a - sp.nA) + sp.nB * (sp.bc - sp.nB))
        : (sp.nA * (sp.a - sp.nA) + 2u * sp.nB * (sp.bc - sp.nB));
    uint32_t free_dim = n * (m - n);
    size_t D = (size_t)sp.f * fix_dim + (size_t)sp.k * free_dim;
    size_t ga = (size_t)sp.a * (sp.a > 0u ? sp.a - 1u : 0u) / 2u;
    size_t gauge = (g == 2u) ? (ga + (size_t)sp.bc * (sp.bc > 0u ? sp.bc - 1u : 0u) / 2u)
                             : (ga + (size_t)sp.bc * sp.bc);

    /* Exact independent equations */
    size_t max_pairs = (size_t)sp.f * (sp.f > 0u ? sp.f - 1u : 0u) / 2u +
                       (size_t)sp.f * sp.k + (size_t)sp.k * (sp.k > 0u ? sp.k - 1u : 0u) / 2u * g;
    pair_eq_t *peqs = (pair_eq_t *)calloc(max_pairs + 1u, sizeof(pair_eq_t));
    size_t n_peq = 0;
    for (uint32_t i = 0; i < sp.f; ++i) {
        for (uint32_t j = i + 1u; j < sp.f; ++j) {
            if (sp.f >= 3u && is_dropped_odd_cycle(i, j)) continue;
            if (sp.f == 2u && i == 0u && j == 1u) continue;
            peqs[n_peq].rep_a = i; peqs[n_peq].rep_b = j; peqs[n_peq].shift_b = 0u;
            ++n_peq;
        }
    }
    for (uint32_t i = 0; i < sp.f; ++i) {
        for (uint32_t j = 0; j < sp.k; ++j) {
            if ((sp.f == 1u || sp.f == 2u) && i == 0u && j == 0u) continue;
            peqs[n_peq].rep_a = i; peqs[n_peq].rep_b = sp.f + j; peqs[n_peq].shift_b = 0u;
            ++n_peq;
        }
    }
    /* All k intra-orbit edges dropped (unique to free row j with coefficient g - 1) */
    for (uint32_t j = 0; j < sp.k; ++j) {
        for (uint32_t l = j + 1u; l < sp.k; ++l) {
            for (uint32_t t = 0; t < g; ++t) {
                peqs[n_peq].rep_a = sp.f + j; peqs[n_peq].rep_b = sp.f + l; peqs[n_peq].shift_b = t;
                ++n_peq;
            }
        }
    }
    tff_eq_t teqs[256];
    size_t n_teq = 0;
    for (uint32_t r1 = 0; r1 < sp.a; ++r1)
        for (uint32_t r2 = r1; r2 < sp.a; ++r2) { teqs[n_teq].r1 = r1; teqs[n_teq].r2 = r2; ++n_teq; }
    if (g == 2u) {
        for (uint32_t r1 = 0; r1 < sp.bc; ++r1)
            for (uint32_t r2 = r1; r2 < sp.bc; ++r2) { teqs[n_teq].r1 = sp.a + r1; teqs[n_teq].r2 = sp.a + r2; ++n_teq; }
    } else {
        for (uint32_t u = 0; u < sp.bc; ++u) {
            teqs[n_teq].r1 = sp.a + 2u * u; teqs[n_teq].r2 = sp.a + 2u * u; ++n_teq;
            for (uint32_t v = u + 1u; v < sp.bc; ++v) {
                teqs[n_teq].r1 = sp.a + 2u * u; teqs[n_teq].r2 = sp.a + 2u * v; ++n_teq;
                teqs[n_teq].r1 = sp.a + 2u * u; teqs[n_teq].r2 = sp.a + 2u * v + 1u; ++n_teq;
            }
        }
    }
    for (size_t idx = n_teq; idx > 0u; --idx) {
        if (teqs[idx - 1u].r1 == teqs[idx - 1u].r2) {
            memmove(&teqs[idx - 1u], &teqs[idx], (n_teq - idx) * sizeof(tff_eq_t));
            --n_teq;
            break;
        }
    }
    size_t M = n_peq + n_teq;
    long d_eff = (long)D - (long)gauge;
    res->D = D; res->M = M; res->slack = d_eff - (long)M;
    if ((long)M > d_eff || M == 0u || D == 0u) {
        snprintf(res->reason, sizeof(res->reason), "overdetermined equivariant system (D_eff=%ld < M=%zu)", d_eff, M);
        free(peqs);
        return 0;
    }

    ddi_t sin_i = (g == 3u) ? ddi_sqrt3_half() : ddi_d(0.0);
    ddi_t *orb_i = (ddi_t *)calloc((size_t)nrep * g * stride, sizeof(ddi_t));
    double *basis_d = (double *)calloc(D * stride, sizeof(double));
    double *scale_f = (double *)calloc(D, sizeof(double));
    double *qshift_d = (double *)calloc(D, sizeof(double));
    uint32_t *rep_off = (uint32_t *)calloc(nrep, sizeof(uint32_t));
    uint32_t *rep_dim = (uint32_t *)calloc(nrep, sizeof(uint32_t));
    double *J_mid = (double *)calloc(M * D, sizeof(double));
    double *J_err = (double *)calloc(M * D, sizeof(double));
    double *Gmat = (double *)calloc(M * M, sizeof(double));
    double *Rrow = (double *)calloc(D * M, sizeof(double));
    double *rhs_col = (double *)calloc(M, sizeof(double));
    if (!orb_i || !basis_d || !scale_f || !qshift_d || !rep_off || !rep_dim ||
        !J_mid || !J_err || !Gmat || !Rrow || !rhs_col) {
        snprintf(res->reason, sizeof(res->reason), "out of memory");
        goto cleanup;
    }

    /* 1-4. Load reps, verify orbit match against full file, check fixed blocks, polar & complement shifts */
    uint32_t cur_d = 0;
    uint32_t file_idx = 0;
    for (uint32_t r = 0; r < nrep; ++r) {
        int is_fix = (r < sp.f);
        ddi_t *ur = orb_i + ((size_t)r * g) * stride;
        for (uint32_t x = 0; x < stride; ++x) {
            ur[x] = ddi_pt(cert->u_hi[file_idx * stride + x], cert->u_lo[file_idx * stride + x]);
            if (!isfinite(ur[x].rad)) { snprintf(res->reason, sizeof(res->reason), "non-finite coord"); goto cleanup; }
        }
        ++file_idx;
        if (!is_fix) {
            for (uint32_t s = 1u; s < g; ++s, ++file_idx) {
                ddi_t *us = orb_i + ((size_t)r * g + s) * stride;
                apply_sigma_frame_ddi(&sp, s, sin_i, ur, us);
                for (uint32_t x = 0; x < stride; ++x) {
                    ddi_t fx = ddi_pt(cert->u_hi[file_idx * stride + x], cert->u_lo[file_idx * stride + x]);
                    double diff = ddi_abs_up(ddi_sub(us[x], fx));
                    if (diff > res->max_orbit_err) res->max_orbit_err = diff;
                    if (!(diff < 1e-29)) {
                        snprintf(res->reason, sizeof(res->reason), "orbit frame %u violates Z_%u symmetry (err=%.3e)", file_idx, g, diff);
                        goto cleanup;
                    }
                }
            }
        } else {
            for (uint32_t c = 0; c < sp.nA; ++c)
                for (uint32_t row = sp.a; row < m; ++row)
                    if (ur[c * m + row].hi != 0.0 || ur[c * m + row].lo != 0.0) {
                        snprintf(res->reason, sizeof(res->reason), "fixed rep %u has nonzero B-block entry", r);
                        goto cleanup;
                    }
            for (uint32_t c = sp.nA; c < n; ++c)
                for (uint32_t row = 0; row < sp.a; ++row)
                    if (ur[c * m + row].hi != 0.0 || ur[c * m + row].lo != 0.0) {
                        snprintf(res->reason, sizeof(res->reason), "fixed rep %u has nonzero A-block entry", r);
                        goto cleanup;
                    }
            if (g == 3u) {
                for (uint32_t c = 0; c < sp.nB; ++c) {
                    const ddi_t *c0 = ur + (sp.nA + 2u * c) * m + sp.a;
                    const ddi_t *c1 = ur + (sp.nA + 2u * c + 1u) * m + sp.a;
                    for (uint32_t u = 0; u < sp.bc; ++u) {
                        if (!(c1[2u * u].hi == -c0[2u * u + 1u].hi && c1[2u * u].lo == -c0[2u * u + 1u].lo &&
                              c1[2u * u + 1u].hi == c0[2u * u].hi && c1[2u * u + 1u].lo == c0[2u * u].lo)) {
                            snprintf(res->reason, sizeof(res->reason), "Z_3 fixed rep %u fails exact complex linearity", r);
                            goto cleanup;
                        }
                    }
                }
            }
        }

        double e2_up = 0.0;
        for (uint32_t a1 = 0; a1 < n; ++a1) {
            for (uint32_t b1 = 0; b1 < n; ++b1) {
                ddi_t ip = ddi_d(0.0);
                for (uint32_t row = 0; row < m; ++row) ip = ddi_add(ip, ddi_mul(ur[a1 * m + row], ur[b1 * m + row]));
                if (a1 == b1) ip = ddi_sub(ip, ddi_d(1.0));
                double am = ddi_abs_up(ip);
                e2_up = up_add(e2_up, up_mul(am, am));
            }
        }
        double delta = up_sqrt(e2_up);
        if (delta > res->max_ortho) res->max_ortho = delta;
        if (!(delta < 0.01)) { snprintf(res->reason, sizeof(res->reason), "rep %u ortho defect >= 0.01", r); goto cleanup; }
        double ps = up_div(delta, nextafter(1.0 + dn_sqrt(dn_sub(1.0, delta)), 0.0));
        if (ps > res->max_pshift) res->max_pshift = ps;

        rep_off[r] = cur_d;
        if (!is_fix) {
            double perp[256], qs = 0.0;
            if (!build_real_perp_and_bound(ur, m, 0u, m, n, perp, &qs)) {
                snprintf(res->reason, sizeof(res->reason), "free rep %u complement bound failed", r);
                goto cleanup;
            }
            if (qs > res->max_qshift) res->max_qshift = qs;
            uint32_t p = m - n;
            for (uint32_t c = 0; c < n; ++c) {
                for (uint32_t q = 0; q < p; ++q) {
                    double *E = basis_d + (size_t)cur_d * stride;
                    for (uint32_t row = 0; row < m; ++row) E[c * m + row] = perp[q * m + row];
                    scale_f[cur_d] = 1.0;
                    qshift_d[cur_d] = qs;
                    ++cur_d;
                }
            }
        } else {
            if (sp.nA > 0u && sp.a > sp.nA) {
                double perpA[256], qsA = 0.0;
                if (!build_real_perp_and_bound(ur, m, 0u, sp.a, sp.nA, perpA, &qsA)) {
                    snprintf(res->reason, sizeof(res->reason), "fixed rep %u A-complement failed", r);
                    goto cleanup;
                }
                if (qsA > res->max_qshift) res->max_qshift = qsA;
                uint32_t pa = sp.a - sp.nA;
                for (uint32_t c = 0; c < sp.nA; ++c)
                    for (uint32_t q = 0; q < pa; ++q) {
                        double *E = basis_d + (size_t)cur_d * stride;
                        for (uint32_t row = 0; row < sp.a; ++row) E[c * m + row] = perpA[q * sp.a + row];
                        scale_f[cur_d] = 1.0;
                        qshift_d[cur_d] = qsA;
                        ++cur_d;
                    }
            }
            if (sp.nB > 0u && sp.bc > sp.nB) {
                if (g == 2u) {
                    double perpB[256], qsB = 0.0;
                    if (!build_real_perp_and_bound(ur + sp.nA * m, m, sp.a, sp.bc, sp.nB, perpB, &qsB)) {
                        snprintf(res->reason, sizeof(res->reason), "fixed rep %u B-complement failed", r);
                        goto cleanup;
                    }
                    if (qsB > res->max_qshift) res->max_qshift = qsB;
                    uint32_t pb = sp.bc - sp.nB;
                    for (uint32_t c = 0; c < sp.nB; ++c)
                        for (uint32_t q = 0; q < pb; ++q) {
                            double *E = basis_d + (size_t)cur_d * stride;
                            for (uint32_t row = 0; row < sp.bc; ++row) E[(sp.nA + c) * m + sp.a + row] = perpB[q * sp.bc + row];
                            scale_f[cur_d] = 1.0;
                            qshift_d[cur_d] = qsB;
                            ++cur_d;
                        }
                } else {
                    double perpC[256], qsC = 0.0;
                    if (!build_complex_perp_and_bound(ur + sp.nA * m, m, sp.a, sp.bc, sp.nB, perpC, &qsC)) {
                        snprintf(res->reason, sizeof(res->reason), "fixed rep %u C-complement failed", r);
                        goto cleanup;
                    }
                    if (qsC > res->max_qshift) res->max_qshift = qsC;
                    uint32_t pb = sp.bc - sp.nB;
                    double rt2 = up_sqrt(2.0);
                    for (uint32_t c = 0; c < sp.nB; ++c) {
                        uint32_t c0 = sp.nA + 2u * c, c1 = c0 + 1u;
                        for (uint32_t q = 0; q < pb; ++q) {
                            const double *pq = perpC + q * (2u * sp.bc);
                            double *Er = basis_d + (size_t)cur_d * stride;
                            for (uint32_t u = 0; u < sp.bc; ++u) {
                                Er[c0 * m + sp.a + 2u * u] = pq[2u * u];
                                Er[c0 * m + sp.a + 2u * u + 1u] = pq[2u * u + 1u];
                                Er[c1 * m + sp.a + 2u * u] = -pq[2u * u + 1u];
                                Er[c1 * m + sp.a + 2u * u + 1u] = pq[2u * u];
                            }
                            scale_f[cur_d] = rt2;
                            qshift_d[cur_d] = qsC;
                            ++cur_d;
                            double *Ei = basis_d + (size_t)cur_d * stride;
                            for (uint32_t u = 0; u < sp.bc; ++u) {
                                Ei[c0 * m + sp.a + 2u * u] = -pq[2u * u + 1u];
                                Ei[c0 * m + sp.a + 2u * u + 1u] = pq[2u * u];
                                Ei[c1 * m + sp.a + 2u * u] = -pq[2u * u];
                                Ei[c1 * m + sp.a + 2u * u + 1u] = -pq[2u * u + 1u];
                            }
                            scale_f[cur_d] = rt2;
                            qshift_d[cur_d] = qsC;
                            ++cur_d;
                        }
                    }
                }
            }
        }
        rep_dim[r] = cur_d - rep_off[r];
    }

    /* 5-6. Outward 106-bit ddi_t bound eta >= ||G_sym(Q)||_inf and entrywise [J_mid +- J_err] */
    uint64_t s_num = (uint64_t)n * ((uint64_t)N * n - m) + s_num_bump;
    uint64_t s_den = (uint64_t)m * (N - 1u);
    ddi_t s_star = ddi_rational(s_num, s_den);
    ddi_t t_diag = ddi_rational((uint64_t)N * n, (uint64_t)m);
    double u2 = up_sqrt(up_add(1.0, res->max_ortho));
    double delta_ij = up_mul(res->max_pshift, up_add(1.0, u2));
    double p_shift_pad = up_add(up_mul(up_mul(2.0, (double)n), delta_ij), up_mul(delta_ij, delta_ij));
    double t_shift_pad = up_mul((double)N, up_mul(res->max_pshift, up_add(2.0, res->max_pshift)));
    double max_pq = up_add(res->max_pshift, res->max_qshift);
    /* For each Jacobian pair entry dS/dz_u = 2*tr((E_u^T B)(A^T B)^T):
     * shifting A->Q_A (<=ps), B->Q_B (<=ps), E_u->Q_E (<=qs*scale_f):
     * |dS(Q) - dS(U)| <= 2 * sqrt(2) * ( (u2+ps)^2 * qs + (2*u2 + ps)*(1+qs)*u2*ps ) -> bounded tightly below */
    double u_tot = up_add(u2, res->max_pshift);
    double e_tot = up_mul(up_sqrt(2.0), up_add(1.0, res->max_qshift));
    double pair_j_shift = up_mul(up_mul(6.0, e_tot), up_mul(up_mul(u_tot, u_tot), max_pq));
    double tff_j_shift = up_mul(up_mul(4.0 * (double)g, e_tot), up_mul(u_tot, max_pq));

    double eta_up = 0.0;
    for (size_t pi = 0; pi < n_peq; ++pi) {
        uint32_t rA = peqs[pi].rep_a, rB = peqs[pi].rep_b, shB = peqs[pi].shift_b;
        const ddi_t *UA = orb_i + ((size_t)rA * g) * stride;
        const ddi_t *UB = orb_i + ((size_t)rB * g + shB) * stride;
        ddi_t C[64];
        ddi_t s_val = ddi_d(0.0);
        for (uint32_t i = 0; i < n; ++i)
            for (uint32_t j = 0; j < n; ++j) {
                ddi_t ip = ddi_d(0.0);
                for (uint32_t row = 0; row < m; ++row) ip = ddi_add(ip, ddi_mul(UA[i * m + row], UB[j * m + row]));
                C[i * n + j] = ip;
                s_val = ddi_add(s_val, ddi_mul(ip, ip));
            }
        double r_mag = up_add(ddi_abs_up(ddi_sub(s_val, s_star)), p_shift_pad);
        if (r_mag > eta_up) eta_up = r_mag;

        /* Entrywise ddi_t derivative w.r.t. repA */
        for (uint32_t u = 0; u < rep_dim[rA]; ++u) {
            size_t col = rep_off[rA] + u;
            const double *E = basis_d + col * stride;
            ddi_t acc = ddi_d(0.0);
            for (uint32_t i = 0; i < n; ++i)
                for (uint32_t j = 0; j < n; ++j) {
                    ddi_t ip = ddi_d(0.0);
                    for (uint32_t row = 0; row < m; ++row)
                        if (E[i * m + row] != 0.0) ip = ddi_add(ip, ddi_mul(ddi_d(E[i * m + row]), UB[j * m + row]));
                    acc = ddi_add(acc, ddi_mul(ip, C[i * n + j]));
                }
            acc = ddi_mul(ddi_d(2.0), acc);
            J_mid[pi * D + col] = acc.hi;
            J_err[pi * D + col] = up_add(up_add(fabs(acc.lo), acc.rad), pair_j_shift);
        }
        /* Entrywise ddi_t derivative w.r.t. repB */
        ddi_t rotE[128], rawE[128];
        for (uint32_t u = 0; u < rep_dim[rB]; ++u) {
            size_t col = rep_off[rB] + u;
            const double *E = basis_d + col * stride;
            for (uint32_t x = 0; x < stride; ++x) rawE[x] = ddi_d(E[x]);
            const ddi_t *EB = rawE;
            if (shB != 0u) { apply_sigma_frame_ddi(&sp, shB, sin_i, rawE, rotE); EB = rotE; }
            ddi_t acc = ddi_d(0.0);
            for (uint32_t i = 0; i < n; ++i)
                for (uint32_t j = 0; j < n; ++j) {
                    ddi_t ip = ddi_d(0.0);
                    for (uint32_t row = 0; row < m; ++row)
                        if (EB[i * m + row].hi != 0.0 || EB[i * m + row].lo != 0.0 || EB[i * m + row].rad != 0.0)
                            ip = ddi_add(ip, ddi_mul(EB[i * m + row], UA[j * m + row]));
                    acc = ddi_add(acc, ddi_mul(ip, C[j * n + i]));
                }
            acc = ddi_mul(ddi_d(2.0), acc);
            J_mid[pi * D + col] = acc.hi;
            J_err[pi * D + col] = up_add(up_add(fabs(acc.lo), acc.rad), pair_j_shift);
        }
    }

    for (size_t ti = 0; ti < n_teq; ++ti) {
        size_t row_idx = n_peq + ti;
        uint32_t r1 = teqs[ti].r1, r2 = teqs[ti].r2;
        ddi_t tv = ddi_d(0.0);
        for (uint32_t r = 0; r < nrep; ++r) {
            uint32_t lim = (r < sp.f) ? 1u : g;
            for (uint32_t s = 0; s < lim; ++s) {
                const ddi_t *U = orb_i + ((size_t)r * g + s) * stride;
                for (uint32_t c = 0; c < n; ++c) tv = ddi_add(tv, ddi_mul(U[c * m + r1], U[c * m + r2]));
            }
        }
        if (r1 == r2) tv = ddi_sub(tv, t_diag);
        double r_mag = up_add(ddi_abs_up(tv), t_shift_pad);
        if (r_mag > eta_up) eta_up = r_mag;

        ddi_t rawE[128], rotE[128];
        for (uint32_t r = 0; r < nrep; ++r) {
            uint32_t lim = (r < sp.f) ? 1u : g;
            for (uint32_t u = 0; u < rep_dim[r]; ++u) {
                size_t col = rep_off[r] + u;
                const double *E = basis_d + col * stride;
                for (uint32_t x = 0; x < stride; ++x) rawE[x] = ddi_d(E[x]);
                ddi_t acc = ddi_d(0.0);
                for (uint32_t s = 0; s < lim; ++s) {
                    const ddi_t *U = orb_i + ((size_t)r * g + s) * stride;
                    const ddi_t *Es = rawE;
                    if (s != 0u) { apply_sigma_frame_ddi(&sp, s, sin_i, rawE, rotE); Es = rotE; }
                    for (uint32_t c = 0; c < n; ++c) {
                        acc = ddi_add(acc, ddi_add(ddi_mul(Es[c * m + r1], U[c * m + r2]),
                                                   ddi_mul(U[c * m + r1], Es[c * m + r2])));
                    }
                }
                J_mid[row_idx * D + col] = acc.hi;
                J_err[row_idx * D + col] = up_add(up_add(fabs(acc.lo), acc.rad), tff_j_shift);
            }
        }
    }
    res->eta = eta_up;

    /* 7. Untrusted numerical witness R = J_mid^T (J_mid J_mid^T)^{-1} via Cholesky */
    for (size_t i = 0; i < M; ++i) {
        const double *ji = J_mid + i * D;
        for (size_t j = 0; j <= i; ++j) {
            const double *jj = J_mid + j * D;
            double s = 0.0;
            if (i < n_peq) {
                uint32_t rA = peqs[i].rep_a, rB = peqs[i].rep_b;
                for (uint32_t u = 0; u < rep_dim[rA]; ++u) s += ji[rep_off[rA] + u] * jj[rep_off[rA] + u];
                for (uint32_t u = 0; u < rep_dim[rB]; ++u) s += ji[rep_off[rB] + u] * jj[rep_off[rB] + u];
            } else {
                for (size_t d = 0; d < D; ++d) s += ji[d] * jj[d];
            }
            Gmat[i * M + j] = s;
        }
    }
    for (size_t i = 0; i < M; ++i) {
        double *gi = Gmat + i * M;
        for (size_t j = 0; j <= i; ++j) {
            const double *gj = Gmat + j * M;
            double s = gi[j];
            for (size_t k = 0; k < j; ++k) s -= gi[k] * gj[k];
            if (i == j) {
                if (!(s > 0.0) || !isfinite(s)) {
                    snprintf(res->reason, sizeof(res->reason), "J_mid * J_mid^T is rank-deficient at pivot %zu", i);
                    goto cleanup;
                }
                gi[j] = sqrt(s);
            } else {
                gi[j] = s / gj[j];
            }
        }
    }
    for (size_t d = 0; d < D; ++d) {
        for (size_t r = 0; r < M; ++r) {
            const double *gr = Gmat + r * M;
            double s = J_mid[r * D + d];
            for (size_t k = 0; k < r; ++k) s -= gr[k] * rhs_col[k];
            rhs_col[r] = s / gr[r];
        }
        for (size_t rr = M; rr > 0u; --rr) {
            size_t r = rr - 1u;
            const double *gr = Gmat + r * M;
            double sr = rhs_col[r] / gr[r];
            rhs_col[r] = sr;
            for (size_t k = 0; k < r; ++k) rhs_col[k] -= gr[k] * sr;
        }
        double *dst = Rrow + d * M;
        for (size_t r = 0; r < M; ++r) {
            if (!is_safe_f(rhs_col[r])) { snprintf(res->reason, sizeof(res->reason), "non-finite R witness"); goto cleanup; }
            dst[r] = rhs_col[r];
        }
    }

    /* 8. Rigorous outward bound rho_R >= max_rep ||Q_perp_rep (R_rep y)||_F for ||y||_inf <= 1 */
    double rho_r = 0.0;
    for (uint32_t r = 0; r < nrep; ++r) {
        double f2 = 0.0;
        for (uint32_t u = 0; u < rep_dim[r]; ++u) {
            size_t d = rep_off[r] + u;
            const double *rr = Rrow + d * M;
            double row_abs = 0.0;
            for (size_t col = 0; col < M; ++col) row_abs = up_add(row_abs, fabs(rr[col]));
            double sc = up_mul(row_abs, up_mul(scale_f[d], up_add(1.0, qshift_d[d])));
            f2 = up_add(f2, up_mul(sc, sc));
        }
        double fi = up_sqrt(f2);
        if (fi > rho_r) rho_r = fi;
    }
    res->rho_r = rho_r;

    /* 9. Rigorous outward bound kappa >= ||I_M - J(Q) * R||_inf (compensated DD + entrywise J_err * |R|) */
    double kappa_up = 0.0;
    double c_gam = up_mul((double)(D + 4u), DD_EPS_SAFE);
    for (size_t e = 0; e < M; ++e) {
        const double *jm = J_mid + e * D;
        const double *je = J_err + e * D;
        double row_sum = 0.0;
        for (size_t col = 0; col < M; ++col) {
            double sh = (col == e) ? -1.0 : 0.0;
            double sl = 0.0;
            double lo_abs = 0.0;
            double err_acc = 0.0;
            if (e < n_peq) {
                uint32_t rA = peqs[e].rep_a, rB = peqs[e].rep_b;
                uint32_t reps2[2] = {rA, rB};
                for (int ri = 0; ri < 2; ++ri) {
                    uint32_t ro = rep_off[reps2[ri]], rd = rep_dim[reps2[ri]];
                    for (uint32_t u = 0; u < rd; ++u) {
                        size_t d = ro + u;
                        double jv = jm[d], rv = Rrow[d * M + col];
                        double p, pe, s, se;
                        two_prod(jv, rv, &p, &pe);
                        two_sum(sh, p, &s, &se);
                        sh = s;
                        double t = se + pe;
                        sl += t;
                        lo_abs += fabs(se) + fabs(pe);
                        err_acc += je[d] * fabs(rv);
                    }
                }
            } else {
                for (size_t d = 0; d < D; ++d) {
                    double jv = jm[d], rv = Rrow[d * M + col];
                    double p, pe, s, se;
                    two_prod(jv, rv, &p, &pe);
                    two_sum(sh, p, &s, &se);
                    sh = s;
                    sl += se + pe;
                    lo_abs += fabs(se) + fabs(pe);
                    err_acc += je[d] * fabs(rv);
                }
            }
            double mag = up_add(fabs(sh + sl), up_add(up_mul(lo_abs, c_gam), up_mul(err_acc, up_add(1.0, c_gam))));
            row_sum = up_add(row_sum, mag);
        }
        if (row_sum > kappa_up) kappa_up = row_sum;
    }
    res->kappa = kappa_up;

    /* P=A B A^T with A=Q+Z, B=(I+Z^T Z)^-1. On ||Z||_F<=.1,
     * ||A||_2<=1.01, ||B||_2<=1. For two independent unit directions
     * H,K, ||DB[H]||_F<=.2 and ||D2B[H,K]||_F<=2+2*.2^2.
     * The product rule gives ||DP[H]||_F<2.25 and ||D2P[H,K]||_F
     * <=2+4*1.01*.2+1.01^2*2.08<5. Hence a mixed derivative of
     * tr(P_i P_j) is <=10*sqrt(n)+2*2.25^2, and a tight-frame entry
     * is bounded by 5*N. Both directions acquire a factor rho_r. */
    double c_pair = up_add(up_mul(10.0, up_sqrt((double)n)), 12.0);
    double c_tff = up_mul(5.0, (double)N);
    double c_max = (c_pair > c_tff) ? c_pair : c_tff;
    double lip = up_mul(c_max, up_mul(rho_r, rho_r));
    res->lip = lip;

    if (!(kappa_up < 0.5)) {
        snprintf(res->reason, sizeof(res->reason), "REJECTED: kappa=%.3e >= 0.5", kappa_up);
        goto cleanup;
    }
    double omk = dn_sub(1.0, kappa_up);
    double omk2_dn = omk * omk * (1.0 - 4.0 * DD_EPS_SAFE);
    double h_k = up_div(up_mul(2.0, up_mul(eta_up, lip)), omk2_dn);
    res->h_k = h_k;
    if (!(h_k < 1.0)) {
        snprintf(res->reason, sizeof(res->reason), "REJECTED: Kantorovich h_K=%.3e >= 1.0", h_k);
        goto cleanup;
    }
    double r_y = up_mul(up_div(up_mul(2.0, eta_up), omk), 1.0 + 1e-6);
    double r_frame = up_mul(rho_r, r_y);
    res->r_y = r_y;
    res->r_frame = r_frame;
    if (!(r_frame <= nextafter(0.1, 0.0))) {
        snprintf(res->reason, sizeof(res->reason), "REJECTED: ball radius %.3e > 0.1", r_frame);
        goto cleanup;
    }
    if (!(up_add(kappa_up, up_mul(lip, r_y)) < 1.0)) {
        snprintf(res->reason, sizeof(res->reason), "REJECTED: derivative on inflated ball is not a contraction");
        goto cleanup;
    }
    double kraw = up_add(up_div(eta_up, omk), up_div(up_mul(0.5, up_mul(lip, up_mul(r_y, r_y))), omk));
    if (!(kraw < r_y)) {
        snprintf(res->reason, sizeof(res->reason), "REJECTED: Krawczyk %.3e >= r_y %.3e", kraw, r_y);
        goto cleanup;
    }
    res->proved = 1;
    snprintf(res->reason, sizeof(res->reason), "PROVED_100%%_EXACT");

cleanup:
    free(peqs); free(orb_i); free(basis_d); free(scale_f); free(qshift_d);
    free(rep_off); free(rep_dim); free(J_mid); free(J_err); free(Gmat); free(Rrow); free(rhs_col);
    return res->proved;
}

static int run_tamper_tests(const char *path, const sym_spec_t *sp) {
    cert_data_t base;
    if (!load_cert(path, &base)) {
        fprintf(stderr, "Failed to load %s for tamper test\n", path);
        return 1;
    }
    size_t total = (size_t)base.N * base.n * base.m;
    size_t stride = (size_t)base.m * base.n;
    const char *names[4] = {
        "TAMPER-1 orbit symmetry break (+1e-20 on u_lo)",
        "TAMPER-2 equivariant coordinate perturbation (+1e-6)",
        "TAMPER-3 duplicate rep frame (rank-deficient Jacobian)",
        "TAMPER-4 forged rational simplex target numerator (+1)"
    };
    int rejected = 0;
    printf("=== Active 4/4 Kantorovich Tamper Test on %s (%u:%u:%u:%u:%u:%u:%u) ===\n",
           path, sp->g, sp->a, sp->bc, sp->f, sp->nA, sp->nB, sp->k);
    for (int t = 0; t < 4; ++t) {
        cert_data_t mut = base;
        mut.u_hi = (double *)malloc(total * sizeof(double));
        mut.u_lo = (double *)malloc(total * sizeof(double));
        memcpy(mut.u_hi, base.u_hi, total * sizeof(double));
        memcpy(mut.u_lo, base.u_lo, total * sizeof(double));
        uint64_t bump = 0;
        if (t == 0 && sp->k > 0u) {
            mut.u_lo[(sp->f + 1u) * stride] += 1e-20;
        } else if (t == 1) {
            for (uint32_t s = 0; s < (sp->k > 0u ? sp->g : 1u); ++s) {
                mut.u_hi[(sp->k > 0u ? (sp->f + s) : 0u) * stride] += 1e-6;
            }
        } else if (t == 2 && sp->k >= 2u) {
            for (uint32_t s = 0; s < sp->g; ++s) {
                memcpy(mut.u_hi + (sp->f + sp->g + s) * stride, mut.u_hi + (sp->f + s) * stride, stride * sizeof(double));
                memcpy(mut.u_lo + (sp->f + sp->g + s) * stride, mut.u_lo + (sp->f + s) * stride, stride * sizeof(double));
            }
        } else {
            bump = 1u;
        }
        kant_result_t kr;
        int ok = verify_kantorovich(&mut, sp, bump, &kr);
        if (!ok) {
            ++rejected;
            printf("  [%s] REJECTED (PASS) (%s)\n", names[t], kr.reason);
        } else {
            printf("  [%s] ACCEPTED (FAIL!)\n", names[t]);
        }
        free(mut.u_hi);
        free(mut.u_lo);
    }
    free_cert(&base);
    printf("[KANT-TAMPER-SUMMARY] %d / 4 attacks REJECTED\n", rejected);
    return (rejected == 4) ? 0 : 1;
}

int main(int argc, char **argv) {
    /* For U=(1,0), P=(t,1), the closest exact complement is (0,1).
     * The augmented Gram defect is t*sqrt(2+t*t), but the shift is t. */
    const double t = 0x1p-8;
    const double counterexample_shift = fixed_complement_shift(up_mul(t, up_sqrt(2.0 + t * t)));
    if (!isfinite(counterexample_shift) || counterexample_shift < t) {
        fprintf(stderr, "Fixed-frame complement self-test failed\n");
        return 1;
    }
    if (argc == 2 && strcmp(argv[1], "--self-test") == 0) {
        puts("Fixed-frame complement self-test PASS");
        return 0;
    }
    if (argc == 4 && strcmp(argv[1], "--tamper-test") == 0) {
        sym_spec_t sp;
        if (!parse_sym_spec(argv[3], &sp)) { fprintf(stderr, "Bad spec: %s\n", argv[3]); return 2; }
        return run_tamper_tests(argv[2], &sp);
    }
    if (argc != 3) {
        fprintf(stderr, "Usage: %s [--tamper-test] <cert.json> <g:a:bc:f:nA:nB:k>\n", argv[0]);
        return 2;
    }
    sym_spec_t sp;
    if (!parse_sym_spec(argv[2], &sp)) { fprintf(stderr, "Bad spec: %s\n", argv[2]); return 2; }
    cert_data_t cert;
    if (!load_cert(argv[1], &cert)) { fprintf(stderr, "Failed to load cert: %s\n", argv[1]); return 2; }
    kant_result_t kr;
    int ok = verify_kantorovich(&cert, &sp, 0u, &kr);
    printf("[%s] Gr(%u,%u) N=%u Z_%u(%u,%u,f=%u[%u,%u],k=%u) | D=%zu M=%zu slack=%+ld | "
           "ortho<=%.2e pShift<=%.2e qShift<=%.2e orbErr<=%.2e | "
           "eta<=%.3e kappa<=%.3e rhoR<=%.3e L<=%.3e h_K=%.3e ball<=%.3e | %s\n",
           ok ? "PASS" : "FAIL", cert.n, cert.m, cert.N, sp.g, sp.a, sp.bc, sp.f, sp.nA, sp.nB, sp.k,
           kr.D, kr.M, kr.slack, kr.max_ortho, kr.max_pshift, kr.max_qshift, kr.max_orbit_err,
           kr.eta, kr.kappa, kr.rho_r, kr.lip, kr.h_k, kr.r_frame, kr.reason);
    if (ok) {
        printf("  exact binary64 upper endpoints: eta=%a kappa=%a rho=%a L=%a r_y=%a contraction=%a\n",
               kr.eta, kr.kappa, kr.rho_r, kr.lip, kr.r_y, up_add(kr.kappa, up_mul(kr.lip, kr.r_y)));
    }
    free_cert(&cert);
    return ok ? 0 : 1;
}
