/* ============================================================================
 * Calistra Standalone Zero-Dependency ISO C11 Radii-Polynomial Verifier
 * (Standalone ISO C11 `verify_cblw1.c`)
 * ============================================================================
 * Build cleanly with ANY standard C11 compiler (ZERO C++, ZERO external libs):
 *   cc -O2 -std=c11 -ffp-contract=off cblw1_verify.c -lm -o cblw1_verify
 *
 * Independent Zero-Trust Mathematical Referee:
 *   1. Verifies FIPS 180-4 SHA-256 integrity of the `.cblw1` proof bundle.
 *   2. Rejects any bundle not marked certified (`flags & 1`) or with non-zero
 *      refusal code — never accepts uncertified floating-point residuals!
 *   3. Independently RECOMPUTES from scratch from raw spectral profile `aBar`
 *      and approximate inverse `A` in strict outward-rounded C11 interval
 *      arithmetic (`#pragma STDC FP_CONTRACT OFF`, `nextafter` ULP widening):
 *        - Exact finite + tail spectral PDE residual F(aBar) and Y0
 *        - Exact finite Jacobian DF_fin(aBar) and Z0 = ||I - A_fin DF_fin||_X
 *        - Exact tail coupling & infinite-tail operator bound Z1
 *        - Exact bilinear Lipschitz bound Z2
 *   4. Certifies strictly in outward-rounded arithmetic:
 *        - p(r0) = Y0 + (Z0 + Z1 - 1)*r0 + Z2*r0^2 < 0
 *        - kappa(r0) = Z0 + Z1 + 2*Z2*r0 < 1
 *        - r0 > 0 and non-triviality margin > 0 (when applicable).
 *   5. Optional `--tamper-test` proves single-bit tamper rejection!
 *   6. Pure-inviscid gCLM bundles additionally get a certified enclosure of the
 *      scaling exponent beta* (`--expect-beta pos|neg` makes its sign a hard gate),
 *      `--ivt lo bridge hi` checks every hypothesis of the critical-threshold
 *      Intermediate Value Theorem, and `--chain p1 p2 ...` re-verifies and glues a
 *      whole paving into one continuous branch.
 * ============================================================================ */

#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ============================================================================
 * 1. Standalone FIPS 180-4 SHA-256 (Pure ISO C11 Reference Implementation)
 * ============================================================================ */

typedef struct {
    uint32_t h[8];
    uint8_t buf[64];
    size_t len;
    uint64_t total_bits;
} sha256_ctx;

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static const uint32_t kSha256K[64] = {
    0x428a2f98u,0x71374491u,0xb5c0fbcfu,0xe9b5dba5u,0x3956c25bu,0x59f111f1u,0x923f82a4u,0xab1c5ed5u,
    0xd807aa98u,0x12835b01u,0x243185beu,0x550c7dc3u,0x72be5d74u,0x80deb1feu,0x9bdc06a7u,0xc19bf174u,
    0xe49b69c1u,0xefbe4786u,0x0fc19dc6u,0x240ca1ccu,0x2de92c6fu,0x4a7484aau,0x5cb0a9dcu,0x76f988dau,
    0x983e5152u,0xa831c66du,0xb00327c8u,0xbf597fc7u,0xc6e00bf3u,0xd5a79147u,0x06ca6351u,0x14292967u,
    0x27b70a85u,0x2e1b2138u,0x4d2c6dfcu,0x53380d13u,0x650a7354u,0x766a0abbu,0x81c2c92eu,0x92722c85u,
    0xa2bfe8a1u,0xa81a664bu,0xc24b8b70u,0xc76c51a3u,0xd192e819u,0xd6990624u,0xf40e3585u,0x106aa070u,
    0x19a4c116u,0x1e376c08u,0x2748774cu,0x34b0bcb5u,0x391c0cb3u,0x4ed8aa4au,0x5b9cca4fu,0x682e6ff3u,
    0x748f82eeu,0x78a5636fu,0x84c87814u,0x8cc70208u,0x90befffau,0xa4506cebu,0xbef9a3f7u,0xc67178f2u
};

static void sha256_block(uint32_t h[8], const uint8_t blk[64]) {
    uint32_t w[64];
    for (int i = 0; i < 16; ++i) {
        w[i] = ((uint32_t)blk[4 * i] << 24) | ((uint32_t)blk[4 * i + 1] << 16) |
               ((uint32_t)blk[4 * i + 2] << 8) | (uint32_t)blk[4 * i + 3];
    }
    for (int i = 16; i < 64; ++i) {
        uint32_t s0 = rotr32(w[i - 15], 7) ^ rotr32(w[i - 15], 18) ^ (w[i - 15] >> 3);
        uint32_t s1 = rotr32(w[i - 2], 17) ^ rotr32(w[i - 2], 19) ^ (w[i - 2] >> 10);
        w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    uint32_t a = h[0], b = h[1], c = h[2], d = h[3];
    uint32_t e = h[4], f = h[5], g = h[6], hh = h[7];
    for (int i = 0; i < 64; ++i) {
        uint32_t S1 = rotr32(e, 6) ^ rotr32(e, 11) ^ rotr32(e, 25);
        uint32_t ch = (e & f) ^ ((~e) & g);
        uint32_t t1 = hh + S1 + ch + kSha256K[i] + w[i];
        uint32_t S0 = rotr32(a, 2) ^ rotr32(a, 13) ^ rotr32(a, 22);
        uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
        uint32_t t2 = S0 + maj;
        hh = g; g = f; f = e; e = d + t1;
        d = c; c = b; b = a; a = t1 + t2;
    }
    h[0] += a; h[1] += b; h[2] += c; h[3] += d;
    h[4] += e; h[5] += f; h[6] += g; h[7] += hh;
}

static void sha256_init(sha256_ctx* ctx) {
    ctx->h[0] = 0x6a09e667u; ctx->h[1] = 0xbb67ae85u; ctx->h[2] = 0x3c6ef372u; ctx->h[3] = 0xa54ff53au;
    ctx->h[4] = 0x510e527fu; ctx->h[5] = 0x9b05688cu; ctx->h[6] = 0x1f83d9abu; ctx->h[7] = 0x5be0cd19u;
    ctx->len = 0;
    ctx->total_bits = 0;
}

static void sha256_update(sha256_ctx* ctx, const uint8_t* data, size_t n) {
    ctx->total_bits += (uint64_t)n * 8ull;
    while (n > 0) {
        size_t take = 64 - ctx->len;
        if (take > n) take = n;
        memcpy(ctx->buf + ctx->len, data, take);
        ctx->len += take;
        data += take;
        n -= take;
        if (ctx->len == 64) {
            sha256_block(ctx->h, ctx->buf);
            ctx->len = 0;
        }
    }
}

static void sha256_final(sha256_ctx* ctx, uint8_t out[32]) {
    ctx->buf[ctx->len++] = 0x80u;
    if (ctx->len > 56) {
        while (ctx->len < 64) ctx->buf[ctx->len++] = 0;
        sha256_block(ctx->h, ctx->buf);
        ctx->len = 0;
    }
    while (ctx->len < 56) ctx->buf[ctx->len++] = 0;
    for (int i = 0; i < 8; ++i) {
        ctx->buf[56 + i] = (uint8_t)(ctx->total_bits >> (56 - 8 * i));
    }
    sha256_block(ctx->h, ctx->buf);
    for (int i = 0; i < 8; ++i) {
        out[4 * i + 0] = (uint8_t)(ctx->h[i] >> 24);
        out[4 * i + 1] = (uint8_t)(ctx->h[i] >> 16);
        out[4 * i + 2] = (uint8_t)(ctx->h[i] >> 8);
        out[4 * i + 3] = (uint8_t)(ctx->h[i]);
    }
}

/* ============================================================================
 * 2. Strict Outward-Rounded IEEE-754 C11 Interval Arithmetic
 * ============================================================================ */

typedef struct { double lo; double hi; } Iv;

static inline double fp_barrier(double x) {
    volatile double v = x;
    return v;
}
/* Bit-exact IEEE-754 binary64 nextafter(+/-INFINITY), verified at startup against libm nextafter(). */
static inline double fp_up(double x) {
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
static inline double fp_dn(double x) {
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
/* Pure-FP64 branchless outward rounding (zero XMM<->GPR round-trips, zero branches):
 * For finite |x| < 1e300 in IEEE-754 binary64 RN, |x|*2^-51 + 2^-1020 >= 2*ulp(x)
 * (and >= 4*DBL_MIN for subnormals), so fl(x + eps) >= nextafter(x, +inf) strictly;
 * +inf stays +inf in fp_up_fast, -inf stays -inf in fp_dn_fast, NaN stays NaN. */
static inline double fp_up_fast(double x) {
    return x + (fabs(x) * 0x1p-51 + 0x1p-1020);
}
static inline double fp_dn_fast(double x) {
    return x - (fabs(x) * 0x1p-51 + 0x1p-1020);
}
static int verify_ieee754_c11(void) {
    if (sizeof(double) != 8u || FLT_RADIX != 2 || DBL_MANT_DIG != 53) return 0;
    const double probes[] = {0.0, -0.0, 1.0, -1.0, DBL_MIN, -DBL_MIN, 1e100, -1e100};
    for (size_t i = 0; i < sizeof(probes) / sizeof(probes[0]); ++i) {
        double v = probes[i];
        double nu = nextafter(v, INFINITY), nd = nextafter(v, -INFINITY);
        if (fp_up(v) != nu) return 0;
        if (fp_dn(v) != nd) return 0;
        if (!(fp_up_fast(v) >= nu) || !(fp_dn_fast(v) <= nd)) return 0;
    }
    return 1;
}

static inline double up_add(double a, double b) { return fp_up_fast(a + b); }
static inline double dn_add(double a, double b) { return fp_dn_fast(a + b); }
static inline double up_sub(double a, double b) { return fp_up_fast(a - b); }
static inline double dn_sub(double a, double b) { return fp_dn_fast(a - b); }
static inline double up_mul(double a, double b) { return fp_up_fast(a * b); }
static inline double dn_mul(double a, double b) { return fp_dn_fast(a * b); }
static inline double up_div(double a, double b) { return fp_up_fast(a / b); }
static inline double dn_div(double a, double b) { return fp_dn_fast(a / b); }
static inline double up_sqrt(double a) {
    if (a <= 0.0) return 0.0;
    double r = fp_up(sqrt(a));
    while (isfinite(r) && dn_mul(r, r) < a) r = fp_up(r);
    return r;
}
static inline double dn_sqrt(double a) {
    if (a <= 0.0) return 0.0;
    double r = fp_dn(sqrt(a));
    if (r < 0.0) r = 0.0;
    while (r > 0.0 && up_mul(r, r) > a) {
        r = fp_dn(r);
        if (r < 0.0) { r = 0.0; break; }
    }
    return r;
}

static inline Iv iv_exact(double x) { Iv r = {x, x}; return r; }
static inline Iv iv_neg(Iv a) { Iv r = {-a.hi, -a.lo}; return r; }
static inline Iv iv_add(Iv a, Iv b) { Iv r = {dn_add(a.lo, b.lo), up_add(a.hi, b.hi)}; return r; }
static inline Iv iv_sub(Iv a, Iv b) { Iv r = {dn_sub(a.lo, b.hi), up_sub(a.hi, b.lo)}; return r; }
static inline Iv iv_mul(Iv a, Iv b) {
    if ((a.lo == 0.0 && a.hi == 0.0) || (b.lo == 0.0 && b.hi == 0.0)) return iv_exact(0.0);
    double p0 = a.lo * b.lo;
    double p1 = a.lo * b.hi;
    double p2 = a.hi * b.lo;
    double p3 = a.hi * b.hi;
    double mn = (p0 < p1) ? p0 : p1;
    if (p2 < mn) mn = p2;
    if (p3 < mn) mn = p3;
    double mx = (p0 > p1) ? p0 : p1;
    if (p2 > mx) mx = p2;
    if (p3 > mx) mx = p3;
    Iv r = { fp_dn_fast(mn), fp_up_fast(mx) };
    return r;
}
static inline Iv iv_div(Iv a, Iv b) {
    if (b.lo <= 0.0 && b.hi >= 0.0) { Iv bad = {-INFINITY, INFINITY}; return bad; }
    double q0 = a.lo / b.lo;
    double q1 = a.lo / b.hi;
    double q2 = a.hi / b.lo;
    double q3 = a.hi / b.hi;
    double mn = (q0 < q1) ? q0 : q1;
    if (q2 < mn) mn = q2;
    if (q3 < mn) mn = q3;
    double mx = (q0 > q1) ? q0 : q1;
    if (q2 > mx) mx = q2;
    if (q3 > mx) mx = q3;
    Iv r = { fp_dn_fast(mn), fp_up_fast(mx) };
    return r;
}
static inline Iv iv_mul_pos(Iv a, Iv b) {
    Iv r = { dn_mul(a.lo, b.lo), up_mul(a.hi, b.hi) };
    return r;
}
/* Multiply non-negative interval pos (pos.lo >= 0) by arbitrary interval x (only 2 muls!). */
static inline Iv iv_mul_pos_any(Iv pos, Iv x) {
    double lo = dn_mul((x.lo >= 0.0) ? pos.lo : pos.hi, x.lo);
    double hi = up_mul((x.hi >= 0.0) ? pos.hi : pos.lo, x.hi);
    Iv r = { lo, hi };
    return r;
}
/* Multiply non-positive interval neg (neg.hi <= 0) by arbitrary interval x (only 2 muls!). */
static inline Iv iv_mul_neg_any(Iv neg, Iv x) {
    double lo = dn_mul((x.hi > 0.0) ? neg.lo : neg.hi, x.hi);
    double hi = up_mul((x.lo < 0.0) ? neg.lo : neg.hi, x.lo);
    Iv r = { lo, hi };
    return r;
}
/* Multiply non-negative interval pos (pos.lo >= 0) by non-positive interval neg (neg.hi <= 0). */
static inline Iv iv_mul_pos_neg(Iv pos, Iv neg) {
    Iv r = { dn_mul(pos.hi, neg.lo), up_mul(pos.lo, neg.hi) };
    return r;
}
static inline Iv iv_div_pos(Iv a, Iv b) {
    if (b.lo <= 0.0) { Iv bad = {-INFINITY, INFINITY}; return bad; }
    Iv r = { dn_div(a.lo, b.hi), up_div(a.hi, b.lo) };
    return r;
}
/* Divide arbitrary interval a by strictly negative interval b (b.hi < 0, only 2 divs!). */
static inline Iv iv_div_neg(Iv a, Iv b) {
    if (b.hi >= 0.0) { Iv bad = {-INFINITY, INFINITY}; return bad; }
    double lo = dn_div(a.hi, (a.hi >= 0.0) ? b.hi : b.lo);
    double hi = up_div(a.lo, (a.lo >= 0.0) ? b.lo : b.hi);
    Iv r = { lo, hi };
    return r;
}
static inline double iv_mag(Iv a) {
    double al = fabs(a.lo), ah = fabs(a.hi);
    return (al >= ah) ? al : ah;
}

/* ============================================================================
 * 3. CBLW1 Wire Header (Exact 280-byte Layout)
 * ============================================================================ */

#define CBLW1_MAGIC 0x00000031574C4243ull

typedef struct {
    uint64_t magic;
    uint32_t version;
    uint32_t flags;
    uint32_t pdeKind;
    uint32_t refusal;
    int32_t  Nr;
    int32_t  Nz;
    int32_t  numModes;
    int32_t  coreModes;
    double   paramA;
    double   viscosity;
    double   diffusivity;
    double   forcingAmp;
    double   banachNu;
    double   normPin;
    double   cOmega;
    double   cL;
    double   ddResidualInf;
    double   Y0;
    double   Y0Fin;
    double   Y0Tail;
    double   Z0;
    double   Z1;
    double   Z1Fin;
    double   Z1Tail;
    double   Z2;
    double   rMin;
    double   rMax;
    double   pAtR0;
    double   kappaAtR0;
    double   nonTrivialityMargin;
    uint64_t aBarCount;
    uint64_t invACount;
    uint64_t cnlpBytes;
    uint64_t xxh3Digest;
    uint8_t  payloadSha256[32];
} Cblw1Header;

_Static_assert(sizeof(Cblw1Header) == 280, "Cblw1Header size mismatch");

static int check_radii_poly_c11(double Y0, double Z0, double Z1, double Z2, double r0,
                                double* outP, double* outK) {
    if (!(r0 > 0.0) || !isfinite(r0) || !isfinite(Y0) || !isfinite(Z0) || !isfinite(Z1) || !isfinite(Z2))
        return 0;
    double z01 = up_add(Z0, Z1);
    double kappa = up_add(z01, up_mul(2.0, up_mul(Z2, r0)));
    double rhs = up_add(Y0, up_mul(r0, up_add(z01, up_mul(Z2, r0))));
    double pHi = up_add(rhs, -r0);
    if (outP) *outP = pHi;
    if (outK) *outK = kappa;
    return (kappa < 1.0) && (rhs < r0) && (pHi < 0.0);
}

/* ============================================================================
 * 4. Independent Outward-Rounded Re-Verification: 1D De Gregorio / gCLM
 * ============================================================================ */

static int verify_degregorio_1d_c11(const Cblw1Header* h, const double* aBar, const double* invA) {
    int N = h->Nr;
    int dim = N + 1;
    if (N < 4 || h->numModes != dim || (int)h->aBarCount != dim || (int)h->invACount != dim * dim ||
        !(h->viscosity > 0.0) || !(h->banachNu >= 1.0)) {
        fprintf(stderr, "[C11 FAIL] Invalid 1D De Gregorio parameters\n");
        return 0;
    }

    Iv* rho = (Iv*)calloc((size_t)(2 * N + 5), sizeof(Iv));
    double* wX = (double*)calloc((size_t)dim, sizeof(double));
    double* wXLo = (double*)calloc((size_t)dim, sizeof(double));
    double* wYLo = (double*)calloc((size_t)dim, sizeof(double));
    Iv* FAll = (Iv*)calloc((size_t)(2 * N + 2), sizeof(Iv));
    Iv* DF = (Iv*)calloc((size_t)dim * (size_t)dim, sizeof(Iv));
    if (!rho || !wX || !wXLo || !wYLo || !FAll || !DF) return 0;

    rho[0] = iv_exact(1.0);
    Iv rhoStep = iv_exact(h->banachNu);
    for (int k = 1; k <= 2 * N + 4; ++k) rho[k] = iv_mul(rho[k - 1], rhoStep);
    wX[0] = wXLo[0] = wYLo[0] = 1.0;
    for (int k = 1; k <= N; ++k) {
        Iv wk = iv_mul(iv_exact((double)k), rho[k]);
        wX[k] = wk.hi; wXLo[k] = wk.lo; wYLo[k] = rho[k].lo;
    }

    Iv cL = iv_exact(aBar[0]);
    Iv nuIv = iv_exact(h->viscosity);
    Iv aIv = iv_exact(h->paramA);
    Iv g0Iv = iv_exact(h->normPin);
    Iv half = iv_exact(0.5);

    /* Row 0 normalization */
    Iv s0 = iv_neg(g0Iv);
    for (int k = 1; k <= N; ++k) {
        Iv kIv = iv_exact((double)k);
        s0 = iv_add(s0, iv_mul(kIv, iv_exact(aBar[k])));
        DF[k] = kIv;
    }
    FAll[0] = s0;

    Iv c0 = iv_exact(0.0);
    for (int j = 1; j <= N; ++j) {
        Iv aj = iv_exact(aBar[j]);
        c0 = (j & 1) ? iv_sub(c0, aj) : iv_add(c0, aj);
    }

    for (int k = 1; k <= N; ++k) {
        Iv ak = iv_exact(aBar[k]);
        Iv lin = iv_add(iv_mul(nuIv, iv_exact((double)(k * k))), iv_exact(1.0));
        Iv fk = iv_sub(iv_mul(lin, ak), iv_mul(c0, ak));
        DF[(size_t)k * dim + k] = iv_sub(lin, c0);
        for (int j = 1; j <= N; ++j) {
            Iv dt = (j & 1) ? ak : iv_neg(ak);
            DF[(size_t)k * dim + j] = iv_add(DF[(size_t)k * dim + j], dt);
        }
        Iv dilD = iv_exact(0.0);
        if (k > 1) {
            Iv t = iv_mul(iv_exact(0.5 * (double)(k - 1)), iv_exact(aBar[k - 1]));
            dilD = iv_add(dilD, t);
            fk = iv_add(fk, iv_mul(cL, t));
            DF[(size_t)k * dim + (k - 1)] = iv_add(DF[(size_t)k * dim + (k - 1)],
                                                   iv_mul(cL, iv_exact(0.5 * (double)(k - 1))));
        }
        if (k < N) {
            Iv t = iv_mul(iv_exact(-0.5 * (double)(k + 1)), iv_exact(aBar[k + 1]));
            dilD = iv_add(dilD, t);
            fk = iv_add(fk, iv_mul(cL, t));
            DF[(size_t)k * dim + (k + 1)] = iv_add(DF[(size_t)k * dim + (k + 1)],
                                                   iv_mul(cL, iv_exact(-0.5 * (double)(k + 1))));
        }
        DF[(size_t)k * dim + 0] = dilD;
        FAll[k] = fk;
    }
    FAll[N + 1] = iv_mul(iv_mul(cL, iv_exact(0.5 * (double)N)), iv_exact(aBar[N]));

    for (int j = 1; j <= N; ++j) {
        Iv aj = iv_exact(aBar[j]);
        Iv inv2j = iv_div(half, iv_exact((double)j));
        for (int m = 1; m <= N; ++m) {
            Iv am = iv_exact(aBar[m]);
            Iv prod = iv_mul(aj, am);
            int kSum = j + m;
            FAll[kSum] = iv_add(FAll[kSum], iv_mul(half, prod));
            if (kSum <= N) {
                DF[(size_t)kSum * dim + j] = iv_add(DF[(size_t)kSum * dim + j], iv_mul(half, am));
                DF[(size_t)kSum * dim + m] = iv_add(DF[(size_t)kSum * dim + m], iv_mul(half, aj));
            }
            if (h->paramA != 0.0) {
                Iv cAdv = iv_neg(iv_mul(aIv, iv_mul(iv_exact((double)m), inv2j)));
                Iv term = iv_mul(cAdv, prod);
                Iv dJ = iv_mul(cAdv, am), dM = iv_mul(cAdv, aj);
                int bases[2] = {kSum, (j > m) ? (j - m) : ((m > j) ? (m - j) : 0)};
                int signs[2] = {1, (j > m) ? 1 : ((m > j) ? -1 : 0)};
                for (int bi = 0; bi < 2; ++bi) {
                    if (bases[bi] < 1 || signs[bi] == 0) continue;
                    Iv tV = (signs[bi] > 0) ? term : iv_neg(term);
                    Iv djV = (signs[bi] > 0) ? dJ : iv_neg(dJ);
                    Iv dmV = (signs[bi] > 0) ? dM : iv_neg(dM);
                    int tgts[3] = {bases[bi], bases[bi] - 1, bases[bi] + 1};
                    Iv wts[3] = {iv_exact(1.0), half, half};
                    for (int t = 0; t < 3; ++t) {
                        int kt = tgts[t];
                        if (kt < 1 || kt > 2 * N + 1) continue;
                        FAll[kt] = iv_add(FAll[kt], iv_mul(wts[t], tV));
                        if (kt <= N) {
                            DF[(size_t)kt * dim + j] = iv_add(DF[(size_t)kt * dim + j], iv_mul(wts[t], djV));
                            DF[(size_t)kt * dim + m] = iv_add(DF[(size_t)kt * dim + m], iv_mul(wts[t], dmV));
                        }
                    }
                }
            }
        }
    }

    /* Y0 */
    double Y0Fin = 0.0;
    for (int i = 0; i < dim; ++i) {
        Iv acc = iv_exact(0.0);
        for (int j = 0; j < dim; ++j) acc = iv_add(acc, iv_mul(iv_exact(invA[(size_t)i * dim + j]), FAll[j]));
        Y0Fin = up_add(Y0Fin, up_mul(wX[i], iv_mag(acc)));
    }
    double Y0Tail = 0.0;
    for (int k = N + 1; k <= 2 * N + 1; ++k) {
        Iv denom = iv_add(iv_mul(nuIv, iv_exact((double)(k * k))), iv_exact(1.0));
        Iv sc = iv_div(iv_mul(iv_exact((double)k), rho[k]), denom);
        Y0Tail = up_add(Y0Tail, up_mul(sc.hi, iv_mag(FAll[k])));
    }
    double Y0 = up_add(Y0Fin, Y0Tail);

    /* Z0 = ||I - A_fin DF_fin||_X computed directly in pure C11 interval arithmetic! */
    double Z0 = 0.0;
    for (int j = 0; j < dim; ++j) {
        double colSum = 0.0;
        for (int i = 0; i < dim; ++i) {
            Iv acc = iv_exact(0.0);
            for (int p = 0; p < dim; ++p) {
                acc = iv_add(acc, iv_mul(iv_exact(invA[(size_t)i * dim + p]), DF[(size_t)p * dim + j]));
            }
            if (i == j) acc = iv_sub(iv_exact(1.0), acc);
            colSum = up_add(colSum, up_mul(wX[i], iv_mag(acc)));
        }
        double cn = up_div(colSum, wXLo[j]);
        if (cn > Z0) Z0 = cn;
    }

    /* ||A_fin||_{Y->X}, KInf, Z1, Z2 */
    double normAFin = 0.0;
    double* colNormA = (double*)calloc((size_t)dim, sizeof(double));
    for (int j = 0; j < dim; ++j) {
        double cs = 0.0;
        for (int i = 0; i < dim; ++i) cs = up_add(cs, up_mul(wX[i], fabs(invA[(size_t)i * dim + j])));
        colNormA[j] = cs;
        double cn = up_div(cs, wYLo[j]);
        if (cn > normAFin) normAFin = cn;
    }
    double KInf = 0.0;
    {
        double kCrit = up_sqrt(up_div(1.0, h->viscosity));
        int kTest = ((double)(N + 1) >= kCrit) ? (N + 1) : ((int)kCrit > (N + 1) ? (int)kCrit : (N + 1));
        for (int kt = N + 1; kt <= kTest + 1; ++kt) {
            Iv v = iv_div(iv_exact((double)kt), iv_add(iv_mul(nuIv, iv_exact((double)(kt * kt))), iv_exact(1.0)));
            if (v.hi > KInf) KInf = v.hi;
        }
        if ((double)(N + 1) < kCrit) {
            double peak = up_div(1.0, dn_mul(2.0, dn_sqrt(h->viscosity)));
            if (peak > KInf) KInf = peak;
        }
    }

    double normAaBar = 0.0;
    for (int i = 0; i < dim; ++i) {
        Iv acc = iv_exact(0.0);
        for (int k = 1; k <= N; ++k) acc = iv_add(acc, iv_mul(iv_exact(invA[(size_t)i * dim + k]), iv_exact(aBar[k])));
        normAaBar = up_add(normAaBar, up_mul(wX[i], iv_mag(acc)));
    }
    double r1Row0 = up_div(colNormA[0], rho[N + 1].lo);
    double r1Cay = up_div(normAaBar, dn_mul((double)(N + 1), rho[N + 1].lo));

    double z1TailToFin = up_add(r1Row0, r1Cay);
    Iv* colVec = (Iv*)calloc((size_t)dim, sizeof(Iv));
    for (int m = N + 1; m <= 2 * N + 1; ++m) {
        for (int i = 0; i < dim; ++i) colVec[i] = iv_exact(0.0);
        if (m == N + 1) colVec[N] = iv_mul(cL, iv_exact(-0.5 * (double)(N + 1)));
        if (h->paramA != 0.0) {
            for (int j = 1; j <= N; ++j) {
                int kBase = m - j;
                if (kBase < 1 || kBase > N + 1) continue;
                Iv aj = iv_exact(aBar[j]);
                Iv t1 = iv_mul(iv_mul(aIv, half), iv_mul(iv_div(iv_exact((double)m), iv_exact((double)j)), aj));
                Iv t2 = iv_neg(iv_mul(iv_mul(aIv, half), iv_mul(iv_div(iv_exact((double)j), iv_exact((double)m)), aj)));
                Iv dTot = iv_add(t1, t2);
                int tgts[3] = {kBase, kBase - 1, kBase + 1};
                Iv wts[3] = {iv_exact(1.0), half, half};
                for (int t = 0; t < 3; ++t) {
                    int kt = tgts[t];
                    if (kt >= 1 && kt <= N) colVec[kt] = iv_add(colVec[kt], iv_mul(wts[t], dTot));
                }
            }
        }
        double colX = 0.0;
        for (int i = 0; i < dim; ++i) {
            Iv acc = iv_exact(0.0);
            for (int r = 1; r <= N; ++r) {
                if (colVec[r].lo == 0.0 && colVec[r].hi == 0.0) continue;
                acc = iv_add(acc, iv_mul(iv_exact(invA[(size_t)i * dim + r]), colVec[r]));
            }
            colX = up_add(colX, up_mul(wX[i], iv_mag(acc)));
        }
        double wmLo = dn_mul((double)m, rho[m].lo);
        double ct = up_add(up_div(colX, wmLo), up_add(r1Row0, r1Cay));
        if (ct > z1TailToFin) z1TailToFin = ct;
    }
    free(colVec);

    double z1FinToTail = 0.0;
    double* f2tSums = (double*)calloc((size_t)dim, sizeof(double));
    Iv* tailCol = (Iv*)calloc((size_t)(N + 2), sizeof(Iv));
    double* rowScales = (double*)calloc((size_t)(N + 2), sizeof(double));
    for (int k = N + 1; k <= 2 * N + 1; ++k) {
        Iv denom = iv_add(iv_mul(nuIv, iv_exact((double)(k * k))), iv_exact(1.0));
        rowScales[k - (N + 1)] = iv_div(iv_mul(iv_exact((double)k), rho[k]), denom).hi;
    }
    f2tSums[0] = up_mul(rowScales[0], iv_mag(iv_mul(iv_exact(0.5 * (double)N), iv_exact(aBar[N]))));
    for (int j = 1; j <= N; ++j) {
        for (int r = 0; r <= N; ++r) tailCol[r] = iv_exact(0.0);
        if (j == N) tailCol[0] = iv_add(tailCol[0], iv_mul(cL, iv_exact(0.5 * (double)N)));
        for (int m = 1; m <= N; ++m) {
            Iv am = iv_exact(aBar[m]);
            int kSum = j + m;
            if (kSum >= N + 1 && kSum <= 2 * N) tailCol[kSum - (N + 1)] = iv_add(tailCol[kSum - (N + 1)], am);
            if (h->paramA != 0.0) {
                Iv r1 = iv_div(iv_exact((double)m), iv_exact((double)j));
                Iv r2 = iv_div(iv_exact((double)j), iv_exact((double)m));
                Iv advD = iv_neg(iv_mul(iv_mul(aIv, half), iv_mul(iv_add(r1, r2), am)));
                int tgts[3] = {kSum, kSum - 1, kSum + 1};
                Iv wts[3] = {iv_exact(1.0), half, half};
                for (int t = 0; t < 3; ++t) {
                    int kt = tgts[t];
                    if (kt >= N + 1 && kt <= 2 * N + 1) {
                        tailCol[kt - (N + 1)] = iv_add(tailCol[kt - (N + 1)], iv_mul(wts[t], advD));
                    }
                }
            }
        }
        double cs = 0.0;
        for (int r = 0; r <= N; ++r) cs = up_add(cs, up_mul(rowScales[r], iv_mag(tailCol[r])));
        f2tSums[j] = cs;
    }
    for (int j = 0; j < dim; ++j) {
        double cn = up_div(f2tSums[j], wXLo[j]);
        if (cn > z1FinToTail) z1FinToTail = cn;
    }
    free(rowScales); free(tailCol); free(f2tSums);

    double normUY = 0.0, normOpY = 0.0, normAY = 0.0;
    for (int j = 1; j <= N; ++j) {
        double aj = fabs(aBar[j]);
        double rj = rho[j].hi;
        normUY = up_add(normUY, up_div(up_mul(aj, rj), (double)j));
        normOpY = up_add(normOpY, up_mul((double)j, up_mul(aj, rj)));
        normAY = up_add(normAY, up_mul(aj, rj));
    }
    double rhoShift = up_mul(0.5, up_add(h->banachNu, up_div(1.0, h->banachNu)));
    double cayMul = up_add(1.0, rhoShift);
    double absA = up_mul(fabs(h->paramA), cayMul);
    double invNp1 = up_div(1.0, (double)(N + 1));
    double cTail = up_mul(iv_mag(cL), rhoShift);
    cTail = up_add(cTail, up_mul(absA, normUY));
    cTail = up_add(cTail, up_mul(absA, up_mul(up_mul(invNp1, invNp1), normOpY)));
    cTail = up_add(cTail, up_mul(invNp1, up_add(iv_mag(c0), normAY)));
    double Z1Tail = up_add(z1TailToFin, up_mul(KInf, cTail));
    double Z1 = (z1FinToTail >= Z1Tail) ? z1FinToTail : Z1Tail;

    double normA = (normAFin >= KInf) ? normAFin : KInf;
    double cBilinU = up_add(up_mul(2.0, absA), up_add(1.0, up_div(2.0, h->banachNu)));
    double cBilin = (rhoShift >= cBilinU) ? rhoShift : cBilinU;
    double Z2 = up_mul(normA, cBilin);

    double p0 = 0.0, k0 = 0.0;
    int ok = check_radii_poly_c11(Y0, Z0, Z1, Z2, h->rMin, &p0, &k0);
    double nonTriv = dn_sub(fabs(aBar[1]), up_div(h->rMin, wXLo[1]));
    if (!(nonTriv > 0.0)) ok = 0;

    printf("[C11 VERIFY 1D] N=%d a=%.4g nu=%.4g | Y0=%.4e Z0=%.4e Z1=%.4e Z2=%.4e | r0=%.4e p(r0)=%.4e kappa=%.4f nonTriv=%.4e -> %s\n",
           N, h->paramA, h->viscosity, Y0, Z0, Z1, Z2, h->rMin, p0, k0, nonTriv, ok ? "PASS" : "FAIL");

    free(colNormA); free(rho); free(wX); free(wXLo); free(wYLo); free(FAll); free(DF);
    return ok;
}

/* ============================================================================
 * 5. Independent Outward-Rounded Re-Verification: 2D Hou-Luo Boussinesq
 *    (Direct Algebraic C11 Convolution Cross-Checking Calistra's 2D Interval FFT!)
 * ============================================================================ */

static int verify_boussinesq_2d_c11(const Cblw1Header* h, const double* aBar, const double* invA) {
    int Kx = h->Nr, Kz = h->Nz;
    int nW = Kx * Kz;
    int nT = (Kx + 1) * Kz;
    int dim = nW + nT;
    if (Kx < 2 || Kz < 2 || h->numModes != dim || (int)h->aBarCount != dim ||
        (int)h->invACount != dim * dim || !(h->viscosity > 0.0) || !(h->diffusivity > 0.0)) {
        fprintf(stderr, "[C11 FAIL] Invalid 2D Boussinesq parameters\n");
        return 0;
    }

    int maxDeg = 2 * (Kx + Kz) + 4;
    Iv* rho = (Iv*)calloc((size_t)(maxDeg + 1), sizeof(Iv));
    rho[0] = iv_exact(1.0);
    Iv rStep = iv_exact(h->banachNu);
    for (int d = 1; d <= maxDeg; ++d) rho[d] = iv_mul(rho[d - 1], rStep);

    int* mkK = (int*)calloc((size_t)dim, sizeof(int));
    int* mkM = (int*)calloc((size_t)dim, sizeof(int));
    double* wX = (double*)calloc((size_t)dim, sizeof(double));
    double* wXLo = (double*)calloc((size_t)dim, sizeof(double));
    double* wYLo = (double*)calloc((size_t)dim, sizeof(double));
    Iv* invLap = (Iv*)calloc((size_t)nW, sizeof(Iv));

    int idx = 0;
    for (int k = 1; k <= Kx; ++k) {
        for (int m = 1; m <= Kz; ++m) {
            mkK[idx] = k; mkM[idx] = m;
            Iv wx = iv_mul(iv_exact((double)(k + m)), rho[k + m]);
            wX[idx] = wx.hi; wXLo[idx] = wx.lo; wYLo[idx] = rho[k + m].lo;
            invLap[idx] = iv_div(iv_exact(1.0), iv_exact((double)(k * k + m * m)));
            idx++;
        }
    }
    for (int k = 0; k <= Kx; ++k) {
        for (int m = 1; m <= Kz; ++m) {
            mkK[idx] = k; mkM[idx] = m;
            Iv wx = iv_mul(iv_exact((double)(k + m)), rho[k + m]);
            wX[idx] = wx.hi; wXLo[idx] = wx.lo; wYLo[idx] = rho[k + m].lo;
            idx++;
        }
    }

    int extX = 2 * Kx + 1, extZ = 2 * Kz + 1;
    Iv* fWExt = (Iv*)calloc((size_t)extX * (size_t)extZ, sizeof(Iv));
    Iv* fTExt = (Iv*)calloc((size_t)extX * (size_t)extZ, sizeof(Iv));
    Iv* DF = (Iv*)calloc((size_t)dim * (size_t)dim, sizeof(Iv));

    #define LOOK_W(k, m) (((k) >= 1 && (k) <= Kx && (m) >= 1 && (m) <= Kz) ? (((k) - 1) * Kz + ((m) - 1)) : -1)
    #define LOOK_T(k, m) (((k) >= 0 && (k) <= Kx && (m) >= 1 && (m) <= Kz) ? (nW + (k) * Kz + ((m) - 1)) : -1)
    #define IDX_EXT(k, m) ((size_t)(k) * (size_t)extZ + (size_t)(m))

    Iv nuIv = iv_exact(h->viscosity), kapIv = iv_exact(h->diffusivity);
    Iv cLIv = iv_exact(h->cL);
    Iv lamWIv = iv_neg(iv_exact(h->cOmega));
    Iv lamTIv = iv_sub(iv_neg(iv_mul(iv_exact(2.0), iv_exact(h->cOmega))), cLIv);
    Iv qtr = iv_exact(0.25);

    for (int i = 0; i < nW; ++i) {
        int k = mkK[i], m = mkM[i];
        Iv xi = iv_exact(aBar[i]);
        Iv diag = iv_add(iv_mul(nuIv, iv_exact((double)(k * k + m * m))), lamWIv);
        fWExt[IDX_EXT(k, m)] = iv_add(fWExt[IDX_EXT(k, m)], iv_mul(diag, xi));
        DF[(size_t)i * dim + i] = diag;
        int ti = LOOK_T(k, m);
        if (ti >= 0) {
            fWExt[IDX_EXT(k, m)] = iv_add(fWExt[IDX_EXT(k, m)], iv_mul(iv_exact((double)k), iv_exact(aBar[ti])));
            DF[(size_t)i * dim + ti] = iv_exact((double)k);
        }
        Iv ck = iv_mul(cLIv, iv_exact(0.5 * (double)k));
        Iv cm = iv_mul(cLIv, iv_exact(0.5 * (double)m));
        fWExt[IDX_EXT(k + 1, m)] = iv_add(fWExt[IDX_EXT(k + 1, m)], iv_mul(ck, xi));
        if (k > 1) fWExt[IDX_EXT(k - 1, m)] = iv_sub(fWExt[IDX_EXT(k - 1, m)], iv_mul(ck, xi));
        fWExt[IDX_EXT(k, m + 1)] = iv_add(fWExt[IDX_EXT(k, m + 1)], iv_mul(cm, xi));
        if (m > 1) fWExt[IDX_EXT(k, m - 1)] = iv_sub(fWExt[IDX_EXT(k, m - 1)], iv_mul(cm, xi));
        int kp = LOOK_W(k + 1, m), km = LOOK_W(k - 1, m), mp = LOOK_W(k, m + 1), mm = LOOK_W(k, m - 1);
        if (kp >= 0) DF[(size_t)kp * dim + i] = iv_add(DF[(size_t)kp * dim + i], ck);
        if (km >= 0) DF[(size_t)km * dim + i] = iv_sub(DF[(size_t)km * dim + i], ck);
        if (mp >= 0) DF[(size_t)mp * dim + i] = iv_add(DF[(size_t)mp * dim + i], cm);
        if (mm >= 0) DF[(size_t)mm * dim + i] = iv_sub(DF[(size_t)mm * dim + i], cm);
    }
    for (int i = nW; i < dim; ++i) {
        int k = mkK[i], m = mkM[i];
        Iv xi = iv_exact(aBar[i]);
        Iv diag = iv_add(iv_mul(kapIv, iv_exact((double)(k * k + m * m))), lamTIv);
        fTExt[IDX_EXT(k, m)] = iv_add(fTExt[IDX_EXT(k, m)], iv_mul(diag, xi));
        DF[(size_t)i * dim + i] = diag;
        if (k > 0) {
            Iv ck = iv_mul(cLIv, iv_exact(0.5 * (double)k));
            fTExt[IDX_EXT(k + 1, m)] = iv_add(fTExt[IDX_EXT(k + 1, m)], iv_mul(ck, xi));
            fTExt[IDX_EXT(k - 1, m)] = iv_sub(fTExt[IDX_EXT(k - 1, m)], iv_mul(ck, xi));
            int kp = LOOK_T(k + 1, m), km = LOOK_T(k - 1, m);
            if (kp >= 0) DF[(size_t)kp * dim + i] = iv_add(DF[(size_t)kp * dim + i], ck);
            if (km >= 0) DF[(size_t)km * dim + i] = iv_sub(DF[(size_t)km * dim + i], ck);
        }
        Iv cm = iv_mul(cLIv, iv_exact(0.5 * (double)m));
        fTExt[IDX_EXT(k, m + 1)] = iv_add(fTExt[IDX_EXT(k, m + 1)], iv_mul(cm, xi));
        if (m > 1) fTExt[IDX_EXT(k, m - 1)] = iv_sub(fTExt[IDX_EXT(k, m - 1)], iv_mul(cm, xi));
        int mp = LOOK_T(k, m + 1), mm = LOOK_T(k, m - 1);
        if (mp >= 0) DF[(size_t)mp * dim + i] = iv_add(DF[(size_t)mp * dim + i], cm);
        if (mm >= 0) DF[(size_t)mm * dim + i] = iv_sub(DF[(size_t)mm * dim + i], cm);
    }
    if (h->forcingAmp != 0.0) {
        Iv fIv = iv_exact(h->forcingAmp);
        fTExt[IDX_EXT(1, 1)] = iv_sub(fTExt[IDX_EXT(1, 1)], fIv);
        if (Kx >= 2) fTExt[IDX_EXT(2, 1)] = iv_sub(fTExt[IDX_EXT(2, 1)], iv_mul(qtr, fIv));
    }

    /* Direct exact outward-rounded 2D convolution + Jacobian (ZERO FFT trust!) */
    for (int i = 0; i < nW; ++i) {
        int uk = mkK[i], um = mkM[i];
        Iv cU1 = iv_mul(iv_neg(iv_exact((double)um)), invLap[i]);
        Iv cU2 = iv_mul(iv_exact((double)uk), invLap[i]);
        Iv ai = iv_exact(aBar[i]);
        for (int j = 0; j < nW; ++j) {
            int vk = mkK[j], vm = mkM[j];
            Iv aj = iv_exact(aBar[j]);
            for (int term = 0; term < 2; ++term) {
                int sgnK = (term == 0) ? 1 : -1;
                int sgnM = (term == 0) ? -1 : 1;
                Iv coeff = (term == 0) ? iv_mul(cU1, iv_exact((double)vk)) : iv_mul(cU2, iv_exact((double)vm));
                Iv w = iv_mul(coeff, qtr);
                Iv val = iv_mul(w, iv_mul(ai, aj));
                Iv dU = iv_mul(w, aj), dV = iv_mul(w, ai);
                int ks[2] = {uk + vk, (uk >= vk) ? (uk - vk) : (vk - uk)};
                int kS[2] = {1, (uk == vk) ? 0 : ((uk > vk) ? sgnK : -sgnK)};
                int ms[2] = {um + vm, (um >= vm) ? (um - vm) : (vm - um)};
                int mS[2] = {1, (um == vm) ? 0 : ((um > vm) ? sgnM : -sgnM)};
                for (int ik = 0; ik < 2; ++ik) {
                    if (kS[ik] == 0 || ks[ik] <= 0) continue;
                    for (int im = 0; im < 2; ++im) {
                        if (mS[im] == 0 || ms[im] <= 0) continue;
                        int s = kS[ik] * mS[im];
                        size_t ei = IDX_EXT(ks[ik], ms[im]);
                        fWExt[ei] = (s > 0) ? iv_add(fWExt[ei], val) : iv_sub(fWExt[ei], val);
                        int dst = LOOK_W(ks[ik], ms[im]);
                        if (dst >= 0) {
                            if (s > 0) {
                                DF[(size_t)dst * dim + i] = iv_add(DF[(size_t)dst * dim + i], dU);
                                DF[(size_t)dst * dim + j] = iv_add(DF[(size_t)dst * dim + j], dV);
                            } else {
                                DF[(size_t)dst * dim + i] = iv_sub(DF[(size_t)dst * dim + i], dU);
                                DF[(size_t)dst * dim + j] = iv_sub(DF[(size_t)dst * dim + j], dV);
                            }
                        }
                    }
                }
            }
        }
        for (int j = nW; j < dim; ++j) {
            int vk = mkK[j], vm = mkM[j];
            Iv aj = iv_exact(aBar[j]);
            for (int term = 0; term < 2; ++term) {
                if (term == 0 && vk == 0) continue;
                int isSinX = (term == 0);
                int sgnM = (term == 0) ? -1 : 1;
                Iv coeff = (term == 0) ? iv_mul(cU1, iv_exact(-(double)vk)) : iv_mul(cU2, iv_exact((double)vm));
                Iv w = iv_mul(coeff, qtr);
                Iv val = iv_mul(w, iv_mul(ai, aj));
                Iv dU = iv_mul(w, aj), dV = iv_mul(w, ai);
                int ks[2] = {uk + vk, (uk >= vk) ? (uk - vk) : (vk - uk)};
                int kS[2] = {isSinX ? -1 : 1, 1};
                int ms[2] = {um + vm, (um >= vm) ? (um - vm) : (vm - um)};
                int mS[2] = {1, (um == vm) ? 0 : ((um > vm) ? sgnM : -sgnM)};
                for (int ik = 0; ik < 2; ++ik) {
                    for (int im = 0; im < 2; ++im) {
                        if (mS[im] == 0 || ms[im] <= 0) continue;
                        int s = kS[ik] * mS[im];
                        size_t ei = IDX_EXT(ks[ik], ms[im]);
                        fTExt[ei] = (s > 0) ? iv_add(fTExt[ei], val) : iv_sub(fTExt[ei], val);
                        int dst = LOOK_T(ks[ik], ms[im]);
                        if (dst >= 0) {
                            if (s > 0) {
                                DF[(size_t)dst * dim + i] = iv_add(DF[(size_t)dst * dim + i], dU);
                                DF[(size_t)dst * dim + j] = iv_add(DF[(size_t)dst * dim + j], dV);
                            } else {
                                DF[(size_t)dst * dim + i] = iv_sub(DF[(size_t)dst * dim + i], dU);
                                DF[(size_t)dst * dim + j] = iv_sub(DF[(size_t)dst * dim + j], dV);
                            }
                        }
                    }
                }
            }
        }
    }

    /* Y0 = Y0Fin + Y0Tail */
    Iv* fFin = (Iv*)calloc((size_t)dim, sizeof(Iv));
    for (int i = 0; i < nW; ++i) fFin[i] = fWExt[IDX_EXT(mkK[i], mkM[i])];
    for (int i = nW; i < dim; ++i) fFin[i] = fTExt[IDX_EXT(mkK[i], mkM[i])];
    double Y0Fin = 0.0;
    for (int i = 0; i < dim; ++i) {
        Iv acc = iv_exact(0.0);
        for (int j = 0; j < dim; ++j) acc = iv_add(acc, iv_mul(iv_exact(invA[(size_t)i * dim + j]), fFin[j]));
        Y0Fin = up_add(Y0Fin, up_mul(wX[i], iv_mag(acc)));
    }
    double Y0Tail = 0.0;
    for (int k = 0; k <= 2 * Kx; ++k) {
        for (int m = 1; m <= 2 * Kz; ++m) {
            if (k <= Kx && m <= Kz) continue;
            Iv lap = iv_exact((double)(k * k + m * m));
            Iv dW = iv_add(iv_mul(nuIv, lap), lamWIv);
            Iv dT = iv_add(iv_mul(kapIv, lap), lamTIv);
            Iv fW = (k >= 1) ? fWExt[IDX_EXT(k, m)] : iv_exact(0.0);
            Iv fT = fTExt[IDX_EXT(k, m)];
            Iv aT = iv_div(fT, dT);
            Iv aW = (k >= 1) ? iv_div(iv_sub(fW, iv_mul(iv_exact((double)k), aT)), dW) : iv_exact(0.0);
            double wt = up_mul((double)(k + m), rho[k + m].hi);
            Y0Tail = up_add(Y0Tail, up_mul(wt, up_add(iv_mag(aW), iv_mag(aT))));
        }
    }
    double Y0 = up_add(Y0Fin, Y0Tail);

    /* Z0 */
    double Z0 = 0.0;
    for (int j = 0; j < dim; ++j) {
        double cs = 0.0;
        for (int i = 0; i < dim; ++i) {
            Iv acc = iv_exact(0.0);
            for (int p = 0; p < dim; ++p) acc = iv_add(acc, iv_mul(iv_exact(invA[(size_t)i * dim + p]), DF[(size_t)p * dim + j]));
            if (i == j) acc = iv_sub(iv_exact(1.0), acc);
            cs = up_add(cs, up_mul(wX[i], iv_mag(acc)));
        }
        double cn = up_div(cs, wXLo[j]);
        if (cn > Z0) Z0 = cn;
    }

    /* ||A_fin||, KInf, Z1, Z2 */
    double normAFin = 0.0;
    double* colNormA = (double*)calloc((size_t)dim, sizeof(double));
    for (int j = 0; j < dim; ++j) {
        double cs = 0.0;
        for (int i = 0; i < dim; ++i) cs = up_add(cs, up_mul(wX[i], fabs(invA[(size_t)i * dim + j])));
        colNormA[j] = cs;
        double cn = up_div(cs, wYLo[j]);
        if (cn > normAFin) normAFin = cn;
    }

    int rMinTail = ((Kx < Kz) ? Kx : Kz) + 1;
    double sMin = (double)(rMinTail * rMinTail);
    double nuMin = (h->viscosity < h->diffusivity) ? h->viscosity : h->diffusivity;
    double lamMin = (lamWIv.lo < lamTIv.lo) ? lamWIv.lo : lamTIv.lo;
    double s2 = up_sqrt(2.0);
    double kDiag = up_div(up_mul(s2, (double)rMinTail), dn_add(dn_mul(nuMin, sMin), lamMin));
    if (nuMin * sMin < lamMin && lamMin > 0.0) {
        double pk = up_div(s2, dn_mul(2.0, dn_sqrt(dn_mul(nuMin, lamMin))));
        if (pk > kDiag) kDiag = pk;
    }
    double dWMin = dn_add(dn_mul(h->viscosity, sMin), lamWIv.lo);
    double dTMin = dn_add(dn_mul(h->diffusivity, sMin), lamTIv.lo);
    double KInf = up_add(kDiag, up_div(up_mul(s2, sMin), dn_mul(dWMin, dTMin)));

    double normU1Y = 0.0, normU2Y = 0.0, normGradW = 0.0, normGradT = 0.0;
    for (int i = 0; i < nW; ++i) {
        int k = mkK[i], m = mkM[i];
        double wa = fabs(aBar[i]), r = rho[k + m].hi, il = invLap[i].hi;
        normU1Y = up_add(normU1Y, up_mul(wa, up_mul((double)m, up_mul(il, r))));
        normU2Y = up_add(normU2Y, up_mul(wa, up_mul((double)k, up_mul(il, r))));
        normGradW = up_add(normGradW, up_mul((double)(k + m), up_mul(wa, r)));
    }
    for (int i = nW; i < dim; ++i) {
        int k = mkK[i], m = mkM[i];
        normGradT = up_add(normGradT, up_mul((double)(k + m), up_mul(fabs(aBar[i]), rho[k + m].hi)));
    }
    double normUY = up_add(normU1Y, normU2Y);
    double normGM = (normGradW >= normGradT) ? normGradW : normGradT;
    double rhoShift = up_mul(0.5, up_add(h->banachNu, up_div(1.0, h->banachNu)));
    double cDil = up_mul(fabs(h->cL), rhoShift);
    double cAdvTail = up_add(normUY, up_mul(up_div(1.0, sMin), normGM));

    double dilFinMax = 0.0;
    for (int m = 1; m <= Kz; ++m) {
        double wOut = dn_mul((double)(Kx + 1 + m), rho[Kx + 1 + m].lo);
        double coeff = up_mul(0.5 * (double)(Kx + 1), fabs(h->cL));
        int iw = LOOK_W(Kx, m), it = LOOK_T(Kx, m);
        if (iw >= 0) { double b = up_div(up_mul(coeff, colNormA[iw]), wOut); if (b > dilFinMax) dilFinMax = b; }
        if (it >= 0) { double b = up_div(up_mul(coeff, colNormA[it]), wOut); if (b > dilFinMax) dilFinMax = b; }
    }
    for (int k = 0; k <= Kx; ++k) {
        double wOut = dn_mul((double)(k + Kz + 1), rho[k + Kz + 1].lo);
        double coeff = up_mul(0.5 * (double)(Kz + 1), fabs(h->cL));
        int iw = LOOK_W(k, Kz), it = LOOK_T(k, Kz);
        if (iw >= 0) { double b = up_div(up_mul(coeff, colNormA[iw]), wOut); if (b > dilFinMax) dilFinMax = b; }
        if (it >= 0) { double b = up_div(up_mul(coeff, colNormA[it]), wOut); if (b > dilFinMax) dilFinMax = b; }
    }
    double z1TailToFin = up_add(dilFinMax, up_mul(normAFin, cAdvTail));
    double Z1Fin = up_mul(KInf, up_add(cDil, up_add(normUY, normGM)));
    double Z1Tail = up_add(z1TailToFin, up_mul(KInf, up_add(cDil, cAdvTail)));
    double Z1 = (Z1Fin >= Z1Tail) ? Z1Fin : Z1Tail;
    double Z2 = up_mul(2.0, (normAFin >= KInf) ? normAFin : KInf);

    double p0 = 0.0, k0 = 0.0;
    int ok = check_radii_poly_c11(Y0, Z0, Z1, Z2, h->rMin, &p0, &k0);
    printf("[C11 VERIFY 2D] Kx=%d Kz=%d nu=%.4g | Y0=%.4e Z0=%.4e Z1=%.4e Z2=%.4e | r0=%.4e p(r0)=%.4e kappa=%.4f -> %s\n",
           Kx, Kz, h->viscosity, Y0, Z0, Z1, Z2, h->rMin, p0, k0, ok ? "PASS" : "FAIL");

    free(colNormA); free(fFin); free(DF); free(fTExt); free(fWExt);
    free(invLap); free(wYLo); free(wXLo); free(wX); free(mkM); free(mkK); free(rho);
    return ok;
}

/* ============================================================================
 * 6. Independent Outward-Rounded Re-Verification: 3D Leray Self-Similar NS
 * ============================================================================ */

static int in_half_lattice_3d(int k1, int k2, int k3) {
    if (k1 > 0) return 1;
    if (k1 < 0) return 0;
    if (k2 > 0) return 1;
    if (k2 < 0) return 0;
    return k3 > 0;
}

static int verify_leray_3d_c11(const Cblw1Header* h, const double* aBar, const double* invA) {
    int R = h->Nr;
    if (R < 1 || !(h->viscosity > 0.0) || !(h->banachNu >= 1.0)) return 0;
    int s = 2 * R + 1;
    int* luTbl = (int*)calloc((size_t)s * (size_t)s * (size_t)s, sizeof(int));
    int maxK = s * s * s;
    int* mK1 = (int*)calloc((size_t)maxK, sizeof(int));
    int* mK2 = (int*)calloc((size_t)maxK, sizeof(int));
    int* mK3 = (int*)calloc((size_t)maxK, sizeof(int));
    int* mNsq = (int*)calloc((size_t)maxK, sizeof(int));
    int* mL1 = (int*)calloc((size_t)maxK, sizeof(int));
    Iv* e1 = (Iv*)calloc((size_t)maxK * 3u, sizeof(Iv));
    Iv* e2 = (Iv*)calloc((size_t)maxK * 3u, sizeof(Iv));

    int nK = 0;
    for (int k1 = -R; k1 <= R; ++k1) {
        for (int k2 = -R; k2 <= R; ++k2) {
            for (int k3 = -R; k3 <= R; ++k3) {
                int nsq = k1 * k1 + k2 * k2 + k3 * k3;
                if (nsq == 0 || nsq > R * R || !in_half_lattice_3d(k1, k2, k3)) continue;
                int id = nK++;
                mK1[id] = k1; mK2[id] = k2; mK3[id] = k3;
                mNsq[id] = nsq;
                mL1[id] = abs(k1) + abs(k2) + abs(k3);
                int ref[3] = {1, 0, 0};
                if (abs(k1) >= abs(k2) && abs(k1) >= abs(k3)) { ref[0] = 0; ref[1] = 1; ref[2] = 0; }
                int v1[3] = {k2 * ref[2] - k3 * ref[1], k3 * ref[0] - k1 * ref[2], k1 * ref[1] - k2 * ref[0]};
                int v1sq = v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2];
                Iv n1 = {dn_sqrt((double)v1sq), up_sqrt((double)v1sq)};
                Iv inv1 = iv_div(iv_exact(1.0), n1);
                for (int c = 0; c < 3; ++c) e1[id * 3 + c] = iv_mul(iv_exact((double)v1[c]), inv1);
                int v2[3] = {k2 * v1[2] - k3 * v1[1], k3 * v1[0] - k1 * v1[2], k1 * v1[1] - k2 * v1[0]};
                double v2sq = (double)v2[0] * v2[0] + (double)v2[1] * v2[1] + (double)v2[2] * v2[2];
                Iv n2 = {dn_sqrt(v2sq), up_sqrt(v2sq)};
                Iv inv2 = iv_div(iv_exact(1.0), n2);
                for (int c = 0; c < 3; ++c) e2[id * 3 + c] = iv_mul(iv_exact((double)v2[c]), inv2);
                luTbl[((size_t)(k1 + R) * s + (k2 + R)) * s + (k3 + R)] = id + 1;
                luTbl[((size_t)(-k1 + R) * s + (-k2 + R)) * s + (-k3 + R)] = -(id + 1);
            }
        }
    }
    int dim = 2 * nK;
    if (h->numModes != dim || (int)h->aBarCount != dim || (int)h->invACount != dim * dim) {
        fprintf(stderr, "[C11 FAIL] 3D Leray dim mismatch\n");
        return 0;
    }

    int maxDeg = 6 * R + 6;
    Iv* rho = (Iv*)calloc((size_t)(maxDeg + 1), sizeof(Iv));
    rho[0] = iv_exact(1.0);
    for (int d = 1; d <= maxDeg; ++d) rho[d] = iv_mul(rho[d - 1], iv_exact(h->banachNu));

    double* wX = (double*)calloc((size_t)dim, sizeof(double));
    double* wXLo = (double*)calloc((size_t)dim, sizeof(double));
    double* wYLo = (double*)calloc((size_t)dim, sizeof(double));
    for (int i = 0; i < nK; ++i) {
        Iv kn = {dn_sqrt((double)mNsq[i]), up_sqrt((double)mNsq[i])};
        Iv wx = iv_mul(kn, rho[mL1[i]]);
        wX[2 * i] = wX[2 * i + 1] = wx.hi;
        wXLo[2 * i] = wXLo[2 * i + 1] = wx.lo;
        wYLo[2 * i] = wYLo[2 * i + 1] = rho[mL1[i]].lo;
    }

    Iv nuIv = iv_exact(h->viscosity), lamIv = iv_neg(iv_exact(h->cOmega)), cLIv = iv_exact(h->cL);
    Iv fIv = iv_exact(h->forcingAmp);
    Iv* fFin = (Iv*)calloc((size_t)dim, sizeof(Iv));
    Iv* DF = (Iv*)calloc((size_t)dim * (size_t)dim, sizeof(Iv));
    int s2 = 4 * R + 1;
    size_t vol2 = (size_t)s2 * (size_t)s2 * (size_t)s2;
    Iv* tailV = (Iv*)calloc(vol2 * 3u, sizeof(Iv));
    uint8_t* tailU = (uint8_t*)calloc(vol2, 1);

    #define LU3(a, b, c) (((a) < -R || (a) > R || (b) < -R || (b) > R || (c) < -R || (c) > R) ? 0 : luTbl[((size_t)((a) + R) * s + ((b) + R)) * s + ((c) + R)])
    #define TI3(a, b, c) (((size_t)((a) + 2 * R) * s2 + ((b) + 2 * R)) * s2 + ((c) + 2 * R))

    for (int i = 0; i < nK; ++i) {
        int i0 = 2 * i, i1 = 2 * i + 1;
        Iv a0 = iv_exact(aBar[i0]), a1 = iv_exact(aBar[i1]);
        Iv diag = iv_add(iv_mul(nuIv, iv_exact((double)mNsq[i])), lamIv);
        fFin[i0] = iv_add(fFin[i0], iv_mul(diag, a0));
        fFin[i1] = iv_add(fFin[i1], iv_mul(diag, a1));
        DF[(size_t)i0 * dim + i0] = diag;
        DF[(size_t)i1 * dim + i1] = diag;
        if (h->forcingAmp != 0.0 && ((mK1[i] == 1 && mK2[i] == 1 && mK3[i] == 0) ||
                                     (mK1[i] == 0 && mK2[i] == 1 && mK3[i] == 1))) {
            fFin[i0] = iv_sub(fFin[i0], fIv);
            fFin[i1] = iv_sub(fFin[i1], iv_mul(iv_exact(0.5), fIv));
        }
        if (h->cL != 0.0) {
            int kd[3] = {mK1[i], mK2[i], mK3[i]};
            Iv vk[3];
            for (int c = 0; c < 3; ++c) vk[c] = iv_add(iv_mul(a0, e1[i * 3 + c]), iv_mul(a1, e2[i * 3 + c]));
            for (int d = 0; d < 3; ++d) {
                if (kd[d] == 0) continue;
                for (int sg = -1; sg <= 1; sg += 2) {
                    int q1 = mK1[i] + (d == 0 ? sg : 0);
                    int q2 = mK2[i] + (d == 1 ? sg : 0);
                    int q3 = mK3[i] + (d == 2 ? sg : 0);
                    if (q1 == 0 && q2 == 0 && q3 == 0) continue;
                    int lu = LU3(q1, q2, q3);
                    Iv cfBase = iv_mul(cLIv, iv_exact(0.5 * (double)(kd[d] * sg)));
                    if (lu != 0) {
                        int qId = (lu > 0) ? (lu - 1) : (-lu - 1);
                        Iv cf = iv_mul(cfBase, iv_exact(lu > 0 ? 1.0 : -1.0));
                        Iv d11 = iv_exact(0.0), d12 = iv_exact(0.0), d21 = iv_exact(0.0), d22 = iv_exact(0.0);
                        for (int c = 0; c < 3; ++c) {
                            d11 = iv_add(d11, iv_mul(e1[qId * 3 + c], e1[i * 3 + c]));
                            d12 = iv_add(d12, iv_mul(e1[qId * 3 + c], e2[i * 3 + c]));
                            d21 = iv_add(d21, iv_mul(e2[qId * 3 + c], e1[i * 3 + c]));
                            d22 = iv_add(d22, iv_mul(e2[qId * 3 + c], e2[i * 3 + c]));
                        }
                        int q0 = 2 * qId, q1i = 2 * qId + 1;
                        Iv c11 = iv_mul(cf, d11), c12 = iv_mul(cf, d12), c21 = iv_mul(cf, d21), c22 = iv_mul(cf, d22);
                        fFin[q0] = iv_add(fFin[q0], iv_add(iv_mul(c11, a0), iv_mul(c12, a1)));
                        fFin[q1i] = iv_add(fFin[q1i], iv_add(iv_mul(c21, a0), iv_mul(c22, a1)));
                        DF[(size_t)q0 * dim + i0] = iv_add(DF[(size_t)q0 * dim + i0], c11);
                        DF[(size_t)q0 * dim + i1] = iv_add(DF[(size_t)q0 * dim + i1], c12);
                        DF[(size_t)q1i * dim + i0] = iv_add(DF[(size_t)q1i * dim + i0], c21);
                        DF[(size_t)q1i * dim + i1] = iv_add(DF[(size_t)q1i * dim + i1], c22);
                    } else {
                        int h1 = q1, h2 = q2, h3 = q3;
                        Iv hS = iv_exact(1.0);
                        if (!in_half_lattice_3d(h1, h2, h3)) { h1 = -h1; h2 = -h2; h3 = -h3; hS = iv_exact(-1.0); }
                        size_t ti = TI3(h1, h2, h3);
                        tailU[ti] = 1;
                        Iv cf = iv_mul(cfBase, hS);
                        for (int c = 0; c < 3; ++c) tailV[ti * 3 + c] = iv_add(tailV[ti * 3 + c], iv_mul(cf, vk[c]));
                    }
                }
            }
        }
    }

    for (int ip = 0; ip < nK; ++ip) {
        int p0 = 2 * ip, p1 = 2 * ip + 1;
        if (aBar[p0] == 0.0 && aBar[p1] == 0.0) continue;
        Iv ap0 = iv_exact(aBar[p0]), ap1 = iv_exact(aBar[p1]);
        for (int iq = 0; iq < nK; ++iq) {
            int q0 = 2 * iq, q1 = 2 * iq + 1;
            if (aBar[q0] == 0.0 && aBar[q1] == 0.0) continue;
            Iv aq0 = iv_exact(aBar[q0]), aq1 = iv_exact(aBar[q1]);
            Iv e1Q = iv_add(iv_add(iv_mul(e1[ip * 3 + 0], iv_exact((double)mK1[iq])),
                                   iv_mul(e1[ip * 3 + 1], iv_exact((double)mK2[iq]))),
                            iv_mul(e1[ip * 3 + 2], iv_exact((double)mK3[iq])));
            Iv e2Q = iv_add(iv_add(iv_mul(e2[ip * 3 + 0], iv_exact((double)mK1[iq])),
                                   iv_mul(e2[ip * 3 + 1], iv_exact((double)mK2[iq]))),
                            iv_mul(e2[ip * 3 + 2], iv_exact((double)mK3[iq])));
            Iv vpQ = iv_add(iv_mul(ap0, e1Q), iv_mul(ap1, e2Q));
            Iv vq[3];
            for (int c = 0; c < 3; ++c) vq[c] = iv_add(iv_mul(aq0, e1[iq * 3 + c]), iv_mul(aq1, e2[iq * 3 + c]));
            for (int sg = -1; sg <= 1; sg += 2) {
                int k1 = mK1[ip] + sg * mK1[iq], k2 = mK2[ip] + sg * mK2[iq], k3 = mK3[ip] + sg * mK3[iq];
                if (k1 == 0 && k2 == 0 && k3 == 0) continue;
                int lu = LU3(k1, k2, k3);
                if (lu != 0) {
                    int kId = (lu > 0) ? (lu - 1) : (-lu - 1);
                    Iv kS = iv_exact(lu > 0 ? 1.0 : -1.0);
                    int k0 = 2 * kId, k1i = 2 * kId + 1;
                    Iv q1k1 = iv_exact(0.0), q2k1 = iv_exact(0.0), q1k2 = iv_exact(0.0), q2k2 = iv_exact(0.0);
                    for (int c = 0; c < 3; ++c) {
                        q1k1 = iv_add(q1k1, iv_mul(e1[iq * 3 + c], e1[kId * 3 + c]));
                        q2k1 = iv_add(q2k1, iv_mul(e2[iq * 3 + c], e1[kId * 3 + c]));
                        q1k2 = iv_add(q1k2, iv_mul(e1[iq * 3 + c], e2[kId * 3 + c]));
                        q2k2 = iv_add(q2k2, iv_mul(e2[iq * 3 + c], e2[kId * 3 + c]));
                    }
                    Iv vq1 = iv_add(iv_mul(aq0, q1k1), iv_mul(aq1, q2k1));
                    Iv vq2 = iv_add(iv_mul(aq0, q1k2), iv_mul(aq1, q2k2));
                    fFin[k0] = iv_add(fFin[k0], iv_mul(kS, iv_mul(vpQ, vq1)));
                    fFin[k1i] = iv_add(fFin[k1i], iv_mul(kS, iv_mul(vpQ, vq2)));
                    DF[(size_t)k0 * dim + p0] = iv_add(DF[(size_t)k0 * dim + p0], iv_mul(kS, iv_mul(e1Q, vq1)));
                    DF[(size_t)k0 * dim + p1] = iv_add(DF[(size_t)k0 * dim + p1], iv_mul(kS, iv_mul(e2Q, vq1)));
                    DF[(size_t)k1i * dim + p0] = iv_add(DF[(size_t)k1i * dim + p0], iv_mul(kS, iv_mul(e1Q, vq2)));
                    DF[(size_t)k1i * dim + p1] = iv_add(DF[(size_t)k1i * dim + p1], iv_mul(kS, iv_mul(e2Q, vq2)));
                    DF[(size_t)k0 * dim + q0] = iv_add(DF[(size_t)k0 * dim + q0], iv_mul(kS, iv_mul(vpQ, q1k1)));
                    DF[(size_t)k0 * dim + q1] = iv_add(DF[(size_t)k0 * dim + q1], iv_mul(kS, iv_mul(vpQ, q2k1)));
                    DF[(size_t)k1i * dim + q0] = iv_add(DF[(size_t)k1i * dim + q0], iv_mul(kS, iv_mul(vpQ, q1k2)));
                    DF[(size_t)k1i * dim + q1] = iv_add(DF[(size_t)k1i * dim + q1], iv_mul(kS, iv_mul(vpQ, q2k2)));
                } else {
                    int h1 = k1, h2 = k2, h3 = k3;
                    Iv hS = iv_exact(1.0);
                    if (!in_half_lattice_3d(h1, h2, h3)) { h1 = -h1; h2 = -h2; h3 = -h3; hS = iv_exact(-1.0); }
                    size_t ti = TI3(h1, h2, h3);
                    tailU[ti] = 1;
                    Iv fac = iv_mul(hS, vpQ);
                    for (int c = 0; c < 3; ++c) tailV[ti * 3 + c] = iv_add(tailV[ti * 3 + c], iv_mul(fac, vq[c]));
                }
            }
        }
    }

    double Y0Fin = 0.0;
    for (int i = 0; i < dim; ++i) {
        Iv acc = iv_exact(0.0);
        for (int j = 0; j < dim; ++j) acc = iv_add(acc, iv_mul(iv_exact(invA[(size_t)i * dim + j]), fFin[j]));
        Y0Fin = up_add(Y0Fin, up_mul(wX[i], iv_mag(acc)));
    }
    double Y0Tail = 0.0;
    double sqrt2Up = up_sqrt(2.0);
    for (int k1 = -2 * R; k1 <= 2 * R; ++k1) {
        for (int k2 = -2 * R; k2 <= 2 * R; ++k2) {
            for (int k3 = -2 * R; k3 <= 2 * R; ++k3) {
                size_t ti = TI3(k1, k2, k3);
                if (!tailU[ti]) continue;
                int nsq = k1 * k1 + k2 * k2 + k3 * k3;
                int l1 = abs(k1) + abs(k2) + abs(k3);
                double v0 = iv_mag(tailV[ti * 3 + 0]), v1 = iv_mag(tailV[ti * 3 + 1]), v2 = iv_mag(tailV[ti * 3 + 2]);
                double vn = up_sqrt(up_add(up_add(up_mul(v0, v0), up_mul(v1, v1)), up_mul(v2, v2)));
                Iv diag = iv_add(iv_mul(nuIv, iv_exact((double)nsq)), lamIv);
                Iv kn = {dn_sqrt((double)nsq), up_sqrt((double)nsq)};
                double gain = iv_div(iv_mul(kn, rho[l1]), diag).hi;
                Y0Tail = up_add(Y0Tail, up_mul(sqrt2Up, up_mul(gain, vn)));
            }
        }
    }
    double Y0 = up_add(Y0Fin, Y0Tail);

    double Z0 = 0.0;
    for (int j = 0; j < dim; ++j) {
        double cs = 0.0;
        for (int i = 0; i < dim; ++i) {
            Iv acc = iv_exact(0.0);
            for (int p = 0; p < dim; ++p) acc = iv_add(acc, iv_mul(iv_exact(invA[(size_t)i * dim + p]), DF[(size_t)p * dim + j]));
            if (i == j) acc = iv_sub(iv_exact(1.0), acc);
            cs = up_add(cs, up_mul(wX[i], iv_mag(acc)));
        }
        double cn = up_div(cs, wXLo[j]);
        if (cn > Z0) Z0 = cn;
    }

    double normAFin = 0.0;
    double* colNormA = (double*)calloc((size_t)dim, sizeof(double));
    for (int j = 0; j < dim; ++j) {
        double cs = 0.0;
        for (int i = 0; i < dim; ++i) cs = up_add(cs, up_mul(wX[i], fabs(invA[(size_t)i * dim + j])));
        colNormA[j] = cs;
        double cn = up_div(cs, wYLo[j]);
        if (cn > normAFin) normAFin = cn;
    }

    double rNext = (double)(R + 1);
    double KInf = up_div(rNext, dn_add(dn_mul(h->viscosity, rNext * rNext), lamIv.lo));
    if (h->viscosity * rNext * rNext < lamIv.lo && lamIv.lo > 0.0) {
        double pk = up_div(1.0, dn_mul(2.0, dn_sqrt(dn_mul(h->viscosity, lamIv.lo))));
        if (pk > KInf) KInf = pk;
    }
    double normUY = 0.0, normUX = 0.0;
    for (int i = 0; i < nK; ++i) {
        double amp = up_add(fabs(aBar[2 * i]), fabs(aBar[2 * i + 1]));
        normUY = up_add(normUY, up_mul(amp, rho[mL1[i]].hi));
        normUX = up_add(normUX, up_mul(amp, wX[2 * i]));
    }
    double rhoShift = up_mul(0.5, up_add(h->banachNu, up_div(1.0, h->banachNu)));
    double cDil = up_mul(up_sqrt(6.0), up_mul(fabs(h->cL), rhoShift));
    double z1DilT2F = 0.0;
    if (h->cL != 0.0) {
        for (int i = 0; i < nK; ++i) {
            for (int d = 0; d < 3; ++d) {
                for (int sg = -1; sg <= 1; sg += 2) {
                    int q1 = mK1[i] + (d == 0 ? sg : 0), q2 = mK2[i] + (d == 1 ? sg : 0), q3 = mK3[i] + (d == 2 ? sg : 0);
                    if (q1 * q1 + q2 * q2 + q3 * q3 <= R * R) continue;
                    int qd = (d == 0 ? q1 : (d == 1 ? q2 : q3));
                    if (qd == 0) continue;
                    int qL1 = abs(q1) + abs(q2) + abs(q3);
                    double wqLo = dn_mul(dn_sqrt((double)(q1 * q1 + q2 * q2 + q3 * q3)), rho[qL1].lo);
                    double coeff = up_mul(0.5 * (double)abs(qd), up_mul(sqrt2Up, fabs(h->cL)));
                    double cMax = (colNormA[2 * i] >= colNormA[2 * i + 1]) ? colNormA[2 * i] : colNormA[2 * i + 1];
                    double b = up_div(up_mul(6.0, up_mul(coeff, cMax)), wqLo);
                    if (b > z1DilT2F) z1DilT2F = b;
                }
            }
        }
    }
    double cAdvTail = up_mul(2.0 * sqrt2Up, up_add(normUY, up_div(normUX, rNext)));
    double cAdvFin = up_mul(2.0 * sqrt2Up, up_add(normUY, normUX));
    double Z1Fin = up_mul(KInf, up_add(cDil, cAdvFin));
    double Z1Tail = up_add(up_add(z1DilT2F, up_mul(normAFin, cAdvTail)), up_mul(KInf, up_add(cDil, cAdvTail)));
    double Z1 = (Z1Fin >= Z1Tail) ? Z1Fin : Z1Tail;
    double Z2 = up_mul(up_mul(4.0, sqrt2Up), (normAFin >= KInf) ? normAFin : KInf);

    double p0 = 0.0, k0 = 0.0;
    int ok = check_radii_poly_c11(Y0, Z0, Z1, Z2, h->rMin, &p0, &k0);
    printf("[C11 VERIFY 3D] R=%d dof=%d nu=%.4g f=%.4g | Y0=%.4e Z0=%.4e Z1=%.4e Z2=%.4e | r0=%.4e p(r0)=%.4e kappa=%.4f -> %s\n",
           R, dim, h->viscosity, h->forcingAmp, Y0, Z0, Z1, Z2, h->rMin, p0, k0, ok ? "PASS" : "FAIL");

    free(colNormA); free(tailU); free(tailV); free(DF); free(fFin);
    free(wYLo); free(wXLo); free(wX); free(rho);
    free(e2); free(e1); free(mL1); free(mNsq); free(mK3); free(mK2); free(mK1); free(luTbl);
    return ok;
}

/* ============================================================================
 * 6B. Independent Outward-Rounded Re-Verification: Pure Inviscid (nu = 0) 1D gCLM
 *     (Dual-Modulation Weighted-H^1 Coercivity + Folded K_str + Zero-Trust Cholesky)
 * ============================================================================ */

static inline Iv iv_widen_ulps(double v, int ulps) {
    double lo = fp_barrier(v), hi = fp_barrier(v);
    for (int i = 0; i < ulps; ++i) {
        lo = nextafter(lo, -INFINITY);
        hi = nextafter(hi,  INFINITY);
    }
    Iv r = {lo, hi};
    return r;
}

static inline Iv iv_sin_pt_c11(double x) {
    Iv r = iv_widen_ulps(sin(fp_barrier(x)), 4);
    if (r.lo < -1.0) r.lo = -1.0;
    if (r.hi >  1.0) r.hi =  1.0;
    return r;
}

static inline Iv iv_cos_pt_c11(double x) {
    Iv r = iv_widen_ulps(cos(fp_barrier(x)), 4);
    if (r.lo < -1.0) r.lo = -1.0;
    if (r.hi >  1.0) r.hi =  1.0;
    return r;
}

static inline Iv iv_sin_0pi_c11(double a, double b) {
    const double halfPiLo = 1.57079632679489655800;
    const double halfPiHi = 1.57079632679489678004;
    if (a < 0.0) a = 0.0;
    Iv sa = iv_sin_pt_c11(a), sb = iv_sin_pt_c11(b);
    double lo = (sa.lo < sb.lo) ? sa.lo : sb.lo;
    double hi = (sa.hi > sb.hi) ? sa.hi : sb.hi;
    if (a <= halfPiHi && b >= halfPiLo) hi = 1.0;
    if (lo < 0.0) lo = 0.0;
    if (hi > 1.0) hi = 1.0;
    Iv r = {lo, hi};
    return r;
}

static inline Iv iv_cos_0pi_c11(double a, double b) {
    if (a < 0.0) a = 0.0;
    Iv ca = iv_cos_pt_c11(a), cb = iv_cos_pt_c11(b);
    double lo = cb.lo;
    double hi = ca.hi;
    if (lo < -1.0) lo = -1.0;
    if (hi >  1.0) hi =  1.0;
    Iv r = {lo, hi};
    return r;
}

static inline Iv iv_tan_half_c11(double a, double b) {
    Iv sa = iv_sin_0pi_c11(0.5 * a, 0.5 * b);
    Iv ca = iv_cos_0pi_c11(0.5 * a, 0.5 * b);
    double lo = (a <= 0.0) ? 0.0 : dn_div(sa.lo, ca.hi);
    double hi = up_div(sa.hi, ca.lo);
    Iv r = {lo, hi};
    return r;
}

static inline Iv iv_log_pos_c11(Iv x) {
    Iv a = iv_widen_ulps(log(fp_barrier(x.lo)), 4);
    Iv b = iv_widen_ulps(log(fp_barrier(x.hi)), 4);
    Iv r = {a.lo, b.hi};
    return r;
}

static inline Iv iv_sqrt_c11(Iv x) {
    Iv r = {dn_sqrt(x.lo), up_sqrt(x.hi)};
    return r;
}

typedef struct {
    int N;
    int isSin;
    Iv c0;
    Iv* coeff;
    double* cMid;
    double* kcMid;
    double sumAbs;
    double sumRad;
    double sumKRad;
    double m1Bound;
    double m2Bound;
} TrigPolyC11;

static void trig_finalize_c11(TrigPolyC11* p) {
    double m1 = 0.0, m2 = 0.0, sa = 0.0, sr = 0.0, skr = 0.0;
    p->cMid  = (double*)calloc((size_t)(p->N + 1), sizeof(double));
    p->kcMid = (double*)calloc((size_t)(p->N + 1), sizeof(double));
    for (int k = 1; k <= p->N; ++k) {
        double lo = p->coeff[k].lo, hi = p->coeff[k].hi;
        double ak = iv_mag(p->coeff[k]);
        double kd = (double)k;
        double mid = 0.5 * lo + 0.5 * hi;
        double rl = up_sub(mid, lo), rh = up_sub(hi, mid);
        double rad = (rl > rh) ? rl : rh;
        if (p->cMid)  p->cMid[k] = mid;
        if (p->kcMid) p->kcMid[k] = kd * mid;
        sa = up_add(sa, ak);
        sr = up_add(sr, rad);
        skr = up_add(skr, up_mul(rad, kd));
        m1 = up_add(m1, up_mul(ak, kd));
        m2 = up_add(m2, up_mul(ak, kd * kd));
    }
    p->sumAbs = sa;
    p->sumRad = sr;
    p->sumKRad = skr;
    p->m1Bound = m1;
    p->m2Bound = m2;
}

static void trig_free_c11(TrigPolyC11* p) {
    free(p->cMid);
    free(p->kcMid);
    p->cMid = NULL;
    p->kcMid = NULL;
}

/* Fill isometric angle-addition tables ck[k] ~= cos(k*th), sk[k] ~= sin(k*th) for k=1..N
 * using 4 independent parallel recurrence chains (step +4 by (cos 4th, sin 4th)):
 * breaks the 8-cycle serial recurrence dependency 4x AND reduces error depth 4x! */
static int fill_trig_table_c11(int N, double thMid, double* restrict ck, double* restrict sk, double* outErr) {
    double c1 = cos(fp_barrier(thMid));
    double s1 = sin(fp_barrier(thMid));
    ck[0] = 1.0; sk[0] = 0.0;
    if (N >= 1) { ck[1] = c1; sk[1] = s1; }
    if (N >= 2) { ck[2] = c1 * c1 - s1 * s1; sk[2] = 2.0 * s1 * c1; }
    if (N >= 3) { ck[3] = ck[2] * c1 - sk[2] * s1; sk[3] = sk[2] * c1 + ck[2] * s1; }
    if (N >= 4) {
        double c4 = ck[2] * ck[2] - sk[2] * sk[2];
        double s4 = 2.0 * sk[2] * ck[2];
        ck[4] = c4; sk[4] = s4;
        int k = 5;
        for (; k + 3 <= N; k += 4) {
            double c0 = ck[k - 4], s0 = sk[k - 4];
            double c1p = ck[k - 3], s1p = sk[k - 3];
            double c2p = ck[k - 2], s2p = sk[k - 2];
            double c3p = ck[k - 1], s3p = sk[k - 1];
            ck[k + 0] = c0 * c4 - s0 * s4;   sk[k + 0] = s0 * c4 + c0 * s4;
            ck[k + 1] = c1p * c4 - s1p * s4; sk[k + 1] = s1p * c4 + c1p * s4;
            ck[k + 2] = c2p * c4 - s2p * s4; sk[k + 2] = s2p * c4 + c2p * s4;
            ck[k + 3] = c3p * c4 - s3p * s4; sk[k + 3] = s3p * c4 + c3p * s4;
        }
        for (; k <= N; ++k) {
            double cp = ck[k - 4], sp = sk[k - 4];
            ck[k] = cp * c4 - sp * s4;
            sk[k] = sp * c4 + cp * s4;
        }
    }
    int chkStart = (N >= 4) ? (N - 3) : 1;
    for (int k = chkStart; k <= N; ++k) {
        if (fabs(ck[k] * ck[k] + sk[k] * sk[k] - 1.0) > 1e-8) return 0;
    }
    *outErr = up_mul((double)(16 * N + 16), 0x1p-53);
    return 1;
}

static inline Iv trig_finish_iv_c11(const TrigPolyC11* p, double fM, double dfM, double rad,
                                    double trigErr, double gammaN) {
    double c0Rad = 0.0;
    if (!p->isSin) {
        double c0m = 0.5 * p->c0.lo + 0.5 * p->c0.hi;
        fM += c0m;
        double rl = up_sub(c0m, p->c0.lo), rh = up_sub(p->c0.hi, c0m);
        c0Rad = (rl > rh) ? rl : rh;
    }
    int n = p->N;
    double errScale = up_add(trigErr, gammaN);
    double fErr  = up_add(up_add(c0Rad, p->sumRad),
                          up_add(up_mul(errScale, p->sumAbs), up_mul((double)(2 * n + 4), DBL_MIN)));
    double dfErr = up_add(p->sumKRad,
                          up_add(up_mul(errScale, p->m1Bound), up_mul((double)(2 * n + 4), DBL_MIN)));
    double dfMag = up_add(fabs(dfM), dfErr);
    double err1 = up_mul(dfMag, rad);
    double err2 = up_mul(0.5, up_mul(p->m2Bound, up_mul(rad, rad)));
    double tot2 = up_add(err1, err2);
    double tot1 = up_mul(p->m1Bound, rad);
    double tot  = up_add(fErr, (tot1 < tot2) ? tot1 : tot2);
    Iv r = {dn_sub(fM, tot), up_add(fM, tot)};
    return r;
}

static Iv trig_eval_table_c11(const TrigPolyC11* p, double thLo, double thHi,
                              const double* restrict ck, const double* restrict sk,
                              double trigErr, double gammaN) {
    double thMid = 0.5 * (thLo + thHi);
    double radHi = up_sub(thHi, thMid), radLo = up_sub(thMid, thLo);
    double rad = (radHi > radLo) ? radHi : radLo;
    const double* restrict cm = p->cMid;
    const double* restrict kcm = p->kcMid;
    int n = p->N;
    double f0 = 0.0, f1 = 0.0, f2 = 0.0, f3 = 0.0;
    double d0 = 0.0, d1 = 0.0, d2 = 0.0, d3 = 0.0;
    int k = 1;
    if (p->isSin) {
        for (; k + 3 <= n; k += 4) {
            f0 += cm[k + 0] * sk[k + 0]; d0 += kcm[k + 0] * ck[k + 0];
            f1 += cm[k + 1] * sk[k + 1]; d1 += kcm[k + 1] * ck[k + 1];
            f2 += cm[k + 2] * sk[k + 2]; d2 += kcm[k + 2] * ck[k + 2];
            f3 += cm[k + 3] * sk[k + 3]; d3 += kcm[k + 3] * ck[k + 3];
        }
        double fM = (f0 + f1) + (f2 + f3), dfM = (d0 + d1) + (d2 + d3);
        for (; k <= n; ++k) { fM += cm[k] * sk[k]; dfM += kcm[k] * ck[k]; }
        return trig_finish_iv_c11(p, fM, dfM, rad, trigErr, gammaN);
    } else {
        for (; k + 3 <= n; k += 4) {
            f0 += cm[k + 0] * ck[k + 0]; d0 -= kcm[k + 0] * sk[k + 0];
            f1 += cm[k + 1] * ck[k + 1]; d1 -= kcm[k + 1] * sk[k + 1];
            f2 += cm[k + 2] * ck[k + 2]; d2 -= kcm[k + 2] * sk[k + 2];
            f3 += cm[k + 3] * ck[k + 3]; d3 -= kcm[k + 3] * sk[k + 3];
        }
        double fM = (f0 + f1) + (f2 + f3), dfM = (d0 + d1) + (d2 + d3);
        for (; k <= n; ++k) { fM += cm[k] * ck[k]; dfM -= kcm[k] * sk[k]; }
        return trig_finish_iv_c11(p, fM, dfM, rad, trigErr, gammaN);
    }
}

/* Fused single-pass evaluation of 6 trig polynomials (pQ, pQT, pQTT, pW, pUp, pUpT)
 * sharing one load of ck[k] and sk[k] per mode (6x less trig table traffic in scan loop!). */
static void trig_eval_scan6_c11(const TrigPolyC11* pQ, const TrigPolyC11* pQT, const TrigPolyC11* pQTT,
                                const TrigPolyC11* pW, const TrigPolyC11* pUp, const TrigPolyC11* pUpT,
                                double thLo, double thHi,
                                const double* restrict ck, const double* restrict sk,
                                double trigErr, double gammaN,
                                Iv* outQ, Iv* outQT, Iv* outQTT, Iv* outW, Iv* outUp, Iv* outUpT) {
    double thMid = 0.5 * (thLo + thHi);
    double radHi = up_sub(thHi, thMid), radLo = up_sub(thMid, thLo);
    double rad = (radHi > radLo) ? radHi : radLo;
    int nQ = pQ->N, nUp = pUp->N;
    const double* restrict qC  = pQ->cMid;   const double* restrict qK  = pQ->kcMid;
    const double* restrict qtC = pQT->cMid;  const double* restrict qtK = pQT->kcMid;
    const double* restrict qttC= pQTT->cMid; const double* restrict qttK= pQTT->kcMid;
    const double* restrict wC  = pW->cMid;   const double* restrict wK  = pW->kcMid;
    const double* restrict uC  = pUp->cMid;  const double* restrict uK  = pUp->kcMid;
    const double* restrict utC = pUpT->cMid; const double* restrict utK = pUpT->kcMid;
    double fq = 0.0, dq = 0.0, fqt = 0.0, dqt = 0.0, fqtt = 0.0, dqtt = 0.0;
    double fw = 0.0, dw = 0.0, fu = 0.0, du = 0.0, fut = 0.0, dut = 0.0;
    /* pQ, pQTT, pW, pUp are cosine series (isSin=0); pQT, pUpT are sine series (isSin=1). */
    for (int k = 1; k <= nQ; ++k) {
        double c = ck[k], s = sk[k];
        fq   += qC[k]   * c; dq   -= qK[k]   * s;
        fqt  += qtC[k]  * s; dqt  += qtK[k]  * c;
        fqtt += qttC[k] * c; dqtt -= qttK[k] * s;
        fw   += wC[k]   * c; dw   -= wK[k]   * s;
        fu   += uC[k]   * c; du   -= uK[k]   * s;
        fut  += utC[k]  * s; dut  += utK[k]  * c;
    }
    for (int k = nQ + 1; k <= nUp; ++k) {
        double c = ck[k], s = sk[k];
        fu  += uC[k]  * c; du  -= uK[k]  * s;
        fut += utC[k] * s; dut += utK[k] * c;
    }
    *outQ   = trig_finish_iv_c11(pQ,   fq,   dq,   rad, trigErr, gammaN);
    *outQT  = trig_finish_iv_c11(pQT,  fqt,  dqt,  rad, trigErr, gammaN);
    *outQTT = trig_finish_iv_c11(pQTT, fqtt, dqtt, rad, trigErr, gammaN);
    *outW   = trig_finish_iv_c11(pW,   fw,   dw,   rad, trigErr, gammaN);
    *outUp  = trig_finish_iv_c11(pUp,  fu,   du,   rad, trigErr, gammaN);
    *outUpT = trig_finish_iv_c11(pUpT, fut,  dut,  rad, trigErr, gammaN);
}

static Iv trig_eval_iv_c11(const TrigPolyC11* p, double thLo, double thHi) {
    int n = p->N;
    double thMid = 0.5 * (thLo + thHi);
    double* ck = (double*)malloc((size_t)(n + 1) * sizeof(double));
    double* sk = (double*)malloc((size_t)(n + 1) * sizeof(double));
    double trigErr = 0.0;
    if (ck && sk && p->cMid && p->kcMid && fill_trig_table_c11(n, thMid, ck, sk, &trigErr)) {
        double gammaN = up_div(up_mul((double)(n + 2), 0x1p-53),
                               dn_sub(1.0, up_mul((double)(2 * n + 4), 0x1p-53)));
        Iv r = trig_eval_table_c11(p, thLo, thHi, ck, sk, trigErr, gammaN);
        free(ck); free(sk);
        return r;
    }
    free(ck); free(sk);
    /* Fallback to direct term-by-term outward interval evaluation */
    double radHi = up_sub(thHi, thMid), radLo = up_sub(thMid, thLo);
    double rad = (radHi > radLo) ? radHi : radLo;
    Iv fMid = p->isSin ? iv_exact(0.0) : p->c0;
    Iv dfMid = iv_exact(0.0);
    for (int k = 1; k <= p->N; ++k) {
        double kth = (double)k * thMid;
        double argErr = fp_up(fabs(kth)) - fabs(kth);
        Iv s = iv_sin_pt_c11(kth);
        Iv c = iv_cos_pt_c11(kth);
        s.lo = dn_sub(s.lo, argErr); s.hi = up_add(s.hi, argErr);
        c.lo = dn_sub(c.lo, argErr); c.hi = up_add(c.hi, argErr);
        Iv tr = p->isSin ? s : c;
        Iv dtr = p->isSin ? c : iv_neg(s);
        fMid = iv_add(fMid, iv_mul(p->coeff[k], tr));
        dfMid = iv_add(dfMid, iv_mul(iv_mul(p->coeff[k], iv_exact((double)k)), dtr));
    }
    double err1 = up_mul(iv_mag(dfMid), rad);
    double err2 = up_mul(0.5, up_mul(p->m2Bound, up_mul(rad, rad)));
    double tot2 = up_add(err1, err2);
    double tot1 = up_mul(p->m1Bound, rad);
    double tot = (tot1 < tot2) ? tot1 : tot2;
    Iv r = {dn_sub(fMid.lo, tot), up_add(fMid.hi, tot)};
    return r;
}

/* Right-looking NB=32 blocked Cholesky with 4x4 register-blocked SYRK trailing update.
 * Reduces L2/L3 traffic 4x on M=512 while remaining 100% untrusted (certified below by
 * Cauchy-Schwarz 4x4 blocked Higham residual ||(S - shift*I) - L*L^T||_inf). */
static int try_cholesky_c11(int M, int ld, const double* restrict S, double shift,
                            double* restrict L, double* restrict invDiag) {
    for (int i = 0; i < M; ++i) {
        const double* Si = S + (size_t)i * (size_t)ld;
        double* Li = L + (size_t)i * (size_t)ld;
        memcpy(Li, Si, (size_t)(i + 1) * sizeof(double));
        Li[i] -= shift;
    }
    const int NB = 32;
    for (int p = 0; p < M; p += NB) {
        int pe = (p + NB < M) ? (p + NB) : M;
        /* 1. Factor pb x pb diagonal panel in-place (L1d-resident) */
        for (int i = p; i < pe; ++i) {
            double* Li = L + (size_t)i * (size_t)ld;
            for (int j = p; j < i; ++j) {
                const double* Lj = L + (size_t)j * (size_t)ld;
                double s = Li[j];
                for (int k = p; k < j; ++k) s -= Li[k] * Lj[k];
                Li[j] = s * invDiag[j];
            }
            double diag = Li[i];
            for (int k = p; k < i; ++k) diag -= Li[k] * Li[k];
            if (!(diag > 0.0) || !isfinite(diag)) return 0;
            double d = sqrt(diag);
            Li[i] = d;
            invDiag[i] = 1.0 / d;
        }
        /* 2. Triangular panel solve L[pe..M-1, p..pe-1] (4 rows at a time) */
        int i = pe;
        for (; i + 4 <= M; i += 4) {
            double* L0 = L + (size_t)(i + 0) * (size_t)ld;
            double* L1 = L + (size_t)(i + 1) * (size_t)ld;
            double* L2 = L + (size_t)(i + 2) * (size_t)ld;
            double* L3 = L + (size_t)(i + 3) * (size_t)ld;
            for (int j = p; j < pe; ++j) {
                const double* Lj = L + (size_t)j * (size_t)ld;
                double s0 = L0[j], s1 = L1[j], s2 = L2[j], s3 = L3[j];
                for (int k = p; k < j; ++k) {
                    double ljk = Lj[k];
                    s0 -= L0[k] * ljk;
                    s1 -= L1[k] * ljk;
                    s2 -= L2[k] * ljk;
                    s3 -= L3[k] * ljk;
                }
                double inv = invDiag[j];
                L0[j] = s0 * inv;
                L1[j] = s1 * inv;
                L2[j] = s2 * inv;
                L3[j] = s3 * inv;
            }
        }
        for (; i < M; ++i) {
            double* Li = L + (size_t)i * (size_t)ld;
            for (int j = p; j < pe; ++j) {
                const double* Lj = L + (size_t)j * (size_t)ld;
                double s = Li[j];
                for (int k = p; k < j; ++k) s -= Li[k] * Lj[k];
                Li[j] = s * invDiag[j];
            }
        }
        /* 3. Zero-spill 2x4 register-blocked SYRK trailing update (14 XMM regs, padded ld avoids 4KB L1d aliasing) */
        int ri = pe;
        for (; ri + 2 <= M; ri += 2) {
            double* A0 = L + (size_t)(ri + 0) * (size_t)ld;
            double* A1 = L + (size_t)(ri + 1) * (size_t)ld;
            int rj = pe;
            for (; rj + 4 <= ri; rj += 4) {
                const double* B0 = L + (size_t)(rj + 0) * (size_t)ld;
                const double* B1 = L + (size_t)(rj + 1) * (size_t)ld;
                const double* B2 = L + (size_t)(rj + 2) * (size_t)ld;
                const double* B3 = L + (size_t)(rj + 3) * (size_t)ld;
                double c00 = 0.0, c01 = 0.0, c02 = 0.0, c03 = 0.0;
                double c10 = 0.0, c11 = 0.0, c12 = 0.0, c13 = 0.0;
                for (int k = p; k < pe; ++k) {
                    double a0 = A0[k], a1 = A1[k];
                    double b0 = B0[k], b1 = B1[k], b2 = B2[k], b3 = B3[k];
                    c00 += a0 * b0; c01 += a0 * b1; c02 += a0 * b2; c03 += a0 * b3;
                    c10 += a1 * b0; c11 += a1 * b1; c12 += a1 * b2; c13 += a1 * b3;
                }
                A0[rj + 0] -= c00; A0[rj + 1] -= c01; A0[rj + 2] -= c02; A0[rj + 3] -= c03;
                A1[rj + 0] -= c10; A1[rj + 1] -= c11; A1[rj + 2] -= c12; A1[rj + 3] -= c13;
            }
            for (int r = 0; r < 2; ++r) {
                double* Ar = L + (size_t)(ri + r) * (size_t)ld;
                for (int j = rj; j <= ri + r; ++j) {
                    const double* Bj = L + (size_t)j * (size_t)ld;
                    double s = 0.0;
                    for (int k = p; k < pe; ++k) s += Ar[k] * Bj[k];
                    Ar[j] -= s;
                }
            }
        }
        for (; ri < M; ++ri) {
            double* Ar = L + (size_t)ri * (size_t)ld;
            for (int j = pe; j <= ri; ++j) {
                const double* Bj = L + (size_t)j * (size_t)ld;
                double s = 0.0;
                for (int k = p; k < pe; ++k) s += Ar[k] * Bj[k];
                Ar[j] -= s;
            }
        }
    }
    return 1;
}

static void sym_matvec_4row_c11(int M, int ld, const double* restrict S,
                                const double* restrict x, double* restrict y) {
    int i = 0;
    for (; i + 4 <= M; i += 4) {
        const double* S0 = S + (size_t)(i + 0) * (size_t)ld;
        const double* S1 = S + (size_t)(i + 1) * (size_t)ld;
        const double* S2 = S + (size_t)(i + 2) * (size_t)ld;
        const double* S3 = S + (size_t)(i + 3) * (size_t)ld;
        double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
        for (int j = 0; j < M; ++j) {
            double xj = x[j];
            s0 += S0[j] * xj;
            s1 += S1[j] * xj;
            s2 += S2[j] * xj;
            s3 += S3[j] * xj;
        }
        y[i + 0] = s0; y[i + 1] = s1; y[i + 2] = s2; y[i + 3] = s3;
    }
    for (; i < M; ++i) {
        const double* Si = S + (size_t)i * (size_t)ld;
        double s = 0.0;
        for (int j = 0; j < M; ++j) s += Si[j] * x[j];
        y[i] = s;
    }
}

static double tridiag_min_eig_sturm_c11(int steps, const double* alpha, const double* beta,
                                        double gLo, double rHi) {
    double lo = gLo - 1.0, hi = rHi;
    for (int k = 0; k < steps; ++k) if (alpha[k] < hi) hi = alpha[k];
    for (int it = 0; it < 54; ++it) {
        double mid = 0.5 * (lo + hi);
        int neg = 0;
        double d = alpha[0] - mid;
        if (d <= 0.0) ++neg;
        for (int k = 1; k < steps; ++k) {
            if (fabs(d) < 1e-300) d = (d < 0.0) ? -1e-300 : 1e-300;
            d = (alpha[k] - mid) - (beta[k - 1] * beta[k - 1]) / d;
            if (d <= 0.0) ++neg;
        }
        if (neg > 0) hi = mid;
        else lo = mid;
    }
    return lo;
}

/* Untrusted 4-row blocked Lanczos + Sturm-sequence estimator (reuses precomputed w0 = S*q0,
 * supports warm-start Ritz vector across chain patches for ~4x fewer matvecs). */
static double estimate_min_eig_lanczos_c11(int M, int ld, const double* restrict S,
                                           double gLo, double rHi,
                                           const double* q0, const double* w0,
                                           int isWarm, double* warmOut, int* hasWarmOut,
                                           int* outConverged) {
    if (outConverged) *outConverged = 0;
    int K = (M < 56) ? M : 56;
    double* Q = (double*)malloc((size_t)K * (size_t)M * sizeof(double));
    double* w = (double*)malloc((size_t)M * sizeof(double));
    double* alpha = (double*)calloc((size_t)K, sizeof(double));
    double* beta  = (double*)calloc((size_t)K, sizeof(double));
    if (!Q || !w || !alpha || !beta) {
        free(Q); free(w); free(alpha); free(beta);
        return gLo;
    }
    memcpy(Q, q0, (size_t)M * sizeof(double));
    int steps = 0;
    double prevEst = -1e300;
    double estFinal = gLo;
    int converged = 0;
    for (int k = 0; k < K; ++k) {
        const double* qk = Q + (size_t)k * (size_t)M;
        if (k == 0) {
            memcpy(w, w0, (size_t)M * sizeof(double));
        } else {
            sym_matvec_4row_c11(M, ld, S, qk, w);
        }
        double ak = 0.0;
        for (int r = 0; r < M; ++r) ak += qk[r] * w[r];
        alpha[k] = ak;
        /* CGS2 reorthogonalization against Q[0..k] */
        for (int pass = 0; pass < 2; ++pass) {
            for (int j = 0; j <= k; ++j) {
                const double* qj = Q + (size_t)j * (size_t)M;
                double dot = 0.0;
                for (int r = 0; r < M; ++r) dot += qj[r] * w[r];
                for (int r = 0; r < M; ++r) w[r] -= dot * qj[r];
            }
        }
        double n2 = 0.0;
        for (int r = 0; r < M; ++r) n2 += w[r] * w[r];
        double bk = sqrt(n2);
        steps = k + 1;
        if (bk < 1e-13 || !isfinite(bk) || k + 1 >= K) break;
        beta[k] = bk;
        int chkMin = isWarm ? 6 : 24;
        int chkMask = isWarm ? 3 : 7;
        if (steps >= chkMin && (steps & chkMask) == 0) {
            double est = tridiag_min_eig_sturm_c11(steps, alpha, beta, gLo, rHi);
            if (fabs(est - prevEst) < 1e-8) {
                estFinal = est;
                converged = 1;
                break;
            }
            prevEst = est;
        }
        double* qn = Q + (size_t)(k + 1) * (size_t)M;
        double invB = 1.0 / bk;
        for (int r = 0; r < M; ++r) qn[r] = w[r] * invB;
    }
    if (!converged) estFinal = tridiag_min_eig_sturm_c11(steps, alpha, beta, gLo, rHi);
    if (outConverged) *outConverged = converged;

    /* Extract untrusted Ritz eigenvector y of tridiagonal T via 3-step shifted inverse iteration
     * and map back warmOut = Q * y so the next chain patch converges in ~6 steps! */
    if (warmOut && hasWarmOut && steps >= 2 && isfinite(estFinal)) {
        double y[64], d[64], z[64];
        double shift = estFinal - 1e-7;
        for (int k = 0; k < steps; ++k) y[k] = 1.0 / (double)(k + 1);
        for (int it = 0; it < 3; ++it) {
            d[0] = alpha[0] - shift;
            if (fabs(d[0]) < 1e-14) d[0] = (d[0] < 0.0) ? -1e-14 : 1e-14;
            z[0] = y[0];
            for (int k = 1; k < steps; ++k) {
                double m = beta[k - 1] / d[k - 1];
                d[k] = (alpha[k] - shift) - m * beta[k - 1];
                if (fabs(d[k]) < 1e-14) d[k] = (d[k] < 0.0) ? -1e-14 : 1e-14;
                z[k] = y[k] - m * z[k - 1];
            }
            y[steps - 1] = z[steps - 1] / d[steps - 1];
            for (int k = steps - 2; k >= 0; --k)
                y[k] = (z[k] - beta[k] * y[k + 1]) / d[k];
            double yn2 = 0.0;
            for (int k = 0; k < steps; ++k) yn2 += y[k] * y[k];
            if (!(yn2 > 0.0) || !isfinite(yn2)) break;
            double invY = 1.0 / sqrt(yn2);
            for (int k = 0; k < steps; ++k) y[k] *= invY;
        }
        memset(warmOut, 0, (size_t)M * sizeof(double));
        for (int k = 0; k < steps; ++k) {
            const double* qk = Q + (size_t)k * (size_t)M;
            double yk = y[k];
            for (int r = 0; r < M; ++r) warmOut[r] += yk * qk[r];
        }
        double wn2 = 0.0;
        for (int r = 0; r < M; ++r) wn2 += warmOut[r] * warmOut[r];
        if (wn2 > 0.0 && isfinite(wn2)) {
            double invW = 1.0 / sqrt(wn2);
            for (int r = 0; r < M; ++r) warmOut[r] *= invW;
            *hasWarmOut = 1;
        }
    }
    free(Q); free(w); free(alpha); free(beta);
    return estFinal;
}

/* Zero-trust Cholesky certification (padded stride ld breaks 4 KiB L1d set aliasing):
 * Uses 1-matvec Rayleigh gate to immediately certify targetCap - 2e-6 in 1 Cholesky
 * (zero Lanczos!) whenever feasible, or reuses w0 = S*q0 directly into warm-started Lanczos,
 * then certifies lambda_min(S) via exact 2x4 blocked Higham residual ||(S - shift*I) - L*L^T||_inf. */
static int certify_min_eig_cholesky_c11(int M, int ld, const double* restrict S, double targetCap,
                                        double* warmVec, int* hasWarm,
                                        double* outMinEigLo, double* outErrUp) {
    if (M <= 0 || M > 16384 || ld < M) return 0;
    double gLo = 1e300, rHi = 1e300;
    for (int i = 0; i < M; ++i) {
        const double* Si = S + (size_t)i * (size_t)ld;
        double diag = Si[i];
        if (diag < rHi) rHi = diag;
        double off = 0.0;
        for (int j = 0; j < i; ++j) off += fabs(Si[j]);
        for (int j = i + 1; j < M; ++j) {
            if (Si[j] != S[(size_t)j * (size_t)ld + i]) return 0; /* exact symmetry */
            off += fabs(Si[j]);
        }
        double gi = diag - off;
        if (gi < gLo) gLo = gi;
    }
    double* L = (double*)malloc((size_t)M * (size_t)ld * sizeof(double));
    double* invDiag = (double*)malloc((size_t)M * sizeof(double));
    double* normL = (double*)malloc((size_t)M * sizeof(double));
    double* rowErr = (double*)calloc((size_t)M, sizeof(double));
    double* gammaSafe = (double*)malloc((size_t)(M + 1) * sizeof(double));
    double* q0 = (double*)malloc((size_t)M * sizeof(double));
    double* w0 = (double*)malloc((size_t)M * sizeof(double));
    if (!L || !invDiag || !normL || !rowErr || !gammaSafe || !q0 || !w0) {
        free(L); free(invDiag); free(normL); free(rowErr); free(gammaSafe); free(q0); free(w0);
        return 0;
    }

    int useWarm = (warmVec && hasWarm && *hasWarm);
    if (useWarm) {
        memcpy(q0, warmVec, (size_t)M * sizeof(double));
    } else {
        double q0n2 = 0.0;
        for (int i = 0; i < M; ++i) {
            double gap = S[(size_t)i * (size_t)ld + (size_t)i] - rHi;
            if (gap < 0.0) gap = 0.0;
            double v = 1.0 / (1.0 + 8.0 * gap) + 0.05 * ((i & 1) ? -1.0 : 1.0);
            q0[i] = v;
            q0n2 += v * v;
        }
        double invN = 1.0 / sqrt(q0n2);
        for (int i = 0; i < M; ++i) q0[i] *= invN;
    }
    sym_matvec_4row_c11(M, ld, S, q0, w0);
    double rq0 = 0.0;
    for (int i = 0; i < M; ++i) rq0 += q0[i] * w0[i];

    double chosenShift = 0.0;
    int gotChol = 0;
    double cap = (isfinite(targetCap) && targetCap < rHi) ? targetCap : rHi;
    if (isfinite(cap) && rq0 >= cap - 2e-6 && (M <= 256 || gLo >= cap - 0.02)) {
        chosenShift = cap - 2e-6;
        gotChol = try_cholesky_c11(M, ld, S, chosenShift, L, invDiag);
    }
    if (!gotChol) {
        int lancConv = 0;
        double lamEst = estimate_min_eig_lanczos_c11(M, ld, S, gLo, rHi, q0, w0, useWarm, warmVec, hasWarm, &lancConv);
        if (!lancConv && M >= 256 && lamEst - 1e-4 > gLo) {
            chosenShift = lamEst - 1e-4;
            gotChol = try_cholesky_c11(M, ld, S, chosenShift, L, invDiag);
        } else {
            chosenShift = lamEst - 2e-6;
            gotChol = try_cholesky_c11(M, ld, S, chosenShift, L, invDiag);
            if (!gotChol && lamEst - 1e-4 > gLo) {
                chosenShift = lamEst - 1e-4;
                gotChol = try_cholesky_c11(M, ld, S, chosenShift, L, invDiag);
            }
        }
        if (!gotChol) {
            double hi = (lamEst < rHi) ? lamEst : rHi;
            double lo = lamEst - 2e-3;
            if (!try_cholesky_c11(M, ld, S, lo, L, invDiag)) {
                lo = gLo - 1.0;
                if (!try_cholesky_c11(M, ld, S, lo, L, invDiag)) {
                    free(L); free(invDiag); free(normL); free(rowErr); free(gammaSafe); free(q0); free(w0);
                    return 0;
                }
            }
            /* Shifted inverse iteration using the ALREADY-computed Cholesky L of (S - lo*I) */
            double* iv = q0;
            double* iw = w0;
            {
                double n2 = 0.0;
                for (int r = 0; r < M; ++r) {
                    double gap = S[(size_t)r * (size_t)ld + (size_t)r] - rHi;
                    if (gap < 0.0) gap = 0.0;
                    double v = 1.0 / (1.0 + 4.0 * gap) + 0.1 * ((r & 1) ? -1.0 : 1.0);
                    iv[r] = v; n2 += v * v;
                }
                double invN = 1.0 / sqrt(n2);
                for (int r = 0; r < M; ++r) iv[r] *= invN;
                for (int it = 0; it < 6; ++it) {
                    for (int r = 0; r < M; ++r) {
                        const double* Lr = L + (size_t)r * (size_t)ld;
                        double s = iv[r];
                        for (int k = 0; k < r; ++k) s -= Lr[k] * iw[k];
                        iw[r] = s * invDiag[r];
                    }
                    for (int r = M - 1; r >= 0; --r) {
                        double s = iw[r] * invDiag[r];
                        iw[r] = s;
                        const double* Lr = L + (size_t)r * (size_t)ld;
                        for (int k = 0; k < r; ++k) iw[k] -= Lr[k] * s;
                    }
                    double zn2 = 0.0;
                    for (int r = 0; r < M; ++r) zn2 += iw[r] * iw[r];
                    if (!(zn2 > 0.0) || !isfinite(zn2)) break;
                    double iz = 1.0 / sqrt(zn2);
                    for (int r = 0; r < M; ++r) iv[r] = iw[r] * iz;
                }
                if (warmVec && hasWarm) {
                    memcpy(warmVec, iv, (size_t)M * sizeof(double));
                    *hasWarm = 1;
                }
                sym_matvec_4row_c11(M, ld, S, iv, iw);
                double rq = 0.0;
                for (int r = 0; r < M; ++r) rq += iv[r] * iw[r];
                if (isfinite(rq) && rq > lo && rq <= hi + 1e-4) {
                    chosenShift = rq - 2e-5;
                    gotChol = try_cholesky_c11(M, ld, S, chosenShift, L, invDiag);
                    if (!gotChol && rq - 2e-4 > lo) {
                        chosenShift = rq - 2e-4;
                        gotChol = try_cholesky_c11(M, ld, S, chosenShift, L, invDiag);
                    }
                }
            }
            if (!gotChol) {
                for (int it = 0; it < 28 && (hi - lo) > 1e-5; ++it) {
                    double mid = 0.5 * (lo + hi);
                    if (try_cholesky_c11(M, ld, S, mid, L, invDiag)) lo = mid;
                    else hi = mid;
                }
                chosenShift = lo - 1e-6;
                if (!try_cholesky_c11(M, ld, S, chosenShift, L, invDiag)) {
                    chosenShift = lo - 1e-4;
                    if (!try_cholesky_c11(M, ld, S, chosenShift, L, invDiag)) {
                        free(L); free(invDiag); free(normL); free(rowErr); free(gammaSafe); free(q0); free(w0);
                        return 0;
                    }
                }
            }
        }
    }
    free(q0); free(w0);

    for (int n = 0; n <= M; ++n) {
        gammaSafe[n] = up_div(up_mul((double)(n + 1), 0x1p-53),
                              dn_sub(1.0, up_mul((double)(2 * n + 2), 0x1p-53)));
    }
    for (int i = 0; i < M; ++i) {
        const double* Li = L + (size_t)i * (size_t)ld;
        double n2 = 0.0;
        for (int k = 0; k <= i; ++k) n2 += Li[k] * Li[k];
        double n2Up = up_add(up_mul(n2, up_add(1.0, gammaSafe[i + 1])), up_mul((double)(2 * (i + 1)), DBL_MIN));
        normL[i] = up_sqrt(n2Up);
    }

    /* Zero-spill 2x4 register-blocked symmetric lower-triangle residual check (padded stride ld!) */
    int i = 0;
    for (; i + 2 <= M; i += 2) {
        const double* Li0 = L + (size_t)(i + 0) * (size_t)ld;
        const double* Li1 = L + (size_t)(i + 1) * (size_t)ld;
        const double* Si0 = S + (size_t)(i + 0) * (size_t)ld;
        const double* Si1 = S + (size_t)(i + 1) * (size_t)ld;
        double ni0 = normL[i + 0], ni1 = normL[i + 1];
        double re0 = rowErr[i + 0], re1 = rowErr[i + 1];

        int j = 0;
        for (; j + 4 <= i; j += 4) {
            const double* Lj0 = L + (size_t)(j + 0) * (size_t)ld;
            const double* Lj1 = L + (size_t)(j + 1) * (size_t)ld;
            const double* Lj2 = L + (size_t)(j + 2) * (size_t)ld;
            const double* Lj3 = L + (size_t)(j + 3) * (size_t)ld;
            double s00 = 0.0, s01 = 0.0, s02 = 0.0, s03 = 0.0;
            double s10 = 0.0, s11 = 0.0, s12 = 0.0, s13 = 0.0;
            for (int k = 0; k <= j; ++k) {
                double a0 = Li0[k], a1 = Li1[k];
                double b0 = Lj0[k], b1 = Lj1[k], b2 = Lj2[k], b3 = Lj3[k];
                s00 += a0 * b0; s01 += a0 * b1; s02 += a0 * b2; s03 += a0 * b3;
                s10 += a1 * b0; s11 += a1 * b1; s12 += a1 * b2; s13 += a1 * b3;
            }
            {
                double b11 = Lj1[j + 1], b21 = Lj2[j + 1], b22 = Lj2[j + 2];
                double b31 = Lj3[j + 1], b32 = Lj3[j + 2], b33 = Lj3[j + 3];
                s01 += Li0[j + 1] * b11;
                s02 += Li0[j + 1] * b21 + Li0[j + 2] * b22;
                s03 += Li0[j + 1] * b31 + Li0[j + 2] * b32 + Li0[j + 3] * b33;
                s11 += Li1[j + 1] * b11;
                s12 += Li1[j + 1] * b21 + Li1[j + 2] * b22;
                s13 += Li1[j + 1] * b31 + Li1[j + 2] * b32 + Li1[j + 3] * b33;
            }
            double ss[2][4] = {{s00, s01, s02, s03}, {s10, s11, s12, s13}};
            for (int c = 0; c < 4; ++c) {
                int jc = j + c;
                double baseTiny = up_mul((double)(2 * (jc + 1)), DBL_MIN);
                double gnj = up_mul(gammaSafe[jc + 1], normL[jc]);
                double e0 = fp_up_fast(fp_up_fast(fabs(Si0[jc] - ss[0][c])) + up_add(up_mul(gnj, ni0), baseTiny));
                double e1 = fp_up_fast(fp_up_fast(fabs(Si1[jc] - ss[1][c])) + up_add(up_mul(gnj, ni1), baseTiny));
                re0 += e0; re1 += e1;
                rowErr[jc] += e0 + e1;
            }
        }
        rowErr[i + 0] = re0; rowErr[i + 1] = re1;
        for (int r = 0; r < 2; ++r) {
            int ir = i + r;
            const double* Lir = L + (size_t)ir * (size_t)ld;
            const double* Sir = S + (size_t)ir * (size_t)ld;
            double nir = normL[ir];
            for (int jc = j; jc <= ir; ++jc) {
                const double* Ljc = L + (size_t)jc * (size_t)ld;
                double s = 0.0;
                for (int k = 0; k <= jc; ++k) s += Lir[k] * Ljc[k];
                double dotErr = up_add(up_mul(gammaSafe[jc + 1], up_mul(nir, normL[jc])),
                                       up_mul((double)(2 * (jc + 1)), DBL_MIN));
                Iv dot = { dn_sub(s, dotErr), up_add(s, dotErr) };
                Iv target = (ir == jc) ? iv_sub(iv_exact(Sir[ir]), iv_exact(chosenShift)) : iv_exact(Sir[jc]);
                double e = iv_mag(iv_sub(target, dot));
                rowErr[ir] += e;
                if (jc < ir) rowErr[jc] += e;
            }
        }
    }
    for (; i < M; ++i) {
        const double* Li = L + (size_t)i * (size_t)ld;
        const double* Si = S + (size_t)i * (size_t)ld;
        double ni = normL[i];
        for (int j = 0; j <= i; ++j) {
            const double* Lj = L + (size_t)j * (size_t)ld;
            double s = 0.0;
            for (int k = 0; k <= j; ++k) s += Li[k] * Lj[k];
            double dotErr = up_add(up_mul(gammaSafe[j + 1], up_mul(ni, normL[j])),
                                   up_mul((double)(2 * (j + 1)), DBL_MIN));
            Iv dot = { dn_sub(s, dotErr), up_add(s, dotErr) };
            Iv target = (i == j) ? iv_sub(iv_exact(Si[i]), iv_exact(chosenShift)) : iv_exact(Si[j]);
            double e = iv_mag(iv_sub(target, dot));
            rowErr[i] += e;
            if (j < i) rowErr[j] += e;
        }
    }
    /* Charge rigorous Higham sum rounding factor (1 + gammaSafe[M]) once per row! */
    double sumFactor = up_add(1.0, gammaSafe[M]);
    double maxRowErr = 0.0;
    for (int r = 0; r < M; ++r) {
        double re = up_mul(rowErr[r], sumFactor);
        if (re > maxRowErr) maxRowErr = re;
    }
    free(L); free(invDiag); free(normL); free(rowErr); free(gammaSafe);
    *outErrUp = maxRowErr;
    *outMinEigLo = dn_sub(chosenShift, maxRowErr);
    return isfinite(*outMinEigLo) && isfinite(maxRowErr);
}

/* Strictly increasing & strictly convex series Phi_small(r) = sum_{n>=0} r^(2n)/(2n+3).
 * Runtime-certified 1D convex secant/tangent table over the ENTIRE range r in [0, 0.96875]
 * on 993 exact dyadic knots r_k = k * 2^-10 (built once per process, <0.05 ms, 24 KB in L1d):
 *   - Knots k = 0..511 (r < 0.5): certified 16-term Horner + geometric tail for Phi(r_k), Phi'(r_k).
 *   - Knots k = 512..992 (r >= 0.5): exact iv_log_pos_c11 formula for Phi(r_k), Phi'(r_k).
 *   - Lookup: 1 table index + 1 mul + 1 add (~3 ns), ZERO log()/div()/Horner inside O(M^2)! */
static int g_phi_tab_ready = 0;
static double g_phi_fLo[993], g_phi_fHi[993], g_phi_dfLo[993];

static Iv iv_phi_exact_log_c11(double r) {
    Iv rIv = iv_exact(r);
    Iv ratio = iv_div(iv_sub(iv_exact(1.0), rIv), iv_add(iv_exact(1.0), rIv));
    Iv num = iv_neg(iv_add(rIv, iv_mul(iv_exact(0.5), iv_log_pos_c11(ratio))));
    return iv_div(num, iv_mul_pos(rIv, iv_mul_pos(rIv, rIv)));
}

static void init_phi_small_table_c11(void) {
    if (g_phi_tab_ready) return;
    for (int k = 0; k <= 992; ++k) {
        double rk = (double)k * 0x1p-10; /* exact binary64 dyadic in [0, 0.96875] */
        if (k < 512) {
            /* Certified 16-term series at exact dyadic rk < 0.5 (t = rk^2 < 0.25, tail < 1e-11) */
            double tLo = dn_mul(rk, rk), tHi = up_mul(rk, rk);
            double pLo = 0.0, pHi = 0.0;
            double pwLo = 1.0, pwHi = 1.0;
            for (int n = 0; n < 16; ++n) {
                double d = (double)(2 * n + 3);
                pLo = dn_add(pLo, dn_div(pwLo, d));
                pHi = up_add(pHi, up_div(pwHi, d));
                pwLo = dn_mul(pwLo, tLo);
                pwHi = up_mul(pwHi, tHi);
            }
            double dpLo = 0.0, dpw = rk;
            for (int n = 1; n < 16; ++n) {
                dpLo = dn_add(dpLo, dn_div(dn_mul((double)(2 * n), dpw), (double)(2 * n + 3)));
                dpw = dn_mul(dpw, tLo);
            }
            double tail = up_div(pwHi, dn_mul(35.0, dn_sub(1.0, tHi)));
            g_phi_fLo[k] = pLo;
            g_phi_fHi[k] = up_add(pHi, tail);
            g_phi_dfLo[k] = dpLo;
        } else {
            Iv fk = iv_phi_exact_log_c11(rk);
            g_phi_fLo[k] = fk.lo;
            g_phi_fHi[k] = fk.hi;
            Iv rkIv = iv_exact(rk);
            Iv inv1mr2 = iv_div_pos(iv_exact(1.0), iv_sub(iv_exact(1.0), iv_mul_pos(rkIv, rkIv)));
            Iv dfk = iv_div_pos(iv_sub(inv1mr2, iv_mul_pos(iv_exact(3.0), fk)), rkIv);
            g_phi_dfLo[k] = (dfk.lo > 0.0) ? dfk.lo : 0.0;
        }
    }
    g_phi_tab_ready = 1;
}

static inline Iv iv_phi_small_c11(double rLo, double rHi) {
    if (!g_phi_tab_ready) init_phi_small_table_c11();
    double resLo, resHi;
    if (rLo < 0.96875) {
        int idx = (rLo > 0.0) ? (int)(rLo * 1024.0) : 0;
        if (idx > 991) idx = 991;
        double rk = (double)idx * 0x1p-10;
        double dr = dn_sub(rLo, rk);
        if (dr < 0.0) dr = 0.0;
        resLo = dn_add(g_phi_fLo[idx], dn_mul(g_phi_dfLo[idx], dr));
    } else {
        resLo = iv_phi_exact_log_c11(rLo).lo;
    }
    if (rHi < 0.96875) {
        int idx = (rHi > 0.0) ? (int)(rHi * 1024.0) : 0;
        if (idx > 991) idx = 991;
        double rk = (double)idx * 0x1p-10;
        double tHi = up_mul(up_sub(rHi, rk), 1024.0);
        if (tHi > 1.0) tHi = 1.0;
        if (tHi < 0.0) tHi = 0.0;
        double df = up_sub(g_phi_fHi[idx + 1], g_phi_fHi[idx]);
        resHi = (df > 0.0) ? up_add(g_phi_fHi[idx], up_mul(tHi, df)) : g_phi_fHi[idx + 1];
    } else {
        resHi = iv_phi_exact_log_c11(rHi).hi;
    }
    Iv res = {resLo, resHi};
    return res;
}

typedef struct {
    int G;
    double* logSinLo; /* index 1..2*G-1: lower bound on log(sin(0.5*(k*hLo - eps))) */
    double* logSinHi; /* index 1..2*G-1: upper bound on log(sin(0.5*(k*hHi + eps))) */
} LogSinGridC11;

static int build_log_sin_grid_c11(int G, double hLo, double hHi, double piHi, LogSinGridC11* out) {
    memset(out, 0, sizeof(*out));
    out->G = G;
    int sz = 2 * G + 1;
    out->logSinLo = (double*)calloc((size_t)sz, sizeof(double));
    out->logSinHi = (double*)calloc((size_t)sz, sizeof(double));
    if (!out->logSinLo || !out->logSinHi) { free(out->logSinLo); free(out->logSinHi); return 0; }
    double eps = up_mul((double)(G + 4), up_sub(hHi, hLo));
    for (int k = 1; k < 2 * G; ++k) {
        double aLo = dn_mul(0.5, dn_sub(dn_mul((double)k, hLo), eps));
        double aHi = up_mul(0.5, up_add(up_mul((double)k, hHi), eps));
        if (aLo < 0.0) aLo = 0.0;
        if (aHi > piHi) aHi = piHi;
        Iv sIv = iv_sin_0pi_c11(aLo, aHi);
        if (sIv.lo > 0.0) {
            Iv lIv = iv_log_pos_c11(sIv);
            out->logSinLo[k] = lIv.lo;
            out->logSinHi[k] = lIv.hi;
        } else {
            out->logSinLo[k] = -INFINITY;
            out->logSinHi[k] = 0.0;
        }
    }
    return 1;
}

static void free_log_sin_grid_c11(LogSinGridC11* g) {
    free(g->logSinLo); free(g->logSinHi);
    g->logSinLo = NULL; g->logSinHi = NULL;
}

/* Pure-geometry kernel evaluator (depends ONLY on grid M, ZERO dependence on certificate data).
 * Returns pure geometric factor G(idxA, idxB) and sets *outIsSmall:
 *   *outIsSmall == 1 => K_adv = G * (-(invPi * a * f1(idxA)) * s(idxA))  [G >= 0]
 *   *outIsSmall == 0 => K_adv = G * (invPi * a * f1(idxA)) */
static inline Iv eval_adv_geom_gt_c11(int idxA, int idxB, const LogSinGridC11* lg,
                                      const Iv* c2OverS, const Iv* c3Over2S2, const Iv* s2OverC,
                                      double a0, double a1, double b0, double b1, Iv sB) {
    Iv a1T = iv_mul_pos(c2OverS[idxA], sB);
    int d = idxA - idxB;
    int s1 = idxA + idxB, s2 = idxA + idxB + 2;
    Iv logT;
    if (d >= 2 && d + 1 <= lg->G && s1 >= 1 && s2 < 2 * lg->G &&
        isfinite(lg->logSinLo[d - 1]) && isfinite(lg->logSinLo[s1]) && isfinite(lg->logSinLo[s2])) {
        Iv logDiff = { lg->logSinLo[d - 1], lg->logSinHi[d + 1] };
        double lsLo = (lg->logSinLo[s1] < lg->logSinLo[s2]) ? lg->logSinLo[s1] : lg->logSinLo[s2];
        double lsHi;
        if (s1 <= lg->G && s2 >= lg->G) lsHi = 0.0;
        else lsHi = (lg->logSinHi[s1] > lg->logSinHi[s2]) ? lg->logSinHi[s1] : lg->logSinHi[s2];
        Iv logSum = { lsLo, lsHi };
        logT = iv_sub(logDiff, logSum);
    } else {
        Iv sinDiff = iv_sin_0pi_c11(0.5 * (a0 - b1), 0.5 * (a1 - b0));
        Iv sinSum  = iv_sin_0pi_c11(0.5 * (a0 + b0), 0.5 * (a1 + b1));
        logT = iv_log_pos_c11(iv_div(sinDiff, sinSum));
    }
    Iv coef2 = iv_mul_pos(c3Over2S2[idxA], s2OverC[idxB]);
    Iv a2T = (logT.hi <= 0.0) ? iv_mul_pos_neg(coef2, logT) : iv_mul_pos_any(coef2, logT);
    return iv_add(a1T, a2T);
}

static inline Iv eval_adv_geom_lt_c11(int idxA, int idxB, const LogSinGridC11* lg,
                                      const Iv* c2OverS, const Iv* c3Over2S2, const Iv* s2OverC,
                                      double a0, double a1, double b0, double b1, Iv sB,
                                      double tanALo, double tanAHi, double cotBLo, double cotBHi,
                                      uint8_t* outIsSmall) {
    double rLo = dn_mul(tanALo, cotBLo);
    double rHi = up_mul(tanAHi, cotBHi);
    if (rHi < 0.96) {
        Iv phiS = iv_phi_small_c11(rLo, rHi);
        *outIsSmall = 1u;
        return iv_mul_pos(c2OverS[idxB], phiS);
    }
    *outIsSmall = 0u;
    Iv a1T = iv_mul_pos(c2OverS[idxA], sB);
    int d = idxB - idxA;
    int s1 = idxA + idxB, s2 = idxA + idxB + 2;
    Iv logT;
    if (d >= 2 && d + 1 <= lg->G && s1 >= 1 && s2 < 2 * lg->G &&
        isfinite(lg->logSinLo[d - 1]) && isfinite(lg->logSinLo[s1]) && isfinite(lg->logSinLo[s2])) {
        Iv logDiff = { lg->logSinLo[d - 1], lg->logSinHi[d + 1] };
        double lsLo = (lg->logSinLo[s1] < lg->logSinLo[s2]) ? lg->logSinLo[s1] : lg->logSinLo[s2];
        double lsHi;
        if (s1 <= lg->G && s2 >= lg->G) lsHi = 0.0;
        else lsHi = (lg->logSinHi[s1] > lg->logSinHi[s2]) ? lg->logSinHi[s1] : lg->logSinHi[s2];
        Iv logSum = { lsLo, lsHi };
        logT = iv_sub(logDiff, logSum);
    } else {
        Iv sinDiff = iv_sin_0pi_c11(0.5 * (b0 - a1), 0.5 * (b1 - a0));
        Iv sinSum  = iv_sin_0pi_c11(0.5 * (a0 + b0), 0.5 * (a1 + b1));
        logT = iv_log_pos_c11(iv_div(sinDiff, sinSum));
    }
    Iv coef2 = iv_mul_pos(c3Over2S2[idxA], s2OverC[idxB]);
    Iv a2T = (logT.hi <= 0.0) ? iv_mul_pos_neg(coef2, logT) : iv_mul_pos_any(coef2, logT);
    return iv_add(a1T, a2T);
}

/* Process-lifetime pure-geometry memoization cache keyed solely by (M, N, rQDeg).
 * Every entry is computed from scratch via exact outward-rounded ISO C11 interval math
 * with ZERO dependence on certificate payloads (a, aBar, cL, f1, q). Eliminates 95%+ of
 * redundant trig/log/Phi_small/geometry recomputation across --chain (492 patches), --ivt,
 * and --tamper-test while preserving bit-for-bit identical certified enclosures! */
typedef struct {
    int M;
    int nSub;
    double hCellLo, hCellHi, hAreaHi;
    double subHLo, subHHi, subAreaHi;
    double* subLoArr;
    double* subHiArr;
    double* subDTh;
    Iv* sSubArr;
    Iv* cSubArr;
    Iv* sinTSub;
    Iv* cosTSub;
    Iv* opcSub;
    Iv* twoCMinus1Sub;
    Iv* threeCMinus1Sub;
    double* w3SqSub;
    double* cellLo;
    double* cellHi;
    Iv* sCellArr;
    Iv* cCellArr;
    Iv* wCellArr;
    Iv* invPiWCell;
    Iv* gAdvCell;
    uint8_t* gAdvCellSmall;
    Iv* gAdvSub;
    uint8_t* gAdvSubSmall;
    /* Optional (M, N) / (M, rQDeg) trig table cache for M <= 256 */
    int scanN;
    double* scanCk;
    double* scanSk;
    double* scanErr;
    uint8_t* scanOk;
    int rqDeg;
    double* rqCk;
    double* rqSk;
    double* rqErr;
    uint8_t* rqOk;
    /* Untrusted Ritz warm-start vectors for S0 and S1 across --chain patches */
    double* warmV0;
    double* warmV1;
    int hasWarmV0;
    int hasWarmV1;
} CblwGeomCache;

static CblwGeomCache g_cblw_geom = {0};
static int g_cblw_multi_mode = 0;

static void free_cblw_geom_cache_c11(void) {
    free(g_cblw_geom.subLoArr); free(g_cblw_geom.subHiArr); free(g_cblw_geom.subDTh);
    free(g_cblw_geom.sSubArr); free(g_cblw_geom.cSubArr);
    free(g_cblw_geom.sinTSub); free(g_cblw_geom.cosTSub); free(g_cblw_geom.opcSub);
    free(g_cblw_geom.twoCMinus1Sub); free(g_cblw_geom.threeCMinus1Sub); free(g_cblw_geom.w3SqSub);
    free(g_cblw_geom.cellLo); free(g_cblw_geom.cellHi);
    free(g_cblw_geom.sCellArr); free(g_cblw_geom.cCellArr);
    free(g_cblw_geom.wCellArr); free(g_cblw_geom.invPiWCell);
    free(g_cblw_geom.gAdvCell); free(g_cblw_geom.gAdvCellSmall);
    free(g_cblw_geom.gAdvSub); free(g_cblw_geom.gAdvSubSmall);
    free(g_cblw_geom.scanCk); free(g_cblw_geom.scanSk); free(g_cblw_geom.scanErr); free(g_cblw_geom.scanOk);
    free(g_cblw_geom.rqCk); free(g_cblw_geom.rqSk); free(g_cblw_geom.rqErr); free(g_cblw_geom.rqOk);
    free(g_cblw_geom.warmV0); free(g_cblw_geom.warmV1);
    memset(&g_cblw_geom, 0, sizeof(g_cblw_geom));
}

static int ensure_cblw_geom_cache_c11(int M, double piLo, double piHi, Iv invPiIv, double invSqrt2PiUp) {
    if (g_cblw_geom.M == M) return 1;
    free_cblw_geom_cache_c11();
    const int subPerBin = 4;
    int nSub = M * subPerBin;
    double hCellLo = dn_div(piLo, (double)M);
    double hCellHi = up_div(piHi, (double)M);
    double hAreaHi = up_mul(hCellHi, hCellHi);
    double subHLo  = dn_div(piLo, (double)nSub);
    double subHHi  = up_div(piHi, (double)nSub);
    double subAreaHi = up_mul(subHHi, subHHi);

    CblwGeomCache c;
    memset(&c, 0, sizeof(c));
    c.M = M; c.nSub = nSub;
    c.hCellLo = hCellLo; c.hCellHi = hCellHi; c.hAreaHi = hAreaHi;
    c.subHLo = subHLo; c.subHHi = subHHi; c.subAreaHi = subAreaHi;
    c.scanN = -1; c.rqDeg = -1;

    c.subLoArr        = (double*)malloc((size_t)nSub * sizeof(double));
    c.subHiArr        = (double*)malloc((size_t)nSub * sizeof(double));
    c.subDTh          = (double*)malloc((size_t)nSub * sizeof(double));
    c.sSubArr         = (Iv*)malloc((size_t)nSub * sizeof(Iv));
    c.cSubArr         = (Iv*)malloc((size_t)nSub * sizeof(Iv));
    c.sinTSub         = (Iv*)malloc((size_t)nSub * sizeof(Iv));
    c.cosTSub         = (Iv*)malloc((size_t)nSub * sizeof(Iv));
    c.opcSub          = (Iv*)malloc((size_t)nSub * sizeof(Iv));
    c.twoCMinus1Sub   = (Iv*)malloc((size_t)nSub * sizeof(Iv));
    c.threeCMinus1Sub = (Iv*)malloc((size_t)nSub * sizeof(Iv));
    c.w3SqSub         = (double*)malloc((size_t)nSub * sizeof(double));
    c.cellLo          = (double*)malloc((size_t)M * sizeof(double));
    c.cellHi          = (double*)malloc((size_t)M * sizeof(double));
    c.sCellArr        = (Iv*)malloc((size_t)M * sizeof(Iv));
    c.cCellArr        = (Iv*)malloc((size_t)M * sizeof(Iv));
    c.wCellArr        = (Iv*)malloc((size_t)M * sizeof(Iv));
    c.invPiWCell      = (Iv*)malloc((size_t)M * sizeof(Iv));
    c.gAdvCell        = (Iv*)calloc((size_t)M * (size_t)M, sizeof(Iv));
    c.gAdvCellSmall   = (uint8_t*)calloc((size_t)M * (size_t)M, sizeof(uint8_t));
    c.gAdvSub         = (Iv*)calloc((size_t)M * 18u * 16u, sizeof(Iv));
    c.gAdvSubSmall    = (uint8_t*)calloc((size_t)M * 18u * 16u, sizeof(uint8_t));
    c.warmV0          = (double*)malloc((size_t)M * sizeof(double));
    c.warmV1          = (double*)malloc((size_t)M * sizeof(double));

    double* tanSubLo  = (double*)malloc((size_t)nSub * sizeof(double));
    double* tanSubHi  = (double*)malloc((size_t)nSub * sizeof(double));
    double* cotSubLo  = (double*)malloc((size_t)nSub * sizeof(double));
    double* cotSubHi  = (double*)malloc((size_t)nSub * sizeof(double));
    double* tanCellLo = (double*)malloc((size_t)M * sizeof(double));
    double* tanCellHi = (double*)malloc((size_t)M * sizeof(double));
    double* cotCellLo = (double*)malloc((size_t)M * sizeof(double));
    double* cotCellHi = (double*)malloc((size_t)M * sizeof(double));
    Iv* c2Cell = (Iv*)malloc((size_t)M * sizeof(Iv));
    Iv* c3Cell = (Iv*)malloc((size_t)M * sizeof(Iv));
    Iv* s2Cell = (Iv*)malloc((size_t)M * sizeof(Iv));
    Iv* c2Sub  = (Iv*)malloc((size_t)nSub * sizeof(Iv));
    Iv* c3Sub  = (Iv*)malloc((size_t)nSub * sizeof(Iv));
    Iv* s2Sub  = (Iv*)malloc((size_t)nSub * sizeof(Iv));
    LogSinGridC11 lgCell = {0}, lgSub = {0};

    int allocOk = c.subLoArr && c.subHiArr && c.subDTh && c.sSubArr && c.cSubArr &&
                  c.sinTSub && c.cosTSub && c.opcSub && c.twoCMinus1Sub && c.threeCMinus1Sub && c.w3SqSub &&
                  c.cellLo && c.cellHi && c.sCellArr && c.cCellArr && c.wCellArr && c.invPiWCell &&
                  c.gAdvCell && c.gAdvCellSmall && c.gAdvSub && c.gAdvSubSmall && c.warmV0 && c.warmV1 &&
                  tanSubLo && tanSubHi && cotSubLo && cotSubHi && tanCellLo && tanCellHi && cotCellLo && cotCellHi &&
                  c2Cell && c3Cell && s2Cell && c2Sub && c3Sub && s2Sub &&
                  build_log_sin_grid_c11(M, hCellLo, hCellHi, piHi, &lgCell) &&
                  build_log_sin_grid_c11(nSub, subHLo, subHHi, piHi, &lgSub);
    if (!allocOk) {
        free_log_sin_grid_c11(&lgCell); free_log_sin_grid_c11(&lgSub);
        free(tanSubLo); free(tanSubHi); free(cotSubLo); free(cotSubHi);
        free(tanCellLo); free(tanCellHi); free(cotCellLo); free(cotCellHi);
        free(c2Cell); free(c3Cell); free(s2Cell); free(c2Sub); free(c3Sub); free(s2Sub);
        g_cblw_geom = c;
        free_cblw_geom_cache_c11();
        return 0;
    }

    for (int gIdx = 0; gIdx < nSub; ++gIdx) {
        double thLo = (gIdx == 0) ? 0.0 : dn_mul((double)gIdx, subHLo);
        double thHi = (gIdx + 1 == nSub) ? piHi : up_mul((double)(gIdx + 1), subHHi);
        c.subLoArr[gIdx] = thLo;
        c.subHiArr[gIdx] = thHi;
        c.subDTh[gIdx]   = up_sub(thHi, thLo);
        Iv sinT = iv_sin_0pi_c11(thLo, thHi);
        Iv cosT = iv_cos_0pi_c11(thLo, thHi);
        c.sinTSub[gIdx] = sinT;
        c.cosTSub[gIdx] = cosT;
        c.opcSub[gIdx]  = iv_add(iv_exact(1.0), cosT);
        c.twoCMinus1Sub[gIdx]   = iv_sub(iv_mul(iv_exact(2.0), cosT), iv_exact(1.0));
        c.threeCMinus1Sub[gIdx] = iv_sub(iv_mul(iv_exact(3.0), cosT), iv_exact(1.0));
        Iv sHalf = iv_sin_0pi_c11(0.5 * thLo, 0.5 * thHi);
        Iv cHalf = iv_cos_0pi_c11(0.5 * thLo, 0.5 * thHi);
        c.sSubArr[gIdx] = sHalf;
        c.cSubArr[gIdx] = cHalf;
        tanSubLo[gIdx] = iv_tan_half_c11(thLo, thLo).lo;
        tanSubHi[gIdx] = iv_tan_half_c11(thHi, thHi).hi;
        cotSubLo[gIdx] = (gIdx + 1 == nSub) ? 0.0 : dn_div(cHalf.lo, sHalf.hi);
        cotSubHi[gIdx] = (sHalf.lo > 0.0) ? up_div(cHalf.hi, sHalf.lo) : INFINITY;
        double w3Sq = 1e300;
        if (cHalf.lo > 1e-6) {
            double s3 = up_mul(sHalf.hi, up_mul(sHalf.hi, sHalf.hi));
            double b1 = up_div(s3, dn_mul(10.0, cHalf.lo));
            if (b1 < w3Sq) w3Sq = b1;
        }
        if (sHalf.lo > 1e-6) {
            double c3 = up_mul(cHalf.hi, up_mul(cHalf.hi, cHalf.hi));
            double tA = up_div(up_sqrt(c3), dn_sqrt(dn_mul(2.0, sHalf.lo)));
            double tB = up_mul(cHalf.hi, invSqrt2PiUp);
            double sum2 = up_add(tA, tB);
            double b2 = up_mul(sum2, sum2);
            if (b2 < w3Sq) w3Sq = b2;
        }
        c.w3SqSub[gIdx] = w3Sq;
        Iv c2 = iv_mul_pos(cHalf, cHalf);
        Iv s2 = iv_mul_pos(sHalf, sHalf);
        c2Sub[gIdx] = (sHalf.lo > 0.0) ? iv_div_pos(c2, sHalf) : (Iv){-INFINITY, INFINITY};
        c3Sub[gIdx] = (sHalf.lo > 0.0) ? iv_div_pos(iv_mul_pos(c2, cHalf), iv_mul_pos(iv_exact(2.0), s2))
                                       : (Iv){-INFINITY, INFINITY};
        s2Sub[gIdx] = (cHalf.lo > 0.0) ? iv_div_pos(s2, cHalf) : (Iv){-INFINITY, INFINITY};
    }

    for (int i = 0; i < M; ++i) {
        double lo = (i == 0) ? 0.0 : dn_mul((double)i, hCellLo);
        double hi = (i + 1 == M) ? piHi : up_mul((double)(i + 1), hCellHi);
        c.cellLo[i] = lo; c.cellHi[i] = hi;
        Iv sT = iv_sin_0pi_c11(0.5 * lo, 0.5 * hi);
        Iv cT = iv_cos_0pi_c11(0.5 * lo, 0.5 * hi);
        c.sCellArr[i] = sT;
        c.cCellArr[i] = cT;
        Iv wT = iv_mul(sT, iv_mul(cT, cT));
        c.wCellArr[i] = wT;
        c.invPiWCell[i] = iv_mul_pos(invPiIv, wT);
        tanCellLo[i] = iv_tan_half_c11(lo, lo).lo;
        tanCellHi[i] = iv_tan_half_c11(hi, hi).hi;
        cotCellLo[i] = (i + 1 == M) ? 0.0 : dn_div(cT.lo, sT.hi);
        cotCellHi[i] = (sT.lo > 0.0) ? up_div(cT.hi, sT.lo) : INFINITY;
        Iv c2 = iv_mul_pos(cT, cT);
        Iv s2 = iv_mul_pos(sT, sT);
        c2Cell[i] = (sT.lo > 0.0) ? iv_div_pos(c2, sT) : (Iv){-INFINITY, INFINITY};
        c3Cell[i] = (sT.lo > 0.0) ? iv_div_pos(iv_mul_pos(c2, cT), iv_mul_pos(iv_exact(2.0), s2))
                                  : (Iv){-INFINITY, INFINITY};
        s2Cell[i] = (cT.lo > 0.0) ? iv_div_pos(s2, cT) : (Iv){-INFINITY, INFINITY};
    }

    /* Precompute exact pure-geometry advection kernels separated into branch-free j < i and j > i */
    for (int i = 0; i < M; ++i) {
        double thLo = c.cellLo[i], thHi = c.cellHi[i];
        double tanILo = tanCellLo[i], tanIHi = tanCellHi[i];
        size_t rowM = (size_t)i * (size_t)M;

        /* Far lower: j < i - 10 (always aLessThanB == 0, never uses Phi_small!) */
        int jFarLoEnd = i - 10;
        for (int j = 0; j < jFarLoEnd; ++j) {
            c.gAdvCell[rowM + (size_t)j] = eval_adv_geom_gt_c11(
                i, j, &lgCell, c2Cell, c3Cell, s2Cell,
                thLo, thHi, c.cellLo[j], c.cellHi[j], c.sCellArr[j]);
        }
        /* Near lower: j in [max(0, i-10), i-2], off = j - (i - 10) in [0..8] */
        int jNearLoStart = (i - 10 > 0) ? (i - 10) : 0;
        for (int j = jNearLoStart; j <= i - 2; ++j) {
            int off = j - (i - 10);
            Iv* dstG = c.gAdvSub + ((size_t)i * 18u + (size_t)off) * 16u;
            for (int u = 0; u < 4; ++u) {
                int gi = i * 4 + u;
                for (int v = 0; v < 4; ++v) {
                    int gj = j * 4 + v;
                    dstG[u * 4 + v] = eval_adv_geom_gt_c11(
                        gi, gj, &lgSub, c2Sub, c3Sub, s2Sub,
                        c.subLoArr[gi], c.subHiArr[gi], c.subLoArr[gj], c.subHiArr[gj], c.sSubArr[gj]);
                }
            }
        }
        /* Near upper: j in [i+2, min(M-1, i+10)], off = 9 + j - (i + 2) in [9..17] */
        int jNearHiEnd = (i + 10 < M - 1) ? (i + 10) : (M - 1);
        for (int j = i + 2; j <= jNearHiEnd; ++j) {
            int off = 9 + j - (i + 2);
            size_t base = ((size_t)i * 18u + (size_t)off) * 16u;
            Iv* dstG = c.gAdvSub + base;
            uint8_t* dstS = c.gAdvSubSmall + base;
            for (int u = 0; u < 4; ++u) {
                int gi = i * 4 + u;
                for (int v = 0; v < 4; ++v) {
                    int gj = j * 4 + v;
                    dstG[u * 4 + v] = eval_adv_geom_lt_c11(
                        gi, gj, &lgSub, c2Sub, c3Sub, s2Sub,
                        c.subLoArr[gi], c.subHiArr[gi], c.subLoArr[gj], c.subHiArr[gj], c.sSubArr[gj],
                        tanSubLo[gi], tanSubHi[gi], cotSubLo[gj], cotSubHi[gj], &dstS[u * 4 + v]);
                }
            }
        }
        /* Far upper: j > i + 10 (always aLessThanB == 1) */
        for (int j = i + 11; j < M; ++j) {
            c.gAdvCell[rowM + (size_t)j] = eval_adv_geom_lt_c11(
                i, j, &lgCell, c2Cell, c3Cell, s2Cell,
                thLo, thHi, c.cellLo[j], c.cellHi[j], c.sCellArr[j],
                tanILo, tanIHi, cotCellLo[j], cotCellHi[j], &c.gAdvCellSmall[rowM + (size_t)j]);
        }
    }

    free_log_sin_grid_c11(&lgCell); free_log_sin_grid_c11(&lgSub);
    free(tanSubLo); free(tanSubHi); free(cotSubLo); free(cotSubHi);
    free(tanCellLo); free(tanCellHi); free(cotCellLo); free(cotCellHi);
    free(c2Cell); free(c3Cell); free(s2Cell); free(c2Sub); free(c3Sub); free(s2Sub);
    g_cblw_geom = c;
    return 1;
}

static void ensure_cblw_trig_cache_c11(int M, int N, int rQDeg) {
    if (g_cblw_geom.M != M || M > 256 || N > 256) return;
    int nSub = g_cblw_geom.nSub;
    if (g_cblw_geom.scanN != N) {
        free(g_cblw_geom.scanCk); free(g_cblw_geom.scanSk);
        free(g_cblw_geom.scanErr); free(g_cblw_geom.scanOk);
        g_cblw_geom.scanCk = g_cblw_geom.scanSk = g_cblw_geom.scanErr = NULL;
        g_cblw_geom.scanOk = NULL;
        g_cblw_geom.scanN = -1;
        size_t stride = (size_t)(N + 1);
        double* ck = (double*)malloc((size_t)nSub * stride * sizeof(double));
        double* sk = (double*)malloc((size_t)nSub * stride * sizeof(double));
        double* er = (double*)malloc((size_t)nSub * sizeof(double));
        uint8_t* ok = (uint8_t*)malloc((size_t)nSub * sizeof(uint8_t));
        if (ck && sk && er && ok) {
            for (int g = 0; g < nSub; ++g) {
                double mid = 0.5 * (g_cblw_geom.subLoArr[g] + g_cblw_geom.subHiArr[g]);
                ok[g] = (uint8_t)fill_trig_table_c11(N, mid, ck + (size_t)g * stride,
                                                     sk + (size_t)g * stride, &er[g]);
            }
            g_cblw_geom.scanCk = ck; g_cblw_geom.scanSk = sk;
            g_cblw_geom.scanErr = er; g_cblw_geom.scanOk = ok;
            g_cblw_geom.scanN = N;
        } else {
            free(ck); free(sk); free(er); free(ok);
        }
    }
    if (g_cblw_geom.rqDeg != rQDeg) {
        free(g_cblw_geom.rqCk); free(g_cblw_geom.rqSk);
        free(g_cblw_geom.rqErr); free(g_cblw_geom.rqOk);
        g_cblw_geom.rqCk = g_cblw_geom.rqSk = g_cblw_geom.rqErr = NULL;
        g_cblw_geom.rqOk = NULL;
        g_cblw_geom.rqDeg = -1;
        size_t stride = (size_t)(rQDeg + 1);
        size_t total = (size_t)M * 8u;
        double* ck = (double*)malloc(total * stride * sizeof(double));
        double* sk = (double*)malloc(total * stride * sizeof(double));
        double* er = (double*)malloc(total * sizeof(double));
        uint8_t* ok = (uint8_t*)malloc(total * sizeof(uint8_t));
        if (ck && sk && er && ok) {
            for (int i = 0; i < M; ++i) {
                double lo = g_cblw_geom.cellLo[i], hi = g_cblw_geom.cellHi[i];
                for (int sg = 0; sg < 8; ++sg) {
                    double aS = lo + (hi - lo) * ((double)sg / 8.0);
                    double bS = (sg + 1 == 8) ? hi : (lo + (hi - lo) * ((double)(sg + 1) / 8.0));
                    size_t idx = (size_t)i * 8u + (size_t)sg;
                    ok[idx] = (uint8_t)fill_trig_table_c11(rQDeg, 0.5 * (aS + bS),
                                                           ck + idx * stride, sk + idx * stride, &er[idx]);
                }
            }
            g_cblw_geom.rqCk = ck; g_cblw_geom.rqSk = sk;
            g_cblw_geom.rqErr = er; g_cblw_geom.rqOk = ok;
            g_cblw_geom.rqDeg = rQDeg;
        } else {
            free(ck); free(sk); free(er); free(ok);
        }
    }
}

/* Pure ISO C11 106-bit Centered Double-Double Intervals (Knuth TwoSum + Dekker TwoProd) */
typedef struct { double hi; double lo; double rad; } DdIvC11;

static inline void c11_two_sum(double a, double b, double* s, double* e) {
    double x = a + b;
    double v = x - a;
    double r = (a - (x - v)) + (b - v);
    *s = x; *e = r;
}

static inline void c11_two_prod(double a, double b, double* p, double* e) {
    const double split = 134217729.0; /* 2^27 + 1 */
    double ca = split * a;
    double ah = ca - (ca - a);
    double al = a - ah;
    double cb = split * b;
    double bh = cb - (cb - b);
    double bl = b - bh;
    double prod = a * b;
    double err = ((ah * bh - prod) + ah * bl + al * bh) + al * bl;
    *p = prod; *e = err;
}
static inline void dd_add_raw_c11(double ah, double al, double bh, double bl, double* oh, double* ol) {
    double s1, s2, t1, t2, r1, r2;
    c11_two_sum(ah, bh, &s1, &s2);
    c11_two_sum(al, bl, &t1, &t2);
    s2 += t1;
    c11_two_sum(s1, s2, &r1, &r2);
    r2 += t2;
    c11_two_sum(r1, r2, oh, ol);
}
static inline void dd_mul_raw_c11(double ah, double al, double bh, double bl, double* oh, double* ol) {
    double p1, p2;
    c11_two_prod(ah, bh, &p1, &p2);
    p2 += ah * bl + al * bh;
    c11_two_sum(p1, p2, oh, ol);
}
/* Deferred-radius 106-bit Double-Double trigonometric convolution:
 * accumulates rSinDd[j+k] += cjk, rSinDd[j-k] += cjk (j>k), rSinDd[k-j] -= cjk (k>j)
 * with zero fp_up() inside the O(N^2) loop, charging exact 106-bit error once per mode. */
static int dd_trig_convolve_c11(int N, int MR, const DdIvC11* vSinDd, const DdIvC11* kaDd,
                                const DdIvC11* aDd, int includeAA, DdIvC11* rSinDd) {
    double* rHi   = (double*)calloc((size_t)(MR + 1), sizeof(double));
    double* rLo   = (double*)calloc((size_t)(MR + 1), sizeof(double));
    double* rAbs  = (double*)calloc((size_t)(MR + 1), sizeof(double));
    double* rProp = (double*)calloc((size_t)(MR + 1), sizeof(double));
    double* vMag  = (double*)malloc((size_t)(N + 1) * sizeof(double));
    double* kaMag = (double*)malloc((size_t)(N + 1) * sizeof(double));
    double* aMag  = (double*)malloc((size_t)(N + 1) * sizeof(double));
    if (!rHi || !rLo || !rAbs || !rProp || !vMag || !kaMag || !aMag) {
        free(rHi); free(rLo); free(rAbs); free(rProp); free(vMag); free(kaMag); free(aMag);
        return 0;
    }
    for (int m = 1; m <= MR; ++m) {
        rHi[m] = rSinDd[m].hi; rLo[m] = rSinDd[m].lo;
        rAbs[m] = fabs(rSinDd[m].hi) + fabs(rSinDd[m].lo);
        rProp[m] = rSinDd[m].rad;
    }
    for (int k = 1; k <= N; ++k) {
        vMag[k]  = fabs(vSinDd[k].hi) + fabs(vSinDd[k].lo);
        kaMag[k] = fabs(kaDd[k].hi)   + fabs(kaDd[k].lo);
        aMag[k]  = fabs(aDd[k].hi)    + fabs(aDd[k].lo);
    }
    for (int j = 1; j <= N; ++j) {
        double vjh = vSinDd[j].hi, vjl = vSinDd[j].lo, vjr = vSinDd[j].rad, vjm = vMag[j];
        double ajh = aDd[j].hi,    ajl = aDd[j].lo,    ajr = aDd[j].rad,    ajm = aMag[j];
        for (int k = 1; k <= N; ++k) {
            double ch, cl, amag, prop;
            dd_mul_raw_c11(vjh, vjl, kaDd[k].hi, kaDd[k].lo, &ch, &cl);
            double m1 = vjm * kaMag[k];
            double p1 = vjm * kaDd[k].rad + kaMag[k] * vjr + vjr * kaDd[k].rad;
            if (includeAA) {
                double th, tl;
                dd_mul_raw_c11(ajh, ajl, aDd[k].hi, aDd[k].lo, &th, &tl);
                dd_add_raw_c11(ch, cl, th, tl, &ch, &cl);
                m1 += ajm * aMag[k];
                p1 += ajm * aDd[k].rad + aMag[k] * ajr + ajr * aDd[k].rad;
            }
            ch *= 0.5; cl *= 0.5;
            amag = 0.5 * m1;
            prop = 0.5 * p1;
            int idxP = j + k;
            dd_add_raw_c11(rHi[idxP], rLo[idxP], ch, cl, &rHi[idxP], &rLo[idxP]);
            rAbs[idxP] += amag; rProp[idxP] += prop;
            if (j > k) {
                int idxD = j - k;
                dd_add_raw_c11(rHi[idxD], rLo[idxD], ch, cl, &rHi[idxD], &rLo[idxD]);
                rAbs[idxD] += amag; rProp[idxD] += prop;
            } else if (k > j) {
                int idxD = k - j;
                dd_add_raw_c11(rHi[idxD], rLo[idxD], -ch, -cl, &rHi[idxD], &rLo[idxD]);
                rAbs[idxD] += amag; rProp[idxD] += prop;
            }
        }
    }
    double errScale = up_mul((double)(4 * N + 16), 1e-29);
    for (int m = 1; m <= MR; ++m) {
        double absUp = up_mul(1.02, up_add(up_add(fabs(rHi[m]), fabs(rLo[m])), rAbs[m]));
        double propUp = up_add(up_mul(1.02, rProp[m]), up_mul((double)(4 * N + 8), DBL_MIN));
        rSinDd[m].hi = rHi[m];
        rSinDd[m].lo = rLo[m];
        rSinDd[m].rad = up_add(propUp, up_mul(errScale, absUp));
    }
    free(rHi); free(rLo); free(rAbs); free(rProp); free(vMag); free(kaMag); free(aMag);
    return 1;
}

static inline DdIvC11 ddiv_half_c11(DdIvC11 a) {
    DdIvC11 r = { 0.5 * a.hi, 0.5 * a.lo, up_add(up_mul(0.5, a.rad), DBL_MIN) };
    return r;
}

static inline double ddiv_mag_c11(DdIvC11 x) {
    return up_add(fabs(x.hi), fabs(x.lo));
}
static inline DdIvC11 ddiv_exact_c11(double x) {
    DdIvC11 r = {x, 0.0, 0.0};
    return r;
}
static inline DdIvC11 ddiv_neg_c11(DdIvC11 a) {
    DdIvC11 r = {-a.hi, -a.lo, a.rad};
    return r;
}
static inline DdIvC11 ddiv_add_c11(DdIvC11 a, DdIvC11 b) {
    double s1, s2, t1, t2, r1, r2;
    c11_two_sum(a.hi, b.hi, &s1, &s2);
    c11_two_sum(a.lo, b.lo, &t1, &t2);
    s2 += t1;
    c11_two_sum(s1, s2, &r1, &r2);
    r2 += t2;
    c11_two_sum(r1, r2, &s1, &s2);
    DdIvC11 m = {s1, s2, 0.0};
    double err = up_mul(1e-29, up_add(ddiv_mag_c11(m), up_add(ddiv_mag_c11(a), ddiv_mag_c11(b))));
    m.rad = up_add(up_add(a.rad, b.rad), err);
    return m;
}
static inline DdIvC11 ddiv_sub_c11(DdIvC11 a, DdIvC11 b) {
    return ddiv_add_c11(a, ddiv_neg_c11(b));
}
static inline DdIvC11 ddiv_mul_c11(DdIvC11 a, DdIvC11 b) {
    double p1, p2, r1, r2;
    c11_two_prod(a.hi, b.hi, &p1, &p2);
    p2 += a.hi * b.lo + a.lo * b.hi;
    c11_two_sum(p1, p2, &r1, &r2);
    DdIvC11 m = {r1, r2, 0.0};
    double ma = ddiv_mag_c11(a), mb = ddiv_mag_c11(b);
    double prop = up_add(up_mul(ma, b.rad), up_add(up_mul(mb, a.rad), up_mul(a.rad, b.rad)));
    double err = up_mul(1e-29, up_add(ddiv_mag_c11(m), up_mul(ma, mb)));
    m.rad = up_add(prop, err);
    return m;
}
static inline DdIvC11 ddiv_muld_c11(DdIvC11 a, double s) {
    return ddiv_mul_c11(a, ddiv_exact_c11(s));
}
static inline DdIvC11 ddiv_divd_c11(DdIvC11 a, double d) {
    double q1 = fp_barrier(a.hi) / fp_barrier(d);
    double p1, p2, s1, s2, r1, r2;
    c11_two_prod(q1, d, &p1, &p2);
    c11_two_sum(a.hi, -p1, &s1, &s2);
    double q2 = (s1 + (s2 + a.lo - p2)) / fp_barrier(d);
    c11_two_sum(q1, q2, &r1, &r2);
    DdIvC11 m = {r1, r2, 0.0};
    double absD = fabs(d);
    double err = up_mul(1e-29, up_add(ddiv_mag_c11(m), up_div(ddiv_mag_c11(a), absD)));
    m.rad = up_add(up_div(a.rad, absD), err);
    return m;
}
static inline Iv ddiv_to_iv_c11(DdIvC11 a) {
    Iv r = {dn_sub(dn_add(a.hi, a.lo), a.rad), up_add(up_add(a.hi, a.lo), a.rad)};
    return r;
}

static int parseval_norms_dd_c11(int MR, const DdIvC11* rSinDd, Iv piIv, double* outL2Up, double* outH1Up) {
    int ok = 0;
    int DS = MR - 2, DT = MR - 1;
    DdIvC11* bR = (DdIvC11*)calloc((size_t)MR, sizeof(DdIvC11));
    DdIvC11* sR = (DdIvC11*)calloc((size_t)(DS + 1), sizeof(DdIvC11));
    DdIvC11* rCosT = (DdIvC11*)calloc((size_t)(MR + 1), sizeof(DdIvC11));
    DdIvC11* tR = (DdIvC11*)calloc((size_t)(DT + 1), sizeof(DdIvC11));
    if (!bR || !sR || !rCosT || !tR) goto done;

    /* Exact O(MR) suffix sums for bR, sR, and tR (algebraically identical to O(MR^2) loops). */
    {
        DdIvC11 sufEven = ddiv_exact_c11(0.0), sufOdd = ddiv_exact_c11(0.0);
        for (int m = MR - 1; m >= 1; --m) {
            int k = m + 1;
            if ((k & 1) == 0) { sufEven = ddiv_add_c11(sufEven, rSinDd[k]); bR[m] = ddiv_muld_c11(sufEven, 2.0); }
            else              { sufOdd  = ddiv_add_c11(sufOdd,  rSinDd[k]); bR[m] = ddiv_muld_c11(sufOdd,  2.0); }
        }
        bR[0] = ddiv_add_c11(sufOdd, rSinDd[1]);
    }
    {
        DdIvC11 sumB = ddiv_exact_c11(0.0), sumW = ddiv_exact_c11(0.0);
        for (int j = DS; j >= 1; --j) {
            sumB = ddiv_add_c11(sumB, bR[j + 1]);
            sumW = ddiv_add_c11(sumW, sumB);
            sR[j] = ddiv_muld_c11(sumW, -2.0);
        }
    }
    sR[0] = ddiv_add_c11(bR[0], (DS >= 1) ? ddiv_muld_c11(sR[1], 0.5) : ddiv_exact_c11(0.0));
    if (DS >= 1) {
        DdIvC11 rhs = ddiv_sub_c11(sR[1], ddiv_add_c11(sR[0], (DS >= 2) ? ddiv_muld_c11(sR[2], 0.5) : ddiv_exact_c11(0.0)));
        DdIvC11 remS = ddiv_sub_c11(bR[1], rhs);
        if (ddiv_mag_c11(remS) > remS.rad) goto done;
    }

    for (int m = 1; m <= MR; ++m) rCosT[m] = ddiv_muld_c11(rSinDd[m], (double)m);
    {
        DdIvC11 sumC = ddiv_exact_c11(0.0), sumW = ddiv_exact_c11(0.0);
        for (int j = DT; j >= 1; --j) {
            sumC = ddiv_add_c11(sumC, rCosT[j + 1]);
            sumW = ddiv_add_c11(sumW, sumC);
            tR[j] = ddiv_muld_c11(sumW, -2.0);
        }
    }
    tR[0] = (DT >= 1) ? ddiv_muld_c11(tR[1], 0.5) : ddiv_exact_c11(0.0);
    if (DT >= 1) {
        DdIvC11 rhs = ddiv_sub_c11(tR[1], ddiv_add_c11(tR[0], (DT >= 2) ? ddiv_muld_c11(tR[2], 0.5) : ddiv_exact_c11(0.0)));
        DdIvC11 remT = ddiv_sub_c11(rCosT[1], rhs);
        if (ddiv_mag_c11(remT) > remT.rad) goto done;
    }

    DdIvC11 quadS = ddiv_mul_c11(sR[0], sR[0]);
    if (DS >= 1) quadS = ddiv_sub_c11(quadS, ddiv_mul_c11(sR[0], sR[1]));
    for (int j = 1; j <= DS; ++j) {
        quadS = ddiv_add_c11(quadS, ddiv_muld_c11(ddiv_mul_c11(sR[j], sR[j]), 0.5));
        if (j < DS) quadS = ddiv_sub_c11(quadS, ddiv_muld_c11(ddiv_mul_c11(sR[j], sR[j + 1]), 0.5));
    }
    DdIvC11 quadT = ddiv_mul_c11(tR[0], tR[0]);
    if (DT >= 1) quadT = ddiv_sub_c11(quadT, ddiv_mul_c11(tR[0], tR[1]));
    for (int j = 1; j <= DT; ++j) {
        quadT = ddiv_add_c11(quadT, ddiv_muld_c11(ddiv_mul_c11(tR[j], tR[j]), 0.5));
        if (j < DT) quadT = ddiv_sub_c11(quadT, ddiv_muld_c11(ddiv_mul_c11(tR[j], tR[j + 1]), 0.5));
    }
    Iv p0Iv = iv_mul(iv_exact(8.0), iv_mul(piIv, ddiv_to_iv_c11(quadS)));
    Iv p1Iv = iv_mul(iv_exact(8.0), iv_mul(piIv, ddiv_to_iv_c11(quadT)));
    *outL2Up = (p0Iv.hi > 0.0) ? up_sqrt(p0Iv.hi) : 0.0;
    *outH1Up = (p1Iv.hi > 0.0) ? up_sqrt(p1Iv.hi) : 0.0;
    ok = 1;
done:
    free(tR); free(rCosT); free(sR); free(bR);
    return ok;
}

/* What one verified pure-inviscid certificate proves, kept for the sign (IVT) and gluing checks. */
typedef struct {
    int      valid;
    int      N;
    double   aLo, aHi;        /* every real a in [aLo, aHi] is certified */
    double   normPin;         /* exact pinned Omega_theta(0) = gamma0 */
    double   gamma1;          /* weight of the H^1 part of this certificate's norm */
    double   r0;              /* the exact steady state lies in B_H(Omega_bar, r0) */
    double   uniqLo;          /* and is the only steady state of this certificate's normalised system in B_H(Omega_bar, uniqLo) */
    double   up0Lo, up0Hi;    /* enclosure of U_bar'(0), which fixes the normalisation c_omega + U'(0) = U_bar'(0) - 1 */
    double   betaLo, betaHi;  /* beta*(a) in [betaLo, betaHi] for every certified a */
    DdIvC11* aDd;             /* pinned profile coefficients a_1..a_N (index 0 unused) */
} InviscidC11Result;

static InviscidC11Result g_inviscid_out;
static int g_inviscid_capture = 0;

static int verify_inviscid_gclm_1d_c11(const Cblw1Header* h, const double* aBar, int verbose) {
    int N = h->Nr;
    int M = h->Nz;
    int dim = N + 1;
    double aRad = (h->forcingAmp > 0.0) ? h->forcingAmp : 0.0;
    if (N < 8 || M < 32 || h->numModes != dim || (int)h->aBarCount != dim ||
        h->viscosity != 0.0 || !isfinite(h->paramA) || !isfinite(aRad) || !(h->rMin > 0.0)) {
        if (verbose) fprintf(stderr, "[C11 FAIL] Invalid Pure Inviscid 1D gCLM parameters\n");
        return 0;
    }
    if (g_inviscid_capture) {
        free(g_inviscid_out.aDd);
        memset(&g_inviscid_out, 0, sizeof(g_inviscid_out));
    }
    /* Reject tampered cL header vs payload! */
    if (fabs(aBar[0] - h->cL) > 1e-12) {
        if (verbose) fprintf(stderr, "[C11 FAIL] cL payload/header mismatch\n");
        return 0;
    }

    int ok = 0;
    const int subPerBin = 4;
    const double piLo = 3.14159265358979311600;
    const double piHi = 3.14159265358979356009;
    Iv piIv = {piLo, piHi};
    Iv aIv = (aRad > 0.0) ? (Iv){dn_sub(h->paramA, aRad), up_add(h->paramA, aRad)} : iv_exact(h->paramA);
    double aMagUp = fmax(fabs(aIv.lo), fabs(aIv.hi));
    double am1MagUp = fmax(fabs(dn_sub(aIv.lo, 1.0)), fabs(up_sub(aIv.hi, 1.0)));
    int MR = 2 * N;
    int qDeg = (N >= 2) ? (N - 2) : 0;
    int rQDeg = (qDeg >= 1) ? (qDeg - 1) : 0;
    int wDeg = (N >= 2) ? (N - 2) : 0;

    DdIvC11* aDd   = (DdIvC11*)calloc((size_t)(N + 1), sizeof(DdIvC11));
    DdIvC11* kaDd  = (DdIvC11*)calloc((size_t)(N + 1), sizeof(DdIvC11));
    DdIvC11* uDd   = (DdIvC11*)calloc((size_t)N, sizeof(DdIvC11));
    DdIvC11* vSinDd= (DdIvC11*)calloc((size_t)(N + 1), sizeof(DdIvC11));
    DdIvC11* rSinDd= (DdIvC11*)calloc((size_t)(MR + 1), sizeof(DdIvC11));
    TrigPolyC11 pQ = {0}, pQT = {0}, pQTT = {0}, pRQ = {0}, pW = {0}, pUp = {0}, pUpT = {0};
    Iv* aCoef  = (Iv*)calloc((size_t)(N + 1), sizeof(Iv));
    Iv* uCoef  = (Iv*)calloc((size_t)N, sizeof(Iv));
    Iv* bCos   = (Iv*)calloc((size_t)N, sizeof(Iv));
    Iv* qCos   = (Iv*)calloc((size_t)(qDeg + 1), sizeof(Iv));
    Iv* qtC    = (Iv*)calloc((size_t)(qDeg + 1), sizeof(Iv));
    Iv* qttC   = (Iv*)calloc((size_t)(qDeg + 1), sizeof(Iv));
    Iv* rQCos  = (Iv*)calloc((size_t)(rQDeg + 1), sizeof(Iv));
    Iv* wCos   = (Iv*)calloc((size_t)(wDeg + 1), sizeof(Iv));
    Iv* upC    = (Iv*)calloc((size_t)(N + 1), sizeof(Iv));
    Iv* upTC   = (Iv*)calloc((size_t)(N + 1), sizeof(Iv));
    double* d0Bin = (double*)calloc((size_t)M, sizeof(double));
    double* d1Bin = (double*)calloc((size_t)M, sizeof(double));
    Iv* f1BinIv = (Iv*)calloc((size_t)M, sizeof(Iv));
    Iv* f1SubIv = (Iv*)calloc((size_t)M * (size_t)subPerBin, sizeof(Iv));
    Iv* qBinIv  = (Iv*)calloc((size_t)M, sizeof(Iv));
    Iv* cosBinIv= (Iv*)calloc((size_t)M, sizeof(Iv));
    int ld = ((M & 7) == 0) ? (M + 8) : M;
    double* KadvRaw   = (double*)calloc((size_t)M * (size_t)ld, sizeof(double));
    double* KadvErrSq = (double*)calloc((size_t)M * (size_t)ld, sizeof(double));
    double* KstrRaw   = (double*)calloc((size_t)M * (size_t)ld, sizeof(double));
    double* KstrErrSq = (double*)calloc((size_t)M * (size_t)ld, sizeof(double));
    double* S0mat     = (double*)calloc((size_t)M * (size_t)ld, sizeof(double));
    double* S1mat     = (double*)calloc((size_t)M * (size_t)ld, sizeof(double));

    if (!aDd || !kaDd || !uDd || !vSinDd || !rSinDd || !aCoef || !uCoef || !bCos || !qCos || !qtC || !qttC ||
        !rQCos || !wCos || !upC || !upTC || !d0Bin || !d1Bin || !f1BinIv || !f1SubIv ||
        !qBinIv || !cosBinIv || !KadvRaw || !KadvErrSq || !KstrRaw || !KstrErrSq || !S0mat || !S1mat) {
        goto cleanup;
    }

    for (int k = 1; k <= N; ++k) aDd[k] = ddiv_exact_c11(aBar[k]);
    /* Pin Omega_theta(0) = sum k a_k = gamma0 EXACTLY through a_2 (with u_0 = 0 this reads
     * 2 * sum_{k even} k a_k = gamma0). Two certificates with the same gamma0 then differ by a
     * function that vanishes to third order at the origin, so their difference lies in H and
     * the branch-gluing distance below is finite and exact. */
    if (!isfinite(h->normPin)) goto cleanup;
    {
        DdIvC11 sEvenDd = ddiv_exact_c11(0.0);
        for (int k = 4; k <= N; k += 2) sEvenDd = ddiv_add_c11(sEvenDd, ddiv_muld_c11(aDd[k], (double)k));
        DdIvC11 a2Dd = ddiv_muld_c11(ddiv_sub_c11(ddiv_muld_c11(ddiv_exact_c11(h->normPin), 0.5), sEvenDd), 0.5);
        Iv a2Iv = ddiv_to_iv_c11(a2Dd);
        if (fmax(fabs(a2Iv.lo - aBar[2]), fabs(a2Iv.hi - aBar[2])) > 1e-10) goto cleanup;
        aDd[2] = a2Dd;
    }
    DdIvC11 sRestDd = ddiv_exact_c11(0.0);
    for (int k = 2; k <= N; ++k) {
        DdIvC11 kak = ddiv_muld_c11(aDd[k], (double)k);
        sRestDd = ((k & 1) != 0) ? ddiv_sub_c11(sRestDd, kak) : ddiv_add_c11(sRestDd, kak);
    }
    Iv sRestIv = ddiv_to_iv_c11(sRestDd);
    if (fmax(fabs(sRestIv.lo - aBar[1]), fabs(sRestIv.hi - aBar[1])) > 1e-10) goto cleanup;
    aDd[1] = sRestDd;

    DdIvC11 c0Dd = ddiv_exact_c11(0.0), up0Dd = ddiv_exact_c11(0.0);
    for (int k = 1; k <= N; ++k) {
        int odd = ((k & 1) != 0);
        c0Dd = odd ? ddiv_sub_c11(c0Dd, aDd[k]) : ddiv_add_c11(c0Dd, aDd[k]);
        if (odd) up0Dd = ddiv_sub_c11(up0Dd, ddiv_muld_c11(aDd[k], 2.0));
    }
    DdIvC11 aMidDd = ddiv_exact_c11(h->paramA);
    DdIvC11 cLMidDd = ddiv_sub_c11(ddiv_mul_c11(ddiv_sub_c11(ddiv_exact_c11(1.0), aMidDd), up0Dd), ddiv_exact_c11(1.0));
    Iv c0Iv = ddiv_to_iv_c11(c0Dd);
    Iv up0Iv = ddiv_to_iv_c11(up0Dd);
    Iv cLMidIv = ddiv_to_iv_c11(cLMidDd);
    double cLDefect = fmax(fabs(cLMidIv.lo - aBar[0]), fabs(cLMidIv.hi - aBar[0]));
    if (cLDefect > 1e-6) goto cleanup;

    for (int k = 1; k <= N; ++k) aCoef[k] = ddiv_to_iv_c11(aDd[k]);
    {
        DdIvC11 s0 = ddiv_exact_c11(0.0), s1 = ddiv_exact_c11(0.0);
        for (int j = N - 1; j >= 1; --j) {
            int k = j + 1;
            DdIvC11 sgnAk = ((k & 1) != 0) ? ddiv_neg_c11(aDd[k]) : aDd[k];
            s0 = ddiv_add_c11(s0, sgnAk);
            s1 = ddiv_add_c11(s1, ddiv_muld_c11(sgnAk, (double)k));
            DdIvC11 diff = ddiv_sub_c11(s1, ddiv_muld_c11(s0, (double)j));
            if ((j & 1) != 0) diff = ddiv_neg_c11(diff);
            uDd[j] = ddiv_divd_c11(ddiv_muld_c11(diff, 2.0), (double)j);
            uCoef[j] = ddiv_to_iv_c11(uDd[j]);
        }
    }

    for (int m = 1; m <= N - 1; ++m) {
        Iv acc = iv_exact(0.0);
        for (int k = m + 1; k <= N; k += 2) acc = iv_add(acc, aCoef[k]);
        bCos[m] = iv_mul(iv_exact(-2.0), acc);
    }
    {
        Iv acc0 = iv_exact(0.0);
        for (int k = 1; k <= N; k += 2) acc0 = iv_add(acc0, aCoef[k]);
        bCos[0] = iv_neg(acc0);
    }

    if (qDeg == 0) {
        qCos[0] = iv_mul(iv_exact(4.0), bCos[0]);
    } else {
        for (int j = 1; j <= qDeg; ++j) {
            Iv acc = iv_exact(0.0);
            for (int m = j + 1; m <= N - 1; ++m) {
                int d = m - j;
                double w = (((d - 1) & 1) != 0) ? -(double)d : (double)d;
                acc = iv_add(acc, iv_mul(iv_exact(w), bCos[m]));
            }
            qCos[j] = iv_mul(iv_exact(8.0), acc);
        }
        qCos[0] = iv_sub(iv_mul(iv_exact(4.0), bCos[0]), iv_mul(iv_exact(0.5), qCos[1]));
        Iv lhs1 = iv_add(qCos[0], iv_add(qCos[1], (qDeg >= 2) ? iv_mul(iv_exact(0.5), qCos[2]) : iv_exact(0.0)));
        Iv chk = iv_sub(lhs1, iv_mul(iv_exact(4.0), bCos[1]));
        if (chk.lo > 1e-10 || chk.hi < -1e-10) goto cleanup;
    }

    for (int j = 1; j <= qDeg; ++j) {
        qtC[j]  = iv_neg(iv_mul(qCos[j], iv_exact((double)j)));
        qttC[j] = iv_neg(iv_mul(qCos[j], iv_exact((double)(j * j))));
    }
    for (int m = 1; m <= rQDeg; ++m) {
        Iv acc = iv_exact(0.0);
        for (int k = m + 1; k <= qDeg; k += 2) acc = iv_add(acc, qtC[k]);
        rQCos[m] = iv_mul(iv_exact(2.0), acc);
    }
    {
        Iv acc0 = iv_exact(0.0);
        for (int k = 1; k <= qDeg; k += 2) acc0 = iv_add(acc0, qtC[k]);
        rQCos[0] = acc0;
    }
    for (int m = 1; m <= wDeg; ++m) {
        Iv acc = iv_exact(0.0);
        for (int k = m + 1; k <= N - 1; k += 2) acc = iv_add(acc, uCoef[k]);
        wCos[m] = iv_mul(iv_exact(2.0), acc);
    }
    {
        Iv acc0 = iv_exact(0.0);
        for (int k = 1; k <= N - 1; k += 2) acc0 = iv_add(acc0, uCoef[k]);
        wCos[0] = acc0;
    }
    for (int k = 1; k <= N; ++k) {
        upC[k]  = iv_neg(aCoef[k]);
        upTC[k] = iv_mul(aCoef[k], iv_exact((double)k));
    }

    pQ = (TrigPolyC11){qDeg, 0, qCos[0], qCos, NULL, NULL, 0, 0, 0, 0, 0}; trig_finalize_c11(&pQ);
    pQT = (TrigPolyC11){qDeg, 1, iv_exact(0.0), qtC, NULL, NULL, 0, 0, 0, 0, 0}; trig_finalize_c11(&pQT);
    pQTT = (TrigPolyC11){qDeg, 0, iv_exact(0.0), qttC, NULL, NULL, 0, 0, 0, 0, 0}; trig_finalize_c11(&pQTT);
    pRQ = (TrigPolyC11){rQDeg, 0, rQCos[0], rQCos, NULL, NULL, 0, 0, 0, 0, 0}; trig_finalize_c11(&pRQ);
    pW = (TrigPolyC11){wDeg, 0, wCos[0], wCos, NULL, NULL, 0, 0, 0, 0, 0}; trig_finalize_c11(&pW);
    pUp = (TrigPolyC11){N, 0, c0Iv, upC, NULL, NULL, 0, 0, 0, 0, 0}; trig_finalize_c11(&pUp);
    pUpT = (TrigPolyC11){N, 1, iv_exact(0.0), upTC, NULL, NULL, 0, 0, 0, 0, 0}; trig_finalize_c11(&pUpT);

    for (int k = 1; k <= N; ++k) kaDd[k] = ddiv_muld_c11(aDd[k], (double)k);

    /* Exact 106-bit DdIv affine Parseval weighted-H^1 residual */
    vSinDd[1] = ddiv_add_c11(cLMidDd, ddiv_mul_c11(aMidDd, ddiv_add_c11(uDd[1], (N >= 3) ? ddiv_half_c11(uDd[2]) : ddiv_exact_c11(0.0))));
    for (int j = 2; j <= N - 1; ++j) {
        DdIvC11 acc = ddiv_add_c11(uDd[j], ddiv_half_c11(uDd[j - 1]));
        if (j + 1 <= N - 1) acc = ddiv_add_c11(acc, ddiv_half_c11(uDd[j + 1]));
        vSinDd[j] = ddiv_mul_c11(aMidDd, acc);
    }
    vSinDd[N] = ddiv_half_c11(ddiv_mul_c11(aMidDd, uDd[N - 1]));

    DdIvC11 oneMinusC0Dd = ddiv_sub_c11(ddiv_exact_c11(1.0), c0Dd);
    for (int k = 1; k <= N; ++k) rSinDd[k] = ddiv_mul_c11(oneMinusC0Dd, aDd[k]);
    if (!dd_trig_convolve_c11(N, MR, vSinDd, kaDd, aDd, 1, rSinDd)) goto cleanup;
    double resL2Up = 0.0, resH1Up = 0.0;
    if (!parseval_norms_dd_c11(MR, rSinDd, piIv, &resL2Up, &resH1Up)) goto cleanup;

    if (aRad > 0.0) {
        memset(vSinDd, 0, (size_t)(N + 1) * sizeof(DdIvC11));
        memset(rSinDd, 0, (size_t)(MR + 1) * sizeof(DdIvC11));
        vSinDd[1] = ddiv_sub_c11(ddiv_add_c11(uDd[1], (N >= 3) ? ddiv_half_c11(uDd[2]) : ddiv_exact_c11(0.0)), up0Dd);
        for (int j = 2; j <= N - 1; ++j) {
            DdIvC11 acc = ddiv_add_c11(uDd[j], ddiv_half_c11(uDd[j - 1]));
            if (j + 1 <= N - 1) acc = ddiv_add_c11(acc, ddiv_half_c11(uDd[j + 1]));
            vSinDd[j] = acc;
        }
        vSinDd[N] = ddiv_half_c11(uDd[N - 1]);
        if (!dd_trig_convolve_c11(N, MR, vSinDd, kaDd, aDd, 0, rSinDd)) goto cleanup;
        double slopeL2Up = 0.0, slopeH1Up = 0.0;
        if (!parseval_norms_dd_c11(MR, rSinDd, piIv, &slopeL2Up, &slopeH1Up)) goto cleanup;
        resL2Up = up_add(resL2Up, up_mul(aRad, slopeL2Up));
        resH1Up = up_add(resH1Up, up_mul(aRad, slopeH1Up));
    }
    double resPhi0SqInt = up_mul(resL2Up, resL2Up);
    double resPhi1SqInt = up_mul(resH1Up, resH1Up);

    /* Scan [0, pi] for D0, D1, F1, Q, M10 using pure-geometry cache + cached/fused trig tables */
    double globalD0Min = 1e300, globalD1Min = 1e300;
    double m10Term1 = 0.0, m10Term2 = 0.0, m10Term3SqInt = 0.0;
    double sqrt2PiLo = iv_sqrt_c11(iv_mul(iv_exact(2.0), piIv)).lo;
    double invSqrt2PiUp = up_div(1.0, sqrt2PiLo);
    double invPiHi = up_div(1.0, piLo);
    Iv invPiIv = iv_div(iv_exact(1.0), piIv);
    if (!ensure_cblw_geom_cache_c11(M, piLo, piHi, invPiIv, invSqrt2PiUp)) goto cleanup;
    if (g_cblw_multi_mode) ensure_cblw_trig_cache_c11(M, N, rQDeg);
    const CblwGeomCache* gc = &g_cblw_geom;

    int nSub = gc->nSub;
    double hCellLo = gc->hCellLo, hCellHi = gc->hCellHi, hAreaHi = gc->hAreaHi;
    double subAreaHi = gc->subAreaHi;
    double gammaNTrig = up_div(up_mul((double)(N + 2), 0x1p-53),
                               dn_sub(1.0, up_mul((double)(2 * N + 4), 0x1p-53)));
    int useScanCache = (gc->scanN == N && gc->scanCk != NULL);
    int useRqCache   = (gc->rqDeg == rQDeg && gc->rqCk != NULL);
    double* ckBuf = (!useScanCache || !useRqCache) ? (double*)malloc((size_t)(N + 1) * sizeof(double)) : NULL;
    double* skBuf = (!useScanCache || !useRqCache) ? (double*)malloc((size_t)(N + 1) * sizeof(double)) : NULL;
    Iv* rqCellArr = (Iv*)malloc((size_t)M * sizeof(Iv));
    Iv* prefCell = (Iv*)malloc((size_t)M * sizeof(Iv));
    Iv* prefNegSinCell = (Iv*)malloc((size_t)M * sizeof(Iv));
    Iv* prefSub = (Iv*)malloc((size_t)nSub * sizeof(Iv));
    Iv* prefNegSinSub = (Iv*)malloc((size_t)nSub * sizeof(Iv));
    if (((!useScanCache || !useRqCache) && (!ckBuf || !skBuf)) ||
        !rqCellArr || !prefCell || !prefNegSinCell || !prefSub || !prefNegSinSub) {
        free(ckBuf); free(skBuf); free(rqCellArr);
        free(prefCell); free(prefNegSinCell); free(prefSub); free(prefNegSinSub);
        goto cleanup;
    }

    Iv up0Minus1 = iv_sub(up0Iv, iv_exact(1.0));
    size_t scanStride = (size_t)(N + 1);
    for (int bi = 0; bi < M; ++bi) {
        double binD0Min = 1e300, binD1Min = 1e300;
        Iv binF1 = {1e300, -1e300}, binQ = {1e300, -1e300}, binCos = {1e300, -1e300};
        for (int s = 0; s < subPerBin; ++s) {
            int gIdx = bi * subPerBin + s;
            double thLo = gc->subLoArr[gIdx];
            double thHi = gc->subHiArr[gIdx];
            double dTh  = gc->subDTh[gIdx];
            Iv sinT = gc->sinTSub[gIdx];
            Iv cosT = gc->cosTSub[gIdx];
            Iv opc  = gc->opcSub[gIdx];
            Iv qIv, qtIv, qttIv, wIv, upIv, upTIv;
            if (useScanCache) {
                if (gc->scanOk[gIdx]) {
                    trig_eval_scan6_c11(&pQ, &pQT, &pQTT, &pW, &pUp, &pUpT,
                                        thLo, thHi,
                                        gc->scanCk + (size_t)gIdx * scanStride,
                                        gc->scanSk + (size_t)gIdx * scanStride,
                                        gc->scanErr[gIdx], gammaNTrig,
                                        &qIv, &qtIv, &qttIv, &wIv, &upIv, &upTIv);
                } else {
                    qIv = trig_eval_iv_c11(&pQ, thLo, thHi);
                    qtIv = trig_eval_iv_c11(&pQT, thLo, thHi);
                    qttIv = trig_eval_iv_c11(&pQTT, thLo, thHi);
                    wIv = trig_eval_iv_c11(&pW, thLo, thHi);
                    upIv = trig_eval_iv_c11(&pUp, thLo, thHi);
                    upTIv = trig_eval_iv_c11(&pUpT, thLo, thHi);
                }
            } else {
                double trigErr = 0.0;
                if (fill_trig_table_c11(N, 0.5 * (thLo + thHi), ckBuf, skBuf, &trigErr)) {
                    trig_eval_scan6_c11(&pQ, &pQT, &pQTT, &pW, &pUp, &pUpT,
                                        thLo, thHi, ckBuf, skBuf, trigErr, gammaNTrig,
                                        &qIv, &qtIv, &qttIv, &wIv, &upIv, &upTIv);
                } else {
                    qIv = trig_eval_iv_c11(&pQ, thLo, thHi);
                    qtIv = trig_eval_iv_c11(&pQT, thLo, thHi);
                    qttIv = trig_eval_iv_c11(&pQTT, thLo, thHi);
                    wIv = trig_eval_iv_c11(&pW, thLo, thHi);
                    upIv = trig_eval_iv_c11(&pUp, thLo, thHi);
                    upTIv = trig_eval_iv_c11(&pUpT, thLo, thHi);
                }
            }

            Iv vOverXi = iv_add(up0Minus1, iv_mul(aIv, iv_sub(iv_mul(opc, wIv), up0Iv)));
            Iv vpIv = iv_add(up0Minus1, iv_mul(aIv, iv_sub(upIv, up0Iv)));
            Iv d0Iv = iv_add(iv_sub(iv_sub(iv_exact(1.0), upIv), iv_mul(iv_exact(0.5), vpIv)), iv_mul(opc, vOverXi));
            Iv d1Iv = iv_add(iv_add(iv_sub(iv_exact(1.0), upIv), iv_mul(iv_exact(0.5), vpIv)), iv_mul(cosT, vOverXi));
            if (d0Iv.lo < binD0Min) binD0Min = d0Iv.lo;
            if (d1Iv.lo < binD1Min) binD1Min = d1Iv.lo;
            if (d0Iv.lo < globalD0Min) globalD0Min = d0Iv.lo;
            if (d1Iv.lo < globalD1Min) globalD1Min = d1Iv.lo;

            Iv f1Iv = iv_neg(iv_add(iv_mul(gc->twoCMinus1Sub[gIdx], qIv), iv_mul(sinT, qtIv)));
            Iv f1TIv = iv_sub(iv_sub(iv_mul(iv_exact(2.0), iv_mul(sinT, qIv)),
                                     iv_mul(gc->threeCMinus1Sub[gIdx], qtIv)),
                              iv_mul(sinT, qttIv));
            Iv g2Iv = iv_sub(iv_mul(opc, f1TIv), iv_mul(iv_exact(2.0), iv_mul(sinT, f1Iv)));

            double t1m = iv_mag(iv_mul(sinT, upTIv));
            double t2m = up_mul(am1MagUp, iv_mag(iv_mul(iv_exact(0.5), iv_mul(sinT, f1Iv))));
            if (t1m > m10Term1) m10Term1 = t1m;
            if (t2m > m10Term2) m10Term2 = t2m;

            double g2m = iv_mag(g2Iv);
            m10Term3SqInt = up_add(m10Term3SqInt, up_mul(up_mul(g2m, g2m), up_mul(gc->w3SqSub[gIdx], dTh)));

            f1SubIv[gIdx] = f1Iv;
            if (f1Iv.lo < binF1.lo) binF1.lo = f1Iv.lo;
            if (f1Iv.hi > binF1.hi) binF1.hi = f1Iv.hi;
            if (qIv.lo < binQ.lo) binQ.lo = qIv.lo;
            if (qIv.hi > binQ.hi) binQ.hi = qIv.hi;
            if (cosT.lo < binCos.lo) binCos.lo = cosT.lo;
            if (cosT.hi > binCos.hi) binCos.hi = cosT.hi;
        }
        d0Bin[bi] = binD0Min;
        d1Bin[bi] = binD1Min;
        f1BinIv[bi] = binF1;
        qBinIv[bi] = binQ;
        cosBinIv[bi] = binCos;
    }

    /* Assemble S_0 and S_1 cell matrices + exact Hilbert-Schmidt errors using cached pure geometry */
    Iv ln2Iv = iv_log_pos_c11(iv_exact(2.0));
    Iv l0Mean = iv_exact(-1.5);
    double l0StdUp = up_sqrt(1.25);
    Iv l1Mean = iv_sub(iv_mul(iv_exact(2.0), ln2Iv), iv_exact(1.5));
    double l1StdUp = iv_sqrt_c11(iv_sub(iv_exact(1.25), iv_mul(iv_exact(2.0), iv_mul(ln2Iv, ln2Iv)))).hi;

    /* Per-certificate 1D prefactors invPi * a * f1[i] and -(invPi * a * f1[i]) * s[i] */
    Iv invPiA = iv_mul(invPiIv, aIv);
    for (int i = 0; i < M; ++i) {
        Iv pf = iv_mul(invPiA, f1BinIv[i]);
        prefCell[i] = pf;
        prefNegSinCell[i] = iv_neg(iv_mul(pf, gc->sCellArr[i]));
    }
    for (int gIdx = 0; gIdx < nSub; ++gIdx) {
        Iv pf = iv_mul(invPiA, f1SubIv[gIdx]);
        prefSub[gIdx] = pf;
        prefNegSinSub[gIdx] = iv_neg(iv_mul(pf, gc->sSubArr[gIdx]));
    }

    /* Precompute pRQ cell enclosures once over 8 sub-intervals per cell */
    double gammaRQ = up_div(up_mul((double)(rQDeg + 2), 0x1p-53),
                            dn_sub(1.0, up_mul((double)(2 * rQDeg + 4), 0x1p-53)));
    size_t rqStride = (size_t)(rQDeg + 1);
    for (int i = 0; i < M; ++i) {
        double lo = gc->cellLo[i], hi = gc->cellHi[i];
        Iv hull = {1e300, -1e300};
        for (int sg = 0; sg < 8; ++sg) {
            double aS = lo + (hi - lo) * ((double)sg / 8.0);
            double bS = (sg + 1 == 8) ? hi : (lo + (hi - lo) * ((double)(sg + 1) / 8.0));
            Iv sIv;
            if (useRqCache) {
                size_t ridx = (size_t)i * 8u + (size_t)sg;
                sIv = gc->rqOk[ridx]
                          ? trig_eval_table_c11(&pRQ, aS, bS,
                                                gc->rqCk + ridx * rqStride,
                                                gc->rqSk + ridx * rqStride,
                                                gc->rqErr[ridx], gammaRQ)
                          : trig_eval_iv_c11(&pRQ, aS, bS);
            } else {
                double trigErr = 0.0;
                sIv = fill_trig_table_c11(rQDeg, 0.5 * (aS + bS), ckBuf, skBuf, &trigErr)
                          ? trig_eval_table_c11(&pRQ, aS, bS, ckBuf, skBuf, trigErr, gammaRQ)
                          : trig_eval_iv_c11(&pRQ, aS, bS);
            }
            if (sIv.lo < hull.lo) hull.lo = sIv.lo;
            if (sIv.hi > hull.hi) hull.hi = sIv.hi;
        }
        rqCellArr[i] = hull;
    }

    /* 1. Stretching matrix Kstr (upper triangle j >= i, symmetric) */
    for (int i = 0; i < M; ++i) {
        Iv invPiWTh = gc->invPiWCell[i];
        double thLo = gc->cellLo[i], thHi = gc->cellHi[i];
        Iv qI = qBinIv[i], cosI = cosBinIv[i];
        size_t rowLd = (size_t)i * (size_t)ld;
        /* j == i */
        {
            Iv kStrIv = iv_mul_pos_any(iv_mul_pos(invPiWTh, gc->wCellArr[i]), rqCellArr[i]);
            double ksMid = 0.5 * (kStrIv.lo + kStrIv.hi);
            double ksWid = up_sub(kStrIv.hi, kStrIv.lo);
            KstrRaw[rowLd + (size_t)i] = ksMid;
            KstrErrSq[rowLd + (size_t)i] = up_mul(0.25, up_mul(hAreaHi, up_mul(ksWid, ksWid)));
        }
        /* j == i + 1 */
        if (i + 1 < M) {
            int j = i + 1;
            Iv ddIv;
            ddIv.lo = (rqCellArr[i].lo < rqCellArr[j].lo) ? rqCellArr[i].lo : rqCellArr[j].lo;
            ddIv.hi = (rqCellArr[i].hi > rqCellArr[j].hi) ? rqCellArr[i].hi : rqCellArr[j].hi;
            Iv kStrIv = iv_mul_pos_any(iv_mul_pos(invPiWTh, gc->wCellArr[j]), ddIv);
            double ksMid = 0.5 * (kStrIv.lo + kStrIv.hi);
            double ksWid = up_sub(kStrIv.hi, kStrIv.lo);
            double ksErr = up_mul(0.25, up_mul(hAreaHi, up_mul(ksWid, ksWid)));
            KstrRaw[rowLd + (size_t)j] = ksMid;
            KstrErrSq[rowLd + (size_t)j] = ksErr;
            KstrRaw[(size_t)j * (size_t)ld + (size_t)i] = ksMid;
            KstrErrSq[(size_t)j * (size_t)ld + (size_t)i] = ksErr;
        }
        /* j >= i + 2 (cosBinIv[j] - cosBinIv[i] < 0) */
        for (int j = i + 2; j < M; ++j) {
            Iv denom = iv_sub(cosBinIv[j], cosI);
            Iv ddIv;
            if (denom.hi < 0.0) {
                ddIv = iv_div_neg(iv_sub(qI, qBinIv[j]), denom);
            } else if (denom.lo > 0.0) {
                ddIv = iv_div(iv_sub(qI, qBinIv[j]), denom);
            } else {
                double spanLo = (thLo < gc->cellLo[j]) ? thLo : gc->cellLo[j];
                double spanHi = (thHi > gc->cellHi[j]) ? thHi : gc->cellHi[j];
                ddIv = trig_eval_iv_c11(&pRQ, spanLo, spanHi);
            }
            Iv kStrIv = iv_mul_pos_any(iv_mul_pos(invPiWTh, gc->wCellArr[j]), ddIv);
            double ksMid = 0.5 * (kStrIv.lo + kStrIv.hi);
            double ksWid = up_sub(kStrIv.hi, kStrIv.lo);
            double ksErr = up_mul(0.25, up_mul(hAreaHi, up_mul(ksWid, ksWid)));
            KstrRaw[rowLd + (size_t)j] = ksMid;
            KstrErrSq[rowLd + (size_t)j] = ksErr;
            KstrRaw[(size_t)j * (size_t)ld + (size_t)i] = ksMid;
            KstrErrSq[(size_t)j * (size_t)ld + (size_t)i] = ksErr;
        }
    }

    /* 2. Advection matrix Kadv separated cleanly into branch-free far/near/singular bands */
    const double subScaleErr = up_add(1.0, 0x1p-46);
    for (int i = 0; i < M; ++i) {
        double thLo = gc->cellLo[i], thHi = gc->cellHi[i];
        Iv sTh = gc->sCellArr[i], cTh = gc->cCellArr[i], f1Iv = f1BinIv[i];
        Iv pfCell = prefCell[i], pfnCell = prefNegSinCell[i];
        size_t rowLd = (size_t)i * (size_t)ld;
        size_t rowM  = (size_t)i * (size_t)M;
        const Iv* gCellRow = gc->gAdvCell + rowM;
        const uint8_t* gSmallRow = gc->gAdvCellSmall + rowM;

        /* 2a. Far lower: j < i - 10 (always non-small; hoist row-sign of pfCell for 2-mul fast path!) */
        int jFarLoEnd = i - 10;
        if (pfCell.lo >= 0.0) {
            for (int j = 0; j < jFarLoEnd; ++j) {
                Iv kIv = iv_mul_pos_any(pfCell, gCellRow[j]);
                double kMid = 0.5 * (kIv.lo + kIv.hi);
                double kWid = up_sub(kIv.hi, kIv.lo);
                KadvRaw[rowLd + (size_t)j] = kMid;
                KadvErrSq[rowLd + (size_t)j] = up_mul(0.25, up_mul(hAreaHi, up_mul(kWid, kWid)));
            }
        } else if (pfCell.hi <= 0.0) {
            for (int j = 0; j < jFarLoEnd; ++j) {
                Iv kIv = iv_mul_neg_any(pfCell, gCellRow[j]);
                double kMid = 0.5 * (kIv.lo + kIv.hi);
                double kWid = up_sub(kIv.hi, kIv.lo);
                KadvRaw[rowLd + (size_t)j] = kMid;
                KadvErrSq[rowLd + (size_t)j] = up_mul(0.25, up_mul(hAreaHi, up_mul(kWid, kWid)));
            }
        } else {
            for (int j = 0; j < jFarLoEnd; ++j) {
                Iv kIv = iv_mul(pfCell, gCellRow[j]);
                double kMid = 0.5 * (kIv.lo + kIv.hi);
                double kWid = up_sub(kIv.hi, kIv.lo);
                KadvRaw[rowLd + (size_t)j] = kMid;
                KadvErrSq[rowLd + (size_t)j] = up_mul(0.25, up_mul(hAreaHi, up_mul(kWid, kWid)));
            }
        }

        /* 2b. Near lower: j in [max(0, i-10), i-2] (16 cached subcells, hoisted sign!) */
        int jNearLoStart = (i - 10 > 0) ? (i - 10) : 0;
        for (int j = jNearLoStart; j <= i - 2; ++j) {
            int off = j - (i - 10);
            const Iv* gSub = gc->gAdvSub + ((size_t)i * 18u + (size_t)off) * 16u;
            Iv subVals[16];
            Iv sumAvg = iv_exact(0.0);
            for (int u = 0; u < 4; ++u) {
                Iv pfu = prefSub[i * 4 + u];
                int ub = u * 4;
                if (pfu.lo >= 0.0) {
                    for (int v = 0; v < 4; ++v) {
                        Iv sv = iv_mul_pos_any(pfu, gSub[ub + v]);
                        subVals[ub + v] = sv;
                        sumAvg = iv_add(sumAvg, sv);
                    }
                } else if (pfu.hi <= 0.0) {
                    for (int v = 0; v < 4; ++v) {
                        Iv sv = iv_mul_neg_any(pfu, gSub[ub + v]);
                        subVals[ub + v] = sv;
                        sumAvg = iv_add(sumAvg, sv);
                    }
                } else {
                    for (int v = 0; v < 4; ++v) {
                        Iv sv = iv_mul(pfu, gSub[ub + v]);
                        subVals[ub + v] = sv;
                        sumAvg = iv_add(sumAvg, sv);
                    }
                }
            }
            Iv avgIv = {0.0625 * sumAvg.lo, 0.0625 * sumAvg.hi};
            double kMid = 0.5 * (avgIv.lo + avgIv.hi);
            double cellErrSq = 0.0;
            for (int q = 0; q < 16; ++q) {
                double dLo = fabs(dn_sub(subVals[q].lo, kMid));
                double dHi = fabs(up_sub(subVals[q].hi, kMid));
                double dm = (dLo > dHi) ? dLo : dHi;
                cellErrSq += dm * dm;
            }
            KadvRaw[rowLd + (size_t)j] = kMid;
            KadvErrSq[rowLd + (size_t)j] = up_mul(subAreaHi, up_mul(cellErrSq, subScaleErr));
        }

        /* 2c. Singular diagonal band: j in [max(0, i-1), min(M-1, i+1)] */
        int jSingStart = (i > 0) ? (i - 1) : 0;
        int jSingEnd   = (i + 1 < M) ? (i + 1) : (M - 1);
        for (int j = jSingStart; j <= jSingEnd; ++j) {
            double phLo = gc->cellLo[j], phHi = gc->cellHi[j];
            Iv sPh = gc->sCellArr[j], cPh = gc->cCellArr[j];
            size_t idx = rowLd + (size_t)j;
            if (i == 0 && j == 0) {
                double f1Mag = iv_mag(f1Iv);
                double tanH = iv_tan_half_c11(0.0, thHi).hi;
                double c2 = dn_mul(cTh.lo, cTh.lo);
                double c4 = dn_mul(c2, c2);
                double advPref = up_mul(invPiHi, up_mul(aMagUp, f1Mag));
                KadvRaw[idx] = 0.0;
                KadvErrSq[idx] = up_div(up_mul(up_mul(advPref, advPref), up_mul(8.8, up_mul(tanH, tanH))), c4);
            } else if (i == M - 1 && j == M - 1) {
                double uH = up_mul(0.5, hCellHi);
                double pref = up_div(up_mul(invPiHi, up_mul(aMagUp, up_mul(iv_mag(f1Iv), up_mul(uH, uH)))), sTh.lo);
                double Lval = iv_log_pos_c11(iv_exact(up_div(piHi, hCellLo))).hi;
                double logRms = up_sqrt(up_add(up_mul(Lval, Lval), up_add(up_mul(3.0, Lval), 3.5)));
                double advStd = up_mul(pref, up_mul(hCellHi, up_add(1.0, up_mul(0.5, logRms))));
                KadvRaw[idx] = 0.0;
                KadvErrSq[idx] = up_mul(advStd, advStd);
            } else if (i == 0 && j == 1) {
                double tan2H = iv_tan_half_c11(0.0, phHi).hi;
                double c2 = dn_mul(cTh.lo, cTh.lo), c4 = dn_mul(c2, c2);
                double advPref = up_mul(invPiHi, up_mul(aMagUp, iv_mag(f1Iv)));
                KadvRaw[idx] = 0.0;
                KadvErrSq[idx] = up_div(up_mul(up_mul(advPref, advPref), up_mul(8.8, up_mul(tan2H, tan2H))), c4);
            } else if (i == 1 && j == 0) {
                Iv a1 = iv_div(iv_mul(iv_mul(cTh, cTh), sPh), sTh);
                Iv b1 = iv_div(iv_mul(iv_mul(cTh, iv_mul(cTh, cTh)), iv_mul(sPh, sPh)),
                               iv_mul(iv_exact(2.0), iv_mul(iv_mul(sTh, sTh), cPh)));
                Iv advA = iv_mul(invPiIv, iv_mul(aIv, iv_mul(f1Iv, a1)));
                Iv advB = iv_mul(invPiIv, iv_mul(aIv, iv_mul(f1Iv, b1)));
                double Lval = iv_log_pos_c11(iv_exact(up_div(piHi, hCellLo))).hi;
                double logRms = up_sqrt(up_add(up_mul(Lval, Lval), up_add(up_mul(3.0, Lval), 3.5)));
                double totStd = up_add(up_mul(0.5, up_mul(hCellHi, up_sub(advA.hi, advA.lo))),
                                       up_mul(iv_mag(advB), up_mul(hCellHi, logRms)));
                KadvRaw[idx] = 0.5 * (advA.lo + advA.hi);
                KadvErrSq[idx] = up_mul(totStd, totStd);
            } else if (i == M - 1 || j == M - 1) {
                double uH = up_mul(0.5, up_mul(2.0, hCellHi));
                double pref = up_div(up_mul(invPiHi, up_mul(aMagUp, up_mul(iv_mag(f1Iv), up_mul(uH, uH)))), sTh.lo);
                double Lval = iv_log_pos_c11(iv_exact(up_div(piHi, hCellLo))).hi;
                double logRms = up_sqrt(up_add(up_mul(Lval, Lval), up_add(up_mul(3.0, Lval), 3.5)));
                double advStd = up_mul(pref, up_mul(hCellHi, up_add(1.0, up_mul(0.5, logRms))));
                KadvRaw[idx] = 0.0;
                KadvErrSq[idx] = up_mul(advStd, advStd);
            } else {
                Iv a1 = iv_div(iv_mul(iv_mul(cTh, cTh), sPh), sTh);
                Iv bCoeff = iv_mul(invPiIv, iv_mul(aIv, iv_mul(f1Iv,
                    iv_div(iv_mul(iv_mul(cTh, iv_mul(cTh, cTh)), iv_mul(sPh, sPh)),
                           iv_mul(iv_exact(2.0), iv_mul(iv_mul(sTh, sTh), cPh))))));
                Iv sincIv = {dn_sub(1.0, up_div(up_mul(hCellHi, hCellHi), 6.0)), 1.0};
                Iv sinSum = iv_sin_0pi_c11(0.5 * (thLo + phLo), 0.5 * (thHi + phHi));
                Iv hIv = {hCellLo, hCellHi};
                Iv smoothLog = iv_log_pos_c11(iv_div(iv_mul(hIv, sincIv), iv_mul(iv_exact(2.0), sinSum)));
                Iv lMean = (i == j) ? l0Mean : l1Mean;
                double lStd = (i == j) ? l0StdUp : l1StdUp;
                Iv smoothPart = iv_add(iv_mul(invPiIv, iv_mul(aIv, iv_mul(f1Iv, a1))), iv_mul(bCoeff, smoothLog));
                Iv avgIv = iv_add(smoothPart, iv_mul(bCoeff, lMean));
                double totStd = up_add(up_mul(0.5, up_mul(hCellHi, up_sub(avgIv.hi, avgIv.lo))),
                                       up_mul(iv_mag(bCoeff), up_mul(hCellHi, lStd)));
                KadvRaw[idx] = 0.5 * (avgIv.lo + avgIv.hi);
                KadvErrSq[idx] = up_mul(totStd, totStd);
            }
        }

        /* 2d. Near upper: j in [i+2, min(M-1, i+10)] (16 cached subcells, hoisted sign!) */
        int jNearHiEnd = (i + 10 < M - 1) ? (i + 10) : (M - 1);
        for (int j = i + 2; j <= jNearHiEnd; ++j) {
            int off = 9 + j - (i + 2);
            size_t base = ((size_t)i * 18u + (size_t)off) * 16u;
            const Iv* gSub = gc->gAdvSub + base;
            const uint8_t* gSmall = gc->gAdvSubSmall + base;
            Iv subVals[16];
            Iv sumAvg = iv_exact(0.0);
            for (int u = 0; u < 4; ++u) {
                Iv pfu = prefSub[i * 4 + u];
                Iv pfnu = prefNegSinSub[i * 4 + u];
                int ub = u * 4;
                if (pfu.lo >= 0.0) {
                    for (int v = 0; v < 4; ++v) {
                        int q = ub + v;
                        Iv sv = gSmall[q] ? iv_mul_pos_any(gSub[q], pfnu) : iv_mul_pos_any(pfu, gSub[q]);
                        subVals[q] = sv;
                        sumAvg = iv_add(sumAvg, sv);
                    }
                } else if (pfu.hi <= 0.0) {
                    for (int v = 0; v < 4; ++v) {
                        int q = ub + v;
                        Iv sv = gSmall[q] ? iv_mul_pos_any(gSub[q], pfnu) : iv_mul_neg_any(pfu, gSub[q]);
                        subVals[q] = sv;
                        sumAvg = iv_add(sumAvg, sv);
                    }
                } else {
                    for (int v = 0; v < 4; ++v) {
                        int q = ub + v;
                        Iv sv = gSmall[q] ? iv_mul_pos_any(gSub[q], pfnu) : iv_mul(pfu, gSub[q]);
                        subVals[q] = sv;
                        sumAvg = iv_add(sumAvg, sv);
                    }
                }
            }
            Iv avgIv = {0.0625 * sumAvg.lo, 0.0625 * sumAvg.hi};
            double kMid = 0.5 * (avgIv.lo + avgIv.hi);
            double cellErrSq = 0.0;
            for (int q = 0; q < 16; ++q) {
                double dLo = fabs(dn_sub(subVals[q].lo, kMid));
                double dHi = fabs(up_sub(subVals[q].hi, kMid));
                double dm = (dLo > dHi) ? dLo : dHi;
                cellErrSq += dm * dm;
            }
            KadvRaw[rowLd + (size_t)j] = kMid;
            KadvErrSq[rowLd + (size_t)j] = up_mul(subAreaHi, up_mul(cellErrSq, subScaleErr));
        }

        /* 2e. Far upper: j > i + 10 (hoisted row-sign!) */
        if (pfCell.lo >= 0.0) {
            for (int j = i + 11; j < M; ++j) {
                Iv kIv = gSmallRow[j] ? iv_mul_pos_any(gCellRow[j], pfnCell) : iv_mul_pos_any(pfCell, gCellRow[j]);
                double kMid = 0.5 * (kIv.lo + kIv.hi);
                double kWid = up_sub(kIv.hi, kIv.lo);
                KadvRaw[rowLd + (size_t)j] = kMid;
                KadvErrSq[rowLd + (size_t)j] = up_mul(0.25, up_mul(hAreaHi, up_mul(kWid, kWid)));
            }
        } else if (pfCell.hi <= 0.0) {
            for (int j = i + 11; j < M; ++j) {
                Iv kIv = gSmallRow[j] ? iv_mul_pos_any(gCellRow[j], pfnCell) : iv_mul_neg_any(pfCell, gCellRow[j]);
                double kMid = 0.5 * (kIv.lo + kIv.hi);
                double kWid = up_sub(kIv.hi, kIv.lo);
                KadvRaw[rowLd + (size_t)j] = kMid;
                KadvErrSq[rowLd + (size_t)j] = up_mul(0.25, up_mul(hAreaHi, up_mul(kWid, kWid)));
            }
        } else {
            for (int j = i + 11; j < M; ++j) {
                Iv kIv = gSmallRow[j] ? iv_mul_pos_any(gCellRow[j], pfnCell) : iv_mul(pfCell, gCellRow[j]);
                double kMid = 0.5 * (kIv.lo + kIv.hi);
                double kWid = up_sub(kIv.hi, kIv.lo);
                KadvRaw[rowLd + (size_t)j] = kMid;
                KadvErrSq[rowLd + (size_t)j] = up_mul(0.25, up_mul(hAreaHi, up_mul(kWid, kWid)));
            }
        }
    }
    free(ckBuf); free(skBuf); free(rqCellArr);
    free(prefCell); free(prefNegSinCell); free(prefSub); free(prefNegSinSub);

    /* 16x16 cache-tiled symmetrization with padded stride ld (eliminates 4 KiB L1d conflict on M=512!) */
    double hMid = 0.5 * (hCellLo + hCellHi);
    double hRad = up_mul(0.5, up_sub(hCellHi, hCellLo));
    double advErrSqSum = 0.0, strErrSqSum = 0.0;
    const double eps8 = 8.0 * DBL_EPSILON;
    for (int ii = 0; ii < M; ii += 16) {
        int ie = (ii + 16 < M) ? (ii + 16) : M;
        for (int jj = ii; jj < M; jj += 16) {
            int je = (jj + 16 < M) ? (jj + 16) : M;
            for (int i = ii; i < ie; ++i) {
                size_t row = (size_t)i * (size_t)ld;
                int jStart = (jj > i) ? jj : i;
                for (int j = jStart; j < je; ++j) {
                    size_t idx = row + (size_t)j;
                    size_t symIdx = (size_t)j * (size_t)ld + (size_t)i;
                    double kAdvSym = 0.5 * (KadvRaw[idx] + KadvRaw[symIdx]);
                    double kStrVal = KstrRaw[idx];
                    double e0 = hMid * (kAdvSym + kStrVal);
                    double e1 = hMid * kStrVal;
                    if (i == j) { e0 += d0Bin[i]; e1 += d1Bin[i]; }
                    S0mat[idx] = e0;
                    S1mat[idx] = e1;
                    double aSym = fabs(kAdvSym), aStr = fabs(kStrVal);
                    double rnd0 = eps8 * (fabs(e0) + hCellHi * (aSym + aStr));
                    double rnd1 = eps8 * (fabs(e1) + hCellHi * aStr);
                    double hErrAdv = hRad * aSym;
                    double hErrStr = hRad * aStr;
                    double aTerm = rnd0 * rnd0 + hErrAdv * hErrAdv;
                    double sTerm = rnd1 * rnd1 + hErrStr * hErrStr;
                    if (i == j) {
                        advErrSqSum += aTerm + KadvErrSq[idx];
                        strErrSqSum += sTerm + KstrErrSq[idx];
                    } else {
                        S0mat[symIdx] = e0;
                        S1mat[symIdx] = e1;
                        advErrSqSum += 2.0 * aTerm + KadvErrSq[idx] + KadvErrSq[symIdx];
                        strErrSqSum += 2.0 * sTerm + KstrErrSq[idx] + KstrErrSq[symIdx];
                    }
                }
            }
        }
    }
    /* Charge rigorous Higham accumulation + per-term rounding factor once at the end! */
    double totTerms = 4.0 * (double)M * (double)M + 32.0;
    double hsSafe = up_div(1.0 + up_mul(totTerms, 0x1p-52), dn_sub(1.0, up_mul(totTerms, 0x1p-51)));
    double advErrSqTot = up_add(up_mul(advErrSqSum, hsSafe), up_mul(totTerms, DBL_MIN));
    double strErrSqTot = up_add(up_mul(strErrSqSum, hsSafe), up_mul(totTerms, DBL_MIN));
    double hsTail0 = up_add(up_sqrt(advErrSqTot), up_sqrt(strErrSqTot));
    double hsTail1 = up_sqrt(strErrSqTot);

    double core0MinEigLo = -1e300, chol0ErrUp = 1e300;
    double core1MinEigLo = -1e300, chol1ErrUp = 1e300;
    if (!certify_min_eig_cholesky_c11(M, ld, S0mat, globalD0Min, g_cblw_geom.warmV0, &g_cblw_geom.hasWarmV0, &core0MinEigLo, &chol0ErrUp) ||
        !certify_min_eig_cholesky_c11(M, ld, S1mat, globalD1Min, g_cblw_geom.warmV1, &g_cblw_geom.hasWarmV1, &core1MinEigLo, &chol1ErrUp)) {
        goto cleanup;
    }

    double min0 = (core0MinEigLo < globalD0Min) ? core0MinEigLo : globalD0Min;
    double min1 = (core1MinEigLo < globalD1Min) ? core1MinEigLo : globalD1Min;
    double lambda0Lo = dn_sub(min0, hsTail0);
    double lambda1Lo = dn_sub(min1, hsTail1);
    double m10Term3 = up_mul(aMagUp, up_sqrt(m10Term3SqInt));
    double couplingM10Up = up_add(up_add(m10Term1, m10Term2), m10Term3);
    if (!(lambda0Lo > 0.0) || !(lambda1Lo > 0.0)) goto cleanup;

    double m10Safe = (couplingM10Up > 1e-6) ? couplingM10Up : 1e-6;
    double gamma1 = dn_div(dn_mul(lambda0Lo, lambda1Lo), up_mul(m10Safe, m10Safe));
    double lambdaCoercLo = dn_mul(0.5, (lambda0Lo < lambda1Lo) ? lambda0Lo : lambda1Lo);
    double epsResHUp = up_sqrt(up_add(resPhi0SqInt, up_mul(gamma1, resPhi1SqInt)));

    double invSqrt2Up = up_div(1.0, dn_sqrt(2.0));
    double gamma1SqrtLo = dn_sqrt(gamma1);
    double gamma1QuadLo = dn_sqrt(gamma1SqrtLo);
    double uInfUp = up_add(invSqrt2PiUp, up_div(0.5, gamma1QuadLo));
    double vInfUp = up_add(invSqrt2Up, invSqrt2PiUp);
    double wInfUp = up_mul(0.57, up_sqrt(up_add(0.75, up_div(0.25, gamma1SqrtLo))));
    double twoOver3Sqrt3Up = up_div(2.0, dn_mul(3.0, dn_sqrt(3.0)));
    double absA = aMagUp, absAm1 = am1MagUp;
    double cNl1 = up_mul(absA, up_mul(vInfUp, up_div(twoOver3Sqrt3Up, gamma1SqrtLo)));
    double cB = up_add(up_mul(up_add(absAm1, up_mul(0.5, absA)), uInfUp),
                       up_add(up_mul(absA, vInfUp), wInfUp));
    double cNonlinUp = up_add(cNl1, (uInfUp >= cB) ? uInfUp : cB);

    double z1Adapter = up_sub(1.0, lambdaCoercLo);
    double lamEffLo = dn_sub(1.0, z1Adapter);
    double r0 = h->rMin;
    double pAtR0 = 0.0, kappaAtR0 = 0.0;
    double u0BoundUp = up_mul(invSqrt2PiUp, r0);
    ok = (lamEffLo > 0.0) && (z1Adapter < 1.0) && (u0BoundUp < 0.5) &&
         check_radii_poly_c11(epsResHUp, 0.0, z1Adapter, cNonlinUp, r0, &pAtR0, &kappaAtR0);

    /* Weak-norm difference estimate (uniqueness, convergence and continuity in a). For two solutions
     * omega_1, omega_2 of the perturbation equation with ||omega_i||_H <= rho and delta = omega_1 - omega_2,
     *   N(omega_1) - N(omega_2) = a u~_1 delta' + a u~_delta omega_2' - delta (u_1' - u_1'(0)) - omega_2 (u_delta' - u_delta'(0)),
     * and each term is bounded in L^2(phi_0) (no derivative of delta is lost after one integration by parts):
     *   |<a u~_1 delta', delta>|                      <= (|a|/2) (U + 3^{3/4}/sqrt(10)) rho ||delta||^2
     *   |<a u~_delta omega_2', delta>|                <= |a| (1/2 + 1/sqrt(2 pi)) (rho / sqrt(gamma1)) ||delta||^2
     *   |<delta (u_1' - u_1'(0)), delta>|             <= U rho ||delta||^2
     *   |<omega_2 (u_delta' - u_delta'(0)), delta>|   <= (W + 1/sqrt(2 pi)) rho ||delta||^2
     * with U = 1/sqrt(2 pi) + 1/(2 gamma1^{1/4}) >= sup|u' - u'(0)| / ||omega||_H and
     * W = sqrt(3 sqrt(3)/64) / gamma1^{1/4} >= sup|omega| / ||omega||_H. With <L delta, delta>_{phi_0} >= lambda0 ||delta||^2
     * this gives (1/2) d/dtau ||delta||^2 <= -(lambda0 - C_D rho) ||delta||^2: the steady state is unique in
     * B_H(0, rho) for every rho < lambda0 / C_D, and every solution in B_H(0, r0) converges to it. */
    double kappa1Up = up_div(up_sqrt(up_sqrt(27.0)), dn_sqrt(10.0));
    double kappaWUp = up_add(0.5, invSqrt2PiUp);
    double wDiffUp = up_div(up_sqrt(up_div(up_mul(3.0, up_sqrt(3.0)), 64.0)), gamma1QuadLo);
    double cDiffUp = up_add(up_add(up_mul(up_mul(0.5, absA), up_add(uInfUp, kappa1Up)),
                                   up_div(up_mul(absA, kappaWUp), gamma1SqrtLo)),
                            up_add(uInfUp, up_add(wDiffUp, invSqrt2PiUp)));
    double uniqLo = dn_div(lambda0Lo, cDiffUp);
    double convRateLo = dn_sub(lambda0Lo, up_mul(cDiffUp, r0));
    ok = ok && (convRateLo > 0.0) && (r0 < uniqLo);

    if (aRad > 0.0) {
        printf("[C11 VERIFY INVISCID nu=0 INTERVAL] a=%.12f+/-%.2e N=%d M=%d | lam0=%.4f lam1=%.4f lam_c=%.4f chol=%.2e | eps_R=%.3e r0=%.3e p(r0)=%.3e -> %s\n",
               h->paramA, aRad, N, M, lambda0Lo, lambda1Lo, lamEffLo,
               (chol0ErrUp > chol1ErrUp) ? chol0ErrUp : chol1ErrUp,
               epsResHUp, r0, pAtR0, ok ? "PASS" : "FAIL");
    } else {
        printf("[C11 VERIFY INVISCID nu=0] a=%.12f N=%d M=%d | lam0=%.4f lam1=%.4f lam_c=%.4f chol=%.2e | eps_R=%.3e C_NL=%.3f r0=%.3e p(r0)=%.3e -> %s\n",
               h->paramA, N, M, lambda0Lo, lambda1Lo, lamEffLo,
               (chol0ErrUp > chol1ErrUp) ? chol0ErrUp : chol1ErrUp,
               epsResHUp, cNonlinUp, r0, pAtR0, ok ? "PASS" : "FAIL");
    }

    if (ok) {
        /* Certified enclosure of beta*(a) = c_l*(a) / (-c_omega*(a)) for EVERY certified a, recomputed here
         * from the coefficients alone: c_l* = c_l_bar(a) - a*u0, c_omega* = -1 - u0, |u0| <= r0 / sqrt(2 pi). */
        double cLLo = cLMidIv.lo, cLHi = cLMidIv.hi;
        if (aRad > 0.0) {
            double slope = up_mul(aRad, iv_mag(up0Iv));
            cLLo = dn_sub(cLLo, slope);
            cLHi = up_add(cLHi, slope);
        }
        Iv cLFull = {cLLo, cLHi};
        double betaErr = up_div(up_mul(iv_mag(iv_add(aIv, cLFull)), u0BoundUp), dn_sub(1.0, u0BoundUp));
        double betaLo = dn_sub(cLLo, betaErr);
        double betaHi = up_add(cLHi, betaErr);
        printf("[C11 BETA] beta* in [%.6e, %.6e] sign=%s | gamma1=%.6e\n",
               betaLo, betaHi, (betaLo > 0.0) ? "POS" : ((betaHi < 0.0) ? "NEG" : "UNSIGNED"), gamma1);
        printf("[C11 UNIQ] C_D=%.3f | unique in B_H(r) for r < %.3e | L^2(phi_0) convergence rate >= %.4f\n",
               cDiffUp, uniqLo, convRateLo);
        if (g_inviscid_capture) {
            DdIvC11* keep = (DdIvC11*)calloc((size_t)(N + 1), sizeof(DdIvC11));
            if (!keep) { ok = 0; goto cleanup; }
            memcpy(keep, aDd, (size_t)(N + 1) * sizeof(DdIvC11));
            g_inviscid_out.valid = 1;
            g_inviscid_out.N = N;
            g_inviscid_out.aLo = (aRad > 0.0) ? up_sub(h->paramA, aRad) : h->paramA;
            g_inviscid_out.aHi = (aRad > 0.0) ? dn_add(h->paramA, aRad) : h->paramA;
            g_inviscid_out.normPin = h->normPin;
            g_inviscid_out.gamma1 = gamma1;
            g_inviscid_out.r0 = r0;
            g_inviscid_out.uniqLo = uniqLo;
            g_inviscid_out.up0Lo = up0Iv.lo;
            g_inviscid_out.up0Hi = up0Iv.hi;
            g_inviscid_out.betaLo = betaLo;
            g_inviscid_out.betaHi = betaHi;
            g_inviscid_out.aDd = keep;
        }
    }

cleanup:
    trig_free_c11(&pQ); trig_free_c11(&pQT); trig_free_c11(&pQTT);
    trig_free_c11(&pRQ); trig_free_c11(&pW); trig_free_c11(&pUp); trig_free_c11(&pUpT);
    free(kaDd);
    free(S1mat); free(S0mat); free(KstrErrSq); free(KstrRaw); free(KadvErrSq); free(KadvRaw);
    free(cosBinIv); free(qBinIv); free(f1SubIv); free(f1BinIv); free(d1Bin); free(d0Bin);
    free(upTC); free(upC); free(wCos); free(rQCos); free(qttC); free(qtC); free(qCos); free(bCos);
    free(uCoef); free(aCoef); free(rSinDd); free(vSinDd); free(uDd); free(aDd);
    return ok;
}

/* ============================================================================
 * 7. Main Entry Point (Bundle SHA-256 Check + Full Re-Verification + Tamper Test)
 * ============================================================================ */

static int verify_buffer(const uint8_t* buf, size_t sz, int verbose) {
    if (sz < sizeof(Cblw1Header)) {
        if (verbose) fprintf(stderr, "[C11 FAIL] File too small (%zu bytes)\n", sz);
        return 0;
    }
    Cblw1Header h;
    memcpy(&h, buf, sizeof(Cblw1Header));
    if (h.magic != CBLW1_MAGIC || h.version != 1u) {
        if (verbose) fprintf(stderr, "[C11 FAIL] Bad magic/version\n");
        return 0;
    }
    size_t payload = (size_t)h.aBarCount * sizeof(double) +
                     (size_t)h.invACount * sizeof(double) +
                     (size_t)h.cnlpBytes;
    if (sizeof(Cblw1Header) + payload != sz) {
        if (verbose) fprintf(stderr, "[C11 FAIL] Payload size mismatch\n");
        return 0;
    }

    uint8_t digest[32];
    sha256_ctx ctx;
    sha256_init(&ctx);
    sha256_update(&ctx, buf, sizeof(Cblw1Header) - 32u);
    if (payload > 0) sha256_update(&ctx, buf + sizeof(Cblw1Header), payload);
    sha256_final(&ctx, digest);
    if (memcmp(digest, h.payloadSha256, 32u) != 0) {
        if (verbose) fprintf(stderr, "[C11 FAIL] SHA-256 integrity check FAILED (tampered bundle)\n");
        return 0;
    }

    /* Uncompromising mathematical honesty gate: refuse uncertified bundles! */
    if ((h.flags & 1u) == 0u || h.refusal != 0u) {
        if (verbose) fprintf(stderr, "[C11 REFUSE] Bundle is NOT certified (flags=0x%x, refusal=%u)\n", h.flags, h.refusal);
        return 0;
    }

    const double* aBar = (const double*)(buf + sizeof(Cblw1Header));
    const double* invA = aBar + h.aBarCount;

    if (h.pdeKind == 0u) return verify_degregorio_1d_c11(&h, aBar, invA);
    if (h.pdeKind == 1u) return verify_boussinesq_2d_c11(&h, aBar, invA);
    if (h.pdeKind == 3u) return verify_leray_3d_c11(&h, aBar, invA);
    if (h.pdeKind == 4u) return verify_inviscid_gclm_1d_c11(&h, aBar, verbose);

    if (verbose) fprintf(stderr, "[C11 REFUSE] PDE kind %u does not admit full C11 tail closure\n", h.pdeKind);
    return 0;
}

/* ============================================================================
 * 8. Branch Gluing, Critical-Threshold IVT and Continuous-Chain Referee Modes
 * ============================================================================ */

static uint8_t* read_bundle_c11(const char* path, size_t* outLen) {
    *outLen = 0;
    FILE* f = fopen(path, "rb");
    if (!f) return NULL;
    fseek(f, 0, SEEK_END);
    long len = ftell(f);
    fseek(f, 0, SEEK_SET);
    if (len <= 0) { fclose(f); return NULL; }
    uint8_t* buf = (uint8_t*)malloc((size_t)len);
    if (!buf || fread(buf, 1, (size_t)len, f) != (size_t)len) {
        fclose(f); free(buf); return NULL;
    }
    fclose(f);
    *outLen = (size_t)len;
    return buf;
}

/* Fully re-verifies one pure-inviscid bundle and hands back what it proves (caller frees out->aDd). */
static int load_and_verify_c11(const char* path, InviscidC11Result* out) {
    memset(out, 0, sizeof(*out));
    size_t len = 0;
    uint8_t* buf = read_bundle_c11(path, &len);
    if (!buf) {
        fprintf(stderr, "[C11 FAIL] Cannot read %s\n", path);
        return 0;
    }
    free(g_inviscid_out.aDd);
    memset(&g_inviscid_out, 0, sizeof(g_inviscid_out));
    g_inviscid_capture = 1;
    int ok = verify_buffer(buf, len, 1);
    g_inviscid_capture = 0;
    free(buf);
    if (ok && g_inviscid_out.valid) {
        *out = g_inviscid_out;
        memset(&g_inviscid_out, 0, sizeof(g_inviscid_out));
        return 1;
    }
    fprintf(stderr, "[C11 FAIL] %s is not a certified pure-inviscid gCLM bundle\n", path);
    return 0;
}

/* Proves that two certificates describe the SAME self-similar solution at every common parameter a,
 * hence the same beta*.
 *
 * Each certificate fixes the two scaling symmetries of the steady equation by Omega_theta(0) = gamma0
 * and c_omega + U'(0) = U_bar'(0) - 1. The second condition depends on the approximate profile, so the
 * exact solutions of two certificates differ by the exact symmetry
 *     Omega -> mu * Omega(xi / mu),  (c_omega, c_l) -> mu * (c_omega, c_l),  mu = (U_host'(0) - 1) / (U_sol'(0) - 1),
 * which keeps Omega_theta(0), maps steady states to steady states and leaves beta = c_l / (-c_omega)
 * unchanged. Write Omega_sol* = Omega_sol + omega*, ||omega*||_{H_sol} <= r0_sol. The rescaled solution is a
 * steady state of host's system and its distance from Omega_host is at most
 *     ||Omega_sol - Omega_host||                                         (exact Parseval, both pins exact)
 *   + |mu - 1| * m^2 * ||(1 - xi d/dxi) Omega_sol||                      (d/ds [s f(xi/s)] = ((1 - xi d/dxi) f)(xi/s))
 *   + m^3 * sqrt(max(1, gamma1_host / gamma1_sol)) * r0_sol              (dilation of omega*, norm conversion)
 * in host's norm, where m = max(mu, 1/mu) and dilation by s has H-norm at most max(s, s^-3)^(1/2) <= m^2.
 * If that is below host's uniqueness radius, the rescaled solution IS host's solution. */
static int glue_inviscid_c11(const InviscidC11Result* sol, const InviscidC11Result* host, double* outRatio) {
    *outRatio = 1e300;
    if (!sol->valid || !host->valid || !sol->aDd || !host->aDd) return 0;
    if (!(sol->normPin == host->normPin)) return 0;
    double ovLo = (sol->aLo > host->aLo) ? sol->aLo : host->aLo;
    double ovHi = (sol->aHi < host->aHi) ? sol->aHi : host->aHi;
    if (!(ovLo <= ovHi)) return 0;
    if (!(sol->gamma1 > 0.0) || !(host->gamma1 > 0.0) || !(host->uniqLo > 0.0)) return 0;
    if (!(host->r0 < host->uniqLo)) return 0;

    Iv numIv = {dn_sub(host->up0Lo, 1.0), up_sub(host->up0Hi, 1.0)};
    Iv denIv = {dn_sub(sol->up0Lo, 1.0), up_sub(sol->up0Hi, 1.0)};
    if (!(numIv.lo > 0.0) || !(denIv.lo > 0.0)) return 0;
    double muLo = dn_div(numIv.lo, denIv.hi);
    double muHi = up_div(numIv.hi, denIv.lo);
    double muDev = fmax(fabs(dn_sub(muLo, 1.0)), fabs(up_sub(muHi, 1.0)));
    double mUp = fmax(muHi, up_div(1.0, muLo));
    double m2Up = up_mul(mUp, mUp);
    double m3Up = up_mul(m2Up, mUp);

    int N = (sol->N > host->N) ? sol->N : host->N;
    DdIvC11* d = (DdIvC11*)calloc((size_t)(N + 1), sizeof(DdIvC11));
    if (!d) return 0;
    for (int k = 1; k <= N; ++k) {
        DdIvC11 x = (k <= sol->N) ? sol->aDd[k] : ddiv_exact_c11(0.0);
        DdIvC11 y = (k <= host->N) ? host->aDd[k] : ddiv_exact_c11(0.0);
        d[k] = ddiv_sub_c11(x, y);
    }
    Iv piIv = {3.14159265358979311600, 3.14159265358979356009};
    double l2Up = 0.0, h1Up = 0.0;
    int ok = parseval_norms_dd_c11(N, d, piIv, &l2Up, &h1Up);
    free(d);
    if (!ok) return 0;

    double gMax = (sol->gamma1 > host->gamma1) ? sol->gamma1 : host->gamma1;
    double dist = up_sqrt(up_add(up_mul(l2Up, l2Up), up_mul(gMax, up_mul(h1Up, h1Up))));

    /* Psi = (1 - xi d/dxi) Omega_sol = Omega_sol - sin(theta) * dOmega_sol/dtheta, an odd sine polynomial of
     * degree N_sol + 1 with Psi_theta(0) = 0 identically: psi_j = a_j - (j-1)/2 a_{j-1} + (j+1)/2 a_{j+1}. */
    int NP = sol->N + 1;
    DdIvC11* psi = (DdIvC11*)calloc((size_t)(NP + 1), sizeof(DdIvC11));
    if (!psi) return 0;
    for (int j = 1; j <= NP; ++j) {
        DdIvC11 acc = (j <= sol->N) ? sol->aDd[j] : ddiv_exact_c11(0.0);
        if (j >= 2) acc = ddiv_sub_c11(acc, ddiv_muld_c11(sol->aDd[j - 1], 0.5 * (double)(j - 1)));
        if (j + 1 <= sol->N) acc = ddiv_add_c11(acc, ddiv_muld_c11(sol->aDd[j + 1], 0.5 * (double)(j + 1)));
        psi[j] = acc;
    }
    double psiL2Up = 0.0, psiH1Up = 0.0;
    ok = parseval_norms_dd_c11(NP, psi, piIv, &psiL2Up, &psiH1Up);
    free(psi);
    if (!ok) return 0;
    double psiH = up_sqrt(up_add(up_mul(psiL2Up, psiL2Up), up_mul(gMax, up_mul(psiH1Up, psiH1Up))));

    double gRatio = up_div(host->gamma1, sol->gamma1);
    double scale = (gRatio > 1.0) ? up_sqrt(gRatio) : 1.0;
    double need = up_add(up_add(dist, up_mul(up_mul(muDev, m2Up), psiH)),
                         up_mul(up_mul(m3Up, scale), sol->r0));
    *outRatio = up_div(need, host->uniqLo);
    return need < host->uniqLo;
}

/* --ivt <focusing.cblw1> <bridge.cblw1> <expanding.cblw1>
 * Re-verifies all three bundles, then checks every hypothesis of the Intermediate Value Theorem:
 * beta* > 0 on the first, beta* < 0 on the last, the bridge certifies one continuous branch over
 * the whole gap, and both outer solutions are glued onto that branch. */
static int run_ivt_c11(int argc, char** argv) {
    if (argc != 5) {
        fprintf(stderr, "Usage: %s --ivt <focusing.cblw1> <bridge.cblw1> <expanding.cblw1>\n", argv[0]);
        return 2;
    }
    g_cblw_multi_mode = 1;
    InviscidC11Result lo, br, hi;
    memset(&lo, 0, sizeof(lo)); memset(&br, 0, sizeof(br)); memset(&hi, 0, sizeof(hi));
    int ok = load_and_verify_c11(argv[2], &lo);
    ok = ok && load_and_verify_c11(argv[3], &br);
    ok = ok && load_and_verify_c11(argv[4], &hi);
    double ratioLo = 1e300, ratioHi = 1e300;
    int signOk = ok && (lo.betaLo > 0.0) && (hi.betaHi < 0.0);
    int orderOk = ok && (lo.aHi < hi.aLo);
    int coverOk = ok && (br.aLo <= lo.aLo) && (hi.aHi <= br.aHi);
    int glueLo = ok && glue_inviscid_c11(&lo, &br, &ratioLo);
    int glueHi = ok && glue_inviscid_c11(&hi, &br, &ratioHi);
    int pass = signOk && orderOk && coverOk && glueLo && glueHi;
    if (ok) {
        printf("[C11 IVT] beta*(%.17g) in [%.6e, %.6e] | beta*(%.17g) in [%.6e, %.6e]\n",
               lo.aHi, lo.betaLo, lo.betaHi, hi.aLo, hi.betaLo, hi.betaHi);
        printf("[C11 IVT] bridge certifies a in [%.17g, %.17g] | sign=%s order=%s cover=%s glue_lo=%.3e glue_hi=%.3e (need < 1)\n",
               br.aLo, br.aHi, signOk ? "ok" : "FAIL", orderOk ? "ok" : "FAIL", coverOk ? "ok" : "FAIL",
               ratioLo, ratioHi);
    }
    if (pass) {
        printf("[C11 IVT] PASS: beta*(a_c) = 0 for some a_c in (%.17g, %.17g), width %.3e\n",
               lo.aHi, hi.aLo, hi.aLo - lo.aHi);
    } else {
        printf("[C11 IVT] FAIL\n");
    }
    free(lo.aDd); free(br.aDd); free(hi.aDd);
    return pass ? 0 : 1;
}

/* --chain <patch_1.cblw1> ... <patch_n.cblw1>
 * Re-verifies every patch and glues each one to its predecessor. Consecutive patches must share a
 * parameter, so the union of their intervals is one interval carrying one continuous branch. */
static int run_chain_c11(int argc, char** argv) {
    if (argc < 4) {
        fprintf(stderr, "Usage: %s --chain <patch_1.cblw1> <patch_2.cblw1> [...]\n", argv[0]);
        return 2;
    }
    g_cblw_multi_mode = 1;
    struct timespec tc0, tc1;
    timespec_get(&tc0, TIME_UTC);
    InviscidC11Result prev, cur;
    memset(&prev, 0, sizeof(prev)); memset(&cur, 0, sizeof(cur));
    int patches = 0, glued = 0, pass = 1;
    double coverLo = 1e300, coverHi = -1e300, maxRatio = 0.0, minRMax = 1e300, maxR0 = 0.0;
    double betaMin = 1e300, betaMax = -1e300;
    for (int i = 2; i < argc && pass; ++i) {
        if (!load_and_verify_c11(argv[i], &cur)) { pass = 0; break; }
        if (patches > 0) {
            double r1 = 1e300, r2 = 1e300;
            int g = glue_inviscid_c11(&cur, &prev, &r1);
            if (!g) { g = glue_inviscid_c11(&prev, &cur, &r2); r1 = r2; }
            if (!g) {
                fprintf(stderr, "[C11 FAIL] %s does not glue to %s (ratio %.3e)\n", argv[i], argv[i - 1], r1);
                pass = 0;
            } else {
                glued++;
                if (r1 > maxRatio) maxRatio = r1;
            }
        }
        patches++;
        if (cur.aLo < coverLo) coverLo = cur.aLo;
        if (cur.aHi > coverHi) coverHi = cur.aHi;
        if (cur.uniqLo < minRMax) minRMax = cur.uniqLo;
        if (cur.r0 > maxR0) maxR0 = cur.r0;
        if (cur.betaLo < betaMin) betaMin = cur.betaLo;
        if (cur.betaHi > betaMax) betaMax = cur.betaHi;
        free(prev.aDd);
        prev = cur;
        memset(&cur, 0, sizeof(cur));
    }
    free(prev.aDd); free(cur.aDd);
    timespec_get(&tc1, TIME_UTC);
    double chainSec = (double)(tc1.tv_sec - tc0.tv_sec) + 1e-9 * (double)(tc1.tv_nsec - tc0.tv_nsec);
    pass = pass && (patches == argc - 2) && (glued == patches - 1);
    printf("[C11 CHAIN] patches=%d/%d glued=%d/%d | a in [%.17g, %.17g] | max_glue_ratio=%.4f min_r_uniq=%.3e max_r0=%.3e | beta* in [%.6e, %.6e] (%.3fs) -> %s\n",
           patches, argc - 2, glued, (patches > 0) ? (patches - 1) : 0, coverLo, coverHi,
           maxRatio, minRMax, maxR0, betaMin, betaMax, chainSec, pass ? "PASS" : "FAIL");
    return pass ? 0 : 1;
}

int main(int argc, char** argv) {
    if (!verify_ieee754_c11()) {
        fprintf(stderr, "[C11 FAIL] IEEE-754 binary64 self-test failed\n");
        return 2;
    }
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <bundle.cblw1> [--tamper-test] [--expect-beta pos|neg]\n"
                        "       %s --ivt <focusing.cblw1> <bridge.cblw1> <expanding.cblw1>\n"
                        "       %s --chain <patch_1.cblw1> <patch_2.cblw1> [...]\n",
                argv[0], argv[0], argv[0]);
        return 2;
    }
    if (strcmp(argv[1], "--ivt") == 0) return run_ivt_c11(argc, argv);
    if (strcmp(argv[1], "--chain") == 0) return run_chain_c11(argc, argv);
    const char* path = argv[1];
    int tamperTest = 0;
    int expectBeta = 0; /* +1: certified beta* > 0, -1: certified beta* < 0 */
    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "--tamper-test") == 0) tamperTest = 1;
        else if (strcmp(argv[i], "--expect-beta") == 0 && i + 1 < argc) {
            ++i;
            expectBeta = (strcmp(argv[i], "pos") == 0) ? 1 : ((strcmp(argv[i], "neg") == 0) ? -1 : 0);
            if (expectBeta == 0) {
                fprintf(stderr, "[C11 FAIL] --expect-beta takes pos or neg\n");
                return 2;
            }
        }
    }

    FILE* f = fopen(path, "rb");
    if (!f) {
        fprintf(stderr, "[C11 FAIL] Cannot open %s\n", path);
        return 1;
    }
    fseek(f, 0, SEEK_END);
    long len = ftell(f);
    fseek(f, 0, SEEK_SET);
    if (len <= 0) { fclose(f); return 1; }
    uint8_t* buf = (uint8_t*)malloc((size_t)len);
    if (!buf || fread(buf, 1, (size_t)len, f) != (size_t)len) {
        fclose(f); free(buf); return 1;
    }
    fclose(f);

    struct timespec t0, t1;
    timespec_get(&t0, TIME_UTC);
    g_inviscid_capture = (expectBeta != 0);
    int ok = verify_buffer(buf, (size_t)len, 1);
    g_inviscid_capture = 0;
    timespec_get(&t1, TIME_UTC);
    double ms = ((double)(t1.tv_sec - t0.tv_sec) * 1e3) + ((double)(t1.tv_nsec - t0.tv_nsec) * 1e-6);
    printf("[C11 TIMING] %s verified in %.3f ms\n", path, ms);

    if (ok && expectBeta != 0) {
        int signOk = g_inviscid_out.valid &&
                     ((expectBeta > 0) ? (g_inviscid_out.betaLo > 0.0) : (g_inviscid_out.betaHi < 0.0));
        printf("[C11 BETA SIGN] expected %s -> %s\n", (expectBeta > 0) ? "beta* > 0" : "beta* < 0",
               signOk ? "PASS" : "FAIL");
        if (!signOk) ok = 0;
    }
    free(g_inviscid_out.aDd);
    memset(&g_inviscid_out, 0, sizeof(g_inviscid_out));

    if (ok && tamperTest) {
        /* 1. Raw SHA-256 bit flip test */
        uint8_t* tam = (uint8_t*)malloc((size_t)len);
        memcpy(tam, buf, (size_t)len);
        tam[sizeof(Cblw1Header)] ^= 0x01u;
        int shaRejected = !verify_buffer(tam, (size_t)len, 0);

        /* 2. Re-hashed mathematical perturbation test (corrupt aBar[0] by +0.5 and re-sign SHA-256!) */
        memcpy(tam, buf, (size_t)len);
        Cblw1Header th;
        memcpy(&th, tam, sizeof(Cblw1Header));
        double* ta = (double*)(tam + sizeof(Cblw1Header));
        if (th.aBarCount > 0) ta[0] += 0.5;
        size_t payload = (size_t)len - sizeof(Cblw1Header);
        sha256_ctx ctx;
        sha256_init(&ctx);
        sha256_update(&ctx, tam, sizeof(Cblw1Header) - 32u);
        sha256_update(&ctx, tam + sizeof(Cblw1Header), payload);
        sha256_final(&ctx, tam + (sizeof(Cblw1Header) - 32u));
        int mathRejected = !verify_buffer(tam, (size_t)len, 0);
        free(tam);

        printf("[C11 TAMPER] sha256_tamper_rejected=%s math_rehashed_tamper_rejected=%s\n",
               shaRejected ? "PASS" : "FAIL", mathRejected ? "PASS" : "FAIL");
        if (!shaRejected || !mathRejected) ok = 0;
    }

    free(buf);
    return ok ? 0 : 1;
}
