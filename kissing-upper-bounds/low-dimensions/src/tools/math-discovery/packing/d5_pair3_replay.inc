/* Exact integer outward-interval replay of global even-degree-10 pair-averaged
   coupled 3-cycle certificates for N = 41 at exact cutoff 1/2. Zero floats.

   Each certificate gives nonnegative integer weights c[0..4] for the normalized
   5D zonal harmonics P_2^(5), P_4^(5), P_6^(5), P_8^(5), P_10^(5), nonnegative
   cycle-mean multipliers lam[0..2], optional quartic scale qsc (0 when mask=7),
   and bitmask mask in 0..7 (bit g = 1 marks cycle g bounded via base/weak).
   Coefficients are scaled by D5P3_CS = 100000; evaluation uses D5P3_E = 10^8.
   Second-derivative remainder uses |P_k^(5)''(t)| <= (k-1)*k*(k+3)*(k+4)/24
   and |q''(t)| < 16 on [-1, 1]. Adjacent cycle edge cosines (x, y) satisfy
   arccos(x) + arccos(y) >= pi/3 => y <= M(x) = (x + sqrt(3*(1 - x^2))) / 2. */
#ifndef D5_PAIR3_REPLAY_H
#define D5_PAIR3_REPLAY_H

#define D5P3_CS   INT64_C(100000)
#define D5P3_E    INT64_C(100000000)
#define D5P3_R    1024
#define D5P3_RNON 8192
#define D5P3_LMIN 500
#define D5P3_LSPAN 368

#include "d5_pair3_coefficients.inc"

#include "../../../libs/cnc-conic/include/cnc/conic/packing/Dim5CycleTriples.h"
static int64_t d5p3_mate_up(int64_t x) {
    const int64_t E = D5P3_E;
    if (x >= E) return E;
    int64_t m = d5f_ce(x + d5p3_sqrt_up(3 * (E * E - x * x)), 2);
    return m > E ? E : m;
}
static int64_t d5p3_eval_up(const int c[5], int64_t qg, int64_t lam, int64_t mc, int64_t x) {
    const int64_t E = D5P3_E, CS = D5P3_CS;
    int64_t out = 0;
    if (qg > 0) {
        int64_t z0 = x * x / E, z1 = d5f_ce(x * x, E);
        int64_t qhi = d5f_ce(4 * d5f_ce(z1 * z1, E) - z0, 3);
        out += d5f_ce(qg * qhi, CS);
    }
    if (lam > 0) out += d5f_ce(lam * (mc - x), CS);
    int64_t oldl = E, oldu = E, l = x, u = x;
    for (int k = 1; k <= 10; ++k) {
        if ((k & 1) == 0 && c[k / 2 - 1] > 0) out += d5f_ce((int64_t)c[k / 2 - 1] * u, CS);
        if (k < 10) {
            int64_t xl = d5f_fl(d5f_mn(x * l, x * u), E);
            int64_t xu = d5f_ce(d5f_mx(x * l, x * u), E);
            int64_t v = d5f_fl((2 * k + 3) * xl - k * oldu, k + 3);
            int64_t w = d5f_ce((2 * k + 3) * xu - k * oldl, k + 3);
            oldl = l; oldu = u;
            l = d5f_mx(v, -E); u = d5f_mn(w, E);
        }
    }
    return out;
}
static int64_t d5p3_dd_scaled(const int c[5], int64_t qg) {
    static const int64_t d2[5] = {3, 28, 113, 308, 683};
    int64_t s = 16 * qg;
    for (int i = 0; i < 5; ++i) s += d2[i] * c[i];
    return s;
}
static int64_t d5p3_rem(int64_t dd, int64_t dx) {
    int64_t m2 = d5f_ce(dd, D5P3_CS);
    return d5f_ce(m2 * dx * dx, 8 * D5P3_E);
}

typedef struct {
    int64_t unon[d5p3_num_certs];
    int64_t f1[d5p3_num_certs];
    int64_t mean[42];
    const int *baseBound;
    int harmCnt[42], harmMin[42][12], harmStrong[42][12];
    int64_t *cache; /* [ci][g][nIdx 0..18][lmilli - 500] */
    int valid;
} D5fPair3Ctx;

static void d5p3_add_harm(D5fPair3Ctx *ctx, int n, int minM, int strong) {
    if (n < 5 || n > 41 || ctx->harmCnt[n] >= 12) return;
    int k = ctx->harmCnt[n]++;
    ctx->harmMin[n][k] = minM;
    ctx->harmStrong[n][k] = strong;
}

static int d5p3_init(D5fPair3Ctx *ctx, const int *baseBound) {
    const int64_t E = D5P3_E, CS = D5P3_CS;
    ctx->baseBound = baseBound;
    ctx->valid = 0;
    for (int n = 0; n < 42; ++n) {
        ctx->harmCnt[n] = 0;
        ctx->mean[n] = 0;
    }
    /* Verify ceil((k-1)*k*(k+3)*(k+4)/24) upper bounds for k = 2,4,6,8,10. */
    {
        static const int ks[5] = {2, 4, 6, 8, 10};
        static const int d2[5] = {3, 28, 113, 308, 683};
        for (int i = 0; i < 5; ++i) {
            int k = ks[i];
            if ((k - 1) * k * (k + 3) * (k + 4) > 24 * d2[i]) return 0;
        }
    }
    for (int n = 5; n <= 41; n += 2) ctx->mean[n] = (int64_t)d5f_exact_mean(n) * (E / d5f_scale);
    for (int ci = 0; ci < d5p3_num_certs; ++ci) {
        const D5fPair3Cert *ct = &d5p3_certs[ci];
        if (ct->mask < 0 || ct->mask > 7 || ct->qsc < 0 || ct->qsc > CS) return 0;
        int64_t f1 = 0;
        for (int i = 0; i < 5; ++i) {
            if (ct->c[i] < 0 || ct->c[i] > CS) return 0;
            f1 += (int64_t)ct->c[i] * (E / CS);
        }
        for (int g = 0; g < 3; ++g) if (ct->lam[g] < 0 || ct->lam[g] > CS) return 0;
        ctx->f1[ci] = f1;
        int64_t dx = d5f_ce(E / 2, D5P3_RNON);
        int64_t rem = d5p3_rem(d5p3_dd_scaled(ct->c, 0), dx);
        int64_t best = INT64_MIN;
        for (int j = 0; j <= D5P3_RNON; ++j) {
            int64_t x = (int64_t)j * dx;
            if (x > E / 2) x = E / 2;
            int64_t y = d5p3_eval_up(ct->c, 0, 0, 0, x);
            if (y > best) best = y;
        }
        ctx->unon[ci] = best + rem;
    }
    size_t ncap = (size_t)d5p3_num_certs * 3u * 19u * (size_t)D5P3_LSPAN;
    ctx->cache = (int64_t *)malloc(ncap * sizeof(int64_t));
    if (!ctx->cache) return 0;
    for (size_t i = 0; i < ncap; ++i) ctx->cache[i] = INT64_MIN;
    ctx->valid = 1;
    return 1;
}
static void d5p3_free(D5fPair3Ctx *ctx) {
    free(ctx->cache);
    ctx->cache = 0;
    ctx->valid = 0;
}

static int64_t d5p3_cycle_ub_cached(const D5fPair3Ctx *ctx, int ci, int g, int n, int lmilli) {
    const D5fPair3Cert *ct = &d5p3_certs[ci];
    int nIdx = ct->lam[g] > 0 ? (n - 5) / 2 : 0;
    size_t slot = (((size_t)ci * 3u + (size_t)g) * 19u + (size_t)nIdx) * (size_t)D5P3_LSPAN +
                  (size_t)(lmilli - D5P3_LMIN);
    if (ctx->cache[slot] != INT64_MIN) return ctx->cache[slot];
    const int64_t E = D5P3_E;
    int64_t m = (int64_t)lmilli * (E / 1000);
    if (m > E) m = E;
    int64_t M = d5p3_mate_up(m);
    if (M < m) M = m;
    int64_t qg = ((ct->mask >> g) & 1) ? 0 : (int64_t)ct->qsc;
    int64_t lam = (int64_t)ct->lam[g];
    int64_t mc = ctx->mean[n];
    int64_t dx = M > m ? d5f_ce(M - m, D5P3_R) : 1;
    int64_t rem = M > m ? d5p3_rem(d5p3_dd_scaled(ct->c, qg), dx) : 0;
    int64_t pt[D5P3_R + 1], pref[D5P3_R];
    for (int i = 0; i <= D5P3_R; ++i) {
        int64_t x = m + (int64_t)i * dx;
        if (x > E) x = E;
        pt[i] = d5p3_eval_up(ct->c, qg, lam, mc, x);
    }
    for (int i = 0; i < D5P3_R; ++i) {
        int64_t b = d5f_mx(pt[i], pt[i + 1]) + rem;
        pref[i] = (i == 0 || b > pref[i - 1]) ? b : pref[i - 1];
    }
    int64_t best = INT64_MIN;
    for (int i = 0; i < D5P3_R; ++i) {
        int64_t xi = m + (int64_t)i * dx;
        if (xi > M) break;
        int64_t yhi = d5p3_mate_up(xi);
        if (yhi > M) yhi = M;
        int j = (yhi > m) ? (int)((yhi - m) / dx) : 0;
        if (j >= D5P3_R) j = D5P3_R - 1;
        while (j + 1 < D5P3_R && m + (int64_t)(j + 1) * dx < yhi) ++j;
        int64_t bi = d5f_mx(pt[i], pt[i + 1]) + rem;
        int64_t av = d5f_ce(bi + pref[j], 2);
        if (av > best) best = av;
    }
    ctx->cache[slot] = best;
    return best;
}

/* Cutting the minimum edge leaves an even number of edges. Pair them
   consecutively. The exact same mean multiplier applies to the unpaired
   edge as to the matched ones, so its linear term cancels in the sum. */
static int64_t d5p3_odd_sum(const D5fPair3Ctx *ctx,int ci,int g,int n,int l,int u) {
    const D5fPair3Cert *ct=&d5p3_certs[ci];
    int64_t pair=d5p3_cycle_ub_cached(ctx,ci,g,n,l);
    int64_t qg=((ct->mask>>g)&1)?0:ct->qsc;
    int64_t a=l*(D5P3_E/1000), b=u*(D5P3_E/1000);
    int64_t va=d5p3_eval_up(ct->c,qg,ct->lam[g],ctx->mean[n],a);
    int64_t vb=d5p3_eval_up(ct->c,qg,ct->lam[g],ctx->mean[n],b);
    int64_t edge=d5f_mx(va,vb)+d5p3_rem(d5p3_dd_scaled(ct->c,qg),b-a);
    return (n-1)*pair+d5f_mn(pair,edge);
}
static int d5p3_try_cert(const D5fPair3Ctx *ctx, int ci, int p, const int ns[3],
                         const int ls[3], const int us[3], const int bg[3], const int perm[3]) {
    const D5fPair3Cert *ct = &d5p3_certs[ci];
    const int64_t E = D5P3_E, CS = D5P3_CS, S = d5f_scale;
    int mU = ns[0] + ns[1] + ns[2];
    int64_t V = (41 + 2 * p) * ctx->f1[ci] + (41 * 40 - 2 * p - 2 * mU) * ctx->unon[ci];
    for (int g = 0; g < 3; ++g) {
        int idx = perm[g];
        V += 2 * d5p3_odd_sum(ctx, ci, g, ns[idx], ls[idx], us[idx]);
    }
    if (ct->mask == 7 || ct->qsc == 0) return V < 0;
    int64_t nAct = 0, wRest = 0;
    for (int g = 0; g < 3; ++g) {
        int idx = perm[g];
        if ((ct->mask >> g) & 1) wRest += bg[idx];
        else nAct += ns[idx];
    }
    int64_t need = (21 - p) * S - wRest;
    if (need <= 0) return 1;
    int64_t qn = (int64_t)ct->qsc * (E / CS) * nAct;
    int64_t den = qn + V;
    if (den <= 0) return 1;
    int64_t cap = (int64_t)ct->qsc * nAct * nAct * (S / 100);
    int64_t denUp = d5f_ce(den, (E / CS) * 100);
    return denUp <= 0 || cap > need * denUp;
}

static int d5p3_weak_milli(int n, int umilli) {
    const int S = d5f_scale;
    return (n - 3) * S / 2 + (int)(2LL * S * S / (S + d5f_qup(umilli * 100)));
}

static int d5p3_box(const D5fPair3Ctx *ctx, int p, const int ns[3],
                    const int l[3], const int u[3], int *nodes) {
    static const int perms[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    if (++(*nodes) > 2400) return 0;
    int bg[3];
    for (int g = 0; g < 3; ++g) {
        int w = d5p3_weak_milli(ns[g], u[g]);
        int b = ctx->baseBound[ns[g]];
        for (int hk = 0; hk < ctx->harmCnt[ns[g]]; ++hk) {
            if (l[g] >= ctx->harmMin[ns[g]][hk] && ctx->harmStrong[ns[g]][hk] > b) b = ctx->harmStrong[ns[g]][hk];
        }
        bg[g] = w > b ? w : b;
    }
    if ((int64_t)p * d5f_scale + bg[0] + bg[1] + bg[2] > 21LL * d5f_scale) return 1;
    for (int ci = 0; ci < d5p3_num_certs; ++ci) {
        int pcnt = (d5p3_certs[ci].lam[0] == d5p3_certs[ci].lam[1] &&
                    d5p3_certs[ci].lam[1] == d5p3_certs[ci].lam[2] &&
                    (d5p3_certs[ci].mask == 0 || d5p3_certs[ci].mask == 7)) ? 1 : 6;
        for (int pi = 0; pi < pcnt; ++pi) {
            if (d5p3_try_cert(ctx, ci, p, ns, l, u, bg, perms[pi])) return 1;
        }
    }
    int pick = 0, wide = u[0] - l[0];
    for (int g = 1; g < 3; ++g) if (u[g] - l[g] > wide) { wide = u[g] - l[g]; pick = g; }
    if (wide <= 2) return 0;
    int mid = (l[pick] + u[pick]) / 2;
    int l1[3] = {l[0], l[1], l[2]}, u1[3] = {u[0], u[1], u[2]};
    int l2[3] = {l[0], l[1], l[2]}, u2[3] = {u[0], u[1], u[2]};
    u1[pick] = mid; l2[pick] = mid;
    return d5p3_box(ctx, p, ns, l1, u1, nodes) && d5p3_box(ctx, p, ns, l2, u2, nodes);
}

static int d5p3_exclude_triple(const D5fPair3Ctx *ctx, int p, const int ns[3], int *nodes) {
    if (!ctx->valid) return 0;
    int l[3] = {D5P3_LMIN, D5P3_LMIN, D5P3_LMIN}, u[3] = {867, 867, 867};
    *nodes = 0;
    return d5p3_box(ctx, p, ns, l, u, nodes);
}
/* Single-cycle degree-10 min-edge cap: certifies min_{e in C_n} (-x_e.y_e) < h/1000
   for p antipodal pairs + one odd cycle C_n (2p + n = 41), raising A(C_n) to weak(h). */
static int d5p3_single_min_cap(const D5fPair3Ctx *ctx, int p, int n) {
    int mU = n;
    for (int h = D5P3_LMIN; h <= 866; ++h) {
        int64_t V = (41 + 2 * p) * ctx->f1[0] + (41 * 40 - 2 * p - 2 * mU) * ctx->unon[0] +
                    2 * n * d5p3_cycle_ub_cached(ctx, 0, 0, n, h);
        if (V < 0) return h;
    }
    return 867;
}
static int d5p3_tamper_controls(void) {
    /* Confirm stripping P_10^(5) (c[4]=0) disables the degree-10 exclusion of 13+13+15. */
    int base[42]={0};
    for (int n = 5; n <= 41; n += 2) base[n] = n * d5f_scale / 2 + 6152;
    D5fPair3Ctx ctx = {0};
    if (!d5p3_init(&ctx, base)) return 1;
    const int ns[3] = {13, 13, 15}, ls[3] = {745, 745, 745}, bg[3] = {656152, 656152, 756152}, perm[3] = {0, 1, 2};
    int realHit = d5p3_try_cert(&ctx, 0, 0, ns, ls, ls, bg, perm);
    /* Verify direct degree-4-only polynomial (c[4] zeroed) does NOT refute ls={745,745,745}. */
    int cNo10[5] = {88449, 100000, 0, 0, 0};
    const int64_t E = D5P3_E, CS = D5P3_CS;
    int64_t f1 = (int64_t)(cNo10[0] + cNo10[1]) * (E / CS);
    int64_t dx = d5f_ce(E / 2, D5P3_RNON), rem = d5p3_rem(d5p3_dd_scaled(cNo10, 0), dx);
    int64_t unon = INT64_MIN;
    for (int j = 0; j <= D5P3_RNON; ++j) {
        int64_t x = (int64_t)j * dx; if (x > E / 2) x = E / 2;
        int64_t y = d5p3_eval_up(cNo10, 0, 0, 0, x); if (y > unon) unon = y;
    }
    unon += rem;
    int64_t m = 745 * (E / 1000), M = d5p3_mate_up(m);
    int64_t yhi = d5f_mx(d5p3_eval_up(cNo10, 0, 0, 0, m), d5p3_eval_up(cNo10, 0, 0, 0, M));
    int64_t vNo10 = 41 * f1 + 82 * yhi + (41 * 40 - 82) * unon;
    int fakeHit = vNo10 < 0;
    d5p3_free(&ctx);
    printf("PAIR3 tamper controls: real_13_13_15_at_745=%d (must be 1) drop_P10=%d (must be 0)\n", realHit, fakeHit);
    return (realHit == 1 && fakeHit == 0) ? 0 : 1;
}
#endif
