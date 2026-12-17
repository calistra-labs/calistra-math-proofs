/* Exact integer/outward-interval 43-center (tau(5) <= 42) exchange reduction.
   Zero floating-point arithmetic is used in certification.

   Let X be any 43-point kissing code on S^4 (unit vectors, x.y <= 1/2 for x!=y).
   Split X into its p exact antipodal pairs (x.y = -1) and the m = 43 - 2p
   unpaired vectors U. Let G[U] be the strict-deep graph (x.y < -1/2).
     1. G[U] is triangle-free (||x+y+z||^2 < 0 otherwise) and satisfies
        alpha(G[U]) <= 20 - p by the 20-line bound, ruling out p >= 17 via
        R(3,1)=1, R(3,2)=3, R(3,3)=6, R(3,4)=9.
     2. For q(t) = t^2(4t^2 - 1)/3 = 1/21 + (4/9)P_2^(5)(t) + (32/63)P_4^(5)(t),
        every vertex v in U of degree <= 2 satisfies s(v) = sum_{w~v} q(-v.w) <= 49/48.
     3. By an outward-interval-verified Bachoc-Vallentin S^3 kernel (degree <= 4
        in P_k^(4)(u) = U_k(u)/(k+1), cubic in s = 4a - 3), EVERY kissing center
        x in S^4 and arbitrary finite subset N(x) with -x.y in (1/2, 1] and
        pairwise dot <= 1/2 satisfies sum_{y in N(x)} q(-x.y) <= B = 1487/1000.
        (Realizable positive control: a regular tetrahedron in R^3 x {0} at
        a^2 = 5/8 plus two orthogonal poles (0,0,0,+-1) at a^2 = 2/5 gives 141/100.)
        For small degrees d = 3, 4, 5, exact Schur-complement projection
        2*(sum c_i a_i)^2 <= sum c_i^2 + (sum c_i)^2 (c_i >= 0) proves tighter
        degree-specific caps B_3 = 111150, B_4 = 125200, B_5 = 140500 / 100000
        (matching the realizable regular-simplex values 10/9, 5/4, 7/5).
     4. Weighting paired representatives by 1, non-hubs N = {deg <= 2} by t, and
        hubs H = {deg >= 3} by t*c (c in [1/2, 1], t > 0) gives p + W^2/Q <= 21
        with W = n + h*c and
          Q <= (97/48)*n + h*c^2 + (2c - 1)*sum_{v in H} s(v) + 2*(1 - c)^2*E_hh,
        where E_hh = sum_{uv in E(G[H])} q(-u.v) is bounded over all triangle-free
        induced hub graphs G[H] by exact handshake and star caps.
   NOTE: High-hub graphs (h >= open_h_min) remain open; this does NOT prove
   unconditional tau(5) <= 42. */
#ifndef D5_EXCHANGE_N43_H
#define D5_EXCHANGE_N43_H

#define D5N43_Q INT64_C(10000000)
#define D5N43_LIM INT64_C(2000000000)
#define D5N43_STAR_B 148700 /* 148700 / 100000 = 1.487 */
#define D5N43_DEG3_B 111150 /* 10/9 = 1.11111... */
#define D5N43_DEG4_B 125200 /* 5/4  = 1.25000    */
#define D5N43_DEG5_B 140500 /* 7/5  = 1.40000    */
#define D5N43_NROWS  9
#define D5N43_M 32768
#define D5N43_D 65536

typedef struct { int64_t lo, hi; } D5n43Iv;

static D5n43Iv d5i_mk(int64_t lo, int64_t hi, int *ovf) {
    D5n43Iv r;
    if (lo > hi || lo < -D5N43_LIM || hi > D5N43_LIM) *ovf = 1;
    r.lo = lo; r.hi = hi;
    return r;
}
static D5n43Iv d5i_add(D5n43Iv a, D5n43Iv b, int *ovf) {
    return d5i_mk(a.lo + b.lo, a.hi + b.hi, ovf);
}
static D5n43Iv d5i_sub(D5n43Iv a, D5n43Iv b, int *ovf) {
    return d5i_mk(a.lo - b.hi, a.hi - b.lo, ovf);
}
static D5n43Iv d5i_scl(D5n43Iv a, int64_t c, int *ovf) {
    if (c < -20000 || c > 20000) { *ovf = 1; return a; }
    return c >= 0 ? d5i_mk(a.lo * c, a.hi * c, ovf) : d5i_mk(a.hi * c, a.lo * c, ovf);
}
static D5n43Iv d5i_divp(D5n43Iv a, int64_t c, int *ovf) {
    if (c <= 0) { *ovf = 1; return a; }
    return d5i_mk(d5f_fl(a.lo, c), d5f_ce(a.hi, c), ovf);
}
static D5n43Iv d5i_mul(D5n43Iv a, D5n43Iv b, int *ovf) {
    if (a.lo < -D5N43_LIM || a.hi > D5N43_LIM || b.lo < -D5N43_LIM || b.hi > D5N43_LIM) {
        *ovf = 1; return a;
    }
    int64_t p0 = a.lo * b.lo, p1 = a.lo * b.hi, p2 = a.hi * b.lo, p3 = a.hi * b.hi;
    int64_t mn = d5f_mn(d5f_mn(p0, p1), d5f_mn(p2, p3));
    int64_t mx = d5f_mx(d5f_mx(p0, p1), d5f_mx(p2, p3));
    return d5i_mk(d5f_fl(mn, D5N43_Q), d5f_ce(mx, D5N43_Q), ovf);
}
static D5n43Iv d5i_sqr(D5n43Iv a, int *ovf) {
    if (a.lo < -D5N43_LIM || a.hi > D5N43_LIM) { *ovf = 1; return a; }
    int64_t p0 = a.lo * a.lo, p1 = a.hi * a.hi;
    int64_t mn = (a.lo <= 0 && a.hi >= 0) ? 0 : d5f_mn(p0, p1);
    int64_t mx = d5f_mx(p0, p1);
    return d5i_mk(d5f_fl(mn, D5N43_Q), d5f_ce(mx, D5N43_Q), ovf);
}
static int64_t d5i_isqrt_fl(int64_t z) {
    int64_t lo = 0, hi = INT64_C(3037000499);
    while (lo < hi) {
        int64_t mid = lo + (hi - lo + 1) / 2;
        if (mid * mid <= z) lo = mid; else hi = mid - 1;
    }
    return lo;
}
static void d5i_poly3_jet(const int row[5], int64_t sm, D5n43Iv s,
                          D5n43Iv *vm, D5n43Iv *vi, D5n43Iv *dvi, int *ovf) {
    const int64_t sc = D5N43_Q / 10000;
    D5n43Iv m = d5i_mk(sm, sm, ovf);
    D5n43Iv v = d5i_mk((int64_t)row[4] * sc, (int64_t)row[4] * sc, ovf);
    for (int j = 3; j >= 1; --j) {
        D5n43Iv cj = d5i_mk((int64_t)row[j] * sc, (int64_t)row[j] * sc, ovf);
        v = d5i_add(d5i_mul(v, m, ovf), cj, ovf);
    }
    *vm = v;
    D5n43Iv dv = d5i_mk(3LL * row[4] * sc, 3LL * row[4] * sc, ovf);
    dv = d5i_add(d5i_mul(dv, s, ovf), d5i_mk(2LL * row[3] * sc, 2LL * row[3] * sc, ovf), ovf);
    dv = d5i_add(d5i_mul(dv, s, ovf), d5i_mk((int64_t)row[2] * sc, (int64_t)row[2] * sc, ovf), ovf);
    *dvi = dv;
    int64_t rad = d5f_mx(sm - s.lo, s.hi - sm);
    int64_t dm = d5f_mx(dv.lo < 0 ? -dv.lo : dv.lo, dv.hi < 0 ? -dv.hi : dv.hi);
    int64_t err = d5f_ce(dm * rad, D5N43_Q);
    *vi = d5i_mk(v.lo - err, v.hi + err, ovf);
}
static D5n43Iv d5i_poly3(const int row[5], D5n43Iv s, int *ovf) {
    int64_t sm = s.lo + (s.hi - s.lo) / 2;
    D5n43Iv vm, vi, dvi;
    d5i_poly3_jet(row, sm, s, &vm, &vi, &dvi, ovf);
    return vi;
}
/* Derivative d/du P_k^(4)(u) for k = 1..4. */
static D5n43Iv d5i_dpk4(int k, D5n43Iv u, int *ovf) {
    D5n43Iv one = d5i_mk(D5N43_Q, D5N43_Q, ovf);
    if (k == 1) return one;
    if (k == 2) return d5i_divp(d5i_scl(u, 8, ovf), 3, ovf);
    if (k == 3) return d5i_sub(d5i_scl(d5i_sqr(u, ovf), 6, ovf), one, ovf);
    /* d/du (16u^4 - 12u^2 + 1)/5 = (64u^3 - 24u)/5 = 8u*(8u^2 - 3)/5. */
    D5n43Iv u2 = d5i_sqr(u, ovf);
    return d5i_divp(d5i_mul(d5i_scl(u, 8, ovf), d5i_sub(d5i_scl(u2, 8, ovf), d5i_scl(one, 3, ovf), ovf), ovf), 5, ovf);
}
static int64_t d5i_absmax(D5n43Iv x) {
    int64_t a = x.lo < 0 ? -x.lo : x.lo, b = x.hi < 0 ? -x.hi : x.hi;
    return a > b ? a : b;
}
/* r(a) = a^2 * (2a + 1) / 3 is strictly increasing on [1/2, 1]. */
static D5n43Iv d5i_rf(D5n43Iv a, int *ovf) {
    D5n43Iv l = d5i_mk(a.lo, a.lo, ovf), h = d5i_mk(a.hi, a.hi, ovf);
    D5n43Iv one = d5i_mk(D5N43_Q, D5N43_Q, ovf);
    D5n43Iv rl = d5i_divp(d5i_mul(d5i_sqr(l, ovf), d5i_add(d5i_scl(l, 2, ovf), one, ovf), ovf), 3, ovf);
    D5n43Iv rh = d5i_divp(d5i_mul(d5i_sqr(h, ovf), d5i_add(d5i_scl(h, 2, ovf), one, ovf), ovf), 3, ovf);
    return d5i_mk(rl.lo, rh.hi, ovf);
}
/* Normalized S^3 zonal harmonics P_k^(4)(u) = U_k(u) / (k + 1), k = 1..4. */
static D5n43Iv d5i_pk4(int k, D5n43Iv u, int *ovf) {
    D5n43Iv one = d5i_mk(D5N43_Q, D5N43_Q, ovf), r = u;
    if (k == 2) {
        D5n43Iv u2 = d5i_sqr(u, ovf);
        r = d5i_divp(d5i_sub(d5i_scl(u2, 4, ovf), one, ovf), 3, ovf);
    } else if (k == 3) {
        D5n43Iv u2 = d5i_sqr(u, ovf);
        r = d5i_mul(u, d5i_sub(d5i_scl(u2, 2, ovf), one, ovf), ovf);
    } else if (k == 4) {
        /* 16u^4 - 12u^2 + 1 = ((8u^2 - 3)^2 - 5) / 4 limits interval wrapping. */
        D5n43Iv u2 = d5i_sqr(u, ovf);
        D5n43Iv t = d5i_sub(d5i_scl(u2, 8, ovf), d5i_scl(one, 3, ovf), ovf);
        r = d5i_divp(d5i_sub(d5i_sqr(t, ovf), d5i_scl(one, 5, ovf), ovf), 20, ovf);
    }
    if (r.lo < -D5N43_Q) r.lo = -D5N43_Q;
    if (r.hi > D5N43_Q) r.hi = D5N43_Q;
    return r;
}

/* Rank-1 positive-semidefinite factors M_k = sum_m g_m(s) g_m(s)^T, scaled by 10000,
   where s = 4a - 3 in [-1, 1] and row = {k, c0, c1, c2, c3}. */
static const int d5n43_star_rows[D5N43_NROWS][5] = {
    {1, -4102,  -871,  5705, -2827},
    {1,  7500,  -212,  1135, -3232},
    {2, -3194,  3145,  5825, -3333},
    {2,  5617, -2785,  3313, -3553},
    {3,   375, -4825, -1037,  5581},
    {3, -1050,  1661, -4063,  3321},
    {4,    -3,    23,     5,   -24},
    {4,     0,   -20,    24,    33},
    {4, -1046,  1917,  2895, -5886}
};

static int d5n43_off_box(const int (*rows)[5], int nrows,
                         int ia0, int ia1, int ib0, int ib1,
                         int64_t u0, int64_t u1, int depth,
                         int *ovf, unsigned long long *nodes) {
    if (*ovf || ++(*nodes) > 2000000ULL) return 0;
    int64_t a0 = D5N43_M + ia0, b0 = D5N43_M + ib0;
    /* Empty iff arccos(a0) + arccos(b0) < pi/3, i.e. a0^2 + b0^2 - a0*b0 > 3*M^2. */
    if (a0 * a0 + b0 * b0 - a0 * b0 > INT64_C(3) * D5N43_M * D5N43_M) return 1;
    int64_t num = (int64_t)D5N43_D * D5N43_D / 2 - a0 * b0;
    int64_t d2 = (int64_t)D5N43_D * D5N43_D;
    int64_t da = d5i_isqrt_fl(d2 - a0 * a0), db = d5i_isqrt_fl(d2 - b0 * b0);
    int64_t daHi = da * da == d2 - a0 * a0 ? da : da + 1;
    int64_t dbHi = db * db == d2 - b0 * b0 ? db : db + 1;
    int64_t sqLo = da * db, sqHi = daHi * dbHi;
    if (sqLo <= 0) return 0;
    int64_t umax = num >= 0 ? d5f_ce(num * D5N43_Q, sqLo) : d5f_ce(num * D5N43_Q, sqHi);
    if (umax < u0) return 1;
    if (umax < u1) u1 = umax;
    D5n43Iv Sa = d5i_mk(d5f_fl((int64_t)(2 * ia0 - D5N43_M) * D5N43_Q, D5N43_M),
                        d5f_ce((int64_t)(2 * ia1 - D5N43_M) * D5N43_Q, D5N43_M), ovf);
    D5n43Iv Sb = d5i_mk(d5f_fl((int64_t)(2 * ib0 - D5N43_M) * D5N43_Q, D5N43_M),
                        d5f_ce((int64_t)(2 * ib1 - D5N43_M) * D5N43_Q, D5N43_M), ovf);
    D5n43Iv three = d5i_mk(3 * D5N43_Q, 3 * D5N43_Q, ovf);
    D5n43Iv A = d5i_divp(d5i_add(Sa, three, ovf), 4, ovf);
    D5n43Iv B = d5i_divp(d5i_add(Sb, three, ovf), 4, ovf);
    if (A.lo < 0) A.lo = 0;
    if (B.lo < 0) B.lo = 0;
    D5n43Iv U = d5i_mk(u0, u1, ovf);
    int64_t sam = Sa.lo + (Sa.hi - Sa.lo) / 2, rSa = d5f_mx(sam - Sa.lo, Sa.hi - sam);
    int64_t sbm = Sb.lo + (Sb.hi - Sb.lo) / 2, rSb = d5f_mx(sbm - Sb.lo, Sb.hi - sbm);
    int64_t um = u0 + (u1 - u0) / 2, rU = d5f_mx(um - u0, u1 - um);
    D5n43Iv Um = d5i_mk(um, um, ovf);
    D5n43Iv Am = d5i_divp(d5i_add(d5i_mk(sam, sam, ovf), d5i_mk(3 * D5N43_Q, 3 * D5N43_Q, ovf), ovf), 4, ovf);
    D5n43Iv Bm = d5i_divp(d5i_add(d5i_mk(sbm, sbm, ovf), d5i_mk(3 * D5N43_Q, 3 * D5N43_Q, ovf), ovf), 4, ovf);
    D5n43Iv ckm[5], cki[5], dsa_k[5], dsb_k[5];
    for (int k = 1; k <= 4; ++k) ckm[k] = cki[k] = dsa_k[k] = dsb_k[k] = d5i_mk(0, 0, ovf);
    for (int r = 0; r < nrows; ++r) {
        int k = rows[r][0];
        if (k < 1 || k > 4) return 0;
        D5n43Iv gam, gai, dga, gbm, gbi, dgb;
        d5i_poly3_jet(rows[r], sam, Sa, &gam, &gai, &dga, ovf);
        d5i_poly3_jet(rows[r], sbm, Sb, &gbm, &gbi, &dgb, ovf);
        ckm[k] = d5i_add(ckm[k], d5i_mul(gam, gbm, ovf), ovf);
        cki[k] = d5i_add(cki[k], d5i_mul(gai, gbi, ovf), ovf);
        dsa_k[k] = d5i_add(dsa_k[k], d5i_mul(dga, gbi, ovf), ovf);
        dsb_k[k] = d5i_add(dsb_k[k], d5i_mul(gai, dgb, ovf), ovf);
    }
    D5n43Iv rA = d5i_rf(A, ovf), rB = d5i_rf(B, ovf);
    /* dr/dsa = (1/4) * (2a^2 + 2a/3) = (3a^2 + a) / 6. */
    D5n43Iv drA = d5i_divp(d5i_add(d5i_scl(d5i_sqr(A, ovf), 3, ovf), A, ovf), 6, ovf);
    D5n43Iv drB = d5i_divp(d5i_add(d5i_scl(d5i_sqr(B, ovf), 3, ovf), B, ovf), 6, ovf);
    D5n43Iv fMid = d5i_mul(d5i_rf(Am, ovf), d5i_rf(Bm, ovf), ovf);
    D5n43Iv gSa = d5i_mul(drA, rB, ovf), gSb = d5i_mul(rA, drB, ovf), gU = d5i_mk(0, 0, ovf);
    for (int k = 1; k <= 4; ++k) {
        D5n43Iv pkm = d5i_pk4(k, Um, ovf), pki = d5i_pk4(k, U, ovf), dpki = d5i_dpk4(k, U, ovf);
        fMid = d5i_add(fMid, d5i_mul(ckm[k], pkm, ovf), ovf);
        gSa = d5i_add(gSa, d5i_mul(dsa_k[k], pki, ovf), ovf);
        gSb = d5i_add(gSb, d5i_mul(dsb_k[k], pki, ovf), ovf);
        gU = d5i_add(gU, d5i_mul(cki[k], dpki, ovf), ovf);
    }
    int64_t err = d5f_ce(d5i_absmax(gSa) * rSa, D5N43_Q) +
                  d5f_ce(d5i_absmax(gSb) * rSb, D5N43_Q) +
                  d5f_ce(d5i_absmax(gU) * rU, D5N43_Q);
    D5n43Iv val = d5i_mk(fMid.lo - err, fMid.hi + err, ovf);
    if (*ovf) return 0;
    if (val.hi <= 0) return 1;
    if ((fMid.lo > 0 && ia1 - ia0 <= 1 && ib1 - ib0 <= 1 && u1 - u0 <= 4) || depth >= 56) return 0;
    int64_t wa = (int64_t)(ia1 - ia0) * (D5N43_Q / (D5N43_M / 4));
    int64_t wb = (int64_t)(ib1 - ib0) * (D5N43_Q / (D5N43_M / 4));
    int64_t wu = (u1 - u0) / 2;
    if (wu >= wa && wu >= wb && u1 - u0 >= 4) {
        int64_t um = u0 + (u1 - u0) / 2;
        return d5n43_off_box(rows, nrows, ia0, ia1, ib0, ib1, u0, um, depth + 1, ovf, nodes) &&
               d5n43_off_box(rows, nrows, ia0, ia1, ib0, ib1, um, u1, depth + 1, ovf, nodes);
    }
    if (wb >= wa && ib1 - ib0 >= 2) {
        int im = (ib0 + ib1) / 2;
        return d5n43_off_box(rows, nrows, ia0, ia1, ib0, im, u0, u1, depth + 1, ovf, nodes) &&
               d5n43_off_box(rows, nrows, ia0, ia1, im, ib1, u0, u1, depth + 1, ovf, nodes);
    }
    if (ia1 - ia0 >= 2) {
        int im = (ia0 + ia1) / 2;
        return d5n43_off_box(rows, nrows, ia0, im, ib0, ib1, u0, u1, depth + 1, ovf, nodes) &&
               d5n43_off_box(rows, nrows, im, ia1, ib0, ib1, u0, u1, depth + 1, ovf, nodes);
    }
    if (u1 - u0 >= 4) {
        int64_t um = u0 + (u1 - u0) / 2;
        return d5n43_off_box(rows, nrows, ia0, ia1, ib0, ib1, u0, um, depth + 1, ovf, nodes) &&
               d5n43_off_box(rows, nrows, ia0, ia1, ib0, ib1, um, u1, depth + 1, ovf, nodes);
    }
    return 0;
}

static int d5n43_star_q_check(const int (*rows)[5], int nrows, int claimB, int verbose) {
    /* Confirm U_k identities and degree-2 cap 49 - 48*(q(x)+q(y)) = (8u-11)^2 on u=x^2+y^2=xy+3/4. */
    for (int t = -3; t <= 3; ++t) {
        int u0 = 1, u1 = 2 * t, u2 = 2 * t * u1 - u0, u3 = 2 * t * u2 - u1, u4 = 2 * t * u3 - u2;
        int t2 = t * t;
        if (u1 != 2 * t || u2 != 4 * t2 - 1 || u3 != 4 * t * (2 * t2 - 1)) return 0;
        if (4 * u4 != (8 * t2 - 3) * (8 * t2 - 3) - 5) return 0;
    }
    for (int k = -4; k <= 6; ++k) {
        int64_t lhs = 4 * ((int64_t)k * k - 2LL * (k - 3) * (k - 3)) - 4LL * k;
        int64_t rhs = 49 - (2LL * k - 11) * (2LL * k - 11);
        if (lhs != rhs) return 0;
    }
    /* Realizable 6-neighbor star control: 4-tetrahedron at a1^2=5/8 + 2 poles at a2^2=2/5 -> 141/100. */
    if (5 * 3 - 3 != 12 || 5 * 2 != 10 || 4 * 5 * 12 * 25 + 2 * 2 * 3 * 64 != 141 * 48) return 0;
    if (140000 > claimB || 141000 > claimB) return 0;
    int ovf = 0;
    const int NA = 8192;
    const int64_t bScaled = (int64_t)claimB * (D5N43_Q / 100000);
    for (int ia = 0; ia < NA; ++ia) {
        D5n43Iv A = d5i_mk(d5f_fl((int64_t)(NA + ia) * D5N43_Q, 2 * NA),
                           d5f_ce((int64_t)(NA + ia + 1) * D5N43_Q, 2 * NA), &ovf);
        D5n43Iv S = d5i_mk(d5f_fl((int64_t)(2 * ia - NA) * D5N43_Q, NA),
                           d5f_ce((int64_t)(2 * (ia + 1) - NA) * D5N43_Q, NA), &ovf);
        D5n43Iv F = d5i_mk(d5f_fl((int64_t)ia * D5N43_Q, NA),
                           d5f_ce((int64_t)(ia + 1) * D5N43_Q, NA), &ovf);
        D5n43Iv ra = d5i_rf(A, &ovf);
        D5n43Iv sum = d5i_sqr(ra, &ovf);
        for (int r = 0; r < nrows; ++r) {
            D5n43Iv g = d5i_poly3(rows[r], S, &ovf);
            sum = d5i_add(sum, d5i_sqr(g, &ovf), &ovf);
        }
        D5n43Iv lhs = d5i_mul(F, sum, &ovf);
        int64_t rhsLo = d5f_fl(bScaled * ra.lo, D5N43_Q);
        if (ovf || lhs.hi > rhsLo) {
            if (verbose) printf("STAR_Q_FAIL diag ia=%d ovf=%d lhs_hi=%lld rhs_lo=%lld\n", ia, ovf, (long long)lhs.hi, (long long)rhsLo);
            return 0;
        }
    }
    unsigned long long nodes = 0;
    const int step = 4096;
    for (int ia = 0; ia < D5N43_M; ia += step) {
        for (int ib = ia; ib < D5N43_M; ib += step) {
            if (!d5n43_off_box(rows, nrows, ia, ia + step, ib, ib + step,
                               -D5N43_Q, D5N43_Q, 0, &ovf, &nodes)) {
                if (verbose) printf("STAR_Q_FAIL off ia=%d ib=%d ovf=%d nodes=%llu\n", ia, ib, ovf, nodes);
                return 0;
            }
        }
    }
    if (verbose) {
        printf("STAR_Q_43 VERIFIED sum_{y~x} q(-x.y) <= %d/100000 (offdiag_nodes=%llu, rows=%d, control_6star=141000/100000)\n",
               claimB, nodes, nrows);
    }
    return !ovf;
}

static void d5n43_count_cycles(int left, int least, int cnt, unsigned by[10]) {
    if (!left) { if (cnt < 10) ++by[cnt]; return; }
    for (int l = least; l <= left; l += 2) d5n43_count_cycles(left - l, l, cnt + 1, by);
}

/* Apply exact Schur constraint 2*(sum c_i a_i)^2 <= sum c_i^2 + (sum c_i)^2
   for nonnegative integers c[0..d-1] with max c_i <= 256 to prune or tighten
   the real box [lo[i]/S, hi[i]/S] (S = 100000). Returns 0 if empty. */
static int d5n43_schur_prop(int d, const int c[5], int lo[5], int hi[5]) {
    const int64_t S = d5f_scale, halfS2 = (S * S) / 2;
    int64_t cs = 0, cs2 = 0, ca = 0;
    for (int i = 0; i < d; ++i) {
        if (c[i] < 0 || c[i] > 256) return 1;
        cs += c[i];
        cs2 += (int64_t)c[i] * c[i];
        ca += (int64_t)c[i] * lo[i];
    }
    if (cs == 0) return 1;
    int64_t rhs = (cs2 + cs * cs) * halfS2;
    if (ca * ca > rhs) return 0;
    int64_t rFl = d5i_isqrt_fl(rhs);
    int64_t rHi = (rFl * rFl == rhs) ? rFl : (rFl + 1);
    for (int i = 0; i < d; ++i) {
        if (c[i] == 0) continue;
        int64_t rem = rHi - (ca - (int64_t)c[i] * lo[i]);
        if (rem < (int64_t)c[i] * lo[i]) return 0;
        int64_t ub = d5f_ce(rem, c[i]);
        if (ub < hi[i]) hi[i] = (int)ub;
        if (lo[i] > hi[i]) return 0;
    }
    return 1;
}
static int d5n43_deg_box(int d, int claimB, const int inLo[5], const int inHi[5],
                         int depth, unsigned long long *nodes, const int *prefix, int tilt) {
    if (++(*nodes) > 400000ULL || depth > 80) return 0;
    int lo[5], hi[5];
    for (int i = 0; i < d; ++i) { lo[i] = inLo[i]; hi[i] = inHi[i]; }
    for (int pass = 0; pass < 3; ++pass) {
        for (int i = 1; i < d; ++i) if (lo[i] < lo[i - 1]) lo[i] = lo[i - 1];
        for (int i = d - 2; i >= 0; --i) if (hi[i] > hi[i + 1]) hi[i] = hi[i + 1];
        for (int i = 0; i < d; ++i) if (lo[i] > hi[i]) return 1;
        int changed = 0, snap[5];
        for (int i = 0; i < d; ++i) snap[i] = hi[i];
        for (int k = 2; k <= d; ++k) {
            int cu[5] = {0}, cm[5] = {0};
            int64_t sm = 0, raw[5] = {0}, mx = 0;
            for (int i = d - k; i < d; ++i) { cu[i] = 1; sm += (lo[i] + hi[i]) / 2; }
            if (!d5n43_schur_prop(d, cu, lo, hi)) return 1;
            for (int i = d - k; i < d; ++i) {
                int64_t v = (int64_t)(k + 1) * ((lo[i] + hi[i]) / 2) - sm;
                if (v < 0) v = 0;
                raw[i] = v;
                if (v > mx) mx = v;
            }
            if (mx > 0) {
                for (int i = d - k; i < d; ++i) cm[i] = (int)((raw[i] * 256) / mx);
                if (!d5n43_schur_prop(d, cm, lo, hi)) return 1;
            }
        }
        for (int i = 0; i < d; ++i) if (hi[i] != snap[i]) changed = 1;
        if (!changed) break;
    }
    int64_t qu = 0;
    for (int i = 0; i < d; ++i) {
        qu += prefix ? prefix[hi[i]] : d5f_qup(hi[i]);
        if (tilt) qu += d5f_ce((int64_t)tilt * (3*d5f_scale/4-lo[i]),1000);
    }
    if (qu <= claimB) return 1;
    int pick = 0, wide = hi[0] - lo[0];
    for (int i = 1; i < d; ++i) if (hi[i] - lo[i] > wide) { wide = hi[i] - lo[i]; pick = i; }
    if (wide <= 1) return 0;
    int mid = lo[pick] + wide / 2, save = hi[pick];
    hi[pick] = mid;
    if (!d5n43_deg_box(d, claimB, lo, hi, depth + 1, nodes, prefix, tilt)) return 0;
    hi[pick] = save;
    lo[pick] = mid;
    return d5n43_deg_box(d, claimB, lo, hi, depth + 1, nodes, prefix, tilt);
}
static int d5n43_deg_cap_check(int d, int claimB, unsigned long long *outNodes) {
    if (d < 3 || d > 5) return 0;
    /* Regular-simplex realizable controls: a^2=(d+1)/(2d) => d*q(a) = (d+1)(d+2)/(6d). */
    int64_t ctrlNum = (int64_t)(d + 1) * (d + 2) * d5f_scale, ctrlDen = 6LL * d;
    if ((int64_t)claimB * ctrlDen < ctrlNum) return 0;
    int lo[5], hi[5];
    for (int i = 0; i < d; ++i) { lo[i] = d5f_scale / 2; hi[i] = d5f_scale; }
    unsigned long long nodes = 0;
    int ok = d5n43_deg_box(d, claimB, lo, hi, 0, &nodes, NULL, 0);
    if (outNodes) *outNodes = nodes;
    return ok;
}
/* Upper bound on 48 * d5f_scale * E_hh over all triangle-free graphs on h vertices
   with max degree <= degCap. Exact exhaustive scan for h <= 6; handshake for h >= 7. */
static int64_t d5n43_max_ehh_48s(int h, int degCap, const int64_t b48[7]) {
    if (h <= 1 || degCap <= 0) return 0;
    int mdLim = (h - 1 < degCap) ? (h - 1) : degCap;
    if (mdLim > 6) mdLim = 6;
    if (h > 6) return (h * b48[mdLim] + 1) / 2;
    int eu[15], ev[15], ne = 0;
    for (int i = 0; i < h; ++i) for (int j = i + 1; j < h; ++j) { eu[ne] = i; ev[ne] = j; ++ne; }
    int64_t best = 0;
    for (int mask = 0; mask < (1 << ne); ++mask) {
        int adj[6] = {0}, deg[6] = {0}, ec = 0, md = 0, bad = 0;
        for (int e = 0; e < ne; ++e) if (mask & (1 << e)) {
            int u = eu[e], v = ev[e];
            if (adj[u] & adj[v]) { bad = 1; break; }
            adj[u] |= 1 << v; adj[v] |= 1 << u;
            if (++deg[u] > degCap || ++deg[v] > degCap) { bad = 1; break; }
            ++ec;
        }
        if (bad) continue;
        int64_t s48 = 0;
        for (int i = 0; i < h; ++i) {
            int di = deg[i] > 6 ? 6 : deg[i];
            s48 += b48[di];
            if (deg[i] > md) md = deg[i];
        }
        int64_t ub = (s48 + 1) / 2;
        if (ec == md) {
            int di = md > 6 ? 6 : md;
            if (b48[di] < ub) ub = b48[di];
        }
        if (ub > best) best = ub;
    }
    return best;
}
/* Returns 1 iff some rational hub weight c = ci/100 in [1/2, 1] proves p + W^2/Q > 21. */
static int d5n43_weighted_excludes(int p, int h, int64_t bh48, int64_t ehh48) {
    const int64_t S = d5f_scale, SC = 100;
    int n = 43 - 2 * p - h;
    if (n < 0 || p < 0 || p >= 21) return 0;
    for (int ci = 50; ci <= 100; ++ci) {
        int64_t w = SC * n + h * ci;
        int64_t lhs = w * w * 48LL * S;
        int64_t qn = 97LL * n * SC * SC * S;
        int64_t qh = (int64_t)h * ci * ci * 48LL * S;
        int64_t qs = (2LL * ci - SC) * SC * bh48;
        int64_t qe = 2LL * (SC - ci) * (SC - ci) * ehh48;
        int64_t rhs = (21LL - p) * (qn + qh + qs + qe);
        if (lhs > rhs) return 1;
    }
    return 0;
}
static int d5n43_min_open_p_cap(int h, int degCap, int indep, const int64_t b48[7]) {
    int bi = degCap > 6 ? 6 : degCap;
    int64_t bh48 = (int64_t)h * b48[bi];
    int64_t ehh48 = indep ? 0 : d5n43_max_ehh_48s(h, degCap, b48);
    int firstEx = 17;
    for (int p = 16; p >= 0; --p) {
        if (43 - 2 * p - h < 0 || d5n43_weighted_excludes(p, h, bh48, ehh48)) firstEx = p;
        else break;
    }
    return firstEx;
}
static int d5n43_proof(int verbose) {
    unsigned long long n3 = 0, n4 = 0, n5 = 0;
    if (!d5n43_star_q_check(d5n43_star_rows, D5N43_NROWS, D5N43_STAR_B, 1)) return 1;
    if (!d5n43_deg_cap_check(3, D5N43_DEG3_B, &n3) ||
        !d5n43_deg_cap_check(4, D5N43_DEG4_B, &n4) ||
        !d5n43_deg_cap_check(5, D5N43_DEG5_B, &n5)) return 1;
    printf("STAR_Q_43_DEG VERIFIED d=3 <= %d/100000 (%llu), d=4 <= %d/100000 (%llu), d=5 <= %d/100000 (%llu) (simplex controls 10/9, 5/4, 7/5)\n",
           D5N43_DEG3_B, n3, D5N43_DEG4_B, n4, D5N43_DEG5_B, n5);
    const int64_t S = d5f_scale;
    const int64_t b48[7] = {0, 48LL * S, 49LL * S, 48LL * D5N43_DEG3_B, 48LL * D5N43_DEG4_B,
                            48LL * D5N43_DEG5_B, 48LL * D5N43_STAR_B};
    for (int i = 1; i < 7; ++i) if (b48[i] < b48[i - 1]) return 1;
    unsigned by[10] = {0}, totalCyc = 0;
    for (int p = 0; p <= 19; ++p) {
        int m = 43 - 2 * p;
        int64_t num = 97LL * p + 48LL * m;
        if (num != 2064LL + p || num <= 21LL * 97) return 1;
        d5n43_count_cycles(m, 5, 0, by);
    }
    for (int c = 1; c < 10; c += 2) totalCyc += by[c];
    printf("N43 degree-<=2 odd-cycle types: excluded=%u, remain=0, total=%u (min lower=2064/97 > 21 at exact 1/2).\n",
           totalCyc, totalCyc);
    static const int ramseyLim[4] = {0, 2, 5, 8}; /* R(3,1..4) - 1 */
    for (int p = 17; p <= 21; ++p) {
        int m = 43 - 2 * p, alphaMax = 20 - p;
        if (alphaMax >= 0 && m <= ramseyLim[alphaMax]) return 1;
    }
    printf("N43 antipodal-pair Ramsey bound: p=17..21 excluded (forces p <= 16, unpaired m >= 11).\n");
    int64_t ehhAny[12];
    for (int h = 0; h < 12; ++h) ehhAny[h] = d5n43_max_ehh_48s(h, 15, b48);
    int allH3Closed = 1, h4From = 17, h5From = 17;
    for (int p = 0; p <= 16; ++p) {
        int m = 43 - 2 * p, hmin = m + 1;
        for (int h = 0; h <= m && h < 12; ++h) {
            if (!d5n43_weighted_excludes(p, h, (int64_t)h * b48[6], ehhAny[h])) { hmin = h; break; }
        }
        if (hmin <= 3) allH3Closed = 0;
        if (hmin >= 5 && h4From == 17) h4From = p;
        if (hmin >= 6 && h5From == 17) h5From = p;
        if (verbose) printf("N43_HUBS p=%2d m=%2d excluded_h=0..%d open_h_min=%d\n", p, m, hmin - 1, hmin);
    }
    if (!allH3Closed) return 1;
    printf("N43 branching-hub exclusion (any topology, any degrees 3..15): h=0,1,2,3 ALL excluded for p=0..16; h=4 excluded for p=%d..16; h=5 excluded for p=%d..16.\n",
           h4From, h5From);
    static const char *labels[4] = {"indep_hubs(deg<=15)", "max_deg<=3", "max_deg<=4", "max_deg<=5"};
    static const int caps[4] = {15, 3, 4, 5}, indeps[4] = {1, 0, 0, 0};
    for (int m = 0; m < 4; ++m) {
        int allH = 0;
        for (int h = 1; h <= 20; ++h) {
            if (d5n43_min_open_p_cap(h, caps[m], indeps[m], b48) == 0) allH = h;
            else break;
        }
        printf("N43_CLASS %s: h=0..%d ALL p=0..16;", labels[m], allH);
        for (int h = allH + 1; h <= allH + 4 && h <= 20; ++h) {
            int pf = d5n43_min_open_p_cap(h, caps[m], indeps[m], b48);
            if (pf <= 16) printf(" h=%d(p>=%d)", h, pf);
        }
        puts("");
    }
    puts("N43 SCOPE NOTE: Higher-hub branching graphs (h >= open_h_min) remain open; this does NOT prove unconditional tau(5) <= 42.");
    return 0;
}

static int d5n43_tamper_controls(void) {
    int badRows[D5N43_NROWS][5];
    for (int i = 0; i < D5N43_NROWS; ++i) for (int j = 0; j < 5; ++j) badRows[i][j] = d5n43_star_rows[i][j];
    badRows[0][1] += 500;
    int r1 = d5n43_star_q_check(d5n43_star_rows, D5N43_NROWS, 140999, 0);
    int r2 = d5n43_star_q_check(d5n43_star_rows, D5N43_NROWS, 148400, 0);
    int r3 = d5n43_star_q_check(badRows, D5N43_NROWS, D5N43_STAR_B, 0);
    int d3 = d5n43_deg_cap_check(3, 111110, 0);
    int d4 = d5n43_deg_cap_check(4, 124999, 0);
    int d5 = d5n43_deg_cap_check(5, 139999, 0);
    printf("N43 tamper controls: below_6star=%d tight_claim=%d mutated_row=%d deg3_low=%d deg4_low=%d deg5_low=%d (all must be 0)\n",
           r1, r2, r3, d3, d4, d5);
    return (r1 == 0 && r2 == 0 && r3 == 0 && d3 == 0 && d4 == 0 && d5 == 0) ? 0 : 1;
}
#endif
