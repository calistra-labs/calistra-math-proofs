/* ============================================================================
 * Standalone Zero-Trust ISO C11 Multi-Color Ramsey Witness Verifier
 * (`tools/math-discovery/combinatorics/verify_ramsey_standalone.c`)
 *
 * The clique search and readers use ISO C11. The native build target
 * verify-ramsey-standalone links Calistra::Crypto for SHA-256 through its C ABI.
 * For an explicit coloring, the recorded digest covers its upper-triangle
 * digits. For a factorized witness it covers the input record with trailing
 * whitespace removed. A digest identifies the bytes and cannot establish
 * clique absence. That result comes from the clique search on the explicit
 * graph or the checked factors. The optional --tamper-test exercises bad inputs.
 * ============================================================================ */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>


/* The archive mode lets a reader verify checksums with the supplied manifest
 * and compile the mathematical verifier with only an ISO C11 toolchain. */
#ifndef RAMSEY_ARCHIVE_CHECKSUMS
#include <cnc/crypto/c_api.h>
#endif

static void format_digest_field(const uint8_t* data, size_t length, char field[80]) {
#ifdef RAMSEY_ARCHIVE_CHECKSUMS
    (void)data;
    (void)length;
    field[0] = '\0';
#else
    static const char prefix[] = " | sha256=";
    static const char hex[] = "0123456789abcdef";
    const size_t offset = sizeof(prefix) - 1;
    uint8_t digest[32];
    cnc_crypto_sha256(data, length, digest);
    memcpy(field, prefix, offset);
    for (size_t i = 0; i < sizeof(digest); ++i) {
        field[offset + 2 * i] = hex[digest[i] >> 4];
        field[offset + 2 * i + 1] = hex[digest[i] & 15u];
    }
    field[offset + 2 * sizeof(digest)] = '\0';
#endif
}

/* ---------------- Portable ISO C11 Bit Operations ---------------- */
static int popc64(uint64_t x) {
    x = x - ((x >> 1) & 0x5555555555555555ULL);
    x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
    x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
    return (int)((x * 0x0101010101010101ULL) >> 56);
}

static int ctz64(uint64_t x) {
    /* x != 0; pure ISO C11 DeBruijn trailing-zero index */
    static const uint8_t kDeBruijn64[64] = {
         0,  1, 48,  2, 57, 49, 28,  3, 61, 58, 50, 42, 38, 29, 17,  4,
        62, 55, 59, 36, 53, 51, 43, 22, 45, 39, 33, 30, 24, 18, 12,  5,
        63, 47, 56, 27, 60, 41, 37, 16, 54, 35, 52, 21, 44, 32, 23, 11,
        46, 26, 40, 15, 34, 20, 31, 10, 25, 14, 19,  9, 13,  8,  7,  6
    };
    return (int)kDeBruijn64[((x & (0ULL - x)) * 0x03F79D71B4CB0A89ULL) >> 58];
}

/* ---------------- Exact Exhaustive Clique Checker ---------------- */
typedef struct {
    int valid;
    uint64_t nodes_visited;
    int fail_color;
    int fail_clique_len;
    int fail_clique[64];
    const char* reason;
} VerifyReport;

static int find_bit_clique(const uint64_t* adj, uint64_t cand, int need,
                           int* chosen, int depth, uint64_t* nodes) {
    if (need == 0) return 1;
    if (popc64(cand) < need) return 0;
    if (need == 1) {
        chosen[depth] = ctz64(cand);
        (*nodes)++;
        return 1;
    }
    while (cand != 0ULL) {
        if (popc64(cand) < need) return 0;
        int v = ctz64(cand);
        cand &= (cand - 1ULL);
        (*nodes)++;
        chosen[depth] = v;
        if (find_bit_clique(adj, cand & adj[v], need - 1, chosen, depth + 1, nodes)) {
            return 1;
        }
    }
    return 0;
}

/* For large independent-set checks (2-color where one color is sparse and opposite has large k):
 * Exact branching on max-degree vertex of complement graph is 100% mathematically equivalent
 * to exhaustive search (partition every clique by whether it contains w or not)! */
static int find_bit_indep_maxdeg(const uint64_t* comp_adj, uint64_t cand, int need,
                                 int* chosen, int depth, uint64_t* nodes) {
    if (need == 0) return 1;
    int csz = popc64(cand);
    if (csz < need) return 0;
    if (need == 1) {
        chosen[depth] = ctz64(cand);
        (*nodes)++;
        return 1;
    }
    int best_w = -1;
    int max_d = -1;
    uint64_t scan = cand;
    while (scan != 0ULL) {
        int v = ctz64(scan);
        scan &= (scan - 1ULL);
        int d = popc64(comp_adj[v] & cand);
        if (d > max_d) { max_d = d; best_w = v; }
    }
    if (max_d == 0) {
        uint64_t t = cand;
        for (int i = 0; i < need; ++i) {
            int v = ctz64(t);
            t &= (t - 1ULL);
            chosen[depth + i] = v;
        }
        (*nodes)++;
        return 1;
    }
    (*nodes)++;
    uint64_t wb = 1ULL << (unsigned)best_w;
    chosen[depth] = best_w;
    if (find_bit_indep_maxdeg(comp_adj, (cand & ~wb) & ~comp_adj[best_w], need - 1, chosen, depth + 1, nodes)) {
        return 1;
    }
    return find_bit_indep_maxdeg(comp_adj, cand & ~wb, need, chosen, depth, nodes);
}

static int find_bit256_indep_maxdeg(const uint64_t opp[256][4], const uint64_t cand_in[4],
                                    int need, int* chosen, int depth, uint64_t* nodes) {
    if (need == 0) return 1;
    int pc = popc64(cand_in[0]) + popc64(cand_in[1]) + popc64(cand_in[2]) + popc64(cand_in[3]);
    if (pc < need) return 0;
    if (need == 1) {
        int v = 0;
        if (cand_in[0]) v = ctz64(cand_in[0]);
        else if (cand_in[1]) v = 64 + ctz64(cand_in[1]);
        else if (cand_in[2]) v = 128 + ctz64(cand_in[2]);
        else v = 192 + ctz64(cand_in[3]);
        chosen[depth] = v;
        (*nodes)++;
        return 1;
    }
    if (pc >= need + 2 && need >= 3) {
        uint64_t rem[4] = {cand_in[0], cand_in[1], cand_in[2], cand_in[3]};
        int ub = 0;
        while ((rem[0] | rem[1] | rem[2] | rem[3]) != 0ULL) {
            int v = 0;
            if (rem[0]) { v = ctz64(rem[0]); rem[0] &= (rem[0] - 1ULL); }
            else if (rem[1]) { v = 64 + ctz64(rem[1]); rem[1] &= (rem[1] - 1ULL); }
            else if (rem[2]) { v = 128 + ctz64(rem[2]); rem[2] &= (rem[2] - 1ULL); }
            else { v = 192 + ctz64(rem[3]); rem[3] &= (rem[3] - 1ULL); }
            uint64_t nb[4] = {opp[v][0] & rem[0], opp[v][1] & rem[1], opp[v][2] & rem[2], opp[v][3] & rem[3]};
            if ((nb[0] | nb[1] | nb[2] | nb[3]) != 0ULL) {
                int u = 0;
                if (nb[0]) u = ctz64(nb[0]);
                else if (nb[1]) u = 64 + ctz64(nb[1]);
                else if (nb[2]) u = 128 + ctz64(nb[2]);
                else u = 192 + ctz64(nb[3]);
                rem[(unsigned)u >> 6] &= ~(1ULL << ((unsigned)u & 63u));
                uint64_t tri[4] = {nb[0] & opp[u][0] & rem[0], nb[1] & opp[u][1] & rem[1],
                                   nb[2] & opp[u][2] & rem[2], nb[3] & opp[u][3] & rem[3]};
                if ((tri[0] | tri[1] | tri[2] | tri[3]) != 0ULL) {
                    int t = 0;
                    if (tri[0]) t = ctz64(tri[0]);
                    else if (tri[1]) t = 64 + ctz64(tri[1]);
                    else if (tri[2]) t = 128 + ctz64(tri[2]);
                    else t = 192 + ctz64(tri[3]);
                    rem[(unsigned)t >> 6] &= ~(1ULL << ((unsigned)t & 63u));
                }
            }
            if (++ub >= need) break;
        }
        if (ub < need) return 0;
    }
    int bw = -1, bd = -1;
    uint64_t sc[4] = {cand_in[0], cand_in[1], cand_in[2], cand_in[3]};
    while ((sc[0] | sc[1] | sc[2] | sc[3]) != 0ULL) {
        int v = 0;
        if (sc[0]) { v = ctz64(sc[0]); sc[0] &= (sc[0] - 1ULL); }
        else if (sc[1]) { v = 64 + ctz64(sc[1]); sc[1] &= (sc[1] - 1ULL); }
        else if (sc[2]) { v = 128 + ctz64(sc[2]); sc[2] &= (sc[2] - 1ULL); }
        else { v = 192 + ctz64(sc[3]); sc[3] &= (sc[3] - 1ULL); }
        int d = popc64(opp[v][0] & cand_in[0]) + popc64(opp[v][1] & cand_in[1]) +
                popc64(opp[v][2] & cand_in[2]) + popc64(opp[v][3] & cand_in[3]);
        if (d > bd) { bd = d; bw = v; }
    }
    if (bd == 0) {
        uint64_t t[4] = {cand_in[0], cand_in[1], cand_in[2], cand_in[3]};
        for (int i = 0; i < need; ++i) {
            int v = 0;
            if (t[0]) { v = ctz64(t[0]); t[0] &= (t[0] - 1ULL); }
            else if (t[1]) { v = 64 + ctz64(t[1]); t[1] &= (t[1] - 1ULL); }
            else if (t[2]) { v = 128 + ctz64(t[2]); t[2] &= (t[2] - 1ULL); }
            else { v = 192 + ctz64(t[3]); t[3] &= (t[3] - 1ULL); }
            chosen[depth + i] = v;
        }
        (*nodes)++;
        return 1;
    }
    (*nodes)++;
    uint64_t cwo[4] = {cand_in[0], cand_in[1], cand_in[2], cand_in[3]};
    cwo[(unsigned)bw >> 6] &= ~(1ULL << ((unsigned)bw & 63u));
    chosen[depth] = bw;
    uint64_t nxt[4] = {cwo[0] & ~opp[bw][0], cwo[1] & ~opp[bw][1],
                       cwo[2] & ~opp[bw][2], cwo[3] & ~opp[bw][3]};
    if (find_bit256_indep_maxdeg(opp, nxt, need - 1, chosen, depth + 1, nodes)) return 1;
    return find_bit256_indep_maxdeg(opp, cwo, need, chosen, depth, nodes);
}

static int find_bit1024_tomita_mcq(uint64_t (*adj)[16], int nw, const uint64_t* cand_in,
                                   int need, int* chosen, int depth, uint64_t* nodes) {
    if (need == 0) return 1;
    uint64_t rem[16];
    int pc = 0;
    for (int w = 0; w < nw; ++w) {
        rem[w] = cand_in[w];
        if (rem[w]) pc += popc64(rem[w]);
    }
    if (pc < need) return 0;
    if (need == 1) {
        for (int w = 0; w < nw; ++w) {
            if (rem[w]) { chosen[depth] = w * 64 + ctz64(rem[w]); (*nodes)++; return 1; }
        }
        return 0;
    }
    if (need == 2) {
        for (int w0 = 0; w0 < nw && pc >= 2; ++w0) {
            while (rem[w0] && pc >= 2) {
                int v = w0 * 64 + ctz64(rem[w0]);
                rem[w0] &= (rem[w0] - 1ULL);
                --pc;
                (*nodes)++;
                const uint64_t* bv = adj[v];
                uint64_t any = 0ULL;
                for (int w = w0; w < nw; ++w) any |= (rem[w] & bv[w]);
                if (any) {
                    chosen[depth] = v;
                    for (int w = w0; w < nw; ++w) {
                        uint64_t m = rem[w] & bv[w];
                        if (m) { chosen[depth + 1] = w * 64 + ctz64(m); break; }
                    }
                    return 1;
                }
            }
        }
        return 0;
    }
    /* Exact Tomita MCQ greedy sequential independent-set coloring + reverse-color branching */
    uint16_t ord[1024];
    uint16_t col[1024];
    int n_ord = 0;
    int cur_col = 0;
    int r_left = pc;
    while (r_left > 0) {
        ++cur_col;
        uint64_t avail[16];
        for (int w = 0; w < nw; ++w) avail[w] = rem[w];
        for (int aw = 0; aw < nw; ++aw) {
            while (avail[aw]) {
                int u = aw * 64 + ctz64(avail[aw]);
                avail[aw] &= (avail[aw] - 1ULL);
                rem[aw] &= ~(1ULL << ((unsigned)u & 63u));
                --r_left;
                ord[n_ord] = (uint16_t)u;
                col[n_ord] = (uint16_t)cur_col;
                ++n_ord;
                const uint64_t* bu = adj[u];
                for (int w = aw; w < nw; ++w) avail[w] &= ~bu[w];
            }
        }
    }
    if (cur_col < need) return 0;
    /* Maintain prefix bitset of ord[0..i-1] dynamically as i decreases from n_ord-1 */
    uint64_t pref[16];
    for (int w = 0; w < nw; ++w) pref[w] = cand_in[w];
    for (int i = n_ord - 1; i >= 0; --i) {
        if ((int)col[i] < need) return 0; /* Pigeonhole: ord[0..i] uses < need colors => no K_need */
        int v = (int)ord[i];
        pref[(unsigned)v >> 6] &= ~(1ULL << ((unsigned)v & 63u));
        (*nodes)++;
        chosen[depth] = v;
        uint64_t nxt[16];
        const uint64_t* bv = adj[v];
        for (int w = 0; w < nw; ++w) nxt[w] = pref[w] & bv[w];
        if (find_bit1024_tomita_mcq(adj, nw, nxt, need - 1, chosen, depth + 1, nodes)) return 1;
    }
    return 0;
}

static int c11_is_valid_aut(const uint8_t* mat, int n, const uint16_t* perm, uint8_t* seen) {
    memset(seen, 0, (size_t)n);
    for (int i = 0; i < n; ++i) {
        int pi = (int)perm[i];
        if (pi < 0 || pi >= n || seen[pi]) return 0;
        seen[pi] = 1u;
    }
    for (int i = 0; i < n; ++i) {
        const uint8_t* ri = mat + (size_t)i * (size_t)n;
        const uint8_t* rpi = mat + (size_t)perm[i] * (size_t)n;
        for (int j = i + 1; j < n; ++j) {
            if (rpi[perm[j]] != ri[j]) return 0;
        }
    }
    return 1;
}

static int c11_gcd(int a, int b) {
    while (b != 0) { int t = a % b; a = b; b = t; }
    return a;
}

static void c11_compute_orbits(int n, const uint16_t* gens, int ng, const uint8_t* mask,
                               int* orb_id, int* orb_rep, int* orb_sz, int* out_no) {
    int* q = (int*)malloc((size_t)n * sizeof(int));
    for (int i = 0; i < n; ++i) orb_id[i] = -1;
    int no = 0;
    for (int s = 0; s < n; ++s) {
        if ((mask && !mask[s]) || orb_id[s] >= 0) continue;
        int head = 0, tail = 0;
        orb_id[s] = no;
        orb_rep[no] = s;
        q[tail++] = s;
        while (head < tail) {
            int u = q[head++];
            for (int g = 0; g < ng; ++g) {
                int v = (int)gens[(size_t)g * (size_t)n + (size_t)u];
                if ((!mask || mask[v]) && orb_id[v] < 0) {
                    orb_id[v] = no;
                    q[tail++] = v;
                }
            }
        }
        orb_sz[no] = tail;
        ++no;
    }
    *out_no = no;
    free(q);
}

static int c11_check_sub_clique(const uint8_t* mat, int n, uint8_t c, const int* verts, int d,
                                int need, int* chosen, int depth, uint64_t* nodes, uint64_t (*sub)[16]) {
    if (d < need) return 0;
    if (need == 0) return 1;
    if (need == 1) { chosen[depth] = verts[0]; (*nodes)++; return 1; }
    int nw = (d + 63) >> 6;
    uint64_t all[16];
    memset(all, 0, sizeof(all));
    for (int i = 0; i < d; ++i) {
        memset(sub[i], 0, (size_t)nw * sizeof(uint64_t));
        all[(unsigned)i >> 6] |= (1ULL << ((unsigned)i & 63u));
    }
    for (int i = 0; i < d; ++i) {
        const uint8_t* ri = mat + (size_t)verts[i] * (size_t)n;
        for (int j = i + 1; j < d; ++j) {
            if (ri[verts[j]] == c) {
                sub[i][(unsigned)j >> 6] |= (1ULL << ((unsigned)j & 63u));
                sub[j][(unsigned)i >> 6] |= (1ULL << ((unsigned)i & 63u));
            }
        }
    }
    int local[32];
    if (find_bit1024_tomita_mcq(sub, nw, all, need, local, 0, nodes)) {
        for (int i = 0; i < need; ++i) chosen[depth + i] = verts[local[i]];
        return 1;
    }
    return 0;
}

static int c11_check_sub_any(const uint8_t* mat, int n, uint8_t c, const int* verts, int d,
                             int need, int* chosen, int depth, uint64_t* nodes, uint64_t (*sub)[16]) {
    if (d < need) return 0;
    if (need <= 0) return 1;
    if (need == 1) { chosen[depth] = verts[0]; (*nodes)++; return 1; }
    if (d <= 1024) return c11_check_sub_clique(mat, n, c, verts, d, need, chosen, depth, nodes, sub);
    int* nxt = (int*)malloc((size_t)d * sizeof(int));
    if (!nxt) return 0;
    for (int i = 0; i <= d - need; ++i) {
        int v = verts[i];
        chosen[depth] = v;
        const uint8_t* ri = mat + (size_t)v * (size_t)n;
        int dn = 0;
        for (int j = i + 1; j < d; ++j)
            if (ri[verts[j]] == c) nxt[dn++] = verts[j];
        (*nodes)++;
        if (c11_check_sub_any(mat, n, c, nxt, dn, need - 1, chosen, depth + 1, nodes, sub)) {
            free(nxt);
            return 1;
        }
    }
    free(nxt);
    return 0;
}

typedef struct {
    const uint8_t* mat;
    int n, B, m, n_swaps, ng;
    uint8_t col;
    uint64_t extra_mask;
    const uint16_t* gens;
    uint64_t* nodes;
    uint64_t (*sub)[16];
    int* chosen;
    int* scratch;
} C11SbCtx;

static int c11_search_sb(C11SbCtx* ctx, int M, const int* P, int np, int need, int depth,
                         uint64_t smask, int free_blk, int free_x, int sc_off) {
    if (need <= 0) return 1;
    int R_cur = (M + 1 < ctx->B) ? (ctx->B - 1 - M) : 0;
    if (free_blk && R_cur >= need) {
        for (int t = 0; t < need; ++t) ctx->chosen[depth + t] = (M + 1 + t) * ctx->m + free_x;
        (*ctx->nodes)++;
        return 1;
    }
    if (np + (free_blk ? R_cur : 0) < need) return 0;
    if (need == 1) {
        ctx->chosen[depth] = (free_blk && R_cur >= 1) ? ((M + 1) * ctx->m + free_x) : P[0];
        (*ctx->nodes)++;
        return 1;
    }
    int* P_in = ctx->scratch + sc_off;
    int* P_un = P_in + np;
    int* P_next = P_un + np;
    int next_off = sc_off + 3 * np;
    int nin = 0, nun = 0;
    for (int i = 0; i < np; ++i) {
        if (P[i] / ctx->m <= M) P_in[nin++] = P[i];
        else P_un[nun++] = P[i];
    }
    if (nun == 0 || R_cur == 0) {
        int need_in = need - (free_blk ? R_cur : 0);
        if (need_in <= 0) {
            for (int t = 0; t < need; ++t) ctx->chosen[depth + t] = (M + 1 + t) * ctx->m + free_x;
            (*ctx->nodes)++;
            return 1;
        }
        int r = c11_check_sub_any(ctx->mat, ctx->n, ctx->col, P_in, nin, need_in, ctx->chosen, depth, ctx->nodes, ctx->sub);
        if (r && free_blk && R_cur > 0) {
            for (int t = 0; t < R_cur; ++t) ctx->chosen[depth + need_in + t] = (M + 1 + t) * ctx->m + free_x;
        }
        return r;
    }
    if (!free_blk && R_cur <= 1 && np <= 1024) {
        return c11_check_sub_any(ctx->mat, ctx->n, ctx->col, P, np, need, ctx->chosen, depth, ctx->nodes, ctx->sub);
    }
    /* Branch A: clique uses zero vertices from blocks > M (uses all R_cur blocks for free_x if free_blk) */
    {
        int need_in = need - (free_blk ? R_cur : 0);
        if (need_in <= 0) {
            for (int t = 0; t < need; ++t) ctx->chosen[depth + t] = (M + 1 + t) * ctx->m + free_x;
            (*ctx->nodes)++;
            return 1;
        }
        if (nin >= need_in) {
            if (c11_check_sub_any(ctx->mat, ctx->n, ctx->col, P_in, nin, need_in, ctx->chosen, depth, ctx->nodes, ctx->sub)) {
                if (free_blk && R_cur > 0) {
                    for (int t = 0; t < R_cur; ++t) ctx->chosen[depth + need_in + t] = (M + 1 + t) * ctx->m + free_x;
                }
                return 1;
            }
        }
    }
    /* Branch B: clique uses at least one vertex from blocks > M */
    int res = 0;
    if (!free_blk && (smask & ctx->extra_mask) != 0ULL) {
        int nact = 0;
        uint16_t* act = (uint16_t*)malloc((size_t)ctx->ng * (size_t)ctx->n * sizeof(uint16_t));
        uint8_t* umask = (uint8_t*)calloc((size_t)ctx->n, 1u);
        int* u_orb = (int*)malloc((size_t)ctx->n * sizeof(int));
        int* u_rep = (int*)malloc((size_t)ctx->n * sizeof(int));
        int* u_sz = (int*)malloc((size_t)ctx->n * sizeof(int));
        if (act && umask && u_orb && u_rep && u_sz) {
            for (int g = 0; g < ctx->ng; ++g) {
                if ((smask >> g) & 1ULL) {
                    memcpy(act + (size_t)nact * (size_t)ctx->n, ctx->gens + (size_t)g * (size_t)ctx->n, (size_t)ctx->n * sizeof(uint16_t));
                    ++nact;
                }
            }
            for (int i = 0; i < nun; ++i) umask[P_un[i]] = 1u;
            int n_uorb = 0;
            c11_compute_orbits(ctx->n, act, nact, umask, u_orb, u_rep, u_sz, &n_uorb);
            for (int ti = 0; ti < n_uorb && !res; ++ti) {
                int rep = u_rep[ti];
                int min_uo = (u_sz[ti] == 1) ? (ti + 1) : ti;
                ctx->chosen[depth] = rep;
                (*ctx->nodes)++;
                const uint8_t* rr = ctx->mat + (size_t)rep * (size_t)ctx->n;
                int nn = 0;
                for (int i = 0; i < np; ++i) {
                    int u = P[i];
                    if (u == rep || rr[u] != ctx->col) continue;
                    if (u / ctx->m > M && u_orb[u] < min_uo) continue;
                    P_next[nn++] = u;
                }
                uint64_t nmask = 0ULL;
                for (int g = 0; g < ctx->ng; ++g)
                    if (((smask >> g) & 1ULL) && (int)ctx->gens[(size_t)g * (size_t)ctx->n + (size_t)rep] == rep)
                        nmask |= (1ULL << g);
                if (c11_search_sb(ctx, M + 1, P_next, nn, need - 1, depth + 1, nmask, 0, -1, next_off)) res = 1;
            }
        }
        free(act); free(umask); free(u_orb); free(u_rep); free(u_sz);
    } else {
        for (int i = 0; i < nun && !res; ++i) {
            int rep = P_un[i];
            int br = rep / ctx->m;
            if (br > M + 1) break;
            if (br != M + 1) continue;
            int x_rep = rep - (M + 1) * ctx->m;
            const uint8_t* rr = ctx->mat + (size_t)rep * (size_t)ctx->n;
            int diag_same = 0, no_twin = 0;
            int rep2 = (M + 2) * ctx->m + x_rep;
            if (R_cur >= 2 && rr[rep2] == ctx->col) {
                diag_same = 1;
                no_twin = 1;
                const uint8_t* rr2 = ctx->mat + (size_t)rep2 * (size_t)ctx->n;
                for (int j = 0; j < nun; ++j) {
                    int u = P_un[j];
                    int bu = u / ctx->m;
                    if (bu > M + 1) break;
                    if (bu == M + 1 && u != rep && rr[u] == ctx->col && rr2[u] == ctx->col) { no_twin = 0; break; }
                }
            }
            if (diag_same && no_twin) {
                ctx->chosen[depth] = rep;
                (*ctx->nodes)++;
                int nn = 0;
                for (int j = 0; j < np; ++j) {
                    int u = P[j];
                    if (u == rep || rr[u] != ctx->col) continue;
                    int bu = u / ctx->m;
                    if (bu > M && (u % ctx->m) < x_rep) continue;
                    if (bu > M + 1 && (u % ctx->m) == x_rep) continue;
                    P_next[nn++] = u;
                }
                uint64_t nmask = 0ULL;
                for (int g = 0; g < ctx->ng; ++g)
                    if (((smask >> g) & 1ULL) && (int)ctx->gens[(size_t)g * (size_t)ctx->n + (size_t)rep] == rep)
                        nmask |= (1ULL << g);
                if (c11_search_sb(ctx, M + 1, P_next, nn, need - 1, depth + 1, nmask, free_blk, free_x, next_off)) { res = 1; break; }
                if (!free_blk) {
                    const uint8_t* rr2 = ctx->mat + (size_t)rep2 * (size_t)ctx->n;
                    ctx->chosen[depth] = rep;
                    ctx->chosen[depth + 1] = rep2;
                    (*ctx->nodes)++;
                    int nn2 = 0;
                    for (int j = 0; j < np; ++j) {
                        int u = P[j];
                        int bu = u / ctx->m;
                        if (bu == M + 1 || bu == M + 2) continue;
                        if (rr[u] != ctx->col || rr2[u] != ctx->col) continue;
                        if (bu > M + 2 && (u % ctx->m) <= x_rep) continue;
                        P_next[nn2++] = u;
                    }
                    uint64_t nmask2 = 0ULL;
                    for (int g = 0; g < ctx->ng; ++g)
                        if (((smask >> g) & 1ULL) &&
                            (int)ctx->gens[(size_t)g * (size_t)ctx->n + (size_t)rep] == rep &&
                            (int)ctx->gens[(size_t)g * (size_t)ctx->n + (size_t)rep2] == rep2)
                            nmask2 |= (1ULL << g);
                    if (c11_search_sb(ctx, M + 2, P_next, nn2, need - 2, depth + 2, nmask2, 1, x_rep, next_off)) { res = 1; break; }
                }
            } else {
                ctx->chosen[depth] = rep;
                (*ctx->nodes)++;
                int nn = 0;
                for (int j = 0; j < np; ++j) {
                    int u = P[j];
                    if (u == rep || rr[u] != ctx->col) continue;
                    if (u / ctx->m > M && (u % ctx->m) < x_rep) continue;
                    P_next[nn++] = u;
                }
                uint64_t nmask = 0ULL;
                for (int g = 0; g < ctx->ng; ++g)
                    if (((smask >> g) & 1ULL) && (int)ctx->gens[(size_t)g * (size_t)ctx->n + (size_t)rep] == rep)
                        nmask |= (1ULL << g);
                if (c11_search_sb(ctx, M + 1, P_next, nn, need - 1, depth + 1, nmask, free_blk, free_x, next_off)) res = 1;
            }
        }
    }
    return res;
}

typedef struct {
    int nwQ;
    int A;
    int need_k;
    int allow_shared;
    const uint64_t (*adjX)[32];
    const uint64_t (*adjXb)[32];
    uint64_t* nodes;
    int csz[2052];
} C11BfCtx;

static int c11_bf_chrom_cap(const uint64_t (*g)[32], int nw, const uint64_t rem_in[32], int lim) {
    uint64_t rem[32];
    int nc = 0;
    for (int w = 0; w < nw; ++w) rem[w] = rem_in[w];
    while (nc < lim) {
        uint64_t any = 0ULL;
        for (int w = 0; w < nw; ++w) any |= rem[w];
        if (any == 0ULL) break;
        ++nc;
        uint64_t av[32];
        for (int w = 0; w < nw; ++w) av[w] = rem[w];
        for (int w = 0; w < nw; ++w) {
            while (av[w] != 0ULL) {
                int u = (w << 6) + ctz64(av[w]);
                av[w] &= (av[w] - 1ULL);
                rem[w] &= ~(1ULL << ((unsigned)u & 63u));
                for (int k = w; k < nw; ++k) av[k] &= ~g[u][k];
            }
        }
    }
    return nc;
}

static int c11_bf_chrom_sizes(const uint64_t (*g)[32], int nw, const uint64_t rem_in[32], int* csz, int cap) {
    uint64_t rem[32];
    int nc = 0;
    for (int w = 0; w < nw; ++w) rem[w] = rem_in[w];
    while (nc < cap) {
        uint64_t any = 0ULL;
        for (int w = 0; w < nw; ++w) any |= rem[w];
        if (any == 0ULL) break;
        int sz = 0;
        uint64_t av[32];
        for (int w = 0; w < nw; ++w) av[w] = rem[w];
        for (int w = 0; w < nw; ++w) {
            while (av[w] != 0ULL) {
                int u = (w << 6) + ctz64(av[w]);
                av[w] &= (av[w] - 1ULL);
                rem[w] &= ~(1ULL << ((unsigned)u & 63u));
                ++sz;
                for (int k = w; k < nw; ++k) av[k] &= ~g[u][k];
            }
        }
        csz[nc++] = sz;
    }
    return nc;
}

static int c11_bf_dfs(C11BfCtx* ctx, int r_cur, int sz_cur,
                      const uint64_t cross_p[32], const uint64_t grow_p[32],
                      int next_min, int root_s) {
    int sh_cur = sz_cur - r_cur;
    if (sz_cur >= ctx->need_k || (ctx->allow_shared && root_s && ctx->A + sh_cur >= ctx->need_k)) return 1;
    (*(ctx->nodes))++;
    int nwQ = ctx->nwQ;
    int sw = next_min >> 6, sb = next_min & 63;
    uint64_t cross_hi[32];
    int pg = 0, pc = 0;
    for (int w = 0; w < nwQ; ++w) { cross_hi[w] = 0ULL; pg += popc64(grow_p[w]); }
    if (r_cur < ctx->A) {
        for (int w = sw; w < nwQ; ++w) {
            uint64_t m = cross_p[w] & (w == sw ? (~0ULL << (unsigned)sb) : ~0ULL);
            cross_hi[w] = m;
            pc += popc64(m);
        }
    }
    int ua = sz_cur + pg + pc;
    int us = sh_cur + pg + (pc > 1 ? (pc - 1) : 0);
    if (ua < ctx->need_k && (!ctx->allow_shared || !root_s || ctx->A + us < ctx->need_k)) return 0;
    if (pg + pc >= 4 && pc <= 2048 && pg <= 2048) {
        int chi_g = (pg > 0) ? c11_bf_chrom_cap(ctx->adjXb, nwQ, grow_p, pg) : 0;
        int cap_mm = 0;
        int best_dm = 0;
        if (pc > 0 && r_cur < ctx->A) {
            int nc = c11_bf_chrom_sizes(ctx->adjXb, nwQ, cross_hi, ctx->csz, 2052);
            int rem_b = ctx->A - r_cur;
            int m_lim = c11_bf_chrom_cap(ctx->adjX, nwQ, cross_hi, rem_b);
            int mm = (rem_b < m_lim) ? rem_b : m_lim;
            if (nc < 2052) {
                int c1 = 0, c2 = 0;
                for (int bi = 0; bi < nc; ++bi) {
                    int sz = ctx->csz[bi];
                    cap_mm += (sz < mm) ? sz : mm;
                    if (sz >= c1) { c2 = c1; c1 = sz; }
                    else if (sz > c2) { c2 = sz; }
                }
                if (ctx->allow_shared && root_s && mm >= 1 && c2 >= 1) {
                    int m_opt = (mm < c2) ? mm : c2;
                    int s = 0;
                    for (int bi = 0; bi < nc; ++bi) s += (ctx->csz[bi] < m_opt) ? ctx->csz[bi] : m_opt;
                    if (s - m_opt > best_dm) best_dm = s - m_opt;
                }
            } else {
                cap_mm = pc;
                if (ctx->allow_shared && root_s && mm >= 1 && pc > 1) best_dm = pc - 1;
            }
        }
        if (sz_cur + chi_g + cap_mm < ctx->need_k &&
            (!ctx->allow_shared || !root_s || ctx->A + sh_cur + chi_g + best_dm < ctx->need_k))
            return 0;
    }
    for (int w = 0; w < nwQ; ++w) {
        uint64_t bits = grow_p[w];
        while (bits != 0ULL) {
            int u = (w << 6) + ctz64(bits);
            bits &= (bits - 1ULL);
            uint64_t cr[32], gr[32];
            for (int k = 0; k < nwQ; ++k) { cr[k] = cross_p[k] & ctx->adjX[u][k]; gr[k] = 0ULL; }
            gr[w] = bits & ctx->adjXb[u][w];
            for (int k = w + 1; k < nwQ; ++k) gr[k] = grow_p[k] & ctx->adjXb[u][k];
            if (c11_bf_dfs(ctx, r_cur, sz_cur + 1, cr, gr, next_min, root_s)) return 1;
        }
    }
    if (r_cur < ctx->A) {
        for (int w = sw; w < nwQ; ++w) {
            uint64_t bits = cross_hi[w];
            while (bits != 0ULL) {
                int u = (w << 6) + ctz64(bits);
                bits &= (bits - 1ULL);
                uint64_t cr[32], gr[32];
                for (int k = 0; k < nwQ; ++k) {
                    uint64_t av = cross_p[k];
                    cr[k] = av & ctx->adjX[u][k];
                    gr[k] = (k > w ? av : (k == w ? bits : 0ULL)) & ctx->adjXb[u][k];
                }
                if (c11_bf_dfs(ctx, r_cur + 1, sz_cur + 1, cr, gr, u + 1, root_s)) return 1;
            }
        }
    }
    return 0;
}

static int c11_is_tag_vtrans(const uint8_t* H, int B, uint8_t tag) {
    int is_circ = 1;
    for (int u = 1; u < B && is_circ; ++u)
        for (int v = u + 1; v < B; ++v)
            if ((H[(size_t)u * (size_t)B + (size_t)v] == tag) != (H[v - u] == tag)) { is_circ = 0; break; }
    if (is_circ) return 1;
    int bp = 0, br = 0;
    {
        int tmp = B;
        for (int d = 2; d * d <= tmp; ++d) {
            if ((tmp % d) == 0) { bp = d; while ((tmp % d) == 0) { tmp /= d; ++br; } break; }
        }
        if (tmp > 1) { bp = 0; br = 0; }
    }
    if (bp > 1 && br >= 2) {
        int* nxt = (int*)malloc((size_t)B * sizeof(int));
        if (!nxt) return 0;
        int all_sh = 1;
        int p_pow = 1;
        for (int d = 0; d < br && all_sh; ++d) {
            for (int x = 0; x < B; ++x) {
                int dig = (x / p_pow) % bp;
                nxt[x] = x + ((dig + 1 == bp) ? (-(bp - 1) * p_pow) : p_pow);
            }
            for (int u = 0; u < B && all_sh; ++u) {
                int nu = nxt[u];
                for (int v = u + 1; v < B; ++v) {
                    if ((H[(size_t)u * (size_t)B + (size_t)v] == tag) !=
                        (H[(size_t)nu * (size_t)B + (size_t)nxt[v]] == tag)) { all_sh = 0; break; }
                }
            }
            p_pow *= bp;
        }
        free(nxt);
        if (all_sh) return 1;
    }
    return 0;
}

static int c11_verify_block_fiber_flip_certified_rec(
    const uint8_t* mat, int n, int num_colors, const int* ks, VerifyReport* rep, int depth) {
    uint64_t (*sub)[16] = (uint64_t (*)[16])calloc(1024u, sizeof(*sub));
    uint64_t (*adjX)[32] = (uint64_t (*)[32])calloc(2048u, sizeof(*adjX));
    uint64_t (*adjXb)[32] = (uint64_t (*)[32])calloc(2048u, sizeof(*adjXb));
    if (!sub || !adjX || !adjXb) { free(sub); free(adjX); free(adjXb); return -1; }
    int max_B_lim = (depth == 0) ? 3276 : ((depth == 1) ? 700 : 450);
    for (int B = 2; B <= max_B_lim; ++B) {
        if ((n % B) != 0) continue;
        int q = n / B;
        if (q < 5 || q > 1024) continue;
        unsigned int cmask = 0u;
        for (int x = 0; x < q; ++x) {
            const uint8_t* rx = mat + (size_t)x * (size_t)n;
            for (int y = x + 1; y < q; ++y) cmask |= (1u << (unsigned)rx[y]);
        }
        int c1 = -1, c2 = -1, ccnt = 0;
        for (int c = 0; c < num_colors; ++c) {
            if ((cmask >> (unsigned)c) & 1u) {
                if (ccnt == 0) c1 = c;
                else if (ccnt == 1) c2 = c;
                ++ccnt;
            }
        }
        if (ccnt != 2) continue;
        int prod_ok = 1;
        for (int b = 1; b < B && prod_ok; ++b) {
            int base = b * q;
            for (int x = 0; x < q && prod_ok; ++x) {
                const uint8_t* r0 = mat + (size_t)x * (size_t)n;
                const uint8_t* rb = mat + (size_t)(base + x) * (size_t)n + (size_t)base;
                if (memcmp(r0, rb, (size_t)q) != 0) prod_ok = 0;
            }
        }
        if (!prod_ok) continue;
        uint8_t* H = (uint8_t*)calloc((size_t)B * (size_t)B, 1u);
        if (!H) continue;
        int c_diag = -1;
        for (int b1 = 0; b1 < B && prod_ok; ++b1) {
            int base1 = b1 * q;
            for (int b2 = b1 + 1; b2 < B && prod_ok; ++b2) {
                int base2 = b2 * q;
                int c00 = (int)mat[(size_t)base1 * (size_t)n + (size_t)base2];
                if (c00 != c1 && c00 != c2) {
                    uint8_t u00 = (uint8_t)c00;
                    for (int x = 0; x < q && prod_ok; ++x) {
                        const uint8_t* r = mat + (size_t)(base1 + x) * (size_t)n + (size_t)base2;
                        for (int y = 0; y < q; ++y) {
                            if (r[y] != u00) { prod_ok = 0; break; }
                        }
                    }
                    H[b1 * B + b2] = u00;
                    H[b2 * B + b1] = u00;
                } else {
                    if (c_diag < 0) c_diag = c00;
                    else if (c00 != c_diag) { prod_ok = 0; break; }
                    uint8_t ud = (uint8_t)c_diag, u1 = (uint8_t)c1, u2 = (uint8_t)c2;
                    for (int x = 0; x < q && prod_ok; ++x) {
                        const uint8_t* r0 = mat + (size_t)x * (size_t)n;
                        const uint8_t* r = mat + (size_t)(base1 + x) * (size_t)n + (size_t)base2;
                        for (int y = 0; y < q; ++y) {
                            uint8_t ec = (x == y) ? ud : ((r0[y] == u1) ? u2 : u1);
                            if (r[y] != ec) { prod_ok = 0; break; }
                        }
                    }
                    H[b1 * B + b2] = 255u;
                    H[b2 * B + b1] = 255u;
                }
            }
        }
        if (!prod_ok) { free(H); continue; }

        /* Exact quotient verification (recursive depth-2 for compound H, or vertex-transitive / direct Tomita MCQ) */
        int vs[1024];
        int chosen[64];
        int A = 1;
        int quotient_done = 0;
        if (depth < 2 && num_colors >= 3 && B >= 25 && (!c11_is_tag_vtrans(H, B, 255u) || B > 1024)) {
            int orig_col[8], map_col[8], n_ns = 0;
            for (int c = 0; c < num_colors; ++c) {
                if (c == c1 || c == c2) { map_col[c] = -1; continue; }
                orig_col[n_ns] = c;
                map_col[c] = n_ns++;
            }
            int sp_slot = n_ns;
            int sub_C = n_ns + 1;
            uint8_t* H_sub = (uint8_t*)calloc((size_t)B * (size_t)B, 1u);
            if (H_sub) {
                for (int u = 0; u < B; ++u) {
                    for (int v = u + 1; v < B; ++v) {
                        uint8_t hv = H[(size_t)u * (size_t)B + (size_t)v];
                        uint8_t sc = (hv == 255u) ? (uint8_t)sp_slot : (uint8_t)map_col[hv];
                        H_sub[(size_t)u * (size_t)B + (size_t)v] = sc;
                        H_sub[(size_t)v * (size_t)B + (size_t)u] = sc;
                    }
                }
                int ks_sub[8];
                for (int i = 0; i < n_ns; ++i) ks_sub[i] = ks[orig_col[i]];
                ks_sub[sp_slot] = B + 1;
                VerifyReport srep;
                memset(&srep, 0, sizeof(srep));
                srep.fail_color = -1;
                int rec_rc = c11_verify_block_fiber_flip_certified_rec(H_sub, B, sub_C, ks_sub, &srep, depth + 1);
                rep->nodes_visited += srep.nodes_visited;
                if (rec_rc == 0) {
                    rep->fail_color = (srep.fail_color >= 0 && srep.fail_color < n_ns) ? orig_col[srep.fail_color] : -1;
                    rep->reason = "contains forbidden monochromatic clique";
                    free(H_sub); free(H); free(sub); free(adjX); free(adjXb);
                    return 0;
                }
                if (rec_rc == 1) {
                    int all_sp = 1;
                    for (int u = 0; u < B && all_sp; ++u)
                        for (int v = u + 1; v < B; ++v)
                            if (H[(size_t)u * (size_t)B + (size_t)v] != 255u) { all_sp = 0; break; }
                    if (all_sp) {
                        A = B;
                    } else {
                        int ks_a[8];
                        for (int i = 0; i < n_ns; ++i) ks_a[i] = B + 1;
                        int lo = 1, hi = (B < 36) ? B : 36;
                        while (hi < B) {
                            ks_a[sp_slot] = hi + 1;
                            VerifyReport tr; memset(&tr, 0, sizeof(tr)); tr.fail_color = -1;
                            int r2 = c11_verify_block_fiber_flip_certified_rec(H_sub, B, sub_C, ks_a, &tr, depth + 1);
                            rep->nodes_visited += tr.nodes_visited;
                            if (r2 == 1) break;
                            lo = hi + 1;
                            hi = (hi * 2 < B) ? (hi * 2) : B;
                        }
                        while (lo < hi) {
                            int mid = lo + (hi - lo) / 2;
                            ks_a[sp_slot] = mid + 1;
                            VerifyReport tr; memset(&tr, 0, sizeof(tr)); tr.fail_color = -1;
                            int r2 = c11_verify_block_fiber_flip_certified_rec(H_sub, B, sub_C, ks_a, &tr, depth + 1);
                            rep->nodes_visited += tr.nodes_visited;
                            if (r2 == 1) hi = mid;
                            else lo = mid + 1;
                        }
                        A = lo;
                    }
                    quotient_done = 1;
                }
                free(H_sub);
            }
        }

        if (!quotient_done) {
            int fit_ok = 1;
            for (int c = 0; c < num_colors; ++c) {
                if (c == c1 || c == c2) continue;
                if (ks[c] > B) continue;
                uint8_t tag = (uint8_t)c;
                int vt = c11_is_tag_vtrans(H, B, tag);
                int M = 0, eff_k = ks[c];
                if (vt) {
                    for (int v = 1; v < B; ++v) {
                        if (H[v] == tag) {
                            if (M >= 1024) { fit_ok = 0; break; }
                            vs[M++] = v;
                        }
                    }
                    eff_k = ks[c] - 1;
                } else {
                    if (B > 1024) { fit_ok = 0; break; }
                    for (int v = 0; v < B; ++v) vs[M++] = v;
                }
                if (!fit_ok) break;
                if (M >= eff_k && eff_k >= 1) {
                    int nwH = (M + 63) >> 6;
                    uint64_t all[16];
                    memset(all, 0, sizeof(all));
                    memset(sub, 0, (size_t)M * sizeof(*sub));
                    for (int i = 0; i < M; ++i) {
                        all[(unsigned)i >> 6] |= (1ULL << ((unsigned)i & 63u));
                        for (int j = i + 1; j < M; ++j) {
                            if (H[(size_t)vs[i] * (size_t)B + (size_t)vs[j]] == tag) {
                                sub[i][(unsigned)j >> 6] |= (1ULL << ((unsigned)j & 63u));
                                sub[j][(unsigned)i >> 6] |= (1ULL << ((unsigned)i & 63u));
                            }
                        }
                    }
                    if (find_bit1024_tomita_mcq(sub, nwH, all, eff_k, chosen, 0, &rep->nodes_visited)) {
                        rep->fail_color = c;
                        rep->reason = "contains forbidden monochromatic clique";
                        free(H); free(sub); free(adjX); free(adjXb);
                        return 0;
                    }
                }
            }
            if (!fit_ok) { free(H); continue; }

            /* Exact A = omega(H_split) */
            A = 1;
            int all_sp = 1;
            for (int u = 0; u < B && all_sp; ++u)
                for (int v = u + 1; v < B; ++v)
                    if (H[(size_t)u * (size_t)B + (size_t)v] != 255u) { all_sp = 0; break; }
            if (all_sp) {
                A = B;
            } else {
                int vt = c11_is_tag_vtrans(H, B, 255u);
                int M = 0;
                if (vt) {
                    for (int v = 1; v < B; ++v) {
                        if (H[v] == 255u) {
                            if (M >= 1024) { fit_ok = 0; break; }
                            vs[M++] = v;
                        }
                    }
                } else {
                    if (B > 1024) fit_ok = 0;
                    else for (int v = 0; v < B; ++v) vs[M++] = v;
                }
                if (!fit_ok) { free(H); continue; }
                int nwH = (M + 63) >> 6;
                uint64_t all[16];
                memset(all, 0, sizeof(all));
                memset(sub, 0, (size_t)M * sizeof(*sub));
                for (int i = 0; i < M; ++i) {
                    all[(unsigned)i >> 6] |= (1ULL << ((unsigned)i & 63u));
                    for (int j = i + 1; j < M; ++j) {
                        if (H[(size_t)vs[i] * (size_t)B + (size_t)vs[j]] == 255u) {
                            sub[i][(unsigned)j >> 6] |= (1ULL << ((unsigned)j & 63u));
                            sub[j][(unsigned)i >> 6] |= (1ULL << ((unsigned)i & 63u));
                        }
                    }
                }
                int lo = 1;
                while (lo < M && find_bit1024_tomita_mcq(sub, nwH, all, lo + 1, chosen, 0, &rep->nodes_visited)) ++lo;
                A = vt ? (M > 0 ? lo + 1 : 1) : lo;
            }
        }
        free(H);

        /* Extract G_in (q x q) and edge-check fiber automorphisms */
        uint8_t* gin = (uint8_t*)malloc((size_t)q * (size_t)q);
        uint16_t* tgens = (uint16_t*)malloc(16u * (size_t)q * sizeof(uint16_t));
        uint16_t* sgens = (uint16_t*)malloc(16u * (size_t)q * sizeof(uint16_t));
        uint16_t* pcand = (uint16_t*)malloc((size_t)q * sizeof(uint16_t));
        uint8_t* pseen = (uint8_t*)malloc((size_t)q);
        int* vo = (int*)malloc((size_t)q * sizeof(int));
        int* vr = (int*)malloc((size_t)q * sizeof(int));
        int* vz = (int*)malloc((size_t)q * sizeof(int));
        int* so = (int*)malloc((size_t)q * sizeof(int));
        int* sr = (int*)malloc((size_t)q * sizeof(int));
        int* sz = (int*)malloc((size_t)q * sizeof(int));
        if (!gin || !tgens || !sgens || !pcand || !pseen || !vo || !vr || !vz || !so || !sr || !sz) {
            free(gin); free(tgens); free(sgens); free(pcand); free(pseen);
            free(vo); free(vr); free(vz); free(so); free(sr); free(sz);
            free(sub); free(adjX); free(adjXb);
            return -1;
        }
        for (int x = 0; x < q; ++x) memcpy(gin + (size_t)x * (size_t)q, mat + (size_t)x * (size_t)n, (size_t)q);
        int ntg = 0, nsg = 0;
        for (int x = 0; x < q; ++x) pcand[x] = (uint16_t)((x + 1) % q);
        if (c11_is_valid_aut(gin, q, pcand, pseen)) {
            memcpy(tgens + (size_t)ntg * (size_t)q, pcand, (size_t)q * sizeof(uint16_t));
            ++ntg;
        }
        int pp = 0, pr = 0;
        {
            int tmp = q;
            for (int d = 2; d * d <= tmp; ++d) {
                if ((tmp % d) == 0) { pp = d; while ((tmp % d) == 0) { tmp /= d; ++pr; } break; }
            }
            if (tmp > 1 && pp == 0) { pp = tmp; pr = 1; }
            else if (tmp > 1) { pp = 0; pr = 0; }
        }
        if (pp > 1 && pr >= 2) {
            int p_pow = 1;
            for (int d = 0; d < pr && ntg < 16; ++d) {
                for (int x = 0; x < q; ++x) {
                    int dig = (x / p_pow) % pp;
                    pcand[x] = (uint16_t)(x + ((dig + 1 == pp) ? (-(pp - 1) * p_pow) : p_pow));
                }
                if (c11_is_valid_aut(gin, q, pcand, pseen)) {
                    memcpy(tgens + (size_t)ntg * (size_t)q, pcand, (size_t)q * sizeof(uint16_t));
                    ++ntg;
                }
                p_pow *= pp;
            }
        }
        int n_vorb = 0;
        c11_compute_orbits(q, tgens, ntg, NULL, vo, vr, vz, &n_vorb);
        for (int a = 2; a < q && nsg < 8; ++a) {
            if (c11_gcd(a, q) != 1) continue;
            for (int x = 0; x < q; ++x) pcand[x] = (uint16_t)(((long long)a * (long long)x) % (long long)q);
            if (pcand[0] == 0u && c11_is_valid_aut(gin, q, pcand, pseen)) {
                int b_so = q, a_so = q;
                c11_compute_orbits(q, sgens, nsg, NULL, so, sr, sz, &b_so);
                memcpy(sgens + (size_t)nsg * (size_t)q, pcand, (size_t)q * sizeof(uint16_t));
                c11_compute_orbits(q, sgens, nsg + 1, NULL, so, sr, sz, &a_so);
                if (a_so < b_so) ++nsg;
            }
        }
        if (pp > 1 && pr >= 2) {
            for (int a = 2; a < pp && nsg < 10; ++a) {
                for (int x = 0; x < q; ++x) {
                    int t = x, rv = 0, pw = 1;
                    for (int d = 0; d < pr; ++d) { rv += (((t % pp) * a) % pp) * pw; t /= pp; pw *= pp; }
                    pcand[x] = (uint16_t)rv;
                }
                if (pcand[0] == 0u && c11_is_valid_aut(gin, q, pcand, pseen)) {
                    int b_so = q, a_so = q;
                    c11_compute_orbits(q, sgens, nsg, NULL, so, sr, sz, &b_so);
                    memcpy(sgens + (size_t)nsg * (size_t)q, pcand, (size_t)q * sizeof(uint16_t));
                    c11_compute_orbits(q, sgens, nsg + 1, NULL, so, sr, sz, &a_so);
                    if (a_so < b_so) ++nsg;
                }
            }
            if (pr == 2 && pp <= 31) {
                for (int c01 = 1; c01 < pp && nsg < 10; ++c01) {
                    for (int c11 = 0; c11 < pp && nsg < 10; ++c11) {
                        for (int x0 = 0; x0 < pp; ++x0)
                            for (int x1 = 0; x1 < pp; ++x1) {
                                int y0 = (c01 * x1) % pp;
                                int y1 = (x0 + c11 * x1) % pp;
                                pcand[x0 + x1 * pp] = (uint16_t)(y0 + y1 * pp);
                            }
                        if (pcand[0] == 0u && c11_is_valid_aut(gin, q, pcand, pseen)) {
                            int b_so = q, a_so = q;
                            c11_compute_orbits(q, sgens, nsg, NULL, so, sr, sz, &b_so);
                            memcpy(sgens + (size_t)nsg * (size_t)q, pcand, (size_t)q * sizeof(uint16_t));
                            c11_compute_orbits(q, sgens, nsg + 1, NULL, so, sr, sz, &a_so);
                            if (a_so < b_so) ++nsg;
                        }
                    }
                }
            }
        }

        int nwQ = (q + 63) >> 6;
        int split_cs[2];
        split_cs[0] = c1; split_cs[1] = c2;
        int failed = 0;
        for (int sci = 0; sci < 2 && !failed; ++sci) {
            int col = split_cs[sci];
            int need_k = ks[col];
            if (need_k > n) continue;
            int allow_shared = (col == c_diag) ? 1 : 0;
            if (allow_shared && A >= need_k) {
                rep->fail_color = col; rep->nodes_visited++; rep->reason = "contains forbidden monochromatic clique";
                failed = 1; break;
            }
            memset(adjX, 0, (size_t)q * sizeof(*adjX));
            memset(adjXb, 0, (size_t)q * sizeof(*adjXb));
            for (int u = 0; u < q; ++u) {
                for (int v = u + 1; v < q; ++v) {
                    if ((int)gin[(size_t)u * (size_t)q + (size_t)v] == col) {
                        adjXb[u][(unsigned)v >> 6] |= (1ULL << ((unsigned)v & 63u));
                        adjXb[v][(unsigned)u >> 6] |= (1ULL << ((unsigned)u & 63u));
                    } else {
                        adjX[u][(unsigned)v >> 6] |= (1ULL << ((unsigned)v & 63u));
                        adjX[v][(unsigned)u >> 6] |= (1ULL << ((unsigned)u & 63u));
                    }
                }
            }
            C11BfCtx bctx;
            bctx.nwQ = nwQ; bctx.A = A; bctx.need_k = need_k; bctx.allow_shared = allow_shared;
            bctx.adjX = (const uint64_t (*)[32])adjX;
            bctx.adjXb = (const uint64_t (*)[32])adjXb;
            bctx.nodes = &rep->nodes_visited;
            for (int oi = 0; oi < n_vorb && !failed; ++oi) {
                int v0 = vr[oi];
                int n_sorb = 0;
                c11_compute_orbits(q, sgens, (v0 == 0) ? nsg : 0, NULL, so, sr, sz, &n_sorb);
                if (A >= 2) {
                    for (int si = 0; si < n_sorb && !failed; ++si) {
                        int vs = sr[si];
                        if (vs == v0 || !((adjX[v0][(unsigned)vs >> 6] >> ((unsigned)vs & 63u)) & 1ULL)) continue;
                        uint64_t allowed[32], cr[32], gr[32];
                        memset(allowed, 0, sizeof(allowed));
                        for (int v = 0; v < q; ++v)
                            if (v != v0 && v != vs && so[v] >= si && ((adjX[v0][(unsigned)v >> 6] >> ((unsigned)v & 63u)) & 1ULL))
                                allowed[(unsigned)v >> 6] |= (1ULL << ((unsigned)v & 63u));
                        for (int w = 0; w < nwQ; ++w) { cr[w] = allowed[w] & adjX[vs][w]; gr[w] = allowed[w] & adjXb[vs][w]; }
                        if (c11_bf_dfs(&bctx, 2, 2, cr, gr, 0, 1)) {
                            rep->fail_color = col; rep->reason = "contains forbidden monochromatic clique"; failed = 1;
                        }
                    }
                }
                for (int si = 0; si < n_sorb && !failed; ++si) {
                    int vs = sr[si];
                    if (vs == v0 || !((adjXb[v0][(unsigned)vs >> 6] >> ((unsigned)vs & 63u)) & 1ULL)) continue;
                    uint64_t allowed_v1[32], cr[32], gr[32];
                    memset(allowed_v1, 0, sizeof(allowed_v1));
                    for (int v = 0; v < q; ++v)
                        if (v != v0 && v != vs && so[v] >= si && ((adjXb[v0][(unsigned)v >> 6] >> ((unsigned)v & 63u)) & 1ULL))
                            allowed_v1[(unsigned)v >> 6] |= (1ULL << ((unsigned)v & 63u));
                    for (int w = 0; w < nwQ; ++w) { cr[w] = adjX[v0][w] & adjX[vs][w]; gr[w] = allowed_v1[w] & adjXb[vs][w]; }
                    if (c11_bf_dfs(&bctx, 1, 2, cr, gr, 0, 0)) {
                        rep->fail_color = col; rep->reason = "contains forbidden monochromatic clique"; failed = 1;
                    }
                }
            }
        }
        free(gin); free(tgens); free(sgens); free(pcand); free(pseen);
        free(vo); free(vr); free(vz); free(so); free(sr); free(sz);
        free(sub); free(adjX); free(adjXb);
        return failed ? 0 : 1;
    }
    free(sub); free(adjX); free(adjXb);
    return -1;
}

static int c11_verify_block_fiber_flip_certified(
    const uint8_t* mat, int n, int num_colors, const int* ks, VerifyReport* rep) {
    return c11_verify_block_fiber_flip_certified_rec(mat, n, num_colors, ks, rep, 0);
}

/* Zero-assumption single-layer block-fiber flip verifier on explicit q x q 2-color matrix gin */
static int c11_verify_single_fiber_flip_pair(
    const uint8_t* gin, int q, int A, int k_c1, int k_c2, uint64_t* out_nodes) {
    if (!gin || q < 5 || q > 2048 || A < 1 || A > 36) return 0;
    for (int i = 0; i < q; ++i) {
        if (gin[(size_t)i * (size_t)q + (size_t)i] != 0u) return 0;
        for (int j = i + 1; j < q; ++j) {
            uint8_t a = gin[(size_t)i * (size_t)q + (size_t)j];
            uint8_t b = gin[(size_t)j * (size_t)q + (size_t)i];
            if (a != b || a > 1u) return 0;
        }
    }
    uint64_t (*adjX)[32] = (uint64_t (*)[32])calloc((size_t)q, sizeof(*adjX));
    uint64_t (*adjXb)[32] = (uint64_t (*)[32])calloc((size_t)q, sizeof(*adjXb));
    uint16_t* tgens = (uint16_t*)malloc(16u * (size_t)q * sizeof(uint16_t));
    uint16_t* sgens = (uint16_t*)malloc(16u * (size_t)q * sizeof(uint16_t));
    uint16_t* pcand = (uint16_t*)malloc((size_t)q * sizeof(uint16_t));
    uint8_t* pseen = (uint8_t*)malloc((size_t)q);
    int* vo = (int*)malloc((size_t)q * sizeof(int));
    int* vr = (int*)malloc((size_t)q * sizeof(int));
    int* vz = (int*)malloc((size_t)q * sizeof(int));
    int* so = (int*)malloc((size_t)q * sizeof(int));
    int* sr = (int*)malloc((size_t)q * sizeof(int));
    int* sz = (int*)malloc((size_t)q * sizeof(int));
    if (!adjX || !adjXb || !tgens || !sgens || !pcand || !pseen || !vo || !vr || !vz || !so || !sr || !sz) {
        free(adjX); free(adjXb); free(tgens); free(sgens); free(pcand); free(pseen);
        free(vo); free(vr); free(vz); free(so); free(sr); free(sz);
        return 0;
    }
    int ntg = 0, nsg = 0;
    for (int x = 0; x < q; ++x) pcand[x] = (uint16_t)((x + 1) % q);
    if (c11_is_valid_aut(gin, q, pcand, pseen)) {
        memcpy(tgens + (size_t)ntg * (size_t)q, pcand, (size_t)q * sizeof(uint16_t));
        ++ntg;
    }
    int pp = 0, pr = 0;
    {
        int tmp = q;
        for (int d = 2; d * d <= tmp; ++d) {
            if ((tmp % d) == 0) { pp = d; while ((tmp % d) == 0) { tmp /= d; ++pr; } break; }
        }
        if (tmp > 1 && pp == 0) { pp = tmp; pr = 1; }
        else if (tmp > 1) { pp = 0; pr = 0; }
    }
    if (pp > 1 && pr >= 2) {
        int p_pow = 1;
        for (int d = 0; d < pr && ntg < 16; ++d) {
            for (int x = 0; x < q; ++x) {
                int dig = (x / p_pow) % pp;
                pcand[x] = (uint16_t)(x + ((dig + 1 == pp) ? (-(pp - 1) * p_pow) : p_pow));
            }
            if (c11_is_valid_aut(gin, q, pcand, pseen)) {
                memcpy(tgens + (size_t)ntg * (size_t)q, pcand, (size_t)q * sizeof(uint16_t));
                ++ntg;
            }
            p_pow *= pp;
        }
    }
    int n_vorb = 0;
    c11_compute_orbits(q, tgens, ntg, NULL, vo, vr, vz, &n_vorb);
    for (int a = 2; a < q && nsg < 8; ++a) {
        if (c11_gcd(a, q) != 1) continue;
        for (int x = 0; x < q; ++x) pcand[x] = (uint16_t)(((long long)a * (long long)x) % (long long)q);
        if (pcand[0] == 0u && c11_is_valid_aut(gin, q, pcand, pseen)) {
            int b_so = q, a_so = q;
            c11_compute_orbits(q, sgens, nsg, NULL, so, sr, sz, &b_so);
            memcpy(sgens + (size_t)nsg * (size_t)q, pcand, (size_t)q * sizeof(uint16_t));
            c11_compute_orbits(q, sgens, nsg + 1, NULL, so, sr, sz, &a_so);
            if (a_so < b_so) ++nsg;
        }
    }
    if (pp > 1 && pr >= 2) {
        for (int a = 2; a < pp && nsg < 10; ++a) {
            for (int x = 0; x < q; ++x) {
                int t = x, rv = 0, pw = 1;
                for (int d = 0; d < pr; ++d) { rv += (((t % pp) * a) % pp) * pw; t /= pp; pw *= pp; }
                pcand[x] = (uint16_t)rv;
            }
            if (pcand[0] == 0u && c11_is_valid_aut(gin, q, pcand, pseen)) {
                int b_so = q, a_so = q;
                c11_compute_orbits(q, sgens, nsg, NULL, so, sr, sz, &b_so);
                memcpy(sgens + (size_t)nsg * (size_t)q, pcand, (size_t)q * sizeof(uint16_t));
                c11_compute_orbits(q, sgens, nsg + 1, NULL, so, sr, sz, &a_so);
                if (a_so < b_so) ++nsg;
            }
        }
        if (pr == 2 && pp <= 31) {
            for (int c01 = 1; c01 < pp && nsg < 10; ++c01) {
                for (int c11 = 0; c11 < pp && nsg < 10; ++c11) {
                    for (int x0 = 0; x0 < pp; ++x0)
                        for (int x1 = 0; x1 < pp; ++x1) {
                            int y0 = (c01 * x1) % pp;
                            int y1 = (x0 + c11 * x1) % pp;
                            pcand[x0 + x1 * pp] = (uint16_t)(y0 + y1 * pp);
                        }
                    if (pcand[0] == 0u && c11_is_valid_aut(gin, q, pcand, pseen)) {
                        int b_so = q, a_so = q;
                        c11_compute_orbits(q, sgens, nsg, NULL, so, sr, sz, &b_so);
                        memcpy(sgens + (size_t)nsg * (size_t)q, pcand, (size_t)q * sizeof(uint16_t));
                        c11_compute_orbits(q, sgens, nsg + 1, NULL, so, sr, sz, &a_so);
                        if (a_so < b_so) ++nsg;
                    }
                }
            }
        }
    }
    int nwQ = (q + 63) >> 6;
    int need_ks[2];
    need_ks[0] = k_c1; need_ks[1] = k_c2;
    int failed = 0;
    for (int sci = 0; sci < 2 && !failed; ++sci) {
        int need_k = need_ks[sci];
        if (need_k <= 1) { failed = 1; break; }
        int allow_shared = (sci == 1) ? 1 : 0;
        if (allow_shared && A >= need_k) { (*out_nodes)++; failed = 1; break; }
        memset(adjX, 0, (size_t)q * sizeof(*adjX));
        memset(adjXb, 0, (size_t)q * sizeof(*adjXb));
        for (int u = 0; u < q; ++u) {
            for (int v = u + 1; v < q; ++v) {
                if ((int)gin[(size_t)u * (size_t)q + (size_t)v] == sci) {
                    adjXb[u][(unsigned)v >> 6] |= (1ULL << ((unsigned)v & 63u));
                    adjXb[v][(unsigned)u >> 6] |= (1ULL << ((unsigned)u & 63u));
                } else {
                    adjX[u][(unsigned)v >> 6] |= (1ULL << ((unsigned)v & 63u));
                    adjX[v][(unsigned)u >> 6] |= (1ULL << ((unsigned)u & 63u));
                }
            }
        }
        C11BfCtx bctx;
        bctx.nwQ = nwQ; bctx.A = A; bctx.need_k = need_k; bctx.allow_shared = allow_shared;
        bctx.adjX = (const uint64_t (*)[32])adjX;
        bctx.adjXb = (const uint64_t (*)[32])adjXb;
        bctx.nodes = out_nodes;
        for (int oi = 0; oi < n_vorb && !failed; ++oi) {
            int v0 = vr[oi];
            int n_sorb = 0;
            c11_compute_orbits(q, sgens, (v0 == 0) ? nsg : 0, NULL, so, sr, sz, &n_sorb);
            if (A >= 2) {
                for (int si = 0; si < n_sorb && !failed; ++si) {
                    int vs = sr[si];
                    if (vs == v0 || !((adjX[v0][(unsigned)vs >> 6] >> ((unsigned)vs & 63u)) & 1ULL)) continue;
                    uint64_t allowed[32], cr[32], gr[32];
                    memset(allowed, 0, sizeof(allowed));
                    for (int v = 0; v < q; ++v)
                        if (v != v0 && v != vs && so[v] >= si && ((adjX[v0][(unsigned)v >> 6] >> ((unsigned)v & 63u)) & 1ULL))
                            allowed[(unsigned)v >> 6] |= (1ULL << ((unsigned)v & 63u));
                    for (int w = 0; w < nwQ; ++w) { cr[w] = allowed[w] & adjX[vs][w]; gr[w] = allowed[w] & adjXb[vs][w]; }
                    if (c11_bf_dfs(&bctx, 2, 2, cr, gr, 0, 1)) failed = 1;
                }
            }
            for (int si = 0; si < n_sorb && !failed; ++si) {
                int vs = sr[si];
                if (vs == v0 || !((adjXb[v0][(unsigned)vs >> 6] >> ((unsigned)vs & 63u)) & 1ULL)) continue;
                uint64_t allowed_v1[32], cr[32], gr[32];
                memset(allowed_v1, 0, sizeof(allowed_v1));
                for (int v = 0; v < q; ++v)
                    if (v != v0 && v != vs && so[v] >= si && ((adjXb[v0][(unsigned)v >> 6] >> ((unsigned)v & 63u)) & 1ULL))
                        allowed_v1[(unsigned)v >> 6] |= (1ULL << ((unsigned)v & 63u));
                for (int w = 0; w < nwQ; ++w) { cr[w] = adjX[v0][w] & adjX[vs][w]; gr[w] = allowed_v1[w] & adjXb[vs][w]; }
                if (c11_bf_dfs(&bctx, 1, 2, cr, gr, 0, 0)) failed = 1;
            }
        }
    }
    free(adjX); free(adjXb); free(tgens); free(sgens); free(pcand); free(pseen);
    free(vo); free(vr); free(vz); free(so); free(sr); free(sz);
    return failed ? 0 : 1;
}

static int verify_matrix_large4096_certified(const uint8_t* mat, int n, int num_colors, const int* ks,
                                             VerifyReport* rep) {
    /* Discover candidate automorphisms and exhaustively verify every single one across all n*(n-1)/2 edges */
    enum { MAX_GENS = 60 };
    uint16_t* gens = (uint16_t*)malloc((size_t)MAX_GENS * (size_t)n * sizeof(uint16_t));
    uint16_t* cand = (uint16_t*)malloc((size_t)n * sizeof(uint16_t));
    uint8_t* seen = (uint8_t*)malloc((size_t)n);
    uint8_t* mask = (uint8_t*)malloc((size_t)n);
    int* v_orb = (int*)malloc((size_t)n * sizeof(int));
    int* v_rep = (int*)malloc((size_t)n * sizeof(int));
    int* v_sz = (int*)malloc((size_t)n * sizeof(int));
    int* s_orb = (int*)malloc((size_t)n * sizeof(int));
    int* s_rep = (int*)malloc((size_t)n * sizeof(int));
    int* s_sz = (int*)malloc((size_t)n * sizeof(int));
    uint16_t* stab = (uint16_t*)malloc((size_t)MAX_GENS * (size_t)n * sizeof(uint16_t));
    int* nbr = (int*)malloc((size_t)n * sizeof(int));
    int* cn2 = (int*)malloc((size_t)n * sizeof(int));
    int* cn3 = (int*)malloc((size_t)n * sizeof(int));
    uint64_t (*sub)[16] = (uint64_t (*)[16])calloc(1024u, sizeof(*sub));
    if (!gens || !cand || !seen || !mask || !v_orb || !v_rep || !v_sz ||
        !s_orb || !s_rep || !s_sz || !stab || !nbr || !cn2 || !cn3 || !sub) {
        free(gens); free(cand); free(seen); free(mask); free(v_orb); free(v_rep); free(v_sz);
        free(s_orb); free(s_rep); free(s_sz); free(stab); free(nbr); free(cn2); free(cn3); free(sub);
        rep->reason = "oom";
        return 0;
    }
    /* Fast sound refutation probe on boundary intervals (only rejects with explicitly verified clique) */
    for (int c = 0; c < num_colors; ++c) {
        int k = ks[c];
        if (k > n) continue;
        int starts[2];
        starts[0] = 0;
        starts[1] = n - k;
        for (int si = 0; si < 2; ++si) {
            int st = starts[si];
            int ok_clq = 1;
            for (int i = 0; i < k && ok_clq; ++i)
                for (int j = i + 1; j < k; ++j)
                    if (mat[(size_t)(st + i) * (size_t)n + (size_t)(st + j)] != (uint8_t)c) { ok_clq = 0; break; }
            if (ok_clq) {
                rep->fail_color = c;
                rep->fail_clique_len = k;
                for (int i = 0; i < k; ++i) rep->fail_clique[i] = st + i;
                rep->nodes_visited += 1ULL;
                rep->reason = "contains forbidden monochromatic clique";
                free(gens); free(cand); free(seen); free(mask); free(v_orb); free(v_rep); free(v_sz);
                free(s_orb); free(s_rep); free(s_sz); free(stab); free(nbr); free(cn2); free(cn3); free(sub);
                return 0;
            }
        }
    }
    /* Zero-assumption edge-checked block-fiber flip product verifier (covers all 2c/3c/4c H x_flip G up to N=16384!) */
    {
        int bf_rc = c11_verify_block_fiber_flip_certified(mat, n, num_colors, ks, rep);
        if (bf_rc >= 0) {
            free(gens); free(cand); free(seen); free(mask); free(v_orb); free(v_rep); free(v_sz);
            free(s_orb); free(s_rep); free(s_sz); free(stab); free(nbr); free(cn2); free(cn3); free(sub);
            return bf_rc;
        }
    }
    /* Fast sound S_B block-symmetry detector: prove S_B <= Aut(G) by checking all B-1 adjacent block swaps edge-by-edge */
    int best_B = 0;
    int ng = 0;
    for (int B = 36; B >= 3; --B) {
        if ((n % B) != 0) continue;
        int m = n / B;
        if (m < 3) continue;
        int all_ok = 1;
        int tmp_ng = 0;
        for (int b = 0; b < B - 1; ++b) {
            for (int i = 0; i < n; ++i) cand[i] = (uint16_t)i;
            for (int x = 0; x < m; ++x) {
                cand[b * m + x] = (uint16_t)((b + 1) * m + x);
                cand[(b + 1) * m + x] = (uint16_t)(b * m + x);
            }
            if (!c11_is_valid_aut(mat, n, cand, seen)) { all_ok = 0; break; }
            memcpy(gens + (size_t)tmp_ng * (size_t)n, cand, (size_t)n * sizeof(uint16_t));
            ++tmp_ng;
        }
        if (all_ok) { best_B = B; ng = tmp_ng; break; }
    }
    if (best_B >= 3) {
        int B = best_B;
        int m = n / B;
        int n_swaps = B - 1;
        for (int b = 0; b < B; ++b)
            for (int x = 0; x < m; ++x)
                cand[b * m + x] = (uint16_t)(b * m + ((x + 1) % m));
        if (ng < MAX_GENS && c11_is_valid_aut(mat, n, cand, seen)) {
            memcpy(gens + (size_t)ng * (size_t)n, cand, (size_t)n * sizeof(uint16_t));
            ++ng;
            int added_mul = 0;
            for (int a = 2; a < m && added_mul < 6 && ng < MAX_GENS; ++a) {
                if (c11_gcd(a, m) != 1) continue;
                for (int b = 0; b < B; ++b)
                    for (int x = 0; x < m; ++x)
                        cand[b * m + x] = (uint16_t)(b * m + (int)(((long long)a * (long long)x) % (long long)m));
                if (c11_is_valid_aut(mat, n, cand, seen)) {
                    int ns0 = 0;
                    for (int g = 0; g < ng; ++g)
                        if (gens[(size_t)g * (size_t)n] == 0u) {
                            memcpy(stab + (size_t)ns0 * (size_t)n, gens + (size_t)g * (size_t)n, (size_t)n * sizeof(uint16_t));
                            ++ns0;
                        }
                    int before_so = n, after_so = n;
                    c11_compute_orbits(n, stab, ns0, NULL, s_orb, s_rep, s_sz, &before_so);
                    memcpy(stab + (size_t)ns0 * (size_t)n, cand, (size_t)n * sizeof(uint16_t));
                    c11_compute_orbits(n, stab, ns0 + 1, NULL, s_orb, s_rep, s_sz, &after_so);
                    if (after_so < before_so) {
                        memcpy(gens + (size_t)ng * (size_t)n, cand, (size_t)n * sizeof(uint16_t));
                        ++ng; ++added_mul;
                    }
                }
            }
        }
        int n_vorb = 0;
        c11_compute_orbits(n, gens, ng, NULL, v_orb, v_rep, v_sz, &n_vorb);
        fprintf(stderr, "[ISO-C11-SB] n=%d B=%d m=%d verified_gens=%d (S_%d proved) vertex_orbits=%d (each edge-checked on all %zu edges)\n",
                n, B, m, ng, B, n_vorb, (size_t)n * (size_t)(n - 1) / 2u);
        int found = 0;
        int chosen[32];
        int fail_c = -1;
        uint64_t extra_mask = (ng > n_swaps) ? (((1ULL << ng) - 1ULL) & ~((1ULL << n_swaps) - 1ULL)) : 0ULL;
        int* sb_scratch = (int*)malloc((size_t)(B + 8) * 4u * (size_t)n * sizeof(int));
        C11SbCtx ctx;
        ctx.mat = mat; ctx.n = n; ctx.B = B; ctx.m = m; ctx.n_swaps = n_swaps; ctx.ng = ng;
        ctx.extra_mask = extra_mask; ctx.gens = gens; ctx.nodes = &rep->nodes_visited; ctx.sub = sub; ctx.chosen = chosen;
        ctx.scratch = sb_scratch;
        for (int c = 0; c < num_colors && !found && sb_scratch; ++c) {
            int k = ks[c];
            ctx.col = (uint8_t)c;
            for (int oi = 0; oi < n_vorb && !found; ++oi) {
                int v0 = v_rep[oi];
                chosen[0] = v0;
                const uint8_t* r0 = mat + (size_t)v0 * (size_t)n;
                int dn = 0;
                for (int v = 0; v < n; ++v) {
                    if (v == v0 || v_orb[v] < oi) continue;
                    if (r0[v] == (uint8_t)c) nbr[dn++] = v;
                }
                if (dn < k - 1) continue;
                if (k == 2) { chosen[1] = nbr[0]; found = 1; fail_c = c; break; }
                uint64_t smask0 = 0ULL;
                for (int g = 0; g < ng; ++g)
                    if ((int)gens[(size_t)g * (size_t)n + (size_t)v0] == v0) smask0 |= (1ULL << g);
                rep->nodes_visited++;
                if (c11_search_sb(&ctx, 0, nbr, dn, k - 1, 1, smask0, 0, -1, 0)) { found = 1; fail_c = c; break; }
            }
        }
        free(sb_scratch);
        free(gens); free(cand); free(seen); free(mask); free(v_orb); free(v_rep); free(v_sz);
        free(s_orb); free(s_rep); free(s_sz); free(stab); free(nbr); free(cn2); free(cn3); free(sub);
        if (found) {
            rep->fail_color = fail_c;
            rep->fail_clique_len = ks[fail_c];
            memcpy(rep->fail_clique, chosen, (size_t)ks[fail_c] * sizeof(int));
            rep->reason = "contains forbidden monochromatic clique";
            return 0;
        }
        return 1;
    }
    ng = 0;
    for (int B = 1; B <= 32 && ng < MAX_GENS; ++B) {
        if ((n % B) != 0) continue;
        int m = n / B;
        if (B > 1 && ng < MAX_GENS) {
            for (int b = 0; b < B; ++b)
                for (int x = 0; x < m; ++x)
                    cand[b * m + x] = (uint16_t)(((b + 1) % B) * m + x);
            if (c11_is_valid_aut(mat, n, cand, seen)) {
                memcpy(gens + (size_t)ng * (size_t)n, cand, (size_t)n * sizeof(uint16_t));
                ++ng;
            }
        }
        if (m > 2 && ng < MAX_GENS) {
            for (int b = 0; b < B; ++b)
                for (int x = 0; x < m; ++x)
                    cand[b * m + x] = (uint16_t)(b * m + ((x + 1) % m));
            if (c11_is_valid_aut(mat, n, cand, seen)) {
                memcpy(gens + (size_t)ng * (size_t)n, cand, (size_t)n * sizeof(uint16_t));
                ++ng;
                int prev_no = n;
                c11_compute_orbits(n, gens, ng, NULL, s_orb, s_rep, s_sz, &prev_no);
                int added_mul = 0;
                for (int a = 2; a < m && added_mul < 6 && ng < MAX_GENS; ++a) {
                    if (c11_gcd(a, m) != 1) continue;
                    for (int b = 0; b < B; ++b)
                        for (int x = 0; x < m; ++x)
                            cand[b * m + x] = (uint16_t)(b * m + (int)(((long long)a * (long long)x) % (long long)m));
                    if (c11_is_valid_aut(mat, n, cand, seen)) {
                        /* Keep generator only if it strictly merges orbits of the stabilizer at vertex 0 */
                        int ns0 = 0;
                        for (int g = 0; g < ng; ++g)
                            if (gens[(size_t)g * (size_t)n] == 0u) {
                                memcpy(stab + (size_t)ns0 * (size_t)n, gens + (size_t)g * (size_t)n, (size_t)n * sizeof(uint16_t));
                                ++ns0;
                            }
                        int before_so = n, after_so = n;
                        c11_compute_orbits(n, stab, ns0, NULL, s_orb, s_rep, s_sz, &before_so);
                        memcpy(stab + (size_t)ns0 * (size_t)n, cand, (size_t)n * sizeof(uint16_t));
                        c11_compute_orbits(n, stab, ns0 + 1, NULL, s_orb, s_rep, s_sz, &after_so);
                        if (after_so < before_so) {
                            memcpy(gens + (size_t)ng * (size_t)n, cand, (size_t)n * sizeof(uint16_t));
                            ++ng; ++added_mul;
                        }
                    }
                }
                (void)prev_no;
            }
        }
        if (m >= 12 && ((m - 2) % 2) == 0 && ng < MAX_GENS) {
            int q = (m - 2) / 2;
            for (int b = 0; b < B; ++b) {
                int base = b * m;
                for (int x = 0; x < q; ++x) {
                    cand[base + x] = (uint16_t)(base + ((x + 1) % q));
                    cand[base + q + x] = (uint16_t)(base + q + ((x + 1) % q));
                }
                cand[base + 2 * q] = (uint16_t)(base + 2 * q);
                cand[base + 2 * q + 1] = (uint16_t)(base + 2 * q + 1);
            }
            if (c11_is_valid_aut(mat, n, cand, seen)) {
                memcpy(gens + (size_t)ng * (size_t)n, cand, (size_t)n * sizeof(uint16_t));
                ++ng;
                if (ng < MAX_GENS) {
                    for (int b = 0; b < B; ++b) {
                        int base = b * m;
                        for (int x = 0; x < q; ++x) {
                            cand[base + x] = (uint16_t)(base + q + x);
                            cand[base + q + x] = (uint16_t)(base + x);
                        }
                        cand[base + 2 * q] = (uint16_t)(base + 2 * q + 1);
                        cand[base + 2 * q + 1] = (uint16_t)(base + 2 * q);
                    }
                    if (c11_is_valid_aut(mat, n, cand, seen)) {
                        memcpy(gens + (size_t)ng * (size_t)n, cand, (size_t)n * sizeof(uint16_t));
                        ++ng;
                    }
                }
                int added_mul = 0;
                for (int a = 2; a < q && added_mul < 2 && ng < MAX_GENS; ++a) {
                    if (c11_gcd(a, q) != 1) continue;
                    for (int b = 0; b < B; ++b) {
                        int base = b * m;
                        for (int x = 0; x < q; ++x) {
                            int ax = (int)(((long long)a * (long long)x) % (long long)q);
                            cand[base + x] = (uint16_t)(base + ax);
                            cand[base + q + x] = (uint16_t)(base + q + ax);
                        }
                        cand[base + 2 * q] = (uint16_t)(base + 2 * q);
                        cand[base + 2 * q + 1] = (uint16_t)(base + 2 * q + 1);
                    }
                    if (c11_is_valid_aut(mat, n, cand, seen)) {
                        memcpy(gens + (size_t)ng * (size_t)n, cand, (size_t)n * sizeof(uint16_t));
                        ++ng; ++added_mul;
                    }
                }
            }
        }
    }
    int n_vorb = 0;
    c11_compute_orbits(n, gens, ng, NULL, v_orb, v_rep, v_sz, &n_vorb);
    fprintf(stderr, "[ISO-C11-AUT] n=%d verified_gens=%d vertex_orbits=%d (each generator edge-checked on all %zu edges)\n",
            n, ng, n_vorb, (size_t)n * (size_t)(n - 1) / 2u);
    int found = 0;
    int chosen[32];
    int fail_c = -1;
    for (int c = 0; c < num_colors && !found; ++c) {
        int k = ks[c];
        for (int oi = 0; oi < n_vorb && !found; ++oi) {
            int v0 = v_rep[oi];
            chosen[0] = v0;
            const uint8_t* r0 = mat + (size_t)v0 * (size_t)n;
            int dn = 0;
            memset(mask, 0, (size_t)n);
            for (int v = 0; v < n; ++v) {
                if (v == v0 || v_orb[v] < oi) continue;
                if (r0[v] == (uint8_t)c) { nbr[dn++] = v; mask[v] = 1u; }
            }
            if (dn < k - 1) continue;
            if (k == 2) { chosen[1] = nbr[0]; found = 1; fail_c = c; break; }
            int ns = 0;
            for (int g = 0; g < ng; ++g) {
                if ((int)gens[(size_t)g * (size_t)n + (size_t)v0] == v0) {
                    memcpy(stab + (size_t)ns * (size_t)n, gens + (size_t)g * (size_t)n, (size_t)n * sizeof(uint16_t));
                    ++ns;
                }
            }
            int n_sorb = 0;
            c11_compute_orbits(n, stab, ns, mask, s_orb, s_rep, s_sz, &n_sorb);
            for (int si = 0; si < n_sorb && !found; ++si) {
                int v1 = s_rep[si];
                chosen[1] = v1;
                rep->nodes_visited++;
                int min_so = (s_sz[si] == 1) ? (si + 1) : si;
                const uint8_t* r1 = mat + (size_t)v1 * (size_t)n;
                int d2 = 0;
                for (int i = 0; i < dn; ++i) {
                    int v2 = nbr[i];
                    if (v2 == v1 || s_orb[v2] < min_so) continue;
                    if (r1[v2] == (uint8_t)c) cn2[d2++] = v2;
                }
                if (d2 < k - 2) continue;
                if (k == 3) { chosen[2] = cn2[0]; found = 1; fail_c = c; break; }
                if (d2 <= 1024) {
                    if (c11_check_sub_clique(mat, n, (uint8_t)c, cn2, d2, k - 2, chosen, 2, &rep->nodes_visited, sub)) {
                        found = 1; fail_c = c; break;
                    }
                } else {
                    for (int i2 = 0; i2 < d2 && !found; ++i2) {
                        int v2 = cn2[i2];
                        chosen[2] = v2;
                        rep->nodes_visited++;
                        const uint8_t* r2 = mat + (size_t)v2 * (size_t)n;
                        int d3 = 0;
                        for (int j = i2 + 1; j < d2; ++j) {
                            if (r2[cn2[j]] == (uint8_t)c) cn3[d3++] = cn2[j];
                        }
                        if (d3 > 1024) {
                            rep->reason = "sub-neighborhood exceeds 1024";
                            free(gens); free(cand); free(seen); free(mask); free(v_orb); free(v_rep); free(v_sz);
                            free(s_orb); free(s_rep); free(s_sz); free(stab); free(nbr); free(cn2); free(cn3); free(sub);
                            return 0;
                        }
                        if (c11_check_sub_clique(mat, n, (uint8_t)c, cn3, d3, k - 3, chosen, 3, &rep->nodes_visited, sub)) {
                            found = 1; fail_c = c; break;
                        }
                    }
                }
            }
        }
    }
    free(gens); free(cand); free(seen); free(mask); free(v_orb); free(v_rep); free(v_sz);
    free(s_orb); free(s_rep); free(s_sz); free(stab); free(nbr); free(cn2); free(cn3); free(sub);
    if (found) {
        rep->fail_color = fail_c;
        rep->fail_clique_len = ks[fail_c];
        memcpy(rep->fail_clique, chosen, (size_t)ks[fail_c] * sizeof(int));
        rep->reason = "contains forbidden monochromatic clique";
        return 0;
    }
    return 1;
}

static int find_raw_clique(const uint8_t* mat, int n, uint8_t col, int need,
                           int start_v, int* chosen, int depth, uint64_t* nodes) {
    if (need == 0) return 1;
    for (int v = start_v; v <= n - need; ++v) {
        int ok = 1;
        for (int i = 0; i < depth; ++i) {
            if (mat[(size_t)chosen[i] * (size_t)n + (size_t)v] != col) { ok = 0; break; }
        }
        if (!ok) continue;
        (*nodes)++;
        chosen[depth] = v;
        if (find_raw_clique(mat, n, col, need - 1, v + 1, chosen, depth + 1, nodes)) return 1;
    }
    return 0;
}

static VerifyReport verify_matrix(const uint8_t* mat, int n, int num_colors, const int* ks) {
    VerifyReport rep;
    memset(&rep, 0, sizeof(rep));
    rep.fail_color = -1;
    if (n <= 0 || num_colors < 2 || num_colors > 10) {
        rep.reason = "invalid dimensions";
        return rep;
    }
    for (int c = 0; c < num_colors; ++c) {
        if (ks[c] < 2 || ks[c] > 64) { rep.reason = "invalid clique size"; return rep; }
    }
    /* 1. Validate zero diagonal, symmetry, and color domain */
    for (int i = 0; i < n; ++i) {
        if (mat[(size_t)i * (size_t)n + (size_t)i] != 0u) {
            rep.reason = "nonzero diagonal entry";
            return rep;
        }
        for (int j = i + 1; j < n; ++j) {
            uint8_t a = mat[(size_t)i * (size_t)n + (size_t)j];
            uint8_t b = mat[(size_t)j * (size_t)n + (size_t)i];
            if ((int)a >= num_colors || a != b) {
                rep.reason = "asymmetric or out-of-range color entry";
                return rep;
            }
        }
    }
    /* 2. Exhaustive monochromatic clique absence check for every color */
    if (n <= 64) {
        uint64_t bit_adj[12][64];
        memset(bit_adj, 0, sizeof(bit_adj));
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                int c = (int)mat[(size_t)i * (size_t)n + (size_t)j];
                bit_adj[c][i] |= (1ULL << (unsigned)j);
                bit_adj[c][j] |= (1ULL << (unsigned)i);
            }
        }
        uint64_t all_m = (n == 64) ? ~0ULL : ((1ULL << (unsigned)n) - 1ULL);
        for (int c = 0; c < num_colors; ++c) {
            int chosen[32];
            int found = 0;
            if (num_colors == 2 && ks[c] >= 8) {
                found = find_bit_indep_maxdeg(bit_adj[1 - c], all_m, ks[c], chosen, 0, &rep.nodes_visited);
            } else {
                found = find_bit_clique(bit_adj[c], all_m, ks[c], chosen, 0, &rep.nodes_visited);
            }
            if (found) {
                rep.fail_color = c;
                rep.fail_clique_len = ks[c];
                memcpy(rep.fail_clique, chosen, (size_t)ks[c] * sizeof(int));
                rep.reason = "contains forbidden monochromatic clique";
                return rep;
            }
        }
    } else if (n <= 750) {
        int max_k = 0;
        for (int c = 0; c < num_colors; ++c) if (ks[c] > max_k) max_k = ks[c];
        if (n > 256 && (max_k >= 8 || num_colors >= 5)) {
            if (!verify_matrix_large4096_certified(mat, n, num_colors, ks, &rep)) return rep;
            rep.valid = 1;
            rep.reason = "verified_exact_certified_aut";
            return rep;
        }
        uint64_t (*b)[1024][16] = (uint64_t (*)[1024][16])calloc((size_t)num_colors, sizeof(*b));
        if (!b) { rep.reason = "oom"; return rep; }
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                int c = (int)mat[(size_t)i * (size_t)n + (size_t)j];
                b[c][i][(unsigned)j >> 6] |= (1ULL << ((unsigned)j & 63u));
                b[c][j][(unsigned)i >> 6] |= (1ULL << ((unsigned)i & 63u));
            }
        }
        uint64_t all[16];
        memset(all, 0, sizeof(all));
        for (int i = 0; i < n; ++i) all[(unsigned)i >> 6] |= (1ULL << ((unsigned)i & 63u));
        const int nw = (n + 63) >> 6;
        for (int c = 0; c < num_colors; ++c) {
            int chosen[32];
            int found = 0;
            if ((n > 850 || (n >= 160 && ks[c] >= 9) || (n >= 300 && ks[c] >= 6)) && ks[c] >= 4) {
                found = find_bit1024_tomita_mcq(b[c], nw, all, ks[c], chosen, 0, &rep.nodes_visited);
            } else {
            uint64_t stk[32][16];
            int stk_pc[32];
            int stk_w[32];
            int sp = 0;
            memcpy(stk[0], all, sizeof(all));
            stk_pc[0] = n;
            stk_w[0] = 0;
            while (sp >= 0) {
                int need = ks[c] - sp;
                if (need == 0) { found = 1; break; }
                int pc = stk_pc[sp];
                if (pc < need) { --sp; continue; }
                int w0 = stk_w[sp];
                if (need == 2) {
                    uint64_t* cur = stk[sp];
                    while (pc >= 2) {
                        while (cur[w0] == 0ULL) ++w0;
                        uint64_t word = cur[w0];
                        int v = w0 * 64 + ctz64(word);
                        cur[w0] = word & (word - 1ULL);
                        --pc;
                        rep.nodes_visited++;
                        const uint64_t* bv = b[c][v];
                        uint64_t any = 0ULL;
                        for (int w = w0; w < nw; ++w) any |= (cur[w] & bv[w]);
                        if (any != 0ULL) {
                            chosen[sp] = v;
                            for (int w = w0; w < nw; ++w) {
                                uint64_t m = cur[w] & bv[w];
                                if (m) { chosen[sp + 1] = w * 64 + ctz64(m); break; }
                            }
                            found = 1;
                            break;
                        }
                    }
                    if (found) break;
                    --sp;
                    continue;
                }
                while (stk[sp][w0] == 0ULL) ++w0;
                uint64_t word = stk[sp][w0];
                int v = w0 * 64 + ctz64(word);
                stk[sp][w0] = word & (word - 1ULL);
                stk_pc[sp] = pc - 1;
                stk_w[sp] = w0;
                rep.nodes_visited++;
                chosen[sp] = v;
                if (need == 1) { found = 1; break; }
                const uint64_t* bv = b[c][v];
                uint64_t* nxt = stk[sp + 1];
                int npc = 0;
                int nw0 = nw;
                for (int w = w0; w < nw; ++w) {
                    uint64_t x = stk[sp][w] & bv[w];
                    nxt[w] = x;
                    if (x != 0ULL) {
                        if (nw0 == nw) nw0 = w;
                        npc += popc64(x);
                    }
                }
                if (npc >= need - 1) {
                    int keep_sub = 1;
                    if (n > 850 && need - 1 >= 3 && npc > need - 1) {
                        uint64_t rem[16];
                        for (int w = nw0; w < nw; ++w) rem[w] = nxt[w];
                        for (int ci = 0; ci < need - 2; ++ci) {
                            uint64_t avail[16];
                            for (int w = nw0; w < nw; ++w) avail[w] = rem[w];
                            int aw = nw0;
                            while (aw < nw) {
                                while (aw < nw && avail[aw] == 0ULL) ++aw;
                                if (aw >= nw) break;
                                int u = aw * 64 + ctz64(avail[aw]);
                                avail[aw] &= (avail[aw] - 1ULL);
                                rem[aw] &= ~(1ULL << ((unsigned)u & 63u));
                                const uint64_t* bu = b[c][u];
                                for (int w = aw; w < nw; ++w) avail[w] &= ~bu[w];
                            }
                            uint64_t rany = 0ULL;
                            for (int w = nw0; w < nw; ++w) rany |= rem[w];
                            if (rany == 0ULL) { keep_sub = 0; break; }
                        }
                    }
                    if (keep_sub) {
                        stk_pc[sp + 1] = npc;
                        stk_w[sp + 1] = nw0;
                        ++sp;
                    }
                }
            }
            }
            if (found) {
                free(b);
                rep.fail_color = c;
                rep.fail_clique_len = ks[c];
                memcpy(rep.fail_clique, chosen, (size_t)ks[c] * sizeof(int));
                rep.reason = "contains forbidden monochromatic clique";
                return rep;
            }
        }
        free(b);
    } else if (n <= 32768) {
        if (!verify_matrix_large4096_certified(mat, n, num_colors, ks, &rep)) return rep;
    } else if (n <= 256) {
        uint64_t b[12][256][4];
        memset(b, 0, sizeof(b));
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                int c = (int)mat[(size_t)i * (size_t)n + (size_t)j];
                b[c][i][(unsigned)j >> 6] |= (1ULL << ((unsigned)j & 63u));
                b[c][j][(unsigned)i >> 6] |= (1ULL << ((unsigned)i & 63u));
            }
        }
        uint64_t all[4] = {0ULL, 0ULL, 0ULL, 0ULL};
        for (int i = 0; i < n; ++i) all[(unsigned)i >> 6] |= (1ULL << ((unsigned)i & 63u));
        for (int c = 0; c < num_colors; ++c) {
            int chosen[32];
            int found = 0;
            if (num_colors == 2 && ks[c] >= 9) {
                found = find_bit256_indep_maxdeg(b[1 - c], all, ks[c], chosen, 0, &rep.nodes_visited);
            } else {
                uint64_t stk[32][4];
                int sp = 0;
                memcpy(stk[0], all, sizeof(all));
                while (sp >= 0) {
                    int need = ks[c] - sp;
                    if (need == 0) { found = 1; break; }
                    int pc = popc64(stk[sp][0]) + popc64(stk[sp][1]) + popc64(stk[sp][2]) + popc64(stk[sp][3]);
                    if (pc < need) { --sp; continue; }
                    int v = 0;
                    if (stk[sp][0]) { v = ctz64(stk[sp][0]); stk[sp][0] &= (stk[sp][0] - 1ULL); }
                    else if (stk[sp][1]) { v = 64 + ctz64(stk[sp][1]); stk[sp][1] &= (stk[sp][1] - 1ULL); }
                    else if (stk[sp][2]) { v = 128 + ctz64(stk[sp][2]); stk[sp][2] &= (stk[sp][2] - 1ULL); }
                    else { v = 192 + ctz64(stk[sp][3]); stk[sp][3] &= (stk[sp][3] - 1ULL); }
                    rep.nodes_visited++;
                    chosen[sp] = v;
                    if (need == 1) { found = 1; break; }
                    stk[sp + 1][0] = stk[sp][0] & b[c][v][0];
                    stk[sp + 1][1] = stk[sp][1] & b[c][v][1];
                    stk[sp + 1][2] = stk[sp][2] & b[c][v][2];
                    stk[sp + 1][3] = stk[sp][3] & b[c][v][3];
                    ++sp;
                }
            }
            if (found) {
                rep.fail_color = c;
                rep.fail_clique_len = ks[c];
                memcpy(rep.fail_clique, chosen, (size_t)ks[c] * sizeof(int));
                rep.reason = "contains forbidden monochromatic clique";
                return rep;
            }
        }
    } else {
        for (int c = 0; c < num_colors; ++c) {
            int chosen[32];
            if (find_raw_clique(mat, n, (uint8_t)c, ks[c], 0, chosen, 0, &rep.nodes_visited)) {
                rep.fail_color = c;
                rep.fail_clique_len = ks[c];
                memcpy(rep.fail_clique, chosen, (size_t)ks[c] * sizeof(int));
                rep.reason = "contains forbidden monochromatic clique";
                return rep;
            }
        }
    }
    rep.valid = 1;
    rep.reason = "EXACT_VERIFIED_ZERO_FORBIDDEN_CLIQUES";
    return rep;
}

static int run_tamper_tests(const uint8_t* valid_mat, int n, int num_colors, const int* ks) {
    size_t sz = (size_t)n * (size_t)n;
    uint8_t* buf = (uint8_t*)malloc(sz);
    if (!buf) return 0;
    int all_rejected = 1;

    /* Tamper 1: Nonzero diagonal */
    memcpy(buf, valid_mat, sz);
    buf[0] = 1u;
    if (verify_matrix(buf, n, num_colors, ks).valid) all_rejected = 0;

    /* Tamper 2: Break symmetry */
    memcpy(buf, valid_mat, sz);
    buf[1] = (uint8_t)((buf[1] + 1u) % (uint8_t)num_colors);
    if (verify_matrix(buf, n, num_colors, ks).valid) all_rejected = 0;

    /* Tamper 3: Out-of-range color */
    memcpy(buf, valid_mat, sz);
    buf[1] = (uint8_t)num_colors;
    buf[n] = (uint8_t)num_colors;
    if (verify_matrix(buf, n, num_colors, ks).valid) all_rejected = 0;

    /* Tamper 4: Inject a forbidden monochromatic clique for EVERY color c! */
    for (int c = 0; c < num_colors; ++c) {
        if (ks[c] > n) continue;
        memcpy(buf, valid_mat, sz);
        const int base = n - ks[c];
        for (int i = 0; i < ks[c]; ++i) {
            for (int j = i + 1; j < ks[c]; ++j) {
                buf[(size_t)(base + i) * (size_t)n + (size_t)(base + j)] = (uint8_t)c;
                buf[(size_t)(base + j) * (size_t)n + (size_t)(base + i)] = (uint8_t)c;
            }
        }
        VerifyReport tr = verify_matrix(buf, n, num_colors, ks);
        if (tr.valid) all_rejected = 0;
    }
    free(buf);
    return all_rejected;
}

static char* read_entire_file(const char* path, size_t* out_len) {
    FILE* fp = fopen(path, "rb");
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return NULL; }
    long sz = ftell(fp);
    if (sz < 0) { fclose(fp); return NULL; }
    if (fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return NULL; }
    char* buf = (char*)malloc((size_t)sz + 1u);
    if (!buf) { fclose(fp); return NULL; }
    size_t got = fread(buf, 1u, (size_t)sz, fp);
    fclose(fp);
    buf[got] = '\0';
    *out_len = got;
    return buf;
}

static int extract_json_int(const char* txt, const char* key, int* out_val) {
    const char* p = strstr(txt, key);
    if (!p) return 0;
    p += strlen(key);
    while (*p == ' ' || *p == ':' || *p == '\t') ++p;
    *out_val = atoi(p);
    return 1;
}

static int verify_json_text_c11(const char* label, const char* text, int do_tamper, int n_ovr, const int* ks_ovr, int nc_ovr) {
    int ks[12];
    int num_colors = nc_ovr;
    int n = n_ovr;
    for (int c = 0; c < 12; ++c) ks[c] = ks_ovr[c];

    if (n == 0) extract_json_int(text, "\"n\"", &n);
    if (num_colors == 0) {
        const char* kp = strstr(text, "\"k\"");
        if (kp) {
            kp = strchr(kp, '[');
            if (kp) {
                ++kp;
                while (*kp && *kp != ']' && num_colors < 10) {
                    while (*kp == ' ' || *kp == ',') ++kp;
                    if (*kp >= '0' && *kp <= '9') {
                        ks[num_colors++] = atoi(kp);
                        while (*kp >= '0' && *kp <= '9') ++kp;
                    } else break;
                }
            }
        } else {
            int s = 0, t = 0, r1 = 0, r2 = 0, r3 = 0;
            if (extract_json_int(text, "\"r1\"", &r1) &&
                extract_json_int(text, "\"r2\"", &r2) &&
                extract_json_int(text, "\"r3\"", &r3)) {
                ks[0] = r1; ks[1] = r2; ks[2] = r3; num_colors = 3;
            } else if (extract_json_int(text, "\"s\"", &s) &&
                       extract_json_int(text, "\"t\"", &t)) {
                ks[0] = s; ks[1] = t; num_colors = 2;
            }
        }
    }

    if (strstr(text, "\"factorized_flip_v1\"")) {
        size_t clen = strlen(text);
        while (clen > 0u && (text[clen - 1u] == '\r' || text[clen - 1u] == '\n' ||
                             text[clen - 1u] == ' ' || text[clen - 1u] == '\t')) --clen;
        char digest_field[80];
        format_digest_field((const uint8_t*)text, clen, digest_field);

        int base_n = 0, base_C = 0;
        int is_complete = (strstr(text, "\"base_type\":\"complete\"") != NULL) ? 1 : 0;
        int is_matrix = (strstr(text, "\"base_type\":\"matrix\"") != NULL) ? 1 : 0;
        if ((!is_complete && !is_matrix) || !extract_json_int(text, "\"base_n\"", &base_n) ||
            !extract_json_int(text, "\"base_C\"", &base_C) || n < 4 || n > 536870912 || num_colors < 2 || num_colors > 10) {
            fprintf(stderr, "ERROR: malformed factorized_flip_v1 header in %s\n", label);
            return 1;
        }
        uint8_t* H0 = NULL;
        if (is_matrix) {
            if (base_n < 4 || base_n > 2048 || base_C < 2 || base_C > 10) return 1;
            const char* bu = strstr(text, "\"base_ut\"");
            if (!bu) return 1;
            bu = strchr(bu + 9, '"'); if (!bu) return 1; ++bu;
            const char* bue = strchr(bu, '"'); if (!bue) return 1;
            size_t exp_b = ((size_t)base_n * (size_t)(base_n - 1)) / 2u;
            if ((size_t)(bue - bu) != exp_b) return 1;
            H0 = (uint8_t*)calloc((size_t)base_n * (size_t)base_n, 1u);
            if (!H0) return 2;
            size_t bi = 0u;
            for (int i = 0; i < base_n; ++i) for (int j = i + 1; j < base_n; ++j) {
                char ch = bu[bi++];
                if (ch < '0' || ch >= (char)('0' + base_C)) { free(H0); return 1; }
                uint8_t col = (uint8_t)(ch - '0');
                H0[(size_t)i * (size_t)base_n + (size_t)j] = col;
                H0[(size_t)j * (size_t)base_n + (size_t)i] = col;
            }
        } else {
            if (base_C != 1 || base_n < 2 || base_n > 36) return 1;
        }
        int lq[12], lsp[12], laub[12], L = 0;
        uint8_t* lgin[12];
        for (int t = 0; t < 12; ++t) { lq[t] = lsp[t] = laub[t] = 0; lgin[t] = NULL; }
        const char* fl = strstr(text, "\"flips\"");
        const char* p = fl ? strchr(fl, '[') : NULL;
        int parse_ok = (p != NULL) ? 1 : 0;
        if (parse_ok) ++p;
        while (parse_ok && *p && *p != ']' && L < 9) {
            const char* ob = strchr(p, '{');
            if (!ob) break;
            const char* oe = strchr(ob, '}');
            if (!oe) { parse_ok = 0; break; }
            if (!extract_json_int(ob, "\"q\"", &lq[L]) || !extract_json_int(ob, "\"sp\"", &lsp[L]) ||
                !extract_json_int(ob, "\"a_ub\"", &laub[L])) { parse_ok = 0; break; }
            if (lq[L] < 5 || lq[L] > 2048 || laub[L] < 1 || laub[L] > 36) { parse_ok = 0; break; }
            const char* gu = strstr(ob, "\"g_ut\"");
            if (!gu || gu > oe) { parse_ok = 0; break; }
            gu = strchr(gu + 6, '"'); if (!gu || gu > oe) { parse_ok = 0; break; } ++gu;
            const char* gue = strchr(gu, '"'); if (!gue || gue > oe) { parse_ok = 0; break; }
            size_t exp_g = ((size_t)lq[L] * (size_t)(lq[L] - 1)) / 2u;
            if ((size_t)(gue - gu) != exp_g) { parse_ok = 0; break; }
            lgin[L] = (uint8_t*)calloc((size_t)lq[L] * (size_t)lq[L], 1u);
            if (!lgin[L]) { parse_ok = 0; break; }
            size_t gi = 0u;
            for (int i = 0; i < lq[L]; ++i) for (int j = i + 1; j < lq[L]; ++j) {
                char ch = gu[gi++];
                if (ch != '0' && ch != '1') { parse_ok = 0; break; }
                uint8_t bit = (uint8_t)(ch - '0');
                lgin[L][(size_t)i * (size_t)lq[L] + (size_t)j] = bit;
                lgin[L][(size_t)j * (size_t)lq[L] + (size_t)i] = bit;
            }
            ++L;
            p = oe + 1;
        }
        int64_t prod_n = base_n;
        if (!parse_ok || L < 1 || L > 8 || base_C + L != num_colors) parse_ok = 0;
        for (int t = 0; t < L && parse_ok; ++t) {
            if (lsp[t] < 0 || lsp[t] >= base_C + t) parse_ok = 0;
            prod_n *= (int64_t)lq[t];
        }
        if (prod_n != (int64_t)n) parse_ok = 0;

        uint64_t tot_nodes = 0ULL;
        int ok = parse_ok;
        int k_cur[12], layer_kc1[12], layer_kc2[12];
        for (int c = 0; c < 12; ++c) k_cur[c] = ks[c];
        for (int t = 0; t < 12; ++t) { layer_kc1[t] = layer_kc2[t] = 0; }
        int C_cur = num_colors;
        int64_t n_cur = n;
        for (int t = L - 1; t >= 0 && ok; --t) {
            int C_prev = C_cur - 1;
            int c1 = C_prev - 1, c2 = C_prev;
            layer_kc1[t] = k_cur[c1];
            layer_kc2[t] = k_cur[c2];
            if ((int64_t)laub[t] > n_cur / (int64_t)lq[t] ||
                !c11_verify_single_fiber_flip_pair(lgin[t], lq[t], laub[t], k_cur[c1], k_cur[c2], &tot_nodes)) {
                ok = 0; break;
            }
            int k_prev[12];
            int mi = 0;
            for (int c = 0; c < C_prev; ++c) {
                if (c == lsp[t]) k_prev[c] = laub[t] + 1;
                else k_prev[c] = k_cur[mi++];
            }
            for (int c = 0; c < C_prev; ++c) k_cur[c] = k_prev[c];
            C_cur = C_prev;
            n_cur /= (int64_t)lq[t];
        }
        if (ok) {
            if (is_complete) {
                if (base_n >= k_cur[0]) ok = 0;
                tot_nodes++;
            } else {
                VerifyReport brep = verify_matrix(H0, base_n, base_C, k_cur);
                tot_nodes += brep.nodes_visited;
                if (!brep.valid) ok = 0;
            }
        }
        /* Flat-matrix cross-check whenever n <= 2048 */
        if (ok && n <= 2048) {
            int cur_n = base_n, cur_C = base_C;
            uint8_t* cur_adj = (uint8_t*)calloc((size_t)cur_n * (size_t)cur_n, 1u);
            if (!cur_adj) { ok = 0; }
            else {
                if (is_matrix) memcpy(cur_adj, H0, (size_t)cur_n * (size_t)cur_n);
                for (int t = 0; t < L && ok; ++t) {
                    int nxt_n = cur_n * lq[t];
                    uint8_t* nxt = (uint8_t*)calloc((size_t)nxt_n * (size_t)nxt_n, 1u);
                    if (!nxt) { ok = 0; break; }
                    int map_c[12]; int mi = 0;
                    for (int c = 0; c < cur_C; ++c) map_c[c] = (c == lsp[t]) ? -1 : (mi++);
                    uint8_t u_c1 = (uint8_t)(cur_C - 1), u_c2 = (uint8_t)cur_C;
                    for (int i = 0; i < nxt_n; ++i) {
                        int b1 = i / lq[t], x1 = i - b1 * lq[t];
                        for (int j = i + 1; j < nxt_n; ++j) {
                            int b2 = j / lq[t], x2 = j - b2 * lq[t];
                            uint8_t col = 0u;
                            if (b1 == b2) {
                                col = lgin[t][(size_t)x1 * (size_t)lq[t] + (size_t)x2] ? u_c2 : u_c1;
                            } else {
                                int hc = (int)cur_adj[(size_t)b1 * (size_t)cur_n + (size_t)b2];
                                if (hc == lsp[t]) {
                                    col = (x1 == x2) ? u_c2 : (lgin[t][(size_t)x1 * (size_t)lq[t] + (size_t)x2] ? u_c1 : u_c2);
                                } else {
                                    col = (uint8_t)map_c[hc];
                                }
                            }
                            nxt[(size_t)i * (size_t)nxt_n + (size_t)j] = col;
                            nxt[(size_t)j * (size_t)nxt_n + (size_t)i] = col;
                        }
                    }
                    free(cur_adj);
                    cur_adj = nxt;
                    cur_n = nxt_n;
                    cur_C += 1;
                }
                if (ok) {
                    VerifyReport frep = verify_matrix(cur_adj, cur_n, cur_C, ks);
                    if (!frep.valid) ok = 0;
                }
                free(cur_adj);
            }
        }
        int tamper_ok = 1;
        if (ok && do_tamper) {
            uint64_t dn = 0ULL;
            int qtop = lq[L - 1], atop = laub[L - 1];
            uint8_t* gbad = (uint8_t*)malloc((size_t)qtop * (size_t)qtop);
            if (!gbad) { tamper_ok = 0; }
            else {
                memcpy(gbad, lgin[L - 1], (size_t)qtop * (size_t)qtop);
                gbad[0] = 1u;
                if (c11_verify_single_fiber_flip_pair(gbad, qtop, atop, layer_kc1[L - 1], layer_kc2[L - 1], &dn)) tamper_ok = 0;
                gbad[0] = 0u; gbad[1] = (uint8_t)(1u - gbad[1]);
                if (c11_verify_single_fiber_flip_pair(gbad, qtop, atop, layer_kc1[L - 1], layer_kc2[L - 1], &dn)) tamper_ok = 0;
                gbad[1] = 2u; gbad[(size_t)qtop] = 2u;
                if (c11_verify_single_fiber_flip_pair(gbad, qtop, atop, layer_kc1[L - 1], layer_kc2[L - 1], &dn)) tamper_ok = 0;
                free(gbad);
            }
            for (int t = 0; t < L && tamper_ok; ++t) {
                int qt = lq[t], at = laub[t];
                if (layer_kc1[t] <= qt) {
                    uint8_t* g0 = (uint8_t*)calloc((size_t)qt * (size_t)qt, 1u);
                    if (!g0 || c11_verify_single_fiber_flip_pair(g0, qt, at, layer_kc1[t], layer_kc2[t], &dn)) tamper_ok = 0;
                    free(g0);
                }
                if (layer_kc2[t] <= qt + at - 1) {
                    uint8_t* g1 = (uint8_t*)malloc((size_t)qt * (size_t)qt);
                    if (!g1) { tamper_ok = 0; }
                    else {
                        memset(g1, 1, (size_t)qt * (size_t)qt);
                        for (int i = 0; i < qt; ++i) g1[(size_t)i * (size_t)qt + (size_t)i] = 0u;
                        if (c11_verify_single_fiber_flip_pair(g1, qt, at, layer_kc1[t], layer_kc2[t], &dn)) tamper_ok = 0;
                        free(g1);
                    }
                }
            }
            if (is_matrix && tamper_ok) {
                if (!run_tamper_tests(H0, base_n, base_C, k_cur)) tamper_ok = 0;
            }
        }
        printf("[ISO-C11-VERIFY] file=%s R(", label);
        for (int c = 0; c < num_colors; ++c) printf("%s%d", c ? "," : "", ks[c]);
        printf(";%d) => R >= %d | valid=%s | tamper_reject=%s | nodes=%llu%s | %s | fmt=factorized_flip_v1(L=%d)\n",
               n, n + 1,
               ok ? "PASS" : "FAIL",
               (ok && do_tamper) ? (tamper_ok ? "PASS" : "FAIL") : "SKIP",
               (unsigned long long)tot_nodes,
               digest_field, ok ? "EXACT_VERIFIED_ZERO_FORBIDDEN_CLIQUES" : "FAILED_FACTORIZED_CERT", L);
        fflush(stdout);
        free(H0);
        for (int t = 0; t < 12; ++t) free(lgin[t]);
        return (ok && tamper_ok) ? 0 : 1;
    }
    const char* up = strstr(text, "\"upper_tri\"");
    if (!up) { fprintf(stderr, "ERROR: missing upper_tri in %s\n", label); return 2; }
    up = strchr(up + 11, '"');
    if (!up) { fprintf(stderr, "ERROR: malformed upper_tri\n"); return 2; }
    ++up;
    const char* uend = strchr(up, '"');
    if (!uend) { fprintf(stderr, "ERROR: unterminated upper_tri\n"); return 2; }

    size_t expected_edges = ((size_t)n * (size_t)(n - 1)) / 2u;
    size_t got_edges = (size_t)(uend - up);
    if (n <= 0 || num_colors < 2 || got_edges != expected_edges) {
        fprintf(stderr, "ERROR: edge count mismatch (n=%d expected=%zu got=%zu C=%d)\n",
                n, expected_edges, got_edges, num_colors);
        return 1;
    }

    char digest_field[80];
    format_digest_field((const uint8_t*)up, got_edges, digest_field);

    uint8_t* mat = (uint8_t*)calloc((size_t)n * (size_t)n, 1u);
    if (!mat) return 2;
    size_t idx = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            char ch = up[idx++];
            if (ch < '0' || ch >= (char)('0' + num_colors)) {
                fprintf(stderr, "ERROR: invalid digit '%c' at edge %zu\n", ch, idx - 1u);
                free(mat); return 1;
            }
            uint8_t col = (uint8_t)(ch - '0');
            mat[(size_t)i * (size_t)n + (size_t)j] = col;
            mat[(size_t)j * (size_t)n + (size_t)i] = col;
        }
    }

    VerifyReport rep = verify_matrix(mat, n, num_colors, ks);
    int tamper_ok = 1;
    if (rep.valid && do_tamper) {
        tamper_ok = run_tamper_tests(mat, n, num_colors, ks);
    }

    printf("[ISO-C11-VERIFY] file=%s R(", label);
    for (int c = 0; c < num_colors; ++c) printf("%s%d", c ? "," : "", ks[c]);
    printf(";%d) => R >= %d | valid=%s | tamper_reject=%s | nodes=%llu%s | %s\n",
           n, n + 1,
           rep.valid ? "PASS" : "FAIL",
           (rep.valid && do_tamper) ? (tamper_ok ? "PASS" : "FAIL") : "SKIP",
           (unsigned long long)rep.nodes_visited,
           digest_field, rep.reason);
    fflush(stdout);

    free(mat);
    return (rep.valid && tamper_ok) ? 0 : 1;
}

static int verify_single_file_c11(const char* file_path, int do_tamper, int n_ovr, const int* ks_ovr, int nc_ovr) {
    size_t flen = 0;
    char* text = read_entire_file(file_path, &flen);
    if (!text) {
        fprintf(stderr, "ERROR: cannot read %s\n", file_path);
        return 2;
    }
    int rc = verify_json_text_c11(file_path, text, do_tamper, n_ovr, ks_ovr, nc_ovr);
    free(text);
    return rc;
}

static char* read_file_resolve_c11(const char* argv0, const char* path, size_t* out_len) {
    char* t = read_entire_file(path, out_len);
    if (t) return t;
    if (argv0) {
        const char* sl1 = strrchr(argv0, '/');
        if (sl1) {
            size_t d1 = (size_t)(sl1 - argv0);
            const char* sl2 = NULL;
            for (size_t i = 0; i < d1; ++i) if (argv0[i] == '/') sl2 = argv0 + i;
            size_t root_len = sl2 ? (size_t)(sl2 - argv0) : d1;
            size_t plen = strlen(path);
            char* buf = (char*)malloc(root_len + plen + 2u);
            if (buf) {
                memcpy(buf, argv0, root_len);
                buf[root_len] = '/';
                memcpy(buf + root_len + 1u, path, plen + 1u);
                t = read_entire_file(buf, out_len);
                free(buf);
                if (t) return t;
            }
        }
    }
    return NULL;
}

int main(int argc, char** argv) {
    const char* file_path = NULL;
    const char* batch_list = NULL;
    const char* jsonl_path = NULL;
    int do_tamper = 1;
    int ks[12] = {0};
    int num_colors = 0;
    int n = 0;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--file") == 0 && i + 1 < argc) file_path = argv[++i];
        else if (strcmp(argv[i], "--batch-list") == 0 && i + 1 < argc) batch_list = argv[++i];
        else if (strcmp(argv[i], "--jsonl") == 0 && i + 1 < argc) jsonl_path = argv[++i];
        else if (strcmp(argv[i], "--no-tamper") == 0) do_tamper = 0;
        else if (strcmp(argv[i], "--tamper-test") == 0) do_tamper = 1;
        else if (strcmp(argv[i], "--n") == 0 && i + 1 < argc) n = atoi(argv[++i]);
        else if (strcmp(argv[i], "--k") == 0 && i + 1 < argc) {
            const char* p = argv[++i];
            num_colors = 0;
            while (*p && num_colors < 10) {
                ks[num_colors++] = atoi(p);
                while (*p && *p != ',') ++p;
                if (*p == ',') ++p;
            }
        } else if (argv[i][0] != '-') {
            file_path = argv[i];
        }
    }
    if (jsonl_path) {
        size_t blen = 0;
        char* btxt = read_file_resolve_c11(argc > 0 ? argv[0] : NULL, jsonl_path, &blen);
        if (!btxt) { fprintf(stderr, "ERROR: cannot read jsonl %s\n", jsonl_path); return 2; }
        int pass = 0, fail = 0, idx = 0;
        char* p = btxt;
        while (*p) {
            while (*p == '\r' || *p == '\n') ++p;
            if (!*p) break;
            char* eol = p;
            while (*eol && *eol != '\r' && *eol != '\n') ++eol;
            char saved = *eol;
            *eol = '\0';
            char lbl[512];
            ++idx;
            snprintf(lbl, sizeof(lbl), "rec#%d", idx);
            const char* fp = strstr(p, "\"family\":\"");
            if (fp) {
                fp += 10;
                const char* fe = strchr(fp, '"');
                if (fe && fe > fp) {
                    size_t ln = (size_t)(fe - fp);
                    if (ln >= sizeof(lbl)) ln = sizeof(lbl) - 1u;
                    memcpy(lbl, fp, ln);
                    lbl[ln] = '\0';
                }
            }
            if (verify_json_text_c11(lbl, p, do_tamper, n, ks, num_colors) == 0) ++pass;
            else ++fail;
            *eol = saved;
            p = eol;
        }
        printf("[ISO-C11-BATCH] pass=%d/%d fail=%d\n", pass, pass + fail, fail);
        fflush(stdout);
        free(btxt);
        return (fail == 0 && pass > 0) ? 0 : 1;
    }
    if (batch_list) {
        size_t blen = 0;
        char* btxt = read_file_resolve_c11(argc > 0 ? argv[0] : NULL, batch_list, &blen);
        if (!btxt) { fprintf(stderr, "ERROR: cannot read batch list %s\n", batch_list); return 2; }
        int pass = 0, fail = 0;
        char* p = btxt;
        while (*p) {
            while (*p == '\r' || *p == '\n' || *p == ' ' || *p == '\t') ++p;
            if (!*p) break;
            char* eol = p;
            while (*eol && *eol != '\r' && *eol != '\n') ++eol;
            char saved = *eol;
            *eol = '\0';
            if (verify_single_file_c11(p, do_tamper, n, ks, num_colors) == 0) ++pass;
            else ++fail;
            *eol = saved;
            p = eol;
        }
        printf("[ISO-C11-BATCH] pass=%d/%d fail=%d\n", pass, pass + fail, fail);
        fflush(stdout);
        free(btxt);
        return (fail == 0 && pass > 0) ? 0 : 1;
    }
    if (!file_path) {
        fprintf(stderr, "Usage: %s <witness.json | --batch-list FILE | --jsonl FILE> [--k k0,k1,... --n N] [--no-tamper]\n", argv[0]);
        return 2;
    }
    return verify_single_file_c11(file_path, do_tamper, n, ks, num_colors);
}
