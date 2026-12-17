#ifndef CNC_D5_SIGNED_TRIPLES_INC
#define CNC_D5_SIGNED_TRIPLES_INC

#include "../../../libs/cnc-conic/include/cnc/conic/packing/Dim5CycleTriples.h"
#include "../../../libs/cnc-conic/include/cnc/conic/packing/Dim5GramCompletion.h"

/* The oriented edge x,z has x.z = -a. At a common witness y use
   g = -4rs(1+2L(r+s)^2), r=x.y, s=z.y. The sign is essential.
   B is four times the constant term b in b-g. See D5SignedTriples.md. */
typedef struct { int depth, L, B, count; } D5STCut;
static const D5STCut d5st_cuts[] = {
    {675,0,13,6}, {745,1,14,7}, {815,2,16,8},
    {829,3,18,9}, {879,8,22,10}, {919,8,19,11}
};
enum { D5ST_COUNT = sizeof d5st_cuts / sizeof *d5st_cuts,
       D5ST_SCALE = 1024, D5ST_WITNESSES = 19 };

/* Coefficients in w=1-a of 5 times the inner product with the
   constant 1 and 25 times the Gram matrix of G=4P, H=8P(r+s)^2. */
static const int d5st_mean[2][3]={{84,-84,0},{0,48,-96}};
static const int d5st_gram[3][5]={
    {912,-1104,552,0,0}, {0,384,-672,768,0}, {0,0,928,-1312,2152}
};

/* Powers of w=1-a. The output is 400 times the squared norm of b-g
   in the O(5) space with reproducing kernel t^2(4t^2-1)/3. */
static inline void d5st_norm(int L,int B,int64_t c[5]) {
    for(int i=0;i<5;i++) {
        c[i]=16*(d5st_gram[0][i]+2*L*d5st_gram[1][i]+L*L*d5st_gram[2][i]);
        if(i<3)c[i]-=40*B*(d5st_mean[0][i]+L*d5st_mean[1][i]);
    }
    c[0]+=525*B*B;
}

/* Upper bound on the norm on the entire closed depth range [lo,hi]
   in thousandths. Polarize each power into four slots. Taking all
   0..4 occurrences of the upper endpoint gives the Bernstein controls
   without rounding them or evaluating the polynomial at sample points.
   Units are 1/(12*1000^4). */
#define D5ST_DEN INT64_C(12000000000000)
static inline int64_t d5st_upper(int L,int B,int lo,int hi) {
    if(L<0 || L>8 || B<4 || B>24 || lo<G3_MIN || hi>G3_END || lo>hi)
        return INT64_MAX;
    int64_t c[5],best=INT64_MIN;
    d5st_norm(L,B,c);
    for(int j=0;j<=4;j++) {
        int64_t e[5]={1,0,0,0,0};
        for(int i=0;i<4;i++) {
            int w=1000-(i<j?lo:hi);
            for(int k=i+1;k>=1;k--)e[k]+=w*e[k-1];
        }
        int64_t v=c[0]*D5ST_DEN+c[1]*e[1]*INT64_C(3000000000)
                  +c[2]*e[2]*2000000+c[3]*e[3]*3000+c[4]*e[4]*12;
        best=d5b_max(best,v);
    }
    return best;
}

/* If at most k witnesses have rs<0, at most k can contribute g>0.
   Every such contribution is <=1. A positive gap is a contradiction. */
static inline int64_t d5st_gap(D5STCut cut) {
    int B=cut.B;
    int64_t ub=d5st_upper(cut.L,B,cut.depth,G3_END);
    if(ub==INT64_MAX || cut.count<1 || cut.count>D5ST_WITNESSES)return INT64_MIN;
    return 25*(D5ST_WITNESSES*B*B-8*(cut.count-1)*(B-2))*D5ST_DEN-ub;
}

/* Enclose g on a compatible rectangle. Rounding up and clipping at
   one are both allowed. Keep the negative cost of two products with equal strict signs. */
static inline int d5st_score(D5QRange r,D5QRange s,int L) {
    const int64_t unit2=(int64_t)D5G_UNIT*D5G_UNIT;
    int64_t p=-d5s_product(r.lo,r.hi,s.lo,s.hi,0);
    int lo=r.lo+s.lo,hi=r.hi+s.hi;
    int64_t v=p<0?d5b_min_sq(lo,hi):d5b_max(d5b_square(lo),d5b_square(hi));
    int64_t q=d5b_up(4*p*D5ST_SCALE,unit2);
    return (int)d5b_min(D5ST_SCALE,d5b_up(q*(unit2+2*L*v),unit2));
}

/* H alone forces a strict discrepancy at deep edges. The replay
   proves sum H>7/1000 on the entire high interval. */
enum { D5ST_HIGH=936, D5ST_OFFSET=7 };
static inline int64_t d5st_offset_upper(D5QRange r,D5QRange s) {
    const int64_t unit2=(int64_t)D5G_UNIT*D5G_UNIT;
    int64_t p=-d5s_product(r.lo,r.hi,s.lo,s.hi,0);
    if(p<=0)return 0;
    int64_t v=d5b_max(d5b_square(r.lo+s.lo),d5b_square(r.hi+s.hi));
    return d5b_up(d5b_up(8*p,D5G_UNIT)*v,unit2);
}

/* Necessary test on one edge of a labelled pure cycle. Cycle vertices
   come first. It is enough to declare the cycle edges and compatibility,
   including compatibility between the outside lines. No assumed symmetry.
   D5G_OPEN means only that this particular test found no contradiction. */
static inline int d5st_edge(const D5GBox *box,int i) {
    if(!box || box->p<13 || box->p>17 || box->n!=41-box->p || !d5g_valid(box))
        return D5G_INVALID;
    int n=box->n-box->p;
    if(i<0 || i>=n)return D5G_INVALID;
    int j=(i+1)%n,unit=D5G_UNIT;
    for(int v=0;v<n;v++)for(int u=0;u<v;u++) {
        int edge=(v-u==1 || v-u==n-1);
        if(edge!=(int)((box->deep[u]>>v)&1))return D5G_INVALID;
        if(!edge && box->pair[d5g_index(u,v)].lo < -unit/2)return D5G_INVALID;
    }
    D5QRange a=box->pair[d5g_index(i,j)];
    int lo=(int)d5b_max(G3_MIN,d5b_down(-1000LL*a.hi,unit));
    int hi=(int)d5b_min(G3_END,d5b_up(-1000LL*a.lo,unit));
    if(lo>hi)return D5G_SIGN;
    int64_t lower[D5ST_COUNT]={0},offset=0;
    int m=0;
    for(int h=3;h<n+box->p;h++) {
        if(h<n && !(h&1))continue;
        int y=h<n?(i+h)%n:h;
        D5QRange r=box->pair[d5g_index(i,y)],s=box->pair[d5g_index(j,y)];
        if(lo>=D5ST_HIGH)offset+=d5st_offset_upper(r,s);
        for(int k=0;k<D5ST_COUNT;k++) {
            D5STCut cut=d5st_cuts[k];
            int g=d5st_score(r,s,cut.L);
            lower[k]+=25*d5b_square(cut.B*D5ST_SCALE-4*g);
        }
        ++m;
    }
    if(m!=D5ST_WITNESSES)return D5G_INVALID;
    if(lo>=D5ST_HIGH && 1000*offset<=D5ST_OFFSET*unit)return D5G_SIGN;
    for(int k=0;k<D5ST_COUNT;k++) {
        D5STCut cut=d5st_cuts[k];
        /* Divide the exact upper control before the final comparison.
           Ceiling to 10^-6 keeps the cross product within int64_t. */
        int64_t upper=d5b_up(d5st_upper(cut.L,cut.B,lo,hi),D5ST_DEN/1000000);
        if(lower[k]*1000000 > upper*D5ST_SCALE*D5ST_SCALE)return D5G_SIGN;
    }
    return D5G_OPEN;
}
/* A single outside line must realize one cyclic sequence of signs.
   Zero is distinct from either strict sign. Maximize the number of
   opposite nonzero neighbors subject to the available signs at each
   vertex, keeping the wrap-around edge. */
static inline int d5st_row_capacity(const D5GBox *box,int n,int y) {
    int best=0;
    for(int start=-1;start<=1;start++) {
        int prev[3]={-100,-100,-100};
        for(int i=0;i<n;i++) {
            int next[3]={-100,-100,-100};
            D5QRange r=box->pair[d5g_index(i,y)];
            for(int s=-1;s<=1;s++) {
                if(s<0?r.lo>=0:s>0?r.hi<=0:(r.lo>0 || r.hi<0))continue;
                if(!i) {
                    if(s==start)next[s+1]=0;
                    continue;
                }
                for(int t=-1;t<=1;t++)if(prev[t+1]>=0) {
                    int v=prev[t+1]+(s*t<0);
                    if(v>next[s+1])next[s+1]=v;
                }
            }
            for(int s=0;s<3;s++)prev[s]=next[s];
        }
        for(int t=-1;t<=1;t++) {
            int v=prev[t+1]+(start*t<0);
            if(v>best)best=v;
        }
    }
    return best;
}

/* Joint necessary sign count. Do not infer the index of a deepest
   edge from its label. Each lower bound uses the actual box. */
static inline int d5st_cycle(const D5GBox *box,int *required,int *capacity) {
    int rc=d5st_edge(box,0);
    if(rc!=D5G_OPEN)return rc;
    int n=box->n-box->p,need=0,have=0;
    for(int i=0;i<n;i++) {
        if(i && (rc=d5st_edge(box,i))!=D5G_OPEN)return rc;
        int j=(i+1)%n;
        int lo=(int)d5b_max(G3_MIN,d5b_down(-1000LL*box->pair[d5g_index(i,j)].hi,D5G_UNIT));
        int k=0;
        for(int t=0;t<D5ST_COUNT;t++)
            if(d5st_cuts[t].depth<=lo && d5st_cuts[t].count>k)k=d5st_cuts[t].count;
        for(int h=3;h<=n-2;h+=2) {
            int y=(i+h)%n;
            D5QRange r=box->pair[d5g_index(i,y)],s=box->pair[d5g_index(j,y)];
            if(d5s_product(r.lo,r.hi,s.lo,s.hi,0)<0)k--;
        }
        if(k>0)need+=k;
    }
    for(int y=n;y<box->n;y++)have+=d5st_row_capacity(box,n,y);
    if(required)*required=need;
    if(capacity)*capacity=have;
    return need>have?D5G_SIGN:D5G_OPEN;
}
#endif
