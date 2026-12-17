#ifndef CNC_DIM5_CYCLE_PROJECTION_H
#define CNC_DIM5_CYCLE_PROJECTION_H
#include "Dim5QuartetProjection.h"

/* Four outside lines of maximum squared volume. All free rows use one
   orthonormal frame. Rows 0..n-1 follow the labelled negative cycle.
   The remaining rows are individual outside representatives. */
enum { D5CP_N=15, D5CP_ROWS=24, D5CP_DEN=1000000, D5CP_EDGE_LO=675000, D5CP_EDGE_HI=971000 };
enum { D5CP_OPEN, D5CP_GRAM, D5CP_RADIUS, D5CP_ANCHOR, D5CP_SWAP,
       D5CP_EDGE, D5CP_PAIR, D5CP_PARITY, D5CP_EXTREMA, D5CP_FRAME, D5CP_TRIANGLE,
       D5CP_INVALID };
enum { D5CP_SAME=1, D5CP_OPP=2, D5CP_BOTH=3 };
typedef struct {
    D5QRange gram[6],edge[D5CP_N],projected[D5CP_ROWS][4],height[D5CP_ROWS];
    int n;
} D5CPBox;
typedef struct { int min_cap,max_floor; } D5CPLimits; /* strict, millionths */
typedef struct {
    uint64_t same[D5CP_ROWS],opposite[D5CP_ROWS];
    unsigned base[D5CP_N],small[D5CP_N],large[D5CP_N];
    int rows;
} D5CPSigns;
typedef struct { D5BInt lo,hi; int radius; } D5CPHeight; /* squared height, upper projected radius */
static inline int d5cp_length(int n) { return n>=7 && n<=D5CP_N && (n&1); }
static inline int d5cp_rows(int n) { return n+(41-n)/2-4; }
static inline int d5cp_root(D5CPBox *b,int n) {
    if(!d5cp_length(n)) return 0;
    const int u=D5B_SCALE;
    memset(b,0,sizeof *b);
    b->n=n;
    for(int e=0;e<6;++e) b->gram[e]=(D5QRange){-u/2,u/2};
    for(int i=0;i<n;++i) b->edge[i]=(D5QRange){D5CP_EDGE_LO,D5CP_EDGE_HI};
    for(int i=0;i<d5cp_rows(n);++i) {
        b->height[i]=(D5QRange){0,u};
        for(int j=0;j<4;++j) b->projected[i][j]=(D5QRange){-u,u};
        b->projected[i][0]=(D5QRange){-u/2,u/2};
    }
    return 1;
}
static inline int d5cp_range(D5QRange x,int l,int h) {
    return x.lo>=l && x.lo<=x.hi && x.hi<=h;
}
static inline int d5cp_valid(const D5CPBox *b) {
    const int u=D5B_SCALE;
    if(!d5cp_length(b->n)) return 0;
    for(int e=0;e<6;++e) if(!d5cp_range(b->gram[e],-u/2,u/2)) return 0;
    for(int i=0;i<b->n;++i) if(!d5cp_range(b->edge[i],0,D5CP_DEN)) return 0;
    for(int i=0;i<d5cp_rows(b->n);++i) {
        if(!d5cp_range(b->height[i],0,u)) return 0;
        for(int j=0;j<4;++j) if(!d5cp_range(b->projected[i][j],-u,u)) return 0;
    }
    return 1;
}
/* Cauchy-Binet and the outside frame moment bound, D5CycleProjection.md.
   The denominator is at most 4,165,000. Every squared Cholesky pivot is
   at least the determinant, since all the other pivots are at most one. */
static inline D5BInt d5cp_det_floor(int n) {
    const D5BInt p=(41-n)/2,choose=p*(p-1)*(p-2)*(p-3)/24;
    return d5b_square(D5B_SCALE)*(p*p*p*(27*p-273))/(1750*choose);
}
static inline int d5cp_anchors(const D5CPBox *b,D5QRange a[4][4],D5BInt inv[4]) {
    const int u=D5B_SCALE;
    const D5BInt floor_det=d5cp_det_floor(b->n),unit=d5b_square(u);
    const int pivot=d5b_sqrt_floor(floor_det);
    D5BInt prod=u;
    memset(a,0,16*sizeof(D5QRange));
    for(int i=0;i<4;++i) {
        for(int j=0;j<i;++j)
            if(!d5q_coordinate(b->gram[d5q_edge(i,j)],a[i],a[j],j)) return 0;
        if(!d5q_unit_pivot(a[i],i,pivot)) return 0;
        prod=d5b_up(prod*d5b_square(a[i][i].hi),unit);
        if(prod*u<floor_det) return 0;
    }
    /* Column k of A^-1 / 4. Its squared norm is (G^-1)_kk / 16
       and (G^-1)_kk <= 1/det G by Hadamard. Unit clipping is safe. */
    for(int k=0;k<4;++k) {
        D5QRange col[4]={{0,0}};
        D5BInt sum=0;
        for(int i=k;i<4;++i) {
            int rhs=k==i?u/4:0;
            if(!d5q_coordinate((D5QRange){rhs,rhs},col,a[i],i)) return 0;
            sum+=d5b_min_sq(col[i].lo,col[i].hi);
        }
        inv[k]=d5b_max(u,d5b_down(16*sum,u));
    }
    return 1;
}
static inline int d5cp_outside(const D5QRange p[4],D5BInt h2,D5QRange a[4][4],const D5BInt inv[4]) {
    /* Replacing pole k has squared volume ratio c_k^2 + h^2 (G^-1)_kk.
       In particular |c_k|<=1, so the shared unit-clipped solve applies. */
    const int u=D5B_SCALE;
    D5QRange c[4];
    for(int k=3;k>=0;--k) {
        D5BInt lo=(D5BInt)p[k].lo*u,hi=(D5BInt)p[k].hi*u;
        for(int j=k+1;j<4;++j) {
            lo-=d5b_star_product(c[j],a[j][k],1);
            hi-=d5b_star_product(c[j],a[j][k],0);
        }
        if(!d5q_divide(lo,hi,a[k][k],c+k)) return 0;
        const D5BInt left=d5b_square(u)-d5b_min_sq(c[k].lo,c[k].hi);
        if(d5b_down(h2,u)*inv[k]>left) return 0;
    }
    return 1;
}
static inline int d5cp_height(const D5QRange p[4],D5QRange h,D5CPHeight *r) {
    const D5BInt unit=d5b_square(D5B_SCALE);
    D5BInt lo=unit,hi=unit;
    for(int j=0;j<4;++j) {
        lo-=d5b_max_sq(p[j].lo,p[j].hi);
        hi-=d5b_min_sq(p[j].lo,p[j].hi);
    }
    r->lo=d5b_max(lo,d5b_square(h.lo));
    r->hi=d5b_min(hi,d5b_square(h.hi));
    if(r->hi<r->lo) return 0;
    r->radius=d5b_ceil_root(unit-r->lo);
    return 1;
}
/* Compare sqrt(x*y) with t exactly, even when xy needs 120 bits.
   For positive inputs compare x/t with t/y by Euclidean division,
   reversing the comparison after each reciprocal. */
static inline int d5cp_radical(D5BInt x,D5BInt y,D5BInt t) {
    if(t<0) return 1;
    if(!x || !y) return t?-1:0;
    if(!t) return 1;
    if(x<t && y<t) return -1;
    if(x>t && y>t) return 1;
    D5BInt a=x,b=t,c=t,d=y;
    int order=1;
    for(;;) {
        const D5BInt l=a/b,r=c/d;
        if(l!=r) return l<r?-order:order;
        const D5BInt v=a%b,w=c%d;
        if(!v || !w) return v==w?0:(v?order:-order);
        a=b; b=v; c=d; d=w; order=-order;
    }
}
typedef struct { D5BInt lo,hi; D5CPHeight x,y; } D5CPPair;
/* dot = projected dot + sign * sqrt(x y), in squared grid units.
   All scaled operands are bounded by 2 * 2^20 * 2^40 on both proof grids. */
static inline int d5cp_grid_cmp(const D5CPPair *p,int sign,int upper,int value,int den) {
    const D5BInt delta=(D5BInt)value*d5b_square(D5B_SCALE)
                      -(upper?p->hi:p->lo)*den;
    const int high=(sign>0)==upper;
    const D5BInt x=high?p->x.hi:p->x.lo,y=high?p->y.hi:p->y.lo;
    return sign*d5cp_radical(x*den,y*den,sign*delta);
}
static inline unsigned d5cp_grid_allowed(const D5CPPair *p,int lo,int hi,int strict_lo,int strict_hi,int den) {
    if(lo>hi || (lo==hi && (strict_lo || strict_hi))) return 0;
    unsigned mask=0;
    for(int sign=1;sign>=-1;sign-=2) {
        if(d5cp_grid_cmp(p,sign,1,lo,den)<strict_lo || d5cp_grid_cmp(p,sign,0,hi,den)>-strict_hi) continue;
        mask|=sign>0?D5CP_SAME:D5CP_OPP;
    }
    return mask;
}
static inline unsigned d5cp_allowed(const D5CPPair *p,int lo,int hi,int strict_lo,int strict_hi) {
    return d5cp_grid_allowed(p,lo,hi,strict_lo,strict_hi,D5CP_DEN);
}
static inline unsigned d5cp_edge_mask(const D5CPPair *p,D5QRange mag,int floor_a,int cap_a) {
    const int low=(int)d5b_max(mag.lo,floor_a),high=(int)d5b_min(mag.hi,cap_a);
    return d5cp_allowed(p,-high,-low,high==cap_a,low==floor_a);
}
static inline void d5cp_force(D5CPSigns *s,int i,int j,unsigned mask) {
    if(mask==D5CP_BOTH) return;
    uint64_t *adj=mask==D5CP_SAME?s->same:s->opposite;
    adj[i]|=UINT64_C(1)<<j;
    adj[j]|=UINT64_C(1)<<i;
}
/* Each alternative on an edge is also tested against the two strict
   extremum witnesses. A single connected component may couple them. */
static inline int d5cp_extrema(const D5CPSigns *s,int n,D5CPLimits limits) {
    for(int i=0;i<n;++i) if(s->small[i])
        for(int j=0;j<n;++j) if(s->large[j]) {
            if(i==j && (limits.min_cap<=limits.max_floor || !(s->small[i]&s->large[j]))) continue;
            if(s->small[i]==s->base[i] && s->large[j]==s->base[j]) return 1;
            D5CPSigns trial=*s;
            d5cp_force(&trial,i,(i+1)%n,s->small[i]);
            d5cp_force(&trial,j,(j+1)%n,s->large[j]);
            if(d5q_signed_consistent((unsigned)s->rows,trial.opposite,trial.same)) return 1;
        }
    return 0;
}
static inline int d5cp_pairs(const D5CPBox *b,const D5CPHeight *h,D5CPLimits limits,D5CPSigns *s) {
    const int n=b->n;
    for(int i=0;i<s->rows;++i) for(int j=0;j<i;++j) {
        /* AM-GM between the two squared radii stays exact when equal. */
        const D5BInt bound=d5b_min((D5BInt)h[i].radius*h[j].radius,
                                    d5b_square(D5B_SCALE)-(h[i].lo+h[j].lo)/2);
        const D5QRange *pi=b->projected[i],*pj=b->projected[j];
        const D5BInt lo=d5b_max(-bound,d5q_dot(pi,pj,0));
        const D5BInt hi=d5b_min(bound,d5q_dot(pi,pj,1));
        const D5CPPair pair={lo,hi,h[i],h[j]};
        if(lo>hi) return D5CP_PAIR;
        unsigned mask;
        if(i<n && (i==j+1 || (i==n-1 && !j))) {
            const int e=(i==j+1)?j:i;
            D5QRange mag=b->edge[e];
            mask=d5cp_edge_mask(&pair,mag,D5CP_EDGE_LO,D5CP_EDGE_HI);
            if(!mask) return D5CP_EDGE;
            s->base[e]=mask;
            s->small[e]=d5cp_edge_mask(&pair,mag,D5CP_EDGE_LO,limits.min_cap);
            s->large[e]=d5cp_edge_mask(&pair,mag,limits.max_floor,D5CP_EDGE_HI);
        } else {
            mask=d5cp_allowed(&pair,-D5CP_DEN/2,D5CP_DEN/2,0,0);
            if(!mask) return D5CP_PAIR;
        }
        d5cp_force(s,i,j,mask);
    }
    if(!d5q_signed_consistent((unsigned)s->rows,s->opposite,s->same)) return D5CP_PARITY;
    return d5cp_extrema(s,n,limits)?D5CP_OPEN:D5CP_EXTREMA;
}
/* The p outside lines with each alternating (n-1)/2-subset give n
   compatible 20-sets. Keep all five diagonal frame errors together.
   Charge the quartic losses on the known anchor incidences once per
   direction of the ordered pair, discarding the other nonnegative terms. */
static inline D5BInt d5cp_loss(D5BInt lo,D5BInt hi) {
    const int u=D5B_SCALE;
    const int l=(int)d5b_max(-u/2,d5b_down(lo,u)),r=(int)d5b_min(u/2,d5b_up(hi,u));
    const D5BInt a=d5b_down(d5b_min_sq(l,r),u),b=d5b_up(d5b_max_sq(l,r),u);
    return d5b_min(a*(u/4-a),b*(u/4-b));
}
typedef struct { D5BInt low[5],high[5],loss; int possible,strong; } D5CPMoment;
static inline void d5cp_add(D5CPMoment *s,const D5QRange x[4],D5BInt lo,D5BInt hi) {
    for(int k=0;k<4;++k) {
        s->low[k]+=d5b_min_sq(x[k].lo,x[k].hi);
        s->high[k]+=d5b_max_sq(x[k].lo,x[k].hi);
    }
    s->low[4]+=lo;
    s->high[4]+=hi;
    const D5BInt unit=d5b_square(D5B_SCALE);
    s->possible+=4*hi>unit;
    s->strong+=1600*hi>729*unit; /* (27/40)^2 */
}
static inline int d5cp_twenty(const D5CPBox *b,const D5CPHeight *h,const D5CPMoment *outer,
                              const D5BInt loss[D5CP_ROWS]) {
    const int u=D5B_SCALE;
    const D5BInt unit=d5b_square(u);
    for(int first=0;first<b->n;++first) {
        D5CPMoment m=*outer;
        for(int k=0;k<b->n-1;k+=2) {
            const int i=(first+k)%b->n;
            d5cp_add(&m,b->projected[i],h[i].lo,h[i].hi);
            m.loss+=loss[i];
        }
        /* Adjoin the common normal to this compatible 20-set. A lone
           conflict among 21 lines must have magnitude above .675. */
        if(m.possible<2 && !m.strong) return 0;
        D5BInt d=0;
        for(int k=0;k<5;++k) {
            const D5BInt err=d5b_max(0,d5b_max(m.low[k]-4*unit,4*unit-m.high[k]));
            d+=d5b_square(err/u);
        }
        if(35*d+168*m.loss>60*unit) return 0;
    }
    return 1;
}
/* Projection into the orthogonal four-space would give p compatible
   projected lines with squared coherence <= z. The S^3 quartic
   t^2(t^2-z) forces (2p-8) z >= p-8 for z<1/2. */
static inline int d5cp_fifth_possible(int p,D5BInt r,D5BInt u) {
    return (2*p-8)*d5b_square(u/2+r)>=(p-8)*d5b_square(u-r);
}
static inline int d5cp_fifth(int p,int highest) {
    return d5cp_fifth_possible(p,d5b_up(d5b_square(highest),D5B_SCALE),D5B_SCALE);
}
/* v goes up with either input on [.675,.971]^2. The product of the
   two outer vertices of a length-two path cannot exceed 1/2. */
static inline int d5cp_triangles(const D5CPBox *b) {
    for(int i=0;i<b->n;++i) {
        D5BInt a=d5b_max(b->edge[i].lo,D5CP_EDGE_LO);
        D5BInt v=d5b_max(b->edge[(i+1)%b->n].lo,D5CP_EDGE_LO);
        if(4*(a*a-a*v+v*v)>3*d5b_square(D5CP_DEN)) return 0;
    }
    return 1;
}
static inline int d5cp_contract(const D5CPBox *b,D5CPLimits limits,D5CPSigns *s) {
    memset(s,0,sizeof *s);
    if(!d5cp_valid(b) || limits.min_cap<=D5CP_EDGE_LO || limits.min_cap>D5CP_EDGE_HI ||
       limits.max_floor<D5CP_EDGE_LO || limits.max_floor>=D5CP_EDGE_HI) return D5CP_INVALID;
    const int n=b->n,u=D5B_SCALE;
    const D5BInt unit=d5b_square(u);
    s->rows=d5cp_rows(n);
    if(!d5cp_triangles(b)) return D5CP_TRIANGLE;
    D5QRange a[4][4];
    D5BInt inv[4],loss[D5CP_ROWS]={0};
    if(!d5cp_anchors(b,a,inv)) return D5CP_GRAM;
    D5CPMoment outer={{0},{0},0,0,0};
    D5CPHeight h[D5CP_ROWS];
    for(int j=0;j<4;++j) d5cp_add(&outer,a[j],0,0);
    for(int e=0;e<6;++e)
        outer.loss+=d5cp_loss((D5BInt)b->gram[e].lo*u,(D5BInt)b->gram[e].hi*u);
    int highest=0;
    for(int i=0;i<s->rows;++i) {
        const D5QRange *x=b->projected[i];
        if(!d5cp_height(x,b->height[i],h+i)) return D5CP_RADIUS;
        for(int j=0;j<4;++j) {
            const D5BInt lo=d5q_dot(x,a[j],0),hi=d5q_dot(x,a[j],1);
            if(lo>unit/2 || hi< -unit/2) return D5CP_ANCHOR;
            loss[i]+=d5cp_loss(lo,hi);
        }
        if(i>=n) {
            if(!d5cp_outside(x,h[i].lo,a,inv)) return D5CP_SWAP;
            highest=(int)d5b_max(highest,d5b_ceil_root(h[i].hi));
            d5cp_add(&outer,x,h[i].lo,h[i].hi);
            outer.loss+=loss[i];
        }
    }
    if(!d5cp_fifth((41-n)/2,highest)) return D5CP_FRAME;
    const int verdict=d5cp_pairs(b,h,limits,s);
    if(verdict!=D5CP_OPEN) return verdict;
    return d5cp_twenty(b,h,&outer,loss)?D5CP_OPEN:D5CP_FRAME;
}
#endif
