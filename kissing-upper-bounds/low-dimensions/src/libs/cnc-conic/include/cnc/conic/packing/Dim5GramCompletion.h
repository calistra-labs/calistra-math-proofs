#ifndef CNC_DIM5_GRAM_COMPLETION_H
#define CNC_DIM5_GRAM_COMPLETION_H
#include "Dim5CycleProjection.h"

/* One variable per unordered product. n is the number of representatives.
   The last p rows also have their antipodes. The diagonal is exactly one.
   A marked deep edge has an additional open upper endpoint at -1/2. */
enum { D5G_MAX=41, D5G_EDGES=820, D5G_UNIT=D5B_SCALE };
enum { D5G_OPEN, D5G_BOUND, D5G_TRIANGLE, D5G_STAR, D5G_TRACE,
       D5G_ENERGY, D5G_PIVOT, D5G_SIGN, D5G_RANK, D5G_INVALID };
typedef struct {
    D5QRange pair[D5G_EDGES];
    uint64_t deep[D5G_MAX];
    int n,p;
} D5GBox;
typedef struct {
    int rank,nfree,free_id[D5G_MAX],narrowed;
    uint64_t opp[D5Q_FREE],same[D5Q_FREE];
} D5GWitness;
static inline int d5g_index(int i,int j) {
    if(i<j) { int k=i; i=j; j=k; }
    return i*(i-1)/2+j;
}
static inline int d5g_init(D5GBox *b,int n,int p,int labelled) {
    if(n<1 || n>D5G_MAX || p<0 || p>n || p+n>D5G_MAX) return 0;
    b->n=n; b->p=p;
    memset(b->deep,0,sizeof b->deep);
    for(int i=1;i<n;++i) for(int j=0;j<i;++j)
        b->pair[d5g_index(i,j)]=(D5QRange){(labelled || i>=n-p)?-D5G_UNIT/2:-D5G_UNIT,D5G_UNIT/2};
    return 1;
}
static inline int d5g_mark(D5GBox *b,int i,int j) {
    if(i<0 || i>=b->n-b->p || j<0 || j>=b->n-b->p || i==j ||
       (b->deep[i]&(UINT64_C(1)<<j))) return 0;
    b->deep[i]|=UINT64_C(1)<<j; b->deep[j]|=UINT64_C(1)<<i;
    b->pair[d5g_index(i,j)]=(D5QRange){-D5G_UNIT,-D5G_UNIT/2};
    return 1;
}
static inline int d5g_valid(const D5GBox *b) {
    const int n=b->n,u=D5G_UNIT;
    if(n<1 || n>D5G_MAX || b->p<0 || b->p>n || n+b->p>D5G_MAX) return 0;
    for(int i=0;i<n;++i) {
        if((b->deep[i]>>n) || (b->deep[i]&(UINT64_C(1)<<i))) return 0;
        for(int j=0;j<i;++j) {
            const int deep=(int)((b->deep[i]>>j)&1);
            if(deep!=(int)((b->deep[j]>>i)&1) || (deep && i>=n-b->p)) return 0;
            if(!d5cp_range(b->pair[d5g_index(i,j)],i>=n-b->p?-u/2:-u,deep?-u/2:u/2)) return 0;
        }
    }
    return 1;
}
static inline int d5g_intersect(D5GBox *b,int i,int j,D5BInt lo,D5BInt hi,D5GWitness *w) {
    D5QRange *v=&b->pair[d5g_index(i,j)];
    if(hi<v->lo || lo>v->hi || lo>hi) return 0;
    if(lo>v->lo) { v->lo=(int)lo; ++w->narrowed; }
    if(hi<v->hi) { v->hi=(int)hi; ++w->narrowed; }
    return !((b->deep[i]>>j)&1) || v->lo< -D5G_UNIT/2;
}
/* Unit neighbors with depths at least a project onto S^3 with
   z <= s=(1/2-a^2)/(1-a^2). Use the simplex inequality for s<0,
   then the quadratic and quartic zonal bounds for 0<=s<=1/3.
   c approximates the optimal 1/(6s). Its exact value is immaterial. */
static inline int d5g_projected_star(int m,int a) {
    if(m<3 || a<=D5G_UNIT/2) return 0;
    const int64_t U=d5b_square(D5G_UNIT),A=d5b_square(a);
    if(A==U) return 1;
    const int64_t N=U-2*A,D=2*(U-A);
    if(N<0) return D+(m-1)*N<0;
    /* (1+z)(z-s) has constant 1/4-s and value 2(1-s) at one. */
    if(m*(D-4*N)>8*(D-N)) return 1;
    const int64_t h=3000,s=d5b_up(h*N,D);
    if(s<50 || s>h/3) return 0;
    const int64_t c=(h*h+3*s)/(6*s);
    /* F(z)=(1+z)(z-s)(z+c)^2 in U_j, all scaled by 16h^3. */
    const int64_t b=2*c+h-s,v=c*c+2*c*(h-s)-s*h,w=(h-s)*c*c-2*s*c*h;
    const int64_t f0=2*h*h*h+4*h*v-16*s*c*c;
    const int64_t f1=4*b*h*h+8*w,f2=3*h*h*h+4*h*v;
    const int64_t at_one=32*(h-s)*(h+c)*(h+c);
    return f0>0 && f1>=0 && f2>=0 && b>=0 && m*f0>at_one;
}
/* Negative triples and star Gram minors. A subset of d neighbors has
   (sum a_i)^2 <= d + 2 sum_{i<j} g_ij. At a fixed degree the largest
   lower endpoints give the strongest unit-cap version. Each pair of
   negative depths also forces g_ij >= ab-sqrt((1-a^2)(1-b^2)). */
static inline int d5g_stars(D5GBox *b,D5GWitness *w) {
    const int u=D5G_UNIT;
    const D5BInt unit=d5b_square(u);
    for(int i=0;i<b->n;++i) {
        int id[D5G_MAX],v[D5G_MAX],rad[D5G_MAX],d=0;
        for(int j=0;j<b->n;++j) if(i!=j) {
            const int x=-b->pair[d5g_index(i,j)].hi;
            if(x<u/2) continue;
            int k=d++;
            while(k && x>v[k-1]) { v[k]=v[k-1]; id[k]=id[k-1]; --k; }
            v[k]=x; id[k]=j;
        }
        D5BInt sum=0,ss=0,cap=0;
        for(int j=0;j<d;++j) {
            rad[j]=d5b_ceil_root(unit-d5b_square(v[j]));
            const int a=id[j];
            sum+=v[j]; ss+=d5b_square(v[j]); cap+=unit;
            /* Optimize the positive Schur test vector on each prefix.
               For m=j+1 use c_i=a_i-sum(a)/(m+1). */
            if((j+2)*v[j]>=sum && 2*((j+2)*ss-sum*sum)>(j+2)*unit) return D5G_STAR;
            if(d5g_projected_star(j+1,v[j])) return D5G_STAR;
            for(int k=0;k<j;++k) {
                const int c=id[k];
                if((b->deep[i]&b->deep[a]&(UINT64_C(1)<<c)) && ((b->deep[i]>>a)&1))
                    return D5G_TRIANGLE;
                const D5BInt lo=(D5BInt)v[j]*v[k]-(D5BInt)rad[j]*rad[k];
                if(!d5g_intersect(b,a,c,d5b_down(lo,u),u/2,w)) return D5G_TRIANGLE;
                cap+=2*(D5BInt)u*b->pair[d5g_index(a,c)].hi;
            }
            if(d5b_square(sum)>cap) return D5G_STAR;
        }
    }
    return D5G_OPEN;
}
/* Majorize the degree-four projective energy by the two endpoints
   in squared product. q(z) = z(4z-1)/3 is convex in z. */
static inline int d5g_q_upper(D5QRange t) {
    const int u=D5G_UNIT;
    D5BInt a=d5b_down(d5b_min_sq(t.lo,t.hi),u),b=d5b_up(d5b_max_sq(t.lo,t.hi),u);
    return (int)d5b_up(d5b_max(a*(4*a-u),b*(4*b-u)),3*u);
}
static inline int d5g_weight_cut(const D5GBox *b) {
    /* Integer coordinate ascent only proposes weights. The last complete
       ordered-pair sum is the proof. 41^2 * 2048^2 * 2^20 fits int64. */
    if(b->n<=20) return 0;
    const int u=D5G_UNIT,m=1024;
    int q[D5G_EDGES],weight[D5G_MAX];
    for(int k=0;k<b->n*(b->n-1)/2;++k) q[k]=d5g_q_upper(b->pair[k]);
    for(int i=0;i<b->n;++i) weight[i]=0;
    for(int pass=0;pass<3;++pass) {
        for(int i=b->n-1;i>=0;--i) {
            D5BInt v=(D5BInt)m*u;
            for(int j=0;j<b->n;++j) if(i!=j) v-=(D5BInt)weight[j]*q[d5g_index(i,j)];
            weight[i]=(int)d5b_min(2*m,d5b_max(0,(v+u/2)/u));
        }
        D5BInt value=0;
        for(int i=0;i<b->n;++i) {
            D5BInt v=(D5BInt)(2*m-weight[i])*u;
            for(int j=0;j<i;++j) v-=2*(D5BInt)weight[j]*q[d5g_index(i,j)];
            value+=weight[i]*v;
        }
        if(value>21*d5b_square(m)*u) return 1;
    }
    return 0;
}
/* Incremental Cholesky in a common frame. A pivot is used only if
   its squared distance from the current span has positive lower bound.
   Reuse the one-dimensional sign test when the residual rank is one. */
static inline int d5g_rank(D5GBox *b,D5GWitness *out) {
    const int n=b->n,u=D5G_UNIT;
    const D5BInt unit=d5b_square(u);
    D5QRange x[D5G_MAX][5]={{{0,0}}};
    D5BInt low[D5G_MAX],high[D5G_MAX];
    int ids[D5G_MAX],rad[D5G_MAX];
    int free_n=n;
    for(int i=0;i<n;++i) ids[i]=i;
    for(int k=0;k<=5 && free_n;++k) {
        out->rank=k;
        D5BInt tr=0,sq=0,best=0;
        int pivot=-1;
        for(int it=0;it<free_n;++it) {
            int i=ids[it];
            low[i]=high[i]=unit;
            for(int t=0;t<k;++t) {
                low[i]-=d5b_max_sq(x[i][t].lo,x[i][t].hi);
                high[i]-=d5b_min_sq(x[i][t].lo,x[i][t].hi);
            }
            if(high[i]<0) return D5G_PIVOT;
            low[i]=d5b_max(0,low[i]);
            if(k==5 && low[i]) return D5G_RANK;
            rad[i]=k==5?0:d5b_ceil_root(high[i]);
            tr+=low[i]/u;
            sq+=d5b_square(d5b_up(high[i],u));
            if(low[i]>=u && k<5) {
                D5BInt merit=0;
                for(int j=0;j<n;++j) if(i!=j) {
                    const D5QRange t=b->pair[d5g_index(i,j)];
                    merit+=2*u-(t.hi-t.lo);
                }
                /* Prefer strong pivots with informative incident ranges. */
                merit=(low[i]/u)*(merit+1);
                if(merit>best) { best=merit; pivot=it; }
            }
        }
        if(k==4) {
            out->nfree=free_n;
            for(int t=0;t<free_n;++t) out->free_id[t]=ids[t];
        }
        for(int it=1;it<free_n;++it) for(int jt=0;jt<it;++jt) {
            const int i=ids[it],j=ids[jt],e=d5g_index(i,j);
            D5BInt l=0,h=0;
            for(int t=0;t<k;++t) {
                l+=d5b_star_product(x[i][t],x[j][t],0);
                h+=d5b_star_product(x[i][t],x[j][t],1);
            }
            l=d5b_max(-unit,l); h=d5b_min(unit,h);
            if(l>h) return D5G_PIVOT;
            const D5BInt R=(D5BInt)rad[i]*rad[j];
            if(!d5g_intersect(b,i,j,d5b_down(l-R,u),d5b_up(h+R,u),out))
                return k==5?D5G_RANK:D5G_PIVOT;
            D5QRange t=b->pair[e];
            D5BInt a=(D5BInt)t.lo*u-h,c=(D5BInt)t.hi*u-l;
            if(a>R || c< -R) return k==5?D5G_RANK:D5G_PIVOT;
            sq+=2*d5b_square(d5b_up(d5b_min(R,d5b_max(-a,c)),u));
            if(k==4) {
                D5CPPair pair={l,h,{low[i],high[i],0},{low[j],high[j],0}};
                const int strict=((b->deep[i]>>j)&1) && t.hi== -u/2;
                const unsigned mask=d5cp_grid_allowed(&pair,t.lo,t.hi,0,strict,u);
                if(!mask) return D5G_RANK;
                if(mask!=D5CP_BOTH) {
                    uint64_t *adj=mask==D5CP_SAME?out->same:out->opp;
                    adj[it]|=UINT64_C(1)<<jt; adj[jt]|=UINT64_C(1)<<it;
                }
            }
        }
        /* The projected Gram is PSD in dimension at most 5-k. */
        if(tr*tr>(5-k)*sq) return D5G_TRACE;
        if(k==4 && !d5q_signed_consistent((unsigned)free_n,out->opp,out->same)) return D5G_SIGN;
        if(pivot<0) break;
        const int pole=ids[pivot];
        ids[pivot]=ids[--free_n];
        if(!d5q_unit_pivot(x[pole],k,0) || x[pole][k].lo<=0) return D5G_PIVOT;
        for(int it=0;it<free_n;++it) {
            int i=ids[it];
            if(!d5q_coordinate(b->pair[d5g_index(i,pole)],x[i],x[pole],k))
                return D5G_PIVOT;
        }
        out->rank=k+1;
    }
    return D5G_OPEN;
}
static inline int d5g_contract(D5GBox *b,D5GWitness *out) {
    memset(out,0,sizeof *out);
    if(!d5g_valid(b)) return D5G_INVALID;
    for(int i=1;i<b->n;++i) for(int j=0;j<i;++j)
        if(((b->deep[i]>>j)&1) && b->pair[d5g_index(i,j)].lo>=-D5G_UNIT/2) return D5G_BOUND;
    int r=d5g_stars(b,out);
    if(r!=D5G_OPEN) return r;
    r=d5g_rank(b,out);
    if(r!=D5G_OPEN) return r;
    if(d5g_weight_cut(b)) return D5G_ENERGY;
    return D5G_OPEN;
}
#endif
