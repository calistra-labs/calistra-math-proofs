#ifndef CNC_DIM5_QUARTET_PROJECTION_H
#define CNC_DIM5_QUARTET_PROJECTION_H
#include "Dim5BasisCertificate.h"
#include "Dim5QuartetShell.h"

/* A maximum-sum quartet in R^5. Its six Gram entries have index order
   01,02,03,12,13,23. Free rows are projections onto an orthonormal basis
   of its span, in nondecreasing order of squared projection length.
   The missing scalar is a signed square root. No center is discarded. */
enum { D5Q_FREE=37, D5Q_EDGES=6 };
typedef D5BStarRange D5QRange;
typedef struct {
    D5QRange gram[6], projected[D5Q_FREE][4];
    unsigned free_count;
} D5QBox;
enum { D5Q_OPEN, D5Q_GRAM, D5Q_RADIUS, D5Q_ANCHOR, D5Q_EXCHANGE, D5Q_PAIR, D5Q_ODD, D5Q_CAP_INTERSECTION };
static const int d5q_edges[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};

static inline int d5q_edge(int a,int b) {
    if(a>b) { const int t=a; a=b; b=t; }
    return a*(7-a)/2+b-a-1;
}
static inline D5BInt d5q_dot(const D5QRange a[4],const D5QRange b[4],int upper) {
    D5BInt v=0;
    for(int i=0;i<4;++i) v+=d5b_star_product(a[i],b[i],upper);
    return v;
}
/* Solve a positive triangular pivot equation in fixed-point units. */
static inline int d5q_divide(D5BInt lo,D5BInt hi,D5QRange pivot,D5QRange *v) {
    if(pivot.lo<=0) return 0;
    const D5BInt a=d5b_down(lo,lo<0?pivot.lo:pivot.hi);
    const D5BInt b=d5b_up(hi,hi<0?pivot.hi:pivot.lo);
    if(a>D5B_SCALE || b < -D5B_SCALE || a>b) return 0;
    v->lo=(int)d5b_max(-D5B_SCALE,a); v->hi=(int)d5b_min(D5B_SCALE,b);
    return 1;
}
/* Outward triangular coordinates shared by four- and five-anchor charts. */
static inline int d5q_coordinate(D5QRange rhs,D5QRange *row,const D5QRange *anchor,int j) {
    D5BInt lo=(D5BInt)D5B_SCALE*rhs.lo,hi=(D5BInt)D5B_SCALE*rhs.hi;
    for(int k=0;k<j;++k) {
        lo-=d5b_star_product(row[k],anchor[k],1);
        hi-=d5b_star_product(row[k],anchor[k],0);
    }
    return d5q_divide(lo,hi,anchor[j],&row[j]);
}
static inline int d5q_unit_pivot(D5QRange *row,int i,int floor_pivot) {
    D5BInt low=d5b_square(D5B_SCALE),high=low;
    for(int k=0;k<i;++k) {
        low-=d5b_max_sq(row[k].lo,row[k].hi);
        high-=d5b_min_sq(row[k].lo,row[k].hi);
    }
    if(high<0) return 0;
    row[i].lo=(int)d5b_max(floor_pivot,d5b_sqrt_floor(d5b_max(0,low)));
    row[i].hi=d5b_ceil_root(high);
    return row[i].lo<=row[i].hi;
}
/* G=(I+J)/2-E with E nonnegative and maximum row sum below 21/100.
   Hence G>=(29/100)I. Each squared pivot (a Schur complement)
   is at least 29/100 by minimizing over preceding coordinates. */
static inline int d5q_frame(const D5QRange g[6],D5QRange a[4][4]) {
    const int u=D5B_SCALE;
    const D5BInt unit=d5b_square(u);
    D5BInt sumhi=0;
    memset(a,0,16*sizeof(D5QRange));
    for(int e=0;e<6;++e) {
        if(g[e].lo>g[e].hi || g[e].hi>u/2 || g[e].lo < -u) return 0;
        sumhi+=g[e].hi;
    }
    if(100*sumhi<=279*(D5BInt)u) return 0;
    const int floor_pivot=d5b_sqrt_floor((29*unit)/100);
    for(int i=0;i<4;++i) {
        for(int j=0;j<i;++j) {
            if(!d5q_coordinate(g[d5q_edge(i,j)],a[i],a[j],j)) return 0;
        }
        if(!d5q_unit_pivot(a[i],i,floor_pivot)) return 0;
    }
    return 1;
}
/* Sorted rows: 2m+1 points must place m+1 on one side. The sum of
   those unit vectors has squared norm at most (m+1)(m+2)/2.
   Six strictly pairwise-obtuse projected vectors cannot lie in R^4
   (split an affine dependence by sign). All lower bounds are closed. */
/* Polynomial identity over Q[t,s]. Five t values at each of two s
   values suffice by the degrees. U_j are the zonals for S^3. */
static inline int d5q_radial_law(void) {
    for(int s=0;s<=1;++s) for(int t=-2;t<=2;++t) {
        const int c[5]={7-12*s,10-14*s,8-8*s,4-2*s,1};
        int prev=1,now=2*t,total=c[0]+c[1]*now;
        for(int j=2;j<=4;++j) {
            const int next=2*t*now-prev; total+=c[j]*next; prev=now; now=next;
        }
        if(total!=4*(1+t)*(t-s)*(2*t+1)*(2*t+1)) return 0;
        /* 1296(1+t)(t-s)(t+4/9)^2; the constant coefficient
           reaches F(1)/18 exactly at s=961/2554. */
        const int b[5]={514-868*s,740-1028*s,595-612*s,306-162*s,81};
        prev=1; now=2*t; total=b[0]+b[1]*now;
        for(int j=2;j<=4;++j) {
            const int next=2*t*now-prev; total+=b[j]*next; prev=now; now=next;
        }
        if(total!=16*(1+t)*(t-s)*(9*t+4)*(9*t+4)) return 0;
    }
    return 1;
}
static inline D5BInt d5q_radial_floor(unsigned i,D5BInt unit) {
    const unsigned m=i/2,k=m+1;
    D5BInt low=d5b_down((D5BInt)m*unit,2*k);
    if(k>=6) low=d5b_max(low,unit/2);
    /* On S^3, (1+t)(t-s)(t+1/2)^2 gives M <= 36/(6-5r)
       with s=1-1/(2r). All M same-side rows project to this code
       when r<=3/4. Up to r=13/16 one exceptional pole can be removed. */
    if(k>=11) low=d5b_max(low,d5b_min(3*unit/4,d5b_down((6*(D5BInt)k-36)*unit,5*k)));
    if(k>=17) low=d5b_max(low,d5b_down((6*(D5BInt)m-36)*unit,5*m));
    return low;
}
/* Of 37 free centers, at least 19 share a normal sign. At most one has
   normal height greater than 2*sqrt(1-r) for r <= 13/16. The other 18
   have normalized projection products <= 1-1/(2r). The second polynomial
   in d5q_radial_law bounds their cardinality below 18 for r < 1277/1593. */
static inline D5BInt d5q_last_radial_floor(D5BInt unit) {
    return d5b_down(1277*unit,1593);
}
/* A zero row has no forced orientation. For a forced nonzero height
   product, the sign is an equality or an inequality on the two signs. */
static inline int d5q_signed_consistent(unsigned n,const uint64_t *opposite,const uint64_t *same) {
    if(n>D5Q_FREE) return 0;
    int color[D5Q_FREE]={0};
    unsigned queue[D5Q_FREE];
    for(unsigned first=0;first<n;++first) if(!color[first]) {
        unsigned head=0,tail=0;
        color[first]=1; queue[tail++]=first;
        while(head<tail) {
            const unsigned i=queue[head++];
            const uint64_t eq=same?same[i]:0,adj=eq|opposite[i];
            if(eq&opposite[i]) return 0;
            for(unsigned j=0;j<n;++j) if(adj&(UINT64_C(1)<<j)) {
                const int want=(eq&(UINT64_C(1)<<j))?color[i]:-color[i];
                if(color[j] && color[j]!=want) return 0;
                if(!color[j]) { color[j]=want; queue[tail++]=j; }
            }
        }
    }
    return 1;
}
static inline int d5q_bipartite(unsigned n,const uint64_t edges[D5Q_FREE]) {
    return d5q_signed_consistent(n,edges,NULL);
}
/* A single ordered projection can rule out every extension of a shell cell
   before labeling any of the other free rows. */
static inline int d5q_projection(const D5QRange gram[6],D5QRange a[4][4],
                                  const D5QRange p[4],unsigned i,D5BInt w[4],
                                  D5BInt *rad_lo,D5BInt *rad_hi) {
    const int u=D5B_SCALE; const D5BInt unit=d5b_square(u);
    D5BInt low=0,high=0;
    for(int j=0;j<4;++j) {
        if(p[j].lo < -u || p[j].hi>u || p[j].lo>p[j].hi) return D5Q_RADIUS;
        low+=d5b_min_sq(p[j].lo,p[j].hi); high+=d5b_max_sq(p[j].lo,p[j].hi);
    }
    *rad_lo=d5b_max(low,d5q_radial_floor(i,unit));
    *rad_hi=d5b_min(high,unit);
    if(*rad_lo>*rad_hi) return D5Q_RADIUS;
    for(int j=0;j<4;++j) {
        w[j]=d5q_dot(p,a[j],0);
        if(w[j]>unit/2) return D5Q_ANCHOR;
    }
    for(int drop=0;drop<4;++drop) {
        D5BInt lhs=0,rhs=0;
        for(int j=0;j<4;++j) if(j!=drop) {
            lhs+=w[j]; rhs+=(D5BInt)u*gram[d5q_edge(drop,j)].hi;
        }
        if(lhs>rhs) return D5Q_EXCHANGE;
    }
    return D5Q_OPEN;
}
/* The eight halfspaces for one free center: four separation inequalities
   and four inequalities obtained by exchanging one marked anchor. Coordinates
   of the normals have scale U and offsets have scale U^2. */
typedef struct { D5QRange normal[4]; D5BInt offset; } D5QPlane;

static inline void d5q_planes(const D5QRange gram[6],D5QRange a[4][4],D5QPlane planes[8]) {
    const D5BInt unit=d5b_square(D5B_SCALE);
    for(int i=0;i<4;++i) {
        memcpy(planes[i].normal,a[i],sizeof(planes[i].normal));
        planes[i].offset=unit/2;
        D5QPlane *face=&planes[i+4];
        memset(face,0,sizeof(*face));
        for(int j=0;j<4;++j) if(j!=i) {
            face->offset+=(D5BInt)D5B_SCALE*gram[d5q_edge(i,j)].hi;
            for(int k=0;k<4;++k) {
                face->normal[k].lo+=a[j][k].lo;
                face->normal[k].hi+=a[j][k].hi;
            }
        }
    }
}

/* Enclose every real projection in the closed unit ball and all eight
   halfspaces. Solve each one-coordinate inequality with outward rounding.
   A fixed number of passes only affects how much can be proved. */
static inline int d5q_clip_caps(const D5QPlane planes[8],const D5QRange input[4],D5BInt floor2,D5QRange clipped[4]) {
    const D5BInt unit=d5b_square(D5B_SCALE);
    D5QRange p[4];
    memcpy(p,input,sizeof(p));
    for(int pass=0;pass<2;++pass) {
        D5BInt low=0;
        for(int j=0;j<4;++j) low+=d5b_min_sq(p[j].lo,p[j].hi);
        if(low>unit) return 0;
        int changed=0;
        for(int j=0;j<4;++j) {
            const D5BInt available=unit-low+d5b_min_sq(p[j].lo,p[j].hi);
            if(d5b_max_sq(p[j].lo,p[j].hi)<=available) continue;
            const int bound=d5b_ceil_root(available);
            if(p[j].lo < -bound) { p[j].lo=-bound; changed=1; }
            if(p[j].hi > bound) { p[j].hi=bound; changed=1; }
        }
        for(int k=0;k<8;++k) {
            const D5QPlane *plane=&planes[k];
            D5BInt term[4],sum=0;
            for(int j=0;j<4;++j) {
                term[j]=d5b_star_product(plane->normal[j],p[j],0);
                sum+=term[j];
            }
            if(sum>plane->offset) return 0;
            for(int j=0;j<4;++j) {
                const D5QRange v=plane->normal[j];
                if(v.lo<=0 && v.hi>=0) continue;
                const int sign=v.lo>0?1:-1;
                const D5BInt rhs=plane->offset-sum+term[j];
                const int least=sign>0?v.lo:-v.hi,most=sign>0?v.hi:-v.lo;
                const D5BInt bound=d5b_up(rhs,rhs<0?most:least);
                if(sign>0 && bound<p[j].hi) {
                    if(bound<p[j].lo) return 0;
                    p[j].hi=(int)bound; changed=1;
                } else if(sign<0 && -bound>p[j].lo) {
                    if(-bound>p[j].hi) return 0;
                    p[j].lo=(int)(-bound); changed=1;
                }
            }
        }
        D5BInt high=0;
        for(int j=0;j<4;++j) high+=d5b_max_sq(p[j].lo,p[j].hi);
        if(high<floor2) return 0;
        if(!changed) break;
    }
    if(clipped) memcpy(clipped,p,sizeof(p));
    return 1;
}
static inline int d5q_cap_intersection(const D5QPlane planes[8],const D5QRange input[4],D5BInt floor2) {
    return d5q_clip_caps(planes,input,floor2,NULL);
}

/* With total quartet deficit <147/800, G >= (253/800)I+J/2.
   Each row-sum bound can increase the certified lower eigenvalue. */
static inline int d5q_layer14_spectral_floor(const D5QRange g[6]) {
    int row[4]={0};
    for(int e=0;e<6;++e) {
        row[d5q_edges[e][0]]+=g[e].lo;
        row[d5q_edges[e][1]]+=g[e].lo;
    }
    int least=row[0];
    for(int i=1;i<4;++i) if(row[i]<least) least=row[i];
    const int global=(int)(253LL*D5B_SCALE/800);
    return least-D5B_SCALE>global?least-D5B_SCALE:global;
}

/* p's four anchor inner products enclose b. The maximum of
   b^T (a I + J/2)^(-1) b on a rectangle occurs at one of its vertices. */
static inline int d5q_outer_possible(int spectral,D5QRange anchors[4][4],const D5QRange p[4]) {
    const int u=D5B_SCALE;
    D5QRange b[4];
    for(int j=0;j<4;++j) {
        b[j].lo=(int)d5b_max(-u,d5b_down(d5q_dot(anchors[j],p,0),u));
        b[j].hi=(int)d5b_min(u/2,d5b_up(d5q_dot(anchors[j],p,1),u));
        if(b[j].lo>b[j].hi) return 0;
    }
    const D5BInt axis=spectral+2*u;
    const D5BInt needed=1277*(D5BInt)2*u*spectral*axis;
    for(unsigned mask=0;mask<16;++mask) {
        D5BInt sum=0,squares=0;
        for(unsigned j=0;j<4;++j) {
            const int v=(mask&(1u<<j))?b[j].hi:b[j].lo;
            sum+=v; squares+=d5b_square(v);
        }
        if(1593*(2*axis*squares-u*sum*sum)>=needed) return 1;
    }
    return 0;
}

/* Four positive anchors cover the full innermost quartet bin.
   Finite directional census and the S^3 polynomial in D5FiveAnchorRigidity.md. */
static inline int d5q_regular_grid_capacity(void) {
    const int64_t den=23LL*10000*128*128;
    const int64_t error=2LL*111*111*128*128+22LL*23*1000*128+23LL*10000;
    if(8*error>=den || 25*191*191<=54*128*128 || 8*1445!=85*136 || 85>=8*11) return 0;
    /* Four exact evaluations prove the cubic identity in the U_j basis. */
    for(int t=0;t<4;++t) {
        const int u1=2*t,u2=2*t*u1-1,u3=2*t*u2-u1;
        if(136+227*u1+185*u2+75*u3!=(6*t-1)*(10*t+7)*(10*t+7)) return 0;
    }
    int labels[30][4],kind[30],sums[30],n=0,zero=0,boundary=0,reserved=0,small=0;
    for(unsigned index=0;index<625;++index) {
        unsigned k=index;
        int z[4],sum=0,sq=0;
        for(int i=0;i<4;++i) { z[i]=(int)(k%5)-2; k/=5; sum+=z[i]; sq+=z[i]*z[i]; }
        const int q=5*sq-sum*sum;
        if(4*q>=45) continue;
        if(q==0) { ++zero; continue; }
        if(q==10) {
            ++boundary;
            for(int i=0;i<4;++i) if(z[i]==2) { ++reserved; break; }
            continue;
        }
        if((q!=4 && q!=6) || n>=30) return 0;
        for(int i=0;i<4;++i) labels[n][i]=z[i];
        if(q==4) ++small;
        kind[n]=q; sums[n++]=sum;
    }
    if(zero!=1 || boundary!=20 || reserved!=4 || n!=30 || small!=10) return 0;
    for(int i=0;i<n;++i) for(int j=i;j<n;++j) {
        int dot=-sums[i]*sums[j];
        for(int k=0;k<4;++k) dot+=5*labels[i][k]*labels[j][k];
        if(dot<=0 || 36*dot*dot<=kind[i]*kind[j]) continue;
        const int h=kind[i]!=kind[j]?34:(kind[i]==4?43:27);
        if(8*dot-5+h<40) return 0;
    }
    return 4+(boundary-reserved)+2*(85/8);
}

static inline int d5q_contract(const D5QBox *b) {
    const int u=D5B_SCALE; const D5BInt unit=d5b_square(u);
    D5QRange a[4][4],z[D5Q_FREE];
    D5BInt w[D5Q_FREE][4],rad_lo[D5Q_FREE],rad_hi[D5Q_FREE],sum=0;
    uint64_t edges[D5Q_FREE]={0};
    if(b->free_count>D5Q_FREE || !d5q_frame(b->gram,a)) return D5Q_GRAM;
    D5QPlane planes[8];
    d5q_planes(b->gram,a,planes);
    for(int e=0;e<6;++e) sum+=(D5BInt)u*b->gram[e].hi;
    for(unsigned i=0;i<b->free_count;++i) {
        const int result=d5q_projection(b->gram,a,b->projected[i],i,w[i],&rad_lo[i],&rad_hi[i]);
        if(result!=D5Q_OPEN) return result;
        if(i==D5Q_FREE-1) rad_lo[i]=d5b_max(rad_lo[i],d5q_last_radial_floor(unit));
        if(!d5q_cap_intersection(planes,b->projected[i],rad_lo[i])) return D5Q_CAP_INTERSECTION;
        if(i) rad_lo[i]=d5b_max(rad_lo[i],rad_lo[i-1]);
    }
    for(unsigned r=b->free_count;r>0;--r) {
        const unsigned i=r-1;
        if(r<b->free_count) rad_hi[i]=d5b_min(rad_hi[i],rad_hi[r]);
        if(rad_hi[i]<rad_lo[i]) return D5Q_RADIUS;
        z[i].lo=d5b_sqrt_floor(unit-rad_hi[i]);
        z[i].hi=d5b_ceil_root(unit-rad_lo[i]);
    }
    for(unsigned i=0;i<b->free_count;++i) for(unsigned j=0;j<i;++j) {
        const D5BInt dot=d5q_dot(b->projected[i],b->projected[j],0);
        D5BInt cap=unit/2;
        for(int e=0;e<6;++e) {
            const int s=d5q_edges[e][0],t=d5q_edges[e][1];
            cap=d5b_min(cap,sum-(D5BInt)u*b->gram[e].lo-w[i][s]-w[i][t]-w[j][s]-w[j][t]);
        }
        if(dot-(D5BInt)z[i].hi*z[j].hi>cap) return D5Q_PAIR;
        if(dot+(D5BInt)z[i].lo*z[j].lo>cap) {
            edges[i]|=UINT64_C(1)<<j; edges[j]|=UINT64_C(1)<<i;
        }
    }
    return d5q_bipartite(b->free_count,edges)?D5Q_OPEN:D5Q_ODD;
}
#endif
