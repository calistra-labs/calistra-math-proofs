#ifndef CNC_DIM5_BASIS_CERTIFICATE_H
#define CNC_DIM5_BASIS_CERTIFICATE_H
/* Standalone proof arithmetic. Every bound applies to real coordinates. */
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { D5B_SCALE=1048576, D5B_DIM=5, D5B_MAX=41, D5B_COORDS=205 };
typedef int64_t D5BInt;
typedef struct { int32_t lo[D5B_COORDS], hi[D5B_COORDS]; int contact; } D5BBox;
typedef struct { uint32_t parent; int32_t cut; uint8_t axis, right; } D5BNode;
typedef struct {
    D5BBox root;
    D5BNode *nodes;
    uint32_t head, tail, capacity, parked;
    uint64_t closed;
    unsigned points, restrictions;
    int height_floor,replacement,cap_orders,coupled,panels;
    int order_lo[36],order_hi[36];
} D5BState;
typedef struct { const unsigned char *p; size_t left; } D5BInput;
enum { D5B_OPEN, D5B_SLAB, D5B_COUNT, D5B_ORDER, D5B_HEIGHT, D5B_NORM, D5B_PAIR, D5B_GREEDY, D5B_TUBE2, D5B_TUBE3, D5B_RULES };

static inline D5BInt d5b_square(D5BInt x) { return x*x; }
static inline D5BInt d5b_min(D5BInt a,D5BInt b) { return a<b?a:b; }
static inline D5BInt d5b_max(D5BInt a,D5BInt b) { return a>b?a:b; }
static inline D5BInt d5s_product(int a,int b,int c,int d,int upper) {
    D5BInt ac=(D5BInt)a*c,ad=(D5BInt)a*d,bc=(D5BInt)b*c,bd=(D5BInt)b*d;
    return upper?d5b_max(d5b_max(ac,ad),d5b_max(bc,bd)):d5b_min(d5b_min(ac,ad),d5b_min(bc,bd));
}
static inline D5BInt d5b_min_sq(int l,int u) {
    return l<=0 && u>=0 ? 0 : d5b_min(d5b_square(l),d5b_square(u));
}
static inline D5BInt d5b_max_sq(int l,int u) { return d5b_max(d5b_square(l),d5b_square(u)); }


enum { D5B_DEG=12 };
typedef struct { int radius,p,q,degree,a[D5B_DEG+1],b[D5B_DEG+1]; } D5BPolynomial;
static inline D5BInt d5b_down(D5BInt n,D5BInt d) { return n/d-(n%d<0); }
static inline D5BInt d5b_up(D5BInt n,D5BInt d) { return n/d+(n%d>0); }
static inline int d5b_cosines(int r,int p,int q) {
    D5BInt rn=100*(D5BInt)r+1,den=INT64_C(10000000000),rem=den-rn*rn;
    return r>=0 && r<999 && p>0 && p<=q && q<=10000 &&
           4*(D5BInt)p*p*rem>=den*10000*10000 &&
           2*(D5BInt)q*rem>=(den+2*rn*rn)*10000;
}
/* F_same=sum(a_k+b_k)U_k, F_opposite=sum(a_k-b_k)U_k. Mesh bounds plus
   a rigorous interpolation error cover the continuous projected domains. */
static inline int d5b_polynomial_limit(const D5BPolynomial *poly,int *shift) {
    /* Each rational cosine endpoint is an exact grid point. */
    enum { G=20000 };
    const D5BInt d=(D5BInt)G*32768;
    const int m=poly->degree;
    if(m<1 || m>D5B_DEG || !d5b_cosines(poly->radius,poly->p,poly->q)) return -1;
    D5BInt delta=0,diag=0;
    for(int k=0;k<=m;++k) {
        if(poly->a[k]<0 || poly->a[k]>1000000 || poly->b[k]<0 || poly->b[k]>1000000) return -1;
        diag+=(k+1)*(poly->a[k]+poly->b[k]);
    }
    for(int sign=-1;sign<=1;sign+=2) {
        D5BInt curvature=0,largest=INT64_MIN;
        int c[D5B_DEG+1];
        for(int k=0;k<=m;++k) {
            c[k]=poly->a[k]+sign*poly->b[k];
            /* Twice applying Markov's inequality gives (k+1)k^4. */
            curvature+=d5b_max(c[k],-c[k])*(k+1)*k*k*k*k;
        }
        int end=(int)d5b_up((D5BInt)G*(sign>0?poly->p:poly->q),10000);
        for(int z=-G;z<=end;++z) {
            D5BInt pl=d,ph=d,l=2*z*(d/G),h=l;
            D5BInt sum=c[0]*d+c[1]*l;
            for(int k=2;k<=m;++k) {
                D5BInt a=2*z*l,b=2*z*h;
                D5BInt nl=d5b_down(d5b_min(a,b),G)-ph,nh=d5b_up(d5b_max(a,b),G)-pl;
                pl=l; ph=h; l=nl; h=nh;
                sum+=(D5BInt)c[k]*(c[k]>=0?h:l);
            }
            largest=d5b_max(largest,sum);
        }
        delta=d5b_max(delta,d5b_up(largest,d)+d5b_up(curvature,8*(D5BInt)G*G));
    }
    if(delta>=poly->a[0]) return -1;
    *shift=(int)delta;
    return (int)((diag-delta)/(poly->a[0]-delta));
}

enum { D5B_SLABS=6, D5B_CIRCLE_RADIUS=4955, D5B_SPHERE_RADIUS=4136, D5B_PIVOT_DEN=10000 };
/* The circle gap is at most 2*pi/41; pi < 22/7 and cos(t) >= 1-t^2/2.
   For S^2 the disjoint caps have fractional area (1-cos(angle/2))/2. */
/* Round the Gram matrix of any 21 representative lines to half-integers.
   Weyl's perturbation bound and AM-GM bound every relevant integral minor. */
static inline int d5b_shell_gap(int radius) {
    const D5BInt g=1000000;
    if(radius<0 || radius>2000 || 4*d5b_square(g-radius)<=3*g*g) return 0;
    for(int k=2;k<=7;++k) {
        const int large=k<=6?k-1:5;
        const D5BInt eta=2*(k-1)*(D5BInt)radius;
        const D5BInt factor=d5b_up(2*k*g,large)+eta;
        D5BInt upper=g;
        for(int j=0;j<k-large;++j) upper=d5b_up(upper*eta,g);
        for(int j=0;j<large;++j) upper=d5b_up(upper*factor,g);
        if(upper>=g) return 0;
    }
    /* A tight frame of 21 such lines would require 64/5 nonzero
       off-diagonal entries in each row of its squared Gram matrix. */
    return (4*(21-5))%5!=0;
}
/* For each half-grid signature z=(rounded 2<a_i,x>) on a full-rank
   five-anchor frame, enclose the squared norm of its ideal lattice vector.
   See D5FiveAnchorRigidity.md for the perturbation and injectivity bounds. */
static inline int d5b_five_anchor_grid_capacity(int d5) {
    /* D5: sqrt(466/256)>1.34, sqrt(558/256)<1.49, sqrt(115)/50<.215.
       A5: sqrt(126/64)>1.4, sqrt(130/64)<1.45, sqrt(5)/25<.09.
       Equal rounded signatures force squared anchor-distance at most 1/125. */
    if(466LL*2500<=256LL*67*67 || 558LL*10000>=256LL*149*149 ||
       115LL*200*200>=2500LL*43*43 || 126*25<=64*49 ||
       130*400>=64*29*29 || 5*10000>=625*81 || 2944>=233*125) return 0;
    int count=0;
    for(unsigned index=0;index<3125;++index) {
        unsigned n=index;
        int z[5],sum=0,squares=0;
        for(int i=0;i<5;++i) {
            z[i]=(int)(n%5)-2; n/=5;
            sum+=z[i]; squares+=z[i]*z[i];
        }
        if(d5) {
            const int t=d5==1?z[0]+z[1]-z[4]:z[2]+z[3];
            const int v[5]={t,2*z[0]-t,2*z[1]-t,d5==1?2*z[2]-t:z[2]-z[3],d5==1?2*z[3]-t:2*z[4]-t};
            int n4=0;
            for(int i=0;i<5;++i) n4+=v[i]*v[i];
            if(64*n4>4*81 && 10000*n4<4*171*171) ++count;
        } else {
            const int n6=6*squares-sum*sum;
            if(100*n6>6*169 && 25*n6<6*64) ++count;
        }
    }
    return count;
}

/* Once every root is occupied, its covering caps exclude any extra center.
   After permuting to a regular leading quartet, 20(G0-3I/20) has
   leading block 7I+10J and last column with m=2 or 3 entries equal to ten. */
static inline int d5b_grid_saturation_law(void) {
    for(int m=2;m<=3;++m) if(17*7*47<=100*(47*m-10*m*m)) return 0;
    /* polar errors < .027 (D5), .008 (A5); translate each grid point
       to its occupied root by < .145 (D5), .072 (A5). */
    if(91LL*1000*1000<=96LL*973*973 || 63LL*125*125<=64LL*124*124 ||
       1LL*250*250>=75LL*29*29 || 5LL*125*125>=2LL*625*8*8) return 0;
    /* min root dot >= sqrt(2/5) or 1/sqrt(3), respectively. */
    return 63LL*(80000-841)-78LL*29*400>50LL*80000 &&
           1000LL*1000>3LL*572*572;
}

static inline int d5b_pivot_laws(void) {
    const D5BInt d=d5b_square(D5B_PIVOT_DEN);
    const D5BInt a=d5b_square(D5B_CIRCLE_RADIUS), b=d5b_square(D5B_SPHERE_RADIUS);
    return (d+2*a)*287*287 < (2*287*287-44*44)*(d-a) &&
           4*(d-b)*39*39 > 3*d*41*41;
}
typedef struct { int height, maximum; D5BInt constant, diagonal, signed_part; } D5BSlab;
static inline int d5b_weighted_limit(const D5BSlab *law,unsigned zeros) {
    const D5BInt full=law->diagonal+law->signed_part;
    const D5BInt num=full*law->diagonal-zeros*law->signed_part*law->constant;
    return num<0?0:(int)(num/(law->constant*law->diagonal));
}
static inline D5BSlab d5b_slab_data(const D5BPolynomial *p,int shift) {
    D5BSlab law={0};
    law.height=p->radius; law.constant=p->a[0]-shift; law.diagonal=-shift;
    for(int k=0;k<=p->degree;++k) {
        law.diagonal+=(k+1)*p->a[k]; law.signed_part+=(k+1)*p->b[k];
    }
    law.maximum=d5b_weighted_limit(&law,0);
    return law;
}
/* On S^(d-1) x S^(4-d), products of the normalized zonal kernels are
   positive semidefinite. Index i is the degree on the chosen subspace. */
enum { D5B_TGRID=512, D5B_TPREC=33554432, D5B_TINNER=4096 };
typedef struct { int dimension,radius,p,degree,c[D5B_DEG+1][D5B_DEG+1]; } D5BTube;
typedef struct { int lo[D5B_DEG+1],hi[D5B_DEG+1]; } D5BZonalRow;

static inline void d5b_zonal_row(D5BZonalRow *row,int dimension,int degree,int z,int g,int p) {
    /* Both callers choose p divisible by g. */
    row->lo[0]=row->hi[0]=p; row->lo[1]=row->hi[1]=z*(p/g);
    for(int k=1;k<degree;++k) {
        D5BInt a=(D5BInt)(2*k+dimension-2)*z*row->lo[k];
        D5BInt b=(D5BInt)(2*k+dimension-2)*z*row->hi[k];
        D5BInt den=(k+dimension-2)*g;
        D5BInt l=d5b_down(d5b_min(a,b)-(D5BInt)k*g*row->hi[k-1],den);
        D5BInt u=d5b_up(d5b_max(a,b)-(D5BInt)k*g*row->lo[k-1],den);
        row->lo[k+1]=(int)d5b_max(-p,l); row->hi[k+1]=(int)d5b_min(p,u);
    }
}
/* An upper bound on the number of neighbors in each of these caps. A
   negative threshold denotes t <= threshold, a positive one t >= threshold. */
enum { D5B_CAPS=14, D5B_PAIR_SCALE=10000 };
static const int d5b_cap_thresholds[D5B_CAPS]={
    -8670,-8170,-7910,-7750,-7080,-7010,-6500,-6010,-5500,-5010,4000,4400,4750,4990
};
static inline int d5b_cap_degree(int threshold) {
    D5BInt h=threshold<0?-threshold:threshold, h2=h*h, one=INT64_C(100000000);
    if(threshold<0) {
        for(int m=2;m<=5;++m) if(2*m*h2>(m+1)*one) return m-1;
        if(2*h2>one) return 5;
    }
    return (int)(36*one/(one+5*h2));
}
typedef struct {
    int low,high,degree,f[D5B_DEG+1],cap[D5B_CAPS],required,rank;
} D5BPairLaw;
static inline int d5b_in_cap(int twice_t,int threshold) {
    return threshold<0?twice_t<=2*threshold:twice_t>=2*threshold;
}
/* Near five nearly equiangular neighbors the rank-five identity is stable.
   B counts two deep bands. M counts the forced intermediate neighbor pair. */
static const int d5b_rank_ends[6]={-10000,-7850,-7742,-7720,1919,4999};
static inline int d5b_rank_weight(int doubled) {
    const int *e=d5b_rank_ends;
    if((2*e[0]<=doubled && doubled<=2*e[1]) || (2*e[2]<=doubled && doubled<=2*e[3])) return 2;
    return 2*e[4]<=doubled && doubled<=2*e[5]?-1:0;
}
static inline int d5b_rank_law(void) {
    const D5BInt l=10000,one=l*l;
    const int *e=d5b_rank_ends;
    const D5BInt a=-e[3],b=-e[2],c=-e[1],eps=l/2-e[5];
    /* A high neighbor plus four others exceeds the squared centroid cap 15.
       For five heights in [a,b], the equiangular inverse form is at most
       (5/3)b^2 + (5/2)(b-a)^2 by the variance bound. Its true value must
       be at least 1-8 eps when the five mutual cosines lie near 1/2. */
    return e[0]==-l && 0<a && a<=b && b<c && c<=l && 4*a>3*l &&
           0<eps && 8*eps<l && 2*a*a-one>=(D5BInt)e[4]*l &&
           d5b_square(4*a+c)>15*one &&
           10*b*b+15*d5b_square(b-a)<6*(one-8*eps*l);
}
static inline D5BInt d5b_step_bound(const D5BPairLaw *c,int twice_t) {
    D5BInt rhs=(2*c->low<=twice_t && twice_t<=2*c->high)?D5B_PAIR_SCALE:0;
    for(int j=0;j<D5B_CAPS;++j) if(d5b_in_cap(twice_t,d5b_cap_thresholds[j])) rhs+=c->cap[j];
    if(twice_t<=-10004) rhs-=c->required;
    rhs+=(D5BInt)c->rank*d5b_rank_weight(twice_t);
    return rhs;
}
static inline int d5b_count_pairs(const D5BPairLaw *c,unsigned n,int *correction,int *minimum) {
    if((n!=40 && n!=41) || c->degree<1 || c->degree>D5B_DEG || c->low< -10000 || c->high>5000 ||
       (c->high<c->low && !(c->low==0 && c->high==-1))) return 0;
    const int g=D5B_PAIR_SCALE,p=g*32768;
    D5BInt diag=0,curvature=0,largest=INT64_MIN,previous=0,upperCost=0;
    for(int k=0;k<=c->degree;++k) {
        if(c->f[k]<0 || c->f[k]>3000000) return 0;
        diag+=c->f[k]; curvature+=(D5BInt)c->f[k]*k*k*k*k;
    }
    if(c->required<0 || c->required>3000000 || c->rank<0 || c->rank>3000000 || (c->rank && !d5b_rank_law())) return 0;
    upperCost+=(D5BInt)c->rank*4*n;
    for(int j=0;j<D5B_CAPS;++j) {
        if(c->cap[j]<0 || c->cap[j]>3000000) return 0;
        upperCost+=(D5BInt)c->cap[j]*(n*d5b_cap_degree(d5b_cap_thresholds[j])/2);
    }
    const D5BInt interp=d5b_up(curvature,8*(D5BInt)g*g);
    for(int z=-g;z<=5000;++z) {
        D5BZonalRow v; d5b_zonal_row(&v,5,c->degree,z,g,p);
        D5BInt value=0; for(int k=0;k<=c->degree;++k) value+=(D5BInt)c->f[k]*v.hi[k];
        value=d5b_up(value,p);
        largest=d5b_max(largest,value-d5b_step_bound(c,2*z));
        if(z> -g) largest=d5b_max(largest,d5b_max(previous,value)+interp-d5b_step_bound(c,2*z-1));
        previous=value;
    }
    D5BInt delta=d5b_max(0,largest);
    D5BInt excess=(D5BInt)n*n*c->f[0]-n*diag-(D5BInt)n*(n-1)*delta-2*upperCost;
    if(n==41) excess+=46*(D5BInt)c->required;
    *correction=(int)delta; *minimum=(int)d5b_max(0,d5b_up(excess,2*D5B_PAIR_SCALE));
    return 1;
}
/* A histogram is a witness for the finite two-point relaxation. It has no
   point coordinates. Check the lower endpoint of every normalized moment. */
enum { D5B_MODEL_MAX=64 };
typedef struct { int size,t[D5B_MODEL_MAX],count[D5B_MODEL_MAX]; } D5BPairModel;
/* On S^4 the normalized Gegenbauer polynomial is the average of
   (t+i sqrt(1-t^2) cos(theta))^k under density 2 sin^2(theta)/pi.
   Its absolute value for every k>=2m is bounded by the corresponding
   absolute 2m-th moment. Evaluate that moment by positive convex steps. */
enum { D5B_TAIL_M=64 };
static inline D5BInt d5b_tail_abs(int t,int m) {
    const D5BInt one=INT64_C(100000000),x=d5b_square(t);
    D5BInt b[D5B_TAIL_M+1]; b[0]=one;
    for(int j=0;j<m;++j) b[j+1]=d5b_up((2*j+1)*b[j],2*j+4);
    for(int n=m;n>0;--n) for(int j=0;j<n;++j)
        b[j]=d5b_up(x*b[j]+(one-x)*b[j+1],one);
    return b[0];
}
/* -1 is a certified negative moment, 1 certifies every degree,
   and 0 records a degree at which the selected precision does not decide. */
static inline int d5b_all_moments(const D5BPairModel *m,int *order,D5BInt *margin) {
    const D5BInt p=INT64_C(1000000000000),one=INT64_C(100000000),g=10000;
    D5BInt last_l[D5B_MODEL_MAX],last_u[D5B_MODEL_MAX],lo[D5B_MODEL_MAX],hi[D5B_MODEL_MAX];
    int tail=0,uncertain=0;
    for(int j=4;j<=D5B_TAIL_M;j+=4) {
        D5BInt lower=41*one;
        for(int i=0;i<m->size;++i) lower-=2*(D5BInt)m->count[i]*d5b_tail_abs(m->t[i],j);
        if(lower>=0) {tail=2*j; *margin=lower;break;}
    }
    for(int i=0;i<m->size;++i) {
        last_l[i]=last_u[i]=p; lo[i]=hi[i]=m->t[i]*(p/g);
    }
    const int through=tail?tail-1:2*D5B_TAIL_M;
    for(int k=1;k<=through;++k) {
        D5BInt low=41*p,high=41*p;
        for(int i=0;i<m->size;++i) {
            low+=2*(D5BInt)m->count[i]*lo[i]; high+=2*(D5BInt)m->count[i]*hi[i];
        }
        if(high<0) { *order=k; *margin=high; return -1; }
        if(low<0 && !uncertain) uncertain=k;
        if(k==through) break;
        for(int i=0;i<m->size;++i) {
            const D5BInt t=m->t[i],a=(2*k+3)*t*lo[i],b=(2*k+3)*t*hi[i],den=(k+3)*g;
            const D5BInt l=d5b_down(d5b_min(a,b)-k*g*last_u[i],den);
            const D5BInt u=d5b_up(d5b_max(a,b)-k*g*last_l[i],den);
            last_l[i]=lo[i]; last_u[i]=hi[i];
            lo[i]=d5b_max(-p,l); hi[i]=d5b_min(p,u);
            if(t==-g) lo[i]=hi[i]=((k+1)%2)?-p:p;
        }
    }
    *order=uncertain?uncertain:(tail?tail:through+1);
    return !uncertain && tail ? 1:0;
}
/* For a pole and five deep neighbors use Q=(I+J)/2, the Gram matrix
   of five regular contact directions. All decimal endpoints use scale 10000. */
enum { D5B_FAN_BANDS=3 };
static const int d5b_fan_levels[D5B_FAN_BANDS]={7500,7740,7900};
static inline int d5b_fan_weight(int twice_t,int radius) {
    for(int i=0;i<D5B_FAN_BANDS;++i)
        if(-2*(d5b_fan_levels[i]+radius)<=twice_t && twice_t<=-2*(d5b_fan_levels[i]-radius)) return 2;
    return 2494<=twice_t && twice_t<=9998 ? (radius ? -2 : -1) : 0;
}
static inline int d5b_fan_law(int radius) {
    if(radius<0 || radius>1) return 0;
    const D5BInt scale=10000,one=scale*scale,eps=1;
    const int a=d5b_fan_levels[0]-radius,largest=d5b_fan_levels[2]+radius;
    if(2*d5b_square(a)-one<1247*scale || 2*d5b_square(a)<=one ||
       (!radius && 16*d5b_square(a)<=6*(scale+4999)*scale) || 6*a<5*largest) return 0;
    for(int i=0;i<=5;++i) for(int j=0;j<=5-i;++j) {
        const int count[3]={i,j,5-i-j};
        D5BInt sLow=0,sHigh=0,qLow=0,qHigh=0;
        for(int k=0;k<3;++k) {
            const int low=d5b_fan_levels[k]-radius,high=d5b_fan_levels[k]+radius;
            sLow+=count[k]*low; sHigh+=count[k]*high;
            qLow+=count[k]*d5b_square(low); qHigh+=count[k]*d5b_square(high);
        }
        /* 6 sum h_i^2 - (sum h_i)^2 increases in every coordinate. */
        const D5BInt low=6*qLow-sLow*sLow,high=6*qHigh-sHigh*sHigh;
        if(low<=3*(one+8*eps*scale) && high>=3*(one-8*eps*scale)) return 0;
    }
    return 1;
}
static inline int d5b_fan_counts(const D5BPairModel *m,int radius,int *deep,int *middle) {
    if(!d5b_fan_law(radius)) return 0;
    *deep=0; *middle=0;
    for(int i=0;i<m->size;++i) {
        int w=d5b_fan_weight(2*m->t[i],radius);
        if(w>0) *deep+=m->count[i]; else if(w<0) *middle+=m->count[i];
    }
    return 1;
}
/* Reducing an integral Gram matrix modulo five cannot increase rank.
   When all surviving entries are deep angles, each basis row covers
   at most five nonzero columns. */
static inline int d5b_mod5_obstruction(const D5BPairModel *m,int *edges) {
    *edges=0;
    for(int i=0;i<m->size;++i) {
        if(m->t[i]%20) return 0;
        if((m->t[i]/20)%5==0) continue;
        if(m->t[i]>=0 || 2*d5b_square(m->t[i])<=INT64_C(100000000)) return 0;
        *edges+=m->count[i];
    }
    return 2*(*edges)>5*5*5;
}
/* A basis of at most five rows covers every nonzero column over any
   prime field. A few unrestricted nonzero edges cost at most two column
   positions each. Five primary edges in a fan require an intermediate
   edge among their endpoints. Such an edge can be charged at most twice. */
typedef struct { int divisor,prime,fan,diagonal,primary,other,columns,max_twice,saturated; } D5BResidueBound;
static inline int d5b_residue_obstruction(const D5BPairModel *m,D5BResidueBound *result) {
    const int primes[]={5,2,3,7,11};
    int middle[2]={0},unused=0;
    for(int r=0;r<2;++r) if(!d5b_fan_counts(m,r,&unused,&middle[r])) return 0;
    for(int divisor=10000;divisor>=1;--divisor) {
        if(10000%divisor) continue;
        int integral=1;
        for(int i=0;i<m->size && integral;++i) integral=m->t[i]%divisor==0;
        if(!integral) continue;
        for(unsigned j=0;j<sizeof(primes)/sizeof(*primes);++j) for(int fan=-1;fan<2;++fan) {
            const int p=primes[j],diag=(10000/divisor)%p!=0;
            int edges=0,other=0;
            for(int i=0;i<m->size;++i) {
                const int t=m->t[i];
                if((t/divisor)%p==0) continue;
                const int deep=fan<0?t<0 && 2*d5b_square(t)>INT64_C(100000000):d5b_fan_weight(2*t,fan)>0;
                if(deep) edges+=m->count[i]; else other+=m->count[i];
            }
            const int base=fan<0?5:4,sat=fan<0?0:(fan+1)*middle[fan];
            const int u=(int)d5b_min(41,5*(base+diag)+d5b_min(5,sat)+2*other);
            const int twice=base*u+(int)d5b_min(u,sat);
            if((diag && u<41) || 2*edges>twice) {
                result->divisor=divisor; result->prime=p; result->fan=fan; result->diagonal=diag;
                result->primary=edges; result->other=other; result->columns=u;
                result->max_twice=twice; result->saturated=sat; return 1;
            }
        }
    }
    return 0;
}
static inline int d5b_check_pair_model(const D5BPairModel *m) {
    const int g=10000,p=g*32768;
    if(m->size<1 || m->size>D5B_MODEL_MAX) return 0;
    D5BInt moment[D5B_DEG+1]={0};
    int total=0,deep=0,caps[D5B_CAPS]={0};
    for(int i=0;i<m->size;++i) {
        const int t=m->t[i],count=m->count[i];
        if(t< -g || t>5000 || (i && t<=m->t[i-1]) || count<=0 || count>820-total) return 0;
        total+=count;
        if(t<=-5002) deep+=count;
        for(int j=0;j<D5B_CAPS;++j) if(d5b_in_cap(2*t,d5b_cap_thresholds[j])) caps[j]+=count;
        D5BZonalRow v; d5b_zonal_row(&v,5,D5B_DEG,t,g,p);
        for(int k=1;k<=D5B_DEG;++k) moment[k]+=(D5BInt)count*v.lo[k];
    }
    if(total!=820 || deep<23) return 0;
    for(int k=1;k<=D5B_DEG;++k) if(41*(D5BInt)p+2*moment[k]<0) return 0;
    for(int j=0;j<D5B_CAPS;++j) if(caps[j]>41*d5b_cap_degree(d5b_cap_thresholds[j])/2) return 0;
    return 1;
}
/* Eight or fewer projected directions can be mutually nonpositive in R^4.
   The cubic below covers the positive threshold needed by the contact chart. */
static inline int d5b_contact_cubic(void) {
    const int p0=(4800-432)/4-243, p1=3200/2+1800-648, p2=3*(4800-432)/4,p3=3200/2;
    return p0==849 && p1==2752 && p2==3276 && p3==1600 && p0+p1+p2+p3==(200-27)*49 &&
           10*p0>p0+p1+p2+p3;
}
static inline int d5b_contact_law(void) {
    const D5BPairLaw pairs={3990,5000,10,{11402,46161,87001,106660,79993,38360,0,0,0,7874,0},{0,0,0,10,0,0,0,0,0,0,0,0,0,0},0};
    int shift=0,edges=0,control=0;
    return d5b_contact_cubic() && d5b_count_pairs(&pairs,40,&shift,&control) && control<=240 &&
           d5b_count_pairs(&pairs,41,&shift,&edges) && 2*edges>9*41;
}
static inline int d5b_tube_law(const D5BTube *cert,int *shift,D5BSlab *law) {
    const int g=D5B_TGRID,p=D5B_TPREC,q=D5B_TINNER,d=cert->dimension,k=cert->degree;
    if((d!=2 && d!=3) || k<1 || k>D5B_DEG || cert->radius<0 || cert->radius>865 ||
       cert->p<1 || cert->p>10000) return 0;
    const D5BInt den=INT64_C(10000000000), r=100*cert->radius+1,r2=r*r,rem=den-r2;
    if(4*(D5BInt)cert->p*cert->p*rem<den*10000*10000) return 0;
    D5BInt diag=0,plane=0,curvature=0;
    for(int i=0;i<=k;++i) for(int j=0;i+j<=k;++j) {
        int a=cert->c[i][j];
        if(a<0 || a>1000000) return 0;
        diag+=a;
        if(j==0) plane+=a;
        curvature+=(D5BInt)a*(i*i*i*i+j*j*j*j);
    }
    if(diag>16000000 || !cert->c[0][0]) return 0;
    D5BZonalRow *first=(D5BZonalRow*)malloc((size_t)(2*g+1)*sizeof(D5BZonalRow));
    if(!first) return 0;
    for(int z=-g;z<=g;++z) d5b_zonal_row(&first[z+g],d,k,z,g,p);
    D5BInt largest=INT64_MIN;
    for(int t=-g;t<=g;++t) {
        D5BZonalRow second; d5b_zonal_row(&second,5-d,k,t,g,p);
        D5BInt l[D5B_DEG+1],u[D5B_DEG+1];
        for(int i=0;i<=k;++i) {
            D5BInt low=0,high=0;
            for(int j=0;i+j<=k;++j) {
                low+=(D5BInt)cert->c[i][j]*second.lo[j];
                high+=(D5BInt)cert->c[i][j]*second.hi[j];
            }
            l[i]=d5b_down(low,p/q); u[i]=d5b_up(high,p/q);
        }
        /* Include all four corners of each rectangle touching the sloping
           admissible boundary. The upper limit is nonincreasing in t. */
        D5BInt edge=d5b_up(den*g/2-r2*d5b_max(-g,t-1),rem);
        int end=(int)d5b_min(g,d5b_max(edge,d5b_up((D5BInt)g*cert->p,10000)));
        for(int s=-g;s<=end;++s) {
            const D5BZonalRow *v=&first[s+g];
            D5BInt sum=0;
            for(int i=0;i<=k;++i) {
                sum+=d5b_max(d5b_max(l[i]*v->lo[i],l[i]*v->hi[i]),
                             d5b_max(u[i]*v->lo[i],u[i]*v->hi[i]));
            }
            largest=d5b_max(largest,sum);
        }
    }
    free(first);
    const D5BInt delta=d5b_max(0,d5b_up(largest,(D5BInt)p*q)+d5b_up(curvature,8*(D5BInt)g*g));
    *shift=(int)delta;
    if(delta>=cert->c[0][0]) return 0;
    law->height=cert->radius; law->constant=cert->c[0][0]-delta;
    law->diagonal=plane-delta; law->signed_part=diag-plane;
    law->maximum=d5b_weighted_limit(law,0);
    return 1;
}
/* In a two-plane place the two given unit directions symmetrically around
   their bisector. At bisector cosine v the two anchor kernel values sum to
   2 sum_i c[i][0] T_i(b) T_i(v), b=cos(half their separation angle). */
static inline D5BInt d5b_four_corners(int a,int b,int c,int d) {
    return d5b_max(d5b_max((D5BInt)a*c,(D5BInt)a*d),d5b_max((D5BInt)b*c,(D5BInt)b*d));
}
static inline D5BInt d5b_allowed_arc(int b,int v,int p,int g) {
    const D5BInt h=10000, one=h*h;
    return one*((D5BInt)b*b+(D5BInt)v*v)-2*h*p*b*v+((D5BInt)p*p-one)*g*g;
}
static inline int d5b_anchor_tube(const D5BTube *c,const D5BSlab *law,int shift,
                                 int low,int high,int *maximum) {
    if(c->dimension!=2 || low< -10000 || high>5000 || low>high) return 0;
    enum { G=512, P=262144 };
    D5BZonalRow *z=(D5BZonalRow*)malloc((2*G+1)*sizeof(D5BZonalRow));
    if(!z) return 0;
    for(int j=-G;j<=G;++j) d5b_zonal_row(&z[j+G],2,c->degree,j,G,P);
    D5BInt err=0;
    for(int i=1;i<=c->degree;++i) err+=(D5BInt)c->c[i][0]*i*i*i*i;
    const D5BInt twice=(D5BInt)P*P, circleError=d5b_up(4*err,8*(D5BInt)G*G);
    const D5BInt pairError=d5b_up(16*err,8*(D5BInt)G*G);
    int basic=d5b_weighted_limit(law,2),worst=-1;
    for(int b=0;b<G;++b) {
        if(20000*(D5BInt)b*b>(10000+high)*(D5BInt)G*G ||
           20000*(D5BInt)(b+1)*(b+1)<(10000+low)*(D5BInt)G*G) continue;
        D5BInt pair=INT64_MIN,external=INT64_MIN;
        for(int x=b;x<=b+1;++x) {
            const D5BZonalRow *a=&z[x+G]; D5BInt sum=0;
            for(int i=0;i<=c->degree;++i)
                sum+=c->c[i][0]*(2*d5b_max_sq(a->lo[i],a->hi[i])-twice);
            pair=d5b_max(pair,d5b_up(sum,twice));
        }
        for(int v=-G;v<G;++v) {
            D5BInt possible=INT64_MIN;
            for(int x=b;x<=b+1;++x) for(int y=v;y<=v+1;++y)
                possible=d5b_max(possible,d5b_allowed_arc(x,y,c->p,G));
            if(possible<0) continue;
            for(int x=b;x<=b+1;++x) for(int y=v;y<=v+1;++y) {
                const D5BZonalRow *a=&z[x+G],*u=&z[y+G]; D5BInt sum=0;
                for(int i=0;i<=c->degree;++i)
                    sum+=2*(D5BInt)c->c[i][0]*d5b_four_corners(a->lo[i],a->hi[i],u->lo[i],u->hi[i]);
                external=d5b_max(external,d5b_up(sum,twice));
            }
        }
        /* Independent pairwise nonpositivity stays available for both terms. */
        const D5BInt cross=d5b_min(0,pair+pairError-shift);
        const D5BInt potential=d5b_min(0,external+circleError-2*shift);
        int bound=basic;
        for(int n=3;n<=64 && n<=bound;++n) {
            const D5BInt m=n-2,full=law->diagonal+law->signed_part;
            for(int w=1;w<=64;++w) {
                const D5BInt lhs=law->constant*d5b_square(m+2*w);
                const D5BInt rhs=m*full+2*(D5BInt)w*w*(law->diagonal+cross)+2*m*w*potential;
                if(lhs>rhs) { bound=n-1; break; }
            }
        }
        if(bound>worst) worst=bound;
    }
    free(z);
    if(worst<0) return 0;
    *maximum=worst; return 1;
}
enum { D5B_TUBES=5 };
typedef struct { int dimension; D5BSlab bound; } D5BTubeLaw;
typedef struct { D5BSlab slabs[D5B_SLABS]; D5BTubeLaw tubes[D5B_TUBES]; int pole_plane_limit, verified_height; } D5BLaws;
static inline int d5b_covering_law(void);
static inline int d5b_laws(D5BLaws *laws) {
    laws->verified_height=0;
    if(!d5b_pivot_laws() || !d5b_contact_law() || !d5b_covering_law()) return 0;
    const D5BTube tubes[D5B_TUBES]={
        {2,700,7002,8,{
            {10000,24617,21451,7288,0,0,231,47,0},
            {20255,48178,42317,14869,0,0,642,0},
            {18887,44216,38762,14349,617,111,308},
            {15462,35961,31044,11422,917,99},
            {10787,24468,20351,7141,461},
            {5967,13154,9909,2683},
            {2384,4969,2746},
            {694,841},
            {220}
        }},
        {2,690,6908,8,{
            {10000,24515,20761,6499,0,11,0,20,0},
            {20103,47844,40777,13229,0,0,187,0},
            {18629,43467,36958,12738,415,12,37},
            {15226,35001,29231,9978,540,80},
            {10520,23647,18882,5989,263},
            {5776,12572,9042,2149},
            {2353,4617,2460},
            {727,756},
            {236}
        }},
        {3,480,5700,7,{
            {10000,14639,0,0,205,0,0,10},
            {29485,38552,503,0,585,34,5},
            {43178,49040,1355,433,826,0},
            {47435,45798,1300,841,387},
            {40775,30747,591,972},
            {28532,13917,0},
            {14298,2311},
            {4533}
        }},
        {2,625,6406,10,{
            {10000,22459,12853,0,0,1336,0,0,0,0,0},
            {19892,42818,25135,0,0,2660,0,0,4,12},
            {18266,37467,21782,225,197,2230,11,3,0},
            {14601,28734,15637,299,481,1562,0,20},
            {9785,17984,8558,60,655,948,0},
            {5226,8536,2856,0,607,395},
            {2233,2541,184,44,260},
            {903,0,0,0},
            {260,0,0},
            {56,111},
            {3}
        }},
        {3,460,5632,8,{
            {10000,12574,0,0,276,1,0,8,1},
            {29587,33213,852,0,826,40,12,0},
            {43003,42727,1235,683,760,0,74},
            {45874,38715,947,1625,608,0},
            {37477,24360,0,1945,149},
            {23671,8790,0,1371},
            {10791,0,0},
            {2843,0},
            {0}
        }}
    };
    for(int j=0;j<D5B_TUBES;++j) {
        int shift=0;
        if(!d5b_tube_law(&tubes[j],&shift,&laws->tubes[j].bound)) return 0;
        laws->tubes[j].dimension=tubes[j].dimension;
        if(!j && !d5b_anchor_tube(&tubes[j],&laws->tubes[j].bound,shift,-8661,-5002,&laws->pole_plane_limit)) return 0;
    }
    const D5BPolynomial certificates[D5B_SLABS]={
        {250,5164,6001,10,{10000,18323,22370,20585,14138,6782,1784,0,0,202,128},{1864,2456,1679,559,0,0,42,5,0,0,0}},
        {275,5201,6228,10,{10000,18635,23146,21662,15189,7481,2029,0,0,241,148},{2505,3365,2343,787,0,0,51,1,0,0,0}},
        {285,5217,6327,10,{10000,18843,23498,22209,15646,7828,2106,0,0,265,163},{2832,3923,2753,1032,0,0,0,0,0,0,0}},
        {299,5240,6473,10,{10000,19075,23850,23051,16266,8309,2275,0,0,269,268},{3432,4816,3279,1468,0,0,0,0,0,0,99}},
        {308,5256,6573,10,{10000,19067,24065,23315,16677,8558,2417,0,0,271,263},{3939,5575,4239,2076,380,0,0,0,15,0,64}},
        {310,5260,6595,10,{10000,19093,24167,23435,16805,8633,2444,0,0,279,262},{4046,5724,4395,2152,419,0,0,0,13,0,56}}
    };
    for(int j=0;j<D5B_SLABS;++j) {
        const D5BPolynomial *p=&certificates[j];
        const int tick=(p->radius*D5B_SCALE+999)/1000;
        if((D5BInt)tick*100000>(100*(D5BInt)p->radius+1)*D5B_SCALE) return 0;
        int shift=0;
        if(d5b_polynomial_limit(p,&shift)<0) return 0;
        laws->slabs[j]=d5b_slab_data(p,shift);
    }
    return 1;
}

static inline int d5b_reserve(D5BState *s,uint32_t required) {
    if(required<=s->capacity) return 1;
    uint32_t cap=s->capacity?s->capacity:64u;
    while(cap<required) { if(cap>UINT32_MAX/2u) { cap=required; break; } cap*=2u; }
    if((uint64_t)cap*sizeof(D5BNode)>SIZE_MAX) return 0;
    void *p=realloc(s->nodes,(size_t)cap*sizeof(D5BNode));
    if(!p) return 0;
    s->nodes=(D5BNode*)p; s->capacity=cap; return 1;
}
/* For a fixed external direction p, use harmonic positivity simultaneously
   on N points and on the feature vector at p. */
typedef struct {
    int degree,low;
    int a[D5B_DEG+1],v[D5B_DEG+1],z[D5B_DEG+1];
} D5PCap;
/* For a wedge-width certificate, g=t-(5s^2-1)/4 is in [0,width/10000].
   The 0.10 band guarantees two-step multiplicity at most two. */
static inline int d5p_two_step_endpoint(int s,int width,int upper) {
    const D5BInt g=10000,num=5*d5b_square(s)-g*g;
    return upper?(int)d5b_up(num,4*g)+width:
           (int)d5b_max(d5b_down(2*d5b_square(s),g)-g,d5b_down(num,4*g)-9*width);
}
static inline int d5b_wedge_min_order(int s_lo,int s_hi,int t_hi,int *codegree);
static inline int d5p_wedge_near_pairs(int low,int peak,int width) {
    int common=0;
    const int order=d5b_wedge_min_order(low,peak,d5p_two_step_endpoint(peak,width,1),&common);
    return order>=18 && common<=2?5*(int)d5b_min(order,40):0;
}
static inline int d5p_counted_energy(const D5PCap *c,int n,int peak,int width,D5BInt *bound) {
    const int g=10000;
    const int wedge=width>=0;
    if(width< -1 || (wedge && (!peak || c->low<4711 || width>375))) return 0;
    if(n<1 || n>41 || (peak && (n!=41 || c->low<4700 || peak<c->low || peak>5000))) return 0;
    if(c->degree<1 || c->degree>D5B_DEG || c->low< -5000 || c->low>5000) return 0;
    D5BInt diag=0,maxf=INT64_MIN,maxv=INT64_MIN,ef=INT64_MIN,ev=INT64_MIN,errf=0,errv=0;
    for(int k=1;k<=c->degree;++k) {
        const D5BInt a=c->a[k],v=c->v[k],z=c->z[k],k4=k*k*k*k;
        if(a<0 || a>1000000 || v< -40000000 || v>40000000 || z<0 || z>1600000000 || a*z<v*v) return 0;
        diag+=n*a+z+(peak?2*v:0);
        errf+=a*k4; errv+=(v<0?-v:v)*k4;
    }
    const int middle_lo=wedge?d5p_two_step_endpoint(c->low,width,0):0;
    const int middle_hi=wedge?d5p_two_step_endpoint(peak,width,1):0;
    D5BInt mf=INT64_MIN,mv=INT64_MIN;
    for(int t=-g;t<=g;++t) {
        D5BZonalRow row; d5b_zonal_row(&row,5,c->degree,t,g,g*32768);
        D5BInt f=0,v=0;
        for(int k=1;k<=c->degree;++k) {
            f+=(D5BInt)c->a[k]*row.hi[k];
            v+=(D5BInt)c->v[k]*(c->v[k]<0?row.lo[k]:row.hi[k]);
        }
        const D5BInt F=d5b_up(f,g*32768),V=d5b_up(v,g*32768);
        if(t<=(peak?peak:g/2)) maxf=d5b_max(maxf,F);
        if(peak ? t<=peak : t>=c->low) maxv=d5b_max(maxv,V);
        if(peak && t>=c->low && t<=peak) { ef=d5b_max(ef,F); ev=d5b_max(ev,V); }
        if(wedge && t>=middle_lo && t<=middle_hi) { mf=d5b_max(mf,F); mv=d5b_max(mv,V); }
    }
    maxf+=d5b_up(errf,8*d5b_square(g)); maxv+=d5b_up(errv,8*d5b_square(g));
    if(peak) {
        ef+=d5b_up(errf,8*d5b_square(g)); ev+=d5b_up(errv,8*d5b_square(g));
        const int near=wedge?d5p_wedge_near_pairs(c->low,peak,width):56;
        if(!near) return 0;
        *bound=diag+(n*(n-1)-near)*maxf+near*ef+2*(n-6)*maxv+10*ev;
        if(wedge) {
            if(mf==INT64_MIN || mv==INT64_MIN) return 0;
            mf+=d5b_up(errf,8*d5b_square(g)); mv+=d5b_up(errv,8*d5b_square(g));
            *bound+=2*near*(mf-maxf)+20*(mv-maxv);
        }
    } else *bound=diag+n*(n-1)*maxf+2*n*maxv;
    return 1;
}
static inline int d5p_energy_bound(const D5PCap *c,int n,int peak,D5BInt *bound) {
    return d5p_counted_energy(c,n,peak,-1,bound);
}
static inline int d5p_cap_bound(const D5PCap *c,int n,D5BInt *bound) { return d5p_energy_bound(c,n,0,bound); }

/* A lexicographic minimum of the sorted list of pair cosines has a
   positive-spanning contact component at its largest cosine. */
static inline int d5b_covering_law(void) {
    const D5PCap cover={12,-1524,{0,100725,210782,291273,237495,128982,0,0,0,30742,0,0,0},{0,-512037,666277,-366509,-157266,205177,0,0,0,24017,0,0,0},{0,2602948,2106087,461179,104140,326384,0,0,0,18764,0,0,0}};
    D5BInt energy;
    return d5p_cap_bound(&cover,40,&energy) && energy<0;
}
static inline int d5b_closest_law(void) {
    const D5PCap peak={12,4700,{0,109167,220391,291745,231867,118718,0,0,0,28112,0,0,0},{0,3411,6886,9116,7245,3709,0,0,0,878,0,0,0},{0,107,216,285,227,116,0,0,0,28,0,0,0}};
    D5BInt peak_energy;
    const D5BPairLaw f={4700,5000,10,{27142,118259,238562,315219,250343,127936,0,0,0,30148,0},{0,0,0,73,0,0,0,0,0,0,0,0,0,0},0,0};
    int shift,minimum;
    /* For g(t)=125t^3-240t, g(-4/5)=128, g(1)=-115 and
       g(47/100)<-99. Therefore six high eigenvalues force order >=11. */
    return d5b_count_pairs(&f,41,&shift,&minimum) && minimum>=1 &&
           125*INT64_C(47)*47*47-240*INT64_C(47)*10000 < -99*INT64_C(1000000) &&
           -115-5*99+4*128<0 && d5p_energy_bound(&peak,41,4711,&peak_energy) && peak_energy<0;
}
enum { D5B_NEGATIVE_CHART=0, D5B_NEAR_CHART=1, D5B_CLOSEST_CHART=2, D5B_WEDGE_CHART=3 };
static inline int d5b_first_greedy(int chart) { return chart>=D5B_CLOSEST_CHART?5:2+chart; }
static inline int d5b_wedge_law(void);
static inline int d5b_init_chart(D5BState *s,unsigned points,int contact) {
    if((points!=40 && points!=41) || (contact && points!=41) || contact<0 || contact>D5B_WEDGE_CHART) return 0;
    memset(s,0,sizeof(*s));
    s->points=points; s->root.contact=contact;
    const int u=D5B_SCALE;
    for(unsigned i=0;i<points;++i) for(int j=0;j<5;++j) {
        const int v=(int)i*5+j;
        s->root.lo[v]=-u; s->root.hi[v]=j==0?u/2:u;
        if(i<5 && (unsigned)j>i) s->root.lo[v]=s->root.hi[v]=0;
        if(i<5 && (unsigned)j==i) s->root.lo[v]=0;
    }
    s->root.lo[0]=s->root.hi[0]=u;
    if(contact>=D5B_CLOSEST_CHART) {
        /* Four independent neighbors with common maximal cosine, plus one
           other in the sorted tail. Among four alternatives to the first
           tangent neighbor one has absolute cosine at most 1/sqrt(2). */
        if(!d5b_closest_law() || (contact==D5B_WEDGE_CHART && !d5b_wedge_law())) return 0;
        const int low=(int)((D5BInt)47*u/100);
        for(unsigned j=1;j<5;++j) s->root.lo[5*j]=low;
        s->root.lo[5*(points-1)]=low;
        s->root.lo[6]=(int)((D5BInt)866*u/1000);
        s->root.lo[12]=(int)((D5BInt)612*u/1000);
    } else if(contact==D5B_NEAR_CHART) {
        const int near=(399*(D5BInt)u)/1000;
        s->root.lo[5]=s->root.lo[10]=near;
        s->root.lo[6]=s->root.lo[12]=3*u/4;
        s->root.lo[11]=0;
        s->root.lo[18]=(int)((D5BInt)D5B_SPHERE_RADIUS*u/D5B_PIVOT_DEN);
        s->root.lo[24]=u/4;
        for(unsigned i=points-6;i<points;++i) s->root.lo[5*i]=near;
    } else if(points==41) {
        s->root.hi[5]=-2049*(u/4096); s->root.lo[6]=u/2;
        s->root.lo[12]=(int)((D5BInt)D5B_CIRCLE_RADIUS*u/D5B_PIVOT_DEN);
        s->root.lo[18]=(int)((D5BInt)D5B_SPHERE_RADIUS*u/D5B_PIVOT_DEN);
        s->root.lo[24]=u/4;
    }
    if(!d5b_reserve(s,1)) return 0;
    s->nodes[0].parent=0; s->tail=1; return 1;
}
static inline int d5b_init(D5BState *s,unsigned n) { return d5b_init_chart(s,n,0); }
static inline void d5b_node_clip(D5BBox *box,const D5BNode *n) {
    if(n->right) { if(n->cut>box->lo[n->axis]) box->lo[n->axis]=n->cut; }
    else if(n->cut<box->hi[n->axis]) box->hi[n->axis]=n->cut;
}
static inline int d5b_sqrt_floor(D5BInt a) {
    int lo=0,hi=D5B_SCALE+1;
    while(hi-lo>1) {
        int m=lo+(hi-lo)/2;
        if(d5b_square(m)<=a) lo=m; else hi=m;
    }
    return lo;
}
/* Replacement of an incident center gives a height-s covering by the other
   forty centers. Rows 5 through 40 are in increasing pole height. */
static inline int d5b_ceil_root(D5BInt n) {
    const int k=d5b_sqrt_floor(n);
    return k+(d5b_square(k)<n);
}
static inline void d5b_replacement_bounds(D5BBox *b) {
    const int u=D5B_SCALE;
    int s=b->lo[200];
    for(int i=1;i<=4;++i) s=(int)d5b_max(s,b->lo[5*i]);
    b->hi[25]=(int)d5b_min(b->hi[25],-s);
    const int a=-b->lo[25];
    if(a<s || s<=0) return;
    const D5BInt unit=d5b_square(u),ss=d5b_square(s);
    const int r=d5b_sqrt_floor(unit-ss);
    /* Tilting away from the single deepest point. The second-deepest
       antipodal projection is at least cos(2 acos(s)-acos(a)). */
    const D5BInt second=d5b_down((2*ss-unit)*a+2*(D5BInt)s*r*d5b_sqrt_floor(unit-d5b_square(a)),unit);
    /* In the 4D tangent space an azimuth has nonpositive dot with any
       four given projections. Tilt to cos(theta)=s/a from below. */
    const D5BInt fifth=d5b_down(ss-(D5BInt)d5b_ceil_root(unit-ss)*d5b_ceil_root(d5b_square(a)-ss),a);
    for(int i=6;i<=9;++i) b->hi[5*i]=(int)d5b_min(b->hi[5*i],-fifth);
    b->hi[30]=(int)d5b_min(b->hi[30],-second);
    if(b->contact==D5B_WEDGE_CHART) for(int axis=3;axis<=4;++axis) {
        /* In the last k=5-axis coordinates all closest neighbors have
           residual <= d. Probe every azimuth at theta just beyond
           2 atan(d/s). The nonclosest projections covering this sphere
           positively span R^k, requiring at least k+1 distinct centers. */
        const int d=b->hi[6*axis];
        if(d<0 || d>=s) continue;
        const D5BInt dd=d5b_square(d),rad=d5b_ceil_root(unit-ss);
        const int height=(int)d5b_down((D5BInt)s*(ss-dd)-2*(D5BInt)s*d*rad,ss+dd);
        for(int i=34+axis;i<41;++i) b->lo[5*i]=(int)d5b_max(b->lo[5*i],height);
    }
}
/* Rows are sqrt(2) times the 16 unit roots. Bit zero changes the
   sign on the smaller coordinate and bit one on the larger. */
static inline void d5b_core_roots(int root[16][5]) {
    int n=0;
    memset(root,0,16*5*sizeof(int));
    for(int i=1;i<5;++i) for(int j=0;j<i;++j) if((i<3)==(j<3)) {
        for(int signs=0;signs<4;++signs) {
            root[n][j]=(signs&1)?-1:1; root[n][i]=(signs&2)?-1:1; ++n;
        }
    }
}
/* A 1/30 perturbation of the 16 roots within a 3+2 orthogonal split
   permits at most 24 further centers, one near each cross-block root.
   See D5RootCore.md. Verify the convex quadratic endpoint evaluations
   on the common grid 1/6; its maximum on an interval is at an endpoint. */
static inline int d5b_root_core(void) {
    int anchors=0,other_sites=0;
    for(int i=0;i<5;++i) for(int j=0;j<i;++j) {
        if((i<3)==(j<3)) anchors+=4; else other_sites+=4;
    }
    for(int k=2;k<=3;++k) {
        if(9*k>27) return 0; /* M <= 1/2 */
        for(int j=0;j<3;++j) {
            const int m=j==0?3:(j==1?5:6);
            const int ss=m*m+(k-1)*(6-m)*(6-m);
            if(ss>(m==6?36:27)) return 0;
        }
    }
    int roots[16][5]; d5b_core_roots(roots);
    for(int i=0;i<5;++i) for(int j=0;j<5;++j) {
        int sum=0;
        for(int r=0;r<16;++r) sum+=roots[r][i]*roots[r][j];
        if(sum!=(i==j?(i<3?8:4):0)) return 0;
    }
    /* Gram entry error e<=1/200, frame eigenvalues 2 and 4. Polar
       alignment moves each root by <= (50/13+11/4)e < 1/30. */
    if(400-15<=19*19 || 15*16>=2*11*11 || 343*30>=52*200) return 0;
    /* L=1+2/30=16/15. Each block has squared scaled norm at least
       2/L^2-1>3/4. Dominant signed coordinates therefore select a
       cross site of dot > L*(5/6)=8/9. Same-site dots exceed 47/81. */
    return anchors==16 && other_sites==24 && anchors+other_sites==40 &&
           16*30==15*(30+2) && 4*(2*15*15-16*16)>3*16*16 &&
           9*16*5==8*15*6 && 2*8*8-9*9==47 && 2*47>9*9;
}
/* The k-th largest height in a cap is bounded by the centroid, the
   strictly obtuse limit in four dimensions, and a projected zonal LP.
   Its nonnegative U_0..U_4 coefficients give m(1+5h^2) <= 36 at s<=1/2.
   For monotone projection it suffices that h >= half the largest height.
   Dropping r deepest points lowers that largest height to bound[r+1]. */
static inline int d5b_cap_root(D5BInt numerator,int denominator) {
    if(numerator<=0) return 0;
    const int x=d5b_sqrt_floor(numerator/denominator);
    return x+(denominator*d5b_square(x)<numerator);
}
static inline void d5b_order_table(D5BState *s) {
    const int u=D5B_SCALE;
    const D5BInt sq=d5b_square(u);
    int anti[37]={0};
    for(int m=1;m<=36;++m) {
        anti[m]=d5b_cap_root((m+1)*sq,2*m);
        if(m>=6) anti[m]=(int)d5b_min(anti[m],d5b_cap_root(sq,2));
        for(int r=0;r<=4 && m-r>=6;++r) {
            const int top=r?anti[r+1]:u,count=m-r;
            const int lp=d5b_cap_root((36-count)*sq,5*count);
            anti[m]=(int)d5b_min(anti[m],d5b_max((top+1)/2,lp));
        }
        s->order_lo[m-1]=-anti[m];
        const int positive=41-m;
        const int lp=d5b_cap_root((36-positive)*sq,5*positive);
        s->order_hi[m-1]=(int)d5b_min(u/2,d5b_max(u/4,lp));
    }
}
static inline void d5b_box_path(const D5BState *s,uint32_t pos,D5BBox *box) {
    *box=s->root;
    while(pos) {
        const D5BNode *n=&s->nodes[pos];
        d5b_node_clip(box,n);
        pos=n->parent;
    }
}
static inline int d5b_coupled_bounds(D5BBox *b);
static inline int d5b_panel_bounds(D5BBox *b);
static inline void d5b_box_stage_at(const D5BState *s,D5BBox *box,int height_floor,int replacement,int cap_orders,int coupled,int panels) {
    if(height_floor) {
        const unsigned anchors[5]={1,2,3,4,s->points-1};
        for(unsigned j=0;j<5;++j) {
            const unsigned k=5*anchors[j];
            if(box->lo[k]<height_floor) box->lo[k]=height_floor;
        }
    }
    if(replacement) d5b_replacement_bounds(box);
    if(cap_orders) for(int j=0;j<36;++j) {
        const int k=5*(j+5);
        box->lo[k]=(int)d5b_max(box->lo[k],s->order_lo[j]);
        box->hi[k]=(int)d5b_min(box->hi[k],s->order_hi[j]);
    }
    if((coupled && !d5b_coupled_bounds(box)) || (panels && !d5b_panel_bounds(box)))
        box->lo[200]=box->hi[200]+1;
}
static inline void d5b_box_stage(const D5BState *s,D5BBox *box,int height_floor,int replacement,int cap_orders) {
    d5b_box_stage_at(s,box,height_floor,replacement,cap_orders,s->coupled,s->panels);
}
static inline void d5b_box(const D5BState *s,uint32_t pos,D5BBox *box) {
    d5b_box_path(s,pos,box);
    d5b_box_stage(s,box,s->height_floor,s->replacement,s->cap_orders);
}
/* Each intersection is a necessary consequence of ordering, the greedy
   residual bound, or the unit norm. A fixed number of passes is sufficient
   for soundness; an incomplete contraction just retains extra possibilities. */
static inline int d5b_contract(D5BBox *b,unsigned n) {
    const D5BInt unit=d5b_square(D5B_SCALE);
    for(int pass=0;pass<3;++pass) {
        int changed=0;
        if(b->contact>=D5B_CLOSEST_CHART) {
            const unsigned anchors[5]={1,2,3,4,n-1};
            int lo=b->lo[5],hi=b->hi[5];
            for(int j=0;j<5;++j) {
                const unsigned v=5*anchors[j];
                lo=(int)d5b_max(lo,b->lo[v]); hi=(int)d5b_min(hi,b->hi[v]);
            }
            if(lo>hi) return D5B_ORDER;
            for(int j=0;j<5;++j) {
                const unsigned v=5*anchors[j];
                if(b->lo[v]!=lo || b->hi[v]!=hi) changed=1;
                b->lo[v]=lo; b->hi[v]=hi;
            }
            for(unsigned i=1;i<n;++i) if(b->hi[5*i]>hi) { b->hi[5*i]=hi; changed=1; }
        }
        if(n==41) {
            int deep=0;
            const int cut=-2049*(D5B_SCALE/4096);
            for(unsigned i=1;i<5;++i) if(b->hi[5*i]<cut) ++deep;
            /* Residuals are sorted. At most 15 minus these definite anchor
               neighbors can be strictly below the pole threshold. */
            unsigned first=5u+(unsigned)(15-deep);
            if(b->lo[5*first]<cut) { b->lo[5*first]=cut; changed=1; }
        }
        for(unsigned i=6;i<n;++i) if(b->lo[5*i]<b->lo[5*(i-1)]) {
            b->lo[5*i]=b->lo[5*(i-1)]; changed=1;
        }
        for(unsigned i=n-1;i>5;--i) if(b->hi[5*(i-1)]>b->hi[5*i]) {
            b->hi[5*(i-1)]=b->hi[5*i]; changed=1;
        }
        for(unsigned i=1;i<n;++i) {
            D5BInt mn[5],mx[5],least=0,most=0;
            int cap=D5B_SCALE;
            for(int j=0;j<5;++j) {
                unsigned v=5*i+(unsigned)j;
                if(j>=d5b_first_greedy(b->contact) && i>(unsigned)j && b->hi[6*j]<cap) cap=b->hi[6*j];
                if(b->lo[v]<-cap) { b->lo[v]=-cap; changed=1; }
                if(b->hi[v]>cap) { b->hi[v]=cap; changed=1; }
                if(b->lo[v]>b->hi[v]) return j==0?D5B_ORDER:D5B_GREEDY;
                mn[j]=d5b_min_sq(b->lo[v],b->hi[v]); mx[j]=d5b_max_sq(b->lo[v],b->hi[v]);
                least+=mn[j]; most+=mx[j];
            }
            if(least>unit || most<unit) return D5B_NORM;
            for(unsigned j=0;j<5;++j) {
                unsigned v=5*i+j; int l=b->lo[v],h=b->hi[v];
                D5BInt top=unit-(least-mn[j]),bottom=unit-(most-mx[j]);
                if(mx[j]>top) {
                    int k=d5b_sqrt_floor(top);
                    if(d5b_square(k)<top) ++k;
                    if(l< -k) l=-k;
                    if(h>k) h=k;
                }
                if(bottom>mn[j]) {
                    int k=d5b_sqrt_floor(bottom);
                    if(l> -k && l<k) l=k;
                    if(h<k && h> -k) h=-k;
                }
                if(l>h) return D5B_NORM;
                if(l!=b->lo[v] || h!=b->hi[v]) {
                    b->lo[v]=l; b->hi[v]=h; changed=1;
                }
            }
        }
        if(!changed) break;
    }
    return D5B_OPEN;
}

/* Greedy anchors maximize the remaining perpendicular length. Thus for the
   last coordinate a greedy pivot cap bounds every center in that slab. */
/* At a lexicographic minimum every row has at least five equal nearest
   neighbors whose projections positively span the four-dimensional tangent
   space. The cap certificate gives a positive row maximum even after one
   center is removed. */
static inline int d5b_nearest_row(const D5BBox *b,unsigned n,unsigned i,const int *upper,int low,int high) {
    uint64_t nearest=0; unsigned count=0;
    for(unsigned j=0;j<n;++j) if(j!=i && upper[j]>=low) { nearest|=UINT64_C(1)<<j; ++count; }
    if(count<5) return 0;
    for(unsigned k=0;k<5;++k) {
        const int a=b->lo[5*i+k],z=b->hi[5*i+k];
        if(a<=-D5B_SCALE || z>=D5B_SCALE) continue;
        const D5BInt lo=(D5BInt)a*(a<0?high:low),hi=(D5BInt)z*(z<0?low:high);
        int positive=0,negative=0;
        for(unsigned j=0;j<n && !(positive && negative);++j) if(nearest&(UINT64_C(1)<<j)) {
            positive|=(D5BInt)D5B_SCALE*b->hi[5*j+k]>lo;
            negative|=(D5BInt)D5B_SCALE*b->lo[5*j+k]<hi;
        }
        if(!positive || !negative) return 0;
    }
    return 1;
}
/* In a triangle-free five-regular component each pole has twenty
   non-backtracking walks of length two. The k-shell consists of the
   nonneighbors which occur exactly k times among these endpoints. */
typedef struct {
    int limit,lower[6],count[6],max_cosine,pole_base,possible;
} D5BWedgeOrder;
static inline int d5b_wedge_row_possible(const D5BWedgeOrder *w) {
    const int grid=10000;
    D5BInt best[7]={0};
    for(int last=0;last<=w->limit;++last) {
        D5BInt individuals=0;
        int size=0;
        best[last+1]=INT64_MIN;
        for(int first=last;first>=0;--first) {
            size+=w->count[first];
            individuals+=(D5BInt)w->count[first]*w->lower[first];
            const D5BInt norm=(D5BInt)size*grid*(grid+(size-1)*w->max_cosine);
            int root=d5b_sqrt_floor(norm);
            root+=d5b_square(root)<norm;
            D5BInt group=d5b_max(individuals,-root);
            best[last+1]=d5b_max(best[last+1],best[first]+group);
        }
    }
    return best[w->limit+1]+w->pole_base<=0;
}
static inline void d5b_wedge_shells(D5BWedgeOrder *w,int k,int vertices,int walks) {
    if(w->possible || walks>k*vertices || walks<0) return;
    if(k==0) {
        w->count[0]=vertices;
        w->possible=d5b_wedge_row_possible(w);
        return;
    }
    for(int n=0;n<=vertices && n*k<=walks && !w->possible;++n) {
        w->count[k]=n;
        d5b_wedge_shells(w,k-1,vertices-n,walks-k*n);
    }
}
/* Inputs s_lo, s_hi, t_hi are outward bounds in units of 1/10000.
   Order 42 means every even order through 40 is excluded. */
static inline int d5b_wedge_min_order(int s_lo,int s_hi,int t_hi,int *codegree) {
    const int g=10000;
    if(s_lo<4700 || s_hi<s_lo || s_hi>5000 || t_hi<0 ||
       (D5BInt)t_hi*g>=d5b_square(s_lo)) return 0;
    D5BWedgeOrder w={0};
    w.max_cosine=s_hi; w.pole_base=g+5*s_lo; w.lower[0]=-g;
    for(int k=1;k<=5;++k) {
        const D5BInt den=g+(k-1)*t_hi, num=2*k*d5b_square(s_lo);
        if(num>(g+t_hi)*den) break;
        w.limit=k;
        w.lower[k]=(int)d5b_max(d5b_down(num,den)-g,
                                d5b_down(25*d5b_square(s_lo)-5*d5b_square(g),2*g)-9*t_hi);
    }
    if(codegree) *codegree=w.limit;
    for(int m=12;m<=40;m+=2) {
        d5b_wedge_shells(&w,w.limit,m-6,20);
        if(w.possible) return m;
    }
    return 42;
}

/* A shortest odd cycle in a triangle-free graph of order 13 and minimum
   degree five must be a pentagon. Each of the eight other vertices has
   at most two cycle neighbors and in total they miss at most one of
   these sixteen incidences. Enumerate multisets of nonconsecutive masks. */
typedef struct { uint16_t need[13],may[13]; } D5BGraph13;
static inline unsigned d5b_small_degree(uint16_t set) {
    unsigned n=0;
    while(set) { set=(uint16_t)(set&(set-1)); ++n; }
    return n;
}
static inline int d5b_graph13_complete(D5BGraph13 g) {
    for(;;) {
        int changed=0;
        for(unsigned i=0;i<13;++i) {
            const unsigned k=d5b_small_degree(g.may[i]);
            if(k<5) return 0;
            if(k==5 && g.need[i]!=g.may[i]) {
                for(unsigned j=0;j<13;++j) if(g.may[i]&(1u<<j)) g.need[j]|=(uint16_t)(1u<<i);
                g.need[i]=g.may[i]; changed=1;
            }
        }
        for(unsigned i=0;i<13;++i) for(unsigned j=0;j<i;++j) {
            if(!(g.may[i]&(1u<<j)) || !(g.need[i]&g.need[j])) continue;
            if(g.need[i]&(1u<<j)) return 0;
            g.may[i]&=(uint16_t)~(1u<<j); g.may[j]&=(uint16_t)~(1u<<i); changed=1;
        }
        for(unsigned i=0;i<13;++i) for(unsigned j=0;j<13;++j)
            if(i!=j && !(g.may[i]&~g.need[j])) return 0;
        if(!changed) break;
    }
    for(unsigned i=5;i<13;++i) for(unsigned j=5;j<i;++j) {
        if(!((g.may[i]&~g.need[i])&(1u<<j))) continue;
        D5BGraph13 other=g;
        other.may[i]&=(uint16_t)~(1u<<j); other.may[j]&=(uint16_t)~(1u<<i);
        if(d5b_graph13_complete(other)) return 1;
        g.need[i]|=(uint16_t)(1u<<j); g.need[j]|=(uint16_t)(1u<<i);
        return d5b_graph13_complete(g);
    }
    return 1;
}
static inline void d5b_graph13_masks(uint16_t masks[8],int filled,int start,int slack,int *tested,int *survive) {
    static const uint16_t types[10]={1,2,4,8,16,5,10,20,9,18};
    if(filled<8) {
        for(int j=start;j<10;++j) if(j>=5 || slack) {
            masks[filled]=types[j];
            d5b_graph13_masks(masks,filled+1,j,slack-(j<5),tested,survive);
        }
        return;
    }
    ++*tested;
    D5BGraph13 g={{0},{0}};
    for(unsigned i=0;i<5;++i) g.need[i]=(uint16_t)((1u<<((i+1)%5))|(1u<<((i+4)%5)));
    for(unsigned i=5;i<13;++i) {
        g.need[i]=masks[i-5];
        for(unsigned j=0;j<5;++j) if(g.need[i]&(1u<<j)) g.need[j]|=(uint16_t)(1u<<i);
    }
    memcpy(g.may,g.need,sizeof(g.may));
    for(unsigned i=5;i<13;++i) for(unsigned j=5;j<i;++j) if(!(masks[i-5]&masks[j-5])) {
        g.may[i]|=(uint16_t)(1u<<j); g.may[j]|=(uint16_t)(1u<<i);
    }
    *survive+=d5b_graph13_complete(g);
}
static inline int d5b_graph13_check(int *patterns) {
    uint16_t masks[8]; int tested=0,survive=0;
    d5b_graph13_masks(masks,0,0,1,&tested,&survive);
    if(patterns) *patterns=tested;
    return tested==2145 && survive==0;
}
/* At equality in the five-neighbor centroid bound the adjacency matrix
   has eigenvalues L=5s and M=(L^2-5)/4, each of multiplicity at least
   five. The proof in D5MaximumWedge.md reduces the algebraic-integer
   cases to these finite coefficient checks. */
static inline int d5b_regular_wedge_excluded(void) {
    const int budget=(5*40-25)/5;
    if(8*(25*47*47-5*10000)<=4*10000 || budget!=35) return 0;
    for(int e=1;e<=7;++e) for(int d=e;d<=2*e;d+=e) {
        if(5*(e+d)+1<=40 && (e>3 || (e==3 && d!=3))) return 0;
    }
    /* Quadratic M has positive conjugate 1/M and integral trace a. */
    for(int a=4;a<=5;++a) if(10+4*a+a*a-2<=budget) return 0;
    /* The near-eigenvalue argument gives 1/8 < M < 8/25. If both
       other conjugates are positive, a>=4 and 2yz>25/4. */
    if(4*(15+4*4)+25<=4*budget) return 0;
    /* Mixed signs give norm -1, 2<=a<=4, -7<=b<-25/8+8a/25.
       The norm of L^2 must be an integer square in this cubic field. */
    for(int a=2;a<=4;++a) for(int b=-7;200*b<-625+64*a;++b) {
        const int norm=61+100*a+80*b;
        if(norm<=0) continue;
        const int root=d5b_sqrt_floor(norm);
        if(root*root==norm && 2-a+b!=0 && -a-b!=0) return 0;
    }
    /* Verify the exponents of the discriminant and norm estimates
       using integers. The positive strip width is represented symbolically. */
    D5BInt power=1;
    for(int i=0;i<10;++i) power*=11;
    const int degree=40,others=degree*(degree-1)/2-1;
    const int gap_exponent=429,strip_exponent=880;
    if(8000>=11*others || power>=INT64_C(100000000000) ||
       11*((others+9)/10)>2*gap_exponent || strip_exponent/2-5<=gap_exponent ||
       strip_exponent/2-6<=2*(7*7-1)) return 0;
    return 1;
}
typedef struct { int s_lo,s_hi,t_hi,order,codegree; } D5BWedgeBand;
static const D5BWedgeBand d5b_wedge_bands[]={
    {4711,5000,1000,18,2},{4711,5000,1600,18,3},{4711,5000,2100,16,5},
    {4900,5000,1000,20,2}
};
enum { D5B_WEDGE_FLOOR=317 };
typedef struct { int high,width; D5PCap energy; } D5BWedgeSlice;
static const D5BWedgeSlice d5b_wedge_slices[]={
    {4725,43,{12,4711,
        {0,109507,223499,295417,232533,116300,0,0,0,22744,0,0,0},
        {0,3136,7016,8707,6046,1963,0,0,0,-136,0,0,0},
        {0,90,221,257,158,34,0,0,0,1,0,0,0}}},
    {4732,27,{12,4725,
        {0,109543,224402,296513,232656,115550,0,0,0,21336,0,0,0},
        {0,3178,7139,8855,6107,1969,0,0,0,-147,0,0,0},
        {0,93,228,265,161,34,0,0,0,2,0,0,0}}},
    {4737,19,{12,4732,
        {0,109453,224502,296715,232778,115393,0,0,0,21158,0,0,0},
        {0,9363,21056,26145,18016,5817,0,0,0,-464,0,0,0},
        {0,801,1975,2304,1395,294,0,0,0,11,0,0,0}}},
    {4740,13,{12,4737,
        {0,109392,224529,296810,232849,115337,0,0,0,21082,0,0,0},
        {0,9347,21057,26138,17958,5776,0,0,0,-468,0,0,0},
        {0,799,1975,2302,1385,290,0,0,0,11,0,0,0}}},
    {4742,9,{12,4740,
        {0,109373,224649,296955,232899,115184,0,0,0,20940,0,0,0},
        {0,9349,21069,26167,17965,5783,0,0,0,-488,0,0,0},
        {0,800,1976,2306,1386,291,0,0,0,12,0,0,0}}},
    {4743,7,{12,4742,
        {0,109346,224624,296959,232922,115204,0,0,0,20945,0,0,0},
        {0,9348,21071,26180,17958,5784,0,0,0,-509,0,0,0},
        {0,800,1977,2309,1385,291,0,0,0,13,0,0,0}}},
    {4744,5,{12,4743,
        {0,113501,243283,311779,235887,94566,0,0,0,984,0,0,0},
        {0,10060,22768,28128,19268,6056,0,0,0,-310,0,0,0},
        {0,892,2131,2538,1574,388,0,0,0,98,0,0,0}}},
    {4745,4,{12,4744,
        {0,113584,243770,312193,235995,94019,0,0,0,438,0,0,0},
        {0,10087,22850,28199,19296,6018,0,0,0,-260,0,0,0},
        {0,896,2142,2548,1578,386,0,0,0,155,0,0,0}}},
    {4746,3,{12,4745,
        {0,113578,243858,312291,236040,93913,0,0,0,320,0,0,0},
        {0,10083,22862,28189,19254,5964,0,0,0,-230,0,0,0},
        {0,896,2144,2545,1571,379,0,0,0,166,0,0,0}}},
    {4747,2,{12,4746,
        {0,113561,243894,312348,236077,93865,0,0,0,257,0,0,0},
        {0,10084,22865,28197,19268,5958,0,0,0,-217,0,0,0},
        {0,896,2144,2546,1573,379,0,0,0,184,0,0,0}}},
    {4748,1,{12,4747,
        {0,113536,243898,312379,236109,93851,0,0,0,227,0,0,0},
        {0,10092,22866,28221,19325,5986,0,0,0,-213,0,0,0},
        {0,898,2144,2550,1582,382,0,0,0,200,0,0,0}}}
};
static inline int d5b_wedge_floor(int verbose) {
    const int g=10000;
    int next=4711;
    for(size_t i=0;i<sizeof(d5b_wedge_slices)/sizeof(d5b_wedge_slices[0]);++i) {
        const D5BWedgeSlice *s=&d5b_wedge_slices[i];
        const int lo=s->energy.low;
        D5BInt bound=0;
        if(lo!=next || s->high<=lo || 4*(D5BInt)g*D5B_WEDGE_FLOOR>
           5*d5b_square(lo)-d5b_square(g)+4*(D5BInt)g*s->width ||
           !d5p_counted_energy(&s->energy,41,s->high,s->width,&bound) || bound>=0) return 0;
        if(verbose) printf("  s in [%d,%d]/10000, width %d/10000, energy upper %lld.\n",
                           lo,s->high,s->width,(long long)bound);
        next=s->high;
    }
    return 5*d5b_square(next)-d5b_square(g)>4*(D5BInt)g*D5B_WEDGE_FLOOR;
}
/* In a strictly obtuse closest-neighbor tangent star, a flex on a
   chordless cycle forces some two-edge endpoint cosine to be <= -s.
   Comparing that pair with the three other tangent neighbors gives
   6(1-s)q^2 <= (1-2s)(1-2q), q=-c>0. See D5ContactCycles.md. */
static inline D5BInt d5b_cycle_gap(int s,int scale_s,int q,int scale_q) {
    return 6*(D5BInt)(scale_s-s)*q*q-(D5BInt)(scale_s-2*s)*(scale_q-2*q)*scale_q;
}
enum { D5B_CYCLE_FLOOR=200052, D5B_CYCLE_DEN=1000000 };
/* Three exterior neighbors choose their more antipodal cycle neighbor.
   Bits 1 and 2 label those choices relative to the first exterior neighbor.
   z is sorted from largest magnitude to smallest. All entries have scale G. */
enum { D5B_CYCLE_GRID=40000, D5B_CYCLE_S_DEN=10000 };
typedef struct { int lo[3],hi[3]; } D5BCycleTriple;
static inline int d5b_cycle_pair_cap(int q,int z,int same) {
    const int g=D5B_CYCLE_GRID;
    const D5BInt sq=d5b_square(g),qq=d5b_square(q);
    if(same) {
        const D5BInt n=d5b_up((sq-qq)*(sq-d5b_square(z)),sq);
        const int root=d5b_sqrt_floor(n);
        return root+(d5b_square(root)<n)-(int)d5b_down((D5BInt)q*z,g);
    }
    const D5BInt a=(D5BInt)(g-z)*g-2*qq;
    if(a<=0) return -1;
    const D5BInt cross=4*qq*d5b_square(g+q);
    if(cross>a*(sq-2*qq)) return -1;
    return (int)d5b_up(sq-2*qq-d5b_down(cross,a),g);
}
static inline int d5b_cycle_triple_impossible(int s,int q,unsigned side,D5BCycleTriple *z) {
    const int g=D5B_CYCLE_GRID,base=g+q;
    for(int j=1;j<3;++j) if(z->hi[j]>z->hi[j-1]) z->hi[j]=z->hi[j-1];
    for(int j=2;j>0;--j) if(z->lo[j]>z->lo[j-1]) z->lo[j-1]=z->lo[j];
    for(int j=0;j<3;++j) for(int k=0;k<3;++k) if(j!=k) {
        const int same=((side>>j)&1u)==((side>>k)&1u);
        const int cap=d5b_cycle_pair_cap(q,z->lo[k],same);
        if(z->hi[j]>cap) z->hi[j]=cap;
    }
    for(int j=0;j<3;++j) if(z->lo[j]>z->hi[j]) return 1;
    int center[2],cross_sum[2]={3*q,3*q};
    for(unsigned c=0;c<2;++c) {
        int total=base; D5BInt div=d5b_square(base);
        for(int j=0;j<3;++j) if(((side>>j)&1u)==c) {
            const int w=z->lo[j]-q;
            total+=w; div-=d5b_square(w); cross_sum[c]+=w;
        }
        if(div<=0) return 1;
        const D5BInt mass=d5b_down((D5BInt)g*q*total,div);
        if(mass>g) return 1;
        center[c]=(int)mass;
    }
    const int exterior=(int)d5b_min(g-center[0]-center[1],d5b_up((D5BInt)(g-q)*(g-s),g));
    if(exterior<=0) return 1;
    int minimum=0; D5BInt loss=0;
    for(int j=0;j<3;++j) {
        const int w=(int)d5b_down((D5BInt)g*q+(D5BInt)(z->lo[j]-q)*center[(side>>j)&1u],base);
        minimum+=w;
        loss+=(D5BInt)w*(z->hi[0]-d5b_min(z->hi[j],z->hi[0]));
        const unsigned other=1u-((side>>j)&1u);
        int opposite=z->hi[j];
        for(int k=0;k<3;++k) {
            const int shared=k==j || ((side>>k)&1u)==other;
            const int cap=d5b_cycle_pair_cap(q,z->lo[k],shared);
            if(cap<opposite) opposite=cap;
        }
        if(opposite<q) return 1;
        const int projection=(int)d5b_down((D5BInt)g*q*(g-2*q+cross_sum[other]),(D5BInt)base*(g-2*q));
        const int flow=(int)d5b_down((D5BInt)center[other]*projection,g);
        if(z->lo[j]>opposite) loss+=(D5BInt)flow*(z->lo[j]-opposite);
    }
    if(minimum>exterior || (g-s)*loss>(D5BInt)exterior*((D5BInt)(g-s)*z->hi[0]-(D5BInt)s*g)) return 1;
    const unsigned heavier=cross_sum[0]>cross_sum[1]?0u:1u;
    const int delta=cross_sum[heavier]-cross_sum[1u-heavier];
    const int average=cross_sum[1u-heavier]+(int)d5b_down((D5BInt)delta*center[heavier],g-minimum);
    const int sum=z->lo[0]+z->lo[1]+z->lo[2];
    const int residual=q+(int)d5b_down((D5BInt)q*(sum*(D5BInt)(g-2*q)+(D5BInt)cross_sum[0]*cross_sum[1]),
                                       (D5BInt)base*(g-2*q));
    return (D5BInt)s*average*g>(D5BInt)(g-s)*(g-2*q)*(g-residual);
}
static inline int d5b_cycle_triple_cover(int s,int q,unsigned side,D5BCycleTriple z,int *count,int budget) {
    if(*count>=budget) return 0;
    ++*count;
    if(d5b_cycle_triple_impossible(s,q,side,&z)) return 1;
    int k=0;
    for(int j=1;j<3;++j) if(z.hi[j]-z.lo[j]>z.hi[k]-z.lo[k]) k=j;
    const int cut=z.lo[k]+(z.hi[k]-z.lo[k])/2;
    if(cut<=z.lo[k]) return 0;
    D5BCycleTriple other=z; z.hi[k]=cut; other.lo[k]=cut;
    return d5b_cycle_triple_cover(s,q,side,z,count,budget) &&
           d5b_cycle_triple_cover(s,q,side,other,count,budget);
}
static inline int d5b_cycle_threshold(int s,int q,int *cells,int budget) {
    const int g=D5B_CYCLE_GRID;
    if(s<4700 || s>5000 || q<1 || 4*q>g || budget<1) return 0;
    s*=g/D5B_CYCLE_S_DEN;
    const int top=g-(int)d5b_down(6*d5b_square(q),g-2*q);
    const D5BCycleTriple z={{(int)d5b_down((D5BInt)s*g,g-s),q,q},{top,top,top}};
    *cells=0;
    for(unsigned side=0;side<8;side+=2)
        if(!d5b_cycle_triple_cover(s,q,side,z,cells,budget)) return 0;
    return 1;
}
/* Each row excludes q >= limit/40000 whenever s >= lower/10000. */
typedef struct { int lower,limit; } D5BCycleBand;
static const D5BCycleBand d5b_cycle_bands[]={
    {4711,1125}, {4725,1072}, {4750,977}, {4775,882}, {4800,786}, {4825,690},
    {4850,593}, {4875,496}, {4900,398}, {4925,300}, {4950,201}, {4960,161},
    {4970,121}, {4980,82}, {4990,42}, {4995,22}, {4999,6}, {5000,1}
};
static inline int d5b_cycle_controls(void) {
    /* Two disjoint pairs of equal large magnitude, all other magnitudes q.
       The positive Gram null vector is (1,1,1,1,4q). */
    const int g=D5B_CYCLE_GRID,q=g/100,s=4711*(g/D5B_CYCLE_S_DEN);
    const int z=g-2*q-4*q*q/g;
    D5BCycleTriple feasible={{z,z,q},{z,z,q}};
    D5BCycleTriple shared={{99*g/100,99*g/100,q},{g,g,g}};
    D5BCycleTriple disjoint=shared;
    return !d5b_cycle_triple_impossible(s,q,2,&feasible) &&
           d5b_cycle_triple_impossible(s,q,0,&shared) &&
           d5b_cycle_triple_impossible(s,q,2,&disjoint);
}
/* Q is nonnegative on (3m+2)/2 flexes. Modulo rotations, at most
   5 times the multiplicity of eigenvalues >= s, minus 15, are available.
   On [-1,1], 64x^3-108x <= 54; on [0.47,1], it is <= -44. */
static inline int d5b_cycle_order_law(void) {
    if(64*47*47*47-108*47*10000>=-44*1000000 || 64-108!= -44) return 0;
    for(int m=6;m<16;m+=2) {
        const int required=(3*m+32+9)/10;
        if(98*required<=54*m) return 0;
    }
    /* A marked pair has nine distinct neighbors in the opposite part. */
    return 2*(2*5-1)==18 && 5*7>2*16;
}
static inline int d5b_cycle_law(void) {
    int cells=0;
    for(size_t k=0;k<sizeof(d5b_cycle_bands)/sizeof(d5b_cycle_bands[0]);++k) {
        const D5BCycleBand *b=&d5b_cycle_bands[k];
        if(!d5b_cycle_threshold(b->lower,b->limit,&cells,32000)) return 0;
    }
    const int s=4711,scale=10000;
    const int q=s*s-(scale*scale/D5B_CYCLE_DEN)*130148;
    const int den=scale*scale-s*s;
    /* On 0 <= q <= 1/4 both partial derivatives of the gap are
       nonnegative for 4711/10000 <= s <= 1/2. At fixed t<1 the value
       (s^2-t)/(1-s^2) increases with s. */
    const D5BInt endpoint=(D5BInt)s*s*D5B_CYCLE_GRID-(D5BInt)den*d5b_cycle_bands[0].limit;
    /* Two common middle points would give 4s^2 <= (1-s)(1+s^2).
       The last integer check bounds the s derivative at q=1/4. */
    return d5b_cycle_controls() && d5b_cycle_order_law() && d5b_cycle_bands[0].lower==s && endpoint>(D5BInt)(scale*scale/D5B_CYCLE_DEN)*D5B_CYCLE_GRID*D5B_CYCLE_FLOOR &&
           q>0 && 4*q<den && d5b_cycle_gap(s,scale,q,den)>0 &&
           d5b_cycle_gap(1,2,0,4)==0 && d5b_cycle_gap(1,2,1,4)>0 &&
           4*47*47>53*125 && 2*16-4*4-6>0;
}
/* Combine an independently certified 41-point height with the necessary
   two-edge cycle inequality. Only successful finite covers lower q. */
static inline int d5b_height_wedge_floor(int h,int *q_bound) {
    if(h<=0 || h>D5B_SCALE/2 || !d5b_cycle_law()) return 0;
    const int g=D5B_CYCLE_GRID,den=D5B_CYCLE_DEN;
    const int s=(int)((D5BInt)h*D5B_CYCLE_S_DEN/D5B_SCALE);
    if(s<d5b_cycle_bands[0].lower) return 0;
    int q=d5b_cycle_bands[0].limit;
    for(size_t i=1;i<sizeof(d5b_cycle_bands)/sizeof(d5b_cycle_bands[0]);++i)
        if(s>=d5b_cycle_bands[i].lower) q=d5b_cycle_bands[i].limit;
    int lo=0;
    while(q-lo>1) {
        const int m=lo+(q-lo)/2;
        int visited=0;
        if(d5b_cycle_threshold(s,m,&visited,32000)) q=m; else lo=m;
    }
    *q_bound=q;
    const D5BInt square=d5b_down(d5b_square(h)*den,d5b_square(D5B_SCALE));
    return (int)(square-d5b_up((den-square)*q,g));
}
static inline int d5b_cycle_min_cosine(int s,int scale_q) {
    int lo=0,hi=scale_q/4;
    while(hi-lo>1) {
        const int mid=lo+(hi-lo)/2;
        if(d5b_cycle_gap(s,D5B_SCALE,mid,scale_q)>0) hi=mid; else lo=mid;
    }
    const int analytic=d5b_cycle_gap(s,D5B_SCALE,lo,scale_q)==0?-lo:-hi;
    unsigned a=0,b=(unsigned)(sizeof(d5b_cycle_bands)/sizeof(d5b_cycle_bands[0]));
    while(b-a>1) {
        const unsigned m=a+(b-a)/2;
        if((D5BInt)d5b_cycle_bands[m].lower*D5B_SCALE>(D5BInt)s*D5B_CYCLE_S_DEN) b=m; else a=m;
    }
    const int table=-(int)d5b_up((D5BInt)scale_q*d5b_cycle_bands[a].limit,D5B_CYCLE_GRID);
    return (int)d5b_max(analytic,table);
}
static inline int d5b_wedge_law(void) {
    if(!d5b_cycle_law()) return 0;
    if(!d5b_regular_wedge_excluded() || !d5b_graph13_check(NULL) || !d5b_wedge_floor(0)) return 0;
    for(size_t i=0;i<sizeof(d5b_wedge_bands)/sizeof(d5b_wedge_bands[0]);++i) {
        const D5BWedgeBand *w=&d5b_wedge_bands[i];
        int k=0;
        const int m=d5b_wedge_min_order(w->s_lo,w->s_hi,w->t_hi,&k);
        if(k!=w->codegree || m<w->order) return 0;
    }
    return 1;
}
/* The selected triangle maximizes the endpoint cosine over all paths of two
   closest edges. Bounds below use the same dyadic units as coordinate products. */
static inline D5BInt d5b_wedge_upper(const D5BBox *b) {
    const D5BInt y=b->hi[11];
    return d5b_min((D5BInt)D5B_SCALE*b->hi[5],
                   d5b_square(b->hi[5])+y*(y<0?b->lo[6]:b->hi[6]));
}
/* The five-dimensional pole has unit tangent directions on S^3. For
   pair cosine <= c, (x-c)(x+2/3)^2 has normalized Gegenbauer
   coefficients (12-25c)/36, 17/18-4c/3, 1-3c/4, 1/2. If the
   constant is positive the addition theorem bounds the degree by
   100(1-c)/(12-25c). Substitute c <= (T-h^2)/(1-h^2) before rounding. */
static inline int d5b_tangent_degree_limit(int height,D5BInt pair_upper) {
    const D5BInt unit=d5b_square(D5B_SCALE);
    if(height<=0 || height>D5B_SCALE/2 || pair_upper<-unit || pair_upper>unit) return D5B_MAX;
    const D5BInt denominator=12*unit+13*d5b_square(height)-25*pair_upper;
    if(denominator<=0) return D5B_MAX;
    return (int)d5b_min(D5B_MAX,100*(unit-pair_upper)/denominator);
}
/* Work in the tangent frame at the pole. The actual maximum dot of any
   two unit directions at this pole is exactly the first coordinate of row
   two. Normalization cancels the common pole height from every pair. */
enum { D5B_STAR_SCALE=4096 };
typedef struct { int lo,hi; } D5BStarRange;
typedef struct { D5BStarRange row[4][4],radius; const D5BBox *raw; } D5BStarFrame;
static inline D5BInt d5b_star_product(D5BStarRange a,D5BStarRange b,int upper) {
    return d5s_product(a.lo,a.hi,b.lo,b.hi,upper);
}
static inline int d5b_star_intersect(D5BStarRange *a,int lo,int hi) {
    if(a->lo<lo) a->lo=lo;
    if(a->hi>hi) a->hi=hi;
    return a->lo<=a->hi;
}
/* lo <= sum of squares <= hi. A disconnected admissible interval is
   retained as its outward hull unless the coordinate already has a sign. */
static inline int d5b_star_norm(D5BStarRange *v,int count,D5BInt lo,D5BInt hi) {
    D5BInt mn[4],mx[4],low=0,high=0;
    for(int j=0;j<count;++j) {
        mn[j]=d5b_min_sq(v[j].lo,v[j].hi); mx[j]=d5b_max_sq(v[j].lo,v[j].hi);
        low+=mn[j]; high+=mx[j];
    }
    if(low>hi || high<lo) return 0;
    for(int j=0;j<count;++j) {
        if(low-mn[j]+mx[j]>hi) {
            const int bound=d5b_ceil_root(hi-low+mn[j]);
            if(!d5b_star_intersect(&v[j],-bound,bound)) return 0;
        }
        if(high-mx[j]+mn[j]<lo) {
            const int at=d5b_sqrt_floor(lo-high+mx[j]);
            if(v[j].lo> -at && v[j].lo<at) v[j].lo=at;
            if(v[j].hi<at && v[j].hi> -at) v[j].hi=-at;
            if(v[j].lo>v[j].hi) return 0;
        }
    }
    return 1;
}
/* Bound x when x*y <= rhs. All divisions use a positive denominator. */
static inline int d5b_star_halfspace(D5BStarRange *x,D5BStarRange y,D5BInt rhs) {
    if(y.lo>0 || (y.lo==0 && y.hi>0 && rhs<0)) {
        const D5BInt hi=d5b_up(rhs,rhs<0?y.hi:y.lo);
        if(hi<x->lo) return 0;
        if(hi<x->hi) x->hi=(int)hi;
    } else if(y.hi<0 || (y.hi==0 && y.lo<0 && rhs<0)) {
        const D5BInt lo=-d5b_up(rhs,rhs<0?-y.lo:-y.hi);
        if(lo>x->hi) return 0;
        if(lo>x->lo) x->lo=(int)lo;
    } else if(y.lo==0 && y.hi==0 && rhs<0) return 0;
    return x->lo<=x->hi;
}
static inline int d5b_star_pair(D5BStarRange a[4],D5BStarRange b[4],int cap,int sign) {
    D5BInt pieces[4],lower=0;
    for(int k=0;k<4;++k) {
        pieces[k]=sign>0?d5b_star_product(a[k],b[k],0):-d5b_star_product(a[k],b[k],1);
        lower+=pieces[k];
    }
    const D5BInt slack=(D5BInt)cap*D5B_STAR_SCALE-lower;
    if(slack<0) return 0;
    for(int k=0;k<4;++k) {
        D5BStarRange aa=a[k],bb=b[k];
        if(sign<0) {
            const D5BStarRange na={-aa.hi,-aa.lo},nb={-bb.hi,-bb.lo};
            aa=na; bb=nb;
        }
        if(!d5b_star_halfspace(&a[k],bb,slack+pieces[k]) ||
           !d5b_star_halfspace(&b[k],aa,slack+pieces[k])) return 0;
    }
    return 1;
}
static inline int d5b_star_frame(const D5BBox *b,D5BStarFrame *f,int slo,int shi) {
    const int g=D5B_STAR_SCALE;
    const D5BInt unit=d5b_square(D5B_SCALE);
    const int rlo=(int)d5b_max(b->lo[6],d5b_sqrt_floor(unit-d5b_square(shi)));
    const int rhi=(int)d5b_min(b->hi[6],d5b_ceil_root(unit-d5b_square(slo)));
    if(rlo>rhi || (b->hi[11]<0 && d5b_cycle_gap(slo,D5B_SCALE,-b->hi[11],rhi)>0)) return 0;
    f->raw=b; f->radius.lo=rlo; f->radius.hi=rhi;
    for(int i=0;i<4;++i) for(int k=0;k<4;++k) {
        const int a=b->lo[5*(i+1)+k+1],z=b->hi[5*(i+1)+k+1];
        D5BStarRange *v=&f->row[i][k];
        v->lo=(int)d5b_down((D5BInt)g*a,a<0?rlo:rhi);
        v->hi=(int)d5b_up((D5BInt)g*z,z<0?rhi:rlo);
        if(!d5b_star_intersect(v,-g,g)) return 0;
    }
    f->row[0][0].lo=f->row[0][0].hi=g;
    const int maxc=(int)d5b_up((D5BInt)g*shi,D5B_SCALE+shi);
    const D5BInt floor_t=(D5BInt)D5B_WEDGE_FLOOR*D5B_SCALE/10000;
    const int minc=(int)d5b_down(g*(floor_t*D5B_SCALE-d5b_square(shi)),unit-d5b_square(shi));
    return d5b_star_intersect(&f->row[1][0],(int)d5b_max(-g/4,minc),maxc);
}
static inline int d5b_star_chord(D5BStarRange a[4],D5BStarRange b[4],int cap,int sign) {
    const int g=D5B_STAR_SCALE;
    D5BStarRange delta[4];
    for(int k=0;k<4;++k) {
        delta[k].lo=a[k].lo+(sign>0?b[k].lo:-b[k].hi);
        delta[k].hi=a[k].hi+(sign>0?b[k].hi:-b[k].lo);
    }
    const D5BInt edge=2*(D5BInt)g*(g+sign*cap);
    if(!d5b_star_norm(delta,4,sign>0?0:edge,sign>0?edge:4*d5b_square(g))) return 0;
    for(int k=0;k<4;++k) {
        const int lo=delta[k].lo,hi=delta[k].hi;
        if(sign>0) {
            if(!d5b_star_intersect(&a[k],lo-b[k].hi,hi-b[k].lo) ||
               !d5b_star_intersect(&b[k],lo-a[k].hi,hi-a[k].lo)) return 0;
        } else {
            if(!d5b_star_intersect(&a[k],lo+b[k].lo,hi+b[k].hi) ||
               !d5b_star_intersect(&b[k],a[k].lo-hi,a[k].hi-lo)) return 0;
        }
    }
    return 1;
}
/* Every entry of the unnormalized frame uses the same positive radius.
   If l <= r*v <= h and v belongs to [a,b], then a*r <= h and
   -b*r <= -l. Independently rounded bounds still enclose the real r. */
static inline int d5b_star_common_radius(D5BStarFrame *f) {
    const int g=D5B_STAR_SCALE;
    const D5BBox *raw=f->raw;
    for(int i=1;i<4;++i) for(int k=0;k<=i;++k) {
        const int axis=5*(i+1)+k+1;
        const D5BStarRange v=f->row[i][k],a={v.lo,v.lo},neg_b={-v.hi,-v.hi};
        if(!d5b_star_halfspace(&f->radius,a,(D5BInt)g*raw->hi[axis]) ||
           !d5b_star_halfspace(&f->radius,neg_b,-(D5BInt)g*raw->lo[axis])) return 0;
    }
    const int rlo=f->radius.lo,rhi=f->radius.hi;
    for(int i=1;i<4;++i) for(int k=0;k<=i;++k) {
        const int axis=5*(i+1)+k+1,l=raw->lo[axis],h=raw->hi[axis];
        const int lo=(int)d5b_down((D5BInt)g*l,l<0?rlo:rhi);
        const int hi=(int)d5b_up((D5BInt)g*h,h<0?rhi:rlo);
        if(!d5b_star_intersect(&f->row[i][k],lo,hi)) return 0;
    }
    return 1;
}
static inline int d5b_star_contract(D5BStarFrame *f) {
    const int g=D5B_STAR_SCALE;
    const D5BInt unit=d5b_square(g);
    D5BStarRange *c=&f->row[1][0];
    for(int pass=0;pass<4;++pass) {
        for(int i=1;i<4;++i) {
            if(i>=2 && !d5b_star_intersect(&f->row[i][0],-g,c->hi)) return 0;
            if(!d5b_star_norm(f->row[i],i+1,unit,unit)) return 0;
        }
        for(int i=2;i<4;++i) for(int j=1;j<i;++j) {
            if(!d5b_star_pair(f->row[i],f->row[j],c->hi,1) ||
               !d5b_star_chord(f->row[i],f->row[j],c->hi,-1) ||
               !d5b_star_chord(f->row[i],f->row[j],c->hi,1)) return 0;
            const int opposite=5*g/2+9*c->hi;
            if(opposite<g && !d5b_star_pair(f->row[i],f->row[j],opposite,-1)) return 0;
        }
        /* For every later row y, v22*y2 <= c*(1-y1). */
        const int d=f->row[1][1].lo;
        if(d>0) {
            const int slope=(int)d5b_up((D5BInt)c->hi*g,c->hi<0?f->row[1][1].hi:d);
            for(int i=2;i<4;++i) {
                const D5BStarRange coef={slope,slope},axis={g,g};
                const D5BInt rhs=(D5BInt)g*slope;
                const D5BInt low1=d5b_star_product(coef,f->row[i][0],0);
                if(!d5b_star_halfspace(&f->row[i][1],axis,rhs-low1) ||
                   !d5b_star_halfspace(&f->row[i][0],coef,rhs-(D5BInt)g*f->row[i][1].lo)) return 0;
            }
        }
        /* The endpoint swap makes (1-c)*w1 >= v22*w2 for anchor w. */
        const D5BStarRange one_minus={g-c->hi,g-c->lo};
        const D5BInt left=d5b_star_product(one_minus,f->row[2][0],1);
        const D5BInt right=d5b_star_product(f->row[1][1],f->row[2][1],0);
        D5BStarRange negative={-one_minus.hi,-one_minus.lo};
        if(left<right || !d5b_star_halfspace(&f->row[2][1],f->row[1][1],left) ||
           !d5b_star_halfspace(&f->row[2][0],negative,-right)) return 0;
        const int d3=f->row[2][2].hi,d4=f->row[3][3].hi;
        if(1309*d5b_square(d3)<309*unit-1000*(D5BInt)c->hi*g ||
           d5b_square(d4)<-(D5BInt)c->hi*g) return 0;
        if(!d5b_star_norm(f->row[3]+2,2,0,d5b_square(d3))) return 0;
        const D5BInt prefix=d5b_min_sq(f->row[2][0].lo,f->row[2][0].hi)+
                             d5b_min_sq(f->row[2][1].lo,f->row[2][1].hi);
        if(!d5b_star_norm(f->row[3],2,prefix,unit)) return 0;
        if(f->raw && !d5b_star_common_radius(f)) return 0;
    }
    return 1;
}
/* Directional tests for a possible extra neighbor in an orthant of the
   tangent sphere. Magnitudes are nonnegative. Each row is a necessary
   fixed-coefficient halfspace for this orthant, including uncertain anchors. */
static inline int d5b_star_linear(D5BStarRange x[4],const int a[4],D5BInt rhs) {
    D5BInt term[4],slack=rhs;
    for(int k=0;k<4;++k) {
        term[k]=(D5BInt)a[k]*(a[k]<0?x[k].hi:x[k].lo);
        slack-=term[k];
    }
    if(slack<0) return 0;
    for(int k=0;k<4;++k) {
        if(a[k]>0) {
            const D5BInt hi=d5b_up(slack+term[k],a[k]);
            if(hi<x[k].lo) return 0;
            if(hi<x[k].hi) x[k].hi=(int)hi;
        } else if(a[k]<0) {
            const D5BInt lo=-d5b_up(slack+term[k],-a[k]);
            if(lo>x[k].hi) return 0;
            if(lo>x[k].lo) x[k].lo=(int)lo;
        }
        if(x[k].lo>x[k].hi) return 0;
    }
    return 1;
}
static inline D5BStarRange d5b_star_interval_mul(D5BStarRange a,D5BStarRange b) {
    D5BStarRange r={(int)d5b_down(d5b_star_product(a,b,0),D5B_STAR_SCALE),
                    (int)d5b_up(d5b_star_product(a,b,1),D5B_STAR_SCALE)};
    return r;
}
typedef struct {
    int a[4][4],cap,opposite,d3,d4;
    D5BInt prefix2,prefix3,sum_norm;
    D5BStarRange sum[4];
} D5BStarOrthant;
static inline void d5b_star_orthant(const D5BStarFrame *f,unsigned sign,D5BStarOrthant *o) {
    const int g=D5B_STAR_SCALE;
    o->cap=f->row[1][0].hi; o->d3=f->row[2][2].hi; o->d4=f->row[3][3].hi;
    o->prefix2=0; o->prefix3=0;
    D5BInt inner=0;
    for(int i=0;i<4;++i) {
        for(int j=0;j<i;++j) {
            D5BInt dot=0;
            for(int k=0;k<4;++k) dot+=d5b_star_product(f->row[i][k],f->row[j][k],1);
            inner+=d5b_min(dot,(D5BInt)g*o->cap);
        }
        if(i<2) o->prefix2+=d5b_min_sq(f->row[2][i].lo,f->row[2][i].hi);
        if(i<3) o->prefix3+=d5b_min_sq(f->row[3][i].lo,f->row[3][i].hi);
        o->sum[i].lo=o->sum[i].hi=0;
        for(int j=0;j<4;++j) {
            o->sum[i].lo+=f->row[j][i].lo; o->sum[i].hi+=f->row[j][i].hi;
            o->a[j][i]=(sign&(1u<<i))?f->row[j][i].lo:-f->row[j][i].hi;
        }
    }
    o->opposite=(int)d5b_up(5*d5b_square(g)+2*inner,2*g)+3*o->cap;
    o->sum_norm=5*d5b_square(g)+2*inner+8*(D5BInt)g*o->cap;
}
/* For real nonnegative magnitudes l <= x <= h, x^2 <= (l+h)x-lh.
   Two necessary halfspaces with opposite coefficients can be added with
   positive multipliers to eliminate a coordinate exactly. */
static inline int d5b_star_project(D5BStarRange x[4],const D5BStarOrthant *o,
                                   const int hull[4],D5BInt limit) {
    const D5BInt cap=(D5BInt)o->cap*D5B_STAR_SCALE;
    if(!d5b_star_linear(x,hull,limit)) return 0;
    for(int j=0;j<4;++j) for(int pivot=0;pivot<4;++pivot) {
        const int a=o->a[j][pivot],b=hull[pivot];
        if(!((a<0 && b>0) || (a>0 && b<0))) continue;
        const int ma=a<0?-a:a,mb=b<0?-b:b;
        int combined[4];
        for(int k=0;k<4;++k) combined[k]=mb*o->a[j][k]+ma*hull[k];
        if(!d5b_star_linear(x,combined,mb*cap+ma*limit)) return 0;
    }
    return 1;
}
static inline int d5b_star_project_norms(D5BStarRange x[4],const D5BStarOrthant *o) {
    const int g=D5B_STAR_SCALE;
    const D5BInt lower[3]={o->prefix2,o->prefix3,d5b_square(g)};
    int chord[4]={0,0,0,0};
    D5BInt product=0;
    for(int k=0;k<4;++k) {
        chord[k]=-x[k].lo-x[k].hi;
        product+=(D5BInt)x[k].lo*x[k].hi;
        if(k && !d5b_star_project(x,o,chord,-lower[k-1]-product)) return 0;
    }
    int tangent[4]={0,0,0,0};
    D5BInt rhs=d5b_square(o->d3);
    for(int k=2;k<4;++k) {
        const int m=x[k].lo+(x[k].hi-x[k].lo)/2;
        tangent[k]=2*m; rhs+=d5b_square(m);
    }
    return d5b_star_project(x,o,tangent,rhs);
}
static inline int d5b_star_candidate(const D5BStarFrame *f,const D5BStarOrthant *o,
                                     unsigned sign,D5BStarRange x[4]) {
    const int g=D5B_STAR_SCALE;
    const D5BInt unit=d5b_square(g);
    if(o->sum_norm<0) return 0;
    for(int pass=0;pass<3;++pass) {
        if(!d5b_star_norm(x,4,unit,unit) || !d5b_star_norm(x+2,2,0,d5b_square(o->d3)) ||
           !d5b_star_norm(x,2,o->prefix2,unit) || !d5b_star_norm(x,3,o->prefix3,unit)) return 0;
        for(int j=0;j<4;++j) {
            if(!d5b_star_linear(x,o->a[j],(D5BInt)o->cap*g)) return 0;
            if(o->opposite<g) {
                int opposite[4];
                for(int k=0;k<4;++k)
                    opposite[k]=(sign&(1u<<k))?-f->row[j][k].hi:f->row[j][k].lo;
                if(!d5b_star_linear(x,opposite,(D5BInt)o->opposite*g)) return 0;
            }
        }
        /* A chord bounds each squared magnitude above. Unit norm gives
           a necessary linear halfspace coupling all four magnitudes. */
        int hull[4]; D5BInt rhs=-unit;
        D5BStarRange sum[4];
        for(int k=0;k<4;++k) {
            hull[k]=-x[k].lo-x[k].hi; rhs-=(D5BInt)x[k].lo*x[k].hi;
            sum[k].lo=o->sum[k].lo+((sign&(1u<<k))?x[k].lo:-x[k].hi);
            sum[k].hi=o->sum[k].hi+((sign&(1u<<k))?x[k].hi:-x[k].lo);
        }
        if(!d5b_star_linear(x,hull,rhs) || !d5b_star_norm(sum,4,0,o->sum_norm)) return 0;
        if(pass==2 && !d5b_star_project_norms(x,o)) return 0;
        for(int k=0;k<4;++k) {
            const int lo=sum[k].lo-o->sum[k].hi,hi=sum[k].hi-o->sum[k].lo;
            if((sign&(1u<<k))?!d5b_star_intersect(&x[k],lo,hi):
                              !d5b_star_intersect(&x[k],-hi,-lo)) return 0;
        }
    }
    return 1;
}
/* All pivots are positive in a realizable frame. Back substitution
   times the determinant encloses the four basis coefficients of q.
   For each nonempty subset of the dual basis, some extra neighbor must
   give a strictly negative sum of coefficients. */
static inline void d5b_star_dual_box(const D5BStarFrame *f,unsigned sign,const D5BStarRange x[4],D5BStarRange coeff[4]) {
    D5BStarRange r[4];
    for(int k=0;k<4;++k) {
        const D5BStarRange neg={-x[k].hi,-x[k].lo};
        r[k]=(sign&(1u<<k))?x[k]:neg;
    }
    for(int j=3;j>=0;--j) {
        coeff[j]=r[j];
        for(int k=0;k<j;++k) {
            coeff[j]=d5b_star_interval_mul(coeff[j],f->row[k][k]);
            D5BStarRange a=d5b_star_interval_mul(r[k],f->row[j][j]);
            D5BStarRange b=d5b_star_interval_mul(r[j],f->row[j][k]);
            r[k].lo=a.lo-b.hi; r[k].hi=a.hi-b.lo;
        }
    }
}
static inline uint64_t d5b_star_sides(const D5BStarFrame *f,unsigned sign,const D5BStarRange x[4]) {
    D5BStarRange coeff[4]; d5b_star_dual_box(f,sign,x,coeff);
    uint64_t possible=0;
    int sums[16]={0};
    for(int j=0;j<4;++j) for(int k=0;k<(1<<j);++k) {
        const int subset=(1<<j)+k;
        sums[subset]=sums[k]+coeff[j].lo;
        if(sums[subset]<0) possible|=1u<<(subset-1);
    }
    /* A nonnegative combination of dual-basis coordinates is nonnegative
       on all four anchors. Each such functional needs a negative witness.
       In addition to the 15 subsets, double one weight on supports of
       size >=2 (28 cases), or quadruple one weight on pairs (12 cases). */
    unsigned bit=15;
    for(unsigned subset=1;subset<16;++subset) for(unsigned j=0;j<4;++j) {
        const unsigned one=1u<<j,rest=subset^one;
        if(!(subset&one) || !rest) continue;
        if(sums[subset]+coeff[j].lo<0) possible|=UINT64_C(1)<<bit;
        ++bit;
        if((rest&(rest-1u))==0) {
            if(sums[subset]+3*coeff[j].lo<0) possible|=UINT64_C(1)<<bit;
            ++bit;
        }
    }
    return possible;
}
static inline uint64_t d5b_star_patch(const D5BStarFrame *f,const D5BStarOrthant *o,unsigned sign,
                                      D5BStarRange x[4],uint64_t need,int depth) {
    if(!d5b_star_candidate(f,o,sign,x)) return 0;
    const uint64_t sides=d5b_star_sides(f,sign,x)&need;
    if(!sides || depth==0) return sides;
    int axis=0;
    for(int k=1;k<4;++k) if(x[k].hi-x[k].lo>x[axis].hi-x[axis].lo) axis=k;
    const int lo=x[axis].lo,hi=x[axis].hi,mid=lo+(hi-lo)/2;
    if(mid==lo) return sides;
    D5BStarRange other[4]; memcpy(other,x,sizeof(other));
    x[axis].hi=mid; other[axis].lo=mid;
    uint64_t supplied=d5b_star_patch(f,o,sign,x,sides,depth-1);
    if(supplied!=sides) supplied|=d5b_star_patch(f,o,sign,other,sides&~supplied,depth-1);
    return supplied;
}
static inline int d5b_star_extension(const D5BStarFrame *f,int depth) {
    const int g=D5B_STAR_SCALE;
    uint64_t missing=(UINT64_C(1)<<55)-1;
    for(unsigned sign=0;sign<16 && missing;++sign) {
        if(sign && f->row[1][0].hi<0) break;
        D5BStarOrthant o; d5b_star_orthant(f,sign,&o);
        D5BStarRange x[4]={{0,g},{0,g},{0,o.d3},{0,o.d4}};
        missing&=~d5b_star_patch(f,&o,sign,x,missing,depth);
    }
    return missing==0;
}
/* A real set of extra neighbors must supply all negative dual directions
   at once. Each box contains signed tangent coordinates and the union of
   the obligations it could meet. Ambiguous cells may cover multiple bits. */
enum { D5B_STAR_CELLS=64 };
#define D5B_STAR_SIDES ((UINT64_C(1)<<55)-1)
typedef struct {
    D5BStarRange coord[4];
    uint64_t sides,compatible;
    int lower[4];
} D5BStarCell;
typedef struct { D5BStarCell cell[D5B_STAR_CELLS]; unsigned count; } D5BStarCells;
static inline int d5b_star_collect(const D5BStarFrame *f,const D5BStarOrthant *o,unsigned sign,
                                   D5BStarRange x[4],int depth,D5BStarCells *cells,int balance) {
    if(!d5b_star_candidate(f,o,sign,x)) return 0;
    const uint64_t sides=d5b_star_sides(f,sign,x);
    if(!sides) return 0;
    int axis=0;
    for(int k=1;k<4;++k) if(x[k].hi-x[k].lo>x[axis].hi-x[axis].lo) axis=k;
    const int mid=x[axis].lo+(x[axis].hi-x[axis].lo)/2;
    if(depth && mid>x[axis].lo) {
        D5BStarRange other[4]; memcpy(other,x,sizeof(other));
        other[axis].lo=mid; x[axis].hi=mid;
        return d5b_star_collect(f,o,sign,x,depth-1,cells,balance) ||
               d5b_star_collect(f,o,sign,other,depth-1,cells,balance);
    }
    if(sides==D5B_STAR_SIDES || cells->count==D5B_STAR_CELLS) return 1;
    D5BStarCell *cell=&cells->cell[cells->count++];
    cell->sides=sides; cell->compatible=0;
    if(balance) {
        D5BStarRange coeff[4]; d5b_star_dual_box(f,sign,x,coeff);
        int scale=1;
        for(int k=0;k<4;++k) scale=(int)d5b_max(scale,d5b_max(coeff[k].lo,-coeff[k].lo));
        for(int k=0;k<4;++k) cell->lower[k]=(int)d5b_down(256*(D5BInt)coeff[k].lo,scale);
    }
    for(int k=0;k<4;++k) {
        const D5BStarRange negative={-x[k].hi,-x[k].lo};
        cell->coord[k]=(sign&(1u<<k))?x[k]:negative;
    }
    return 0;
}
static inline int d5b_star_cells_compatible(const D5BStarCell *a,const D5BStarCell *b,int cap) {
    const int g=D5B_STAR_SCALE;
    D5BInt lower=0,distance=0,sum=0;
    for(int k=0;k<4;++k) {
        const D5BStarRange x=a->coord[k],y=b->coord[k];
        lower+=d5b_star_product(x,y,0);
        distance+=d5b_max_sq(x.lo-y.hi,x.hi-y.lo);
        sum+=d5b_min_sq(x.lo+y.lo,x.hi+y.hi);
    }
    return lower<=(D5BInt)g*cap && distance>=2*(D5BInt)g*(g-cap) &&
           sum<=2*(D5BInt)g*(g+cap);
}
/* At each level require one outstanding side in a chosen cell. Cliques
   survive whenever a search budget is exhausted. */
static inline int d5b_star_clique_limit(const D5BStarCells *cells,uint64_t allowed,uint64_t need,
                                        unsigned *budget,unsigned slots) {
    if(!need) return 1;
    if(!slots) return 0;
    if(!*budget) return 1;
    --*budget;
    uint64_t covered=0,once=0,twice=0;
    for(unsigned i=0;i<cells->count;++i) if(allowed&(UINT64_C(1)<<i)) {
        const uint64_t sides=cells->cell[i].sides&need;
        if(sides==need) return 1;
        covered|=sides; twice|=once&sides; once|=sides;
    }
    if(covered!=need) return 0;
    uint64_t pivot=need&~twice;
    if(!pivot) pivot=need;
    pivot&=UINT64_C(0)-pivot;
    for(unsigned i=0;i<cells->count;++i) {
        const uint64_t bit=UINT64_C(1)<<i;
        if(!(allowed&bit) || !(cells->cell[i].sides&pivot)) continue;
        allowed&=~bit;
        if(d5b_star_clique_limit(cells,allowed&cells->cell[i].compatible,
                                need&~cells->cell[i].sides,budget,slots-1)) return 1;
    }
    return 0;
}
static inline int d5b_star_clique(const D5BStarCells *cells,uint64_t allowed,uint64_t need,unsigned *budget) {
    return d5b_star_clique_limit(cells,allowed,need,budget,55);
}
/* Supporting normals of a four-dimensional pointed polyhedral cone.
   Intersecting with sum(a)=1 gives a compact polytope. A vertex has
   three independent active homogeneous constraints. All cell rows are
   rounded down after positive rescaling to [-256,256]. */
static inline D5BInt d5b_det3(const int *a,const int *b,const int *c,int i,int j,int k) {
    return (D5BInt)a[i]*(b[j]*c[k]-b[k]*c[j])
          -(D5BInt)a[j]*(b[i]*c[k]-b[k]*c[i])
          +(D5BInt)a[k]*(b[i]*c[j]-b[j]*c[i]);
}
static inline D5BInt d5b_dual_dot(const int row[4],const D5BInt normal[4]) {
    D5BInt dot=0;
    for(int j=0;j<4;++j) dot+=(D5BInt)row[j]*normal[j];
    return dot;
}
static inline int d5b_star_separator(const int weights[8][4],unsigned n,D5BInt normal[4]) {
    for(unsigned i=0;i<n;++i) for(unsigned j=i+1;j<n;++j) for(unsigned k=j+1;k<n;++k) {
        const int *a=weights[i],*b=weights[j],*c=weights[k];
        normal[0]= d5b_det3(a,b,c,1,2,3); normal[1]=-d5b_det3(a,b,c,0,2,3);
        normal[2]= d5b_det3(a,b,c,0,1,3); normal[3]=-d5b_det3(a,b,c,0,1,2);
        int pos=0,neg=0;
        for(int v=0;v<4;++v) { pos|=normal[v]>0; neg|=normal[v]<0; }
        if(pos==neg) continue;
        if(neg) for(int v=0;v<4;++v) normal[v]=-normal[v];
        unsigned w=4;
        while(w<n && d5b_dual_dot(weights[w],normal)>=0) ++w;
        if(w==n) return 1;
    }
    return 0;
}
static inline int d5b_star_balanced_clique(const D5BStarCells *cells,uint64_t allowed,uint64_t need,
        int weights[8][4],unsigned chosen,unsigned slots,unsigned *budget) {
    if(!*budget) return 1;
    --*budget;
    D5BInt normal[4]={0};
    if(!need && !d5b_star_separator((const int (*)[4])weights,4+chosen,normal)) return 1;
    if(chosen==slots) return 0;
    const uint64_t bit=need&(UINT64_C(0)-need);
    for(unsigned i=0;i<cells->count;++i) {
        const uint64_t here=UINT64_C(1)<<i;
        if(!(allowed&here)) continue;
        const D5BStarCell *v=&cells->cell[i];
        if(bit?!(v->sides&bit):d5b_dual_dot(v->lower,normal)>=0) continue;
        allowed&=~here;
        memcpy(weights[4+chosen],v->lower,4*sizeof(int));
        if(d5b_star_balanced_clique(cells,allowed&v->compatible,need&~v->sides,
                                    weights,chosen+1,slots,budget)) return 1;
    }
    return 0;
}
static inline int d5b_star_joint_limit(const D5BStarFrame *f,unsigned slots,int balance) {
    const int g=D5B_STAR_SCALE,cap=f->row[1][0].hi;
    D5BStarCells cells; cells.count=0;
    for(unsigned sign=0;sign<(cap<0?1u:16u);++sign) {
        D5BStarOrthant o; d5b_star_orthant(f,sign,&o);
        D5BStarRange x[4]={{0,g},{0,g},{0,o.d3},{0,o.d4}};
        const int depth=balance?(cap<0?6:2):4;
        if(d5b_star_collect(f,&o,sign,x,depth,&cells,balance)) return 1;
    }
    uint64_t allowed=0;
    for(unsigned i=0;i<cells.count;++i) {
        const uint64_t bit=UINT64_C(1)<<i;
        for(unsigned j=0;j<i;++j) if(d5b_star_cells_compatible(&cells.cell[i],&cells.cell[j],cap)) {
            cells.cell[i].compatible|=UINT64_C(1)<<j;
            cells.cell[j].compatible|=bit;
        }
        allowed|=bit;
    }
    unsigned budget=256;
    if(balance) {
        int weights[8][4]={{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}};
        return d5b_star_balanced_clique(&cells,allowed,D5B_STAR_SIDES,weights,0,slots,&budget);
    }
    return d5b_star_clique_limit(&cells,allowed,D5B_STAR_SIDES,&budget,slots);
}
static inline int d5b_star_joint(const D5BStarFrame *f) {
    return d5b_star_joint_limit(f,55,0);
}
/* Cover the unit three-sphere by its signed dominant-coordinate cones.
   In one cone the three free absolute ratios are in [0,1]. Normalizing a
   ray bounds each direction coordinate monotonically in its own ratio
   and antitonically in every other ratio. Shared faces stay in both cells. */
static inline uint64_t d5b_star_ray_patch(const D5BStarFrame *f,const D5BStarOrthant *o,
        unsigned sign,D5BStarRange z[4],uint64_t need,int depth,int single) {
    const int g=D5B_STAR_SCALE;
    D5BInt low=0,high=0;
    for(int k=0;k<4;++k) { low+=d5b_square(z[k].lo); high+=d5b_square(z[k].hi); }
    D5BStarRange x[4];
    for(int k=0;k<4;++k) {
        const D5BInt spread=d5b_square(z[k].hi)-d5b_square(z[k].lo);
        x[k].lo=(int)d5b_down((D5BInt)g*z[k].lo,d5b_ceil_root(high-spread));
        x[k].hi=(int)d5b_up((D5BInt)g*z[k].hi,d5b_sqrt_floor(low+spread));
    }
    if(!d5b_star_candidate(f,o,sign,x)) return 0;
    const uint64_t sides=d5b_star_sides(f,sign,x)&need;
    if(!sides || (single && sides!=need)) return 0;
    if(!depth) return sides;
    int axis=0;
    for(int k=1;k<4;++k) if(z[k].hi-z[k].lo>z[axis].hi-z[axis].lo) axis=k;
    const int lo=z[axis].lo,hi=z[axis].hi,mid=lo+(hi-lo)/2;
    if(mid==lo) return sides;
    z[axis].hi=mid;
    uint64_t supplied=d5b_star_ray_patch(f,o,sign,z,sides,depth-1,single);
    z[axis].hi=hi;
    if(supplied!=sides) {
        z[axis].lo=mid;
        supplied|=d5b_star_ray_patch(f,o,sign,z,sides&~supplied,depth-1,single);
        z[axis].lo=lo;
    }
    return supplied;
}
static inline int d5b_star_ray_extension(const D5BStarFrame *f) {
    const int g=D5B_STAR_SCALE,single=f->row[1][0].hi<0;
    uint64_t need=D5B_STAR_SIDES;
    for(unsigned sign=0;sign<(single?1u:16u) && need;++sign) {
        D5BStarOrthant o; d5b_star_orthant(f,sign,&o);
        for(int pivot=0;pivot<4 && need;++pivot) {
            D5BStarRange z[4]={{0,g},{0,g},{0,g},{0,g}};
            z[pivot].lo=g;
            need&=~d5b_star_ray_patch(f,&o,sign,z,need,6,single);
        }
    }
    return !need;
}
/* An interior cover is discharged only if both closed subintervals fail.
   An undecided subinterval keeps the original checkpoint leaf open. */
static inline int d5b_star_cover_budget(D5BStarFrame *f,int depth,unsigned *budget,int rays) {
    if(budget) {
        if(!*budget) return 1;
        --*budget;
    }
    if(!d5b_star_contract(f) || !d5b_star_extension(f,budget?5:3)) return 0;
    /* Positive spanning expresses minus the sum of the anchors as a
       conic combination of at most four star directions in R^4. After
       moving any chosen anchors to the left, at most four extras jointly
       supply all the negative sides. An obtuse star has only one extra. */
    const unsigned slots=budget?(f->row[1][0].hi<0?1u:4u):55u;
    if(!depth) return (!rays || d5b_star_ray_extension(f)) && d5b_star_joint_limit(f,slots,rays);
    int row=1,col=0,best=0;
    for(int i=1;i<4;++i) for(int k=0;k<=(rays?i-1:i);++k) {
        /* The positive diagonal is determined by the off-diagonals and unit norm. */
        const int width=f->row[i][k].hi-f->row[i][k].lo;
        if(width>best) { best=width; row=i; col=k; }
    }
    if(best<2) return (!rays || d5b_star_ray_extension(f)) && d5b_star_joint_limit(f,slots,rays);
    const int cut=f->row[row][col].lo+best/2;
    D5BStarFrame other=*f;
    f->row[row][col].hi=cut; other.row[row][col].lo=cut;
    return d5b_star_cover_budget(f,depth-1,budget,rays) || d5b_star_cover_budget(&other,depth-1,budget,rays);
}
static inline int d5b_star_cover(D5BStarFrame *f,int depth) {
    return d5b_star_cover_budget(f,depth,NULL,0);
}
/* The anchors share one pole height and one radius. Closed height
   intervals cover it even when there is no rational feasible point. */
static inline int d5b_star_height_budget(const D5BBox *b,int depth,unsigned *budget,int rays) {
    const int lo=b->lo[5],width=b->hi[5]-lo;
    enum { pieces=8 };
    for(int j=0;j<pieces;++j) {
        const int low=lo+j*width/pieces,high=lo+(j+1)*width/pieces;
        if(j && low==high) continue;
        D5BStarFrame f;
        if(!d5b_star_frame(b,&f,low,high)) continue;
        const int g=D5B_STAR_SCALE;
        const D5BInt floor_t=(D5BInt)D5B_CYCLE_FLOOR*D5B_SCALE/D5B_CYCLE_DEN;
        const int bound=(int)d5b_down(g*(floor_t*D5B_SCALE-d5b_square(high)),d5b_square(D5B_SCALE)-d5b_square(high));
        const int minc=(int)d5b_max(bound,d5b_cycle_min_cosine(low,g));
        if(minc>f.row[1][0].hi) continue;
        /* Narrowing changes the adaptive cover's split order. Replay the
           original cover as well whenever the new lower bound is active. */
        if(minc>f.row[1][0].lo) {
            D5BStarFrame clipped=f;
            clipped.row[1][0].lo=minc;
            if(!d5b_star_cover_budget(&clipped,depth,budget,rays)) continue;
        }
        if(d5b_star_cover_budget(&f,depth,budget,rays)) return 1;
    }
    return 0;
}
static inline int d5b_star_height_cover(const D5BBox *b) {
    return d5b_star_height_budget(b,18,NULL,0);
}
static inline int d5b_deep_star(const D5BBox *b) {
    unsigned budget=8192;
    return d5b_star_height_budget(b,28,&budget,0);
}
/* The five tangent rows of a wedge have one physical radius. Their ten
   pair products share the upper bound r*a attained by the first two.
   Work in the original dyadic coordinates so all intersections survive
   when the search returns to a box or compares it with its parent. */
static inline int d5b_coupled_bounds(D5BBox *b) {
    const int u=D5B_SCALE,g=D5B_STAR_SCALE;
    const D5BInt unit=d5b_square(u);
    const int rows[5]={1,2,3,4,40};
    D5BStarRange height={b->lo[5],b->hi[5]},q[5][4];
    for(int i=0;i<5;++i) {
        const int base=5*rows[i];
        if(!d5b_star_intersect(&height,b->lo[base],b->hi[base])) return 0;
        for(int k=0;k<4;++k) {
            q[i][k].lo=b->lo[base+k+1]; q[i][k].hi=b->hi[base+k+1];
            if(q[i][k].lo>q[i][k].hi) return 0;
        }
    }
    D5BStarFrame normalized;
    if(!d5b_star_frame(b,&normalized,height.lo,height.hi) ||
       !d5b_star_contract(&normalized)) return 0;
    for(int i=0;i<4;++i) for(int k=0;k<=i;++k) {
        const D5BStarRange v=normalized.row[i][k],r=normalized.radius;
        if(!d5b_star_intersect(&q[i][k],(int)d5b_down(d5b_star_product(v,r,0),g),
                               (int)d5b_up(d5b_star_product(v,r,1),g))) return 0;
    }
    D5BStarRange *radius=&q[0][0],*a=&q[1][0];
    for(int pass=0;pass<4;++pass) {
        D5BInt low=unit-d5b_square(height.hi),high=unit-d5b_square(height.lo);
        for(int i=0;i<5;++i) {
            D5BInt mn=0,mx=0;
            for(int k=0;k<4;++k) {
                mn+=d5b_min_sq(q[i][k].lo,q[i][k].hi);
                mx+=d5b_max_sq(q[i][k].lo,q[i][k].hi);
            }
            low=d5b_max(low,mn); high=d5b_min(high,mx);
        }
        if(low>high || !d5b_star_intersect(&height,d5b_sqrt_floor(unit-high),
                                          d5b_ceil_root(unit-low))) return 0;
        for(int i=0;i<5;++i) if(!d5b_star_norm(q[i],4,low,high)) return 0;
        for(int i=2;i<5;++i) {
            if(!d5b_star_intersect(&q[i][0],-u,a->hi) ||
               !d5b_star_intersect(a,q[i][0].lo,u)) return 0;
        }
        for(int j=2;j<4;++j) for(int i=j+1;i<5;++i) {
            D5BInt residual=0;
            for(int k=j;k<4;++k) residual+=d5b_min_sq(q[i][k].lo,q[i][k].hi);
            if(residual>d5b_square(q[j][j].hi) ||
               !d5b_star_intersect(&q[j][j],d5b_sqrt_floor(residual),u) ||
               !d5b_star_norm(q[i]+j,4-j,0,d5b_square(q[j][j].hi))) return 0;
        }
        /* The squared norm of the sum bounds every pair from below,
           since the nine other pair products are each at most cap. */
        D5BInt cap=d5b_min(d5b_star_product(*radius,*a,1),
                           (D5BInt)height.hi*(u-height.hi));
        D5BInt sum_low=0;
        for(int k=0;k<4;++k) {
            int left=0,right=0;
            for(int i=0;i<5;++i) { left+=q[i][k].lo; right+=q[i][k].hi; }
            sum_low+=d5b_min_sq(left,right);
        }
        if(sum_low>5*high+20*cap) return 0;
        const D5BInt min_pair=d5b_down(sum_low-5*high-18*cap,2);
        D5BInt required=d5b_down(sum_low-5*high,20);
        for(int i=1;i<5;++i) for(int j=0;j<i;++j) {
            D5BInt lower[4],upper[4],mn=0,mx=0;
            for(int k=0;k<4;++k) {
                lower[k]=d5b_star_product(q[i][k],q[j][k],0); mn+=lower[k];
                upper[k]=d5b_star_product(q[i][k],q[j][k],1); mx+=upper[k];
            }
            if(mn>cap || mx<min_pair) return 0;
            required=d5b_max(required,mn);
            for(int k=0;k<4;++k) {
                const D5BInt top=cap-mn+lower[k],neg=mx-upper[k]-min_pair;
                const D5BStarRange ni={-q[i][k].hi,-q[i][k].lo},nj={-q[j][k].hi,-q[j][k].lo};
                if(!d5b_star_halfspace(&q[i][k],q[j][k],top) ||
                   !d5b_star_halfspace(&q[j][k],q[i][k],top) ||
                   !d5b_star_halfspace(&q[i][k],nj,neg) ||
                   !d5b_star_halfspace(&q[j][k],ni,neg)) return 0;
            }
        }
        const D5BStarRange minus_r={-radius->hi,-radius->lo},minus_a={-a->hi,-a->lo};
        if(!d5b_star_halfspace(a,minus_r,-required) ||
           !d5b_star_halfspace(radius,minus_a,-required)) return 0;
    }
    for(int i=0;i<5;++i) {
        const int base=5*rows[i];
        b->lo[base]=height.lo; b->hi[base]=height.hi;
        for(int k=0;k<4;++k) { b->lo[base+k+1]=q[i][k].lo; b->hi[base+k+1]=q[i][k].hi; }
    }
    d5b_replacement_bounds(b);
    return 1;
}
/* The cycle exclusion is monotone in pole height. Each entry is checked
   at its left endpoint by the same integer cover used in the original chart. */
static const int d5b_panel_q[25]={476,457,437,418,398,378,359,339,319,300,280,260,240,
                                 220,201,181,161,141,121,102,82,62,42,22,1};
static inline int d5b_panel_law(void) {
    for(int i=0;i<25;++i) {
        int cells=0;
        if(!d5b_cycle_threshold(4880+5*i,d5b_panel_q[i],&cells,32000)) return 0;
    }
    return 1;
}
/* For a subset S of the five tangent neighbors and an omitted neighbor
   v, Cauchy bounds |v . sum(S)| by r*||sum(S)||. An upper bound on
   v . sum(S) that is already negative gives a lower bound on ||sum(S)||.
   Two independent upper bounds come from the coordinates and pair products. */
static inline int d5b_subset_norms(const D5BBox *b) {
    const int rows[5]={1,2,3,4,40},r=b->hi[6];
    if(r<=0) return 0;
    const D5BInt norm=d5b_square(D5B_SCALE)-d5b_square(b->lo[5]);
    const D5BInt cap=d5s_product(b->lo[6],r,b->lo[11],b->hi[11],1);
    D5BInt gram[5][5];
    for(int i=0;i<5;++i) {
        gram[i][i]=norm;
        for(int j=0;j<i;++j) {
            D5BInt dot=0,distance=0;
            for(int k=1;k<=4;++k) {
                const int a=5*rows[i]+k,z=5*rows[j]+k;
                dot+=d5s_product(b->lo[a],b->hi[a],b->lo[z],b->hi[z],1);
                distance+=d5b_min_sq(b->lo[a]-b->hi[z],b->hi[a]-b->lo[z]);
            }
            gram[i][j]=gram[j][i]=d5b_min(cap,d5b_min(dot,norm-d5b_down(distance,2)));
        }
    }
    for(unsigned mask=3;mask<32;++mask) {
        if(!(mask&(mask-1))) continue;
        D5BInt upper=0,from_coordinates=0,products[5]={0};
        int left[4]={0},right[4]={0};
        for(unsigned i=0;i<5;++i) if(mask&(1u<<i)) {
            for(unsigned j=0;j<5;++j) products[j]+=gram[i][j];
            for(int k=0;k<4;++k) {
                left[k]+=b->lo[5*rows[i]+1+k]; right[k]+=b->hi[5*rows[i]+1+k];
            }
        }
        for(unsigned j=0;j<5;++j) if(mask&(1u<<j)) upper+=products[j];
        for(int k=0;k<4;++k) from_coordinates+=d5b_max_sq(left[k],right[k]);
        upper=d5b_min(upper,from_coordinates);
        if(upper<0) return 0;
        for(unsigned j=0;j<5;++j) if(!(mask&(1u<<j)) && products[j]<0 &&
            d5b_square(d5b_down(-products[j],r))>upper) return 0;
    }
    return 1;
}
static inline int d5b_panel_bounds(D5BBox *b) {
    const int rows[5]={1,2,3,4,40},lo=b->lo[5],width=b->hi[5]-lo;
    const int pieces=width>=8?8:1;
    D5BBox hull;
    int kept=0;
    if(width<0) return 0;
    for(int j=0;j<pieces;++j) {
        D5BBox part=*b;
        const int l=lo+j*width/pieces,h=lo+(j+1)*width/pieces;
        for(int k=0;k<5;++k) { part.lo[5*rows[k]]=l; part.hi[5*rows[k]]=h; }
        const int scale=(int)((D5BInt)l*10000/D5B_SCALE);
        if(scale>=4880 && scale<=5000) {
            const int q=d5b_panel_q[(scale-4880)/5];
            const int r=(int)d5b_min(part.hi[6],d5b_ceil_root(d5b_square(D5B_SCALE)-d5b_square(l)));
            part.lo[11]=(int)d5b_max(part.lo[11],-d5b_up((D5BInt)r*q,D5B_CYCLE_GRID));
        }
        if(!d5b_coupled_bounds(&part) || d5b_contract(&part,41) || !d5b_subset_norms(&part)) continue;
        if(!kept) hull=part;
        else for(unsigned k=0;k<D5B_COORDS;++k) {
            hull.lo[k]=(int)d5b_min(hull.lo[k],part.lo[k]);
            hull.hi[k]=(int)d5b_max(hull.hi[k],part.hi[k]);
        }
        ++kept;
    }
    if(kept) *b=hull;
    return kept!=0;
}
static inline int d5b_wedge_geometry(const D5BBox *b,unsigned n) {
    const D5BInt u=D5B_SCALE,unit=u*u,s2=d5b_square(b->lo[5]),t=d5b_wedge_upper(b);
    if(D5B_CYCLE_DEN*t<=D5B_CYCLE_FLOOR*unit) return D5B_HEIGHT;
    if(10000*(D5BInt)b->hi[5]<=4748*u) {
        for(size_t i=0;i<sizeof(d5b_wedge_slices)/sizeof(d5b_wedge_slices[0]);++i) {
            const D5BWedgeSlice *s=&d5b_wedge_slices[i];
            if((s->energy.low==4711 || 10000*(D5BInt)b->lo[5]>=s->energy.low*u) &&
               10000*(D5BInt)b->hi[5]<=s->high*u &&
               10000*(4*t+unit-5*s2)<=4*(D5BInt)s->width*unit) return D5B_HEIGHT;
        }
    }
    if(4*t+unit<=5*s2 || 3*d5b_square(b->hi[12])<2*unit) return D5B_HEIGHT;
    /* c >= -1/4 and c <= s/(1+s). Here x_21 = sqrt(1-s^2)*c. */
    if(4*(D5BInt)b->hi[11]+b->hi[6]<0 ||
       (D5BInt)b->lo[11]*(u+b->hi[5])>(D5BInt)b->hi[5]*b->hi[6]) return D5B_HEIGHT;
    if(t<s2) {
        for(int j=3;j<=4;++j) if((D5BInt)b->hi[6*j]*b->hi[6]<s2-t) return D5B_HEIGHT;
    }
    const unsigned anchors[5]={1,2,3,4,n-1};
    if(t<s2) for(unsigned i=1;i<5;++i) for(unsigned j=1;j<=i;++j) {
        const D5BInt l=b->lo[5*anchors[i]+j];
        const D5BInt product=l*(l<0?b->hi[6*j]:b->lo[6*j]);
        if(product>t-s2) return D5B_PAIR;
    }
    D5BInt sum_upper=0;
    for(unsigned i=1;i<5;++i) for(unsigned j=0;j<i;++j) {
        const unsigned a=5*anchors[i],d=5*anchors[j];
        D5BInt lower=s2,upper=d5b_square(b->hi[5]);
        for(unsigned k=1;k<5;++k) {
            const D5BInt l=b->lo[a+k],h=b->hi[a+k],v=b->lo[d+k],w=b->hi[d+k];
            lower+=d5b_min(d5b_min(l*v,l*w),d5b_min(h*v,h*w));
            upper+=d5b_max(d5b_max(l*v,l*w),d5b_max(h*v,h*w));
        }
        if(lower>t) return D5B_PAIR;
        sum_upper+=d5b_min(t,upper);
    }
    D5BInt residual=0;
    for(int k=1;k<5;++k) {
        int lo=0,hi=0;
        for(unsigned j=0;j<5;++j) {
            lo+=b->lo[5*anchors[j]+k]; hi+=b->hi[5*anchors[j]+k];
        }
        residual+=d5b_min_sq(lo,hi);
    }
    if(25*s2+residual>5*unit+2*sum_upper) return D5B_PAIR;
    /* Choose the third and fourth tangent anchors by greatest remaining
       residual. Swapping the wedge endpoints leaves both spans unchanged. */
    for(unsigned j=3;j<=4;++j) for(unsigned i=j+1;i<=5;++i) {
        const unsigned a=5*anchors[i-1];
        D5BInt tail=0;
        for(unsigned k=j;k<5;++k) tail+=d5b_min_sq(b->lo[a+k],b->hi[a+k]);
        if(tail>d5b_square(b->hi[6*j])) return D5B_GREEDY;
    }
    const D5BInt a=b->lo[6]-b->hi[11],z=b->hi[6]-b->lo[11];
    const D5BInt l=b->lo[16],r=b->hi[16],v=b->lo[17];
    const D5BInt left=d5b_max(d5b_max(a*l,a*r),d5b_max(z*l,z*r));
    const D5BInt right=d5b_min((D5BInt)b->lo[12]*v,(D5BInt)b->hi[12]*v);
    if(left<right) return D5B_ORDER;
    if(!d5b_star_height_cover(b)) return D5B_PAIR;
    return D5B_OPEN;
}
/* A nonbipartite triangle-free 16-vertex component of minimum degree
   five has a shortest odd cycle of length five. A closed five-walk in
   the possible-edge graph is necessary, even if extra edges remain. */
static inline int d5b_possible_five_walk(const uint64_t neighbors[D5B_MAX],uint64_t reach,unsigned n) {
    for(unsigned i=0;i<n;++i) if(reach&(UINT64_C(1)<<i)) {
        uint64_t walk=neighbors[i]&reach;
        for(int step=1;step<5;++step) {
            uint64_t next=0;
            for(unsigned j=0;j<n;++j) if(walk&(UINT64_C(1)<<j)) next|=neighbors[j];
            walk=next&reach;
        }
        if(walk&(UINT64_C(1)<<i)) return 1;
    }
    return 0;
}
static inline int d5b_closest_core(const D5BBox *b,unsigned n) {
    uint64_t neighbors[D5B_MAX]={0},active=(UINT64_C(1)<<n)-1;
    const D5BInt u=D5B_SCALE,low=u*b->lo[5],high=u*b->hi[5];
    int upper[D5B_MAX][D5B_MAX]={{0}},row_low[D5B_MAX];
    const int wedge=b->contact==D5B_WEDGE_CHART;
    const D5BInt t=wedge?d5b_wedge_upper(b):high;
    const uint64_t anchors=31 | (UINT64_C(1)<<(n-1));
    uint64_t pole_neighbors=anchors^UINT64_C(1),blocked=0;
    if(wedge) {
        int forced=5;
        for(unsigned j=5;j<n-1;++j) if(b->lo[5*j]>=b->hi[5]) {
            pole_neighbors|=UINT64_C(1)<<j; ++forced;
        }
        if(forced>d5b_tangent_degree_limit(b->lo[5],t)) return 0;
    }
    for(unsigned i=0;i<n;++i) row_low[i]=(int)(1524*u/10000);
    for(unsigned i=1;i<n;++i) for(unsigned j=0;j<i;++j) {
        D5BInt lo=0,hi=0;
        for(unsigned k=0;k<5;++k) {
            const D5BInt a=b->lo[5*i+k],z=b->hi[5*i+k],c=b->lo[5*j+k],d=b->hi[5*j+k];
            lo+=d5b_min(d5b_min(a*c,a*d),d5b_min(z*c,z*d));
            hi+=d5b_max(d5b_max(a*c,a*d),d5b_max(z*c,z*d));
        }
        if(lo>high) return 0;
        if(wedge && j && lo>t) {
            if(pole_neighbors&(UINT64_C(1)<<i)) blocked|=UINT64_C(1)<<j;
            if(pole_neighbors&(UINT64_C(1)<<j)) blocked|=UINT64_C(1)<<i;
        }
        const int lower=(int)d5b_down(lo,u);
        row_low[i]=(int)d5b_max(row_low[i],lower); row_low[j]=(int)d5b_max(row_low[j],lower);
        upper[i][j]=upper[j][i]=(int)d5b_min(b->hi[5],d5b_up(hi,u));
        if(hi>=low) { neighbors[i]|=UINT64_C(1)<<j; neighbors[j]|=UINT64_C(1)<<i; }
    }
    for(unsigned i=0;i<n;++i) {
        int highest=-D5B_SCALE;
        for(unsigned j=0;j<n;++j) if(i!=j) highest=(int)d5b_max(highest,upper[i][j]);
        if(highest<row_low[i] || !d5b_nearest_row(b,n,i,upper[i],row_low[i],highest)) return 0;
    }
    int min_order=11;
    if(wedge) {
        if(t<low) min_order=14;
        if(t<d5b_square(b->lo[5])) {
            min_order=16;
            if(pole_neighbors!=(anchors^UINT64_C(1))) return 0;
            blocked|=((UINT64_C(1)<<n)-2)&~pole_neighbors;
        }
        if(blocked&pole_neighbors) return 0;
        neighbors[0]&=~blocked;
        for(unsigned j=1;j<n;++j) {
            if(blocked&(UINT64_C(1)<<j)) neighbors[j]&=~UINT64_C(1);
            if((D5BInt)b->lo[5*j]*u<=t) continue;
            neighbors[j]&=~pole_neighbors;
            for(unsigned i=1;i<n;++i) if(pole_neighbors&(UINT64_C(1)<<i))
                neighbors[i]&=~(UINT64_C(1)<<j);
        }
        const D5BInt grid=10000,unit=u*u;
        for(size_t k=0;k<sizeof(d5b_wedge_bands)/sizeof(d5b_wedge_bands[0]);++k) {
            const D5BWedgeBand *w=&d5b_wedge_bands[k];
            if((w->s_lo<=4711 || grid*b->lo[5]>=w->s_lo*u) && grid*b->hi[5]<=w->s_hi*u &&
               grid*t<=w->t_hi*unit && w->order>min_order) min_order=w->order;
        }
    }
    for(;;) {
        uint64_t next=active;
        for(unsigned i=0;i<n;++i) if(active&(UINT64_C(1)<<i)) {
            uint64_t x=neighbors[i]&active;
            for(int j=0;j<4 && x;++j) x&=x-1;
            if(!x) next&=~(UINT64_C(1)<<i);
        }
        if((next&anchors)!=anchors) return 0;
        if(next==active) break;
        active=next;
    }
    uint64_t reach=1;
    for(;;) {
        uint64_t next=reach;
        for(unsigned i=0;i<n;++i) if(reach&(UINT64_C(1)<<i)) next|=neighbors[i]&active;
        if(next==reach) break;
        reach=next;
    }
    if((reach&anchors)!=anchors) return 0;
    if(wedge && t<d5b_square(b->lo[5])) {
        uint64_t rest=reach;
        for(int j=0;j<17 && rest;++j) rest&=rest-1;
        if(!rest && !d5b_possible_five_walk(neighbors,reach,n)) return 0;
    }
    for(int j=1;j<min_order && reach;++j) reach&=reach-1;
    return reach!=0;
}
static inline int d5b_special(const D5BBox *b,unsigned n,const D5BLaws *laws) {
    const D5BInt u=D5B_SCALE, unit=u*u;
    if(n>=40) for(unsigned j=0;j<5;++j) {
        unsigned positive=0,negative=0;
        for(unsigned i=0;i<n && (positive<n-39 || negative<n-39);++i) {
            positive+=10000*(D5BInt)b->hi[5*i+j]>1524*u;
            negative+=-10000*(D5BInt)b->lo[5*i+j]>1524*u;
        }
        if(positive<n-39 || negative<n-39) return D5B_COUNT;
    }
    if(b->contact>=D5B_CLOSEST_CHART) {
        if(10000*(D5BInt)b->hi[5]<=4711*u) return D5B_HEIGHT;
        if(b->contact==D5B_WEDGE_CHART) {
            int why=d5b_wedge_geometry(b,n);
            if(why) return why;
        }
        if(!d5b_closest_core(b,n)) return D5B_COUNT;
    }
    /* Negative-pole chart only. */
    if(n==41 && !b->contact && (int)n>laws->pole_plane_limit && b->hi[12]<=(u*laws->tubes[0].bound.height+999)/1000)
        return D5B_TUBE2;
    for(int t=0;t<D5B_TUBES;++t) {
        int d=laws->tubes[t].dimension; const D5BSlab *law=&laws->tubes[t].bound;
        int radius=(int)((u*law->height+999)/1000);
        if(d>=d5b_first_greedy(b->contact) && b->hi[6*d]<=radius && (int)n>d5b_weighted_limit(law,(unsigned)d))
            return d==2?D5B_TUBE2:D5B_TUBE3;
    }
    if(b->contact==D5B_NEAR_CHART) {
        if(b->lo[10]>b->hi[5]) return D5B_ORDER;
        /* The first neighbor is (a,sqrt(1-a^2),0,...). All four factors
           are nonnegative in this chart. Separation also supplies the upper dot bound. */
        const D5BInt possible=(D5BInt)b->hi[5]*b->hi[10]+(D5BInt)b->hi[6]*b->hi[11];
        if(10000*possible<2727*unit) return D5B_PAIR;
        unsigned count=0;
        for(unsigned i=1;i<n;++i) if((D5BInt)1000*b->hi[5*i]>=399*u) ++count;
        if(count<10) return D5B_COUNT;
    }
    if(n==41 && !b->contact && 4*d5b_min_sq(b->lo[5],b->hi[5])>3*unit) return D5B_HEIGHT;
    if(n==41) {
        int possible=0, deep=0;
        const int threshold=-2049*(D5B_SCALE/4096);
        for(unsigned i=1;i<n;++i) {
            const int l=b->lo[5*i],h=b->hi[5*i];
            if(l<=threshold && (h>=0 || 4*d5b_square(h)<=3*unit)) ++possible;
            if(h<threshold) ++deep;
        }
        if((!b->contact && possible<2) || deep>15) return D5B_COUNT;
    }
    /* For each greedy span, 1 = prefix^2 + tail^2 and tail <= pivot.
       The unrestricted suffix rows all use the same broad root intervals;
       skip spans whose pivot cap already contains the whole unit sphere. */
    for(unsigned j=(unsigned)d5b_first_greedy(b->contact);j<5;++j) {
        const D5BInt needed=unit-d5b_square(b->hi[6*j]);
        if(needed<=0) continue;
        for(unsigned i=j+1;i<n;++i) {
            D5BInt maximum=0;
            for(unsigned k=0;k<j && maximum<needed;++k)
                maximum+=d5b_max_sq(b->lo[5*i+k],b->hi[5*i+k]);
            if(maximum<needed) return D5B_GREEDY;
        }
    }
    for(unsigned i=6;i<n;++i) if(b->lo[5*(i-1)]>b->hi[5*i]) return D5B_ORDER;
    for(int j=0;j<D5B_SLABS;++j) {
        const D5BSlab slab=laws->slabs[j];
        const D5BInt bound=(u*slab.height+999)/1000;
        if(b->contact<D5B_CLOSEST_CHART && (D5BInt)b->hi[24]<=bound && (int)n>d5b_weighted_limit(&slab,4)) return D5B_SLAB;
        for(int a=0;a<5;++a) {
            int inside=0; unsigned zeros=0;
            for(unsigned i=0;i<n;++i) {
                const unsigned v=5*i+(unsigned)a;
                if(-(D5BInt)b->lo[v]<=bound && (D5BInt)b->hi[v]<=bound) {
                    ++inside;
                    if(!b->lo[v] && !b->hi[v]) ++zeros;
                }
            }
            if(inside>d5b_weighted_limit(&slab,zeros)) return D5B_SLAB;
        }
    }
    return D5B_OPEN;
}
static inline int d5b_geometry(const D5BBox *b,unsigned n) {
    const D5BInt unit=(D5BInt)D5B_SCALE*D5B_SCALE;
    for(unsigned i=1;i<n;++i) {
        D5BInt lo=0,hi=0;
        for(int j=4;j>=0;--j) {
            unsigned v=5*i+(unsigned)j;
            lo+=d5b_min_sq(b->lo[v],b->hi[v]); hi+=d5b_max_sq(b->lo[v],b->hi[v]);
            if(j>=d5b_first_greedy(b->contact) && i>(unsigned)j && lo>d5b_square(b->hi[6*j])) return D5B_GREEDY;
        }
        if(lo>unit || hi<unit) return D5B_NORM;
    }
    for(unsigned i=1;i<n;++i) for(unsigned k=0;k<i;++k) {
        D5BInt dot=0,dist=0;
        for(unsigned j=0;j<5;++j) {
            D5BInt a=b->lo[5*i+j],b1=b->hi[5*i+j],c=b->lo[5*k+j],d=b->hi[5*k+j];
            dot+=d5b_min(d5b_min(a*c,a*d),d5b_min(b1*c,b1*d));
            dist+=d5b_max(d5b_square(a-d),d5b_square(b1-c));
        }
        if(2*dot>unit || dist<unit) return D5B_PAIR;
    }
    return D5B_OPEN;
}
static inline int d5b_close(const D5BBox *b,unsigned n,const D5BLaws *laws) {
    D5BBox tight=*b;
    int why=d5b_contract(&tight,n);
    if(!why) why=d5b_special(&tight,n,laws);
    return why?why:d5b_geometry(&tight,n);
}
static inline int d5b_split(D5BState *s,const D5BBox *b,unsigned axis,int pivot) {
    if(axis>=5*s->points || pivot<=b->lo[axis] || pivot>=b->hi[axis] || s->tail>UINT32_MAX-2u ||
       !d5b_reserve(s,s->tail+2u)) return 0;
    for(unsigned side=0;side<2;++side) {
        D5BNode *v=&s->nodes[s->tail++];
        v->parent=s->head; v->axis=(uint8_t)axis; v->right=(uint8_t)side; v->cut=pivot;
    }
    ++s->head; return 1;
}
/* Carry the identical leaf to the next generation. Its parent has
   already been consumed, so the existing path stays immutable. */
static inline int d5b_keep(D5BState *s) {
    if(s->head==s->tail || s->tail==UINT32_MAX || !d5b_reserve(s,s->tail+1u)) return 0;
    if(s->head) s->nodes[s->tail]=s->nodes[s->head];
    else {
        const D5BNode root={0,D5B_SCALE,0,0};
        s->nodes[s->tail]=root;
    }
    ++s->tail; ++s->head; return 1;
}
static inline int d5b_parkable(const D5BBox *b,unsigned n) {
    for(unsigned j=0;j<5*n;++j) if(b->hi[j]-b->lo[j]>1) return 0;
    return 1;
}
static inline int d5b_domain(D5BState *s,unsigned axis,int lo,int hi) {
    if(axis>=5*s->points || lo< -D5B_SCALE || hi>D5B_SCALE || lo>hi ||
       lo<s->root.lo[axis] || hi>s->root.hi[axis]) return 0;
    s->root.lo[axis]=lo; s->root.hi[axis]=hi; ++s->restrictions; return 1;
}
static inline int d5b_u32(D5BInput *f,uint32_t *out) {
    if(f->left<4) return 0;
    *out=(uint32_t)f->p[0]|((uint32_t)f->p[1]<<8)|((uint32_t)f->p[2]<<16)|((uint32_t)f->p[3]<<24);
    f->p+=4; f->left-=4; return 1;
}
/* No live node can parent another live node. A stable compaction therefore
   preserves every ancestral cut of every retained real box. */
static inline void d5b_compact_frontier(D5BState *s,const unsigned char *marks) {
    uint32_t kept=s->head;
    for(uint32_t i=s->head;i<s->tail;++i) {
        const uint32_t bit=i-s->head;
        if((marks[bit/8]>>(bit%8))&1) ++s->closed;
        else { if(kept!=i) s->nodes[kept]=s->nodes[i]; ++kept; }
    }
    s->tail=kept;
}
/* A checked three-point certificate excludes *every* 41-point code with
   maximum cosine at most h/2^20. The original root remains the full chart.
   The record is forward-only so all older midpoint splits replay identically. */
/* 0 means the strict height theorem removes the whole parent. -1 means
   the closed upper slice contradicts a second, geometric constraint. */
static inline int d5b_above_coupled(D5BBox *b,int h) {
    const int rows[5]={1,2,3,4,40};
    for(int j=0;j<5;++j) {
        const int k=5*rows[j];
        if(b->hi[k]<=h) return 0;
        b->lo[k]=(int)d5b_max(b->lo[k],h);
    }
    if(!d5b_coupled_bounds(b) || d5b_contract(b,41)) return -1;
    return 1;
}
static inline int d5b_apply_height(D5BState *s,const D5BLaws *laws,uint32_t h) {
    if(s->points!=41 || s->root.contact<D5B_CLOSEST_CHART || !h ||
       h>D5B_SCALE/2u || (int)h<=s->height_floor || (int)h>laws->verified_height) return 0;
    const unsigned anchors[5]={1,2,3,4,s->points-1};
    uint32_t kept=s->head;
    for(uint32_t i=s->head;i<s->tail;++i) {
        D5BBox box; d5b_box(s,i,&box);
        int possible=1;
        for(unsigned j=0;j<5;++j) if(box.hi[5*anchors[j]]<=(int)h) possible=0;
        if(possible && s->coupled) possible=d5b_above_coupled(&box,(int)h)>0;
        if(!possible) ++s->closed;
        else { if(kept!=i) s->nodes[kept]=s->nodes[i]; ++kept; }
    }
    s->tail=kept; s->height_floor=(int)h;
    return 1;
}
/* Forward-only chart laws retain the unrestricted original domain and
   prune only empty closed intervals. A tie is always retained. */
static inline void d5b_prune_empty_heights(D5BState *s) {
    uint32_t kept=s->head;
    for(uint32_t i=s->head;i<s->tail;++i) {
        D5BBox b; d5b_box(s,i,&b);
        int empty=0;
        for(int j=5;j<41;++j) if(b.lo[5*j]>b.hi[5*j]) empty=1;
        if(empty) ++s->closed;
        else { if(i!=kept) s->nodes[kept]=s->nodes[i]; ++kept; }
    }
    s->tail=kept;
}
static inline int d5b_apply_replacement(D5BState *s) {
    if(s->points!=41 || s->root.contact<D5B_CLOSEST_CHART || s->replacement) return 0;
    s->replacement=1; d5b_prune_empty_heights(s); return 1;
}
static inline int d5b_apply_orders(D5BState *s) {
    if(!s->replacement || s->cap_orders || s->points!=41 || s->root.contact<D5B_CLOSEST_CHART) return 0;
    d5b_order_table(s); s->cap_orders=1; d5b_prune_empty_heights(s); return 1;
}
static inline int d5b_apply_coupling(D5BState *s) {
    if(!s->cap_orders || s->coupled || s->points!=41 || s->root.contact!=D5B_WEDGE_CHART) return 0;
    s->coupled=1; d5b_prune_empty_heights(s); return 1;
}
static inline int d5b_apply_panels(D5BState *s) {
    if(!s->coupled || s->panels || (D5BInt)s->height_floor*10000<4880*(D5BInt)D5B_SCALE ||
       !d5b_panel_law()) return 0;
    s->panels=1; d5b_prune_empty_heights(s); return 1;
}
/* Flipping the sign of every vector in a set changes only its cut.
   No lexicographic minimum can have more positive than negative contacts
   across a cut that contains no dot strictly below -s. */
static inline int d5b_switching_cut(const uint64_t strict[D5B_MAX],const uint64_t tied[D5B_MAX],
                                   const uint64_t positive[D5B_MAX],unsigned n) {
    const uint64_t all=(UINT64_C(1)<<n)-1;
    uint64_t left=all;
    while(left) {
        uint64_t component=left&(UINT64_C(0)-left),front=component;
        while(front) {
            uint64_t next=0;
            for(unsigned i=0;i<n;++i) if(front&(UINT64_C(1)<<i)) next|=strict[i];
            front=next&~component; component|=front;
        }
        if(component==all) return 0;
        int plus=0,minus=0;
        for(unsigned i=0;i<n;++i) if(component&(UINT64_C(1)<<i)) {
            uint64_t p=positive[i]&~component,m=tied[i]&~component;
            while(p) { p&=p-1; ++plus; }
            while(m) { m&=m-1; ++minus; }
        }
        if(plus>minus) return 1;
        left&=~component;
    }
    return 0;
}
static inline int d5b_signed_family(const D5BBox *b,unsigned n) {
    const D5BInt low=(D5BInt)b->lo[5]*D5B_SCALE,high=(D5BInt)b->hi[5]*D5B_SCALE;
    uint64_t strict[D5B_MAX]={0},tied[D5B_MAX]={0},positive[D5B_MAX]={0};
    for(unsigned i=1;i<n;++i) for(unsigned j=0;j<i;++j) {
        D5BInt l=0,h=0;
        for(unsigned k=0;k<5;++k) {
            const unsigned a=5*i+k,z=5*j+k;
            l+=d5s_product(b->lo[a],b->hi[a],b->lo[z],b->hi[z],0);
            h+=d5s_product(b->lo[a],b->hi[a],b->lo[z],b->hi[z],1);
        }
        const uint64_t vi=UINT64_C(1)<<i,vj=UINT64_C(1)<<j;
        if(l< -low) { strict[i]|=vj; strict[j]|=vi; }
        if(l<=-low && h>=-high) { tied[i]|=vj; tied[j]|=vi; }
        if(l>=high || (!j && (i<=4 || i+1==n))) { positive[i]|=vj; positive[j]|=vi; }
    }
    return d5b_switching_cut(strict,tied,positive,n);
}
/* Integer support of a prescribed direction after deleting any one of
   the six known incident centers. Equality must still cover the direction. */
static inline int d5b_uncovered_direction(const D5BBox *b,unsigned n,int j,int a,int k,int c) {
    const D5BInt threshold=d5b_square(b->lo[5])*(a*a+c*c);
    int seen=0;
    for(unsigned i=0;i<n;++i) {
        const int v=5*(int)i+j,w=5*(int)i+k;
        const D5BInt upper=(D5BInt)a*(a<0?b->lo[v]:b->hi[v])+(D5BInt)c*(c<0?b->lo[w]:b->hi[w]);
        if(upper<0 || d5b_square(upper)<threshold) continue;
        if((i>4 && i+1<n) || seen) return 0;
        seen=1;
    }
    return 1;
}
static inline int d5b_replacement_family(const D5BBox *b,unsigned n) {
    for(int j=0;j<5;++j) for(int sign=-1;sign<=1;sign+=2) {
        if(d5b_uncovered_direction(b,n,j,sign,j,0)) return D5B_COUNT;
        for(int k=0;k<j;++k) for(int other=-1;other<=1;other+=2) {
            if(d5b_uncovered_direction(b,n,j,sign,k,other) ||
               d5b_uncovered_direction(b,n,j,3*sign,k,4*other) ||
               d5b_uncovered_direction(b,n,j,4*sign,k,3*other)) return D5B_COUNT;
        }
    }
    if(d5b_signed_family(b,n)) return D5B_COUNT;
    unsigned budget=4096;
    return d5b_star_height_budget(b,30,&budget,1)?D5B_OPEN:D5B_PAIR;
}
static inline int d5b_check_mark_range(const D5BState *s,const D5BLaws *laws,const unsigned char *marks,
                                       uint32_t first,uint32_t last,int deep) {
    for(uint32_t i=first;i<last;++i) if((marks[i/8]>>(i%8))&1) {
        D5BBox box; d5b_box(s,s->head+i,&box);
        if(d5b_close(&box,s->points,laws)) continue;
        if(!deep) return 0;
        if(d5b_contract(&box,s->points)) continue;
        if(deep==2) { if(!d5b_replacement_family(&box,s->points)) return 0; }
        else if(d5b_deep_star(&box)) return 0;
    }
    return 1;
}
typedef int (*D5BCheckMarks)(const D5BState *,const D5BLaws *,const unsigned char *,uint32_t,int);
static inline int d5b_filter_record(D5BState *s,const D5BLaws *laws,D5BInput *f,D5BCheckMarks check,int deep) {
    uint32_t count;
    if(!d5b_u32(f,&count) || !count || count!=s->tail-s->head) return 0;
    const size_t bytes=(size_t)(count/8)+(count%8!=0);
    if(f->left<bytes || (count%8 && (f->p[bytes-1]>>(count%8))!=0)) return 0;
    if(check?!check(s,laws,f->p,count,deep):!d5b_check_mark_range(s,laws,f->p,0,count,deep)) return 0;
    d5b_compact_frontier(s,f->p);
    f->p+=bytes; f->left-=bytes; return 1;
}
static inline int d5b_replay_ops(D5BState *s,const D5BLaws *laws,D5BInput f,D5BCheckMarks check) {
    while(f.left) {
        unsigned op=*f.p++; --f.left;
        if(op=='E') return f.left==0;
        if(s->head==s->tail) return 0;
        if(op=='J') { if(!d5b_apply_panels(s)) return 0; continue; }
        if(op=='G') { if(!d5b_apply_coupling(s)) return 0; continue; }
        if(op=='A') { if(!d5b_apply_orders(s)) return 0; continue; }
        if(op=='V') { if(!d5b_apply_replacement(s)) return 0; continue; }
        if(op=='H') {
            uint32_t height;
            if(!d5b_u32(&f,&height) || !d5b_apply_height(s,laws,height)) return 0;
            continue;
        }
        if(op=='F' || op=='X' || op=='Y') {
            const int deep=op=='Y'?2:(op=='X');
            if(deep==2 && !s->replacement) return 0;
            if((deep && (s->root.contact!=D5B_WEDGE_CHART || s->points!=41)) ||
               !d5b_filter_record(s,laws,&f,check,deep)) return 0;
            continue;
        }
        if(op=='K') { if(!d5b_keep(s)) return 0; continue; }
        D5BBox box; d5b_box(s,s->head,&box);
        int why=d5b_contract(&box,s->points);
        if(why && op!='C') return 0;
        if(op=='S' || op=='T') {
            if(!f.left) return 0;
            unsigned axis=*f.p++; --f.left;
            if(axis>=5*s->points) return 0;
            int cut=box.lo[axis]+(box.hi[axis]-box.lo[axis])/2;
            if(op=='T') {
                uint32_t value;
                if(!d5b_u32(&f,&value) || value>2u*D5B_SCALE) return 0;
                cut=(int)value-D5B_SCALE;
            }
            if(!d5b_split(s,&box,axis,cut)) return 0;
        } else if(op=='C') {
            if(!why && !d5b_special(&box,s->points,laws) && !d5b_geometry(&box,s->points)) return 0;
            ++s->head; ++s->closed;
        } else if(op=='U' && d5b_parkable(&box,s->points)) { ++s->head; ++s->parked; }
        else return 0;
    }
    return 0;
}
static inline int d5b_replay_marks(D5BState *s,const D5BLaws *laws,const unsigned char *data,size_t size,D5BCheckMarks check) {
    if(size<7) return 0;
    const int contact=!memcmp(data,"D5W1",4)?D5B_WEDGE_CHART:!memcmp(data,"D5N1",4)?D5B_CLOSEST_CHART:(!memcmp(data,"D5A1",4)?D5B_NEAR_CHART:D5B_NEGATIVE_CHART);
    if((!contact && memcmp(data,"D5B1",4)!=0) || !d5b_init_chart(s,data[4],contact)) return 0;
    D5BInput f={data+6,size-6};
    const unsigned count=data[5];
    int last=-1;
    for(unsigned i=0;i<count;++i) {
        uint32_t lo,hi;
        if(!f.left) return 0;
        unsigned axis=*f.p++; --f.left;
        if((int)axis<=last || !d5b_u32(&f,&lo) || !d5b_u32(&f,&hi) ||
           lo>2u*D5B_SCALE || hi>2u*D5B_SCALE ||
           !d5b_domain(s,axis,(int)lo-D5B_SCALE,(int)hi-D5B_SCALE)) return 0;
        last=(int)axis;
    }
    return d5b_replay_ops(s,laws,f,check);
}
static inline int d5b_replay(D5BState *s,const D5BLaws *laws,const unsigned char *data,size_t size) {
    return d5b_replay_marks(s,laws,data,size,NULL);
}
typedef struct {
    D5BBox domain;
    unsigned points, restrictions;
    uint64_t closed, active, parked, pieces;
} D5BReport;

/* The union of two boxes is the parent's entire continuous domain only when
   every unchanged interval agrees and the two other intervals share a cut. */
static inline int d5b_join_reports(D5BReport *parent,const D5BReport *a,const D5BReport *b) {
    if(a->points!=b->points || a->domain.contact!=b->domain.contact) return 0;
    *parent=*a;
    unsigned cuts=0;
    for(unsigned v=0;v<5*a->points;++v) {
        const int l=a->domain.lo[v],h=a->domain.hi[v],m=b->domain.lo[v],n=b->domain.hi[v];
        if(l==m && h==n) continue;
        if(++cuts>1 || l>=h || m>=n || (h!=m && n!=l)) return 0;
        parent->domain.lo[v]=(int)d5b_min(l,m); parent->domain.hi[v]=(int)d5b_max(h,n);
    }
    if(cuts!=1) return 0;
    D5BState base={0};
    if(!d5b_init_chart(&base,a->points,a->domain.contact)) return 0;
    parent->restrictions=0;
    for(unsigned v=0;v<5*a->points;++v)
        if(parent->domain.lo[v]!=base.root.lo[v] || parent->domain.hi[v]!=base.root.hi[v])
            ++parent->restrictions;
    free(base.nodes);
    parent->closed+=b->closed; parent->active+=b->active;
    parent->parked+=b->parked; parent->pieces+=b->pieces;
    return 1;
}
static inline int d5b_report_marks(D5BReport *out,const D5BLaws *laws,const unsigned char *data,size_t size,unsigned depth,D5BCheckMarks check) {
    if(size>=8 && memcmp(data,"D5J1",4)==0) {
        if(depth>=64) return 0;
        D5BInput cursor={data+4,size-4};
        uint32_t first;
        if(!d5b_u32(&cursor,&first) || first==0 || first>=cursor.left) return 0;
        D5BReport left,right;
        return d5b_report_marks(&left,laws,cursor.p,first,depth+1,check) &&
               d5b_report_marks(&right,laws,cursor.p+first,cursor.left-first,depth+1,check) &&
               d5b_join_reports(out,&left,&right);
    }
    D5BState s={0};
    int ok=d5b_replay_marks(&s,laws,data,size,check);
    if(ok) {
        out->domain=s.root; out->points=s.points; out->restrictions=s.restrictions;
        out->closed=s.closed; out->active=s.tail-s.head; out->parked=s.parked; out->pieces=1;
    }
    free(s.nodes); return ok;
}
static inline int d5b_report(D5BReport *out,const D5BLaws *laws,const unsigned char *data,size_t size,unsigned depth) {
    return d5b_report_marks(out,laws,data,size,depth,NULL);
}
/* The column scale is 1/2 on the first four axes and sqrt(2)/2 on the fifth.
   This realizes the 40 roots after a rotation of the first four coordinates. */
static inline int d5b_control_box(const D5BLaws *laws,D5BBox *out) {
    int rows[40][5]={{0}}, order[40], used[40]={0}, count=0;
    const int first[5][5]={{2,0,0,0,0},{0,2,0,0,0},{0,0,2,0,0},
                           {0,0,0,2,0},{1,1,0,0,1}};
    for(int a=0;a<5;++a) for(int b=0;b<a;++b)
        for(int sa=-1;sa<=1;sa+=2) for(int sb=-1;sb<=1;sb+=2) {
            int x[5]={0}; x[a]=sa; x[b]=sb;
            int *v=rows[count++];
            v[0]=x[0]+x[1]; v[1]=x[0]-x[1]; v[2]=x[2]+x[3]; v[3]=x[2]-x[3]; v[4]=x[4];
        }
    for(int i=0;i<5;++i) {
        int k=0;
        while(k<count && memcmp(rows[k],first[i],sizeof(rows[k]))!=0) ++k;
        if(k==count) return 0;
        order[i]=k; used[k]=1;
    }
    int filled=5;
    for(int height=-2;height<=2;++height) for(int i=0;i<count;++i)
        if(!used[i] && rows[i][0]==height) order[filled++]=i;
    if(filled!=40) return 0;
    D5BState state={0};
    if(!d5b_init(&state,40)) return 0;
    D5BBox box=state.root;
    free(state.nodes);
    const int s=D5B_SCALE, m=741455; /* floor(2^20/sqrt(2)) */
    if(2*d5b_square(m)>d5b_square(s) || 2*d5b_square(m+1)<=d5b_square(s)) return 0;
    for(int i=0;i<count;++i) {
        const int *p=rows[order[i]];
        for(int j=0;j<5;++j) {
            int lo=p[j]*s/2,hi=lo;
            if(j==4 && p[j]) { lo=p[j]>0?m:-m-1; hi=lo+1; }
            if(lo<box.lo[5*i+j] || hi>box.hi[5*i+j]) return 0;
            box.lo[5*i+j]=lo; box.hi[5*i+j]=hi;
        }
        for(int k=0;k<=i;++k) {
            const int *q=rows[order[k]];
            int dot=p[4]*q[4];
            for(int j=0;j<5;++j) dot+=p[j]*q[j];
            if((k==i && dot!=4) || (k!=i && dot>2)) return 0;
        }
    }
    if(d5b_close(&box,40,laws)) return 0;
    if(out) *out=box;
    memset(box.lo+195,0,5*sizeof(box.lo[0])); memset(box.hi+195,0,5*sizeof(box.hi[0]));
    return d5b_geometry(&box,40)==D5B_NORM;
}
/* Put the same forty D5 roots in the positive contact chart. The five
   columns have orthogonal integral numerators, so their projections are
   enclosed by integer square roots without constructing a floating frame. */
static inline int d5b_contact_control(const D5BLaws *laws,int chart) {
    if(chart<D5B_NEAR_CHART || chart>D5B_WEDGE_CHART) return 0;
    int axis[5][5]={{1,1,0,0,0},{1,-1,2,0,0},{1,-1,-1,3,0},
                         {1,-1,-1,-1,4},{1,-1,-1,-1,-1}};
    int fixed[5][5]={{1,1,0,0,0},{1,0,1,0,0},{1,0,0,1,0},
                           {1,0,0,0,1},{1,-1,0,0,0}};
    if(chart>=D5B_CLOSEST_CHART) {
        const int fifth[5]={0,1,1,0,0}; memcpy(fixed[4],fifth,sizeof(fifth));
        for(int a=0;a<5;++a) axis[4][a]=-axis[4][a];
    }
    int roots[40][5]={{0}},order[40],taken[40]={0},squared[5]={0},count=0;
    for(int j=0;j<5;++j) for(int k=0;k<=j;++k) {
        int dot=0; for(int a=0;a<5;++a) dot+=axis[j][a]*axis[k][a];
        if(k==j) squared[j]=2*dot; else if(dot) return 0;
    }
    for(int a=0;a<5;++a) for(int b=0;b<a;++b)
        for(int x=-1;x<=1;x+=2) for(int y=-1;y<=1;y+=2) {
            roots[count][a]=x; roots[count++][b]=y;
        }
    for(int i=0;i<5;++i) {
        int k=0; while(k<40 && memcmp(roots[k],fixed[i],sizeof(fixed[i]))) ++k;
        if(k==40) return 0;
        order[i]=k; taken[k]=1;
    }
    int filled=5;
    for(int v=-2;v<=2;++v) for(int k=0;k<40;++k)
        if(!taken[k] && roots[k][0]+roots[k][1]==v) order[filled++]=k;
    D5BState state={0};
    if(filled!=40 || !d5b_init_chart(&state,41,chart)) return 0;
    D5BBox box=state.root; free(state.nodes);
    int near=0;
    for(int i=0;i<40;++i) {
        const int *v=roots[order[i]];
        if(i && v[0]+v[1]==1) ++near;
        for(int j=0;j<5;++j) {
            int t=0; for(int a=0;a<5;++a) t+=v[a]*axis[j][a];
            const D5BInt numer=d5b_square((D5BInt)t*D5B_SCALE);
            const int l=d5b_sqrt_floor(numer/squared[j]);
            const int u=l+(d5b_square(l)*squared[j]<numer);
            const int low=t<0?-u:l, high=t<0?-l:u;
            if(low<box.lo[5*i+j] || high>box.hi[5*i+j]) return 0;
            box.lo[5*i+j]=low; box.hi[5*i+j]=high;
        }
        for(int k=0;k<=i;++k) {
            int dot=0; for(int j=0;j<5;++j) dot+=v[j]*roots[order[k]][j];
            if((k==i && dot!=2) || (k!=i && dot>1)) return 0;
        }
    }
    if(near!=12 || d5b_close(&box,40,laws)) return 0;
    if(chart==D5B_WEDGE_CHART) {
        D5BBox physical=box;
        for(int k=0;k<5;++k) {
            physical.lo[200+k]=box.lo[195+k]; physical.hi[200+k]=box.hi[195+k];
        }
        if(!d5b_coupled_bounds(&physical) || !d5b_panel_law() || !d5b_panel_bounds(&physical)) return 0;
        for(int k=1;k<=4;++k) physical.lo[200+k]=physical.hi[200+k]=0;
        if(d5b_coupled_bounds(&physical)) return 0;
        /* Two opposite rows sum to zero. A third row cannot have a
           strictly negative projection on both of them. */
        D5BBox omitted=state.root;
        omitted.lo[5]=omitted.hi[5]=0;
        omitted.lo[6]=omitted.hi[6]=D5B_SCALE;
        omitted.lo[11]=omitted.hi[11]=-D5B_SCALE;
        if(d5b_subset_norms(&omitted)) return 0;
    }
    if(chart>=D5B_CLOSEST_CHART) {
        D5BBox invalid=box;
        --invalid.hi[10]; --invalid.lo[10];
        if(d5b_close(&invalid,40,laws)!=D5B_ORDER) return 0;
        /* A pole with no possible contacts must be removed by peeling. */
        invalid=box; invalid.lo[5]=invalid.hi[5]=3*D5B_SCALE/4;
        if(d5b_closest_core(&invalid,40)) return 0;
    }
    return 1;
}
#endif
