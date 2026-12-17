#ifndef CNC_DIM5_CYCLE_TRIPLES_H
#define CNC_DIM5_CYCLE_TRIPLES_H
#include "Dim5BasisCertificate.h"

static inline int64_t d5p3_sqrt_up(int64_t z) {
    if (z <= 0) return 0;
    int64_t lo = 0, hi = INT64_C(3037000499);
    while (lo < hi) {
        int64_t mid = lo + (hi - lo) / 2;
        if (mid * mid >= z) hi = mid; else lo = mid + 1;
    }
    return lo;
}

/* Polarize the degree-two spherical harmonic at a cycle edge x,z.
   The cross inner product against yy' - I/5 is
   (x.z)((x.y)(z.y) - (x.z)/5), with its actual triple sign.
   See D5CycleTriples.md. All entries of the table are lower bounds on
   -sum_y (x.y)(z.y) over the p outside representatives. */
enum { G3_S=1000000, G3_MIN=675, G3_END=971 };
/* n=3 means all nineteen common compatible lines, with no removal.
   For odd n from 7 through 15 subtract the alternating internal rows. */
static inline int d5g3_table(int n,int *v) {
    if(!v || !(n&1) || (n!=3 && (n<7 || n>15)))return 0;
    const int S=G3_S,p=(41-n)/2,m=(n-3)/2;
    v[G3_END]=INT32_MAX;
    for(int a=G3_END-1;a>=G3_MIN;--a) {
        int64_t z=(int64_t)(a+1)*(a+1);
        int64_t q=d5b_up(z*(4*z-S),3*S);
        int64_t norm=S/2+d5b_up(3*z,10);
        int best=INT32_MIN;
        /* Outside lines, alternate compatible cycle rows, and the
           edge endpoints have weights 16, k, h respectively. */
        for(int k=0;k<=(m?16:0);++k)for(int h=0;h<=16;++h) {
            int w=16*p+k*m+2*h;
            int64_t e=(256*p+k*k*m+2*h*h)*(int64_t)S+2*h*h*q;
            int64_t rem=21*e-(int64_t)w*w*S;
            if(rem<0 || w<10*h)return 0;
            int64_t D=d5b_up(9*rem,105*256);
            if(D<0 || D>40000000 || norm>S)return 0;
            int64_t sr=d5p3_sqrt_up(D*norm);
            if(sr*sr<D*norm || (sr>0 && (sr-1)*(sr-1)>=D*norm))return 0;
            int64_t b=(int64_t)a*1000*(w-10*h)/80-sr;
            b-=(int64_t)m*k*S/64;
            if(b>best)best=(int)b;
        }
        v[a]=(int)d5b_min(v[a+1],best);
    }
    return 1;
}
#endif
