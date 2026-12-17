/* Exact component bounds for the projective quartic on S^4. ISO C11.
   The two endpoint bins are included. All finite lower and upper bounds
   below are rounded towards the safe side using integer arithmetic. */
#ifndef D5_EXCHANGE_FAMILIES_H
#define D5_EXCHANGE_FAMILIES_H
#ifndef D5F_ONLY_CYCLE_COVER
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef int (*D5fWsOffloadFn)(const void *);
typedef int (*D5fWsTryPushFn)(void *,int,const int *,const int *);
typedef int (*D5fWsRunFn)(void *,const int *,const int *,void *);
typedef void *(*D5fWsAllocFn)(const void *);
typedef void (*D5fWsMergeFn)(void *,void *,int);
typedef int (*D5fWsExecFn)(int,int,void *,int *,D5fWsRunFn,D5fWsAllocFn,D5fWsMergeFn);
typedef struct D5fGpuCoverIn {
    int n,B,goal,mean,sl,su,nhbox,natoms,nfixed;
    unsigned long long limit;
    const int *q,*coslo,*coshi;
    const int64_t *hbase,*htab;
    const int *lg;
    const int64_t *ct,*cf;
    const unsigned char *boxOk;
    const int64_t *specR;
    int64_t specNorm;
} D5fGpuCoverIn;
typedef struct D5fGpuCoverOut {
    unsigned long long seen,witness,empty;
    int dynPos,natoms;
    int bad[11],hi[11];
    char backend[64];
} D5fGpuCoverOut;
typedef int (*D5fGpuLeafFn)(void *,const int *,const int *);
typedef int (*D5fGpuHarvestFn)(void *,const int *,const int *,int,int *,const int64_t **,const int64_t **,const unsigned char **);
typedef int (*D5fGpuExecFn)(const D5fGpuCoverIn *,void *,D5fGpuLeafFn,D5fGpuHarvestFn,D5fGpuCoverOut *);
static D5fWsExecFn d5f_g_ws_exec=0;
static D5fWsOffloadFn d5f_g_ws_should=0;
static D5fWsOffloadFn d5f_g_ws_failed=0;
static D5fWsTryPushFn d5f_g_ws_push=0;
static D5fGpuExecFn d5f_g_gpu_exec=0;
/* Only the translation unit owning the parallel hooks exports them. */
#ifndef D5F_NO_REGISTRATION
void d5f_set_worksteal(D5fWsExecFn ex,D5fWsOffloadFn sh,D5fWsOffloadFn fa,D5fWsTryPushFn pu){
    d5f_g_ws_exec=ex;d5f_g_ws_should=sh;d5f_g_ws_failed=fa;d5f_g_ws_push=pu;
}
void d5f_set_gpu_cover(D5fGpuExecFn ex){d5f_g_gpu_exec=ex;}
#endif
#define D5F_HAS_THREADS 1
#else
#define D5F_HAS_THREADS 0
#endif

enum { d5f_scale=100000, d5f_inf=2000000000 };
static int64_t d5f_ceil(int64_t a,int64_t b) {return (a+b-1)/b;}
/* q(t) = t^2(4t^2-1)/3. Angle a is at least i*pi/(3B).
   The polynomial 1-x^2/2+x^4/24 dominates cos(x), and decreases here.
   We use pi > 3.14, floor x^2, then round both cos(x) and cos(x)^2 up. */
static int d5f_q(int i,int B) {
    const int64_t S=d5f_scale, u=157LL*i, v=150LL*B;
    int64_t z=S*u*u/(v*v);
    int64_t cu=d5f_ceil(24*S*S-12*S*z+z*z,24*S);
    int64_t w=d5f_ceil(cu*cu,S);
    return (int)d5f_ceil(w*(4*w-S),3*S);
}
/* For a 5-cycle, a_i = angle from x_i to -x_{i+1}.
   Adjacent angles sum to >= pi/3. All five sum to >= pi.
   The sum of floor-bin labels is at least 3B-5. */
static int d5f_downcos(int num,int den);
static int d5f_pentagon(int B,int *worst,const int *prefix) {
    if(B<4||B>144||!worst) return 0;
    const int n=B+1, cap=3*B-5, step=cap+1;
    const size_t size=(size_t)n*(size_t)step;
    int *qa=(int *)malloc((size_t)n*sizeof(int));
    int *pair=(int *)malloc((size_t)n*(size_t)n*sizeof(int));
    int *a=(int *)malloc(size*sizeof(int)), *b=(int *)malloc(size*sizeof(int));
    int ok=qa&&pair&&a&&b, best=d5f_inf;
    if(ok) {
        for(int i=0;i<n;++i) qa[i]=prefix?prefix[d5f_downcos(i,3*B)]:d5f_q(i,B);
        for(int i=0;i<n;++i) for(int j=0;j<n;++j)
            pair[i*n+j]=i+j+2<B?d5f_inf:(int)((int64_t)d5f_scale*d5f_scale/(d5f_scale+qa[i]+qa[j]));
        for(int first=0;first<n;++first) {
            for(size_t k=0;k<size;++k) a[k]=d5f_inf;
            a[first*step+first]=0;
            for(int length=1;length<5;++length) {
                for(size_t k=0;k<size;++k) b[k]=d5f_inf;
                for(int last=first;last<n;++last) for(int j=first;j<n;++j) {
                    const int w=pair[last*n+j];
                    if(w==d5f_inf) continue;
                    for(int s=length*first<cap?length*first:cap;s<=cap && s<=length*B;++s) {
                        const int old=a[last*step+s];if(old==d5f_inf) continue;
                        int ns=s+j<cap?s+j:cap;
                        if(old+w<b[j*step+ns]) b[j*step+ns]=old+w;
                    }
                }
                int *tmp=a;a=b;b=tmp;
            }
            for(int last=first;last<n;++last) {
                const int z=a[last*step+cap],w=pair[last*n+first];
                if(z<d5f_inf && w<d5f_inf && z+w<best) best=z+w;
            }
        }
    }
    free(qa);free(pair);free(a);free(b);
    if(!ok||best==d5f_inf) return 0;
    *worst=best;return 1;
}
/* Direct interval cover with rational weights on five distinct lines. */
typedef struct { int B,goal; int *q; unsigned long long seen,closed,empty; int bad[5],top[5]; } D5fPentCover;
/* Rotate to a smallest angle and reflect so its next neighbor is
   no larger than its previous one. Ties can use either representative.
   Apply only bounds implied by these weak inequalities. */
static inline void d5f_orient(int n,int *lo,int *hi){
    for(int i=1;i<n;++i){if(hi[i]<hi[0])hi[0]=hi[i];if(lo[i]<lo[0])lo[i]=lo[0];}
    if(hi[n-1]<hi[1])hi[1]=hi[n-1];
    if(lo[1]>lo[n-1])lo[n-1]=lo[1];
}
/* Iteration only proposes nonnegative weights. The integer test is
   the sole acceptance rule for a proposed witness. */
static inline int d5f_cw(const int *q,const int *w,int n,int goal) {
    int64_t a=0,b=0;
    for(int i=0;i<n;++i){a+=w[i];b+=(int64_t)d5f_scale*w[i]*w[i]+2LL*q[i]*w[i]*w[(i+1)%n];}
    return b>0 && 1000LL*d5f_scale*a*a>=(int64_t)goal*b;
}
static inline int d5f_csample(const int *q,int n,int g,int rounds,int *w) {
    enum { unit=1000 };
    for(int i=0;i<n;++i) w[i]=unit;
    if(d5f_cw(q,w,n,g))return 1;
    for(int i=0;i<n;++i)w[i]=(int)((int64_t)unit*d5f_scale/(d5f_scale+q[(i+n-1)%n]+q[i]));
    if(d5f_cw(q,w,n,g))return 1;
    for(int k=0;k<rounds;++k){
        for(int i=0;i<n;++i){int j=(2*i+k)%n,a=(j+n-1)%n,b=(j+1)%n;
            int z=unit-(int)(((int64_t)q[a]*w[a]+(int64_t)q[j]*w[b])/d5f_scale);w[j]=z>0?z:0;}
        if(d5f_cw(q,w,n,g))return 1;
    }
    return 0;
}
/* For x = 3B theta/pi the quartic is
   Q(theta)=1/3+cos(2 theta)/2+cos(4 theta)/6. Its second derivative
   is at least -14/3. Over an interval of h bins a chord through
   upper endpoints plus (2/3)(h/B)^2 dominates Q, since 7*pi^2/108
   is smaller than 2/3. Each angle is in [0,pi/3] and their sum is
   at least pi. For the proposed weights maximize the sum of chords
   by using the required extra bins in order of increasing loss.
   The resulting q entries bound only the weighted sum. */
static int d5f_pentagon_chords(const D5fPentCover *c,const int *lo,
                              const int *hi,const int *w){
    int q[5],h[5],drop[5],order[5],n=0,need=3*c->B;
    int64_t loss[5];
    for(int i=0;i<5;i++){
        int left=c->q[lo[i]],right=c->q[hi[i]];
        h[i]=hi[i]-lo[i];need-=lo[i];
        q[i]=left+(int)d5f_ceil(2LL*d5f_scale*h[i]*h[i],3LL*c->B*c->B);
        if(!h[i])continue;
        drop[i]=left>right?left-right:0;
        loss[i]=(int64_t)w[i]*w[(i+1)%5]*drop[i];
        int j=n++;
        while(j&&loss[order[j-1]]*h[i]>loss[i]*h[order[j-1]]){
            order[j]=order[j-1];--j;
        }
        order[j]=i;
    }
    for(int j=0;j<n&&need>0;j++){
        int i=order[j],take=h[i]<need?h[i]:need;
        q[i]-=(int)((int64_t)drop[i]*take/h[i]);
        need-=take;
    }
    return need<=0&&d5f_cw(q,w,5,c->goal);
}
static int d5f_pbox(D5fPentCover *c,const int *low,const int *high) {
    int lo[5],hi[5],q[5],sum=0,wide=0,t=0; ++c->seen;
    for(int i=0;i<5;++i){lo[i]=low[i];hi[i]=high[i];}
    d5f_orient(5,lo,hi);
    for(int i=0;i<5;++i)sum+=hi[i];
    if(sum<3*c->B){++c->empty;return 1;}
    for(int i=0;i<5;++i) {
        int a=c->B-hi[(i+4)%5],b=c->B-hi[(i+1)%5],d=3*c->B-sum+hi[i];
        if(a>lo[i]) lo[i]=a;
        if(b>lo[i]) lo[i]=b;
        if(d>lo[i]) lo[i]=d;
        if(lo[i]>hi[i]) {++c->empty;return 1;}
        if(hi[i]-lo[i]>wide){wide=hi[i]-lo[i];t=i;}
        q[i]=c->q[lo[i]];
    }
    int w[5];
    if(d5f_csample(q,5,c->goal,12,w)||d5f_pentagon_chords(c,lo,hi,w)){
        ++c->closed;return 1;
    }
    if(wide<2){for(int i=0;i<5;++i){c->bad[i]=lo[i];c->top[i]=hi[i];}return 0;}
    int mid=(lo[t]+hi[t])/2,save=hi[t];hi[t]=mid;
    if(!d5f_pbox(c,lo,hi)) return 0;
    hi[t]=save;lo[t]=mid;return d5f_pbox(c,lo,hi);
}
/* A regular pentagram in the plane has consecutive dot products
   -cos(pi/5). For the positive part of the quartic its energy
   matrix has diagonal one and (2+sqrt(5))/12 on each edge.
   All other entries vanish. It is
   strictly diagonally dominant, hence uniform weights minimize
   energy at fixed mass. The capacity is 30/(8+sqrt(5)). */
static int d5f_regular_allows(int goal){
    if(goal<2500||goal>3100)return 0;
    int a=30000-8*goal;
    return a*a>=5*goal*goal;
}
static int d5f_qup(int x);
static int d5f_cover(int B,int goal,int verbose) {
    if(B<4||B>4096||goal<2500||goal>3100) return 2;
    if(!d5f_regular_allows(goal)){
        if(verbose)printf("Pentagon regular witness target=%d/1000 above_capacity=1\n",goal);
        return 2;
    }
    D5fPentCover c={0};c.B=B;c.goal=goal;
    c.q=(int *)malloc((size_t)(B+1)*sizeof(int));if(!c.q) return 1;
    for(int i=0;i<=B;++i)c.q[i]=d5f_qup(d5f_downcos(i,3*B));
    int lo[5]={0},hi[5]={B,B,B,B,B};
    int ok=d5f_pbox(&c,lo,hi);free(c.q);
    if(verbose||!ok) {
        printf("Pentagon rational weight cover B=%d target=%d/1000 covered=%d visited=%llu witnessed=%llu empty=%llu\n",B,goal,ok,c.seen,c.closed,c.empty);
        if(!ok){printf("OPEN angular intervals");for(int i=0;i<5;++i)printf(" [%d,%d]",c.bad[i],c.top[i]);puts("");}
    }
    return ok?0:2;
}

/* Fixed-point enclosures on [0,pi/2]. We use 3.14159 < pi < 3.14160.
   The classical inequalities also follow from the alternating arctangent
   series and pi/4 = 4 atan(1/5) - atan(1/239). */
static int d5f_coslo(int num,int den) {
    const int64_t S=d5f_scale;
    int64_t x=d5f_ceil(314160LL*num,den),z=d5f_ceil(x*x,S);
    int64_t z2=z*z/S,z3=d5f_ceil(d5f_ceil(z*z,S)*z,S);
    return (int)(S-d5f_ceil(z,2)+z2/24-d5f_ceil(z3,720));
}
static int d5f_downcos(int num,int den) {
    const int64_t S=d5f_scale;
    int64_t x=314159LL*num/den,z=x*x/S;
    int64_t z2=d5f_ceil(z*z,S),z3=(z*z/S)*z/S,z4=d5f_ceil(z2*z2,S);
    return (int)(S-z/2+d5f_ceil(z2,24)-z3/720+d5f_ceil(z4,40320));
}
static int d5f_mean(int n) {
    const int S=d5f_scale;
    /* The eigenvalues of minus one half the cycle adjacency are cos(j*pi/n)
       with j odd. Bracket the neighboring eigenvalues around sqrt(3)/2. */
    int j=1;while(6*(j+2)<n) j+=2;
    if(6*j>=n || 2*(j+2)>n) return S;
    const int U=d5f_coslo(j,n),L=d5f_downcos(j+2,n);
    if(L>=U||L<0) return S;
    return (int)d5f_ceil(3LL*S*S/4+(int64_t)L*U,L+U);
}
#include "d5_exchange_spectra.h"
static int d5f_wave(int k,int i,int n){
    int z=2*((k*i)%n),sgn=1;if(z>n)z=2*n-z;
    if(2*z>n){sgn=-1;z=n-z;}
    return sgn*(512*d5f_downcos(z,n)+d5f_scale/2)/d5f_scale;
}
static void d5f_correlation(int n,int k,int *a){
    int w[41];for(int i=0;i<n;++i)w[i]=d5f_wave(k,i,n);
    for(int j=0;j<=n/2;++j){a[j]=0;for(int i=0;i<n;++i)a[j]+=w[i]*w[(i+j)%n];}
}
static int d5f_exact_mean(int n){
    int64_t R[21]={0};int c[21];if(n<5||n>41||!(n&1))return d5f_scale;
    for(int k=0;k<=n/2;++k){
        d5f_correlation(n,k,c);int w=(k?2:1)*d5f_pow[(n-5)/2][k];
        for(int j=0;j<=n/2;++j)R[j]+=(int64_t)w*c[j];
    }
    if(R[1]<=0)return d5f_scale;
    int64_t num=R[0];for(int j=2;j<=n/2;++j)num+=R[j]>=0?R[j]:-R[j];
    int m=(int)d5f_ceil(num*d5f_scale,2*R[1]),prior=d5f_mean(n);
    return m<prior?m:prior;
}

static int d5f_spectral(int B,int *bounds,int verbose) {
    if(B<4||B>160||!bounds)return 0;
    const int n=B+1,S=d5f_scale;
    int *q=(int *)malloc((size_t)n*sizeof(int)),*r=(int *)malloc((size_t)n*sizeof(int));
    int *edge=(int *)malloc((size_t)n*(size_t)n*sizeof(int));
    int *a=(int *)malloc((size_t)n*sizeof(int)),*b=(int *)malloc((size_t)n*sizeof(int));
    if(!q||!r||!edge||!a||!b){free(q);free(r);free(edge);free(a);free(b);return 0;}
    int mean[42]={0};for(int k=7;k<=41;k+=2){mean[k]=d5f_mean(k);bounds[k]=48*k*S/97;}
    for(int i=0;i<n;++i){q[i]=d5f_q(i,B);r[i]=d5f_coslo(i==B?B:i+1,3*B);}
    for(int lam=0;lam<=32;++lam) {
        int best[42];for(int k=0;k<42;++k)best[k]=d5f_inf;
        for(int i=0;i<n;++i) for(int j=0;j<n;++j)
            edge[i*n+j]=i+j+2<B?d5f_inf:(int)((int64_t)S*S/(S+q[i]+q[j]))+lam*r[j]/8;
        for(int first=0;first<n;++first) {
            for(int i=0;i<n;++i)a[i]=d5f_inf;
            a[first]=0;
            for(int k=2;k<=41;++k) {
                for(int j=first;j<n;++j){
                    int mn=d5f_inf;
                    for(int i=first;i<n;++i) {
                        int w=edge[i*n+j]; if(a[i]!=d5f_inf && w!=d5f_inf && a[i]+w<mn)mn=a[i]+w;
                    }
                    b[j]=mn;
                }
                int *swap=a;a=b;b=swap;
                if(k>=7&&(k&1))for(int j=first;j<n;++j) {
                    int w=edge[j*n+first];if(a[j]!=d5f_inf&&w!=d5f_inf&&a[j]+w<best[k])best[k]=a[j]+w;
                }
            }
        }
        for(int k=7;k<=41;k+=2){int v=best[k]-(int)d5f_ceil((int64_t)lam*k*mean[k],8);if(v>bounds[k])bounds[k]=v;}
    }
    if(verbose)for(int k=7;k<=41;k+=2)printf("cycle=%d mean_magnitude_at_most=%d/%d certified_contribution_at_least=%d/%d\n",k,mean[k],S,bounds[k],S);
    free(q);free(r);free(edge);free(a);free(b);return 1;
}

/* Directed boxes for longer odd components. Every rational weight is checked
   against the original quartic inequality, irrespective of how it was found. */
static int d5f_sqrtup(int64_t z) {int a=0,b=2*d5f_scale;while(a<b){int m=(a+b)/2;if((int64_t)m*m>=z)b=m;else a=m+1;}return a;}
static int d5f_qup(int x) {int64_t z=d5f_ceil((int64_t)x*x,d5f_scale);return (int)d5f_ceil(z*(4*z-d5f_scale),3LL*d5f_scale);}
#include "d5_cycle_energy_replay.inc"
#include "d5_cycle_energy_data.inc"
#include "d5_heptagon_squares.inc"
enum { d5f_max_atoms=160, d5f_max_harm=20 };
typedef struct {
    int nhbox;
    int64_t htab[d5f_max_harm][11][1025],hbase[d5f_max_harm];
    int lg[1026];
} D5fHarmBank;
typedef struct D5fCycleCover {
    int n,B,goal,mean,sl,su,*q,*coslo,*coshi;
    unsigned long long seen,witness,empty,limit;
    int bad[41],hi[41];
    int natoms,nfixed,lastAtom,lastHarm;
    unsigned long long dynPos;
    unsigned char boxOk[d5f_max_atoms];
    unsigned long long nextCert;
    int64_t ct[d5f_max_atoms],cf[d5f_max_atoms][11],M[d5f_max_atoms][11][11],norm[d5f_max_atoms];
    int64_t specR[21],specNorm;
    D5fHarmBank *hbank;
    const int *projective;
    const int *chord; /* Optional 501 x 501 signed compatible interval bounds. */
#if D5F_HAS_THREADS
    void *par;
#endif
#ifdef D5F_ONLY_CYCLE_COVER
    int (*harvest)(struct D5fCycleCover *,const int *,const int *,int (*)[11],int (*)[11]);
#endif
} D5fCycleCover;
static void d5f_spec_init(D5fCycleCover *c){
    const int n=c->n,h=n/2;int cor[21];
    for(int j=0;j<=h;++j)c->specR[j]=0;
    if(n<5||n>41||!(n&1)){c->specNorm=0;return;}
    for(int k=0;k<=h;++k){
        d5f_correlation(n,k,cor);int w=(k?2:1)*d5f_pow[(n-5)/2][k];
        for(int j=0;j<=h;++j)c->specR[j]+=(int64_t)w*cor[j];
    }
    int64_t mx=c->specR[0]>=0?c->specR[0]:-c->specR[0];
    for(int j=1;j<=h;++j){int64_t a=c->specR[j]>=0?c->specR[j]:-c->specR[j];if(a>mx)mx=a;}
    c->specNorm=1+mx/1000000;
}
static int d5f_spec_rescale_box(const D5fCycleCover *c,const int *lo,const int *hi,int L[11][11],int H[11][11]){
    const int n=c->n,S=d5f_scale;const int64_t d=c->specNorm*S;
    if(n>11||c->specNorm<=0)return 0;
    int64_t q[11][11];int w[11];
    for(int i=0;i<n;++i){w[i]=256;
        for(int j=0;j<=i;++j){int dist=i-j;if(n-dist<dist)dist=n-dist;
            int64_t v=c->specR[dist];
            int lv,hv;
            if(L&&H){lv=L[i][j];hv=H[i][j];}
            else if(i==j){lv=hv=S;}
            else if(dist==1){int e=(i==j+1)?j:n-1;lv=-c->coshi[lo[e]];hv=-c->coslo[hi[e]];}
            else {lv=-S/2;hv=S/2;}
            q[i][j]=q[j][i]=d5f_ce(v*(v<0?lv:hv),d);}}
    for(int step=0;step<24;++step){int64_t z=0;
        for(int i=0;i<n;++i)for(int j=0;j<n;++j)z+=(int64_t)w[i]*q[i][j]*w[j];
        if(z<0)return 1;
        for(int i=0;i<n;++i){int a=(i+step)%n;if(q[a][a]<=0)continue;int64_t v=0;
            for(int j=0;j<n;++j)if(j!=a)v-=q[a][j]*w[j];
            int64_t nv=v/q[a][a];w[a]=nv<0?0:(nv>2048?2048:(int)nv);}}
    return 0;
}
static const D5fEnergy d5f_cover_harmonics[]={
    {7,795,4,{67633,72574,0,0,0,0,0,0,9073}},
    {7,805,4,{69215,74464,0,0,0,0,0,0,8389}},
    {7,815,4,{70771,76335,0,0,0,0,0,0,7701}},
    {7,822,4,{70974,76560,0,0,0,0,0,0,7701}},
    {7,830,4,{72418,78319,0,0,0,0,0,0,7007}},
    {7,838,4,{72588,78507,0,0,0,0,0,0,7007}},
    {7,845,4,{73960,80198,0,0,0,0,0,0,6306}},
    {9,795,4,{53904,78075,27866,0,0,0,0,0,0,0,0,0,1916,6026}},
    {9,805,4,{54341,78736,28075,0,0,0,0,0,0,0,0,0,1866,5952}},
    {9,815,4,{55514,80564,28590,0,0,0,0,0,0,0,0,0,1583,5471}},
    {9,822,4,{56269,81745,28926,0,0,0,0,0,0,0,0,0,1400,5159}},
    {9,830,4,{56887,82718,29211,0,0,0,0,0,0,0,0,0,1273,4907}},
    {9,838,4,{57020,82916,29280,0,0,0,0,0,0,0,0,0,1273,4907}},
    {9,845,4,{58097,84643,29771,0,0,0,0,0,0,0,0,0,1000,4365}},
    {11,795,4,{36030,58670,34359,10642,0,0,0,0,0,0,0,0,0,0,4068,10029,5352}},
    {11,805,4,{37999,61904,35793,10927,0,0,0,0,0,0,0,0,0,0,3531,8706,4987}},
    {11,815,4,{38200,62238,35976,10979,0,0,0,0,0,0,0,0,0,0,3531,8706,4987}},
    {11,822,4,{40004,65220,37297,11240,0,0,0,0,0,0,0,0,0,0,3025,7456,4613}},
    {11,830,4,{40129,65428,37411,11272,0,0,0,0,0,0,0,0,0,0,3025,7456,4613}},
    {11,838,4,{41349,67449,38317,11456,0,0,0,0,0,0,0,0,0,0,2688,6627,4365}},
    {11,845,4,{41933,68427,38762,11550,0,0,0,0,0,0,0,0,0,0,2541,6263,4234}},
    {11,850,4,{41974,68494,38799,11561,0,0,0,0,0,0,0,0,0,0,2541,6263,4234}}
};
static const D5fEnergy d5f_long_harmonics[]={
    {13,815,4,{11340,16332,5654,1481,0,0,0,0,0,0,0,774,3519,6993,14394,16868}},
    {13,845,4,{11424,16342,5774,1465,0,0,0,0,0,0,0,1012,4492,8583,13913,15736}},
    {15,815,4,{13594,21774,10977,5040,1324,0,0,0,0,0,0,0,0,502,2871,5420,12329,15444}},
    {15,845,4,{13675,21650,11029,5006,1280,0,0,0,0,0,0,0,0,785,3572,6472,12203,14504}},
    {17,815,4,{15424,26254,16382,9734,4252,1063,0,0,0,0,0,0,0,0,0,815,2710,4722,10050,13071}},
    {17,845,4,{15692,26617,16707,9942,4353,1086,0,0,0,0,0,0,0,0,0,806,2695,4726,10163,12890}},
    {19,815,4,{11059,19348,12643,7489,3876,1422,262,0,0,0,0,0,0,0,0,0,390,1543,3328,4779,9303,13986,3347}},
    {19,845,4,{16532,29124,20647,14099,7916,3287,777,0,0,0,0,0,0,0,0,0,355,1262,2904,4427,8207,10377,46}},
    {21,815,4,{7852,14273,9604,5118,2788,1132,256,0,0,0,0,0,0,0,0,0,0,160,874,2254,3894,5087,8334,14523,6103}},
    {21,845,4,{10532,19043,13637,8687,5256,2569,889,156,0,0,0,0,0,0,0,0,0,140,670,1777,3248,4319,8113,13104,4545}},
    {23,815,4,{7956,14572,10753,6240,3893,2010,758,154,0,0,0,0,6,0,0,0,0,0,0,230,983,2211,3588,4552,7746,13306,6809}},
    {23,845,4,{8938,16425,12123,7617,4887,2637,1086,251,0,0,0,0,0,0,0,0,0,0,0,244,889,2033,3425,4344,7634,13099,5837}},
    {25,815,4,{8208,15259,12060,7612,5259,3178,1596,588,116,0,0,0,0,18,0,0,0,0,0,0,36,353,1068,2144,3298,4055,6995,12191,7119}},
    {25,845,4,{9343,17366,13727,9306,6586,4109,2165,856,193,0,0,0,0,0,0,0,0,0,0,0,60,340,931,1922,3026,3756,6912,11790,6061}},
    {27,815,4,{6931,12931,10552,6969,4773,3114,1765,811,265,45,0,0,0,0,9,0,0,0,0,0,0,0,165,658,1500,2565,3600,4256,6554,11444,7506,1285}},
    {27,845,4,{8740,16419,13541,9380,6978,4686,2774,1366,491,94,0,0,0,0,17,0,0,0,0,0,0,0,170,595,1349,2395,3441,4086,6150,10712,6413}},
    {29,815,4,{5885,11058,9302,6419,4102,2774,1662,836,316,66,0,0,0,0,0,2,0,0,0,0,0,0,0,52,310,846,1628,2541,3371,3888,6181,11057,8167,2920}},
    {29,845,4,{7627,14425,12247,8949,6499,4630,2986,1691,787,263,47,0,0,0,0,3,0,0,0,0,0,0,0,65,277,697,1362,2198,2980,3447,5879,10425,7111,1818}}
};
static int d5f_cycle_hadd(D5fCycleCover *c,const D5fHarmonics *baseF,int deg,int64_t baseRest,int lamSc){
    D5fHarmBank *hb=c->hbank;
    const int B=c->B,n=c->n,S=d5f_scale,slot=hb->nhbox;const int64_t E=D5F_E;
    if(slot>=d5f_max_harm||lamSc<0||lamSc>500000)return 0;
    D5fHarmonics f=*baseF;
    int K=deg<1?1:deg;
    int64_t lamE=(int64_t)lamSc*(E/100000);
    f.coeff[1][1]+=lamE;f.upper[1][1]+=lamE;
    int64_t rest=baseRest+d5f_ce(lamE*c->mean,S);
    hb->hbase[slot]=n*(E+2*rest);
    for(int i=0;i<=B;++i)hb->htab[slot][0][i]=d5f_hmax(&f,1,K,-(int64_t)c->coshi[i]*(E/S),-(int64_t)c->coslo[i==B?B:i+1]*(E/S));
    for(int k=1;(1<<k)<=B+1;++k)for(int i=0;i+(1<<k)<=B+1;++i)
        hb->htab[slot][k][i]=d5f_mx(hb->htab[slot][k-1][i],hb->htab[slot][k-1][i+(1<<(k-1))]);
    ++hb->nhbox;
    return 1;
}
static int d5f_cycle_hload(D5fCycleCover *c,const D5fEnergy *w,const int *lams,int nlams){
    const int n=c->n;const int64_t E=D5F_E;
    D5fHarmonics f={0};int deg=1;int64_t rest=0;
    if(w){
        if(w->n!=n||!d5f_hsetup(w,&f))return 0;
        deg=w->degree;rest=f.total;
        for(int d=2;d<=n/2;++d)rest+=d5f_hmax(&f,d,deg,-E/2,E/2);
    }
    for(int i=0;i<nlams;++i)if(!d5f_cycle_hadd(c,&f,deg,rest,lams[i]))return 0;
    return 1;
}
static int d5f_cycle_hinit(D5fCycleCover *c){
    const int B=c->B,n=c->n;
    D5fHarmBank *hb=(D5fHarmBank *)calloc(1,sizeof(*hb));
    if(!hb)return 0;
    c->hbank=hb;c->lastHarm=0;
    for(int i=2;i<=B+1;++i)hb->lg[i]=1+hb->lg[i/2];
    static const int lamZero[1]={0};
    if(!d5f_cycle_hload(c,d5f_certificates+(n-5)/2,lamZero,1))return 0;
    for(size_t i=0;i<sizeof(d5f_cover_harmonics)/sizeof(d5f_cover_harmonics[0]);++i){
        if(d5f_cover_harmonics[i].n==n && !d5f_cycle_hload(c,&d5f_cover_harmonics[i],lamZero,1))return 0;
    }
    return 1;
}
static int64_t d5f_isqrt64(int64_t z){
    if(z<=0)return 0;
    int64_t lo=0,hi=INT64_C(3037000499);
    while(lo<hi){int64_t m=lo+(hi-lo+1)/2;if(m*m<=z)lo=m;else hi=m-1;}
    return lo;
}
static int d5f_ldlt_psd(int n,int64_t G[11][11]){
    int64_t D[11],Lf[11][11];
    for(int i=0;i<n;++i){
        for(int j=0;j<i;++j){
            int64_t s=G[i][j];
            for(int k=0;k<j;++k)s-=((Lf[i][k]*Lf[j][k])/4096)*D[k]/4096;
            if(D[j]<=16)return 0;
            Lf[i][j]=(s*4096)/D[j];
            if(Lf[i][j]>262144||Lf[i][j]<-262144)return 0;
        }
        int64_t d=G[i][i];
        for(int k=0;k<i;++k)d-=((Lf[i][k]*Lf[i][k])/4096)*D[k]/4096;
        if(d<=32)return 0;
        D[i]=d;
    }
    return 1;
}
static void d5f_cache_gram_mat(D5fCycleCover *c,const int64_t M[11][11],const int *lo,const int *hi){
    const int n=c->n,S=d5f_scale,ring=48;
    if(c->nfixed+ring>d5f_max_atoms)return;
    int64_t z=0,cf[11]={0};
    for(int i=0;i<n;++i){
        z+=M[i][i];
        for(int j=0;j<i;++j){
            int64_t a=M[i][j];
            if(i==j+1)cf[j]=a;else if(i==n-1&&!j)cf[n-1]=a;
            else z+=a>=0?a:-a;
        }
    }
    int64_t bound=z;
    for(int i=0;i<n;++i){int64_t a=cf[i];bound+=2*(a>=0?a:-a);}
    if(bound<=0||bound>=INT64_MAX/(2*S+16))return;
    int64_t ub=z*S;
    for(int i=0;i<n;++i){int64_t a=cf[i];ub-=2*a*(a<0?c->coshi[lo[i]]:c->coslo[hi[i]]);}
    int64_t mx=1;
    for(int i=0;i<n;++i)if(M[i][i]>mx)mx=M[i][i];
    if(mx>INT64_C(2000000000000))return;
    int slot=c->nfixed+(int)(c->dynPos%(unsigned)ring);
    ++c->dynPos;
    if(slot>=c->natoms)c->natoms=slot+1;
    c->ct[slot]=z*S;c->boxOk[slot]=ub<0?1:0;
    for(int i=0;i<n;++i){c->cf[slot][i]=cf[i];for(int j=0;j<n;++j)c->M[slot][i][j]=M[i][j];}
    c->norm[slot]=1+mx/1000000;
    c->lastAtom=slot;
}
/* Self-certifying pure-integer PSD refutation on symmetric [L, H] with G_ii = S.
   Returns 1 ONLY after accumulating an explicit nonnegative integer combination
   M = sum_t w_t v_t v_t^T (|v_t[i]| <= 512, sum w_t <= 16384) satisfying
   sum_{i,j} M_ij * (M_ij < 0 ? L_ij : H_ij) < 0. */
/* Self-certifying pure-integer PSD refutation on symmetric [L, H] with G_ii = S.
   Uses fixed-point Douglas-Rachford + cyclic Jacobi solely to propose the dual
   negative eigenspace; returns 1 ONLY after explicitly building M = sum w_h v_h v_h^T
   (0 <= w_h <= 2048, |v_h[i]| <= 1024) and verifying sum M_ij * (M_ij<0 ? L_ij : H_ij) < 0. */
static int d5f_gram_cert(D5fCycleCover *c,const int *lo,const int *hi,int L[11][11],int H[11][11],int maxIter){
    const int n=c->n,S=d5f_scale;
    const int64_t F=32,J=32768,ZLIM=128000000LL;
    int64_t Z[11][11],A[11][11],Q[11][11],X[11][11],Y[11][11];
    for(int i=0;i<n;++i){
        for(int j=0;j<n;++j){
            int lv=i==j?S:(L[i][j]<-S?-S:L[i][j]),hv=i==j?S:(H[i][j]>S?S:H[i][j]);
            if(lv>hv)return 1;
            L[i][j]=lv;H[i][j]=hv;Z[i][j]=(int64_t)(lv+hv)*(F/2);
        }
    }
    if(d5f_ldlt_psd(n,Z))return 0;
    for(int it=0;it<maxIter;++it){
        for(int i=0;i<n;++i)for(int j=0;j<n;++j){A[i][j]=Z[i][j];Q[i][j]=(i==j)?J:0;}
        for(int sw=0;sw<5;++sw){
            int moved=0;
            for(int p=0;p<n;++p)for(int q=p+1;q<n;++q){
                int64_t apq=A[p][q],aa=apq<0?-apq:apq;
                if(aa<=4)continue;
                moved=1;
                int64_t app=A[p][p],aqq=A[q][q],diff=aqq-app,two=2*apq;
                int64_t ad=diff<0?-diff:diff,at=two<0?-two:two;
                while(ad>4000000LL||at>4000000LL){ad>>=1;at>>=1;}
                int64_t hyp=d5f_isqrt64(ad*ad+at*at);
                if(hyp<=0)continue;
                int64_t cs=d5f_isqrt64(((hyp+ad)*536870912LL)/hyp);
                int64_t sn=d5f_isqrt64(((hyp-ad)*536870912LL)/hyp);
                if((diff<0)!=(apq<0))sn=-sn;
                for(int i=0;i<n;++i){
                    if(i==p||i==q)continue;
                    int64_t aip=A[i][p],aiq=A[i][q];
                    A[i][p]=A[p][i]=(cs*aip-sn*aiq)/J;
                    A[i][q]=A[q][i]=(sn*aip+cs*aiq)/J;
                }
                int64_t c2=(cs*cs)/J,s2=(sn*sn)/J,cs2=(2*cs*sn)/J;
                A[p][p]=(c2*app-cs2*apq+s2*aqq)/J;
                A[q][q]=(s2*app+cs2*apq+c2*aqq)/J;
                A[p][q]=A[q][p]=0;
                for(int i=0;i<n;++i){
                    int64_t qip=Q[i][p],qiq=Q[i][q];
                    Q[i][p]=(cs*qip-sn*qiq)/J;
                    Q[i][q]=(sn*qip+cs*qiq)/J;
                }
            }
            if(!moved)break;
        }
        int64_t maxNeg=0;
        for(int h=0;h<n;++h)if(-A[h][h]>maxNeg)maxNeg=-A[h][h];
        if(maxNeg>0 && ((it&1)==1||it==0||it+1==maxIter)){
            int64_t M[11][11]={{0}};
            for(int h=0;h<n;++h){
                if(A[h][h]>=0)continue;
                int64_t w=((-A[h][h])*2048)/maxNeg;
                if(w<=0)continue;
                if(w>2048)w=2048;
                int v[11];
                for(int i=0;i<n;++i){
                    int64_t vi=(Q[i][h]+(Q[i][h]>=0?16:-16))/32;
                    v[i]=vi>1024?1024:(vi<-1024?-1024:(int)vi);
                }
                for(int i=0;i<n;++i)for(int j=0;j<=i;++j){M[i][j]+=w*(int64_t)v[i]*v[j];M[j][i]=M[i][j];}
            }
            int64_t ub=0;
            for(int i=0;i<n;++i){
                ub+=M[i][i]*S;
                for(int j=0;j<i;++j){int64_t a=M[i][j];ub+=2*a*(a<0?L[i][j]:H[i][j]);}
            }
            if(ub<0){d5f_cache_gram_mat(c,M,lo,hi);return 1;}
        }
        for(int i=0;i<n;++i)for(int j=0;j<=i;++j){
            int64_t s=0;
            for(int h=0;h<n;++h)if(A[h][h]>0)s+=((A[h][h]*Q[i][h])/J)*Q[j][h]/J;
            X[i][j]=X[j][i]=s;
            int64_t r=2*s-Z[i][j],loG=(int64_t)L[i][j]*F,hiG=(int64_t)H[i][j]*F;
            if(r<loG)r=loG;
            if(r>hiG)r=hiG;
            Y[i][j]=Y[j][i]=r;
        }
        if((it&7)==7 && d5f_ldlt_psd(n,Y))return 0;
        for(int i=0;i<n;++i)for(int j=0;j<n;++j){
            int64_t nz=Z[i][j]+Y[i][j]-X[i][j];
            if(nz>ZLIM)nz=ZLIM;
            if(nz<-ZLIM)nz=-ZLIM;
            Z[i][j]=nz;
        }
    }
    return 0;
}
static int64_t d5f_hrmq(const D5fHarmBank *hb,int s,int a,int b){
    int k=hb->lg[b-a+1];
    return d5f_mx(hb->htab[s][k][a],hb->htab[s][k][b+1-(1<<k)]);
}
static int64_t d5f_pair_max(const D5fHarmBank *hb,int s,int B,int l1,int h1,int l2,int h2){
    int a0=l1,a1=h1>l1?h1-1:l1,b0=l2,b1=h2>l2?h2-1:l2,lim=B-2;
    if(lim-b1>a0)a0=lim-b1;
    if(lim-a1>b0)b0=lim-a1;
    if(a0>a1||b0>b1)return INT64_MIN/64;
    if(a0+b0>=lim)return d5f_hrmq(hb,s,a0,a1)+d5f_hrmq(hb,s,b0,b1);
    int span=a1-a0+1,chunks=span<8?span:8;
    int64_t best=INT64_MIN/64;
    for(int i=0;i<chunks;++i){
        int x0=a0+(span*i)/chunks,x1=a0+(span*(i+1))/chunks-1;
        int y0=lim-x1;if(b0>y0)y0=b0;
        if(y0>b1)continue;
        int64_t v=d5f_hrmq(hb,s,x0,x1)+d5f_hrmq(hb,s,y0,b1);
        if(v>best)best=v;
    }
    return best;
}
static int d5f_cycle_hbox(D5fCycleCover *c,const int *lo,const int *hi){
    const D5fHarmBank *hb=c->hbank;
    const int n=c->n,B=c->B,nh=hb->nhbox,s0=c->lastHarm;
    const int64_t lhs=(int64_t)n*n*1000*D5F_E;
    for(int step=0;step<nh;++step){
        int s=s0+step;if(s>=nh)s-=nh;
        int64_t p2=0;int empty=0;
        for(int i=0;i<n;++i){
            int j=i+1==n?0:i+1;
            int64_t pm=d5f_pair_max(hb,s,B,lo[i],hi[i],lo[j],hi[j]);
            if(pm==INT64_MIN/64){empty=1;break;}
            p2+=pm;
        }
        int64_t ng=hb->hbase[s]+p2;
        if(empty||ng<=0||lhs>=ng*c->goal){c->lastHarm=s;return 1;}
    }
    return 0;
}
static int d5f_atom_add(D5fCycleCover *c,int nrows,int width,const int *const *rows){
    const int n=c->n;
    if(n<5||n>11||nrows<1||nrows>16||width<=n||c->natoms>=d5f_max_atoms)return 0;
    if(rows[0][0]==0)return 1; /* ISO C11 empty-table sentinel */
    int64_t m[11][11]={{0}};
    for(int a=0;a<nrows;++a){const int *r=rows[a];
        if(r[0]==0)continue;
        if(r[0]<0||r[0]>100000)return 0;
        int vlim=r[0]<=10000?4000:1000;
        for(int i=0;i<n;++i){if(r[i+1]<-vlim||r[i+1]>vlim)return 0;
            for(int j=0;j<=i;++j)m[i][j]+=(int64_t)r[0]*r[i+1]*r[j+1];}}
    const int k=c->natoms;
    int64_t z=0;
    for(int i=0;i<n;++i){z+=m[i][i];for(int j=0;j<i;++j){
        if(i==j+1)c->cf[k][j]=m[i][j];else if(i==n-1&&!j)c->cf[k][n-1]=m[i][j];
        else z+=m[i][j]>=0?m[i][j]:-m[i][j];}}
    /* The magnitude of every subsequently accumulated integer is at most
       S times this l1 bound. Check it before applying any direction. */
    int64_t bound=z;for(int i=0;i<n;++i){int64_t x=c->cf[k][i];bound+=2*(x>=0?x:-x);}
    if(bound>=INT64_MAX/(2*d5f_scale+16))return 0;
    int64_t mx=1;
    for(int i=0;i<n;++i){if(m[i][i]>mx)mx=m[i][i];
        for(int j=0;j<=i;++j)c->M[k][i][j]=c->M[k][j][i]=m[i][j];}
    if(mx>INT64_C(2000000000000))return 0;
    c->ct[k]=z*d5f_scale;c->norm[k]=1+mx/1000000;c->boxOk[k]=1;
    ++c->natoms;
    return 1;
}
static int d5f_atoms_init(D5fCycleCover *c){
    c->natoms=0;c->lastAtom=0;
    if(c->n==7){
        size_t n0=sizeof(d5f_seven_atoms)/sizeof(d5f_seven_atoms[0]);
        /* Each row is a separate C array. Keep pointer arithmetic within it. */
        for(size_t k=0;k<n0;++k){
            const int *rows[16];
            for(int a=0;a<16;++a)rows[a]=d5f_seven_atoms[k][a];
            if(!d5f_atom_add(c,16,8,rows))return 0;
        }
    }
    c->nfixed=c->natoms;c->dynPos=0;
    return 1;
}
static int d5f_atom_separate_one(const D5fCycleCover *c,int k,const int *lo,const int *hi){
    const int n=c->n;
    for(int j=0;j<n;++j)for(int sign=-1;sign<=1;sign+=2){
        int64_t ub=c->ct[k];
        for(int i=0;i<n;++i){
            int z=sign>0?(j+i)%n:(j-i-1+2*n)%n;
            int64_t a=c->cf[k][i];
            ub-=2*a*(a<0?c->coshi[lo[z]]:c->coslo[hi[z]]);
        }
        if(ub<0)return 1;
    }
    return 0;
}
static int d5f_atom_separate(D5fCycleCover *c,const int *lo,const int *hi){
    const int na=c->natoms,k0=c->lastAtom;
    for(int step=0;step<na;++step){
        int k=k0+step;if(k>=na)k-=na;
        if(c->boxOk[k] && d5f_atom_separate_one(c,k,lo,hi)){c->lastAtom=k;return 1;}
    }
    return 0;
}
/* An induced collection of isolated vertices and edges supplies additive
   contributions 1 and 2/(1+q) respectively. One of three cyclic positions
   is unused. For each such cut, compute the best collection on the path. */
static int d5f_edge_groups(const int *q,int n,int goal){
    const int S=d5f_scale;
    for(int gap=0;gap<3;++gap){int dp[42]={0};
        for(int j=1;j<n;++j){int a=dp[j-1],b=S+(j>=2?dp[j-2]:0);if(b>a)a=b;
            if(j>=2){int w=(int)(2LL*S*S/(S+q[(gap+j-1)%n]))+(j>=3?dp[j-3]:0);
                if(w>a)a=w;}dp[j]=a;}
        if(dp[n-1]>=goal*(S/1000))return 1;}
    return 0;
}
/* Positive spectral filter applied after reweighting each original vector.
   For every w>=0, (1/2+LU) sum w^2 + 1/4 sum w_i w_{i+2}
       - (L+U) sum a_i w_i w_{i+1} >= 0. Test a rational witness. */
static int d5f_filter(const D5fCycleCover *c,const int *hi) {
    int n=c->n,S=d5f_scale,L=c->sl,U=c->su;
    if(L<0||U<=L)return 0;
    int D=S/2+(int)d5f_ceil((int64_t)L*U,S),E=S/4,f[41],w[41];
    for(int i=0;i<n;++i){f[i]=(int)((int64_t)(L+U)*c->coslo[hi[i]]/S);w[i]=256;}
    for(int k=0;k<4;++k){
        for(int i=0;i<n;++i){int j=(2*i+k)%n,prev=(j+n-1)%n;
            int v=(f[prev]*w[prev]+f[j]*w[(j+1)%n]-E*(w[(j+n-2)%n]+w[(j+2)%n]))/(2*D);
            w[j]=v<0?0:(v>1024?1024:v);}
        int64_t v=0;for(int j=0;j<n;++j)v+=(int64_t)D*w[j]*w[j]+(int64_t)E*w[j]*w[(j+2)%n]-(int64_t)f[j]*w[j]*w[(j+1)%n];
        if(v<0)return 1;
    }
    return 0;
}
/* Contract the actual Gram entries by vector inequalities on consecutive
   triples. A positive result is an exclusion or a checked integer weight.
   Failure to find either is returned as an unresolved box. */
static int64_t d5f_down(int64_t a,int64_t b){return a/b-(a%b<0);}
static int64_t d5f_up(int64_t a,int64_t b){return a/b+(a%b>0);}
static int d5f_sqrt_bound(int64_t x,int b){int a=0;while(a<b){int m=a+(b-a)/2;if((int64_t)m*m>=x)b=m;else a=m+1;}return a;}
static int d5f_qpoint(int x){
    const int64_t S=d5f_scale;int64_t l=(int64_t)x*x/S,u=d5f_ceil((int64_t)x*x,S);
    return (int)d5f_up(4*u*u-S*l,3*S);
}
static int d5f_qinterval(int l,int h){
    int a=l<0?-l:l,b=h<0?-h:h,m=(l<=0&&h>=0)?0:(a<b?a:b),M=a>b?a:b;
    int v=d5f_qpoint(m),w=d5f_qpoint(M);return v>w?v:w;
}
/* A nonnegative diagonal rescaling and relabeling of a positive matrix
   remains positive. Each trial is accepted solely by the integer form. */
static int d5f_atom_rescale_one(const D5fCycleCover *c,int k,int L[11][11],int H[11][11],int sweeps){
    const int n=c->n;
    for(int r=0;r<n;++r)for(int dir=-1;dir<=1;dir+=2){
        int64_t sum1=0;
        for(int i=0;i<n;++i){int a=(r+dir*i+n)%n;
            for(int j=0;j<=i;++j){int b=(r+dir*j+n)%n;int64_t v=c->M[k][i][j];
                int64_t t=v*(v<0?L[a][b]:H[a][b]);
                sum1+=(i==j)?t:2*t;}}
        if(sum1<0)return 1;
        if(sweeps<=0)continue;
        int64_t q[11][11],d=c->norm[k]*d5f_scale;int w[11];
        for(int i=0;i<n;++i){int a=(r+dir*i+n)%n;w[i]=256;
            for(int j=0;j<=i;++j){int b=(r+dir*j+n)%n;int64_t v=c->M[k][i][j];
                q[i][j]=q[j][i]=d5f_up(v*(v<0?L[a][b]:H[a][b]),d);}}
        for(int step=0;step<sweeps;++step){int64_t z=0;
            for(int i=0;i<n;++i)for(int j=0;j<n;++j)z+=(int64_t)w[i]*q[i][j]*w[j];
            if(z<0)return 1;
            for(int i=0;i<n;++i){int a=(i+step)%n;if(q[a][a]<=0)continue;int64_t v=0;
                for(int j=0;j<n;++j)if(j!=a)v-=q[a][j]*w[j];
                int64_t h=v/q[a][a];w[a]=h<0?0:h>2048?2048:(int)h;}}
    }
    return 0;
}
static int d5f_atom_rescale(D5fCycleCover *c,int L[11][11],int H[11][11],int sweeps){
    const int na=c->natoms,k0=c->lastAtom;
    for(int step=0;step<na;++step){
        int k=k0+step;if(k>=na)k-=na;
        if(d5f_atom_rescale_one(c,k,L,H,k<c->nfixed?sweeps:0)){c->lastAtom=k;return 1;}
    }
    return 0;
}
/* Two-coordinate proposal for a nearly antipodal pair. At a
   singular or constrained optimum put the mass on one endpoint.
   In both callers only a subsequent integer ratio check can accept. */
static void d5f_pair_step(int *i,int *j,int64_t x,int64_t y,int64_t u,int cap){
    const int64_t S=d5f_scale,d=S*S-u*u,p=x*S-y*u,q=y*S-x*u;
    if(d>0 && p>0 && q>0) {
        *i=(int)d5f_mn(cap,(p+d/2)/d);
        *j=(int)d5f_mn(cap,(q+d/2)/d);
    } else {
        *i=(int)(x>=y && x>0?d5f_mn(cap,(x+S/2)/S):0);
        *j=(int)(y>x && y>0?d5f_mn(cap,(y+S/2)/S):0);
    }
}
static int d5f_gram_shape(D5fCycleCover *c,const int *lo,const int *hi){
    const int n=c->n,S=d5f_scale;int L[11][11],H[11][11],C[11][11],co[11][3],er[11];
    if(n>11)return 0;
    for(int i=0;i<n;++i)for(int j=0;j<n;++j){L[i][j]=i==j?S:-S/2;H[i][j]=i==j?S:S/2;}
    int width=0;for(int i=0;i<n;++i)if(hi[i]-lo[i]>width)width=hi[i]-lo[i];
    for(int i=0;i<n;++i){int j=(i+1)%n;
        L[i][j]=L[j][i]=-c->coshi[lo[i]];H[i][j]=H[j][i]=-c->coslo[hi[i]];}
    for(int i=0;i<n;++i){int a=(i+n-1)%n,b=(i+1)%n;
        int u=-H[a][i],v=-H[b][i];
        int snu=d5f_sqrt_bound((int64_t)S*S-(int64_t)u*u,S);
        int snv=d5f_sqrt_bound((int64_t)S*S-(int64_t)v*v,S);
        int r=snv*256/S+1,t=snu*256/S+1,k=(int)(((int64_t)r*u+(int64_t)t*v+S/2)/S);
        co[i][0]=r;co[i][1]=k;co[i][2]=t;
        int64_t K=((int64_t)r*r+(int64_t)t*t+(int64_t)k*k+(int64_t)r*t)*S-2LL*k*((int64_t)r*u+(int64_t)t*v);
        if(K<0)return 1;
        er[i]=d5f_sqrt_bound(K*S,(r+t+k)*S);}
    int maxSweep=width<=2?8:(width<=8?4:2);
    for(int sweep=0;sweep<maxSweep;++sweep){int changed=0;
        for(int i=0;i<n;++i){int v[3]={(i+n-1)%n,i,(i+1)%n};const int *a=co[i];
            for(int j=0;j<n;++j){int64_t l=0,h=0;for(int k=0;k<3;++k){l+=(int64_t)a[k]*L[v[k]][j];h+=(int64_t)a[k]*H[v[k]][j];}
                for(int k=0;k<3;++k){if(!a[k])continue;int b=v[k];
                    int64_t x=d5f_down(-(int64_t)er[i]-h+(int64_t)a[k]*H[b][j],a[k]);
                    int64_t y=d5f_up((int64_t)er[i]-l+(int64_t)a[k]*L[b][j],a[k]);
                    if(x>L[b][j]){L[b][j]=L[j][b]=(int)x;changed=1;}
                    if(y<H[b][j]){H[b][j]=H[j][b]=(int)y;changed=1;}
                    if(L[b][j]>H[b][j])return 1;}}}
        if(!changed)break;
    }
    /* Each chord of an odd cycle has one even and one odd arc.
       The alternating walks end at the vertex and its antipode
       respectively. Cap upper lengths at pi before taking cosines. */
    if(c->chord) {
        int sum=0,d=3*c->B;
        for(int i=0;i<n;++i)sum+=hi[i];
        for(int i=0;i<n;++i) {
            int arc=0;
            for(int k=2;k<n-1;k+=2) {
                int j=(i+k)%n;
                arc+=hi[(i+k-2)%n]+hi[(i+k-1)%n];
                int s=arc<d?arc:d,u=sum-arc<d?d-(sum-arc):0;
                int low=2*s<=d?d5f_coslo(s,d):-d5f_downcos(d-s,d);
                int high=2*u<=d?d5f_downcos(u,d):-d5f_coslo(d-u,d);
                if(low>L[i][j])L[i][j]=L[j][i]=low;
                if(high<H[i][j])H[i][j]=H[j][i]=high;
                if(L[i][j]>H[i][j])return 1;
            }
        }
    }
    /* Full quadratic check retains all negative off-cycle terms. */
    for(int i=0;i<n;++i)for(int j=0;j<n;++j) {
        if(i==j)C[i][j]=S;
        else if(c->chord && L[i][j]>=-S/2 && H[i][j]<=S/2) {
            int a=L[i][j],b=H[i][j],x=a>0?a:b<0?-b:0,y=b>-a?b:-a;
            C[i][j]=c->chord[501*(1000*x/S)+(1000*y+S-1)/S];
        }
        else if(c->projective)C[i][j]=c->projective[d5f_mn(S,d5f_mx(-L[i][j],H[i][j]))];
        else C[i][j]=d5f_qinterval(L[i][j],H[i][j]);
    }
    int w[11];for(int j=0;j<n;++j)w[j]=1000;
    for(int k=0;k<8;++k){
        int64_t a=0,b=0;
        for(int i=0;i<n;++i){a+=w[i];for(int j=0;j<n;++j)b+=(int64_t)C[i][j]*w[i]*w[j];}
        if(a&&1000LL*S*a*a>=(int64_t)c->goal*b)return 2;
        for(int i=0;i<n;++i){int j=(2*i+k)%n;int64_t v=0;for(int z=0;z<n;++z)if(z!=j)v+=(int64_t)C[j][z]*w[z];
            int y=1000-(int)(v/S);w[j]=y<0?0:(y>2000?2000:y);}
        /* Near an antipodal pair, propose both weights from the same
           2-by-2 system. Only the quadratic check above can accept. */
        /* Keep the earlier clipped witnesses reproducible. The tighter
           seven-cycle cover also uses the joint proposals. */
        if((n==5 && c->chord) ||
           (n==7 && c->projective && !c->chord && c->goal>3900))for(int i=0;i<n;++i) {
            int j=(i+1)%n,u=C[i][j];
            if(u<S/2)continue;
            int64_t x=1000LL*S,y=x;
            for(int z=0;z<n;++z)if(z!=i && z!=j) {
                x-=(int64_t)C[i][z]*w[z];
                y-=(int64_t)C[j][z]*w[z];
            }
            d5f_pair_step(&w[j],&w[i],y,x,u,2000);
        }
    }
    if(n<=11){
        if(d5f_spec_rescale_box(c,lo,hi,L,H))return 1;
        if(c->natoms>0 && width<2 && d5f_atom_rescale(c,L,H,16))return 1;
        if(width<2 || (n<=9 && width<=c->B/8 && c->seen>=c->nextCert)){
            c->nextCert=c->seen+2048ULL;
            int Lr[11][11],Hr[11][11];
            for(int i=0;i<n;++i)for(int j=0;j<n;++j){Lr[i][j]=i==j?S:-S/2;Hr[i][j]=i==j?S:S/2;}
            for(int i=0;i<n;++i){int j=(i+1)%n;Lr[i][j]=Lr[j][i]=-c->coshi[lo[i]];Hr[i][j]=Hr[j][i]=-c->coslo[hi[i]];}
            if(d5f_gram_cert(c,lo,hi,Lr,Hr,width<2?1200:96))return 1;
            if(width<2 && d5f_gram_cert(c,lo,hi,L,H,1200))return 1;
            if(width<2 && d5f_gram_cert(c,lo,hi,L,H,5000))return 1;
        }
#ifdef D5F_ONLY_CYCLE_COVER
        if(width<=c->B/8 && c->harvest && c->harvest(c,lo,hi,L,H))return 1;
#endif
    }
    return 0;
}

static int d5f_longbox(D5fCycleCover *c,const int *low,const int *upper) {
    const int n=c->n,B=c->B;
    int lo[41],hi[41],q[41],sum=0,suma=0,wide=0,t=0;
    ++c->seen;if(c->limit && c->seen>c->limit)return -1;
#if D5F_HAS_THREADS
    if(c->par && (c->seen&511ULL)==0 && d5f_g_ws_failed(c->par))return 1;
#endif
    for(int i=0;i<n;++i){lo[i]=low[i];hi[i]=upper[i];}
    d5f_orient(n,lo,hi);
    for(int i=0;i<n;++i){if(lo[i]>hi[i]){++c->empty;return 1;}sum+=hi[i];suma+=c->coslo[hi[i]];}
    if(sum<3*B||suma>n*c->mean){++c->empty;return 1;}
    for(int i=0;i<n;++i){
        int a=B-hi[(i+n-1)%n],b=B-hi[(i+1)%n],d=3*B-sum+hi[i];
        if(a>lo[i])lo[i]=a;
        if(b>lo[i])lo[i]=b;
        if(d>lo[i])lo[i]=d;
        int maxCos=n*c->mean-(suma-c->coslo[hi[i]]);
        while(lo[i]<hi[i] && c->coslo[lo[i]+1]>maxCos)++lo[i];
        if(lo[i]>hi[i]||c->coslo[hi[i]]>maxCos){++c->empty;return 1;}
        q[i]=c->q[lo[i]];
        if(hi[i]-lo[i]>wide){wide=hi[i]-lo[i];t=i;}
    }
    int w[41];
    if((!c->projective && d5f_cycle_hbox(c,lo,hi))||d5f_csample(q,n,c->goal,9,w)||d5f_edge_groups(q,n,c->goal)){++c->witness;return 1;}
    int doGram=(n<=11)&&(n==11?wide<=4:wide<=B/4);
    if(d5f_filter(c,hi)||(n<=11&&!doGram&&wide<=B/4&&d5f_spec_rescale_box(c,lo,hi,0,0))){++c->empty;return 1;}
    if(c->natoms>0 && wide<=B/2 && d5f_atom_separate(c,lo,hi)){++c->empty;return 1;}
    if(doGram){int kind=d5f_gram_shape(c,lo,hi);if(kind==1){++c->empty;return 1;}if(kind==2){++c->witness;return 1;}}
    if(wide<2){for(int i=0;i<n;++i){c->bad[i]=lo[i];c->hi[i]=hi[i];}return 0;}
    int mid=(lo[t]+hi[t])/2,save=hi[t];
#if D5F_HAS_THREADS
    if(c->par && wide>=4 && d5f_g_ws_should(c->par)){
        int rLo[11];
        for(int i=0;i<n;++i)rLo[i]=lo[i];
        rLo[t]=mid;
        if(d5f_g_ws_push(c->par,n,rLo,hi)){
            hi[t]=mid;
            return d5f_longbox(c,lo,hi);
        }
    }
#endif
    hi[t]=mid;
    int rc=d5f_longbox(c,lo,hi);if(rc!=1)return rc;
    hi[t]=save;lo[t]=mid;return d5f_longbox(c,lo,hi);
}
#if D5F_HAS_THREADS
static int d5f_ws_run(void *wcPtr,const int *lo,const int *hi,void *pool){
    D5fCycleCover *wc=(D5fCycleCover *)wcPtr;
    wc->par=pool;
    return d5f_longbox(wc,lo,hi);
}
static void *d5f_ws_alloc(const void *protoPtr){
    const D5fCycleCover *proto=(const D5fCycleCover *)protoPtr;
    D5fCycleCover *wc=(D5fCycleCover *)malloc(sizeof(*wc));
    if(!wc)return 0;
    *wc=*proto;
    wc->seen=wc->witness=wc->empty=0;wc->dynPos=0;wc->nextCert=0;wc->par=0;
    return wc;
}
static void d5f_ws_merge_free(void *protoPtr,void *wcPtr,int failRc){
    D5fCycleCover *proto=(D5fCycleCover *)protoPtr,*wc=(D5fCycleCover *)wcPtr;
    proto->seen+=wc->seen;proto->witness+=wc->witness;proto->empty+=wc->empty;proto->dynPos+=wc->dynPos;
    if(wc->natoms>proto->natoms)proto->natoms=wc->natoms;
    if(failRc!=1 && proto->hi[0]==0)for(int i=0;i<proto->n;++i){proto->bad[i]=wc->bad[i];proto->hi[i]=wc->hi[i];}
    free(wc);
}
static int d5f_gpu_leaf_cb(void *ctxPtr,const int *lo,const int *hi){
    D5fCycleCover *c=(D5fCycleCover *)ctxPtr;
    unsigned long long savedLimit=c->limit;
    c->limit=0;
    int rc=d5f_longbox(c,lo,hi);
    c->limit=savedLimit;
    return rc;
}
static int d5f_gpu_harvest_cb(void *ctxPtr,const int *lo,const int *hi,int maxIter,
                              int *outNatoms,const int64_t **outCt,const int64_t **outCf,
                              const unsigned char **outBoxOk){
    D5fCycleCover *c=(D5fCycleCover *)ctxPtr;
    int ok=0;
    if(lo && hi && maxIter>0){
        const int n=c->n,S=d5f_scale;
        int Lr[11][11],Hr[11][11];
        for(int i=0;i<n;++i)for(int j=0;j<n;++j){Lr[i][j]=i==j?S:-S/2;Hr[i][j]=i==j?S:S/2;}
        for(int i=0;i<n;++i){int j=(i+1)%n;Lr[i][j]=Lr[j][i]=-c->coshi[lo[i]];Hr[i][j]=Hr[j][i]=-c->coslo[hi[i]];}
        ok=d5f_gram_cert(c,lo,hi,Lr,Hr,maxIter);
    }
    if(outNatoms)*outNatoms=c->natoms;
    if(outCt)*outCt=c->ct;
    if(outCf)*outCf=&c->cf[0][0];
    if(outBoxOk)*outBoxOk=c->boxOk;
    return ok;
}
#endif
/* A non-null prefix supplies a different even kernel. The quartic
   harmonic bank and the GPU code both specialize to q and must be skipped. */
static int d5f_kernel_chords(int n,int B,int goal,unsigned long long limit,const int *prefix,const int *chord) {
    if(chord && (!prefix || n>11))return 2;
    if(n<5||n>41||!(n&1)||B<4||B>1024||goal<1000||goal>22000)return 2;
    D5fCycleCover *c=(D5fCycleCover *)calloc(1,sizeof(*c));
    if(!c)return 1;
    c->n=n;c->B=B;c->goal=goal;c->mean=d5f_exact_mean(n);c->limit=limit;c->projective=prefix;c->chord=chord;
    int gap=1;while(6*(gap+2)<n)gap+=2;
    c->su=d5f_coslo(gap,n);c->sl=d5f_downcos(gap+2,n);
    c->q=(int *)malloc((size_t)(B+1)*sizeof(int));c->coslo=(int *)malloc((size_t)(B+1)*sizeof(int));
    c->coshi=(int *)malloc((size_t)(B+1)*sizeof(int));
    if(!c->q||!c->coslo||!c->coshi||!d5f_atoms_init(c)){free(c->q);free(c->coslo);free(c->coshi);free(c);return 1;}
    for(int i=0;i<=B;++i){c->coslo[i]=d5f_coslo(i,3*B);c->coshi[i]=d5f_downcos(i,3*B);c->q[i]=prefix?prefix[d5f_mn(d5f_scale,c->coshi[i])]:d5f_qup(c->coshi[i]);}
    d5f_spec_init(c);
    if(!prefix && !d5f_cycle_hinit(c)){free(c->q);free(c->coslo);free(c->coshi);free(c);return 1;}
    int lo[41]={0},hi[41];for(int i=0;i<n;++i)hi[i]=B;
    int rc=1,usedThreads=1;
    const char *backendTag="cpu";
#if D5F_HAS_THREADS
    D5fGpuCoverOut gout;
    memset(&gout,0,sizeof(gout));
    int ranGpu=0;
    if(!prefix && n<=11 && d5f_g_gpu_exec){
        D5fGpuCoverIn gin;
        gin.n=n;gin.B=B;gin.goal=goal;gin.mean=c->mean;gin.sl=c->sl;gin.su=c->su;
        gin.nhbox=c->hbank->nhbox;gin.natoms=c->natoms;gin.nfixed=c->nfixed;
        gin.limit=limit;gin.q=c->q;gin.coslo=c->coslo;gin.coshi=c->coshi;
        gin.hbase=c->hbank->hbase;gin.htab=&c->hbank->htab[0][0][0];gin.lg=c->hbank->lg;
        gin.ct=c->ct;gin.cf=&c->cf[0][0];gin.boxOk=c->boxOk;
        gin.specR=c->specR;gin.specNorm=c->specNorm;
        int grc=d5f_g_gpu_exec(&gin,c,d5f_gpu_leaf_cb,d5f_gpu_harvest_cb,&gout);
        if(grc!=2){
            ranGpu=1;rc=grc;usedThreads=0;
            c->seen+=gout.seen;c->witness+=gout.witness;c->empty+=gout.empty;
            c->dynPos+=gout.dynPos;
            if(gout.natoms>c->natoms)c->natoms=gout.natoms;
            if(gout.backend[0])backendTag=gout.backend;
            if(rc==0 && c->hi[0]==0)for(int i=0;i<n;++i){c->bad[i]=gout.bad[i];c->hi[i]=gout.hi[i];}
        }
    }
    if(!ranGpu && n<=11 && d5f_g_ws_exec)rc=d5f_g_ws_exec(n,B,c,&usedThreads,d5f_ws_run,d5f_ws_alloc,d5f_ws_merge_free);
    else if(!ranGpu)
#endif
    rc=d5f_longbox(c,lo,hi);
    /* Prefix covers are CPU trees. Successful splits must always have
       two children, even if the siblings ran on different workers. */
    if(prefix && rc==1 && (!(c->seen&1ULL) || c->witness>c->seen/2+1 ||
                           c->empty!=c->seen/2+1-c->witness)){
        puts("INVALID incomplete angular tree");
        rc=2;
    }
    printf("cycle=%d rational weight cover B=%d target=%d/1000 covered=%d visited=%llu witnessed=%llu empty=%llu atoms=%d dyn=%llu threads=%d backend=%s\n",n,B,goal,rc==1,c->seen,c->witness,c->empty,c->natoms,c->dynPos,usedThreads,backendTag);
    fflush(stdout);
    if(rc==0){printf("UNRESOLVED intervals");for(int i=0;i<n;++i)printf(" [%d,%d]",c->bad[i],c->hi[i]);puts("");}
    if(rc<0)puts("UNRESOLVED node budget.");
    free(c->hbank);free(c->q);free(c->coslo);free(c->coshi);free(c);
    return rc==1?0:2;
}
static int d5f_longcover(int n,int B,int goal,unsigned long long limit) {
    return d5f_kernel_chords(n,B,goal,limit,NULL,NULL);
}
static int d5f_kernel_cover(int n,int B,int goal,unsigned long long limit,const int *prefix) {
    return d5f_kernel_chords(n,B,goal,limit,prefix,NULL);
}
#ifndef D5F_ONLY_CYCLE_COVER

typedef struct { int all[8], closed[8], printed; } D5fCounts;
static void d5f_census(int left,int least,int p,int c,int n5,int pent,int list,int *parts,D5fCounts *out) {
    if(!left) {
        if(c<1||c>7||!(c&1)) return;
        int64_t denom=97LL*d5f_scale;
        int64_t paid=(int64_t)p*denom + (int64_t)n5*97*pent +
            (int64_t)(41-2*p-5*n5)*48*d5f_scale;
        ++out->all[c]; if(paid<=21*denom) return;
        ++out->closed[c];
        if(list) { printf("EXCLUDED paired=%d cycles=",p);for(int i=0;i<c;++i) printf("%s%d",i?"+":"",parts[i]);
            printf(" capacity_lower=%lld/%lld >21\n",(long long)paid,(long long)denom); }
        return;
    }
    for(int j=least;j<=left&&c<7;j+=2) {parts[c]=j;d5f_census(left-j,j,p,c+1,n5+(j==5),pent,list,parts,out);}
}
static int d5f_families(int B,int list) {
    int pent=0,parts[8];D5fCounts out={{0},{0},0};
    if(!d5f_pentagon(B,&pent,NULL)) return 1;
    printf("5-cycle certified contribution >= %d/%d (angular grid %d, closed cover).\n",pent,d5f_scale,B);
    for(int p=0;p<=18;++p) d5f_census(41-2*p,5,p,0,0,pent,list,parts,&out);
    int count=0,closed=0;
    for(int j=1;j<=7;j+=2){printf("cycles=%d types=%d excluded=%d remain=%d\n",j,out.all[j],out.closed[j],out.all[j]-out.closed[j]);count+=out.all[j];closed+=out.closed[j];}
    if(count!=209||out.all[1]!=19||out.all[3]!=123||out.all[5]!=60||out.all[7]!=7) return 1;
    printf("Full cycle types excluded %d/%d at 1/2. Other cycle types and branching graphs require further arguments.\n",closed,count);
    return 0;
}
/* Two witnesses valid for every possible value of the shallowest deep edge.
   The first selects a single edge and an independent set, the second uses
   equal weights and convexity of q on the range of all edge magnitudes. */
static int d5f_min_edge(int n,int A){
    const int S=d5f_scale,step=20;int best=d5f_inf;
    for(int l=S/2;l<=86603;l+=step){
        if(l>A)continue;
        int u=l+step;
        int M=(l+d5f_sqrtup(3LL*((int64_t)S*S-(int64_t)l*l))+1)/2;
        int x=d5f_qup(l),y=d5f_qup(M),q=y;
        if(M>l&&A<M)q=x+(int)d5f_ceil((int64_t)(y-x)*(A-l),M-l);
        int v=(n-3)*S/2+(int)(2LL*S*S/(S+d5f_qup(u)));
        int eq=(int)((int64_t)n*S*S/(S+2*q));if(eq>v)v=eq;
        if(v<best)best=v;
    }
    return best;
}
/* Certificates used in the stable regular-pentagon calculation and in the
   elementary cap bound. Scaled inequalities use exact integer margins. */
static int d5f_shape_constants(void){
    /* sqrt((6/5)*(162/35)) < 12/5, and ((.5+.01)/.95)^2 < .29. */
    if(6*162*25>=12*12*5*35||51*51*100>=29*95*95)return 0;
    /* q'=(16t^3-2t)/3. At .51 its positive maximum is <3/8; the
       interior negative minimum has magnitude <= 2/(9 sqrt(6)) < .1. */
    if(8LL*(16LL*51*51*51-2LL*51*10000)>=9LL*1000000)return 0;
    if(5LL*(16LL*83*83*83-2LL*83*10000)>=39LL*1000000)return 0;
    /* |q'(.28)| < .1; q' increases from .28 to .34. */
    if(10LL*(2LL*28*10000-16LL*28*28*28)>=3LL*1000000)return 0;
    /* Error <= .405+.1944=.5994; strict cross-term saving >= .624. */
    if(4050+1944>=6240)return 0;
    /* A slab of width d=1/1000 projects to a legal planar pentagon with
       pointwise chord error <= d+21d^2 (<.001022), and Gram error <=42d^2.
       Squared projection of each outsider is <.329. Its total trace >4.8.
       All constants below are exact rational comparisons. */
    if(1000+21>=1022 || 530000-42<=529000)return 0;
    if(2LL*501022*501022*1000>=329LL*1529000*1000000)return 0;
    /* Twice the cross error is already counted. All three terms *1e9. */
    if(40500LL*1022+45000LL*42>=62400000LL)return 0;
    /* Explicit realizable heptagon. The first product lies below -.838.
       All nonedges are shallow. Thus q(g1)+q(g2)+q(g3)>3/8 by q>=-1/48. */
    {const int S=d5f_scale;int lo[4]={0},hi[4]={0};
     for(int i=1;i<=3;++i){lo[i]=d5f_coslo(i,7);hi[i]=d5f_downcos(i,7);}
     if(91*lo[1]+9*lo[3]<=838*S/10 ||
        91*lo[2]-9*hi[1]<-50*S || 91*hi[2]-9*lo[1]>50*S ||
        -91*hi[3]+9*lo[2]<-50*S || -91*lo[3]+9*hi[2]>50*S)return 0;
     const int64_t a=838*838;
     if(4*a*(4*a-1000000)<=5LL*1000000*1000000)return 0;}
    /* Near D5 with one line omitted. K=1002/1000. Any compatible
       direction has c=max(|sqrt(2)x_3|,...,|sqrt(2)x_5|)<.006.
       The two remaining absolute coordinates exceed .997; signs agree.
       Its chord radius about the missing line is strictly below .008. */
    if(5LL*1002*1002>=8LL*1000*1000 ||
       4LL*(1002*1002-1000*1000)>=3LL*1002*6 ||
       2*1000*1000-1002*1002-3*6*6<=997*997 ||
       2*997<=1002 || 2*3*3+3*6*6>=2*8*8 || 500+2*8>=530)return 0;
    /* S^3: 24 (t+1)(t+.5)^2(t-1/3) = a linear combination of
       U0=1,U1=2t,U2=4t^2-1,U3=8t^3-4t,U4=16t^4-12t^2+1.
       Test after scaling by a further factor of two. */
    for(int t=-2;t<=2;++t){
        int x=t*t,y=x*x;
        const int left=4*(t+1)*(2*t+1)*(2*t+1)*(3*t-1);
        int u1=2*t,u2=4*x-1,u3=8*x*t-4*t,u4=16*y-12*x+1;
        /* Coefficients of the five Chebyshev polynomials of the second kind. */
        if(left!=9+16*u1+16*u2+10*u3+3*u4)return 0;
    }
    return 1;
}

#include "d5_pair3_replay.inc"
#include "d5_exchange_n43.inc"
#include "d5_odd_matching.inc"
#include "d5_pentagon_path.inc"
#include "d5_cyclic_neighborhood.inc"
#include "d5_frame_transport.inc"
#include "d5_exchange_branches.inc"
enum { D5F_ONLY_BRANCH_CENSUS=4 };
static int d5f_whole_census(int flags) {
    D5fTails *ts=(D5fTails *)calloc(1,sizeof(*ts));if(!ts)return 1;
    for(int n=5;n<=41;n+=2)ts->bound[n]=48*n*d5f_scale/97;
    int pass=d5f_shape_constants() && d5f_cover(384,2910,1)==0 && d5f_longcover(7,192,3690,500000000ULL)==0 &&
        d5f_longcover(9,128,4685,500000000ULL)==0 && d5f_longcover(11,128,5600,500000000ULL)==0;
    if(!pass||!d5m_proof(ts->match,0)){free(ts);return 1;}
    /* The isolated-cycle refinements below are not inputs to either
       branch census. Their proofs are required on the full route. */
    if(flags!=D5F_ONLY_BRANCH_CENSUS && (!p5_proof()||!d5r_verify()||!tr_proof())){free(ts);return 1;}
    for(int n=7;n<=41;n+=2){int b=d5f_min_edge(n,d5f_exact_mean(n));if(b>ts->bound[n])ts->bound[n]=b;}
    ts->bound[5]=291000;ts->bound[7]=369000;ts->bound[9]=468500;ts->bound[11]=560000;
    D5fPair3Ctx p3={0};
    if(!d5p3_init(&p3,ts->bound)){free(ts);return 1;}
    for(size_t i=0;i<sizeof(d5f_certificates)/sizeof(d5f_certificates[0]);++i){int b=0,high=0;const D5fEnergy *w=&d5f_certificates[i];
        if(!d5f_energy(w,&b,&high,1)){d5p3_free(&p3);free(ts);return 1;}
        if(b>ts->bound[w->n])ts->bound[w->n]=b;
        d5p3_add_harm(&p3,w->n,w->h,high);}
    for(size_t i=0;i<sizeof(d5f_cover_harmonics)/sizeof(d5f_cover_harmonics[0]);++i){int b=0,high=0;const D5fEnergy *w=&d5f_cover_harmonics[i];
        if(!d5f_energy(w,&b,&high,0)){d5p3_free(&p3);free(ts);return 1;}
        d5p3_add_harm(&p3,w->n,w->h,high);}
    for(size_t i=0;i<sizeof(d5f_long_harmonics)/sizeof(d5f_long_harmonics[0]);++i){int b=0,high=0;const D5fEnergy *w=&d5f_long_harmonics[i];
        if(!d5f_energy(w,&b,&high,0)){d5p3_free(&p3);free(ts);return 1;}
        d5p3_add_harm(&p3,w->n,w->h,high);}
    D5fTail init={0};d5f_tails(ts,0,5,init);
    if(ts->bad){d5p3_free(&p3);free(ts);return 1;}
    if(flags==D5F_ONLY_BRANCH_CENSUS) {
        const int ok=d5f_branchcensus(ts,1) && d5f_branchcensus(ts,2);
        d5p3_free(&p3);
        free(ts);
        return !ok;
    }
    int all[8]={0},no[8]={0},total=0,closed=0,closedPair3=0;for(int i=0;i<ts->nt[41];++i){
        D5fTail s=ts->tail[41][i];if(s.nc<1||s.nc>7||!(s.nc&1)){d5p3_free(&p3);free(ts);return 1;}
        ++all[s.nc];++total;
        int lower=s.p*d5f_scale+s.credit;
        int cut=(int64_t)lower>21LL*d5f_scale, viaP3=0, p3nodes=0, sCap=867;
        int pentagon=(s.nc==1 && s.L[0]==5 && s.p==18);
        int transport=s.nc==1 && s.L[0]>=TR_FIRST && 2*s.p+s.L[0]==41;
        if(pentagon||transport)cut=1;
        if(!cut && s.nc==1){
            sCap=(int)d5f_mn(tr_min_cap(s.L[0]),d5p3_single_min_cap(&p3,s.p,s.L[0]));
            for(int j=0;j<D5M_COUNT;++j)sCap=(int)d5f_mn(sCap,ts->match[j].ceiling[s.L[0]]);
            if(sCap<=866){int wl=s.p*d5f_scale+d5p3_weak_milli(s.L[0],sCap);if(wl>lower)lower=wl;}
        }
        if(!cut && s.nc==3 && d5p3_exclude_triple(&p3,s.p,s.L,&p3nodes)){cut=1;viaP3=1;++closedPair3;}
        int alt=0,altCredit=0;
        if(!cut)for(int j=0;j<D5M_COUNT;++j){
            int value=d5m_tail_credit(&ts->match[j],&s);
            if(value>ts->match[j].budget){cut=1;alt=j+1;altCredit=value;break;}
        }
        if(cut){++no[s.nc];++closed;}
        if(flags&2){printf("FAMILY p=%d lengths=",s.p);for(int a=0;a<s.nc;++a)printf("%s%d",a?"+":"",s.L[a]);
            if(pentagon)puts(" outcome=EXCLUDED_PENTAGON_PATH");
            else if(transport)puts(" outcome=EXCLUDED_FRAME_TRANSPORT");
            else if(alt)printf(" energy=%d/%d budget=%d/%d outcome=EXCLUDED_MATCHING_%d\n",altCredit,d5f_scale,ts->match[alt-1].budget,d5f_scale,alt);
            else if(viaP3)printf(" lower=%d/%d pair3_nodes=%d outcome=EXCLUDED_PAIR3\n",lower,d5f_scale,p3nodes);
            else if(!cut&&s.nc==1&&sCap<=866&&fw_max_floor(s.L[0]))
                printf(" lower=%d/%d min_edge_below=%d/1000 max_edge_above=%d/1000 outcome=OPEN\n",
                    lower,d5f_scale,sCap,fw_max_floor(s.L[0]));
            else if(!cut&&s.nc==1&&sCap<=866)printf(" lower=%d/%d min_edge_below=%d/1000 outcome=OPEN\n",lower,d5f_scale,sCap);
            else printf(" lower=%d/%d outcome=%s\n",lower,d5f_scale,cut?"EXCLUDED":"OPEN");}
    }
    d5p3_free(&p3);
    for(int i=1;i<8;i+=2)printf("cycle_components=%d excluded=%d total=%d remain=%d\n",i,no[i],all[i],all[i]-no[i]);
    printf("Complete cycle types: excluded=%d (pair3_deg10=%d), remain=%d, total=%d at 1/2.\n",closed,closedPair3,total-closed,total);
    if(total!=209||all[1]!=19||all[3]!=123||all[5]!=60||all[7]!=7||no[1]<14||no[3]!=123||no[5]!=60||no[7]!=7||closed<204)pass=0;
    if((flags&1) && (!d5f_branchcensus(ts,1)||!d5f_branchcensus(ts,2)))pass=0;
    free(ts);return pass?0:1;
}
#endif
#endif
