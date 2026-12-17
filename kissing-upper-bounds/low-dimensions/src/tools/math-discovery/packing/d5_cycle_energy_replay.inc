/* Exact interval replay of positive cyclic harmonic squares. No solver calls. */
#ifndef D5_CYCLE_ENERGY_REPLAY_H
#define D5_CYCLE_ENERGY_REPLAY_H
#define D5F_E INT64_C(100000000)
typedef struct {int n,h,degree;int v[252];} D5fEnergy;
static int64_t d5f_fl(int64_t a,int64_t b){int64_t m=a%b;return a/b-(m<0);}
static int64_t d5f_ce(int64_t a,int64_t b){int64_t m=a%b;return a/b+(m>0);}
static int64_t d5f_mx(int64_t a,int64_t b){return a>b?a:b;}
static int64_t d5f_mn(int64_t a,int64_t b){return a<b?a:b;}
/* Floor of (a*b-c*d)/m, m>0. Split both products into three
   coefficients, carrying the signed remainder between divisions.
   The two radix choices and bounds are in D5OneCycle.md. */
static int64_t d5f_minor(int64_t a,int64_t b,int64_t c,int64_t d,int64_t m,int64_t r){
    int64_t x=a/r,y=b/r,z=c/r,w=d/r;
    a%=r;b%=r;c%=r;d%=r;
    int64_t hi=x*y-z*w;
    int64_t mid=(hi%m)*r+x*b+y*a-z*d-w*c;
    int64_t low=(mid%m)*r+a*b-c*d;
    return ((hi/m)*r+mid/m)*r+d5f_fl(low,m);
}
static int64_t d5f_epoint(int64_t x,int deg,const int64_t *C,const int64_t *H){
    const int64_t E=D5F_E;
    int64_t z0=x*x/E,z1=d5f_ce(x*x,E);
    int64_t out=d5f_ce(4*d5f_ce(z1*z1,E)-z0,3);
    int64_t oldl=E,oldu=E,l=x,u=x;
    for(int k=1;k<=deg;++k){
        int64_t a=d5f_mx(d5f_mx(C[k]*l,C[k]*u),d5f_mx(H[k]*l,H[k]*u));
        out+=d5f_ce(a,E);
        if(k<deg){int64_t xl=d5f_fl(d5f_mn(x*l,x*u),E),xu=d5f_ce(d5f_mx(x*l,x*u),E);
            int64_t v=d5f_fl((2*k+3)*xl-k*oldu,k+3),w=d5f_ce((2*k+3)*xu-k*oldl,k+3);
            oldl=l;oldu=u;l=d5f_mx(v,-E);u=d5f_mn(w,E);}
    }
    return out;
}
typedef struct {int64_t coeff[21][13],upper[21][13],total;} D5fHarmonics;
static int d5f_hsetup(const D5fEnergy *w,D5fHarmonics *f){
    const int n=w->n,h=n/2,K=w->degree;const int64_t E=D5F_E;
    if(n<5||n>41||!(n&1)||K<1||K>12||w->h<500||w->h>865)return 0;
    int64_t (*coeff)[13]=f->coeff,(*upper)[13]=f->upper,total=0;
    for(int k=1;k<=K;++k)for(int j=0;j<=h;++j){
        int v=w->v[(k-1)*(h+1)+j];if(v<0||v>500000)return 0;
        total+=v;if(total>500000)return 0;
        if(!v)continue;
        int c[21];d5f_correlation(n,j,c);if(c[0]<=0)return 0;
        for(int d=1;d<=h;++d){int64_t vx=2LL*v*(E/100000)*c[d];
            coeff[d][k]+=d5f_fl(vx,c[0]);upper[d][k]+=d5f_ce(vx,c[0]);}
    }
    f->total=total*(E/100000);return 1;
}
static int64_t d5f_hmax(const D5fHarmonics *f,int d,int K,int64_t low,int64_t hi){
    int64_t cur=low,best=INT64_MIN,dd=16*D5F_E;
    for(int k=1;k<=K;++k){int64_t a=d5f_mx(-f->coeff[d][k],f->upper[d][k]);dd+=a*k*k*(k-1)*(k-1);}
    for(;;){int64_t y=d5f_epoint(cur,K,f->coeff[d],f->upper[d]);if(y>best)best=y;
        if(cur==hi)break;
        cur+=D5F_E/4096;if(cur>hi)cur=hi;}
    return best+d5f_ce(dd,8LL*4096*4096);
}
static int d5f_energy(const D5fEnergy *w,int *unconditional,int *strong,int verbose){
    const int64_t E=D5F_E;const int n=w->n,h=n/2,K=w->degree,S=d5f_scale;
    D5fHarmonics f={0};if(!d5f_hsetup(w,&f))return 0;
    int l=w->h*100,m=(l+d5f_sqrtup(3LL*((int64_t)S*S-(int64_t)l*l))+1)/2;
    int64_t obj=f.total;
    for(int d=1;d<=h;++d){
        int64_t low=d==1?-(int64_t)m*(E/S):-E/2,hi=d==1?-(int64_t)l*(E/S):E/2;
        obj+=d5f_hmax(&f,d,K,low,hi);
    }
    if(E+2*obj<=0)return 0;
    *strong=(int)((int64_t)n*S*E/(E+2*obj));
    int weak=(n-3)*S/2+(int)(2LL*S*S/(S+d5f_qup(l)));
    *unconditional=weak<*strong?weak:*strong;
    if(verbose)printf("HARMONIC n=%d min=%d/1000 degree=%d energy_upper=%lld/%lld uniform=%d/%d unconditional=%d/%d\n",
        n,w->h,K,(long long)obj,(long long)E,*strong,S,*unconditional,S);
    return 1;
}
#endif
