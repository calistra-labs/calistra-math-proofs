/* Lower bound on the ordered correction to the quartic dual,
   in millionths of its degree-four coefficient, when B-(m-1)/2
   lines are paired. See QuarticKissing.md. */
#ifndef CALISTRA_QUARTIC_FRAME_H
#define CALISTRA_QUARTIC_FRAME_H

enum { QF_CELLS=1024 };
/* A circumscribed octant cover. For u>=v>=0 the support of
   (1,1/4),(86/100,60/100) dominates sqrt(u^2+v^2). */
static long long qf_norm(long long u,long long v){
    if(u<0)u=-u;
    if(u<v){long long x=u;u=v;v=x;}
    long long a=100*u+25*v,b=86*u+60*v;
    return ((a>b?a:b)+99999)/100000;
}
/* Smallest integral radii for the degree-two and degree-four
   support bounds. The energy budget is given in millionths. */
typedef struct {int dim,m,s,v;} QfFrame;
static QfFrame qf_frame(int dim,int m,int budget){
    QfFrame f={dim,m,0,0};
    if(budget<=0 || budget>1000000 || (dim!=6 && dim!=7) ||
       m<21 || m>41 || !(m&1)){
        f.dim=0;
        return f;
    }
    while(f.s*f.s*dim*(20-dim)<3*(dim+4)*(dim-1)*budget)f.s++;
    while(f.v*f.v*3*(dim+2)*(dim+4)<4*(dim*dim-1)*budget)f.v++;
    return f;
}
static int qf_price(int l,QfFrame f){
    const int dim=f.dim,m=f.m;
    if(l<0 || l>=QF_CELLS || (dim!=6 && dim!=7))return 0;
    if(m<21 || m>41 || !(m&1))return 0;
    const int depth=2048-3*(l+1);
    const int w=2*depth*depth-2048*2048;
    if(w<=0 || depth<=0)return 0;
    /* Bounds on the second and fourth harmonic errors, times 1000.
       The same weighted code occurs in both errors. */
    const int six=dim==6,mu=six?6:9;
    const int s=f.s,v=f.v;
    const int num=six?7:13,den=six?15:33;
    long long best=0;
    for(int k=75;k<100;k++){
        /* Tangent at c=k/100, A rounded down and B rounded up.
           A=3/c-5+2c, B=1/c^3-2/c+1. Scale 10^5. */
        long long a=100000LL*(30000-500*k+2*k*k)/(100*k);
        long long b=(100000LL*(1000000-200*k*k+k*k*k)+k*k*k-1)/(k*k*k);
        if(1024*a<=3*(l+1)*b)continue;
        long long least=10000000;
        for(int h=3*l;h<=3*(l+1);h+=3){
            /* h/1024 is the squared norm of the sum. The expression
               is concave, so testing both endpoints suffices. */
            long long y=(40LL*h*h*b+1048575)/1048576;
            long long x=40LL*h*a/1024-y,z=3*y;
            long long e=qf_norm((x*den-z*num)*s,z*v*den);
            long long total=x*mu-z-(e+den-1)/den;
            long long loss=(10*(m/2)*a*a+4*b-1)/(4*b);
            long long t=total-loss;
            if(t<least)least=t;
        }
        if(least>best)best=least;
    }
    /* Lower bounds for 2m/(floor(m/2)*24*a4). */
    int scale=2000*m*(six?12:99)/((m/2)*24*(six?7:64));
    return (int)(best*w*scale/(1000LL*2048*2048));
}
#endif
