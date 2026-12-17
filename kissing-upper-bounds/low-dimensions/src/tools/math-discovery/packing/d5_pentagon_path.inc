/* See D5PentagonPath.md for the proof. Reverse signs along the five edges.
   The resulting chain ends at the antipode. Angles are in ticks of
   pi/(180*P), arithmetic enclosures in units of 1/S. */
#ifndef D5_PENTAGON_PATH_INC
#define D5_PENTAGON_PATH_INC
enum { P5S=100000000, P5P=512, P5T=180*P5P, P5A=P5T/3, P5H=P5T/2,
       P5D=P5P/8, P5U=55*P5P+P5P/2, P5L=P5A-P5U };
typedef struct {int l,h;} P5I;
typedef struct {
    P5I cosv[P5H+1],f[P5T+1],g[P5T+1];
    unsigned long long boxes,empty,ok,fast,hard,limit;
    int flat,slack;
} P5Ctx;
static int p5_rad(int i){return (int)d5f_ce(314159266LL*i,P5T);}
static int64_t p5_up(int64_t v){return d5f_ce(v,P5S);}
static int64_t p5_dn(int64_t v){return d5f_fl(v,P5S);}
static P5I p5_cos(const P5Ctx *c,int a){
    a%=2*P5T;if(a<0)a=-a;if(a>P5T)a=2*P5T-a;
    if(a<=P5H)return c->cosv[a];
    P5I t=c->cosv[P5T-a];return (P5I){-t.h,-t.l};
}
static int p5_init(P5Ctx *c) {
    const int64_t S=P5S;
    /* 3.14159265 < pi < 3.14159266. Consecutive alternating sums
       through orders 18 and 20 bracket cosine on [0,pi/2]. */
    for(int a=0;a<=P5H;++a){
        int64_t l=314159265LL*a/P5T,h=p5_rad(a),L=S,H=S,s=S,t=S;
        int64_t z0=p5_dn(l*l),z1=p5_up(h*h);
        for(int j=1;j<=10;++j){
            int k=2*j*(2*j-1);s=p5_dn(s*z0)/k;t=d5f_ce(p5_up(t*z1),k);
            if(j&1){L-=t;H-=s;}else{if(j<10)L+=s;H+=t;}
        }
        c->cosv[a]=(P5I){(int)d5f_mx(0,L),(int)d5f_mn(S,H)};
    }
    for(int a=0;a<=P5T;++a){
        P5I r=p5_cos(c,2*a),s=p5_cos(c,4*a);
        c->f[a]=(P5I){(int)d5f_fl(2*S+3LL*r.l+s.l,6),(int)d5f_ce(2*S+3LL*r.h+s.h,6)};
        r=p5_cos(c,P5H-2*a);s=p5_cos(c,P5H-4*a);
        c->g[a]=(P5I){r.l+(int)d5f_fl(2LL*s.l,3),r.h+(int)d5f_ce(2LL*s.h,3)};
    }
    return c->cosv[P5U].h<57*S/100 && 5LL*p5_rad(P5D)<11*S/1000;
}
static P5I p5_cosrange(const P5Ctx *c,int l,int h){
    /* [-pi,pi] */
    P5I x=p5_cos(c,l),y=p5_cos(c,h);
    return (P5I){(int)d5f_mn(x.l,y.l),l<=0&&h>=0?P5S:(int)d5f_mx(x.h,y.h)};
}
static P5I p5_sinrange(const P5Ctx *c,int l,int h){return p5_cosrange(c,P5H-h,P5H-l);}
static P5I p5_times(P5I a,P5I b){
    /* The first factor is nonnegative. */
    return (P5I){(int)p5_dn((int64_t)(b.l>=0?a.l:a.h)*b.l),(int)p5_up((int64_t)(b.h>=0?a.h:a.l)*b.h)};
}
static P5I p5_slope(const P5Ctx *c,int l,int h){
    int m=(l+h)/2;int r=(int)d5f_ce(14LL*p5_rad(h-m),3);
    return (P5I){c->g[m].l-r,c->g[m].h+r};
}
/* Bound weights from planar order-four quadrature. For three consecutive
   gaps a,b,c of the other points the product-of-sines average is
   (2*cos a*cos c + cos(a+2b+c))/8. */
static int p5_plane(const P5Ctx *c,const int *l,const int *h,int separate){
    const int64_t S=P5S;P5I w[5],a[5],b[5];int pl[5],ph[5];
    for(int i=0;i<5;++i){int j=(i+1)%5;pl[i]=(int)d5f_mx(P5A,l[i]+l[j]);ph[i]=h[i]+h[j];}
    for(int i=0;i<5;++i){
        int j=(i+1)%5,k=(i+2)%5,u=(i+3)%5,v=(i+4)%5;
        P5I z=p5_cosrange(c,l[k]-h[i]-h[v],h[k]-l[i]-l[v]);
        P5I xy=p5_times(p5_cosrange(c,l[j],h[j]),p5_cosrange(c,l[u],h[u]));
        int64_t L=2LL*xy.l-z.h,H=2LL*xy.h-z.l;
        P5I d=p5_times(p5_sinrange(c,l[i],h[i]),p5_sinrange(c,l[v],h[v]));
        d=p5_times(d,p5_times(p5_sinrange(c,pl[i],ph[i]),p5_sinrange(c,pl[u],ph[u])));
        if(L<=0||d.l<=0||3*L>8LL*d.h)return 0;
        w[i]=(P5I){(int)(3*L*S/(8LL*d.h)),(int)d5f_mn(S,d5f_ce(3*H*S,8LL*d.l))};
    }
    int64_t t=INT64_MIN,half=0;
    for(int i=0;i<5;++i){
        a[i]=p5_times(p5_times(w[i],w[(i+1)%5]),p5_slope(c,l[i],h[i]));
        b[i]=p5_times(p5_times(w[i],w[(i+2)%5]),p5_slope(c,pl[i],ph[i]));
        half+=2LL*a[i].l-b[i].h;
    }
    if(separate){
        /* Negative control only. Dropping the joint restrictions
           would let each shortcut take the full angular excess. */
        int64_t all=0;
        for(int i=0;i<5;++i)all+=d5f_mx(0,b[i].l);
        return a[0].h+b[0].h+b[4].h<all;
    }
    /* T = a_i+b_i+b_(i-1) is independent of i. Compare it to all
       vertices of u_i>=0, u_i+u_(i+2)<=1. Use exact cancellation. */
    const int64_t eps=11*S/1000;
    if(half<=10*eps)return 0;
    for(int i=0;i<5;++i){
        int j=(i+1)%5,v=(i+4)%5;
        if(a[i].l<=eps)return 0;
        t=d5f_mx(t,(int64_t)a[i].l+b[i].l+b[v].l);
        if(d5f_mx(a[i].l+b[v].l,a[j].l+b[j].l)<=eps)return 0;
    }
    return t>eps;
}
enum { P5W=10000, P5_MASS_SLACK=P5S/500 };
static int p5_maxcost(const P5Ctx *c,int l,int h){
    if(l<=P5H && h>=P5H)return 0;
    return (int)d5f_mx(c->f[l].h,c->f[h].h);
}
static int64_t p5_weight_gap(const int *q,const int *w){
    const int64_t S=P5S;
    int64_t t=3*S*S;
    for(int i=0;i<5;++i){
        t-=(int64_t)w[i]*(2*P5W-w[i])*S;
        for(int j=i+1;j<5;++j)t+=2LL*w[i]*w[j]*q[i*5+j];
    }
    return t;
}
static int64_t p5_capacity(const int *q,int *w,int iters){
    const int64_t S=P5S;
    for(int i=0;i<5;++i)w[i]=6000;
    for(int it=0;it<iters;++it)for(int i=0;i<5;++i){
        int64_t r=S*P5W;
        for(int j=0;j<5;++j)if(i!=j)r-=(int64_t)q[i*5+j]*w[j];
        w[i]=(int)d5f_mx(0,d5f_mn(12000,(r+S/2)/S));
    }
    return p5_weight_gap(q,w);
}
static int p5_radlo(int j){return (int)(314159265LL*j/P5T);}
static int64_t p5_angleprod(int64_t a,int j) {
    if(j<0){a=-a;j=-j;}
    return p5_up(a*(a<0?p5_radlo(j):p5_rad(j)));
}
/* f''/2 = -cos(2a)-4 cos(4a)/3. On [60,120] deg it increases
   with distance from 90. The universal upper bound is 3/2. */
static int p5_curve(const P5Ctx *c,int l,int h){
    if(l<P5A||h>2*P5A)return 3*P5S/2;
    int z=(l+h<2*P5H?l:h);
    return (int)d5f_mx(0,-p5_cos(c,2*z).l-d5f_fl(4LL*p5_cos(c,4*z).l,3));
}
static int p5_tangent(const P5Ctx *c,const int *l,const int *h,int L,int H,const int *w,int target) {
    const int64_t S=P5S;
    int center[5],width[5],d=H-P5T;
    int64_t bound=3*S,b[5],v[5]={0},sum=0,mu=0;
    for(int i=0;i<5;++i){
        center[i]=(l[i]+h[i])/2;width[i]=h[i]-center[i];
        bound-=(int64_t)w[i]*(2*P5W-w[i]);
    }
    for(int i=0;i<5;++i)for(int k=1;k<=2;++k){
        int j=(i+1)%5,t=center[i],r=width[i],base=l[i],top=h[i];
        if(k==2){t+=center[j];r+=width[j];base+=l[j];top+=h[j];}
        int64_t m=(int64_t)w[i]*w[(i+k)%5],a=p5_rad(r);
        int64_t K=k==1?3*S/2:p5_curve(c,(int)d5f_mn(t,d5f_mx(P5A,base-d)),top);
        int64_t q=c->f[t].h+p5_up(p5_up(K*a)*a);
        int64_t g=p5_dn(m*c->g[t].l);
        int64_t err=p5_up(m*c->g[t].h)-g;
        bound+=2*(p5_up(m*q)+p5_up(err*a));v[i]+=g;
        if(k==2){
            v[j]+=g;
            /* Add U*(g(t)+K*(2r+D)), or use g<=1/sqrt(12)
               on the actual shortcut interval. */
            int64_t gain=d5f_mn(28867514,c->g[t].h+p5_up(K*(2*a+p5_rad(d))));
            b[i]=p5_up(m*gain);sum+=b[i];
        }
    }
    mu=d5f_mx(mu,d5f_ce(sum,2));
    for(int i=0;i<5;++i)mu=d5f_mx(mu,d5f_mx(b[i],b[i]+b[(i+1)%5]));
    /* Maximize the remaining affine function of alpha. Moving any
       component away from its maximizing endpoint cannot increase it. */
    int64_t value=p5_angleprod(mu,L-P5T);int need=P5T+(c->slack?0:P5D)-L;
    for(int i=0;i<5;++i){
        value+=p5_angleprod(v[i],center[i]-l[i]);
        if(mu>=v[i]){value+=p5_angleprod(mu-v[i],h[i]-l[i]);need-=h[i]-l[i];}
    }
    if(need>0){
        int used=0;
        for(int pass=0;pass<5 && need>0;++pass){
            int z=-1;
            for(int i=0;i<5;++i)if(v[i]>mu&&!(used&(1<<i))&&(z<0||v[i]<v[z]))z=i;
            if(z<0)return 0;
            used|=1<<z;
            int grow=(int)d5f_mn(need,h[z]-l[z]);need-=grow;
            value+=p5_angleprod(mu-v[z],grow);
        }
    }
    return need<=0 && bound+2*value<target;
}
/* D5NineLines.md. The exterior tests apply to a frame of mass 21.
   This is separate from the unconditional mass and path checks.
   Rates are thousandths, applied to radians squared or radians. */
enum { P5_MARGIN=3000, P5_TRIM=48, P5_QUAD=6, P5_LINEAR=5 };
typedef struct { int degrees,rate,lambda4,cost; } P5Step;
static const P5Step p5_quad[P5_QUAD]={
    {20,240,24,8},{25,200,24,8},{30,105,24,8},
    {33,48,20,16},{36,18,18,32},{39,4,17,64}
};
static const P5Step p5_linear[P5_LINEAR]={
    {2,110,0,0},{4,90,0,0},{6,75,0,0},{8,54,0,0},{10,37,0,0}
};
static int p5_rate(const P5Step *table,int n,int hi){
    for(int i=0;i<n;i++)if(hi<=table[i].degrees*P5P)return table[i].rate;
    return 0;
}
static int p5_bonus(const int *l,const int *h,const int *w){
    int64_t s=0,v=0;
    for(int i=0;i<5;i++)s+=w[i];
    if(s<29000 || s>31000)return 0;
    /* Take only one pair. Its smaller weight pays for both rows. */
    for(int i=0;i<5;i++){
        int j=(i+1)%5,a=p5_radlo(l[i]);
        int64_t t=p5_dn((int64_t)a*a)*p5_rate(p5_quad,P5_QUAD,h[i])/1000;
        if((w[i]+w[j])*100>=27*s){
            int y=p5_rate(p5_linear,P5_LINEAR,h[i]);
            t=d5f_mx(t,(int64_t)a*y/1000);
        }
        v=d5f_mx(v,t*d5f_mn(w[i],w[j])/P5W);
    }
    return (int)d5f_mn(v,P5_MASS_SLACK);
}
static int p5_candidate(const P5Ctx *c,const int *l,const int *h,int L,int H,const int *q,const int *w){
    int target=c->slack;
    if(target==P5_MARGIN || target==-P5_MARGIN)
        target=(int)d5f_mn(P5_MASS_SLACK,target+p5_bonus(l,h,w));
    return (q && p5_weight_gap(q,w)<(int64_t)target*P5S) || p5_tangent(c,l,h,L,H,w,target);
}
static int p5_far(P5Ctx *c,const int *l,const int *h,int L,int H){
    int q[25]={0},w[5],width=0;
    for(int i=0;i<5;++i){
        int j=(i+1)%5,k=(i+2)%5;
        if(h[i]-l[i]>width)width=h[i]-l[i];
        q[i*5+j]=q[j*5+i]=c->f[l[i]].h;
        int low=(int)d5f_mx(P5A,P5T-H+h[i]+h[j]);
        q[i*5+k]=q[k*5+i]=p5_maxcost(c,low,h[i]+h[j]);
    }
    if(p5_capacity(q,w,width>4*P5P?2:5)<(int64_t)c->slack*P5S){++c->fast;return 1;}
    if(c->slack){
        const int64_t S=P5S;
        int hi=0;for(int i=1;i<5;i++)if(l[i]>l[hi])hi=i;
        if(2LL*c->f[l[hi]].h<c->slack){++c->fast;return 1;}
        /* Joint coordinate proposals avoid slow convergence on almost
           parallel lines. Only the final nonnegative weights are used. */
        if(width<P5P){
            for(int i=0;i<5;++i)w[i]=6000;
            for(int pass=0;pass<12;++pass)for(int i=0;i<5;++i){
                int j=(i+1)%5;
                int64_t a=S*P5W,b=a,m=q[i*5+j];
                for(int k=0;k<5;++k)if(k!=i&&k!=j){
                    a-=(int64_t)q[i*5+k]*w[k];
                    b-=(int64_t)q[j*5+k]*w[k];
                }
                int64_t u=0,v=0;
                if(m<S){
                    int64_t det=S*S-m*m;
                    u=d5f_minor(a,S,b,m,det,512);
                    v=d5f_minor(b,S,a,m,det,512);
                }
                if(u<=0 || v<=0){
                    u=a>=b?d5f_mx(0,a/S):0;v=a>=b?0:d5f_mx(0,b/S);
                }
                w[i]=(int)d5f_mn(12000,u);w[j]=(int)d5f_mn(12000,v);
            }
            if(p5_candidate(c,l,h,L,H,q,w)){
                ++c->hard;return 1;
            }
        }
    }
    if(H-P5T>36*P5P || width>8*P5P)return 0;
    for(int i=0;i<5;++i){
        int j=(i+1)%5,k=(i+2)%5,a=(l[i]+h[i])/2,b=(l[j]+h[j])/2;
        q[i*5+j]=q[j*5+i]=c->f[a].h;
        q[i*5+k]=q[k*5+i]=c->f[a+b].h;
    }
    p5_capacity(q,w,width>2*P5P?7:25);
    if(p5_candidate(c,l,h,L,H,0,w)){++c->hard;return 1;}
    if(width<P5P/8 && l[0]<P5P*18) {
        p5_capacity(q,w,width<8?650:140);
        if(p5_candidate(c,l,h,L,H,0,w)){++c->hard;return 1;}
    }
    return 0;
}
static int p5_box(P5Ctx *c,const int *lo,const int *hi){
    if(++c->boxes>c->limit)return 0;
    int l[5],h[5],L=0,H=0,pick=0,wide=0;
    for(int i=0;i<5;++i){l[i]=lo[i];h[i]=hi[i];}
    for(int pass=0;pass<3;++pass){
        for(int i=1;i<5;++i){
            if(h[0]>h[i])h[0]=h[i];
            if(l[i]<l[0])l[i]=l[0];
        }
        if(h[1]>h[4])h[1]=h[4];
        if(l[4]<l[1])l[4]=l[1];
        L=H=0;for(int i=0;i<5;++i){L+=l[i];H+=h[i];}
        for(int i=0;i<5;++i){
            int z=c->flat||c->slack?P5T:P5T+P5D;
            if(l[i]<z-H+h[i])l[i]=z-H+h[i];
            if(l[i]<P5A-h[(i+1)%5])l[i]=P5A-h[(i+1)%5];
            if(l[i]<P5A-h[(i+4)%5])l[i]=P5A-h[(i+4)%5];
            if(l[i]>h[i]){++c->empty;return 1;}
        }
        if(c->flat){
            L=0;for(int i=0;i<5;++i)L+=l[i];
            if(L>P5T){++c->empty;return 1;}
            for(int i=0;i<5;++i)if(h[i]>P5T-L+l[i])h[i]=P5T-L+l[i];
        }
    }
    L=H=0;
    for(int i=0;i<5;++i){
        if(h[i]+h[(i+1)%5]<P5A){++c->empty;return 1;}
        L+=l[i];H+=h[i];if(h[i]-l[i]>wide){wide=h[i]-l[i];pick=i;}
    }
    if(c->flat?p5_plane(c,l,h,0):p5_far(c,l,h,L,H)){++c->ok;return 1;}
    if(wide<=1){
        printf("BOX UNRESOLVED flat=%d excess=[%d,%d]",c->flat,L-P5T,H-P5T);
        for(int i=0;i<5;++i)printf(" [%d,%d]",l[i],h[i]);
        puts("");return 0;
    }
    int mid=(h[pick]+l[pick])/2,old=h[pick];h[pick]=mid;
    if(!p5_box(c,l,h))return 0;
    l[pick]=mid;h[pick]=old;
    return p5_box(c,l,h);
}
/* A negative margin trims only the upper end of each edge interval.
   The original zero-slack check still uses two separate covers. */
static int p5_cover(int flat,unsigned long long limit,int slack){
    P5Ctx *c=(P5Ctx*)calloc(1,sizeof(*c));if(!c)return 0;
    int lo[5],hi[5];
    for(int i=0;i<5;++i){lo[i]=slack?0:P5L;hi[i]=slack?P5A-(slack<0?P5_TRIM:0):P5U;}
    c->flat=flat;c->limit=limit;c->slack=slack;
    int ok=p5_init(c)&&p5_box(c,lo,hi);
    if(c->boxes!=2*(c->empty+c->ok)-1)ok=0;
    if(slack==P5_MARGIN || slack==-P5_MARGIN)
        printf("EXTERIOR5 unit=%d margin=%d trim=%d boxes=%llu ok=%d\n",P5S,slack,slack<0?P5_TRIM:0,c->boxes,ok);
    else if(slack)printf("MASS5 unit=%d slack=%d boxes=%llu ok=%d\n",P5S,slack,c->boxes,ok);
    else printf("BOX pentagon flat=%d ticks=%d boxes=%llu empty=%llu certified=%llu fast=%llu hard=%llu ok=%d\n",
           flat,P5P,c->boxes,c->empty,c->ok,c->fast,c->hard,ok);
    fflush(stdout);free(c);return ok;
}
static int p5_mass(void){return p5_cover(0,10000000ULL,P5_MASS_SLACK);}
static int p5_controls(void){
    P5Ctx *c=(P5Ctx*)calloc(1,sizeof(*c));if(!c)return 0;
    int v[5]={9*P5P,P5U,30*P5P,30*P5P,P5U},q[25]={0},w[5]={0};
    int ok=p5_init(c)&&p5_plane(c,v,v,0)&&p5_plane(c,v,v,1);
    P5I a=c->f[36*P5P],b=c->f[72*P5P];
    for(int i=0;i<5;++i){
        int j=(i+1)%5,k=(i+2)%5;
        q[i*5+j]=q[j*5+i]=a.h;
        q[i*5+k]=q[k*5+i]=b.h;
    }
    /* The regular planar pentagon has exact capacity three. */
    ok=ok && 3LL*(a.l+b.l)<=P5S && 3LL*(a.h+b.h)>=P5S && p5_capacity(q,w,30)>=0;
    free(c);
    if(ok)puts("Pentagon controls: regular planar equality enclosed, independent shortcut relaxation fails.");
    return ok;
}
static int p5_proof(void) {
    if(!p5_controls()||!d5m_frame(0,570*570))return 0;
    if(!p5_cover(1,150000000ULL,0)||!p5_cover(0,150000000ULL,0))return 0;
    puts("Excluded C_5 with 18 compatible lines. At 41 points at most 17 antipodal pairs.");
    return 1;
}
#endif
