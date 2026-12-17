/* Directional fourth moments on disjoint edges of the deep cycle.
   The checker uses only signed integer enclosures. See D5FrameTransport.md
   and D5WeightedCycle.md, with refinements in D5LineTilt.md
   and D5SignedWalk.md. See D5AxialQuartic.md for the sharper
   conflict bound and the length-17 rows. See D5ProjectionWords.md
   for the paired frame operators at the five shorter lengths. */
#ifndef D5_FRAME_TRANSPORT_INC
#define D5_FRAME_TRANSPORT_INC
enum { TR=100000000, TR25=TR/4, TR50=TR/2, TRMAX=86602541 };
typedef struct {
    int64_t u,diag,constant,goal,m,limit;
    int64_t c[4],nodes,split;
    int fail;
    int64_t plateau,caps;
    int no_caps;
    int64_t R,T,slope,save;
    int chord,plane,dense;
    int64_t eta,tiny,rho,mass;
    int64_t tbl[5001];
} TrCheck;
static int64_t tr_l(int64_t x,int64_t y){return d5f_fl(x*y,TR);}
static int64_t tr_h(int64_t x,int64_t y){return d5f_ce(x*y,TR);}
static int64_t tr_lo(int64_t z){int64_t s=d5p3_sqrt_up(z);return s-(s*s>z);}
static int64_t tr_R(const TrCheck *t,int64_t z,int up){
    int64_t s=0;
    for(int j=3;j>=0;--j) {
        int64_t c=t->c[j]*t->u*TR;
        s=up?tr_h(s,z)+d5f_ce(c,32768000):tr_l(s,z)+d5f_fl(c,32768000);
    }
    return TR+s;
}
static int64_t tr_F(const TrCheck *t,int64_t a){
    int64_t z=tr_h(a,a);
    return tr_h(tr_h(z,z-TR25),tr_R(t,z,1))+tr_h(t->eta,z-TR25)+tr_h(t->rho,(t->mass?86119000:86100000)-a);
}
static int tr_init(TrCheck *t,int n,int m,int top,int u){
    *t=(TrCheck){0};
    if(n<7||n>41||!(n&1)||m<570||top<m||top>867||u<0||u>104)return 0;
    t->u=u;t->m=m*100000;t->limit=3000000;
    t->tiny=u>89?(m<715?94500000:m<730?90000000:m<755?60000000:m<775?42000000:m<795?30000000:20000000):0;
    /* F(x)=z(z-1/4)R(z), z=x^2. The cubic comes from P10
       after subtracting the line through z=0,1/4. */
    t->c[0]=-353587;t->c[1]=2080052;t->c[2]=-3560752;t->c[3]=1881152;
    /* For the shifted rows choose eta so the loss is nonnegative
       and dominates tiny*z^2 up through z=.04. Check monotonicity
       of R below .25 and of the edge score above the row minimum. */
    for(int i=0;i<1000;++i){
        int64_t l=i*100000,h=l+100000;
        int64_t r=tr_R(t,l,0);
        int64_t q=3*t->c[3]*tr_l(l,l)+2*t->c[2]*h+t->c[1]*TR;
        int64_t slope=d5f_fl(u*q,32768000);
        if(i<250){
            if(slope<0)return 0;
            if(!t->tiny){if(r<TR/32)return 0;continue;}
            int64_t need=i<40?d5f_ce(tr_h(t->tiny,tr_h(h,h))*TR,TR25-h):0;
            t->eta=d5f_mx(t->eta,need-tr_l((r<0?h:l),r));
            if(i>=40&&r<0)return 0;
            continue;
        }
        r+=tr_l(d5f_mn(0,slope),h-l);
        if(n==19&&m>=805&&h>=tr_l(t->m,t->m)&&
            tr_l(2*tr_lo(l*TR),tr_l(2*l-TR25,r)+tr_l(tr_h(h,h-TR25),d5f_mn(0,slope)))<138000000)return 0;
        if(r<=0||tr_l(2*l-TR25,r)+tr_l(tr_h(h,h-TR25),d5f_mn(0,slope))<0)return 0;
    }
    t->diag=tr_F(t,TR);
    t->constant=TR/28+((int64_t)u*TR*(21*1024*5+4*4147))/(1000LL*524288*5);
    t->constant-=d5f_ce(t->eta,20);
    t->plateau=tr_F(t,62500000);
    int64_t f=d5f_mx(t->plateau,tr_F(t,d5f_mn(TRMAX,top*100000)));
    /* 4 C = 82 d - 1681 f0 - d + 2F(min), where d=F(1). */
    t->goal=d5f_ce(81*t->diag-1681*t->constant+2*f,2*(n-1));
    return t->goal>0;
}
/* P(z)=(R-z)_+^2/[2(d+R)] is paid at a vertex with
   adjacent sum z. Shift its argument by an arbitrary amount at
   slope s. The infimum is the Huber function below. */
static int64_t tr_huber(const TrCheck *t,int64_t y) {
    int64_t D=t->diag+t->R+tr_h(1010000,t->rho);
    int64_t s=d5f_mn(t->slope,d5f_mx(0,d5f_fl(y*TR,D)));
    return tr_l(s,y)-d5f_ce(tr_h(D,tr_h(s,s)),2);
}
static int64_t tr_penalty(const TrCheck *t,int64_t z){
    int64_t q=d5f_mx(0,t->R-z);
    return d5f_fl(q*q,2*(t->diag+t->R+tr_h(1010000,t->rho)));
}
static int tr_uses_plane(int n,int m){return n==19||(n==21&&m==659);}
static int tr_path(TrCheck *t,int n,int m,int h,int u,int slope,int knot,int plateau){
    if(!tr_init(t,n,m,h,u)||h>866||plateau<m||plateau>866||
       knot<0||knot>1000||slope<0||slope>400)return 0;
    if(n==19&&m>=805)t->rho=138000000;
    t->plane=tr_uses_plane(n,m);
    t->R=41*t->constant-t->diag-(t->plane?6400000:7000000);
    t->R-=tr_h(1010000,t->rho);
    t->slope=slope*100000;
    t->T=knot*100000;
    t->plateau=tr_F(t,d5f_mx(h,plateau)*100000);
    if(!slope&&knot==1)t->T=t->plateau;
    t->chord=1;
    if(t->T<t->plateau||t->T>tr_F(t,TRMAX)||t->R<=0)return 0;
    t->save=tr_huber(t,t->R-2*t->T);
    t->goal=d5f_ce(81*t->diag-1681*t->constant+2*(t->plateau-t->save),2*(n-1));
    int64_t w=tr_F(t,TRMAX);
    return t->goal>0&&t->diag>2*(t->goal+t->plateau-t->save)
        && 2*(w+tr_h(t->slope,w-t->T)+t->goal)<t->diag+t->save;
}
static int64_t tr_target(const TrCheck *t,int64_t a,int64_t b,int64_t B){
    int64_t d=t->diag,x=tr_F(t,b),y=tr_F(t,B),z=tr_F(t,a);
    int64_t Y=y+d5f_ce(d5f_mx(0,t->plateau-y),2)+tr_h(t->slope,d5f_mx(0,y-t->T));
    int64_t X=d5f_mn(d5f_ce(x-t->plateau,2)-tr_penalty(t,z+x),-tr_huber(t,t->R-z-t->T));
    return t->goal+d5f_ce(z-d+Y+X-tr_penalty(t,z+y),2);
}
/* For |t| in [l,h] use a lower bound on the square of the other
   projection. p is the guaranteed neighbor coordinate on the tangent. */
static int64_t tr_envelope(const TrCheck *t,int64_t a,int64_t s,int64_t p,int cap,int64_t *gap) {
    int64_t out=8LL*TR,m=t->m,mm=TR-tr_l(m,m);
    int64_t U=d5f_mx(0,mm-tr_l(p,p));
    int64_t q=0,k=0,top=0;
    /* The open cap has normal x/2 + q e2 - k L_perp. Only the
       validity of its norm bound matters for the choice of q and k. */
    if(cap>0) {
        int64_t x=(TR-m)/2;
        q=d5f_ce(p*x+TR*d5p3_sqrt_up(U*d5f_mx(0,mm/2-tr_l(x,x))),mm);
        k=d5f_mn(2*TR,d5f_mx(0,d5f_fl(p*q-x*TR,d5f_mx(1,U))));
        int64_t norm=TR25+tr_h(q,q)+tr_h(tr_h(k,k),U);
        top=d5p3_sqrt_up((3LL*TR/4)*norm);
    }
    for(int64_t h=TR50;h>0;){
        int64_t z=tr_h(h,h);
        if(t->tiny&&z<=4000000){out=d5f_mn(out,t->tiny);break;}
        if(!t->tiny&&tr_l(TR25-z,tr_R(t,0,0))>=tr_h(gap?8LL*TR:out,z))break;
        int64_t l=d5f_mx(t->tiny?20000000:0,h-(t->dense?1000+(TR50-h)/((gap||p)?60:15):400+(TR50-h)/10)),v=tr_l(l,l);
        int64_t Q=cap<0?0:d5p3_sqrt_up(TR*(TR-v));
        if(p>0) {
            int64_t x=TR50-tr_l(m,l);
            if(p*tr_lo(TR*(TR-v-1))>x*TR){
                int64_t x0=TR50-tr_h(m,l);
                int64_t H=tr_h(mm,TR-v)-tr_l(x0,x0);
                int64_t num=p*x+TR*d5p3_sqrt_up(U*d5f_mx(0,H));
                Q=d5f_mn(Q,d5f_ce(num,TR-tr_h(m,m)));
            }
        }
        if(cap>0&&q>0) {
            int64_t num=top+tr_h(k,TR50-tr_l(m,l))-l/2;
            Q=d5f_mn(Q,d5f_ce(num*TR,q+tr_l(k,p)));
        }
        int64_t y=d5f_mx(0,tr_l(a,l)-(cap<0?s:tr_h(s,Q))),w=tr_l(y,y);
        int64_t lower=tr_l(tr_l(v,TR25-z),tr_R(t,v,0))+tr_l(tr_l(w,TR25-w),tr_R(t,w,0));
        if(t->tiny){
            lower=tr_l(TR25-z,t->eta+tr_l(v,tr_R(t,v,0)));
            if(tr_R(t,w,0)>=0)lower+=tr_l(TR25-w,(t->mass&&w<4000000?0:t->eta)+tr_l(w,tr_R(t,w,0)));
        }
        int64_t b=tr_h(z-w,z-w);
        /* If gap was requested, the stopping rule above proves all
           smaller radii need no correction up to the applicable cap. */
        if(gap)*gap=d5f_mx(*gap,b);
        if(b>0)out=d5f_mn(out,d5f_fl(TR*lower,b));
        h=l;
    }
    return d5f_mx(out,0);
}
static int64_t tr_ratio(const TrCheck *t,int64_t a,int64_t s,int64_t p){
    return tr_envelope(t,a,s,p,0,0);
}
/* The two vertices beyond the immediate neighbors are compatible.
   For their projections h1 >= h2 on the unit chord, h2 <= sqrt(3)/2.
   If h1 is at least H >= sqrt(3)/2 then h2 <= mate(H). */
static void tr_table(TrCheck *t){
    for(int j=0;j<=5000;++j)t->tbl[j]=tr_envelope(t,TR,j*10000LL,0,-1,0);
}
static int64_t tr_special(const TrCheck *t,int64_t chord,int64_t h,int64_t x) {
    int64_t d=d5f_mn(TR50,tr_h(chord,h));
    int ix=(int)d5f_ce(d,10000);d=ix*10000LL;
    int64_t w=TR25-tr_l(TR50-d,TR50-d);
    int64_t low=t->tbl[ix];
    return tr_h(d5f_mx(0,x-low),tr_h(w,w));
}
static int64_t tr_bonus(const TrCheck *t,int64_t a,int64_t x,int64_t r,int64_t loss) {
    int64_t full=tr_h(d5f_mx(0,x-r),loss),chord=d5p3_sqrt_up(2LL*TR*(TR-a));
    if(!full||!t->chord)return 0;
    int64_t top=0,other=TRMAX;
    for(int64_t h=TRMAX+1000000; ;h+=1000000) {
        int64_t y=tr_special(t,chord,h,x);
        int64_t z=tr_special(t,chord,other,x);
        top=d5f_mx(top,d5f_ce(d5f_mn(2*full,y)+d5f_mn(2*full,z),4));
        if(y>=2*full||h>=TR)break;
        other=d5p3_mate_up(h);
    }
    return full-top;
}
static int64_t tr_value(int64_t r,int64_t r0,int64_t v,int64_t loss,int64_t cost){
    return tr_l(r,v)-tr_h(d5f_mx(0,r-r0),loss)-tr_h(cost,tr_h(r,r));
}
static int64_t tr_asym(const TrCheck *t,int64_t a,int64_t s,int64_t p,int64_t P,
                       int64_t value,int64_t loss,int64_t cost,int64_t Dh,int64_t r,int64_t best) {
    if(t->no_caps)return best;
    int64_t gap=0,r1=tr_envelope(t,a,s,p,0,&gap),r2=tr_envelope(t,a,s,p,1,0);
    int64_t upper=d5f_mn(7000000LL*tr_l(a,a)/Dh,d5f_mn(r2,tr_ratio(t,a,s,P)));
    if(t->chord)upper=d5f_mn(upper,2*r1);
    int64_t x=d5f_mn(upper,d5f_mx(0,(value-loss-(gap+1)/2)*TR/(2*cost)));
    int64_t y=tr_h(d5f_mx(0,x-r1),gap);
    return d5f_mx(best,tr_value(x,r,value,loss,cost)+tr_bonus(t,a,x,r,loss)-d5f_ce(y,2));
}
/* The two tangent bounds b<=B<=c are independent. */
static int tr_cube(TrCheck *t,int64_t lo,int64_t hi,int64_t left,int64_t right,int64_t u,int64_t v){
    if(++t->nodes>t->limit)return 0;
    u=d5f_mx(u,left);v=d5f_mn(v,hi);
    if(u>v)return 1;
    right=d5f_mn(right,v);lo=d5f_mx(lo,u);
    int64_t a=d5f_fl(hi+tr_lo(3*(TR*(int64_t)TR-hi*hi)),2);
    int64_t A=d5p3_mate_up(lo);
    int64_t D=TR-tr_h(A,A),Dh=TR-tr_l(a,a),s=d5p3_sqrt_up(Dh*TR);
    int64_t target=t->goal+d5f_ce(tr_F(t,A)+tr_F(t,v)-t->diag,2);
    target+=d5f_ce(d5f_mx(0,t->plateau-tr_F(t,v))-d5f_mx(0,t->plateau-tr_F(t,right)),4);
    if(t->chord)target=tr_target(t,A,right,v);
    if(target<0)return 1;
    int64_t d=tr_h(v,v)-TR25,e=tr_h(right,right)-TR25;
    int64_t p=d5f_mx(0,d5f_fl(a*left-TR*(int64_t)TR50,s));
    int64_t z=d5f_mx(0,d5f_fl(a-d5p3_sqrt_up(3*TR*Dh),2));
    int64_t delta=TR25-tr_l(z,z);
    int64_t loss=d5f_ce(tr_h(delta,delta),2);
    int64_t value=41*D/35-d5f_ce(tr_h(Dh,Dh),2)-d5f_ce(tr_h(d,d)+tr_h(e,e),4);
    /* Cap lambda D/a^2 at .07. The squared norm of the sum of
       all traceless tests costs at most 1.50 (lambda D/a)^2.
       The ten outside lines allow a reduction to 1.34. */
    int64_t cost=d5f_ce((t->plane?134:150)*tr_h(Dh,Dh)*TR,100*tr_l(a,a));
    int64_t r=tr_ratio(t,a,s,0),best=0;
    for(int j=0;j<2;++j){
        int64_t upper=j?tr_ratio(t,a,s,p):r;
        int64_t x=(value-(j?loss:0))*TR/(2*cost);
        x=d5f_mx(0,d5f_mn(upper,x));
        x=d5f_mn(x,7000000LL*tr_l(a,a)/Dh);
        best=d5f_mx(best,tr_value(x,r,value,loss,cost)+tr_bonus(t,a,x,r,loss));
        if(best>target){if(j)++t->split;return 1;}
    }
    int64_t P=d5f_mx(0,d5f_fl(a*u-TR*(int64_t)TR50,s));
    best=tr_asym(t,a,s,p,P,value,loss,cost,Dh,r,best);
    if(best>target){++t->caps;return 1;}
    if(hi-lo<=1 && right-left<=1 && v-u<=1) {
        if(!t->fail++ && !t->no_caps)printf("BOX unresolved c=%lld a=%lld b=%lld B=%lld need=%lld have=%lld lambda=%lld\n",
            (long long)lo,(long long)A,(long long)left,(long long)u,(long long)target,(long long)best,(long long)r);
        return 0;
    }
    if(hi-lo>=right-left&&hi-lo>=v-u){
        int64_t m=(lo+hi)/2;
        return tr_cube(t,lo,m,left,right,u,v)&&tr_cube(t,m,hi,left,right,u,v);
    }
    if(right-left>=v-u){
        int64_t m=(left+right)/2;
        return tr_cube(t,lo,hi,left,m,u,v)&&tr_cube(t,lo,hi,m,right,u,v);
    }
    int64_t m=(u+v)/2;
    return tr_cube(t,lo,hi,left,right,u,m)&&tr_cube(t,lo,hi,left,right,m,v);
}
static int tr_box(TrCheck *t,int64_t lo,int64_t hi,int64_t left,int64_t right) {
    return tr_cube(t,lo,hi,left,right,left,hi);
}
static int tr_row(int n,int m,int h,int u){
    TrCheck t;
    int ok=tr_init(&t,n,m,h,u);
    if(!ok){printf("BOX transport init failed n=%d m=%d u=%d\n",n,m,u);return 0;}
    ok=tr_F(&t,TRMAX)*2+2*t.goal<t.diag && tr_box(&t,t.m,TRMAX,t.m,TRMAX);
    printf("BOX transport n%d %d..%d u%d goal%lld boxes=%lld tangent=%lld cap=%lld ok=%d\n",n,m,h,u,(long long)t.goal,(long long)t.nodes,(long long)t.split,(long long)t.caps,ok);
    fflush(stdout);return ok;
}
/* The randomized rounding argument is deterministic here. Loss is
   the lower bound on W from unordered pairs. Maximize the convex
   upper bound on the rounded polynomial at both endpoints in W. */
static int tr_lattice(int m,int top) {
    if(m<570||top<m||top>620)return 0;
    const int64_t S=1000000,z=(int64_t)top*top,w=(int64_t)m*m,Q=d5f_ce(2*z*(z-S/4),S);
    for(int64_t a=0;a<S;a+=20){
        if(5*a>12*Q)break;
        int64_t b=a+20,l=350000+a/2-z,h=350000+b/2-w;
        int64_t loss=d5f_mx(0,d5f_fl(2*d5f_mn(l*(S/4-l),h*(S/4-h)),S));
        int64_t high=Q-5*a/12;
        if(high<loss)continue;
        /* Retain the same ordered loss W in both inequalities. Each
           iteration can only raise its certified lower bound. */
        for(int k=0;k<5 && loss<=high;++k){
            int64_t rho=d5p3_sqrt_up(d5f_ce(13*(Q-loss-3*a/20)*S,14));
            loss=d5f_mx(loss,178750-d5f_ce((1350000+rho)*b,S));
        }
        if(high<loss)continue;
        int64_t cnt=26800000+16*z+8*d5p3_sqrt_up((1200000+2*z)*b);
        int64_t tr=-840000+Q-loss-a/4;
        int64_t lower=220500*S-d5f_ce(cnt*S,1024)+tr*tr/21+42500*tr;
        for(int j=0;j<=1;++j){
            int64_t W=j?high:loss,T=Q-W-3*a/20,r=d5p3_sqrt_up(T*S);
            int64_t variance=(962500+d5f_ce(d5p3_sqrt_up(800000*b),2)+Q)*W;
            /* Trace-free cubic bound and tangent at eigenvalue 7/5. */
            int64_t up=50400*S+(1202500+d5f_ce(2046*r,1000)+d5f_ce(13*T,14))*T
                +274000*b+b*b/200+variance-162500*(178750-W);
            if(up>=lower)return 0;
        }
    }
    return 1;
}
/* The dual test in D5LineTilt.md. At each ordinary row use the
   concave filling bound W >= (.2+d)(.05-d) on the middle interval.
   Finish the two tails by their supporting lines. */
static int tr_tilt(int m){
    const int64_t t=102800000,B=15300000,l=79440000,A=1028000;
    if(m<500||m>800||l!=TR-t/5||2*t-d5f_ce(9*tr_h(t,t),5)<B||
       2*tr_l(t,TR-l)<B||B*2056!=2*t*153||1903LL*TR<2056*l)return 0;
    for(int64_t a=-TR/5;a<TR/20;a+=1000){
        int64_t b=a+1000;
        int64_t w=tr_l(a+TR/5,TR/20-b),W=tr_h(b+TR/5,TR/20-a);
        int64_t lo=tr_l(t,a)+4*tr_l(l,w)/3,hi=tr_h(t,b)+d5f_ce(4*tr_h(l,W),3);
        int64_t v=d5f_mx(0,d5f_mx(lo,-hi));
        if(tr_l(v,v)+4*tr_l(tr_l(l,2*TR-l),w)/3+tr_l(B,a)<A)return 0;
    }
    int64_t z=100LL*m*m,Q=2*tr_h(z,z-TR25);
    return 3*(19*A*2056*2056-2LL*153*153*TR)>4*Q*1903*1903;
}
/* A subset of the ten outside lines has a minimum sum of
   squared projections onto each two-plane. With r >= .29 count
   at least .2059, otherwise count .71 r. */
static int tr_plane(void){
    const int64_t r[3]={86000000,58000000,30000000};
    for(int k=0;k<3;++k){
        int64_t p=10-k,d=2*p*TR/5-r[k];
        int64_t h=tr_l(r[k],r[k])/p-d5f_ce(8*r[k],9)+8*p*TR/63;
        if(h<=0||25*tr_l(d,d)/72+63*tr_l(h,h)/40<=d5f_ce(p*(21-p)*TR,28))return 0;
        if(71*r[k]/100+20590000LL*k<61000000)return 0;
    }
    return 3*2059>=6100 && 2*2050000-7*61000<=7*392*1340;
}
/* Plane rows are length specific. For the other rows the positive
   goal decreases with n, so the smallest n suffices. */
enum { TR_FIRST=17, TR_FLOOR=659, TQ_FLOOR=675, TQ_TOP=699, QS_TOP=834 };
#include "d5_projection_words.inc"
static int tr_min_cap(int n){
    if(n>=TR_FIRST)return TR_FLOOR;
    return fw_min_cap(n);
}
static int tp_controls(void);
static int tr_controls(void){
    TrCheck t;
    if(!tr_init(&t,27,604,625,38)||!tr_lattice(610,611)||tr_lattice(611,612))return 0;
    /* At the lowest corner, the matching alone cannot pass the row.
       In particular setting the directional multiplier to zero fails. */
    int64_t x=t.m,a=d5p3_mate_up(x);
    if(2*t.goal+tr_F(&t,a)+tr_F(&t,x)<=t.diag)return 0;
    /* The less aligned and better aligned sides have different
       restrictions. This particular box needs the cap correction. */
    t.no_caps=1;
    if(tr_cube(&t,61200000,61200000,60400000,60400000,61200000,61200000))return 0;
    t.no_caps=0;
    if(!tr_cube(&t,61200000,61200000,60400000,60400000,61200000,61200000))return 0;
    t.limit=0;
    if(tr_box(&t,t.m,TRMAX,t.m,TRMAX))return 0;
    if(tr_path(&t,25,611,628,56,108,1,628))return 0;
    if(!tr_path(&t,25,611,628,56,108,75,628))return 0;
    tr_table(&t);
    if(tr_penalty(&t,t.R-TR25)<=0||tr_penalty(&t,t.R)!=0)return 0;
    if(tr_target(&t,d5p3_mate_up(t.m),t.m,t.m)<=0)return 0;
    if(!tr_tilt(TR_FLOOR)||tr_tilt(660)||!tr_plane())return 0;
    if(!tr_path(&t,19,805,861,99,0,1,861)||!t.eta||!t.rho||!t.tiny)return 0;
    if(tr_path(&t,19,805,861,99,0,300,861))return 0;
    if(!tp_controls())return 0;
    puts("Tilt and plane controls passed. Rejected extension to .660.");
    puts("Potential controls passed. Rejected insufficient gain, missing table, .970 edge cap and .835 tail.");
    puts("Transport controls passed. Rejected 0.612, zero credit, missing cap, invalid knot and exhausted cover.");
    return 1;
}
static int tr_vrow(int n,int m,int h,int u,int slope,int knot,int plateau) {
    TrCheck t;
    if(!tr_path(&t,n,m,h,u,slope,knot,plateau)){printf("PATH init failure %d %d %d %d\n",n,m,h,u);return 0;}
    tr_table(&t);
    int ok=tr_box(&t,t.m,TRMAX,t.m,TRMAX);
    printf("BOX path n%d %d..%d u%d slope%d knot%d plateau%d nodes=%lld caps=%lld ok=%d\n",n,m,h,u,slope,knot,plateau,(long long)t.nodes,(long long)t.caps,ok);fflush(stdout);return ok;
}

/* Signed potential for a walk rooted at the minimum. */
typedef struct {
    int64_t a,f,ordinary,cap,gap;
} TpEntry;
enum { TP_COUNT=65536 };
typedef struct {
    TrCheck t;
    int64_t gain,nodes,miss,cut;
    int row;
    TpEntry cache[TP_COUNT];
} TpPath;
static const int tp_value[][105]={
    {
     14201841,14201841,14201841,14201841,14201841,14201841,14201841,14201841,14201841,14201841,
     14201841,14201841,14201841,14126167,14126167,14126167,14126167,14126167,14126167,14126167,
     14126167,14126167,14037154,13944773,13844014,13734503,13616768,13501905,13411920,13321610,
     13232432,13143689,13054738,12957212,12849431,12733615,12624592,12508480,12387530,12260290,
     12128546,11992073,11849872,11703974,11553376,11399104,11241323,11079493,10914142,10745423,
     10578829,10424390,10265734,10103008,9936550,9766606,9595177,9421322,9244926,9064780,
     8881166,8695695,8520585,8350738,8178963,8003540,7823689,7640089,7454698,7265167,
     7076671,6884497,6691101,6493797,6294728,6092135,5885945,5678467,5467442,5254714,
     5039631,4822852,4602671,4379262,4152781,3923381,3691219,3456434,3219146,2979508,
     2737631,2493636,2247619,1999694,1752382,1506963,1259682,1011504,762017,511046,
     259565,6567,0,0,0},
    {
     14008928,14008928,14008928,14008928,14008928,14008928,14008928,14008928,14008928,14008928,
     14008928,14008928,14008928,14008928,14008928,14008928,14008928,14008928,14008928,13981631,
     13981631,13976167,13900662,13811860,13718977,13627194,13535750,13444666,13354681,13264371,
     13166177,13059153,12964738,12867212,12759431,12643615,12534592,12418480,12297530,12170290,
     12038546,11902073,11759872,11613974,11463376,11309104,11151323,10991775,10829416,10663520,
     10494532,10336309,10180954,10021354,9857867,9690114,9520948,9348409,9177669,9011579,
     8845155,8674101,8499591,8323225,8148963,7973540,7793689,7610089,7424698,7235167,
     7046671,6854497,6661101,6463797,6264728,6062135,5855945,5648467,5437442,5224714,
     5009631,4792852,4572671,4349262,4122781,3893381,3661219,3426434,3189146,2949508,
     2707631,2463636,2217619,1969694,1722382,1477522,1231564,984416,736206,486320,
     235974,0,0,0,0},
    {
     13177963,13177963,13177963,13177963,13177963,13177963,13177963,13177963,13177963,13177963,
     13177963,13177963,13177963,13177963,13177963,13177963,13177963,13177963,13177963,13177963,
     13177963,13177963,13177963,13177963,13177963,13177963,13177963,13177963,13008147,12837059,
     12664699,12491073,12366534,12278756,12191486,12104760,12019206,11933631,11849840,11753871,
     11658540,11559517,11451686,11337870,11217054,11090217,10957814,10819490,10676032,10527775,
     10375321,10218583,10057776,9893112,9741201,9590511,9435239,9275298,9110844,8942036,
     8769193,8592072,8411327,8226525,8037811,7845753,7650131,7451162,7248683,7042899,
     6834501,6635397,6451124,6264438,6079667,5890008,5698624,5503222,5304953,5103951,
     4899299,4692891,4482558,4270113,4055020,3836823,3617171,3395586,3171312,2945638,
     2716939,2485396,2251199,2014517,1775525,1534344,1291137,1052566,817275,579816,
     341665,101446,0,0,0},
    {
     11813933,11813933,11813933,11813933,11813933,11813933,11813933,11813933,11813933,11813933,
     11813933,11813933,11813933,11813933,11813933,11813933,11813933,11813933,11813933,11813933,
     11813933,11813933,11813933,11812933,11812933,11812933,11812933,11812933,11796551,11754031,
     11691927,11613148,11521361,11430766,11339732,11250278,11162017,11073799,10987744,10904412,
     10817917,10721589,10623409,10518314,10404781,10284568,10162774,10036232,9903927,9766405,
     9625694,9483646,9337525,9187064,9052640,8919024,8779992,8635113,8484678,8332997,
     8179500,8017552,7851146,7686616,7527705,7377434,7224748,7068035,6905299,6737012,
     6564948,6392619,6218249,6039449,5855771,5670510,5480671,5288068,5094290,4897493,
     4698158,4496002,4290222,4083086,3872490,3659830,3445181,3228403,3008571,2786967,
     2575310,2360335,2143048,1925400,1706859,1486537,1263888,1039246,815923,595056,
     372058,147315,0,0,0},
    {
     11299314,11299314,11299314,11299314,11299314,11299314,11299314,11299314,11299314,11299314,
     11299314,11299314,11299314,11299314,11299314,11299314,11299314,11299314,11299314,11299314,
     11299314,11299314,11299314,11299314,11298313,11298313,11298313,11298313,11298313,11298313,
     11283654,11243058,11180995,11102606,11011924,10920823,10831920,10743062,10658674,10574719,
     10491988,10410479,10323927,10228911,10132611,10027438,9914451,9794941,9674367,9547247,
     9414555,9276516,9137679,8994671,8848456,8718165,8587143,8450595,8307710,8158837,
     8014422,7862988,7702259,7537774,7378632,7229529,7077139,6925085,6768679,6607479,
     6445596,6279992,6108534,5935436,5756999,5575007,5389882,5200549,5010575,4817833,
     4620442,4421798,4218918,4012173,3801805,3588001,3371716,3164375,2958106,2750278,
     2539096,2329361,2115998,1901014,1683506,1463154,1240677,1022972,802598,579772,
     356482,138041,0,0,0},
    {
     11080569,11080569,11080569,11080569,11080569,11080569,11080569,11080569,11080569,11080569,
     11080569,11080569,11080569,11080569,11080569,11080569,11080569,11080569,11080569,11080569,
     11080569,11080569,11080569,11080569,11080569,11080569,11080569,11080569,11080569,11079569,
     11079569,11064891,11023358,10961573,10882602,10791809,10702203,10613564,10529303,10444652,
     10361221,10278015,10195567,10109461,10014029,9917520,9811980,9697740,9577349,9455858,
     9328067,9195048,9057005,8917487,8775446,8641564,8511246,8378687,8239404,8093715,
     7943601,7809380,7651248,7487452,7329279,7178555,7025742,6875447,6722651,6563073,
     6401049,6238333,6069551,5896996,5720841,5539033,5355264,5166904,4976020,4784644,
     4588546,4388078,4183387,3974860,3762729,3547794,3348602,3145744,2940587,2733803,
     2529269,2320478,2107860,1891778,1672601,1450493,1231269,1011631,786705,570211,
     353090,130763,0,0,0},
    {
     10747445,10747445,10747445,10747445,10747445,10747445,10747445,10747445,10747445,10747445,
     10747445,10747445,10747445,10747445,10747445,10747445,10747445,10747445,10747445,10747445,
     10747445,10747445,10747445,10747445,10747445,10747445,10747445,10747445,10747445,10747445,
     10747445,10747445,10747445,10747445,10747445,10592064,10551126,10488033,10408544,10318526,
     10229741,10145550,10061077,9978345,9895907,9814729,9727928,9629971,9522674,9407161,
     9284688,9157171,9023388,8883129,8740956,8591405,8464263,8331314,8192076,8046555,
     7895255,7764272,7602511,7450641,7295021,7134628,6978912,6832445,6687399,6537483,
     6383822,6223126,6059964,5891495,5718171,5542033,5360226,5176339,4987708,4794163,
     4595829,4393197,4186423,3975862,3766098,3554107,3351356,3147338,2940051,2736223,
     2529547,2318655,2103762,1885357,1663752,1444539,1228978,1017965,805582,591679,
     369658,146346,0,0,0},
    {
     9160434,9160434,9160434,9160434,9160434,9160434,9160434,9160434,9160434,9160434,
     9160434,9160434,9160434,9160434,9160434,9160434,9160434,9160434,9160434,9160434,
     9160434,9160434,9160434,9160434,9160434,9160434,9160434,9160434,9160434,9160434,
     9160434,9160434,9160434,9160434,9160434,9160434,9160434,9160434,9160434,9160434,
     9160434,9160434,8968281,8905692,8837048,8758449,8676236,8594431,8513504,8433487,
     8356940,8281499,8205999,8118936,8026524,7918030,7801008,7676158,7544317,7406187,
     7291468,7169632,7040037,6902117,6756431,6662896,6504670,6340170,6169537,6003187,
     5862250,5727488,5592928,5448831,5303152,5152727,4996500,4832094,4663000,4489383,
     4310720,4128464,3940980,3750580,3564080,3379262,3195450,3018786,2834427,2643198,
     2445817,2242945,2029659,1804120,1583029,1394262,1201769,1004515,800165,584375,
     367391,150237,0,0,0},
    {
     8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,
     8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,
     8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,
     8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,
     8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,8430227,
     8217380,8003280,7787923,7571304,7461131,7386247,7312970,7240829,7169844,7100052,
     7028458,6942315,6844255,6735198,6616496,6515844,6413563,6300327,6176781,6120166,
     5978800,5828631,5670458,5504848,5332243,5153074,4967907,4777140,4581073,4379484,
     4172937,3961801,3790275,3628521,3468620,3319167,3182504,3032567,2870909,2698921,
     2517782,2328574,2136711,1931719,1714310,1493576,1272745,1051802,831341,611062,
     390635,170045,0,0,0},
    {
     7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,
     7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,
     7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,
     7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,
     7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,
     7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,7337566,7113662,
     6888484,6662020,6434264,6205200,5974815,5816531,5783725,5691422,5630909,5556606,
     5466949,5393292,5314975,5218965,5175164,5119979,4985862,4840161,4683968,4518291,
     4343990,4161869,3972655,3752693,3524674,3296591,3068452,2840256,2649892,2540787,
     2412201,2266860,2107107,1924102,1728524,1517536,1304155,1090818,877935,665562,
     453205,240851,28479,0,0},
    {
     5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,
     5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,
     5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,
     5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,
     5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,
     5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,5464826,
     5464826,5464826,5464826,5464826,5464826,5464826,5464826,5230878,4995565,4758869,
     4520768,4281238,4112816,3978325,3925073,3873636,3826423,3821371,3777718,3767776,
     3749218,3636593,3506973,3362412,3204648,3016794,2792291,2567836,2343431,2119082,
     1928628,1877119,1793376,1682678,1547251,1395980,1214205,1014461,806421,598520,
     390745,183084,0,0,0},
    {
     4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,
     4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,
     4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,
     4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,
     4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,
     4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,
     4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,4852603,
     4852603,4852603,4852603,4611138,4368202,4123764,3877790,3630246,3381094,3304846,
     3304846,3283967,3283967,3267508,3267508,3171059,3041033,2822779,2604733,2386901,
     2169282,1951878,1734688,1617496,1573245,1468138,1321058,1116679,912836,709273,
     505978,302939,100143,0,0},
    {
     3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,
     3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,
     3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,
     3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,
     3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,
     3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,
     3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,
     3039269,3039269,3039269,3039269,3039269,3039269,3039269,3039269,2844757,2648606,
     2450775,2251219,2160354,2160354,2160354,2112432,2066461,2044683,2007331,1935627,
     1744688,1555749,1368839,1183819,1000189,896432,858736,815444,720330,548185,
     378224,210467,44922,0,0},
    {
     1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,
     1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,
     1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,
     1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,
     1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,
     1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,
     1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,
     1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,1299023,
     1299023,1299023,1299023,1182283,1063675,1025564,1025564,1025564,1025564,988359,
     919194,870825,808516,734663,593971,453225,367159,351431,282343,169800,
     83044,0,0,0,0},
    {
     403280,403280,403280,403280,403280,403280,403280,403280,403280,403280,
     403280,403280,403280,403280,403280,403280,403280,403280,403280,403280,
     403280,403280,403280,403280,403280,403280,403280,403280,403280,403280,
     403280,403280,403280,403280,403280,403280,403280,403280,403280,403280,
     403280,403280,403280,403280,403280,403280,403280,403280,403280,403280,
     403280,403280,403280,403280,403280,403280,403280,403280,403280,403280,
     403280,403280,403280,403280,403280,403280,403280,403280,403280,403280,
     403280,403280,403280,403280,403280,403280,403280,403280,403280,403280,
     403280,403280,403280,403280,403280,403280,403280,403280,403280,403280,
     341991,341991,341991,260617,198681,159709,95389,36554,0,0,
     0,0,0,0,0},
    {
     12780011,12780011,12780011,12780011,12780011,12780011,12780011,12780011,12780011,12780011,
     12780011,12780011,12765011,12765011,12765011,12765011,12765011,12765011,12765011,12765011,
     12700966,12646020,12646020,12646020,12646020,12646020,12646020,12615719,12523290,12514542,
     12422989,12329705,12225270,12114474,12006856,11891952,11771106,11678032,11589893,11503063,
     11406789,11302706,11197646,11087638,10970108,10846688,10717985,10583811,10447396,10312272,
     10172924,10029432,9882173,9732159,9603260,9469141,9329732,9184551,9033884,8878176,
     8717436,8553408,8388564,8220700,8048067,7872054,7691434,7505247,7340035,7170408,
     6996993,6818841,6636314,6448795,6256431,6065312,5871147,5673512,5472596,5268554,
     5061217,4850939,4637534,4424789,4209995,3991682,3769787,3545327,3317970,3101009,
     2880620,2657993,2432347,2204225,1973649,1740744,1506023,1270032,1033599,795641,
     555918,314515,71599,0,0}
};
static const int tp_data17[][8]={
    {699,703,94,978,808,1050,0,4876922},
    {703,705,95,980,805,1040,0,4981877},
    {705,715,96,980,805,1000,0,5043082},
    {715,727,97,980,810,930,0,5112387},
    {727,741,100,975,810,790,0,5409054},
    {741,757,102,970,810,630,0,5535456},
    {757,775,106,960,810,480,0,5774081},
    {775,791,109,960,810,350,0,6114204},
    {791,803,114,955,770,270,0,6371409},
    {803,813,115,955,760,240,340,6630877},
    {813,823,115,955,760,230,880,6855733},
    {823,836,117,955,750,230,1180,7078133},
    {675,699,93,977,805,1070,0,4742572}
};
static int64_t tp_h(const TpPath *p,int64_t x,int upper){
    const int *w=tp_value[p->row];
    int64_t q=x-65900000;
    int j=(int)(q/200000);
    int64_t y=(int64_t)(w[j+1]-w[j])*(q%200000);
    return w[j]+(upper?d5f_ce(y,200000):d5f_fl(y,200000));
}
static int64_t tp_rate(int64_t f){
    return f>=79000000?1310000:f>=75800000?2030000:f>=74100000?2580000:3050000;
}
static int64_t tp_pen(const TrCheck *t,int64_t z,int64_t pay){
    z+=tr_h(968000,t->rho);
    int64_t y=d5f_mx(0,(t->mass?t->R:41*t->constant-t->diag)-z-pay);
    return d5f_fl(y*y,2*(t->diag+z-3*t->constant));
}
/* On each weak edge keep a tangent to the discarded square in
   the two added weights. The tangent reverses with the sign of
   the walk. Both endpoint charges include half its constant. */
typedef struct {int64_t l,h,cost;} QaTilt;
static int64_t qa_tau(int64_t f){
    return d5f_mn(5800000,d5f_mx(0,1044*(f-73500000)/1000));
}
static QaTilt qa_tilt(const TrCheck *t,int64_t f,int64_t F,int64_t x){
    /* Three units bound the error in f0. The extra unit on
       the upper slope covers the quotient in qa_tau. */
    int64_t z=tr_l(f,f),T=qa_tau(F)+1,C=t->constant;
    int64_t l=tr_l(tr_l(z,z-TR25),tr_R(t,z,0))+tr_l(t->eta,z-TR25)-C-3;
    int64_t h=tr_h(T,x-C);
    return (QaTilt){2*tr_l(qa_tau(f),l),2*h,tr_h(T,h)};
}
static int qa_short(const TpPath *p,int64_t f,int64_t F,int64_t g,int64_t G){
    const TrCheck *t=&p->t;
    int64_t x=tr_F(t,F),y=tr_F(t,G),pay=tp_rate(f)+tp_rate(g);
    QaTilt a=qa_tilt(t,f,F,x),b=qa_tilt(t,g,G,y);
    int64_t base=d5f_fl(t->diag-x-y,2)-p->gain-a.cost-b.cost;
    return base+tp_pen(t,x+y,pay-a.l-b.l)>tp_h(p,f,1)+tp_h(p,g,1)&&
        base+tp_pen(t,x+y,pay+a.h+b.h)>-tp_h(p,F,0)-tp_h(p,G,0);
}
static int64_t qa_gain(const TrCheck *t,int64_t x,int64_t y,int64_t z,int64_t p,int64_t q){
    int64_t a=tp_pen(t,x+z,p)+tp_pen(t,y+z,q);
    int64_t u=d5f_mx(0,t->R-x-z-p),v=d5f_mx(0,t->R-y-z-q);
    a=d5f_mx(a,u*u/(2*(t->diag+x-2*t->constant)));
    return d5f_mx(a,v*v/(2*(t->diag+y-2*t->constant)));
}
static int64_t qa_need(const TpPath *p,int64_t f,int64_t F,int64_t g,int64_t G,int64_t x,int64_t y,int64_t z){
    const TrCheck *t=&p->t;
    QaTilt a=qa_tilt(t,f,F,x),b=qa_tilt(t,g,G,y);
    int64_t u=tp_rate(f)+1960000,v=tp_rate(g)+1960000;
    int64_t one=tp_h(p,f,1)-tp_h(p,G,0)-qa_gain(t,x,y,z,u-a.l,v+b.h);
    int64_t two=tp_h(p,g,1)-tp_h(p,F,0)-qa_gain(t,x,y,z,u+a.h,v-b.l);
    return 2*p->gain+z-t->diag+d5f_ce(x+y,2)+a.cost+b.cost+d5f_mx(one,two);
}

static int tp_short(TpPath *p,int64_t f,int64_t F,int64_t g,int64_t G){
    if(++p->nodes>6000000)return 0;
    const TrCheck *t=&p->t;
    int64_t z=tr_F(t,F)+tr_F(t,G);
    int64_t need=p->gain+tp_h(p,f,1)+tp_h(p,g,1);
    if(p->row>=15){
        if(qa_short(p,f,F,g,G))return 1;
    }else if(d5f_fl(t->diag-z,2)+tp_pen(t,z,tp_rate(f)+tp_rate(g))>need)return 1;
    if(F-f<=1&&G-g<=1){printf("short fail %lld %lld need=%lld\n",(long long)f,(long long)g,(long long)need);return 0;}
    if(F-f>=G-g){
        int64_t m=(f+F)/2;
        return tp_short(p,f,m,g,G)&&tp_short(p,m,F,g,G);
    }
    int64_t m=(g+G)/2;
    return tp_short(p,f,F,g,m)&&tp_short(p,f,F,m,G);
}
static int64_t tp_perp(int64_t f){
    return d5p3_sqrt_up(TR*(TR-tr_l(f,f)));
}
static int64_t tp_tan(int64_t a,int64_t s,int64_t f){
    return d5f_mx(0,d5f_fl(a*f-TR*(int64_t)TR50,s));
}
static TpEntry tp_get(TpPath *p,int64_t a,int64_t s,int64_t f){
    unsigned key=((unsigned)a*2531011u+(unsigned)f*214013u) >> 16;
    TpEntry *v=&p->cache[key];
    if(v->a!=a||v->f!=f){
        v->a=a;v->f=f;v->gap=0;
        if(!f){v->ordinary=tr_ratio(&p->t,a,s,0);v->cap=0;return *v;}
        int64_t b=tp_tan(a,s,f);
        p->t.m=f;
        v->ordinary=tr_envelope(&p->t,a,s,b,0,&v->gap);
        v->cap=tr_envelope(&p->t,a,s,b,1,0);
        ++p->miss;
    }
    return *v;
}
static int64_t tp_q(int64_t f){
    int64_t z=tr_h(f,f);
    return d5f_ce(4*tr_h(z,z-TR25),3);
}
static int64_t tp_plane_rem(int64_t f,int64_t p){
    return d5p3_sqrt_up(TR*d5f_mx(0,TR-tr_l(f,f)-tr_l(p,p)));
}
/* Average the two 21-line selections, retaining both the loss
   on their common outer pair and the loss from their inner pair. */
static int tp_swap(int64_t a,int64_t s,int64_t D,int64_t f,int64_t F,int64_t g,int64_t G){
    if(a<94000000||G>73500000)return 0;
    const int64_t t=102800000,e=1903LL*TR/2056,E=e+1;
    int64_t A=tr_l(e,e),B=tr_h(E,E);
    int64_t lhs=tr_h(B,tp_q(F)+tp_q(G));
    /* D is a lower bound on 1-a^2. */
    int64_t coeff=d5f_fl(7*A,6)+9*tr_l(t,t)/10-tr_h(E,t)-d5f_ce(2*tr_h(B,TR-tr_l(a,a)),3);
    int64_t rhs=18360000-3*tr_h(TR-e,TR-e)+tr_l(coeff,D);
    int64_t p=tp_tan(a,s,f),q=tp_tan(a,s,g);
    int64_t h=tr_l(a,f)-tr_h(s,tp_perp(f));
    int64_t low=tr_l(h,g)-tr_h(tp_perp(h),tp_perp(g));
    int64_t r=d5f_fl((2*g-d5p3_sqrt_up(TR*(TR-D)))*TR,2*s);
    int64_t top=d5f_ce(F,2)-tr_l(p,r)+tr_h(tp_plane_rem(f,p),tp_plane_rem(g,q));
    if(top<0&&low>=-TR50){
        int64_t z=tr_l(top,top),Z=tr_h(low,low);
        rhs+=8*tr_l(A,d5f_mn(tr_l(z,TR25-z),tr_l(Z,TR25-Z)))/3;
    }
    if(rhs<=lhs)return 0;
    TrCheck raw={0};raw.m=f;
    return tr_ratio(&raw,a,s,p)>=47300000;
}

/* Charge the actual primary product f and reserve the cross loss. */
static int64_t tp_adj(TrCheck *t,int64_t a,int64_t s,int64_t f,int64_t F,int64_t x) {
    int64_t w=d5f_mx(0,tr_l(a,f)-tr_h(s,d5p3_sqrt_up(TR*(TR-tr_l(f,f)))));
    int64_t z=tr_l(w,w),e=tr_h(F,F)-TR25;
    int64_t v=d5f_mx(0,tr_h(x,2*e+TR25-z)-tr_l(z,tr_R(t,z,0)));
    return tr_h(v,TR25-z);
}

static int64_t tq_second(int64_t x,int64_t X,int64_t y,int64_t Y);
/* Tangent bound for the row residual with common weights.
   z = (g(d) - V)_+ lies in [0,G]. */
static int qa_rows(int64_t target){
    const int64_t t=100700000,l=79860000,B=14950000,e=3729LL*TR/4028;
    const int64_t k=4*l/3,T=tr_l(t,t),b=tr_l(k,2*TR-l)-T;
    if(l!=TR-t/5||2*t-9*T/5-B!=3921180||2*t*299!=B*4028||
       2*tr_l(t,TR-l)<B||t<tr_h(k,TR/4)||
       T>4*tr_l(l,31800000)||2*(2*e-2*l+tr_l(l,l)*TR/(TR+t/20))<3*57400000)return 0;
    for(int64_t a=-TR/5;a<TR/20;a+=200){
        int64_t h=a+200,g=tr_l(a+TR/5,TR/20-h),G=tr_h(h+TR/5,TR/20-a);
        int64_t x=tr_l(t,a),X=tr_h(t,h);
        int64_t r=d5f_mx(x,d5f_mn(X+tr_h(k,G),-b*TR/(2*k)));
        int64_t w=tr_l(2*r,r<0?X:x)-tr_h(r,r)+tr_l(B,a)+tr_l(T,g);
        w+=tr_l(G,d5f_mn(0,b+tr_l(2*r,k)));
        if(w<target)return 0;
    }
    return 1;
}
/* Coarse and refined covers cache only certified offsets, keyed by
   the angular interval and both allowed neighbor deficits.
   A quartic on the inner axes for the two overlapping
   selections. Coefficients multiply X^2,V^2,X^4,V^4,X^2 V^2. */
static const int qa_coef[][5]={
 {200,75,-220,-145,94},{180,95,-190,-145,-50},{170,95,-180,-140,-130},{130,90,-145,-117,135},{130,56,-147,-45,210},{85,95,-90,-160,163},{20,63,-30,-49,252},{0,65,0,-63,210},{0,115,0,-235,123},{50,131,-78,-285,104},{130,170,-138,-330,-76},{0,95,0,-150,155},{0,78,0,-75,211},{0,68,0,-55,201},{0,85,0,-142,88},
 {440,-80,-395,334,-1210},{260,43,-300,15,220},{200,38,-230,0,234},{155,38,-177,0,260},{115,38,-133,0,346},{76,40,-94,0,424},{40,40,-51,0,450},{16,40,-20,0,422},{0,40,0,0,375},{0,40,0,0,323},{0,40,0,0,240},
};

enum { QA_ROWS=44,QA_COLS=31 };
static const char qa_choose[QA_ROWS][QA_COLS+1]={
    "PQQQRRSETTUUVVWXXXXXXYYYZZZZZZZ",
    "PQQQRRSEETUUVVWXXXXXXYYYZZZZZZN",
    "PQQQRRSSETUUVVWXXXXXYYYZZZZZZNN",
    "PQQQRRSSETUUVVWXXXXXYYYZZZZZZNN",
    "PQQQRRSSETUUVVWXXXXXYYYZZZZZNLL",
    "PQQQRRSSETUUVVWXXXXYYYZZZZZZHLL",
    "PQQQRRSSETUUVVWXXXXYYYZZZZZHLLL",
    "PQQQRRSSETTUVVWXXXXYYYZZZZHLLLL",
    "PQQQRRSSETTUVWWXXXYZZZZZZHLOOOO",
    "PQQQRRSSETTUVWWXXYZZZZZNLLOOOOO",
    "PQQQRRSSETTTVWWGXZZZZZNLLOOOOOO",
    "PQQQRRSSETTTVWWGZGGGGGHLOOOOOOO",
    "PQQQRRSSETTTFWWGNNNNNHLOOOOOOOO",
    "PQQQRRSSEDDTFGGNNNNNHLOOOOOOOOO",
    "PQQQRRSSEDDFFGNHHHHHLOJJJJJJJJJ",
    "PQQQRRSSEDDFFGHHHHHLLOJJJJJJJJJ",
    "PQQQRRSSEDDFFGHHHHHLLOJJJIIIIII",
    "PQQRRRSEEDDFFFLLLLLLOIIIIIIIIII",
    "PQQRRRREEDDFFFFLLLLOIIIIIIIIIII",
    "PQQRRRBBEDDFFFFLLLOIIIIIIIIIIII",
    "PQRRRRBBDDDFFFFLLOIIIIIIIIIIIII",
    "PQAAAABBDDDFFFFLOOIIIIIIIIIIIII",
    "QRAAAABBDDDFFFFLOOIJJJJJJJJJJJJ",
    "QRAAAABBDDFFFFFLOIJJJJJJJJJJJJJ",
    "QBAAAABBDDFFFFFOIJJJJJJJJJJJJJJ",
    "QBAAAABBDFFFFFFOIJJJJJJJJJJJJJJ",
    "QBAAAABBCCFFFFOJJJJJJJJJJJJJJJJ",
    "QBAAAABBCCFFFOJJJJJJJJJJJJJJJJJ",
    "QBAAAABBCCCFFOJJJJJJJJJJJJJJJJJ",
    "RBAAAABBCCCKKKJJJJJJJJJJJJJJJJJ",
    "RBAAAABBCCCKKKJJJJJJJJJJJJJJJJJ",
    "BBAAAABCCCCKKKJJJJJJJJJJJJJJJJJ",
    "BBAAAABCCCCKKKJJJJJJJJJJJJJJJJJ",
    "BBAAAACCCCCKKKJJJJJJJJJJJJJJJJJ",
    "BBAAABCCCCCKKKKJJJJJJJJJJJJJJJJ",
    "BBAAABCCCCCKKKKJJJJJJJJJJJJJJJJ",
    "BBAAABCCCCKKKKKKJJJJJJKKKKKKKKK",
    "BBAAACCCCCKKKKKKJJJKKKKKKKKKKKK",
    "BBAAACKCCKKKKKKKJJKKKKKKKKKKKKK",
    "BBAACKKKKKKKKKKKKKKKKKKKKKKKKKK",
    "BBAACKKKKKKKKKKKKKKKKKKKKKKKKKK",
    "BBAACKKKKKKKKKKKKKKKKKKKKKKKKKK",
    "BBACKKKKKKKKKKKKKKKKKKKKKKKKKKK",
    "BBACKKKKKKKKKKKKKKKKKKKKKKKKKKK"
};
static const char qa_tight[QA_ROWS][24]={
    "PQQQRRSETTUUVVWXXXXXXXX",
    "PQQQRRSSETUUVVWXXXXXXXX",
    "PQQQRRSSETUUVVWXXXXXXXX",
    "PQQQRRSSETUUVVWXXXXXXXX",
    "PQQQRRSSETUUVVWXXXXXXXX",
    "PQQQRRSSETUUVVWXXXXXXXX",
    "PQQQRRSSETUUVVWXXXXXXXX",
    "PQQQRRSSETTUVVWXXXXXXXX",
    "PQQQRRSSETTUVVWXXXXXXXX",
    "PQQQRRSSETTUVWWXXXXXXXX",
    "PQQQRRSSETTTVWWWXXXXXXX",
    "PQQQRRSSETTTVWWWXXXXXXX",
    "PQQQRRSSETDTFWWWXXXXXXX",
    "PQQQRRSSEEDTFWWWXXXXXXX",
    "PQQQRRSSEEDTFWWGXXXXXXX",
    "PQQQRRSSEEDTFWGGXXXXXXX",
    "PQQQRRSSEEDFFWGGXXXXXXX",
    "PQQQRRSSEEDFFGGGXXXXXXX",
    "PQQRRRSSEEDFFGGGXXXXXXX",
    "PQQRRRRSEEDFFGGGXXXXXXX",
    "PQQRRRSSEEDFFGGGXXXXXXX",
    "PQQRRRSSEEDFFGGGXXYYYYY",
    "PQQRRRSSEEDFFGGGXXXXXXX",
    "PQQRRRSSEEDFFGGGXXXXXXX",
    "PQQRRRBBEDDFFGGGNYYYYYY",
    "PQQRRABBEDDFFGGGNNYYYYY",
    "PQQRRABBEDDFFGGGNNYYYYY",
    "PQQRRABBDDDFFGGGNNNNNNN",
    "PQQRRABBDDDFFGGGNNNNNNN",
    "PQRRRABBDDDDFGGGNNNNNNN",
    "PQRRRABBCDDDFGGGNNNNNNN",
    "PQRRBABBCDDFFGGGNNNNNNN",
    "PQRRBABBCCCFFGGGNNNNNNN",
    "PQRRBBBBCCCFFGGGNNNNNNN",
    "PQRRBBBBCCCFFFGMNNNNNNN",
    "PQRRBBBBCCCFFFMMMNNNNNN",
    "PQRRBBBBCCCCFFMMMNNNNNN",
    "PQRRBBBBCCCCFFMMNNNNNNN",
    "PQRBBBBBCCCCFFMNNNNNNNN",
    "PPRBBBBBCCCCFMNNNNNNNNN",
    "PPRBBBBCCCCCKNNNHHHHHHH",
    "PPRBBBBCCCCCKNNHHHHHHHH",
    "PPRBBBBCCCCCKNHHHHHHHHH",
    "PPRBBBBCCCCCKNHHHHHHHHH"
};
typedef struct {int64_t l,L,v,V,p;} QaSide;
typedef struct {int64_t z[5],shift,credit;} QaTest;
typedef struct {int64_t a,A,count;QaSide b[2];QaTest *t;} QaDomain;
enum { QA_N=4, QA_J=2 };
static QaTest qa_standard[2][QA_ROWS][QA_COLS];
static QaTest qa_table[7][QA_ROWS*QA_N][QA_COLS*QA_J];
static int64_t qa_nbox,qa_nshift;
static int64_t qa_sq(int64_t l,int64_t h){
    int64_t t=d5f_mx(0,d5f_mx(l,-h));return tr_l(t,t);
}
static int64_t qa_loss(int64_t l,int64_t h){
    int64_t z=qa_sq(l,h),k=d5f_mx(-l,h);
    if(z>TR25)return 10LL*TR;
    if(k>=TR50||!z)return 0;
    int64_t Z=tr_h(k,k);
    return d5f_mn(tr_l(z,TR25-z),tr_l(Z,TR25-Z));
}
static int64_t qa_side(const QaSide *b,int64_t x,int64_t X,int64_t y,int64_t Y,int64_t m,int plus){
    int64_t w=tr_h(b->p,m);
    int64_t l=tr_l(b->l,x)-w+(plus?tr_l(b->v,y):-tr_h(b->V,Y));
    int64_t h=tr_h(b->L,X)+w+(plus?tr_h(b->V,Y):-tr_l(b->v,y));
    return qa_loss(l,h);
}
static int64_t qa_quad(int64_t p,int64_t a,int64_t x,int64_t X){
    int64_t b=p+tr_h(a,a>0?X:x);
    return tr_h(b,b>0?X:x);
}
static int64_t qa_test(const int64_t *z,int64_t x,int64_t X,int64_t y,int64_t Y){
    int64_t b=z[4]>0?tr_h(X,Y):tr_l(x,y);
    return qa_quad(z[0],z[2],x,X)+qa_quad(z[1],z[3],y,Y)+tr_h(z[4],b);
}
/* r is the larger product and y is half the signed difference.
   A loose leaf may lower the constant. It may never be skipped. */
static void qa_box(QaDomain *p,int64_t r,int64_t R,int64_t y,int64_t Y){
    if(y>R)return;
    ++p->count;
    Y=d5f_mn(Y,R);r=d5f_mx(r,y);
    int64_t x=d5f_mx(0,r-Y),X=R-y;
    int64_t u=2*tr_l(x,x)*TR/(TR+p->A),v=2*tr_l(y,y)*TR/(TR-p->a);
    if(u+v>TR)return;
    int64_t U=d5f_mn(TR-v,d5f_ce(2*tr_h(X,X)*TR,TR+p->a));
    int64_t V=d5f_mn(TR-u,d5f_ce(2*tr_h(Y,Y)*TR,TR-p->A));
    int64_t w=qa_test(p->t->z,u,U,v,V);
    int64_t b=qa_loss(r,R)+qa_loss(r-2*Y,R-2*y);
    int64_t del=4*tr_h(X,Y);
    w+=tr_h(31800000,tr_h(del,del));
    if(w<=tr_l(57400000,b)+p->t->shift)return;
    int64_t m=d5p3_sqrt_up((TR-u-v)*TR);
    int64_t f=qa_side(&p->b[0],x,X,y,Y,m,1)+qa_side(&p->b[1],x,X,y,Y,m,0);
    int64_t g=qa_side(&p->b[1],x,X,y,Y,m,1)+qa_side(&p->b[0],x,X,y,Y,m,0);
    int64_t need=w-tr_l(57400000,b+2*d5f_mn(f,g));
    if(need<=p->t->shift)return;
    if((R-r<=270&&Y-y<=240)||p->count>600000){
        p->t->shift=need+(p->count>60000?4200:400);return;
    }
    if(((R-r)*2>=Y-y&&R-r>270)||Y-y<=240){
        int64_t mid=(r+R)/2;
        qa_box(p,mid,R,y,Y);qa_box(p,r,mid,y,Y);
    }else{
        int64_t mid=(y+Y)/2;
        qa_box(p,r,R,y,mid);qa_box(p,r,R,mid,Y);
    }
}
static int64_t qa_mate(int64_t c){return (c+tr_lo(3LL*(TR*(int64_t)TR-c*c)))/2;}
static void qa_setup_side(QaSide *v,int64_t c,int64_t C,int64_t delta){
    *v=(QaSide){TR,0,10LL*TR,0,0};
    for(int64_t l=c;l<C;l+=1000){
        int64_t h=l+1000,a=qa_mate(h),A=d5p3_mate_up(l),s=tp_perp(a);
        int64_t f=d5f_mx(67500000,l-delta),t=tp_tan(a,s,f);
        int64_t k=tr_h(s,tp_perp(f));
        v->l=d5f_mn(v->l,f-d5f_ce(k*TR,TR+a));
        v->L=d5f_mx(v->L,d5f_ce((h+TR50)*TR,TR+a));
        v->v=d5f_mn(v->v,(f-TR50)*TR/(TR-a));
        v->V=d5f_mx(v->V,f+d5f_ce(k*TR,TR-A));
        v->p=d5f_mx(v->p,tp_plane_rem(f,t));
    }
}
/* Lower bound after completing squares. The constant offset
   has been removed from the three exceptional vertices. */
static int64_t qa_credit(const QaTest *t){
    const int64_t *z=t->z;
    int64_t d=z[0],e=z[1],a=z[2],b=z[3],c=z[4];
    int64_t mu=d5f_fl(d+e,5)+d5f_fl(3*(a+b)+c,35)-t->shift;
    int64_t m=d5f_mx(-mu,mu+2);
    int64_t x=d+d5f_fl(6*a+c,9),y=e+d5f_fl(6*b+c,9);
    int64_t H=48*(tr_h(a,a)+tr_h(b,b))+12*tr_h(a,b)+17*tr_h(c,c)
             -24*(tr_l(a,c)+tr_l(b,c));
    int64_t N=tq_second(x,x+1,y,y+1);
    int64_t q=21*tr_h(m,m)+d5f_ce(H,168)+d5f_ce(9*N,5);
    q+=d5f_ce(tr_h(181260000,tr_h(181260000,N))*TR,3921180);
    return 21*mu+3*tr_l(3729LL*TR/4028,t->shift)-d5f_ce(q,4);
}
static int64_t qa_bound(const int64_t *z,int64_t a,int64_t A,int64_t s,int64_t f,int64_t F){
    const int64_t e=3729LL*TR/4028;
    int64_t lo=tr_l(a,f)-tr_h(s,tp_perp(f)),top=-TR;
    int64_t step=(TR50-lo)/32+1;
    for(int j=0;j<32;j++){
        int64_t l=lo+j*step,h=d5f_mn(TR50,l+step);
        if(l>TR50)break;
        int64_t x=tr_l(f+l,f+l)*TR/(2*(TR+A)),X=d5f_ce(tr_h(F+h,F+h)*TR,2*(TR+a));
        int64_t y=tr_l(f-h,f-h)*TR/(2*(TR-a)),Y=d5f_ce(tr_h(F-l,F-l)*TR,2*(TR-A));
        Y=d5f_mn(TR,Y);
        int64_t u=qa_test(z,x,X,y,Y)-4*tr_l(e,qa_loss(l,h))/3;
        top=d5f_mx(top,u);
    }
    return top;
}
/* In the fine pass use shorter c and c-g intervals and
   additional c-f bounds. The mean-square difference contributes
   e^2 (7-4D)D/6 after the two t-dependent terms cancel. */
static int qa_swap(int fine,int64_t l,int64_t h,int64_t f,int64_t F,int64_t g,int64_t G){
    if(f<67500000||g>h||l<69300000||h>73700000||h-g>1500000||h-l>100000||g<f)return 0;
    if(fine&&(h-l>10000||F-f>10000||G-g>10000))return 0;
    const int64_t e=3729LL*TR/4028,E=e+1;
    int64_t a=qa_mate(h),A=d5p3_mate_up(l),s=tp_perp(a),D=TR-tr_h(A,A);
    int64_t u=tr_l(e,e),v=tr_h(E,E);
    int64_t coeff=d5f_fl(7*u,6)-d5f_ce(2*tr_h(v,TR-tr_l(a,a)),3);
    int64_t rhs=18*995000-3*tr_h(TR-e,TR-e)+tr_l(coeff,D);
    int64_t lhs=tr_h(v,tp_q(F)+tp_q(G));
    int64_t p=tp_tan(a,s,f),q=tp_tan(a,s,g);
    int64_t j=tr_l(a,f)-tr_h(s,tp_perp(f));
    int64_t low=tr_l(j,g)-tr_h(tp_perp(j),tp_perp(g));
    int64_t r=d5f_fl((2*g-A)*TR,2*s);
    int64_t top=d5f_ce(F,2)-tr_l(p,r)+tr_h(tp_plane_rem(f,p),tp_plane_rem(g,q));
    if(top<0&&low>=-TR50)rhs+=8*tr_l(u,qa_loss(low,top))/3;
    const int n=fine?QA_N:1,m=fine?QA_J:1,end=QA_ROWS*n;
    const int64_t step=100000/n;
    int i0=(int)d5f_mn(end-1,(l-69300000)/step),col=(int)d5f_ce(h-g,50000/m);
    int mode=fine?(int)d5f_mn(6,d5f_mx(0,d5f_ce(h-f-1100000,400000))):(h-f>1100000||col>22);
    for(int i=i0;i<end;i++){
        QaTest *w=fine?&qa_table[mode][i][col]:&qa_standard[mode][i][col];
        if(!w->shift){
            int64_t c=69300000+i*step,C=c+step;
            int I=i/n,J=(col+m-1)/m;
            int code=(!mode&&J<=22?qa_tight[I][J]:qa_choose[I][J])-'A';
            if(code<0||code>=26)return 0;
            int64_t width=(mode==6||(!fine&&mode))?TR:1100000+400000*mode;
            QaDomain p={0};p.a=qa_mate(C);p.A=d5p3_mate_up(c);
            qa_setup_side(&p.b[0],c,C,width);
            qa_setup_side(&p.b[1],c,C,col*(50000/m));
            p.t=w;
            for(int r=0;r<5;r++)w->z[r]=qa_coef[code][r]*10000;
            w->shift=2400;
            qa_box(&p,0,TR50,0,d5p3_sqrt_up(TR*(TR-p.a)/2));
            w->credit=qa_credit(w);qa_nbox+=p.count;++qa_nshift;
        }
        int64_t cost=qa_test(w->z,(TR+a)/2,d5f_ce(TR+A,2),(TR-A)/2,d5f_ce(TR-a,2));
        cost+=qa_bound(w->z,a,A,s,f,F)+qa_bound(w->z,a,A,s,g,G);
        if(rhs+w->credit<=lhs+tr_h(cost>0?E:e,cost))return 0;
        if(h<=69300000+(i+1)*step)return 1;
    }
    return 0;
}

static int tp_long(TpPath *p,int64_t lo,int64_t hi,int64_t f,int64_t F,int64_t g,int64_t G){
    if(++p->nodes>6000000)return 0;
    g=d5f_mx(g,f);G=d5f_mn(G,hi);
    if(g>G)return 1;
    F=d5f_mn(F,G);lo=d5f_mx(lo,g);
    TrCheck *t=&p->t;
    int64_t a=d5f_fl(hi+tr_lo(3*(TR*(int64_t)TR-hi*hi)),2),A=d5p3_mate_up(lo);
    int64_t x=tr_F(t,F),y=tr_F(t,G),z=tr_F(t,A);
    int64_t need=p->row>=15?qa_need(p,f,F,g,G,x,y,z):2*p->gain+(tp_h(p,f,1)-tp_h(p,G,0))+z-t->diag+d5f_ce(x+y,2)
        -tp_pen(t,x+z,tp_rate(f)+1960000)-tp_pen(t,y+z,tp_rate(g)+1960000);
    if(need<0)return 1;
    int64_t D=TR-tr_h(A,A),Dh=TR-tr_l(a,a),s=d5p3_sqrt_up(TR*Dh);
    if((t->mass&&a>=97100000)||(p->row>=15&&qa_swap(0,lo,hi,f,F,g,G))||
       tp_swap(a,s,D,f,F,g,G)){++p->cut;return 1;}
    int64_t best=0;
    if(hi-lo<=1700000&&F-f<=5000000&&G-g<=3400000){
        int64_t d=tr_h(G,G)-TR25,e=tr_h(F,F)-TR25;
        int64_t v=(t->mass?tr_l(t->mass,D)*2/35:41*D/35)-d5f_ce(tr_h(Dh,Dh),2)-d5f_ce(tr_h(d,d)+tr_h(e,e),4);
        int64_t cost=d5f_ce((t->mass?76:134)*tr_h(Dh,Dh)*TR,100*tr_l(a,a));
        int64_t r=t->mass?tp_get(p,a,s,0).ordinary:tr_ratio(t,a,s,0);
        int64_t l=d5f_mx(0,d5f_fl(a-d5p3_sqrt_up(3*TR*Dh),2)),delta=TR25-tr_l(l,l);
        int64_t loss=d5f_ce(tr_h(delta,delta),2);
        int64_t cap=hi>=79000000?3000000:hi>=75800000?4650000:hi>=74100000?5900000:7000000;
        int64_t mx=d5f_mn(cap*tr_l(a,a)/Dh,2*r+1300000LL*TR/loss);
        TpEntry b=tp_get(p,a,s,f),B=tp_get(p,a,s,g);
        mx=d5f_mn(mx,2*d5f_mn(b.ordinary,B.ordinary));
        for(int j=0;j<4;++j){
            int64_t upper=d5f_mn(mx,d5f_mn((j&1)?b.cap:b.ordinary,(j&2)?B.cap:B.ordinary));
            int64_t slope=v-loss-((j&1)?b.gap/2:0)-((j&2)?B.gap/2:0);
            int64_t k=d5f_mn(upper,d5f_mx(0,slope*TR/(2*cost)));
            k=d5f_mx(k,d5f_mn(upper,r));
            int64_t inc=tr_h(d5f_mx(0,k-b.ordinary),b.gap)+tr_h(d5f_mx(0,k-B.ordinary),B.gap);
            int64_t adj=tp_adj(t,a,s,f,F,k)+tp_adj(t,a,s,g,G,k);
            best=d5f_mx(best,tr_value(k,r,v,loss,cost)+tr_bonus(t,a,k,r,loss)-d5f_ce(2*inc+adj,4));
            if(2*best>need)return 1;
        }
    }
    if(p->row>=15&&qa_swap(1,lo,hi,f,F,g,G)){++p->cut;return 1;}
    if(hi-lo<=1&&F-f<=1&&G-g<=1){
        printf("long fail c=%lld f=%lld g=%lld need=%lld have=%lld nodes=%lld\n",(long long)lo,(long long)f,(long long)g,(long long)need,(long long)(2*best),(long long)p->nodes);
        fflush(stdout);return 0;
    }
    if(hi-lo>=F-f&&hi-lo>=G-g){
        int64_t m=(lo+hi)/2;
        return tp_long(p,lo,m,f,F,g,G)&&tp_long(p,m,hi,f,F,g,G);
    }
    if(F-f>=G-g){
        int64_t m=(f+F)/2;
        return tp_long(p,lo,hi,f,m,g,G)&&tp_long(p,lo,hi,m,F,g,G);
    }
    int64_t m=(g+G)/2;
    return tp_long(p,lo,hi,f,F,g,m)&&tp_long(p,lo,hi,f,F,m,G);
}
/* Separate exterior weights for Q and H. Only the cycle needs
   a nonnegative shift of its quadratic coefficient. All bounds
   here and in tp_long are in units of 1/TR. */
static int tp_setup17(TrCheck *t,int m,int high,int u,int r0,int v0,int tiny,int slope){
    if(m<659||high<m||high>836||u<90||u>120||r0<900||r0>1000||
       v0<700||v0>r0||tiny<1||tiny>1100||slope<0||slope>1500||
       !tr_init(t,17,m,high,89))return 0;
    int64_t r=r0*100000,v=v0*100000,U=u*100000;
    if(32768000LL*r<=353587LL*u*v)return 0;
    t->u=u;t->tiny=tiny*100000;
    t->mass=12*r+17LL*TR/2;
    int64_t W=12*v+17LL*TR/2;
    /* R increases up to 1/4 and decreases in the multiplier u.
       The mixed multiplier is below .093 and has R(0)>0. */
    if(tr_R(t,TR25,1)>TR||t->c[1]*TR+2*t->c[2]*TR25<=0)return 0;
    for(int64_t l=0;l<4000000;l+=1000){
        int64_t h=l+1000,R=tr_R(t,l,0);
        int64_t need=d5f_ce(tr_h(t->tiny,tr_h(h,h))*TR,TR25-h);
        t->eta=d5f_mx(t->eta,need-tr_l(R<0?h:l,R));
    }
    if(tr_R(t,4000000,0)<0)return 0;
    t->u=93;
    if(tr_l(4000000,tr_R(t,4000000,0))<t->eta)return 0;
    /* The reverse ordered terms on the outside allow double loss.
       On [0,.04] bound 2(.25-z)R_mixed(z) from below. */
    for(int64_t l=0;l<4000000;l+=10000){
        int64_t h=l+10000;
        int64_t q=d5f_fl((tr_R(t,l,0)-TR)*u*v0,t->u*r0)+TR;
        if(2*tr_l(TR25-h,q)<tr_h(t->tiny,h))return 0;
    }
    t->u=u;
    t->diag=tr_F(t,TR);t->rho=slope*100000;
    for(int64_t x=t->m;x<TR;x+=10000){
        int64_t l=tr_l(x,x),h=tr_h(x+10000,x+10000);
        int64_t q=d5f_fl(u*(t->c[1]*TR+2*t->c[2]*h+3*t->c[3]*tr_l(l,l)),32768000);
        int64_t R=tr_R(t,l,0)+tr_l(d5f_mn(q,0),h-l);
        if(R<=0||tr_l(2*x,tr_l(2*l-TR25,R)+tr_l(tr_h(h,h-TR25),d5f_mn(0,q)))<t->rho)return 0;
    }
    const int64_t c=TR*(21LL*1024*5+4*4147)/(5*524288);
    const int64_t d=d5f_ce(TR*(524288LL+21*1024+4*4147),524288);
    t->constant=TR/28+tr_l(U,c)-d5f_ce(t->eta,20);
    t->R=t->mass/14+2*tr_l(U,tr_l(W,c))-d5f_ce(17*t->eta,20)-t->diag;
    int64_t b=d5f_ce(3*(24*tr_h(r,r)+17LL*TR/2),4)-tr_l(t->mass,t->mass)/14;
    int64_t bh=tr_h(24*tr_h(v,v)+17LL*TR/2,d)-2*tr_l(tr_l(W,W),c);
    t->goal=b+tr_h(U,bh)+d5f_ce(68*t->eta,5)+d5f_ce(17*t->diag,2);
    int64_t z=tr_l(t->m,t->m);
    return t->R>0&&t->diag>3*t->constant&&
        tr_l(tr_l(z,z-TR25),tr_R(t,z,0))>t->constant;
}

static TpPath tp_scratch;
static int tp_row(int n,int m,int high,int u,int row,int gain){
    TrCheck *t=&tp_scratch.t;
    if(row<0||gain<=0||gain>TR||row>=(int)(sizeof(tp_value)/sizeof(tp_value[0])))return 0;
    if(n==17){
        if(row>=15&&(m<TQ_FLOOR||high>TQ_TOP||u!=93))return 0;
        if(row<3||row-3>=(int)(sizeof(tp_data17)/sizeof(tp_data17[0])))return 0;
        const int *r=tp_data17[row-3];
        if(row>=15&&(r[6]!=0||r[0]!=m||r[1]!=high))return 0;
        if(!tp_setup17(t,m,high,u,r[3],r[4],r[5],r[6]))return 0;
    }else{
        if(n!=19||u!=89||m<659||high>712||row>=3||!tr_init(t,n,m,high,u))return 0;
        int64_t z=tr_l(65900000,65900000);
        if(tr_l(tr_l(z,z-TR25),tr_R(t,z,0))<=t->constant||t->diag<=3*t->constant)return 0;
    }
    for(int i=0;i<105;++i){
        int h=tp_value[row][i];
        if(h<0||h>TR||(i>0&&h>tp_value[row][i-1]))return 0;
    }
    for(int i=0;i<TP_COUNT;++i)tp_scratch.cache[i].a=0;
    tp_scratch.gain=gain;tp_scratch.row=row;tp_scratch.nodes=tp_scratch.miss=tp_scratch.cut=0;
    t->chord=1;t->plane=1;t->dense=1;
    tr_table(t);
    int64_t h=tp_h(&tp_scratch,high*100000,0);
    int64_t margin=n==17?2*h+n*tp_scratch.gain-t->goal:2*(2*h+n*tp_scratch.gain)-82*t->diag+1681*t->constant;
    int64_t start=m*100000;
    if(margin<=0)return 0;
    int ok=tp_short(&tp_scratch,start,TRMAX,start,TRMAX);
    ok=ok&&tp_long(&tp_scratch,start,TRMAX,start,TRMAX,start,TRMAX);
    printf("BOX potential n%d m%d..%d u%d row%d gain%d margin%lld nodes%lld fresh%lld swaps%lld ok%d\n",n,m,high,u,row,gain,(long long)margin,(long long)tp_scratch.nodes,(long long)tp_scratch.miss,(long long)tp_scratch.cut,ok);fflush(stdout);
    return ok;
}


/* A separate three-variable cover for every length from seven on.
   The strong magnitude ranges from .973 to mate(.659). */
static int tp_ceiling_check(int bound,int verbose){
    const int64_t floor=65900000,step=50000;
    if(bound<970||bound>980)return 0;
    int64_t count=0;
    int64_t last=d5p3_mate_up(floor);
    for(int64_t a=bound*100000;a<last;a+=10000){
        int64_t A=d5f_mn(a+10000,last),C=d5p3_mate_up(a);
        int64_t s=tp_perp(a),D=TR-tr_h(A,A);
        for(int64_t f=floor;f<=C;f+=step)for(int64_t g=f;g<=C;g+=step){
            if(!tp_swap(a,s,D,f,d5f_mn(f+step,C),g,d5f_mn(g+step,C)))return 0;
            ++count;
        }
    }
    if(verbose)printf("BOX shared selections upper %d/1000 boxes=%lld\n",bound,(long long)count);
    return count>0;
}
static int tp_ceiling(int bound){return tp_ceiling_check(bound,1);}
/* Eigenvalue, denominator and half-angle comparisons for the
   four consecutive angular defects in D5SignedWalk.md. */
static int tp_turns(int64_t target){
    const int64_t tab[][5]={
        {280,301,1000,171,1200},{450,471,1180,193,1400},{753,753,1590,171,2250}
    };
    if(target<0||target>1800000)return 0;
    for(int i=0;i<3;++i){
        const int64_t *r=tab[i];
        int64_t t=r[4]*10000;
        int64_t k=tr_lo(TR*(TR-tr_h(t,t)));
        int64_t need=t-tr_h(173300000,TR-k);
        if((r[2]-877)*(r[2]-r[0])<=r[0]*r[1]||r[2]*target>=r[3]*need)return 0;
    }
    return 1;
}

/* Two weights on the twelve outside lines. Keep the quartic
   and degree-ten sums separate. See D5SignedWalk.md, Section 8. */
static int tp_tail17(int m,int verbose){
    TrCheck t;
    if(m<820||m>860||!tr_init(&t,17,m,m,89))return 0;
    const int64_t r=95000000,v=75000000,slope=195200000,mean=86119000;
    const int64_t w=12*r+17LL*TR/2,W=12*v+17LL*TR/2;
    const int64_t d=d5f_ce(TR*(524288LL+21*1024+4*4147),524288);
    const int64_t c=TR*(21LL*1024*5+4*4147)/(5*524288);
    const int64_t u=11700000;
    /* R is increasing below 1/4. Its derivative is positive
       also on the mixed and exterior blocks. */
    t.u=117;
    if(32768000LL*r<=353587LL*t.u*v)return 0;
    int64_t eps=0;
    for(int64_t z=0;z<TR25;z+=1000){
        int64_t h=z+1000,q=tr_R(&t,z,0);
        if(t.c[1]*TR+2*t.c[2]*h<0)return 0;
        if(q<0)eps=d5f_mx(eps,tr_h(tr_h(h,TR25-z),-q));
    }
    /* Check the linear majorant on the entire angular interval. */
    int64_t J=0,top=d5p3_mate_up(m*100000);
    for(int64_t x=m*100000;x<top;x+=500){
        int64_t y=d5f_mn(top,x+500);
        int64_t a=tr_l(x,x),b=tr_h(y,y);
        int64_t R=tr_R(&t,a,1);
        int64_t deriv=d5f_ce(t.u*(t.c[1]*TR+2*t.c[2]*a+3*t.c[3]*tr_h(b,b)),32768000);
        R+=tr_h(d5f_mx(0,deriv),b-a);
        if(R<=0)return 0;
        J=d5f_mx(J,tr_h(tr_h(b,b-TR25),R)+tr_h(slope,mean-x));
    }
    if(100000LL*d5f_exact_mean(17)>86119LL*d5f_scale)return 0;
    int64_t base=d5f_ce(3*(24*tr_h(r,r)+17LL*TR/2),4)-tr_l(w,w)/14;
    int64_t add=tr_h(24*tr_h(v,v)+17LL*TR/2,d)-2*tr_l(tr_l(W,W),c);
    int64_t gap=base+tr_h(u,add)+119*eps+17*J;
    if(verbose)printf("BOX two weights n17 floor%d eps%lld J%lld gap%lld ok%d\n",m,(long long)eps,(long long)J,(long long)gap,gap<0);
    return gap<0;
}
/* Sole conflict. Retain the signed sum and difference of the
   endpoint projections. See D5AxialQuartic.md for the identity. */
static int tq_rows(void){
    const int64_t t=97400000,B=14135000,l=80520000,e=93750000;
    if(l!=TR-t/5||e<l||2*t-9*tr_h(t,t)/5-B!=9903320||
       B-2*tr_l(t,TR-e)!=1960000||2*tr_l(t,TR-l)<B||
       4*(2*e-2*l+tr_l(l,l)*TR/(TR+t/20))<3*117500000)return 0;
    for(int64_t a=-TR/5;a<TR/20;a+=100){
        int64_t b=a+100;
        int64_t g=tr_l(a+TR/5,TR/20-b),G=tr_h(b+TR/5,TR/20-a);
        int64_t lo=tr_l(t,a)+4*tr_l(l,g)/3,hi=tr_h(t,b)+d5f_ce(4*tr_h(l,G),3);
        int64_t v=d5f_mx(0,d5f_mx(lo,-hi));
        if(tr_l(v,v)+4*tr_l(tr_l(l,2*TR-l),g)/3+tr_l(B,a)<943700)return 0;
    }
    return 1;
}
/* At fixed y=|r-s| the difference of the two quartics is
   concave in (r+s)^2. The second endpoint factors as y times
   a cubic. Check it even at y=0. */
static int tq_compatible(int64_t m,int64_t A,int64_t B,int64_t C,int64_t D){
    const int64_t k=14687500;
    int64_t a=k-A,b=k+B,c=k+C,d=6*k+D,V=2*(TR-m);
    if(a<=0||c<=0||d<=0||b<tr_h(c,V)||b>5*a+d)return 0;
    int64_t end=d5p3_sqrt_up(V*TR);
    for(int64_t y=0;y<end;y+=100){
        int64_t Y=y+100;
        int64_t q=2*a+tr_l(4*a+2*d,tr_l(y,y));
        if(q<tr_h(5*a+d-b,Y)+tr_h(a+d+c,tr_h(Y,tr_h(Y,Y))))return 0;
    }
    return 1;
}
/* Upper bound the squared norm of diag(x,y,0,0,0) minus its
   trace part, with signed intervals [x,X], [y,Y]. */
static int64_t tq_second(int64_t x,int64_t X,int64_t y,int64_t Y){
    int64_t u=d5f_mx(-x,X),v=d5f_mx(-y,Y),w=d5f_mx(0,d5f_mx(x+y,-X-Y));
    return tr_h(u,u)+tr_h(v,v)-tr_l(w,w)/5;
}
static int64_t tq_margin(int64_t f,int64_t F,int64_t A,int64_t B,int64_t C,int64_t D){
    int64_t k=2*(TR+f),K=2*(TR+F),l=2*(TR-F),L=2*(TR-f);
    int64_t u=tr_l(A,k),U=tr_h(A,K),v=-tr_h(B,L),V=-tr_l(B,l);
    int64_t a=-tr_h(A,tr_h(K,K)),aa=-tr_l(A,tr_l(k,k));
    int64_t b=tr_l(C,tr_l(l,l)),bb=tr_h(C,tr_h(L,L));
    int64_t c=tr_l(D,tr_l(k,l)),cc=tr_h(D,tr_h(K,L));
    int64_t mu=d5f_fl(u+v,5)+d5f_fl(3*(a+b)+c,35);
    int64_t M=d5f_ce(U+V,5)+d5f_ce(3*(aa+bb)+cc,35);
    int64_t x=u+d5f_fl(6*a+c,9),X=U+d5f_ce(6*aa+cc,9);
    int64_t y=v+d5f_fl(6*b+c,9),Y=V+d5f_ce(6*bb+cc,9);
    int64_t H=48*(tr_h(a,a)+tr_h(bb,bb))+12*tr_h(aa,b)+17*tr_h(cc,cc)
             -24*(tr_l(a,cc)+tr_l(b,c));
    int64_t mr=d5f_mx(-mu,M);
    int64_t q=21*tr_h(mr,mr)+d5f_ce(H,168)+d5f_ce(9*tq_second(x,X,y,Y),5);
    int64_t h=tq_second(tr_l(175320000,x)+tr_l(980000,k),tr_h(175320000,X)+tr_h(980000,K),
                        tr_l(175320000,y)+tr_l(980000,l),tr_h(175320000,Y)+tr_h(980000,L));
    q+=d5f_ce(h*TR,9903320);
    int64_t r=tr_l(TR+f,TR+f),R=tr_h(TR+F,TR+F);
    int64_t s=tr_l(TR-F,TR-F),S=tr_h(TR-f,TR-f);
    int64_t pair=tr_h(A,R-tr_l(r,r))-tr_l(B,s)+tr_h(C,tr_h(S,S))+tr_h(D,tr_h(R,S));
    int64_t e=93750000;
    return 19*943700-2*tr_h(TR-e,TR-e)-2*tr_h(tr_h(e,e),tp_q(F))+
           21*mu-2*tr_h(e,pair)-d5f_ce(q,4);
}
static int tq_proof(int limit,int verbose){
    static const int rows[][6]={
        {659,667,19,132,219,235380},{667,673,19,132,224,232320},
        {673,675,20,147,249,261030}
    };
    if(limit<674||limit>677||!tq_rows()){if(verbose)puts("tq fail rows");return 0;}
    int last=659;
    for(int i=0;i<3;i++){
        const int *z=rows[i];
        int64_t m=z[0]*100000,n=(i==2?limit:z[1])*100000;
        int64_t a=z[2]*100000,b=z[3]*100000,c=z[4]*100000,d=z[5]*100;
        if(z[0]!=last||!tq_compatible(m,a,b,c,d)){if(verbose)printf("tq fail cubic %d\n",i);return 0;}
        int64_t best=TR;
        for(int64_t f=m;f<n;f+=500)
            best=d5f_mn(best,tq_margin(f,f+500,a,b,c,d));
        if(verbose)printf("BOX axial sole %d..%d slack=%lld\n",last,(int)(n/100000),(long long)best);
        if(best<=0)return 0;
        last=(int)(n/100000);
    }
    return last==limit;
}
/* Paired directions. For an overlap block with entries a,b,c,d
   enclose the same-sign case for |a| and |bc|. Opposite signs
   and the final norm estimate are in D5AxialQuartic.md. */
static int tq_overlap(int adj){
    int64_t cap=adj?63500000:53600000,goal=adj?26500000:19000000;
    for(int64_t a=0;a<=cap;a+=100000){
        int64_t A=d5f_mn(a+100000,cap);
        for(int64_t h=0;h<=TR-a;h+=100000){
            if(!adj&&a+tr_l(24200000,tr_lo(h*TR))>cap)break;
            int64_t H=h+100000,z=d5f_ce(A*(TR-a-h),TR-a);
            int64_t w=z-H;
            int64_t top=tr_h(z+H,z+H)-tr_l(28800000,tr_l(w,w))-2900000;
            if(top>goal+tr_l(h,h)/2)return 0;
        }
    }
    return 1;
}


/* Cyclic harmonic test with separate exterior and cycle coefficients.
   A block (k,w,r) uses weights 1 and r/1000 in a common feature
   of degree k with multiplier w/(1000000*(1+(r/1000)^2)).
   Each wave adds a PSD autocorrelation on the cycle alone. */
static int64_t qs_high(const int64_t *b,const int64_t *B,int64_t low,int64_t hi){
    /* d5f_epoint includes the base quartic. Subtract its lower
       bound at the same node before using the second derivative
       bound for the harmonic sum alone. */
    int64_t dd=0,best=INT64_MIN;
    for(int k=1;k<=10;k++)dd+=d5f_mx(-b[k],B[k])*k*k*(k-1)*(k-1);
    for(int64_t x=low;;x=d5f_mn(hi,x+TR/32768)){
        int64_t z=tr_l(x,x),Z=tr_h(x,x);
        int64_t q=d5f_fl(4*tr_l(z,z)-Z,3);
        best=d5f_mx(best,d5f_epoint(x,10,b,B)-q);
        if(x==hi)break;
    }
    return best+d5f_ce(dd,8LL*32768*32768);
}
static int qs_tail15(int m,int verbose){
    static const int pair[][3]={{2,279264,525},{4,98108,520},{4,218956,525},{10,71606,750}};
    static const int wave[][3]={{1,0,62380},{1,1,104058},{1,2,68947},{1,3,35385},{1,4,10881},{2,5,1776},{2,6,5221},{2,7,16543},{3,0,14908},{3,1,11967}};
    int64_t b[10][13]={{0}},B[10][13]={{0}},value=0;
    if(m<825||m>865)return 0;
    for(size_t i=0;i<sizeof(pair)/sizeof(pair[0]);i++){
        int k=pair[i][0],t=pair[i][2];int64_t w=pair[i][1]*100LL;
        if((k!=2&&k!=4&&k!=10)||t<0||t>1000||w<0||w>TR)return 0;
        int64_t den=1000000+t*t;
        for(int d=0;d<10;d++){
            int64_t x=w*(d==0?1000000:d==1?1000*t:t*t);
            b[d][k]+=d5f_fl(x,den);B[d][k]+=d5f_ce(x,den);
        }
        value+=d5f_ce(w*(13000000+15*t*t),den);
    }
    for(size_t i=0;i<sizeof(wave)/sizeof(wave[0]);i++){
        int k=wave[i][0],j=wave[i][1],c[21];int64_t w=wave[i][2]*100LL;
        if(k<1||k>10||j<0||j>7||w<0||w>TR)return 0;
        d5f_correlation(15,j,c);if(c[0]<=0)return 0;
        value+=15*w;
        for(int d=1;d<=7;d++){
            b[d+1][k]+=d5f_fl(w*c[d],c[0]);B[d+1][k]+=d5f_ce(w*c[d],c[0]);
        }
    }
    int64_t x=m*100000LL,y=d5p3_mate_up(x);
    int64_t h=TR-d5f_fl((2*x-TR)*(2*x-TR),4*(TR-x));
    if(h<0||x<=h||2*x-TR<2*tr_h(TR-x,x-h))return 0;
    for(int i=0;i<9;i++){
        int64_t l=i<2?0:-TR50,u=TR50;
        if(i==2){l=-y;u=-x;}
        if(i==3)l=d5f_mx(l,2*tr_l(x,x)-TR);
        if(i==4){l=d5f_mx(l,-h);u=d5f_mn(u,3*x-4*tr_l(x,tr_l(x,x)));}
        if(i==5)u=d5f_mn(u,TR-2*tr_l(x-h,x-h));
        if(l>u)return 0;
        for(int k=1;k<=10;k++)if(b[i][k]<-TR||B[i][k]>TR)return 0;
        int64_t high=qs_high(b[i],B[i],l,u);
        value+=(i==0?156:i==1?390:30)*high;
    }
    if(verbose)printf("BOX spectrum n15 m%d value%lld ok%d\n",m,(long long)value,value<0);
    return value<0;
}

static int tp_controls(void){
    if(qs_tail15(833,0)||!fw_controls())return 0;
    if(!qa_rows(995000)||qa_rows(1000000)||qa_tau(TQ_TOP*100000)!=0||
       tp_row(17,TQ_FLOOR,TQ_TOP,93,15,4500000))return 0;
    if(tp_tail17(835,0)||tq_proof(676,0))return 0;
    TrCheck ctrl;
    if(tp_setup17(&ctrl,823,836,117,955,810,230,1180)||
       tp_row(17,699,703,94,3,2000000)||tp_row(17,699,703,94,2,4876922))return 0;
    puts("Axial controls passed. Rejected .676, excessive mixed weight, insufficient gain, wrong table, .01000 common-row bound and .833 spectral extension.");
    if(!tp_turns(1800000)||tp_ceiling(970))return 0;
    const int64_t f=65900000,g=72000000,t=102800000,l=79440000,e=1903LL*TR/2056;
    if(8*tr_l(tr_l(l,2*e-l),47300000)<3*tr_h(t,t))return 0;
    if(!tp_swap(98000000,19900000,3960000,f,f,f,f))return 0;
    if(tp_swap(96000000,28000000,7840000,g,g,g,g))return 0;
    if(tp_rate(74099999)!=3050000||tp_rate(74100000)!=2580000||
       tp_rate(75800000)!=2030000||tp_rate(79000000)!=1310000)return 0;
    if(tp_row(19,659,683,89,0,4000000)||tp_row(19,659,683,89,3,4330000))return 0;
    return 1;
}
static int tr_proof(void){
    /* n, lower, upper, 1000u, slope, knot and plateau. A zero
       knot uses consecutive pairs. With zero slope, 1 sets T=H. */
    static const int rows[][7]={
        {19,712,715,92,88,245,743},
        {19,715,735,95,104,240,735},
        {19,735,745,96,84,255,745},
        {19,745,755,96,72,260,755},
        {19,755,765,96,54,275,765},
        {19,765,775,97,40,290,775},
        {19,775,785,97,0,320,785},
        {19,785,795,99,0,330,795},
        {19,795,805,99,0,330,805},
        {19,805,861,99,0,1,861},
        {21,659,670,69,68,155,691},{23,650,670,66,65,130,674},
        {21,670,690,73,74,170,697},{21,690,720,80,46,195,720},
        {21,720,740,85,8,190,740},{21,740,775,85,0,230,775},
        {21,775,810,85,0,300,810},{21,810,841,89,0,0,0},
        {23,810,842,84,0,0,0},{23,842,867,85,0,0,0}
    };
    if(!tr_controls()||!d5m_frame(0,570*570))return 0;
    for(int m=570;m<611;++m)if(!tr_lattice(m,m+1))return 0;
    if(!tq_proof(TQ_FLOOR,1))return 0;
    printf("A sole conflict among 21 lines has magnitude above %d/1000.\n",TQ_FLOOR);
    if(!tp_ceiling(971)||!tp_tail17(836,1)||!tq_overlap(0)||!tq_overlap(1))return 0;
    const size_t count17=sizeof(tp_data17)/sizeof(tp_data17[0]);
    if(!qs_tail15(QS_TOP,1)||!fw_proof())return 0;
    int edge=TQ_FLOOR;
    /* The twelve upper rows retain their original table indices. */
    if(count17<=12)return 0;
    for(size_t i=12;i<count17;i++){
        const int *r=tp_data17[i];
        if(edge!=r[0]||!tp_row(17,r[0],r[1],r[2],(int)i+3,r[7]))return 0;
        edge=r[1];
    }
    if(edge!=TQ_TOP||qa_nbox<=0||qa_nshift<=0)return 0;
    printf("BOX simultaneous axial tests=%lld visits=%lld covered through %d/1000.\n",
           (long long)qa_nshift,(long long)qa_nbox,edge);
    for(size_t i=0;i<12;i++){
        const int *r=tp_data17[i];
        if(edge!=r[0]||!tp_row(17,r[0],r[1],r[2],(int)i+3,r[7]))return 0;
        edge=r[1];
    }
    if(edge!=836)return 0;
    puts("Every five-edge path on an induced odd cycle has angular defect sum above .018.");
    int covered[42]={0};
    for(int n=19;n<=41;n+=2)covered[n]=tr_min_cap(n);
    static const int low[][4]={{659,683,0,4330000},{683,695,1,4350000},{695,712,2,4440000}};
    for(size_t i=0;i<sizeof(low)/sizeof(low[0]);++i){
        const int *r=low[i];
        if(covered[19]!=r[0]||!tp_row(19,r[0],r[1],89,r[2],r[3]))return 0;
        covered[19]=r[1];
    }
    for(size_t i=0;i<sizeof(rows)/sizeof(rows[0]);++i){
        const int *r=rows[i];
        if(r[5]){
            if(!tr_vrow(r[0],r[1],r[2],r[3],r[4],r[5],r[6]))return 0;
        }else if(!tr_row(r[0],r[1],r[2],r[3]))return 0;
        int last_n=tr_uses_plane(r[0],r[1])?r[0]:41;
        for(int n=r[0];n<=last_n;n+=2)
            if(covered[n]>=r[1]&&covered[n]<r[2])covered[n]=r[2];
    }
    /* Use the verified mean at n=19 and degree-ten bound at n=21. */
    D5fPair3Ctx p3={0};
    int base[42]={0};
    if(!d5p3_init(&p3,base))return 0;
    int last=d5p3_single_min_cap(&p3,10,21);
    int mean_ok=p3.mean[19]*1000<=861LL*D5P3_E;
    d5p3_free(&p3);
    printf("BOX n19 covered through %d/1000, mean <= .861 verified=%d.\n",covered[19],mean_ok);
    if(!mean_ok||covered[19]<861)return 0;
    printf("BOX n21 covered through %d/1000, degree-ten tail from %d/1000.\n",covered[21],last);
    if(covered[21]<last)return 0;
    for(int n=23;n<=41;n+=2)if(covered[n]<867)return 0;
    puts("Excluded single cycles of odd lengths 17 through 41. Remaining cycle lengths are 7,9,11,13,15 with magnitudes in (.675,.971). The projection bounds restrict both extremes at each of the five lengths.");
    return 1;
}
#endif
