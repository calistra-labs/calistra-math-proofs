/* Degree-ten projective energy. See D5OddMatching.md for the argument.
   All upper bounds in the prefix and all capacities have scale S=100000.
   Use only positive coefficients and the original exact P_k replay. */
#ifndef D5_ODD_MATCHING_INC
#define D5_ODD_MATCHING_INC
typedef struct {
    int budget, star[6], cycle[42], ceiling[42];
} D5mBounds;

static int d5m_prefix(const D5fPair3Ctx *ctx, int ci, int *prefix, int *budget) {
    const D5fPair3Cert *ct=&d5p3_certs[ci];
    const int64_t U=ctx->unon[ci], D=ctx->f1[ci]-U, S=d5f_scale;
    if(!ctx->valid || U> -D5P3_E/20 || D<=0 || ct->mask!=7 || ct->lam[0]!=0)return 0;
    *budget=(int)d5f_ce(D*S,-U);
    const int64_t step=D5P3_E/S;
    const int64_t rem=d5p3_rem(d5p3_dd_scaled(ct->c,0),step);
    int64_t prev=d5p3_eval_up(ct->c,0,0,0,D5P3_E/2);
    /* At exactly 1/2 the kernel is nonpositive by the compatible interval check. */
    for(int i=d5f_scale/2+1;i<=d5f_scale;++i) {
        int64_t val=d5p3_eval_up(ct->c,0,0,0,i*step);
        int64_t upper=d5f_ce((d5f_mx(prev,val)+rem-U)*S,D);
        /* Every normalized positive kernel with unit diagonal is at most one. */
        prefix[i]=(int)d5f_mn(S,d5f_mx(prefix[i-1],upper));
        prev=val;
    }
    return 1;
}

/* Subtract a nonnegative multiple of x and restore it using the upper
   bound on the mean. Compute the maxima of J(x)-s*x on [l,M(l)] from
   narrow to wide intervals. Slopes are s/8. Upper bounds use the
   right endpoint for J and the left endpoint for x. */
static void d5m_tilt(const int *prefix, int64_t best[42][367]) {
    const int64_t S=d5f_scale;
    int mean[42];
    for(int n=7;n<=41;n+=2){
        mean[n]=d5f_exact_mean(n);
        for(int j=0;j<367;++j)best[n][j]=n*S;
    }
    for(int s=8;s<=30;++s){
        int a=86600,b=a;
        int64_t bound=INT64_MIN;
        for(int l=866;l>=500;--l) {
            int low=l*100;
            int high=(int)d5f_ce(d5p3_mate_up(low*(D5P3_E/S)),D5P3_E/S);
            while(a>low) { --a; bound=d5f_mx(bound,8LL*prefix[a+1]-s*a); }
            while(b<high) { bound=d5f_mx(bound,8LL*prefix[b+1]-s*b); ++b; }
            int64_t weak=8LL*prefix[low+100]-s*low;
            for(int n=7;n<=41;n+=2) {
                int64_t ub=d5f_ce(weak+(n-1)*bound+(int64_t)n*s*mean[n],8);
                if(ub<best[n][l-500])best[n][l-500]=ub;
            }
        }
    }
}
/* Capacity of one odd cycle for an even nonconstant Gegenbauer sum F.
   U < 0 majorizes F on all compatible pairs. Normalize J=(F-U)/(F(1)-U).
   After cutting the shallowest edge, alternate vertex weights 1 and t.
   All remaining edge products are t. Adjacent edges come in disjoint pairs.
   Optimizing a trial t is optional; only the integer inequality matters. */
static int d5m_weight(int n, int64_t weak, int64_t pair) {
    const int64_t S=d5f_scale;
    const int k=n/2;
    int best=0;
    for(int t=0;t<=64;++t){
        int64_t w=(k+1)*64+k*t;
        int64_t q=((k+1)*S+2*weak)*4096+k*S*t*t+4*k*pair*64*t;
        if(q<=0)return 0;
        int val=(int)(w*w*S*S/q);
        if(val>best)best=val;
    }
    int iso=(k-1)*d5f_scale+(int)(2*S*S/(S+weak));
    return iso>best?iso:best;
}
static int d5m_cycles(const D5fPair3Ctx *ctx, int ci, const int *prefix, D5mBounds *out) {
    const int64_t U=ctx->unon[ci],D=ctx->f1[ci]-U,S=d5f_scale;
    if(!d5f_pentagon(64,&out->cycle[5],prefix))return 0;
    out->ceiling[5]=867;
    for(int n=7;n<=41;n+=2){out->cycle[n]=n*d5f_scale;out->ceiling[n]=500;}
    int64_t tilt[42][367]; d5m_tilt(prefix,tilt);
    /* Minimum absolute edge cosine is in [1/2,sqrt(3)/2]. Cut that edge.
       The other n-1 edges can be put into adjacent pairs. */
    for(int l=500;l<=866;++l){
        int64_t weak=prefix[100*(l+1)];
        int64_t pair=d5p3_cycle_ub_cached(ctx,ci,0,7,l);
        pair=d5f_mx(0,d5f_ce((pair-U)*S,D));
        for(int n=7;n<=41;n+=2){
            int64_t den=n*S+2*d5f_mn(weak+(n-1)*pair,tilt[n][l-500]);
            if(den<=0)return 0;
            int64_t uniform=n*n*S*S/den;
            int64_t alternate=d5m_weight(n,weak,pair);
            int64_t best=d5f_mx(uniform,alternate);
            if(best+(41-n)*S/2<=out->budget)out->ceiling[n]=l+1;
            if(best<out->cycle[n])out->cycle[n]=(int)best;
        }
    }
    return 1;
}
static int d5m_star(const int *prefix,int degree,int claim,int tilt,unsigned long long *nodes) {
    int lo[5],hi[5];
    if(degree<2 || degree>5 || tilt<0 || tilt>1000 || claim<d5f_scale || claim>degree*d5f_scale)return 0;
    for(int i=0;i<degree;++i){lo[i]=d5f_scale/2;hi[i]=d5f_scale;}
    *nodes=0;
    return d5n43_deg_box(degree,claim,lo,hi,0,nodes,prefix,tilt);
}
/* For N=43 and p=16 the other 11 vertices have degree 2..4. For
   nonadjacent endpoints with k common neighbours the sum of the 2k
   incident depths is <= sqrt(3*k*(k+1)/2) <= (5*k+2)/4.
   Summing over endpoints charges each star d-1 times. See the note. */
static int d5m_shared(const int *prefix,int budget,int verbose) {
    static const int caps[5]={0,0,100500,104000,111900};
    const int lambda=65;
    const int64_t S=d5f_scale;
    for(int k=0;k<=4;++k)if((5*k+2)*(5*k+2)<24*k*(k+1))return 0;
    int64_t worst=0;
    for(int d=2;d<=4;++d) {
        unsigned long long nodes=0;
        if(!d5m_star(prefix,d,caps[d],lambda*(d-1),&nodes))return 0;
        int64_t cost=caps[d]+d5f_ce(lambda*S*(20-d*(d+1)),8000);
        worst=d5f_mx(worst,cost);
        if(verbose)printf("N43 p=16 d=%d tilted_star<=%d/100000 charged<=%lld/100000 nodes=%llu\n",
                          d,caps[d],(long long)cost,nodes);
    }
    return 16*S+11*S*S/(S+worst)>budget;
}
/* For 21 lines use the trace-free frame in Sym_0(5), of dimension 14.
   H = sum_{i!=j} z_ij (z_ij-1/4), D = squared frame defect.
   If H+W <= Q(D), W >= C-v D-sum d_i^2, necessarily
   C+5D/12 <= Q(D)+(v+6/5+sqrt((13/14)(Q(D)-3D/20)))D.
   Cover D by closed intervals, in millionths. For a single exceptional
   pair z is its squared product. For the uniform test z is the ceiling
   on all off-diagonal squared products. */
static int d5m_frame(int uniform,int64_t z) {
    const int64_t S=1000000;
    if(z<S/4 || z>350000)return 0;
    int64_t l=16*S/5-12*z,r=13*z-16*S/5;
    if(uniform && (l<=0 || r<=0 || l<r))return 0;
    int64_t v=uniform?l-r:3*S/20;
    int64_t c=uniform?21*l*r:19*(S/5)*(S/20)-2*(v/2)*(v/2);
    int64_t slope=uniform?z-S/4:0;
    int64_t intercept=uniform?21*(16*S/5)*slope:2*z*(z-S/4);
    /* 5D/12 <= Q(D) implies D < 1. */
    if(12*(intercept+slope*S)>=5*S*S)return 0;
    for(int64_t a=0;a<S;a+=50) {
        int64_t b=a+50,q=intercept+slope*b;
        if(5*a*S>12*q)break;
        int64_t sq=q-3*S*a/20;
        if(sq<0)return 0;
        int64_t rho=1+d5i_isqrt_fl(13*sq/14);
        if(12*(q+(v+6*S/5+rho)*b)>=12*c+5*S*a)return 0;
    }
    return 1;
}

enum { D5M_COUNT=4 };
/* Give the h exceptional vertices weight one and the others weight two.
   Charge every ordinary star, leaving only exceptional-exceptional edges. */
static int d5m_half_weight(int n,int h,int edges,int star) {
    const int64_t S=d5f_scale,w=2*n-h;
    return (int)(w*w*S*S/(4*(n-h)*(S+star)+(h+2*edges)*S));
}
static int d5m_conclusions(const D5mBounds *m) {
    const int64_t S=d5f_scale;
    int bonus=d5f_scale;
    for(int n=5;n<=41;n+=2) {
        int b=m->cycle[n]-n*d5f_scale/2;
        if(b<bonus)bonus=b;
        /* Removing a unique hub leaves a 41-code of maximum degree two.
           Its odd cycle is already isolated in the original 42-code. */
        if(m->cycle[n]+d5m_half_weight(42-n,1,0,m->star[2])<=m->budget)return 0;
    }
    /* In 41, three odd components suffice. In 42 the line bound
       forces at least two odd cycles when maximum degree is two. */
    if(bonus<=0 || 41*S/2+3*bonus<=m->budget || 21*S+2*bonus<=m->budget)return 0;
    /* One exceptional vertex of any degree and one more of degree <=4.
       The remaining 41 vertices have degree <=3. */
    int64_t q=4*(41*(S+m->star[3])+(S+m->star[4]))+S;
    if(85*85*S*S<=m->budget*q)return 0;
    /* Three vertices of degree four and forty of degree at most three. */
    return 40*S*S/(S+m->star[3])+3*S*S/(S+m->star[4])>m->budget;
}
static int d5m_cap(int k,int d) {
    static const int caps[D5M_COUNT][6]={{0,100000,100990,101720,114000,130000},
                                         {0,100000,101100,102020,115500,131500},
                                         {0,100000,101330,110000,125000,140000},
                                         {0,100000,101200,110000,125000,140000}};
    return caps[k][d];
}
static int d5m_proof(D5mBounds out[D5M_COUNT],int verbose) {
    int z[42]={0};
    D5fPair3Ctx ctx={0};
    int *prefix=(int*)calloc(d5f_scale+1,sizeof(int));
    if(!prefix)return 0;
    int ok=d5p3_init(&ctx,z);
    for(int ci=0;ok && ci<D5M_COUNT;++ci){
        D5mBounds *m=&out[ci];
        ok=d5m_prefix(&ctx,ci,prefix,&m->budget) && d5m_cycles(&ctx,ci,prefix,m);
        if(!ok)break;
        if(ci==1) {
            if(!d5m_shared(prefix,m->budget,verbose) || d5f_kernel_cover(7,128,3840,4000000ULL,prefix)!=0){ok=0;break;}
            if(m->cycle[7]<384000)m->cycle[7]=384000;
        }
        for(int d=2;ok && d<=5;++d) {
            unsigned long long nodes=0;
            m->star[d]=d5m_cap(ci,d);
            ok=m->star[d]>=d5m_cap(ci,d-1) && d5m_star(prefix,d,m->star[d],0,&nodes);
            if(verbose)printf("kernel=%d degree=%d star<=%d/100000 nodes=%llu ok=%d\n",
                              ci+1,d,m->star[d],nodes,ok);
        }
        int bonus=d5f_scale;
        for(int n=5;n<=41;n+=2){
            int b=m->cycle[n]-n*d5f_scale/2;
            if(b<bonus)bonus=b;
            if(verbose) {
                printf("kernel=%d C_%d >= %d/100000 min_edge_below=%d/1000",ci+1,n,m->cycle[n],m->ceiling[n]);
                if(ci==1)printf(" N42_margin=%d/100000",m->cycle[n]+d5m_half_weight(42-n,1,0,m->star[2])-m->budget);
                puts("");
            }
        }
        if(verbose)printf("kernel=%d budget=%d/100000 min_bonus=%d/100000\n",ci+1,m->budget,bonus);
        if(bonus<=0)ok=0;
    }
    d5p3_free(&ctx);
    free(prefix);
    if(!ok || !d5m_conclusions(&out[1]) || !d5m_frame(1,251000) || !d5m_frame(0,570*570))return 0;
    /* Negative controls. A looser budget, a weakened heptagon and two
       overambitious frame claims must all fail their respective tests. */
    D5mBounds bad=out[1];
    bad.budget=22*d5f_scale;
    if(d5m_conclusions(&bad))return 0;
    bad=out[1];bad.cycle[7]=383900;
    if(d5m_conclusions(&bad)||d5m_frame(1,252000)||d5m_frame(0,580*580))return 0;
    if(verbose) {
        puts("Negative controls rejected.");
        puts("21 lines require a squared product >251/1000. A sole conflict has magnitude >57/100.");
        puts("N41 maximum degree <=2: exactly one odd cycle required.");
        puts("N42 requires two or more vertices of degree >=3.");
        puts("N43 has at most 15 antipodal pairs, hence at least 13 unpaired points.");
        puts("N43 requires two degree >=5, or three degree >=4 including one >=5, or four degree >=4.");
        puts("Higher degrees remain open. No global reduction of the bound 43.");
    }
    return 1;
}
#endif
