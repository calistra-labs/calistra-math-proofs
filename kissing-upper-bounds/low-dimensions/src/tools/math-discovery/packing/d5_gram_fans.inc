/* Two centers A,B share a neighbor Z. Each three-edge path A X Y B
   contributes one compatible choice and a possible switch X <-> Y.
   See D5GramFans.md. All upper bounds here are on continuous intervals. */
enum { GF_SCALE=100000, GF_STEP=100, GF_DEPTH=10000, GF_FINE=10, GF_BLEND=32 };
typedef struct { int plain[16],single[16],joint[16],extra[16][6],loop[16][4],loop_hits[16],loop_external[16],hits[16],external[16]; } GfFan;

/* Bound (3/4)(S^2-z^2) ||sum u_i||^2.  On S^3 the constant and
   linear coefficients of 4(3r-1)(a*r+b)^2 are c and l.  Its quadratic
   and cubic coefficients are 3(6ab-a^2) and 6a^2. */
static int64_t gf_rad(int k,int64_t z,int e,int j) {
    const int64_t S=GF_SCALE,U=1000000;
    const int64_t den=GF_BLEND*GF_BLEND;
    const int64_t W=k*GF_BLEND+e*j,N=k*den+e*j*j;
    int64_t v=d5f_ce(9LL*(16*N-W*W)*U,32*den);
    v=d5f_mn(v,d5f_ce((3872*N-241*W*W)*U,8*109*den));
    const int64_t a=1000;
    for(int64_t b=200;b<=900;b++) {
        int64_t c=6*a*b-a*a-4*b*b,l=6*a*a+12*b*b-8*a*b;
        int64_t top=8*(a+b)*(a+b)*N-W*W*c;
        if(top>0)v=d5f_mn(v,d5f_ce(top*U,l*den));
    }
    return d5f_ce(3*v*(S*S-z*z),4*U);
}
/* Half the slack in Z.(X+Y)<=d pays for the two Z products.
   The other half is available to charge A.Y and B.X. */
static int gf_pair_cost(const int *tab,int lo,int hi) {
    if(tab)return -tab[501*lo+hi];
    /* The quartic is convex in the squared coordinate. */
    int64_t x=lo*lo,y=hi*hi;
    return (int)(-d5f_up(d5f_mx(x*(4*x-1000000),y*(4*y-1000000)),30000000));
}
static int gf_pair_loss(const int *tab,int *loss,int64_t rate) {
    int price[2000],pair[1000];
    for(int i=0;i<2000;++i)price[i]=INT32_MAX;
    for(int i=0;i<500;++i) {
        int v=gf_pair_cost(tab,i,i+1);
        if(v<0 || v>GF_SCALE)return 0;
        pair[499-i]=pair[500+i]=v;
    }
    for(int i=0;i<1000;++i)for(int j=0;j<1000;++j) {
        int v=pair[i]+pair[j];
        if(v<price[i+j])price[i+j]=v;
    }
    for(int f=6750;f<GF_DEPTH;++f) {
        int64_t d=d5p3_sqrt_up(2LL*GF_SCALE*GF_FINE*(GF_DEPTH-f));
        int64_t best=INT64_MAX;
        for(int t=0;t<=1998 && (t-1000)*GF_STEP<=d;++t) {
            int64_t cost=d5f_mx(0,d-(t-998)*GF_STEP)/2+rate*price[t]/100;
            if(cost<best)best=cost;
        }
        if(best<0 || best>GF_SCALE)return 0;
        loss[f]=(int)best;
    }
    return 1;
}
/* A long odd link has two alternating selections. In the one starting
   at position 2 we may add position 1 as well. Optimize the two
   weights using an upper bound on that first product. The last
   singleton has its own weight. Then reverse and average. */
static void gf_long(int64_t *cost,int64_t l,int64_t w,const int *prefix,int pole) {
    const int64_t S=GF_SCALE;
    for(int j=0;j<=GF_BLEND;++j)cost[j]=INT64_MIN;
    int end=(int)d5f_ce(d5p3_mate_up(pole*(D5P3_E/1000)),D5P3_E/GF_SCALE);
    for(int i=50000;i<end;i+=10) {
        int u=i+10;
        int mate=(int)d5f_ce(d5p3_mate_up(i*(D5P3_E/GF_SCALE)),D5P3_E/GF_SCALE);
        int64_t p=d5f_ce(w*(prefix?prefix[u]:d5f_qup(u)),100);
        int64_t q=prefix?prefix[mate]:d5f_qup(mate);
        int64_t g=S-p-q;
        int64_t save=g<=0?0:g*g*S/(S*S-q*q);
        int64_t pay=d5f_up(l*(2*p-p*p/S-save),100);
        int64_t root=d5p3_sqrt_up(S*S-(int64_t)i*i),t=500*S-(int64_t)pole*i;
        int64_t gain=d5f_up(t*(t<0?86602:86603),1000*(root-(t>0)));
        for(int j=0;j<=GF_BLEND;++j) {
            int64_t v=pay+d5f_up(2*j*gain,GF_BLEND);
            if(v>cost[j])cost[j]=v;
        }
    }
}
/* For 20 compatible groups, combine projective energy with the two
   projected centroids. lambda and the center weights have scale 100. */
static int gf_trial(GfFan *a,int verbose,const int *prefix,const int *tab,int budget,int ci) {
    const int64_t S=GF_SCALE;
    if(S!=d5f_scale || TQ_FLOOR!=675 || !gx_premises())return 0;
    /* h=1 averages two tests, one for each choice of a single center.
       h=2 uses both at once and requires all extra lines to avoid both. */
    /* Last column equal to zero is the common trial. Nonzero entries
       give the center weight at a hub with one odd loop. */
    const int par[][5]={{0,200,0,0,0},{0,180,0,0,0},{0,230,38,1,0},{0,250,36,1,0},
        {0,160,38,2,0},{2,148,43,2,0},{2,141,45,2,0},{4,144,44,2,0},
        {2,147,44,2,24},{2,155,43,2,23}};
    if(budget<20*S || budget>23*S)return 0;
    int q[1001],penalty[1000],shallow[1000],loss0[GF_DEPTH],loss1[GF_DEPTH];
    if(!gf_pair_loss(tab,loss0,84)||!gf_pair_loss(tab,loss1,125))return 0;
    for(int i=500;i<1000;++i) {
        int64_t y=i*GF_STEP;
        int64_t cost=675*(y-S/2)/1000;
        if(i<750) {
            int64_t g=d5f_mx(0,500*S-675*y);
            cost-=d5f_ce(82*g*(y-S/2),66000*S);
        } else {
            int64_t root=d5p3_sqrt_up(S*S-y*y);
            cost+=(675*y-500*S)*(86602-root)/(1000*root);
        }
        penalty[i]=(int)cost;
        int64_t root=d5p3_sqrt_up(S*S-y*y);
        shallow[i]=(int)(S/4-d5f_ce(86603*(S-y),2*(root-1)));
    }
    for(int i=500;i<=1000;++i)q[i]=prefix?prefix[i*GF_STEP]:d5f_qup(i*GF_STEP);
    for(int i=500;i<=1000;++i)
        if(q[i]<0 || q[i]>S || (i>500 && q[i]<q[i-1]))return 0;
    for(unsigned p=0;p<sizeof par/sizeof *par;++p) {
        if(ci!=par[p][0])continue;
        const int skew=par[p][4]!=0;
        int side[16][6]={0};
        int64_t first[GF_DEPTH],common=0;
        for(int pass=0;pass<=skew;++pass) {
            int pole=pass?500:675;
            int64_t l=par[p][1],w=par[p][pass?4:2],h=par[p][3];
            /* r>=.70 and b>=.93, so 2*lambda*b*r/(1+q)>=.84. */
            if(l<130 || l>300 || w<0 || w>48 || h<0 || h>2)return 0;
            int64_t top=INT64_MIN;
            /* f >= .675 by choosing both endpoints and one from
               each other group. Adjacent depths satisfy a <= M(f). */
            for(int f=6750;f<GF_DEPTH;++f) {
                int64_t x=f*GF_FINE;
                int64_t Q=prefix?prefix[x+GF_FINE]:d5f_qup((int)(x+GF_FINE));
                int64_t d=d5p3_sqrt_up(2*S*(S-x));
                int end=(int)d5f_ce(d5p3_mate_up(f*(D5P3_E/GF_DEPTH)),D5P3_E/1000);
                if(end<500 || end>1000)return 0;
                int64_t best=INT64_MAX;
                int price[5]={0},cut[5]={0};
                if(h && d<S/2)for(int j=0;j<(skew?5:3);++j) {
                    int c=(int)(S/2-(j+1)*d/10);
                    cut[j]=c;
                    price[j]=gf_pair_cost(tab,(int)((S/2-d)/GF_STEP),(c+GF_STEP-1)/GF_STEP);
                }
                int64_t opposite=skew?d5f_mx(70,100-(par[p][pass?2:4]*q[end]+S/2)/S):0;
                for(int r=100;r>=(h && !skew?70:100);r-=5) {
                    int64_t high=INT64_MIN,credit[5];
                    for(int j=0;j<5;++j)credit[j]=2*l*h*w*(skew?opposite:r)*price[j]*S/(1000000*(S+Q));
                    for(int i=500;i<end;++i) {
                        int64_t cost=pass?shallow[i]:penalty[i];
                        /* On a loop trial separate X,Y by 2uv<=u^2+v^2.
                           The cross term may use only the opposite weight
                           floor, since the endpoint choices now differ. */
                        int64_t R=skew?d5f_mx(70,100-(w*q[i+1]+S/2)/S):r;
                        /* Trial weights r/100 divided by (1+q(f)). */
                        int64_t num=10000LL*(S+Q)-2*R*(200-R)*S+2*h*w*R*q[i+1];
                        int64_t v=d+d5f_up(l*S*num,1000000*(S+Q))-2*cost;
                        int64_t pay=0;
                        /* If A.Y > cut, use Z+A/2 and optionally Z+A/4. */
                        if(h && d<S/2 && v>high)for(int j=0;j<5;++j) {
                            int64_t spare=(pass?133:241)*d/1000-((i+1)*GF_STEP-cut[j]+1)/2;
                            if(skew) {
                                int64_t x=(i+1)*GF_STEP-cut[j];
                                spare=d5f_mx(spare,(pass?98:148)*d/1000-(x+3)/4);
                            }
                            pay=d5f_mx(pay,d5f_mn(credit[j],spare/2));
                        }
                        if(v-pay>high)high=v-pay;
                    }
                    if(high<best)best=high;
                    if(best-loss0[f]<=top)break;
                }
                int64_t rmin=d5f_mn(opposite,d5f_mx(70,100-(w*q[end]+S/2)/S));
                best-=(skew && 2*l*93*rmin*S>=1250000*(S+Q))?loss1[f]:loss0[f];
                if(skew) {
                    /* Both sides use the same middle edge. */
                    if(!pass)first[f]=best;
                    else best+=first[f]-common;
                }
                if(best>top)top=best;
            }
            if(!pass)common=top;
            int64_t add[GF_BLEND+1];
            if(h==2)gf_long(add,l,w,prefix,pole);
            /* The square root term only improves as s increases.
               Price increases of the kernel on the whole interval. */
            for(int k=9;k<=14;++k) {
                const int64_t b0=h==2?93:100;
                int64_t z=pole*GF_STEP;
                int64_t rad=gf_rad(k,z,0,0);
                int64_t lower=k*z-2*d5p3_sqrt_up(rad);
                int64_t loss=0;
                for(int i=pole;i<1000;++i) {
                    int64_t delta=d5f_ce(2*l*b0*h*w*(q[i+1]-q[pole]),1000000)-k*(i*GF_STEP-z);
                    if(delta>loss)loss=delta;
                }
                int64_t upper=k*top+loss+d5f_up(l*(budget-21*S),100)+d5f_up(l*((10000+(100-b0)*(100-b0)-200*h*w+h*w*w)*S+2*b0*h*w*q[pole]),1000000);
                int gap=(int)(lower-upper);
                if(skew) {
                    for(int e=0;k+e+2<=14;++e) {
                        int m=e+2*pass,best=INT32_MIN;
                        for(int j=0;j<=GF_BLEND;++j) {
                            int64_t ext=gf_rad(k,z,m,j);
                            int v=(int)(k*z-2*d5p3_sqrt_up(ext)-upper-m*add[j]);
                            if(v>best)best=v;
                        }
                        if(!pass)side[k][e]=best;
                        else {
                            int margin=(int)d5f_fl(best+side[k][e],2);
                            if(verbose && k>=11)
                                printf("LOOP k=%d long=%d kernel=%d lambda=%lld A=%lld B=%d gap=%d\n",
                                    k,e,ci,(long long)l,(long long)w,par[p][2],margin);
                            if(margin>a->loop[k][e])a->loop[k][e]=margin;
                        }
                    }
                    continue;
                }
                int *target=!h?&a->plain[k]:h==1?&a->single[k]:&a->joint[k];
                if(verbose && h==2 && k==9)
                    printf("TRIAL fan=%d kernel=%d l=%lld w=%lld gap=%d\n",k,ci,(long long)l,(long long)w,gap);
                if(gap>*target)*target=gap;
                if(h==2)for(int e=1;k+e<=14;++e) {
                    int margin=INT32_MIN,chosen=-1;
                    for(int j=0;j<=GF_BLEND;++j) {
                        int64_t ext=gf_rad(k,z,e,j);
                        int v=(int)(k*z-2*d5p3_sqrt_up(ext)-upper-e*add[j]);
                        if(v>margin) { margin=v;chosen=j; }
                    }
                    if(verbose && k==9 && margin>a->extra[k][e])
                        printf("LONG e=%d kernel=%d l=%lld w=%lld blend=%d/32 gap=%d\n",
                            e,ci,(long long)l,(long long)w,chosen,margin);
                    if(margin>a->extra[k][e])a->extra[k][e]=margin;
                }
            }
        }
    }
    return 1;
}
static int gf_verify(GfFan *a,int verbose) {
    if(!gf_trial(a,verbose,NULL,NULL,21*GF_SCALE,0))return 0;
    int z[42]={0},budget;
    D5fPair3Ctx ctx={0};
    int *prefix=(int *)calloc(GF_SCALE+1,sizeof *prefix);
    if(!prefix)return 0;
    int ok=d5p3_init(&ctx,z);
    for(int i=1;ok && i<D5M_COUNT;i+=2) {
        int *tab=ut_chord_table(&ctx,i);
        ok=tab && d5m_prefix(&ctx,i,prefix,&budget) && gf_trial(a,verbose,prefix,tab,budget,i+1);
        free(tab);
        if(verbose)printf("KERNEL %d budget=%d\n",i+1,budget);
    }
    d5p3_free(&ctx);
    free(prefix);
    if(!ok)return 0;
    if(verbose)for(int k=9;k<=14;++k)
        printf("FAN k=%d plain=%d single=%d joint=%d scale=%d\n",k,a->plain[k],a->single[k],a->joint[k],GF_SCALE);
    if(verbose)for(int k=9;k<=10;++k)for(int e=1;k+e<=14;++e)
        printf("FAN k=%d long=%d gap=%d\n",k,e,a->extra[k][e]);
    for(int k=9;k<=10;++k) {
        if(a->joint[k]<=0)return 0;
        for(int e=1;k+e<=14;++e)if(a->extra[k][e]<=0)return 0;
    }
    if(a->loop[11][0]<=0 || a->loop[11][1]<=0 || a->loop[12][0]<=0)return 0;
    return a->single[11]>0 && a->joint[10]>0 && a->plain[12]>0 && a->plain[13]>0 && a->plain[14]>0;
}
static int gf_cut(GfFan *a,const D5fHubGraph *g,int used,const D5fTail *s,int external) {
    if(g->hubs!=2 || s->nc || g->n[0]+g->n[1]>1)return 0;
    int k=0,common=0,lines=s->p;
    int loop=g->n[0]+g->n[1];
    if(loop) {
        int n=g->L[g->n[1]?1:0][0];
        if(n<5 || !(n&1))return 0;
        lines+=n/2;
    }
    for(int i=0;i<g->n[2];++i) {
        int n=g->L[2][i];
        if(n==2)++common;
        else if(n<3 || !(n&1))return 0;
        if(n==3)++k;
        lines+=n/2;
    }
    if(common!=1 || used+2*s->p!=41 || lines!=20 || k<9 || k>14)return 0;
    int extra=g->n[2]-k-1;
    if(extra<0 || k+extra+2*loop>14)return 0;
    if(loop) {
        if(!a->loop[k][extra])return 0;
        ++a->loop_hits[k];
        if(external)++a->loop_external[k];
        return 1;
    }
    if(!a->plain[k] && !a->single[k] && !(extra?a->extra[k][extra]:a->joint[k]))return 0;
    ++a->hits[k];
    if(external)++a->external[k];
    return 1;
}
/* Search in a labelled partial Gram matrix. Only the displayed subgraph
   and the checked extra selections matter. Further hubs are unrestricted.
   A failed greedy construction gives no exclusion. */
static int gf_rows(const D5GBox *b,const uint64_t *adj,uint64_t core,int need) {
    uint64_t rows=gx_select(b,adj,core,need);
    return rows && gx_check(b,core,rows,need);
}
static int gf_box(const GfFan *a,const D5GBox *b,int verbose) {
    uint64_t adj[D5G_MAX];
    gx_prepare(b,adj);
    for(int i=1;i<b->n;++i)if(gx_size(b->deep[i])>=10)
    for(int j=0;j<i;++j)if(gx_size(b->deep[j])>=10)
    for(int z=0;z<b->n;++z)if(b->deep[i]&b->deep[j]&gx_bit(z)) {
        uint64_t core=gx_bit(z);
        int k=0;
        for(int x=0;x<b->n && k<14;++x) {
            if(!(b->deep[i]&gx_bit(x)) || !gx_check(b,core|gx_bit(j),gx_bit(x),1))continue;
            for(int y=0;y<b->n;++y) {
                if(!(b->deep[x]&b->deep[j]&gx_bit(y)) ||
                   !gx_check(b,core|gx_bit(i),gx_bit(y),1))continue;
                core|=gx_bit(x)|gx_bit(y);++k;
                int single=(a->single[k] || a->plain[k]) &&
                           gf_rows(b,adj,core|gx_bit(i),19-k) &&
                           gf_rows(b,adj,core|gx_bit(j),19-k);
                if(single || (a->joint[k] && gf_rows(b,adj,core|gx_bit(i)|gx_bit(j),19-k))) {
                    if(verbose)printf("FAN labeled exclusion hubs=%d,%d common=%d paths=%d separate=%d\n",i,j,z,k,single);
                    return 1;
                }
                break;
            }
        }
    }
    return 0;
}
static int gf_controls(const GfFan *a) {
    /* A planted three-hub input and two ways to destroy the witness.
       In the first negative control open every possible cross conflict.
       In the second there are too few compatible lines. */
    D5GBox b;
    for(int stop=21;stop<=25;stop+=4) {
        if(!d5g_init(&b,37,4,1) || !d5g_mark(&b,0,2) || !d5g_mark(&b,1,2))return 0;
        for(int x=3;x<stop;x+=2)if(!d5g_mark(&b,0,x) || !d5g_mark(&b,x,x+1) || !d5g_mark(&b,x+1,1))return 0;
        for(int i=26;i<=28;++i)if(!d5g_mark(&b,25,i))return 0;
        if(!d5g_valid(&b) || !gf_box(a,&b,0))return 0;
        for(int x=3;x<stop;x+=2)b.pair[d5g_index(x,1)].lo=-D5G_UNIT;
        if(!d5g_valid(&b) || gf_box(a,&b,0))return 0;
        for(int x=3;x<stop;x+=2)b.pair[d5g_index(x,1)].lo=-D5G_UNIT/2;
        for(int i=stop;i<33;++i)b.pair[d5g_index(i,2)].lo=-D5G_UNIT;
        if(!d5g_valid(&b) || gf_box(a,&b,0))return 0;
    }
    puts("FAN controls passed for three hubs, uncertain cross products and insufficient compatible lines.");
    return 1;
}
