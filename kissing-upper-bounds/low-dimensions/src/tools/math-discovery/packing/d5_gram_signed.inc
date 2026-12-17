/* A signed zonal correction may be used separately in each remaining
   component. The even polynomial and its budget stay shared. */
typedef struct {
    int ci,plus[10];
} GyCert;
static const GyCert gy_certs[]={
    {1,{43954,0,117969,0,48355,0,0,0,11303,0}},
    {1,{45741,0,121246,5187,58813,0,0,0,20433,0}},
    {1,{45766,0,121914,4556,59876,0,0,0,21092,0}},
    {1,{45819,0,122495,4157,60860,0,0,0,21171,0}},
    {2,{41782,0,116225,0,44668,0,0,0,551,0}},
    {2,{42917,0,121376,209,55019,0,0,0,15852,0}},
    {2,{43034,0,121809,248,56115,0,0,0,16512,0}},
    {2,{43134,0,122159,251,57048,0,0,0,16954,0}},
    {3,{42947,0,117193,0,46309,0,0,0,7064,0}},
    {3,{44637,0,121670,3287,58128,0,0,0,19306,0}},
    {3,{44686,0,122209,2903,59093,0,0,0,19893,0}},
    {3,{44772,0,122881,2532,60318,0,0,0,20041,0}},
    {0,{44518,0,118571,0,49279,0,0,0,13460,0}},
    {0,{44661,0,118695,661,49902,0,0,0,13287,0}},
    {0,{46346,0,121245,6235,58974,0,0,0,20779,0}},
    {0,{46365,0,121967,5521,60094,0,0,0,21408,0}},
    {0,{46417,0,122627,5016,61178,0,0,0,21555,0}}
};
enum { GY_LEVELS=3 };
typedef struct {
    int cap[D5M_COUNT][44],cycle[D5M_COUNT][42],budget[D5M_COUNT];
    int total[9],closed[9],gap[9],maxp[9],mincore[9],maxsum[9],partition[9];
    int divided[D5M_COUNT][44][9],limit[D5M_COUNT][44];
    int split[GY_LEVELS][D5M_COUNT][44][22];
} GyLedger;
/* Two classes. The diagonal kernels have coefficients f and c.
   The mixed coefficient g is constrained only by g^2 <= f*c per
   harmonic. Thresholds here bound the cycle side, not the energy
   of an arbitrary weighted subset of the remainder. */
typedef struct { int ci,mixed[3],signed_c[10]; } GyCross;
static const GyCross gy_cross[]={
    {1,{849497,965032,201259},{400682,818870,1091760,931287,432741,0,0,0,69343,164275}},
    {1,{854786,971443,188562},{403129,829098,1103512,943702,432301,0,0,0,58522,144201}},
    {1,{858883,976410,178727},{405279,837065,1113310,953377,434158,0,0,0,47992,129551}},
    {1,{878455,1000138,131741},{429123,875650,1215751,1000277,557816,0,0,0,162494,70389}},
    {2,{904444,1031644,69353},{443267,932907,1235066,1064290,471837,0,0,0,0,65835}},
    {2,{905580,1033022,66624},{456115,935461,1294883,1067135,585229,0,0,0,177048,60755}},
    {3,{872079,992408,147048},{417912,864898,1149711,984874,446550,0,0,0,45986,127195}},
    {3,{874753,995650,140628},{419234,870210,1156046,991319,447531,0,0,0,38370,116332}},
    {3,{877123,998523,134940},{420467,874932,1161636,997049,448455,0,0,0,31967,107111}},
    {3,{888814,1012696,106872},{439403,898411,1246084,1025554,568744,0,0,0,167285,67187}},
    {0,{838744,951996,227072},{392141,795364,1061597,906297,426426,0,0,0,81043,180995}},
    {0,{845205,959828,211562},{395110,807665,1076013,921270,426293,0,0,0,67670,157114}},
    {0,{850034,965683,199969},{397632,816921,1087499,932544,428492,0,0,0,55606,140367}},
    {0,{871423,991613,148621},{422269,858550,1192393,983297,550426,0,0,0,163989,77536}}
};
static const int gy_threshold[]={875,925,965};
static const struct { int threshold;GyCross cert; } gy_splits[]={
    {875,{1,{843633,957922,215336},{389405,807604,1035487,917615,335652,0,0,0,0,188059}}},
    {925,{1,{852432,968590,194212},{407292,824538,1123205,938167,484600,0,0,0,72403,152973}}},
    {965,{1,{853918,970391,190646},{408363,827415,1127967,941659,488210,0,0,0,92859,147406}}},
    {965,{1,{858444,975878,179781},{418429,836210,1172464,952338,558988,0,0,0,134218,131084}}},
    {965,{1,{862783,981138,169365},{427257,844684,1201781,970850,599326,0,0,0,155173,116335}}},
    {965,{1,{862092,980301,171022},{432680,843332,1222076,966340,628071,0,0,0,149353,118622}}}
};
/* Strong edges form a matching. A covered endpoint has a stronger
   lower bound on its products with every vertex except its partner. */
static int gy_mixed(GyLedger *a,const D5fPair3Ctx *p,const GyCross *r,int verbose,int split) {
    int k=r->ci;
    if(k<0 || k>=D5M_COUNT || !p->valid || p->unon[k]>=0)return 0;
    const int64_t u=p->unon[k],D=p->f1[k]-u;
    int64_t g[11]={0},c[11]={0},diag=0;
    g[2]=r->mixed[0]; g[4]=r->mixed[1]; g[10]=r->mixed[2];
    for(int j=1;j<=10;++j) {
        int64_t f=(j&1)?0:10LL*d5p3_certs[k].c[j/2-1];
        c[j]=r->signed_c[j-1];
        if(c[j]<0 || c[j]>2000000 || g[j]<0 || g[j]>2000000 || g[j]*g[j]>f*c[j])return 0;
        c[j]*=100;g[j]*=100;diag+=c[j];
    }
    if(d5f_scale!=100000 || TR!=100000000 || D5P3_CS!=100000 || diag>6LL*TR || D>3LL*TR)return 0;
    int64_t off=qs_high(c,c,-TR,TR50),w=qs_high(g,g,0,TR50);
    if(w>=0 || w< -TR/5 || off>diag || off< -diag)return 0;
    if(split) {
        int idx=0;
        while(idx<GY_LEVELS && gy_threshold[idx]!=split)++idx;
        if(idx==GY_LEVELS || split<867 || split>=1000 || D5P3_E!=TR)return 0;
        int64_t x=split*(TR/1000),y=d5p3_mate_up(x);
        if(y>=x || y<TR50)return 0;
        int64_t strong=qs_high(c,c,-TR,-x),mid=qs_high(c,c,-x,TR50);
        int64_t weak=qs_high(c,c,-y,TR50);
        if(strong>diag || strong< -diag || mid>diag || mid< -diag || weak>diag || weak< -diag)return 0;
        for(int m=1;m<=43;++m)for(int r0=0;2*r0<=m;++r0) {
            int free_n=m-2*r0,pairs=free_n*(free_n-1);
            int64_t sum=m*diag+2*r0*strong+pairs*mid+(m*(m-1)-2*r0-pairs)*weak;
            /* Weights may depend on whether a vertex belongs to a
               matching edge. The crossed bound uses the same weighted
               total, so minimize m*energy / total^2 before dividing.
               Both populations include their own diagonal entries. */
            int covered=2*r0;
            int64_t best=d5f_up(sum,m);
            if(covered && free_n)for(int v=8;v<=56;++v) {
                int64_t b=64-v,total=covered*v+free_n*b;
                int64_t h=covered*v*v*(diag+strong+(covered-2)*weak)
                    +free_n*b*b*(diag+(free_n-1)*mid)
                    +2*covered*v*free_n*b*weak;
                int64_t cap=d5f_up(m*h,total*total);
                if(cap<best)best=cap;
            }
            int lim=0;
            if(best>0) {
                int64_t den=m*w*w/best-u;
                if(den<=0)return 0;
                lim=(int)d5f_ce(D*d5f_scale,den);
            }
            int *v=&a->split[idx][k][m][r0];
            if(lim<*v)*v=lim;
        }
        if(verbose)printf("SIGNED threshold=%d mate=%lld kernel=%d strong=%lld free=%lld covered=%lld\n",
            split,(long long)y,k+1,(long long)strong,(long long)mid,(long long)weak);
        return 1;
    }
    for(int m=1;m<=43;++m) {
        int64_t b=diag+(m-1)*off;
        if(b<=0)return 0;
        int64_t den=m*w*w/b-u;
        if(den<=0)return 0;
        int lim=(int)d5f_ce(D*d5f_scale,den);
        if(lim<a->limit[k][m])a->limit[k][m]=lim;
    }
    if(verbose)printf("MIXED kernel=%d diag=%lld off=%lld cross=%lld\n",
        k+1,(long long)diag,(long long)off,(long long)w);
    return 1;
}
static int gy_bound(GyLedger *a,const D5fPair3Ctx *p,const GyCert *r,int verbose) {
    int k=r->ci;
    if(k<0 || k>=D5M_COUNT || !p->valid || p->unon[k]>=0 || p->f1[k]<=0)return 0;
    int64_t u=p->unon[k],D=p->f1[k]-u,diag=0,c[11]={0};
    for(int j=1;j<=10;++j) {
        int v=r->plus[j-1];
        if(v<0 || v>200000)return 0;
        c[j]=(int64_t)(v+((j&1)?0:d5p3_certs[k].c[j/2-1]))*(TR/D5P3_CS);
        diag+=c[j];
    }
    if(diag>6LL*TR || D>3LL*TR || TR!=D5P3_E)return 0;
    if(a->budget[k]!=d5f_ce(D*d5f_scale,-u))return 0;
    int64_t off=qs_high(c,c,-TR,TR50);
    if(off>diag || off< -diag)return 0;
    for(int m=1;m<=43;++m) {
        int64_t q=diag-u+(m-1)*(off-u);
        if(q<D || q>m*12LL*TR)return 0;
        int value=(int)((int64_t)m*D*d5f_scale/q);
        if(value>a->cap[k][m])a->cap[k][m]=value;
    }
    if(verbose)printf("SIGNED kernel=%d diag=%lld off=%lld compatible=%lld norm=%lld\n",
        k+1,(long long)diag,(long long)off,(long long)u,(long long)D);
    return 1;
}
static int gy_replay(GyLedger *a,const D5mBounds *m,const UtTables *u,int verbose) {
    int z[42]={0};
    D5fPair3Ctx ctx={0};
    if(!d5p3_init(&ctx,z))return 0;
    int ok=1;
    for(int k=0;k<D5M_COUNT;++k) {
        a->budget[k]=m[k].budget;
        if(a->budget[k]!=u->budget[k])ok=0;
        for(int n=5;n<=41;n+=2)
            a->cycle[k][n]=(int)d5f_mx(m[k].cycle[n],u->extra[k][n]);
    }
    for(size_t i=0;ok && i<sizeof gy_certs/sizeof *gy_certs;++i)
        ok=gy_bound(a,&ctx,&gy_certs[i],verbose);
    for(int k=0;k<D5M_COUNT;++k)for(int j=0;j<=43;++j)
        a->limit[k][j]=a->budget[k]-a->cap[k][j];
    for(size_t i=0;ok && i<sizeof gy_cross/sizeof *gy_cross;++i)
        ok=gy_mixed(a,&ctx,&gy_cross[i],verbose,0);
    for(int i=0;i<GY_LEVELS;++i)for(int k=0;k<D5M_COUNT;++k)
        for(int m=0;m<=43;++m)for(int r=0;2*r<=m;++r)a->split[i][k][m][r]=a->limit[k][m];
    for(size_t i=0;ok && i<sizeof gy_splits/sizeof *gy_splits;++i)
        ok=gy_mixed(a,&ctx,&gy_splits[i].cert,verbose,gy_splits[i].threshold);
    if(gy_mixed(a,&ctx,&gy_splits[0].cert,0,866))ok=0;
    GyCross bad=gy_cross[0];
    bad.signed_c[1]=0;
    if(gy_mixed(a,&ctx,&bad,0,0))ok=0;
    GyCert changed=gy_certs[0];
    changed.plus[1]=-1;
    if(gy_bound(a,&ctx,&changed,0))ok=0;
    d5p3_free(&ctx);
    if(!ok)return 0;
    /* Minimum over partitions into t components of order at least seven.
       Here only components with hubs remain. Five gives only C5, and
       six contradicts strict expansion by the six-vertex Ramsey bound. */
    for(int k=0;k<D5M_COUNT;++k) {
        for(int n=1;n<=43;++n) {
            if(a->cap[k][n]<=0)return 0;
            if(n>=7 && n<=8) {
                int64_t den=(int64_t)d5f_scale+m[k].star[3];
                int small=(int)((int64_t)n*d5f_scale*d5f_scale/den);
                a->divided[k][n][1]=(int)d5f_mx(small,a->cap[k][n]);
            } else a->divided[k][n][1]=a->cap[k][n];
            for(int t=2;7*t<=n;++t) {
                int best=INT32_MAX;
                for(int v=7;v<=n-7*(t-1);++v)
                    best=(int)d5f_mn(best,a->divided[k][v][1]+a->divided[k][n-v][t-1]);
                a->divided[k][n][t]=best;
            }
        }
    }
    return 1;
}
/* The low vertices pay their entire star on weights 2 and 1. What
   remains is the signed upper energy of the high vertices alone. */
static int gy_star_floor(const GyLedger *a,const D5mBounds *bounds,const int *budget,int n,int degree,int max4) {
    const int64_t S=d5f_scale;
    for(int h=0;h<=n;++h) {
        int cut=0;
        for(int k=0;k<D5M_COUNT && !cut;++k) {
            int left=budget[k];
            int64_t q=h?d5f_ce((int64_t)h*h*S*S,a->cap[k][h]):0;
            if(h && h<=6)q=d5f_mn(q,h*(S+bounds[k].star[h-1]));
            int64_t sum=2*n-h;
            q+=4*(n-h)*(S+bounds[k].star[degree-1]);
            if(sum*sum*S*S>left*q)cut=1;
            if(max4) {
                int64_t small=(n-h)*S*S/(S+bounds[k].star[3]);
                small+=h*S*S/(S+bounds[k].star[4]);
                if(small>left)cut=1;
            }
        }
        if(!cut)return h;
    }
    return n+1;
}
static int gy_min_high(const GyLedger *a,const D5mBounds *bounds,const D5fTail *s,int n,int degree,int max4) {
    int left[D5M_COUNT];
    for(int k=0;k<D5M_COUNT;++k) {
        left[k]=a->budget[k]-s->p*d5f_scale;
        for(int j=0;j<s->nc;++j)left[k]-=a->cycle[k][s->L[j]];
    }
    return gy_star_floor(a,bounds,left,n,degree,max4);
}
/* H consists of core vertices of degree at least four. Give H weight
   one, its complement weight two. Only vertices with an H-neighbor
   contribute off-diagonal terms within H. Isolated vertices in H are
   compatible with all of H, even if their degrees in the core are high. */
static int gy_incidence(const GyLedger *a,const D5mBounds *bounds,const D5fTail *s,int n,int *vertices,int *edges) {
    const int64_t S=d5f_scale;
    *vertices=n+1; *edges=n*n+1;
    for(int h=0;h<=n;++h)for(int g=0;g<=h;++g) {
        if(g==1)continue;
        int64_t need=(g+1)/2;
        for(int k=0;k<D5M_COUNT;++k) {
            int64_t left=a->budget[k]-s->p*S;
            for(int j=0;j<s->nc;++j)left-=a->cycle[k][s->L[j]];
            if(left<=0 || (g && a->cap[k][g]<=0))return 0;
            int64_t load=4*(n-h)*(S+bounds[k].star[3])+h*S;
            int64_t w=2*n-h;
            int64_t excess=w*w*S*S-left*load;
            int64_t cap=g?d5f_ce(g*g*S*S,a->cap[k][g])-g*S:0;
            if(g && g<=6)cap=d5f_mn(cap,g*bounds[k].star[g-1]);
            if(excess>left*cap) { need=n*n+1;break; }
            if(excess>0)need=d5f_mx(need,d5f_ce(excess,2*S*left));
        }
        /* The induced graph is triangle free. */
        if(need>g*g/4)continue;
        if(need<*edges)*edges=(int)need;
        if(g<*vertices)*vertices=g;
    }
    return 1;
}
static int gy_profile(GyLedger *a,const D5fTail *s,int n,const D5mBounds *bounds) {
    const int t=s->nc;
    if(t<0 || t>8 || s->p<0 || s->p>20 || n<0 || n>41)return 0;
    int best=INT32_MIN;
    for(int parts=1;parts<=8 && (parts==1||7*parts<=n);++parts) {
        int gap=INT32_MIN;
        for(int k=0;k<D5M_COUNT;++k) {
            int g=s->p*d5f_scale+a->divided[k][n][parts]-a->budget[k];
            for(int j=0;j<t;++j)g+=a->cycle[k][s->L[j]];
            g+=(int)d5f_mx(0,a->budget[k]-a->divided[k][n][parts]-a->limit[k][n]);
            if(g>gap)gap=g;
        }
        if(parts==1)best=gap;
        if(n && gap<=0 && parts>a->partition[t])a->partition[t]=parts;
    }
    /* r(T) cannot increase with T. For each step the largest remaining
       count gives the weakest restriction on the next step. */
    int prev=n/2,first[GY_LEVELS],last[GY_LEVELS];
    for(int i=0;i<GY_LEVELS;++i) {
        int worst=INT32_MAX;
        first[i]=-1;last[i]=-1;
        for(int r=0;r<=prev;++r) {
            int gap=INT32_MIN;
            for(int k=0;k<D5M_COUNT;++k) {
                int g=s->p*d5f_scale-a->split[i][k][n][r];
                for(int j=0;j<t;++j)g+=a->cycle[k][s->L[j]];
                if(g>gap)gap=g;
            }
            if(gap<worst)worst=gap;
            if(gap<=0) {
                if(first[i]<0)first[i]=r;
                last[i]=r;
            }
        }
        if(worst>best)best=worst;
        if(last[i]<0)break;
        prev=last[i];
    }
    if(!a->total[t] || best<a->gap[t])a->gap[t]=best;
    ++a->total[t];
    if(best>0) { ++a->closed[t];return 1; }
    if(s->p>a->maxp[t])a->maxp[t]=s->p;
    if(n<a->mincore[t])a->mincore[t]=n;
    int sum=41-n-2*s->p;
    if(sum>a->maxsum[t])a->maxsum[t]=sum;
    if(t>=3) {
        printf("SIGNED unresolved cycles");
        for(int j=0;j<t;++j)printf(" %d",s->L[j]);
        int hubs=gy_min_high(a,bounds,s,n,3,0);
        int four=gy_min_high(a,bounds,s,n,4,0);
        int five=gy_min_high(a,bounds,s,n,5,0);
        int only=gy_min_high(a,bounds,s,n,4,1);
        int vertices,edges;
        if(!gy_incidence(a,bounds,s,n,&vertices,&edges))return 0;
        for(int i=0;i<GY_LEVELS;++i)printf(" r%d=%d..%d",gy_threshold[i],first[i],last[i]);
        printf(" p=%d core=%d deficit=%d need_hubs=%d need_ge4=%d need_ge5=%d min4_if_max4=%d active4=%d edges44=%d\n",
               s->p,n,-best,hubs,four,five,only<=n?only:-1,vertices,edges);
    }
    return 1;
}
/* Exact minimum additive capacity for t mutually compatible odd cycles
   using v vertices. Everything outside them may be an arbitrary code,
   after removing b boundary vertices. No exchange hypothesis here. */
static int gy_separator(const GyLedger *a) {
    const int k=1;
    int dp[9][42]={{0}};
    dp[0][0]=1;
    for(int t=1;t<=8;++t)for(int v=5*t;v<=41;v+=2) {
        int best=INT32_MAX;
        for(int n=5;n<=v;n+=2) {
            if(!dp[t-1][v-n])continue;
            best=(int)d5f_mn(best,dp[t-1][v-n]+a->cycle[k][n]);
        }
        if(best==INT32_MAX)return 1;
        dp[t][v]=best;
    }
    int fail=0;
    for(int t=3;t<=8;++t) {
        int through=-1,minimum=0,core=0,at=0;
        int bestgap=0;
        for(int b=0;b<=41-5*t;++b) {
            int gap=INT32_MAX,arg=-1;
            for(int v=5*t;v<=41-b;v+=2) {
                int m=41-b-v;
                int g=dp[t][v]-1-a->limit[k][m];
                if(g<gap) {gap=g;arg=m;}
            }
            if(arg<0)return 1;
            if(gap<=0){bestgap=gap;break;}
            through=b;minimum=gap;core=arg;at=41-b-arg;
        }
        printf("SEPARATOR cycles=%d deletions_through=%d min_gap=%d/100000 cycle_vertices=%d core=%d next_gap=%d/100000\n",
               t,through,minimum,at,core,bestgap);
        if(t>=4 && through<1)fail=1;
    }
    return fail?3:0;
}
static int gy_angular(GyLedger *a,int n,int grid,int target) {
    int z[42]={0},budget=0;
    int *q=(int *)calloc(d5f_scale+1,sizeof *q);
    D5fPair3Ctx c={0};
    if(!q)return 0;
    int ok=d5p3_init(&c,z) && d5m_prefix(&c,1,q,&budget) && budget==a->budget[1] &&
        !d5f_kernel_cover(n,grid,target,40000000ULL,q);
    if(ok)a->cycle[1][n]=(int)d5f_mx(a->cycle[1][n],target*100);
    d5p3_free(&c);free(q);
    return ok;
}
static int gy_census(int fast,const UtTables *shared) {
    GyLedger a={0};
    UtTables u={0};
    D5fTails *ts=(D5fTails *)calloc(1,sizeof *ts);
    if(!ts)return 1;
    int ok=line_bound() && d5f_shape_constants() && d5m_proof(ts->match,0);
    if(ok && fast) {
        for(int k=0;k<D5M_COUNT;++k)u.budget[k]=ts->match[k].budget;
    } else if(ok && !shared)ok=ut_prepare(&u,0);
    if(ok)ok=gy_replay(&a,ts->match,shared?shared:&u,1);
    if(ok && fast)ok=gy_angular(&a,5,768,2962) && gy_angular(&a,7,192,3860);
    if(ok) {
        D5fTail init={0};
        d5f_tails(ts,0,5,init);
        for(int t=0;t<=8;++t)a.mincore[t]=42;
        if(ts->bad)ok=0;
        for(int n=0;ok && n<=41;++n) {
            if(n && n<7)continue;
            for(int j=0;j<ts->nt[41-n];++j)
                if(!gy_profile(&a,&ts->tail[41-n][j],n,ts->match)){ok=0;break;}
        }
    }
    free(u.lane);free(ts);
    if(!ok)return 1;
    int pending=0;
    for(int t=0;t<=8;++t) {
        int r=a.total[t]-a.closed[t];
        printf("SIGNED isolated=%d checked=%d closed=%d open=%d min_gap=%d/100000",t,
               a.total[t],a.closed[t],r,a.gap[t]);
        if(r)printf(" max_pairs=%d min_core=%d max_cycle_sum=%d max_core_components=%d",
            a.maxp[t],a.mincore[t],a.maxsum[t],a.partition[t]);
        putchar('\n');
        if(t>=4)pending+=r;
    }
    if(fflush(stdout) || ferror(stdout))return 1;
    int separator=gy_separator(&a);
    if(fflush(stdout) || ferror(stdout) || separator==1)return 1;
    if(a.total[3]!=312 || a.total[4]!=109 || a.total[5]!=86 || a.total[6]!=7 || a.total[7]!=7)return 1;
    return (pending || separator || a.partition[3]>1)?3:0;
}
