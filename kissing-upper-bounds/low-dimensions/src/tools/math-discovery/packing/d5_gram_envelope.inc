/* Kernel 2, with each negative entry replaced by zero. The value
   max(2 sum w - w'K w) for nonnegative w loses at most one upon
   identifying one vertex in two otherwise compatible groups.
   D5GramEnvelope.md proves the cut vertex step. Signed chord bounds
   cannot be substituted here. */
enum { GE_RATE=48000 };
typedef struct { int score[44],budget; } GeTable;
static int ge_cycle_edges(GeTable *g,int first) {
    const int S=d5f_scale,E=D5P3_E;
    if(S!=100000 || E%S || !g_ring_init())return 0;
    g->budget=g_budget[1];
    const int *p=g_kernel[1];
    if(g->budget<=0 || p[S/2]!=0 || p[S]!=S)return 0;
    for(int j=S/2+1;j<=S;++j)if(p[j]<p[j-1])return 0;
    /* Cut a shallowest edge. In each pair of consecutive remaining
       edges the smaller depth is <= sqrt(3)/2 < .86603. Scan it
       downwards to get a simultaneous majorant for every lower cut. */
    int pair=0;
    for(int n=first;n<=43;n+=2)g->score[n]=n*S;
    for(int i=86602;i>=S/2;--i) {
        int cap=(int)d5f_ce(d5p3_mate_up((int64_t)i*(E/S)),E/S);
        if(cap<i || cap>S)return 0;
        pair=(int)d5f_mx(pair,(1+p[i+1]+p[cap])/2);
        if(i%100)continue;
        for(int n=first;n<=43;n+=2) {
            int value=d5m_weight(n,p[i+100],pair);
            if(value<g->score[n])g->score[n]=value;
        }
    }
    return 1;
}
static int ge_cycles(GeTable *g,const UtTables *previous) {
    if(!ge_cycle_edges(g,5))return 0;
    const int S=d5f_scale,*p=g_kernel[1];
    UtTables u={0};
    if(!ut_angular(&u,1,5,768,2962,p))return 0;
    if(previous) {
        if(previous->budget[1]!=g->budget)return 0;
        /* Only orders 7, 9 and 11 use the edge-only angular check in
           ut_prepare. Order five there would contain signed chords. */
        for(int n=7;n<=11;n+=2)u.extra[1][n]=previous->extra[1][n];
    } else if(!ut_angular(&u,1,7,512,3880,p) || !ut_angular(&u,1,9,128,4900,p))return 0;
    int least=INT32_MAX;
    for(int n=5;n<=41;n+=2) {
        int base=g->score[n];
        g->score[n]=(int)d5f_mx(base,u.extra[1][n]);
        int gap=g->score[n]-S-(n-1)*GE_RATE;
        if(gap<least)least=gap;
        printf("GLUE order=%d edges=%d contribution=%d gap=%d\n",n,base,g->score[n],gap);
    }
    if(g->score[43]<S+42*GE_RATE)return 0;
    /* A largest maximizing deletion at deficiency >=3 leaves only
       odd components and at least s+3 of them. */
    int low=INT32_MAX;
    for(int s=0;s<=19;++s)for(int q=s+3;q<=41-s;++q) {
        int margin=q*S+(41-s-q)*GE_RATE-g->budget;
        if(margin<low)low=margin;
    }
    printf("GLUE uniform_rate=%d budget=%d min_gap=%d uniform_excess=%d\n",GE_RATE,g->budget,least,low);
    return least>=0 && low>0 && !fflush(stdout) && !ferror(stdout);
}
/* Compare the maximum matching of each retained hub graph with the
   cycle and path decomposition. All deep edges are allowed here. */
static int ge_class(const GmCounts *t,const GFamily *f,int *matching) {
    if(f->hub<1 || f->hub>2 || f->nc>1 || f->p>20)return 0;
    int odd=0,k=0,n=f->hub;
    for(int g=0;g<3;++g)for(int j=0;j<f->n[g];++j) {
        if(k>=42)return 0;
        int L=f->len[k++];
        if(L<1 || (g<2 && (L<5 || !(L&1))))return 0;
        n+=L-1;
        odd+=!(L&1);
    }
    if(n!=f->used || (f->hub==1 && (odd || f->nc || f->n[1] || f->n[2])) ||
       (f->hub==2 && odd+f->nc!=1))return 0;
    int tail=f->nc?f->cycles[0]:0;
    if(n+2*f->p+tail!=41 || (tail && (!(tail&1) || tail<5)))return 0;
    int apart=f->nc && !f->n[2];
    int wanted=apart?19:20;
    GmPoly core={0};
    if(!gm_transfer(t,f,core))return 0;
    int top=-1;
    uint64_t ways=0;
    for(int j=0;j<=20;++j) {
        uint64_t count=0;
        for(int m=0;m<4;++m)for(int b=0;b<=GM_BAD;++b)count+=core[m][b][j];
        if(count){top=j;ways=count;}
    }
    if(top+f->p+tail/2!=wanted || !ways)return 0;
    if(f->nc && !apart && ways!=f->n[2])return 0;
    *matching=wanted;
    return 1;
}
static int ge_report(GInventory *a) {
    GmCounts t={0};
    if(!gm_counts(&t) || !gm_controls(&t))return 1;
    GeTable g={0};
    if(!ge_cycles(&g,&a->threads))return 1;
    int count[2][4]={{0}},open=0,least=INT32_MAX,exclude=0,low=0;
    for(int j=0;j<a->count;++j) {
        GFamily *f=&a->items[j];
        if(f->cut)continue;
        int nu=0;
        if(!ge_class(&t,f,&nu) || f->external>1)return 1;
        int type=f->hub==1?0:!f->nc?1:nu==20?2:3;
        ++count[f->external][type];++open;
        if(type==3) {
            int sum=f->p*d5f_scale+g.score[f->cycles[0]],k=0;
            for(int h=0;h<2;++h) {
                if(f->n[h]<2)return 1;
                sum+=d5f_scale;
                for(int m=0;m<f->n[h];++m)sum+=g.score[f->len[k++]]-d5f_scale;
            }
            int excess=sum-g.budget;
            if(excess<least)least=excess;
            if(excess>0) {
                if(a->threads.left[2][1]<=0)return 1;
                --a->threads.left[2][1];++exclude;
                if(f->external)--a->tomar[2];else ++low;
                f->cut=D5M_COUNT+3;
            }
        }
    }
    for(int e=0;e<2;++e)printf("ENVELOPE degree15=%d one=%d two=%d joined=%d apart=%d\n",
        e,count[e][0],count[e][1],count[e][2],count[e][3]);
    int total=count[0][3]+count[1][3];
    if(open-exclude!=a->threads.left[1][0]+a->threads.left[2][0]+a->threads.left[2][1])return 1;
    if(!total)least=0;
    printf("ENVELOPE disconnected=%d excluded=%d minimum_excess=%d retained=%d below15=%d\n",
           total,exclude,least,open-exclude,count[0][0]+count[0][1]+count[0][2]+count[0][3]-low);
    if(ferror(stdout) || fflush(stdout))return 1;
    return 0;
}
/* The smallest possible factor-critical block other than an odd
   cycle has seven vertices. Its verified contribution also suffices
   for a common rate of 359/750 on every increment in block order. */
static int ge_blocks(GyLedger *ledger) {
    GeTable g={0};
    if(!ge_cycles(&g,NULL))return 1;
    const int target=3872;
    int rc=gd_run(7,target,1024,100000000,0);
    if(rc)return rc;
    if(g.budget!=g_budget[1])return 1;
    const int S=d5f_scale;
    int low=INT32_MAX;
    for(int n=5;n<=41;n+=2) {
        int value=n==7?(int)d5f_mn(g.score[n],100*target):g.score[n];
        if(750LL*(value-S)<359LL*S*(n-1))return 1;
    }
    for(int s=0;s<=19;++s)for(int q=s+3;q<=41-s;++q) {
        int extra=(int)((int64_t)S*359*(41-s-q)/750);
        int gap=q*S+extra-g.budget;
        if(gap<low)low=gap;
    }
    if(low<=0)return 1;
    printf("BLOCKS rate=359/750 min_excess=%d/100000 required_noncycle_order=9\n",low);
    if(ferror(stdout) || fflush(stdout))return 1;
    if(ledger) {
        if(ledger->budget[1]!=g.budget)return 1;
        for(int n=5;n<=41;n+=2)
            ledger->cycle[1][n]=(int)d5f_mx(ledger->cycle[1][n],g.score[n]);
        ledger->divided[1][7][1]=(int)d5f_mx(ledger->divided[1][7][1],100*target);
    }
    return 0;
}
static int ge_run(int full) {
    if(!full) {
        GeTable g={0};
        return line_bound() && ge_cycles(&g,NULL)?0:1;
    }
    GInventory a={0};
    int rc=1;
    if(ut_weight_controls() && g_inventory(&a) && !g_two_cycles(&a)) {
        int pending=0;
        for(int j=0;j<a.count;++j) {
            const GFamily *f=&a.items[j];
            if(!f->cut && f->hub==2 && !f->n[2])++pending;
        }
        printf("ENVELOPE unexcluded_disconnected=%d\n",pending);
        rc=fflush(stdout) || ferror(stdout)?1:pending?3:0;
    }
    free(a.threads.lane);free(a.items);
    return rc;
}
