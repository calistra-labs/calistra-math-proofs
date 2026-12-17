enum { GZ_END=69720000, GZ_BUCKETS=21 };
static const int gz_delta[GZ_BUCKETS]={13,13,12,12,11,6,5,4,4,4,4,4,3,3,3,2,2,1,1,0,0};
static int gz_ceiling(void) {
    return (int)d5b_up(d5p3_mate_up(GZ_END)*D5G_UNIT,TR);
}
/* Each entry applies to the whole prefix ending with this c bin,
   because the required lower flank thresholds are nondecreasing. */
static int gz_edge(D5QRange *f,D5QRange *a,D5QRange *g) {
    const int u=D5G_UNIT;
    int64_t A=-(int64_t)a->hi*TR/u;
    if(A<96000000)return 1;
    int64_t C=d5p3_mate_up(A);
    if(C<GZ_END)return 0;
    if(C>71800000)return 1;
    int k=(int)d5f_mx(0,d5f_ce(C,100000)-698);
    if(k>=GZ_BUCKETS)return 1;
    int64_t q=(int64_t)(697+k-gz_delta[k])*u;
    if(-1000LL*f->hi>=q && -1000LL*g->hi>=q)return 0;
    if(-1000LL*f->hi>=q && g->lo< -(int)d5f_ce(q,1000))g->lo=-(int)d5f_ce(q,1000);
    if(-1000LL*g->hi>=q && f->lo< -(int)d5f_ce(q,1000))f->lo=-(int)d5f_ce(q,1000);
    return f->lo<=f->hi && g->lo<=g->hi;
}
/* Transfer local projective certificates to arbitrary labelled Gram boxes.
   A proposal must reconstruct a compatible set in the original intervals.
   An unlabelled pair that could be deep blocks selection. */
static int gx_size(uint64_t v) {
    return bits((unsigned)(v&UINT64_C(4294967295)))+bits((unsigned)(v>>32));
}
static uint64_t gx_bit(int i) { return UINT64_C(1)<<i; }

/* A maximum independent set can always take a leaf. Otherwise branch
   at a vertex of maximum degree. This also handles disconnected graphs. */
static uint64_t gx_choose(const uint64_t *adj,int n,uint64_t v,int need) {
    uint64_t chosen=0;
    while(need>0) {
        if(gx_size(v)<need)return 0;
        int pick=-1,maximum=-1;
        for(int i=0;i<n;++i)if(v&gx_bit(i)) {
            int d=gx_size(v&adj[i]);
            if(d<2) {pick=i;maximum=d;break;}
            if(d>maximum) {pick=i;maximum=d;}
        }
        if(pick<0)return 0;
        uint64_t p=gx_bit(pick);
        v^=p;
        if(maximum>1) {
            uint64_t rest=need==1?0:gx_choose(adj,n,v&~adj[pick],need-1);
            if(rest || need==1)return chosen|p|rest;
        } else {
            v&=~adj[pick];
            chosen|=p;
            --need;
        }
    }
    return chosen;
}
static void gx_prepare(const D5GBox *b,uint64_t *adj) {
    const int u=D5G_UNIT;
    for(int i=0;i<b->n;++i)adj[i]=0;
    for(int i=1;i<b->n;++i)for(int j=0;j<i;++j) {
        D5QRange t=b->pair[d5g_index(i,j)];
        if(t.lo< -u/2 || t.hi>u/2 || ((b->deep[i]>>j)&1)) {
            adj[i]|=gx_bit(j);
            adj[j]|=gx_bit(i);
        }
    }
}
static int gx_check(const D5GBox *b,uint64_t core,uint64_t rows,int need) {
    if((rows&core) || ((rows|core)>>b->n) || gx_size(rows)!=need)return 0;
    for(int i=0;i<b->n;++i)if(rows&gx_bit(i)) {
        if(b->deep[i]&(rows|core))return 0;
        for(int j=0;j<b->n;++j)if(j!=i && ((rows|core)&gx_bit(j))) {
            D5QRange t=b->pair[d5g_index(i,j)];
            if(t.lo< -D5G_UNIT/2 || t.hi>D5G_UNIT/2)return 0;
        }
    }
    return 1;
}
static uint64_t gx_select(const D5GBox *b,const uint64_t *adj,uint64_t core,int need) {
    uint64_t v=(gx_bit(b->n)-1)&~core;
    for(int i=0;i<b->n;++i)if(core&gx_bit(i))v&=~adj[i];
    return gx_choose(adj,b->n,v,need);
}
#include "d5_witness_projection.inc"
/* A branching chart can have fewer than nineteen common witnesses.
   Find compatible subsets among the rows whose *upper* heights are
   small. Every exclusion reconstructs the selected rows in the box. */
static int gx_heights(const D5GBox *b,int *edges,int *sets){
    uint64_t adj[D5G_MAX];
    int ready=0;
    for(int i=1;i<b->n;i++)for(int j=0;j<i;j++)if(b->deep[i]&gx_bit(j)){
        D5QRange a=b->pair[d5g_index(i,j)];
        if(-1000LL*a.hi<675LL*D5G_UNIT || -1000LL*a.lo>971LL*D5G_UNIT)continue;
        ++*edges;
        uint64_t pair=gx_bit(i)|gx_bit(j),small=0;
        int64_t den=2LL*D5G_UNIT*(D5G_UNIT+a.lo),upper[D5G_MAX];
        for(int w=0;w<b->n;w++)if(!(pair&gx_bit(w))){
            D5QRange x=b->pair[d5g_index(i,w)],z=b->pair[d5g_index(j,w)];
            upper[w]=d5b_max_sq(x.lo+z.lo,x.hi+z.hi);
            if(25*upper[w]<=2*den)small|=gx_bit(w);
        }
        if(gx_size(small)<12)continue;
        if(!ready){gx_prepare(b,adj);ready=1;}
        small&=~(adj[i]|adj[j]);
        if(gx_size(small)<12)continue;
        for(int k=0;k<=8;k++){
            uint64_t candidates=small;
            int need=k==8?12:12+k;
            if(k<8){
                int64_t limit=den*d5b_square(d5wp_height[k]);
                for(int w=0;w<b->n;w++)if((small&gx_bit(w)) &&
                    upper[w]*1000000>limit)candidates&=~gx_bit(w);
            }
            uint64_t rows=gx_choose(adj,b->n,candidates,need);
            if(!rows)continue;
            if(!gx_check(b,pair,rows,need))return -1;
            ++*sets;
            if(d5wp_axis(b,i,j,rows)!=D5G_OPEN)return 0;
        }
    }
    return 1;
}
static int gx_height_controls(void){
    int edges=0,sets=0;
    for(int k=0;k<8;k++){
        D5GBox b;
        int u=D5G_UNIT;
        if(!d5g_init(&b,14+k,0,1) || !d5g_mark(&b,0,1))return 0;
        b.pair[0]=(D5QRange){-7*u/8,-7*u/8};
        int t=d5wp_height[k]*u/2000;
        for(int w=2;w<b.n;w++){
            b.pair[d5g_index(0,w)]=(D5QRange){0,0};
            b.pair[d5g_index(1,w)]=(D5QRange){t,t};
        }
        if(gx_heights(&b,&edges,&sets)!=0)return 0;
        b.pair[d5g_index(1,2)].hi=t+1;
        if(gx_heights(&b,&edges,&sets)!=1)return 0;
        b.pair[d5g_index(1,2)].hi=t;
        b.pair[d5g_index(2,3)].lo=-u/2-1;
        if(gx_heights(&b,&edges,&sets)!=1)return 0;
    }
    return edges==24 && sets>=8;
}
typedef struct { uint64_t graphs,edges,walks; } GxCount;
/* -1 invalid evidence, 0 contradiction, 1 possibly realizable. */
static int gx_contract(D5GBox *b,GxCount *count) {
    uint64_t adj[D5G_MAX],forced[D5G_MAX]={0};
    if(d5wp_frame(b)!=D5G_OPEN)return 0;
    gx_prepare(b,adj);
    int active=0;
    const int low=(int)((int64_t)D5G_UNIT*TQ_FLOOR/1000);
    const int high=gz_ceiling();
    for(int i=1;i<b->n;++i)for(int j=0;j<i;++j)if(b->deep[i]&gx_bit(j)) {
        uint64_t pair=gx_bit(i)|gx_bit(j),rows=gx_select(b,adj,pair,19);
        if(!rows)continue;
        if(!gx_check(b,pair,rows,19))return -1;
        forced[i]|=gx_bit(j);forced[j]|=gx_bit(i);
        D5QRange *t=&b->pair[d5g_index(i,j)];
        active=1;++count->edges;
        if(t->hi> -low)t->hi=-low;
        if(t->lo>t->hi || d5wp_test(b,i,j,rows)!=D5G_OPEN)return 0;
    }
    count->graphs+=active;
    for(int i=1;i<b->n;++i)for(int j=0;j<i;++j)if(b->deep[i]&gx_bit(j)) {
        uint64_t l=forced[i]&~adj[j]&~gx_bit(j),r=forced[j]&~adj[i]&~gx_bit(i);
        if(!l || !r)continue;
        int ok=0;
        for(int x=0;x<b->n && !ok;++x)if(l&gx_bit(x))
        for(int y=0;y<b->n && !ok;++y)if(x!=y && (r&~adj[x]&gx_bit(y))) {
            uint64_t path=gx_bit(x)|gx_bit(i)|gx_bit(j)|gx_bit(y);
            uint64_t rows=gx_select(b,adj,path,18);
            if(!rows)continue;
            if(!gx_check(b,path,rows,18))return -1;
            ++count->walks;
            D5QRange *t=&b->pair[d5g_index(i,j)];
            if(t->lo< -high)t->lo=-high;
            if(t->lo>t->hi || !gz_edge(&b->pair[d5g_index(x,i)],t,&b->pair[d5g_index(y,j)]))return 0;
            ok=1;
        }
    }
    return 1;
}
static int gx_premises(void) {
    if(!d5wp_proof() || TQ_FLOOR*1000!=D5CP_EDGE_LO || !tq_proof(TQ_FLOOR,0) ||
       !tp_ceiling_check(D5CP_EDGE_HI/1000,0) || !tr_tilt(TR_FLOOR) ||
       !d5m_frame(0,570*570))return 0;
    for(int m=570;m<611;++m)if(!tr_lattice(m,m+1))return 0;
    return 1;
}
static int gx_controls(void) {
    if(!gx_height_controls())return 0;
    /* Enumerate every labelled graph through order six, independently
       maximising over subsets. Validate each returned witness. */
    int cases=0;
    for(int n=1;n<=6;++n)for(unsigned mask=0;mask<(1u<<(n*(n-1)/2));++mask) {
        uint64_t adj[6]={0};
        for(int i=1;i<n;++i)for(int j=0;j<i;++j)if(mask&ei(i,j)) {
            adj[i]|=gx_bit(j);adj[j]|=gx_bit(i);
        }
        int best=0;
        for(unsigned s=1;s<(1u<<n);++s)
            if(!induced(mask,s,n) && bits(s)>best)best=bits(s);
        uint64_t t=gx_choose(adj,n,gx_bit(n)-1,best);
        if(gx_size(t)!=best || induced(mask,(unsigned)t,n) ||
           gx_choose(adj,n,gx_bit(n)-1,best+1))return 0;
        ++cases;
    }
    for(int n=7;n<=15;n+=2) {
        D5GBox b;
        int p=(41-n)/2;
        if(!d5g_init(&b,n+p,p,1))return 0;
        for(int i=0;i<n;++i)if(!d5g_mark(&b,i,(i+1)%n))return 0;
        GxCount c={0};
        if(gx_contract(&b,&c)!=1 || c.graphs!=1 || c.edges!=(uint64_t)n || c.walks!=(uint64_t)n)return 0;
        for(int i=0;i<n;++i) {
            D5QRange t=b.pair[d5g_index(i,(i+1)%n)];
            if(t.hi!=-(int)((int64_t)D5G_UNIT*TQ_FLOOR/1000) ||
               t.lo!=-gz_ceiling())return 0;
        }
    }
    D5GBox b;
    GxCount c={0};
    if(!d5g_init(&b,41,0,0) || !d5g_mark(&b,0,1) || gx_contract(&b,&c)!=1 || c.edges)return 0;
    if(!d5g_init(&b,21,0,1) || !d5g_mark(&b,0,1))return 0;
    b.pair[0].lo=-3*D5G_UNIT/5;
    if(gx_contract(&b,&c)!=0 || c.edges!=1)return 0;
    printf("SELECTION controls graphs=%d cycles=5 masked=1 shallow=1\n",cases);
    return 1;
}
/* c is the largest admissible neighbour, the decreasing involution
   (a+sqrt(3-3a^2))/2 of the middle depth. Order the flanks f <= g. */
typedef struct { int64_t nodes,old,axial;int64_t witness[3]; } GzProof;
static int gz_sweep(GzProof *s,int64_t l,int64_t h,int64_t f,int64_t F,int64_t g,int64_t G) {
    if(++s->nodes>4000000)return 0;
    g=d5f_mx(g,f); G=d5f_mn(G,h);
    if(g>G)return 1;
    F=d5f_mn(F,G);l=d5f_mx(l,g);
    int64_t a=qa_mate(h),A=d5p3_mate_up(l);
    if(tp_swap(a,tp_perp(a),TR-tr_h(A,A),f,F,g,G)) { ++s->old;return 1; }
    if(qa_swap(0,l,h,f,F,g,G)||qa_swap(1,l,h,f,F,g,G)) {++s->axial;return 1;}
    if(h-l<=50 && F-f<=50 && G-g<=50) {
        s->witness[0]=l;s->witness[1]=f;s->witness[2]=g;
        return 0;
    }
    if(h-l>=F-f && h-l>=G-g) {
        int64_t m=(h+l)/2;
        return gz_sweep(s,m,h,f,F,g,G) && gz_sweep(s,l,m,f,F,g,G);
    }
    if(F-f>=G-g) {
        int64_t m=(F+f)/2;
        return gz_sweep(s,l,h,m,F,g,G) && gz_sweep(s,l,h,f,m,g,G);
    }
    int64_t m=(G+g)/2;
    return gz_sweep(s,l,h,f,F,m,G) && gz_sweep(s,l,h,f,F,g,m);
}
static int gz_verify(int verbose) {
    if(!gx_premises() || !qa_rows(995000) || TQ_FLOOR!=675 ||
       D5CP_EDGE_HI!=971000 || qa_mate(97100000)<69200000 ||
       gz_ceiling()>=D5G_UNIT || d5p3_mate_up(GZ_END)>96945000)return 0;
    const int64_t base=TQ_FLOOR*100000;
    GzProof s={0};
    for(int i=692;i<697;++i) {
        int64_t l=i*100000,h=l+100000;
        if(!gz_sweep(&s,l,h,base,h,base,h))return 0;
    }
    for(int64_t l=69700000;l<GZ_END;l+=10000)
        if(!gz_sweep(&s,l,l+10000,base,69800000,base,69800000))return 0;
    if(verbose)printf("WINDOW c>%d/%d depth<%lld/%d\n",GZ_END,TR,(long long)d5p3_mate_up(GZ_END),TR);
    int last=0;
    for(int i=0;i<GZ_BUCKETS;++i) {
        int64_t l=(697+i)*100000,h=l+100000;
        int v=697+i-gz_delta[i];
        if(v<last || v<TQ_FLOOR || v>697+i)return 0;
        last=v;
        if(!gz_sweep(&s,l,h,v*100000,h,v*100000,h))return 0;
        if(verbose)printf("WINDOW c<=%d/1000 min_flank<%d/1000\n",698+i,v);
    }
    if(verbose)printf("WINDOW VERIFIED boxes=%lld signed=%lld axial=%lld\n",
        (long long)s.nodes,(long long)s.old,(long long)s.axial);
    return !fflush(stdout) && !ferror(stdout);
}
