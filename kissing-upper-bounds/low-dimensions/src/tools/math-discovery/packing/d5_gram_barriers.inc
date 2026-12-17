/* Universal matching obstruction. A largest maximum-deficiency
   deletion leaves factor-critical components, of orders 1,5,7,...
   See D5GramMatchings.md for the Tutte-Berge argument and its use
   in a common matrix for arbitrary hub counts. */
typedef struct GbTable GbTable;
struct GbTable {
    const GyLedger *a;
    int order[8],tested[42],open[42],gap[42],max_cut[42];
    int all,minimum,verbose,points;
    int (*visit)(GbTable *,int,int,int);
    void *context;
};
static int gb_gap(const GbTable *b,int ones,int r,const int *ring,int *out) {
    const GyLedger *a=b->a;
    int gap=INT32_MIN;
    for(int k=0;k<D5M_COUNT;++k) {
        int score[8]={0};
        for(int j=0;j<r;++j) {
            int n=b->order[j];
            score[j]=n==5?(int)d5f_mx(a->cycle[k][n],a->cap[k][n]):a->divided[k][n][1];
            if(ring && ring[j]) {
                if(ring[j]<5 || ring[j]>n || !(ring[j]&1))return 0;
                score[j]=(int)d5f_mx(score[j],a->cycle[k][ring[j]]);
            }
            if(score[j]<=0)return 0;
        }
        /* Any union of whole components can serve as the second
           class in the mixed inequality. Keep singletons on the
           first side. The empty union gives the additive test. */
        for(unsigned set=0;set<(1u<<r);++set) {
            int m=0,value=ones*d5f_scale;
            for(int j=0;j<r;++j) {
                if((set>>j)&1u)m+=b->order[j];
                else value+=score[j];
            }
            int excess=value-a->limit[k][m];
            if(excess>gap)gap=excess;
        }
    }
    *out=gap;
    return 1;
}
static int gb_check(GbTable *b,int cut,int ones,int r) {
    int d=ones+r-cut,total=cut+ones;
    for(int i=0;i<r;++i)total+=b->order[i];
    if(total!=b->points || ((d^total)&1) || d<1 || d>b->points)return 0;
    if(b->visit)return b->visit(b,cut,ones,r);
    if(b->points!=41)return 0;
    int gap=0;
    if(!gb_gap(b,ones,r,NULL,&gap))return 0;
    ++b->all;
    if(!b->tested[d]++ || gap<b->gap[d])b->gap[d]=gap;
    if(gap<=0) {
        ++b->open[d];if(cut>b->max_cut[d])b->max_cut[d]=cut;
        if(d>b->minimum)b->minimum=d;
        if(d>=5 && b->verbose) {
            printf("BARRIER unresolved d=%d cut=%d singles=%d gap=%d sizes",d,cut,ones,gap);
            for(int j=0;j<r;++j)printf(" %d",b->order[j]);
            putchar('\n');
        }
    }
    return 1;
}
static int gb_sizes(GbTable *b,int cut,int ones,int r,int low,int remaining) {
    if(!remaining)return ones+r<=cut || gb_check(b,cut,ones,r);
    if(r>=8)return remaining<low;
    for(int n=low;n<=remaining;n+=2) {
        b->order[r]=n;
        if(!gb_sizes(b,cut,ones,r+1,n,remaining-n))return 0;
    }
    return 1;
}
static int gb_walk_size(GbTable *table,int points) {
    if(points!=41 && (!table->visit || points<4 || points>43))return 0;
    table->points=points;
    for(int cut=0;cut<=points/2;++cut)for(int i=0;i+cut<=points;++i)
        if(!gb_sizes(table,cut,i,0,5,points-cut-i))return 0;
    return 1;
}
static int gb_walk(GbTable *table) {
    return gb_walk_size(table,41);
}
static int gb_proof(const GyLedger *a,int verbose) {
    GbTable b={0};b.a=a;b.verbose=verbose;
    if(!gb_walk(&b))return 0;
    /* Count profiles independently as multisets of permitted orders. */
    int dp[42][42]={{0}},count=0;
    dp[0][0]=1;
    for(int m=1;m<=41;m+=2)if(m!=3)
        for(int n=m;n<=41;++n)for(int j=1;j<=n;++j)dp[n][j]+=dp[n-m][j-1];
    for(int d=1;d<=41;d+=2) {
        int expected=0;
        for(int s=0;s+d<=41;++s)expected+=dp[41-s][s+d];
        if(expected!=b.tested[d])return 0;
        count+=expected;
        if(expected)printf("BARRIER deficiency=%d profiles=%d open=%d min_gap=%d/100000 largest_open_cut=%d\n",
                           d,expected,b.open[d],b.gap[d],b.max_cut[d]);
    }
    printf("BARRIER checked=%d max_deficiency=%d required_disjoint_deep_edges=%d\n",
           count,b.minimum,(41-b.minimum)/2);
    return count==2238 && count==b.all && b.minimum>0 && b.minimum<=5 && !fflush(stdout) && !ferror(stdout);
}
static int gb_init(GyLedger *a) {
    UtTables u={0};D5mBounds m[D5M_COUNT]={0};
    if(!line_bound() || !d5f_shape_constants() || !d5m_proof(m,0))return 0;
    for(int k=0;k<D5M_COUNT;++k)u.budget[k]=m[k].budget;
    return gy_replay(a,m,&u,0) && gy_angular(a,5,768,2962);
}
static int gb_run(void) {
    GyLedger a={0};
    if(!gb_init(&a))return 1;
    return gb_proof(&a,1)?0:1;
}
