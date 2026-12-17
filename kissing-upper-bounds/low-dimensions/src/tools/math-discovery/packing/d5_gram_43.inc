/* N=43. The graph is the strict deep graph, with exact antipodes
   included. Deletion is a largest Tutte-Berge maximizer.
   The short transfer uses the named small-component theorems.
   The full run also replays the ISO C11 antecedents. */
enum { N43_FIVE=2995, N43_CLIP5=2979, N43_SEVEN=3903, N43_BRANCH7=3925,
       N43_NINE=4750, N43_CLIP11=5910, N43_PAIRS=5 };
typedef int (*N43Filter)(void *,const GbTable *,int,int,int);
typedef struct {
    N43Filter filter;
    void *filter_context;
    int seen[44],raw[44],canonical[44],left[44],minimum[44],high[44];
    int small[2][44],total,short7[44],short9[44],max4[44],split[44];
    int any,after;
    D5mBounds star[D5M_COUNT];
} N43Core;

/* For each union of components on the mixed side, test every possible
   size of the deep matching. No edge can cross two components, and each
   odd order leaves at least one vertex out of the matching. */
static int n43_split(const GbTable *b,int singles,int r,int gap) {
    const GyLedger *a=b->a;
    for(unsigned set=1;set<(1u<<r);++set) {
        int m=0,top=0,value[D5M_COUNT];
        for(int k=0;k<D5M_COUNT;++k)value[k]=singles*d5f_scale;
        for(int j=0;j<r;++j){
            int n=b->order[j];
            if((set>>j)&1u){m+=n;top+=n/2;continue;}
            for(int k=0;k<D5M_COUNT;++k)
                value[k]+=n==5?(int)d5f_mx(a->cycle[k][n],a->cap[k][n]):a->divided[k][n][1];
        }
        for(int t=0;t<GY_LEVELS;++t){
            int last=-1,worst=INT32_MAX;
            for(int x=0;x<=top;++x){
                int excess=INT32_MIN;
                for(int k=0;k<D5M_COUNT;++k){
                    int e=value[k]-a->split[t][k][m][x];
                    if(e>excess)excess=e;
                }
                if(excess<=0)last=x;
                if(excess<worst)worst=excess;
            }
            if(worst>gap)gap=worst;
            if(last<0)break;
            top=last;
        }
    }
    return gap;
}
/* Charge small components first. On all remaining components together
   count vertices of large INTERNAL degree after deleting S. */
static int n43_visit(GbTable *t,int s,int i,int r) {
    const GyLedger *a=t->a;
    N43Core *c=(N43Core *)t->context;
    int d=i+r-s,gap;
    if(!gb_gap(t,i,r,NULL,&gap))return 0;
    if(gap<=0){
        gap=n43_split(t,i,r,gap);
        if(gap>0)++c->split[d];
    }
    ++c->total;
    if(!c->seen[d]++||gap<c->minimum[d])c->minimum[d]=gap;
    if(gap<=0){
        ++c->raw[d];
        if(d>c->any)c->any=d;
    }
    if(i>s || (i==s&&s>N43_PAIRS))return 1;
    ++c->canonical[d];
    if(gap>0)return 1;
    if(c->filter){
        int status=c->filter(c->filter_context,t,s,i,r);
        if(status<0)return 0;
        if(status)return 1;
    }
    int rem[D5M_COUNT],m=0,h7=i*d5f_scale,h9=h7;
    for(int k=0;k<D5M_COUNT;++k)rem[k]=a->budget[k]-i*d5f_scale;
    for(int j=0;j<r;++j){
        int n=t->order[j];
        int v=n==5?N43_FIVE*100:a->divided[1][n][1];
        h7+=(int)d5f_mx(v,c->small[0][n]);
        h9+=(int)d5f_mx(v,c->small[1][n]);
        if(n>9){m+=n;continue;}
        for(int k=0;k<D5M_COUNT;++k)
            rem[k]-=n==5?(int)d5f_mx(a->cycle[k][n],a->cap[k][n]):a->divided[k][n][1];
    }
    int h=gy_star_floor(a,c->star,rem,m,4,0);
    int j5=gy_star_floor(a,c->star,rem,m,5,0);
    int u4=gy_star_floor(a,c->star,rem,m,4,1);
    if(h>m||j5>m)return 0; /* h=m is the aggregate signed test. */
    int ok7=h7<=a->budget[1],ok9=h9<=a->budget[1];
    c->short7[d]+=ok7;c->short9[d]+=ok9;c->max4[d]+=u4<=m;
    ++c->left[d];
    if(d>c->after)c->after=d;
    if(i>c->high[d])c->high[d]=i;
    printf("CORE43 d=%d s=%d i=%d gap=%d parts=",d,s,i,gap);
    for(int j=0;j<r;j++)printf("%s%d",j?",":"",t->order[j]);
    printf(" big=%d min4=%d min5=%d min4_if_max4=%d short7=%d short9=%d\n",
        m,h,j5,u4<=m?u4:-1,ok7,ok9);
    return 1;
}
static int n43_totals(const N43Core *c){
    int dp[44][44]={{0}},count=0;
    dp[0][0]=1;
    for(int m=1;m<=43;m+=2)if(m!=3)
        for(int n=m;n<=43;n++)for(int j=1;j<=n;j++)dp[n][j]+=dp[n-m][j-1];
    for(int d=1;d<=43;d+=2){
        int z=0;
        for(int s=0;2*s+d<=43;s++)z+=dp[43-s][s+d];
        if(z!=c->seen[d])return 0;
        count+=z;
        if(c->raw[d])printf("CLASS43 d=%d split_cut=%d short7=%d short9=%d max4=%d\n",
            d,c->split[d],c->short7[d],c->short9[d],c->max4[d]);
        if(z)printf("COUNT43 d=%d tested=%d raw_open=%d canonical=%d open=%d max_i=%d least_gap=%d\n",
            d,z,c->raw[d],c->canonical[d],c->left[d],c->high[d],c->minimum[d]);
    }
    printf("TOTAL43 profiles=%d unrestricted_d=%d after_exchange_d=%d\n",count,c->any,c->after);
    return count==c->total;
}
/* A block of order j adds j-1 vertices. Charge the clipped
   bound minus one, never a whole-component signed estimate. */
static int n43_cycle_price(int j) {
    return j==5?100*N43_CLIP5:j==7?100*N43_SEVEN:j==9?490000:
           j==11?100*N43_CLIP11:d5f_scale+48900*(j-1);
}
/* The extra arguments support a minimum admissible block order
   and a separately certified order-nine noncycle contribution. */
static int n43_compose(int *u,const GeTable *g,int first,int cap9) {
    const int S=d5f_scale,seven=100*N43_SEVEN-S,nine=cap9-S;
    if(first<5 || !(first&1) || N43_BRANCH7<N43_SEVEN ||
       nine<=0 || nine>4*S)return 0;
    u[1]=S;u[3]=INT32_MAX/2;
    for(int n=5;n<=43;n+=2) {
        u[n]=INT32_MAX/2;
        for(int j=first;j<=n;j+=2) {
            int v=n43_cycle_price(j);
            if(g && g->score[j]<v)return 0;
            if(j==9 && first<9 && v>cap9)v=cap9;
            if(cap9>=490000 && 6LL*(v-S)<(int64_t)seven*(j-1))return 0;
            if(cap9<490000 && 8LL*(v-S)<(int64_t)nine*(j-1))return 0;
            int m=n+1-j;
            if(u[m]>=INT32_MAX/2)continue;
            if(u[m]+v-S<u[n])u[n]=u[m]+v-S;
        }
    }
    return 1;
}
static int n43_blocks(N43Core *c,const GeTable *g) {
    const int S=d5f_scale,seven=100*N43_SEVEN-S,nine=100*N43_NINE-S;
    if(!n43_compose(c->small[0],g,5,490000) ||
       !n43_compose(c->small[1],g,5,100*N43_NINE))return 0;
    /* For d=1 the forest has s+1 roots. Remove j noncycle
       nines. The remaining increments can be concatenated on one
       root. Test every count, including the residue modulo eight. */
    int last=-1;
    for(int s=0;s<=21;s++){
        int first=-1,low=INT32_MAX;
        for(int j=0;2*s+8*j<=42;j++){
            int n=43-2*s-8*j;
            if(c->small[0][n]>=INT32_MAX/2)continue;
            int score=s*S+j*nine+c->small[0][n];
            if(score<low)low=score;
            if(score<=g_budget[1] && first<0)first=j;
        }
        if(43-2*s==3)continue;
        if(first>=0)last=s;
        if(low!=s*S+c->small[1][43-2*s])return 0;
        printf("NINES43 s=%d min_blocks=%d floor=%d\n",s,first,low);
    }
    int least=INT32_MAX;
    for(int d=3;d<=43;d+=2)for(int s=0;2*s+d<=43;s++) {
        int score=(s+d)*S+(43-2*s-d)*nine/8;
        if(score<least)least=score;
    }
    printf("BLOCK43 through7=%d through9=%d through9_defect3=%d max_cut=%d\n",
           c->small[0][43],c->small[1][43],least,last);
    return S+7*seven>g_budget[1] && c->small[0][43]>g_budget[1] && least>g_budget[1];
}

/* Check the cycle separately with its specialized angular cover. */
static int n43_seven(void) {
    GdList *g=(GdList *)calloc(1,sizeof *g);
    GdRun *a=(GdRun *)calloc(1,sizeof *a);
    int rc=1;
    if(g && a && gd_graphs(g,7)) {
        int kept=0;
        for(int id=0;id<g->size;id++) {
            int ring=1;
            for(int j=0;j<7;j++)if(g->g[id].degree[j]!=2)ring=0;
            if(ring)continue;
            if(id!=kept)g->g[kept]=g->g[id];
            ++kept;
        }
        if(kept==5 && g->size==6) {
            g->size=kept;
            rc=gd_verify(a,g,7,N43_BRANCH7,1024,100000000,0);
        }
    }
    free(g);free(a);
    return rc;
}
#include "d5_gram_lift.inc"
int cnc_d5_six_pairs(void);
static int n43_replay(int full,N43Filter filter,void *context){
    const int S=d5f_scale;
    N43Core c={0};GyLedger a={0};UtTables u={0};
    c.filter=filter;c.filter_context=context;
    if(!line_bound()||!g_ring_init()||S!=100000)return 1;
    if(full){
        if(!d5f_shape_constants()||!d5m_proof(c.star,0))return 1;
        if(N43_PAIRS!=5 || !cnc_d5_six_pairs())return 1;
    }else puts("TRANSFER43 conditional on D5OddMatching, D5SixPairs and the order 5,7,9 proofs. No angular or six-pair replay.");
    for(int k=0;k<D5M_COUNT;k++){
        if(full&&c.star[k].budget!=g_budget[k])return 1;
        u.budget[k]=c.star[k].budget=g_budget[k];
        for(int d=1;d<=5;d++){
            int v=d5m_cap(k,d);
            if(full&&d>=2&&c.star[k].star[d]!=v)return 1;
            c.star[k].star[d]=v;
        }
    }
    if(!gy_replay(&a,c.star,&u,0))return 1;
    GeTable g={0};
    if(full){
        D5fPair3Ctx ctx={0};int z[42]={0};
        if(!ge_cycles(&g,NULL)||g.budget!=a.budget[1])return 1;
        /* Save the clipped values before admitting signed chords. */
        if(!ut_angular(&u,1,5,1024,N43_CLIP5,g_kernel[1]) ||
           !ut_angular(&u,1,11,128,N43_CLIP11,g_kernel[1]))return 1;
        g.score[5]=u.extra[1][5];
        g.score[11]=u.extra[1][11];
        int ok=d5p3_init(&ctx,z)&&ut_chord(&u,&ctx,1,5,1024,N43_FIVE,g_kernel[1]);
        d5p3_free(&ctx);
        if(!ok || u.extra[1][5]<100*N43_FIVE)return 1;
        if(!ut_angular(&u,1,7,1024,N43_SEVEN,g_kernel[1]))return 1;
        g.score[7]=u.extra[1][7];
        int rc=n43_seven();
        if(rc)return rc;
        rc=gd_run(9,N43_NINE,512,1000000000,0);
        if(rc)return rc;
    }
    if(a.budget[1]!=2118412||g_budget[1]!=a.budget[1])return 1;
    if(!n43_blocks(&c,full?&g:NULL))return 1;
    for(int k=0;k<D5M_COUNT;++k)a.cycle[k][5]=k==1?100*N43_FIVE:0;
    a.divided[1][7][1]=100*N43_SEVEN;
    a.divided[1][9][1]=100*N43_NINE;
    if(!gl_lift(&a))return 1;
    GbTable b={0};b.a=&a;b.context=&c;b.visit=n43_visit;
    if(!gb_walk_size(&b,43)||!n43_totals(&c))return 1;
    for(int p=0;p<=N43_PAIRS;p++){
        int m=43-2*p;
        D5fTail tail={0};tail.p=p;
        int h=gy_min_high(&a,c.star,&tail,m,4,0),j=gy_min_high(&a,c.star,&tail,m,5,0);
        int u4=gy_min_high(&a,c.star,&tail,m,4,1);
        printf("STAR43 p=%d m=%d min4=%d min5=%d min4_if_max4=%d\n",p,m,h,j,u4);
    }
    printf("RESULT43 full_replay=%d status=%s\n",full,c.after?"OPEN":"EXCLUDED");
    if(fflush(stdout)||ferror(stdout))return 1;
    return c.after||!full?3:0;
}
static int n43_run(int full){
    return n43_replay(full,NULL,NULL);
}
