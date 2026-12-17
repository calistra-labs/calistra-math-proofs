/* Simultaneous positive incidence bounds. See D5ContactCapacity.md.
   All masks live in one labelled 41-point box, including the cut. */
typedef struct {
    uint64_t can[41],must[41],edge[41],strong[41];
    int raw,outer;
} CpGraph;
typedef struct {
    int stars,partners,upper,reason;
} CpLimit;
enum { CP_STAR=17, CP_OBSTRUCTION=1, CP_COUNT=2 };

/* For the projected star on S^3 use
   (1+t)(319t-119)(9t+4)^2 in normalized U_j/(j+1).
   Return the integer ceiling on the cardinality (round down). */
static int cp_projection(void){
    const int a[3]={-119,200,319},b[3]={16,72,81};
    int m[5]={0},sum=0;
    for(int j=0;j<3;j++)for(int k=0;k<3;k++)m[j+k]+=a[j]*b[k];
    int u[5]={16*m[0]+4*m[2]+2*m[4],16*m[1]+8*m[3],
              12*m[2]+9*m[4],8*m[3],5*m[4]};
    for(int j=0;j<5;j++){
        if(u[j]<0)return -1;
        sum+=u[j];
    }
    if(!u[0] || sum!=16*2*200*169)return -1;
    return sum/u[0];
}

static void cp_graph(const D5GBox *box,CpGraph *g){
    *g=(CpGraph){0};
    for(int u=1;u<41;u++)for(int v=0;v<u;v++){
        D5QRange z=box->pair[d5g_index(u,v)];
        int64_t h=z.hi;
        uint64_t x=gx_bit(u),y=gx_bit(v);
        if(1000*h< -999LL*D5G_UNIT)++g->outer;
        if((box->deep[u]&y) || 2*h< -D5G_UNIT){
            g->edge[u]|=y;g->edge[v]|=x;
            if(200*h< -119LL*D5G_UNIT){g->strong[u]|=y;g->strong[v]|=x;}
        }else if(20*h>=9LL*D5G_UNIT){
            g->can[u]|=y;g->can[v]|=x;++g->raw;
            if(20LL*z.lo>=9LL*D5G_UNIT){g->must[u]|=y;g->must[v]|=x;}
        }
    }
}

/* No deep edge can have two common contacts. An induced deep
   neighborhood within a star has maximum degree one. Remove only
   impossibilities witnessed by compulsory incidences. */
static int cp_force(CpGraph *g){
    for(int u=0;u<41;u++){
        uint64_t keep=g->can[u],fixed=g->must[u];
        if(gx_size(fixed)>CP_STAR)return 0;
        for(int v=0;v<41;v++)if(fixed&gx_bit(v)){
            uint64_t other=fixed&g->edge[v];
            if(other&(other-1))return 0;
            keep&=~g->strong[v];
            if(other)keep&=~(g->edge[v]&~other);
            /* v,u positive, and a second center already sees both
               v and w. Thus u,w cannot also be positive. */
            for(int w=0;w<41;w++)if((keep&g->edge[v]&gx_bit(w)) &&
                (g->must[w]&g->must[v]&~gx_bit(u)))keep&=~gx_bit(w);
        }
        if(fixed&~keep)return 0;
        for(int v=0;v<41;v++)if((g->can[u]&~keep)&gx_bit(v))g->can[v]&=~gx_bit(u);
        g->can[u]=keep;
    }
    return 1;
}

/* Disjoint forbidden pairs and three-vertex paths in one candidate
   star each lose one incidence. No candidate pays twice. */
static int cp_star(const CpGraph *g,int u){
    uint64_t pool=g->can[u];
    int upper=gx_size(pool);
    for(int pass=0;pass<2;pass++){
        for(int v=0;v<41;v++)if(pool&gx_bit(v)){
            uint64_t n=pool&(pass?g->edge[v]:g->strong[v]);
            if(!n)continue;
            uint64_t first=n&(~n+1),rest=n^first;
            if(pass && !rest)continue;
            uint64_t second=pass?(rest&(~rest+1)):0;
            pool&=~(gx_bit(v)|first|second);--upper;
        }
        /* At most one deduction per three remaining candidates. */
        if(!pass && upper-gx_size(pool)/3>=CP_STAR)return CP_STAR;
    }
    return (int)d5f_mn(upper,CP_STAR);
}

static CpLimit cp_capacity(CpGraph *g,int need){
    CpLimit q={0};
    if(!cp_force(g)){q.reason=CP_OBSTRUCTION;return q;}
    int degree[41];
    for(int u=0;u<41;u++){degree[u]=cp_star(g,u);q.stars+=degree[u];}
    q.partners=q.stars;
    /* Combine star bounds with one global accounting of shared
       witnesses. Use disjoint pairs of rows for each saving. */
    uint64_t used=0;
    for(int u=1;u<41;u++)if(!(used&gx_bit(u))){
        int saving=0,pick=-1;
        for(int v=0;v<u;v++)if((g->edge[u]&~used)&gx_bit(v)){
            int together=gx_size(g->can[u]|g->can[v])+!(g->strong[u]&gx_bit(v));
            int delta=degree[u]+degree[v]-together;
            if(delta>saving){saving=delta;pick=v;}
        }
        if(pick>=0){used|=gx_bit(u)|gx_bit(pick);q.partners-=saving;}
    }
    q.upper=q.partners/2;
    if(q.upper<need)q.reason=CP_COUNT;
    return q;
}

/* The previous independent count is also the historical parent filter. */
static int de41_room(const De41 *p,const D5GBox *box,int ceiling,CpGraph *g){
    if(ceiling<DE41_FLOOR)return 0;
    cp_graph(box,g);
    if(p->s==p->i && g->outer<p->i)return -1;
    int need=de41_contacts(ceiling,g->outer);
    return ceiling>=g->outer+DE41_BAND && need<=g->raw?need:0;
}

/* A shortest nice k-ring with q matched pairs outside has at most
   k + 4q + q^2 edges, including arbitrary interactions among pairs.
   D5ContactCapacity.md proves the alternating path accounting. */
static int cp_ring(int m,int k){
    int q=(m-k)/2;
    return k+4*q+q*q;
}

/* Verify the two finite inequalities in the path argument independently
   of the census. The masks encode x-xj,x-yj,y-xj,y-yj. */
static int cp_detours(void){
    int arcs=0,words=0;
    for(int k=5;k<=41;k+=2)for(int l=1;k+2*l<=41;l++){
        int L=2*l+1;
        if(L>=k){if(k/2>l+1)return 0;continue;}
        /* Fix the least positive odd offset on each occupied side.
           Each further offset must also pass the opposite minimum. */
        for(int a=1;a<=L;a+=2)for(int b=1;b<=L;b+=2){
            if(a+b<k && a+b>2)continue;
            int n=0;
            for(int z=a;z<=L;z+=2)n+=z+b>=k || z+b==2;
            for(int z=b;z<=L;z+=2)n+=z+a>=k || z+a==2;
            if(n>l+1)return 0;
            ++arcs;
        }
    }
    for(int l=4;l<=18;l++){
        int prev[16]={0},next[16];
        /* The first transition must use y-x2. Two cross edges
           sharing a vertex would form a triangle with a matched edge. */
        for(int j=2;j<l;j++){
            for(int a=0;a<16;a++){
                next[a]=100;
                if((a&3)==3 || (a&12)==12 || (a&5)==5 || (a&10)==10)continue;
                if(((a&4)!=0)!=(j==2))continue;
                int cost=2-bits((unsigned)a)+(j>=3 && j<=l-2 && (a&8));
                for(int b=0;b<16;b++){
                    if((b&2 && a&1) || (b&8 && a&4))continue;
                    if(prev[b]+cost<next[a])next[a]=prev[b]+cost;
                }
            }
            for(int a=0;a<16;a++)prev[a]=next[a];
        }
        for(int a=0;a<16;a++)if(prev[a]<l-3)return 0;
        ++words;
    }
    if(!arcs || words!=15 || cp_ring(11,7)!=19 || cp_ring(41,5)!=de41_cycle(41,5))return 0;
    printf("DETOURTEST41 offsets=%d path_lengths=%d max_pairs=18\n",arcs,words);
    return 1;
}

/* Reciprocal star prices for the very same signed kernel as the
   linked witnesses. Higher degrees average all five-neighbor tests.
   dp[m][e] relaxes all graphs with at most m+e internal deep edges. */
enum { CP_MAX=41,CP_INF=100000000 };
typedef struct {int dp[42][42],row[21];} CpPrice;

static int cp_prices(CpPrice *p){
    const int64_t S=TC_UNIT;
    if((int)d5f_scale!=TC_UNIT || g_kernel[1][TC_UNIT]<TC_UNIT)return 0;
    for(int d=2;d<=20;d++){
        int h=d<5?d:5;
        int cap=d5m_cap(1,h);
        if(d<=5){
            unsigned long long nodes=0;
            if(!d5m_star(g_kernel[1],d,cap,0,&nodes))return 0;
        }
        p->row[d]=(int)(h*S*S/(h*S+(int64_t)d*cap));
        if(p->row[d]<=0 || (d>2 && p->row[d]>p->row[d-1]))return 0;
    }
    for(int m=5;m<=41;m+=2){
        int best[83]={0};
        /* In-place, descending in the available sum of degree excesses.
           Degree two spends zero, so read best[t] before replacing it. */
        for(int j=0;j<m;j++)for(int t=82;t>=0;t--){
            int v=CP_INF;
            for(int d=2;d<=m/2 && d<=t+2;d++){
                int z=p->row[d]+best[t-(d-2)];
                if(z<v)v=z;
            }
            best[t]=v;
        }
        for(int e=0;e<=CP_MAX;e++){
            p->dp[m][e]=best[2*e];
            if(e && best[2*e]>best[2*e-2])return 0;
            if(best[2*e]<m*p->row[m/2])return 0;
        }
        if(p->dp[m][0]!=m*p->row[2] || p->dp[m][1]!=
           (m==5?m*p->row[2]:(int)d5f_mn((m-2)*p->row[2]+2*p->row[3],
           m==7?CP_INF:(m-1)*p->row[2]+p->row[4])))return 0;
    }
    printf("STARPRICE41 d2=%d d3=%d d4=%d d5=%d d20=%d\n",
           p->row[2],p->row[3],p->row[4],p->row[5],p->row[20]);
    return 1;
}

/* Two distinct optimizations. No assumption that the minimizing
   assignments of internal edges and degree-four vertices coincide. */
static int cp_minimum(const CpPrice *p,const De41 *de,const int *base,const int *cycle,
                      int budget,int high){
    int prev[42]={0},next[42];
    for(int j=0;j<de->r;j++){
        int m=de->m[j],k=de->k[j],top=high?m:CP_MAX;
        int first=!high && k && k<m;
        if(k==m || (high && m<9))top=0;
        for(int h=0;h<=CP_MAX;h++)next[h]=CP_INF;
        for(int t=first;t<=top;t++){
            int ordinary=m<7?2:3;
            int value=high?(m-t)*p->row[ordinary]+t*p->row[m/2]:p->dp[m][t];
            if(!high && !t && !k && value<cycle[m])value=cycle[m];
            if(value<base[j])value=base[j];
            for(int h=t;h<=CP_MAX;h++){
                int v=prev[h-t]+value;
                if(v<next[h])next[h]=v;
            }
        }
        for(int h=0;h<=CP_MAX;h++)prev[h]=next[h];
    }
    for(int h=0;h<=CP_MAX;h++){
        if(h && prev[h]>prev[h-1])return -1;
        if(prev[h]<=budget)return h;
    }
    return CP_MAX+1;
}

static int cp_controls(void){
    if(!cp_detours())return 0;
    D5GBox b;
    CpGraph g;
    if(cp_projection()!=CP_STAR || !d5g_init(&b,41,0,1))return 0;
    cp_graph(&b,&g);
    CpLimit q=cp_capacity(&g,349);
    if(g.raw!=820 || q.upper!=348 || q.reason!=CP_COUNT)return 0;
    int t=(int)((9LL*D5G_UNIT+19)/20);
    for(int u=1;u<=18;u++)b.pair[d5g_index(0,u)].lo=t;
    cp_graph(&b,&g);
    if(cp_capacity(&g,0).reason!=CP_OBSTRUCTION)return 0;
    --b.pair[d5g_index(0,18)].lo;
    cp_graph(&b,&g);
    if(cp_capacity(&g,0).reason)return 0;
    /* A four-cycle with two common centers. Required status depends
       on the lower endpoint. Crossing -1/2 is strict unless marked. */
    for(int i=0;i<820;i++)b.pair[i]=(D5QRange){-D5G_UNIT/2,0};
    for(int u=0;u<=1;u++)for(int v=39;v<=40;v++)
        b.pair[d5g_index(u,v)]=(D5QRange){t,t};
    int edge=d5g_index(39,40),last=d5g_index(1,40);
    b.pair[edge]=(D5QRange){-D5G_UNIT,-D5G_UNIT/2};
    cp_graph(&b,&g);
    if(cp_capacity(&g,4).reason)return 0;
    --b.pair[edge].hi;
    cp_graph(&b,&g);
    if(cp_capacity(&g,0).reason!=CP_OBSTRUCTION)return 0;
    --b.pair[last].lo;
    cp_graph(&b,&g);
    q=cp_capacity(&g,4);
    if(q.reason!=CP_COUNT || q.upper!=3 || g.raw!=4)return 0;
    for(int u=0;u<=1;u++)for(int v=39;v<=40;v++)b.pair[d5g_index(u,v)].lo=0;
    if(!d5g_mark(&b,39,40))return 0;
    cp_graph(&b,&g);
    q=cp_capacity(&g,3);
    if(q.reason || q.stars!=8 || q.partners!=7 || q.upper!=3)return 0;
    b.pair[edge].hi=-(int)(119LL*D5G_UNIT/200);
    cp_graph(&b,&g);
    if(cp_capacity(&g,3).reason)return 0;
    --b.pair[edge].hi;
    cp_graph(&b,&g);
    q=cp_capacity(&g,3);
    if(q.upper!=2 || q.reason!=CP_COUNT)return 0;
    /* A positive star containing a deep path of length two. */
    b.pair[edge].hi=-D5G_UNIT/2;
    if(!d5g_mark(&b,38,39))return 0;
    for(int v=38;v<=40;v++)b.pair[d5g_index(0,v)]=(D5QRange){t,t};
    cp_graph(&b,&g);
    if(cp_star(&g,0)!=2 || cp_capacity(&g,0).reason!=CP_OBSTRUCTION)return 0;
    --b.pair[d5g_index(0,38)].lo;
    cp_graph(&b,&g);
    if(cp_capacity(&g,2).reason || (g.can[0]&gx_bit(38)))return 0;
    printf("CONTACTTEST41 projection=%d unconstrained=348 thresholds=PASS shared=PASS induced=PASS\n",CP_STAR);
    return 1;
}
