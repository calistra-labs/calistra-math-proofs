#include "d5_signed_triples.inc"
static int g3_min[6][G3_END+1];
static int64_t g3_product(D5QRange a,D5QRange b) {
    return -d5f_mn(d5f_mn((int64_t)a.lo*b.lo,(int64_t)a.lo*b.hi),
                   d5f_mn((int64_t)a.hi*b.lo,(int64_t)a.hi*b.hi));
}
/* Count products in the actual 41-point code with both signs
   of each outside row. All n cycle edges are exceptional. */
static int g3_window(const D5GBox *b,int n) {
    int need=qs_cycle_floor[(n-7)/2]-n;
    const int *charge=qs_charges[(n-7)/2];
    int y=0,z=0;
    for(int i=b->n-1;i>0;i--)for(int j=i-1;j>=0;j--){
        if(i<n && (i-j==1 || i-j==n-1))continue;
        if(d5wp_possible(b->pair[d5g_index(i,j)])){
            need-=i<n?1:j<n?2:4;
            if(i<n)++z;else if(j<n)++y;
            if(need<=0 && y>=charge[1] && y+z>=charge[0] && 2*y+z>=charge[2])
                return D5G_OPEN;
        }
    }
    return D5G_RANK;
}
static int g3_charge(int a);
static int g3_eligible(const D5GBox *b,int i,int j,int y){
    return d5wp_possible(b->pair[d5g_index(i,y)]) ||
           d5wp_possible(b->pair[d5g_index(j,y)]);
}
static int g3_cut(const D5GBox *b,int n) {
    if(g3_window(b,n)!=D5G_OPEN)return D5G_RANK;
    if(d5wp_frame(b)!=D5G_OPEN)return D5G_RANK;
    const int64_t U=D5G_UNIT;
    for(int i=0;i<n;++i) {
        int j=(i+1)%n;
        int a=(int)(-(int64_t)b->pair[g_edge(i,n)].hi*1000/U);
        if(a>=G3_END)return D5G_SIGN;
        if(a<G3_MIN)a=G3_MIN;
        if(i==0 && a<fw_max_floor(n))a=fw_max_floor(n);
        uint64_t witnesses=((gx_bit(b->n)-1) & ~(gx_bit(n)-1));
        int64_t sum=0;
        int eligible=0;
        for(int y=n;y<b->n;++y){
            eligible+=g3_eligible(b,i,j,y);
            sum+=g3_product(b->pair[d5g_index(i,y)],b->pair[d5g_index(j,y)]);
        }
        int64_t bound=g3_min[(n-7)/2][a];
        if(sum<d5f_ce(bound*U*U,G3_S))return D5G_SIGN;
        for(int t=3;t<=n-2;t+=2) {
            int y=(i+t)%n;
            witnesses|=gx_bit(y);
            eligible+=g3_eligible(b,i,j,y);
            sum+=g3_product(b->pair[d5g_index(i,y)],b->pair[d5g_index(j,y)]);
        }
        if(eligible<g3_charge(100*a))return D5G_RANK;
        if(sum<d5f_ce((int64_t)g3_min[5][a]*U*U,G3_S))return D5G_SIGN;
        if(d5wp_test(b,i,j,witnesses)!=D5G_OPEN)return D5G_RANK;
    }
    return d5st_cycle(b,NULL,NULL);
}
/* Orient every mixed witness towards the sum of the endpoints.
   Its projection there has the same sign for either order. Also
   retain the separate cap on each order in the endpoint plane. */
static int g3_charge(int a){
    const int64_t u=QS_GRID,S=d5f_scale,w=(u/2-2)*(u/2-2);
    int cost=0;
    for(int k=1;k<=4;k++)
        if(2*k*w*S*S>(k+1)*u*u*(S*S-(int64_t)a*a)){
            cost=2*(5-k);break;
        }
    for(int k=1;k<=8-cost;k++)
        if(k*w*S>(k+1)*u*u*(S-a))return 9-k;
    return cost;
}
/* Split the exceptional outside incidences across the two edges
   at their cycle endpoint. Two edges in band 2 cannot meet, and
   any neighbour of band 2 is in band 0. The zero split gives the
   uniform half charge, even on a cycle of odd length. */
static int g3_band(int a,int split){
    if(!split)return 1;
    if(a>=split)return 2;
    return 4*((int64_t)split*split-(int64_t)a*split+(int64_t)a*a)>3LL*d5f_scale*d5f_scale;
}
enum { G3_GROUPS=27, G3_TOTAL=360 };
static int g3_walk(int n,const int *kernel,int budget,int mode,int split){
    const int64_t S=d5f_scale;
    int mx[G3_GROUPS][G3_GROUPS],cap[G3_GROUPS],cost[G3_GROUPS];
    int dp[G3_GROUPS][G3_TOTAL+1],next[G3_GROUPS][G3_TOTAL+1];
    int p=(41-n)/2,t=19-p,used=0,top=0,required=-1;
    int cls[27];
    for(int i=0;i<27;i++)cls[i]=-1;
    int bin[97100-67500];
    for(int a=67500;a<97100;a++){
        int j=g3_charge(a),b=g3_band(a,split),z=3*j+b;
        if(z<0 || z>=27)return -1;
        if(cls[z]<0){
            int c=b*(int)d5f_mx(0,j-t);
            int v=mode==0?j:mode==1?c:j+c;
            cls[z]=used;cost[used++]=v;
            if(v>top)top=v;
        }
        int h=cls[z];
        if(h!=used-1)return -1;
        bin[a-67500]=h;
        if(a==100*fw_max_floor(n))required=h;
        cap[h]=a;
    }
    if(required<0 || n*top>G3_TOTAL)return -1;
    for(int i=0;i<used;i++)for(int j=0;j<used;j++)mx[i][j]=-1;
    int b=97099;
    for(int a=67500;a<97100;a++){
        while(b>=67500 && 4*((int64_t)a*a-(int64_t)a*b+(int64_t)b*b)>3*S*S)b--;
        if(b<67500)break;
        int r=bin[a-67500];
        for(int j=0;j<used;j++){
            int v=(int)d5f_mn(b,cap[j]);
            if(bin[v-67500]!=j)continue;
            int value=kernel[a+1]+kernel[v+1];
            if(value>mx[r][j])mx[r][j]=value;
        }
    }
    int best=999,stop=n*top;
    for(int first=required;first<used;first++){
        for(int j=0;j<=first;j++)for(int k=0;k<=stop;k++)dp[j][k]=-1;
        dp[first][cost[first]]=0;
        for(int len=1;len<n;len++){
            for(int j=0;j<=first;j++)for(int k=0;k<=stop;k++)next[j][k]=-1;
            for(int j=0;j<=first;j++)for(int k=0;k<=len*top;k++)if(dp[j][k]>=0)
            for(int l=0;l<=first;l++)if(mx[j][l]>=0){
                int z=dp[j][k]+mx[j][l],*slot=&next[l][k+cost[l]];
                if(z>*slot)*slot=z;
            }
            for(int j=0;j<=first;j++)for(int k=0;k<=stop;k++)dp[j][k]=next[j][k];
        }
        for(int j=0;j<=first;j++)if(mx[j][first]>=0)for(int k=0;k<=stop;k++)if(dp[j][k]>=0){
            int64_t den=n*S+dp[j][k]+mx[j][first];
            if((budget-p*S)*den>=n*n*S*S && k<best)best=k;
        }
    }
    return best==999?-1:(best+1)/2;
}
static int g3_walks(void){
    if(d5f_scale!=100000 || QS_GRID!=8192 || !g_ring_init())return 0;
    if(g3_charge(67500)!=0 || g3_charge(81000)!=5 ||
       g3_charge(89000)!=8 || g3_band(70000,90000)!=0 ||
       g3_band(85000,90000)!=1 || g3_band(90000,90000)!=2)return 0;
    const int cut[]={0,86610,88000,90000,92000,94000,96000};
    int valid=1;
    for(int n=7;n<=15;n+=2){
        int best[3]={0};
        for(int k=0;k<G_KERNELS;k++)for(int mode=0;mode<3;mode++){
            for(unsigned h=0;h<(mode?sizeof cut/sizeof *cut:1);h++){
                if(cut[h] && 4LL*cut[h]*cut[h]<=3LL*d5f_scale*d5f_scale)return 0;
                int z=g3_walk(n,g_kernel[k],g_budget[k],mode,cut[h]);
                if(z<0)return 0;
                if(z>best[mode])best[mode]=z;
            }
        }
        if(best[0]+best[1]>best[2])best[2]=best[0]+best[1];
        printf("CHARGE n=%d yz=%d y=%d double_yz=%d\n",n,best[0],best[1],best[2]);
        for(int mode=0;mode<3;mode++)if(best[mode]!=qs_charges[(n-7)/2][mode])valid=0;
    }
    return valid;
}
static int g3_prepare(int verbose) {
    if(verbose && !g3_walks())return 0;
    const int U=D5G_UNIT;
    if(!d5wp_proof() || U!=1048576 || D5CP_EDGE_LO*1000LL<675LL*D5CP_DEN ||
        (int64_t)gz_ceiling()*1000>971LL*U)return 0;
    if(!d5g3_table(3,g3_min[5]) || g3_min[5][G3_MIN]<=5*G3_S/4)return 0;
    if(verbose)printf("TRIPLE common19=%d min_positive=%d\n",g3_min[5][G3_MIN],
        (int)d5f_ce(4LL*g3_min[5][G3_MIN],G3_S));
    for(int n=7;n<=15;n+=2) {
        if(!d5g3_table(n,g3_min[(n-7)/2]))return 0;
        int hi=fw_max_floor(n),*v=g3_min[(n-7)/2];
        if(hi<G3_MIN || hi>=G3_END || v[hi]<=0)return 0;
        if(verbose)printf("TRIPLE n=%d all=%d strong=%d at=%d min_positive=%d strong_positive=%d\n",
           n,v[G3_MIN],v[hi],hi,v[G3_MIN]>0?(int)d5f_ce(4LL*v[G3_MIN],G3_S):0,
           (int)d5f_ce(4LL*v[hi],G3_S));
        if(!verbose)continue;
        D5GBox b;GShape s={G_CYCLE,n,1};
        if(!g_root(&b,s) || g3_cut(&b,n)!=D5G_OPEN)return 0;
        /* All p cancelling rows were previously left open. The
           four-dimensional bound rules this out even at p=13. */
        for(int y=n;y<b.n;y++){
            b.pair[d5g_index(0,y)]=(D5QRange){U/3,U/3};
            b.pair[d5g_index(1,y)]=(D5QRange){-U/3,-U/3};
        }
        if(g3_cut(&b,n)!=D5G_RANK)return 0;
        /* Keep the absolute products fixed across the sign switch,
           with enough separation from the cancellation test. */
        for(int sign=1;sign>=-1;sign-=2) {
            for(int y=n;y<b.n;++y) {
                int t=sign*(U/2);
                b.pair[d5g_index(0,y)]=(D5QRange){U/3,U/3};
                b.pair[d5g_index(1,y)]=(D5QRange){t,t};
            }
            if(g3_cut(&b,n)!=(sign==1?D5G_SIGN:D5G_OPEN))return 0;
        }
        /* A bound on the total alone. Leave exactly the threshold
           number possible and then remove one cycle chord. */
        int need=qs_cycle_floor[(n-7)/2]-n;
        for(int i=1;i<b.n;i++)for(int j=0;j<i;j++){
            if(i<n && (i-j==1 || i-j==n-1))continue;
            b.pair[d5g_index(i,j)]=(D5QRange){0,0};
        }
        b.pair[d5g_index(0,2)]=(D5QRange){-U/2,U/2};
        --need;
        if(need%2){
            b.pair[d5g_index(1,3)]=(D5QRange){-U/2,U/2};
            --need;
        }
        for(int y=n;y<b.n && need;y++)for(int i=0;i<n && need;i++){
            b.pair[d5g_index(y,i)]=(D5QRange){-U/2,U/2};
            need-=2;
        }
        if(need || g3_window(&b,n)!=D5G_OPEN)return 0;
        b.pair[d5g_index(0,2)]=(D5QRange){0,0};
        if(g3_window(&b,n)!=D5G_RANK)return 0;
        /* Plenty of outside errors cannot substitute for Y or Z. */
        for(int i=n;i<b.n;i++)for(int j=0;j<i;j++)
            b.pair[d5g_index(i,j)]=(D5QRange){0,j<n?0:U/2};
        if(g3_window(&b,n)!=D5G_RANK)return 0;
        printf("WINDOW n=%d min=%d all_cancelled=excluded sign_controls=passed\n",
               n,qs_cycle_floor[(n-7)/2]);
    }
    return !ferror(stdout);
}
