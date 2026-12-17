/* How many almost antipodal pairs can any barrier contain?
   The paired endpoints remain real code points, so external products
   stay compatible. See D5PairCounts.md for the recurrence. */
enum { PcLevels=12, PcLimit=19, PcBands=9 };
static const int pc_depth[PcLevels]={
    98000,99000,99500,99700,99800,99900,99950,99980,99990,99995,99999,100000
};
static const int pc_lower[PcBands]={7,8,9,6,8,9,6,8,9};
static const int pc_upper[PcBands]={6,6,6,7,7,7,10,10,10};
typedef struct {
    int band[PcBands][42][21],guarantee[PcBands],residual[PcBands][20],need[PcBands];
    int q[PcLevels],value[PcLevels][42][21],price[42];
    int hist[PcLevels][20],seen,boxes,gains,clips,rows,won;
    int all[PcLevels],tested,allowed,cap;
} PcCounts;

/* If weights of mass b have energy <= b, a new pair of total
   mass x contributes 2x-x*x-2q*b*x to the quadratic objective.
   Floor the positive part before squaring. */
static int pc_add(int b,int q){
    const int64_t S=TC_UNIT;
    int64_t left=S-(b*(int64_t)q+S-1)/S;
    return left>0?b+(int)(left*left/S):b;
}

/* Upper cost to one endpoint from an arbitrary third point.
   At most one endpoint can have positive cost. */
static int pc_cost(int t){
    const int64_t S=TC_UNIT;
    if(t<87000 || t>S)return -1;
    if(t==S)return 0;
    int64_t x=t*(D5P3_E/TC_UNIT);
    int m=(int)d5f_ce(d5p3_mate_up(x),D5P3_E/TC_UNIT);
    if(m<S/2 || m>S)return -1;
    return (g_kernel[1][m]+1)/2;
}

/* In a whole induced cycle deleting an edge leaves an odd path.
   Choose its larger colour. Only the two ends can interact with
   the deleted pair, one at each endpoint. */
static int pc_cycle(int m,int q){
    int64_t left=TC_UNIT-2*q;
    return (m/2)*TC_UNIT+(int)(left*left/TC_UNIT);
}
static int pc_price(const PcCounts *a,int m,int whole,int h,int t){
    int value=a->value[h][m][t];
    if(whole && t){
        int v=pc_cycle(m,a->q[h]);
        if(v>value)value=v;
    }
    return value;
}
/* Compute a bound for every allocation at once. For k selected
   pairs at most s meet the cut. The other pairs lie inside parts.
   Ignore any additional pairs freely. */
static int pc_limit(const PcCounts *a,const int *m,const int *base,const int *ring,
                    int s,int r,int budget,int level){
    int dp[21]={0},lim=0,band=level-PcLevels;
    if(level<0 || band>=PcBands)return -2;
    for(int j=0;j<r;j++){
        int n=m[j],p=n/2;
        if(n<5 || n>41 || !(n&1) || lim+p>20)return -2;
        for(int k=lim+p;k>=0;k--){
            int low=MdInf;
            for(int t=k>lim?k-lim:0;t<=p && t<=k;t++){
                int price=band>=0?a->band[band][n][t]:
                    pc_price(a,n,ring && ring[j]==n,level,t);
                if(base && base[j]>price)price=base[j];
                if(dp[k-t]+price<low)low=dp[k-t]+price;
            }
            dp[k]=low;
        }
        lim+=p;
    }
    if(lim+s!=PcLimit)return -2;
    if(band>=0){
        /* A high pair into the cut cannot touch this matching,
           since pc_bands checks the mate inequality for every band. */
        for(int k=0;k<=lim;k++)if(dp[k]<=budget)return k;
        return -1;
    }
    while(lim>=0 && dp[lim]>budget)--lim;
    return lim<0?-1:s+lim;
}
static int pc_barrier(GbTable *b,int s,int i,int r){
    if(i+r-s!=3)return 1;
    PcCounts *a=(PcCounts *)b->context;
    ++a->tested;
    int budget=a->cap-i*TC_UNIT,max_count[PcLevels];
    for(int h=0;h<PcLevels;h++){
        int k=pc_limit(a,b->order,NULL,NULL,s,r,budget,h);
        if(k< -1 || k>PcLimit)return 0;
        if(k<0)return h==0;
        if(!h)++a->allowed;
        max_count[h]=k;
        if(k>a->all[h])a->all[h]=k;
    }
    for(int h=0;h<PcBands;h++){
        int k=pc_limit(a,b->order,NULL,NULL,s,r,budget,PcLevels+h);
        if(k<0 || k>PcLimit)return 0;
        int diff=a->need[h]-max_count[pc_upper[h]];
        if(k<diff)k=diff;
        if(k<a->guarantee[h])a->guarantee[h]=k;
    }
    return 1;
}
/* Remove every internal pair of depth >= T. The remaining t-graph
   has matching size at most k. Either there is no pair to remove
   or we remove one first, preserving the same final graph. */
static int pc_bands(PcCounts *a,int floor[MdCount][42][21],const int *cost){
    for(int h=0;h<PcBands;h++){
        int t=pc_lower[h],top=pc_upper[h];
        if(t<0 || t>=MdCount || top<0 || top>=PcLevels ||
           md_depth[t]>=pc_depth[top])return 0;
        const int64_t T=pc_depth[top],g=2*md_depth[t]-T;
        if(g<0 || g*g<3*(INT64_C(10000000000)-T*T))return 0;
        a->guarantee[h]=PcLimit;
        int need=0;
        while(need<=20 && floor[t][41][need]>a->cap)++need;
        if(need>20)return 0;
        a->need[h]=need;
        for(int m=1;m<=41;m+=2)for(int k=m/2;k>=0;k--){
            int price=a->price[m];
            if(k<m/2){
                int v=m==3?(int)(9LL*TC_UNIT*TC_UNIT/(3*TC_UNIT+4*cost[t])):floor[t][m][k];
                int w=pc_add(a->band[h][m-2][k],a->q[top]);
                if(v<=0 || v>m*TC_UNIT)return 0;
                if(w<v)v=w;
                if(v>price)price=v;
                if(price<a->band[h][m][k+1])price=a->band[h][m][k+1];
            }
            a->band[h][m][k]=price;
        }
    }
    return 1;
}
static int pc_prepare(PcCounts *a,const int *ordinary,const int *colour,int cap,
                      int floor[MdCount][42][21],const int *cost){
    if(TC_UNIT!=100000 || D5P3_E%TC_UNIT || cap!=2118412)return 0;
    a->cap=cap;
    for(int m=1;m<=41;m+=2){
        int v=m==3?2*TC_UNIT:ordinary[m];
        if(colour[m]>v)v=colour[m];
        if(v<=0 || v>m*TC_UNIT)return 0;
        a->price[m]=v;
    }
    for(int h=0;h<PcLevels;h++){
        int q=pc_cost(pc_depth[h]);a->q[h]=q;
        if(q<0 || 2*q>TC_UNIT || (h && q>a->q[h-1]))return 0;
        for(int m=1;m<=41;m+=2){
            int *z=a->value[h][m];
            z[0]=a->price[m];
            for(int t=1;t<=m/2;t++){
                int v=pc_add(a->value[h][m-2][t-1],q);
                z[t]=v>z[t-1]?v:z[t-1];
                if(z[t]>m*TC_UNIT || (h && z[t]<a->value[h-1][m][t]))return 0;
            }
        }
    }
    if(!pc_bands(a,floor,cost))return 0;
    GbTable b={0};b.visit=pc_barrier;b.context=a;
    if(!gb_walk(&b) || !a->tested || !a->allowed)return 0;
    if(a->tested!=364 || a->allowed!=187 || a->q[11] || pc_cost(86600)>=0 ||
       pc_add(500000,0)!=600000 || pc_add(500000,20000)!=500000 ||
       pc_cycle(7,0)!=400000 || pc_price(a,7,1,11,0)!=a->price[7])return 0;
    const int ceiling[PcLevels]={19,19,19,19,19,19,19,19,15,12,10,9};
    for(int h=0;h<PcLevels;h++){
        if(a->all[h]!=ceiling[h])return 0;
        printf("PAIRCAP41 t=%d cost=%d tested=%d possible=%d maximum=%d\n",
            pc_depth[h],a->q[h],a->tested,a->allowed,a->all[h]);
    }
    return 1;
}
static int pc_row(PcCounts *a,const int *m,const int *base,const int *ring,
                  int s,int r,int budget,const int *required,int verbose){
    ++a->seen;
    if(verbose)printf("PAIRLIMIT41 max=");
    int prev=PcLimit,max_count[PcLevels];
    for(int h=0;h<PcLevels;h++){
        int k=pc_limit(a,m,base,ring,s,r,budget,h);
        if(k<s || k>prev || k>a->all[h])return 0;
        ++a->hist[h][k];prev=k;max_count[h]=k;
        if(verbose)printf("%s%d",h?",":"",k);
    }
    if(verbose)printf(" untouched=");
    for(int h=0;h<PcBands;h++){
        int k=pc_limit(a,m,base,NULL,s,r,budget,PcLevels+h);
        if(k<0 || k>PcLimit)return 0;
        int upper=max_count[pc_upper[h]];
        int global=a->need[h]-upper;
        int internal=required[pc_lower[h]]-(upper-s);
        if(k<global)k=global;
        if(k<internal)k=internal;
        if(k<a->guarantee[h] || k>PcLimit)return 0;
        ++a->residual[h][k];
        if(verbose)printf("%s%d",h?",":"",k);
    }
    if(verbose)putchar('\n');
    return 1;
}
/* Return the next useful certified depth, or a sentinel above one.
   Rounding is outward even when the continuous cutoff is integral. */
static int pc_ceiling(const PcCounts *a,int m,int whole,int room){
    for(int h=0;h<PcLevels;h++)if(pc_price(a,m,whole,h,1)>room)
        return (int)d5f_ce((int64_t)D5G_UNIT*pc_depth[h],TC_UNIT);
    return D5G_UNIT;
}
static int pc_piece(const PcCounts *a,const D5GBox *b,int start,int m,int whole,int base){
    const int64_t u=D5G_UNIT;
    int freq[PcLevels]={0},count=0;
    uint64_t used=0;
    for(int i=1;i<m;i++)for(int j=0;j<i;j++){
        int64_t depth=-(int64_t)b->pair[d5g_index(start+i,start+j)].hi*TC_UNIT;
        if(depth<u*pc_depth[0])continue;
        uint64_t mask=gx_bit(i)|gx_bit(j);
        if(used&mask)return 0;
        used|=mask;
        int h=PcLevels-1;
        while(depth<u*pc_depth[h])--h;
        ++freq[h];
    }
    for(int h=PcLevels-1;h>=0;h--)if(freq[h]){
        count+=freq[h];
        int v=pc_price(a,m,whole,h,count);
        if(v>base)base=v;
    }
    return base;
}
static int pc_controls(const PcCounts *a){
    D5GBox b;
    if(!d5g_init(&b,41,0,1))return 0;
    for(int h=0;h<PcLevels;h++){
        int limit=(int)d5f_ce((int64_t)pc_depth[h]*D5G_UNIT,TC_UNIT);
        int ix=d5g_index(0,1);
        b.pair[ix]=(D5QRange){-D5G_UNIT,-limit};
        if(pc_piece(a,&b,0,7,1,0)!=pc_price(a,7,1,h,1))return 0;
        b.pair[ix].hi++;
        if(pc_piece(a,&b,0,7,1,0)!=(h?pc_price(a,7,1,h-1,1):0))return 0;
    }
    b.pair[d5g_index(0,1)]=b.pair[d5g_index(2,3)]=(D5QRange){-D5G_UNIT,-D5G_UNIT};
    if(pc_piece(a,&b,0,9,0,0)!=a->price[5]+2*TC_UNIT)return 0;
    b.pair[d5g_index(0,2)]=b.pair[d5g_index(0,1)];
    return !pc_piece(a,&b,0,9,0,0) &&
        pc_ceiling(a,7,1,400000)==D5G_UNIT && pc_ceiling(a,7,1,399000)<D5G_UNIT;
}
static void pc_report(const PcCounts *a){
    for(int h=0;h<PcBands;h++){
        printf("UNTOUCHED41 lo=%d hi=%d global=%d counts=",
            md_depth[pc_lower[h]],pc_depth[pc_upper[h]],a->guarantee[h]);
        for(int j=0;j<=PcLimit;j++)printf("%s%d",j?",":"",a->residual[h][j]);
        putchar('\n');
    }
    printf("PAIRBOUND41 rows=%d tightened=%d boxes=%d improvements=%d rejected=%d\n",
           a->rows,a->clips,a->boxes,a->gains,a->won);
    for(int h=0;h<PcLevels;h++){
        printf("PAIRHIST41 t=%d rows=%d counts=",pc_depth[h],a->seen);
        for(int j=0;j<=PcLimit;j++)printf("%s%d",j?",":"",a->hist[h][j]);
        putchar('\n');
    }
}
