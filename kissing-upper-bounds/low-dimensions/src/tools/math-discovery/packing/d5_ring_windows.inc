/* See D5RingWindows.md. Bounds for separate one-pair intervals
   and the two overlapping paths on any even clean stretch. */
enum { AZ_B=4096, AZ_MAX=14, AZ_LIMITS=2 };
typedef struct {
    int h,cap,single,saving[2][4];
} AzLimit;
typedef struct {
    int prior[2*(AR_MAX+1)],bound[4][AR_MAX+1],six[4][AR_MAX+1];
} ArPrices;

/* Bound the sum of incident costs at a matched contact interval.
   The two boundary edges end at formal leaves. */
static int az_branch(const GdData *a,const GdShape *s,GdBox b,int target,int omit,
                     unsigned long long *nodes){
    if(++*nodes>3000000ULL)return 0;
    if(!gd_tight(a,s,&b) || !gd_tight(a,s,&b))return 1;
    int total=0,wide=0,axis=-1;
    for(int i=0;i<s->n-2;i++){
        if(i==omit)continue;
        int sum=0,d=s->deg[i];
        for(int j=0;j<d;j++){
            int e=s->inc[i][j];
            sum+=a->val[b.lo[e]];
            int w=a->val[b.lo[e]]-a->val[b.hi[e]];
            if(b.hi[e]>b.lo[e]+1 && w>wide){wide=w;axis=e;}
        }
        if(d==2){
            /* Use the floor bin at integral angles. Then the two
               labels sum to at least B-1, as required by gd_joint_loss. */
            int e=s->inc[i][0],f=s->inc[i][1];
            sum-=(int)gd_joint_loss(a,b.lo[e],b.lo[f],1,1);
        }
        total+=(int)d5f_mn(sum,d5m_cap(1,d));
    }
    if(total<=target)return 1;
    if(axis<0){
        printf("PORT example D=%d",total);
        for(int e=0;e<s->m;e++)printf(" %d-%d=%d",s->x[e],s->y[e],b.lo[e]);
        puts("");
        return 0;
    }
    int mid=(b.lo[axis]+b.hi[axis])/2;
    GdBox l=b;l.hi[axis]=mid;b.lo[axis]=mid;
    return az_branch(a,s,l,target,omit,nodes) && az_branch(a,s,b,target,omit,nodes);
}
static void az_edge(GdGraph *g,int x,int y){
    g->row[x]|=1u<<y;g->row[y]|=1u<<x;
    ++g->degree[x];++g->degree[y];++g->m;
}
/* Label zero touches a clean run of length at least two.
   At the far end, omit a shared endpoint and leave its outgoing
   angle unrestricted. Its full star is priced separately. */
static int az_zone(const GdData *d,AzLimit *z,int omit,int len,
                   unsigned long long *total){
    int n=len+3;
    int saving=len==1?(omit?3000:4000):
        z->h==352?9000:omit?8000:7500;
    int goal=(n-omit)*d5f_scale-saving;
    /* Length two requires the other spare vertex to hit the middle.
       At length three the two interior contacts are optional. */
    for(int mask=len==3?0:1;mask<=(len==3?3:1);mask++){
        GdGraph g={0};GdShape s={0};GdBox b={0};
        for(int i=0;i<len;i++)az_edge(&g,i,i+1);
        az_edge(&g,len+1,len+2);
        az_edge(&g,0,len+1);az_edge(&g,len,len+1+(len&1));
        for(int j=1;j<len;j++)if(mask&(1<<(j-1)))az_edge(&g,j,len+1+(j&1));
        az_edge(&g,n,0);az_edge(&g,n+1,len);
        if(!gd_shape(&s,n+2,&g))return 0;
        /* The two ends carry different constraints. */
        s.orders=0;
        for(int e=0;e<s.m;e++){
            b.hi[e]=AR_G;
            if(s.x[e]==n){b.lo[e]=AR_G-z->h;b.hi[e]=z->h;}
            if(s.x[e]==n+1 && !omit)b.hi[e]=z->h;
        }
        unsigned long long nodes=0;
        if(!az_branch(d,&s,b,goal,omit?len:-1,&nodes))return 0;
        *total+=nodes;
    }
    z->saving[omit][len]=saving;
    return 1;
}
static int az_limits(const int *cost,AzLimit *limit){
    GdData d={0};
    GdList *list=(GdList *)calloc(1,sizeof *list);
    if(!list)return 0;
    list->path=1;d.list=list;d.scale=AR_G;
    for(int i=0;i<=AR_G;i++){
        d.val[i]=cost[i];
        d.floor[i]=(int)d5f_mx(d5f_scale/2,d5f_coslo(i,3*AR_G));
    }
    int *joint=gd_joint_table(&d);d.joint=joint;
    int ok=joint!=NULL;
    const int64_t s=d5f_scale;
    for(int t=0;ok && t<AZ_LIMITS;t++){
        AzLimit *z=&limit[t];
        z->h=352+8*t;
        z->single=(int)(2*s*s/(s+cost[z->h])-3*s/2);
        for(int i=AR_G-z->h;i<z->h;i++)
            z->cap=(int)d5f_mx(z->cap,cost[i]+cost[AR_G-2-i]);
        unsigned long long nodes=0;
        for(int j=0;ok && j<2;j++)for(int l=1;ok && l<=3;l++)
            ok=az_zone(&d,z,j,l,&nodes);
        printf("ZONE h=%d cap=%d single=%d cases=12 ok=%d nodes=%llu\n",
               z->h,z->cap,z->single,ok,nodes);
    }
    free(list);free(joint);return ok;
}
static int az_group(int n,int sum){
    const int64_t s=d5f_scale;
    return n?(int)(n*n*s*s/(n*s+sum)):0;
}
/* Sum 1/(1+D_v). Each group uses its own Cauchy bound. A longest
   gap touches zones 1 and 2. In the three-pair case the third zone
   has only ordinary degree-three bounds at its unshared vertices. */
static int az_split(const AzLimit *z,int k,int p){
    int s=d5f_scale,m=k+2*p,least=m*s;
    for(int a=1;a<=3;a++)for(int b=1;b<=3;b++)
    for(int c=p==2?0:1;c<=(p==2?0:3);c++)
    for(int x=0;x<=1;x++)for(int y=0;y<=1;y++){
        if(p==2 && x!=y)continue;
        int t=p==2?x:x+y;
        int u=a+3-x,v=b+3-y,w=p==2?0:c+3-t;
        int left=m-u-v-w-t;
        if(left<1)return -s;
        int value=az_group(u,u*s-z->saving[x][a])+az_group(v,v*s-z->saving[y][b])
            +az_group(w,w*d5m_cap(1,3))+az_group(t,t*d5m_cap(1,4))
            +az_group(left,left*z->cap);
        if(value<least)least=value;
    }
    return (int)d5f_mn(z->single,least-m*s/2);
}

/* At n clean edges take either window of n vertices. Use a single
   conflict above the angular threshold and cover the rest exactly. */
static int az_path(int n,const int *c,GdBox b,int target,int residual,unsigned long long *nodes){
    if(++*nodes>24000000ULL)return 0;
    int axis=-1,wide=0;
    for(int i=0;i<n;i++){
        if(i && b.lo[i]<AZ_B-b.hi[i-1])b.lo[i]=AZ_B-b.hi[i-1];
        if(i<n-1 && b.lo[i]<AZ_B-b.hi[i+1])b.lo[i]=AZ_B-b.hi[i+1];
        if(b.lo[i]>b.hi[i])return 1;
        int w=(b.hi[i]-b.lo[i])*(i>0 && i<n-1?3:2);
        if(b.hi[i]-b.lo[i]>1 && w>wide){wide=w;axis=i;}
    }
    if(residual){
        /* Only for six edges of an induced ring of length >= 9.
           Apply the norm bound for y0+y6 from D5PlacementPrices.md.
           The upper angular endpoints give lower depths, so this
           is an upper bound on 12 times the sum of squared errors. */
        if(n!=6)return 0;
        int64_t sum=0,s=d5f_scale;
        for(int j=0;j<6;j++)sum+=(j==0 || j==5?1:2)*d5f_coslo(b.hi[j],3*AZ_B);
        if(12*(30*s*s-2*173205LL*sum)<s*s)return 1;
    }
    /* Pick a different path and different weights in every box.
       Only the lower bound on 2W-Q is used for acceptance. */
    int best=0;
    const int64_t s=d5f_scale,W=2048;
    for(int p=0;p<=1;p++){
        int x[AZ_MAX],z[AZ_MAX];
        for(int j=0;j<n;j++)x[j]=W/2;
        for(int j=0;j<n-1;j++)z[j]=c[b.lo[p+j]];
        for(int k=0;k<10;k++)for(int j=0;j<n;j++){
            int64_t q=W*s;
            if(j)q-=z[j-1]*x[j-1];
            if(j<n-1)q-=z[j]*x[j+1];
            x[j]=q<0?0:(int)((q+s/2)/s);
        }
        int64_t f=0;
        for(int j=0;j<n;j++){
            f+=s*x[j]*(2*W-x[j]);
            if(j)f-=2LL*x[j]*x[j-1]*z[j-1];
        }
        int v=(int)d5f_fl(f,W*W);
        if(v>=target)return 1;
        if(v>best)best=v;
    }
    if(axis<0){
        printf("RUN example val=%d",best);
        for(int i=0;i<n;i++)printf(" %d",b.lo[i]);
        puts("");return 0;
    }
    int mid=(b.lo[axis]+b.hi[axis])/2;
    GdBox l=b;l.hi[axis]=mid;b.lo[axis]=mid;
    return az_path(n,c,l,target,residual,nodes) && az_path(n,c,b,target,residual,nodes);
}
/* Reoptimize one existing weight and two restored weights together.
   For X=x/s and delta=d/s, the extra over a unit is bounded below
   by (X+delta)^2/(1+2*delta-delta^2)-X^2. See D5RingWindows.md. */
static int az_rebate(int d,int x){
    const int64_t s=d5f_scale,q=(int64_t)x+d;
    return (int)(s*q*q/(s*s+2*s*d-(int64_t)d*d)-d5f_ce((int64_t)x*x,s));
}
static int az_shorten(const int *cost,ArPrices *table){
    const int64_t s=d5f_scale;
    int best[AR_MAX+1]={0},where[AR_MAX+1]={0},step[AR_MAX+1]={0};
    int cap=0;
    for(int h=AZ_B/2+1;h<AZ_B;h++){
        /* If the larger floor label is h-1, the smaller is >= B-h. */
        cap=(int)d5f_mx(cap,cost[h-1]+cost[AZ_B-h]);
        int d=(int)s-cap,l=cost[h];
        if(d<=0 || !l || 2*l>cap)continue;
        int64_t den=s*s-(int64_t)(cap-l)*(cap-l)-2LL*l*l;
        if(den<=0)return 0;
        int low=(int)(2*s*s*d/(2*s*s-(int64_t)cap*cap));
        int high=(int)(s-2*s*l*d/den);
        if(low<0 || high>s || low>high)return 0;
        int extra=(int)d5f_mn(az_rebate(d,low),az_rebate(d,high));
        int single=(int)(2*s*s/(s+l)-3*s/2);
        for(int k=11;k<=AR_MAX-2;k+=2){
            int value=(int)d5f_mn(single,23600+extra*((k-9)/2));
            if(value>best[k]){best[k]=value;where[k]=h;step[k]=extra;}
        }
    }
    for(int k=11;k<=AR_MAX-2;k+=2){
        if(!where[k])return 0;
        table->bound[1][k]=(k+2)*(d5f_scale/2)+best[k];
        printf("SHORTEN k=%d h=%d step=%d gain=%d\n",k,where[k],step[k],best[k]);
    }
    return 1;
}
enum { AZ_SIX=9267 };
static int az_runs(int *price,ArPrices *table){
    int cost[AZ_B+1];GdBox b={0};
    for(int i=0;i<=AZ_B;i++){
        int x=(int)d5f_mn(d5f_scale,d5f_downcos(i,3*AZ_B));
        cost[i]=g_kernel[1][x];
        if(cost[i]<0 || cost[i]>d5f_scale || (i && cost[i]>cost[i-1]))return 0;
    }
    if(!az_shorten(cost,table))return 0;
    static const int goals[AZ_MAX/2-1]={800,8700,15300,21000,25500,28000};
    /* Keep the old price table reproducible for the incoming ID list. */
    for(int trial=2;trial<=AZ_MAX;trial+=2){
        int residual=trial==2,n=residual?6:trial;
        int gain=residual?AZ_SIX:goals[n/2-2],target=(n+1)*50000+gain;
        int h=AZ_B;
        while(h>0 && 20000000000LL/(100000+cost[h-1])>=150000+gain)h--;
        if(!h || h>=AZ_B)return 0;
        for(int i=0;i<n;i++)b.hi[i]=h;
        unsigned long long nodes=0;
        int ok=az_path(n,cost,b,target,residual,&nodes);
        if(residual)printf("SIXRUN gain=%d h=%d ok=%d nodes=%llu\n",gain,h,ok,nodes);
        else printf("RUN n=%d gain=%d h=%d ok=%d nodes=%llu\n",n,gain,h,ok,nodes);
        if(!ok)return 0;
        if(!residual)price[n]=(int)d5f_mx(price[n],gain);
    }
    return 1;
}
