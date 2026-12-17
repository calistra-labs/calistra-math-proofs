/* A shortest nice ring and a connected bipartite component of its
   matched complement. All vertex masks here are local to the latter. */
enum { AR_N=6,AR_MASK=1<<AR_N,AR_PORT=AR_N+2,AR_MAX=41 };
typedef struct {
    int n,k,all,adj[AR_N],match[AR_MASK],reach[AR_N];
    int path[AR_N][AR_N][AR_MASK],np[AR_N][AR_N],span[AR_N][AR_N];
    int a[AR_PORT],z[AR_PORT],lift[AR_PORT],width;
    uint64_t cases;
} ArGraph;
static void ar_paths(ArGraph *g,int s,int t,int used){
    int *v=g->path[s][t],*n=&g->np[s][t];
    for(int i=0;i<*n;i++)if(v[i]==used)return;
    v[(*n)++]=used;
    if(g->match[g->all^used]){
        int h=bits((unsigned)used)+1;
        if(h<g->span[s][t])g->span[s][t]=h;
    }
    for(int i=0;i<g->n;i++)if((g->adj[t]&~used)&(1<<i))
        ar_paths(g,s,i,used|(1<<i));
}
static int ar_init(ArGraph *g,int q,int mask,int k){
    int n=2*q;
    g->n=n;g->k=k;g->all=(1<<n)-1;
    for(int i=0;i<q;i++)for(int j=0;j<q;j++){
        if(i!=j){
            int edge=mask&1;mask>>=1;
            if(!edge)continue;
        }
        g->adj[i]|=1<<(q+j);g->adj[q+j]|=1<<i;
    }
    int seen=1;
    for(int r=0;r<n;r++)for(int i=0;i<n;i++)if(seen&(1<<i))seen|=g->adj[i];
    if(seen!=g->all)return 0;
    g->match[0]=1;
    for(int m=1;m<=g->all;m++){
        int x=0;while(!(m&(1<<x)))++x;
        for(int y=x+1;y<n;y++)if(m&g->adj[x]&(1<<y))
            g->match[m]|=g->match[m^(1<<x)^(1<<y)];
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(i!=j && g->match[g->all^(1<<i)^(1<<j)])g->reach[i]|=1<<j;
        g->span[i][j]=k+1;
    }
    for(int i=0;i<n;i++)ar_paths(g,i,i,1<<i);
    return 1;
}
/* Match the internal vertices of a skipped arc and the unused vertices
   of the small component. Consecutive positions must have odd gaps. */
static int ar_fill(const ArGraph *g,int size,int start,int last,int end,int spare){
    if(((end-last)&1) && g->match[spare])return 1;
    for(int i=0;i<size;i++)if(spare&(1<<g->a[i])){
        int p=(g->z[i]+g->k-start)%g->k;
        if(p>last && p<end && ((p-last)&1) &&
           ar_fill(g,size,start,p,end,spare^(1<<g->a[i])))return 1;
    }
    return 0;
}
static int ar_ok(const ArGraph *g,int size){
    int i=size-1;
    for(int j=0;j<i;j++){
        int x=g->a[i],y=g->a[j],d=(g->z[j]+g->k-g->z[i])%g->k;
        if(x==y && (d==1 || d==g->k-1))return 0;
        if(!d && (x==y || (g->adj[x]&(1<<y))))return 0;
        if(((d&1)?d:g->k-d)>g->span[x][y])return 0;
    }
    for(int u=1;u<size;u++)for(int v=0;v<u;v++){
        int x=g->a[u],y=g->a[v],d=(g->z[v]+g->k-g->z[u])%g->k;
        for(int j=0;j<g->np[x][y];j++){
            int used=g->path[x][y][j],h=bits((unsigned)used)+1;
            int f=(d-h)%2==0,arc=f?d:g->k-d;
            if(arc>h && ar_fill(g,size,g->z[f?u:v],0,arc,g->all^used))return 0;
        }
    }
    return 1;
}
static void ar_choose(ArGraph *g,int i,int base){
    if(i>=base){
        g->cases++;
        int lo=0,hi=0;
        for(int j=1;j<i;j++){
            if(g->lift[j]>hi)hi=g->lift[j];
            if(g->lift[j]<lo)lo=g->lift[j];
        }
        if(hi-lo>g->width)g->width=hi-lo;
        if(i==base+2)return;
    }
    int low=i<base?g->a[i]:i==base?0:g->a[i-1];
    int high=i<base?low+1:g->n;
    for(int a=low;a<high;a++){
        g->a[i]=a;
        for(int z=0;z<(i?g->k:1);z++){
            g->z[i]=z;
            int parity=(a<g->n/2)!=(g->a[0]<g->n/2);
            g->lift[i]=(z&1)==parity?z:z-g->k;
            if(ar_ok(g,i+1))ar_choose(g,i+1,base);
        }
    }
}
static int ar_cover(const ArGraph *g,int mask){
    for(int i=0;i<g->n;i++)if(!(mask&g->reach[i]))return 0;
    return 1;
}
static int ar_width(int q,int k){
    int max=0,bases=0,h=0;
    uint64_t cases=0;
    for(int a=0;a<(1<<(q*(q-1)));a++){
        ArGraph g={0};
        if(!ar_init(&g,q,a,k))continue;
        ++h;
        for(int m=1;m<=g.all;m++)if(ar_cover(&g,m)){
            int minimal=1,b=0;
            for(int j=0;j<g.n;j++)if(m&(1<<j)){
                if(ar_cover(&g,m^(1<<j)))minimal=0;
                g.a[b++]=j;
            }
            if(!minimal)continue;
            ++bases;ar_choose(&g,0,b);
        }
        cases+=g.cases;
        if(g.width>max)max=g.width;
    }
    printf("ARC q=%d k=%d width=%d connected=%d bases=%d tests=%llu\n",
           q,k,max,h,bases,(unsigned long long)cases);
    fflush(stdout);
    static const int graphs[]={0,1,3,54},covers[]={0,1,6,216},tests[]={0,24,1496,174060};
    int expected=q==3 && k==11?174180:tests[q];
    if(h!=graphs[q] || bases!=covers[q] || cases!=(uint64_t)expected)return -1;
    return max;
}

/* For a clean stretch try a single conflict and a weighted path.
   Maximize over all edge bins satisfying the adjacent-angle condition
   before accepting a vector of nonnegative weights. */
enum { AR_G=512, AR_W=512, AR_H=AR_G+1 };
static int ar_energy(const int *cost,int n,int limit,int shift){
    /* For an even length average the two shifted paths. The same
       edge costs enter both, with the sum of their coefficients. */
    int edges=n-1+shift;
    const int64_t s=d5f_scale,w=AR_W;
    int lo=AR_G-2-limit,hi=limit;
    if(lo<0)lo=0;
    int picked[AR_MAX],x[AR_MAX],y[AR_MAX],e[AR_MAX],pick[AR_MAX][AR_H];
    int64_t f[2][AR_H];
    int best=-100000;
    for(int j=0;j<n;j++)x[j]=AR_W/2;
    for(int j=0;j<n-1;j++)e[j]=cost[AR_G/2];
    for(int pass=0;pass<15;pass++){
        /* Only proposals. No optimization assumption enters the bound. */
        for(int sweep=0;sweep<12;sweep++)for(int j=0;j<n;j++){
            int64_t z=w*s;
            if(j)z-=e[j-1]*x[j-1];
            if(j<n-1)z-=e[j]*x[j+1];
            x[j]=z<0?0:(int)((z+s/2)/s);
        }
        int64_t val=0;
        for(int j=0;j<n;j++){
            y[j]=(x[j]+x[n-j-1]+1)/2;
            val+=s*y[j]*(2*w-y[j]);
        }
        for(int j=0;j<edges;j++){
            int64_t mult=j<n-1?y[j]*y[j+1]:0;
            if(shift && j)mult+=y[j-1]*y[j];
            int64_t z=-1;
            for(int i=hi;i>=lo;i--){
                int t=AR_G-2-i;if(t<lo)t=lo;
                int64_t trial=mult*cost[i]+(j?f[1-j%2][t]:0);
                if(trial>z){z=trial;pick[j][i]=i;}
                else pick[j][i]=pick[j][i+1];
                f[j%2][i]=z;
            }
        }
        val-=(shift?1:2)*f[(edges-1)%2][lo];
        int gain=(int)d5f_fl(val,w*w)-(n+1)*d5f_scale/2;
        if(gain>best)best=gain;
        int j=lo;
        for(int i=edges-1;i>=0;i--){
            int a=pick[i][j];
            picked[i]=cost[a];
            j=AR_G-2-a;if(j<lo)j=lo;
        }
        for(int i=0;i<n-1;i++){
            int c=shift?(picked[i]+picked[i+1])/2:picked[i];
            e[i]=(pass*e[i]+c)/(pass+1);
        }
    }
    return best;
}

/* The p zones of length at most three may share endpoints. Delete the
   shallowest clean edge. All edges left go between A and B. Each
   member of B outside the zones sees only clean edges. */
static int ar_separate(const int *cost,int k,int p){
    const int64_t s=d5f_scale,u=128;
    int b=(k-1)/2+p,a=b+1,least=100000;
    for(int i=AR_G/2;i<AR_G;i++){
        int cap=0;
        for(int j=0;j<=i;j++){
            int t=AR_G-2-j;
            if(t>i)continue;
            if(t<0)t=0;
            if(cost[j]+cost[t]>cap)cap=cost[j]+cost[t];
        }
        if(cap>d5m_cap(1,2))cap=d5m_cap(1,2);
        int64_t cross=0;
        /* t shared vertices on side B consume two zone slots each. */
        for(int t=0;t<p;t++){
            int64_t z=t*d5m_cap(1,4)+(3*p-2*t)*d5m_cap(1,3)+(b-3*p+t)*cap;
            if(z>cross)cross=z;
        }
        int best=(int)(2*s*s/(s+cost[i])-3*s/2);
        for(int64_t v=0;v<=u;v++){
            int64_t w=(a*u+b*v)*s;
            int64_t q=(a*u*u+b*v*v)*s+2*(cost[i]*u*u+cross*u*v);
            int gain=(int)(w*w/q)-(a+b)*d5f_scale/2;
            if(gain>best)best=gain;
        }
        if(best<least)least=best;
    }
    return least;
}

static int ar_minimum(int p){
    return p==1?7:4*p+1;
}
static int ar_run(int k,int p){
    return (k-3*p+p-1)/p;
}
#include "d5_ring_windows.inc"
static int ar_prices(ArPrices *table){
    int price[AR_MAX+1]={0};
    const int64_t s=d5f_scale;
    int cost[AR_H];
    for(int i=0;i<=AR_G;i++){
        int x=(int)d5f_mn(s,d5f_downcos(i,3*AR_G));
        cost[i]=g_kernel[1][x];

        if(cost[i]<0 || cost[i]>s || (i && cost[i]>cost[i-1]))return 0;
    }

    price[0]=price[1]=-d5f_scale;
    for(int n=2;n<AR_MAX;n+=2)for(int shift=n==2?1:0;shift<=1;shift++){
        int lower=d5f_scale,where=-1;
        for(int i=AR_G/2;i<AR_G;i+=2){
            int a=(int)(2*s*s/(s+cost[i])-3*s/2);
            if(n>2 && a<lower){
                int b=ar_energy(cost,n,i+1,shift);
                if(b>a)a=b;
            }
            if(a<lower){lower=a;where=i;}
        }
        if(where<0)return 0;
        int j=n-1+shift;
        price[j]=(int)d5f_mx(price[j-1],lower);
        printf("ARC run=%d gain=%d bin=%d\n",j,lower,where);
    }
    AzLimit limits[AZ_LIMITS]={{0}};
    int run[AR_MAX+1];
    for(int i=0;i<=AR_MAX;i++)run[i]=price[i];
    if(!az_runs(run,table) || !az_limits(cost,limits))return 0;
    for(int i=1;i<=AR_MAX;i++)run[i]=(int)d5f_mx(run[i],run[i-1]);
    for(int k=7;k<=AR_MAX-2;k+=2)
        table->bound[1][k]=(int)d5f_mx(table->bound[1][k],(k+2)*(d5f_scale/2)+run[k-3]);
    for(int p=2;p<=3;p++)for(int k=ar_minimum(p);k<=AR_MAX-2*p;k+=2){
        int g=ar_run(k,p),merged=(k-3*p+p-1)/(p-1);
        if(g<2 || merged<g || merged>=AR_MAX)return 0;
        int split=ar_separate(cost,k,p),base=(k+2*p)*(d5f_scale/2);
        int extra=(int)d5f_mx(price[g],d5f_mn(split,price[merged]));
        table->prior[(p-2)*(AR_MAX+1)+k]=base+extra;
        printf("ARC k=%d p=%d separate=%d merged=%d extra=%d\n",k,p,split,price[merged],extra);
        for(int j=0;j<AZ_LIMITS;j++)split=(int)d5f_mx(split,az_split(&limits[j],k,p));
        int gain=(int)d5f_mx(run[g],d5f_mn(split,run[merged]));
        if(gain<extra)return 0;
        table->bound[p][k]=base+gain;
        /* A merged interval leaves at least 'merged' clean edges.
           In the separated case use the independent split bound. */
        if(k>=9 && merged>=6 && split>=AZ_SIX && gain<AZ_SIX){
            table->six[p][k]=base+AZ_SIX;
            printf("SIXPRICE k=%d p=%d old=%d bound=%d\n",k,p,base+gain,base+AZ_SIX);
        }
        printf("WINDOW k=%d p=%d separate=%d merged=%d extra=%d\n",k,p,split,run[merged],gain);
    }
    return table->bound[2][11]>=758563 && table->six[2][11]==759267;
}

static int ar_proof(ArPrices *price){
    unsigned long long nodes=0;
    for(int d=2;d<=4;d++)if(!d5m_star(g_kernel[1],d,d5m_cap(1,d),0,&nodes))return 0;
    if(d5f_scale!=100000 || g_budget[1]!=2118412 || !ar_prices(price))return 0;
    for(int q=1;q<=3;q++)for(int k=ar_minimum(q);k<=AR_MAX-2*q;k+=2)
        if(ar_width(q,k)!=2*q+1)return 0;
    return 1;
}
static int ar_trial(void){
    ArPrices price={0};
    /* The same tests do not confine three pairs at length 11. */
    if(!g_ring_init() || !ar_proof(&price) || ar_width(3,11)!=17)return 1;
    puts("ARCS controls=1 min_ring=7,9,13 max_order=41");
    return fflush(stdout)||ferror(stdout)?1:0;
}
/* The contact zones occupy at most 3p edges in at most p intervals.
   Each remaining run supplies a compatible exterior for the path.
   The separate one-pair theorem already prices p=1. */
static int ar_bound(const int *price,int m,int k){
    int p=(m-k)/2;
    if(p<2 || p>3 || k<ar_minimum(p) || m>AR_MAX)return 0;
    return price[(p-2)*(AR_MAX+1)+k];
}

/* Put the last edge of a longest clean run at k-1,0. Each spare pair
   lists the vertex with color opposite to 0 first. All contacts land
   in [0,k-g], where colors alternate. These choices refine c41_attach. */
static int ar_matrix(D5GBox *box,int s,int i,int r,const int *order,const int *ring,
                     int *windows,int *lines,int *walks,int *entries){
    const int u=D5G_UNIT;
    D5GWitness check={0};
    int pos=s+i;
    *windows=*lines=*walks=*entries=0;
    for(int j=0;j<r;pos+=order[j],j++){
        int k=ring[j],m=order[j],p=(m-k)/2;
        if(p<1 || p>3 || k<ar_minimum(p))continue;
        int g=ar_run(k,p);
        ++*windows;
        for(int a=0;a<2*p;a++){
            int x=pos+k+a;
            for(int t=0;t<k;t++)if(t>k-g || ((a^t)&1))
                if(!d5g_intersect(box,x,pos+t,-u/2,u/2,&check))return 0;
            for(int b=a+2;b<2*p;b+=2)
                if(!d5g_intersect(box,x,pos+k+b,-u/2,u/2,&check))return 0;
        }
        if(r!=1 || s!=i)continue;
        /* A compatible exterior of size 19 for each edge, and of
           size 18 for every three-edge subpath. Check the actual
           entries again before applying the line and window tests. */
        uint64_t adj[D5G_MAX];
        gx_prepare(box,adj);
        for(int n=2;n<=4;n+=2)for(int t=k-g;t+n-1<=k;t++){
            int need=20-n/2;
            uint64_t core=0;
            for(int l=0;l<n;l++)core|=gx_bit(pos+(t+l)%k);
            uint64_t rows=gx_select(box,adj,core,need);
            if(!gx_check(box,core,rows,need))return 0;
            if(n==2){
                ++*lines;
                if(!d5g_intersect(box,pos+t,pos+(t+1)%k,-u,-(int64_t)u*TQ_FLOOR/1000,&check))return 0;
            }else{
                ++*walks;
                if(!d5g_intersect(box,pos+t+1,pos+t+2,-gz_ceiling(),-u/2,&check))return 0;
            }
        }
    }
    *entries=check.narrowed;
    return pos==41 && d5g_valid(box);
}
