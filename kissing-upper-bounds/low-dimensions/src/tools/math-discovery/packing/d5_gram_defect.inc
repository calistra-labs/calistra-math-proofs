/* Small odd components after a largest Tutte-Berge deletion.
   GdGraph is an actual deep graph, including all its nonedges. */
enum { GD_N=11, GD_E=22, GD_MAX=4096, GD_SCALE=1024, GD_BITS=13, GD_PARTS=1<<GD_BITS };
typedef struct {
    unsigned row[GD_N];
    int degree[GD_N],m;
    uint64_t tag;
} GdGraph;
typedef struct {GdGraph g[GD_MAX];int size,from_ring,path;} GdList;

/* The tag only shortlists candidates. Every discarded graph has an
   explicit adjacency-preserving bijection to a retained graph. */
static int gd_iso(const GdGraph *a,const GdGraph *b,int n,int i,unsigned used,int *v,int *count,uint64_t *order) {
    if(i==n) {
        if(count) {
            ++*count;
            if(order)for(int r=1;r<n;++r)for(int t=0;t<r;++t)if(a->row[r]&(1u<<t)) {
                int p=d5g_index(r,t),q=d5g_index(v[r],v[t]);
                if(p!=q) {
                    /* First moved edge of this automorphism. */
                    order[p]|=gx_bit(q);
                    return 0;
                }
            }
            return 0;
        }
        return 1;
    }
    for(int k=0;k<n;++k)if(!(used&(1u<<k)) && a->degree[i]==b->degree[k]) {
        int j=0;
        while(j<i && ((a->row[i]>>j)&1u)==((b->row[k]>>v[j])&1u))++j;
        if(j<i)continue;
        v[i]=k;
        if(gd_iso(a,b,n,i+1,used|(1u<<k),v,count,order))return 1;
    }
    return 0;
}
static int gd_add(GdList *list,const GdGraph *a,int n,unsigned mask,int cap) {
    GdGraph b=*a;
    if(bits(mask)>cap)return 1;
    for(int i=0;i<n;++i)if(mask&(1u<<i)) {
        if(a->degree[i]>=cap || (mask&a->row[i]))return 1;
        b.row[i]|=1u<<n;++b.degree[i];++b.m;
    }
    b.row[n]=mask;b.degree[n]=bits(mask);
    uint64_t code=0;
    for(int i=0;i<=n;++i) {
        uint64_t h=(unsigned)b.degree[i];
        for(int j=0;j<=n;++j)if(b.row[i]&(1u<<j))h+=UINT64_C(8)<<(3*b.degree[j]);
        code+=h*h*h;
    }
    b.tag=code;
    for(int i=0;i<list->size;++i)if(list->g[i].tag==code) {
        int v[GD_N];
        if(gd_iso(&b,&list->g[i],n+1,0,0,v,NULL,NULL))return 1;
    }
    if(list->size>=GD_MAX)return 0;
    list->g[list->size++]=b;
    return 1;
}
static int gd_perfect(const GdGraph *g,unsigned mask) {
    if(!mask)return 1;
    int i=0;
    while(!(mask&(1u<<i)))++i;
    unsigned next=mask&g->row[i];
    for(int j=i+1;next;++j)if(next&(1u<<j)) {
        if(gd_perfect(g,mask^(1u<<i)^(1u<<j)))return 1;
        next^=1u<<j;
    }
    return 0;
}
static int gd_critical(const GdGraph *g,int n) {
    for(int j=0;j<n;++j)if(!gd_perfect(g,((1u<<n)-1)^(1u<<j)))return 0;
    return 1;
}
/* Double count graphs with a distinguished near-perfect matching.
   In the second enumeration edges 01,23,... are fixed first, then
   every other edge is tried individually without isomorphism tests. */
static int gd_count_matching(const GdGraph *g,unsigned rest) {
    if(!rest)return 1;
    int i=0,cnt=0;
    while(!(rest&(1u<<i)))++i;
    unsigned next=g->row[i]&rest;
    for(int j=i+1;next;++j)if(next&(1u<<j)) {
        cnt+=gd_count_matching(g,rest^(1u<<i)^(1u<<j));
        next^=1u<<j;
    }
    return cnt;
}
static int64_t gd_fixed(GdGraph *a,int n,int x,int y) {
    if(x==n)return gd_critical(a,n);
    if(y==x) {
        if(a->degree[x]+n-x-1<2)return 0;
        return gd_fixed(a,n,x+1,0);
    }
    int64_t out=gd_fixed(a,n,x,y+1);
    if(a->degree[x]<n/2 && a->degree[y]<n/2 &&
       !(a->row[x]&(1u<<y)) && !(a->row[x]&a->row[y])) {
        a->row[x]|=1u<<y;a->row[y]|=1u<<x;
        ++a->degree[x];++a->degree[y];
        out+=gd_fixed(a,n,x,y+1);
        --a->degree[x];--a->degree[y];
        a->row[x]^=1u<<y;a->row[y]^=1u<<x;
    }
    return out;
}
static int gd_graphs(GdList *out,int n) {
    GdList *tmp=(GdList *)calloc(1,sizeof *tmp);
    if(!tmp || (n!=7 && n!=9)){free(tmp);return 0;}
    GdList *a=tmp,*b=out;
    a->size=1;
    int fact=1;
    for(int k=0;k<n;++k) {
        b->size=0;fact*=k+1;
        for(int i=0;i<a->size;++i)for(unsigned m=0;m<(1u<<k);++m)
            if(!gd_add(b,&a->g[i],k,m,n/2)){free(tmp);return 0;}
        GdList *p=a;a=b;b=p;
    }
    int graphs=0,labels=0;int64_t marked=0;
    for(int i=0;i<a->size;++i) {
        GdGraph *g=&a->g[i];
        if(!gd_critical(g,n))continue;
        int perm[GD_N],aut=0;
        gd_iso(g,g,n,0,0,perm,&aut,NULL);
        if(!aut || fact%aut || g->m<n || g->m>GD_E){free(tmp);return 0;}
        labels+=fact/aut;
        for(int j=0;j<n;++j)
            marked+=(int64_t)(fact/aut)*gd_count_matching(g,((1u<<n)-1)^(1u<<j));
        out->g[graphs++]=*g;
    }
    GdGraph check={0};
    int choices=n;
    for(int i=0;i+1<n;i+=2) {
        check.row[i]=1u<<(i+1);check.row[i+1]=1u<<i;
        check.degree[i]=check.degree[i+1]=1;
        choices*=i+1;
    }
    int64_t independent=gd_fixed(&check,n,1,0);
    if(!marked || marked!=independent*choices){free(tmp);return 0;}
    printf("ODD order=%d triangle_free=%d factor_critical=%d labelled=%d fixed_matching=%lld\n",
           n,a->size,graphs,labels,(long long)independent);
    if(fflush(stdout)){free(tmp);return 0;}
    out->size=graphs;free(tmp);
    return n==7?(graphs==6 && labels==8550 && independent==840):
        (graphs==170 && labels==31297140 && independent==718096);
}
typedef struct {
    int n,m,x[GD_E],y[GD_E],edge[GD_N][GD_N],inc[GD_N][5],deg[GD_N];
    int square[128][4],nsq,order[GD_E*GD_E][2],orders;
    int five[256][5],pent;
} GdShape;
static int gd_shape(GdShape *s,int n,const GdGraph *g) {
    s->n=n;
    for(int i=0;i<n;++i)for(int j=0;j<i;++j)if(g->row[i]&(1u<<j)) {
        int e=s->m++;
        if(e>=GD_E || s->deg[i]>=5 || s->deg[j]>=5)return 0;
        s->x[e]=i;s->y[e]=j;
        s->edge[i][j]=s->edge[j][i]=e+1;
        s->inc[i][s->deg[i]++]=e;s->inc[j][s->deg[j]++]=e;
    }
    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)
    for(int a=i+1;a<n;++a)for(int b=a+1;b<n;++b) {
        if(!s->edge[i][a] || !s->edge[i][b] || !s->edge[j][a] || !s->edge[j][b])continue;
        if(s->nsq==128)return 0;
        int *q=s->square[s->nsq++];
        q[0]=s->edge[i][a]-1;q[1]=s->edge[i][b]-1;
        q[2]=s->edge[j][a]-1;q[3]=s->edge[j][b]-1;
    }
    uint64_t mask[55]={0};int perm[GD_N],aut=0;
    gd_iso(g,g,n,0,0,perm,&aut,mask);
    for(int i=0;i<s->m;++i) {
        uint64_t moved=mask[d5g_index(s->x[i],s->y[i])];
        for(int j=0;j<s->m;++j)if(moved&gx_bit(d5g_index(s->x[j],s->y[j]))) {
            if(j<=i)return 0;
            s->order[s->orders][0]=i;s->order[s->orders++][1]=j;
        }
    }
    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)if(s->edge[i][j])
    for(int k=i+1;k<n;++k)if(s->edge[j][k])
    for(int h=i+1;h<n;++h)if(h!=j && s->edge[k][h])
    for(int v=j+1;v<n;++v)if(v!=k && s->edge[h][v] && s->edge[v][i]) {
        if(s->pent>=256)return 0;
        int *q=s->five[s->pent++];
        q[0]=s->edge[i][j]-1;q[1]=s->edge[j][k]-1;q[2]=s->edge[k][h]-1;
        q[3]=s->edge[h][v]-1;q[4]=s->edge[v][i]-1;
    }
    return aut>0 && s->m==g->m;
}
typedef struct {int lo[GD_E],hi[GD_E];} GdBox;
typedef struct {
    int64_t weight[GD_E],base;
} GdCut;
/* Add two vertices to an optimized clipped subgraph. An optimizing
   weight z_t in the remainder lies in [0,1], with (Kz)_t=1 on its
   support. Shrink z_t by the fraction min(1,c_t), where c_t is its
   incident cost at the new weights. By 2ab<=a^2+b^2 the price of
   shrinking is at most sum z_t min(1,c_t)^2. The net interaction is
   at most sum (2c_t - sum_e c_te^2), even if c_t>1. */
typedef struct {int need[GD_N][GD_N];} GdRest;
static int gd_rest(const GdGraph *g,int n,int goal,int ear,GdRest *t){
    if(n!=7 && n!=9 && n!=11)return 0;
    for(int i=1;i<n;i++)for(int j=0;j<i;j++){
        unsigned mask=((1u<<n)-1)^(1u<<i)^(1u<<j);
        int cycle=1,critical=1,alpha=0;
        for(int k=0;k<n;k++)if(mask&(1u<<k)){
            cycle&=bits(g->row[k]&mask)==2;
            if(!gd_perfect(g,mask^(1u<<k)))critical=0;
        }
        for(unsigned v=mask;v;v=(v-1)&mask){
            if(bits(v)!=n/2)continue;
            int independent=1;
            for(int k=0;k<n;k++)if((v&(1u<<k)) && (v&g->row[k])){independent=0;break;}
            if(independent){alpha=n/2;break;}
        }
        /* On seven or nine vertices a triangle-free regular graph
           of degree two consists of a single cycle if factor-critical. */
        /* A triangle-free five other than the pentagon is bipartite. */
        int floor=n==7?(cycle?2979:3000):
                  n==9?(cycle?3903:3925):!critical?4903:cycle?4900:4750;
        if(n==9 && ear && !critical)floor=3979;
        if(n==9 && goal>4770 && goal<4796 && !cycle)
            floor=critical?3950:3979;
        if(alpha*1000>floor)floor=alpha*1000;
        t->need[i][j]=(goal-floor)*100;
    }
    return 1;
}
static int gd_extend(const GdShape *s,const GdRest *t,const int *cost){
    const int S=d5f_scale;
    int a[GD_N],b[GD_N],x2[GD_E],one[GD_N];
    for(int i=0;i<s->n;i++)a[i]=b[i]=S;
    for(int e=0;e<s->m;e++){
        int k=cost[e],u=s->x[e],v=s->y[e];
        x2[e]=(int)((int64_t)k*k/S);
        a[u]-=k;a[v]-=k;b[u]-=x2[e];b[v]-=x2[e];
    }
    for(int i=0;i<s->n;i++)
        one[i]=a[i]>0?(int)((int64_t)a[i]*a[i]/b[i]):0;
    for(int i=1;i<s->n;i++)for(int j=0;j<i;j++){
        int need=t->need[i][j],e=s->edge[i][j]-1;
        if(e<0){
            if(one[i]+one[j]>=need)return 1;
            continue;
        }
        int64_t c=cost[e],u=a[i]+c,v=a[j]+c,p=b[i]+x2[e],q=b[j]+x2[e];
        if(need<=0 || (u>0 && u*u>=p*need) || (v>0 && v*v>=q*need))return 1;
        if(u<=0 || v<=0 || u*q<=c*v || v*p<=c*u)continue;
        /* The two positive stationary weights are each at most one
           since 0<u<=p, 0<v<=q. The determinant is positive. */
        if(u*u*q+v*v*p-2*u*v*c>=(p*q-c*c)*need)return 1;
    }
    return 0;
}
typedef struct {
    int scale,goal,n,selected,parts;
    const int *slope,*joint;
    const GdRest *rest;
    int val[GD_SCALE+1],floor[GD_SCALE+1],ceil[GD_SCALE+1];
    int64_t limit;
    const GdList *list;
    int root[GD_MAX];
} GdData;
typedef struct {
    const GdData *data;
    int threads,done[GD_MAX],bad[GD_MAX];
    /* Large covers are partitioned. Each prefix
       is replayed from a clean root, with its own deterministic cuts. */
    int prefix;
    uint64_t mask[170][GD_PARTS/64];
    int64_t seen[GD_MAX],psd[GD_MAX],leaf[GD_MAX];
    GdBox example[GD_MAX];
    int nc,pos,last;
    GdCut cuts[48];
    D5fCycleCover cert;
} GdRun;
static int gd_refine(const GdData *d){
    return d->list->path || (d->n==7 && d->goal>3872) || (d->n==9 && d->goal>4680) || d->n==11;
}
/* Let x, a, b, c be lower bounds for positive depths into one
   star (a >= b >= c, c=0 for degree three). For a chosen active
   set of m neighbors put T=sum y_j, z_j=(m+1)y_j-T.
   If every z_j >= 0, Cauchy on the actual unit vectors gives
      2 (sum z_j y_j)^2 <= S^2 ((sum z_j)^2 + sum z_j^2)
                            = S^2 (m+1) sum z_j y_j.
   The prefix below includes c only when its z is positive. */
static int gd_star_impossible(int x,int a,int b,int c) {
    const int64_t S=d5f_scale;
    int k=4,t=x+a+b;
    if(4*c>t){t+=c;k=5;}else c=0;
    if(k*x<t || k*b<t)return 0;
    int64_t q=(int64_t)x*x+(int64_t)a*a+(int64_t)b*b+(int64_t)c*c;
    return 2*(k*q-(int64_t)t*t)>k*S*S;
}
static int gd_star_tight(const GdData *d,const GdShape *s,GdBox *box) {
    for(int i=0;i<s->n;++i) {
        const int m=s->deg[i],*v=s->inc[i];
        if(m<3 || m>4)continue;
        int y[4];
        for(int j=0;j<m;++j)y[j]=d->floor[box->hi[v[j]]];
        for(int j=0;j<m;++j) {
            int e=v[j],l=box->lo[e],r=box->hi[e];
            int a=y[j?0:1],b=y[j<2?2:1],c=m==4?y[j==3?2:3]:0;
            if(a<b){int t=b;b=a;a=t;}
            if(b<c){int t=c;c=b;b=t;}
            if(a<b){int t=b;b=a;a=t;}
            if(!gd_star_impossible(d->floor[l],a,b,c))continue;
            /* Any cut is valid for all deeper values, since x is
               just a lower bound. Keep both angular boundaries. */
            if(l>=r)return 0;
            while(l+1<r) {
                int p=(l+r)/2;
                if(gd_star_impossible(d->floor[p],a,b,c))l=p;
                else r=p;
            }
            box->lo[e]=l;
        }
    }
    return 1;
}
/* Angles are in units pi/(3B). Each shared endpoint forces a sum of
   at least B. Every square has total depth at most three. */
static int gd_tight(const GdData *a,const GdShape *s,GdBox *b) {
    const int B=a->scale,S=d5f_scale;
    for(int j=0;j<s->orders;++j) {
        int u=s->order[j][0],v=s->order[j][1];
        if(b->lo[u]>b->hi[v])return 0;
        if(b->lo[u]>b->lo[v])b->lo[v]=b->lo[u];
        if(b->hi[v]<b->hi[u])b->hi[u]=b->hi[v];
    }
    /* A contracted path retains the star bounds and original squares.
       Its new pentagons need not obey a spherical angle sum. */
    if(!a->list->path)for(int j=0;j<s->pent;++j) {
        const int *q=s->five[j];
        int gap=3*B;
        for(int i=0;i<5;++i)gap-=b->hi[q[i]];
        if(gap>0)return 0;
        for(int i=0;i<5;++i) {
            int id=q[i],v=gap+b->hi[id];
            if(v>b->lo[id])b->lo[id]=v;
        }
    }
    for(int j=0;j<s->n;++j) {
        int h=B,k=B,t=-1;
        for(int i=0;i<s->deg[j];++i) {
            int e=s->inc[j][i],v=b->hi[e];
            if(v<h){k=h;h=v;t=e;}else if(v<k)k=v;
        }
        if(h+k<B)return 0;
        for(int i=0;i<s->deg[j];++i) {
            int e=s->inc[j][i],v=B-(e==t?k:h);
            if(v>b->lo[e])b->lo[e]=v;
            if(b->lo[e]>b->hi[e])return 0;
        }
    }
    for(int j=0;j<s->nsq;++j) {
        const int *q=s->square[j];
        int spare=3*S;
        for(int i=0;i<4;++i)spare-=a->floor[b->hi[q[i]]];
        if(spare<0)return 0;
        for(int i=0;i<4;++i) {
            int e=q[i],v=spare+a->floor[b->hi[e]];
            if(a->floor[b->lo[e]]>v) {
                int l=b->lo[e],r=b->hi[e];
                while(l<r) {
                    int m=(l+r)/2;
                    if(a->floor[m]>v)l=m+1;else r=m;
                }
                /* l is the first feasible grid endpoint. Keep the
                   entire preceding cell for continuous angles. */
                b->lo[e]=l-1;
            }
        }
    }
    return !gd_refine(a) || gd_star_tight(a,s,b);
}
/* For a pair of incident edges the two angular indices sum to at
   least B-1 on the complementary grid cells. Price the two losses
   in ratio D:j. The support maximum is convex in this ratio, so
   interpolation of the two adjacent upper bounds is safe. */
enum { GD_RATIO=8 };
static int64_t gd_joint_loss(const GdData *d,int x,int y,int u,int v){
    const int B=d->scale;
    if(!u || !v || x+y>=B)return 0;
    if(u<v){int t=u;u=v;v=t;t=x;x=y;y=t;}
    const int *q=d->joint+((B+1)*x+y)*(GD_RATIO+1);
    int j=(v*GD_RATIO)/u,r=v*GD_RATIO-j*u;
    int64_t cap=(int64_t)(u-r)*q[j];
    if(r)cap+=(int64_t)r*q[j+1];
    return (int64_t)d->val[x]*u+(int64_t)d->val[y]*v-d5f_ce(cap,GD_RATIO);
}
static int *gd_joint_table(const GdData *d){
    const int B=d->scale;
    int *a=(int *)calloc((size_t)(B+1)*(B+1)*(GD_RATIO+1),sizeof *a);
    if(!a)return NULL;
    for(int i=0;i<B;i++){
        int best[GD_RATIO+1]={0};
        for(int j=B-1-i;j>=0;j--){
            int *q=a+((B+1)*i+j)*(GD_RATIO+1);
            for(int r=0;r<=GD_RATIO;r++){
                int s=d->val[B-1-j]*GD_RATIO+d->val[j]*r;
                if(s>best[r])best[r]=s;
                q[r]=best[r];
            }
        }
    }
    return a;
}
/* Subtract an angular loss certified on every closed grid cell.
   For each incident edge let y be its actual depth and A the
   lower depth after the first cell. One endpoint can charge
     1024 p max(0,A-y)
   against w_i w_j times the loss in the kernel bound. For any
   c >= 0 this is at least 1024 (c(A-y)-(c-p)_+(A-L)).
   The Schur inequality pays all c y on a star at once. */
static int64_t gd_star_loss(const GdData *d,const GdShape *s,const GdBox *b,const int *w) {
    int p[GD_E],A[GD_E],L[GD_E],S=d5f_scale;
    for(int e=0;e<s->m;++e) {
        int l=b->lo[e],h=b->hi[e];
        A[e]=d->floor[l<h?l+1:l];L[e]=d->floor[h];
        int slope=d->slope[l*(d->scale+1)+h];
        p[e]=(int)(((int64_t)w[s->x[e]]*w[s->y[e]]*slope)>>20);
    }
    int64_t reduction=0;
    for(int i=0;i<s->n;++i) {
        int m=s->deg[i],r=0,c[5]={0};
        const int *v=s->inc[i];
        for(int j=0;j<m;++j)r+=p[v[j]];
        if(!r)continue;
        r=(3*r+3)/4;
        int sum=0;
        for(int pass=0;pass<3;++pass)for(int j=0;j<m;++j) {
            int e=v[j];
            sum-=c[j];
            int high=(int)((int64_t)r*A[e]/S)-sum/2;
            int low=(int)((int64_t)r*L[e]/S)-sum/2;
            int y=p[e]>high?high:p[e]<low?low:p[e];
            c[j]=y>0?y:0;
            sum+=c[j];
        }
        int64_t earn=0,pay=(int64_t)sum*sum;
        for(int j=0;j<m;++j) {
            int e=v[j];
            pay+=(int64_t)c[j]*c[j];
            earn+=(int64_t)c[j]*A[e];
            if(c[j]>p[e])earn-=(int64_t)(c[j]-p[e])*(A[e]-L[e]);
        }
        int64_t gain=1024*(earn-d5f_ce((pay+2LL*r*r)*S,4*r));
        if(d->joint && w[i]){
            for(int j=0;j<m;j++)for(int k=0;k<j;k++){
                int x=v[j],y=v[k];
                int u=w[s->x[x]+s->y[x]-i],t=w[s->x[y]+s->y[y]-i];
                int64_t z=w[i]*gd_joint_loss(d,b->lo[x],b->lo[y],u,t);
                if(z>gain)gain=z;
            }
        }
        if(gain>0)reduction+=gain;
    }
    return reduction;
}
/* A nearly antipodal pair can exchange weight with little effect
   on its combined size. Update both endpoints in one step. These
   are only proposals, checked by the original integer ratio test. */
static void gd_pair_weights(const GdShape *s,const int *cost,int *w,int W) {
    const int64_t S=d5f_scale;
    for(int e=0;e<s->m;++e) {
        int i=s->x[e],j=s->y[e];
        int64_t u=cost[e];
        if(2*u<S)continue;
        int64_t x=W*S,y=W*S;
        for(int t=0;t<s->deg[i];++t) {
            int f=s->inc[i][t];
            if(f!=e)x-=(int64_t)cost[f]*w[s->x[f]+s->y[f]-i];
        }
        for(int t=0;t<s->deg[j];++t) {
            int f=s->inc[j][t];
            if(f!=e)y-=(int64_t)cost[f]*w[s->x[f]+s->y[f]-j];
        }
        d5f_pair_step(&w[i],&w[j],x,y,u,W);
    }
}
/* Keep the unscaled norm in its exact 32-bit range. Weights in
   both uses are at most 2048 and there are at most eleven of them. */
static int gd_norm2(const int *w,int n) {
    int q=0;
    for(int j=0;j<n;j++)q+=w[j]*w[j];
    return q;
}
/* Coordinate updates propose weights. Only the ratio check decides. */
static int gd_gain(const GdData *a,const GdShape *s,const GdBox *b,int *axis,int id) {
    const int S=d5f_scale,W=1024,n=s->n;
    int w[GD_N],cost[GD_E];
    for(int i=0;i<n;++i)w[i]=W;
    for(int e=0;e<s->m;++e)cost[e]=a->val[b->lo[e]];
    if(a->rest && gd_extend(s,a->rest+id,cost))return 1;
    for(int it=0;it<5;++it) {
        int64_t tot=0,norm=gd_norm2(w,n),q=(int64_t)S*norm;
        for(int i=0;i<n;++i)tot+=w[i];
        /* A truncated diagonal reduction must never certify a box. */
        if(n*norm<tot*tot || norm>n*W*W || (!it && norm!=n*W*W))return -1;
        for(int e=0;e<s->m;++e)q+=2LL*cost[e]*w[s->x[e]]*w[s->y[e]];
        int64_t threshold=1000LL*S*tot*tot/a->goal;
        if(tot && threshold>=q)return 1;
        if(it==3 && tot && threshold+gd_star_loss(a,s,b,w)>=q)return 1;
        for(int j=0;j<n;++j) {
            int i=(2*j+it)%n,v=0;
            for(int k=0;k<s->deg[i];++k) {
                int e=s->inc[i][k];
                v+=cost[e]*w[s->x[e]+s->y[e]-i];
            }
            w[i]=v>=W*S?0:W-v/S;
        }
        if((it==1 || it==2) && gd_refine(a))gd_pair_weights(s,cost,w,W);
    }
    int best=0;
    *axis=-1;
    for(int e=0;e<s->m;++e)if(b->hi[e]-b->lo[e]>=2) {
        int gap=cost[e]-a->val[b->hi[e]];
        int value=(1+gap)*(128+w[s->x[e]]*w[s->y[e]]/2048);
        if(value>best){best=value;*axis=e;}
    }
    return 0;
}
/* Nonnegative separating vector for a principal submatrix. The row
   bound uses +1/2 on every compatible product. */
static int gd_empty(const GdData *a,const GdShape *s,const GdBox *b) {
    const int S=d5f_scale,n=s->n;
    int w[GD_N],c[GD_E],sum=n*256;
    for(int i=0;i<n;++i)w[i]=256;
    for(int e=0;e<s->m;++e)c[e]=S/2+a->floor[b->hi[e]];
    for(int pass=0;pass<3;++pass) {
        for(int j=0;j<n;++j) {
            int i=(2*j+pass)%n;
            sum-=w[i];
            int v=-sum*(S/2);
            for(int k=0;k<s->deg[i];++k) {
                int e=s->inc[i][k];
                v+=c[e]*w[s->x[e]+s->y[e]-i];
            }
            w[i]=v<=0?0:v>=2048*S?2048:v/S;
            sum+=w[i];
        }
        int64_t norm=gd_norm2(w,n);
        if(n*norm<(int64_t)sum*sum || norm>n*2048*2048)return -1;
        int64_t q=(int64_t)(S/2)*(sum*sum+norm);
        for(int e=0;e<s->m;++e)q-=2LL*c[e]*w[s->x[e]]*w[s->y[e]];
        if(q<0)return 1;
    }
    return 0;
}
/* Retain only the rows needed to evaluate a separating PSD form
   on this particular graph. Omit the cycle-specific orbit reductions. */
static int gd_excludes(const GdRun *a,const GdShape *s,GdBox *b,int k) {
    const GdCut *c=&a->cuts[k];
    int64_t score=c->base;
    for(int j=0;j<s->m;++j) {
        int64_t u=c->weight[j];
        score-=u*(u<0?a->data->ceil[b->lo[j]]:a->data->floor[b->hi[j]]);
    }
    if(score<0)return 1;
    if(k==a->last || k==(a->pos+47)%48)for(int j=0;j<s->m;++j) {
        int64_t u=c->weight[j];
        if(u<=0)continue;
        int l=b->lo[j],r=b->hi[j],base=a->data->floor[r];
        if(u*(a->data->floor[l]-base)<=score)continue;
        while(l<r) {
            int mid=(l+r)/2;
            if(u*(a->data->floor[mid]-base)>score)l=mid+1;else r=mid;
        }
        /* Only the endpoint l-1 was proved infeasible. */
        b->lo[j]=l-1;
    }
    return 0;
}
static int gd_cache(GdRun *a,const GdShape *s,GdBox *b) {
    if(!a->nc)return 0;
    if(gd_excludes(a,s,b,a->last))return 1;
    for(int k=0;k<a->nc;++k)if(k!=a->last && gd_excludes(a,s,b,k)) {
        a->last=k;return 1;
    }
    return 0;
}
static int gd_cert(GdRun *a,const GdShape *s,const GdBox *b,int it) {
    int L[11][11],H[11][11],S=d5f_scale;
    const GdData *d=a->data;
    for(int i=0;i<s->n;++i)for(int j=0;j<s->n;++j) {
        int e=s->edge[i][j]-1;
        L[i][j]=e<0?-S/2:-d->ceil[b->lo[e]];
        H[i][j]=e<0?S/2:-d->floor[b->hi[e]];
    }
    D5fCycleCover *c=&a->cert;
    c->n=s->n;c->nfixed=0;c->dynPos=0;c->natoms=0;
    c->coslo=(int *)d->floor;c->coshi=(int *)d->ceil;
    if(!d5f_gram_cert(c,b->lo,b->hi,L,H,it))return 0;
    if(!c->natoms)return 1;
    const int64_t (*M)[11]=c->M[0];
    GdCut *z=&a->cuts[a->pos];
    z->base=0;
    for(int i=0;i<s->n;++i) {
        z->base+=M[i][i];
        for(int j=0;j<i;++j) {
            int e=s->edge[i][j]-1;
            if(e>=0)z->weight[e]=2*M[i][j];
            else z->base+=M[i][j]<0?-M[i][j]:M[i][j];
        }
    }
    z->base*=S;a->last=a->pos;
    a->pos=(a->pos+1)%48;
    if(a->nc<48)++a->nc;
    return 1;
}
/* Among h vertices spanning exactly one edge, h-2 singleton
   weights and two equal weights 1/(1+K) attain h-2+2/(1+K).
   Any suffix whose kernel upper bound reaches the goal can be
   omitted. Keep the first passing angular endpoint itself. */
static int gd_single_edge(const GdData *d,const GdShape *s,GdBox *b) {
    const int S=d5f_scale,h=(s->n+1)/2;
    const int need=d->goal-(h-2)*1000;
    int cap=d->scale;
    while(cap>0 && (int64_t)need*(S+d->val[cap-1])<=2000LL*S)--cap;
    if((int64_t)need*(S+d->val[cap])>2000LL*S)return 0;
    for(unsigned mask=1;mask<(1u<<s->n);++mask) {
        if(bits(mask)!=h)continue;
        int e=-1;
        for(int j=0;j<s->m;++j) {
            if(!(mask&(1u<<s->x[j])) || !(mask&(1u<<s->y[j])))continue;
            if(e>=0){e=-2;break;}
            e=j;
        }
        if(e<0)continue;
        if(cap<b->lo[e])return 1;
        if(cap<b->hi[e])b->hi[e]=cap;
    }
    return 0;
}
static int gd_branch(GdRun *a,const GdShape *s,int id,GdBox *b,int depth) {
    if(++a->seen[id]>a->data->limit){a->bad[id]=2;return 0;}
    if(depth==(a->data->root[id]?1:0) && gd_refine(a->data) &&
       gd_single_edge(a->data,s,b))return 1;
    if(!gd_tight(a->data,s,b) || (!a->data->list->path && gd_cache(a,s,b)))return 1;
    int e=-1;
    if(!depth && a->data->root[id]) {
        e=a->data->root[id]-1;
        if(e<0 || e>=s->m || b->hi[e]-b->lo[e]<2)return 0;
    } else {
        int gain=gd_gain(a->data,s,b,&e,id);
        if(gain<0)return 0;
        if(gain){++a->leaf[id];return 1;}
        /* Shortened edges need not have a joint Gram representation. */
        int empty=a->data->list->path?0:gd_empty(a->data,s,b);
        if(empty<0)return 0;
        if(empty)return 1;
    }
    if(!a->data->list->path && (e<0 || (depth>=12 && !(a->seen[id]%192)))) {
        if(gd_cert(a,s,b,e<0?600:18)){++a->psd[id];return 1;}
    }
    if(e<0){a->bad[id]=1;a->example[id]=*b;return 0;}
    int mid=(b->lo[e]+b->hi[e])/2;
    GdBox l=*b;l.hi[e]=mid;b->lo[e]=mid;
    if(depth<GD_BITS && (1<<depth)<a->data->parts){
        /* On the prefix path the node counter is depth+1, so
           no periodic PSD calls occur before the split. Each
           tree split is common to all tasks with this prefix. The
           lower and upper children both retain the split endpoint. */
        return gd_branch(a,s,id,((a->prefix>>depth)&1)?b:&l,depth+1);
    }
    return gd_branch(a,s,id,&l,depth+1) && gd_branch(a,s,id,b,depth+1);
}
static int gd_range(GdRun *a,int lo,int hi,void *pool) {
    while(lo<hi) {
#if D5F_HAS_THREADS
        if(pool && hi-lo>1 && d5f_g_ws_should(pool)) {
            int point=lo+(hi-lo)/2;
            if(d5f_g_ws_push(pool,1,&point,&hi)){hi=point;continue;}
        }
#else
        (void)pool;
#endif
        int task=lo++,size=a->data->list->size,id=task%size;
        a->prefix=task/size;
        if(a->prefix>=a->data->parts)return -1;
        a->nc=a->pos=a->last=0;
        if(a->data->selected && id+1!=a->data->selected)continue;
        GdShape s={0};GdBox b={0};
        if(!gd_shape(&s,a->data->n,&a->data->list->g[id]))return -1;
        for(int j=0;j<s.m;++j)b.hi[j]=a->data->scale;
        int64_t prior=a->seen[id];
        int err=a->bad[id];
        a->seen[id]=0;a->bad[id]=0;
        if(!gd_branch(a,&s,id,&b,0) && !a->bad[id])return -1;
        if(!a->seen[id] || (!a->bad[id] && a->data->root[id] &&
           a->seen[id]<(a->data->parts>1?2:3)))return -1;
        if(a->data->parts>1){
            if(id>=170 || a->prefix>=GD_PARTS)return -1;
            a->mask[id][a->prefix/64]|=UINT64_C(1)<<(a->prefix%64);
            if(a->bad[id])printf("ODD pending id=%d prefix=%d reason=%d\n",id+1,a->prefix,a->bad[id]);
        }else printf("ODD checked id=%d edges=%d reason=%d nodes=%lld\n",id+1,s.m,a->bad[id],(long long)a->seen[id]);
        a->seen[id]+=prior;
        if(!a->bad[id])a->bad[id]=err;
        ++a->done[id];
        if(a->data->parts==1 || a->bad[id])fflush(stdout);
    }
    return 1;
}
#if D5F_HAS_THREADS
static void *gd_alloc(const void *p) {
    GdRun *a=(GdRun *)calloc(1,sizeof *a);
    if(a)a->data=((const GdRun *)p)->data;
    return a;
}
static void gd_merge(void *dst,void *worker,int rc) {
    GdRun *a=(GdRun *)dst,*b=(GdRun *)worker;
    if(rc==1)for(int j=0;j<a->data->list->size;++j)if(b->done[j]) {
        a->done[j]+=b->done[j];
        if(b->bad[j]){a->bad[j]=b->bad[j];a->example[j]=b->example[j];}
        a->seen[j]+=b->seen[j];a->leaf[j]+=b->leaf[j];a->psd[j]+=b->psd[j];
        if(a->data->parts>1)for(int k=0;k<a->data->parts/64;k++)a->mask[j][k]|=b->mask[j][k];
    }
    free(b);
}
static int gd_worker(void *p,const int *lo,const int *hi,void *pool) {
    return gd_range((GdRun *)p,lo[0],hi[0],pool);
}
#endif
static int gd_verify(GdRun *a,const GdList *graphs,int n,int goal,int B,int limit,int which) {
    GdData data={0};GdData *d=&data;
    d->n=n;d->scale=B;d->goal=goal;d->limit=limit;
    d->selected=which;d->list=graphs;
    if(which>graphs->size || B<4 || B>GD_SCALE || goal<1000 || goal>(n==11?6000:5000))return 1;
    for(int i=0;i<=B;++i) {
        d->floor[i]=(int)d5f_mx(d5f_scale/2,d5f_coslo(i,3*B));
        d->ceil[i]=(int)d5f_mn(d5f_scale,d5f_downcos(i,3*B));
        if(d->floor[i]>d->ceil[i] || (i && d->floor[i]>d->floor[i-1]))return 1;
        d->val[i]=g_kernel[1][d->ceil[i]];
        if(d->val[i]<0 || d->val[i]>d5f_scale || (i && d->val[i]>d->val[i-1]))return 1;
    }
    if(d->val[0]!=d5f_scale || d->ceil[0]!=d5f_scale ||
       d->floor[B]!=d5f_scale/2)return 1;
    int *slopes=(int *)calloc((size_t)(B+1)*(B+1),sizeof *slopes);
    if(!slopes)return 1;
    for(int i=0;i<B;++i) {
        int slope=8192;
        for(int j=i+1;j<=B;++j) {
            int den=d->floor[i+1]-d->floor[j];
            if(den>0) {
                int rate=1024*(d->val[i]-d->val[j-1])/den;
                if(rate<slope)slope=rate;
            }
            slopes[i*(B+1)+j]=slope;
        }
    }
    d->slope=slopes;
    /* Derive the first split for the archived covers on the caller.
       Workers must visit both halves before reporting closure. */
    if(!graphs->path && ((n==9 && goal>=4594 && B==512) || (n==7 && goal>=3872 && B==1024))) {
        for(int id=0;id<graphs->size;++id) {
            if(which && which!=id+1)continue;
            GdShape s={0};GdBox b={0};int e=-1;
            if(!gd_shape(&s,n,&graphs->g[id])){free(slopes);return 1;}
            for(int j=0;j<s.m;++j)b.hi[j]=B;
            int live=gd_tight(d,&s,&b);
            int covered=live?gd_gain(d,&s,&b,&e,id):0;
            if(!live || covered || e<0 || e>=s.m) {
                printf("ODD invalid initial split order=%d id=%d live=%d covered=%d axis=%d edges=%d range=%d,%d values=%d,%d\n",
                    n,id+1,live,covered,e,s.m,b.lo[0],b.hi[0],d->val[0],d->val[B]);
                free(slopes);return 1;
            }
            d->root[id]=1+e;
        }
    }
    int ear=graphs->size==5;
    int seven=n==7 && ear && (goal>3925 || graphs->path);
    int extend=graphs->path || seven || n==11 || (n==9 && goal>4750 && (goal<4796 || ear));
    d->parts=(graphs->path || seven || (n==9 && goal>4750 && B==512) || n==11)?1024:1;
    if(!graphs->path && n==9 && B==512 && goal>4770 && goal<4796)d->parts=GD_PARTS;
    if(d->parts>1 && graphs->size!=(ear?5:170)){free(slopes);return 1;}
    int tasks=graphs->size*d->parts;
    if(d->parts>1){
        printf("ODD partition graphs=%d prefixes=%d tasks=%d\n",graphs->size,d->parts,tasks);
        fflush(stdout);
    }
    int *joint=NULL;
    if(extend){
        joint=gd_joint_table(d);
        if(!joint){free(slopes);return 1;}
        d->joint=joint;
    }
    GdRest *rest=NULL;
    if(extend && !graphs->path){
        rest=(GdRest *)calloc((size_t)graphs->size,sizeof *rest);
        if(!rest){free(joint);free(slopes);return 1;}
        for(int k=0;k<graphs->size;k++)if(!gd_rest(&graphs->g[k],n,goal,ear,rest+k)){
            free(rest);free(joint);free(slopes);return 1;
        }
        d->rest=rest;
    }
    a->data=d;
    int rc=0;
#if D5F_HAS_THREADS
    if(!which && d5f_g_ws_exec && d5f_g_ws_should && d5f_g_ws_push)
        rc=d5f_g_ws_exec(1,tasks,a,&a->threads,gd_worker,gd_alloc,gd_merge);
    else
#endif
    {rc=gd_range(a,0,tasks,NULL);a->threads=1;}
    free(rest);free(joint);free(slopes);
    a->data=NULL;
    if(rc!=1)return 1;
    int count=0,pending=0;int64_t seen=0,psd=0,leaf=0;
    for(int j=0;j<graphs->size;++j) {
        if(which && which!=j+1)continue;
        if(a->done[j]!=d->parts || !a->seen[j])return 1;
        if(d->parts>1){
            /* The bitset proves coverage, the count proves uniqueness. */
            for(int k=0;k<d->parts/64;k++)if(a->mask[j][k]!=UINT64_MAX)return 1;
            if(a->seen[j]>d->limit)a->bad[j]=2;
            printf("ODD checked id=%d edges=%d reason=%d nodes=%lld prefixes=%d\n",
                j+1,graphs->g[j].m,a->bad[j],(long long)a->seen[j],a->done[j]);
        }
        /* For the published odd covers every root has to split. A
           collapsed worker result cannot serve as a certificate. */
        if(!a->bad[j] && d->root[j] && a->seen[j]<3) {
            printf("ODD unexpected root acceptance order=%d id=%d\n",n,j+1);
            return 1;
        }
        ++count;seen+=a->seen[j];psd+=a->psd[j];leaf+=a->leaf[j];
        if(a->bad[j]) {
            GdShape s={0};if(!gd_shape(&s,n,&graphs->g[j]))return 1;
            ++pending;
            printf("ODD open id=%d edges=%d reason=%d visited=%lld",j+1,s.m,a->bad[j],(long long)a->seen[j]);
            for(int e=0;e<s.m;++e)printf(" %d%d:%d",s.x[e],s.y[e],a->example[j].lo[e]);
            putchar('\n');
        }
    }
    printf("ODD summary order=%d goal=%d grid=%d tested=%d open=%d visited=%lld weights=%lld psd=%lld threads=%d\n",
           n,goal,B,count,pending,(long long)seen,(long long)leaf,(long long)psd,a->threads);
    if(graphs->path && !which && !pending){
        if(psd || graphs->size!=5 || count!=5)return 1;
        if(n==11 && goal==5736 && B==512 &&
           (seen!=112469390 || leaf!=56197069))return 1;
    }
    if(!which && !pending && !graphs->path) {
        /* Exact counts are regression guards in addition to the cover.
           The 3925 run is restricted to the five noncycle types. */
        static const struct {int order,goal,grid,size;int64_t nodes,weights,psd;} archive[]={
            {7,3790,512,6,697466,343503,87},
            {7,3872,1024,6,24687544,12238315,672},
            {7,3925,1024,5,9958183,4903797,516},
            {7,3950,1024,5,30995534,13803056,4176},
            {7,3960,1024,5,64067946,28505654,4855},
            {7,3963,1024,5,93461716,41780342,5056},
            {9,4594,512,170,297527002,145071896,36624},
            {9,4637,512,170,599973260,292419653,69039},
            {9,4680,512,170,1275051748,621141660,131627},
            {9,4720,512,170,820308456,399643593,79873},
            {9,4750,512,170,1525566808,743274345,133901},
            {9,4770,512,170,2407575856LL,1178115554,478328},
            {9,4785,512,170,4121945586LL,2013333638,1311031},
            {11,5630,256,5,773190,362903,20},
            {11,5760,512,5,77175158,38251374,1023},
            {11,5790,512,5,625468162,309796602,2894}
        };
        for(size_t j=0;j<sizeof archive/sizeof *archive;j++) {
            if(n!=archive[j].order || goal!=archive[j].goal ||
               B!=archive[j].grid || count!=archive[j].size)continue;
            /* At 3925 the older --gram-43 path filters the general
               graph list. Direct ear generation labels the five
               isomorphic classes differently and changes split ties. */
            int ring7=graphs->from_ring && n==7 && goal==3925;
            int64_t want_nodes=ring7?8129749:archive[j].nodes;
            int64_t want_leaf=ring7?3673658:archive[j].weights;
            int64_t want_psd=ring7?331:archive[j].psd;
            if(seen!=want_nodes || leaf!=want_leaf || psd!=want_psd) {
                puts("ODD cover differs from archived replay");
                return 1;
            }
        }
    }
    return ferror(stdout)||fflush(stdout)?1:pending?3:0;
}
/* A shortest nice odd cycle with exactly two vertices left over.
   Generate the cycle, then every possible independent neighborhood
   of each added vertex. The last must meet the first. */
static int gd_shorter(const GdGraph *g,int n,int k,unsigned mask,int i,int first,int len){
    if(len>=5 && (len&1) && (g->row[i]&(1u<<first)) && gd_perfect(g,mask))return 1;
    if(len+1>=k)return 0;
    for(int j=first+1;j<n;j++)if(mask&g->row[i]&(1u<<j)){
        if(gd_shorter(g,n,k,mask^(1u<<j),j,first,len+1))return 1;
    }
    return 0;
}
static int gd_has_shorter(const GdGraph *g,int n,int k){
    for(int i=0;i<n;i++)if(gd_shorter(g,n,k,((1u<<n)-1)^(1u<<i),i,i,1))return 1;
    return 0;
}
static int gd_ears(GdList *out,int n) {
    if(n!=7 && n!=9 && n!=11)return 0;
    int k=n-2;
    GdGraph ring={0};
    for(int i=0;i<k;i++){
        ring.row[i]=(1u<<((i+1)%k))|(1u<<((i+k-1)%k));
        ring.degree[i]=2;
    }
    ring.m=k;
    GdList *tmp=(GdList *)calloc(1,sizeof *tmp);
    if(!tmp)return 0;
    int ok=1;
    for(unsigned a=1;ok && a<(1u<<k);a++){
        tmp->size=0;
        /* Reserve one edge only at the new vertex. A pentagon
           vertex starts at degree two and is allowed to reach three. */
        if(bits(a)>n/2-1)continue;
        ok=gd_add(tmp,&ring,k,a,n/2);
        if(!tmp->size)continue;
        for(unsigned b=1;ok && b<(1u<<k);b++)
            ok=gd_add(out,&tmp->g[0],k+1,b|(1u<<k),n/2);
    }
    free(tmp);
    if(!ok)return 0;
    int count=0;
    for(int i=0;i<out->size;i++){
        GdGraph *g=&out->g[i];
        if(gd_has_shorter(g,n,k))continue;
        if(!gd_critical(g,n))return 0;
        out->g[count++]=*g;
    }
    printf("EAR order=%d candidates=%d shortest=%d classes=%d\n",n,out->size,k,count);
    if(count!=5 || out->size!=(n==7?5:n==9?21:90))return 0;
    out->size=count;out->from_ring=1;
    return 1;
}
static int gd_ear_run(int n,int goal,int B,int limit,int which,int path){
    GdList *list=(GdList *)calloc(1,sizeof *list);
    GdRun *a=(GdRun *)calloc(1,sizeof *a);
    int rc=1;
    if(list && a && g_ring_init() && gd_ears(list,n)){
        list->path=path;
        if(path)puts("PATH stars=1 squares=1 pentagons=0 gram=0");
        rc=gd_verify(a,list,n,goal,B,limit,which);
    }
    free(a);free(list);return rc;
}
static int gd_run(int n,int goal,int B,int limit,int which) {
    GdList *list=(GdList *)calloc(1,sizeof *list);
    GdRun *a=(GdRun *)calloc(1,sizeof *a);
    int rc=1;
    if(list && a && g_ring_init() && gd_graphs(list,n))rc=gd_verify(a,list,n,goal,B,limit,which);
    free(a);free(list);
    return rc;
}
/* Never use a proposed capacity until its own cover has passed.
   The deletion count is evaluated twice: before exchange, then
   for a representative with no excess of isolated vertices. */
typedef struct {
    int seen[42],left[42],gap[42],raw[42],pmax[42],rawmax,max;
} GdDefect;
static int gd_check_cut(GbTable *b,int cut,int ones,int r) {
    GdDefect *a=(GdDefect *)b->context;
    int gap=0,d=ones+r-cut;
    if(!gb_gap(b,ones,r,NULL,&gap))return 0;
    if(gap<=0) {
        ++a->raw[d];
        if(d>a->rawmax)a->rawmax=d;
    }
    if(ones>cut)return 1;
    if(!a->seen[d]++ || gap<a->gap[d])a->gap[d]=gap;
    if(gap<=0) {
        ++a->left[d];
        if(d>a->max)a->max=d;
        if(a->pmax[d]<ones)a->pmax[d]=ones;
        if(d>=5) {
            printf("DEFECT open d=%d cut=%d ones=%d gap=%d orders",d,cut,ones,gap);
            for(int j=0;j<r;++j)printf(" %d",b->order[j]);
            putchar('\n');
        }
    }
    return 1;
}
static int ge_blocks(GyLedger *ledger);
static int gd_ledger(GyLedger *a,int blocks) {
    if(!gb_init(a) || !gb_proof(a,0) || !g_ring_init() || a->budget[1]!=g_budget[1])return 1;
    UtTables u={0};D5fPair3Ctx ctx={0};int z[42]={0};
    int ok=d5p3_init(&ctx,z) && ut_chord(&u,&ctx,1,5,1024,2977,g_kernel[1]);
    d5p3_free(&ctx);
    if(!ok || u.extra[1][5]<297700)return 1;
    a->cycle[1][5]=u.extra[1][5];
    if(blocks) {
        int rc=ge_blocks(a);
        if(rc)return rc;
    }
    const int target[2]={3790,4594};
    for(int i=blocks?1:0;i<2;++i) {
        int order=7+2*i;
        int check=gd_run(order,target[i],512,1000000000,0);
        if(check)return check;
        if(a->budget[1]!=g_budget[1])return 1;
        a->divided[1][order][1]=(int)d5f_mx(a->divided[1][order][1],target[i]*100);
    }
    GdDefect res={0};GbTable b={0};b.visit=gd_check_cut;b.a=a;b.context=&res;
    if(!gb_walk(&b) || !res.max || !res.rawmax)return 1;
    for(int d=1;d<=41;d+=2)if(res.seen[d] || res.raw[d]) {
        printf("DEFECT d=%d raw_open=%d representative=%d open=%d min_gap=%d/100000 max_antipodal_pairs=%d\n",
               d,res.raw[d],res.seen[d],res.left[d],res.gap[d],res.pmax[d]);
    }
    printf("DEFECT unrestricted_matching=%d representative_matching=%d verified=%d\n",
           (41-res.rawmax)/2,(41-res.max)/2,res.max<=3);
    if(fflush(stdout) || ferror(stdout))return 1;
    return res.max<=3?0:3;
}
