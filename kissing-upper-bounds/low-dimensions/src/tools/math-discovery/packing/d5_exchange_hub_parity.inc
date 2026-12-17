/* Exact finite parity census on connected components with three to five
   branching vertices. Odd multiplicities and length increases by two are
   free. Any even loop or repeated even connection is already impossible. */
enum { D5H_N=96 };
typedef struct {int n;unsigned char a[D5H_N][D5H_N];} D5hGraph;
static int d5h_thread(D5hGraph *g,int a,int b,int length){
    int x=a;for(int j=1;j<=length;++j){int y=j<length?g->n++:b;
        if(x==y||x>=D5H_N||y>=D5H_N||g->a[x][y])return 0;
        g->a[x][y]=g->a[y][x]=1;x=y;}return 1;
}
static int d5h_match(const D5hGraph *g,int i,int *r,unsigned char *used){
    for(int j=0;j<g->n;++j)if(g->a[i][j]&&!used[j]){used[j]=1;
        if(r[j]<0||d5h_match(g,r[j],r,used)){r[j]=i;return 1;}}return 0;
}
static int d5h_direct(const D5hGraph *g){
    int r[D5H_N],p[D5H_N];for(int j=0;j<g->n;++j)r[j]=-1;
    for(int i=0;i<g->n;++i){unsigned char seen[D5H_N]={0};if(!d5h_match(g,i,r,seen))return 0;}
    for(int j=0;j<g->n;++j)p[r[j]]=j;
    /* B is equality in Hall precisely when it is closed in the directed
       graph with i -> j iff vertex i is adjacent to the match of j. */
    for(int rev=0;rev<=1;++rev){int q[D5H_N]={0},end=1;unsigned char found[D5H_N]={1};
        for(int pos=0;pos<end;++pos){int i=q[pos];for(int j=0;j<g->n;++j)
            if(!found[j]&&(rev?g->a[j][p[i]]:g->a[i][p[j]])){found[j]=1;q[end++]=j;}}
        if(end!=g->n)return 0;}return 1;
}
static void d5h_orbit(int h,int level,int *perm,unsigned taken,unsigned e,unsigned o,unsigned char *seen){
    if(level<h){for(int a=0;a<h;++a)if(!(taken&(1u<<a))){perm[level]=a;
        d5h_orbit(h,level+1,perm,taken|(1u<<a),e,o,seen);}return;}
    int k=h*(h-1)/2;unsigned E=0,O=0;
    for(int i=0;i<h;++i){
        if(o&(1u<<(k+i)))O|=1u<<(k+perm[i]);
        for(int j=0;j<i;++j){unsigned src=ei(i,j),dst=ei(perm[i],perm[j]);
            if(e&src)E|=dst;if(o&src)O|=dst;}}
    seen[(E<<(k+h))|O]=1;
}
/* -1 is outside the class (disconnected, or a vertex cannot branch).
   Outcome 0 violates the even forest, 1 violates strict expansion after
   contraction, 2 remains. An arbitrary forest leaf has an odd incidence. */
static int d5h_class(int h,unsigned e,unsigned o,int *verified){
    int k=h*(h-1)/2,deg[5]={0},has[5]={0},par[5],forest=1;unsigned adj[5]={0};
    for(int i=0;i<h;++i)par[i]=i;
    for(int i=0;i<h;++i){if(o&(1u<<(k+i))){has[i]=1;deg[i]+=2;}
        for(int j=0;j<i;++j){unsigned b=ei(i,j);
            if((e|o)&b){adj[i]|=1u<<j;adj[j]|=1u<<i;}
            if(o&b){++deg[i];++deg[j];has[i]=has[j]=1;}
            if(e&b){++deg[i];++deg[j];int u=par[i],v=par[j];
                if(u==v)forest=0;else for(int z=0;z<h;++z)if(par[z]==u)par[z]=v;}}}
    unsigned reach=1;for(int pass=0;pass<h;++pass)for(int i=0;i<h;++i)if(reach&(1u<<i))reach|=adj[i];
    if(reach!=(1u<<h)-1)return -1;
    for(int i=0;i<h;++i)if(deg[i]<3&&!has[i])return -1;
    unsigned row[5]={0},nodes=0;for(int i=0;i<h;++i){int a=par[i];nodes|=1u<<a;
        if(o&(1u<<(k+i)))row[a]|=1u<<a;
        for(int j=0;j<i;++j)if(o&ei(i,j)){int b=par[j];row[a]|=1u<<b;row[b]|=1u<<a;}}
    int good=forest;
    for(unsigned s=nodes;s&&good;s=(s-1)&nodes){unsigned n=0;for(int i=0;i<h;++i)if(s&(1u<<i))n|=row[i];
        if(!(s&n)&&bits(n)<=bits(s))good=0;}
    /* Reconstruct a simple triangle-free representative, raise all hub
       degrees to at least three using positive odd multiplicities, and
       check strict expansion on the full graph independently. */
    D5hGraph g={0};g.n=h;
    for(int i=0;i<h;++i){if((o&(1u<<(k+i)))&&!d5h_thread(&g,i,i,5))return -2;
        for(int j=0;j<i;++j){unsigned b=ei(i,j);if((e&b)&&!d5h_thread(&g,i,j,2))return -2;
            if((o&b)&&!d5h_thread(&g,i,j,3))return -2;}}
    for(int i=0;i<h;++i)while(deg[i]<3){
        if(o&(1u<<(k+i))){if(!d5h_thread(&g,i,i,5))return -2;deg[i]+=2;}
        else{int j=0;while(j<h&&(j==i||!(o&ei(i,j))))++j;if(j==h||!d5h_thread(&g,i,j,3))return -2;
            ++deg[i];++deg[j];}}
    *verified=d5h_direct(&g)==good;return forest?(good?2:1):0;
}
static int d5h_parity(int h){
    if(h<3||h>5)return 2;const int k=h*(h-1)/2;unsigned cap=1u<<(2*k+h);
    unsigned char *seen=(unsigned char *)calloc(cap,1);if(!seen)return 1;
    unsigned counts[3]={0},bad=0;int perm[5];
    for(unsigned key=0;key<cap;++key)if(!seen[key]){unsigned e=key>>(k+h),o=key&((1u<<(k+h))-1);
        d5h_orbit(h,0,perm,0,e,o,seen);int ok=0,c=d5h_class(h,e,o,&ok);
        if(c== -1)continue;if(c<0||c>2){++bad;continue;}++counts[c];if(!ok)++bad;}
    free(seen);
    printf("connected_hubs=%d parity_shapes=%u even_cycle=%u quotient_Hall=%u admissible_by_parity=%u direct_mismatches=%u\n",
           h,counts[0]+counts[1]+counts[2],counts[0],counts[1],counts[2],bad);
    return bad?1:0;
}
