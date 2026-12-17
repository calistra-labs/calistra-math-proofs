/* Continuous certificates attached to Boolean opposite-pair assignments.
   Common ISO C11 arithmetic for generation and independent replay. */
#ifndef D5_ARC_PROOF_H
#define D5_ARC_PROOF_H
#include <stdint.h>
#include <stddef.h>
#include <string.h>
#include "../../../libs/cnc-conic/include/cnc/conic/packing/Dim5CycleTriples.h"

enum {
    DA_N=17, DA_M=44, DA_DEG=8, DA_R=16*DA_N, DA_W=8192, DA_Q=DA_W*DA_W,
    DA_S=1000000, DA_G=65536, DA_END=37838, DA_MISS=DA_END+2, DA_STRONG=17560, DA_EXPOSED=248*(DA_G/1024),
    DA_MAGIC=0x31415243, DA_PAIRS=0x32415243, DA_SUBGRAPHS=0x33415243, DA_CUBES=0x34415243,
    DA_INCIDENT=0x36415243, DA_PARITY=0x35415243, DA_CLASSES=0x43415243, DA_PIECE=0x50415243, DA_SQUARE=0x51415243,
    DA_STAR=0x52415243, DA_PACKED=0x53415243,
    DA_QUADS=(DA_N/2)*(DA_N/2-1)/2, DA_ODD=48, DA_OPT=60, DA_SYM=512
};
typedef int64_t DaInt;
typedef struct {
    int n,k,mask,m,loose;
    uint64_t may_drop,exposed;
    int nodd;
    uint32_t odd[DA_ODD];
    int u[DA_M],v[DA_M],d[DA_N],inc[DA_N][DA_DEG],id[DA_N][DA_N];
} DaGraph;
typedef struct {int a;uint32_t edges;int tail;} DaGuard;
typedef struct {int lo[DA_M],hi[DA_M];} DaCell;
typedef struct {int a,b,x,y;} DaSquare;
typedef struct {int n,nq; DaGuard g[DA_R]; DaSquare square[DA_QUADS];} DaLinks;
typedef struct {
    int w[DA_N],r[DA_N*(DA_N+1)/2],z[DA_N],v[DA_R][2];
    int r3[DA_N*(DA_N+1)/2],angle[DA_ODD],square[DA_QUADS];
    int conditional,alpha[DA_N],lambda[DA_N],blossom;
} DaWitness;
typedef struct {
    int t[9];
    int compatible_j,compatible_p3; /* indices 0 through 500 */
} DaPoint;
typedef struct {DaInt a[9];} DaCoeff;

static inline int da_pos(int i,int j) {
    return i<j?j*(j+1)/2+i:i*(i+1)/2+j;
}
static inline int da_edge(DaGraph *g,int i,int j) {
    if(i==j || i<0 || j<0 || i>=g->n || j>=g->n || g->id[i][j] ||
       g->d[i]>=DA_DEG || g->d[j]>=DA_DEG || g->m>=DA_M)return 0;
    int a=g->m++;
    g->u[a]=i;g->v[a]=j;
    g->id[i][j]=g->id[j][i]=a+1;
    g->inc[i][g->d[i]++]=a;g->inc[j][g->d[j]++]=a;
    return 1;
}
/* Extra slots let the producer find short nice cycles in a candidate
   before admitting it to the (narrower) angular certificate format. */
static inline int da_admissible(const DaGraph *g) {
    if(g->m>30)return 0;
    /* The thirteen-point indices may have degree six. */
    int limit=g->n==13&&g->loose>=3?6:5;
    for(int i=0;i<g->n;i++)if(g->d[i]>limit)return 0;
    return 1;
}
static inline int da_colour(const DaGraph *g,int i,int j) {
    int a=g->id[i][j];
    return !a?0:((g->may_drop>>(a-1))&1u)?2:1;
}
static inline int da_ring(DaGraph *g,int k) {
    if(k<5 || !(k&1) || k>DA_N)return 0;
    memset(g,0,sizeof *g);g->n=g->k=g->mask=k;
    for(int i=0;i<k;i++)if(!da_edge(g,i,(i+1)%k))return 0;
    return 1;
}
/* A random hyperplane puts an odd number of these mandatory
   edges on the same side. Expectation gives sum theta/pi >= 1. */
static inline int da_odd(const DaGraph *g,uint32_t mask) {
    if(!da_admissible(g) || (mask>>g->m) || (mask&g->may_drop))return 0;
    uint32_t ends=0;int parity=0;
    for(int i=0;i<g->m;i++)if((mask>>i)&1u){
        ends^=(1u<<g->u[i])|(1u<<g->v[i]);
        parity^=1;
    }
    return !ends && parity;
}
static inline int da_angles(const DaGraph *g){return g->nodd?g->nodd:1;}
static inline int da_on_angle(const DaGraph *g,int a,int edge){
    return g->nodd?(int)((g->odd[a]>>edge)&1u):edge<g->k;
}
/* For any odd Eulerian support, all cycles pay their length / 6.
   At least one simple odd cycle pays an additional winding cost.
   See D5AdaptiveMatching.md for the spectral gap and star arguments. */
static inline int da_excess(int k){
    static const int extra[]={166666,166666,166666,46000,46000,39000,29000,19000,7800};
    return extra[k>17?8:k/2];
}
/* x is in [0,1.35] in units of 1e-8. Return an outward
   bound for cos(x) by alternating Taylor sums of degree 6 or 8. */
static inline DaInt da_cos_bound(DaInt x,int upper){
    const DaInt s=100000000;
    DaInt lo=s,hi=s,z=x*x/s,w=d5b_up(x*x,s),v=s;
    for(int j=1;j<=3+upper;j++){
        DaInt den=(2*j)*(2*j-1)*s;
        lo=lo*z/den;hi=d5b_up(hi*w,den);
        if(j%2)v-=upper?lo:hi;
        else v+=upper?hi:lo;
    }
    return v;
}
static inline int da_excess_ok(int k,int extra){
    const DaInt s=100000000;
    if(k<7 || !(k&1) || k>17 || extra<0 || extra>166666)return 0;
    DaInt a=da_cos_bound(3*333*s/(106*k),1);
    DaInt b=da_cos_bound(d5b_up(355*s,113*k),0);
    DaInt r=d5b_up((DaInt)extra*35500,113);
    DaInt low=86602540*(s-d5b_up(r*r,2*s))/s-d5b_up(r,2*k);
    return a>0 && a<b && b<s && low*(a+b)>3*s*s/4+a*b;
}
static inline int da_angle_table_ok(void){
    if(DA_N!=17 || da_excess(5)>DA_S/6)return 0;
    for(int k=7;k<=DA_N;k+=2)
        if(da_excess(k)>da_excess(k-2) || !da_excess_ok(k,da_excess(k)))return 0;
    /* cos(.209 pi)^2 > 5/8. */
    const DaInt s=100000000;
    DaInt c=da_cos_bound(d5b_up(209*355*s,113000),0);
    return c>0 && 8*c*c>5*s*s;
}
static inline int da_angle_mass(const DaGraph *g,int l){
    int deg[DA_N]={0},edges=0,bonus=0;
    for(int i=0;i<g->m;i++)if(da_on_angle(g,l,i)){
        ++edges;++deg[g->u[i]];++deg[g->v[i]];
    }
    /* For degree >=4, average the four-neighbor inequalities.
       The excess over 1/6 is > .042 per incidence. Count each
       edge twice, then take the better of two independent bounds. */
    for(int i=0;i<g->n;i++)if(deg[i]>=4)bonus+=21000*deg[i];
    if(bonus<da_excess(edges))bonus=da_excess(edges);
    int v=edges*DA_S/6+bonus;
    return v<DA_S?DA_S:v;
}
static inline int da_cubic(const DaGraph *g){return g->loose>=3 || g->n>=g->k+4;}
static inline int da_graph(DaGraph *g,int k,int mask) {
    /* This list also covers the pentagon. After normalizing a
       double attachment to 0,2 the second attachment is contained
       in 1,3,4. Vertices 3,4 are adjacent and interchangeable. */
    if(k<5 || !(k&1) || k>DA_N-2 ||
       (mask!=2 && mask!=3 && mask!=4 && mask!=5 && mask!=7))return 0;
    if(!da_ring(g,k))return 0;
    g->n=k+2;g->mask=mask;
    return da_edge(g,k,k+1) && da_edge(g,0,k) &&
           (!(mask&1)||da_edge(g,2,k)) && (!(mask&2)||da_edge(g,1,k+1)) &&
           (!(mask&4)||da_edge(g,3,k+1));
}
/* A fixed chordless odd cycle and a matching on its complement.
   Pairs linking different pieces are Boolean variables. Each possible
   triangle forbids simultaneous presence of its optional edges. */
typedef struct {
    DaGraph core;
    int m,u[DA_OPT],v[DA_OPT],id[DA_N][DA_N],order[DA_OPT],count;
    uint64_t tri[DA_N*(DA_N-1)*(DA_N-2)/6],reach[16];
} DaSpace;
static inline int da_space(DaSpace *s,int k,int n) {
    if(k<5 || !(k&1) || n>DA_N || (n!=k+4 && !(k<=7 && n==k+6)))return 0;
    memset(s,0,sizeof *s);
    DaGraph *g=&s->core;
    if(!da_ring(g,k))return 0;
    g->n=n;g->mask=n;
    for(int i=k;i<n;i+=2)if(!da_edge(g,i,i+1))return 0;
    for(int i=k;i<n;i++)for(int j=0;j<i;j++)if(!g->id[i][j]){
        if(s->m==DA_OPT)return 0;
        s->u[s->m]=i;s->v[s->m]=j;
        ++s->m;
        s->id[i][j]=s->id[j][i]=s->m;
    }
    int cursor=0;
    for(int phase=0;phase<2;phase++)for(int i=0;i<s->m;i++)
        if((s->v[i]>=k)==phase)s->order[cursor++]=i;
    for(int i=k;i<n;i++)for(int j=0;j<i;j++)for(int t=0;t<j;t++){
        if(!g->id[j][t] && !s->id[j][t])continue;
        int pairs[3]={s->id[j][t],s->id[i][t],s->id[i][j]};
        uint64_t tri=0;
        for(int z=0;z<3;z++)if(pairs[z])tri|=UINT64_C(1)<<(pairs[z]-1);
        if(!tri)return 0;
        s->tri[s->count++]=tri;
    }
    /* Delete a vertex of the matching. Its former mate must
       find the cycle, directly or through the other matched pair. */
    if(n!=k+4)return 1;
    uint64_t around[4]={0};
    for(int t=0;t<4;t++)for(int i=0;i<k;i++)
        around[t]|=UINT64_C(1)<<(s->id[k+t][i]-1);
    for(int t=0;t<4;t++){
        int a=(t&2)^2,b=a+1;
        uint64_t ea=UINT64_C(1)<<(s->id[k+t][k+a]-1);
        uint64_t eb=UINT64_C(1)<<(s->id[k+t][k+b]-1);
        s->reach[4*t]=around[t]|ea|eb;
        s->reach[4*t+1]=around[t]|ea|around[a];
        s->reach[4*t+2]=around[t]|around[b]|eb;
        s->reach[4*t+3]=around[t]|around[b]|around[a];
    }
    return 1;
}
static inline int da_catalogue(DaSpace *s,int k,int pairs){
    return (k==5||k==7||k==9)&&(pairs==2||(pairs==3&&k<9))&&da_space(s,k,k+2*pairs);
}
static inline int da_instance(const DaSpace *s,uint64_t bits,uint64_t omit,DaGraph *g) {
    if(bits>>s->m || (omit&~bits) || (!s->core.loose && omit))return 0;
    for(int i=0;i<s->count;i++)if((bits&s->tri[i])==s->tri[i])return 0;
    if(s->core.n==s->core.k+4)
        for(int i=0;i<16;i++)if(!(bits&s->reach[i]))return 0;
    *g=s->core;
    for(int i=0;i<s->m;i++)if((bits>>i)&1u){
        if(!da_edge(g,s->u[i],s->v[i]))return 0;
        if((omit>>i)&1u)g->may_drop|=UINT64_C(1)<<(g->m-1);
    }
    return 1;
}
/* For every member of this graph interval, find two incident edges
   each alone on (n+1)/2 vertices. Test all possible interfering
   edges, but use only mandatory edges as witnesses. A change of
   coordinates must preserve the mandatory mask as well. */
static inline int da_incident_edges(DaGraph *g){
    g->exposed=0;
    if(g->n!=9&&g->n!=11)return 0;
    unsigned seen=0;
    uint64_t witness=0;
    for(unsigned s=1;s<(1u<<g->n);s++){
        unsigned count=0;
        for(unsigned w=s;w;w&=w-1)++count;
        if(2*count!=(unsigned)g->n+1)continue;
        int edge=-1;
        for(int j=0;j<g->m;j++)if((s>>g->u[j]&1u)&&(s>>g->v[j]&1u)){
            if(edge>=0){edge=-1;break;}
            edge=j;
        }
        if(edge<0||(g->may_drop>>edge&1u))continue;
        unsigned u=1u<<g->u[edge],v=1u<<g->v[edge];
        if(witness>>edge&1u)continue;
        if(seen&(u|v))return 1;
        seen|=u|v;
        witness|=UINT64_C(1)<<edge;
    }
    if(g->n==11)g->exposed=witness;
    return 0;
}
/* A shorter nice cycle, witnessed by its vertices followed by
   a matching of its complement. The required extra edges form one
   monotone obstruction, regardless of all other SAT variables. */
static inline int da_shorter(const DaSpace *s,int len,const int *p,uint64_t *bits) {
    if(len<5 || !(len&1) || len>=s->core.k)return 0;
    *bits=0;
    unsigned seen=0;
    for(int i=0;i<s->core.n;i++){
        if(p[i]<0 || p[i]>=s->core.n || (seen&(1u<<p[i])))return 0;
        seen|=1u<<p[i];
    }
    for(int i=0;i<s->core.n;i+=(i<len?1:2)){
        int a=p[i],b=p[i==len-1?0:i+1];
        if(!s->core.id[a][b]){
            int j=s->id[a][b];
            if(!j)return 0;
            *bits|=UINT64_C(1)<<(j-1);
        }
    }
    return *bits!=0;
}
/* A graph already paid for can admit several choices of the marked
   ring and matching. Map the new ordering into the proved graph and
   recover ALL other adjacencies, including the missing edges. */
static inline int da_relabel(const DaSpace *s,const DaGraph *g,const int *p,uint64_t *bits,uint64_t *omit) {
    if(g->n!=s->core.n)return 0;
    *bits=*omit=0;
    unsigned seen=0;
    for(int i=0;i<g->n;i++){
        if(p[i]<0 || p[i]>=g->n || (seen&(1u<<p[i])))return 0;
        seen|=1u<<p[i];
        for(int j=0;j<i;j++){
            int h=s->id[i][j],adj=g->id[p[i]][p[j]]!=0;
            if(!h && (s->core.id[i][j]!=0)!=adj)return 0;
            if(h && adj){
                *bits|=UINT64_C(1)<<(h-1);
                if(da_colour(g,p[i],p[j])==2)*omit|=UINT64_C(1)<<(h-1);
            }
        }
    }
    return 1;
}
static inline int da_image(const DaSpace *s,const int *p,uint64_t bits,uint64_t *y) {
    *y=0;
    for(int j=0;j<s->m;j++)if((bits>>j)&1u){
        int i=s->id[p[s->u[j]]][p[s->v[j]]];
        if(i<1)return 0;
        *y|=UINT64_C(1)<<(i-1);
    }
    return 1;
}
/* A canonical representative maximizes the incidence word over
   choices of a shortest nice cycle, complementary matching and labels.
   Read ring contacts first. A clause may discard a partial word
   only when an explicit relabeling beats every one of its completions. */
static inline int da_promotes(const DaSpace *s,const int *p,uint64_t yes,uint64_t no){
    if((yes&no)||((yes|no)>>s->m))return 0;
    const DaGraph *g=&s->core;
    unsigned seen=0;
    for(int i=0;i<g->n;i++){
        if(p[i]<0 || p[i]>=g->n || (seen&(1u<<p[i])))return 0;
        seen|=1u<<p[i];
        for(int j=0;j<i;j++)if(g->id[i][j]){
            int h=s->id[p[i]][p[j]];
            if(h?!((yes>>(h-1))&1u):!g->id[p[i]][p[j]])return 0;
        }
    }
    /* A chord of the mapped nice cycle would shorten it: combine
       the chord with the even path and match the other interior. */
    if(g->k!=5&&g->k!=7&&g->k!=9)return 0;
    for(int j=0;j<s->m;j++){
        int i=s->order[j],u=p[s->u[i]],v=p[s->v[i]],h=s->id[u][v];
        if(h==i+1)continue;
        int one=h?(int)((yes>>(h-1))&1u):g->id[u][v]!=0;
        int zero=(int)((no>>i)&1u);
        if(one && zero)return 1;
        if(!one && !zero)return 0;
    }
    return 0;
}
/* Delete the mate of t. A perfect matching on the remaining
   vertices forces an alternating path from t to the ring. Any
   set D of reachable exposed ends containing t has a required exit. */
static inline uint64_t da_exit(const DaSpace *s,int t,unsigned reach){
    int k=s->core.k,n=s->core.n;
    if(t<k||t>=n || (reach>>n) || (reach&((1u<<k)-1)) ||
       !(reach&(1u<<t)) || (reach&(1u<<(k+((t-k)^1)))))return 0;
    uint64_t mask=0;
    for(int i=k;i<n;i++)if((reach>>i)&1u){
        for(int j=0;j<n;j++){
            int h=s->id[i][j];
            if(!h)continue;
            if(j>=k&&((j-k)/2==(t-k)/2 || (reach&(1u<<(k+((j-k)^1))))))continue;
            mask|=UINT64_C(1)<<(h-1);
        }
    }
    return mask;
}
static inline int da_touch(const DaGraph *g,int a,int b) {
    return g->u[a]==g->u[b] || g->u[a]==g->v[b] ||
           g->v[a]==g->u[b] || g->v[a]==g->v[b];
}
static inline int da_sector(const DaGraph *g,uint32_t bits,DaLinks *out,DaCell *c) {
    if(!da_admissible(g) || (bits>>g->m)!=0)return 0;
    for(int a=0;a<g->m;a++){
        int m=(int)((bits>>a)&1u);
        c->lo[a]=m?0:DA_STRONG;
        c->hi[a]=m?DA_STRONG:da_colour(g,g->u[a],g->v[a])==2?DA_MISS:DA_END;
    }
    out->n=out->nq=0;
    for(int i=0;i<g->n;i++){
        const int *v=g->inc[i];
        int d=g->d[i],seen=0;
        for(int j=0;j<d;j++)if((bits>>v[j])&1u){
            if(seen++)return 0;
            int a=v[j];
            for(int x=1;x<d;x++){
                DaGuard one={a,1u<<v[(j+x)%d],0};
                out->g[out->n++]=one;
            }
            for(int x=1;x<d;x++)for(int y=x+1;y<d;y++){
                DaGuard two={a,(1u<<v[(j+x)%d])|(1u<<v[(j+y)%d]),1};
                out->g[out->n++]=two;
            }
            /* Every subset of l neighbors besides the strong partner
               has depth sum <= l*a/2 + sqrt(l*(l+2))*sin(theta)/2.
               Successive increments decrease, so use the first one
               once and the second d-2 times. Convexity gives the
               same majorization for the sum of J. */
            if(g->loose>=5&&d>=4){
                uint32_t edges=0;
                for(int x=0;x<d;x++)if(x!=j)edges|=1u<<v[x];
                DaGuard all={a,edges,d-2};
                out->g[out->n++]=all;
            }
        }
    }
    /* For opposite strong edges of depths a,b, the two mandatory
       cross edges x,y have x+y <= 3-a-b by the norm of the sum of
       the four points. J is increasing and convex. Consequently
       J(x)+J(y) <= J(.5)+J(2.5-a-b)
                 <= (J(2.5-2a)+J(2.5-2b))/2.
       Only the new wire format carries these multipliers. */
    if(g->loose>=4)for(int a=0;a<g->m;a++)if((bits>>a)&1u)
        for(int b=0;b<a;b++)if((bits>>b)&1u){
            int i=g->u[a],j=g->v[a],k=g->u[b],l=g->v[b];
            if(da_colour(g,i,k)!=1||da_colour(g,j,l)!=1){
                int t=k;k=l;l=t;
                if(da_colour(g,i,k)!=1||da_colour(g,j,l)!=1)continue;
            }
            if(out->nq==DA_QUADS)return 0;
            DaSquare q={a,b,g->id[i][k]-1,g->id[j][l]-1};
            out->square[out->nq++]=q;
        }
    return 1;
}
/* Strong and weak literals specify a cube. Other edges can have
   any allowed depth except that an edge incident to a required
   strong edge is forced weak by the matching clauses. */
static inline int da_cube(const DaGraph *g,uint32_t strong,uint32_t weak,DaLinks *out,DaCell *cell) {
    if((strong&weak) || !da_sector(g,strong,out,cell) || (weak>>g->m))return 0;
    for(int i=0;i<g->m;i++)if(!(((strong|weak)>>i)&1u)){
        int forced=0;
        for(int j=0;j<g->m;j++)if(((strong>>j)&1u) && da_touch(g,i,j)){forced=1;break;}
        if(!forced)cell->lo[i]=0;
    }
    return 1;
}
/* At two incident edges theta+phi >= pi/3. Evaluate tan(phi/2)
   from the upper endpoint of tan(theta/2), rounding the lower bound down. */
static inline int da_tighten(const DaGraph *g,DaCell *c) {
    const DaInt G=DA_G,L=DA_END-1;
    /* In the eleven-site branch an exposed squared depth at most
       19/24 would already contradict the 16-line bound. The half-angle
       coordinate at this endpoint is less than 248 G/1024. */
    if(g->exposed)for(int j=0;j<g->m;j++)if(g->exposed>>j&1u){
        if(c->lo[j]>DA_EXPOSED)return 0;
        if(c->hi[j]>DA_EXPOSED)c->hi[j]=DA_EXPOSED;
    }
    for(int i=0;i<g->n;i++)for(int j=0;j<g->d[i];j++){
        int a=g->inc[i][j];DaInt h=c->hi[a];
        if(h>=L)continue;
        int t=(int)((L-h)*G*G/(G*G+L*h));
        for(int k=0;k<g->d[i];k++)if(j!=k){
            int b=g->inc[i][k];
            if(t>c->hi[b])return 0;
            if(t>c->lo[b])c->lo[b]=t;
        }
    }
    return 1;
}
static inline DaInt da_abs(DaInt x){return x<0?-x:x;}

/* Power basis of the same normalized even kernel as d5m_prefix(...,1).
   x is measured in units 1/10^8. Each division here truncates toward zero. */
static const DaInt da_polynomial[6]={-19611,19086875,-INT64_C(8423668750),
        INT64_C(47680473750),-INT64_C(64709214375),INT64_C(30197633375)};
/* D5ExposedMeasures.md and D5JointWindows.md. Use
   t^2=(1+ax)/(4+bx). For (a,b)=(3,4) the price is 7/16.
   On the larger interval ending at 19/24 the price is 97/195.
   The coefficient sum is below 6*65e9*28^5 before cancellation.
   Divide the positive right side first to keep every product in
   signed 64-bit arithmetic. */
static inline int da_exposed_mass(int wide){
    int a=wide?19:3,b=wide?24:4;
    int num=wide?97:7,den=wide?195:16;
    DaInt c[6]={0};
    for(int j=0;j<=5;j++){
        DaInt h[6]={da_polynomial[j]};
        for(int p=0;p<5;p++){
            int u=p<j?1:4,v=p<j?a:b;
            for(int k=p+1;k>=0;k--)h[k]=u*h[k]+(k?v*h[k-1]:0);
        }
        for(int k=0;k<=5;k++)c[k]+=h[k];
    }
    static const int binomial[6]={1,5,10,10,5,1};
    for(int k=0;k<=5;k++){
        DaInt upper=INT64_C(4764291264)*num*binomial[k];
        for(int j=0;j<5;j++)upper*=j<k?b:4;
        if(c[k]>upper/den)return 0;
    }
    return (wide?13355:13900)*(num+den)<=20000*den;
}
static inline int da_j(DaInt x) {
    const DaInt H=INT64_C(100000000);
    const DaInt *a=da_polynomial;
    DaInt b=a[5];
    for(int i=4;i>=0;i--)b=((b*x/H)*x/H)+a[i];
    return (int)(b*DA_S/INT64_C(4764291264));
}
/* u=G*tan(theta/2). Each output has error less than 2/10^6. */
static inline void da_table(DaPoint *p) {
    const DaInt G=DA_G,H=100000000;
    for(int u=0;u<=500;u++){
        p[u].compatible_j=da_j((DaInt)u*100000);
        p[u].compatible_p3=(int)(((7*(DaInt)u*u-3000000)*u)/4000);
    }
    for(DaInt u=0;u<=DA_END;u++){
        DaInt a=(G*G-u*u)*H/(G*G+u*u),s=2*u*G*H/(G*G+u*u);
        /* Odd normalized P3(a) and the angular cost 2 atan(u/G)/pi.
           Sixteen terms suffice on 0 <= u/G < .578. */
        p[u].t[8]=u<=DA_STRONG?da_j(5*H/2-2*a)/2:0;
        p[u].t[6]=(int)((7*(a*a/H*a/H)-3*a)/400);
        const DaInt K=1000000000;
        DaInt x=u*K/G,z=x*x/K,tanpow=x,theta=0;
        for(int j=0;j<16;j++){
            theta+=(j&1?-tanpow:tanpow)/(2*j+1);
            tanpow=tanpow*z/K;
        }
        p[u].t[7]=(int)(theta*636619772/INT64_C(1000000000000));
        DaInt t[3]={a,(a*50000000+s*86602540)/H,(a*50000000+s*54818816)/H};
        for(int i=0;i<3;i++){
            p[u].t[2*i]=(int)(t[i]/100);
            p[u].t[2*i+1]=da_j(t[i]);
        }
    }
}
static inline DaInt da_dot(const DaCoeff *c,const DaPoint *p) {
    DaInt z=0;
    for(int i=0;i<9;i++)z+=c->a[i]*p->t[i];
    return z;
}
static inline DaInt da_max_arc(const DaPoint *p,const DaCoeff *c,int a,int b,
                              DaInt x,DaInt y,DaInt l,DaInt j,DaInt best) {
    DaInt d=b-a;
    DaInt right=d5b_max(x,y);
    DaInt den=8*(DaInt)DA_G*DA_G;
    DaInt bound=right+l*d5b_up(6*d*d*DA_S,den)+j*d5b_up(440*d*d*DA_S,den);
    if(bound<=best || d<=3)return bound;
    int m=(a+b)/2;DaInt z=da_dot(c,p+m);
    best=d5b_max(best,d5b_max(right,z));
    DaInt lo=da_max_arc(p,c,a,m,x,z,l,j,best);
    DaInt hi=da_max_arc(p,c,m,b,z,y,l,j,best);
    return d5b_max(lo,hi);
}
static inline DaInt da_bound(const DaPoint *p,const DaCoeff *c,int a,int b) {
    DaInt l=0,j=0;
    for(int i=0;i<6;i+=2){l+=da_abs(c->a[i]);j+=da_abs(c->a[i+1]);}
    /* On the strong arc |a'| <= 1 and |a''| <= 4 in u/G.
       For J(2.5-2a)/2 the curvature is at most (4*91+8*8)/2. */
    j+=da_abs(c->a[6])+da_abs(c->a[8]);l+=da_abs(c->a[7]);
    DaInt x=da_dot(c,p+a),y=da_dot(c,p+b),top=d5b_max(x,y);
    if(l!=da_abs(c->a[0]) || j!=c->a[1] || c->a[1]<0)
        top=da_max_arc(p,c,a,b,x,y,l,j,top);
    return top+2*(l+j);
}
/* Integer Schur test on a copy. Each rounding error is less than one
   per entry. Subtracting the trailing order on the diagonal dominates
   that entire error in positive semidefinite order. */
static inline int da_psd(const int *a,int n) {
    const int C=8*DA_Q;
    DaInt r[DA_N][DA_N];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)r[i][j]=a[da_pos(i,j)];
    for(int m=n;m>0;m--){
        int k=0;
        for(int i=0;i<m;i++){
            if(r[i][i]<0 || r[i][i]>C)return 0;
            if(r[i][i]>r[k][k])k=i;
        }
        DaInt pivot=r[k][k];
        for(int i=0;i<m;i++)for(int j=0;j<m;j++)if(da_abs(r[i][j])>pivot)return 0;
        if(!pivot)return 1;
        for(int i=0;i<m;i++){DaInt t=r[i][k];r[i][k]=r[i][m-1];r[i][m-1]=t;}
        for(int i=0;i<m;i++){DaInt t=r[k][i];r[k][i]=r[m-1][i];r[m-1][i]=t;}
        for(int i=0;i<m-1;i++)for(int j=0;j<m-1;j++)
            r[i][j]-=r[i][m-1]*r[j][m-1]/pivot+(i==j?m-1:0);
    }
    return 1;
}
static inline int da_cap(int d) {
    /* Sum the six five-neighbor bounds. Each term occurs five times. */
    return d<=1?1000000:d==2?1011000:d==3?1020200:d==4?1155000:d==5?1315000:1578000;
}
/* Maximize A x + B P3(x) on the compatible interval. The polynomial
   is odd. On [0,1/2] the only possible interior extremum is at
   x^2=(3B-4A)/(21B), with absolute value |3B-4A| x / 6. */
static inline DaInt da_compatible(DaInt a,DaInt b) {
    const DaInt S=DA_S;
    DaInt upper=da_abs(16*a-5*b)*(S/32);
    DaInt p=3*b-4*a,q=21*b;
    if(q<0){p=-p;q=-q;}
    if(p>0 && 4*p<q){
        DaInt t=(p*S/q)*S+d5b_up((p*S%q)*S,q);
        upper=d5b_max(upper,d5b_up(p*d5p3_sqrt_up(t),6));
    }
    return upper;
}
/* Retain the signed energy on fixed nonedges when the clipped check
   is inconclusive. Maximize both signs on [0,1/2]. At grid j/1000,
   the column errors in micro-units are at most 0,1,2. The linear
   interpolation remainders are bounded by 0,1,5, since the second
   derivatives of P3 and J have magnitudes below 6 and 40 there. */
static inline DaInt da_signed_saving(const DaPoint *p,DaInt a,DaInt b,DaInt c) {
    DaInt cap=da_compatible(a,b);
    if(!c || cap==da_abs(16*a-5*b)*(DA_S/32))return 0;
    DaInt pad=2*da_abs(b)+7*c,best=INT64_MIN;
    for(int j=0;j<=500;j++){
        DaInt val=da_abs(a*(1000*j)+b*p[j].compatible_p3)+c*p[j].compatible_j;
        if(val>best)best=val;
        if(best+pad>=cap)return 0;
    }
    return cap-best-pad;
}
/* At a vertex with no strong edge every incident J is at most
   J at the threshold. On a strong edge we refund this charge and
   instead pay the majorization bound for the other neighbors. */
static inline int da_weak_cap(const DaPoint *p,int d) {
    int t=d*(p[DA_STRONG].t[1]+2),b=da_cap(d);
    return t<b?t:b;
}
/* A matching permits independently reducing the two trial weights
   at each strong edge. Keep upper weights on every positive weak
   interaction. At each subinterval propose a pair near the maximum
   of g(x)+g(y)-2Jxy on the rectangle [0,u] x [0,v]. Only the two
   coordinate checks and the final outward bound affect acceptance. */
static inline DaInt da_lower_loss(const DaPoint *p,const DaCoeff *c,
                                  int l,int r,DaInt u,DaInt v) {
    DaInt plain=da_bound(p,c,l,r);
    if(u>v){DaInt z=u;u=v;v=z;}
    if(v*DA_S+u*(p[l].t[1]+2)<=DA_W*(DaInt)DA_S)return plain;
    DaInt worst=INT64_MIN;
    int a=l;
    for(;;){
        int b=a+4096;
        if(b>r)b=r;
        DaInt j=p[(a+b)/2].t[1];
        if(j<0 || j>DA_S)return plain;
        DaInt x=(DA_W*(DaInt)DA_S+(DA_S+j)/2)/(DA_S+j);
        if(x>u)x=u;
        DaInt y=DA_W-(j*x+DA_S/2)/DA_S;
        if(y>v)y=v;
        if(x<0 || x>u || y<0 || y>v)return plain;
        DaCoeff changed=*c;
        changed.a[1]-=2*(u*v-x*y);
        DaInt paid=(u-x)*(2*DA_W-u-x)+(v-y)*(2*DA_W-v-y);
        DaInt z=da_bound(p,&changed,a,b)+paid*DA_S;
        if(z>=plain)return plain;
        if(z>worst)worst=z;
        if(b==r)return worst;
        a=b;
    }
}
static inline int da_check_energy(const DaPoint *p,const DaGraph *g,const DaLinks *h,
                                  const DaCell *box,const DaWitness *a,int target,int clipped) {
    const DaInt C=8*DA_Q;
    const int n=g->n;
    DaCoeff row[DA_M];
    DaInt slack[DA_M]={0};
    DaInt f=0;
    if(!da_admissible(g) || target<1 || target>1000000 || !da_psd(a->r,n) || !da_psd(a->r3,n) ||
       g->nodd<0 || g->nodd>DA_ODD)return 0;
    for(int l=0;l<da_angles(g);l++){
        if(a->angle[l]<0 || a->angle[l]>C)return 0;
        if(a->angle[l])f+=(DaInt)a->angle[l]*da_angle_mass(g,l);
    }
    memset(row,0,sizeof row);
    for(int i=0;i<n;i++){
        DaInt w=a->w[i],z=a->z[i];
        if(w<0 || w>2*DA_W || z<0 || z>C)return 0;
        f+=(2*w*DA_W-w*w-a->r[da_pos(i,i)]-a->r3[da_pos(i,i)])*DA_S-z*da_cap(g->d[i]);
        for(int j=0;j<i;j++){
            DaInt r=a->r[da_pos(i,j)],r3=a->r3[da_pos(i,j)];
            int k=g->id[i][j]-1;
            if(k<0)f-=da_compatible(-2*r,-2*r3);
            else{
                row[k].a[0]=-2*r;
                row[k].a[6]=-2*r3;
                for(int l=0;l<da_angles(g);l++)if(da_on_angle(g,l,k))row[k].a[7]+=a->angle[l];
                row[k].a[1]=2*w*a->w[j]-z-a->z[j];
            }
        }
    }
    for(int i=0;i<h->n;i++){
        const DaGuard *r=h->g+i;
        for(int j=0;j<2;j++){
            DaInt v=a->v[i][j];
            if(v<0 || v>C)return 0;
            for(int e=0;e<g->m;e++)if((r->edges>>e)&1u){
                row[e].a[j]-=v;
                if(j)slack[e]+=v;
            }
            row[r->a].a[2+j]+=v;
            row[r->a].a[4+j]+=v*r->tail;
        }
    }
    for(int i=0;i<h->nq;i++){
        const DaSquare *q=h->square+i;
        DaInt v=a->square[i];
        if(v<0||v>C||box->hi[q->a]>DA_STRONG||box->hi[q->b]>DA_STRONG)return 0;
        row[q->a].a[8]+=v;row[q->b].a[8]+=v;
        row[q->x].a[1]-=v;row[q->y].a[1]-=v;
    }
    DaInt payment[DA_N]={0};
    if(a->conditional){
        if(g->loose<5 || g->may_drop || a->blossom<0 || a->blossom>DA_Q)return 0;
        f-=(DaInt)a->blossom*(n/2)*DA_S;
        for(int i=0;i<n;i++){
            if(a->alpha[i]<0 || a->alpha[i]>DA_Q || a->lambda[i]<0 || a->lambda[i]>DA_Q)return 0;
            payment[i]=(DaInt)a->alpha[i]*da_weak_cap(p,g->d[i])+(DaInt)a->lambda[i]*DA_S;
            f-=payment[i];
        }
    }
    DaInt sum=0;
    for(int i=0;i<g->m;i++){
        for(int j=0;j<9;j++)sum+=da_abs(row[i].a[j]);
        if(sum>1024*(DaInt)DA_Q)return 0;
        int l=box->lo[i],r=box->hi[i],u=g->u[i],v=g->v[i];
        if(l>DA_END && r!=DA_MISS)return 0;
        DaInt loss;
        if(a->conditional){
            if(l<0 || l>r || r>DA_END)return 0;
            loss=INT64_MIN;
            if(r>DA_STRONG || (l==r && l==DA_STRONG)){
                DaCoeff weak=row[i];
                weak.a[1]-=a->alpha[u]+a->alpha[v];
                loss=da_bound(p,&weak,l<DA_STRONG?DA_STRONG:l,r);
                /* The actual weights may decrease on other edges.
                   Dropping a negative weak product loses less than
                   1e-6 times the original ordered mass product. */
                if(a->conditional==2)loss+=2*(DaInt)a->w[u]*a->w[v];
            }
            if(l<DA_STRONG || (l==r && r==DA_STRONG)){
                DaCoeff strong=row[i];
                for(int j=0;j<2;j++){
                    int x=j?u:v,d=g->d[x];
                    if(d>=2){
                        strong.a[3]+=a->alpha[x];
                        strong.a[5]+=(DaInt)(d-2)*a->alpha[x];
                    }
                }
                int end=r>DA_STRONG?DA_STRONG:r;
                DaInt t=a->conditional==2?
                    da_lower_loss(p,&strong,l,end,a->w[u],a->w[v]):
                    da_bound(p,&strong,l,end);
                loss=d5b_max(loss,t-payment[u]-payment[v]-(DaInt)a->blossom*DA_S);
            }
            if(loss==INT64_MIN)return 0;
        }else loss=l>DA_END?0:da_bound(p,row+i,l,r>DA_END?DA_END:r);
        if(r==DA_MISS){
            if(da_colour(g,u,v)!=2)return 0;
            /* At the last endpoint also admit an arbitrary compatible
               pair. Drop J <= 0. In depth guards use the larger 1/2.
               Each energy guard loses at most one micro-unit because
               -1e-6 < J(1/2) <= J(B),J(C) on the strong arc. */
            DaInt A=-2*(DaInt)a->r[da_pos(u,v)];
            DaInt absent=da_compatible(A,row[i].a[6])
                +(row[i].a[0]-A)*(DA_S/2)+slack[i];
            loss=l>DA_END?absent:d5b_max(loss,absent);
        }
        f-=loss;
    }
    DaInt goal=target*(DaInt)DA_Q*10;
    if(clipped){
        /* Fixed nonedges were already charged at zero. Each possible
           deep pair has J >= -1/DA_S, including interval boundaries.
           Charge the full ordered product even on optional edges and
           before any conditional reduction of the two weights. */
        for(int i=0;i<g->m;i++)
            goal+=2*(DaInt)a->w[g->u[i]]*a->w[g->v[i]];
        return f>=goal;
    }
    if(f>=goal)return 1;
    /* No signed nonedge saving at the old, larger masses. */
    if(a->conditional==2)return 0;
    for(int i=1;i<n;i++)for(int j=0;j<i;j++)if(!g->id[i][j]){
        int ij=da_pos(i,j);
        f+=da_signed_saving(p,-2*(DaInt)a->r[ij],-2*(DaInt)a->r3[ij],2*(DaInt)a->w[i]*a->w[j]);
        if(f>=goal)return 1;
    }
    return 0;
}
static inline int da_check(const DaPoint *p,const DaGraph *g,const DaLinks *h,
                           const DaCell *box,const DaWitness *a,int target) {
    return da_check_energy(p,g,h,box,a,target,0);
}
#endif
