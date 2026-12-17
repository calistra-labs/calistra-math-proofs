/* Independent lifts from a shortest nice odd cycle. See D5IndependentLifts.md.
   Vertices 0..k-1 are the ring. Remaining vertices, in order, are the
   matched pairs. Fixed edges have id -1, impossible ones 0. */
#ifndef D5_GAP_EXTENSION_H
#define D5_GAP_EXTENSION_H
#include <stdint.h>
#include <string.h>
enum { DG_MAGIC=0x31474144, DG_EXCHANGE=0x31454144, DG_SHADOW=0x34534144, DG_SOURCE=0x43534144, DG_N=41, DG_P=10, DG_M=4992, DG_L=(DG_M+63)/64,
       DG_ROOT_LIMIT=12288, DG_ROOT_WORDS=(DG_ROOT_LIMIT+63)/64,
       DG_ROOT_CLAUSES=2400000 };
typedef struct {
    int k,p,n,m,r,t,exchange,reach,part;
    int id[DG_N][DG_N];
} DgFrame;
typedef struct { int size,lit[DG_M]; } DgCut;

static inline int dg_domain(int k,int p){
    return p>=1 && p<=DG_P && k>=5 && k<=DG_N-2*p && (k&1) && k>=2*p+1;
}
static inline int dg_first(int k){return (k+2)/4;}
/* A winding rectangle of lifts or the exceptional near-full arc is
   necessary in the twenty-line test. See D5MatchingShadows.md. */
static inline int dg_begin(int k,int exchange){
    return exchange==2&&k>5?(k+1)/3:dg_first(k);
}
/* The short-arc cover theorem removes the other exchange frames
   only when k>4p. See D5ExchangeMatching.md. */
static inline int dg_request(int k,int p,int exchange){
    if(exchange==2)return dg_domain(k,p)&&k<=3*p+1;
    return dg_domain(k,p)&&dg_first(k)<=p&&(!exchange||k>4*p);
}
static inline int dg_large(int k,int p,int exchange){
    return exchange==2&&p>=9&&k==2*p+1;
}
/* Some large reservoirs are partitioned on the first winding
   selector. Each disjoint case has its own checked refutation. */
static inline int dg_parts(int k,int p,int r,int t,int exchange){
    if(!dg_large(k,p,exchange)||r==p)return 1;
    if(r==p-3)return p==10?3:1;
    if(r==p-2)return p==10&&t==r?19:2;
    return p==10&&t<p?4:1;
}
static inline int dg_frame(DgFrame *d,int k,int p,int r,int t,int exchange){
    if(!dg_request(k,p,exchange))return 0;
    if(r<dg_begin(k,exchange)||r>t||t>p)return 0;
    memset(d,0,sizeof(*d));
    d->k=k;d->p=p;d->n=k+2*p;d->r=r;d->t=t;
    for(int i=0;i<k;i++)d->id[i][(i+1)%k]=d->id[(i+1)%k][i]=-1;
    for(int j=k;j<d->n;j+=2)d->id[j][j+1]=d->id[j+1][j]=-1;
    int b=(2*r+1)%k;
    if(t)d->id[0][k]=d->id[k][0]=-1;
    for(int i=1;i<t;i++){
        int v=k+2*i;
        d->id[v-1][v]=d->id[v][v-1]=-1;
    }
    if(t)d->id[k+2*t-1][b]=d->id[b][k+2*t-1]=-1;
    for(int i=k;i<d->n;i++)for(int j=0;j<i;j++){
        /* A shortest detour for its endpoints, over all exterior
           matchings, is induced on its interior. */
        if(j>=k&&i<k+2*t)continue;
        if(!d->id[i][j])d->id[i][j]=d->id[j][i]=++d->m;
    }
    d->exchange=exchange;
    if(exchange==1)d->m+=k;
    if(dg_large(k,p,exchange)&&r<p){
        d->m+=2*k*p;
        d->reach=d->m;
        d->m+=5*k*p+4*k+2*p;
        if(r<=p-2)d->m+=2*k*p*((p+1)/2);
        int f=2*(p-t);
        if(f)d->m+=2*(t+f)*(k+f);
    }
    return d->m>0&&d->m<=DG_M;
}
/* The last k variables are the cycle edges of depth >867/1000. */
static inline int dg_strong(const DgFrame *d,int g){
    return d->m-d->k+g+1;
}
static inline int dg_mate(const DgFrame *d,int x){
    return d->k+((x-d->k)^1);
}
static inline int dg_bad_edge(const DgFrame *d,DgCut *c,int a,int b){
    int j=d->id[a][b];
    if(!j)return 0;
    if(j>0){
        if(c->size>=DG_M)return 0;
        c->lit[c->size++]=-j;
    }
    return 1;
}
static inline int dg_triangle(const DgFrame *d,DgCut *c,int i,int j,int h){
    c->size=0;
    return dg_bad_edge(d,c,i,j)&&dg_bad_edge(d,c,j,h)&&dg_bad_edge(d,c,h,i)&&c->size;
}
/* For a forbidden alternating route record its ring endpoints and
   list of selected literals in forward order. The outer split chooses
   largest odd ring distance, then fewest traversed matching pairs. */
/* Below k-2, anchor the shortest detour realizing a smallest
   gap in an alternating rectangle. Reachability of a vertex and
   of its mate is invariant under changing the exterior matching.
   Only the chosen endpoints inherit the minimal pair count. */
static inline int dg_limit(const DgFrame *d){
    return 2*((d->reach&&d->r<d->p-2)?d->p-2:d->r)+1;
}
static inline int dg_need(const DgFrame *d,int a,int b,int span){
    int end=2*d->r+1;
    if(span!=end)return span/2;
    if(d->reach&&d->r<=d->p-2&&!((a==0&&b==end)||(b==0&&a==end)))return span/2;
    return d->t;
}
static inline int dg_route(const DgFrame *d,DgCut *c,int m,const int *z){
    if(m<1||m>d->p||z[0]<0||z[0]>=d->k||z[m+1]<0||z[m+1]>=d->k)return 0;
    int span=(z[m+1]+d->k-z[0])%d->k;
    if(!(span&1))span=d->k-span;
    if(span<=dg_limit(d)&&m>=dg_need(d,z[0],z[m+1],span))return 0;
    c->size=0;
    unsigned used=0;
    for(int i=1;i<=m;i++){
        int x=z[i];
        if(x<d->k||x>=d->n)return 0;
        unsigned q=1u<<((x-d->k)/2);
        if((used&q)||!dg_bad_edge(d,c,z[i-1],dg_mate(d,x)))return 0;
        used|=q;
    }
    return dg_bad_edge(d,c,z[m],z[m+1])&&c->size>0;
}
/* Every mandatory subpath gives a binary constraint on its two
   contacts. Each unlabelled complementary pair contributes the
   length-three case. This is formula generation, with no search. */
typedef int (*DgRowFn)(void*,const DgCut*);
/* In the two largest tight frames keep the simultaneous source sets
   as SAT variables. A(g,v) is reachability of literal v from anchor g.
   Propagation and the chain and port
   entrance clauses together encode exact reachability. */
static inline int dg_source(const DgFrame *d,int g,int x){
    return d->reach+2*d->p*g+x-d->k+1;
}
static inline int dg_obstruction(const DgFrame *d,int g,int j){
    return d->reach+2*d->p*d->k+3*d->p*g+j+1;
}
/* Write the ring in step-two order. Failure to choose simultaneous
   lifts at a literal means exactly that two of its sources alternate
   with two sinks. One of the two orientations starts with a source.
   If L<k-2 a long gap is forced, so start just after this gap. */
/* The 21-ring with two spare pairs needs a finer partition.
   With a terminal minimum gap, write the other gaps as a,b >= 2
   with a+b <= 8. A strict middle minimum has 3 <= a <= b after
   reflection. There are 15 and 4 possibilities, respectively. */
static inline int dg_composition(const DgFrame *d,DgRowFn add,void *ctx,int base,int point){
    int k=d->k,t=d->t,h=d->part,a,b,u[4];
    if(k!=21||t!=8||d->r!=8||h<0||h>=19)return 0;
    if(h<15){
        a=2;
        while(h>=7-a){h-=7-a;a++;}
        b=2+h;
        u[0]=k-2;u[1]=0;u[2]=a;u[3]=a+b;
    }else{
        a=h==18?4:3;b=h==18?4:3+h-15;
        u[0]=k-2-a;u[1]=k-2;u[2]=0;u[3]=b;
    }
    DgCut c;
    for(int i=0;i<4;i++){
        c.size=1;c.lit[0]=base+k*i+u[i];
        if(!add(ctx,&c))return 0;
    }
    /* If the four anchors alternate at a pair on the fixed chain,
       choose the first such pair. The two fixed endpoints already
       reach the entire chain in their respective orientations. */
    int j=d->part<15?1:2;
    int f=(2*u[(j+2)%4])%k,g=(2*u[(j+1)%4])%k;
    for(int i=0;i<t;i++){
        if(i){
            c.size=2;c.lit[0]=-(point+2*i+1-(j&1));
            c.lit[1]=-dg_source(d,f,k+2*i-1);
            if(!add(ctx,&c))return 0;
        }
        c.size=2;
        c.lit[0]=-dg_source(d,f,k+2*i+1);
        c.lit[1]=-dg_source(d,g,k+2*i);
        for(int v=0;v<2*t;v++)c.lit[c.size++]=point+v;
        if(!add(ctx,&c))return 0;
    }
    return 1;
}
static inline int dg_winding_rows(const DgFrame *d,DgRowFn add,void *ctx){
    int k=d->k,p=d->p,base=d->reach+5*k*p+1,point=base+4*k;
    int delta=p-d->r;
    DgCut c;
    int count=dg_parts(k,p,d->r,d->t,d->exchange);
    if(d->part<0||d->part>=count)return 0;
    if(count==19){
        if(!dg_composition(d,add,ctx,base,point))return 0;
    }else if(delta>=2){
        /* In step-two order the chosen gap goes from -delta to
           zero. Reflection exchanges the first and last gap. */
        int j=delta==3?1:(d->part%2)+1;
        c.size=1;c.lit[0]=base+k*j-delta;
        if(!add(ctx,&c))return 0;
        c.lit[0]=base+k*j;
        if(!add(ctx,&c))return 0;
        if(delta==3){
            /* At most one unit beyond three gaps of three.
               One terminal gap is three. Place that one first. */
            c.lit[0]=base+2*k+3+(d->part==1);
            if(!add(ctx,&c))return 0;
            c.lit[0]=base+3*k+6+(d->part!=0);
            if(!add(ctx,&c))return 0;
        }else{
            if(j==2){
                /* Prefer a terminal minimizing gap in a tie. */
                c.lit[0]=-(base+k-2*delta);
                if(!add(ctx,&c))return 0;
                c.lit[0]=-(base+3*k+delta);
                if(!add(ctx,&c))return 0;
            }
        }
    }else if(count>1){
        c.size=0;
        for(int i=d->part;i<k;i+=count)c.lit[c.size++]=base+i;
        if(!add(ctx,&c))return 0;
    }
    for(int j=0;j<5;j++){
        int m=j==4?2*p:k;
        c.size=0;
        for(int i=0;i<m;i++)c.lit[c.size++]=base+k*j+i;
        if(!add(ctx,&c))return 0;
        for(int i=0;i<m;i++)for(int h=0;h<i;h++){
            c.size=2;c.lit[0]=-(base+k*j+i);c.lit[1]=-(base+k*j+h);
            if(!add(ctx,&c))return 0;
        }
    }
    for(int i=0;i<4;i++)for(int b=0;b<k;b++){
        int mark=base+k*i+b;
        for(int x=0;x<2*p;x++){
            c.size=3;c.lit[0]=-mark;c.lit[1]=-(point+x);
            c.lit[2]=dg_source(d,(2*b)%k,k+(x^(i&1)));
            if(!add(ctx,&c))return 0;
        }
        for(int j=0;j<i;j++)for(int a=0;a<k;a++){
            int h=(k+b-a)%k;
            if(delta==1?b>a:(h>=(i-j)*delta&&h<=p-(3-i+j)*delta))continue;
            c.size=2;c.lit[0]=-mark;c.lit[1]=-(base+k*j+a);
            if(!add(ctx,&c))return 0;
        }
    }
    return 1;
}
/* A route from a to b needs at least min pairs. All literals on
   the simplified route are reached from a, with their mates reached
   from b. At most p-t of these pairs are outside the fixed detour.
   Along that detour the exits reached from a form a suffix, the
   entries reached from b a prefix. If these overlap, the reverse
   orientation cannot also overlap since no anchor reaches both
   literals of one pair. The overlap therefore has length >= need. */
static inline int dg_span_rows(const DgFrame *d,DgRowFn add,void *ctx){
    int k=d->k,t=d->t,p=d->p;
    DgCut c;
    for(int a=0;a<k;a++)for(int b=0;b<k;b++)if(a!=b){
        int h=(k+b-a)%k;
        if(!(h&1))h=k-h;
        if(h>dg_limit(d))continue;
        int need=dg_need(d,a,b,h)-(p-t);
        if(need<=0)continue;
        if(need>1)for(int i=0;i<t;i++){
            c.size=0;
            c.lit[c.size++]=-dg_source(d,a,k+2*i+1);
            c.lit[c.size++]=-dg_source(d,b,k+2*i);
            if(i)c.lit[c.size++]=dg_source(d,a,k+2*i-1);
            if(i+need<=t)c.lit[c.size++]=dg_source(d,b,k+2*(i+need-1));
            if(!add(ctx,&c))return 0;
        }
        /* A meeting in a spare pair still needs an overlap on
           the detour in at least one of the two orientations. */
        for(int x=k+2*t;x<d->n;x+=2){
            c.size=4;
            c.lit[0]=-dg_source(d,a,x);
            c.lit[1]=-dg_source(d,b,x+1);
            int u=k+2*(t-need)+1,v=k+2*(need-1);
            for(int i=0;i<2;i++)for(int j=0;j<2;j++){
                c.lit[2]=dg_source(d,i?b:a,i?v:u);
                c.lit[3]=dg_source(d,j?a:b,j?v:u);
                if(!add(ctx,&c))return 0;
            }
        }
    }
    return 1;
}
/* A claimed entrance to a detour chain is a direct edge, the
   reached fixed predecessor, or a reached spare with the required
   incidence. Distribute over subsets of those spare predecessors. */
static inline int dg_entry_rows(const DgFrame *d,DgRowFn add,void *ctx){
    int k=d->k,n=d->n,first=k+2*d->t;
    DgCut c;
    for(int g=0;g<k;g++)for(int x=k;x<first;x++){
        int y=dg_mate(d,x),edge=d->id[g][y];
        if(edge<0)continue;
        for(int mask=0;mask<(1<<(n-first));mask++){
            c.size=1;c.lit[0]=-dg_source(d,g,x);
            for(int j=k;j<first;j++)if(j!=x&&d->id[j][y]<0)
                c.lit[c.size++]=dg_source(d,g,j);
            for(int j=first;j<n;j++)if((mask>>(j-first))&1)
                c.lit[c.size++]=dg_source(d,g,j);
            if(edge)c.lit[c.size++]=edge;
            for(int j=first;j<n;j++)if(!((mask>>(j-first))&1))
                c.lit[c.size++]=d->id[j][y];
            if(!add(ctx,&c))return 0;
        }
    }
    return 1;
}
/* Short paths can be cut in half, so no full distance array is
   needed. Bounded reachability at h means a prefix using at most
   h exterior pairs. q-1 pairs suffice for two prefixes with
   opposite last literals and budgets summing to q. */
static inline int dg_prefix(const DgFrame *d,int a,int x,int h){
    return d->reach+5*d->k*d->p+4*d->k+2*d->p+
           ((h-1)*d->k+a)*2*d->p+x-d->k+1;
}
static inline int dg_distances(const DgFrame *d,DgRowFn add,void *ctx){
    int p=d->p,k=d->k,L=(p+1)/2;
    DgCut c;
    for(int x=k;x<d->n;x++){
        c.size=0;
        for(int g=0;g<k;g++)c.lit[c.size++]=dg_source(d,g,x);
        if(!add(ctx,&c))return 0;
    }
    for(int g=0;g<k;g++)for(int x=k;x<d->n;x++){
        int r=dg_prefix(d,g,x,1),e=d->id[g][dg_mate(d,x)];
        if(e){
            c.size=1;c.lit[0]=r;
            if(e>0)c.lit[c.size++]=-e;
            if(!add(ctx,&c))return 0;
        }
        if(e>=0){
            c.size=1;c.lit[0]=-r;
            if(e)c.lit[c.size++]=e;
            if(!add(ctx,&c))return 0;
        }
        for(int h=1;h<=L;h++){
            c.size=2;c.lit[0]=-dg_prefix(d,g,x,h);
            c.lit[1]=h<L?dg_prefix(d,g,x,h+1):dg_source(d,g,x);
            if(!add(ctx,&c))return 0;
            if(h==L)continue;
            for(int y=k;y<d->n;y++){
                if(y==x)continue;
                e=d->id[x][dg_mate(d,y)];
                if(!e)continue;
                c.size=2;c.lit[1]=dg_prefix(d,g,y,h+1);
                if(e>0)c.lit[c.size++]=-e;
                if(!add(ctx,&c))return 0;
            }
        }
        for(int a=0;a<k;a++)if(a!=g){
            int h=(k+g-a)%k;
            if(!(h&1))h=k-h;
            if(h>dg_limit(d))continue;
            int q=dg_need(d,g,a,h);
            if(q<2||(!(q&1)&&g<a))continue;
            c.size=2;
            c.lit[0]=-dg_prefix(d,g,x,q/2);
            c.lit[1]=-dg_prefix(d,a,dg_mate(d,x),q-q/2);
            if(!add(ctx,&c))return 0;
        }
    }
    return 1;
}
/* Contract the two directed chains of the fixed detour without
   consulting a proposed graph. Ports are the k anchors followed
   by the f spare literals. A run variable at a port witnesses one
   direct entrance in the first h positions of a directed chain. */
static inline int dg_port_bit(const DgFrame *d,int port,int side,int pos){
    int f=2*(d->p-d->t),stride=2*(d->t+f);
    return d->m-(d->k+f-port)*stride+2*pos+side+1;
}
static inline int dg_ports(const DgFrame *d,DgRowFn add,void *ctx){
    int k=d->k,t=d->t,f=2*(d->p-t),base=k+2*t;
    if(!f)return 1;
    DgCut c;
    for(int a=0;a<k+f;a++)for(int side=0;side<2;side++){
        int x=a<k?a:a+2*t;
        for(int h=0;h<t;h++){
            int y=k+2*(side?t-1-h:h)+side;
            int e=d->id[x][y],r=dg_port_bit(d,a,side,h);
            if(e<0)continue;
            c.size=1;c.lit[0]=-r;
            if(h)c.lit[c.size++]=dg_port_bit(d,a,side,h-1);
            if(e)c.lit[c.size++]=e;
            if(!add(ctx,&c))return 0;
        }
        /* A directed crossing from port a to spare literal b
           enters the chain no later than it leaves it. At each
           boundary there must be an entry before the boundary
           or a reverse entry from the mate on its other side. */
        for(int b=0;b<f;b++)if(a!=k+b){
            int z=dg_port_bit(d,a,side,t+b);
            for(int h=0;h<=t;h++){
                c.size=1;c.lit[0]=-z;
                if(h)c.lit[c.size++]=dg_port_bit(d,a,side,h-1);
                if(h<t)c.lit[c.size++]=dg_port_bit(d,k+(b^1),side^1,t-1-h);
                if(!add(ctx,&c))return 0;
            }
        }
    }
    /* All directed entrance cuts on at most six spare literals.
       A set of unreachable spares would have no entering arc.
       Every candidate arc is a direct incidence or a crossing. */
    for(int g=0;g<k;g++)for(int mask=1;mask<(1<<f);mask++){
        c.size=1;
        for(int b=0;b<f;b++)if((mask>>b)&1){
            for(int i=-1;i<f;i++)if(i<0||!((mask>>i)&1)){
                int a=i<0?g:k+i;
                int x=i<0?g:base+i;
                int e=d->id[x][base+(b^1)];
                if(e<0)return 0;
                if(e&&(i<0||i<(b^1)||!((mask>>(i^1))&1)||((mask>>(b^1))&1)))
                    c.lit[c.size++]=e;
                for(int side=0;side<2;side++)c.lit[c.size++]=dg_port_bit(d,a,side,t+b);
            }
        }
        for(int b=0;b<f;b++)if((mask>>b)&1){
            c.lit[0]=-dg_source(d,g,base+b);
            if(!add(ctx,&c))return 0;
        }
    }
    return 1;
}
/* If a,c have the same neighbor x and b reaches x, the
   length-two path a x c can replace the even arc through b.
   Its residual matching uses the reversed route from the mate
   of x to b. The two intervening arc interiors are even. */
static inline int dg_forks(const DgFrame *d,DgRowFn add,void *ctx){
    DgCut c;
    int k=d->k;
    for(int a=0;a<k;a++)for(int span=4;span<k;span+=2){
        int z=(a+span)%k;
        for(int x=k;x<d->n;x++){
            c.size=1;
            if(!dg_bad_edge(d,&c,a,x)||!dg_bad_edge(d,&c,z,x))continue;
            for(int i=1;i<span;i+=2){
                c.lit[0]=-dg_source(d,(a+i)%k,x);
                if(!add(ctx,&c))return 0;
            }
        }
    }
    return 1;
}
/* Both endpoints of the double gap have one neighbor on S_g.
   Every other omitted vertex has two. A lift of S_g therefore
   requires a contact at every omitted vertex. At either endpoint
   the two-contact test also works with just the forced literals. */
static inline int dg_other_side(const DgFrame *d,DgRowFn add,void *ctx,int g){
    DgCut c;
    int k=d->k,p=d->p;
    for(int j=3;j<k;j+=2){
        int a=(g+j)%k,hit=0;
        c.size=0;
        for(int i=0;i<p;i++)c.lit[c.size++]=dg_obstruction(d,g,i);
        for(int x=k;x<d->n;x++){
            int e=d->id[a][x];
            if(e<0){hit=1;break;}
            if(e)c.lit[c.size++]=e;
        }
        if(!hit&&!add(ctx,&c))return 0;
    }
    int base=d->reach-2*p*(k-g)+1;
    for(int i=0;i<2*p;i++){
        c.size=1;c.lit[0]=-(base+i);
        for(int j=2;j<k;j+=2)c.lit[c.size++]=dg_source(d,(g+j)%k,k+i);
        if(!add(ctx,&c))return 0;
        int e=d->id[(g+1)%k][k+i];
        if(e>=0){
            c.size=1;
            if(e)c.lit[c.size++]=e;
            if(!add(ctx,&c))return 0;
        }
        c.size=0;
        for(int j=0;j<p;j++)c.lit[c.size++]=dg_obstruction(d,g,j);
        for(int j=0;j<2*p;j++)if(i!=j)c.lit[c.size++]=base+j;
        if(!add(ctx,&c))return 0;
    }
    return 1;
}
static inline int dg_reach_rows(const DgFrame *d,DgRowFn add,void *ctx){
    if(!d->reach)return 1;
    if(d->r<=d->p-2&&!dg_distances(d,add,ctx))return 0;
    if(!dg_ports(d,add,ctx)||!dg_forks(d,add,ctx))return 0;
    if(!dg_winding_rows(d,add,ctx)||!dg_span_rows(d,add,ctx)||!dg_entry_rows(d,add,ctx))return 0;
    DgCut c;
    int k=d->k,p=d->p;
    for(int g=0;g<k;g++){
        for(int x=k;x<d->n;x++){
            int r=dg_source(d,g,x),e=d->id[g][dg_mate(d,x)];
            if(e){
                c.size=0;c.lit[c.size++]=r;
                if(e>0)c.lit[c.size++]=-e;
                if(!add(ctx,&c))return 0;
            }
            for(int y=k;y<d->n;y++){
                if(y==x)continue;
                e=d->id[x][dg_mate(d,y)];
                if(!e)continue;
                c.size=0;c.lit[c.size++]=-r;
                c.lit[c.size++]=dg_source(d,g,y);
                if(e>0)c.lit[c.size++]=-e;
                if(!add(ctx,&c))return 0;
            }
            for(int a=0;a<=g;a++){
                int h=g-a;
                if(!(h&1))h=k-h;
                if(h<=dg_limit(d)||(a==g&&((x-k)&1)))continue;
                c.size=2;
                c.lit[0]=-r;c.lit[1]=-dg_source(d,a,dg_mate(d,x));
                if(!add(ctx,&c))return 0;
            }
        }
        if(!dg_other_side(d,add,ctx,g))return 0;
        /* For S_g there must be a conflicting pair of forced literals
           or at least two distinct forced neighbors of g. */
        for(int x=k;x<d->n;x++){
            int pair=dg_obstruction(d,g,(x-k)/2);
            int spoke=dg_obstruction(d,g,p+x-k);
            c.size=1;c.lit[0]=-pair;
            for(int j=2;j<k;j+=2)c.lit[c.size++]=dg_source(d,(g+j)%k,x);
            if(!add(ctx,&c))return 0;
            c.lit[0]=-spoke;
            if(!add(ctx,&c))return 0;
            int e=d->id[g][x];
            if(e>=0){
                c.size=1;c.lit[0]=-spoke;
                if(e)c.lit[c.size++]=e;
                if(!add(ctx,&c))return 0;
            }
        }
        for(int i=p;i<3*p;i++){
            c.size=0;
            for(int j=0;j<3*p;j++)if(i!=j)c.lit[c.size++]=dg_obstruction(d,g,j);
            if(!add(ctx,&c))return 0;
        }
    }
    return 1;
}
static inline int dg_fixed(const DgFrame *d,DgRowFn add,void *ctx){
    DgCut c;
    if(!dg_reach_rows(d,add,ctx))return 0;
    if(d->exchange==1)for(int g=0;g<d->k;g++){
        c.size=2;
        c.lit[0]=-dg_strong(d,g);
        c.lit[1]=-dg_strong(d,(g+1)%d->k);
        if(!add(ctx,&c))return 0;
    }
    /* First contact with the labelled prefix. Orient each spare
       pair with its first hit on the even side, then sort the
       pairs by this position, with no-hit pairs last. */
    int first=d->k+2*d->t;
    for(int u=first;u<d->n;u+=2)for(int h=0;h<first;h++){
        c.size=0;c.lit[c.size++]=-d->id[u+1][h];
        for(int a=0;a<h;a++)c.lit[c.size++]=d->id[u][a];
        if(!add(ctx,&c))return 0;
        if(u==first)continue;
        c.size=0;c.lit[c.size++]=-d->id[u][h];
        for(int a=0;a<=h;a++)c.lit[c.size++]=d->id[u-2][a];
        if(!add(ctx,&c))return 0;
    }
    for(int i=d->k;i<d->n;i++)for(int j=1;j<i;j++)for(int h=0;h<j;h++)
        if(dg_triangle(d,&c,i,j,h)&&!add(ctx,&c))return 0;
    int z[DG_P+2];
    for(int i=0;i<d->p;i++)for(int j=i;j<(i<d->t?d->t:i+1);j++){
        int m=j-i+1;
        for(int t=1;t<=m;t++)z[t]=d->k+2*(i+t)-1;
        for(int a=0;a<d->k;a++)for(int b=0;b<d->k;b++){
            z[0]=a;z[m+1]=b;
            if(dg_route(d,&c,m,z)&&!add(ctx,&c))return 0;
        }
    }
    return 1;
}
/* A perfect matching outside an explicitly given shorter odd cycle. */
static inline int dg_shorter(const DgFrame *d,DgCut *c,int l,const int *z){
    if(l<3||l>=d->k||!(l&1))return 0;
    uint64_t used=0;
    for(int i=0;i<d->n;i++){
        if(z[i]<0||z[i]>=d->n||(used&(UINT64_C(1)<<z[i])))return 0;
        used|=UINT64_C(1)<<z[i];
    }
    c->size=0;
    for(int i=0;i<l;i++)if(!dg_bad_edge(d,c,z[i],z[(i+1)%l]))return 0;
    for(int i=l;i<d->n;i+=2)if(!dg_bad_edge(d,c,z[i],z[i+1]))return 0;
    return c->size>0;
}
/* Reachability of a literal from its opposite is impossible here.
   The universal stem argument uses factor-criticality and k>2p-1. */
static inline int dg_unit(const DgFrame *d,DgCut *c,int n,const int *z){
    if(n<2||n>2*d->p)return 0;
    c->size=0;
    for(int i=0;i<n;i++){
        if(z[i]<d->k||z[i]>=d->n)return 0;
        if(i&&!dg_bad_edge(d,c,z[i-1],dg_mate(d,z[i])))return 0;
    }
    return z[0]==dg_mate(d,z[n-1])&&c->size>0;
}
/* A lift either has a free incidence or proves the claimed
   independent set. In exchange mode it must instead have exactly one
   fixed incidence, a ring edge, and certifies its strength in the
   absence of all listed free incidences. */
static inline int dg_set(const DgFrame *d,DgCut *c,uint64_t set){
    if(d->exchange==2||set>>d->n)return 0;
    int size=0,conflicts=0;
    c->size=0;
    for(int i=0;i<d->n;i++)if((set>>i)&1u){
        ++size;
        for(int j=0;j<i;j++)if((set>>j)&1u){
            int v=d->id[i][j];
            if(v<0){
                if(!d->exchange||i>=d->k||conflicts)return 0;
                conflicts=1;
                int g=i==j+1?j:i;
                if((g+1)%d->k!=(g==i?j:i))return 0;
                c->lit[c->size++]=dg_strong(d,g);
            }else if(v>0)c->lit[c->size++]=v;
        }
    }
    return size==d->n/2+d->exchange&&conflicts==d->exchange&&c->size>0;
}
/* In a component with one witness from every outside isolated pair,
   a maximum independent set completes twenty compatible lines. Any
   other vertex of the component must have at least three neighbors
   there. See D5TwentyLines.md and D5MatchingShadows.md. */
typedef struct { uint64_t chosen,allow; int point; } DgStar;
static inline int dg_star(const DgFrame *d,DgCut *c,const DgStar *w){
    int x=w->point;
    uint64_t s=w->chosen,a=w->allow;
    if(d->exchange!=2||x<0||x>=d->n||s>>d->n||(s>>x)&1u||(a&~s))return 0;
    int size=0,exempt=0;
    c->size=0;
    for(int i=0;i<d->n;i++)if((s>>i)&1u){
        ++size;
        if((a>>i)&1u)++exempt;
        else{
            int v=d->id[x][i];
            if(v<0)return 0;
            if(v)c->lit[c->size++]=v;
        }
        for(int j=0;j<i;j++)if((s>>j)&1u){
            int v=d->id[i][j];
            if(v<0)return 0;
            if(v)c->lit[c->size++]=v;
        }
    }
    return size==d->n/2&&exempt<=2&&c->size>0;
}
#endif
