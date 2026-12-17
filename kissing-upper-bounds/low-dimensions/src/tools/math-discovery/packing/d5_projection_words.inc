/* Two frame operators and their cyclic row bounds. See D5ProjectionWords.md.
   Real coefficients have denominator TR except for the ratio in a
   harmonic term, in thousandths. No optimization library at replay. */
#ifndef D5_PROJECTION_WORDS_INC
#define D5_PROJECTION_WORDS_INC
enum { FW_N=15,FW_GRID=10000,FW_TREE=32768,FW_TERM=6 };
typedef struct {
    int n,m,hi,s,t,l,b,mix,cyc,gap;
    int v[8],w[8],pair[FW_TERM][3];
} FwTest;
static const FwTest fw_data[]={
    {7,67500000,82900000,414000000,121000000,19199855,69978484,14030199,-115161248,-97640,
     {-6487247,-1167426,7879793,10329217},
     {35188283,41806911,50482810,53699605},
     {{4,600,10821661}}},
    {7,84300000,97100000,414200000,119142857,25842748,52816824,14636192,-119755634,-1011043,
     {-20674199,-7759399,13913908,13917266},
     {24111762,30997145,24556956,-42253459},
     {{4,550,21340428}}},
    {9,67500000,87900000,418000000,119000000,18058783,68310361,16535895,-105554304,-564441,
     {23091,2450373,7691833,10378927,9850483},
     {36453542,37097138,37287129,27925950,20928351},
     {{4,525,5797154},{4,550,3289363},{10,900,4544338}}},
    {9,78000000,97100000,418000000,119000000,20518430,67028219,18463850,-113799971,-228093,
     {-4368517,-743039,7358681,11813828,11236452},
     {34868026,36430191,38414156,24830404,12828624},
     {{4,525,380314},{4,550,12073037}}},
    {11,67500000,91900000,421000000,119000000,13012279,81139421,18189516,-95340843,-375656,
     {965767,1979016,4663080,6856154,7589043,6995803},
     {42740736,43197480,43857901,38667303,29701132,20890971},
     {{4,525,879816},{10,800,78161},{10,900,4890323}}},
    {11,76200000,97100000,412200000,117771429,15717906,79311762,19973250,-99857911,-65122,
     {-2880193,-1381648,2890522,7139184,8920498,8138484},
     {40004447,41564356,43073805,36672291,25972556,13270556},
     {{4,520,4426094},{10,800,544238}}},
    {13,67500000,92800000,421000000,119000000,12559658,83183570,21204252,-92456658,-201502,
     {478322,1001705,3143606,5607032,6905124,7084467,6579746},
     {42906605,44071964,44285850,41706505,35538124,28141396,23798485},
     {{10,800,4256773}}},
    {13,75900000,97100000,421000000,119000000,13945770,82582039,22646439,-96675972,-120159,
     {-774767,-120516,2456180,5735870,7639655,8038147,7252670},
     {42124345,43843200,44114874,39974149,31837113,18854143,12514417},
     {{4,520,1770139},{10,750,1702052}}},
    {15,67500000,93600000,417000000,119000000,12459148,82353437,23618602,-88317904,-793999,
     {1667958,2033101,3335502,5265353,6612493,6938290,6711209,6408059},
     {41890017,42848764,43886641,42846442,38782393,31996818,24597396,20064610},
     {{10,720,1857933},{10,750,3329482}}},
    {15,75100000,97100000,413000000,118000000,13244209,83243621,24593443,-89578361,-357923,
     {-388512,208001,2182002,4992905,7015988,7526101,7148238,6650561},
     {41421607,42673785,43927138,42276581,35863818,25659873,16075048,12259881},
     {{4,450,770184},{10,720,2741986}}}
};
typedef struct {int64_t v[8],d[8],alpha,beta;} FwFilter;
static int fw_dist(int d,int n){if(d<0)d=-d;return d<=n/2?d:n-d;}
static int64_t fw_abs(int64_t x){return x<0?-x:x;}

/* Construct V by rounding down each summand. T_j is the normalized
   Gram matrix of shifts multiplied by (2-[j=0])/n. The norm of
   sum T_j-I is bounded by its absolute row sum. */
static int fw_filter(FwFilter *a,int n,const int *v,int64_t l){
    int h=n/2,c[21];int64_t frame[8]={0},mx=0,rho=0;
    *a=(FwFilter){0};
    if(l<TR/16||l>TR)return 0;
    for(int j=0;j<=h;j++){
        if(fw_abs(v[j])>l)return 0;
        mx=d5f_mx(mx,fw_abs(v[j]));
        d5f_correlation(n,j,c);
        if(c[0]<=0)return 0;
        int64_t den=(int64_t)n*c[0];
        for(int i=0;i<=h;i++){
            int64_t z=(j?2LL:1LL)*c[i];
            frame[i]+=d5f_fl(TR*z,den);
            a->v[i]+=d5f_fl(v[j]*z,den);
        }
    }
    for(int i=0;i<=h;i++)rho+=(i?2:1)*(fw_abs(frame[i]-(i?0:TR))+h+1);
    if(rho>10000)return 0;
    a->alpha=mx+tr_h(mx,rho)+n*(h+1);
    /* d - V^2/l is positive semidefinite by diagonal dominance,
       with row sum of absolute errors at most 2n units. */
    a->beta=d5f_ce(a->alpha*a->alpha,l)+2*n;
    for(int i=0;i<=h;i++){
        int64_t z=0;
        for(int j=0;j<n;j++)z+=a->v[fw_dist(j,n)]*a->v[fw_dist(i-j,n)];
        a->d[i]=d5f_fl(z,l)+(i?0:n);
    }
    return a->alpha<=TR+20000&&a->beta<=TR+50000;
}
typedef struct {
    int64_t y[FW_GRID+1],err[FW_TREE];
    int lo[FW_TREE],hi[FW_TREE];
    int origin;
} FwAxis;
typedef struct FwDiag FwDiag;
typedef struct {
    FwDiag *diag;
    FwAxis tab[8];
    int n,idx[FW_N],depth,cycle,lower;
    int64_t a[8],b[8],goal,visits,calls;
} FwBound;
typedef struct {int node;int64_t v,w,y;} FwCell;
static int64_t fw_x(const FwAxis *a,int i){return (int64_t)(a->origin+i)*FW_GRID;}
static int64_t fw_z(int64_t x){return x*x/TR-TR/5;}
static int fw_tree(FwAxis *a,int node,int l,int r){
    if(node>=FW_TREE||l>r)return 0;
    a->lo[node]=l;a->hi[node]=r;
    if(r-l<=1){a->err[node]=0;return 1;}
    int m=(l+r)/2;int64_t e=0;
    for(int i=l+1;i<r;i++)e=d5f_mx(e,(r-l)*a->y[i]-(r-i)*a->y[l]-(i-l)*a->y[r]);
    a->err[node]=d5f_ce(e,r-l);
    return fw_tree(a,2*node,l,m)&&fw_tree(a,2*node+1,m,r);
}
/* Maximum of y(t)+p*t+q*z(t) on a grid subtree. The excess
   of the quadratic over its chord is at most (-q)_+ width^2/4. */
typedef struct {int i;int64_t best;} FwMax;
static int64_t fw_at(const FwAxis *a,int i,int64_t p,int64_t q){
    int64_t x=fw_x(a,i);
    return TR*a->y[i]+p*x+q*fw_z(x);
}
static void fw_seek(const FwAxis *a,int j,int64_t p,int64_t q,int64_t l,int64_t r,FwMax *res){
    int i=a->lo[j],k=a->hi[j],d=k-i;
    if(d<=1||d5f_mx(l,r)+TR*a->err[j]+d5f_mx(0,-q)*d*d/4<=res->best)return;
    int m=(i+k)/2;
    int64_t s=fw_at(a,m,p,q);
    if(s>res->best){res->best=s;res->i=m;}
    if(l>=r){
        fw_seek(a,2*j,p,q,l,s,res);fw_seek(a,2*j+1,p,q,s,r,res);
    }else{
        fw_seek(a,2*j+1,p,q,s,r,res);fw_seek(a,2*j,p,q,l,s,res);
    }
}
static FwMax fw_support(const FwAxis *a,int j,int64_t p,int64_t q){
    int i=a->lo[j],k=a->hi[j];int64_t l=fw_at(a,i,p,q),r=fw_at(a,k,p,q);
    FwMax m=l>=r?(FwMax){i,l}:(FwMax){k,r};
    fw_seek(a,j,p,q,l,r,&m);
    return m;
}
/* At a corner of [x0,x1] x [y0,y1], if the two derivatives of
   A x^2 + 2 C xy + y^2 point inward, it is a minimum by convexity.
   Coordinates use scale 10^4 and C uses TR. */
static int fw_miss(int64_t x0,int64_t x1,int64_t y0,int64_t y1,int A,int64_t c){
    for(int i=0;i<2;i++)for(int j=0;j<2;j++){
        int64_t x=i?x1:x0,y=j?y1:y0;
        if((i?-1:1)*(A*TR*x+c*y)<0||(j?-1:1)*(TR*y+c*x)<0)continue;
        return TR*(A*x*x+y*y)+2*c*x*y>1LL*A*TR*TR-c*c;
    }
    return 0;
}
/* Discard a grid box only when its one-step enlargement cannot contain
   a point whose interpolation would use a grid point of this box. */
static int fw_empty(const FwBound *s,const FwCell *box){
    int n=s->n,lo[FW_N],hi[FW_N];
    int64_t m=s->lower;
    for(int i=0;i<n;i++){
        const FwAxis *a=s->tab+s->idx[i];int j=box[i].node;
        lo[i]=a->origin+a->lo[j]-1;
        hi[i]=a->origin+a->hi[j]+1;
    }
    if(s->cycle&&fw_miss(lo[1],hi[1],lo[n-1],hi[n-1],1,-TR/2))return 1;
    for(int i=0;i<n;i++){
        int l=i?i-1:n-1,r=i+1<n?i+1:0;
        if((!s->cycle||(i&&r))&&fw_miss(lo[i],hi[i],lo[r],hi[r],1,m))return 1;
        if((!s->cycle||(i&&l&&r))&&
           fw_miss(lo[i],hi[i],lo[l]+lo[r],hi[l]+hi[r],3,2*m))return 1;
    }
    return 0;
}
/* Only active for a heptagon, with k exterior entries at squared
   product 1/4. Each trial q is a supporting line to a clipped square.
   The trial center affects the quality of the line, never its validity. */
struct FwDiag {
    const FwTest *t;
    const FwFilter *f[2];
    int64_t alpha[2],delta;
    int k;
};
enum { FD_Q=12000000, FD_R=4000000, FD_B=142000000, FD_C=128000000 };
static int64_t fw_tangent(FwBound *s,const FwCell *box){
    const FwDiag *d=s->diag;
    const FwTest *t=d->t;
    int64_t u=d->k*d->delta;
    for(int e=0;e<2;e++){
        const int64_t *v=d->f[e]->v;
        int64_t *a=e?s->b:s->a;
        int64_t l=e?t->b:t->l,cap=e?FD_C:FD_B,lim=e?FD_R:FD_Q;
        int64_t b=e?128000000-3750000*d->k-4LL*t->t/5:TR+25000000*d->k-t->s;
        int64_t y=0;
        for(int i=0;i<7;i++)for(int j=0;j<7;j++)
            y+=tr_l(v[fw_dist(i-j,7)],tr_l(e?box[i].w:box[i].v,e?box[j].w:box[j].v));
        int64_t h=b+y*TR/l;
        int64_t q=d5f_mn(lim,d5f_mx(-lim,h*TR/cap));
        for(int i=0;i<4;i++)a[i]=(i?0:d->alpha[e])-tr_h(TR-q,v[i]);
        u+=tr_h(l,d5f_ce(tr_h(cap,tr_h(q,q)),2)-tr_l(q,b));
    }
    return u;
}
/* Bound all coordinates at once by a supporting plane for the
   negative semidefinite part. The centers have no proof obligation
   other than their range. Coordinate steps just choose the next plane. */
static int fw_branch(FwBound *s,FwCell *box,int depth){
    if(++s->visits>5000000||depth>217)return 0;
    if(depth>s->depth)s->depth=depth;
    if(fw_empty(s,box))return 1;
    int n=s->n,split=-1;
    int64_t best=INT64_MAX;
    for(int round=0;round<8;round++){
        int64_t u=6*n,span=0;
        if(s->diag)u+=fw_tangent(s,box);
        split=-1;
        for(int i=0;i<n;i++){
            FwAxis *a=s->tab+s->idx[i];FwCell *c=box+i;
            int64_t g=0,h=0;
            for(int k=0;k<n;k++){
                int d=fw_dist(i-k,n);g+=s->a[d]*box[k].v;h+=s->b[d]*box[k].w;
            }
            g/=TR;h/=TR;
            FwMax m=fw_support(a,c->node,-2*g,-2*h);
            ++s->calls;
            u+=d5f_ce(m.best+g*c->v+h*c->w,TR);
            int size=a->hi[c->node]-a->lo[c->node];
            if(size>1){
                int64_t rank=d5f_mx(0,c->w+TR/5-tr_l(c->v,c->v))+size;
                if(rank>span){span=rank;split=i;}
            }
        }
        if(u<=s->goal)return 1;
        if(u<best)best=u;
        else if(round>=3)break;
        for(int i=0;i<n;i++){
            FwAxis *a=s->tab+s->idx[i];FwCell *c=box+i;
            int64_t g=0,h=0;
            for(int k=0;k<n;k++){
                int d=fw_dist(i-k,n);g+=s->a[d]*box[k].v;h+=s->b[d]*box[k].w;
            }
            g/=TR;h/=TR;
            FwMax m=fw_support(a,c->node,-2*g,-2*h);
            ++s->calls;
            int64_t x=fw_x(a,m.i),v=x-c->v,w=fw_z(x)-c->w,y=a->y[m.i]-c->y;
            int64_t gain=y-2*((g*v+h*w)/TR);
            int64_t cost=2*(tr_h(s->a[0],tr_h(v,v))+tr_h(s->b[0],tr_h(w,w)));
            if(gain<=0)continue;
            int64_t e=gain>=cost?TR:gain*TR/cost;
            c->v+=e*v/TR;c->w+=e*w/TR;c->y+=e*y/TR;
        }
    }
    /* If the trial center has two incompatible incident edges, first
       localize the wider of those two coordinates. This only changes
       the order of the exhaustive bisections. */
    if(s->cycle){
        int64_t x=box[1].v/FW_GRID,y=box[n-1].v/FW_GRID;
        if(fw_miss(x-2,x+2,y-2,y+2,1,-TR/2)){
            int widest=1;
            for(int j=1;j<n;j+=n-2){
                FwAxis *a=s->tab+1;
                int width=a->hi[box[j].node]-a->lo[box[j].node];
                if(width>widest){widest=width;split=j;}
            }
        }
    }
    if(split<0)return 0;
    FwCell child[FW_N];
    for(int side=0;side<2;side++){
        for(int j=0;j<n;j++)child[j]=box[j];
        FwCell *c=child+split;FwAxis *a=s->tab+s->idx[split];
        c->node=2*c->node+side;
        int j=(int)(c->v/FW_GRID)-a->origin;
        j=(int)d5f_mx(a->lo[c->node],d5f_mn(a->hi[c->node],j));
        c->v=fw_x(a,j);c->w=fw_z(c->v);c->y=a->y[j];
        if(!fw_branch(s,child,depth+1))return 0;
    }
    return 1;
}
static int64_t fw_poly(int64_t x,const int64_t *b,const int64_t *B){
    int64_t z=tr_l(x,x),Z=tr_h(x,x);
    return d5f_epoint(x,10,b,B)-d5f_fl(4*tr_l(z,z)-Z,3);
}
static int64_t fw_pair(const FwTest *t,int mode,int64_t *b,int64_t *B){
    int64_t dd=0;
    for(int i=0;i<FW_TERM;i++){
        int k=t->pair[i][0],r=t->pair[i][1];int64_t w=t->pair[i][2];
        if(!w)continue;
        if(k<2||k>10||(k&1)||r<0||r>1000||w<0||w>TR)return -1;
        int64_t den=1000000+r*r;
        int64_t num=w*(mode==0?1000000:mode==1?1000*r:r*r);
        b[k]+=d5f_fl(num,den);B[k]+=d5f_ce(num,den);
    }
    for(int k=1;k<=10;k++){if(B[k]>TR)return -1;dd+=B[k]*k*k*(k-1)*(k-1);}
    return dd;
}
static int64_t fw_outside(const FwTest *t){
    int64_t b[13]={0},B[13]={0};
    int64_t dd=fw_pair(t,0,b,B);
    if(dd<0)return INT64_MAX;
    int p=(41-t->n)/2;
    int64_t u=INT64_MIN;
    for(int64_t x=0;x<=TR50;x+=FW_GRID){
        int64_t z=fw_z(x);
        u=d5f_mx(u,fw_poly(x,b,B)+tr_h(t->l,x*x/TR)+tr_h(t->b,tr_h(z,z)));
    }
    u+=d5f_ce(dd+16LL*TR,8LL*TR);
    int64_t a=fw_poly(TR,b,B);
    return p*(a+t->l+tr_h(t->b,64000000)-2*tr_l(t->l,t->s)-tr_l(t->b,8LL*t->t/5))
        +5*tr_h(t->l,tr_h(t->s,t->s))+14*tr_h(t->b,tr_h(t->t,t->t))+(p-1)*p*u;
}
/* A mixed word has an arbitrary initial position, direction and
   common sign. Keep the lexicographically greatest of the ternary
   words under these operations. Adjacent equal outer letters are
   impossible by the norm of the sum of the two cycle vertices. */
static int fw_words(FwBound *s,int *word,int j){
    int n=s->n;
    if(j<n){
        for(int k=-1;k<=1;k++){
            if(k&&((j&&word[j-1]==k)||(j==n-1&&word[0]==k)))continue;
            word[j]=k;
            if(!fw_words(s,word,j+1))return 0;
        }
        return 1;
    }
    for(int i=0;i<n;i++)for(int dir=-1;dir<=1;dir+=2)
        for(int sign=-1;sign<=1;sign+=2)for(int k=0;k<n;k++){
            int x=sign*word[(i+n+dir*k)%n];
            if(x>word[k])return 1;
            if(x<word[k])break;
        }
    FwCell box[FW_N];
    for(int i=0;i<n;i++){
        int d=word[i]+1;
        s->idx[i]=d;FwAxis *a=s->tab+d;
        int u=word[i]<0?0:word[i]>0?a->hi[1]:a->hi[1]/2;
        int64_t v=fw_x(a,u);
        box[i]=(FwCell){1,v,fw_z(v),a->y[u]};
    }
    if(!s->diag)return fw_branch(s,box,0);
    for(int k=0;k<=16;k++) {
        FwCell test[FW_N];
        s->diag->k=k;
        for(int j=0;j<n;j++)test[j]=box[j];
        if(!fw_branch(s,test,0))return 0;
    }
    return 1;
}
static FwBound fw_scratch;
static int fw_row_impl(const FwTest *t,int mode,const FwFilter *r,const FwFilter *z,int64_t goal,int verbose,FwDiag *diag){
    fw_scratch.diag=diag;
    int n=t->n,h=n/2;
    int64_t b[13]={0},B[13]={0};
    int64_t dd=fw_pair(t,mode,b,B);
    if(dd<0)return 0;
    int64_t ax=mode==1?r->alpha:r->beta,az=mode==1?z->alpha:z->beta;
    fw_scratch.n=n;fw_scratch.depth=0;fw_scratch.visits=fw_scratch.calls=0;fw_scratch.cycle=mode==2;fw_scratch.lower=t->m;
    if(diag){
        ax=diag->alpha[0]=tr_h(ax,112000000)+8;
        az=diag->alpha[1]=tr_h(az,112000000)+8;
    }
    int64_t norm=0;
    for(int i=0;i<=h;i++){
        fw_scratch.a[i]=(i?0:ax)-(mode==1?r->v[i]:r->d[i]);
        fw_scratch.b[i]=(i?0:az)-(mode==1?z->v[i]:z->d[i]);
        norm+=(i?2:1)*(fw_abs(fw_scratch.a[i])+fw_abs(fw_scratch.b[i]));
    }
    if(norm>6LL*TR||fw_scratch.a[0]<0||fw_scratch.b[0]<0)return 0;
    fw_scratch.goal=goal-n*d5f_ce(dd+96LL*TR,8LL*TR)-(diag?240:0);
    FwCell box[FW_N];
    for(int d=0;d<=(mode==1?2:h);d++){
        int64_t l=-TR50,u=TR50,x=t->m;
        if(mode==1){
            int64_t t=x<=75500000?41000000:35000000;
            if(2*t*t<=TR*(TR-x))return 0;
            if(!d)u=-t;
            if(d==1){l=-t;u=t;}
            if(d==2)l=t;
        }
        if(mode==2){
            if(d==0)l=u=TR;
            if(d==1){l=-d5f_mn(t->hi,d5p3_mate_up(x));u=-x;}
            if(d==2)l=d5f_mx(l,2*tr_l(x,x)-TR);
            if(d==3){
                l=d5f_mx(l,d5f_fl((2*x-TR)*(2*x-TR),4*(TR-x))-TR);
                u=d5f_mn(u,3*x-4*tr_l(x,tr_l(x,x)));
            }
        }
        FwAxis *a=fw_scratch.tab+d;
        a->origin=(int)d5f_fl(l,FW_GRID);
        int hi=(int)d5f_ce(u,FW_GRID)-a->origin;
        if(l>u||hi<0||hi>FW_GRID)return 0;
        for(int i=0;i<=hi;i++){
            int64_t v=fw_x(a,i),w=fw_z(v);
            a->y[i]=fw_poly(v,b,B)+tr_h(ax,v*v/TR)+tr_h(az,tr_h(w,w));
            if(mode==2)a->y[i]-=2*tr_l(t->s,tr_l(v,r->v[d]))+2*tr_l(t->t,tr_l(w,z->v[d]));
            if(fw_abs(a->y[i])>10LL*TR)return 0;
        }
        if(!fw_tree(a,1,0,hi))return 0;
    }
    if(mode==2)for(int i=0;i<n;i++){
        int d=fw_dist(i,n);
        fw_scratch.idx[i]=d;
        FwAxis *a=fw_scratch.tab+d;int id=a->hi[1]/2;
        box[i]=(FwCell){1,fw_x(a,id),fw_z(fw_x(a,id)),a->y[id]};
    }
    int word[FW_N]={0};
    int ok=mode==1?fw_words(&fw_scratch,word,0):fw_branch(&fw_scratch,box,0);
    if(verbose)printf("WORD n%d m%d mode%d goal%lld visits%lld support%lld depth%d ok%d\n",
        n,t->m,mode,(long long)goal,(long long)fw_scratch.visits,(long long)fw_scratch.calls,fw_scratch.depth,ok);
    fflush(stdout);
    return ok;
}
static int fw_row(const FwTest *t,int mode,const FwFilter *r,const FwFilter *z,int64_t goal,int verbose){
    return fw_row_impl(t,mode,r,z,goal,verbose,0);
}
static int fw_test(const FwTest *t,int verbose){
    int n=t->n;
    if(n<7||n>15||!(n&1)||t->m<TQ_FLOOR*100000||t->hi<t->m||t->hi>97100000||t->m>86000000||
       t->s<0||t->s>5*TR||t->t<0||t->t>2*TR||
       fw_abs(t->mix)>3*TR||fw_abs(t->cyc)>3*TR||t->gap>=0||t->gap<-TR)return 0;
    FwFilter a,b;
    if(!fw_filter(&a,n,t->v,t->l)||!fw_filter(&b,n,t->w,t->b))return 0;
    int64_t out=fw_outside(t);if(out==INT64_MAX)return 0;
    int64_t mix=t->mix-t->gap/(2*(41-n)),cyc=t->cyc-46LL*t->gap/(100*n);
    int64_t total=out+(41-n)*mix+n*cyc;
    if(verbose)printf("WORD n%d m%d hi%d bound%lld external%lld\n",n,t->m,t->hi,(long long)total,(long long)out);
    fflush(stdout);
    return total<0&&fw_row(t,1,&a,&b,mix,verbose)&&fw_row(t,2,&a,&b,cyc,verbose);
}

/* These are strict bounds, available to the census only after fw_proof. */
static int fw_min_cap(int n){
    return n>=7&&n<=15&&(n&1)?fw_data[n-6].m/100000:867;
}
static int fw_max_floor(int n){
    return n>=7&&n<=15&&(n&1)?fw_data[n-7].hi/100000:0;
}
static int fw_controls(void){
    if(!fw_miss(-9100,-9000,-9200,-9000,1,-TR/2)||
       fw_miss(-10000,-10000,-5000,-5000,1,-TR/2)||
       !fw_miss(4900,5000,4900,5000,1,67500000)||
       fw_miss(4900,5000,-5000,-4900,1,67500000)||
       !fw_miss(4900,5000,-100,100,3,168000000)||
       fw_miss(-5000,5000,-10000,10000,3,168000000))return 0;
    FwTest t=fw_data[0];
    if(!fw_test(&t,0))return 0;
    t.hi=84000000;
    if(fw_test(&t,0))return 0;
    t=fw_data[0];t.mix-=1000000;
    if(fw_test(&t,0))return 0;
    t=fw_data[0];t.pair[0][2]=-1;
    if(fw_test(&t,0))return 0;
    t=fw_data[0];t.cyc+=1000000;
    if(fw_test(&t,0))return 0;
    t=fw_data[0];t.w[0]=t.b+1;
    if(fw_test(&t,0))return 0;
    puts("Projection controls passed. Rejected a wider edge interval, a smaller mixed bound, a negative harmonic weight, a nonnegative total and an out-of-range filter.");
    return 1;
}
static int fw_proof_length(int n,int verbose){
    if(sizeof(fw_data)/sizeof(fw_data[0])!=10||n<7||n>15||!(n&1))return 0;
    const FwTest *lo=fw_data+(n-7),*hi=lo+1;
    if(lo->n!=n||hi->n!=n||lo->m!=TQ_FLOOR*100000||hi->hi!=97100000||
       fw_min_cap(n)*100000!=hi->m||fw_max_floor(n)*100000!=lo->hi||
       !fw_test(lo,verbose)||!fw_test(hi,verbose))return 0;
    if(verbose)printf("BOX projection words n%d min_below=%d/1000 max_above=%d/1000\n",n,fw_min_cap(n),fw_max_floor(n));
    return 1;
}
static int fw_proof(void){
    for(int n=7;n<=15;n+=2)if(!fw_proof_length(n,1))return 0;
    return 1;
}
#endif
