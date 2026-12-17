/* Independent C11 replay of signed root extensions. Positions here are
   scaled to norm squared 8. A vertex on a grid of mesh 1/q stores its
   numerator, so all comparisons, including the strict ones, are integral. */
enum { RC_LIMIT=65536, RC_STATES=1048576, RC_ORBITS=368 };
typedef struct { int i,j,s; } RcRoot;
typedef struct { int8_t x[5]; int d; unsigned mask; } RcPt;
typedef struct {
    int q,base[5],wide,pivot,n,free_axes;
    unsigned yes,no,must,may;
    RcPt v[32];
    unsigned omit[10],sliced;
} RcCell;
typedef struct { int n;RcCell *a; } RcList;
typedef struct {
    RcRoot root[20];
    unsigned w,spare,paired[20];
    unsigned char closed[RC_ORBITS];
    int double_flips;
    /* Save the certified dependencies entering the first file with
       each exchange kind. Mutations change the exchange itself, so
       files preceding its file would have identical replay states. */
    struct {int file;unsigned char closed[RC_ORBITS];} before[3];
    int slices;
    int atoms,peak,tests;
    unsigned axis_cuts,grid_cuts;
    unsigned long long same,total,folds;
    int proofs;
    RcList x,y,*sub;
    int products;
    unsigned long long pieces,exchanges,removed,joint;
} RcCheck;
static unsigned short rc_seen[RC_STATES];
static int rc_next[RC_LIMIT];

static int rc_bits(uint64_t m){
    int n=0;
    for(;m;m&=m-1)++n;
    return n;
}
static int rc_dot(const RcPt *x,const RcPt *y){
    int s=0;
    for(int i=0;i<5;++i)s+=x->x[i]*y->x[i];
    return s;
}
static int rc_a(const RcCheck *g,int k,const RcPt *x){
    const RcRoot *r=&g->root[k];
    const int v=x->x[r->i]+r->s*x->x[r->j];
    return (g->w>>k)&1u?v:-v;
}
static int rc_atom(const RcCell *a){return a->n==1&&!a->v[0].d;}
static int rc_add(RcList *list,const RcCell *c){
    if(list->n>=RC_LIMIT)return 0;
    list->a[list->n++]=*c;
    return 1;
}
/* The producer exhausts the signed coordinate permutations. Here make
   the orbits by traversing four adjacent swaps and one sign change. */
static unsigned rc_moves[5][2][1024];
static void rc_frame_roots(RcRoot root[20]){
    int num=0;
    for(int b=1;b<5;++b)for(int a=0;a<b;++a)
        for(int z=-1;z<=1;z+=2)root[num++]=(RcRoot){b,a,z};
}
static int rc_orbits(RcCheck *g,unsigned *rep,int *sizes){
    unsigned (*map)[2][1024]=rc_moves;
    memset(rc_moves,0,sizeof rc_moves);
    rc_frame_roots(g->root);
    for(int k=0;k<5;k++)for(int i=0;i<20;i++)for(int d=0;d<2;d++){
        int x[5]={0};
        const RcRoot r=g->root[i];
        x[r.i]=d?1:-1;x[r.j]=x[r.i]*r.s;
        if(!k)x[0]=-x[0];
        else{int u=x[k];x[k]=x[k-1];x[k-1]=u;}
        int h=0;
        for(int j=0;j<20;j++){
            const RcRoot t=g->root[j];
            if(x[t.i]*x[t.j]!=t.s)continue;
            ++h;
            if(x[t.i]>0)for(int m=0;m<1024;m++)if(((m>>(i%10))&1)==d)
                map[k][i/10][m]|=1u<<j;
        }
        if(h!=1)return 0;
    }
    memset(rc_seen,0,sizeof rc_seen);
    int count=0;
    for(unsigned w=0;w<RC_STATES;w++)if(!rc_seen[w]){
        unsigned orbit[3840];
        if(count>=RC_ORBITS)return 0;
        orbit[0]=w;rc_seen[w]=(unsigned short)(count+1);
        int n=1;
        for(int t=0;t<n;t++)for(int k=0;k<5;k++){
            unsigned v=map[k][0][orbit[t]&1023u]|map[k][1][orbit[t]>>10];
            if(!rc_seen[v]){
                if(n==3840)return 0;
                rc_seen[v]=(unsigned short)(count+1);orbit[n++]=v;
            }
        }
        rep[count]=w;sizes[count++]=n;
    }
    return count==RC_ORBITS;
}
/* The maximum and minimum coordinates of two points are numbered
   0 and 1. The other possible hole meets 0 or 1 at coordinate 2.
   All endpoints include their boundary. */
enum { RF_Q=16384 };
typedef struct { int a[5],b[5]; } RfBox;
static void rf_raise(int *x,int y){if(*x<y)*x=y;}
static void rf_lower(int *x,int y){if(*x>y)*x=y;}
static int rf_skip(int i,int j,int side){
    return (!j&&i==1)||(side!=3&&i==2&&j==(side!=0));
}
static int rf_trim(RfBox *u,int side,int h){
    int *a=u->a,*b=u->b;
    for(int pass=0;pass<2;++pass){
        if(side==2){rf_raise(a+2,a[1]+RF_Q);rf_lower(b+1,b[2]-RF_Q);}
        rf_raise(a,a[1]+RF_Q);
        rf_lower(b+1,b[0]-RF_Q);
        for(int i=2;i<5;++i){
            int d=rf_skip(i,0,side)?2*RF_Q:RF_Q;
            int e=rf_skip(i,1,side)?2*RF_Q:RF_Q;
            rf_raise(a+i,a[1]);rf_lower(b+i,b[0]);
            rf_raise(a+i,a[0]-d);rf_lower(b+i,b[1]+e);
            rf_lower(b,b[i]+d);rf_raise(a+1,a[i]-e);
            rf_raise(a,a[i]);rf_lower(b+1,b[i]);
        }
        for(int i=0;i<5;++i)for(int j=0;j<5;++j)if(i!=j)
            rf_raise(a+i,-RF_Q-b[j]);
    }
    int64_t hi=0,lo=0,v=0;int s=0,t=0;
    for(int i=0;i<5;++i){
        if(a[i]>b[i])return 0;
        s+=a[i];t+=b[i];
        int r=a[i]>-b[i]?a[i]:-b[i],z=b[i]>-a[i]?b[i]:-a[i];
        if(r>0)lo+=(int64_t)r*r;
        hi+=(int64_t)z*z;
        for(int j=0;j<i;++j){
            int d=b[i]-a[j],e=b[j]-a[i];if(e>d)d=e;
            if(!rf_skip(i,j,side)&&d>RF_Q)d=RF_Q;
            v+=(int64_t)d*d;
        }
    }
    const int64_t q=(int64_t)RF_Q*RF_Q;
    return lo<=2*q&&hi>=2*q&&100000000*v>=(1000000000-h*h)*q&&
           s*10000<=h*RF_Q&&t*10000>=-h*RF_Q;
}
/* y is close to the pole (0,-1,1,0,0) after swapping. The
   coefficient of s in the lower bound for x.y-1 suffices. */
static int rf_pole(const RfBox *x,const RfBox *y){
    if(y->b[1]>-15*RF_Q/16||y->b[2]>RF_Q/8)return 0;
    int m=4*(x->a[0]-RF_Q)+7*(x->a[1]+RF_Q);
    for(int i=3;i<5;++i)m+=x->a[i]*(x->a[i]<0?4:3);
    int slack=x->a[2]-x->b[1]-RF_Q;
    return m+(slack>0?32*slack:0)>=0;
}
static int rf_separate(RfBox x,RfBox y,int side,int height,unsigned long long *calls){
    ++*calls;
    if(!rf_trim(&x,side,height)||!rf_trim(&y,side,height))return 1;
    if(side==2&&(rf_pole(&x,&y)||rf_pole(&y,&x)))return 1;
    if(side==2&&x.b[1]<=-7*RF_Q/8&&y.b[1]<=-7*RF_Q/8&&
       x.b[2]<=RF_Q/4&&y.b[2]<=RF_Q/4)return 1;
    int64_t sep=0,dot=0;
    int best=0,k=-1;
    for(int i=0;i<5;++i){
        int j=side==2&&(i==0||i==2)?2-i:i;
        int a=x.a[i],b=x.b[i],c=y.a[j],d=y.b[j];
        int h=b-c>d-a?b-c:d-a;
        sep+=(int64_t)h*h;
        int64_t m=(int64_t)a*c;
        if((int64_t)b*c<m)m=(int64_t)b*c;
        if((int64_t)a*d<m)m=(int64_t)a*d;
        if((int64_t)b*d<m)m=(int64_t)b*d;
        dot+=m;
        if(b-a>best){best=b-a;k=i;}
        if(d-c>best){best=d-c;k=j+5;}
    }
    if(sep<2LL*RF_Q*RF_Q||dot>1LL*RF_Q*RF_Q)return 1;
    if(best<=1){
        for(int j=0;j<5;++j)printf(" (%d,%d)",x.a[j],y.a[j]);
        puts(" unresolved");return 0;
    }
    if(k>=5){RfBox z=x;x=y;y=z;k-=5;}
    RfBox z=x;
    z.a[k]=x.b[k]=x.a[k]+best/2;
    return rf_separate(x,y,side,height,calls)&&rf_separate(z,y,side,height,calls);
}
/* Use the unnormalized U_j on S^3. F=(1000t-p)(10t+7)^2.
   All but possibly one of the eleven heights are >= h/(1000 sqrt(10)).
   The exceptional height has numerator >=1890. */
static int rf_cap(int h,int p,int extra){
    if(h<=0||h>=2000||p<=0||p>=200)return 0;
    int c0=35000-74*p,c2=(140000-100*p)/4;
    int c1twice=50000+49000-140*p;
    if(c0<=0||c1twice<=0||c2<=0)return 0;
    if(1000LL*(5000000-h*h)>(int64_t)p*(10000000-h*h))return 0;
    int price=0;
    if(extra){
        int64_t v=5000000-1890*h;
        if(25*v*v>(int64_t)(10000000-h*h)*(10000000-1890*1890))return 0;
        price=20*(200-p)*81;
    }
    return 121*c0>11*(1000-p)*289+price;
}
/* Change signs on the axes to make every sum root negative.
   The paired roots must all become differences in the same chart. */
/* A hole goes from its maximal allowed high end to its low end.
   A second violation forces the two cross gaps with the assigned
   extreme hole. Thus no disjoint violation is possible if no edge
   has BOTH outdegree two at its tail and indegree two at its head. */
static int rf_chart(const RcCheck *g,unsigned w,unsigned mask){
    int result=0;
    for(unsigned t=0;t<32;++t){
        int hit=1,out[5]={0},in[5]={0},adj[5][5]={{0}},edges=0,extra=0;
        for(unsigned j=0;j<20&&hit;++j){
            RcRoot r=g->root[j];
            int x=(t>>r.i)&1u?-1:1,y=(t>>r.j)&1u?-1:1;
            int sign=(w>>j)&1u?x:-x;
            if(x==r.s*y){
                /* Retain the negative sum. Its opposite, if also
                   present, is counted among the remaining points. */
                if((mask>>j)&1u)++extra;
                else if(sign>0)hit=0;
            }else if(!((mask>>j)&1u)){
                int u=sign>0?r.j:r.i,v=sign>0?r.i:r.j;
                ++out[u];++in[v];adj[u][v]=1;++edges;
            }
        }
        if(!hit||edges+rc_bits(mask)!=10+extra)continue;
        if(!extra)result|=1;
        int up=0,down=0,bad=0;
        for(int i=0;i<5;++i){
            if(in[i]>2||out[i]>2)bad=1;
            up+=out[i]==2;down+=in[i]==2;
            for(int j=0;j<5;++j)
                if(adj[i][j]&&out[i]>1&&in[j]>1)bad=1;
        }
        if(!bad&&edges<=6){
            int shift=extra?3:0;
            if(!down)result|=2<<shift;
            else if(!up&&down<=2)result|=4<<shift;
            else if(down==1)result|=8<<shift;
        }
    }
    return result;
}
/* Twice (1000t-p) times the square in the U basis. The coefficient
   of U_0 is the constant term in the addition formula. */
static int rf_sos(int d,int h,int p,int emit){
    if(d<2||d>3||h<1890||h>=2000||p<1||p>=200)return 0;
    const int b[4]={10000,7320,1,1};
    int64_t c[8]={0};
    for(int i=0;i<=d;++i)for(int j=0;j<=d;++j)
        for(int k=abs(i-j);k<=i+j;k+=2){
            int64_t u=(int64_t)b[i]*b[j];
            c[k]-=2*p*u;
            if(k)c[k-1]+=1000*u;
            c[k+1]+=1000*u;
        }
    int64_t f=0;
    for(int k=0;k<=2*d+1;++k){
        if(c[k]<=0)return 0;
        f+=(k+1)*c[k];
    }
    if(emit)printf("ROOT_SOS degree=%d h=%d p=%d constant=%lld diagonal=%lld slack=%lld\n",
                   2*d+1,h,p,(long long)c[0],(long long)f,(long long)(11*c[0]-f));
    return 1000LL*(5000000-h*h)<=(int64_t)p*(10000000-h*h)&&11*c[0]>f;
}
/* Weighted addition formula for 11 points. There are z exceptions
   at height 1.890 and n ordinary points. The respective weights
   are b and a. All products use fixed denominators of 10000. */
static int rf_mixed(int z,int damage){
    if(z!=1&&z!=2)return 0;
    const int n=11-z,a=z==1?1:11,b=z==1?1:10;
    const int64_t h=z==1?19840:19995,k=18900;
    const int64_t u=z==1?24624:24498,v=25353;
    const int p=(z==1?1755:1670)-damage,r=z==1?2005:1966,l=2222;
    if(h*h+u*u>1000000000||k*k+v*v>1000000000)return 0;
    if(10000*(500000000-h*h)>p*(1000000000-h*h)||
       10000*(500000000-h*k)>r*u*v||
       10000*(500000000-k*k)>l*(1000000000-k*k))return 0;
    /* F=(10000t-p)(1000t+d)^2. Check the constant and the
       signs of U1,U2. The U3 coefficient is always positive. */
    const int d=z==1?700:684;
    int64_t c=5000000LL*d-(int64_t)p*(250000+d*d);
    if(c<=0||10000LL*(500000+d*d)<=2000LL*p*d||20000*d<=1000*p)return 0;
    int64_t f=(int64_t)(10000-p)*(1000+d)*(1000+d);
    int64_t x=(int64_t)(r-p)*(d+(r+9)/10)*(d+(r+9)/10);
    int64_t y=(int64_t)(l-p)*(d+(l+9)/10)*(d+(l+9)/10);
    int64_t gain=c*(n*a+z*b)*(n*a+z*b)-f*(n*a*a+z*b*b)-
        2*n*z*a*b*x-z*(z-1)*b*b*y;
    if(!damage)printf("ROOT_MIX exceptions=%d p=%d r=%d l=%d surplus=%lld\n",z,p,r,l,(long long)gain);
    return gain>0;
}
static int rf_form_proof(void){
    for(int d=2;d<=3;++d)
        if(!rf_sos(d,1972,182,1)||rf_sos(d,1972,183,0)||rf_sos(d,1971,182,0))return 0;
    for(int i=1;i<=2;++i)if(!rf_mixed(i,0)||rf_mixed(i,2))return 0;
    return 1;
}
static int rf_holes(int forms){
    if(!rf_cap(1974,181,0)||!rf_cap(1990,173,1)||
       rf_cap(1974,180,0)||rf_cap(1974,181,1))return 0;
    RfBox b;
    for(int i=0;i<5;++i){b.a[i]=-3*RF_Q/2;b.b[i]=3*RF_Q/2;}
    int valid=1;
    for(int side=0;side<4;++side){
        unsigned long long nodes=0;
        const int original[4]={19740,18900,19900,19900};
        const int extended[4]={19840,18900,19995,19995};
        int ok=rf_separate(b,b,side,forms?extended[side]:original[side],&nodes);
        printf("ROOT_HOLE side=%d nodes=%llu pass=%d\n",side,nodes,ok);
        if(!ok)valid=0;
    }
    return valid;
}
/* The free signs on paired lines carry no extra information. Act on a
   face by applying the affine action to its base and its opposite
   vertex. Their xor is the transported mask. */
typedef struct {uint64_t key,weight; unsigned size; int chart;} RfClass;
typedef struct {int used; RfClass c[2048];} RfClasses;
static unsigned rf_move(int k,unsigned a){
    return rc_moves[k][0][a&1023u]|rc_moves[k][1][a>>10];
}
static int rf_classify(RfClasses *v,const RcCheck *g,unsigned w,unsigned m,int weight){
    uint64_t q[3840],seen[8192]={0},key=UINT64_MAX;
    int n=0;
    for(int i=-1;i<n;++i){
        unsigned a=i<0?w:(unsigned)(q[i]&(RC_STATES-1));
        unsigned b=a^(i<0?m:(unsigned)(q[i]>>20));
        for(int k=0;k<(i<0?1:5);++k){
            unsigned x=i<0?a:rf_move(k,a),y=i<0?b:rf_move(k,b);
            unsigned mask=x^y;
            uint64_t u=((uint64_t)mask<<20)|(x&~mask);
            unsigned j=(unsigned)((u*UINT64_C(11400714819323198485))>>51);
            while(seen[j]&&seen[j]!=u)j=(j+1)&8191;
            if(!seen[j]){
                if(!u||n==3840)return 0;
                seen[j]=u;q[n++]=u;
                if(u<key)key=u;
            }
        }
    }
    int p=rc_bits(m);
    if(!n||3840%n||rc_bits((unsigned)(key>>20))!=p)return 0;
    int j=0;
    while(j<v->used&&v->c[j].key<key)++j;
    if(j==v->used||v->c[j].key!=key){
        if(v->used==2048)return 0;
        for(int l=v->used++;l>j;--l)v->c[l]=v->c[l-1];
        v->c[j]=(RfClass){key,0,(unsigned)n,rf_chart(g,w,m)};
    }
    if(v->c[j].size!=(unsigned)n||v->c[j].chart!=rf_chart(g,w,m))return 0;
    v->c[j].weight+=(unsigned)weight;
    return 1;
}
static int rf_classes(const RfClasses *v){
    for(int p=7;p>=6;--p){
        unsigned total=0,types=0,flat=0,inchart=0,proofs=0,excluded=0;
        for(int j=0;j<v->used;++j){
            RfClass a=v->c[j];
            unsigned m=(unsigned)(a.key>>20),w=(unsigned)(a.key&(RC_STATES-1));
            if(rc_bits(m)!=p)continue;
            if(a.weight!=((uint64_t)a.size<<p))return 0;
            printf("ROOT_FORM p=%d base=%05x mask=%05x faces=%u stabilizer=%u sum_chart=%d cover=%d\n",
                   p,w,m,a.size,3840/a.size,a.chart&1,a.chart>>1);
            if(a.chart>1){++proofs;excluded+=a.size;}
            ++types;total+=a.size;
            if(a.chart&1){++flat;inchart+=a.size;}
        }
        printf("ROOT_FORMS p=%d classes=%u faces=%u sum_classes=%u sum_faces=%u proved=%u excluded=%u left=%u\n",
               p,types,total,flat,inchart,proofs,excluded,total-excluded);
    }
    return 1;
}
/* The 1 entries are exclusions established before this calculation.
   A facial mask is allowed iff the whole Boolean interval below it
   avoids these entries, including the empty and the full switch. */
static int rc_faces(const char *closed,int *limit,RfClasses *classes){
    if(strlen(closed)!=RC_ORBITS||strspn(closed,"01")!=RC_ORBITS||!strchr(closed,'0'))return 2;
    if(!rf_holes(classes!=NULL)||(classes&&!rf_form_proof()))return 1;
    unsigned long long weighted[3]={0},lower[2][2]={{0}};
    unsigned charts[3]={0};
    RcCheck g={0}; unsigned rep[RC_ORBITS];int size[RC_ORBITS];
    if(!rc_orbits(&g,rep,size))return 1;
    unsigned char *ok=malloc(RC_STATES);
    if(!ok)return 1;
    int count=0,signs=0,bound=0;
    for(int i=0;i<RC_ORBITS;++i)if(closed[i]=='0'){
        const unsigned w=rep[i];
        unsigned sites[20],allowed=0,face=0,top=0;
        int d=0,best=-1;
        for(unsigned j=0;j<20;++j)if(closed[rc_seen[w^(1u<<j)]-1]=='0'){
            sites[d++]=1u<<j;allowed|=1u<<j;
        }
        unsigned n=0;
        for(unsigned m=0;;m=(m-allowed)&allowed){
            int live=closed[rc_seen[w^m]-1]=='0';
            for(int j=0;j<d&&live;++j)
                if(m&sites[j])live=ok[m^sites[j]];
            ok[m]=(unsigned char)live;
            if(live){
                int p=rc_bits(m);++n;
                if(classes&&(p==4||p==5)){
                    int z=rf_chart(&g,w,m);
                    lower[p-4][0]+=(unsigned)size[i];
                    if(z>1)lower[p-4][1]+=(unsigned)size[i];
                }
                if(classes&&(p==6||p==7)&&!rf_classify(classes,&g,w,m,size[i])){
                    free(ok);return 1;
                }
                if(p>=8){
                    if(p>10||!(rf_chart(&g,w,m)&1)){
                        fprintf(stderr,"ROOT_UNRESOLVED word=%05x paired=%05x\n",w,m);
                        free(ok);return 1;
                    }
                    ++charts[p-8];weighted[p-8]+=(unsigned)size[i];
                }
                if(p>best){best=p;top=0;face=m;}
                if(p==best)++top;
            }
            if(m==allowed)break;
        }
        /* Check the optimum witness by enumerating its vertices directly. */
        for(unsigned m=face;;m=(m-1u)&face){
            if(closed[rc_seen[w^m]-1]!='0'){free(ok);return 1;}
            if(!m)break;
        }
        if(best<0||best!=rc_bits(face)||!top){free(ok);return 1;}
        printf("ROOT_FACE i=%d word=%05x single=%d faces=%u max_pairs=%d count=%u witness=%05x\n",
               i,w,d,n,best,top,face);
        ++count;signs+=size[i];if(best>bound)bound=best;
    }
    free(ok);
    for(int p=8;p<=10;++p){
        if(weighted[p-8]&((1u<<p)-1u))return 1;
        printf("ROOT_CHART pairs=%d representative_masks=%u incidences=%llu faces=%llu\n",
               p,charts[p-8],weighted[p-8],weighted[p-8]>>p);
    }
    if(classes&&!rf_classes(classes))return 1;
    if(classes)for(int p=5;p>=4;--p){
        unsigned long long total=lower[p-4][0],cut=lower[p-4][1];
        if((total|cut)&((1u<<p)-1u))return 1;
        printf("ROOT_SMALL p=%d faces=%llu excluded=%llu left=%llu\n",
               p,total>>p,cut>>p,(total-cut)>>p);
    }
    *limit=bound>7?7:bound;
    printf("ROOT_FACES open=%d signs=%d switch_max=%d geometric_max=%d excluded_orbits=0\n",
           count,signs,bound,*limit);
    return 0;
}
static int rc_vertex(const RcCheck *g,const RcCell *a,RcPt *v){
    v->d=rc_dot(v,v)-8*a->q*a->q;v->mask=0;
    if(a->pivot>=0){
        int z=abs(v->x[a->pivot]);
        for(int i=0;i<5;i++){
            int x=abs(v->x[i]);
            if((a->wide>>i)&1){if(x+z<2*a->q)return 0;}
            else if(x>z)return 0;
        }
    }
    for(int k=0;k<20;k++){
        int x=rc_a(g,k,v);
        unsigned bit=1u<<k;
        if(x>2*a->q||((a->yes&bit)&&x> -2*a->q))return 0;
        if(x< -2*a->q)v->mask|=bit;
    }
    return !(v->mask&a->no);
}
/* A lower bound for a bilinear or linear form is the affine function
   lambda*d. The endpoint with lambda>0 is enough because the mean of
   d over the corner representation is strictly positive. */
typedef struct { int64_t l,p,h,q; } RcSlope;
static int rc_fit(RcSlope *s,int64_t d,int64_t f){
    if(!d)return f>=0;
    if(d<0){
        if(-f*s->p> -d*s->l){s->l=-f;s->p=-d;}
    }else if(f*s->q<d*s->h){s->h=f;s->q=d;}
    return s->h>0&&s->h*s->p>=s->l*s->q;
}
static int rc_corners(RcCheck *g,RcList *out,RcCell *a){
    unsigned force=0xfffffu,possible=0;
    int high=0,low=0;
    a->may=0;a->n=a->free_axes=0;
    for(unsigned bit=0;bit<32;++bit){
        RcPt v={0};
        for(int i=0;i<5;i++)v.x[i]=(int8_t)(a->base[i]+(int)(bit>>i&1u));
        if(!rc_vertex(g,a,&v))continue;
        a->v[a->n++]=v;
        if(v.d>0){
            high=1;
            force&=v.mask;
            for(int j=0;j<20;j++)if(rc_a(g,j,&v)<= -2*a->q)possible|=1u<<j;
        }
    }
    if(rc_atom(a)){
        a->may=a->v[0].mask;
        if(a->must&~a->may)return 1;
        a->must=a->may;
        return a->must&&rc_add(out,a);
    }
    if(!high||(a->must&~possible))return 1;
    a->must|=force;
    a->yes|=a->must;a->no|=0xfffffu^possible;
    int m=0,near=0;
    for(int i=0;i<5;i++){
        int b=a->base[i]+(a->base[i]<0);
        near+=b*b;
    }
    if(near>=8*a->q*a->q)return 1;
    for(int i=0;i<a->n;i++){
        RcPt v=a->v[i];
        if(!rc_vertex(g,a,&v))continue;
        low|=v.d<2;
        a->may|=v.mask;
        a->v[m++]=v;
    }
    a->n=m;
    if(!low||(a->must&~a->may))return 1;
    int min_d=a->v[0].d;
    unsigned moving=0;
    for(int i=1;i<m;i++){
        if(a->v[i].d<min_d)min_d=a->v[i].d;
        for(int j=0;j<5;j++)if(a->v[i].x[j]!=a->v[0].x[j])moving|=1u<<j;
    }
    a->free_axes=rc_bits(moving);
    if(4*min_d>a->free_axes)return 1;
    for(int i=0;i<m;i++)if(a->v[i].d==1){
        int j=0;
        for(;j<m;j++)if(rc_dot(a->v+i,a->v+j)<=8*a->q*a->q)break;
        if(j==m)return 1;
    }
    return a->must&&rc_add(out,a);
}
static int rc_initial(RcCheck *g){
    g->x.n=0;g->atoms=0;
    for(int key=0;key<7776;key++){
        RcCell a={0};
        int n=key,lo=0,hi=0,l[5],s[5],large=0;
        a.q=1;
        for(int j=0;j<5;j++){
            int y=n%6-3;n/=6;a.base[j]=y;
            s[j]=y<0?-1:1;l[j]=y<0?-1-y:y;
            lo+=l[j]*l[j];hi+=(1+l[j])*(1+l[j]);
            if(l[j])a.wide|=1<<j;
            if(l[j]==2)large=1;
        }
        if(lo>=8||hi<=8)continue;
        int tri=!large&&rc_bits((unsigned)a.wide)==2;
        for(int z=tri?0:-1;z<(tri?5:0);z++){
            if(z!=-1&&l[z])continue;
            a.pivot=z;a.must=a.yes=a.no=0;
            int ok=1;
            for(int k=0;k<20;k++){
                RcRoot r=g->root[k];
                int i=r.i,j=r.j;
                if(r.s!=s[i]*s[j])continue;
                if(l[i]+l[j]>=2||(i==z&&l[j])||(j==z&&l[i])){
                    if(((g->w>>k)&1u)==(unsigned)(s[i]>0))ok=0;
                    a.must|=1u<<k;
                }
            }
            if(ok&&!rc_corners(g,&g->x,&a))return 0;
        }
    }
    for(int k=0;k<3125;k++){
        RcCell a={0};a.pivot=-1;a.q=a.n=1;
        RcPt *v=&a.v[0];
        int n=k,odd=0;
        for(int i=0;i<5;i++){
            v->x[i]=(int8_t)(n%5-2);n/=5;odd|=v->x[i]&1;
        }
        if(odd&&rc_dot(v,v)==8&&rc_vertex(g,&a,v)){
            a.may=a.must=v->mask;
            if(!rc_add(&g->x,&a))return 0;
            ++g->atoms;
        }
    }
    return 1;
}
/* Cut and remember a root inequality. Non-strict corners are retained
   on both sides. A true positive branch requires a strict blocker. */
static int rc_split(RcCheck *g,const RcCell *a){
    int best=-1,count=0;
    if(rc_atom(a))return 0;
    for(int k=0;k<20;k++)if(((a->may&~a->must)>>k)&1u){
        int n=0;
        for(int i=0;i<a->n;i++)n+=(int)(a->v[i].mask>>k&1u);
        if(n>count){count=n;best=k;}
    }
    if(!count)return 0;
    ++g->axis_cuts;
    RcCell left=*a,right=*a;
    left.yes|=1u<<best;left.must|=1u<<best;right.no|=1u<<best;
    return rc_corners(g,&g->y,&left)&&rc_corners(g,&g->y,&right);
}
/* Do not use the producer's midpoint shortcut. Test every integer
   vertex on the doubled grid directly against all half spaces. */
static int rc_full_grid(RcCheck *g,const RcCell *c){
    if(rc_atom(c)||c->q>=8)return 0;
    ++g->grid_cuts;
    RcCell a=*c;a.q*=2;
    for(int t=0;t<243;t++){
        int k=t,odd=0;
        RcPt p={0};
        for(int j=4;j>=0;j--){
            int x=2*c->base[j]+k%3;k/=3;
            p.x[j]=(int8_t)x;odd|=x&1;
        }
        if(odd&&rc_vertex(g,&a,&p)&&!p.d&&!(c->must&~p.mask)){
            RcCell exact={0};
            exact.q=a.q;exact.n=1;exact.v[0]=p;exact.must=exact.may=p.mask;
            if(!rc_add(&g->y,&exact))return 0;
        }
    }
    for(int i=0;i<32;i++){
        a=*c;a.q*=2;
        for(int j=0;j<5;j++)a.base[j]=2*c->base[j]+((i>>j)&1);
        if(!rc_corners(g,&g->y,&a))return 0;
    }
    return 1;
}
/* The order is exact dyadic points in ternary order followed by
   subcubes in increasing five-bit order. Peer choices are never
   trusted. Reconstruct all children and filter by the path mask. */
static int rc_double(RcCheck *g,const RcCell *c){
    if(!c->sliced)return rc_full_grid(g,c);
    RcCell root=*c;
    root.sliced=0;memset(root.omit,0,sizeof root.omit);
    int start=g->y.n;
    if(!rc_full_grid(g,&root)||g->y.n-start>275)return 0;
    int end=g->y.n;
    g->y.n=start;
    for(int j=start;j<end;j++){
        int t=j-start;
        if((c->omit[t/28]>>(t%28))&1u)continue;
        if(g->y.n!=j)g->y.a[g->y.n]=g->y.a[j];
        g->y.n++;
    }
    return 1;
}
static int rc_common(const RcCell *a,const RcCell *b,int level){
    const int m=4*a->q*b->q;
    RcSlope s={0,1,100,1};
    if(rc_atom(a)&&rc_atom(b))return rc_dot(a->v,b->v)>m;
    for(int i=0;i<a->n;i++){
        const RcPt *x=a->v+i;
        if(!level){
            for(int j=0;j<b->n;j++){
                const RcPt *y=b->v+j;
                if(!rc_fit(&s,x->d+y->d,rc_dot(x,y)-m))return 0;
            }
        }else{
            /* A low linear sublevel containing a sphere point must
               reach the sphere at one of its vertices or edge cuts.
               On a chord u->v, d(t)=(1-t)d(u)+td(v)-t(1-t)|u-v|^2.
               Also use the independent upper bound on the mean d. */
            int f[32],inside=10000,outside=10000;
            for(int j=0;j<b->n;j++){
                f[j]=rc_dot(x,b->v+j)-m;
                if(4*b->v[j].d<=b->free_axes&&f[j]<inside)inside=f[j];
                if(b->v[j].d>=0&&f[j]<outside)outside=f[j];
            }
            if(outside<inside){
                int64_t num=inside,den=1;
                for(int j=0;j<b->n;j++)if(f[j]<inside){
                    int a1=4*b->v[j].d-b->free_axes;
                    for(int k=0;k<b->n;k++)if(4*b->v[k].d<=b->free_axes){
                        int a2=b->free_axes-4*b->v[k].d;
                        int64_t t=(int64_t)a2*f[j]+(int64_t)a1*f[k];
                        if(t*den<num*(a1+a2)){num=t;den=a1+a2;}
                    }
                }
                /* For y in the box minimize x.y - m + 32/k *
                   (y.y - 8 q^2). The correction is zero on the
                   sphere. Each positive k is independently valid. */
                int lo=0,hi=24*64;
                while(lo<hi){
                    int k=lo+(hi-lo+1)/2;
                    int64_t norm=0,z=-(int64_t)m*64;
                    for(int j=0;j<5;j++){
                        int v= -k*x->x[j];
                        if(v<64*b->base[j])v=64*b->base[j];
                        if(v>64*(b->base[j]+1))v=64*(b->base[j]+1);
                        norm+=v*v;z+=v*x->x[j];
                    }
                    norm-=(int64_t)32768*b->q*b->q;
                    int64_t value=2*k*z+norm,scale=128*k;
                    if(value*den>num*scale){num=value;den=scale;}
                    if(norm<=0)lo=k;else hi=k-1;
                }
                if(!rc_fit(&s,x->d*den,num))return 0;
            }else{
                if(!rc_fit(&s,x->d,outside))return 0;
                for(int j=0;j<b->n;j++)if(f[j]<outside){
                    const RcPt *n=&b->v[j];
                    for(int k=0;k<b->n;k++)if(b->v[k].d>0){
                        const RcPt *p=&b->v[k];
                        int dist=0;
                        for(int h=0;h<5;h++){
                            int delta=p->x[h]-n->x[h];
                            dist+=delta*delta;
                        }
                        int range=p->d-n->d;
                        int64_t pos=-(int64_t)n->d*(range+dist),neg=(int64_t)p->d*range;
                        if(!rc_fit(&s,x->d*(pos+neg),pos*f[k]+neg*f[j]))return 0;
                    }
                }
            }
        }
    }
    return !level||!rc_atom(a);
}
static int rc_reaches(const RcCell *a,const RcCell *b){
    if(!rc_atom(a)&&!rc_atom(b)){
        int maximum=0;
        for(int i=0;i<5;i++){
            int u=a->base[i],v=b->base[i],hi=u*v;
            for(int x=0;x<=1;x++)for(int y=0;y<=1;y++){
                int z=(u+x)*(v+y);
                if(z>hi)hi=z;
            }
            maximum+=hi;
        }
        if(maximum<=4*a->q*b->q)return 0;
    }
    return 1;
}
static int rc_near(const RcCell *a,const RcCell *b){
    /* D5TwentyLines, section "Exactly three incompatible roots". */
    if(rc_bits(a->may)==3&&!(a->may&~b->must)&&rc_bits(b->may)<=6)return 1;
    if(rc_bits(b->may)==3&&!(b->may&~a->must)&&rc_bits(a->may)<=6)return 1;
    if(!rc_reaches(a,b))return 0;
    return rc_common(a,b,0)||rc_common(a,b,1)||rc_common(b,a,1);
}
/* Conflict-graph quotient followed by a refutation of 21 occupied
   groups. A map onto representatives is checked against every possible
   pair of actual sites. The process which found that map is irrelevant. */
enum { RC_GRAPH=DG_ROOT_LIMIT };
/* Each child list covers the same candidate sites as needed by
   its parent. In particular the newly integral points must also
   be tested. The two covers are built independently of SAT. */
static int rc_products(RcCheck *g){
    if(g->x.n>RC_GRAPH-20)return 0;
    g->sub=calloc((size_t)g->x.n,sizeof(*g->sub));
    if(!g->sub)return 0;
    for(int i=0;i<g->x.n;i++){
        const RcCell *a=g->x.a+i;
        if(rc_atom(a)||a->q==8)continue;
        unsigned before=g->grid_cuts;
        g->y.n=0;
        if(!rc_double(g,a))return 0;
        g->grid_cuts=before;
        int n=g->y.n;
        if(a->sliced){
            unsigned common=0xfffffu;
            for(int q=0;q<n;q++)common&=g->y.a[q].must;
            g->x.a[i].must|=common;
        }
        if(!n)continue;
        if(n>275)return 0;
        RcCell *v=malloc((size_t)n*sizeof(*v));
        if(!v)return 0;
        memcpy(v,g->y.a,(size_t)n*sizeof(*v));
        g->sub[i].n=n;g->sub[i].a=v;
        g->pieces+=(unsigned)n;
    }
    ++g->products;
    return 1;
}
static int rc_rectangle(const RcCheck *g,int i,int j){
    const RcCell *a=g->x.a+i,*b=g->x.a+j;
    if(rc_near(a,b))return 1;
    if(!g->sub||!rc_reaches(a,b))return 0;
    int l=!rc_atom(a)&&a->q<8,r=!rc_atom(b)&&b->q<8;
    if(!l&&!r)return 0;
    RcList p=l?g->sub[i]:(RcList){1,g->x.a+i};
    RcList q=r?g->sub[j]:(RcList){1,g->x.a+j};
    for(int u=0;u<p.n;u++){
        if(l&&r&&rc_near(p.a+u,b))continue;
        for(int v=0;v<q.n;v++)if(!rc_near(p.a+u,q.a+v))return 0;
    }
    return 1;
}

static int rc_conflict(const RcCheck *g,int i,int j){
    if(i==j)return 1;
    if(i<j){int k=i;i=j;j=k;}
    if(i<20)return (int)((g->paired[i]>>j)&1u);
    const RcCell *c=g->x.a+i-20;
    if(j<20)return (int)((c->must|g->spare)>>j&1u);
    return rc_rectangle(g,i-20,j-20);
}
static void rc_set(Clause *row,int j,int positive){
    uint64_t bit=UINT64_C(1)<<(j%64);
    if(positive)row[j/64].pos|=bit;
    else row[j/64].neg|=bit;
}
/* Recreate the Sinz counter. Vacancy variables start at n. At most
   k-21 may be true among k cliques. A prefix needs only min(length,
   limit) flags. All literal indices here are zero based. */
static void rc_counter(Clause *db,Replay *r,int stride,int n,int k,int *base){
    int limit=k-21;
    for(int i=0;i<k;i++){
        int x=n+i;
        if(!limit){
            rc_set(db+stride*(++r->nclauses),x,0);
            continue;
        }
        int b=base[i],a=i?base[i-1]:0;
        if(i<k-1){
            Clause *u=db+stride*(++r->nclauses);
            rc_set(u,x,0);rc_set(u,b,1);
            for(int j=0;j<i&&j<limit;j++){
                u=db+stride*(++r->nclauses);
                rc_set(u,a+j,0);rc_set(u,b+j,1);
            }
            for(int j=1;j<=i&&j<limit;j++){
                u=db+stride*(++r->nclauses);
                rc_set(u,x,0);rc_set(u,a+j-1,0);rc_set(u,b+j,1);
            }
        }
        if(i>=limit){
            Clause *u=db+stride*(++r->nclauses);
            rc_set(u,x,0);rc_set(u,a+limit-1,0);
        }
    }
}
/* Choose an independent set of the requested size minimizing the
   sum of (initial degree, label), ordered lexicographically. A proposed
   a -> b exchange with v held fixed fails only if some other selected
   point obstructs b in the original graph. Test each possible such
   point against edges already proved impossible for the minimum. */
static int rc_prefer(Replay *r,RcCheck *g,unsigned char *adj,int *count){
    const int n=*count;
    int degree[DG_ROOT_LIMIT]={0},map[DG_ROOT_LIMIT],ids[DG_ROOT_LIMIT],left=0,ok=0;
    int steps=next_word(r);
    if(r->bad||steps<0||steps>n*(n-1)/2)return 0;
    unsigned char *cur=malloc((size_t)n*n);
    if(!cur)return 0;
    memcpy(cur,adj,(size_t)n*n);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)degree[i]+=adj[i*n+j];
    for(int i=0;i<steps;i++){
        int a=next_word(r),b=next_word(r),v=next_word(r);
        if(r->fault==8){b=a;r->damaged=1;}
        if(r->bad||a<20||a>=n||v<0||v>=n||cur[a*n+v])goto done;
        if(b>=0){
            if(b>=n||degree[b]>degree[a]||(degree[b]==degree[a]&&b>=a))goto done;
            if(!cur[a*n+b]||adj[b*n+v])goto done;
            for(int w=0;w<n;w++)
                if(adj[b*n+w]&&!cur[a*n+w]&&!cur[v*n+w])goto done;
        }else{
            /* Replacing a and v together only has to preserve
               independence in the graph at the start of this stage.
               Both new vertices must be absent from the chosen set. */
            int q=-(b+1),d=q%n;
            b=q/n;
            if(r->fault==9){d=b;r->damaged=1;}
            if(b>=n||adj[b*n+d]||!cur[a*n+b]||!cur[a*n+d])goto done;
            int change=degree[b]+degree[d]-degree[a]-degree[v];
            if(change>0||(!change&&b+d>=a+v))goto done;
            for(int w=0;w<n;w++)
                if((adj[b*n+w]||adj[d*n+w])&&!cur[a*n+w]&&!cur[v*n+w])goto done;
            ++g->joint;
        }
        cur[a*n+v]=cur[v*n+a]=1;
    }
    for(int i=0;i<n;i++){
        map[i]=i<20?i:next_word(r);
        if(r->bad||map[i]<0||map[i]>=n)goto done;
        if(map[i]==i)ids[left++]=i;
    }
    for(int i=0;i<n;i++){
        if(map[map[i]]!=map[i])goto done;
        for(int j=0;j<i;j++)
            if(cur[map[i]*n+map[j]]&&!cur[i*n+j])goto done;
    }
    for(int i=0;i<left;i++)for(int j=0;j<left;j++)adj[i*left+j]=cur[ids[i]*n+ids[j]];
    *count=left;
    g->exchanges+=(unsigned)steps;
    g->removed+=(unsigned)(n-left);
    ok=1;
done:
    free(cur);return ok;
}
/* Expand a clique into its fixed tree of consecutive pairs.  Every
   independent set induces a truth value on each node (some descendant
   is selected). Only whole rectangles give binary conflicts. */
static int rc_rectangles(Replay *r,Clause *db,int stride,const unsigned char *adj,
                         const int *group,int n,int k,int ordered){
    int nodes[DG_ROOT_LIMIT],parent[DG_ROOT_LIMIT],component[DG_ROOT_LIMIT],root[DG_ROOT_LIMIT],a[DG_ROOT_LIMIT],b[DG_ROOT_LIMIT];
    unsigned char used[DG_ROOT_LIMIT]={0};
    int count=2*n-k,next=n;
    if(count>DG_ROOT_LIMIT||count<n||4*count>MAX_CLAUSES)return 0;
    for(int i=0;i<count;i++)parent[i]=-1;
    for(int i=0;i<n;i++)component[i]=group[i];
    for(int c=0;c<k;c++){
        int length=0;
        for(int i=0;i<n;i++)if(group[i]==c){
            int j=ordered?next_word(r):i;
            if(r->bad||j<0||j>=n||group[j]!=c||used[j])return 0;
            used[j]=1;nodes[length++]=j;
        }
        if(!length)return 0;
        while(length>1){
            int out=0;
            for(int i=0;i<length;i+=2){
                if(i+1==length){nodes[out++]=nodes[i];break;}
                if(next>=count)return 0;
                int l=nodes[i],h=nodes[i+1],x=next++;
                parent[l]=parent[h]=x;
                a[x]=l;b[x]=h;component[x]=c;
                nodes[out++]=x;
                Clause *u=db+stride*(++r->nclauses);
                rc_set(u,l,0);rc_set(u,x,1);
                u=db+stride*(++r->nclauses);
                rc_set(u,h,0);rc_set(u,x,1);
                u=db+stride*(++r->nclauses);
                rc_set(u,l,0);rc_set(u,h,0);
                u=db+stride*(++r->nclauses);
                rc_set(u,x,0);rc_set(u,l,1);rc_set(u,h,1);
            }
            length=out;
        }
        root[c]=nodes[0];
    }
    if(next!=count)return 0;
    unsigned char *full=calloc((size_t)count*count,1);
    if(!full)return 0;
    /* Both descendants must conflict.  The neighbor on the other
       side may itself represent a union of leaves. */
    for(int i=0;i<count;i++)for(int j=0;j<i;j++)if(component[i]!=component[j]){
        int clash=i<n?adj[i*n+j]:(full[a[i]*count+j]&&full[b[i]*count+j]);
        full[i*count+j]=full[j*count+i]=(unsigned char)clash;
    }
    for(int i=0;i<count;i++)for(int j=0;j<i;j++){
        if(!full[i*count+j])continue;
        if(parent[i]>=0&&full[parent[i]*count+j])continue;
        if(parent[j]>=0&&full[i*count+parent[j]])continue;
        if(r->nclauses>=MAX_CLAUSES-2*k){free(full);return 0;}
        Clause *u=db+stride*(++r->nclauses);
        rc_set(u,i,0);rc_set(u,j,0);
    }
    free(full);
    for(int c=0;c<k;c++){
        Clause *u=db+stride*(++r->nclauses);
        rc_set(u,root[c],1);rc_set(u,count+c,1);
        u=db+stride*(++r->nclauses);
        rc_set(u,root[c],0);rc_set(u,count+c,0);
    }
    return 1;
}
/* Minimize the sum of the indices over independent 21-sets in this
   quotient. Each printed pair a,b requires another selected neighbor
   of b if a is selected. The request contains no positive literals. */
static int rc_supports(Replay *r,Clause *db,int stride,const unsigned char *adj,int n){
    int count=next_word(r);
    if(r->bad||count<0||count>12*n||count>MAX_CLAUSES-r->nclauses)return 0;
    for(int h=0;h<count;h++){
        int a=next_word(r),b=next_word(r);
        if(r->bad||a<20||a>=n||b<0||b>=a||!adj[a*n+b])return 0;
        Clause *u=db+stride*(++r->nclauses);
        rc_set(u,a,0);
        int length=0;
        for(int i=0;i<n;i++)if(adj[b*n+i]&&!adj[a*n+i]){
            rc_set(u,i,1);
            ++length;
        }
        if(!length||length>8)return 0;
    }
    return 1;
}
static int rc_fold(Replay *r,RcCheck *g,int prefer){
    if(prefer==6)for(int i=1;i<20;i++){
        int mask=next_word(r);
        if(r->bad||mask<0||mask>=(1<<i))return 0;
        for(int j=0;j<i;j++)if((mask>>j)&1){
            unsigned both=(1u<<i)|(1u<<j);
            int alt=(int)rc_seen[g->w^both]-1;
            if((both&g->spare)||alt<0||alt>=RC_ORBITS||!g->closed[alt])return 0;
            ++g->double_flips;
        }
        g->paired[i]=(unsigned)mask;
    }
    int m=g->x.n+20;
    if(m>RC_GRAPH)return 0;
    int map[RC_GRAPH],idx[DG_ROOT_LIMIT],group[DG_ROOT_LIMIT],base[DG_ROOT_LIMIT],id[RC_GRAPH],n=0;
    for(int i=0;i<m;i++){
        int j=i<20?i:next_word(r);
        if(i==20&&r->fault==3){j=m;r->damaged=1;}
        if(i>=20&&r->fault==4&&!r->damaged){
            for(int k=0;k<20;k++)if(!rc_conflict(g,i,k)){j=k;r->damaged=1;break;}
        }
        if(r->bad||j<0||j>=m)return 0;
        map[i]=j;
        if(j==i){
            if(n>=DG_ROOT_LIMIT)return 0;
            id[i]=n;idx[n++]=i;
        }
    }
    for(int i=0;i<m;i++)if(map[map[i]]!=map[i])return 0;
    int valid=0;
    unsigned char *adj=calloc((size_t)n*n,1);
    Clause *db=NULL;
    if(!adj)return 0;
    for(int i=0;i<n;i++){
        adj[i*n+i]=1;
        for(int j=0;j<i;j++)if(rc_conflict(g,idx[i],idx[j]))adj[i*n+j]=adj[j*n+i]=1;
    }
    for(int i=20;i<m;i++)for(int j=0;j<i;j++){
        if(map[i]==i&&map[j]==j)continue;
        if(adj[id[map[i]]*n+id[map[j]]]){
            if(!rc_conflict(g,i,j))goto end;
            g->folds++;
        }
    }
    int depth=prefer>=2?next_word(r):prefer;
    if(r->bad||depth<0||depth>6||(prefer==2&&depth<2)||(prefer>=3&&!depth))goto end;
    for(int stage=0;stage<depth;stage++)
        if(!rc_prefer(r,g,adj,&n))goto end;
    int k=next_word(r),vars=n;
    if(r->bad||k<(prefer?20:21)||k>n)goto end;
    for(int i=0;i<n;i++){
        group[i]=next_word(r);
        if(r->fault==5&&i==1){group[i]=group[0];r->damaged=1;}
        if(r->bad||group[i]<0||group[i]>=k)goto end;
        for(int j=0;j<i;j++)if(group[i]==group[j]&&!adj[i*n+j])goto end;
    }
    if(k==20){valid=1;goto end;}
    int vacancies=prefer>=3?2*n-k:n;
    vars=vacancies+k;
    for(int i=0;i<k;i++){
        base[i]=vars;
        if(i+1<k)vars+=i+1<k-21?i+1:k-21;
    }
    if(vars>DG_ROOT_LIMIT)goto end;
    int stride=(vars+63)/64;
    db=calloc(((size_t)MAX_CLAUSES+1)*stride,sizeof(Clause));
    if(!db)goto end;
    r->nclauses=0;
    if(prefer>=3){
        if(!rc_rectangles(r,db,stride,adj,group,n,k,prefer>=4))goto end;
        if(prefer>=5&&!rc_supports(r,db,stride,adj,n))goto end;
        if(r->nclauses>MAX_CLAUSES-4*vars)goto end;
    }else{
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(adj[i*n+j]){
            if(r->nclauses==MAX_CLAUSES)goto end;
            Clause *u=db+stride*(++r->nclauses);
            rc_set(u,i,0);rc_set(u,j,0);
        }
        /* k group clauses plus at most two clauses per counter flag
           and two more per group. */
        if(r->nclauses>MAX_CLAUSES-4*vars)goto end;
        for(int j=0;j<k;j++){
            Clause *u=db+stride*(++r->nclauses);
            for(int i=0;i<n;i++)if(group[i]==j)rc_set(u,i,1);
            rc_set(u,n+j,1);
        }
    }
    rc_counter(db,r,stride,vacancies,k,base);
    int prior=r->nsteps,inputs=r->nclauses;
    /* Only the root proof can outgrow the original database. No row
       beyond the input is read before replay has written it. */
    int learned=next_word(r);
    if(r->bad||learned<1||learned>DG_ROOT_CLAUSES-inputs)goto end;
    if(inputs+learned>MAX_CLAUSES){
        size_t words=(size_t)(inputs+learned+1)*stride;
        if(words>SIZE_MAX/sizeof(Clause))goto end;
        Clause *more=realloc(db,words*sizeof(Clause));
        if(!more)goto end;
        db=more;
    }
    if(!rup_checked_count(r,vars,1,db,stride,learned,DG_ROOT_CLAUSES))goto end;
    if(!r->fault)printf("ROOT_LRAT w=%05x vertices=%d groups=%d vars=%d input=%d steps=%d\n",
                        g->w,n,k,vars,inputs,r->nsteps-prior);
    g->proofs++;
    valid=1;
end:
    free(adj);free(db);
    return valid;
}
static int rc_rowscan(Replay *r,RcCheck *g){
    int lift=0;
    if(!rc_initial(g))return 0;
    int before=g->x.n;
    for(int step=0;step<100;step++){
        int n=next_word(r);
        if(!step&&n== -65537){
            lift=1;
            n=next_word(r);
        }
        if(r->fault==2){n=0;r->damaged=1;}
        if(r->bad||!g->x.n||(n!=g->x.n&&n!= -g->x.n)){
            if(!r->fault)fprintf(stderr,"cell count w=%05x step=%d got=%d expected=%d\n",g->w,step,n,g->x.n);
            return 0;
        }
        if(g->peak<g->x.n)g->peak=g->x.n;
        if(n<0){
            if(lift&&!rc_products(g))return 0;
            int first[20]={0},mark=next_word(r);
            if(mark== -1||(lift&&(mark== -2||mark== -3||mark== -4||mark== -5||mark== -6||mark== -7))){
                if(!rc_fold(r,g,-1-mark)){
                    if(!r->fault)fprintf(stderr,"fold w=%05x step=%d words=%llu clauses=%d steps=%d\n",g->w,step,r->words,r->nclauses,r->nsteps);
                    return 0;
                }
            }else for(int i=0;i< -n;i++){
                const RcCell *a=g->x.a+i;
                unsigned allow=a->must|g->spare;
                int k=i?next_word(r):mark;
                if(r->fault==3){k=20;r->damaged=1;}
                if(r->fault==4&&allow!=0xfffffu){
                    k=0;
                    while((allow>>k)&1u)++k;
                    r->damaged=1;
                }
                if(r->fault==5&&!r->damaged)for(int p=0;p<20;p++)if((allow>>p)&1u){
                    for(int j=first[p]-1;j>=0;j=rc_next[j]-1)if(!rc_rectangle(g,i,j)){
                        k=p;r->damaged=1;break;
                    }
                    if(r->damaged)break;
                }
                if(r->bad||k<0||k>=20||!(allow>>k&1u))return 0;
                for(int j=first[k]-1;j>=0;j=rc_next[j]-1){
                    if(!rc_rectangle(g,i,j)){
                        if(!r->fault)fprintf(stderr,"separation w=%05x step=%d i=%d j=%d color=%d\n",g->w,step,i,j,k);
                        return 0;
                    }
                    ++g->same;
                }
                rc_next[i]=first[k];first[k]=i+1;
            }
            g->total+=g->x.n;
            if(!r->fault)printf("ROOT_OK w=%05x atoms=%d start=%d final=%d passes=%d switched=%d mask=%05x\n",g->w,g->atoms,before,g->x.n,step,rc_bits(g->spare),g->spare);
            return 1;
        }
        g->y.n=0;
        for(int i=0;i<n;i++){
            int op=next_word(r);
            const RcCell *a=g->x.a+i;
            if(r->bad)return 0;
            if(!op){if(!rc_add(&g->y,a))return 0;}
            else if(op==1){if(a->sliced||!rc_split(g,a))return 0;}
            else if(op==3){
                if(!lift||a->q>=8||rc_atom(a))return 0;
                RcCell u=*a,v=*a;
                u.sliced=v.sliced=1;
                for(int j=0;j<10;j++){
                    int part=next_word(r);
                    if(r->fault==10){part=1<<28;r->damaged=1;}
                    if(r->bad||part<0||part>=(1<<28))return 0;
                    u.omit[j]|=(unsigned)part;
                    v.omit[j]|=~(unsigned)part;
                }
                /* Every formerly allowed child survives on
                   exactly one side, even at a shared boundary. */
                if(!rc_add(&g->y,&u)||!rc_add(&g->y,&v))return 0;
                ++g->slices;
            }
            else if(op==2){if(!rc_double(g,a))return 0;}
            else return 0;
        }
        RcList tmp=g->y;g->y=g->x;g->x=tmp;
    }
    return 0;
}
static int rc_row(Replay *r,RcCheck *g){
    int ok=rc_rowscan(r,g);
    if(g->sub){
        for(int i=0;i<g->x.n;i++)free(g->sub[i].a);
        free(g->sub);
        g->sub=NULL;
    }
    return ok;
}
/* The two signed roots on a pair of axes agree in exactly one
   coordinate. At magnitude two on axis i the edges agreeing at i
   constrain its sign. Every other incident edge determines one
   neighbor's sign. Pairs of unit coordinates impose no restriction. */
static int rc_atom_count(unsigned w){
    int out[5]={0},seen[5]={0},bit=0,total=0;
    for(int i=0;i<5;i++)for(int j=0;j<i;j++){
        int minus=(int)(w>>bit++&1u);
        int plus=(int)(w>>bit++&1u);
        int axis=minus==plus?i:j;
        ++out[axis];
        seen[axis]|=1<<plus;
    }
    for(int i=0;i<5;i++)total+=(2-rc_bits((unsigned)seen[i]))*(1<<out[i]);
    return total;
}
static int rc_totals(const unsigned *rep,const int *size,const unsigned char *closed){
    int n[161]={0},done[161]={0},signs[161]={0},used[161]={0};
    for(int i=0;i<RC_ORBITS;i++){
        int a=rc_atom_count(rep[i]);
        if(a<0||a>160)return 0;
        n[a]++;signs[a]+=size[i];
        if(closed[i]){done[a]++;used[a]+=size[i];}
        else printf("ROOT_OPEN index=%d word=%05x atoms=%d signs=%d\n",i,rep[i],a,size[i]);
    }
    for(int a=0;a<=160;a++)if(n[a])
        printf("ROOT_TOTAL atoms=%d classes=%d/%d signs=%d/%d\n",a,done[a],n[a],used[a],signs[a]);
    return 1;
}
static int rc_file(int files,char **paths,RcCheck *g,const unsigned *rep,const int *size,int fault,int *damaged){
    Replay r={0};
    g->tests=g->peak=g->slices=0;g->axis_cuts=g->grid_cuts=0;
    g->same=g->total=g->folds=g->pieces=g->exchanges=g->removed=g->joint=0;g->proofs=g->products=0;
    int weight=0,ok=0,version,uses=0,steps=0;
    unsigned long long words=0;
    unsigned char *closed=g->closed;
    memset(closed,0,sizeof g->closed);g->double_flips=0;
    int start=0;
    if(fault>=8&&fault<=10){
        start=g->before[fault-8].file;
        if(start<0||start>=files)return 0;
        memcpy(closed,g->before[fault-8].closed,sizeof g->closed);
    }
    for(int f=start;f<files;f++){
        if(!fault)for(int j=0;j<3;j++){
            if(j==2?g->slices:j?g->joint:g->exchanges)continue;
            g->before[j].file=f;
            memcpy(g->before[j].closed,closed,sizeof g->closed);
        }
        r=(Replay){0};
        r.fault=fault;r.input=open_proof(paths[f]);
        if(!r.input)goto done;
        if(next_word(&r)!=0x35435231)goto done;
        version=next_word(&r);
        if(version!=4)goto done;
        int count=next_word(&r);
        if(count<1||count>RC_ORBITS||next_word(&r)!=RC_ORBITS)goto done;
        r.packed=1;
        for(int i=0;i<count;i++){
            int id=next_word(&r);
            if(fault==1){id=RC_STATES;r.damaged=1;}
            if(r.bad||id<0||id>=RC_STATES)goto done;
            int last=(int)rc_seen[id]-1;
            if(last<0||last>=RC_ORBITS||rep[last]!=(unsigned)id||closed[last])goto done;
            g->w=(unsigned)id;
            int mask=next_word(&r);
            if(r.fault==7){mask=1;r.damaged=1;}
            if(r.bad||mask<0||mask>=RC_STATES)goto done;
            g->spare=(unsigned)mask;
            memset(g->paired,0,sizeof g->paired);
            /* A code containing the opposite root admits a new choice of
               signs. Only refer to a class which has already been proved. */
            for(int j=0;j<20;j++)if((mask>>j)&1){
                int alt=(int)rc_seen[g->w^(1u<<j)]-1;
                if(alt<0||alt>=RC_ORBITS||!closed[alt])goto done;
            }
            if(!rc_row(&r,g)||g->atoms!=rc_atom_count(g->w))goto done;
            closed[last]=1;
            ++g->tests;
            uses+=rc_bits(g->spare);
            weight+=size[last];
        }
        if(!proof_end(&r))goto done;
        int err=fclose(r.input);
        r.input=NULL;
        if(err)goto done;
        words+=r.words;
        steps+=r.nsteps;
    }
    if(!fault&&!rc_totals(rep,size,closed))goto done;
    if(!fault){
        printf("ROOT_USED ");
        for(int i=0;i<RC_ORBITS;i++)putchar(closed[i]?'1':'0');
        putchar('\n');
    }
    if(!fault&&g->slices)printf("ROOT_SLICES partitions=%d\n",g->slices);
    if(!fault&&g->double_flips)printf("ROOT_DOUBLE switches=%d\n",g->double_flips);
    if(!fault&&g->joint)printf("ROOT_JOINT exchanges=%llu\n",g->joint);
    if(!fault&&g->exchanges)printf("ROOT_EXCHANGES pairs=%llu removed=%llu\n",g->exchanges,g->removed);
    if(!fault&&g->products)printf("ROOT_PRODUCTS rows=%d pieces=%llu\n",g->products,g->pieces);
    if(!fault)printf("VERIFIED ROOTS orbits=%d/%d orientations=%d/%d leaves=%llu same=%llu cuts=%u halves=%u peak=%d words=%llu folded=%llu proofs=%d lrat=%d switches=%d\n",
        g->tests,RC_ORBITS,weight,RC_STATES,g->total,g->same,g->axis_cuts,g->grid_cuts,g->peak,words,g->folds,g->proofs,steps,uses);
    ok=1;
done:
    *damaged=r.damaged;
    if(r.input&&fclose(r.input)!=0)ok=0;
    return ok;
}
static int rc_run(int argc,char **argv){
    int controls=argc>3&&!strcmp(argv[argc-1],"--controls");
    int files=argc-2-controls;
    if(files<1||files>RC_ORBITS)return 2;
    RcCheck g={0};
    unsigned rep[RC_ORBITS];
    int size[RC_ORBITS],damaged=0,status=1;
    if(!rc_orbits(&g,rep,size))return 1;
    g.x.a=malloc(RC_LIMIT*sizeof(RcCell));g.y.a=malloc(RC_LIMIT*sizeof(RcCell));
    if(!g.x.a||!g.y.a||!rc_file(files,argv+2,&g,rep,size,0,&damaged))goto done;
    if(controls){
        int prefer=g.exchanges!=0,joint=g.joint!=0,slices=g.slices!=0;
        int n=g.proofs?6:5;
        for(int f=1;f<=n;f++)if(rc_file(files,argv+2,&g,rep,size,f,&damaged)||!damaged)goto done;
        if(rc_file(files,argv+2,&g,rep,size,7,&damaged)||!damaged)goto done;
        if(prefer&&(rc_file(files,argv+2,&g,rep,size,8,&damaged)||!damaged))goto done;
        if(joint&&(rc_file(files,argv+2,&g,rep,size,9,&damaged)||!damaged))goto done;
        if(slices&&(rc_file(files,argv+2,&g,rep,size,10,&damaged)||!damaged))goto done;
        int tests=n+1+prefer+joint+slices;
        printf("ROOT_CONTROLS %d/%d rejected=orientation,count,range,missing_blocker,separated_pair%s,unproved_switch%s%s%s\n",
               tests,tests,n==6?",hint":"",prefer?",exchange_priority":"",joint?",joint_collision":"",slices?",child_mask":"");
    }
    status=0;
done:
    free(g.x.a);free(g.y.a);
    return status;
}
