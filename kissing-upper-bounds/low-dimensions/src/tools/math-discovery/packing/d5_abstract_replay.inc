/* D5AbstractPlacements.md. These are explicit graphs and feasible
   moments without a rank constraint. They never certify a point set. */
typedef struct {
    unsigned tested,models,forced,lone,restricted,alpha[21],hi,lo,odd_count,even_count;
    unsigned char marked[2][42][42],even[1u<<18];
} D5Abstract;
static void d5_join(uint64_t *g,int u,int v){
    g[u]|=UINT64_C(1)<<v;g[v]|=UINT64_C(1)<<u;
}
static int d5_simple(const uint64_t *g,int n){
    for(int j=0;j<n;j++){
        if((g[j]>>j&1u)||g[j]>>n)return 0;
        for(int u=0;u<j;u++){
            int edge=(int)(g[j]>>u&1u);
            if(edge!=(int)(g[u]>>j&1u)||(edge&&(g[u]&g[j])))return 0;
        }
    }
    return d5_spherical(g,n);
}
static int d5_factor(const uint64_t *g,uint64_t m){
    if(!m)return 0;
    uint64_t reached=m&-m;
    for(;;){
        uint64_t old=reached;
        for(int i=0;old>>i;i++)if(old>>i&1u)reached|=g[i]&m;
        if(reached==old)break;
    }
    if(reached!=m)return 0;
    for(uint64_t x=m;x;x&=x-1)if(!d5_twin_match(g,m^(x&-x)))return 0;
    return 1;
}
/* An odd ring with a chain of three-edge ears. With no other odd
   component, use the two rings and pivot so the independence
   number loses one even when all singletons are paired. */
static int d5_mark_model(int n,int k,int solo){
    uint64_t g[41]={0},all=(UINT64_C(1)<<n)-1;
    if(solo){
        if(n<2*k+1)return -1;
        d5_twin(g,n,k);
    }else{
        for(int j=0;j<k;j++)d5_join(g,j,(j+1)%k);
        int u=0,v=1;
        for(int j=k;j<n;j+=2){
            d5_join(g,u,j);d5_join(g,j,j+1);d5_join(g,j+1,v);
            u=j;v=j+1;
        }
    }
    if(!d5_simple(g,n)||!d5_factor(g,all)||!d5_twin_match(g,all^((UINT64_C(1)<<k)-1)))return -1;
    for(int j=0;j<k;j++)if(!(g[j]>>((j+1)%k)&1u))return -1;
    for(int j=0;j<n;j++)if(d5_short_nice(g,all^(UINT64_C(1)<<j),j,j,1,k))return -1;
    return d5_twin_alpha(g,all);
}
/* In the even graph, a maximizing deletion must be a clique in
   the graph of pairs whose removal destroys perfect matchability.
   Equality in expansion would give such a clique as the entire
   neighborhood of an independent set of the same size. */
static int d5_tight_sets(const uint64_t *g,const uint64_t *bad,int n,int b,
                          uint64_t chosen,uint64_t next,int size){
    if(size>b)return 0;
    if(size){
        int isolated=0;
        for(int i=0;i<n;i++)if(!(chosen>>i&1u)&&!(g[i]&~chosen))++isolated;
        if(isolated>=size)return 0;
    }
    for(int i=0;next>>i;i++)if(next>>i&1u){
        uint64_t bit=UINT64_C(1)<<i;
        next^=bit;
        if(!d5_tight_sets(g,bad,n,b,chosen|bit,next&bad[i],size+1))return 0;
    }
    return 1;
}
/* Remove one vertex from a cubic even graph and distribute its
   three incidences over the two neighboring cut vertices. Use a
   Mobius ladder for order 0 mod 4 and an odd prism for 2 mod 4. */
static void d5_even_edge(uint64_t *g,int at,int a,int b,int left,int right,int *seen){
    if(a&&b)d5_join(g,at+a-1,at+b-1);
    else d5_join(g,at+a+b-1,(*seen)++?right:left);
}
static int d5_attach(uint64_t *g,int at,int m,int left,int right){
    if(m==1){
        if(left==right)return 0;
        d5_join(g,at,left);d5_join(g,at,right);
    }else if(m==5){
        if(left==right)return 0;
        for(int i=0;i<5;i++){
            d5_join(g,at+i,at+(i+1)%5);
            if(i)d5_join(g,at+i,i&1?left:right);
        }
    }else{
        int d=(m+1)/2,seen=0;
        for(int i=0;i<=m;i++){
            int j=(d&1)?(i/d)*d+(i+1)%d:(i+1)%(m+1);
            d5_even_edge(g,at,i,j,left,right,&seen);
            if(i<d)d5_even_edge(g,at,i,i+d,left,right,&seen);
        }
        if(seen!=3)return 0;
    }
    return 1;
}
static int d5_even_model(const D5Placement *row,int mark,int p){
    const int b=row->s-p,t=row->i-p,n=41-2*p-row->m[mark];
    if(!b)return n?-1:0;
    if(n<2*b||n>36||(n&1))return -1;
    uint64_t g[41]={0},bad[41]={0},parts[20],all=(UINT64_C(1)<<n)-1;
    int at=0,j=0;
    for(int r=0;r<b;r++){
        int m=1;
        if(r>=t){
            if(j==mark)++j;
            if(j>=row->r)return -1;
            m=row->m[j++];
        }
        if(at+m>n-b||!d5_attach(g,at,m,n-b+r,n-b+(r+1)%b))return -1;
        parts[r]=((UINT64_C(1)<<m)-1)<<at;
        at+=m;
    }
    if(at!=n-b||!d5_simple(g,n)||!d5_twin_match(g,all))return -1;
    for(int r=0;r<b;r++){
        if(!d5_factor(g,parts[r]))return -1;
        for(int u=0;u<at;u++)if((parts[r]>>u&1u)&&(g[u]&~parts[r]&((UINT64_C(1)<<at)-1)))return -1;
    }
    for(int u=0;u<n;u++)for(int v=0;v<u;v++){
        /* Deleting two cut vertices strands at least two odd parts. */
        if(v>=at||!d5_twin_match(g,all^(UINT64_C(1)<<u)^(UINT64_C(1)<<v)))d5_join(bad,u,v);
    }
    if(!d5_tight_sets(g,bad,n,b,0,all,0))return -1;
    return d5_twin_alpha(g,all);
}
static int d5_abstract_controls(void){
    uint64_t g[41]={0},bad[41]={0};
    for(int i=0;i<5;i++)d5_join(g,i,(i+1)%5);
    if(!d5_factor(g,31)||!d5_simple(g,5)||d5_factor(g,7))return 0;
    int count=0;
    for(int m=0;m<32;m++){
        int ok=1;
        for(int i=0;i<5;i++)if((m>>i&1)&&(g[i]&(unsigned)m))ok=0;
        if(!ok)continue;
        if(d5_twin_alpha(g,31u^(unsigned)m)<2)return 0;
        ++count;
    }
    d5_join(bad,0,2);
    if(!d5_tight_sets(g,bad,5,2,0,31,0)||d5_tight_sets(g,bad,5,1,0,31,0))return 0;
    d5_join(g,0,2);
    if(count!=11||d5_simple(g,5))return 0;
    memset(g,0,sizeof g);
    for(int i=0;i<4;i++)d5_join(g,i,(i+1)%4);
    if(d5_tight_sets(g,bad,4,2,0,15,0))return 0;
    memset(g,0,sizeof g);
    for(int i=0;i<4;i++)for(int j=4;j<8;j++)d5_join(g,i,j);
    if(d5_spherical(g,8))return 0;
    if(d5_mark_model(9,5,1)>=0||d5_mark_model(11,5,1)!=4)return 0;
    printf("ABSTRACT_CONTROLS pentagon=11 triangle=reject factor=reject expansion=reject cut=reject edge_moment=reject short_core=reject\n");
    return 1;
}
static int d5_abstract_row(D5Abstract *s,const D5Placement *row,const char *id){
    int mark=0;
    while(mark<row->r&&!row->ring[mark])++mark;
    if(mark==row->r)return 0;
    int m=row->m[mark],k=row->ring[mark];
    int lone=row->r==2&&row->m[1-mark]==5&&m>5;
    unsigned char *odd=&s->marked[row->r==1][m][k];
    if(!*odd){
        int value=d5_mark_model(m,k,row->r==1);
        if(value<0){fprintf(stderr,"ABSTRACT_MARK_FAIL %s",id);return 0;}
        *odd=(unsigned char)(value+1);++s->odd_count;
    }
    const int a=*odd-1;
    unsigned mask=0;
    int lo=20,hi=0;
    char examples[64]={0};
    for(int p=0;p<=row->i;p++){
        if(p)examples[3*p-1]=',';
        examples[3*p]=examples[3*p+1]='-';
        ++s->tested;
        if(row->s==row->i&&p!=row->i){++s->forced;continue;}
        if(lone&&p==row->i){++s->lone;continue;}
        /* Each part and its cut vertex form a positive even order.
           Mark its end in half-order units. The successive gaps
           recover the entire ordered list, including singletons. */
        int end=row->i-p;
        if(end>18)return 0;
        unsigned key=(1u<<end)-1;
        for(int j=0;j<row->r;j++)if(j!=mark){
            end+=(row->m[j]+1)/2;
            if(end>18)return 0;
            key|=1u<<(end-1);
        }
        if(!s->even[key]){
            int value=d5_even_model(row,mark,p);
            if(value<0){fprintf(stderr,"ABSTRACT_EVEN_FAIL p=%d %s",p,id);return 0;}
            s->even[key]=(unsigned char)(value+1);++s->even_count;
        }
        int alpha=a+s->even[key]-1+p;
        if(alpha>19)return 0;
        examples[3*p]=(char)('0'+alpha/10);
        examples[3*p+1]=(char)('0'+alpha%10);
        mask|=1u<<p;++s->models;++s->alpha[alpha];
        if(lo>alpha)lo=alpha;
        if(hi<alpha)hi=alpha;
    }
    if(!mask)return 0;
    s->restricted+=(unsigned)((row->s==row->i&&row->i>0)||lone);
    s->hi+=(unsigned)(hi==19);s->lo+=(unsigned)(lo<19);
    return printf("ABSTRACT41 mask=%05x min_example=%d max_example=%d examples=%s %s",mask,lo,hi,examples,id)>0;
}
static int d5_abstract_end(const D5Abstract *s,unsigned rows){
    if(s->tested!=s->forced+s->lone+s->models)return 1;
    for(int j=0;j<20;j++)if(s->alpha[j])printf("ABSTRACT_ALPHA a=%d count=%u\n",j,s->alpha[j]);
    printf("ABSTRACT_DISTINCT marked=%u even=%u\n",s->odd_count,s->even_count);
    printf("ABSTRACT_MODELS rows=%u tested=%u expansion=%u pentagon=%u models=%u restricted_rows=%u "
           "with19=%u below19=%u moments=2 geometry=0 excluded=0 OPEN\n",
           rows,s->tested,s->forced,s->lone,s->models,s->restricted,s->hi,s->lo);
    return fflush(stdout)||ferror(stdout)?1:3;
}
