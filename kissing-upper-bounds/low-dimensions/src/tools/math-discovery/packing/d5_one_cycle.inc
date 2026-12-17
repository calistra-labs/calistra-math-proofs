/* Two simultaneous Gram matrices on the singleton lines. See D5OneCycle.md.
   B is the rounded doubled Gram. Entries off its diagonal are 0,+1,-1. */
enum { OC_N=12, OC_V=122 };
typedef struct {
    int b[OC_N][OC_N],n,k;
    int v[OC_V][5],nv,pick[OC_N];
    unsigned char ok[OC_V][OC_V];
    uint64_t flat,base,choices,nodes[OC_N+1],limit;
} OcCheck;

/* Fraction-free symmetric elimination. Positive modes check 3B+I
   and 26 I - 20 Gram(Y). Count positive pivots of 3B-I, with k positive
   pivots and a negative next one. A replacement tests only its volume. */
static int64_t oc_pivots(const OcCheck *c,int n,int mode,int replace){
    int64_t a[OC_N][OC_N],last=1;int pos=0;
    for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
        int t=c->b[i==replace?c->k:i][j==replace?c->k:j];
        a[i][j]=mode==2?(i==j?10:4-5*t*t):
            (i==j?6+mode:3*t);
    }
    for(int t=0;t<n;t++){
        int64_t diag=a[t][t];
        if(mode<0){
            if(!diag)return -1;
            if((diag>0)==(last>0))++pos;
            if(pos>5 || (t<c->k && pos!=t+1) || (t==c->k && pos!=c->k))return 0;
        }else if(diag<=0)return 0;
        if(t==n-1)return diag<0?-diag:diag;
        for(int i=t+1;i<n;i++)for(int j=t+1;j<=i;j++){
            /* Entries are bordered minors, bounded by 17^(t+1).
               Smaller stages permit direct products in signed C11. */
            int64_t x=a[i][j],y=a[i][t],z=a[j][t];
            if(t<7)a[i][j]=(x*diag-y*z)/last;
            else if(last>0)a[i][j]=d5f_minor(x,diag,y,z,last,1000000);
            else a[i][j]=d5f_minor(y,z,x,diag,-last,1000000);
        }
        last=diag;
    }
    return 1;
}
static int oc_ok(const OcCheck *c,int n){
    for(int mode=2;mode>=-1;mode--)if(mode){
        int64_t f=oc_pivots(c,n,mode,-1);if(f<=0)return (int)f;
    }
    return 1;
}
static void oc_row(OcCheck *c,int n,const int *v,int m){
    for(int i=0;i<m;i++)c->b[n][i]=c->b[i][n]=v[i];
}
static int oc_choices(OcCheck *c,int n,int j);
static int oc_next(OcCheck *c,int n){
    if(++c->nodes[n]>c->limit)return -1;
    if(n==c->n){
        /* The flat case is excluded by the normal-direction test. */
        if(n==12){
            int flat=1;
            for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
                int v=0;
                for(int l=0;l<n;l++)v+=(i==l?2:c->b[i][l])*(j==l?2:c->b[j][l]);
                if(v!=6*(i==j?2:c->b[i][j]))flat=0;
            }
            if(flat){c->flat++;return 1;}
        }
        printf("OPEN frame n=%d k=%d\n",n,c->k);
        for(int i=0;i<n;i++){
            for(int j=0;j<i;j++)printf("%c","-0+"[c->b[i][j]+1]);
            puts("");
        }
        return 0;
    }
    int start=n==c->k?0:c->pick[n-1],viable[OC_V],count=0,repeat=0;
    for(int e=start;e<c->nv;e++){
        int i=c->k;
        while(i<n && c->ok[e][c->pick[i]])++i;
        if(i<n)continue;
        viable[count++]=e;
        repeat|=c->ok[e][e];
    }
    if(!repeat && n+count<c->n)return 1;
    for(int v=0;v<count;v++){
        if(!repeat && n+count-v<c->n)break;
        int e=viable[v];c->pick[n]=e;oc_row(c,n,c->v[e],c->k);
        int f=oc_choices(c,n,c->k);if(f!=1)return f;
    }
    return 1;
}
static int oc_choices(OcCheck *c,int n,int j){
    if(j==n){
        if(n>c->k+1){
            int a=oc_ok(c,n+1);if(a!=1)return a<0?-1:1;
        }
        return oc_next(c,n+1);
    }
    int z=c->ok[c->pick[n]][c->pick[j]];
    for(int t=-1;t<=1;t++)if(z&(1<<(t+1))){
        c->b[n][j]=c->b[j][n]=t;
        int f=oc_choices(c,n,j+1);if(f!=1)return f;
    }
    return 1;
}
static int oc_rows(int m,int z,int *v){
    int first=0;
    for(int i=0;i<m;i++){
        int r=z%3;z/=3;
        if(!first&&r)first=r;
        v[i]=r==2?-1:r;
    }
    return first!=2;
}
static int oc_basis(OcCheck *c,int n,int ways){
    int v[5],k=c->k;
    if(n<k){
        for(int z=0;z<ways;z++)if(oc_rows(n,z,v)){
            oc_row(c,n,v,n);
            int a=oc_ok(c,n+1);if(a<0)return -1;
            if(!a)continue;
            int f=oc_basis(c,n+1,3*ways);if(f!=1)return f;
        }
        return 1;
    }
    c->base++;
    int64_t det=oc_pivots(c,k,-1,-1);if(det<=0)return -1;
    c->nv=0;
    for(int z=0;z<ways;z++)if(oc_rows(k,z,v)){
        oc_row(c,k,v,k);
        int a=oc_ok(c,k+1);if(a<0)return -1;
        if(!a)continue;
        int i=0;
        while(i<k){
            int64_t vol=oc_pivots(c,k,-1,i);
            if(vol<0)return -1;
            if(vol>det)break;
            ++i;
        }
        if(i<k)continue;
        if(c->nv==OC_V)return -1;
        for(i=0;i<k;i++)c->v[c->nv][i]=v[i];
        c->nv++;
    }
    c->choices+=c->nv;
    for(int i=0;i<c->nv;i++){
        oc_row(c,k,c->v[i],k);
        for(int j=0;j<=i;j++){
            oc_row(c,k+1,c->v[j],k);
            int mask=0;
            for(int h=-1;h<=1;h++){
                c->b[k+1][k]=c->b[k][k+1]=h;
                int a=oc_ok(c,k+2);if(a<0)return -1;
                if(a)mask|=1<<(h+1);
            }
            c->ok[i][j]=c->ok[j][i]=(unsigned char)mask;
        }
    }
    return oc_next(c,k);
}
/* D5OneCycle.md. Scalar checks for the twelve-line obstruction. Use
   millionths for the energy gap e, row loss V and squared projections. */
static int oc_constants(void){
    const int64_t s=1000000,gap=14000,loss=4600;
    /* V <= .0046 excludes .02 <= z <= 1/16 on the lower
       rounding branch. The squared error factor is at most 16/3. */
    if(2*20000LL*230000<=loss*s || (250000-20000)*16<3*s ||
       4*16*3*loss>=s)return 0;
    /* 39/56*(gap-4V/3) < (.1-4V)^2, including the slope at zero. */
    if(39*gap>=56*10000 || 39*4*10<=56*3*8)return 0;
    /* 4z(1-z) has squared nonconstant dual norm 64/25+32/7.
       A rank-four rounded tight frame leaves too little in its normal. */
    if((64*7+32*25)*gap>=175*320LL*320 ||
       4*32*loss>=6*280000)return 0;
    /* Pentagons normalized to mass three cost less than 3.002002.
       Three such groups leave V <= .75*.006006. */
    if(P5S!=100000000 || P5_MASS_SLACK!=200000 ||
       3002002LL*2998000<=9*s*s || 3*2002>gap || 9*2002>4*loss)return 0;
    /* Eighteen axes and a group of mass three. S=sum sin^2 <= 1/u.
       With T=max(1,e/.014), all squared-product row sums <= 4.342 T. */
    const int64_t u=2*GM_SUM18,r=4342000,sd=1582,t=1655;
    if(25*(r-4200000)*(r-4200000)<36*gap*s ||
       sd*sd*u<s*s || 4*752*(u-1)<1000*(3*u+1) ||
       2*(867000-866100)<sd || 867*sd>2000000 ||
       t*t*u<252000*r)return 0;
    /* Pay the axis pair excess twice. All losses on the selected
       twelve lines are charged, regardless of the sign of z-1/4. */
    if(16*752*r+3*8*867*t*u>=3*1000*(gap-2002)*u ||
       3*66*gap>4*153*loss)return 0;
    return 1;
}
static int oc_frame(int n){
    if(n!=12 && n!=9)return 2;
    if(!oc_constants())return 1;
    for(int k=1;k<=5;k++){
        OcCheck c={0};
        c.n=n;c.k=k;
        c.limit=2000000;
        int f=oc_basis(&c,0,1);
        printf("OCFRAME n=%d k=%d status=%d bases=%llu choices=%llu levels",n,k,f,
               (unsigned long long)c.base,(unsigned long long)c.choices);
        for(int i=k;i<=n;i++)printf(" %llu",(unsigned long long)c.nodes[i]);
        printf(" flat=%llu\n",(unsigned long long)c.flat);fflush(stdout);
        if(f!=1)return f<0?1:3;
    }
    return 0;
}

/* Exterior loss for a pair of pentagon vertices. See D5NineLines.md.
   For 0<=a<=1/2 certify C(1-a)(1/2-a)^2 >= a(1-lambda*a^2).
   This table is checked independently of the angular box traversal. */
static int oc_pair_poly(int cost,int lambda4){
    const int64_t n=100000;
    if(cost<8 || cost>64 || lambda4<16 || lambda4>24)return 0;
    for(int64_t l=0;l<n/2;l++){
        int64_t h=l+1,r=4*n*n-lambda4*l*l;
        if(r>0 && cost*(n-h)*(n-2*h)*(n-2*h)<h*r)return 0;
    }
    return 1;
}
static int64_t oc_variance(int64_t c){
    const int64_t s=P5S;
    return 405*s/100-d5f_ce(9*c,5)-d5f_ce(3*s*s,4*c);
}
static int oc_rates(const P5Ctx *p){
    const int64_t s=P5S;
    for(int i=0;i<P5_QUAD;i++){
        P5Step u=p5_quad[i];
        if(u.degrees<1 || u.degrees>39 || u.rate<=0 || u.rate>1000 ||
           !oc_pair_poly(u.cost,u.lambda4))return 0;
        int b=u.degrees*P5P;
        int64_t a=p5_rad(b),d=2*(s-p->cosv[b].l);
        int64_t c=d5f_mx(7*s/10,d5f_ce(u.lambda4*d,4));
        if(c>19*s/10)return 0;
        int64_t g=d5f_mn(oc_variance(7*s/10),oc_variance(c));
        int64_t ratio=s-d5f_ce(a*a,12*s);
        if(40000*p5_dn(g*ratio)<31*s*u.rate*u.cost)return 0;
    }
    for(int i=0;i<P5_LINEAR;i++){
        P5Step u=p5_linear[i];
        if(u.degrees<1 || u.degrees>10 || u.rate<=0 || u.rate>1000)return 0;
        int b=u.degrees*P5P;
        int64_t a=p5_rad(b),x=p5_cos(p,P5H-b).h,y=p5_cos(p,30*P5P-b).h;
        int64_t g=21949*s/10000-d5f_ce(81*p5_up(x*x)+219*p5_up(y*y),100);
        int64_t ratio=s-d5f_ce(a*a,3*s);
        int64_t z=(s/2-a)*(s/2-a)/(s-a);
        if(g<=0 || 40000*p5_dn(p5_dn(g*ratio)*z)<31*s*u.rate)return 0;
    }
    return 1;
}
static int oc_exterior_constants(void){
    const int64_t s=1000000,e=7*2002;
    /* Normalization error, both moment errors, four negative margins. */
    if(P5S!=100*s || P5W!=10000 || P5_MARGIN!=3000 || P5_MASS_SLACK!=200000 ||
       2000LL*2000>2*(3*s-2000) || 3*(30+2)>=4*(30-2) ||
       36*e*s>25LL*150000*150000 || 3*e*s>205100LL*205100)return 0;
    /* At most four selected edges. Each contributes both orders to
       E+, bounded here in millionths. The enlarged twelve-line
       obstruction needs V<=.0061 and e+4V/3<=.014. */
    const int64_t z=d5f_ce(501420LL*501420,s);
    const int64_t pos=d5f_ce(8*z*(z-s/4),s);
    if(3*3*2002+4*pos>3*e || 3*3*32+8*pos>3*14000 ||
       3*3*32+8*pos>4*6100)return 0;
    if(4*100*9*6100>=23*s || 4*32*6100>=6*280000)return 0;
    P5Ctx *p=(P5Ctx*)calloc(1,sizeof(*p));if(!p)return 0;
    int ok=p5_init(p) && P5_TRIM>0 && P5_TRIM<P5A &&
        p->cosv[P5A-P5_TRIM].h<=50142000 && oc_rates(p);
    free(p);
    return ok;
}
static int oc_pentagons(void){
    if(!oc_exterior_constants() || oc_frame(12)!=0 ||
       !p5_cover(0,10000000ULL,P5_MARGIN) || !p5_cover(0,10000000ULL,-P5_MARGIN))return 1;
    puts("Excluded 4 through 7 pentagons with 21-3r compatible singletons.");
    return 0;
}
