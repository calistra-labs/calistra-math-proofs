/* Quantitative exclusion around all circulant Gram matrices on an odd
   cycle in R^5. See D5CyclicNeighborhood.md. The outside lines need
   no symmetry. This test never closes an unrestricted census row. */
#ifndef D5_CYCLIC_NEIGHBORHOOD_INC
#define D5_CYCLIC_NEIGHBORHOOD_INC
typedef struct {int n,cs[13][4],er[13][4],bmax,dmax,coeff,coeff2,tol;unsigned long long nodes;} D5rOutside;
static int64_t d5r_sq(int x){return (int64_t)x*x;}
static int64_t d5r_min(int l,int h){return l<=0&&h>=0?0:d5f_mn(d5r_sq(l),d5r_sq(h));}
static int64_t d5r_max(int l,int h){return d5f_mx(d5r_sq(l),d5r_sq(h));}
static int64_t d5r_pen(int64_t z){
    const int64_t S=d5f_scale; return z*(S-4*d5f_ce(z,S))/S;
}
/* Bound the loss on all products against one outside line.
   Variables are the cosine and sine coefficients of the highest
   and next highest modes, then the constant coefficient. */
static int d5r_box(D5rOutside *c,const int *lo,const int *hi) {
    if(++c->nodes>30000000ULL)return 0;
    const int64_t S=d5f_scale;
    int l[5],h[5];for(int i=0;i<5;++i){l[i]=lo[i];h[i]=hi[i];}
    h[1]=(int)d5f_mn(h[1],(23*h[0]+99)/100);
    l[0]=(int)d5f_mx(l[0],100*l[1]/23);
    if(l[0]>h[0]||l[1]>h[1])return 1;
    int64_t a0=d5r_min(l[0],h[0])+d5r_min(l[1],h[1]);
    int64_t b0=d5r_min(l[2],h[2])+d5r_min(l[3],h[3]);
    int64_t d0=d5r_min(l[4],h[4]);
    if(a0+b0*S/c->bmax+d0*S/c->dmax>S*S)return 1;
    int64_t a1=d5r_max(l[0],h[0])+d5r_max(l[1],h[1]);
    int64_t b1=d5r_max(l[2],h[2])+d5r_max(l[3],h[3]);
    int64_t need=d5f_ce(a1*c->coeff+(int64_t)c->coeff2*b1,S)-S*c->tol;
    if(need<=0)return 1;
    int64_t sum=0;
    for(int i=0;i<c->n;++i){
        int64_t L=(l[4]-100)*S,H=(h[4]+100)*S;
        for(int j=0;j<4;++j) {
            int64_t t=c->cs[i][j],e=(int64_t)c->er[i][j]*d5f_mx(-l[j],h[j]);
            L+=t*(t<0?h[j]:l[j])-e;
            H+=t*(t<0?l[j]:h[j])+e;
        }
        if(L>S*S/2||H<-S*S/2)return 1;
        int x=(int)d5f_mx(-S/2,d5f_fl(L,S)),y=(int)d5f_mn(S/2,d5f_ce(H,S));
        sum+=d5f_mn(d5r_pen(d5r_min(x,y)),d5r_pen(d5r_max(x,y)));
        if(sum>=need)return 1;
    }
    int p=0;for(int i=1;i<5;++i)if(h[i]-l[i]>h[p]-l[p])p=i;
    if(h[p]-l[p]<=1) {
        printf("BOX unresolved penalty %lld need %lld",(long long)sum,(long long)need);
        for(int i=0;i<5;++i)printf(" [%d,%d]",l[i],h[i]);
        puts("");return 0;
    }
    int mid=(h[p]+l[p])/2,old=h[p];h[p]=mid;
    if(!d5r_box(c,l,h))return 0;
    h[p]=old;l[p]=mid;return d5r_box(c,l,h);
}
typedef struct {int n,b,d,k,h;} D5rBand;
static const D5rBand d5r_bands[]={
    {7,9300,300,15000,45000},{7,9900,450,13500,45000},
    {7,10300,655,9000,45000},{7,11000,930,4000,45000},
    {7,11200,1050,3950,29000},{7,12000,1250,2300,23000},{7,12500,1600,1000,17000},
    {9,25000,500,14000,15000},{9,26000,1200,8000,10000},
    {11,39000,600,24000,24000},{11,41000,1200,14000,14000},
    {13,59000,600,14000,15000},{13,63000,1200,8000,10000}
};
enum { D5rCount=sizeof(d5r_bands)/sizeof(d5r_bands[0]) };
typedef struct {int n,j,k,use[D5rCount];P5I x[21],y[21];int nodes,need;} D5rSearch;
/* Complete the square against the second harmonic frame penalty. */
static int d5r_saving(int n,int al,int ah,int bl,int bh,int dh,int q,int *use) {
    const int64_t S=d5f_scale;
    for(int r=0;r<D5rCount;++r){
        const D5rBand p=d5r_bands[r];
        if(p.n!=n||p.b<bh||p.d<dh)continue;
        int m=(n+1)/2;
        const int64_t v=d5f_ce((int64_t)bh*p.h,S);
        int64_t t=((int64_t)p.k*al*(84*S/10-m*ah)+(int64_t)p.h*bl*(84*S/10-m*bh))/(S*S);
        t-=(21-m)*100+2*m*100;
        int64_t norm=d5f_ce(2*(d5r_sq(p.k)+v*v),S);
        int64_t saving=d5f_fl(2*m*t,3*n)-d5f_ce(m*m*norm,5*n*n);
        if(m*m*(S+2*q)-n*m*S<n*saving){++use[r];return 1;}
    }
    return 0;
}
static P5I d5r_cos(int i,int n) {
    i%=2*n;if(i>n)i=2*n-i;
    int s=i*2>n?-1:1;if(s<0)i=n-i;
    int a=d5f_coslo(i,n),b=d5f_downcos(i,n);
    return s>0?(P5I){a,b}:(P5I){-b,-a};
}
static int d5r_qmax(int x) {
    const int64_t S=d5f_scale;
    int64_t z=x*(int64_t)x,a=z/S,b=d5f_ce(z,S);
    return (int)d5f_ce(d5f_mx(a*(4*a-S),b*(4*b-S)),3*S);
}
static int d5r_error(int n) {
    if(n>=25)return 10000;
    if(n>=17)return 4000;
    return n==15?500:200;
}
/* Cover the closed triangle (b,d)>=0, b+d<=1 for two frequencies.
   Every reference inner product is affine in b,d. */
static int d5r_cover(D5rSearch *c,int bl,int bh,int dl,int dh) {
    const int64_t S=d5f_scale;
    if(++c->nodes>5000000)return 0;
    if(bl+dl>S)return 1;
    if(bh>S-dl)bh=(int)(S-dl);
    if(dh>S-bl)dh=(int)(S-bl);
    int al=(int)d5f_mx(0,S-bh-dh),ah=(int)S-bl-dl;
    int q=0;
    for(int i=1;i<=c->n/2;++i){
        int64_t x=c->x[i].l,y=c->y[i].l;
        int l=(int)d5f_fl(x*S+(y-x)*(y>=x?bl:bh)+(S-x)*dl,S)-d5r_error(c->n);
        x=c->x[i].h;y=c->y[i].h;
        int h=(int)d5f_ce(x*S+(y-x)*(y>=x?bh:bl)+(S-x)*dh,S)+d5r_error(c->n);
        if(i==1){
            if(l>=-S/2)return 1;
            q=d5r_qmax((int)d5f_mn(-l,S));
            if(2*(c->n+1)*q<(c->n-1)*S)return 1;
        }else{
            if(l>S/2||h<-S/2)return 1;
            l=(int)d5f_mx(l,-S/2);h=(int)d5f_mn(h,S/2);
            if(l>0||h<0)q+=(int)d5f_mn(0,d5f_mx(d5r_qmax(l),d5r_qmax(h)));
        }
    }
    if(2*(c->n+1)*q<(c->n-1)*S)return 1;
    if(c->j==c->n/2-1&&c->k==c->n/2&&d5r_saving(c->n,al,ah,bl,bh,dh,q,c->use)){++c->need;return 1;}
    if(bh-bl<=1&&dh-dl<=1) {
        printf("BOX ring unresolved n=%d j=%d k=%d b=[%d,%d] d=[%d,%d] q=%d\n",c->n,c->j,c->k,bl,bh,dl,dh,q);return 0;
    }
    if(bh-bl>=dh-dl){
        int mid=(bl+bh)/2;
        return d5r_cover(c,bl,mid,dl,dh)&&d5r_cover(c,mid,bh,dl,dh);
    }
    int mid=(dl+dh)/2;
    return d5r_cover(c,bl,bh,dl,mid)&&d5r_cover(c,bl,bh,mid,dh);
}
static int d5r_verify(void) {
    D5rOutside c={0};
    if(!d5f_shape_constants()||d5f_scale!=100000)return 0;
    for(int i=0;i<D5rCount;++i){
        D5rBand r=d5r_bands[i];c.n=r.n;
        if(c.n<7||c.n>13||!(c.n&1)||r.b<=0||r.b>100000||r.d<=0||r.d>100000||
           r.k<0||r.k>100000||r.h<0||r.h>100000||d5r_error(c.n)!=200)return 0;
        for(int z=0;z<c.n;++z)for(int j=0;j<4;++j){
            int t=((j&1)?c.n:0)-4*(c.n/2-j/2)*z;if(t<0)t=-t;
            P5I v=d5r_cos(t,2*c.n);
            if(t%c.n==0&&(t/c.n)%2)v.l=v.h=0;
            c.cs[z][j]=(v.l+v.h)/2;c.er[z][j]=(v.h-v.l+1)/2;
        }
        c.bmax=r.b;c.dmax=r.d;c.coeff=r.k;c.tol=100;c.coeff2=r.h;
        int b=d5f_sqrtup((int64_t)c.bmax*d5f_scale),d=d5f_sqrtup((int64_t)c.dmax*d5f_scale);
        int l[5]={0,0,-b,-b,-d},h[5]={100000,23000,b,b,d};
        c.nodes=0;
        int z=d5r_box(&c,l,h);
        printf("BOX projection n=%d b<=%d d<=%d k=%d h=%d boxes=%llu ok=%d\n",c.n,c.bmax,c.dmax,c.coeff,c.coeff2,c.nodes,z);
        fflush(stdout);if(!z)return 0;
    }
    int valid=1;
    for(int n=7;n<=41;n+=2){
        D5rSearch s={0};s.n=n;int ok=1;
        for(int k=2;k<=n/2;++k)for(int j=1;j<k;++j){
            s.k=k;s.j=j;
            for(int i=1;i<=n/2;++i){s.x[i]=d5r_cos(2*i*k,n);s.y[i]=d5r_cos(2*i*j,n);}
            if(!d5r_cover(&s,0,d5f_scale,0,d5f_scale))ok=0;
        }
        printf("BOX cyclic n=%d product_error=%d boxes=%d outside=%d ok=%d",n,d5r_error(n),s.nodes,s.need,ok);
        if(n<=13){
            if(!s.need)valid=0;
            for(int j=0;j<D5rCount;++j)if(d5r_bands[j].n==n)printf(" %d",s.use[j]);
        }
        puts("");if(!ok)valid=0;
    }
    if(valid)puts("Excluded cyclic neighborhoods at all 18 odd lengths from 7 to 41. General cycles remain open.");
    return valid;
}
#endif
