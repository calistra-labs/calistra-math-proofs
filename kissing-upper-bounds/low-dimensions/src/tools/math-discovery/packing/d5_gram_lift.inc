/* The products below -.93 form a matching. Couple both products
   with every third vertex before charging the matched rows.
   See D5GramLift.md for the prices and directed-pair counts. */
enum { GL_BINS=2000, GL_DEPTH=10000, GL_MAX=700, GL_TILTS=9 };
static const int gl_price[GL_TILTS]={0,20,40,60,80,100,140,200,300};
typedef struct {
    int64_t pair[GL_MAX],pp[30][GL_MAX],pu[30][GL_MAX];
    int64_t peak[GL_TILTS][GL_MAX],tab[2*GL_BINS];
} GlWork;

/* Upper bound on the sum over l third points z of P(x.z)+P(y.z).
   Bin k includes k/10000 <= 1-q <= (k+1)/10000, q=-x.y.
   Subtract a price times |(x+y).z| and restore the price on the
   group using Cauchy-Schwarz, including when l=1. */
static int gl_thirds(GlWork *w,int64_t out[30][GL_MAX],int bins,int price) {
    const int64_t unit=TR/GL_BINS;

    for(int j=0;j<GL_TILTS;j++)
        for(int k=0;k<GL_MAX;k++)w->peak[j][k]=INT64_MIN;
    for(int i=-bins;i<GL_BINS/2;i++)for(int h=i;h<GL_BINS/2;h++){
        /* u,v bound |t+s|,|t-s| from below, in units 1/GL_BINS.
           2(1-q)(1-(t-s)^2/4) >= (t+s)^2 by projection. */
        int a=i+h,u=a>0?a:a< -2?-a-2:0,v=h>i?h-i-1:0;
        int k=(int)d5f_ce(2LL*GL_DEPTH*u*u,4*GL_BINS*GL_BINS-v*v)-1;
        if(k>=GL_MAX)continue;
        if(k<0)k=0;
        /* Repeat with 2(1+q) <= 4-2*k/GL_DEPTH. The index
           ceil(bound)-1 retains a cell meeting the exact endpoint. */
        int64_t r=2*GL_DEPTH-k,den=2LL*GL_BINS*GL_BINS*r-(int64_t)GL_DEPTH*v*v;
        if(den<=0)return 0;
        k=(int)d5f_mx(k,d5f_ce(GL_DEPTH*r*u*u,den)-1);
        if(k>=GL_MAX)continue;
        int64_t sum=w->tab[i+bins]+w->tab[h+bins]
            -(int64_t)price*a*(unit/1000);
        for(int j=0;j<GL_TILTS;j++){
            int64_t z=sum-gl_price[j]*(int64_t)u*(unit/1000);
            if(z>w->peak[j][k])w->peak[j][k]=z;
        }
    }
    for(int k=0;k<GL_MAX;k++) {
        for(int j=0;j<GL_TILTS;j++){
            if(k)w->peak[j][k]=d5f_mx(w->peak[j][k],w->peak[j][k-1]);
            if(w->peak[j][k]< -12*TR || w->peak[j][k]>12*TR)return 0;
        }
        out[0][k]=0;
        for(int l=1;l<=29;l++){
            /* Average absolute sum <= sqrt((1-q)(l+2)/l). */
            int64_t rho=d5p3_sqrt_up(d5f_ce((k+1)*INT64_C(100000000)*(l+2),l));
            int64_t best=w->peak[0][k];
            for(int j=1;j<GL_TILTS;j++){
                int64_t z=w->peak[j][k]+d5f_ce(rho*gl_price[j],10);
                if(z<best)best=z;
            }
            out[l][k]=l*best;
        }
    }
    return 1;
}

/* Coefficients on 1,3,5. A zero cross triple means use the same
   correction on both populations. Otherwise complete each 2 by 2
   block with ceil(cross^2/covered) on the uncovered diagonal. */
static const int gl_candidates[][6]={
    {43442,115614,44077},
    {43135,114555,41068},
    {43002,113845,39416},
    {42957,113604,38860},
    {42854,113038,37516},
    {43135,114555,41068,35569,103430,24385},
    {43002,113845,39416,35569,103430,24385},
    {42957,113604,38860,35569,103430,24385},
    {40154,113038,37516,41482,113038,37516},
    {41354,113038,37516,42097,113038,37516},
    {41254,113038,37516,42046,113038,37516},
    {41854,113038,37516,42351,113038,37516},
    {42254,113038,37516,42553,113038,37516}
};
static int gl_charge(GlWork *w,int price,int same,int64_t diag,int64_t other,
                     int64_t off,int64_t u,int64_t D,int score[44][22]) {
    for(int m=11;m<=29;m+=2)for(int pairs=0;2*pairs<m;pairs++){
        int c=2*pairs,f=m-c;
        int64_t uu=f*(other+(f-1)*off);
        /* Covered weight 16, uncovered weight v. PP is counted in
           outgoing rows, PU in BOTH directions, UU separately. */
        for(int v=8;v<=28;v++){
            int64_t total=c*16+f*v,top=0;
            if(pairs) {
                top=INT64_MIN;
                for(int k=0;k<GL_MAX;k++) {
                    int64_t pay=(c-2)*price*(int64_t)(k+1)*10;
                    int64_t q=256*(2*w->pair[k]+w->pp[c-2][k]+pay)+32*v*w->pu[f][k];
                    if(!price && v==8 && same)q=d5f_mn(q,256*(2*w->pair[k]+w->pu[m-2][k]));
                    if(q>top)top=q;
                }
            }
            int64_t q=256*c*diag+pairs*top+v*v*uu-total*total*u;
            if(q<=0 || q>INT64_MAX/43)return 0;
            int64_t den=d5f_ce(m*q,total*total);
            if(den<D)return 0;
            int val=(int)(m*D*d5f_scale/den);
            if(val>score[m][pairs])score[m][pairs]=val;
            if(!pairs)break;
        }
    }
    return 1;
}

static int gl_score(GlWork *w,const D5fPair3Ctx *p,const int *h,int score[44][22]) {
    if(TR!=100000000 || D5P3_CS!=100000 || !p->valid)return 0;
    const int64_t t=TR-GL_MAX*(TR/GL_DEPTH),y=d5p3_mate_up(t),unit=TR/GL_BINS;
    if(t!=93000000 || y>=t || y<TR50)return 0;
    int bins=(int)d5f_ce(y,unit);
    int64_t a[11]={0},b[11]={0},g[11]={0},diag=0,other=0,u=p->unon[1],D=p->f1[1]-u;
    int same=!h[3] && !h[4] && !h[5];
    for(int j=1;j<=10;j++) {
        int64_t x=(j&1)?(j<=5?h[j/2]:0):d5p3_certs[1].c[j/2-1];
        int64_t v=(!same && (j&1) && j<=5)?h[3+j/2]:x;
        if(x<0 || x>200000 || v<0 || v>200000 || (!x && v))return 0;
        int64_t r=x?d5f_ce(v*v,x):0;
        if(r>200000 || r*x<v*v)return 0;
        a[j]=x*(TR/D5P3_CS);b[j]=r*(TR/D5P3_CS);g[j]=v*(TR/D5P3_CS);
        diag+=a[j];other+=b[j];
    }
    if(diag>6*TR || other>6*TR || u>=0 || u< -TR || D<=0 || D>3*TR)return 0;
    int64_t off=qs_high(b,b,-t,TR50);
    if(off< -other || off>other)return 0;
    for(int i=-bins;i<GL_BINS/2;i++)
        w->tab[i+bins]=qs_high(g,g,i*unit,(i+1)*unit);
    if(!gl_thirds(w,w->pu,bins,0))return 0;
    for(int i=-bins;i<GL_BINS/2;i++)
        w->tab[i+bins]=qs_high(a,a,i*unit,(i+1)*unit);
    for(int k=0;k<GL_MAX;k++){
        int64_t x= -TR+k*(TR/GL_DEPTH);
        w->pair[k]=qs_high(a,a,x,x+TR/GL_DEPTH);
        if(w->pair[k]< -diag || w->pair[k]>diag)return 0;
    }
    /* Sum of the signed covered columns is <= (c-2) sum (1-q).
       Hence a nonnegative price is chosen outside the depth scan. */
    const int prices[]={0,10,25};
    for(int j=0;j<3;j++)
        if(!gl_thirds(w,w->pp,bins,prices[j]) ||
           !gl_charge(w,prices[j],same,diag,other,off,u,D,score))return 0;
    return 1;
}

static int gl_lift(GyLedger *a){
    int z[42]={0},score[44][22]={{0}};
    D5fPair3Ctx p={0};
    if(!d5p3_init(&p,z))return 0;
    GlWork *w=(GlWork *)calloc(1,sizeof *w);
    int ok=w && p.unon[1]<0 && a->budget[1]==d5f_ce((p.f1[1]-p.unon[1])*d5f_scale,-p.unon[1]);
    for(size_t j=0;ok && j<sizeof gl_candidates/sizeof *gl_candidates;j++)
        ok=gl_score(w,&p,gl_candidates[j],score);
    const int bad[6]={1,-1,0};
    if(ok && gl_score(w,&p,bad,score))ok=0;
    free(w);
    d5p3_free(&p);
    if(!ok)return 0;
    for(int m=11;m<=29;m+=2) {
        int worst=0;
        for(int r=0;r<=m/2;r++){
            if(score[m][r]<=0)return 0;
            if(score[m][r]<score[m][worst])worst=r;
        }
        int *v=&a->divided[1][m][1];
        printf("LIFT43 m=%d previous=%d score=%d pairs=%d free=%d full=%d\n",
            m,*v,score[m][worst],worst,score[m][0],score[m][m/2]);
        if(score[m][worst]>*v)*v=score[m][worst];
    }
    return 1;
}
