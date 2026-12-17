/* Mixed three-component transfer, in the same translation unit as
   the integer interval and matched-row owners. Only the transfer below
   is run. See D5ThreeComponents.md for the small-order hypotheses. */
#define main d5_three_original_main
#include "verify_d5_exchange.c"
#undef main

typedef struct {
    int g2,g10;
} TcShape;

typedef struct {
    int adaptive,covered[3],mixed[3],free_diag[3];
} TcRow;
enum { TC_U=-10542153, TC_D=223326153, TC_UNIT=100000 };

/* In each even degree use a single column of features for all classes,
   then round only the diagonal upward. Use interval coefficients for
   the unrounded outer products on distinct classes. */
static int tc_even(TcShape s,TcShape t,int64_t *lo,int64_t *hi){
    if(s.g2<80000000 || s.g2>95000000 || s.g10<10000000 || s.g10>30000000 ||
       t.g2<80000000 || t.g2>95000000 || t.g10<10000000 || t.g10>30000000)return 0;
    for(int j=2;j<=10;j+=2){
        int64_t a=j==2?s.g2:j==10?s.g10:j==4?TR:0;
        int64_t b=j==2?t.g2:j==10?t.g10:j==4?TR:0;
        int64_t f=d5p3_certs[1].c[j/2-1]*INT64_C(1000);
        lo[j]=f?a*b/f:0;
        hi[j]=f?d5f_ce(a*b,f):0;
    }
    return 1;
}
static int64_t tc_cross(TcShape s,TcShape t){
    int64_t low[11]={0},high[11]={0};
    if(!tc_even(s,t,low,high))return 0;
    return qs_high(low,high,0,TR50);
}

/* The three odd degrees use a separate two-class block in each
   component. A zero last entry asks for the least upward completion. */
static int tc_poly(TcShape s,const TcRow *q,int64_t *a,int64_t *g,int64_t *b){
    int64_t low[11]={0};
    if(!tc_even(s,s,low,a) || q->adaptive<0 || q->adaptive>1)return 0;
    int64_t x=0,y=0,z=0;
    for(int j=1;j<=10;j++){
        if(j%2==0)g[j]=b[j]=a[j];
        else if(j<=5){
            int64_t h=q->covered[j/2],v=q->mixed[j/2],r=q->free_diag[j/2];
            if(h<=0 || h>200000 || v<0 || v>200000 || r<0 || r>200000)return 0;
            a[j]=h*1000;
            g[j]=v*1000;
            b[j]=r?r*1000:d5f_ce(g[j]*g[j],a[j]);
            if(b[j]>2*TR || b[j]*a[j]<g[j]*g[j])return 0;
        }
        x+=a[j];y+=g[j];z+=b[j];
    }
    return x<=6*TR && y<=6*TR && z<=6*TR;
}
/* Corrections in thousandths on the harmonic feature of a covered
   pair. The rank-one column acts on the sum over BOTH endpoints. */
typedef struct {int e[3];} TcStep;
/* The original three-component certificate uses the first 11 steps.
   In the census we also allow the degree-five amplitude to vary. */
enum { TC_ORIGINAL_STEPS=11 };
static const TcStep tc_step[]={
    {{0,0,0}},{{5,0,0}},{{-5,0,0}},{{-10,0,0}},{{10,0,0}},{{-20,0,0}},
    {{20,0,0}},{{-8,4,0}},{{8,-4,0}},{{-8,-4,0}},{{8,4,0}},
    {{0,0,-4}},{{0,0,4}},{{0,-3,-6}},{{0,3,6}},{{0,-3,6}},{{0,3,-6}},
    {{-8,4,6}},{{8,-4,-6}},{{-8,4,-6}},{{8,-4,6}},
    {{-8,-4,6}},{{8,4,-6}},{{-8,-4,-6}},{{8,4,6}},
    {{-5,2,-2}},{{5,-2,2}},{{-5,2,2}},{{5,-2,-2}},
    {{-3,0,2}},{{3,0,-2}},{{-3,0,-2}},{{3,0,2}},
    {{-3,1,-1}},{{3,-1,1}},{{-3,1,1}},{{3,-1,-1}}
};
static const int tc_free[]={128,127,129,126,130,124,132,120,136,112,144};
enum { TC_WEIGHTS=sizeof tc_free/sizeof *tc_free };
typedef struct {
    GlWork w;
    int cases,all_orders;
    int64_t bound[][15][GL_MAX][TC_WEIGHTS];
} TcWork;
static int tc_charge(TcWork *work,TcShape s,const TcRow *q,int score[44][22],
                     const TcStep *step,int count){
    GlWork *w=&work->w;
    int cases=work->cases?work->cases:1;
    int stride=work->all_orders?1:2;
    if(cases<1 || cases>(int)TC_WEIGHTS || tc_free[0]!=128)return 0;
    for(int j=0;j<cases;j++)if(tc_free[j]<112 || tc_free[j]>144)return 0;
    int64_t a[11]={0},b[11]={0},g[11]={0},e=0;
    if(!tc_poly(s,q,a,g,b) || count<=0 || (size_t)count>sizeof tc_step/sizeof *tc_step)return 0;
    for(int j=1;j<=10;j++)e+=b[j];
    const int64_t t=TR-GL_MAX*(TR/GL_DEPTH),unit=TR/GL_BINS;
    const int64_t y=d5p3_mate_up(t);
    if(GL_DEPTH!=10000 || GL_MAX!=700 || t!=93000000 || y>=t || y<TR50 || GL_BINS!=2000)return 0;
    int bins=(int)d5f_ce(y,unit);
    int64_t off=qs_high(b,b,-t,TR50);
    if(off< -e || off>e)return 0;

    for(int r=0;r<count;r++){
        int64_t d=0,l=0,err=0;
        for(int j=1;j<=10;j++){
            if((j&1) && j<=5){
                int64_t h=q->covered[j/2],v=q->mixed[j/2],x=step[r].e[j/2];
                if(x< -200 || x>200)return 0;
                a[j]=h*(1000+2*x);
                g[j]=v*(1000+x);
                err+=h*x*x*(j*(j+3)/2);
            }
            d+=a[j];l+=g[j];
        }
        if(d>6*TR || l>6*TR)return 0;
        for(int i=-bins;i<GL_BINS/2;i++)
            w->tab[i+bins]=qs_high(g,g,i*unit,(i+1)*unit);
        if(!gl_thirds(w,w->pu,bins,0))return 0;
        for(int i=-bins;i<GL_BINS/2;i++)
            w->tab[i+bins]=qs_high(a,a,i*unit,(i+1)*unit);
        if(!gl_thirds(w,w->pp,bins,0))return 0;
        /* The second-order term is bounded simultaneously for all
           pairs by p times the sum of the squared changes. Each
           depth may now select its step independently. */
        for(int k=0;k<GL_MAX;k++){
            int64_t x= -TR+k*(TR/GL_DEPTH);
            int64_t pair=qs_high(a,a,x,x+TR/GL_DEPTH);
            if(pair< -d || pair>d)return 0;
            /* h / 1e5, squared step / 1e6, depth / 1e4, result in 1e8. */
            int64_t pay=d5f_ce(err*(k+1),10000000);
            for(int m=11;m<=29;m+=stride)for(int p=1;p<=m/2;p++){
                /* Factor out one weight of 128. Keep the free
                   weight fixed until every pair depth is covered. */
                int64_t own=2*(d+pair)+w->pp[2*p-2][k]+p*pay;
                int64_t cross=2*w->pu[m-2*p][k];
                int64_t *u=work->bound[(m-11)/stride][p][k];
                for(int j=0;j<cases;j++){
                    int64_t z=128*own+tc_free[j]*cross;
                    if(!r || z<u[j])u[j]=z;
                }
            }
        }
    }
    for(int m=11;m<=29;m+=stride)for(int p=0;p<=m/2;p++){
        int f=m-2*p;
        int64_t peak[TC_WEIGHTS]={0};
        if(p){
            for(int j=0;j<cases;j++)peak[j]=INT64_MIN;
            for(int k=0;k<GL_MAX;k++)for(int j=0;j<cases;j++)
                peak[j]=d5f_mx(peak[j],work->bound[(m-11)/stride][p][k][j]);
        }
        for(int j=0;j<(p?cases:1);j++){
            int v=tc_free[j];
            int64_t mass=256*p+f*v;
            int64_t den=f*v*v*(e+(f-1)*off)+128*p*peak[j]-mass*mass*TC_U;
            if(den<=0 || den>INT64_MAX/m || m*den<mass*mass*TC_D)return 0;
            int z;
            if(!j){
                if(den%(128*128))return 0;
                z=(int)((int64_t)m*m*TC_D*TC_UNIT/(den/(128*128)));
            }else z=(int)((int64_t)m*TC_D*TC_UNIT/d5f_ce(m*den,mass*mass));
            if(z>score[m][p])score[m][p]=z;
        }
    }
    return 1;
}


/* With no pair below -.93, split once more at -.90. */
static int tc_middle(TcShape s,int score[44][22],int stride){
    static const TcRow middle[]={
        {0,{43442,115614,44077},{43045,113595,38470},{42652,111613,33577}},
        {0,{43135,114555,41068},{42892,113074,37134},{42652,111613,33577}},
        {0,{42957,113604,38860},{42804,112604,36122},{42652,111613,33577}}
    };
    int best[30][15]={{0}};
    int64_t t=90000000,y=d5p3_mate_up(t);
    if(y>=t || y<TR50)return 0;
    for(size_t j=0;j<sizeof middle/sizeof *middle;j++){
        int64_t a[11]={0},g[11]={0},b[11]={0},d=0,e=0;
        if(!tc_poly(s,middle+j,a,g,b))return 0;
        for(int i=1;i<=10;i++){d+=a[i];e+=b[i];}
        int64_t pair=qs_high(a,a,-93000000,-t);
        int64_t pp=qs_high(a,a,-y,TR50),pu=qs_high(g,g,-y,TR50);
        int64_t uu=qs_high(b,b,-t,TR50);
        for(int m=11;m<=29;m+=stride)for(int r=0;r<=m/2;r++){
            int c=2*r,f=m-c;
            int64_t q=c*(d+pair+(c-2)*pp)+2*c*f*pu+f*(e+(f-1)*uu);
            int64_t den=q-(int64_t)m*m*TC_U;
            if(den<(int64_t)m*TC_D)return 0;
            int z=(int)((int64_t)m*m*TC_D*TC_UNIT/den);
            if(z>best[m][r])best[m][r]=z;
        }
    }
    for(int m=11;m<=29;m+=stride){
        int bound=best[m][0];
        for(int r=1;r<=m/2;r++)if(best[m][r]<bound)bound=best[m][r];
        printf("MIDDLE m=%d before=%d after=%d\n",m,score[m][0],bound);
        if(bound>score[m][0])score[m][0]=bound;
    }
    return 1;
}
static const TcShape tc_shape[]={
    {88127000,24657000},
    {88119000,24410430},
    {88092800,23424150},
    {88136000,24903570}
};
enum { TC_N=sizeof tc_shape/sizeof *tc_shape };
static const struct { int shape; TcRow q; } tc_rows[]={
    {0,{0,{42957,113604,38860},{35569,103430,24385},{0}}},
    {0,{1,{40500,114500,38300},{41660,113766,37905},{42854,113038,37516}}},
    {0,{1,{41800,115538,39516},{42323,114281,38503},{42854,113038,37516}}},
    {0,{1,{42100,115538,39516},{42475,114281,38503},{42854,113038,37516}}},
    {1,{0,{43090,114595,41150},{42952,113840,39337},{0}}},
    {2,{0,{42863,114580,41000},{42763,113930,39444},{0}}},
    {3,{0,{40094,112987,37427},{41470,112987,37427},{42894,112987,37427}}},
    {3,{0,{41194,112987,37427},{42035,112987,37427},{42894,112987,37427}}},
    {3,{0,{42957,113604,38860},{35569,103430,24385},{0}}}
};
static const int tc_profiles[][4]={
    {0,5,5,33},
    {0,5,7,31},
    {0,5,9,29},
    {0,5,11,27},
    {0,5,13,25},
    {0,5,15,23},
    {0,5,17,21},
    {0,5,19,19},
    {0,7,7,29},
    {0,7,9,27},
    {0,7,11,25},
    {0,7,13,23},
    {0,7,15,21},
    {0,9,9,25},
    {0,9,11,23},
    {0,9,13,21},
    {0,9,15,19},
    {0,9,17,17},
    {0,11,11,21},
    {0,11,13,19},
    {0,11,15,17},
    {0,13,13,17},
    {0,13,15,15},
    {1,5,5,31},
    {1,5,7,29},
    {1,5,9,27},
    {1,5,11,25},
    {1,5,13,23},
    {1,7,11,23},
    {1,9,11,21},
    {1,11,11,19},
    {1,11,13,17},
    {1,11,15,15},
    {1,13,13,15}
};

typedef struct {
    int cap[TC_N][34],limit[44];
    int64_t cross[TC_N][TC_N];
} TcTable;
static int tc_init(TcTable *t,int weighted){
    if(TR!=100000000 || D5P3_CS!=TC_UNIT || d5f_scale!=TC_UNIT ||
       tc_shape[0].g2!=88127000 || tc_shape[0].g10!=24657000)return 0;
    const int f[5]={88127,100000,0,0,24657};
    for(int i=0;i<5;i++)if(f[i]!=d5p3_certs[1].c[i])return 0;
    for(int i=0;i<TC_N;i++)for(int j=0;j<=i;j++){
        int64_t v= -tc_cross(tc_shape[i],tc_shape[j]);
        if(v<=0 || v>TR/5)return 0;
        t->cross[i][j]=t->cross[j][i]=v;
    }
    int z[42]={0};
    D5fPair3Ctx ctx={0};GyLedger gy={0};
    if(!d5p3_init(&ctx,z))return 0;
    gy.budget[1]=(int)d5f_ce((int64_t)TC_D*TC_UNIT,-TC_U);
    int ok=ctx.unon[1]==TC_U && ctx.f1[1]==TC_D+TC_U;
    for(size_t i=0;ok && i<sizeof gy_certs/sizeof *gy_certs;i++)
        if(gy_certs[i].ci==1)ok=gy_bound(&gy,&ctx,gy_certs+i,0);
    d5p3_free(&ctx);
    if(!ok)return 0;
    t->cap[0][1]=TC_UNIT;
    if(N43_FIVE<2995 || N43_SEVEN<3903 || N43_NINE<4750)return 0;
    t->cap[0][5]=299500;t->cap[0][7]=390300;t->cap[0][9]=475000;
    t->cap[0][31]=gy.cap[1][31];t->cap[0][33]=gy.cap[1][33];
    TcWork *w=(TcWork *)calloc(1,sizeof *w+(weighted==2?19:10)*sizeof *w->bound);
    if(!w)return 0;
    w->all_orders=weighted==2;
    int stride=w->all_orders?1:2;
    w->cases=weighted?TC_WEIGHTS:1;
    for(int i=0;ok && i<TC_N;i++){
        int score[44][22]={{0}};
        for(size_t j=0;ok && j<sizeof tc_rows/sizeof *tc_rows;j++)
            if(tc_rows[j].shape==i){
                const TcRow *q=&tc_rows[j].q;
                int count=q->adaptive?TC_ORIGINAL_STEPS:1;
                if(weighted && !i && q->adaptive)count=(int)(sizeof tc_step/sizeof *tc_step);
                ok=tc_charge(w,tc_shape[i],q,score,tc_step,count);
            }
        if(ok && !i)ok=tc_middle(tc_shape[i],score,stride);
        for(int n=11;ok && n<=29;n+=stride){
            int bound=score[n][0];
            for(int r=1;r<=n/2;r++)if(score[n][r]<bound)bound=score[n][r];
            if(bound<=0 || bound>n*TC_UNIT)ok=0;
            t->cap[i][n]=bound;
            if(weighted && !i){
                printf("ADAPT%d m=%d cap=%d by_pairs=",w->all_orders?41:43,n,bound);
                for(int p=0;p<=n/2;p++)printf("%s%d",p?",":"",score[n][p]);
                puts("");
            }
        }
    }
    free(w);
    return ok;
}

/* Diagonal upper bounds and negated off-diagonal upper bounds.
   Nonnegative elimination multipliers preserve all entrywise bounds. */
typedef struct { int64_t b[4][4]; } TcMatrix;
static int tc_margin(TcMatrix *m,int n,int64_t *margin){
    if(n<2 || n>4)return 0;
    for(int i=0;i<n;i++)for(int j=0;j<=i;j++)
        if(m->b[i][j]<=0 || m->b[i][j]>3*TR)return 0;
    for(int p=n-1;p>=2;p--){
        int64_t q=m->b[p][p];
        for(int i=0;i<p;i++)for(int j=0;j<=i;j++){
            int64_t v=m->b[p][i]*m->b[p][j]/q;
            m->b[i][j]+=i==j?-v:v;
            if(m->b[i][j]<=0 || m->b[i][j]>3*TR)return 0;
        }
    }
    *margin=m->b[1][0]*m->b[1][0]-m->b[0][0]*m->b[1][1];
    return 1;
}
static int tc_test_caps(const TcTable *t,const int *cap,const int *k,int n,int64_t *margin){
    TcMatrix h={0};
    if(n<2 || n>4)return 0;
    for(int i=0;i<n;i++){
        int c=cap[i];
        if(c<=0 || c>43*TC_UNIT || k[i]<0 || k[i]>=(int)TC_N)return 0;
        h.b[i][i]=TC_U+d5f_ce((int64_t)TC_D*TC_UNIT,c);
        for(int j=0;j<i;j++)h.b[i][j]=t->cross[k[i]][k[j]];
    }
    return tc_margin(&h,n,margin);
}
static int tc_test(const TcTable *t,const int *m,const int *k,int n,int64_t *margin){
    int cap[4]={0};
    if(n<3 || n>4)return 0;
    for(int i=0;i<n;i++){
        if(k[i]<0 || k[i]>=(int)TC_N || m[i]<1 || m[i]>33)return 0;
        cap[i]=t->cap[k[i]][m[i]];
    }
    return tc_test_caps(t,cap,k,n,margin);
}

/* Isolate the effect of changing the even columns on (5,19,19).
   Compare single fixed odd corrections, without adaptive steps. */
static int tc_static(const TcTable *t){
    TcTable u=*t;
    const TcRow row={0,{43135,114555,41068},{42994,113794,39251},{0}};
    TcWork *w=(TcWork *)calloc(1,sizeof *w+10*sizeof *w->bound);
    int score[44][22]={{0}};
    int ok=w && tc_charge(w,tc_shape[0],&row,score,tc_step,1);
    free(w);
    if(!ok)return 0;
    int v=score[19][0];
    for(int p=1;p<=9;p++)if(score[19][p]<v)v=score[19][p];
    u.cap[0][19]=v;
    const int m[3]={19,19,5},fixed[3]={0,0,0},mixed[3]={1,1,0};
    int64_t a,b;
    if(!tc_test(&u,m,fixed,3,&a) || !tc_test(&u,m,mixed,3,&b))return 0;
    printf("STATIC43 parts=5,19,19 fixed=%lld mixed=%lld\n",(long long)a,(long long)b);
    return a<0 && b>0;
}

static int tc_profile(const TcTable *t,const int *p){
    int n=p[0]+3,m[4]={p[3],p[2],p[1],1},best[3]={0};
    if(n<3 || n>4 || m[2]<5 || m[0]>33 || m[2]>m[1] || m[1]>m[0] ||
       m[0]+m[1]+m[2]+2*p[0]!=43 || !(m[0]&m[1]&m[2]&1))return -1;
    int64_t hi=INT64_MIN,base=INT64_MIN;
    int diversity=0;
    for(int a=0;a<TC_N;a++)for(int b=0;b<TC_N;b++)for(int c=0;c<TC_N;c++){
        int k[4]={c,b,a,0};
        if(!t->cap[a][p[1]] || !t->cap[b][p[2]] || !t->cap[c][p[3]])continue;
        int64_t y;
        if(!tc_test(t,m,k,n,&y))return -1;
        if(!a && !b && !c)base=y;
        /* Prefer a positive witness with three different columns. */
        int rank=y>0?1+(a!=b)+(a!=c)+(b!=c):0;
        if(rank>diversity || (rank==diversity && y>hi)){
            diversity=rank;hi=y;best[0]=a;best[1]=b;best[2]=c;
        }
    }
    if(base==INT64_MIN)return -1;
    printf("%s s=%d parts=%d,%d,%d shapes=%d,%d,%d margin=%lld fixed=%lld\n",
        hi>0?"EXCLUDED":"OPEN",p[0],p[1],p[2],p[3],best[0],best[1],best[2],
        (long long)hi,(long long)base);
    return hi>0;
}

static int tc_controls(void){
    int64_t a[11]={0},b[11]={0},g[11]={0};
    TcRow bad=tc_rows[0].q;
    bad.free_diag[0]=1;
    if(tc_poly(tc_shape[0],&bad,a,g,b))return 0;
    TcMatrix q={{{100},{60,100},{60,60,100}}};
    int64_t z;
    if(!tc_margin(&q,3,&z) || z!=5120)return 0;
    TcMatrix two={{{100},{101,100}}};
    if(!tc_margin(&two,2,&z) || z!=201 || tc_margin(&two,1,&z))return 0;
    TcMatrix edge={{{100},{50,100},{50,50,100}}};
    return tc_margin(&edge,3,&z) && !z;
}

#include "d5_mixed_census.inc"
#include "d5_one_cycle.inc"
#include "d5_ring_arcs.inc"
/* External input: the whole-domain inequality in D5GlobalPairCuts.md.
   Count unordered pairs. Equality at -1/2 is never a deep edge. */
enum { DE41_FLOOR=35, DE41_BAND=20, DE41_CUT=6232, DE41_CONTACT=161, DE41_BC=228 };
typedef struct {
    int s,i,r,m[8],k[8];
    int cuts[4][6],pure[4],left[4],lowest[4],box_cuts;
    int contact[4][4],pmax[4];
    int min_edges,min_high,top_high,edge_floor[4],hub[4][42],raised[4],extra_cuts,forced_cut[4];
    int sharper[4],gain[4],raises[4],saved[4],lost[4],detour_boxes;
    int capacity[4],tightened[4],least[4],closest[4],contact_boxes,capacity_cuts;
} De41;

static int de41_mantel(int n){return n*n/4;}

/* An induced odd k-cycle, its independent neighborhoods, and the rest.
   For an unmarked factor-critical component use its shortest odd cycle.
   The bound decreases in odd k, starting at 5. */
static int de41_cycle(int m,int k){
    return k+(m-k)*(k/2)+de41_mantel(m-k);
}
static int de41_antipodes(int floor,int band){
    for(int p=20;p>0;p--){
        int m=41-2*p;
        /* A bipartite remainder has an independent shore of size >=ceil(m/2).
           Together with one point on each antipodal axis this gives 21
           compatible lines. Doubling and dropping one gives a 41-code
           with only 20 deep edges, impossible even at the first floor. */
        if(m>=5){
            int cap=de41_cycle(m,5);
            if(p+cap>=floor && cap>=band)return p;
        }
    }
    return 0;
}
static int de41_contacts(int ceiling,int outer){
    int balance=DE41_CUT-25*ceiling;
    return (int)d5f_mx(DE41_BC+outer-ceiling,d5f_mx(DE41_CONTACT,(balance+26)/27));
}

#include "d5_contact_capacity.inc"
/* Exercise the contact threshold, excluding a single possible contact,
   and a missing required antipode. This is an interval fixture only. */
static int de41_room_controls(void){
    D5GBox box;
    if(!d5g_init(&box,41,0,1))return 0;
    De41 row={0};
    CpGraph g;
    row.s=row.i=15;
    int top=(int)((9LL*D5G_UNIT+19)/20),count=0,last=-1;
    for(int u=1;u<41;u++)for(int v=0;v<u;v++){
        int slot=d5g_index(u,v);
        if(u<30 && (u&1) && v==u-1){
            if(!d5g_mark(&box,u,v))return 0;
            box.pair[slot].hi=-D5G_UNIT;
        }else if(count<208){
            box.pair[slot].hi=top;last=slot;++count;
        }else box.pair[slot].hi=top-1;
    }
    if(last<0 || de41_room(&row,&box,35,&g)!=208)return 0;
    --box.pair[last].hi;
    if(de41_room(&row,&box,35,&g)!=0)return 0;
    box.pair[d5g_index(1,0)].hi=-D5G_UNIT/2;
    return de41_room(&row,&box,35,&g)==-1;
}
static int de41_controls(void){
    if(!de41_room_controls() || !cp_controls())return 0;
    if(de41_contacts(35,0)!=199 || de41_contacts(35,15)!=208 || de41_contacts(61,0)!=175 ||
       de41_contacts(75,0)!=162 || de41_contacts(76,0)!=161 ||
       de41_contacts(420,0)!=161)return 0;
    if(DE41_FLOOR<31 || DE41_FLOOR>36 || DE41_BAND<DE41_FLOOR-20 ||
       de41_antipodes(31,0)!=16 || de41_antipodes(34,0)!=15 || de41_antipodes(31,18)!=15 ||
       17+de41_mantel(7)!=29 || 16+de41_mantel(9)!=36 ||
       16+de41_cycle(9,5)!=33 || 15+de41_cycle(11,5)!=41)return 0;
    for(int m=5;m<=41;m+=2)for(int k=5;k<=m;k+=2)
        if(de41_cycle(m,k)>de41_mantel(m) ||
           (k<m && de41_cycle(m,k+2)>de41_cycle(m,k)))return 0;
    for(int k=7;k<=15;k+=2){
        int p=(41-k)/2,edges=p+de41_cycle(k,k);
        if(edges!=p+k || edges>=31)return 0;
        printf("PUREDEEP41 k=%d p=%d ceiling=%d floor=%d excluded=1\n",k,p,edges,DE41_FLOOR);
    }
    printf("DEEPINPUT41 floor=%d band=%d antipodes_at31=%d antipodes=%d\n",
           DE41_FLOOR,DE41_BAND,de41_antipodes(31,0),de41_antipodes(DE41_FLOOR,DE41_BAND));
    return 1;
}

/* Count a superset of possible edges in each rectangle of the Gram box.
   A common forced deep neighbor rules out an edge by triangle exclusion.
   gx_prepare is conservative even if a box retains the threshold. */
static int de41_ceiling(De41 *p,const D5GBox *box,int *refined){
    if(box->n!=41 || p->r<1 || p->r>8 || p->i<0 || p->s<p->i || p->s+p->i>41)return -1;
    uint64_t adj[D5G_MAX];
    gx_prepare(box,adj);
    for(int u=0;u<41;u++)for(int v=0;v<u;v++)if(box->deep[u]&box->deep[v]){
        adj[u]&=~gx_bit(v);
        adj[v]&=~gx_bit(u);
    }
    int pos=p->s+p->i;
    p->top_high=0;
    int n=0;
    for(int u=0;u<pos;u++)n+=gx_size(adj[u]&(gx_bit(u)-1));
    /* Only a tight singleton set is forced to be antipodal. */
    int total=p->s==p->i?p->i:(int)d5f_mn(n,de41_mantel(pos)),saved=0;
    for(int j=0;j<p->r;j++){
        int m=p->m[j],k=p->k[j];
        if(m<5 || !(m&1) || pos+m>41 || (k && (k<5 || k>m || !(k&1))))return -1;
        uint64_t first=gx_bit(pos),ring=gx_bit(pos+k)-first;
        int internal=0,hits=0,links=0;
        for(int v=pos+k;v<pos+m;v++){
            internal+=gx_size(adj[v]&(gx_bit(v)-gx_bit(pos+k)));
            hits+=(int)d5f_mn(k/2,gx_size(adj[v]&ring));
        }
        uint64_t component=gx_bit(pos+m)-first;
        if(m>=9 && k!=m)for(int u=pos;u<pos+m;u++)
            p->top_high+=gx_size(adj[u]&component)>=4;
        if(p->s>p->i){
            /* Delete a non-neighbor from the factor-critical component.
               The remaining matching covers the independent neighborhood
               of u, with at most one vertex per matching edge. */
            for(int u=0;u<p->s;u++)
                links+=(int)d5f_mn(m/2,gx_size(adj[u]&component));
        }
        /* For a matched pair off a shortest nice ring, every opposite
           pair of contacts has odd arc length 1 or 3. Otherwise the
           complementary even arc and the three-edge detour are a shorter
           nice cycle. Thus either one side is empty or together they
           have at most five contacts (see D5GlobalPairCuts.md). */
        if(k>=7){
            /* If only one end hits the ring, factor-criticality gives
               an alternating path through this pair back to the ring.
               Its odd detour has length <= m-k+1. At most m-k+2
               distinct ring positions can meet the starting end. */
            int single=(int)d5f_mn(k/2,m-k+2);
            hits=(int)d5f_mn(hits,(m-k)/2*d5f_mx(5,single));
        }
        internal=(int)d5f_mn(internal,de41_mantel(m-k));
        int old=(int)d5f_mn(k+hits+internal,de41_cycle(m,k?k:5));
        total+=links+old;
        if(k && old>cp_ring(m,k))saved+=old-cp_ring(m,k);
        pos+=m;
    }
    *refined=(int)d5f_mn(total-saved,de41_mantel(41));
    return pos==41?(int)d5f_mn(total,de41_mantel(41)):-1;
}

#ifdef CNC_D5_QUARTET_ROWS
#include "d5_quartet_sat.inc"
#endif
#include "d5_core_41.inc"
#ifdef CNC_D5_QUARTET_ROWS
/* Each block shares only its attachment with earlier blocks.  The
   cut-vertex loss is at most one for the clipped kernel.  The caller
   checks *all* shortest nice cycles through order nine, including
   the two-pair cover. Larger allowed blocks here are cycles only. */
int cnc_d5_clipped_blocks(const int lower[10]){
    GeTable g={0};
    if(!ge_cycle_edges(&g,11) || g.budget!=2118412 || d5f_scale!=100000)return 1;
    int rate=d5f_scale;
    for(int n=5;n<=43;n+=2){
        int price=n<=9?lower[n]:g.score[n];
        if(price<d5f_scale||price>n*d5f_scale)return 1;
        int x=(price-d5f_scale)/(n-1);
        if(x<rate)rate=x;
    }
    /* q=s+d odd components on n-s vertices, d=n-2*matching.
       Allow every cut, even those that cannot maximize deficiency. */
    int least=INT32_MAX,cases=0;
    for(int n=22;n<=43;n++)for(int d=44-n;d<=n;d+=2)
        for(int s=0;2*s+d<=n;s++){
            int q=s+d,price=q*d5f_scale+(n-s-q)*rate;
            if(price<=g.budget)return 1;
            if(price<least)least=price;
            ++cases;
        }
    printf("BLOCKS43 rate=%d least=%d budget=%d gap=%d triples=%d\n",
           rate,least,g.budget,least-g.budget,cases);
    puts("VERIFIED restricted_noncycle_max=9 n_minus_matching_max=21 through=43 unrestricted=OPEN");
    return 0;
}
int cnc_d5_qs_replay(D5QSVisit visit){
    if(!visit || qs_visit)return 1;
    qs_visit=visit;
    int code=c41_run(2);
    qs_visit=NULL;
    return code;
}
#define main d5_three_component_command
#endif
/* For r deep neighbors the support of their depths in a
   nonnegative direction a is at most sqrt((|a|^2+sum(a)^2)/2).
   A secant of the convex quartic gives such a direction. */
typedef struct {int lo[3],hi[3];} TcStarBox;
static int tc_star_cover(int r,TcStarBox box,int goal,int *visits){
    const int S=d5f_scale;
    if(++*visits>2000000)return 0;
    for(int j=r-1;j>0;j--)if(box.lo[j]>box.lo[j-1])box.lo[j-1]=box.lo[j];
    for(int j=1;j<r;j++)if(box.hi[j-1]<box.hi[j])box.hi[j]=box.hi[j-1];
    int cut=0,total=0,k=0;
    for(int j=0;j<r;j++){
        if(box.lo[j]>box.hi[j])return 1;
        if(box.hi[j]-box.lo[j]>box.hi[cut]-box.lo[cut])cut=j;
        if((k+1)*box.lo[j]>total){total+=box.lo[j];++k;}
    }
    int64_t a=0,b=0,c=0;
    for(int j=0;j<k;j++){
        int64_t v=(k+1)*box.lo[j]-total;
        if(v<0)return 0;
        a+=v;b+=v*v;c+=v*box.lo[j];
    }
    c/=S;
    if(2*c*c>a*a+b)return 1;
    a=b=0;c=(int64_t)goal*S;
    for(int j=0;j<r;j++){
        int l=box.lo[j],h=box.hi[j],d=h-l;
        int64_t ql=(int64_t)S*d5f_qup(l),qh=(int64_t)S*d5f_qup(h);
        int64_t v=d?(qh-ql)/d:0;
        if(v<0)v=0;
        if(v>10*S)return 0;
        a+=v;b+=v*v;
        c-=d5f_mx(ql-v*l,qh-v*h);
    }
    c/=S;
    if(c>0&&2*c*c>a*a+b)return 1;
    if(box.hi[cut]-box.lo[cut]<2){
        printf("STAR567 unresolved r=%d",r);
        for(int j=0;j<r;j++)printf(" %d-%d",box.lo[j],box.hi[j]);
        putchar('\n');
        return 0;
    }
    int mid=(box.lo[cut]+box.hi[cut])/2;
    TcStarBox left=box;left.hi[cut]=mid;box.lo[cut]=mid;
    return tc_star_cover(r,left,goal,visits)&&tc_star_cover(r,box,goal,visits);
}
/* A fifth degree majorant for the SIGNED quartic on the
   remaining sites. The alternating cycles above use its clipping. */
static int tc_signed_remainder(void){
    const int root[3]={1,8,8};
    int coeff[6]={1,0,0,0,0,0},f[6]={0,-14,-48,32,192,128};
    for(int i=0;i<3;i++)for(int j=0;j<3;j++){
        int a=root[i]*root[j];
        coeff[i+j]-=a;coeff[i+j+1]+=2*a;
    }
    int at_one=0;
    for(int i=0;i<=5;i++){
        if(coeff[i]!=f[i])return 0;
        at_one+=coeff[i];
    }
    /* (t^3-t/3) is positive definite in dimensions at most seven.
       Both it and t have strictly positive coefficients in the
       odd correction after taking out 128*t^2*(t^3-t/3). */
    if(at_one!=290 || 3*f[3]+f[5]+9*f[1]<=0 || f[5]<=0 || f[3]<=0)return 0;
    for(int k=0;k<=9;k++){
        int n=2*k+1,delta=144*n-k*(n+at_one-1);
        if(k<8 ? delta<=0 : k==8 ? delta!=0 : delta>=0)return 0;
        if(delta==0){
            /* (t-1)(8t^2+8t+1)=8t^3-7t-1. Equality would
               force 7 times the half-product count to equal 2n. */
            if(root[1]!=root[2] || root[0]-root[1]!=-7 || root[0]!=1 ||
               2*(2*k+1)%7==0)return 0;
        }
    }
    puts("SIGNED567 strict_through=17 first_undecided=19");
    return 1;
}
/* At the maximum allowed number of pairs, every independent
   set in the residual graph expands strictly. See QuarticKissing.md.
   Prices below are rounded down to millionths. */
static int tc_residual_matching(void){
    /* Q(t) <= .186+2.68(t-.72) between .72 and .962.
       Two consecutive depths obey t^2-tu+u^2 <= 3/4. */
    if(d5f_scale!=100000 || d5f_qup(72000)>18600 ||
       d5f_qup(96200)>18600+268*242 ||
       4*(720*720-720*962+962*962)<=3000000 ||
       224*224<=50000)return 0;
    /* Light edge with equal endpoint weights 1/(1+.186),
       or all weights one half and mean edge cost <= .4272. */
    if(2000000<=1682*1186 || 18600+268*90>42720 ||
       3750000-25*42720<2682000)return 0;
    for(int n=23;n<=25;n+=2){
        int price[26]={0},limit=(n/2)*1000000;
        for(int j=5;j<=n;j++)price[j]=(int)(144000000LL*j/(j+289));
        /* Concavity minimizes the sum for three groups at 5,5,n-10. */
        if(2*price[5]+price[n-10]<=limit)return 0;
        price[5]=2682000;
        int mask=0;
        for(int j=5;j<=n/2;j++)
            if(j!=6 && price[j]+price[n-j]<=limit)mask|=1<<j;
        if(mask!=(n==23?384:8064))return 0;
        int cuts=0,profiles=0;
        for(int s=1;s<=n;s++)for(int i=0;i<s;i++)for(int d=3;d<=n;d+=2){
            int r=s+d-i,a=n-s-i;
            if(a<5*r)continue;
            if(r!=4 || i!=s-1 || d!=3 || a>24)return 0;
            ++cuts;
            /* At most two orders can exceed five. */
            for(int j=5;2*j<=a-10;j+=2){
                int k=a-10-j;
                if(i*1000000+2*price[5]+price[j]+price[k]<=limit)return 0;
                ++profiles;
            }
        }
        if(cuts!=(n==23?2:3) || profiles!=(n==23?2:4))return 0;
        printf("REMAINDER n=%d components_max=2 split_mask=%d cuts=%d profiles=%d matching=%d\n",
               n,mask,cuts,profiles,n/2);
    }
    return 1;
}
static int tc_small_stars(void){
    if(d5f_scale!=100000 || !tc_signed_remainder() || !tc_residual_matching())return 1;
    const int cap[4]={0,100000,102090,111130};
    for(int r=2;r<=3;r++){
        TcStarBox box={0};
        for(int j=0;j<r;j++){box.lo[j]=50000;box.hi[j]=100000;}
        int visits=0,ok=tc_star_cover(r,box,cap[r],&visits);
        printf("STAR567 degree=%d goal=%d cover=%d boxes=%d\n",r,cap[r],ok,visits);
        if(!ok)return 1;
    }
    /* The 19-site certificate rules out a component split
       with a bipartite part at order 21 by strict expansion.
       For two other parts the signed estimate alone suffices. */
    for(int a=5;a<=10;a++){
        int b=21-a;
        if(144*(a*(b+289)+b*(a+289))<=10*(a+289)*(b+289))return 1;
    }
    /* If a pentagon has no edge of depth <=4/5 then the
       mean depth is <=cos(pi/5)<.81. On this interval Q'<=14/3.
       The light edge alternative is strictly above half as well. */
    if(224*224<=5*10000 || 2*(208*300+14*625)>=625*300 ||
       48*625-18*(625+208)<=24*625)return 1;
    for(int s=1;s<=9;s++)for(int i=0;i<s;i++){
        int large=s+3-i;
        if(s+i+5*large<=21 && (s!=1 || i || large!=4))return 1;
    }
    /* At least three vertices of degree <=2 would also fail.
       If the minimum degree is two and maximum at most three,
       parity then forces exactly one vertex of degree two. */
    int sum=18*cap[3]+3*cap[2];
    if(10*sum>=21*11*d5f_scale)return 1;
    printf("CORE567 residual=21 conditional_on_19=1 connected=1 matching=10 subcubic_degree2=1 gap=%d\n",
           21*11*d5f_scale-10*sum);
    puts("VERIFIED endpoint_checks=PASS unrestricted=OPEN");
    return 0;
}
/* Exact endpoint checks for QuarticKissing.md. The graph may be
   simplified by deleting a charged set of deep edges. A valid proof
   must still pay both ordered products on each removed edge. */
static int tc_quartic_obstruction(void){
    /* A light end of an odd cycle has Q(4/5)=208/625. Pay
       3/4 at both endpoints instead of 1 at alternate vertices. */
    if(16*(4*16-25)!=3*208 || 48*625-18*(625+208)<24*625)return 1;
    /* For heavy consecutive edges, z=t*u at the largest admissible
       u belongs to [735/1000,3/4]. Check the quadratic in t^2 at
       both endpoints of [16/25,3/4]. */
    const int lo=735;
    for(int x=640;x<=750;x+=110)
        if(x*x-(lo+750)*x+lo*lo>0)return 1;
    int excess=4*(750-lo)*(lo-500)/3;
    if(lo<625 || 3*excess!=4*(750-lo)*(lo-500) || excess!=4700)return 1;
    int rate=500000-excess/4;
    if(4*rate+excess!=2000000)return 1;
    for(int d=5;d<=7;d++){
        /* Constant, quadratic and quartic coefficients after multiplying
           the normalized expansion by 3*d*(d+2)*(d+4). */
        int c=(10-d)*(d+4),s=(20-d)*(d+2),t=4*d;
        int den=3*d*(d+2)*(d+4);
        if(c<=0 || s<=0 || t<=0 || den%c || c-s+3*t ||
           d*s-6*(d+2)*t!=-den/3 || (d+2)*(d+4)*t!=4*den/3)return 1;
        int lines=den/c,n=2*lines+1,gap=n*rate-lines*1000000;
        if(lines!=(d==5?21:d==6?36:63) || gap<=0)return 1;
        int contacts=4*(lines-d);
        if(d==5){
            if(!(contacts%d))return 1;
            puts("EQUALITY d=5 impossible independent_max=20");
        }else{
            if(lines%d || contacts%(2*d))return 1;
            int p=contacts/(2*d),r=d-3,cut=d==6?78:75;
            /* L=2*lines/(d*(d+2)). In each branch assume there
               are at most r exceptional pairs, padding up to r. */
            int num=2*lines,div=d*(d+2);
            for(int a=50;a<=cut;a+=cut-50){
                int de=4*(10000-a*a);
                int top=r*a*a+(p-r)*(100-a)*(100-a);
                if(top*div>=num*de)return 1;
            }
            int top=(2+r)*(100+cut)+(p-r)*(100-cut);
            if(top*div>=num*4*(100+cut))return 1;
            printf("EQUALITY d=%d lines=%d pairs=%d min_extra_deep=%d\n",d,lines,p,r+2);
        }
        printf("QUARTIC d=%d n=%d rate=%d min_twice_removed_Q=%d/1000000\n",
               d,n,rate,gap);
    }
    puts("VERIFIED bipartite_or_cycle_components excluded=43,73,127 unrestricted=OPEN");
    return 0;
}
int main(int argc,char **argv){
    if(argc==2 && !strcmp(argv[1],"--quartic-567"))return tc_quartic_obstruction();
    if(argc==2 && !strcmp(argv[1],"--quartic-components")){
        extern int cnc_quartic_components(void);
        if(cnc_quartic_components())return 1;
        return tc_small_stars();
    }
    if(argc==2 && !strcmp(argv[1],"--ring-arcs"))return ar_trial();
    if(argc==2 && !strcmp(argv[1],"--one-pentagons"))return oc_pentagons();
    if(argc==3 && !strcmp(argv[1],"--one-frame")){
        if(!strcmp(argv[2],"9"))return oc_frame(9);
        if(!strcmp(argv[2],"12"))return oc_frame(12);
        return 2;
    }
    if(argc==2 && !strcmp(argv[1],"--fit-pair-links")){
        extern int cnc_d5_link_fit(void);
        return cnc_d5_link_fit()?0:1;
    }
    if(argc==2 && !strcmp(argv[1],"--fit-twelve")){
        int price[42]={0};
        return cnc_d5_twelve_table(price,1)?0:1;
    }
    if(argc==2 && !strcmp(argv[1],"--linked-colours")){
        extern int cnc_d5_linked_check(void);
        return cnc_d5_linked_check()?0:1;
    }
    if(argc==2 && !strcmp(argv[1],"--matching-colours")){
        int bounds[44]={0};
        return cnc_d5_colour_table(bounds,2)?0:1;
    }
    if(argc==2 && !strcmp(argv[1],"--pair-links")){
        int bounds[44]={0};
        return cnc_d5_link_table(bounds,1)?0:1;
    }
    if(argc==2 && !strcmp(argv[1],"--component-energy")){
        int bounds[44]={0},extended[44]={0},cross[44][3]={{0}},limit[44]={0};
        return cnc_d5_component3_table(bounds,extended,cross,1) && c41_cross(cross,limit) && c43_pentagons(cross)?0:1;
    }
    if(argc==2 && !strcmp(argv[1],"--refine-43"))return c43_run();
    if(argc==2 && !strcmp(argv[1],"--contact-41"))return cp_controls()?0:1;
    if(argc==2 && !strcmp(argv[1],"--deep-41"))return de41_controls()?0:1;
    if(argc==2 && !strcmp(argv[1],"--screen-41"))return c41_run(2);
    if(argc==2 && !strcmp(argv[1],"--core-41"))return c41_run(0);
    if(argc==2 && !strcmp(argv[1],"--placements-41"))return c41_run(1);
    int full=argc==2 && !strcmp(argv[1],"--census-full");
    if(argc!=1 && !full && (argc!=2 || strcmp(argv[1],"--census-transfer")))return 2;
    TcTable t={0};
    if(!tc_controls() || !tc_init(&t,argc==2) || !tc_static(&t))return 1;
    if(argc==2)return tc_ledger(&t,full);
    puts("TRANSFER43 conditional on the order 5, 7 and 9 results in D5Gram43.md");
    for(int i=0;i<TC_N;i++){
        printf("shape=%d cross",i);
        for(int j=0;j<=i;j++)printf(" %lld",(long long)t.cross[i][j]);
        printf(" caps");for(int m=11;m<=29;m+=2)printf(" %d",t.cap[i][m]);
        puts("");
    }
    int closed=0;
    for(size_t i=0;i<sizeof tc_profiles/sizeof *tc_profiles;i++){
        if(i){
            int j=0;
            while(j<4 && tc_profiles[i][j]==tc_profiles[i-1][j])j++;
            if(j==4 || tc_profiles[i][j]<tc_profiles[i-1][j])return 1;
        }
        int r=tc_profile(&t,tc_profiles[i]);
        if(r<0)return 1;
        closed+=r;
    }
    if(sizeof tc_profiles/sizeof *tc_profiles!=34 || closed!=9)return 1;
    printf("THREE43 tested=34 excluded=%d remaining=%d full_replay=0 status=OPEN\n",closed,34-closed);
    if(fflush(stdout) || ferror(stdout))return 1;
    return 3;
}
