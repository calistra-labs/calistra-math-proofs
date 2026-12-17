/* Integer replay of the compatible-component energy dual.
   See D5ComponentEnergy.md. Share the exact projected zonals, pivot
   tests and determinant-aware Bernstein cover with the six-pair proof. */
#include "verify_d5_six_pairs.c"

enum { CP_MAX=SP_DEG, CP_DATA=847, CP_ORDER=20 };
#define CP_SCALE (INT64_C(1)<<37)
typedef struct { int64_t k[CP_DATA],h[SP_N]; } CpPole;
typedef struct {
    int m,d,epsilon;
    int64_t a[SP_N];
    CpPole pole;
    int64_t fee;
} CpCert;
typedef struct {
    int m,d,w,width,epsilon,shift;
    int64_t beta,harm[36],v[SP_N];
    CpPole p[2];
} CpAnchor;
/* At degree twelve with width seven the extra columns require
   sum (3u^2+13u)/2 for u=1..7, in addition to the ordinary poles. */
_Static_assert(CP_MAX==12 && CP_DATA>=455+392 && CP_ORDER>=20,"marked pole storage");
_Static_assert(CP_DATA>=(CP_MAX+1)*(CP_MAX+2)*(CP_MAX+3)/6 &&
               CP_ORDER>=CP_MAX+1 && CP_ORDER<=26,"ordinary pole storage");
static const CpAnchor cp_anchors[]={
#include "d5_anchor3_data.inc"
};
static const int64_t cp_f[SP_N]={0,0,88127,0,100000,0,0,0,0,0,24657,0,0};
static const CpCert cp_rows[]={
#include "d5_component3_data.inc"
};
static const CpCert cp_extended[]={
#include "d5_component3_extended.inc"
};
static const struct {int g2,g10;CpCert row;} cp_cross[]={
#include "d5_cross3_data.inc"
};

/* A cell endpoint u/1024 maps to -1+3u/2048. At u=91 the
   depth is 1775/2048, strictly above sqrt(3)/2. Two such edges
   cannot meet since their opposite endpoints have product >1/2.
   On the left allow one payment per ordered matching edge. */
enum { CP_CUT=91, CP_MESH=1024, CP_DEN=2*CP_MESH, CP_DEPTH=CP_DEN-3*CP_CUT };
_Static_assert(4*CP_DEPTH*CP_DEPTH>3*CP_DEN*CP_DEN && CP_DEPTH==1775 &&
               CP_MESH==1024 && (CP_CUT&1),"matching threshold");
#include "quartic_frame.h"
_Static_assert((int)CP_MESH==(int)QF_CELLS,"paired frame grid");
static int cp_piece(SpTree *tree,int64_t *v,int l,int r,int64_t fee,QfFrame frame){
    if(frame.dim ? r-l==1 : (r<=CP_CUT || l>=CP_CUT)){
        int64_t delta=r<=CP_CUT ? fee : 0;
        /* The computed amount is available on every point of this
           closed cell. Round its 2^26 representation down. */
        if(frame.dim)delta+=((INT64_C(1)<<26)*qf_price(l,frame))/1000000;
        if(delta)for(int j=0;j<SP_U;j++){
            if(v[j]>INT64_MAX/2-delta)return 0;
            v[j]+=delta;
        }
        SpBox box={{0},{0}};
        return sp_cover(tree,box,v,SP_U,0);
    }
    int64_t left[SP_U],right[SP_U];
    int m=(l+r)/2;
    sp_halves(v,left,right,SP_U-1,1);
    return cp_piece(tree,left,l,m,fee,frame) && cp_piece(tree,right,m,r,fee,frame);
}
static int cp_matching(BigInt *p,const int lo[3],int64_t fee,QfFrame frame,int verbose){
    int64_t v[SP_U];
    SpTree t={0};
    t.scratch=xmalloc((size_t)(2*SP_DEPTH+1)*SP_U*sizeof *t.scratch);
    /* Ten bisections at an odd numerator leave eleven subtrees.
       A frame correction needs a separate subtree at every cell. */
    int ok=sp_root(p,1,lo,v) && cp_piece(&t,v,0,CP_MESH,fee>>11,frame) &&
           t.nodes==2*(t.positive+t.outside+t.multiplier)-(frame.dim?CP_MESH:11);
    if(verbose)printf("ENERGY matching=%lld nodes=%d ok=%d\n",(long long)fee,t.nodes,ok);
    free(t.scratch);sp_clear(p,SP_U);
    return ok;
}

/* For a fixed pair of product t and a third point with products
   y,z, put r=1+t. The sum of ((y+z)^2-r)_+ over all other points
   is at most 2r. Apply Cauchy separately to each sign on the set of
   positive terms. See D5PairLinks.md for the weighted argument. */
static int cp_links(SpPoly *total,const int64_t *h,int m,const SpBox *domain,int verbose){
    const int lo[3]={-2,-2,-2};
    const int64_t scale=SP_UNIT<<16;
    BigInt axis[SP_U]={{0}};
    for(int i=0;i<12;i++){
        if(h[i]<-2048*CP_SCALE || h[i]>2048*CP_SCALE){
            sp_clear(axis,SP_U);sp_clear(total->c,SP_CUBE);return 0;
        }
        sp_term(axis+i,-h[i],scale);
    }
    /* Cancel the checker's 2^-16 allowance. */
    sp_term(axis,CP_SCALE>>16,scale);
    if(!sp_check(axis,1,lo,"link-sign",verbose>0)){
        sp_clear(total->c,SP_CUBE);return 0;
    }
    SpPoly part={0};
    for(int i=0;i<12;i++){
        BigInt v=bi_zero();
        sp_term(&v,h[i],scale);
        for(int a=i;a<=i+1;a++){
            sp_add(total->c+sp_index(a,0,0),&v,2);
            sp_add(total->c+sp_index(0,a,0),&v,2);
            sp_add(total->c+sp_index(0,0,a),&v,2);
            sp_add(part.c+sp_index(a,0,0),&v,m-2);
        }
        sp_add(part.c+sp_index(i,2,0),&v,2-m);
        sp_add(part.c+sp_index(i,0,2),&v,2-m);
        sp_add(part.c+sp_index(i,1,1),&v,2*(2-m));
        bi_free(&v);
    }
    sp_term(part.c,CP_SCALE>>16,scale);
    SpTree t={0};
    SpBox box={{-SP_GRID,-SP_GRID,-SP_GRID},{SP_GRID/2,SP_GRID/2,SP_GRID/2}};
    int64_t *v=xmalloc((size_t)(4*(2*SP_DEPTH+1)+1)*SP_CUBE*sizeof *v);
    t.scratch=v;t.trial=v+4*(2*SP_DEPTH+1)*SP_CUBE;t.domain=domain;t.cyclic=1;
    int pass=sp_root(total->c,3,lo,v) && sp_root(part.c,3,lo,v+SP_CUBE);
    sp_clear(total->c,SP_CUBE);sp_clear(part.c,SP_CUBE);
    if(pass)for(int i=0;i<SP_CUBE;i++){
        int x=i/169,y=(i/13)%13,z=i%13;
        v[2*SP_CUBE+i]=v[SP_CUBE+sp_index(y,z,x)];
        v[3*SP_CUBE+i]=v[SP_CUBE+sp_index(z,x,y)];
    }
    const int64_t lim=INT64_C(1)<<60;
    if(pass)for(int i=0;i<4*SP_CUBE;i++)if(v[i]<=-lim || v[i]>=lim)pass=0;
    pass=pass && sp_cover(&t,box,v,SP_CUBE,0) &&
         t.nodes==2*(t.positive+t.outside+t.multiplier)-1;
    if(verbose>0)printf("LINKS m=%d nodes=%d depth=%d pass=%d\n",m,t.nodes,t.depth,pass);
    free(v);
    return pass;
}
_Static_assert(SP_GRID==2*CP_DEN,"matching cutoff grid");
/* With transfer present the first two axes meet a distinguished
   vertex, so check the doubled, unsymmetrized inequality there. */
static int cp_cover(const CpPole *c,SpBasis *r,int d,int m,int64_t fee,
                    BigInt *uni,BigInt *transfer,int width,SpPoly *mixed,const int64_t *link,const SpBox *domain,QfFrame frame,int verbose){
    SpPoly pole={0},total={0};
    BigInt repeat[SP_U]={{0}};
    const int64_t *src=c->k;
    for(int k=0;k<=d;k++){
        int h=d-k+1,n=h+(width>k?width-k:0);
        int64_t mat[CP_ORDER*CP_ORDER];
        if(!sp_matrix(&src,n,mat,1)){
            if(verbose>0)printf("ENERGY rejected m=%d k=%d\n",m,k);
            sp_clear(pole.c,SP_CUBE);
            return 0;
        }
        /* Normalized higher-dimensional projected rows have
           SP_UNIT built into every coefficient, including R_0. */
        const int64_t scale=r[0][0]==SP_UNIT ? INT64_C(1)<<16 :
                            (INT64_C(360360)/(k+1))<<30;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            if(i<h && j>=h)continue; /* the transpose is counted below */
            BigInt v=bi_zero();sp_term(&v,mat[i*n+j],scale);
            for(int a=0;a<=k;a++)for(int b=0;b<=k;b++)for(int e=0;e<=k;e++){
                int64_t u=r[k][sp_index(a,b,e)];
                if(!u)continue;
                if(i<h)sp_add(pole.c+sp_index(i+a,j+b,e),&v,u);
                else if(j<h){
                    /* Ordinary pole, marked neighbor and another
                       ordinary point. Coordinates become (x,t,y). */
                    int l=i-h+a,t=j+b;
                    sp_add(mixed->c+sp_index(l,e,t),&v,2*(m-1)*u);
                    sp_add(mixed->c+sp_index(e,l,t),&v,2*(m-1)*u);
                }else{
                    /* Repeated marked neighbor has third product 1. */
                    int l=i-h+j-h+a+b;
                    sp_add(mixed->c+sp_index(l,0,0),&v,u);
                    sp_add(mixed->c+sp_index(0,l,0),&v,u);
                }
            }
            bi_free(&v);
        }
    }
    const int lo[3]={-2,-2,-2};
    for(int i=0;i<=d;i++)for(int j=0;j<=d;j++)for(int l=0;l<=d;l++){
        BigInt *v=pole.c+sp_index(i,j,l);
        sp_add(repeat+i+j,v,1);
        if(transfer){
            sp_add(total.c+sp_index(i,j,l),v,2*(m-1));
            continue;
        }
        sp_add(total.c+sp_index(i,j,l),v,m-2);
        sp_add(total.c+sp_index(l,i,j),v,m-2);
        sp_add(total.c+sp_index(j,l,i),v,m-2);
    }
    sp_clear(pole.c,SP_CUBE);
    if(transfer)for(int i=0;i<SP_CUBE;i++)sp_add(total.c+i,mixed->c+i,1);
    /* K(t,t,1) has degree 2d. When it exceeds the cube degree,
       certify an upper envelope with an independent axial cover. */
    int high=2*d>SP_DEG || fee>0;
    for(int i=0;i<SP_N;i++){
        BigInt u=bi_zero();
        sp_add(&u,uni+i,transfer?131072:65536);
        if(high){
            int64_t scale=SP_UNIT<<16;
            sp_term(repeat+i,c->h[i],-scale);
            sp_term(&u,c->h[i],scale);
        }else sp_add(&u,repeat+i,1);
        sp_add(total.c+sp_index(i,0,0),&u,1);
        sp_add(total.c+sp_index(0,i,0),&u,1);
        if(transfer)sp_add(total.c+sp_index(0,0,i),transfer+i,-131072*(m-1));
        else sp_add(total.c+sp_index(0,0,i),&u,1);
        bi_free(&u);
    }
    /* Marked rows pay only 2^-21 for each repeated neighbor.
       sp_root subtracts 2^-16, so move the difference to the left. */
    if(mixed && high)sp_term(repeat,(CP_SCALE>>16)-(CP_SCALE>>21),SP_UNIT<<16);
    int pass=1;
    if(fee || frame.dim)pass=cp_matching(repeat,lo,fee,frame,verbose>0);
    else if(high)pass=sp_check(repeat,1,lo,"energy-axis",verbose>0);
    else sp_clear(repeat,SP_U);
    if(!pass){sp_clear(total.c,SP_CUBE);return 0;}
    if(link)return cp_links(&total,link,m,domain,verbose);
    return sp_restricted(total.c,3,lo,transfer?"energy-pole":"energy-triples",verbose>0,
                         transfer?-2*CP_DEPTH:0);
}
static int64_t cp_pad(int ppm){
    return (ppm*CP_SCALE+999999)/1000000;
}

/* Pick a vertex with no edge deeper than the matching cutoff.
   Transfers on pairs of ordinary vertices cancel between the covers. */
static int cp_rooted(const CpAnchor *c,SpBasis *r,int64_t z[SP_N][SP_N],const int64_t *link,int verbose){
    int m=c->m,d=c->d,w=c->w;
    if(m<5 || m>41 || !(m&1) || d<1 || d>CP_MAX || w<1 || w>200 || c->width<0 || c->width>7 ||
       c->epsilon<1 || c->epsilon>10000 || c->shift<0 || c->shift>10000 ||
       c->beta < -CP_SCALE || c->beta>CP_SCALE)return 0;
    int n=m-1;
    for(int i=0;i<36;i++)
        if(c->harm[i] < -4*CP_SCALE || c->harm[i]>4*CP_SCALE)return 0;
    for(int j=0;j<=12;j++)if(c->v[j]<-4*CP_SCALE || c->v[j]>4*CP_SCALE)return 0;
    const int64_t *p=c->harm;
    for(int j=1;j<=12;j++){
        int64_t mat[4];
        if(!sp_matrix(&p,2,mat,1))return 0;
    }
    int64_t a1=0,b1=0,f1=0;
    BigInt ordinary[SP_N]={{0}},cross[SP_N]={{0}},transfer[SP_N]={{0}};
    for(int j=0;j<=12;j++){
        /* Round F upwards in the positive-type order. The rounded
           coefficients are multiples of 100 to clear w/100 exactly. */
        int64_t f=(cp_f[j]*CP_SCALE+9999999)/10000000;
        int64_t a=j?c->harm[3*(j-1)]+100*f:0;
        int64_t g=j?c->harm[3*(j-1)+1]+w*f:0;
        int64_t v=c->v[j]+(j?0:cp_pad(c->shift));
        f1+=100*f;a1+=a;
        if(j)b1+=c->harm[3*(j-1)+2];
        for(int i=0;i<=j;i++){
            sp_term(ordinary+i,z[j][i],a+v);
            sp_term(cross+i,z[j][i],g);
            sp_term(transfer+i,z[j][i],v);
        }
    }
    int64_t beta=c->beta+cp_pad(c->epsilon);
    sp_term(ordinary,-beta,SP_UNIT);
    SpPoly mixed={0};
    int ok=cp_cover(c->p,r,d,n,0,ordinary,NULL,c->width,&mixed,link,NULL,(QfFrame){0},verbose) &&
           cp_cover(c->p+1,r,d,n,0,cross,transfer,0,&mixed,NULL,NULL,(QfFrame){0},verbose);
    sp_clear(mixed.c,SP_CUBE);
    sp_clear(ordinary,SP_N);sp_clear(cross,SP_N);sp_clear(transfer,SP_N);
    if(!ok)return 0;
    int64_t eta=CP_SCALE>>16,axis=2*d>SP_DEG?CP_SCALE>>21:0;
    int64_t q=a1+(n-1)*(beta+axis+(eta+2)/3)+axis+eta/2;
    /* Upper energy times 10000, then divide by squared scaled mass.
       n<=40, |beta|<=1.01, a1<=51 and b1<=48 in CP_SCALE units. */
    int64_t cost=10000*(n*q+b1)+w*w*f1;
    int64_t mass=100*n+w;
    if(cost<=0 || cost>INT64_MAX-mass*mass)return 0;
    int64_t value=(cost+mass*mass-1)/(mass*mass);
    if(value>20*CP_SCALE)return 0;
    int64_t ratio=(value*390625+(CP_SCALE>>8)-1)/(CP_SCALE>>8);
    int cap=(int)(INT64_C(223326153)*100000/(10542153+ratio));
    if(verbose>=0)printf("ANCHORED m=%d d=%d w=%d width=%d upper=%lld cap=%d\n",m,d,w,c->width,(long long)ratio,cap);
    return cap;
}
static int cp_anchor(const CpAnchor *c,SpBasis *r,int64_t z[SP_N][SP_N],int verbose){
    return cp_rooted(c,r,z,NULL,verbose);
}
static int cp_adjusted(const CpCert *c,SpBasis *r,int64_t z[SP_N][SP_N],const int64_t *link,
                       const int64_t *harm,const SpBox *domain,QfFrame frame,int verbose){
    if(frame.dim && (c->m!=frame.m || c->d<7 || link || domain))return 0;
    int m=c->m,d=c->d;
    if(d<1 || d>CP_MAX || m<5 || m>41 || c->epsilon<=0 || c->epsilon>10000 ||
       c->a[0]<-CP_SCALE || c->a[0]>CP_SCALE)return 0;
    if(c->fee<0 || c->fee>3*CP_SCALE || (c->fee && !(m&1)))return 0;
    BigInt uni[SP_N]={{0}};
    int64_t diag=0;
    for(int j=1;j<=12;j++)if(c->a[j]<0 || c->a[j]>CP_SCALE)return 0;
    for(int j=1;j<=12;j++){
        int64_t a=c->a[j]+(harm[j]*CP_SCALE+99999)/100000;
        diag+=a;
        for(int i=0;i<=j;i++)sp_term(uni+i,z[j][i],a);
    }
    int64_t beta=c->a[0]+cp_pad(c->epsilon);
    sp_term(uni,-beta,SP_UNIT);
    int high=2*d>SP_DEG || c->fee>0;
    int pass=cp_cover(&c->pole,r,d,m,c->fee,uni,NULL,0,NULL,link,domain,frame,verbose);
    sp_clear(uni,SP_N);
    /* One allowance for the axial bound and a third of the
       symmetrized triple allowance. Round the energy up. */
    int64_t q=diag+(m-1)*(beta+((CP_SCALE>>16)+2)/3+high*(CP_SCALE>>16));
    q+=((m-1)*c->fee+m-1)/m;
    if(q<=0 || q>20*CP_SCALE)return 0;
    int64_t cost=(q*1000000+CP_SCALE-1)/CP_SCALE;
    return pass?(int)cost:0;
}
static int cp_priced(const CpCert *c,SpBasis *r,int64_t z[SP_N][SP_N],const int64_t *link,
                     const int64_t *harm,const SpBox *domain,int verbose){
    return cp_adjusted(c,r,z,link,harm,domain,(QfFrame){0},verbose);
}
static int cp_energy(const CpCert *c,SpBasis *r,int64_t z[SP_N][SP_N],
                     const int64_t *harm,int verbose){
    return cp_priced(c,r,z,NULL,harm,NULL,verbose);
}
/* Q(t) = 1/63 + (64/99) ((117/224) P2(t) + P4(t)) on S^6.
   The two-point coefficient of P2 is rounded upward for an upper
   bound on total energy. This includes lower-dimensional codes. */
static const CpCert cp_quartic7[]={
#include "quartic_component_data.inc"
};
/* The 21-site row is insufficient for an exclusion. Transfer
   its rigorously rounded excess to a discrete necessary condition
   on the 21 ordinary sites. Quantities s,L,r use thousandths. */
static int cp_ternary(int defect){
    if(defect<=0 || defect>37639 || 195*195<=defect)return 0;
    /* Bound the Gram rounding error and its two-column difference. */
    if(84*defect>=5*633000 || 1130*1130<=2*633000)return 0;
    for(int d=6;d<=7;d++){
        int p=d==6?26:53,mu=(p+10)/d;
        int s=d==6?5740:8710,L=d==6?940:3350,r=d==6?1930:3660;
        int gap=1000*mu-s,weight=d==6?3:13,dist=d==6?1:7;
        /* a2=(20-d)(d-1)/(3d(d+4)). */
        if((p+10)%d || gap*gap*d*(20-d)<=3*(d+4)*(d-1)*defect)return 0;
        if(4*(s-L)<=5000 || p*(s-L)<=10*L)return 0;
        if(2LL*p*(s-L)*(s-L)+20LL*L*L<=5000LL*p*(s+3585))return 0;
        if(1000LL*(4*L-1000*(weight-1))*20<=16LL*21*defect)return 0;
        if(r*r>=4000*L || r<=1130 || (r-1130)*(r-1130)<=1000000*(dist-1))return 0;
        printf("TERNARY d=%d paired=%d lower_frame=%d/1000 weight_min=%d squared_distance_min=%d\n",
               d,p,L,weight,dist);
    }
    return 1;
}
/* Only the first (uncharged) bound on each size is unconditional.
   Every further row must consume an already proved harmonic budget. */
static const CpCert cp_frame_rows[]={
#include "quartic_frame_data.inc"
};
_Static_assert(sizeof cp_frame_rows/sizeof *cp_frame_rows==5,"two 21-site rows and three 23-site rows");
static int cp_frame(int dim,int m,int defect){
    int six=dim==6,B=six?36:63,num=six?7:64,den=six?12:99,k=m/2;
    int start=m==21?7-dim:2,end=m==21?start+1:5;
    const int budgets[5]={37639,37639,0,224000,25000};
    if((dim!=6 && dim!=7) || (m!=21 && m!=23) || (m==23 && six) ||
       (m==21 && defect<=0))return 0;
    SpBasis *r=xcalloc(SP_N,sizeof *r);
    int64_t z[SP_N][SP_N]={{0}},harm[SP_N]={0,0,six?66667:52233,0,100000};
    int ok=sp_projected_basis(r,dim) && sp_zonals_dim(z,dim);
    if(six && 3*harm[2]<2*100000)ok=0;
    for(int j=start;ok && j<end;j++){
        const CpCert *c=cp_frame_rows+j;
        int cap=budgets[j];
        /* A cap of zero means no frame deductions, even if a
           numerical search previously found a positive allowance. */
        QfFrame frame=qf_frame(dim,m,cap);
        if(c->m!=m || (cap && (frame.dim!=dim || defect<=0 || defect>cap))){
            ok=0;break;
        }
        int cost=cp_adjusted(c,r,z,NULL,harm,NULL,frame,1);
        if(cost<=0){ok=0;break;}
        int64_t mass=INT64_C(1000000)*den*B*m;
        int64_t denom=(int64_t)num*B*cost+INT64_C(1000000)*den*m;
        int64_t margin=mass-k*denom;
        if(margin<=-mass/k){ok=0;break;}
        defect=margin<0?(int)((-k*margin*1000000+mass-1)/mass):0;
        printf("FRAME%d d=%d cap=%d cost=%d margin=%" PRId64 " defect=%d\n",
               m,dim,cap,cost,margin,defect);
        if((j==end-1)!=(margin>0)){ok=0;break;}
        if(cap && cp_energy(c,r,z,harm,-1)){ok=0;break;}
        CpCert bad=*c;bad.pole.k[0]=-1;
        if(cp_adjusted(&bad,r,z,NULL,harm,NULL,frame,-1)){ok=0;break;}
        bad=*c;bad.a[0]-=CP_SCALE/50;
        if(cp_adjusted(&bad,r,z,NULL,harm,NULL,frame,-1))ok=0;
    }
    free(r);
    return ok;
}
int cnc_quartic_components(void){
    SpBasis *r=xcalloc(SP_N,sizeof *r);
    int64_t z[SP_N][SP_N]={{0}},harm[SP_N]={0,0,52233,0,100000};
    int ok=sp_projected_basis(r,7) && sp_zonals_dim(z,7) &&
           52233*224>=117*100000 && 64*117*77==26*99*224;
    int bound=0,defect=0;
    for(unsigned i=0;ok && i<sizeof cp_quartic7/sizeof *cp_quartic7;i++){
        const CpCert *row=cp_quartic7+i;
        int m=row->m,k=(m-1)/2;
        if(m!=(i?21:19)){ok=0;break;}
        int cost=cp_energy(row,r,z,harm,1);
        int64_t mass=INT64_C(99)*63*m*1000000;
        int64_t denom=INT64_C(64)*63*cost+INT64_C(99)*m*1000000;
        int64_t margin=mass-k*denom;
        printf("QUARTIC3 m=%d cost=%d margin=%" PRId64 "\n",m,cost,margin);
        if(!cost){ok=0;break;}
        if(m==21 && margin<=0){
            if(margin < -mass/200){ok=0;break;}
            if(bound!=19 || defect){ok=0;break;}
            /* Give the unpaired points total mass ten. Then the
               deficit allowed on all compatible pairs with one
               paired line is at most 100/b - 10, b=mass/denom. */
            int64_t excess=-10*margin;
            defect=(int)((excess*1000000+mass-1)/mass);
            printf("DEFECT21 upper_millionths=%d\n",defect);
        }else if(margin<=0){ok=0;break;}
        CpCert bad=*row;
        bad.pole.k[0]=-1;
        if(cp_energy(&bad,r,z,harm,-1)){ok=0;break;}
        bad=*row;bad.a[0]-=CP_SCALE/50;
        if(cp_energy(&bad,r,z,harm,-1)){ok=0;break;}
        if(m==19){
            /* After discarding one more point in a 21-site core,
               the ordered interaction of the other endpoint with
               the 19-site group has to pay for this surplus. */
            if(1000*m*margin<=190*mass){ok=0;break;}
            /* Consecutive depth <= .54, total excess < .223 and
               Q(t) <= .405*(t-.5) on the permitted short arc. */
            if(3*2000>=80*80 || 99*2000>=4*223*223 ||
               25000LL*729*(4*729-2500)>=405LL*3*2500*2500 ||
               405*223>=95000){ok=0;break;}
            puts("CORE21 other_signed_row_above=95/1000 max_depth_below=999/1000");
        }
        if(margin>0)bound=m;
    }
    free(r);
    if(!ok || bound!=19 || !cp_ternary(defect) ||
       !cp_frame(7,21,defect) || !cp_frame(6,21,defect) || !cp_frame(7,23,0))return 1;
    puts("VERIFIED residual6=21 residual7=23 max_pairs_6=25 max_pairs_7=51 controls=PASS unrestricted=OPEN");
    return 0;
}
static int cp_solve(const CpCert *c,SpBasis *r,int64_t z[SP_N][SP_N],int verbose){
    int cost=cp_energy(c,r,z,cp_f,verbose);
    int cap=cost?(int)(c->m*INT64_C(223326153)*100000/(100LL*cost+10542153LL*c->m)):0;
    if(verbose>=0)printf("ENERGY m=%d d=%d bound=%d cap=%d ok=%d\n",c->m,c->d,cost,cap,cost>0);
    return cap;
}

static const CpCert cp_twelve[]={
    {19,12,93,{3179196919,584624,0,234338,0,5888,0,0,0,2311,0,0,0},{{
        256409159,1428618654,996255903,-3070016322,-26241987820,-62591494212,247441376754,508510967063,-862746363450,-1761031483200,656918506643,2339982380041,1002757882096,9149496747,9803597791,-1803547954,-208410813461,-581769086310,1496080639083,3886369643427,-3974754415461,-10926779700286,1332216784463,11528558631928,5236729074320,70261739199,-155208336299,-1773412144557,-27433946442,14300580198900,10556621411488,-44080511463085,-54932866542606,35269671186818,80260078325158,31903148912367,1064779832752,5206690048195,-6962761635796,-52879269132592,-9335481478708,197264377879048,179659577512152,-206779853895842,-355441026916068,-133581117359808,47117479599648,-11947165955563,-399498657498599,-241440427969919,1292516245543066,1491839580497430,-1121309931555150,-2345598736298162,-918589790257898,89239281453294,195899008734756,-251710118931818,-921825195293919,-276652319441712,1244473501542801,1415763736221105,463187454198067,3547210940691336,1771868493579713,-11954002072435976,-13008192464109844,11002843529700482,21723730273436852,8415101242843539,2457856563177994,-4879905311349800,-8588351918793617,2786020534647796,10166033154346282,4323121731632991,41655573819019784,43097168340255112,-40103619013888640,-75741881060158336,-29078068003764224,51309746908277208,-38063355100008344,-81133433567425056,-31947983121259040,40943098742199224,72404889722317376,27391467706805916,140242812880728616,54174956924181192,21022098944102320,
        4328379203,3033072074,-22002096418,-27928695111,112877272825,290038671202,-125554996545,-1471249199857,-1204421201467,2099912868210,3366920262408,1224478791305,9150636124,-12888933290,-187146317945,166477317164,1515066132474,-96108900135,-5098763644120,-2979479265895,5486595989170,6430639990709,1794387415280,440178517318,618900901218,-2661240913573,-10285544028108,1107292050517,53265648478115,51457759814041,-70242984959097,-129016591094464,-51746867135601,9307137386594,1655247373579,-94289270993948,-90231887393825,339822813230012,486827866397024,-313209783526308,-791707648016874,-333473617581155,38506107320437,4614608000423,-216842632891284,-162308077515549,352952666141019,430216404890072,15561893394249,-87093506131365,1032516352596088,928476785045549,-3966905184640706,-5554801353736906,3925084183758255,9581801598720716,4038713771010760,2246156064734609,-2874630492196891,-7854804356383361,1280884548652694,9924404262652444,4841043792272445,16208079322051104,20890575800359860,-17402047290868844,-38936884493131560,-16140250533252946,37265108202453128,-18307812050589408,-58559823448469840,-26160939037406204,20959789946181504,39604187929577856,15686589341359532,102516867900152648,44118511803449344,19327019069122712,
        41781063,104895762,-2607321216,8248830188,51291154321,-616160883,-274548196946,-278163993922,352008788518,686202935162,289389817570,25157110142,-28061634865,71464476903,331696955386,-219957132106,-1440742537257,-501185446534,1639638404051,1395013397326,326118460512,196633655839,-341531414336,-3811468331989,-2426461134912,19370435076262,27248988330226,-21334229218345,-54669154464368,-24593033861690,4966787319203,4346549307272,-39634453029579,-33560693869896,92328779415375,91522854762104,-40663666552978,-43646633970365,77055073888118,73233861753680,-388631373379651,-627340548812959,401761524184305,1186588477799236,548674778283487,475466145511308,-262216011743775,-1782074231315971,-254924573367522,2130600431144473,1215650197744047,1994631651373096,2861589670817688,-2209907920784291,-5759597200426514,-2602601232215195,8590397503640521,-1436555132842274,-12658161046981332,-6526926366772127,3132416098550362,4711844543939336,1817649093062701,21003239532482192,10282822659052272,5149686978933819,
        8299991593,4816632972,-1559144786,-35341385355,-106270461958,-200031112857,317080900079,1001498448981,727723163884,198870716618,4406428024,21218074724,-46880004634,-306912598225,16287358847,1210385848615,641549455592,-1170311007186,-840174346457,800095715045,597718206241,-5529087878857,-5330272779378,11203560265723,12095955807571,-4884633242359,-5641501117141,2447517882553,635289160986,-15445950573664,-26044775919941,16544086047665,60398021574490,32200025022189,52777196562328,10341823610570,-178249738416834,-75627618265311,213704223568571,146647032078347,122988877586783,142676642243155,-182831226853323,-442558288090471,-222422702734690,888064873489426,32977284532076,-1463323813328614,-893347563702158,390679645568222,384293917331615,135660437730086,2926573882140464,1680272700552400,987338031783735,
        34080326,-305014318,-1431398335,5820676576,5504504319,-13022958292,-3342061741,1108887567,-7811050963,2749850365,12833758939,-52452264459,-49215901355,117747688094,29601284963,-11306854805,69651818619,60260745671,-244742415552,-231959267113,546732173766,140985048486,-44206086741,330011349467,1002047221875,938878559942,-2253159370004,-568120516133,222915085374,-1323637839795,899952779983,-2088260272242,-566232219202,129702849110,-1280536003831,5098808266959,1251530409924,-601028648248,2914561903704,416152723351,485614813,788066547402,390551965958,-109274080727,1870130016163,
        139423,32895,-2425805,-2650924,7694249,11300344,-142341,-3454517,4660359,4324031,-56121005,-83265524,118259612,275800108,130156277,86171938,15599262,-422707657,-245441184,501242989,388504901,970181723,1166157489,-2401011397,-5014561866,-2352709742,4017364767,-1795001506,-10235463219,-5944653611,6594204705,11100393315,4758647406,34507087273,18493862632,10469393173,
        100812,83920,-1220556,-1844211,2792360,6539636,3131763,2752420,-1843692,-25011657,-3365356,56468399,39690747,34055544,64642395,-89317996,-246935298,-128067471,384228219,-71223429,-1121138283,-764740515,295334916,414603171,122884184,3592473129,2392118849,1710710581,
        94556,-8471,-967719,-351366,2473613,1996827,1330904,1847242,-4635621,-8973882,-3756582,26762831,5482292,-87961731,-72014051,29966170,-9210299,-34735605,315384319,258702834,244905471,
        68913,20150,-283438,-144485,133146,1267477,630818,-5091017,-4649627,4252312,-3436142,-8513868,23876959,23610097,33325704,
        71024,61537,-280137,-319489,451564,-453985,-1209680,2109765,2143237,5103003,
        47433,-11344,-103474,186156,32234,691710,
        29035,12633,54527,
        26001,
    },{12972047541,18172986844,-32960311082,-133718710364,1288460524693,1107597105747,-11556277319387,-12831873457482,36155300403684,56052508033150,-25187368810030,-76144958627506,-32552760937872}},0},
};

/* Only successful integer covers yield a bound. The optional search
   minimizes the padding in the constant term of the same triple law. */
int cnc_d5_twelve_table(int *price,int fit){
    SpBasis *r=xcalloc(SP_N,sizeof *r);sp_basis(r);
    int64_t z[SP_N][SP_N]={{0}};
    int ok=sp_zonals(z);
    for(unsigned j=0;j<sizeof cp_twelve/sizeof *cp_twelve;j++){
        const CpCert *src=cp_twelve+j;
        int m=src->m;
        if(m<5 || m>41 || !(m&1) || src->d!=12 || price[m]){ok=0;break;}
        if(fit){
            CpCert c=*src;
            int l=0,u=2000;
            while(l+1<u){
                c.epsilon=(l+u)/2;
                if(cp_solve(&c,r,z,-1))u=c.epsilon;
                else l=c.epsilon;
            }
            c.epsilon=u;
            price[m]=cp_solve(&c,r,z,1);
            printf("PAD12 m=%d ppm=%d price=%d\n",m,u,price[m]);
            if(u!=src->epsilon)ok=0;
            c.pole.k[0]=-1;
            if(cp_solve(&c,r,z,-1))ok=0;
            c=*src;c.epsilon=u-1;
            if(cp_solve(&c,r,z,-1))ok=0;
        }else price[m]=cp_solve(src,r,z,0);
        if(!price[m])ok=0;
        fflush(stdout);
    }
    free(r);return ok && price[19]==932721;
}

#include "d5_link3_data.inc"
#include "d5_colour_certificate.inc"

/* Minimize the two outward offsets independently. Increasing the
   transfer helps the marked inequality. Only the difference of
   offsets occurs on the ordinary triples. Every reported bound is
   rechecked, so a failed subdivision only loses a candidate. */
int cnc_d5_link_fit(void){
    SpBasis *r=xcalloc(SP_N,sizeof *r);sp_basis(r);
    int64_t z[SP_N][SP_N]={{0}};
    int ok=sp_zonals(z);
    for(unsigned j=0;ok && j<sizeof cp_link_roots/sizeof *cp_link_roots;j++){
        CpAnchor c=cp_link_roots[j].row;
        const int64_t *h=cp_link_roots[j].h;
        for(int side=0;side<2;side++){
            int lo=-1,hi=1024;
            while(hi-lo>8){
                int v=lo+(hi-lo)/2;
                if(!side)c.shift=v;
                c.epsilon=c.shift+(side?v:2000);
                if(cp_rooted(&c,r,z,h,-1))hi=v;else lo=v;
            }
            if(!side)c.shift=hi;
            else c.epsilon=c.shift+hi;
        }
        int cap=cp_rooted(&c,r,z,h,0);
        printf("FITLINK m=%d pad=%d shift=%d contribution=%d\n",c.m,c.epsilon,c.shift,cap);
        fflush(stdout);
        if(!cap)ok=0;
    }
    free(r);return ok;
}

/* Upper obstruction for order-only prices. The D5 construction uses
   two lines (e_i +/- e_j)/sqrt(2) per coordinate pair. On distinct
   lines |t| is 0 or 1/2. Check J(t) >= -1/10000 at both products.
   This local comparison does not assert that any mark is realizable. */
static int cp_line_control(int64_t z[SP_N][SP_N]){
    for(int half=0;half<=1;half++){
        int64_t sum=0;
        for(int j=2;j<=10;j+=2)if(cp_f[j]){
            int64_t value=0;
            for(int i=0;i<=j;i++)if(!i || half){
                if(z[j][i] < -512*SP_UNIT || z[j][i]>512*SP_UNIT)return 0;
                value+=z[j][i]*(INT64_C(1)<<(10-i));
            }
            if(value < -1024*SP_UNIT || value>1024*SP_UNIT)return 0;
            sum+=cp_f[j]*value;
        }
        /* F >= -.10550, and -.10550 > U-D/10000. */
        if(sum < -10550*1024*SP_UNIT)return 0;
    }
    return 1;
}
int cnc_d5_link_table(int *out,int verbose){
    SpBasis *r=xcalloc(SP_N,sizeof *r);sp_basis(r);
    int64_t z[SP_N][SP_N]={{0}};
    int ok=sp_zonals(z) && cp_line_control(z),last=0;
    for(unsigned j=0;j<sizeof cp_link_roots/sizeof *cp_link_roots;j++){
        const CpAnchor *c=&cp_link_roots[j].row;
        int m=c->m;
        int v=cp_rooted(c,r,z,cp_link_roots[j].h,verbose);
        if(!v || m<=last)ok=0;
        else out[m]=v;
        if(verbose>=0)printf("PAIRLINK m=%d root=1 contribution=%d\n",m,v);
        last=m;
    }
    for(unsigned j=0;j<sizeof cp_link_rows/sizeof *cp_link_rows;j++){
        const CpCert *c=&cp_link_rows[j].row;
        int m=c->m;
        int e=cp_priced(c,r,z,cp_link_rows[j].h,cp_f,NULL,verbose);
        int v=e?(int)(m*INT64_C(223326153)*100000/(100LL*e+10542153LL*m)):0;
        if(!v || m<=last)ok=0;
        else out[m]=v;
        if(verbose>=0)printf("PAIRLINK m=%d root=0 contribution=%d\n",m,v);
        last=m;
    }
    /* A negative or absent multiplier cannot discharge the first
       certificate. Independently make both triangular tests stricter. */
    if(ok){
        int64_t bad[12]={0};
        const CpAnchor *a=&cp_link_roots[0].row;
        bad[0]=-CP_SCALE;
        if(cp_rooted(a,r,z,bad,-1))ok=0;
        bad[0]=0;
        if(cp_rooted(a,r,z,bad,-1))ok=0;
        CpCert c=cp_link_rows[0].row;
        c.a[0]-=CP_SCALE/100;
        if(cp_priced(&c,r,z,cp_link_rows[0].h,cp_f,NULL,-1))ok=0;
        CpAnchor b=*a;b.v[0]-=CP_SCALE/100;
        if(cp_rooted(&b,r,z,cp_link_roots[0].h,-1))ok=0;
    }
    if(verbose>=0)printf("PAIRLINK controls=%s\n",ok?"PASS":"FAIL");
    free(r);return ok;
}

int cnc_d5_component3_table(int *out,int *extended,int cross[][3],int verbose){
    SpBasis *r=xcalloc(SP_N,sizeof *r);sp_basis(r);
    int64_t z[SP_N][SP_N]={{0}};
    int ok=sp_zonals(z),last=0;
    for(unsigned i=0;i<sizeof cp_rows/sizeof *cp_rows;i++){
        int m=cp_rows[i].m;
        int v=cp_solve(cp_rows+i,r,z,verbose);
        if(v<=0 || m<=last)ok=0;
        else out[m]=v;
        last=m;
    }
    last=0;
    for(unsigned i=0;i<sizeof cp_anchors/sizeof *cp_anchors;i++){
        int m=cp_anchors[i].m;
        int v=cp_anchor(cp_anchors+i,r,z,verbose);
        if(v<=0 || m<=last)ok=0;
        else if(v>out[m])out[m]=v;
        last=m;
    }
    /* Keep the historical table for the earlier census replays. */
    last=0;
    for(unsigned i=0;i<sizeof cp_extended/sizeof *cp_extended;i++){
        int m=cp_extended[i].m;
        int v=cp_solve(cp_extended+i,r,z,verbose);
        if(v<=0 || m<=last || v<=out[m])ok=0;
        else extended[m]=v;
        last=m;
    }
    /* The mixed rows rescale only the large group. Round g_j^2/F_j
       upward before the energy calculation. The caller checks the
       unrounded cross polynomial on the whole compatible interval. */
    last=0;
    for(unsigned i=0;i<sizeof cp_cross/sizeof *cp_cross;i++){
        const CpCert *c=&cp_cross[i].row;
        int m=c->m,x=cp_cross[i].g2,y=cp_cross[i].g10;
        /* The zero pair denotes the same quartic on both sides.
           It has its own normalization and a separate comparison. */
        int quartic=!x && !y && m==33;
        if(m<=last || m>41 || (!quartic &&
           (x<80000000 || x>95000000 || y<10000000 || y>30000000))){
            ok=0;break;
        }
        int64_t harm[SP_N]={0};
        harm[4]=100000;
        harm[2]=quartic?87500:((int64_t)x*x+88127000000LL-1)/88127000000LL;
        harm[10]=((int64_t)y*y+24657000000LL-1)/24657000000LL;
        int cost=cp_energy(c,r,z,harm,verbose);
        if(verbose>=0)printf("CROSSENERGY m=%d f2=%lld f10=%lld bound=%d ok=%d\n",
                             m,(long long)harm[2],(long long)harm[10],cost,cost>0);
        if(!cost)ok=0;
        cross[m][0]=x;cross[m][1]=y;cross[m][2]=cost;
        last=m;
    }
    /* Fail closed on altered sign, indefinite block, and a broken
       upper envelope even if all matrix pivots are still positive. */
    if(ok){
        CpCert bad=cp_rows[0];
        bad.a[1]=-1;
        if(cp_solve(&bad,r,z,-1))ok=0;
        bad=cp_rows[0];bad.pole.k[0]=-1;
        if(cp_solve(&bad,r,z,-1))ok=0;
        bad=cp_rows[0];bad.pole.h[0]=-CP_SCALE;
        if(2*bad.d<=SP_DEG || cp_solve(&bad,r,z,-1))ok=0;
        bad=cp_rows[0];bad.a[0]-=CP_SCALE/100;
        if(cp_solve(&bad,r,z,-1))ok=0;
        bad=cp_rows[0];bad.fee=0;
        if(!cp_rows[0].fee || cp_solve(&bad,r,z,-1))ok=0;
        bad=cp_rows[0];++bad.m;
        if(cp_solve(&bad,r,z,-1))ok=0;
        CpAnchor t=cp_anchors[0];
        t.harm[0]=-1;
        if(cp_anchor(&t,r,z,-1))ok=0;
        t=cp_anchors[0];t.p[1].k[0]=-1;
        if(cp_anchor(&t,r,z,-1))ok=0;
        t=cp_anchors[0];t.width=8;
        if(cp_anchor(&t,r,z,-1))ok=0;
        t=cp_anchors[0];++t.m;
        if(cp_anchor(&t,r,z,-1))ok=0;
        /* Perturb the two sides of the cancelling transfer in turn. */
        for(int s=-1;s<=1;s+=2){
            t=cp_anchors[0];t.v[0]+=s*(CP_SCALE/20);
            if(cp_anchor(&t,r,z,-1))ok=0;
        }
    }
    if(verbose)printf("ENERGY controls=%s\n",ok?"PASS":"FAIL");
    free(r);return ok;
}
