/* Integer replay of the matching-colour energy bound. All tables are
   proposals. Pair multiplicities are recomputed independently. */
enum { MC_W=1<<20, MC_T=29*SP_GRID/32, MC_S=211*SP_GRID/256, MC_DATA=2048 };
_Static_assert(SP_GRID==4096 && 4*29*29>3*32*32 &&
    (2*211-8*29)*(2*211-8*29)>=3*64*(32*32-29*29),"third point cutoff");
typedef struct {int m,p,d,step,used; int64_t data[MC_DATA];} McRow;
#include "d5_colour_data.inc"

enum { MC_NEAR=3358 };
_Static_assert(2*MC_NEAR>MC_T && (2*MC_NEAR-MC_T)*(2*MC_NEAR-MC_T)>=
    3*(SP_GRID*SP_GRID-MC_T*MC_T) && (SP_GRID-MC_NEAR)%3==0,"linked third point cutoff");
static int mc_lo(int e,int linked){return !e?-SP_GRID:e==3?-MC_T:linked?-MC_NEAR:-MC_S;}
static int mc_hi(int e){return e?SP_GRID/2:-MC_T;}

/* The endpoints are dyadic in the original affine parameter. The
   discarded siblings share their boundary with a retained closed cell. */
static int mc_axis(SpTree *tree,const int64_t *v,int lo,int hi,int l,int r){
    if(hi<=l || lo>=r)return 1;
    if(lo>=l && hi<=r)return sp_cover(tree,(SpBox){{0},{0}},v,SP_U,0);
    if((lo+hi)%2)return 0;
    int64_t a[SP_U],b[SP_U];sp_halves(v,a,b,SP_U-1,1);
    int mid=(lo+hi)/2;
    return mc_axis(tree,a,lo,mid,l,r) && mc_axis(tree,b,mid,hi,l,r);
}

/* A successful cover certifies precisely the allowance charged below.
   The starting lower controls include 1024 in units of 2^-26. */
/* Axis 2 requires a sign proof with zero allowance. With link terms
   the three auxiliary slacks retain their own sign and edge order. */
static int64_t mc_cost(BigInt *poly,const int *type,int axis,int verbose,SpPoly *link){
    const int origin[3]={-2,-2,-2};
    SpBox domain,box;
    for(int j=0;j<3;j++){
        domain.lo[j]=mc_lo(type[j],axis>=2 || link!=NULL);domain.hi[j]=mc_hi(type[j]);
        box.lo[j]=-SP_GRID;box.hi[j]=SP_GRID/2;
    }
    int n=axis?SP_U:SP_CUBE;
    int block=link?4*n:n;
    int64_t *buf=xmalloc(((size_t)(2*SP_DEPTH+2)*block+n)*sizeof *buf);
    int good=sp_root(poly,axis?1:3,origin,buf);
    sp_clear(poly,n);
    if(link)for(int j=0;j<3;j++){
        if(!sp_root(link[j].c,3,origin,buf+(j+1)*n))good=0;
        sp_clear(link[j].c,n);
    }
    const int64_t limit=INT64_C(1)<<60;
    if(good)for(int i=0;i<block;i++)if(buf[i]<-limit || buf[i]>limit)good=0;
    int64_t value=-1;
    /* Reuse the root controls when narrowing a successful allowance.
       The old rows retain their original power-of-two charges. */
    int lo=0,hi=0,extra=axis==3?18:link?2:0;
    for(int h=axis==2?0:128;good && h<=131072;){
        SpTree tree={0};tree.scratch=buf+block;tree.domain=&domain;
        if(link){
            tree.trial=buf+(2*SP_DEPTH+2)*block;
            /* Exactly 111 and 333 are cyclic. No mixed triangle is. */
            tree.cyclic=type[0]==type[1] && type[1]==type[2];
        }
        for(int i=0;i<block;i++)tree.scratch[i]=buf[i]+(i<n?h:0)-1024;
        int pass=axis?mc_axis(&tree,tree.scratch,-SP_GRID,SP_GRID/2,domain.lo[0],domain.hi[0]):
                      sp_cover(&tree,box,tree.scratch,n,0);
        if(pass){
            if(!axis && tree.nodes!=2*(tree.positive+tree.outside+tree.multiplier)-1)break;
            value=(int64_t)h<<11;
            if(verbose>1)printf("COLOURBOX dim=%d h=%d nodes=%d depth=%d\n",axis?1:3,h,tree.nodes,tree.depth);
            hi=h;
        }else lo=h;
        if(axis==2)break;
        if(!hi){h*=2;continue;}
        if(hi-lo<=1 || extra--<=0)break;
        h=lo+(hi-lo)/2;
    }
    free(buf);
    return value;
}

typedef struct {
    SpPoly k[2][4][4];
    const int64_t *transfer[6][4];
    int64_t harmonic[12][3];
    const int64_t *link[4];
    int pairs[4],ways[6][4],count[6];
} McProof;
/* Canonical triangle edges 01,12,20. The pole between consecutive
   edges has the colour of their common endpoint. */
static const int mc_type[6][3]={{0,1,1},{1,1,1},{0,2,2},{1,2,2},{3,2,2},{3,3,3}};
static const int mc_pole[6][3]={{0,0,0},{0,0,0},{0,1,0},{0,1,0},{1,0,1},{1,1,1}};
static int mc_edge(int a,int b,int n){
    if(a>=n && b>=n)return 3;
    if(a>=n || b>=n)return 2;
    return (a^1)==b?0:1;
}
static int mc_census(McProof *q,int m,int n){
    int total=0;
    for(int a=0;a<m;a++)for(int b=a+1;b<m;b++){
        int e=mc_edge(a,b,n),ways[6]={0};
        for(int u=0;u<m;u++)if(u!=a && u!=b){
            int x=mc_edge(a,u,n),y=mc_edge(b,u,n);
            int t=0;
            for(;t<6;t++){
                int l=mc_type[t][0],s=mc_type[t][1];
                if((e==l && x==s && y==s) || (e==s && ((x==l && y==s)||(y==l && x==s))))break;
            }
            if(t==6)return 0;
            ++ways[t];
            if(u>b){++q->count[t];++total;}
        }
        for(int t=0;t<6;t++){
            if(q->pairs[e] && ways[t]!=q->ways[t][e])return 0;
            q->ways[t][e]=ways[t];
        }
        ++q->pairs[e];
    }
    return 6*total==m*(m-1)*(m-2);
}
static int mc_n(int e){return e?11:4;}
static int mc_decode(const McRow *row,McProof *q,SpBasis *basis,int verbose,int linked){
    const int c=2*row->p,f=row->m-c,d=row->d;
    int64_t w[2]={MC_W-(int64_t)f*row->step,MC_W+(int64_t)c*row->step};
    for(int a=0;a<2;a++)if(w[a]<=0 || w[a]>3*MC_W)return 0;
    const int64_t *src=row->data+4,*end=row->data+row->used;
    for(int j=0;j<12;j++){
        int64_t a[4];
        if(end-src<3 || !sp_matrix(&src,2,a,1))return 0;
        /* F rounded upwards to 2^-17. Multiply by the two masses.
           Round down each product and add two diagonal units. */
        int64_t h=(cp_f[j+1]*131072+99999)/100000;
        for(int k=0;k<3;k++){
            int64_t v=a[k==2?3:k];
            if(v<-8*CP_SCALE || v>8*CP_SCALE)return 0;
            q->harmonic[j][k]=v+(h*w[k==2]*w[k!=0]>>20)+2*(k!=1);
        }
    }
    if(linked)for(int e=0;e<4;e++)if(q->pairs[e]){
        if(end-src<mc_n(e))return 0;
        int type[3]={e,e,e};
        BigInt sign[SP_U]={{0}};
        for(int i=0;i<mc_n(e);i++){
            if(src[i]<-65536*CP_SCALE || src[i]>65536*CP_SCALE){
                sp_clear(sign,SP_U);return 0;
            }
            /* Extra scale for a near-zero multiplier. This has no
               effect on the coefficients charged in the energy proof. */
            sp_term(sign+i,-src[i],SP_UNIT<<25);
        }
        if(mc_cost(sign,type,2,verbose,NULL)!=0){
            if(verbose)printf("COLOUR failed link=%d\n",e);
            return 0;
        }
        q->link[e]=src;src+=mc_n(e);
    }
    for(int t=0;t<6;t++)for(int e=0;e<4;e++)if(q->ways[t][e]){
        if(end-src<mc_n(e))return 0;
        q->transfer[t][e]=src;src+=mc_n(e);
    }
    for(int col=0;col<2;col++)for(int k=0;k<=d;k++){
        int n=0,kind[26],power[26];
        for(int e=0;e<4;e++)if(q->pairs[e] && (col?e>=2:e<=2)){
            int size=e?d-k+1:3-k;
            for(int i=0;i<size;i++){
                if(n>=26)return 0;
                kind[n]=e;power[n++]=i;
            }
        }
        int64_t mat[26*26];
        if(!n || end-src<n*(n+1)/2 || !sp_matrix(&src,n,mat,1)){
            if(verbose)printf("COLOUR pivot=%d,%d\n",col,k);
            return 0;
        }
        int64_t scale=(INT64_C(360360)/(k+1))<<30;
        for(int i=0;i<n;i++)for(int l=0;l<n;l++){
            BigInt v=bi_zero();
            sp_term(&v,mat[i*n+l],scale);
            SpPoly *p=&q->k[col][kind[i]][kind[l]];
            for(int x=0;x<=k;x++)for(int y=0;y<=k;y++)for(int z=0;z<=k;z++){
                int64_t a=basis[k][sp_index(x,y,z)];
                if(a)sp_add(&p->c[sp_index(x+power[i],y+power[l],z)],&v,a);
            }
            bi_free(&v);
        }
    }
    return src==end;
}
static int mc_bound(const McRow *row,const McProof *q,int64_t z[SP_N][SP_N],int verbose){
    int m=row->m;
    int64_t sum=0,scale=SP_UNIT<<16;
    for(int j=0;j<12;j++)
        sum+=2*row->p*q->harmonic[j][0]+(m-2*row->p)*q->harmonic[j][2];
    for(int e=0;e<4;e++)if(q->pairs[e]){
        int type[3]={e,e,e},l=e==3,r=e>=2;
        const int64_t beta=row->data[e];
        if(beta < -9*CP_SCALE || beta>9*CP_SCALE)return 0;
        BigInt axis[SP_U]={{0}};
        sp_term(axis,-beta,2*scale);
        for(int j=1;j<=12;j++){
            BigInt v=bi_zero();
            sp_term(&v,q->harmonic[j-1][l+r],131072);
            for(int i=0;i<=j;i++)sp_add(axis+i,&v,z[j][i]);
            bi_free(&v);
        }
        for(int t=0;t<6;t++)if(q->ways[t][e])
            for(int j=0;j<mc_n(e);j++)
                sp_term(axis+j,q->transfer[t][e][j],2*scale*q->ways[t][e]);
        for(int i=0;i<=row->d;i++)for(int j=0;j<=row->d;j++)for(int k=0;k<=row->d;k++){
            int u=sp_index(i,j,k);
            sp_add(axis+i+j,q->k[l][e][e].c+u,1);
            sp_add(axis+i+j,q->k[r][e][e].c+u,1);
        }
        /* The two orders of a pair are charged separately. */
        if(q->link[e])for(int i=0;i<mc_n(e);i++){
            sp_term(axis+i,q->link[e][i],4*scale);
            sp_term(axis+i+1,q->link[e][i],4*scale);
        }
        int64_t pad=mc_cost(axis,type,q->link[e]?3:1,verbose,NULL);
        if(pad<0){if(verbose)printf("COLOUR failed axis=%d\n",e);return 0;}
        sum+=q->pairs[e]*(2*beta+pad);
    }
    for(int t=0;t<6;t++)if(q->count[t]){
        SpPoly total={0};
        for(int j=0;j<3;j++){
            int e=mc_type[t][j],b=mc_type[t][(j+1)%3];
            const SpPoly *p=&q->k[mc_pole[t][j]][e][b];
            if(!q->transfer[t][e]){sp_clear(total.c,SP_CUBE);return 0;}
            for(int i=0;i<mc_n(e);i++){
                int at=sp_index(j==0?i:0,j==1?i:0,j==2?i:0);
                sp_term(total.c+at,q->transfer[t][e][i],-scale);
            }
            for(int i=0;i<=row->d;i++)for(int l=0;l<=row->d;l++)for(int k=0;k<=row->d;k++){
                int at=!j?sp_index(i,l,k):j==1?sp_index(k,i,l):sp_index(l,k,i);
                sp_add(total.c+at,p->c+sp_index(i,l,k),1);
            }
        }
        /* On each edge use H_e(x) [(y+z)^2-1-x]_+.  Each distinct
           third vertex appears once here for that unordered edge. */
        SpPoly *part=q->link[0]?xcalloc(3,sizeof *part):NULL;
        if(part)for(int j=0;j<3;j++){
            int e=mc_type[t][j],u=j==0?169:j==1?13:1;
            int v=j==0?13:j==1?1:169,w=j==0?1:j==1?169:13;
            for(int i=0;i<mc_n(e);i++){
                BigInt *a=part[j].c+u*i;
                int64_t h=q->link[e][i];
                sp_term(a,h,scale);sp_term(a+u,h,scale);
                sp_term(a+2*v,-h,scale);sp_term(a+2*w,-h,scale);
                sp_term(a+v+w,-h,2*scale);
            }
        }
        int64_t pad=mc_cost(total.c,mc_type[t],0,verbose,part);
        free(part);
        if(pad<0){if(verbose)printf("COLOUR failed triangle=%d\n",t);return 0;}
        sum+=2*q->count[t]*pad;
    }
    if(sum<=0 || sum>20*CP_SCALE*m)return 0;
    int64_t cost=((sum+m-1)/m*1000000+CP_SCALE-1)/CP_SCALE;
    return (int)(m*INT64_C(223326153)*100000/(100*cost+10542153LL*m));
}

static int mc_order(int m){return m>=11 && m<=17 && (m&1);}

static int mc_apply(const McRow *row,SpBasis *r,int64_t z[SP_N][SP_N],int verbose,int linked){
    if(!mc_order(row->m) || row->p<=0 || 2LL*row->p>=row->m ||
       row->d<2 || row->d>8 || row->used<40 || row->used>MC_DATA)return 0;
    McProof *q=xcalloc(1,sizeof *q);
    int ok=mc_census(q,row->m,row->p*2) && mc_decode(row,q,r,verbose,linked);
    int b=ok?mc_bound(row,q,z,verbose):0;
    for(int a=0;a<2;a++)for(int e=0;e<4;e++)for(int l=0;l<4;l++)
        sp_clear(q->k[a][e][l].c,SP_CUBE);
    free(q);return b;
}

static int mc_row(const McRow *row,SpBasis *r,int64_t z[SP_N][SP_N],int verbose){
    return mc_apply(row,r,z,verbose,0);
}

static int mc_complete(int m,unsigned mask){
    return mc_order(m) && mask==(1u<<(m/2+1))-1;
}

static int mc_controls(SpBasis *r,int64_t z[SP_N][SP_N]){
    McRow bad=mc_rows[0];
    if(mc_order(9) || mc_order(14) || mc_order(19))return 0;
    for(int m=11;m<=17;m+=2){
        unsigned all=(1u<<(m/2+1))-1;
        if(!mc_complete(m,all) || mc_complete(m,all+1))return 0;
        for(int p=0;p<=m/2;p++)if(mc_complete(m,all^(1u<<p)))return 0;
    }
    --bad.used;
    if(mc_row(&bad,r,z,0))return 0;
    bad=mc_rows[0];bad.data[4]=-1;
    if(mc_row(&bad,r,z,0))return 0;
    bad=mc_rows[0];bad.data[0]-=CP_SCALE;
    if(mc_row(&bad,r,z,0))return 0;
    /* A smaller transfer loosens the axis and tightens a triangle. */
    bad=mc_rows[0];bad.data[40]-=CP_SCALE;
    return !mc_row(&bad,r,z,0);
}

#include "d5_colour_links.inc"

/* Preserve the original class minima for the predecessor ledger.
   A new certificate competes only within its exact matching class. */
static int mc_links(int per[42][9],SpBasis *r,int64_t z[SP_N][SP_N],int verbose){
    unsigned seen[42]={0};
    for(unsigned j=0;j<sizeof mc_linked/sizeof *mc_linked;j++){
        const McRow *a=mc_linked+j;
        int v=mc_apply(a,r,z,verbose,1);
        if(verbose){printf("LINKED m=%d pairs=%d price=%d\n",a->m,a->p,v);fflush(stdout);}
        if(!v || (seen[a->m]&(1u<<a->p)))return 0;
        seen[a->m]|=1u<<a->p;
        if(v>per[a->m][a->p])per[a->m][a->p]=v;
    }
    return 1;
}
static int mc_link_controls(SpBasis *r,int64_t z[SP_N][SP_N]){
    McRow bad=mc_linked[0];
    --bad.used;
    if(mc_apply(&bad,r,z,0,1))return 0;
    /* The first multiplier follows four prices and twelve symmetric
       two by two matrices. A constant -1 is invalid on the whole edge. */
    bad=mc_linked[0];
    bad.data[40]=-CP_SCALE;
    for(int j=1;j<mc_n(0);j++)bad.data[40+j]=0;
    if(mc_apply(&bad,r,z,0,1))return 0;
    bad=mc_linked[0];bad.data[0]-=CP_SCALE;
    if(mc_apply(&bad,r,z,0,1))return 0;
    bad=mc_linked[0];bad.data[4]=-1;
    return !mc_apply(&bad,r,z,0,1);
}
int cnc_d5_linked_check(void){
    int per[42][9]={{0}};
    SpBasis *r=xcalloc(SP_N,sizeof *r);sp_basis(r);
    int64_t z[SP_N][SP_N]={{0}};
    int ok=sp_zonals(z) && mc_links(per,r,z,2) && mc_link_controls(r,z);
    printf("LINKED controls=%s\n",ok?"PASS":"FAIL");
    free(r);return ok;
}

int cnc_d5_joint_colours(int *price,int *linked,int verbose){
    int per[42][9]={{0}};
    SpBasis *r=xcalloc(SP_N,sizeof *r);sp_basis(r);
    int64_t z[SP_N][SP_N]={{0}};
    int ok=sp_zonals(z);
    unsigned mask[42]={0};
    SpBox box={{-MC_T,-MC_T,-MC_T},{SP_GRID/2,SP_GRID/2,SP_GRID/2}};
    for(unsigned j=0;j<sizeof mc_none/sizeof *mc_none;j++){
        const CpCert *a=&mc_none[j].row;
        if(!mc_order(a->m) || a->fee)return free(r),0;
        int e=cp_priced(a,r,z,mc_none[j].h,cp_f,&box,verbose>1);
        int b=e?(int)(a->m*INT64_C(223326153)*100000/(100LL*e+10542153LL*a->m)):0;
        if(!b || mask[a->m])ok=0;
        else{price[a->m]=b;per[a->m][0]=b;mask[a->m]=1;}
        if(verbose)printf("COLOUR m=%d pairs=0 price=%d\n",a->m,b);
    }
    for(unsigned j=0;j<sizeof mc_rows/sizeof *mc_rows;j++){
        const McRow *a=mc_rows+j;
        int b=mc_row(a,r,z,verbose);
        if(!b || !mask[a->m] || (mask[a->m]&(1u<<a->p)))ok=0;
        else{
            per[a->m][a->p]=b;
            if(b<price[a->m])price[a->m]=b;
            mask[a->m]|=1u<<a->p;
        }
        if(verbose){printf("COLOUR m=%d pairs=%d price=%d\n",a->m,a->p,b);fflush(stdout);}
    }
    for(int m=11;m<=17;m+=2){
        int full=mc_complete(m,mask[m]);
        if(!full)ok=0;
        printf("COLOURMIN m=%d mask=%u complete=%d price=%d\n",m,mask[m],full,full?price[m]:0);
    }
    if(ok && (price[11]!=569829 || price[13]!=663042 || price[15]!=755066 || price[17]!=845274))ok=0;
    if(ok && linked){
        ok=mc_links(per,r,z,verbose);
        for(int m=11;ok && m<=17;m+=2){
            linked[m]=per[m][0];
            for(int p=1;p<=m/2;p++)if(per[m][p]<linked[m])linked[m]=per[m][p];
            if(linked[m]<price[m])ok=0;
            printf("LINKEDMIN m=%d before=%d after=%d\n",m,price[m],linked[m]);
        }
    }
    if(ok && verbose){
        ok=mc_controls(r,z);
        printf("COLOUR controls=%s\n",ok?"PASS":"FAIL");
    }
    free(r);return ok;
}
int cnc_d5_colour_table(int *price,int verbose){
    return cnc_d5_joint_colours(price,NULL,verbose);
}
