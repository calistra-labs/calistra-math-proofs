/* A 43-point kissing code on S^4 cannot contain six antipodal pairs.
   Independent integer replay of the typed Bachoc-Vallentin certificate.
   See D5SixPairs.md for the reduction, data provenance and conventions. */
#include <inttypes.h>
#define CNC_BV3_LIBRARY
#include "bv3_c11_verifier.c"
#undef CNC_BV3_LIBRARY

enum { SP_DEG = 12, SP_N = 13, SP_U = 25, SP_CUBE = 2197, SP_DEPTH = 33, SP_GRID = 4096 };
static const int64_t sp_data[] = {
#include "d5_six_pairs_data.inc"
};
_Static_assert(sizeof sp_data / sizeof *sp_data == 3491, "six-pair data length");

/* All coefficients are integers in units 1/W, W = 360360 * 2^67.
   The free matrices and the two-point variables use units 2^-53. */
#define SP_UNIT (INT64_C(360360) << 14)
typedef struct { BigInt c[SP_CUBE]; } SpPoly;
typedef struct {
    SpPoly k[2][2][2];
    BigInt f[2][2][SP_U], constant;
} SpKernel;

static BigInt sp_int(int64_t x) {
    return bi_from_u64(x<0 ? 0-(uint64_t)x : (uint64_t)x, x<0 ? -1 : 1);
}
static void sp_add(BigInt *sum,const BigInt *v,int64_t factor) {
    if (!factor || bi_is_zero(v)) return;
    BigInt next;
    if (factor==1) next=bi_add(sum,v);
    else if (factor==-1) next=bi_sub(sum,v);
    else {
        BigInt a=sp_int(factor), prod=bi_mul(v,&a);
        next=bi_add(sum,&prod);
        bi_free(&a);
        bi_free(&prod);
    }
    bi_free(sum);
    *sum=next;
}
static void sp_term(BigInt *sum,int64_t x,int64_t scale) {
    BigInt v=sp_int(x);
    sp_add(sum,&v,scale);
    bi_free(&v);
}
static void sp_clear(BigInt *p,int n) {
    for (int i=0;i<n;i++) bi_free(p+i);
}
static void sp_free(SpKernel *k) {
    for (int a=0;a<2;a++) for (int b=0;b<2;b++) {
        sp_clear(k->f[a][b],SP_U);
        for (int c=0;c<2;c++) sp_clear(k->k[a][b][c].c,SP_CUBE);
    }
    bi_free(&k->constant);
    free(k);
}
static int sp_index(int i,int l,int h) { return (i*SP_N+l)*SP_N+h; }

/* The positive scale is common to each entire block. Symmetry follows
   from storing the upper triangle once. The owner rechecks it as well. */
static int sp_matrix(const int64_t **p,int n,int64_t *a,int pd) {
    for (int i=0;i<n;i++) for (int j=i;j<n;j++) {
        int64_t value=*(*p)++;
        a[n*i+j]=value;
        a[n*j+i]=value;
    }
    if (!pd) return 1;
    ExactDyadic m[26*26];
    for (int i=0;i<n*n;i++) {
        m[i].mant=sp_int(a[i]);
        m[i].exp2=0;
    }
    size_t pivot=0;
    const char *why=NULL;
    int ok=verify_exact_rational_ldlt_pd((size_t)n,m,&pivot,&why);
    for (int i=0;i<n*n;i++) dy_free(&m[i]);
    return ok;
}

/* R_j/(j+1) is the projected S^3 kernel. Multiply the recurrence by
   (j+1) to use integral polynomials. The l1 norm of R_j is at most
   5^j by the recurrence, including all partial sums in this expansion. */
typedef int64_t SpBasis[SP_CUBE];
/* Legacy O(4) rows use R_j with diagonal j+1. The two higher
   dimensions use normalized projected kernels scaled by SP_UNIT.
   Each output coefficient receives at most two linear and four
   quadratic terms. Guard the partial sums before multiplication. */
static int sp_projected_basis(SpBasis *r,int ambient) {
    if(ambient<5 || ambient>7)return 0;
    r[0][0]=ambient==5?1:SP_UNIT;
    for (int j=1;j<=SP_DEG;j++){
        int left=ambient==5?2:2*j+ambient-5;
        int right=ambient==5?1:j-1;
        int div=ambient==5?1:j+ambient-4;
        for (int i=0;i<j;i++) for (int l=0;l<j;l++) for (int h=0;h<j;h++) {
            int u=sp_index(i,l,h);
            int64_t x=left*r[j-1][u];
            r[j][u+1]+=x;
            r[j][sp_index(i+1,l+1,h)]-=x;
            if (j>=2 && i+2<=j && l+2<=j) {
                int64_t y=right*r[j-2][u];
                r[j][u]-=y;
                r[j][sp_index(i+2,l,h)]+=y;
                r[j][sp_index(i,l+2,h)]+=y;
                r[j][sp_index(i+2,l+2,h)]-=y;
            }
        }
        if(ambient>5)for(int i=0;i<SP_CUBE;i++){
            if(r[j][i]%div)return 0;
            r[j][i]/=div;
            if(r[j][i]<-INT64_MAX/128 || r[j][i]>INT64_MAX/128)return 0;
        }
    }
    return 1;
}
static void sp_basis(SpBasis *r){(void)sp_projected_basis(r,5);}

static int sp_poles(SpKernel *k,const int64_t **p,SpBasis *r) {
    for (int a=0;a<2;a++) for (int j=0;j<SP_N;j++) {
        int m=SP_N-j, n=2*m, q=j<4 ? 37 : 31+2*j;
        int64_t block[26*26];
        if (!sp_matrix(p,n,block,1)) return 0;
        int64_t scale=(INT64_C(360360)/(j+1))<<(67-q);
        for (int x=0;x<n;x++) for (int y=0;y<n;y++) {
            BigInt coeff=bi_zero();
            sp_term(&coeff,block[x*n+y],scale);
            BigInt *dst=k->k[a][x/m][y/m].c+sp_index(x%m,y%m,0);
            for (int i=0;i<=j;i++) for (int l=0;l<=j;l++) for (int h=0;h<=j;h++) {
                int t=sp_index(i,l,h);
                if (r[j][t]) sp_add(dst+t,&coeff,r[j][t]);
            }
            bi_free(&coeff);
        }
    }
    return 1;
}

/* Normalized zonals on S^(d-1), scaled by SP_UNIT.
   The absolute coefficient sum grows by at most 3 per step.
   40 * SP_UNIT * 3^12 fits in signed 64 bits. */
static int sp_zonals_dim(int64_t z[SP_N][SP_N],int d) {
    if(d<5 || d>7)return 0;
    z[0][0]=z[1][1]=SP_UNIT;
    for (int j=1;j<SP_DEG;j++) for (int i=0;i<=j+1;i++) {
        int64_t v=(i ? (2*j+d-2)*z[j][i-1] : 0)-j*z[j-1][i];
        if (v%(j+d-2)) return 0;
        z[j+1][i]=v/(j+d-2);
    }
    return 1;
}
static int sp_zonals(int64_t z[SP_N][SP_N]) {return sp_zonals_dim(z,5);}
static int sp_build(SpKernel *k,const int64_t data[3491],const int nu[2]) {
    const int64_t *p=data;
    SpBasis *r=xcalloc(SP_N,sizeof *r);
    sp_basis(r);
    int ok=sp_poles(k,&p,r);
    free(r);
    if (!ok) return 0;
    int64_t z[SP_N][SP_N]={{0}}, mat[4];
    if(!sp_zonals(z))return 0;
    for (int j=2;j<=SP_DEG;j+=2) {
        if (!sp_matrix(&p,2,mat,1)) return 0;
        for (int b=0;b<2;b++) for (int c=0;c<2;c++)
            for (int i=0;i<=j;i++) sp_term(&k->f[b][c][i],mat[2*b+c],z[j][i]);
    }
    for (int j=1;j<=SP_DEG;j+=2) {
        int64_t v=*p++;
        if (v<0) return 0;
        for (int i=0;i<=j;i++) sp_term(&k->f[1][1][i],v,z[j][i]);
    }
    /* Free F0, GP and GU. Subtract the full ordered sums once. */
    for (int a=-1;a<2;a++) {
        sp_matrix(&p,2,mat,0);
        for (int b=0;b<2;b++) for (int c=0;c<2;c++) {
            BigInt *dest=a<0 ? &k->f[b][c][0] : &k->k[a][b][c].c[0];
            sp_term(dest,mat[2*b+c],SP_UNIT);
            int count=(a<0 ? 1 : nu[a])*nu[b]*nu[c];
            sp_term(&k->constant,mat[2*b+c],-SP_UNIT*count);
        }
    }
    /* Restore the all-equal terms. */
    for (int a=0;a<2;a++) {
        for (int j=0;j<SP_U;j++) sp_add(&k->constant,&k->f[a][a][j],nu[a]);
        for (int j=0;j<SP_CUBE;j++) sp_add(&k->constant,&k->k[a][a][a].c[j],nu[a]);
    }
    return p==data+3491;
}

/* Add the ordered coincidence patterns for (x,y) and (y,x). */
static void sp_pair(const SpKernel *k,int a,int b,BigInt *out) {
    for (int pass=0;pass<2;pass++) {
        for (int d=0;d<SP_U;d++) sp_add(out+d,&k->f[a][b][d],1);
        for (int i=0;i<SP_N;i++) for (int l=0;l<SP_N;l++) for (int h=0;h<SP_N;h++) {
            int t=sp_index(i,l,h);
            sp_add(out+i+l,&k->k[a][b][b].c[t],1); /* (s,s,1) */
            sp_add(out+l+h,&k->k[a][a][b].c[t],1); /* (1,s,s) */
            sp_add(out+i+h,&k->k[a][b][a].c[t],1); /* (s,1,s) */
        }
        int tmp=a; a=b; b=tmp;
    }
}

/* Symmetric F and G make swapping the two non-poles immaterial. */
static void sp_triple(const SpKernel *k,int a,int b,int c,BigInt *out) {
    for (int i=0;i<SP_N;i++) for (int l=0;l<SP_N;l++) for (int h=0;h<SP_N;h++) {
        int t=sp_index(i,l,h);
        sp_add(out+t,&k->k[a][b][c].c[t],2);
        sp_add(out+sp_index(i,h,l),&k->k[b][a][c].c[t],2);
        sp_add(out+sp_index(h,i,l),&k->k[c][a][b].c[t],2);
    }
}

/* Root Bernstein conversion on s = (a + (1-a)x)/2, a=-1 or -2.
   Each axis contributes a common positive factor 2^n * L_n, with
   L_n = lcm { binom(n,i) }. The first transform has entries bounded
   by 5^24, the second by L_n. All accumulation uses exact integers. */
typedef struct { int64_t shift[SP_U][SP_U], bern[SP_U][SP_U]; } SpTransform;
static int sp_transform(SpTransform *m,int n,int a,int64_t L) {
    uint64_t *bin=build_binom((size_t)n);
    int64_t w=1;
    for (int j=0;j<=n;j++,w*=1-a) {
        int64_t den=(int64_t)bin[n*(n+1)+j];
        if (L%den) { free(bin); return 0; }
        int64_t v=1;
        for (int i=j;i<=n;i++,v*=a) {
            int64_t b=(int64_t)bin[i*(n+1)+j];
            m->shift[j][i]=b*v*w*(INT64_C(1)<<(n-i));
            m->bern[i][j]=b*(L/den);
        }
    }
    free(bin);
    return 1;
}
static void sp_line(BigInt *p,int stride,int n,const SpTransform *m) {
    BigInt t[SP_U]={{0}};
    for (int i=0;i<=n;i++) {
        for (int j=0;j<=i;j++) sp_add(&t[j],p+i*stride,m->shift[j][i]);
        bi_free(p+i*stride);
    }
    for (int i=0;i<=n;i++)
        for (int j=0;j<=i;j++) sp_add(p+i*stride,&t[j],m->bern[i][j]);
    sp_clear(t,n+1);
}

/* Round UP the polynomial at scale 2^26 and subtract from the allowed
   2^-16. The sign test subsequently works with LOWER bounds only.
   Reject roots outside the range in which any pairwise sum fits. */
static int sp_lower(const BigInt *v,int n,int axes,uint64_t L,int64_t *out) {
    bool sticky=false;
    BigInt t=bi_shr_sticky(v,(size_t)(67+n*axes-26),&sticky);
    for (int i=0;i<=axes;i++) {
        uint64_t rem;
        BigInt q=bi_div_rem_u64(&t,i ? L : UINT64_C(360360),&rem);
        if (rem) sticky=true;
        bi_free(&t);
        t=q;
    }
    if (t.len>2) { bi_free(&t); return 0; }
    uint64_t u=t.len ? t.d[0] : 0;
    if (t.len==2) u+=(uint64_t)t.d[1]<<32;
    bi_free(&t);
    if (u>(uint64_t)(INT64_MAX/2-1025)) return 0;
    *out=1024+(v->sign<0 ? (int64_t)u : -(int64_t)u-(int64_t)sticky);
    return 1;
}
static int sp_root(BigInt *poly,int axes,const int lo[3],int64_t *out) {
    int n=axes==1 ? 24 : SP_DEG;
    int size=axes==1 ? SP_U : SP_CUBE;
    int64_t L=axes==1 ? INT64_C(1070845776) : INT64_C(27720);
    for (int a=axes-1,stride=1;a>=0;a--,stride*=n+1) {
        SpTransform m;
        if (!sp_transform(&m,n,lo[a],L)) return 0;
        for (int start=0;start<size;start+=stride*(n+1))
            for (int i=0;i<stride;i++) sp_line(poly+start+i,stride,n,&m);
    }
    for (int i=0;i<size;i++) if (!sp_lower(poly+i,n,axes,(uint64_t)L,out+i)) return 0;
    return 1;
}

typedef struct { int lo[3],hi[3]; } SpBox;
typedef struct {
    int nodes,positive,outside,multiplier,depth,cut,cyclic;
    int64_t *scratch;
    int64_t *trial;
    const SpBox *domain;
} SpTree;

/* All midpoints through depth 33 (eleven splits per axis) are multiples
   of 1/SP_GRID. The controls of x and x^2 have respective denominators
   12*SP_GRID and 132*SP_GRID^2 after degree elevation to 12. */
typedef struct { int64_t x[SP_N],square[SP_N]; } SpAxis;
static void sp_axis(SpAxis *p,int64_t a,int64_t b) {
    int64_t w=b-a;
    for (int i=0;i<SP_N;i++) {
        p->x[i]=12*a+i*w;
        p->square[i]=132*a*a+22*i*a*w+i*(i-1)*w*w;
    }
}
/* Determinant control scaled by 19008*SP_GRID^3, magnitude <= 6 times
   that scale by the Bernstein product rule. */
static int64_t sp_delta(const SpAxis p[3],int i,int j,int h) {
    return INT64_C(19008)*SP_GRID*SP_GRID*SP_GRID+22*p[0].x[i]*p[1].x[j]*p[2].x[h]
        -144*SP_GRID*(p[0].square[i]+p[1].square[j]+p[2].square[h]);
}
static int sp_greater(uint64_t a,uint64_t b,uint64_t c,uint64_t d) {
    uint64_t l1,h1,l2,h2;
    u64_mul_wide(a,d,&l1,&h1);
    u64_mul_wide(c,b,&l2,&h2);
    return h1>h2 || (h1==h2 && l1>l2);
}

/* Seek lambda>=0 with q[i] >= lambda * delta[i] coefficientwise.
   The least possible lambda is the maximum lower ratio. Check it
   against every upper ratio with exact wide products. */
static int sp_leaf(SpTree *tree,const SpBox *box,const int64_t *q,int size) {
    int first=0;
    while (first<size && q[first]>=0) first++;
    if (first==size) { tree->positive++; return 1; }
    if (size!=SP_CUBE) return 0;
    SpAxis p[3];
    for (int a=0;a<3;a++) sp_axis(p+a,box->lo[a],box->hi[a]);
    uint64_t num=0,den=1;
    for (int t=first;t<SP_CUBE;t++) if (q[t]<0) {
        int64_t d=sp_delta(p,t/169,(t/13)%13,t%13);
        if (d>=0) return 0;
        if (sp_greater((uint64_t)-q[t],(uint64_t)-d,num,den)) {
            num=(uint64_t)-q[t];
            den=(uint64_t)-d;
        }
    }
    int outside=1;
    for (int i=0;i<SP_N;i++) for (int j=0;j<SP_N;j++) for (int h=0;h<SP_N;h++) {
        int64_t d=sp_delta(p,i,j,h);
        if (d>=0) outside=0;
        if (d>0 && sp_greater(num,den,(uint64_t)q[sp_index(i,j,h)],(uint64_t)d)) return 0;
    }
    if (outside) tree->outside++;
    else tree->multiplier++;
    return 1;
}

static void sp_halves(const int64_t *q,int64_t *left,int64_t *right,int n,int step) {
    int64_t v[SP_U];
    for (int i=0;i<=n;i++) v[i]=q[i*step];
    left[0]=v[0];
    right[n*step]=v[n];
    for (int r=1;r<=n;r++) {
        for (int i=0;i<=n-r;i++) {
            int64_t x=v[i]+v[i+1];
            v[i]=x/2-(x%2<0); /* floor, including odd negative sums */
        }
        left[r*step]=v[0];
        right[(n-r)*step]=v[n-r];
    }
}

/* Optionally prove q + sum max(0,z_j) >= 0. For each entire box
   select a subset of z_j. The same subset must pass at every control.
   The link input guarantees all four arrays have magnitude < 2^60. */
static int sp_link_leaf(SpTree *tree,const SpBox *box,const int64_t *q,int depth){
    int pick=0;
    for(int j=0;j<3;j++)if(q[(j+1)*SP_CUBE+SP_CUBE/2]>0)pick|=1<<j;
    for(int step=0;step<8;step++){
        int mask=step^pick;
        if(!mask)continue;
        if(step && depth<24)continue;
        int64_t *v=tree->trial;
        for(int i=0;i<SP_CUBE;i++){
            int64_t z=q[i];
            for(int j=0;j<3;j++)if(mask&(1<<j))z+=q[(j+1)*SP_CUBE+i];
            v[i]=z;
        }
        if(sp_leaf(tree,box,v,SP_CUBE))return 1;
    }
    return 0;
}
static int sp_cover(SpTree *tree,SpBox box,const int64_t *q,int size,int depth) {
    if (++tree->nodes>100000) return 0;
    if (depth>tree->depth) tree->depth=depth;
    /* Closed dyadic cells on the retained side contain the shared
       boundary. A domain always has positive width on all three axes. */
    if(tree->domain && size==SP_CUBE)for(int i=0;i<3;i++){
        if(box.hi[i]<=tree->domain->lo[i] || box.lo[i]>=tree->domain->hi[i]){
            ++tree->outside;return 1;
        }
    }
    /* In the pointed component proof both products at the pole
       exceed cut/SP_GRID. All other domains leave cut at zero. */
    if(tree->cut && size==SP_CUBE &&
       (box.hi[0]<=tree->cut || box.hi[1]<=tree->cut)){
        ++tree->outside;return 1;
    }
    /* A mixed triangle need not allow cyclic permutation. Use this
       symmetry only when the calling theorem supplies it explicitly. */
    if(tree->cyclic && (box.lo[0]>box.hi[1] || box.lo[0]>box.hi[2])){
        ++tree->outside;return 1;
    }
    if (sp_leaf(tree,&box,q,size)) return 1;
    if (tree->trial && sp_link_leaf(tree,&box,q,depth)) return 1;
    if (depth>=SP_DEPTH) return 0;
    int axis=size==SP_CUBE ? depth%3 : 0;
    int step=size==SP_CUBE ? (axis==0 ? 169 : axis==1 ? 13 : 1) : 1;
    int n=size==SP_CUBE ? SP_DEG : 24;
    int block=tree->trial?4*size:size;
    int64_t *l=tree->scratch+(2*depth+1)*block, *r=l+block;
    for (int b=0;b<block;b+=(n+1)*step)
        for (int i=0;i<step;i++) sp_halves(q+b+i,l+b+i,r+b+i,n,step);
    SpBox other=box;
    if (size==SP_CUBE) {
        int sum=box.lo[axis]+box.hi[axis];
        if (sum%2) return 0;
        box.hi[axis]=sum/2;
        other.lo[axis]=sum/2;
    }
    return sp_cover(tree,box,l,size,depth+1) && sp_cover(tree,other,r,size,depth+1);
}

static int sp_restricted(BigInt *poly,int axes,const int lo[3],const char *name,int verbose,int cut) {
    int size=axes==1 ? SP_U : SP_CUBE;
    SpTree t={0};t.cut=cut;
    SpBox box={{0},{0}};
    for (int i=0;i<axes;i++) { box.lo[i]=(SP_GRID/2)*lo[i]; box.hi[i]=SP_GRID/2; }
    t.scratch=xmalloc((size_t)(2*SP_DEPTH+1)*size*sizeof *t.scratch);
    int ok=sp_root(poly,axes,lo,t.scratch) && sp_cover(&t,box,t.scratch,size,0) &&
           t.nodes==2*(t.positive+t.outside+t.multiplier)-1;
    if (verbose)
        printf("SIX43 domain=%s nodes=%d direct=%d outside=%d multiplier=%d depth=%d ok=%d\n",
               name,t.nodes,t.positive,t.outside,t.multiplier,t.depth,ok);
    free(t.scratch);
    sp_clear(poly,size);
    return ok;
}

static int sp_check(BigInt *poly,int axes,const int lo[3],const char *name,int verbose) {
    return sp_restricted(poly,axes,lo,name,verbose,0);
}

/* At N=43 the 6 chosen pair terms are exceptional. There are 897
   other pairs and 12341 unordered triples, including the two slices. */
static int sp_count(const SpKernel *k,const BigInt pp[SP_U],int n,int verbose) {
    BigInt sum=bi_clone(&k->constant);
    for (int i=0;i<SP_U;i++) sp_add(&sum,pp+i,(i%2 ? -6 : 6));
    int ordinary=n*(n-1)/2-6+n*(n-1)*(n-2)/6;
    int64_t allowance=(int64_t)ordinary<<37; /* 2^53 * ordinary * 2^-16 */
    if (verbose) {
        uint64_t rem;
        BigInt u=bi_div_rem_u64(&sum,SP_UNIT,&rem);
        if (rem || u.len>2 || !bi_is_neg(&u)) {
            bi_free(&u); bi_free(&sum);
            return 0;
        }
        uint64_t mag=u.d[0];
        if (u.len==2) mag+=(uint64_t)u.d[1]<<32;
        printf("SIX43 count=-%" PRIu64 " allowance=%" PRId64 " denominator=2^53\n",mag,allowance);
        bi_free(&u);
    }
    sp_term(&sum,allowance,SP_UNIT);
    int ok=bi_is_neg(&sum);
    bi_free(&sum);
    return ok;
}

enum { SP_PASS, SP_BLOCK_FAIL, SP_COUNT_FAIL, SP_DOMAIN_FAIL };
static int sp_replay(const int64_t data[3491],int m,int verbose) {
    const int nu[2]={12,m};
    SpKernel *k=xcalloc(1,sizeof *k);
    int rc=SP_BLOCK_FAIL;
    if (!sp_build(k,data,nu)) goto done;
    if (verbose) puts("SIX43 positive_definite=32 nonnegative_odd=6");
    for (int a=0;a<2;a++) for (int b=a;b<2;b++) {
        BigInt pair[SP_U]={{0}};
        sp_pair(k,a,b,pair);
        if (!a && !b && !sp_count(k,pair,12+m,verbose)) {
            sp_clear(pair,SP_U);
            rc=SP_COUNT_FAIL;
            goto done;
        }
        const int lo[3]={a && b ? -2 : -1,0,0};
        rc=SP_DOMAIN_FAIL;
        if (!sp_check(pair,1,lo,a ? "UU" : b ? "PU" : "PP",verbose)) goto done;
    }
    for (int t=0;t<4;t++) {
        const char *names[4]={"PPP","PPU","PUU","UUU"};
        int a=t==3,b=t>=2,c=t>=1;
        const int lo[3]={a && b ? -2 : -1,a && c ? -2 : -1,b && c ? -2 : -1};
        SpPoly phi={0};
        sp_triple(k,a,b,c,phi.c);
        if (t<2) {
            /* First two points are a chosen antipodal pair: (-1,s,-s).
               UU antipodes already belong to the closed triple boxes. */
            BigInt slice[SP_U]={{0}};
            for (int i=0;i<SP_N;i++) for (int l=0;l<SP_N;l++) for (int h=0;h<SP_N;h++)
                sp_add(slice+l+h,phi.c+sp_index(i,l,h),(i+h)%2 ? -1 : 1);
            if (!sp_check(slice,1,lo,t ? "PPU-anti" : "PPP-anti",verbose)) {
                sp_clear(phi.c,SP_CUBE);
                goto done;
            }
        }
        if (!sp_check(phi.c,3,lo,names[t],verbose)) goto done;
    }
    rc=SP_PASS;
done:
    sp_free(k);
    return rc;
}

/* Entry point for linking as a separate C translation unit. */
int cnc_d5_six_pairs(void) {
    int rc=sp_replay(sp_data,31,1);
    if (rc!=SP_PASS) {
        fprintf(stderr,"SIX43 replay rejected stage=%d\n",rc);
        return 0;
    }
    puts("RESULT43 six_pairs=EXCLUDED n=43 max_pairs=5");
    return !fflush(stdout) && !ferror(stdout);
}

#ifndef CNC_D5_SIX_PAIRS_LIBRARY
static int sp_controls(void) {
    int64_t bad[3491];
    memcpy(bad,sp_data,sizeof bad);
    bad[0]=-1;
    int pd=sp_replay(bad,31,0)==SP_BLOCK_FAIL;
    int n40=sp_replay(sp_data,28,0)==SP_COUNT_FAIL;
    memcpy(bad,sp_data,sizeof bad);
    /* Raising G_U[U,U] improves the count and violates a sign bound. */
    bad[3490]+=INT64_C(1)<<48;
    int signs=sp_replay(bad,31,0)==SP_DOMAIN_FAIL;
    printf("SIX43 controls indefinite=%d N40=%d shifted_GU=%d\n",pd,n40,signs);
    return pd && n40 && signs && !fflush(stdout) && !ferror(stdout);
}
int main(int argc,char **argv) {
    if (argc==2 && !strcmp(argv[1],"--controls")) return !sp_controls();
    if (argc!=1) { fputs("usage: verify-d5-six-pairs [--controls]\n",stderr); return 2; }
    return !cnc_d5_six_pairs();
}
#endif
