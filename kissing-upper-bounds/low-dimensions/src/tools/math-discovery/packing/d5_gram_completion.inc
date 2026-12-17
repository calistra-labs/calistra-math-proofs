#include "../../../libs/cnc-conic/include/cnc/conic/packing/Dim5GramCompletion.h"

typedef int (*D5GFixed)(int,const int64_t *,int *);
static D5GFixed g_fixed;
void d5g_set_fixed_check(D5GFixed fn) { g_fixed=fn; }
static const char *const g_reason[]={
    "open","bound","triangle","star","trace","energy","pivot","sign","rank","invalid"
};
static int g_decide(const D5GBox *b,int *rank) {
    if(!d5g_valid(b) || !g_fixed) return -1;
    int64_t a[D5G_MAX*D5G_MAX];
    const int n=b->n;
    int strict_fail=0;
    for(int i=0;i<n;++i) {
        a[i*n+i]=D5G_UNIT;
        for(int j=0;j<i;++j) {
            const D5QRange t=b->pair[d5g_index(i,j)];
            if(t.lo!=t.hi) return -1;
            if(((b->deep[i]>>j)&1) && t.lo>=-D5G_UNIT/2) strict_fail=1;
            a[i*n+j]=a[j*n+i]=t.lo;
        }
    }
    int result=g_fixed(n,a,rank);
    return result<0?result:(result && !strict_fail);
}
static int g_read(FILE *f,D5GBox *b) {
    int64_t n,p,count;
    if(!cp_magic(f,"D5GB1") || !number(f,1,41,&n) || !number(f,0,20,&p) ||
       !d5g_init(b,(int)n,(int)p,0) || !number(f,0,n*(n-1)/2,&count)) return 0;
    int last=-1;
    for(int k=0;k<count;++k) {
        int64_t i,j,l,h,deep;
        if(!number(f,1,n-1,&i) || !number(f,0,i-1,&j) ||
           !number(f,-D5G_UNIT,D5G_UNIT/2,&l) || !number(f,l,D5G_UNIT/2,&h) ||
           !number(f,0,1,&deep)) return 0;
        int idx=d5g_index((int)i,(int)j);
        if(idx<=last || (deep && !d5g_mark(b,(int)i,(int)j))) return 0;
        last=idx;
        b->pair[idx]=(D5QRange){(int)l,(int)h};
    }
    return cp_end(f) && d5g_valid(b);
}
static int g_fixed_test(D5GBox *b,int want,int want_rank) {
    if(g_fixed) {
        int rank=-1;
        const int verdict=g_decide(b,&rank);
        if(verdict!=want || (want_rank>=0 && rank!=want_rank)) {
            fprintf(stderr,"Gram exact control n=%d rank=%d expected=%d result=%d expected=%d\n",
                    b->n,rank,want_rank,verdict,want);
            return 0;
        }
    }
    D5GWitness w;
    const int cut=d5g_contract(b,&w);
    return cut!=D5G_INVALID && (want?cut==D5G_OPEN:cut!=D5G_OPEN);
}
static int g_controls(void) {
    const int u=D5G_UNIT;
    D5GBox b;
    D5GWitness w;
    /* All 780 off-diagonal products of the 40 roots, including antipodes. */
    int x[40][5]={{0}},n=0;
    for(int i=0;i<5;++i) for(int j=0;j<i;++j)
        for(int a=-1;a<=1;a+=2) for(int c=-1;c<=1;c+=2) {
            x[n][i]=a; x[n][j]=c; ++n;
        }
    if(n!=40 || !d5g_init(&b,n,0,0)) return 0;
    for(int i=1;i<n;++i) for(int j=0;j<i;++j) {
        int t=0;
        for(int k=0;k<5;++k) t+=x[i][k]*x[j][k]*(u/2);
        b.pair[d5g_index(i,j)]=(D5QRange){t,t};
    }
    D5GBox orig=b;
    if(!g_fixed_test(&b,1,5)) return 0;
    b=orig;
    for(int j=0;j<25;++j) b.pair[d5g_index(39,j)]=(D5QRange){-u,u/2};
    if(d5g_contract(&b,&w)!=D5G_OPEN) return 0;
    for(int j=0;j<25;++j) {
        int k=d5g_index(39,j),t=orig.pair[k].lo;
        if(t<b.pair[k].lo || t>b.pair[k].hi) return 0;
    }
    /* The eight signed coordinate axes in the four-dimensional
       equator, lifted to depth 1/sqrt(2), attain the quadratic bound. */
    {
        D5GBox star;
        int a=(int)d5b_sqrt_floor(d5b_square(u)/2);
        if(d5g_projected_star(8,a) || !d5g_projected_star(9,a) ||
           !d5g_init(&star,9,0,1))return 0;
        for(int i=1;i<=8;++i) {
            if(!d5g_mark(&star,0,i))return 0;
            star.pair[d5g_index(i,0)]=(D5QRange){-a-1,-a};
            for(int j=1;j<i;++j) {
                int t=(i-1)/2==(j-1)/2?0:u/2;
                star.pair[d5g_index(i,j)]=(D5QRange){t,t};
            }
        }
        if(d5g_contract(&star,&w)!=D5G_OPEN)return 0;
    }
    for(int k=0;k<40;++k) {
        b=orig;
        for(int i=1;i<40;++i) for(int j=0;j<i;++j) {
            int a=(17*i+k)%40,c=(17*j+k)%40,idx=d5g_index(i,j);
            int value=orig.pair[d5g_index(a,c)].lo;
            if(value< -u/2 && !d5g_mark(&b,i,j))return 0;
            else if(value>=-u/2)b.pair[idx].lo=-u/2;
            if((idx+7*k)%11>=k%9)b.pair[idx]=(D5QRange){value,value};
            else b.pair[idx].hi=value< -u/2?-u/2:u/2;
        }
        if(d5g_contract(&b,&w)!=D5G_OPEN)return 0;
        for(int i=1;i<40;++i) for(int j=0;j<i;++j) {
            int t=orig.pair[d5g_index((17*i+k)%40,(17*j+k)%40)].lo;
            D5QRange r=b.pair[d5g_index(i,j)];
            if(r.lo>t || r.hi<t)return 0;
        }
    }
    b=orig;
    b.pair[0]=(D5QRange){-u/4,-u/4};
    if(!g_fixed_test(&b,0,-1)) return 0;
    d5g_init(&b,6,0,1);
    memset(b.pair,0,15*sizeof b.pair[0]);
    if(!g_fixed_test(&b,0,6)) return 0;
    d5g_init(&b,3,0,0);
    for(int k=0;k<3;++k) b.pair[k]=(D5QRange){-3*u/4,-3*u/4};
    if(!g_fixed_test(&b,0,3)) return 0;
    d5g_init(&b,3,0,0);
    for(int k=0;k<3;++k) b.pair[k]=(D5QRange){-u/2,-u/2};
    if(!g_fixed_test(&b,1,2)) return 0;
    d5g_init(&b,41,0,0);
    if(d5g_contract(&b,&w)!=D5G_OPEN) return 0;
    if(!d5g_mark(&b,0,1) || !d5g_mark(&b,1,2) || !d5g_mark(&b,0,2) ||
        d5g_contract(&b,&w)!=D5G_TRIANGLE) return 0;
    d5g_init(&b,22,0,1);
    if(!d5g_weight_cut(&b)) return 0;
    d5g_init(&b,7,0,0);
    for(int i=0;i<4;++i) for(int j=i+1;j<7;++j)
        b.pair[d5g_index(i,j)]=(D5QRange){0,0};
    /* Four orthogonal poles force the three remaining rows onto one
       line. An odd cycle of required negative products is impossible. */
    orig=b;
    int r=d5g_contract(&b,&w);
    if(r!=D5G_SIGN) { fprintf(stderr,"Parity control returned %s\n",g_reason[r]); return 0; }
    b=orig;
    if(!d5g_mark(&b,4,5) || !d5g_mark(&b,5,6)) return 0;
    r=d5g_contract(&b,&w);
    if(r!=D5G_RANK) { fprintf(stderr,"Two-edge control returned %s\n",g_reason[r]); return 0; }
    d5g_init(&b,7,0,0);
    if(!d5g_mark(&b,0,1)) return 0;
    b.pair[0].lo=-u/2;
    if(d5g_contract(&b,&w)!=D5G_BOUND) return 0;
    printf("GRAM controls passed. D5(40), 40 masked permutations, lifted orthoplex, masked rows, singular rank 2, indefinite rank 3, rank 6, parity, unrestricted root, strict edges. exact_backend=%s\n",g_fixed?"ExactLinAlg":"interval-only");
    return 1;
}

/* Compact graph descriptions in census order. Expand a description only
   while verifying it. The census keeps authority over topology coverage. */
enum { G_MAX_FAMILIES=400000 };
typedef struct {
    unsigned char cut,external,hub,p,used,n[3],len[42],cycles[8],nc;
} GFamily;
enum { G_TRIALS=5 };
typedef struct {
    int lost,weak[6],strong[6],direct,budget,pale;
} GMatching;
static GMatching g_match[D5M_COUNT][G_TRIALS];
/* Proposed by threshold search. Reprove each value on its complete
   continuous star domain using the same Schur box verifier as D5m. */
static const int g_star_trials[G_TRIALS*D5M_COUNT][7]={
    {85839,98803,113671,129150,101733,110937,123534},
    {86522,98803,113671,129150,101733,109277,120543},
    {88378,81591,108788,129028,101733,107226,116454},
    {91406,59032,78710,98388,101733,105761,112792},
    {95116,37792,50390,62927,101733,104979,109802},
    {87500,100195,114940,130431,102026,112304,124938},
    {88085,100195,114940,130431,102026,110643,121947},
    {89843,82470,109960,130309,102026,108495,117797},
    {92577,59398,79198,98998,102026,106933,114013},
    {95897,37938,50585,63171,102026,105761,110656},
    {95995,107592,121875,137267,107152,119531,132262},
    {96288,107592,121875,137267,106786,117968,129455},
    {97167,87084,116112,137023,106200,115527,125000},
    {98534,61449,81933,102416,105687,112987,120299},
    {100000,38817,51757,64697,105175,110253,115417},
    {91112,103344,117870,133300,102832,115331,127990},
    {91503,103344,117870,133300,102832,113768,125122},
    {92968,84375,112500,133117,102832,111522,120848},
    {95116,60277,80370,100402,102832,109472,116637},
    {97656,38304,51073,63842,102832,107714,112670}
};
static int g_star_replay(const int *prefix,int d,int hi,int strong,int goal) {
    int lo[5],up[5];
    for(int i=0;i<d;++i) { lo[i]=d5f_scale/2; up[i]=hi; }
    if(strong) { lo[d-1]=strong; up[d-1]=d5f_scale; }
    unsigned long long nodes=0;
    return goal>0 && goal<=d*d5f_scale &&
           d5n43_deg_box(d,goal,lo,up,0,&nodes,prefix,0);
}
static const int g_threshold[G_TRIALS]={87500,90000,93000,95500,97500};
static int g_matching_tables(void) {
    int z[42]={0};
    D5fPair3Ctx ctx={0};
    int *prefix=(int *)calloc(d5f_scale+1,sizeof *prefix);
    if(!prefix)return 0;
    int ok=d5p3_init(&ctx,z);
    for(int k=0;ok && k<D5M_COUNT;++k) {
        int budget=0;
        if(!d5m_prefix(&ctx,k,prefix,&budget)) { ok=0;break; }
        for(int j=0;j<G_TRIALS;++j) {
            GMatching *m=&g_match[k][j];
            int T=g_threshold[j];
            int64_t scale=D5P3_E/d5f_scale;
            int b=(int)d5f_ce(d5p3_mate_up(scale*T),scale);
            if(b>=T || 4LL*T*T<=3LL*d5f_scale*d5f_scale) { ok=0;break; }
            m->budget=budget;
            const int *trial=g_star_trials[G_TRIALS*k+j];
            m->lost=trial[0];
            m->pale=prefix[T];
            if(!g_star_replay(prefix,2,T,0,trial[0])) { ok=0;break; }
            m->direct=prefix[b];
            for(int d=3;d<=5;++d) {
                m->weak[d]=trial[d-2];
                m->strong[d]=trial[d+1];
                if(!g_star_replay(prefix,d,b,0,m->weak[d]) ||
                   !g_star_replay(prefix,d,b,T,m->strong[d])) { ok=0;break; }
            }
            if(!ok)break;
            printf("GRAM matching kernel=%d T=%d mate=%d ordinary=%d uncovered=%d,%d,%d covered=%d,%d,%d\n",
               k+1,T,b,m->lost,m->weak[3],m->weak[4],m->weak[5],
               m->strong[3],m->strong[4],m->strong[5]);
        }
    }
    d5p3_free(&ctx);
    free(prefix);
    return ok;
}
/* The normalized degree-ten kernels have unit diagonal and nonpositive
   compatible entries. Charge the upper bound on each positive edge twice:
   R^2 per ordinary endpoint, R(2r-R) per hub endpoint of weight r.
   Only a direct link needs a correction, 2(R-r0)(R-r1) times its cap. */
static int g_charge(int h,int used,int left,int ordinary_cap,int saving,
                    int64_t a,int64_t b,int edge_cap) {
    const int64_t R=64,S=d5f_scale;
    const int64_t ordinary=R*R*((used-h)*(S+ordinary_cap)-saving);
    if((int64_t)used*S<=left || (used-h)*S/2+(h+1)*S<=left)return 0;
    for(int i=32;i<=64;i+=2)for(int j=h==2?32:0;j<=(h==2?64:0);j+=2) {
        int64_t w=(used-h)*R+i+j;
        int64_t cost=ordinary+(i*i+j*j)*S+R*(2*i-R)*a;
        if(h==2)cost+=R*(2*j-R)*b;
        cost+=2*(R-i)*(R-j)*edge_cap;
        if(w*w*S*S>left*cost)return 1;
    }
    return 0;
}
static int g_load_bound(const D5fHubGraph *g,int used,const D5fTail *s,int matching) {
    const int h=g->hubs,t=g->n[2],d[2]={2*g->n[0]+t,2*g->n[1]+t};
    const int edge=t && g->L[2][0]==1;
    if(matching && (!(used&1) || s->nc<2))return 0;
    for(int k=0;k<D5M_COUNT;++k) {
        const D5mBounds *m=&g->tails->match[k];
        const int left=m->budget-d5m_tail_credit(m,s);
        int64_t cap[2]={0,0};
        for(int i=0;i<h;++i) {
            int a=d[i]<5?d[i]:5;
            cap[i]=d5f_ce((int64_t)d[i]*m->star[a],a);
        }
        if(!matching) {
            if(g_charge(h,used,left,m->star[2],0,cap[0],cap[1],edge*d5f_scale))return k+1;
            continue;
        }
        /* An odd core has an odd number of uncovered vertices.
           Split on >=2, 1 or 0 uncovered ordinary vertices. In the
           last two cases determine the possible uncovered hubs. */
        for(int j=0;j<G_TRIALS;++j) {
            const GMatching *v=&g_match[k][j];
            int save=m->star[2]-v->lost;
            if(m->budget!=v->budget || save<=0 ||
               !g_charge(h,used,left,m->star[2],2*save,cap[0],cap[1],edge*d5f_scale))continue;
            int64_t weak[2]={0},strong[2]={0};
            for(int i=0;i<h;++i) {
                const int a=d[i]<5?d[i]:5;
                const int64_t low=v->weak[a];
                weak[i]=d5f_mn(cap[i],d5f_ce(low*d[i],a));
                /* Of all a-subsets, fraction a/d contain the unique
                   strong edge at a covered vertex. Average the caps. */
                strong[i]=d5f_mn(cap[i],v->strong[a]+d5f_ce(low*(d[i]-a),a));
            }
            /* Exactly one uncovered ordinary vertex. If no hub is
               uncovered, its two neighbors both have strong mates. */
            int save1=(int)d5f_mx(save,m->star[2]-2*v->direct);
            if(!g_charge(h,used,left,m->star[2],save1,strong[0],strong[1],edge*d5f_scale))continue;
            if(h==2 && !g_charge(h,used,left,m->star[2],save,cap[0],cap[1],edge*v->pale))continue;
            /* Zero uncovered ordinary vertices implies one uncovered
               hub. The edge between hubs, when present, is weak. */
            if(!g_charge(h,used,left,m->star[2],0,weak[0],strong[1],edge*v->direct))continue;
            if(h==2 && !g_charge(h,used,left,m->star[2],0,strong[0],weak[1],edge*v->direct))continue;
            return k+1;
        }
    }
    return 0;
}
#include "d5_gram_threads.inc"
#include "d5_gram_selections.inc"
#include "d5_gram_signed.inc"
#include "d5_gram_barriers.inc"
#include "d5_gram_fans.inc"
typedef struct {
    GFamily *items;
    UtTables threads;
    GfFan fan;
    D5mBounds blocks[D5M_COUNT];
    int minimum[G_TRIALS][7];
    int strong[3][D5M_COUNT],extra[3][D5M_COUNT],tomar[3];
    int count,by_h[3],spectrum[3][21],links[42],cyclecount[9],flowers[3][18];
} GInventory;
static int g_collect(const D5fHubGraph *g,int used,const D5fTail *s,void *context) {
    GInventory *a=(GInventory *)context;
    if(a->count>=G_MAX_FAMILIES || g->hubs<1 || g->hubs>2 || s->nc>8 || s->p>20) return 0;
    if(!a->count)memcpy(a->blocks,g->tails->match,sizeof a->blocks);
    GFamily *f=&a->items[a->count++];
    f->hub=(unsigned char)g->hubs;
    f->used=(unsigned char)used;
    f->p=(unsigned char)s->p;
    f->nc=(unsigned char)s->nc;
    int pos=0,total=g->hubs;
    for(int j=0;j<3;++j) {
        f->n[j]=(unsigned char)g->n[j];
        for(int k=0;k<g->n[j];++k) {
            if(pos>=42) return 0;
            f->len[pos++]=(unsigned char)g->L[j][k];
            total+=g->L[j][k]-1;
        }
    }
    if(total!=used) return 0;
    for(int i=0;i<s->nc;++i) {
        f->cycles[i]=(unsigned char)s->L[i]; total+=s->L[i];
    }
    if(total+2*s->p!=41 || f->n[0]+f->n[1]>17) return 0;
    f->cut=(unsigned char)g_load_bound(g,used,s,0);
    int degree=2*(g->n[0]>g->n[1]?g->n[0]:g->n[1])+g->n[2];
    f->external=degree>14;
    if(f->cut)++a->strong[f->hub][f->cut-1];
    else {
        f->cut=(unsigned char)g_load_bound(g,used,s,1);
        if(f->cut)++a->extra[f->hub][f->cut-1];
        else {
            int cut=ut_exclude(&a->threads,g,used,s);
            if(cut<0)return 0;
            if(!cut && gf_cut(&a->fan,g,used,s,f->external))cut=D5M_COUNT+2;
            f->cut=(unsigned char)cut;
            if(!cut) {
                ++a->threads.left[f->hub][s->nc];
                if(f->external)++a->tomar[f->hub];
            }
        }
    }
    ++a->by_h[f->hub]; ++a->spectrum[f->hub][s->p]; ++a->links[f->n[2]];
    ++a->cyclecount[s->nc]; ++a->flowers[f->hub][f->n[0]+f->n[1]];
    return 1;
}
static int ge_report(GInventory *a);
static int g_inventory(GInventory *a) {
    a->items=(GFamily *)calloc(G_MAX_FAMILIES,sizeof *a->items);
    if(!a->items) return 0;
    if(!gf_verify(&a->fan,0) || !gf_controls(&a->fan) || !g_matching_tables() || !ut_prepare(&a->threads,0))return 0;
    d5f_visit_branch=g_collect; d5f_visit_context=a;
    const int result=!line_bound() || !deep_controls() || d5f_whole_census(D5F_ONLY_BRANCH_CENSUS);
    d5f_visit_branch=NULL; d5f_visit_context=NULL;
    if(result || a->count==0 || a->by_h[1]+a->by_h[2]!=a->count) return 0;
    if(ge_report(a))return 0;
    for(int k=9;k<=14;++k)if(a->fan.hits[k])
        printf("FAN k=%d excluded=%d degree15=%d\n",k,a->fan.hits[k],a->fan.external[k]);
    for(int k=9;k<=12;++k)if(a->fan.loop_hits[k])
        printf("LOOP k=%d excluded=%d degree15=%d\n",k,a->fan.loop_hits[k],a->fan.loop_external[k]);
    for(int j=1;j<=2;++j) {
        printf("GRAM new whole exclusions hubs=%d kernels",j);
        for(int k=0;k<D5M_COUNT;++k)printf(" %d",a->strong[j][k]);
        printf(" matching");
        for(int k=0;k<D5M_COUNT;++k)printf(" %d",a->extra[j][k]);
        printf(" other_degree15=%d (external theorem only)\n",a->tomar[j]);
        printf("THREAD hubs=%d tails=%lld paths=%lld adaptive=%lld remaining_by_cycle_count",j,
               (long long)a->threads.by[j][0],(long long)a->threads.by[j][1],(long long)a->threads.by[j][2]);
        for(int n=0;n<=8;++n)printf(" %lld",(long long)a->threads.left[j][n]);
        putchar('\n');
        printf("GRAM input hubs=%d surviving=%d paired",j,a->by_h[j]);
        for(int p=0;p<=20;++p) printf(" %d",a->spectrum[j][p]);
        printf(" loops");
        for(int k=0;k<=17;++k) printf(" %d",a->flowers[j][k]);
        putchar('\n');
    }
    for(int h=1;h<=2;++h)for(int i=5;i<=41;i+=2)for(int j=i;j<=41;j+=2)
        if(a->threads.tails[h][i][j])
            printf("THREAD residual hubs=%d cycles=%d,%d count=%lld\n",h,i,j,
                   (long long)a->threads.tails[h][i][j]);
    printf("GRAM input isolated");
    for(int i=0;i<=8;++i) printf(" %d",a->cyclecount[i]);
    printf(" links");
    for(int i=0;i<16;++i) printf(" %d",a->links[i]);
    putchar('\n');
    fflush(stdout);
    return 1;
}

enum { G_INPUT, G_CYCLE, G_HUB, G_BRANCH, G_CHAIN, G_GROUPS=18, G_MAX_DEPTH=26 };
typedef struct { int kind,size,weak; } GShape;

static int g_from_family(D5GBox *b,const GFamily *f) {
    D5hGraph g={0};
    g.n=f->hub;
    int z=0;
    for(int j=0;j<3;++j) for(int k=0;k<f->n[j];++k) {
        const int u=j==1,v=j?1:0;
        if(z>=42 || !d5h_thread(&g,u,v,f->len[z++])) return 0;
    }
    if(g.n!=f->used) return 0;
    for(int k=0;k<f->nc;++k) {
        int start=g.n++;
        if(!d5h_thread(&g,start,start,f->cycles[k])) return 0;
    }
    if(g.n+2*f->p!=41 || !d5g_init(b,g.n+f->p,f->p,1)) return 0;
    for(int i=1;i<g.n;++i) for(int j=0;j<i;++j)
        if(g.a[i][j] && !d5g_mark(b,i,j)) return 0;
    return 1;
}
static int g_edge(int i,int n) { return d5g_index(i,(i+1)%n); }
static int g_root(D5GBox *b,GShape s) {
    const int u=D5G_UNIT,n=s.size;
    if(s.kind==G_CYCLE) {
        const int p=(41-n)/2;
        if(n<7 || n>15 || !(n&1) || s.weak<1 || s.weak>n/2 || !d5g_init(b,n+p,p,1))return 0;
        for(int i=0;i<n;++i) {
            if(!d5g_mark(b,i,(i+1)%n))return 0;
            D5QRange *r=&b->pair[g_edge(i,n)];
            r->lo=-gz_ceiling();
            r->hi=-(int)((int64_t)u*D5CP_EDGE_LO/D5CP_DEN);
        }
        b->pair[g_edge(0,n)].hi=-(int)((int64_t)u*fw_max_floor(n)/1000);
        b->pair[g_edge(s.weak,n)].lo=-(int)d5b_up((int64_t)u*fw_min_cap(n),1000);
        /* The trace cover separates the extrema at length seven.
           Each other length has disjoint one-sided bounds. */
        return fw_max_floor(n)>0 && fw_min_cap(n)<1000;
    }
    if(s.kind!=G_HUB || n<3 || n>15 || !d5g_init(b,41,0,0))return 0;
    for(int i=1;i<=n;++i) {
        if(!d5g_mark(b,0,i)) return 0;
        for(int j=1;j<i;++j) b->pair[d5g_index(j,i)].lo=-u/2;
    }
    for(int i=n+1;i<41;++i) b->pair[d5g_index(0,i)].lo=-u/2;
    return 1;
}
/* Share a depth bin at both ends of every edge. A dynamic program on
   the closed ring majorizes weighted energy over all bin assignments.
   It admits no path inconsistent with an adjacent lower-end triangle.
   Sampling chooses only nonnegative weights, never the exclusion. */
enum { G_BINS=6, G_KERNELS=D5M_COUNT+1 };
typedef struct {
    int hi[FW_N][G_BINS],last[FW_N][G_BINS],lower[FW_N][G_BINS];
    int n;
} GRing;
static int g_kernel[G_KERNELS][d5f_scale+1],g_budget[G_KERNELS];
static int g_ring_init(void) {
    D5fPair3Ctx ctx={0};
    int z[42]={0};
    int ok=d5p3_init(&ctx,z);
    for(int k=0;k<D5M_COUNT && ok;++k)
        ok=d5m_prefix(&ctx,k,g_kernel[k],&g_budget[k]);
    for(int i=d5f_scale/2;i<=d5f_scale;++i)g_kernel[D5M_COUNT][i]=d5f_qup(i);
    g_budget[D5M_COUNT]=21*d5f_scale;
    d5p3_free(&ctx);
    return ok;
}
#include "d5_gram_triples.inc"
#include "d5_gram_matchings.inc"
#include "d5_gram_defect.inc"
static void g_ring_bins(const D5GBox *b,GRing *r,int n) {
    const int64_t S=d5f_scale,u=D5G_UNIT;
    r->n=n;
    for(int i=0;i<n;++i) {
        D5QRange v=b->pair[g_edge(i,n)];
        int64_t l=-v.hi,h=-v.lo;
        for(int j=0;j<G_BINS;++j) {
            r->lower[i][j]=(int)((l*G_BINS+(h-l)*j)*S/(u*G_BINS));
            r->hi[i][j]=(int)d5f_ce((l*G_BINS+(h-l)*(j+1))*S,u*G_BINS);
        }
    }
    for(int i=0;i<n;++i) {
        int before=i?i-1:n-1;
        int z=G_BINS-1;
        for(int j=0;j<G_BINS;++j) {
            const int64_t a=r->lower[i][j];
            while(z>=0) {
                const int64_t c=r->lower[before][z];
                if(4*(a*a+c*c-a*c)<=3*S*S)break;
                --z;
            }
            r->last[i][j]=z;
        }
    }
}
static int64_t g_ring_max(const GRing *r,const int *w,const int *kernel) {
    int64_t cost[FW_N][G_BINS],best=-1;
    const int n=r->n;
    for(int i=0;i<n;++i)for(int j=0;j<G_BINS;++j)
        cost[i][j]=(int64_t)w[i]*w[i+1==n?0:i+1]*kernel[r->hi[i][j]];
    for(int start=0;start<G_BINS;++start) {
        if(r->last[0][start]<0)continue;
        /* v[j] is the maximum over all terminal bins <=j. */
        int64_t v[G_BINS];
        for(int j=0;j<G_BINS;++j)v[j]=j<start?-1:cost[0][start];
        for(int i=1;i<n;++i) {
            int64_t next[G_BINS],top=-1;
            for(int j=0;j<G_BINS;++j) {
                int k=r->last[i][j];
                if(k>=0 && v[k]>=0 && v[k]+cost[i][j]>top)top=v[k]+cost[i][j];
                next[j]=top;
            }
            for(int j=0;j<G_BINS;++j)v[j]=next[j];
        }
        if(v[r->last[0][start]]>best)best=v[r->last[0][start]];
    }
    return best;
}
static int g_ring_cut(const D5GBox *b,int n) {
    GRing r;
    g_ring_bins(b,&r,n);
    const int64_t m=128,S=d5f_scale;
    for(int k=G_KERNELS-1;k>=0;--k) {
        const int *q=g_kernel[k];
        int w[FW_N];
        for(int i=0;i<n;++i)w[i]=(int)m/2;
        for(int trial=0;trial<3;++trial) {
            if(trial)for(int sweep=0;sweep<3;++sweep)for(int i=0;i<n;++i) {
                const int a=i?i-1:n-1,c=i+1==n?0:i+1,j=trial==1?G_BINS-1:G_BINS/2;
                const int64_t u=m*S-w[a]*q[r.hi[a][j]]-w[c]*q[r.hi[i][j]];
                w[i]=(int)d5f_mx(0,(u+S/2)/S);
            }
            int64_t weight=0,diag=0;
            for(int i=0;i<n;++i) { weight+=w[i]; diag+=w[i]*w[i]; }
            int64_t bound=g_ring_max(&r,w,q);
            if(bound<0)return D5G_TRIANGLE;
            if(weight*weight*S*S>(g_budget[k]-b->p*S)*(diag*S+2*bound))return D5G_ENERGY;
        }
    }
    return D5G_OPEN;
}
static int g_order(D5GBox *b,GShape s) {
    const int n=s.size;
    if(s.kind==G_CYCLE) {
        D5QRange *min=&b->pair[g_edge(0,n)],*max=&b->pair[g_edge(s.weak,n)];
        for(int i=0;i<n;++i) {
            D5QRange r=b->pair[g_edge(i,n)];
            if(r.hi<min->hi)min->hi=r.hi;
            if(r.lo>max->lo)max->lo=r.lo;
        }
        if(n==7){
            /* min and max are signed products, so max-min = A-m.
               Round toward the outside of each continuous region. */
            int gap=D5G_UNIT/50;
            if(min->hi>max->hi-gap)min->hi=max->hi-gap;
            if(max->lo<min->lo+gap)max->lo=min->lo+gap;
            if(-(int64_t)min->hi*TR<=86500000LL*D5G_UNIT &&
               -(int64_t)max->lo*TR>=80900000LL*D5G_UNIT){
                for(int j=0;j<(int)(sizeof(fd_data)/sizeof(fd_data[0]));j++){
                    const FwTest *t=fd_data+j;
                    if(j&&t->m==t[-1].m)continue;
                    int64_t l=(int64_t)D5G_UNIT*t->m,h=(int64_t)D5G_UNIT*t->hi;
                    if(-(int64_t)max->hi*TR>=l&&-(int64_t)min->hi*TR<h)min->hi=-(int)(h/TR);
                    if(-(int64_t)min->lo*TR<=h&&-(int64_t)max->lo*TR>l)max->lo=-(int)d5f_ce(l,TR);
                }
            }
            if(min->lo>min->hi||max->lo>max->hi)return 0;
        }
        for(int i=0;i<n;++i) {
            D5QRange *r=&b->pair[g_edge(i,n)];
            if(r->lo<min->lo)r->lo=min->lo;
            if(r->hi>max->hi)r->hi=max->hi;
            if(r->lo>r->hi)return 0;
        }
        /* The exact upper mate of a lower depth tightens the two
           adjacent entries in the same Gram matrix. */
        for(int i=0;i<n;++i) {
            D5QRange *r=&b->pair[g_edge(i,n)];
            int64_t x=-(int64_t)r->hi*D5P3_E/D5G_UNIT;
            int floor=-(int)d5f_ce(d5p3_mate_up(x)*D5G_UNIT,D5P3_E);
            for(int j=-1;j<=1;j+=2) {
                D5QRange *v=&b->pair[g_edge((i+j+n)%n,n)];
                if(v->lo<floor)v->lo=floor;
                if(v->lo>v->hi)return 0;
            }
        }
        for(int i=0;i<n;++i) {
            if(!gz_edge(&b->pair[g_edge((i+n-1)%n,n)],&b->pair[g_edge(i,n)],
                        &b->pair[g_edge((i+1)%n,n)]))return 0;
        }
    } else if(s.kind==G_HUB) {
        for(int i=2;i<=n;++i) {
            D5QRange *r=&b->pair[d5g_index(i,0)];
            int l=b->pair[d5g_index(i-1,0)].lo;
            if(r->lo<l)r->lo=l;
            if(r->lo>r->hi)return 0;
        }
        for(int i=n-1;i>0;--i) {
            D5QRange *r=&b->pair[d5g_index(i,0)];
            int h=b->pair[d5g_index(i+1,0)].hi;
            if(r->hi>h)r->hi=h;
            if(r->lo>r->hi)return 0;
        }
    }
    return 1;
}
/* First separate large edge magnitudes. Subsequent bisections compete
   across the entire triangular matrix, including unmarked entries. */
static int g_axis(const D5GBox *b,GShape s,int *mid) {
    const int u=D5G_UNIT;
    int at=-1,best=0;
    for(int i=1;i<b->n;++i) for(int j=0;j<i;++j) {
        const int k=d5g_index(i,j);
        D5QRange t=b->pair[k];
        const int w=t.hi-t.lo;
        if(w<2)continue;
        const int deep=(int)((b->deep[i]>>j)&1);
        int score=w,split=t.lo+w/2;
        if(deep) {
            score=6*w;
            const int cut=-7*u/8;
            if(t.lo<cut && t.hi>cut) {
                score+=10*u;
                if(s.kind==G_BRANCH && j==0)score+=u;
                split=cut;
            }
        } else if(s.kind==G_HUB && i<=s.size)score=2*w;
        if(score>best) { best=score; at=k; *mid=split; }
    }
    return at;
}
typedef struct {
    uint64_t mass[D5G_INVALID],calls,roots,closed;
    GxCount select;
    GmCover cover;
    const GInventory *charts;
    CpTree *record;
    int min_mark;
    int (*extra_check)(D5GBox *,void *);
    void *extra_data;
} GStats;
typedef struct {
    const GInventory *inventory;
    const D5GBox *input;
    int kind,depth,prefix,count,threads,active;
    GStats stat[G_GROUPS];
} GRun;
#include "d5_gram_chains.inc"
static int g_tree(D5GBox *b,GShape s,int depth,GStats *out) {
    D5GWitness w;
    ++out->calls;
    int allowed=s.kind==G_CHAIN?gh_apply(b,s,out->charts):gm_contract(b,&out->cover);
    if(allowed<0)return 0;
    int r=allowed?(g_order(b,s)?d5g_contract(b,&w):D5G_BOUND):D5G_ENERGY;
    if(r==D5G_OPEN && !gm_axis_marked(b,out->min_mark))r=D5G_ENERGY;
    if(r==D5G_OPEN && out->extra_check){
        int pass=out->extra_check(b,out->extra_data);
        if(pass<0)return 0;
        if(!pass)r=D5G_ENERGY;
    }
    if(r==D5G_OPEN && s.kind==G_CYCLE)r=g3_cut(b,s.size);
    if(r==D5G_OPEN && s.kind==G_CYCLE)r=g_ring_cut(b,s.size);
    if(r<0 || r>=D5G_INVALID)return 0;
    int mid=0;
    if(r==D5G_OPEN && depth && s.kind==G_CHAIN) {
        int i,j,k=gh_split(b,s,&i,&j);
        if(k>=0) {
            D5GBox branch=*b;
            branch.pair[k].hi=-D5G_UNIT/2;
            branch.deep[i]|=gx_bit(j);branch.deep[j]|=gx_bit(i);
            b->pair[k].lo=-D5G_UNIT/2;
            return g_tree(&branch,s,depth-1,out) && g_tree(b,s,depth-1,out);
        }
    }
    const int axis=r==D5G_OPEN && depth?g_axis(b,s,&mid):-1;
    if(axis<0) {
        out->mass[r]+=UINT64_C(1)<<depth;
        return !out->record || cp_token(out->record,'A'+r);
    }
    if(mid<=b->pair[axis].lo || mid>=b->pair[axis].hi)return 0;
    if(out->record && !cp_token(out->record,'+'))return 0;
    D5GBox left=*b;
    left.pair[axis].hi=mid;
    b->pair[axis].lo=mid;
    return g_tree(&left,s,depth-1,out) && g_tree(b,s,depth-1,out);
}

#include "d5_gram_skeletons.inc"

/* Charts are a cover, not a partition of configurations. A graph is
   counted as excluded only if its whole chart has a verified cover. */
static int gh_search(const GInventory *a,int depth) {
    GhChart charts[GH_LIMIT]={0};
    int total=0,excluded=0,pending=0,used=0;
    if(!gm_grid() || !gz_verify(0))return 1;
    for(int j=0;j<a->count;++j)if(!a->items[j].cut) {
        if(!gh_add(charts,&a->items[j]))return 1;
        ++total;
    }
    if(total!=a->threads.left[1][0]+a->threads.left[2][0]+a->threads.left[2][1])return 1;
    for(int i=0;i<GH_LIMIT;++i) {
        const GhChart *c=&charts[i];
        if(!c->graphs)continue;
        ++used;
        D5GBox b={0};GStats st={0};st.charts=a;
        if(!gh_init(c,&b) || !g_tree(&b,c->shape,depth,&st))return 1;
        uint64_t units=0;
        for(int j=0;j<D5G_INVALID;++j)units+=st.mass[j];
        if(units!=(UINT64_C(1)<<depth))return 1;
        if(st.mass[0])++pending;else excluded+=c->graphs;
        printf("CHAIN hubs=%d end=%d descriptions=%d degree15=%d paired=%d strong_prefix=%d depth=%d open_units=%llu/%llu\n",
            c->shape.size,c->shape.weak,c->graphs,c->external,c->exact,c->prefix,depth,
            (unsigned long long)st.mass[0],(unsigned long long)units);
    }
    printf("CHAIN mapped=%d charts=%d charts_open=%d excluded_descriptions=%d\n",total,used,pending,excluded);
    return !used || fflush(stdout) || ferror(stdout)?1:pending?3:0;
}

static int g_one(GRun *p,int id) {
    D5GBox b={0};
    GShape s={p->kind,0,0};
    int group=0,part=id>>p->prefix;
    if(p->kind==G_BRANCH) {
        const GFamily *f=&p->inventory->items[part];
        group=f->hub-1;
        if(!g_from_family(&b,f)) return 0;
        int ok=f->cut?1:gx_contract(&b,&p->stat[group].select);
        if(ok<0)return 0;
        if(f->cut || !ok) {
            GStats *z=&p->stat[group];
            ++z->roots; ++z->closed; z->mass[D5G_ENERGY]+=UINT64_C(1)<<p->depth;
            return 1;
        }
    } else if(p->kind==G_INPUT)b=*p->input;
    else {
        if(p->kind==G_CYCLE) {
            int n=7;
            while(n<=15 && part>=n/2) { part-=n/2; n+=2; }
            s.size=n; s.weak=part+1; group=(n-7)/2;
        } else { s.size=3+part; group=part; }
        if(!g_root(&b,s))return 0;
    }
    GStats *v=&p->stat[group];
    if(p->kind==G_BRANCH || p->kind==G_INPUT) {
        memset(&v->cover,0,sizeof v->cover);
        if(!gm_make(&v->cover,&b,p->inventory))return 0;
    }
    const uint64_t before=v->mass[0];
    ++v->roots;
    /* Partition a root before contracting. The prefix is reproduced
       solely from the shard id. Each suffix is then adaptive. */
    for(int k=p->prefix-1;k>=0;--k) {
        int mid=0;
        const int e=g_axis(&b,s,&mid);
        if(e<0)break;
        if(mid<=b.pair[e].lo || mid>=b.pair[e].hi)return 0;
        if((id>>k)&1)b.pair[e].lo=mid;
        else b.pair[e].hi=mid;
    }
    if(!g_tree(&b,s,p->depth-p->prefix,v))return 0;
    if(v->mass[0]==before)++v->closed;
    return 1;
}
static int g_range(GRun *p,int lo,int hi,void *pool) {
#if D5F_HAS_THREADS
    if(pool && hi-lo>1 && d5f_g_ws_should(pool)) {
        int point=lo+(hi-lo)/2;
        if(d5f_g_ws_push(pool,1,&point,&hi))hi=point;
    }
#else
    (void)pool;
#endif
    while(lo<hi) {
        if(!g_one(p,lo++))return -1;
#if D5F_HAS_THREADS
        if(pool && hi-lo>1 && d5f_g_ws_should(pool)) {
            int point=lo+(hi-lo)/2;
            if(d5f_g_ws_push(pool,1,&point,&hi))hi=point;
        }
#endif
    }
    return 1;
}
#if D5F_HAS_THREADS
static void *g_alloc(const void *src) {
    const GRun *p=(const GRun *)src;
    GRun *out=(GRun *)calloc(1,sizeof *out);
    if(out) {
        out->inventory=p->inventory; out->input=p->input; out->kind=p->kind;
        out->depth=p->depth; out->prefix=p->prefix; out->count=p->count;
    }
    return out;
}
static void g_merge(void *dst,void *worker,int rc) {
    GRun *p=(GRun *)dst,*q=(GRun *)worker;
    int busy=0;
    if(rc==1)for(int i=0;i<G_GROUPS;++i) {
        GStats *v=&p->stat[i],*s=&q->stat[i];
        v->calls+=s->calls; v->roots+=s->roots; v->closed+=s->closed;
        for(int j=0;j<D5G_INVALID;++j)v->mass[j]+=s->mass[j];
        v->select.graphs+=s->select.graphs;
        v->select.edges+=s->select.edges;
        v->select.walks+=s->select.walks;
        busy|=s->roots!=0;
    }
    p->active+=busy;
    free(worker);
}
static int g_worker(void *ctx,const int *lo,const int *hi,void *pool) {
    return g_range((GRun *)ctx,lo[0],hi[0],pool);
}
#endif
static int g_search(int mode,int depth,const GInventory *a,const D5GBox *input) {
    GRun p={0};
    p.inventory=a; p.input=input; p.kind=mode; p.depth=depth;
    int groups=1;
    if((mode==G_BRANCH || mode==G_INPUT) && (!line_bound() || !gm_grid() || !g_ring_init()))return 1;
    if(mode==G_BRANCH) groups=2;
    if(mode==G_HUB) groups=13;
    if(mode==G_CYCLE){
        if(!fd_cover(0) || !g3_prepare(0))return 1;
        groups=5;
    }
    p.prefix=(mode==G_BRANCH || mode==G_INPUT)?0:(depth<9?depth:9);
    for(int j=0;j<groups;++j) {
        int n=mode==G_BRANCH?a->by_h[j+1]:mode==G_CYCLE?j+3:1;
        p.count+=n<<p.prefix;
    }
    int ok=0;
#if D5F_HAS_THREADS
    if(p.count>1 && d5f_g_ws_exec && d5f_g_ws_should && d5f_g_ws_push)
        ok=d5f_g_ws_exec(1,p.count,&p,&p.threads,g_worker,g_alloc,g_merge);
    else
#endif
    { ok=g_range(&p,0,p.count,NULL); p.threads=p.active=1; }
    if(ok!=1)return 1;
    int pending=0;
    for(int j=0;j<groups;++j) {
        const char *label=mode==G_CYCLE?"cycle":mode==G_HUB?"degree":mode==G_BRANCH?"hubs":"input";
        int size=mode==G_CYCLE?7+2*j:mode==G_HUB?j+3:mode==G_BRANCH?j+1:input->n;
        const GStats *v=&p.stat[j];
        const int n=mode==G_BRANCH?a->by_h[j+1]:mode==G_CYCLE?j+3:1;
        uint64_t sum=0;
        for(int k=0;k<D5G_INVALID;++k)sum+=v->mass[k];
        if(v->roots!=((uint64_t)n<<p.prefix) || sum!=((uint64_t)n<<depth) ||
           v->closed>v->roots || (v->closed==v->roots)!=(v->mass[0]==0)) return 1;
        printf("GRAM %s=%d depth=%d roots=%llu closed_roots=%llu calls=%llu units=%llu",label,size,depth,
               (unsigned long long)v->roots,(unsigned long long)v->closed,
               (unsigned long long)v->calls,(unsigned long long)sum);
        for(int k=0;k<D5G_INVALID;++k) if(!k || v->mass[k])
            printf(" %s=%llu",g_reason[k],(unsigned long long)v->mass[k]);
        puts(v->mass[0]?" OPEN":" EXCLUDED");
        if(mode==G_BRANCH)printf("SELECTION hubs=%d restricted=%llu lower=%llu upper=%llu\n",size,
            (unsigned long long)v->select.graphs,(unsigned long long)v->select.edges,(unsigned long long)v->select.walks);
        pending+=v->mass[0]!=0;
    }
    printf("GRAM groups=%d pending=%d workers=%d pool=%d prefix=%d\n",groups,pending,p.active,p.threads,p.prefix);
    if(fflush(stdout)!=0 || ferror(stdout))return 1;
    return pending?3:0;
}
static int g_stream(const char *path,const char *arg,int replay) {
    D5GBox b={0};
    FILE *input=d5_certificate_input(path);
    if(!input)return 2;
    int ok=g_read(input,&b);
    if(fclose(input) || !ok)return 2;
    CpTree tr={0};
    GStats st={0};
    st.record=&tr;
    tr.replay=replay;
    int64_t depth=0;
    if(replay) {
        tr.record=d5_certificate_input(arg);
        if(!tr.record)return 2;
        ok=cp_magic(tr.record,"D5GT1") && number(tr.record,0,G_MAX_DEPTH,&depth);
    } else {
        char *end=NULL;
        depth=strtol(arg,&end,10);
        if(!*arg || *end || depth<0 || depth>G_MAX_DEPTH)return 2;
        tr.record=stdout;
        ok=fprintf(stdout,"D5GT1 %d\n",(int)depth)>0;
    }
    GShape s={G_INPUT,0,0};
    if(ok)ok=cp_token(&tr,'[') && g_tree(&b,s,(int)depth,&st) && cp_token(&tr,']');
    if(replay) { if(!cp_end(tr.record))ok=0; if(fclose(tr.record))ok=0; }
    else if(putchar('\n')==EOF || fflush(stdout)!=0)ok=0;
    if(!ok)return 1;
    uint64_t sum=0;
    for(int i=0;i<D5G_INVALID;++i)sum+=st.mass[i];
    if(sum!=(UINT64_C(1)<<depth))return 1;
    fprintf(stderr,"GRAM %s depth=%d nodes=%llu units=%llu open=%llu %s\n",
            replay?"replay":"emit",(int)depth,(unsigned long long)st.calls,(unsigned long long)sum,
            (unsigned long long)st.mass[0],st.mass[0]?"OPEN":"EXCLUDED");
    return st.mass[0]?3:0;
}

static int64_t g_ring_brute(const GRing *r,const int *w,const int *kernel,int i,int first,int prev) {
    if(i==r->n)return prev<=r->last[0][first]?0:-1;
    int64_t best=-1;
    for(int j=0;j<G_BINS;++j) {
        if(i && prev>r->last[i][j])continue;
        int64_t v=g_ring_brute(r,w,kernel,i+1,i?first:j,j);
        if(v<0)continue;
        v+=(int64_t)w[i]*w[(i+1)%r->n]*kernel[r->hi[i][j]];
        if(v>best)best=v;
    }
    return best;
}
static int g_ring_controls(void) {
    if(!g_ring_init())return 0;
    D5GBox b={0};
    GShape shape={G_CYCLE,7,2};
    if(!g_root(&b,shape))return 0;
    int w[7]={123,5,73,45,81,19,101};
    GRing r;
    for(int test=0;test<3;++test) {
        if(test)for(int i=0;i<7;++i) {
            D5QRange *v=&b.pair[g_edge(i,7)];
            v->lo= -15*D5G_UNIT/16;
            v->hi= test==1?-3*D5G_UNIT/4:-7*D5G_UNIT/8;
        }
        g_ring_bins(&b,&r,7);
        for(int k=0;k<G_KERNELS;++k) {
            int64_t a=g_ring_max(&r,w,g_kernel[k]);
            if(a!=g_ring_brute(&r,w,g_kernel[k],0,0,0) || ((a<0)!=(test==2)))return 0;
        }
    }
    puts("GRAM cyclic bound agrees with full enumeration on 15 weighted controls.");
    return 1;
}
/* Check the exact two-cycle stratum against the complete original census.
   Pinned input cardinalities detect drift. Only the regenerated per-graph
   decisions count as evidence, without the external degree theorem. */
static int g_two_cycles(const GInventory *data) {
    int count[3]={0},open[3]={0};
    for(int i=0;i<data->count;++i) {
        const GFamily *f=&data->items[i];
        if(f->nc!=2)continue;
        if(f->hub<1 || f->hub>2)return 1;
        ++count[f->hub];
        if(!f->cut)++open[f->hub];
    }
    if(data->by_h[1]!=1609 || data->by_h[2]!=288116 ||
       data->count!=289725 || data->cyclecount[2]!=61242 ||
       count[1]+count[2]!=data->cyclecount[2] ||
       open[1]!=data->threads.left[1][2] || open[2]!=data->threads.left[2][2]) {
        fputs("Two-cycle census or status mismatch.\n",stderr);
        return 1;
    }
    for(int h=1;h<=2;++h)
        printf("GRAM two isolated cycles hubs=%d checked=%d excluded=%d open=%d\n",
               h,count[h],count[h]-open[h],open[h]);
    if(fflush(stdout) || ferror(stdout))return 1;
    return open[1]+open[2]?3:0;
}
/* A single admission for the cycle, general hub, and branch checks.
   Reuse the angular tables. Exit 3 if any required cover is incomplete. */
static int g_ledger(int depth) {
    if(!gz_verify(1) || !gx_controls() || !g_controls() ||
       !g_ring_controls() || !ut_weight_controls() || !cp_premises(0) ||
       !g_ring_init())return 1;
    GInventory a={0};
    int status=g_inventory(&a)?0:1;
    if(!status)status=g_two_cycles(&a);
    if(status!=1 && !gm_cover_controls())status=1;
    if(status!=1 && gm_census(&a,1))status=1;
    int chains=status==1?1:gh_search(&a,10);
    int tail=chains==1?1:gy_census(0,&a.threads);
    int branch=tail==1?1:g_search(G_BRANCH,5,&a,NULL);
    free(a.threads.lane);free(a.items);
    if(branch==1)return 1;
    int cycles=g_search(G_CYCLE,depth,NULL,NULL);
    if(cycles==1)return 1;
    int hubs=g_search(G_HUB,depth<10?depth:10,NULL,NULL);
    if(hubs==1)return 1;
    printf("LEDGER two_cycles=%d separator=%d branch=%d cycles=%d hub_roots=%d (0 excluded, 3 open)\n",
           status,tail,branch,cycles,hubs);
    if(fflush(stdout) || ferror(stdout))return 1;
    return (status||tail||branch||cycles||hubs)?3:0;
}
#include "d5_gram_envelope.inc"
#include "d5_gram_43.inc"
static int g_cli(int argc,char **argv) {
    if(argc==2 && !strcmp(argv[1],"--gram-43"))return n43_run(1);
    if(argc==2 && !strcmp(argv[1],"--gram-43-transfer"))return n43_run(0);
    if(argc==2 && !strcmp(argv[1],"--gram-envelope"))return ge_run(1);
    if(argc==2 && !strcmp(argv[1],"--gram-cactus"))return ge_run(0);
    if(argc>=6 && (!strcmp(argv[1],"--gram-chords") || !strcmp(argv[1],"--gram-clipped"))) {
        const int clipped=!strcmp(argv[1],"--gram-clipped");
        if((argc-2)%4 || !line_bound())return 2;
        int z[42]={0},budget,pending=0;
        D5fPair3Ctx ctx={0};
        UtTables a={0};
        int *q=(int *)calloc(d5f_scale+1,sizeof *q);
        if(!q)return 1;
        int ok=d5p3_init(&ctx,z);
        for(int j=2;ok && j<argc;j+=4) {
            int arg[4];
            for(int i=0;i<4;++i) {
                char *end=NULL;
                long v=strtol(argv[j+i],&end,10);
                if(!*argv[j+i] || *end || v<1 || v>22000) { ok=0;break; }
                arg[i]=(int)v;
            }
            if(!ok)break;
            int k=arg[0]-1,n=arg[1],B=arg[2],target=arg[3];
            ok=k<D5M_COUNT && n>=5 && n<=11 && (n&1) && B>=4 && B<=1024 &&
                target>=1000 && d5m_prefix(&ctx,k,q,&budget);
            if(ok && !(clipped ? ut_angular(&a,k,n,B,target,q)
                               : ut_chord(&a,&ctx,k,n,B,target,q)))++pending;
            fflush(stdout);
        }
        free(q);d5p3_free(&ctx);
        return !ok?1:pending?3:0;
    }
    if(argc==2 && !strcmp(argv[1],"--gram-fans")) {
        GfFan a={0};
        return line_bound() && gf_verify(&a,1) && gf_controls(&a)?0:1;
    }
    if(argc==2 && !strcmp(argv[1],"--gram-window"))return gz_verify(1) && gx_controls()?0:1;
    if(argc==7 && (!strcmp(argv[1],"--gram-odd") || !strcmp(argv[1],"--gram-ear") || !strcmp(argv[1],"--gram-path"))) {
        int opt[5];
        for(int i=0;i<5;++i) {
            char *end=NULL;
            long v=strtol(argv[i+2],&end,10);
            if(!*argv[i+2] || *end || v<0 || v>1000000000)return 2;
            opt[i]=(int)v;
        }
        int path=!strcmp(argv[1],"--gram-path");
        if(path || !strcmp(argv[1],"--gram-ear")){
            if((opt[0]!=7 && opt[0]!=9 && opt[0]!=11) || !opt[3])return 2;
            return gd_ear_run(opt[0],opt[1],opt[2],opt[3],opt[4],path);
        }
        if((opt[0]!=7 && opt[0]!=9) || !opt[3])return 2;
        return gd_run(opt[0],opt[1],opt[2],opt[3],opt[4]);
    }
    if(argc==2 && !strcmp(argv[1],"--gram-triples"))
        return cp_premises(0) && gz_verify(0) && g3_prepare(1) && !fflush(stdout)?0:1;
    if(argc==2 && !strcmp(argv[1],"--gram-barriers"))return gb_run();
    if(argc==2 && !strcmp(argv[1],"--gram-signed"))return gy_census(0,NULL);
    if(argc==2 && !strcmp(argv[1],"--gram-separator"))return gy_census(1,NULL);
    if(argc==2 && !strcmp(argv[1],"--gram-seven-pair"))return ut_seven_pair();
    if(argc==2 && !strcmp(argv[1],"--gram-controls"))return gz_verify(0) && g_controls() && g_ring_controls() && ut_weight_controls() && gx_controls() && gm_cover_controls()?0:1;
    if(argc==3 && !strcmp(argv[1],"--gram-fixed")) {
        FILE *f=d5_certificate_input(argv[2]);
        if(!f) return 2;
        D5GBox b;
        int ok=g_read(f,&b),rank=-1;
        if(fclose(f) || !ok) return 2;
        int result=g_decide(&b,&rank);
        if(result<0) { fputs("Requires a complete input and ExactLinAlg in verify-d5-exchange.\n",stderr); return 2; }
        printf("FIXED n=%d p=%d rank=%d %s\n",b.n,b.p,rank,result?"REALIZABLE":"EXCLUDED");
        return 0;
    }
    if(argc==4 && !strcmp(argv[1],"--gram-emit"))return g_stream(argv[2],argv[3],0);
    if(argc==4 && !strcmp(argv[1],"--gram-replay"))return g_stream(argv[2],argv[3],1);
    if(argc==2 && !strcmp(argv[1],"--gram-defect"))return gs_run(-1,1);
    if(argc==2 && !strcmp(argv[1],"--gram-blocks"))return line_bound()?ge_blocks(NULL):1;
    if(argc==3 && (!strcmp(argv[1],"--gram-skeletons") || !strcmp(argv[1],"--gram-defect") ||
                   !strcmp(argv[1],"--gram-blocks"))) {
        char *last=NULL;
        long d=strtol(argv[2],&last,10);
        if(!*argv[2] || *last || d<0 || d>16)return 2;
        return gs_run((int)d,!strcmp(argv[1],"--gram-blocks")?2:!strcmp(argv[1],"--gram-defect"));
    }
    if(argc==3 && !strcmp(argv[1],"--gram-chains")) {
        char *last=NULL;
        long d=strtol(argv[2],&last,10);
        if(!*argv[2] || *last || d<0 || d>20)return 2;
        GInventory a={0};
        int status=gm_cover_controls() && g_inventory(&a) && !gm_census(&a,1)?gh_search(&a,(int)d):1;
        free(a.threads.lane);free(a.items);
        return status;
    }
    if(argc==2 && !strcmp(argv[1],"--gram-thresholds")) {
        GInventory a={0};GmCounts t={0};
        return line_bound() && deep_controls() && d5f_shape_constants() && gm_cover_controls() &&
            gm_counts(&t) && gm_controls(&t) && g_matching_tables() && d5m_proof(a.blocks,0) &&
            gm_any_hubs(&a)?0:1;
    }
    if(argc==2 && !strcmp(argv[1],"--gram-matchings")) {
        GInventory a={0};
        int status=gm_cover_controls() && g_inventory(&a)?gm_census(&a,1):1;
        free(a.threads.lane);free(a.items);
        return status;
    }
    const int two=argc==2 && !strcmp(argv[1],"--gram-two-cycles");
    int inv=two || (argc==2 && !strcmp(argv[1],"--gram-inventory"));
    int box=argc==4 && !strcmp(argv[1],"--gram-box");
    if(!inv && !box && argc!=3)return 2;
    char *end=NULL;
    long depth=inv?0:strtol(argv[argc-1],&end,10);
    if(!inv && (!*argv[argc-1] || *end || depth<0 || depth>G_MAX_DEPTH))return 2;
    if(box) {
        FILE *f=d5_certificate_input(argv[2]);
        if(!f)return 2;
        D5GBox b={0};
        int ok=g_read(f,&b);
        if(fclose(f) || !ok)return 2;
        int hubs=0;
        for(int j=0;j<b.n;++j)hubs+=gx_size(b.deep[j])>=10;
        if(hubs>=2) {
            GfFan a={0};
            if(!line_bound() || !gf_verify(&a,0))return 1;
            if(gf_box(&a,&b,1))return 0;
        }
        return g_search(G_INPUT,(int)depth,NULL,&b);
    }
    if(!strcmp(argv[1],"--gram-cover") || !strcmp(argv[1],"--gram-hubs")) {
        if(!d5f_shape_constants() || !line_bound())return 1;
        puts("GRAM strict degree >=16 excluded by projected S3 polynomial.");
        int h=g_search(G_HUB,(int)depth,NULL,NULL);
        if(h==1 || !strcmp(argv[1],"--gram-hubs"))return h;
        if(!cp_premises(0) || !gz_verify(0) || !g_ring_init())return 1;
        int c=g_search(G_CYCLE,(int)depth,NULL,NULL);
        return c==1?1:(c||h?3:0);
    }
    if(!strcmp(argv[1],"--gram-cycles")) {
        if(!cp_premises(0) || !gz_verify(0) || !g_ring_init())return 1;
        return g_search(G_CYCLE,(int)depth,NULL,NULL);
    }
    if(!strcmp(argv[1],"--gram-ledger"))return g_ledger((int)depth);
    if(!inv && strcmp(argv[1],"--gram-branches"))return 2;
    if(depth>12)return 2;
    GInventory data={0};
    int result=g_inventory(&data)?0:1;
    if(two && !result)result=g_two_cycles(&data);
    if(!inv && !result)result=gz_verify(0)?g_search(G_BRANCH,(int)depth,&data,NULL):1;
    free(data.threads.lane);
    free(data.items);
    return result;
}