/* Labelled odd cycles, using the exact outward quartet arithmetic.
   Included after the projection word verifier in verify_d5_exchange.c. */
#include "../../../libs/cnc-conic/include/cnc/conic/packing/Dim5CycleProjection.h"

static D5CPLimits cp_limits(int n) {
    D5CPLimits points={1000*fw_min_cap(n),1000*fw_max_floor(n)};
    return points;
}
static const char *const cp_name[]={
    "open","gram","radius","anchor","replacement","edge","pair","parity","extrema","frame","triangle","invalid"
};
static int cp_check(const D5CPBox *b,int expected) {
    D5CPSigns graph;
    const int result=d5cp_contract(b,cp_limits(b->n),&graph);
    if(result==expected) return 1;
    fprintf(stderr,"four-pole control n=%d expected=%s got=%s\n",b->n,cp_name[expected],cp_name[result]);
    return 0;
}
static int cp_graph_control(void) {
    /* Independently enumerate all sign assignments on each five-row
       graph with ternary edge states (absent, equal, opposite). */
    for(unsigned word=0;word<59049;++word) {
        D5CPSigns s={0};
        unsigned k=word;
        for(int i=1;i<5;++i) for(int j=0;j<i;++j,k/=3)
            if(k%3) d5cp_force(&s,i,j,k%3);
        int witness=0;
        for(unsigned v=0;v<32 && !witness;v+=2) {
            unsigned e=word;
            int ok=1;
            for(int i=1;i<5;++i) for(int j=0;j<i;++j,e/=3)
                if(e%3 && (1u+(((v>>i)^(v>>j))&1u))!=e%3) ok=0;
            witness=ok;
        }
        if(witness!=d5q_signed_consistent(5,s.opposite,s.same)) return 0;
    }
    return 1;
}
static void cp_mixed(D5CPBox *b,int relax) {
    const int u=D5B_SCALE;
    d5cp_root(b,7);
    memset(b->gram,0,sizeof b->gram);
    for(int j=0;j<4;++j) {
        int v=j==0?u/4:(j==1?u/8:0);
        b->projected[0][j]=b->projected[1][j]=(D5QRange){v,v};
        v=j<3 || relax?-u/2:0;
        b->projected[7][j]=(D5QRange){v,v};
    }
}
/* Compute a strict fifth squared-pivot floor in millionths directly
   from the quartic comparison, followed by a full basis determinant. */
static int cp_basis(int n) {
    const int p=(41-n)/2;
    int lo=0,hi=D5CP_DEN/2;
    while(hi-lo>1) {
        int mid=lo+(hi-lo)/2;
        if(d5cp_fifth_possible(p,mid,D5CP_DEN)) hi=mid;
        else lo=mid;
    }
    if(d5cp_fifth_possible(p,lo,D5CP_DEN) || !d5cp_fifth_possible(p,hi,D5CP_DEN)) return 0;
    const D5BInt floor5=d5cp_det_floor(n)*lo/d5b_square(D5B_SCALE);
    printf("Outside basis n=%d p=%d height_squared>%d/1000000 det5>%lld/1000000\n",
           n,p,lo,(long long)floor5);
    return floor5*480>D5CP_DEN;
}
static int cp_controls(void) {
    const int u=D5B_SCALE;
    const D5BInt unit=d5b_square(u),big=unit*D5CP_DEN;
    if(!line_bound() || !cp_graph_control()) return 0;
    for(int x=0;x<=50;++x) for(int y=0;y<=50;++y) for(int t=-1;t<=51;++t) {
        const int expected=t<0?1:(x*y>t*t)-(x*y<t*t);
        if(d5cp_radical(x,y,t)!=expected) return 0;
    }
    if(d5cp_radical(big-1,big+1,big)!=-1 || d5cp_radical(big,big,big) ||
       d5cp_radical(big+2,big-1,big)!=1) return 0;
    D5CPPair p={unit/2,unit/2,{0,0,u},{unit,unit,0}};
    if(d5cp_allowed(&p,-500000,500000,0,0)!=D5CP_BOTH ||
       d5cp_allowed(&p,-500000,500000,0,1)) return 0;
    p.lo=p.hi=0; p.x.lo=p.x.hi=unit/4;
    if(d5cp_allowed(&p,-500000,500000,0,0)!=D5CP_BOTH ||
       d5cp_allowed(&p,-500000,500000,1,0)!=D5CP_SAME ||
       d5cp_allowed(&p,-500000,500000,0,1)!=D5CP_OPP) return 0;
    D5CPBox b;
    for(int n=7;n<=15;n+=2) {
        if(!cp_basis(n) || !d5cp_root(&b,n) || d5cp_det_floor(n)<=unit/8 || !cp_check(&b,D5CP_OPEN)) return 0;
        for(int i=0;i<n;++i) b.height[i].lo=d5b_ceil_root(13*unit/80+1);
        if(!cp_check(&b,D5CP_PARITY)) return 0;
        b.height[0].lo=0;
        if(!cp_check(&b,D5CP_OPEN)) return 0;
        d5cp_root(&b,n);
        for(int j=n;j<d5cp_rows(n);++j) b.height[j].hi=u/2;
        for(int j=0;j<n-1;j+=2) b.height[j].hi=u/2;
        if(!cp_check(&b,D5CP_FRAME)) return 0;
        b.height[0].hi=2*u/3;
        if(!cp_check(&b,D5CP_FRAME)) return 0;
        b.height[0].hi=u;
        if(!cp_check(&b,D5CP_OPEN)) return 0;
        for(int j=n;j<d5cp_rows(n);++j) b.height[j].hi=0;
        if(!cp_check(&b,D5CP_FRAME)) return 0;
        d5cp_root(&b,n);
        for(int i=0;i<n;++i) b.edge[i].hi=cp_limits(n).max_floor;
        if(!cp_check(&b,D5CP_EXTREMA)) return 0;
        d5cp_root(&b,n);
        b.edge[0].lo=b.edge[n-1].lo=900000;
        if(!cp_check(&b,D5CP_TRIANGLE)) return 0;
    }
    cp_mixed(&b,0);
    if(!cp_check(&b,D5CP_PARITY)) return 0;
    cp_mixed(&b,1);
    if(!cp_check(&b,D5CP_OPEN)) return 0;
    b.projected[7][3]=(D5QRange){-u,-u};
    if(!cp_check(&b,D5CP_RADIUS)) return 0;
    d5cp_root(&b,7);
    b.projected[8][0]=(D5QRange){u/2+1,u};
    if(!cp_check(&b,D5CP_ANCHOR)) return 0;
    d5cp_root(&b,7);
    for(int j=0;j<6;++j) b.gram[j]=(D5QRange){-u/2,-u/2};
    if(!cp_check(&b,D5CP_GRAM)) return 0;
    d5cp_root(&b,7);
    b.edge[1].hi=D5CP_EDGE_LO;
    if(!cp_check(&b,D5CP_EDGE)) return 0;
    d5cp_root(&b,7);
    memset(b.gram,0,sizeof b.gram);
    b.height[7].lo=b.height[8].lo=u;
    if(!cp_check(&b,D5CP_PAIR)) return 0;
    b.gram[0]=(D5QRange){u/2,u/2};
    if(!cp_check(&b,D5CP_SWAP)) return 0;
    d5cp_root(&b,7);
    for(int i=7;i<d5cp_rows(7);++i) b.height[i].lo=4*u/5;
    if(!cp_check(&b,D5CP_FRAME)) return 0;
    D5CPSigns s={0};
    s.rows=20;
    s.base[0]=s.base[1]=D5CP_BOTH;
    s.small[0]=D5CP_OPP; s.large[1]=D5CP_SAME;
    d5cp_force(&s,0,7,D5CP_SAME); d5cp_force(&s,2,7,D5CP_SAME);
    if(d5cp_extrema(&s,7,cp_limits(7))) return 0;
    s.large[1]=D5CP_OPP;
    if(!d5cp_extrema(&s,7,cp_limits(7))) return 0;
    b.height[0]=(D5QRange){u,0};
    if(!cp_check(&b,D5CP_INVALID)) return 0;
    puts("Four-pole controls passed for all five lengths, 59049 signed graphs, radical comparisons and a mixed outside-line contradiction.");
    return 1;
}

static int cp_arg(const char *s,int lo,int hi,int *out) {
    char *end=NULL;
    const long x=strtol(s,&end,10);
    if(end==s || *end || x<lo || x>hi) return 0;
    *out=(int)x;
    return 1;
}
static int cp_end(FILE *f) {
    int c;
    do c=fgetc(f); while(c!=EOF && isspace((unsigned char)c));
    return c==EOF && !ferror(f);
}
static int cp_magic(FILE *f,const char *key) {
    while(*key) if(fgetc(f)!=*key++) return 0;
    return fgetc(f)==' ';
}
/* Sparse subbox of the original labelled domain. Axis order is six
   Gram entries, n magnitudes, then (x0,x1,x2,x3,|h|) per free row. */
static int cp_axes(int n) { return 6+n+5*d5cp_rows(n); }
static D5QRange *cp_axis(D5CPBox *b,int id) {
    if(id<6) return b->gram+id;
    id-=6;
    if(id<b->n) return b->edge+id;
    id-=b->n;
    return id%5==4?b->height+id/5:b->projected[id/5]+id%5;
}
static int cp_read_box(FILE *f,D5CPBox *b) {
    int64_t n,count,id=-1;
    if(!cp_magic(f,"D5PB1") || !number(f,7,15,&n) || !d5cp_root(b,(int)n) ||
       !number(f,0,cp_axes(b->n),&count)) return 0;
    for(int k=0;k<count;++k) {
        int64_t lo,hi;
        if(!number(f,id+1,cp_axes(b->n)-1,&id)) return 0;
        D5QRange *r=cp_axis(b,(int)id);
        if(!number(f,r->lo,r->hi,&lo) || !number(f,lo,r->hi,&hi)) return 0;
        *r=(D5QRange){(int)lo,(int)hi};
    }
    return cp_end(f) && d5cp_valid(b);
}
static int cp_premises(int select) {
    if(!line_bound() || TQ_FLOOR*1000!=D5CP_EDGE_LO || !tq_proof(TQ_FLOOR,0) ||
       !tp_ceiling_check(D5CP_EDGE_HI/1000,0)) return 0;
    for(int n=7;n<=15;n+=2)
        if((!select || n==select) && !fw_proof_length(n,0)) return 0;
    return 1;
}
/* Cover every closed interval with two closed children, including the
   split point in both. Prioritize thresholds where height alone forces
   a sign or excludes a nonedge. Then all axes compete by relative width. */
static D5QRange *cp_split(D5CPBox *b,int *mid) {
    const int u=D5B_SCALE;
    const int marks[]={d5b_ceil_root(13*d5b_square(u)/80+1),7*u/8};
    for(int pass=0;pass<2;++pass) for(int i=0;i<b->n;++i) {
        D5QRange *r=b->height+i;
        if(r->lo<marks[pass] && r->hi>marks[pass]) {
            *mid=marks[pass];
            return r;
        }
    }
    D5QRange *best=NULL;
    int score=0;
    for(int j=0;j<cp_axes(b->n);++j) {
        D5QRange *r=cp_axis(b,j);
        int w=r->hi-r->lo;
        if(w<2) continue;
        if(j<6) w*=2;
        else if(j<6+b->n) w*=7;
        else if((j-6-b->n)%5==0 || (j-6-b->n)%5==4) w*=2;
        if(w>score) { best=r; score=w; }
    }
    if(best) *mid=best->lo+(best->hi-best->lo)/2;
    return best;
}
typedef struct {
    FILE *record;
    int replay,family;
    D5CPLimits limits;
    uint64_t calls,leaves[D5CP_INVALID],mass;
    unsigned col,active;
    const D5CPBox *root;
    void *pool;
} CpTree;
static int cp_token(CpTree *t,int code) {
    if(!t->record) return 1;
    if(t->replay) {
        int x;
        do x=fgetc(t->record); while(x!=EOF && isspace((unsigned char)x));
        return x==code;
    }
    if(fputc(code,t->record)==EOF) return 0;
    if(++t->col==120) {
        t->col=0;
        if(fputc('\n',t->record)==EOF) return 0;
    }
    return 1;
}
static void cp_outside_branch(D5CPBox *b,int high) {
    if(high) b->height[b->n].lo=D5B_SCALE/2;
    else for(int i=b->n;i<d5cp_rows(b->n);++i) b->height[i].hi=D5B_SCALE/2;
}
static int cp_child(D5CPBox *b,int first,int right) {
    if(first) { cp_outside_branch(b,right); return 1; }
    int mid=0;
    D5QRange *r=cp_split(b,&mid);
    if(!r || mid<=r->lo || mid>=r->hi) return 0;
    if(right) r->lo=mid;
    else r->hi=mid;
    return 1;
}
/* Binary heap labels fit in 27 bits. An offloaded node needs only
   its label and remaining depth. Every split is reproducible from them. */
static int cp_visit(CpTree *t,D5CPBox *b,int depth,int label) {
    D5CPSigns graph;
    const int r=d5cp_contract(b,t->limits,&graph);
    ++t->calls;
    if(r<0 || r>=D5CP_INVALID) return 0;
    const int first=t->family && label==1;
    int mid=0;
    D5QRange *axis=(r==D5CP_OPEN && depth && !first)?cp_split(b,&mid):NULL;
    if(r!=D5CP_OPEN || !depth || (!first && !axis)) {
        t->mass+=UINT64_C(1)<<depth;
        ++t->leaves[r];
        return cp_token(t,'A'+r);
    }
    if(!cp_token(t,first?'*':'+')) return 0;
    int sent=0;
#if D5F_HAS_THREADS
    if(t->pool && depth>=6 && d5f_g_ws_should(t->pool)) {
        int right=2*label+1,remaining=depth-1;
        sent=d5f_g_ws_push(t->pool,1,&right,&remaining);
    }
#endif
    if(first) {
        D5CPBox part=*b;
        cp_outside_branch(&part,0);
        if(!cp_visit(t,&part,depth-1,2)) return 0;
        if(sent) return 1;
        part=*b;
        cp_outside_branch(&part,1);
        return cp_visit(t,&part,depth-1,3);
    }
    const D5QRange saved=*axis;
    if(mid<=saved.lo || mid>=saved.hi) return 0;
    axis->hi=mid;
    int ok=cp_visit(t,b,depth-1,2*label);
    *axis=(D5QRange){mid,saved.hi};
    if(ok && !sent) ok=cp_visit(t,b,depth-1,2*label+1);
    *axis=saved;
    return ok;
}
#if D5F_HAS_THREADS
static void *cp_alloc_worker(const void *src) {
    const CpTree *base=(const CpTree *)src;
    CpTree *t=(CpTree *)calloc(1,sizeof *t);
    if(t) { t->root=base->root; t->limits=base->limits; t->family=base->family; }
    return t;
}
static void cp_merge_worker(void *dst,void *worker,int rc) {
    CpTree *t=(CpTree *)dst,*part=(CpTree *)worker;
    if(rc==1) {
        t->mass+=part->mass;
        t->calls+=part->calls;
        for(int k=0;k<D5CP_INVALID;++k) t->leaves[k]+=part->leaves[k];
        if(part->calls) ++t->active;
    }
    free(worker);
}
static int cp_worker(void *ctx,const int *lo,const int *hi,void *pool) {
    CpTree *t=(CpTree *)ctx;
    D5CPBox b=*t->root;
    const int label=lo[0]?lo[0]:1;
    int bit=1;
    while(bit<=label/2) bit*=2;
    for(int m=bit/2;m;m/=2)
        if(!cp_child(&b,t->family && m==bit/2,(label&m)!=0)) return -1;
    t->pool=pool;
    return cp_visit(t,&b,hi[0],label)?1:-1;
}
#endif
static int cp_run(CpTree *t,D5CPBox *b,int depth) {
#if D5F_HAS_THREADS
    if(!t->record && depth>=10 && d5f_g_ws_exec && d5f_g_ws_push && d5f_g_ws_should) {
        int threads=0;
        t->root=b;
        const int ok=d5f_g_ws_exec(1,depth,t,&threads,cp_worker,cp_alloc_worker,cp_merge_worker);
        t->root=NULL;
        if(ok!=1) return 0;
        if(threads>1) fprintf(stderr,"four-pole n=%d participating_workers=%u pool=%d\n",b->n,t->active,threads);
        return 1;
    }
#endif
    return cp_visit(t,b,depth,1);
}
static int cp_report(FILE *out,const CpTree *t,int n,int depth,const char *scope) {
    uint64_t leaves=0;
    for(int i=0;i<D5CP_INVALID;++i) leaves+=t->leaves[i];
    if(t->mass!=(UINT64_C(1)<<depth) || 2*leaves!=t->calls+1) return 1;
    fprintf(out,"FOUR-POLE %s n=%d depth=%d nodes=%llu leaves=%llu det_floor=%lld/1099511627776",
           scope,n,depth,(unsigned long long)t->calls,(unsigned long long)leaves,(long long)d5cp_det_floor(n));
    for(int i=0;i<D5CP_INVALID;++i) fprintf(out," %s=%llu",cp_name[i],(unsigned long long)t->leaves[i]);
    fputs(t->leaves[D5CP_OPEN]?" OPEN\n":" EXCLUDED\n",out);
    return t->leaves[D5CP_OPEN]?3:0;
}
enum { CP_DEPTH=26 };
static int cp_cover(FILE *f,int replay,int select,int depth) {
    if(replay) {
        int64_t sel,d;
        if(!cp_magic(f,"D5PC1") || !number(f,0,15,&sel) || !number(f,0,CP_DEPTH,&d)) return 2;
        select=(int)sel; depth=(int)d;
    }
    if(select && !d5cp_length(select)) return 2;
    if(!cp_premises(select)) return 1;
    if(!replay && f && fprintf(f,"D5PC1 %d %d\n",select,depth)<0) return 1;
    CpTree tally[5]={{0}};
    for(int n=7;n<=15;n+=2) if(!select || select==n) {
        D5CPBox b;
        if(!d5cp_root(&b,n)) return 1;
        CpTree *t=tally+(n-7)/2;
        t->record=f; t->replay=replay; t->family=1; t->limits=cp_limits(n);
        /* Rotate so edge 0 is a largest edge. The closed lower enclosure
           only weakens the strict condition, checked again on the graph. */
        b.edge[0].lo=t->limits.max_floor;
        if(!cp_token(t,'[') || !cp_run(t,&b,depth) || !cp_token(t,']')) return 1;
        if(!replay && f && fputc('\n',f)==EOF) return 1;
    }
    if(replay?!cp_end(f):f && fflush(f)!=0) return 1;
    int result=0;
    for(int n=7;n<=15;n+=2) if(!select || select==n) {
        const int v=cp_report(replay || !f?stdout:stderr,tally+(n-7)/2,n,depth,replay?"replayed family":"family");
        if(v==1) return 1;
        if(v==3) result=3;
    }
    return result;
}

static void cp_literal(unsigned mask,int i,int j) {
    if(mask==D5CP_BOTH) fputs("true",stdout);
    else if(!mask) fputs("false",stdout);
    else printf("(%s s%d s%d)",mask==D5CP_SAME?"=":"xor",i,j);
}
/* Export only the discrete consequence of the verified geometry.
   Keep both alternative witness positions in the Boolean formula. */
static int cp_smt(const D5CPBox *b) {
    D5CPSigns s;
    const D5CPLimits limits=cp_limits(b->n);
    const int r=d5cp_contract(b,limits,&s);
    if(r!=D5CP_PARITY && r!=D5CP_EXTREMA && r!=D5CP_OPEN) {
        fprintf(stderr,"no complete sign graph, geometric check returned %s\n",cp_name[r]);
        return 2;
    }
    puts("(set-logic QF_BV)");
    for(int i=0;i<s.rows;++i) printf("(declare-fun s%d () Bool)\n",i);
    for(int i=0;i<s.rows;++i) for(int j=0;j<i;++j) {
        uint64_t bit=UINT64_C(1)<<j;
        if(!((s.same[i]|s.opposite[i])&bit)) continue;
        fputs("(assert ",stdout);
        cp_literal(s.same[i]&bit?D5CP_SAME:D5CP_OPP,i,j);
        puts(")");
    }
    fputs("(assert (or false",stdout);
    for(int i=0;i<b->n;++i) for(int j=0;j<b->n;++j) {
        if(!s.small[i] || !s.large[j] || (i==j && limits.min_cap<=limits.max_floor)) continue;
        fputs("\n  (and ",stdout); cp_literal(s.small[i],i,(i+1)%b->n);
        fputc(' ',stdout); cp_literal(s.large[j],j,(j+1)%b->n); fputc(')',stdout);
    }
    puts("))\n(check-sat)\n(exit)");
    return fflush(stdout)?1:0;
}
/* Accept any binary prefix in the family tree. A rejected ancestor
   excludes only the requested subbox. Never promote a path to a family. */
static int cp_path(int n,const char *path,int depth) {
    D5CPBox box;
    const size_t len=strlen(path);
    if(!d5cp_root(&box,n) || !len || len>4096 || strspn(path,"01")!=len) return 2;
    if(!cp_premises(n)) return 1;
    CpTree t={0};
    t.limits=cp_limits(n);
    box.edge[0].lo=t.limits.max_floor;
    for(size_t k=0;k<len;++k) {
        D5CPSigns graph;
        const int r=d5cp_contract(&box,t.limits,&graph);
        if(r==D5CP_INVALID) return 1;
        if(r!=D5CP_OPEN) break;
        if(!cp_child(&box,k==0,path[k]=='1')) return 2;
    }
    if(!cp_run(&t,&box,depth)) return 1;
    return cp_report(stdout,&t,n,depth,"subbox");
}
static int cp_cli(int argc,char **argv) {
    if(argc==2 && !strcmp(argv[1],"--four-pole-controls")) return cp_controls()?0:1;
    int select=0,depth=0;
    if(argc==5 && !strcmp(argv[1],"--four-pole-path")) {
        if(!cp_arg(argv[2],7,15,&select) || !cp_arg(argv[4],0,CP_DEPTH,&depth)) return 2;
        return cp_path(select,argv[3],depth);
    }
    if(argc==4 && (!strcmp(argv[1],"--four-pole-cover") || !strcmp(argv[1],"--four-pole-emit"))) {
        if((strcmp(argv[2],"all") && (!cp_arg(argv[2],7,15,&select) || !d5cp_length(select))) ||
           !cp_arg(argv[3],0,CP_DEPTH,&depth)) return 2;
        return cp_cover(!strcmp(argv[1],"--four-pole-emit")?stdout:NULL,0,select,depth);
    }
    if(argc==3 && !strcmp(argv[1],"--four-pole-replay")) {
        FILE *f=d5_certificate_input(argv[2]);
        if(!f) return 2;
        int code=cp_cover(f,1,0,0);
        if(fclose(f)) return 1;
        if(code==1) fputs("INVALID four-pole replay\n",stderr);
        return code;
    }
    int smt=argc==3 && !strcmp(argv[1],"--four-pole-smt");
    if(smt || ((argc==3 || argc==4) && !strcmp(argv[1],"--four-pole-box"))) {
        if(argc==4 && !cp_arg(argv[3],0,CP_DEPTH,&depth)) return 2;
        FILE *f=d5_certificate_input(argv[2]);
        if(!f) return 2;
        D5CPBox b;
        int ok=cp_read_box(f,&b);
        if(fclose(f) || !ok) return 2;
        if(!cp_premises(b.n)) return 1;
        if(smt) return cp_smt(&b);
        CpTree t={0};
        t.limits=cp_limits(b.n);
        if(!cp_run(&t,&b,depth)) return 1;
        return cp_report(stdout,&t,b.n,depth,"subbox");
    }
    fputs("Expected --four-pole-controls, --four-pole-cover N|all DEPTH, --four-pole-emit N|all DEPTH, --four-pole-replay IN, --four-pole-box IN [DEPTH], --four-pole-path N BITS DEPTH or --four-pole-smt IN\n",stderr);
    return 2;
}
