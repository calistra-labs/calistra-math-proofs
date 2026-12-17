/* Independent ISO C11 checker for D5ArcSynthesis. The producer, SMT
   solver, SDP solver and SAT engine are outside the trusted base.
   See D5ArcProof.md and D5PairedArcs.md for the inequalities and the binary grammar. */
#define D5F_NO_REGISTRATION 1
#include "d5_exchange_families.h"
#include "d5_arc_proof.h"
#include "d5_gap_extension.h"
#include <limits.h>
#include <stdlib.h>
#ifdef CNC_D5_QUARTET_ROWS
#include "d5_placement_energy.h"
#endif
_Static_assert(CHAR_BIT==8 && INT_MAX==INT32_MAX && INT_MIN==INT32_MIN,
               "arc records require octets and 32-bit int");

typedef struct {uint64_t pos,neg;} Clause;
enum { MAX_CLAUSES=1000000, MAX_NODES=4000000 };
typedef struct {
    FILE *input;
    int fault,damaged,bad,target,clip_goal,squares,mapped,supports,nclauses,nodes,leaves,nsteps,orbits;
    unsigned long long words,bytes,partial,conditional,reweighted;
    int packed;
    size_t offset,filled;
    unsigned char buffer[16384];
} Replay;
static DaPoint tab[DA_END+1];
static Clause clauses[MAX_CLAUSES+1];
static Clause patterns[MAX_CLAUSES];
static unsigned char index_edges[MAX_CLAUSES];

/* Check the buffered suffix before testing EOF on the underlying stream.
   This rejects trailing data even when the last refill already read it. */
static int proof_end(Replay *r){
    return !r->bad&&r->offset==r->filled&&fgetc(r->input)==EOF&&!ferror(r->input);
}
static int packed_byte(Replay *r){
    if(r->offset==r->filled){
        r->offset=0;
        r->filled=fread(r->buffer,1,sizeof r->buffer,r->input);
        if(!r->filled)return EOF;
    }
    return r->buffer[r->offset++];
}
/* A packed piece keeps the four fixed-width header words.
   Every later signed word has exactly one ZigZag / ULEB128 image.
   Check the unused high bits before shifting the fifth byte. */
static int packed_word(Replay *r){
    uint32_t value=0;
    for(unsigned shift=0;shift<=28;shift+=7){
        int b=packed_byte(r);
        if(b==EOF || (shift==28&&b>15) || (shift&&b==0)){
            r->bad=1;
            return 0;
        }
        value|=((uint32_t)b&127u)<<shift;
        if(b<128){
            ++r->words;r->bytes+=1+shift/7;
            return (value&1u)?-1-(int)(value>>1):(int)(value>>1);
        }
    }
    r->bad=1;
    return 0;
}
static int next_word(Replay *r) {
    unsigned char b[4];
    if(r->packed)return r->bad?0:packed_word(r);
    if(r->bad || fread(b,1,4,r->input)!=4){r->bad=1;return 0;}
    ++r->words;r->bytes+=4;
    uint32_t u=(uint32_t)b[0]|((uint32_t)b[1]<<8)|((uint32_t)b[2]<<16)|((uint32_t)b[3]<<24);
    return u>INT32_MAX?-1-(int)(UINT32_MAX-u):(int)u;
}
/* Feed real byte streams through the same parser used for proofs.
   The first four rows cover truncation, an extra zero group, an
   out-of-range final payload and an unterminated five-byte value. */
static int check_packed_words(void){
    static const unsigned char values[][5]={
        {128},{129,0},{255,255,255,255,16},{128,128,128,128,128},
        {0},{1},{128,1},{254,255,255,255,15},{255,255,255,255,15}
    };
    static const unsigned char lens[]={1,2,5,5,1,1,2,5,5};
    static const int want[]={0,0,0,0,0,-1,64,INT_MAX,INT_MIN};
    for(int i=0;i<9;i++){
        Replay a={0};
        a.input=tmpfile();a.packed=1;
        if(!a.input)return 0;
        int ok=fwrite(values[i],1,lens[i],a.input)==lens[i]&&fseek(a.input,0,SEEK_SET)==0;
        if(ok){
            int v=next_word(&a);
            ok=!ferror(a.input)&&v==want[i]&&a.bad==(i<4)&&a.words==(unsigned)(i>=4)&&
               (i<4||proof_end(&a));
        }
        if(fclose(a.input)||!ok)return 0;
    }
    /* Force a two-byte word across a refill and leave a spare zero
       inside the second buffer, past the intended end of the stream. */
    Replay a={0};a.packed=1;
    a.input=tmpfile();
    if(!a.input)return 0;
    unsigned char b[sizeof a.buffer+2]={0};
    b[sizeof a.buffer-1]=128;b[sizeof a.buffer]=1;
    int ok=fwrite(b,1,sizeof b,a.input)==sizeof b&&!fseek(a.input,0,SEEK_SET);
    for(size_t i=1;ok&&i<sizeof a.buffer;i++)ok=next_word(&a)==0&&!a.bad;
    ok=ok&&next_word(&a)==64&&!proof_end(&a)&&next_word(&a)==0&&proof_end(&a);
    return !fclose(a.input)&&ok;
}
static uint64_t next_mask(Replay *r){
    uint64_t x=(uint32_t)next_word(r);
    return x|((uint64_t)(uint32_t)next_word(r)<<32);
}
static void sequence(Replay *r,int *a,int n) {
    for(int i=0;i<n;i++)a[i]=next_word(r);
}
static int box_tree(Replay *r,const DaGraph *g,const DaLinks *links,DaCell box,int level) {
    if(!da_tighten(g,&box))return 1;
    if(level>96 || ++r->nodes>MAX_NODES)return 0;
    int tag=next_word(r);
    if(tag==-2&&r->fault==22&&!r->damaged){tag=-3;r->damaged=1;}
    if(r->bad || tag<-2*(r->packed!=0) || tag>g->m)return 0;
    if(tag>0){
        int a=tag-1,x=next_word(r);
        if(r->bad || x<=box.lo[a] || x>=box.hi[a])return 0;
        DaCell low=box;low.hi[a]=x;box.lo[a]=x;
        return box_tree(r,g,links,low,level+1)&&box_tree(r,g,links,box,level+1);
    }
    DaWitness w={0};
    sequence(r,w.w,g->n);
    sequence(r,w.r,g->n*(g->n+1)/2);
    sequence(r,w.z,g->n);
    for(int i=0;i<links->n;i++)sequence(r,w.v[i],2);
    if(da_cubic(g)){
        sequence(r,w.r3,g->n*(g->n+1)/2);
        sequence(r,w.angle,da_angles(g));
        if(r->fault==5 && !r->damaged){w.r3[0]=-1;r->damaged=1;}
    }
    sequence(r,w.square,links->nq);
    if(tag<0){
        w.conditional=-tag;++r->conditional;
        if(tag==-2){
            ++r->reweighted;
            if(r->fault==23&&!r->damaged){w.w[0]=2*DA_W+1;r->damaged=1;}
        }
        sequence(r,w.alpha,g->n);
        sequence(r,w.lambda,g->n);
        w.blossom=next_word(r);
        if(r->fault==20&&!r->damaged){w.alpha[0]=-1;r->damaged=1;}
        if(r->fault==21&&!r->damaged){w.blossom=DA_Q+1;r->damaged=1;}
    }
    if(links->nq){
        r->squares=1;
        if(r->fault==18&&!r->damaged){w.square[0]=-1;r->damaged=1;}
    }
    if(r->fault==1 && !r->damaged){w.r[0]=-1;r->damaged=1;}
    if(r->fault==2 && !r->damaged){memset(w.w,0,sizeof w.w);r->damaged=1;}
    ++r->leaves;
    return !r->bad && da_check_energy(tab,g,links,&box,&w,
                r->clip_goal?r->clip_goal:r->target,r->clip_goal!=0);
}
static int insert_clause(Replay *r,uint64_t p,uint64_t n) {
    if((p&n) || r->nclauses>=MAX_CLAUSES)return 0;
    Clause c={p,n};
    clauses[++r->nclauses]=c;
    return 1;
}
/* Addition-only RUP fragment of LRAT. The angular certificates use
   one limb. Incidence proofs may have more than 64 variables. In each
   hint there must be exactly one free literal across ALL limbs, or
   none at the final conflict. No satisfied antecedent is admitted. */
/* Index the nonempty 64-bit words, once per validated clause. This index
   is local to the replay, including for each learned clause. Neither input
   nor proof is allowed to supply it. */
static void rup_words(unsigned char *index,const Clause *c,int stride){
    int count=0;
    for(int j=0;j<stride;j++)if(c[j].pos|c[j].neg)index[++count]=(unsigned char)j;
    index[0]=(unsigned char)count;
}
static int replay_rup(Replay *r,int variables,int outer,Clause *db,int stride,int count,
                      unsigned char *index){
    if(index)for(int i=1;i<=r->nclauses;i++)
        rup_words(index+(stride+1)*i,db+stride*i,stride);
    for(int line=1;line<=count;line++){
        int width=next_word(r);
        if(width<0||width>variables||(width==0)!=(line==count))return 0;
        Clause *row=db+stride*(r->nclauses+1);
        memset(row,0,sizeof(Clause)*(size_t)stride);
        for(int j=0;j<width;j++){
            int v=next_word(r);
            if(!v||v>variables||v< -variables)return 0;
            int k=(v<0?-v:v)-1;
            uint64_t b=UINT64_C(1)<<(k%64);
            Clause *a=&row[k/64];
            if((a->pos|a->neg)&b)return 0;
            if(v>0)a->pos|=b;else a->neg|=b;
        }
        int hints=next_word(r);
        if(hints<1||hints>variables-width+1)return 0;
        Clause fixed[DG_ROOT_WORDS];
        for(int h=0;h<stride;h++){
            fixed[h].pos=row[h].neg;fixed[h].neg=row[h].pos;
        }
        for(int i=0;i<hints;i++){
            int id=next_word(r);
            if(r->fault==(outer?6:3)&&!r->damaged){id=r->nclauses+1;r->damaged=1;}
            if(id<1||id>r->nclauses)return 0;
            int forced=0;
            const unsigned char *live=index?index+(stride+1)*id:NULL;
            int length=live?live[0]:stride;
            const Clause *hint=db+id*stride;
            for(int slot=0;slot<length;slot++){
                int j=live?live[slot+1]:slot;
                Clause c=hint[j],a=fixed[j];
                if((c.pos&a.pos)||(c.neg&a.neg))return 0;
                uint64_t u=(c.pos&~a.neg)|(c.neg&~a.pos);
                if(!u)continue;
                if(forced||(u&(u-1)))return 0;
                forced=1;
                fixed[j].pos|=u&c.pos;fixed[j].neg|=u&c.neg;
            }
            if(forced!=(i+1<hints))return 0;
        }
        if(r->bad)return 0;
        ++r->nclauses;++r->nsteps;
        if(index)rup_words(index+(stride+1)*r->nclauses,row,stride);
    }
    return 1;
}
static int rup_checked_count(Replay *r,int variables,int outer,Clause *db,int stride,int count,int limit){
    if(variables<1||stride<1||stride>DG_ROOT_WORDS||variables>64*stride||
       count<1||count>limit-r->nclauses)return 0;
    unsigned char *index=NULL;
    if(stride>=4){
        index=malloc((size_t)(stride+1)*(1+r->nclauses+count));
        if(!index)return 0;
    }
    int ok=replay_rup(r,variables,outer,db,stride,count,index);
    free(index);
    return ok;
}
static int check_rup(Replay *r,int variables,int outer,Clause *db,int stride){
    return rup_checked_count(r,variables,outer,db,stride,next_word(r),MAX_CLAUSES);
}
static int lrat(Replay *r,int variables,int outer){
    return check_rup(r,variables,outer,clauses,1);
}
static int permutation(Replay *r,const DaGraph *g,int *p) {
    uint32_t seen=0;
    sequence(r,p,g->n);
    if(r->fault==4 && !r->damaged){p[1]=p[0];r->damaged=1;}
    for(int j=0;j<g->n;j++){
        if(p[j]<0 || p[j]>=g->n || (seen&(1u<<p[j])))return 0;
        seen|=1u<<p[j];
        for(int k=0;k<j;k++)if(da_colour(g,j,k)!=da_colour(g,p[j],p[k]))return 0;
    }
    return 1;
}
static int check_graph(Replay *r,DaGraph *g) {
    if(!da_admissible(g) || next_word(r)!=g->mask)return 0;
    if(g->loose>=3){
        g->nodd=next_word(r);
        if(g->nodd<1 || g->nodd>DA_ODD)return 0;
        for(int i=0;i<g->nodd;i++){
            uint32_t mask=(uint32_t)next_word(r);
            if(r->fault==11 && !r->damaged){mask=1;r->damaged=1;}
            if(!da_odd(g,mask))return 0;
            g->odd[i]=mask;
        }
        r->supports+=g->nodd;
    }
    int ns=next_word(r),edge[DA_SYM][DA_M];
    if(ns<1 || ns>DA_SYM)return 0;
    for(int i=0;i<ns;i++){
        int p[DA_N];
        if(!permutation(r,g,p))return 0;
        for(int j=0;j<g->m;j++)edge[i][j]=g->id[p[g->u[j]]][p[g->v[j]]]-1;
    }
    r->nclauses=r->nodes=r->leaves=r->orbits=r->nsteps=0;
    for(int i=0;i<g->m;i++)for(int j=0;j<i;j++)if(da_touch(g,i,j))
        if(!insert_clause(r,0,(1u<<i)|(1u<<j)))return 0;
    const uint32_t all=(1u<<g->m)-1;
    for(;;){
        int tag=next_word(r);
        if(r->bad || tag==INT_MIN || (tag<0 && g->loose<2))return 0;
        if(!tag)break;
        uint32_t bits=(uint32_t)((tag<0?-tag:tag)-1),weak=all^bits;
        Clause images[DA_SYM];
        if(tag<0){
            weak=(uint32_t)next_word(r);
            if(r->fault==10 && !r->damaged){weak|=1u<<g->m;r->damaged=1;}
            if((weak|bits)==all)return 0;
            ++r->partial;
        }
        DaLinks links;DaCell box={{0},{0}};
        if(!da_cube(g,bits,weak,&links,&box)||!box_tree(r,g,&links,box,0))return 0;
        ++r->orbits;
        int n=0;
        for(int i=0;i<ns;i++){
            Clause image={0,0};
            for(int j=0;j<g->m;j++){
                if((bits>>j)&1u)image.neg|=1u<<edge[i][j];
                if((weak>>j)&1u)image.pos|=1u<<edge[i][j];
            }
            int j=0;
            while(j<n&&(images[j].neg!=image.neg || images[j].pos!=image.pos))++j;
            if(j<n)continue;
            images[n++]=image;
            if(!insert_clause(r,image.pos,image.neg))return 0;
        }
    }
    int inputs=r->nclauses;
    if(!lrat(r,g->m,0))return 0;
    if(!r->fault)printf("ARC k=%d shape=%d orbits=%d nodes=%d leaves=%d input=%d lrat=%d\n",
           g->k,g->mask,r->orbits,r->nodes,r->leaves,inputs,r->nsteps);
    return 1;
}
/* The outer SAT variables encode all ring-to-pair and pair-to-pair
   incidences. Exact graph clauses require an inner angular proof.
   A witnessed shorter cycle excludes all supersets of its edges. */
static int paired_graphs(Replay *r,const DaSpace *s,int *checked,int joint) {
    int incidents=0;
    int ns=next_word(r),p[DA_SYM][DA_N],used=0,nice=0,remaps=0;
    DaGraph previous={0};
    const uint64_t all=(UINT64_C(1)<<s->m)-1;
    if(ns<1 || ns>DA_SYM)return 0;
    for(int i=0;i<ns;i++)if(!permutation(r,&s->core,p[i]))return 0;
    for(;;){
        int more=next_word(r);
        if(r->bad || more<0 || more>3)return 0;
        if(!more)break;
        uint64_t bits,omit=0;
        if(more==3){
            int image[DA_N];
            sequence(r,image,s->core.n);
            if(r->fault==8 && !r->damaged){image[0]=image[1];r->damaged=1;}
            if(!da_relabel(s,&previous,image,&bits,&omit))return 0;
            ++remaps;
        }else if(more==2){
            int len=s->core.loose?next_word(r):5;
            int image[DA_N];
            sequence(r,image,s->core.n);
            if(r->fault==7 && !r->damaged){image[0]=image[1];r->damaged=1;}
            if(!da_shorter(s,len,image,&bits))return 0;
            ++nice;
        }else{
            bits=next_mask(r);
            if(s->core.loose){
                omit=next_mask(r);
                if(r->fault==9 && !r->damaged){omit|=UINT64_C(1)<<s->m;r->damaged=1;}
            }
            if(!da_instance(s,bits,omit,&previous))return 0;
            if(joint&&da_incident_edges(&previous)){
                ++incidents;
                if(r->fault==12&&!r->damaged){
                    previous.may_drop=(UINT64_C(1)<<previous.m)-1;
                    r->damaged=1;
                    if(!da_incident_edges(&previous))return 0;
                }
            }else{
                if(joint&&r->fault==13&&previous.exposed){
                    previous.exposed=0;
                    r->damaged=1;
                }
                if(!check_graph(r,&previous))return 0;
            }
            ++*checked;
        }
        int start=used;
        for(int i=0;i<ns;i++){
            uint64_t y,d;
            if(!da_image(s,p[i],bits,&y) || !da_image(s,p[i],omit,&d))return 0;
            Clause q={more==2?0:all^y,y&~d};
            int j=start;
            while(j<used && (patterns[j].pos!=q.pos || patterns[j].neg!=q.neg))++j;
            if(j<used)continue;
            if(used>=MAX_CLAUSES)return 0;
            patterns[used++]=q;
        }
    }
    r->nclauses=r->nsteps=0;
    for(int i=0;i<s->count;i++)if(!insert_clause(r,0,s->tri[i]))return 0;
    if(s->core.n==s->core.k+4)for(int i=0;i<16;i++)if(!insert_clause(r,s->reach[i],0))return 0;
    /* Some paired endpoint touches the ring. Relabel the two parts
       independently so this edge is (0,k), the first variable. */
    if(s->core.loose && (s->id[0][s->core.k]!=1 || !insert_clause(r,1,0)))return 0;
    for(int i=0;i<used;i++)if(!insert_clause(r,patterns[i].pos,patterns[i].neg))return 0;
    int inputs=r->nclauses;
    if(!lrat(r,s->m,1))return 0;
    printf("INCIDENCE options=%d graphs=%d shorter=%d remaps=%d clauses_added=%d input=%d lrat=%d\n",
           s->m,*checked,nice,remaps,used,inputs,r->nsteps);
    if(joint){
        if(!incidents||incidents==*checked)return 0;
        printf("INCIDENT_COVER exposed=%d angular=%d\n",incidents,*checked-incidents);
    }
    r->mapped=remaps;
    return 1;
}
/* For z=x^2 in [2/10,1], the degree-four polynomials J'(x)/x
   and J''(x) are positive. Check every Bernstein coefficient on
   [a/10,(a+1)/10] in units 1/(12 * 10000 * denominator). */
static int curvature(void) {
    const int choose[5][5]={{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1}};
    const int p[3][6]={{-384,1920},{192,-2688,4032},
                      {-63,4095,-40950,139230,-188955,88179}};
    const DaInt D=INT64_C(4764291264);
    if(223326153LL*1536!=72*D)return 0;
    for(int j=0;j<=5;j++)
        if(72*da_polynomial[j]!=(j?0:10542153LL*1536)+88127000LL*p[0][j]+
            100000000LL*p[1][j]+24657000LL*p[2][j])return 0;
    /* Pay for linear interpolation on compatible nonedges by
       bounding |J''| on [-1/2,1/2] directly in the power basis. */
    DaInt compatible=0;
    for(int j=1;j<=5;j++)
        compatible+=da_abs(da_polynomial[j])*(2*j)*(2*j-1)*(1<<(10-2*j));
    if(compatible>=40*256*D)return 0;
    /* The derivative test below proves monotonicity from t=1/2 up.
       Bound J(1/2) exactly before allowing the clipped correction. */
    DaInt at_half=0;
    for(int j=0;j<=5;j++)at_half+=da_polynomial[j]*(1LL<<(10-2*j));
    if(at_half*DA_S<=-1024*D || at_half>0)return 0;
    for(int a=2;a<10;a++)for(int t=1;t<=2;t++)for(int j=0;j<=4;j++){
        DaInt value=0;
        for(int i=0;i<=4;i++)for(int h=0;h<=i&&h<=j;h++){
            DaInt q=choose[i][h]*choose[j][h]*(12/choose[4][h]);
            for(int b=h;b<i;b++)q*=a;
            for(int b=i;b<4;b++)q*=10;
            value+=q*(2*i+2)*(t==1?1:2*i+1)*da_polynomial[i+1];
        }
        if(value<0 || value>120000*D*(t==1?8:91))return 0;
    }
    return 1;
}
static int prefix[d5f_scale+1];
static int premises(int k,int two) {
    int z[42]={0},budget=0;
    unsigned long long n2=0,n3=0;
    D5fPair3Ctx c={0};
    const int coeff[5]={88127,100000,0,0,24657};
    if(!curvature() || !d5p3_init(&c,z))return 0;
    int ok=c.unon[1]==-10542153 && c.f1[1]==212784000 &&
        !memcmp(d5p3_certs[1].c,coeff,sizeof coeff) &&
        d5m_prefix(&c,1,prefix,&budget) && budget==2118412 &&
        d5m_star(prefix,2,101100,0,&n2) && d5m_star(prefix,3,102020,0,&n3);
    for(int d=4;ok&&two&&d<=(two>=2?5:k/2+2);d++){
        unsigned long long n;
        ok=d5m_star(prefix,d,da_cap(d)/10,0,&n);
        if(ok)printf("ARC degree=%d star=%d nodes=%llu\n",d,da_cap(d)/10,n);
    }
    d5p3_free(&c);
    if(ok)printf("ARC budget=%d star2=101100 nodes=%llu star3=102020 nodes=%llu\n",budget,n2,n3);
    return ok;
}
static int da_number(const char *p) {
    int n=0;
    if(!*p)return -1;
    while(*p){
        if(*p<'0'||*p>'9'||n>100000)return -1;
        n=n*10+(*p++-'0');
    }
    return n;
}
/* An index is a complete finite cover. Its graph clauses describe
   obligations for later angular proofs and never prove a price. */
static int class_index(Replay *r,const DaSpace *s,int *graphs,int *cuts){
    uint64_t all=(UINT64_C(1)<<s->m)-1;
    int better=0,mixed=0,shorter=0;
    for(int i=0;i<s->count;i++)if(!insert_clause(r,0,s->tri[i]))return 0;
    if(s->core.n==s->core.k+4)
        for(int i=0;i<16;i++)if(!insert_clause(r,s->reach[i],0))return 0;
    if(s->id[0][s->core.k]!=1||!insert_clause(r,1,0))return 0;
    for(;;){
        int tag=next_word(r);
        if(r->bad)return 0;
        if(!tag)break;
        uint64_t yes=0,no=0;
        if(tag==1){
            uint64_t edges=next_mask(r);
            uint64_t omit=next_mask(r);
            if(r->fault==9&&!r->damaged){omit|=UINT64_C(1)<<s->m;r->damaged=1;}
            DaGraph g;
            if(!da_instance(s,edges,omit,&g)||!da_admissible(&g))return 0;
            yes=edges^omit;no=all^edges;
            mixed+=omit!=0;
            if(*graphs>=MAX_CLAUSES)return 0;
            patterns[*graphs].pos=edges;patterns[*graphs].neg=omit;
            index_edges[*graphs]=(unsigned char)g.m;
            ++*graphs;
        }else if(tag==2){
            int p[DA_N];
            yes=next_mask(r);no=next_mask(r);
            sequence(r,p,s->core.n);
            if(r->fault==4&&!r->damaged){p[0]=p[1];r->damaged=1;}
            if(r->fault==14&&!r->damaged){yes=no=0;r->damaged=1;}
            if(!da_promotes(s,p,yes,no))return 0;
            ++better;
        }else if(tag==3){
            int t=next_word(r);
            unsigned reach=(unsigned)next_word(r);
            if(r->fault==15&&!r->damaged){reach=0;r->damaged=1;}
            no=da_exit(s,t,reach);
            if(!no)return 0;
            ++*cuts;
        }else if(tag==4){
            int p[DA_N],len=next_word(r);
            sequence(r,p,s->core.n);
            if(r->fault==19&&!r->damaged){p[0]=p[1];r->damaged=1;}
            if(!da_shorter(s,len,p,&yes))return 0;
            ++shorter;
        }else return 0;
        if(r->bad||!insert_clause(r,no,yes))return 0;
    }
    int inputs=r->nclauses;
    if(!*graphs||!lrat(r,s->m,1))return 0;
    if(!r->fault)printf("CLASS graphs=%d mixed=%d lex=%d exits=%d shorter=%d inputs=%d lrat=%d\n",
        *graphs,mixed,better,*cuts,shorter,inputs,r->nsteps);
    return 1;
}
/* The independent ISO C checker only needs a read-only byte stream. */
static FILE *open_proof(const char *path){return fopen(path,"rb");}
static int read_index(int k,int pairs,const char *name,int fault,int *cuts,int *obligations){
    DaSpace s;
    if(!da_catalogue(&s,k,pairs))return 2;
    s.core.loose=3;
    Replay r={0};
    r.input=open_proof(name);
    if(!r.input)return 1;
    r.fault=fault;
    int graphs=0;*cuts=0;
    int ok=next_word(&r)==DA_CLASSES&&next_word(&r)==k&&next_word(&r)==pairs&&
           class_index(&r,&s,&graphs,cuts)&&proof_end(&r);
    if(fclose(r.input))return 1;
    if(fault)return !ok&&r.damaged&&!r.bad?4:1;
    if(!ok){
        fprintf(stderr,"REJECT index word=%llu graphs=%d clauses=%d\n",r.words,graphs,r.nclauses);
        return 1;
    }
    if(obligations)*obligations=graphs;
    printf("CLASS verified_index k=%d order=%d obligations=%d angular_proofs=0 words=%llu\n",
        k,k+2*pairs,graphs,r.words);
    return 0;
}
static int check_index(int argc,char**argv){
    if((argc!=5&&argc!=6)||(argc==6&&strcmp(argv[5],"--controls")&&strcmp(argv[5],"--incident")&&strcmp(argv[5],"--rows")))return 2;
    int k=da_number(argv[2]),pairs=da_number(argv[4]),exits=0;
    int count=0;
    int rc=read_index(k,pairs,argv[3],0,&exits,&count);
    if(rc||argc==5)return rc;
    if(!strcmp(argv[5],"--incident")){
        DaSpace s;
        if(k+2*pairs!=11||!da_catalogue(&s,k,pairs))return 2;
        int direct=0,by[6]={0};
        for(int i=0;i<count;i++){
            DaGraph g;
            if(!da_instance(&s,patterns[i].pos,patterns[i].neg,&g))return 1;
            if(da_incident_edges(&g)){++direct;continue;}
            int n=0;
            for(uint64_t w=g.exposed;w;w&=w-1)++n;
            if(n>5)return 1;
            ++by[n];
            printf("RESIDUAL %d %llu %llu %d %d\n",i+1,(unsigned long long)patterns[i].pos,
                   (unsigned long long)patterns[i].neg,g.m,n);
        }
        printf("INCIDENT_INDEX total=%d direct=%d pending=%d exposed_matching=%d,%d,%d,%d,%d,%d\n",
               count,direct,count-direct,by[0],by[1],by[2],by[3],by[4],by[5]);
        if(fflush(stdout)||ferror(stdout))return 1;
        return direct==count?0:3;
    }
    if(!strcmp(argv[5],"--rows")){
        for(int i=0;i<count;i++)printf("INDEX %d %llu %llu\n",i+1,
            (unsigned long long)patterns[i].pos,(unsigned long long)patterns[i].neg);
        return fflush(stdout)||ferror(stdout)?1:0;
    }
    const int faults[]={4,6,9,14,15};
    int n=exits?5:4;
    for(int i=0;i<n;i++)if(read_index(k,pairs,argv[3],faults[i],&exits,NULL)!=4)return 1;
    if(k>5&&read_index(k,pairs,argv[3],19,&exits,NULL)!=4)return 1;
    int tests=n+(k>5);
    printf("CLASS controls=%d/%d rejected=nonbijection,index_hint,invalid_optional_mask,empty_comparison%s%s\n",
           tests,tests,n==5?",empty_reach":"",k>5?",damaged_shorter":"");
    return 0;
}
/* Join independently generated pieces by exact graph identity.
   The index has already passed LRAT. One-based record IDs are only
   for lookup, never a substitute for comparing both masks. */
static int piece(Replay *r,const DaSpace *s,int obligations,int *done){
    int magic=next_word(r);
    int packed=magic==DA_PACKED;
    if(packed)magic=DA_STAR;
    if((magic!=DA_PIECE&&magic!=DA_SQUARE&&magic!=DA_STAR)||next_word(r)!=s->core.k||
       next_word(r)!=(s->core.n-s->core.k)/2||next_word(r)!=r->target)return 0;
    r->packed=packed;
    for(;;){
        int id=next_word(r);
        if(r->bad)return 0;
        if(!id)return 1;
        if(r->fault==16&&!r->damaged){id=obligations+1;r->damaged=1;}
        if(id<1||id>obligations)return 0;
        uint64_t bits=next_mask(r);
        uint64_t omit=next_mask(r);
        if(r->fault==17&&!r->damaged){bits|=UINT64_C(1)<<s->m;r->damaged=1;}
        uint64_t expected=patterns[id-1].neg;
        if(r->fault)expected&=~(UINT64_C(1)<<63);
        if(r->bad||patterns[id-1].pos!=bits||expected!=omit)return 0;
        DaGraph g;
        if(!da_instance(s,bits,omit,&g))return 0;
        g.loose=magic==DA_STAR?5:magic==DA_SQUARE?4:3;
        if(!check_graph(r,&g))return 0;
        patterns[id-1].neg|=UINT64_C(1)<<63;
        ++*done;
    }
}
/* Split one immutable index between two replay hosts. An interval is
   half-open in the producer's schedule, never in solver variable order.
   Index validation and all angular checks precede the comparison. */
static int check_partition(int n,int side,int count,char **bounds){
    if(count<2 || count%2 || (side!=0&&side!=1))return 0;
    int end=0,total=0;
    for(int j=0;j<count;j+=2){
        int lo=da_number(bounds[j]),hi=da_number(bounds[j+1]);
        if(lo<end || (j && lo==end) || hi<=lo || hi>n)return 0;
        end=hi;
        total+=hi-lo;
    }
    if(total>=n)return 0;
    unsigned char *listed=calloc((size_t)n,1);
    if(!listed)return 0;
    for(int j=0;j<count;j+=2){
        int lo=da_number(bounds[j]),hi=da_number(bounds[j+1]);
        memset(listed+lo,1,(size_t)(hi-lo));
    }
    int next[DA_M+1]={0};
    for(int i=0;i<n;i++)++next[index_edges[i]];
    int base=0;
    for(int m=DA_M;m>=0;m--){
        int q=next[m];
        next[m]=base;
        base+=q;
    }
    int ok=1;
    for(int i=0;i<n;i++){
        int pos=next[index_edges[i]]++;
        if((int)(patterns[i].neg>>63)!=(listed[pos]==side)){ok=0;break;}
    }
    free(listed);
    return ok;
}
static int check_pieces(int argc,char**argv){
    if(argc<7)return 2;
    int k=da_number(argv[2]),price=da_number(argv[3]),pairs=da_number(argv[5]);
    int controls=!strcmp(argv[6],"--controls"),first=6+controls;
    int rows=argc>first&&!strcmp(argv[first],"--rows");
    first+=rows;
    int side=-1,from=0,count=0;
    if(argc>first&&!strcmp(argv[first],"--partition")){
        if(argc-first<6)return 2;
        side=da_number(argv[first+1]);
        if(side!=0&&side!=1)return 2;
        first+=2;from=first;
        while(first<argc&&strcmp(argv[first],"--"))++first;
        count=first-from;
        if(first>=argc||count<2||count%2)return 2;
        ++first;
    }
    if(argc<=first||price<1||price>1000000)return 2;
    int obligations=0,cuts=0;
    int rc=read_index(k,pairs,argv[4],0,&cuts,&obligations);
    if(rc)return rc;
    DaSpace s;
    if(!da_space(&s,k,k+2*pairs)||!premises(k,4))return 1;
    s.core.loose=3;
    da_table(tab);
    int done=0,touched=0;
    unsigned long long words=0,bytes=0,conditional=0,reweighted=0;
    for(int i=first;i<argc;i++){
        int before=done;
        Replay r={0};r.target=price;
        r.input=open_proof(argv[i]);if(!r.input)return 1;
        int ok=piece(&r,&s,obligations,&done)&&proof_end(&r);
        if(fclose(r.input))return 1;
        if(!ok){
            fprintf(stderr,"REJECT piece=%d word=%llu graphs=%d\n",i-first,r.words,done);
            return 1;
        }
        words+=r.words;bytes+=r.bytes;
        for(int group=0;controls&&group<2;group++){
            if(group?reweighted||!r.reweighted:conditional||!r.conditional)continue;
            for(int t=20+2*group;t<=21+2*group;t++){
                Replay changed={0};int dummy=0;
                changed.target=price;changed.fault=t;
                changed.input=open_proof(argv[i]);if(!changed.input)return 1;
                int status=piece(&changed,&s,obligations,&dummy);
                if(fclose(changed.input)||status||changed.bad||!changed.damaged)return 1;
            }
            if(group)puts("REWEIGHTED controls=2/2 rejected=unknown_tag,oversize_mass");
            else puts("CONDITIONAL controls=2/2 rejected=negative_star,large_blossom");
        }
        conditional+=r.conditional;reweighted+=r.reweighted;
        if(controls&&!touched&&done>before){
            if(r.packed){
                if(!check_packed_words())return 1;
                puts("PACKED controls=9/9 invalid=4 boundaries=5");
                puts("PACKED stream=2/2 refill=1 trailing=1");
            }
            /* First check that the same file is rejected a second time.
               Only negative replays ignore the accepted flag. */
            int dummy=0;
            Replay d={0};d.target=price;
            d.input=open_proof(argv[i]);if(!d.input)return 1;
            ok=piece(&d,&s,obligations,&dummy);
            if(fclose(d.input)||ok||d.bad||dummy)return 1;
            if(r.packed){
                Replay wrong={0};
                wrong.target=price==1000000?price-1:price+1;
                wrong.input=open_proof(argv[i]);if(!wrong.input)return 1;
                ok=piece(&wrong,&s,obligations,&dummy);
                if(fclose(wrong.input)||ok||wrong.bad||dummy||wrong.words!=4)return 1;
                if(r.partial){
                    Replay weak={0};weak.target=price;weak.fault=10;
                    weak.input=open_proof(argv[i]);if(!weak.input)return 1;
                    ok=piece(&weak,&s,obligations,&dummy);
                    if(fclose(weak.input)||ok||weak.bad||!weak.damaged)return 1;
                }
                printf("PACKED framing=%d/%d rejected=wrong_target%s\n",
                       1+(r.partial!=0),1+(r.partial!=0),r.partial?",invalid_weak_mask":"");
            }
            int faults[]={1,3,4,5,11,16,17,18};
            for(int j=0;j<7+r.squares;j++){
                Replay f={0};f.fault=faults[j];f.target=price;
                f.input=open_proof(argv[i]);if(!f.input)return 1;
                if(!piece(&f,&s,obligations,&dummy)&&f.damaged&&!f.bad)++touched;
                if(fclose(f.input))return 1;
            }
            if(touched!=7+r.squares)return 1;
            printf("PIECES controls=%d/%d rejected=diagonal,hint,permutation,cubic,support,index,edges,duplicate%s\n",
                   touched+1,touched+1,r.squares?",negative_square":"");
        }
    }
    if(controls&&!touched)return 1;
    if(conditional)printf("CONDITIONAL leaves=%llu\n",conditional);
    if(reweighted)printf("REWEIGHTED leaves=%llu\n",reweighted);
    if(side>=0){
        if(!check_partition(obligations,side,count,argv+from)){
            fprintf(stderr,"REJECT partition side=%d graphs=%d\n",side,done);
            return 1;
        }
        if(controls){
            patterns[0].neg^=UINT64_C(1)<<63;
            int accepted=check_partition(obligations,side,count,argv+from);
            patterns[0].neg^=UINT64_C(1)<<63;
            if(accepted)return 1;
            puts("PARTITION controls=1/1 rejected=changed_membership");
        }
    }
    if(rows)for(int i=0;i<obligations;i++)if(patterns[i].neg>>63)
        printf("PROVED %d %llu %llu\n",i+1,(unsigned long long)patterns[i].pos,
               (unsigned long long)(patterns[i].neg^(UINT64_C(1)<<63)));
    if(fflush(stdout)||ferror(stdout))return 1;
    printf("PIECES verified=%d obligations=%d pending=%d words=%llu bytes=%llu\n",done,obligations,obligations-done,words,bytes);
    if(side>=0){
        printf("PARTITION checked side=%d target=%d/100000 graphs=%d total=%d\n",
               side,price,done,obligations);
        return fflush(stdout)||ferror(stdout)?1:0;
    }
    if(done!=obligations)return 3;
    printf("VERIFIED k=%d order=%d target=%d/100000 graphs=%d\n",k,k+2*pairs,price,done);
    return fflush(stdout)||ferror(stdout)?1:0;
}
enum { HAS_REMAP=1, HAS_SQUARE=2 };
static int replay(int k,int mask,int target,const char *path,int fault,int two,int *features,int clip_goal) {
    DaGraph g={0};
    DaSpace space;
    Replay r={0};r.target=target;r.fault=fault;r.clip_goal=clip_goal;
    int simple=two==4&&mask<=1;
    if(simple){
        if(mask<0 || (mask?!da_graph(&g,k,2):!da_ring(&g,k)))return 2;
    }else if(two>=2){
        if((mask!=2 && !(mask==3 && k==5)) || !da_space(&space,k,k+2*mask))return 2;
        if(two==5&&(mask!=2||(k!=5&&k!=7)))return 2;
        if(two==5&&space.core.n==11){
            const DaInt a=1024*1024-248*248,b=1024*1024+248*248;
            if(DA_G%1024||24*a*a>=19*b*b||DA_EXPOSED>=DA_STRONG||
               !da_exposed_mass(0)||!da_exposed_mass(1))return 1;
        }
        space.core.loose=two==5?(space.core.n==11?5:2):two-1;
    }else if(two?(mask||!da_space(&space,k,k+4)):!da_graph(&g,k,mask?mask:2))return 2;
    r.input=open_proof(path);
    if(!r.input){fprintf(stderr,"REJECT opening input\n");return 1;}
    int ok=next_word(&r)==(two==5?DA_INCIDENT:two==4?DA_PARITY:two==3?DA_CUBES:two==2?DA_SUBGRAPHS:two?DA_PAIRS:DA_MAGIC) && next_word(&r)==k && next_word(&r)==r.target &&
           next_word(&r)==mask;
    const int shapes[5]={2,3,4,5,7};
    int checked=0;
    if(simple){
        for(int i=0;ok&&i<(mask?5:1);i++){
            ok=mask?da_graph(&g,k,shapes[i]):da_ring(&g,k);
            g.loose=3;
            if(ok)ok=check_graph(&r,&g);
            if(ok)++checked;
        }
    }else if(two)ok=ok && paired_graphs(&r,&space,&checked,two==5);
    else for(int i=0;i<5&&ok;i++)if(!mask || mask==shapes[i]){
        ok=da_graph(&g,k,shapes[i]) && check_graph(&r,&g);
        if(ok)checked++;
    }
    if(!proof_end(&r))ok=0;
    if(fclose(r.input)!=0 || (two?checked<1:checked!=(mask?1:5)))ok=0;
    if(!ok){
        if(r.fault && r.damaged && !r.bad)return 4;
        fprintf(stderr,"REJECT shape=%d word=%llu nodes=%d leaves=%d inputs_and_steps=%d steps=%d fault=%d applied=%d\n",
            g.mask,r.words,r.nodes,r.leaves,r.nclauses,r.nsteps,r.fault,r.damaged);
        return 1;
    }
    if(r.fault){fprintf(stderr,"CONTROL FAILED\n");return 3;}
    *features=(r.mapped?HAS_REMAP:0)|(r.squares?HAS_SQUARE:0);
    if(two==4||(two==5&&k+2*mask==11))printf("PARITY supports=%d partial=%llu\n",r.supports,r.partial);
    if(two==3||two==5){
        if(!r.partial)return 1;
        printf("CUBES partial=%llu\n",r.partial);
    }
    printf("%s k=%d order=%d target=%d/100000 shapes=%d mask=%d words=%llu\n",
           clip_goal?"VERIFIED clipped":two==5?(k+2*mask==11?"VERIFIED shallow_exposure_or_supply":"VERIFIED exposure_or_supply"):"VERIFIED",
           k,k+(two>=2?2*mask:two?4:2),clip_goal?clip_goal:r.target,checked,mask,r.words);
    return 0;
}
#include "d5_gap_replay.inc"
#include "d5_root_replay.inc"
#include "d5_detour_cover.h"
#include "d5_detour_replay.inc"
#ifdef CNC_D5_QUARTET_ROWS
/* This mode certifies a restriction on the blocks, not a kissing
   number. A signed whole-component proof alone cannot be glued. */
static int block_obstruction(int argc,char **argv){
    extern int cnc_d5_clipped_blocks(const int lower[10]);
    static const struct { int k,pairs,format,header,bound; } cases[]={
        {5,0,4,298450,296200},{5,1,4,397150,394000},{7,0,4,392040,391000},
        {5,2,3,490000,485000},{7,1,4,489300,485000},{9,0,4,495000,485000}
    };
    if(argc!=8)return 2;
    if(!da_angle_table_ok())return 1;
    da_table(tab);
    int lower[10]={0};
    for(int j=0;j<6;j++){
        int k=cases[j].k,n=k+2*cases[j].pairs,kind=cases[j].format,features=0;
        if(!premises(k,kind)||replay(k,cases[j].pairs,cases[j].header,
               argv[j+2],0,kind,&features,cases[j].bound))return 1;
        if(!lower[n]||cases[j].bound<lower[n])lower[n]=cases[j].bound;
    }
    return cnc_d5_clipped_blocks(lower);
}
#endif
int main(int argc,char **argv) {
#ifdef CNC_D5_QUARTET_ROWS
    if(argc>1&&!strcmp(argv[1],"--blocks-43"))return block_obstruction(argc,argv);
#endif
    if(argc==3&&!strcmp(argv[1],"--root-theta"))return d5_theta_replay(argv[2]);
    /* Explicit graph models bound what the two lifted moments can decide. */
    if(argc==3&&!strcmp(argv[1],"--abstract-placements"))return d5_detour_check(argv[2],-1,3);
    if(argc==5&&!strcmp(argv[1],"--joint-eleven")){
        int mapped=0;
        if(!da_angle_table_ok()||!premises(5,4)||!premises(7,5))return 1;
        da_table(tab);
        if(replay(5,0,298450,argv[3],0,4,&mapped,0)||
           replay(7,2,587850,argv[4],0,5,&mapped,0))return 1;
        return d5_detour_check(argv[2],-1,5);
    }
    if(argc==6&&!strcmp(argv[1],"--joint-nine")){
        int mapped=0;
        if(!da_angle_table_ok()||!premises(5,4)||!premises(7,4))return 1;
        da_table(tab);
        if(replay(5,1,397150,argv[3],0,4,&mapped,0)||
           replay(7,0,392040,argv[5],0,4,&mapped,0)||
           replay(5,2,494260,argv[4],0,5,&mapped,0))return 1;
        return d5_detour_check(argv[2],-1,4);
    }
    if(argc==3&&!strcmp(argv[1],"--joint-exposure"))return d5_detour_check(argv[2],-1,1);
    if(argc==3&&!strcmp(argv[1],"--detour-frontier"))return d5_detour_check(argv[2],-1,0);
    if(argc==3&&!strcmp(argv[1],"--root-forms")){
        RfClasses classes={0};
        int bound=-1;
        return rc_faces(argv[2],&bound,&classes);
    }
    if(argc==4&&!strcmp(argv[1],"--frame-barriers")){
        int bound=-1,status=rc_faces(argv[2],&bound,NULL);
        return status?status:d5_detour_check(argv[3],bound,2);
    }
    if((argc==3||argc==4)&&!strcmp(argv[1],"--root-faces")){
        int bound=-1,status=rc_faces(argv[2],&bound,NULL);
        if(status||argc==3)return status;
        return d5_detour_check(argv[3],bound,0);
    }
    if(argc==2&&!strcmp(argv[1],"--root-census")){
        RcCheck g={0};
        unsigned rep[RC_ORBITS];
        int size[RC_ORBITS];
        if(!rc_orbits(&g,rep,size))return 1;
        for(int i=0;i<RC_ORBITS;i++)
            printf("ROOT_FRAME index=%d word=%05x atoms=%d signs=%d\n",i,rep[i],rc_atom_count(rep[i]),size[i]);
        return 0;
    }
    if(argc>1&&!strcmp(argv[1],"--root-cells"))return rc_run(argc,argv);
    int transfer=0,both=0,exchange=argc>1&&!strcmp(argv[1],"--shadows")?2:
        argc>1&&!strcmp(argv[1],"--exchanges");
#ifdef CNC_D5_QUARTET_ROWS
    int two_fives=argc>1&&!strcmp(argv[1],"--exposed-pentagons-41");
    int seven=two_fives||(argc>1&&!strcmp(argv[1],"--exposed-seven-41"));
    int mixed=seven||(argc>1&&!strcmp(argv[1],"--mixed-rings-41"));
    int energy=mixed||(argc>1&&!strcmp(argv[1],"--pentagon-energy-41"));
    int twins=energy||(argc>1&&!strcmp(argv[1],"--twins-41"));
    int coupled=twins||(argc>1&&!strcmp(argv[1],"--coupled-41"));
    int ear=coupled||(argc>1&&!strcmp(argv[1],"--ear-41"));
    int exposed=ear||(argc>1&&!strcmp(argv[1],"--exposed-41"));
    int rings=exposed||(argc>1&&!strcmp(argv[1],"--rings-41"));
    int fifteen=argc>1&&!strcmp(argv[1],"--fifteen-41");
    int matched=argc>1&&!strcmp(argv[1],"--matched-41");
    int incident=argc>1&&!strcmp(argv[1],"--incident-41");
    int window=argc>1&&!strcmp(argv[1],"--window-41");
    int linked=argc>1&&!strcmp(argv[1],"--linked-41");
    int sparse=argc>1&&!strcmp(argv[1],"--sparse-41");
    int schur=argc>1&&!strcmp(argv[1],"--schur-41");
    if(exposed){
        if(argc<4||!strcmp(argv[2],"--pieces"))return 2;
        int mapped=0;
        if(!da_angle_table_ok()||!premises(5,4))return 1;
        da_table(tab);
        if(ear){
            if(argc<5||!strcmp(argv[3],"--pieces"))return 2;
            if(energy){
                if(argc<6||!strcmp(argv[4],"--pieces"))return 2;
                if(replay(5,1,397150,argv[4],0,4,&mapped,0))return 1;
            }
            if(DG_EAR5<DG_PENTAGON||!premises(7,4)||
               replay(5,0,DG_EAR5,argv[2],0,4,&mapped,0)||
               replay(7,1,DG_EAR9,argv[3],0,4,&mapped,0))return 1;
            if(energy){++argv;--argc;}
            ++argv;--argc;
        }else if(replay(5,0,DG_PENTAGON,argv[2],0,4,&mapped,0))return 1;
        ++argv;
        --argc;
    }
    if(rings||fifteen||matched||incident||window||linked||sparse||schur||(argc>1&&!strcmp(argv[1],"--heptagon-41"))){
        /* Preserve the original --pieces grammar. Never accept a
           verified partition in place of a complete covering proof. */
        if(argc<11||strcmp(argv[2],"--pieces")||strcmp(argv[3],"7")||
           strcmp(argv[4],"677000")||strcmp(argv[6],"3"))return 2;
        int first=7;
        if(first<argc&&!strcmp(argv[first],"--controls"))++first;
        if(first<argc&&!strcmp(argv[first],"--rows"))++first;
        if(first>=argc||!strcmp(argv[first],"--partition"))return 2;
        int end=first;
        while(end<argc&&strcmp(argv[end],"--lifts"))++end;
        if(end==first||argc-end<4)return 2;
        if(!da_angle_table_ok()||da_excess_ok(7,50000))return 1;
        int rc=check_pieces(end-1,argv+1);
        if(rc){
            fputs("REJECT heptagon requires a complete index replay\n",stderr);
            return rc==2?2:1;
        }
        argc-=end-1;argv+=end-1;
        both=two_fives?21:seven?20:mixed?19:energy?18:twins?17:coupled?16:ear?15:exposed?14:rings?13:fifteen?12:matched?11:incident?10:window?9:linked?8:sparse?7:schur?6:5;
    }else if(argc>1&&!strcmp(argv[1],"--outside-41"))both=4;
    else if(argc>1&&!strcmp(argv[1],"--group-41"))both=3;
    else if(argc>1&&!strcmp(argv[1],"--shadow-41"))both=2;
    else both=argc>1&&!strcmp(argv[1],"--exchange-41");
    transfer=both||(argc>1&&!strcmp(argv[1],"--lift-41"));
#endif
    if(transfer||exchange||(argc>1&&!strcmp(argv[1],"--lifts"))){
        int controls=argc>2&&!strcmp(argv[argc-1],"--controls");
        int end=argc-controls;
        if(end<5)return 2;
        for(int i=2;i<end;i+=3){
            if(both&&!exchange&&!strcmp(argv[i],"--exchanges")){
                if(i==2)return 2;
                i++;
                exchange=1;
            }else if(both>=2&&exchange==1&&!strcmp(argv[i],"--shadows")){
                i++;
                exchange=2;
            }
            if(end-i<3)return 2;
            char *one[]={argv[0],argv[1],argv[i],argv[i+1],argv[i+2],argv[argc-1]};
            int v=dg_check(5+controls,one,exchange);
            if(v!=0)return v;
#ifdef CNC_D5_QUARTET_ROWS
            if(transfer){
                int k=da_number(one[2]),p=da_number(one[3]);
                if(!dg_request(k,p,exchange))return 2;
                unsigned char *slot=exchange==2?&dg_ledger.shadow[k][p]:
                    exchange?&dg_ledger.strong[k][p]:&dg_ledger.proved[k][p];
                if(*slot)return 2;
                *slot=1;
            }
#endif
        }
#ifdef CNC_D5_QUARTET_ROWS
        if(both&&exchange!=(both>=2?2:1))return 2;
        dg_ledger.apply=both;
        if(transfer)return dg_transfer();
#endif
        return 0;
    }
    if(!da_angle_table_ok() || da_excess_ok(7,50000))return 1;
    if(argc>1&&!strcmp(argv[1],"--pieces"))return check_pieces(argc,argv);
    if(argc>1&&!strcmp(argv[1],"--classes"))return check_index(argc,argv);
#ifdef CNC_D5_QUARTET_ROWS
    if(argc==2){
        int status=d5q_prices(argv[1]);
        if(status>=0)return status;
    }
#endif
    int clip_goal=0;
    if(argc>1 && !strcmp(argv[1],"--clipped")){
        if(argc<6 || (clip_goal=da_number(argv[2]))<1 || clip_goal>1000000)return 2;
        argv+=2;argc-=2;
    }
    int two=argc>1 && !strcmp(argv[1],"--incident-cubes")?5:
            argc>1 && !strcmp(argv[1],"--parity")?4:
            argc>1 && !strcmp(argv[1],"--cubes")?3:
            argc>1 && !strcmp(argv[1],"--subgraphs")?2:argc>1 && !strcmp(argv[1],"--two");
    if(clip_goal && two==5)return 2;
    if(two){++argv;--argc;}
    if(argc<4 || argc>6){
        fprintf(stderr,"usage: verify-d5-arc [--clipped UNITS] [--two|--subgraphs|--cubes|--incident-cubes|--parity] K UNITS FILE [SHAPE_OR_PAIRS [--controls]]\n");
        return 2;
    }
    int k=da_number(argv[1]),mask=argc>4?da_number(argv[4]):0,target=da_number(argv[2]);
    if(target<1 || target>1000000 || (argc==6 && strcmp(argv[5],"--controls")))return 2;
    const int simple=two==4 && (mask==0||mask==1);
    if(k<5 || k>(simple?DA_N-2*mask:two>=2?13:two?7:15) || !(k&1))return 2;
    if(!premises(k,two)){fprintf(stderr,"REJECT premises\n");return 1;}
    da_table(tab);
    int features=0,result=replay(k,mask,target,argv[3],0,two,&features,clip_goal);
    if(result || argc<6)return result;
    for(int fault=1;fault<=(simple?5:two?(k>5?7:6):4);fault++){
        if(replay(k,mask,target,argv[3],fault,two,&features,clip_goal)!=4){
            fprintf(stderr,"CONTROL FAILED fault=%d\n",fault);return 1;
        }
    }
    if(features&HAS_SQUARE){
        if(replay(k,mask,target,argv[3],18,two,&features,clip_goal)!=4)return 1;
        puts("SQUARE controls=1/1 rejected=negative_multiplier");
    }
    if(features&HAS_REMAP){
        if(replay(k,mask,target,argv[3],8,two,&features,clip_goal)!=4)return 1;
        puts("REMAP controls=1/1 rejected=duplicate_vertex");
    }
    if(two==3||two==5){
        if(replay(k,mask,target,argv[3],10,two,&features,clip_goal)!=4)return 1;
        puts("CUBES controls=1/1 rejected=invalid_weak_mask");
    }
    if(two==4||(two==5&&k+2*mask==11)){
        if(replay(k,mask,target,argv[3],11,two,&features,clip_goal)!=4)return 1;
        puts("PARITY controls=1/1 rejected=odd_endpoint");
    }
    if(two==5){
        if(replay(k,mask,target,argv[3],12,two,&features,clip_goal)!=4)return 1;
        puts("INCIDENT controls=1/1 rejected=no_mandatory_edge");
        if(k+2*mask==11){
            if(replay(k,mask,target,argv[3],13,two,&features,clip_goal)!=4)return 1;
            puts("EXPOSED controls=1/1 rejected=missing_depth_bound");
        }
    }
    if(two>=2&&!simple){
        if(replay(k,mask,target,argv[3],9,two,&features,clip_goal)!=4)return 1;
        puts("SUBGRAPH controls=1/1 rejected=invalid_optional_mask");
    }
    if(simple)puts("ARC controls=5/5 rejected=negative_diagonal,zero_weights,future_hint,nonbijection,cubic_diagonal");
    else if(two&&k>5)puts("ARC controls=7/7 rejected=negative_diagonal,zero_weights,future_hint,nonbijection,cubic_diagonal,incidence_hint,damaged_cycle");
    else if(two)puts("ARC controls=6/6 rejected=negative_diagonal,zero_weights,future_hint,nonbijection,cubic_diagonal,incidence_hint");
    else puts("ARC controls=4/4 rejected=negative_diagonal,zero_weights,future_hint,nonbijection");
    return 0;
}
