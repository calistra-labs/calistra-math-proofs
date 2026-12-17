/* Finite checks for D5Exchange.md. ISO C11, no external libraries. */
#include "d5_exchange36.h"
#include <stdio.h>
#include <ctype.h>
#include <stdlib.h>
#include <string.h>

static int bits(unsigned x) { int n=0; while(x) {x&=x-1u; ++n;} return n; }
static unsigned ei(int i,int j) {
    if(i>j) {int a=i;i=j;j=a;}
    return 1u<<(j*(j-1)/2+i);
}
static unsigned induced(unsigned m,unsigned subset,int n) {
    unsigned r=0;
    for(int i=0;i<n;++i) if(subset&(1u<<i)) for(int j=0;j<i;++j)
        if(subset&(1u<<j)) r|=m&ei(i,j);
    return r;
}
typedef struct { unsigned orbits, labelled, maximal, critical_min, critical_max; } Census;
static void orbit(int n,unsigned mask,int level,int *perm,unsigned used,unsigned char *seen,unsigned *count) {
    if(level==n) {
        unsigned m=0;
        for(int i=1;i<n;++i) for(int j=0;j<i;++j) if(mask&ei(i,j)) m|=ei(perm[i],perm[j]);
        if(!seen[m]) { seen[m]=1; ++*count; }
        return;
    }
    for(int i=0;i<n;++i) if(!(used&(1u<<i))) {
        perm[level]=i; orbit(n,mask,level+1,perm,used|(1u<<i),seen,count);
    }
}
static int census(int n,int report,Census *out) {
    const unsigned count=1u<<(n*(n-1)/2), full=(1u<<n)-1u;
    unsigned char *seen=(unsigned char *)calloc(count,1);
    if(!seen) return 0;
    unsigned partition=0,pre=0,post=0,preo=0,posto=0,mincrit=100,maxcrit=0,leastPeak=100;
    int perm[7];
    for(unsigned m=0;m<count;++m) {
        if(seen[m]) continue;
        unsigned size=0; orbit(n,m,0,perm,0,seen,&size); partition+=size;
        unsigned adj[7]={0};
        for(int i=1;i<n;++i) for(int j=0;j<i;++j) if(m&ei(i,j)) {
            adj[i]|=1u<<j; adj[j]|=1u<<i;
        }
        int good=1,expand=1;unsigned swap_mask=0,swap_nb=0;
        for(int i=1;i<n;++i) for(int j=0;j<i;++j)
            if((m&ei(i,j)) && (adj[i]&adj[j])) good=0;
        if(!good) continue;
        unsigned critical=0;
        for(unsigned s=1;s<=full;++s) {
            unsigned nb=0;
            for(int i=0;i<n;++i) if(s&(1u<<i)) nb|=adj[i];
            if(!(nb&s)) {
                if(bits(s)>n/2) good=0;
                if(bits(nb)<=bits(s)) {expand=0;if(bits(s)>bits(swap_mask)) {swap_mask=s;swap_nb=nb;}}
            }
            if(bits(s)==n/2+1) {
                unsigned e=induced(m,s,n);
                if(e && !(e&(e-1u))) critical|=e;
            }
        }
        if(!good) continue;
        ++preo; pre+=size;
        unsigned peak=0;
        for(int i=0;i<n;++i) {
            unsigned d=0;for(int j=0;j<n;++j) if(j!=i && (critical&ei(i,j))) ++d;
            if(d>peak) peak=d;
        }
        if(peak<leastPeak) leastPeak=peak;
        if(!expand) {
            if(report) printf("n=%d reducible=%x orbit=%u flip=%x remove_from=%x individually_forced=%x\n",n,m,size,swap_mask,swap_nb,critical);
            continue;
        }
        ++posto; post+=size;
        unsigned k=(unsigned)bits(critical);
        if(k<mincrit) mincrit=k;
        if(k>maxcrit) maxcrit=k;
        if(report) printf("n=%d canonical=%x orbit=%u edges=%d individually_forced=%x\n",n,m,size,bits(m),critical);
    }
    free(seen);
    if(partition!=count || !posto || mincrit>maxcrit || post>pre) return 0;
    out->orbits=posto; out->labelled=post; out->maximal=preo; out->critical_min=mincrit; out->critical_max=maxcrit;
    printf("n=%d total_labelled=%u projective_orbits=%u projective_labelled=%u exchange_orbits=%u exchange_labelled=%u individual_edges_range=%u..%u\n",
           n,count,preo,pre,posto,post,mincrit,maxcrit);
    printf("n=%d EVERY projective graph has a residual vertex incident to at least %u individually forced edges.\n",n,leastPeak);
    return leastPeak>=2;
}
/* Check the projective LP identity after clearing the common denominator.
   Five distinct evaluations suffice because the two sides have degree four. */
static int line_bound(void) {
    for(int i=-2;i<=2;++i) {
        int a=i*i, b=a*a;
        if(84*(4*b-a)!=12+28*(5*a-1)+16*(21*b-14*a+1)) return 0;
    }
    /* Equality would require 1+d/4=21/5 for an integer d. */
    return (4*(21-5))%5!=0 &&
           INT64_C(2200)*(4*2809-10000)*(44*2809+10000)<INT64_C(21)*176*10000*10000;
}
/* Test a proposed subset against an interval Gram matrix. Only the resulting
   cardinality is used; neither numerical matching nor a realizability solver is trusted. */
static int number(FILE *f,int64_t low,int64_t high,int64_t *out) {
    int ch; do ch=fgetc(f); while(ch!=EOF && isspace((unsigned char)ch));
    int neg=ch=='-'; if(neg) ch=fgetc(f);
    if(ch<'0' || ch>'9') return 0;
    const int64_t lim=neg?-low:high; int64_t x=0;
    if(lim<0) return 0;
    do {
        int d=ch-'0'; if(x>lim/10 || (x==lim/10 && d>lim%10)) return 0;
        x=x*10+d; ch=fgetc(f);
    } while(ch>='0' && ch<='9');
    if(ch!=EOF && !isspace((unsigned char)ch)) return 0;
    x=neg?-x:x; if(x<low || x>high) return 0; *out=x; return 1;
}
static unsigned bit64(uint64_t x) {unsigned v=0;while(x){x&=x-1;++v;}return v;}
static uint64_t possible_neighbours(const uint64_t *rows,int n,uint64_t s) {
    uint64_t u=0;for(int i=0;i<n;++i) if(s&(UINT64_C(1)<<i)) u|=rows[i];
    return u;
}
static FILE *d5_certificate_input(const char *path) { return fopen(path,"rb"); }
static int deep_box(const char *path) {
    FILE *f=d5_certificate_input(path);if(!f) return 1;
    char magic[16];int64_t n=0,subset=0;uint64_t rows[43]={0};
    int ok=fscanf(f,"%15s",magic)==1 && !strcmp(magic,"D5DEEP1") && number(f,40,43,&n) &&
           number(f,1,(INT64_C(1)<<n)-1,&subset);
    for(int i=1;ok && i<n;++i) for(int j=0;ok && j<i;++j) {
        int64_t l,h;
        ok=number(f,-1000000,500000,&l) && number(f,-1000000,500000,&h) && l<=h;
        if(ok && l< -500000) {rows[i]|=UINT64_C(1)<<j;rows[j]|=UINT64_C(1)<<i;}
    }
    int ch;do ch=fgetc(f);while(ch!=EOF && isspace((unsigned char)ch));
    ok=ok && ch==EOF && !ferror(f);
    if(fclose(f)!=0 || !ok) {fputs("INVALID interval certificate\n",stderr);return 1;}
    uint64_t nb=possible_neighbours(rows,(int)n,(uint64_t)subset);
    unsigned s=bit64((uint64_t)subset),r=bit64(nb);
    int augmented=(int)n+(int)s-(int)r;
    printf("centers=%d selected=%u possible_blockers=%u augmented_at_least=%d\n",(int)n,s,r,augmented);
    if((nb&(uint64_t)subset)==0 && s>=17) {
        static const int allowed[4]={8,5,2,0}; /* R(3,4), R(3,3), R(3,2), R(3,1) minus one */
        int separated=(int)n-(int)s-(int)r;
        if(s>=21 || separated>allowed[s-17]) {
            printf("EXCLUDED by the 20-line bound. Compatible sites=%u and unblocked outsiders=%d.\n",s,separated);
            return 0;
        }
    }
    if(augmented<44) {puts("INCONCLUSIVE");return 2;}
    puts("EXCLUDED every realization of this interval box, using the independent upper bound of 43.");
    return 0;
}
static int deep_controls(void) {
    /* A true 40-point code from all signed two-coordinate roots. */
    int root[40][5]={{0}},n=0;
    for(int a=1;a<5;++a) for(int b=0;b<a;++b) for(int s=0;s<4;++s) {
        root[n][a]=(s&1)?1:-1;root[n][b]=(s&2)?1:-1;++n;
    }
    uint64_t rows[40]={0},used=0;
    for(int i=0;i<n;++i) {
        for(int j=0;j<n;++j) if(i!=j) {
            int z=0;for(int k=0;k<5;++k) z+=root[i][k]*root[j][k];
            if(z>1) return 0;
            if(z< -1) rows[i]|=UINT64_C(1)<<j;
        }
        if(bit64(rows[i])!=1 || (used&rows[i])) return 0;
        used|=rows[i];
    }
    return n==40 && bit64(used)==40;
}
/* A connected degree-two residual component is a simple cycle. Count
   unordered length multisets; exact antipodal pairs are recorded separately. */
static void cycle_lengths(int left,int least,int count,unsigned by[9]) {
    if(left==0) {if(count>=0 && count<=8) ++by[count];return;}
    if(count>=8) return;
    for(int length=least;length<=left;length+=2) cycle_lengths(left-length,length,count+1,by);
}
static int cycle_cases(int list) {
    unsigned total[9]={0};
    const int threshold[5]={0,530,516,511,508};
    /* r W(t) < 21/2200 with t in thousandths. Reduce before multiplying
       (4s-1e6)(44s+1e6) by 2200: compare after cancellation by 88. */
    for(int r=1;r<=4;++r) {
        for(int step=0;step<2;++step) {
            int64_t k=threshold[r]+step,z=k*k;
            int64_t lhs=INT64_C(25)*r*(4*z-1000000)*(44*z+1000000);
            int64_t rhs=INT64_C(42)*1000000*1000000;
            if((step==0)!=(lhs<rhs)) return 0;
        }
    }
    for(int p=0;p<=18;++p) {
        unsigned by[9]={0};cycle_lengths(41-2*p,5,0,by);
        for(int s=0;s<=8;++s) { if(!(s&1) && by[s])return 0;total[s]+=by[s]; }
        if(list) printf("paired=%d cycle_multisets=%u,%u,%u,%u (1,3,5,7 cycles)\n",p,by[1],by[3],by[5],by[7]);
    }
    unsigned sum=0;
    for(int c=1;c<=7;c+=2) {
        int r=(c+1)/2;sum+=total[c];
        /* With lengths 5+2b_i, the sorted b_i form a partition into at
           most c parts. A second factor of 1/(1-x) counts paired lines. */
        int k=(41-5*c)/2;unsigned ways[19];
        for(int i=0;i<=k;++i) ways[i]=1;
        for(int j=1;j<=c;++j) for(int i=j;i<=k;++i) ways[i]+=ways[i-j];
        if(ways[k]!=total[c]) return 0;
        printf("cycles=%d graph_types=%u all_edges_in_at_least_%d_cycles_below=-%d/1000\n",c,total[c],r,threshold[r]);
    }
    printf("Degree-at-most-two branch has %u graph types before continuous feasibility checks.\n",sum);
    return total[1]==19 && total[3]>0 && total[5]>0 && total[7]>0;
}
#include "d5_exchange_families.h"
#include "d5_exchange_hub_parity.inc"
static int whole_families(int flags){if(!line_bound()||!deep_controls())return 1;
    if(d5f_whole_census(flags)||d5h_parity(3)||d5h_parity(4)||d5h_parity(5))return 1;
    return fflush(stdout)!=0||ferror(stdout);
}
static int whole_43(int list) {
    D5mBounds m[D5M_COUNT]={0};
    if(!line_bound() || !deep_controls() || d5n43_proof(list) || !d5m_proof(m,0))return 1;
    puts("N43 shared-neighbor bound: p<=15. Maximum degree <=3 excluded for all p.");
    return fflush(stdout)!=0||ferror(stdout);
}
/* D5CY1 n threshold_in_thousandths degree, then degree*(1+n/2) integers.
   The caller supplies the claimed unconditional contribution in 1/100000. */
static int check_energy_file(const char *path,const char *claim) {
    char *end=0;long want=strtol(claim,&end,10);
    if(!claim[0]||*end||want<1||want>4100000)return 1;
    FILE *f=d5_certificate_input(path);if(!f)return 1;
    char magic[16];int64_t n,h,d,v;D5fEnergy w={0};
    int ok=fscanf(f,"%15s",magic)==1&&!strcmp(magic,"D5CY1")&&number(f,5,41,&n)&&
        (n&1)&&number(f,500,865,&h)&&number(f,1,12,&d);
    if(ok){w.n=(int)n;w.h=(int)h;w.degree=(int)d;
        for(int i=0;i<w.degree*(1+w.n/2);++i){if(!number(f,0,500000,&v)){ok=0;break;}w.v[i]=(int)v;}}
    if(ok){int ch;do ch=fgetc(f);while(ch!=EOF&&isspace((unsigned char)ch));ok=ch==EOF&&!ferror(f);}
    fclose(f);int bound=0,strong=0;
    if(!ok||!d5f_energy(&w,&bound,&strong,1)){fputs("INVALID harmonic witness\n",stderr);return 1;}
    printf("claimed=%ld/100000 verified=%d/100000 %s\n",want,bound,bound>=want?"VERIFIED":"INSUFFICIENT");
    return bound>=want?0:2;
}
/* One inclusive magnitude interval, with coefficients in the same
   order and scale as fw_data. The argument count fixes the number
   of harmonic triples. Never consult the family ledger for a result. */
static int check_projection_word(int count,char **arg) {
    FwTest t={0};
    int *field[]={&t.n,&t.m,&t.hi,&t.s,&t.t,&t.l,&t.b,&t.mix,&t.cyc,&t.gap};
    if(count<10||count>10+16+3*FW_TERM)return 1;
    int cols=0;
    for(int i=0;i<count;i++){
        char *end=0;
        long value=strtol(arg[i],&end,10);
        if(end==arg[i]||*end||value< -500000000L||value>500000000L)return 1;
        if(!i){
            if(value<7||value>FW_N||!(value&1))return 1;
            cols=1+(int)value/2;
            int left=count-10-2*cols;
            if(left<0||left>3*FW_TERM||left%3)return 1;
        }
        if(i<10)*field[i]=(int)value;
        else if(i<10+cols)t.v[i-10]=(int)value;
        else if(i<10+2*cols)t.w[i-10-cols]=(int)value;
        else {
            int k=i-10-2*cols;
            t.pair[k/3][k%3]=(int)value;
        }
    }
    if(!fw_test(&t,1)){fputs("INVALID projection word\n",stderr);return 1;}
    printf("VERIFIED excluded n=%d interval=[%d,%d]/100000000\n",t.n,t.m,t.hi);
    return 0;
}
#include "d5_projection_trace.inc"
#include "d5_cycle_projection.inc"
#include "d5_gram_completion.inc"
int main(int argc,char **argv) {
    if(argc>=2 && !strncmp(argv[1],"--gram-",7)) return g_cli(argc,argv);
    if(argc>=2 && !strncmp(argv[1],"--four-pole-",12)) return cp_cli(argc,argv);
    if(argc>=2 && !strcmp(argv[1],"--check-projection-word")){
        if(!line_bound())return 1;
        int failed=0;
        for(int i=1;i<argc;){
            int j=i+1;
            while(j<argc&&strcmp(argv[j],"--check-projection-word"))++j;
            if(check_projection_word(j-i-1,argv+i+1))failed=1;
            i=j;
        }
        return failed;
    }
    if(argc==2 && !strcmp(argv[1],"--projection-trace"))
        return line_bound() && fw_proof_length(7,1) && fd_controls() && fd_cover(1)?0:1;
    if(argc==2 && !strcmp(argv[1],"--projection-words"))
        return line_bound() && fw_controls() && fw_proof()?0:1;
    if(argc==2 && !strcmp(argv[1],"--frame-transport"))return line_bound() && tr_proof()?0:1;
    if(argc==2 && !strcmp(argv[1],"--check-transport-controls"))return tr_controls()?0:1;
    if(argc==2 && !strcmp(argv[1],"--cyclic-neighborhood"))return line_bound() && d5r_verify()?0:1;
    if(argc==4 && !strcmp(argv[1],"--check-energy"))return line_bound()?check_energy_file(argv[2],argv[3]):1;
    if(argc==3 && !strcmp(argv[1],"--hub-parity")){if(argv[2][0]<'3'||argv[2][0]>'5'||argv[2][1])return 2;return d5h_parity(argv[2][0]-'0');}
    if(argc==2 && !strcmp(argv[1],"--shape-proof")){if(!line_bound()||!d5f_shape_constants())return 1;puts("VERIFIED rational margins for the planar slab, regular pentagon, and 19-line D5 neighborhood; seven-cycle control verified.");return 0;}
    if(argc==2 && !strcmp(argv[1],"--minimum-edge")) {if(!d5f_shape_constants())return 1;for(int n=7;n<=41;n+=2)printf("cycle=%d min_edge_capacity=%d/%d\n",n,d5f_min_edge(n,d5f_exact_mean(n)),d5f_scale);return 0;}
    if(argc==2 && !strcmp(argv[1],"--pentagon-mass"))return p5_mass()?0:1;
    if(argc==2 && !strcmp(argv[1],"--check-pentagon-controls"))return p5_controls()?0:1;
    if(argc==2 && !strcmp(argv[1],"--pentagon-path"))return line_bound() && deep_controls() && p5_proof()?0:1;
    if(argc==2 && !strcmp(argv[1],"--odd-matching")){
        D5mBounds m[D5M_COUNT]={0};
        return line_bound() && deep_controls() && d5m_proof(m,1)?0:1;
    }
    if(argc==2 && !strcmp(argv[1],"--family-proof-43"))return whole_43(0);
    if(argc==2 && !strcmp(argv[1],"--list-families-43"))return whole_43(1);
    if(argc==2 && !strcmp(argv[1],"--check-n43-tamper"))return line_bound()?(d5n43_tamper_controls()||d5p3_tamper_controls()):1;
    if(argc==2 && !strcmp(argv[1],"--list-families"))return whole_families(3);
    if(argc==2 && !strcmp(argv[1],"--family-proof"))return whole_families(1);
    if((argc==5 || argc==6) && !strcmp(argv[1],"--cycle-cover")) {
        int v[3]; for(int i=0;i<3;++i){char *e=0;long z=strtol(argv[2+i],&e,10);if(!argv[2+i][0]||*e||z<1||z>22000)return 2;v[i]=(int)z;}
        unsigned long long lim=500000000ULL;
        if(argc==6){char *e=0;unsigned long long z=strtoull(argv[5],&e,10);if(!argv[5][0]||*e)return 2;lim=z;}
        return line_bound()?d5f_longcover(v[0],v[1],v[2],lim):1;
    }
    if(argc==2 && !strcmp(argv[1],"--spectral-cycles")){int bounds[42]={0};return d5f_spectral(64,bounds,1)?0:1;}
    if(argc==4 && !strcmp(argv[1],"--pentagon-cover")) {
        char *a=0,*b=0;long n=strtol(argv[2],&a,10),g=strtol(argv[3],&b,10);
        if(!argv[2][0]||*a||!argv[3][0]||*b||n<4||n>4096||g<2500||g>3100) return 2;
        return line_bound()?d5f_cover((int)n,(int)g,1):1;
    }
    if((argc==2 || argc==3) && !strcmp(argv[1],"--families")) {
        int b=64;
        if(argc==3) {char *end=0;long n=strtol(argv[2],&end,10);if(!argv[2][0]||*end||n<4||n>144) return 2;b=(int)n;}
        return line_bound()?d5f_families(b,1):1;
    }
    if(argc==3 && !strcmp(argv[1],"--deep-box")) return line_bound()?deep_box(argv[2]):1;
    int verbose=argc==2 && !strcmp(argv[1],"--list");
    if(argc!=1 && !verbose) return 2;
    int64_t mx=0,mn=0;
    if(!deep_controls() || !line_bound() || !d5x_template(&mx,&mn)) {fputs("INVALID line identity or test code\n",stderr);return 1;}
    printf("36-ray template: 630 exact pair checks. Max numerator=%lld min norm squared=%lld. Max cosine < 61/125\n",
           (long long)mx,(long long)mn);
    Census five={0},seven={0};
    if(!census(5,verbose,&five) || !census(7,verbose,&seven) || !cycle_cases(verbose)) return 1;
    if(five.orbits!=1 || five.labelled!=12 || five.critical_min!=5) return 1;
    puts("FINITE CHECKS VERIFIED. These necessary conditions do not exclude all 41-point codes.");
    return 0;
}
