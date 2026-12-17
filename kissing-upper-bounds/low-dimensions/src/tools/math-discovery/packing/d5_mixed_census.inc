/* Project every surviving Tutte--Berge profile to the mixed Gram
   matrix. Compatible components in the original kernel can be combined
   using the ordinary additive bound. At most three other components
   can have order eleven or more. See D5MixedCensus.md. */
#define CNC_D5_CUT_INCIDENCE_LIBRARY
#include "d5_cut_incidence.c"
#undef CNC_D5_CUT_INCIDENCE_LIBRARY

typedef struct {
    const TcTable *table;
    const int *small;
    int seen[2],cut[2],eligible;
    const int (*outside)[44];
    int exterior;
} TcCensus;

static int tc_refine(void *context,const GbTable *g,int s,int i,int r) {
    TcCensus *c=(TcCensus *)context;
    const TcTable *t=c->table;
    int d=i+r-s;
    if((d!=1 && d!=3) || s<0 || i<0 || i>s || r<1 || r>8)return -1;
    int bucket=d/2;
    ++c->seen[bucket];
    int residual=0,restricted=0,score[8];
    int order[3]={0},reference[3]={0},count=0,choices=1,base=i*TC_UNIT;
    for(int j=r-1;j>=0;j--){
        int m=g->order[j];
        if(m<5 || m>43 || !(m&1))return -1;
        int v=m==5?N43_FIVE*100:g->a->divided[1][m][1];
        if(m<=33 && t->cap[0][m]>v)v=t->cap[0][m];
        if(v<=0 || v>m*TC_UNIT)return -1;
        residual+=v;score[j]=v;
        if(c->small)restricted+=(int)d5f_mx(v,c->small[m]);
        if(m<11 || m>29){base+=v;continue;}
        if(count>=3 || TC_N<1 || choices>INT32_MAX/(int)TC_N)return -1;
        order[count]=m;
        reference[count++]=v;
        choices*=(int)TC_N;
    }
    /* Only whole-component scores for the canonical even column are
       valid under the singleton ceiling. No singleton pays twice. */
    int ceiling=d5_cut_incidence_ceiling(i);
    if(c->small){
        int available=g->a->budget[1]-i*TC_UNIT;
        if(!ceiling || available<ceiling)ceiling=available;
        c->eligible=restricted<=ceiling;
    }
    if((c->small || (d==1 && ceiling)) && residual>ceiling){
        ++c->cut[bucket];
        printf("CUT43 d=%d s=%d i=%d parts=",d,s,i);
        for(int j=0;j<r;++j)printf("%s%d",j?",":"",g->order[j]);
        printf(" residual=%d ceiling=%d excess=%d\n",residual,ceiling,residual-ceiling);
        return 1;
    }
    if(c->small)for(unsigned mask=1;mask<(1u<<r);mask++){
        int m=0,v=residual+i*TC_UNIT;
        for(int j=0;j<r;j++)if(mask&(1u<<j)){m+=g->order[j];v-=score[j];}
        if(m>43)return -1;
        if(c->outside){
            if(i>21)return -1;
            int limit=c->outside[i][m];
            if(limit&&v>limit){
                ++c->cut[bucket];
                ++c->exterior;
                printf("OUTSIDE43 mask=%u m=%d i=%d side=%d ceiling=%d excess=%d\n",
                       mask,m,i,v,limit,v-limit);
                return 1;
            }
        }
        if(t->limit[m] && v>t->limit[m]){
            ++c->cut[bucket];
            printf("CROSS43 d=%d s=%d m=%d side=%d ceiling=%d excess=%d\n",
                   d,s,m,v,t->limit[m],v-t->limit[m]);
            return 1;
        }
    }
    int n=count+(base>0);
    if(!count || n<2)return 0;
    int64_t best=INT64_MIN;
    int best_assignment=-1;
    for(int trial=0;trial<choices;trial++){
        int k[4]={0},digits=trial;
        int cap[4]={0};
        for(int j=0;j<n;j++){
            int v=base;
            if(j<count){
                k[j]=digits%TC_N;
                digits/=TC_N;
                v=k[j]?t->cap[k[j]][order[j]]:reference[j];
            }
            if(v<=0 || v>43*TC_UNIT)return -1;
            cap[j]=v;
        }
        int64_t margin=0;
        if(!tc_test_caps(t,cap,k,n,&margin))return -1;
        if(margin>best){best=margin;best_assignment=trial;}
    }
    if(best<=0)return 0;
    ++c->cut[bucket];
    printf("MIX43 d=%d s=%d i=%d parts=",d,s,i);
    for(int j=0;j<r;++j)printf("%s%d",j?",":"",g->order[j]);
    printf(" common=%d shape",base);
    for(int j=0;j<count;j++){
        printf(" %d/%d",order[j],best_assignment%TC_N);
        best_assignment/=TC_N;
    }
    printf(" margin=%lld\n",(long long)best);
    return 1;
}

static int tc_ledger(const TcTable *t,int full){
    TcCensus c={0};
    if(t->cap[0][13]<643306 || d5_cut_incidence_ceiling(0) ||
       d5_cut_incidence_ceiling(7)!=1417805 || d5_cut_incidence_ceiling(10)!=1117348)return 1;
    c.table=t;
    int rc=n43_replay(full,tc_refine,&c);
    if(rc!=3 && rc!=0)return 1;
    if(c.seen[0]!=261 || c.seen[1]!=34 || c.cut[0]!=2 || c.cut[1]!=9)return 1;
    printf("MIX43 census=%d cuts_d1=%d cuts_d3=%d remain=%d\n",
        c.seen[0]+c.seen[1],c.cut[0],c.cut[1],
        c.seen[0]+c.seen[1]-c.cut[0]-c.cut[1]);
    if(fflush(stdout) || ferror(stdout))return 1;
    return rc;
}
