/* Shared solver-free transfer from proved energy bounds to whole IDs.
   Proof hypotheses and required independent replays are listed in
   D5FourPointEnergy.md, D5ArcProof.md, D5PairedArcs.md,
   D5SubgraphCovers.md, D5SignedArcs.md, D5CanonicalIncidence.md,
   D5HigherEnergy.md and D5SignedGroups.md. The last heptagon
   stage requires a complete --pieces replay in this process. */
#ifndef D5_PLACEMENT_ENERGY_H
#define D5_PLACEMENT_ENERGY_H
#include "d5_quartet_sat.h"
#include <stdio.h>
#include <string.h>

enum { D5_PRICE_CYCLE, D5_PRICE_FIXED, D5_PRICE_ARC, D5_PRICE_NINE, D5_PRICE_PAIRED, D5_PRICE_THIRTEEN, D5_PRICE_SIGNED,
       D5_PRICE_CANONICAL, D5_PRICE_HIGHER, D5_PRICE_GROUP, D5_PRICE_HEPTAGON, D5_PRICE_LINK };
/* Each entry requires cnc-packing-replay --fixed-energy at this order. */
static inline int fixedEnergy(int m){
    return m==19?946755:m==21?1038974:m==23?1120497:0;
}
/* Independent fixed-cardinality replays, with upward-rounded costs.
   Keep fixedEnergy unchanged for replay of the historical partitions. */
static inline int higherEnergy(int m){
    return m==17?849822:m==19?949540:m==21?1041559:m==23?1127321:0;
}
/* A --group N all proof covers every matching cardinality at one
   threshold. No condition on a marked cycle is needed. */
static inline int groupEnergy(int m){
    return m==13?673300:m==15?764500:m==17?853000:0;
}
/* All five shapes of the one-pair arc proof are required. */
static inline int arcEnergy(int m,int k){
    if(m!=k+2)return 0;
    return k==7?487000:k==9?587000:k==11?690000:k==13?793000:k==15?893000:0;
}
/* A factor-critical nine always has a shortest nice odd cycle of
   length 5, 7 or 9. The minimum of the three bounds is 4.85.
   Orders eleven and thirteen require shortest marks seven and nine,
   respectively. A zero mark does not certify either hypothesis. */
static inline int pairedEnergy(int m,int k,int stage){
    if(m==9)return 485000;
    if(stage>=D5_PRICE_PAIRED && m==11 && k==7)return 580000;
    return stage>=D5_PRICE_THIRTEEN && m==13 && k==9?677000:0;
}
/* Missing marks on nines are safe by taking the minimum across
   shortest lengths 5,7,9. All other new bounds require a mark. */
static inline int signedEnergy(int m,int k){
    if(m==9)return k==5?490000:488000;
    if(m==11 && k==7)return 582000;
    if(m==13 && k==9)return 681000;
    return m==15 && k==11?774000:0;
}
/* Compatible cross terms are nonpositive. Within each component use
   the maximum of the available bounds exactly once. Units are 1e-5. */
static inline int d5q_component(const D5QSRow *row,int stage,int i){
    int b=row->price[i],m=row->m[i],k=row->ring[i];
    if(m==9 && k==9 && b<492500)b=492500;
    if(stage>=D5_PRICE_FIXED && b<fixedEnergy(m))b=fixedEnergy(m);
    if(stage>=D5_PRICE_ARC && b<arcEnergy(m,k))b=arcEnergy(m,k);
    if(stage>=D5_PRICE_NINE){
        int price=pairedEnergy(m,k,stage);
        if(price>b)b=price;
    }
    if(stage>=D5_PRICE_SIGNED){
        int price=signedEnergy(m,k);
        if(price>b)b=price;
    }
    /* All eleven-point marks, including a missing mark. A shortest
       nice cycle has length 5, 7, 9 or 11. The corresponding
       bounds are 5.80, 5.82, 5.87 and 5.91. */
    if(stage>=D5_PRICE_CANONICAL && m==11 && b<580000)b=580000;
    if(stage>=D5_PRICE_HIGHER && b<higherEnergy(m))b=higherEnergy(m);
    if(stage>=D5_PRICE_GROUP && b<groupEnergy(m))b=groupEnergy(m);
    if(stage>=D5_PRICE_HEPTAGON && m==13 && k==7 && b<677000)b=677000;
    /* All matching counts in one --coupled-group proof per order.
       These statements also hold without a marked cycle. */
    if(stage>=D5_PRICE_LINK){
        int supply=m==15?766000:m==17?860000:0;
        if(b<supply)b=supply;
    }
    return b;
}
static inline int d5q_balance(const D5QSRow *row,int stage){
    int sum=0;
    for(int i=0;i<row->r;i++)sum+=d5q_component(row,stage,i);
    return sum-row->ceiling;
}
static inline void d5q_write_id(const char *tag,const D5QSRow *row){
    printf("%s d=%d s=%d i=%d parts=",tag,row->d,row->s,row->i);
    for(int j=0;j<row->r;j++)printf("%s%d",j?",":"",row->m[j]);
    printf(" rings=");
    for(int j=0;j<row->r;j++)printf("%s%d",j?",":"",row->ring[j]);
    putchar('\n');
}
typedef struct {
    const char *mode,*label,*cut,*live;
    int stage,expected1,expected3;
} D5PriceStage;
typedef struct {
    const D5PriceStage *spec;
    int n,high,prior,improved[4],gone[4],survive[4];
} D5PriceLedger;
static D5PriceLedger *d5q_active_ledger;
static int d5q_price_row(const D5QSRow *row){
    D5PriceLedger *l=d5q_active_ledger;
    if(!l || (row->d!=1 && row->d!=3) || row->r<1 || row->r>8)return 0;
    ++l->n;
    l->high+=row->min_high>0;
    const D5PriceStage *p=l->spec;
    int before=d5q_balance(row,p->stage-1);
    if(before>0){++l->prior;return 1;}
    int after=d5q_balance(row,p->stage);
    if(after<before)return 0;
    l->improved[row->d]+=after>before;
    if(after>0){
        ++l->gone[row->d];
        printf("%sEXCESS41 index=%d prior=%d excess=%d\n",p->label,l->n,before,after);
        d5q_write_id(p->cut,row);
    }else{
        ++l->survive[row->d];
        d5q_write_id(p->live,row);
    }
    return 1;
}
/* -1 passes an unrelated mode back to the caller. Return 3 after
   a complete ledger with survivors, 1 on any inconsistency. */
static inline int d5q_prices(const char *mode){
    const D5PriceStage stages[]={
        {"--energy-41","ENERGY","ENERGYCUT41","ENERGYLIVE41",D5_PRICE_FIXED,2758,3260},
        {"--arc-41","EAR","EARCUT41","EARLIVE41",D5_PRICE_ARC,2758,2990},
        {"--paired-nine-41","NINEPAIR","NINEPAIRCUT41","NINEPAIRLIVE41",D5_PRICE_NINE,2758,2427},
        {"--paired-41","INCIDENCE","INCIDENCECUT41","INCIDENCELIVE41",D5_PRICE_PAIRED,2758,2185},
        {"--subgraphs-41","GLOBALARC","GLOBALARCCUT41","GLOBALARCLIVE41",D5_PRICE_THIRTEEN,2758,2037},
        {"--signed-41","SIGNARC","SIGNARCCUT41","SIGNARCLIVE41",D5_PRICE_SIGNED,2758,1907},
        {"--canonical-41","CANON","CANONCUT41","CANONLIVE41",D5_PRICE_CANONICAL,2758,1683},
        {"--higher-41","HIGHER","HIGHERCUT41","HIGHERLIVE41",D5_PRICE_HIGHER,2758,1517},
        {"--matched-energy-41","MATCHCOST","MATCHCOSTCUT41","MATCHCOSTLIVE41",D5_PRICE_GROUP,2758,1304}
    };
    for(size_t i=0;i<sizeof stages/sizeof stages[0];i++){
        const D5PriceStage *p=stages+i;
        if(strcmp(mode,p->mode))continue;
        if(d5q_active_ledger)return 1;
        D5PriceLedger l;
        memset(&l,0,sizeof l);
        l.spec=p;
        d5q_active_ledger=&l;
        int rc=cnc_d5_qs_replay(d5q_price_row);
        d5q_active_ledger=NULL;
        if(rc!=3 || l.n!=6059 || l.high!=468 || l.n-l.prior!=p->expected1+p->expected3 ||
           l.gone[1]+l.survive[1]!=p->expected1 || l.gone[3]+l.survive[3]!=p->expected3)return 1;
        int left=l.survive[1]+l.survive[3];
        printf("%s41 parent=%d improved1=%d improved3=%d excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               p->label,l.n-l.prior,l.improved[1],l.improved[3],l.gone[1],l.gone[3],
               l.survive[1],l.survive[3],left);
        return fflush(stdout)||ferror(stdout)?1:left?3:0;
    }
    return -1;
}
#endif
