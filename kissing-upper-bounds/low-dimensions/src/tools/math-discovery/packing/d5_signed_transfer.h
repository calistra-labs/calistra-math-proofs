/* Integer consequences of the independent C11 replays shared between
   placement and order censuses. A missing cycle mark is not evidence
   for a particular cycle. See D5RingExterior.md, D5MatchedExterior.md,
   D5FifteenExterior.md, D5FiniteComplements.md and D5PentagonEar.md. */
#ifndef D5_SIGNED_TRANSFER_H
#define D5_SIGNED_TRANSFER_H
#include "d5_placement_energy.h"

enum { DG_EAR5=298450, DG_EAR9=489300, DG_EAR_LIMIT=7877141 };
/* At order eleven a whole factor-critical component uses the
   canonical incidence proof in d5q_component, including mark zero. */
/* Strict upper limit on compatible supply in millionths. */
static inline int d5q_outside(int order,int updated){
    if(!updated&&order!=17&&order!=15)return 0;
    return order==15?13447000:order==17?12511000:
           order==19?11586400:order==21?10619000:
           order==23?9690000:order==25?8783668:
           order==27?(updated==2?DG_EAR_LIMIT:7891866):0;
}
/* Prices are in hundred-thousandths. The ear replay fixes the
   incoming price on its two classes, as in the original ledger. */
static inline int d5q_ring_price(int m,int k,int b,int updated){
    if(updated){
        int floor=m==7?(k==5?397150:392040):m==9&&k==9?495000:m==15?766630:0;
        if(b<floor)b=floor;
        if(updated==2){
            if(m==5)b=DG_EAR5;
            if(m==9&&k==7)b=DG_EAR9;
        }
    }
    return b;
}
#endif
