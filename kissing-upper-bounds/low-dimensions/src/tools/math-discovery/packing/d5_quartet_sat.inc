/* Compiled into the strict C11 owner, only in the library build.
   Radial cells are a closed cover. Zero-height rows can use either
   sign. Cartesian orthants also overlap on coordinate hyperplanes. */
#include "d5_quartet_sat.h"
static D5QSVisit qs_visit;

static unsigned qs_region(const D5CPPair *p,unsigned mask){
    return ((d5cp_grid_allowed(p,-1000,-999,0,1,1000)&mask)?QS_OUTER:0) |
           ((d5cp_grid_allowed(p,-999,-500,0,1,1000)&mask)?QS_BAND:0) |
           ((d5cp_grid_allowed(p,-10,9,0,1,20)&mask)?QS_LOW:0) |
           ((d5cp_grid_allowed(p,9,10,0,0,20)&mask)?QS_CONTACT:0);
}
int cnc_d5_qs_masks(D5QSMasks *out){
    /* 0 designates one of the four anchors. Cells 1..5 cover every
       absolute height. The projected radius uses the lower endpoint. */
    const int eighths[QS_CELLS+1]={0,0,2,4,6,7,8};
    D5CPHeight height[QS_CELLS];
    const int u=D5G_UNIT;
    const D5BInt unit=d5b_square(u);
    if(!out || QS_PAIRS!=d5g_index(41,0))return 0;
    for(int h=0;h<QS_CELLS;h++){
        int lo=eighths[h]*(u/8),hi=eighths[h+1]*(u/8);
        if(lo>hi || (!h && lo) || (h==QS_CELLS-1 && hi!=u))return 0;
        height[h]=(D5CPHeight){d5b_square(lo),d5b_square(hi),d5b_ceil_root(unit-d5b_square(lo))};
    }
    for(int a=0;a<QS_CELLS;a++)for(int b=0;b<QS_CELLS;b++){
        D5BInt r=(D5BInt)height[a].radius*height[b].radius;
        for(int o=0;o<3;o++){
            D5CPPair p={o==1?0:-r,o==2?0:r,height[a],height[b]};
            for(int z=0;z<2;z++)
                out->allowed[a][b][o][z]=(unsigned char)qs_region(&p,z?D5CP_OPP:D5CP_SAME);
        }
    }
    /* Equality at -1/2 is compatible, at 9/20 it is a contact.
       A nonzero missing scalar contributes with opposite signs. */
    D5CPPair test={-unit/2,-unit/2,height[0],height[0]};
    if(qs_region(&test,D5CP_BOTH)!=QS_LOW)return 0;
    test.lo=test.hi=0;
    test.x.lo=test.x.hi=unit;
    test.y.lo=test.y.hi=unit/4;
    if(qs_region(&test,D5CP_SAME)!=QS_CONTACT || qs_region(&test,D5CP_OPP)!=QS_LOW)return 0;
    return out->allowed[5][5][0][0]==0 &&
           out->allowed[5][5][0][1]==(QS_OUTER|QS_BAND);
}

#include "d5_quartet_shared.inc"

static int qs_row(const De41 *de,const D5GBox *box,int d,int upper,int contacts,const int *price,int ceiling){
    if(!qs_visit || de->r<1 || de->r>8 || box->n!=41 || box->p || !d5g_valid(box))return 0;
    D5QSRow row={0};
    row.s=de->s;row.i=de->i;row.d=d;row.r=de->r;
    row.min_edges=de->min_edges;row.max_edges=upper;
    row.min_high=de->min_high;row.min_contact=contacts;
    row.ceiling=ceiling;
    for(int j=0;j<de->r;j++)row.price[j]=price[j];
    for(int j=0;j<de->r;j++){row.m[j]=de->m[j];row.ring[j]=de->k[j];}
    const int64_t u=D5G_UNIT;
    for(int a=1;a<41;a++)for(int b=0;b<a;b++){
        int e=d5g_index(a,b);
        D5QRange t=box->pair[e];
        int64_t l=t.lo,h=t.hi;
        int strict=(int)((box->deep[a]>>b)&1);
        row.lower[e]=(int)l;row.upper[e]=(int)h;row.strict[e]=(unsigned char)strict;
        unsigned bits=0;
        if(1000*l < -999*u)bits|=QS_OUTER;
        if(1000*h >= -999*u && 2*l < -u)bits|=QS_BAND;
        if(!strict && 2*h>=-u && 20*l<9*u)bits|=QS_LOW;
        if(!strict && 20*h>=9*u)bits|=QS_CONTACT;
        if(!bits)return 0;
        row.domain[e]=(unsigned char)bits;
        row.anchor[e]=(unsigned char)(!strict && 800*h>253*u);
    }
    return qs_visit(&row);
}
