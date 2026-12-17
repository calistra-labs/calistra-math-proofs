/* The standalone C11 placement replay owns all interval arithmetic.
   The solver sees only masks and labelled component metadata. */
#ifndef D5_QUARTET_SAT_H
#define D5_QUARTET_SAT_H
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
enum { QS_N=41, QS_PAIRS=820, QS_CELLS=6, QS_OUTER=1, QS_BAND=2, QS_LOW=4, QS_CONTACT=8 };
typedef struct {
    int d,s,i,r,m[8],ring[8],min_edges,max_edges,min_high,min_contact;
    unsigned char domain[QS_PAIRS],anchor[QS_PAIRS];
    int lower[QS_PAIRS],upper[QS_PAIRS];
    int price[8],ceiling;
    unsigned char strict[QS_PAIRS];
} D5QSRow;
typedef struct {
    /* Masks indexed by cells and projected orthant relation:
       0 unrestricted, 1 common orthant, 2 opposite orthants. */
    unsigned char allowed[QS_CELLS][QS_CELLS][3][2];
} D5QSMasks;
/* The caller chooses one orthant and height cell per point and one
   product band per unordered pair. These define one continuous cell. */
typedef struct {
    unsigned char sign[QS_N],height[QS_N],kind[QS_PAIRS];
} D5QSChoice;
typedef struct {
    int rounds,narrowed,reason,row,col;
    int pattern,witness[8];
} D5QSProof;
int cnc_d5_qs_root(const D5QSRow *,D5QSProof *);
int cnc_d5_qs_shared(const D5QSRow *,const D5QSChoice *,D5QSProof *);
int cnc_d5_qs_shared_controls(void);
/* A lemma is checked with no placement assumptions. Each local row
   maps to a distinct original label, in strictly increasing order. */
enum { QS_FREE=4, QS_DEEP=5, QS_COMPATIBLE=6 };
typedef struct {
    D5QSChoice box;
    unsigned char n,label[QS_N],fixed[QS_N];
} D5QSLemma;
/* Negative means malformed. Zero means unknown. Positive is a proof. */
int cnc_d5_qs_lemma(const D5QSLemma *);
typedef int (*D5QSVisit)(const D5QSRow *);
int cnc_d5_qs_replay(D5QSVisit);
int cnc_d5_qs_masks(D5QSMasks *);
typedef struct {
    unsigned n,orbit,shape,bin[6];
    uint64_t conflict[512][8];
} D5QSChart;
typedef int (*D5QSGridVisit)(const D5QSChart *);
enum { D5QS_ERROR, D5QS_CLOSED, D5QS_MODEL, D5QS_LIMIT };
typedef void (*D5QSSummary)(unsigned shape,unsigned orbit,int state);
int cnc_d5_qs_grid(int denominator,int depth,D5QSGridVisit visit,D5QSSummary summary);
#ifdef __cplusplus
}
#endif
#endif
