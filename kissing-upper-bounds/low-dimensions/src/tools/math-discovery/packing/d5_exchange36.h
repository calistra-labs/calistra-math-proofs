#ifndef D5_EXCHANGE36_H
#define D5_EXCHANGE36_H
#include <stdint.h>
/* Integer rays, normalized separately. Rounded from the 36-site 5D code in
   Henry Cohn's Table of spherical codes (Hardin, Sloane, Smith and others).
   The exact inequalities below certify the rounded data independently. */
static const int d5x_site[36][5]={
{20,709,27,34,-704},
{-28,705,-30,-41,707},
{28,-705,30,41,-707},
{-20,-709,-27,-34,704},
{-284,0,-123,637,706},
{198,5,709,223,-639},
{-198,-5,-709,-223,639},
{-3,685,725,-67,28},
{-682,-3,-633,366,-29},
{288,4,-603,743,25},
{-19,688,82,720,43},
{725,688,-24,-8,25},
{-680,-6,219,-232,660},
{-634,-2,274,-159,-705},
{634,2,-274,159,705},
{-678,-7,-357,-639,-72},
{4,-684,727,-60,25},
{-288,-4,603,-743,-25},
{238,-3,68,-710,659},
{152,1,654,150,726},
{19,-688,-82,-720,-43},
{732,-681,-22,-1,22},
{-152,-1,-654,-150,-726},
{-732,681,22,1,-22},
{680,6,-219,232,-660},
{678,7,357,639,72},
{284,0,123,-637,-706},
{682,3,633,-366,29},
{-238,3,-68,710,-659},
{3,-685,-725,67,-28},
{12,681,-84,-726,-40},
{-4,684,-727,60,-25},
{-725,-688,24,8,-25},
{-12,-681,84,726,40},
{572,0,-641,-511,-34},
{-572,0,641,511,34},
};
static inline int d5x_template(int64_t *largest, int64_t *smallest) {
    int64_t low=INT64_MAX, high=0;
    for (int i=0;i<36;++i) {
        int64_t n=0;
        for(int k=0;k<5;++k) {
            int a=d5x_site[i][k]; if(a< -1000 || a>1000) return 0;
            n+=(int64_t)a*a;
        }
        if(n<990000 || n>1010000) return 0;
        if(n<low) low=n;
        for(int j=0;j<i;++j) {
            int64_t v=0;
            for(int k=0;k<5;++k) v+=(int64_t)d5x_site[i][k]*d5x_site[j][k];
            if(v>high) high=v;
        }
    }
    *largest=high; *smallest=low;
    return 125*high<61*low && INT64_C(61)*1048576<INT64_C(125)*511706;
}
#endif
