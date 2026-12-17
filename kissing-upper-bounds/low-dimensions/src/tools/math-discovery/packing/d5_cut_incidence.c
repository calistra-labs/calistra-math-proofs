/* ISO C11 transfer certificate for D5CutIncidence.md.
   All comparisons are integer constant expressions. A failed _Static_assert
   rejects the translation. There is no angular or six-pair replay here. */

/* Power coefficients of (1+x)^5 P((l+h*x)/(1000*(1+x))).
   Start with the leading coefficient and multiply by l+h*x, adding
   p[5-r]*(1+x)^r at step r. Round down after each multiplication by
   1/1000. Negative indices and indices over the degree are zero. */
#define CI_FLOOR(x) (((x)+2000000000000000000LL)/1000-2000000000000000LL)
#define CI_B1(p,l,h,j) ((j)==0 ? p(4)+CI_FLOOR((l)*p(5)) : \
                        (j)==1 ? p(4)+CI_FLOOR((h)*p(5)) : 0LL)
#define CI_B2(p,l,h,j) (CI_FLOOR((l)*CI_B1(p,l,h,j)+(h)*CI_B1(p,l,h,(j)-1)) \
                         +p(3)*((j)==1?2:(j)==0||(j)==2))
#define CI_B3(p,l,h,j) (CI_FLOOR((l)*CI_B2(p,l,h,j)+(h)*CI_B2(p,l,h,(j)-1)) \
                         +p(2)*((j)==1||(j)==2?3:(j)==0||(j)==3))
#define CI_B4(p,l,h,j) (CI_FLOOR((l)*CI_B3(p,l,h,j)+(h)*CI_B3(p,l,h,(j)-1)) \
                         +p(1)*((j)==2?6:(j)==1||(j)==3?4:(j)==0||(j)==4))
#define CI_B5(p,l,h,j) (CI_FLOOR((l)*CI_B4(p,l,h,j)+(h)*CI_B4(p,l,h,(j)-1)) \
                         +p(0)*((j)==2||(j)==3?10:(j)==1||(j)==4?5:1))
#define CI_COEFF(p,l,h,j) _Static_assert(CI_B5(p,l,h,j)>=0,#p " on " #l ".." #h " coefficient " #j)
#define CI_POS(p,l,h) CI_COEFF(p,l,h,0); CI_COEFF(p,l,h,1); CI_COEFF(p,l,h,2); \
                      CI_COEFF(p,l,h,3); CI_COEFF(p,l,h,4); CI_COEFF(p,l,h,5)
#define CI_AT(p,x) (p(0)+CI_FLOOR((x)*(p(1)+CI_FLOOR((x)*(p(2)+CI_FLOOR((x)*(p(3)+ \
                       CI_FLOOR((x)*(p(4)+CI_FLOOR((x)*p(5)))))))))))
#define CI_SEL(i,a,b,c,d,e,f) ((i)==0?(a):(i)==1?(b):(i)==2?(c):(i)==3?(d):(i)==4?(e):(f))
#define CI_ONE(i) ((i)==0?1LL:0LL)

/* Kernel 2, as in D5InducedSmall. z is the SQUARED product.
   51200000 F = N. The first two assertions calibrate the interval test. */
#define CI_N(i) CI_SEL(i,-5398053LL,458085LL,-202168050LL,1144331370LL,-1553021145LL,724743201LL)
#define CI_U (-10542153LL)
#define CI_D 223326153LL
#define CI_NEG(i) (-CI_ONE(i))
_Static_assert(CI_B5(CI_NEG,250,500,3)==-10,"negative constant must fail");
_Static_assert(CI_AT(CI_N,1000)==512*212784LL && CI_D+CI_U==212784000LL,"diagonal");
#define CI_N1(i) ((i)==5?0LL:((i)+1)*CI_N((i)+1))
#define CI_N2(i) ((i)>=4?0LL:((i)+1)*CI_N1((i)+1))
#define CI_CURVE(i) (CI_N2(i)-2*CI_N1(i))
CI_POS(CI_N1,250,1000);
CI_POS(CI_CURVE,250,450);
_Static_assert(CI_AT(CI_N1,250)>0,"positive derivative");

/* Singleton and mixed envelopes. W_r=(7/8+4147*r/163840)P2+P4+r*P10.
   W_r + A_r vanishes at 0 and 1/4. Certify the entire range by affinity. */
#define CI_BASE(i) CI_SEL(i,0LL,-430080LL,1720320LL,0LL,0LL,0LL)
#define CI_DELTA(i) CI_SEL(i,0LL,1365LL*1280+20735,-13650LL*1280,46410LL*1280,-62985LL*1280,29393LL*1280)
#define CI_END(i) (-1000*CI_BASE(i)-224*CI_DELTA(i))
#define CI_START(i) (-CI_BASE(i))
CI_POS(CI_START,0,250);
CI_POS(CI_END,0,250);

/* r and g use millionths. L uses 1e-5. Bound A_g below and the diagonal plus
   i-1 off-diagonals B_r above at scale 10^7. A positive determinant
   at the printed ceiling would have to violate the final comparison. */
#define CI_X(g) (875000LL*163840+4147LL*(g))
#define CI_A(g) (61440LL*1000000+31027LL*(g))
#define CI_B(i,r) (1228800LL*1000000+671948LL*(r)-((i)-1)*CI_A(r))
#define CI_SINGLE(i,r,g,b,a,L,x,y) \
    _Static_assert((r)<=224000 && (g)<=224000 && (r)>0 && (g)>0,"envelope range"); \
    _Static_assert((r)*246570LL>=(g)*1LL*(g),"degree ten PSD"); \
    _Static_assert(CI_X(r)>=(x)*163840LL && CI_X(g)<=(y)*163840LL && \
                   (x)*881270LL>=(y)*1LL*(y),"degree two PSD"); \
    _Static_assert(CI_A(g)>=65536LL*(a) && CI_B(i,r)<=65536LL*(b),"outward coefficients"); \
    _Static_assert((((i)*1LL*(a)*(a)+1054215LL*(b))/100)*(L)>22332616LL*(b)*1000,"residual ceiling");
#define CI_ROWS(X) \
    X(1,203496,224000,20836468,1043549,2018351,880150,880670) \
    X(2,203496,224000,19802626,1043549,1918281,880150,880670) \
    X(3,203496,224000,18768784,1043549,1818203,880150,880670) \
    X(4,203496,224000,17734942,1043549,1718118,880150,880670) \
    X(5,202408,223400,16692005,1043265,1618025,880123,880655) \
    X(6,199879,222000,15638734,1042602,1517921,880059,880620) \
    X(7,197187,220500,14586650,1041892,1417805,879991,880582) \
    X(8,193981,218700,13533549,1041040,1317673,879909,880536) \
    X(9,190449,216700,12481375,1040093,1217522,879820,880485) \
    X(10,186254,214300,11428572,1038957,1117348,879714,880425)
CI_ROWS(CI_SINGLE)
#define CI_LIMIT(i,r,g,b,a,L,x,y) CI_L##i=L,
enum { CI_ROWS(CI_LIMIT) CI_LIMIT_COUNT=10 };
#undef CI_LIMIT

/* Strict upper bounds for positive kernel-2 residual ratios, scaled
   by 100000. Zero means unsupported. Only apply to compatible lines. */
static inline int d5_cut_incidence_ceiling(int i) {
#define CI_LOOKUP(j,r,g,b,a,L,x,y) case j: return CI_L##j;
    switch (i) {
        CI_ROWS(CI_LOOKUP)
        default: return 0;
    }
#undef CI_LOOKUP
}
#undef CI_ROWS

/* D q - (F-U) in units of 1/(384*10^8). For the second inequality
   round .967 D down, multiplying only q>=0. */
#define CI_Q(i) CI_SEL(i,0LL,-128LL,512LL,0LL,0LL,0LL)
#define CI_J(i) (750LL*CI_N(i)-384LL*CI_U*CI_ONE(i))
#define CI_MAJ(i) (CI_D*CI_Q(i)-CI_J(i))
#define CI_SMALL(i) ((CI_D*967/1000)*CI_Q(i)-CI_J(i))
CI_POS(CI_SMALL,250,400);
CI_POS(CI_SMALL,400,450);
CI_POS(CI_SMALL,450,500);
CI_POS(CI_SMALL,500,700);
CI_POS(CI_SMALL,700,900);
CI_POS(CI_SMALL,900,957);
CI_POS(CI_MAJ,957,1000);

/* The distinguished edge. Bound 9J/8 + .967(1.487-q) by 1.525.
   The constant rounds down, and so does the multiplier of q. */
#define CI_EDGE(i) (384LL*(CI_D*8*(1525000-967*1487)/1000000)*CI_ONE(i) \
                   -9*CI_J(i)+(CI_D*8*967/1000)*CI_Q(i))
CI_POS(CI_EDGE,610,800);
CI_POS(CI_EDGE,800,957);
#define CI_UP(z,k) _Static_assert(750LL*CI_AT(CI_N,z)+3750LL-384LL*CI_U \
                                    <384LL*CI_D*(k)/1000,"J at " #z)
CI_UP(610,271);
_Static_assert(1487*8+271<1525*8 && 782*782>610000 && 3*390000<1082*1082 &&
               4*957000>1864*1864,"short and middle ranges");

/* Projection onto the three-sphere. 8*tau + sqrt(18+64*tau^2)
   is below 4.5*(1+tau) at tau=.061. */
_Static_assert(22LL*1000000 < 3LL*1978*61*61 &&
               (9*1061-16*61)*(9*1061-16*61)>4*(18000000+64*61*61),"cap moment");
#define CI_CAP(a,b,m,z,k,y,u) \
    _Static_assert(2*(m)>(a) && (2*(m)-(a))*(2*(m)-(a))>=3*(1000000-(a)*(a)) && \
                   (m)*(m)<=1000*(z) && (b)*(b)<=1000*(y),"cap radius"); \
    CI_UP(z,k); CI_UP(y,u); \
    _Static_assert(36*(k)+9*(u)<8*1525,"marked star")
_Static_assert(978*978<957000 && 670*670<450000,"overlap");
CI_CAP(978,983,670,449,116,967,884);
CI_CAP(983,986,651,424,95,973,904);
CI_CAP(986,1000,638,408,83,1000,1001);

/* A single mixed neighbor has at most .012 additional cost on
   z in [1/4,.751]. Common multiplier 819200000000. */
#define CI_GAP(i) (16000LL*CI_N(i)+8192LL*(-CI_U+CI_D*12/1000)*CI_ONE(i) \
                 -127LL*(10000*CI_BASE(i)+2205*CI_DELTA(i)))
CI_POS(CI_GAP,250,500);
CI_POS(CI_GAP,500,650);
CI_POS(CI_GAP,650,751);
CI_UP(751,440);
_Static_assert(750LL*CI_AT(CI_N,750)-384LL*CI_U >384LL*CI_D*437/1000,"strong edge");

/* For 33 points outside five lines, take the low vertices at 100
   and the high at x and y. q is the upper energy at these integer
   weights, multiplied by 100000. Use L < 16.1805. */
_Static_assert(CI_L5<1618050,"five singleton ceiling");
#define CI_LOW(n) ((n)*202020LL*10000)
#define CI_HI(c,B) ((c)*(c)*100000LL+(2*(c)-100)*100LL*(B))
#define CI_CROSS(x,y,B) (2LL*(100-(x))*(100-(y))*(B))
#define CI_EXCLUDE(w,q) ((w)*1LL*(w)*1000000000LL>161805LL*(q))
#define CI_TWO (CI_LOW(31)+2*75*75*100000LL+152500LL*10000)
#define CI_THREE (CI_LOW(30)+CI_HI(81,148700)+2*CI_HI(94,115500) \
                  +CI_CROSS(81,94,101100)+CI_CROSS(94,94,100000))
#define CI_FOUR (CI_LOW(29)+CI_HI(87,131500)+3*CI_HI(94,115500) \
                 +CI_CROSS(87,94,102020)+3*CI_CROSS(94,94,101100)/2)
#define CI_FIVE (CI_LOW(28)+5*CI_HI(94,115500)+5*CI_CROSS(94,94,102020)/2)
_Static_assert(CI_EXCLUDE(3250,CI_TWO),"two unrestricted");
_Static_assert(CI_EXCLUDE(3269,CI_THREE),"one unrestricted, two fours");
_Static_assert(CI_EXCLUDE(3269,CI_FOUR),"one five, three fours");
_Static_assert(CI_EXCLUDE(3270,CI_FIVE),"five fours");
_Static_assert(!CI_EXCLUDE(3250,CI_TWO+10000000LL),"excessive star allowance");

/* Transfer only row zero from D5ThreeComponents.md. All inputs
   use the SAME J. The two cut profiles have deficiency one. */
#define CI_5 299500LL
#define CI_9 475000LL
#ifdef D5_CUT_OLD_LIFT_CONTROL
#define CI_13 642233LL
#else
#define CI_13 643250LL
#endif
#define CI_R (CI_5+CI_9+CI_13)
_Static_assert(11+10+9+13==43 && 10+2-11==1,"first profile");
_Static_assert(9+7+5+9+13==43 && 7+3-9==1,"second profile");
_Static_assert(CI_9+CI_13-CI_L10==902 && 1000000+CI_9+CI_13<2118412,"singleton gain");
_Static_assert(CI_L7-CI_R==55 && CI_9+642233<CI_L10,"two open controls");
/* Conditional threshold only. A later whole-component estimate can
   use different weights if it still proves the same J-energy bound. */
_Static_assert(CI_5+CI_9+643306LL==CI_L7+1,"order thirteen threshold");

/* R and alpha at 1e5. Coefficients at 1e7, with negative terms
   rounded toward zero. This applies to the second profile. */
#define CI_ALPHA 101600LL
#define CI_ENERGY (CI_R*100000*22332616LL-CI_R*CI_R*1054215LL \
                  -14*CI_R*CI_ALPHA*1041892LL+7*CI_ALPHA*CI_ALPHA*14586650LL)
_Static_assert(CI_ENERGY<133000000000000LL,"projection residual");
_Static_assert(133LL*2128<535LL*535,"Cauchy error");
_Static_assert(7*CI_ALPHA*1041892LL+CI_R*1054215LL-53500000000LL
               >97700LL*22332616LL,"required cut charge");
_Static_assert(977LL*13*100000>1974LL*CI_13 && CI_13<495LL*1300,"internal star");
_Static_assert(495*1487<977000,"thirteen alone");
#define CI_MIN(i) (CI_J(i)+(384LL*CI_D/50)*CI_ONE(i))
CI_POS(CI_MIN,0,125);
CI_POS(CI_MIN,125,250);
_Static_assert(5000000+CI_5<104000*51,"pentagon weights");
_Static_assert(2*1040*440<977000 && 1040*1011+12000-545*437<977000,"degree two cut");
_Static_assert(4*8661*8661>300000000 && 8661*8661<75100000,"strong matching");

/* Sorted pair of internal depths, largest in [l,h]/1000, second
   at most m/1000. Use the triangle inequality only above .880. */
#define CI_TWO_LOW(l,h,m,z,k,y,u) \
    _Static_assert(((l)==500 && (m)==(h)) || \
                   ((l)>=880 && 2*(m)>(l) && (2*(m)-(l))*(2*(m)-(l))>=3*(1000000-(l)*(l))), \
                   "depth contraction"); \
    _Static_assert((m)*(m)<=1000*(z) && (h)*(h)<=1000*(y) && (k)+(u)<974,"star upper"); \
    CI_UP(z,k); CI_UP(y,u)
CI_TWO_LOW(500,880,880,775,473,775,473);
CI_TWO_LOW(880,900,852,726,406,810,526);
CI_TWO_LOW(900,920,828,686,357,847,589);
CI_TWO_LOW(920,930,800,640,305,865,624);
CI_TWO_LOW(930,940,784,615,277,884,663);
CI_TWO_LOW(940,950,766,587,247,903,706);
CI_TWO_LOW(950,960,746,557,216,922,753);
CI_TWO_LOW(960,965,723,523,182,932,780);
CI_TWO_LOW(965,970,710,505,165,941,805);

#ifndef CNC_D5_CUT_INCIDENCE_LIBRARY
/* Compiling the assertions above is the proof. The standalone entry
   checks just the lookup interface. It does not replay prerequisites. */
int main(void) {
    return d5_cut_incidence_ceiling(0)!=0 || d5_cut_incidence_ceiling(1)!=CI_L1 ||
           d5_cut_incidence_ceiling(10)!=CI_L10 || d5_cut_incidence_ceiling(11)!=0;
}
#endif
