/* Projection of a set of compatible witnesses perpendicular to BOTH
   endpoints of a deep edge. The remaining space has dimension three.
   Integer certificate and box cuts for D5WitnessProjection.md. */
#ifndef CNC_D5_WITNESS_PROJECTION_INC
#define CNC_D5_WITNESS_PROJECTION_INC
#include "d5_syndrome_limits.h"
#include "../../../libs/cnc-conic/include/cnc/conic/packing/Dim5GramCompletion.h"

typedef struct {int lo,hi,eps,single;} D5WpBand;
static const D5WpBand d5wp_band[]={
    {675,829,15,19},{829,850,8,1},{850,879,22,1},
    {879,900,12,0},{900,940,22,0},{940,971,15,0}
};
enum { D5WP_LEN=sizeof d5wp_band/sizeof *d5wp_band };

/* Legendre coefficients of sum a_i t^i, with positive denominators
   cleared separately. Require the Delsarte quotient strictly below n. */
static inline int d5wp_lp(int a0,int a1,int a2,int a3,int a4,int n){
    int mean=15*a0+5*a2+3*a4;
    return mean>0 && 5*a1+3*a3>=0 && 14*a2+12*a4>=0 &&
           a3>=0 && a4>=0 && 15*(a0+a1+a2+a3+a4)<n*mean;
}
/* D5MissingRoots.md. The last p rows represent antipodal pairs.
   To obtain m rows with every interval in the grid, any uncertain
   edge requires omitting at least one endpoint. */
static inline int d5wp_grid(D5QRange r,int den){
    int64_t a=(int64_t)den*r.lo,b=(int64_t)den*r.hi,u=D5G_UNIT;
    return (a>=-u && b<=u) || a>=(den/2-1)*u || b<=-(den/2-1)*u;
}
static const int d5wp_den[5]={550,420,350,310,280};
static inline int d5wp_stability(int m,int den,int tol){
    /* r=(m-1)/b, where b=(m-13)/2. Check r/den<=1/15 and
       (25r/49+sqrt(r))/den < tol/100 by squaring. */
    int64_t a=2*(m-1),b=m-13;
    int64_t q=49*b*den*tol-2500*a;
    return den>=150 && !(den&1) && 15*a<=den*b &&
        q>0 && q*q>4900*4900*a*b;
}
static inline int d5wp_subset(const D5GBox *b,const int *row,int n,
                              unsigned omit,int drop,int den){
    for(int i=1;i<n;i++)if(!(omit>>i&1u))
        for(int j=0;j<i;j++)if(!(omit>>j&1u)){
            if(d5wp_grid(b->pair[d5g_index(row[i],row[j])],den))continue;
            return drop && (d5wp_subset(b,row,n,omit|(1u<<i),drop-1,den) ||
                            d5wp_subset(b,row,n,omit|(1u<<j),drop-1,den));
        }
    return 1;
}
/* D5Syndrome.md. Degrees and counts are upper bounds on exceptions.
   Products incident to a represented antipodal pair have multiplicity
   two, or four if both rows represent pairs. */
static inline int d5wp_possible(D5QRange v){
    const int u=D5G_UNIT,e=D5G_UNIT/QS_GRID;
    return !(v.hi<=-u+e || (v.lo>=-u/2-e && v.hi<=-u/2+e) ||
             (v.lo>=-e && v.hi<=e) || v.lo>=u/2-e);
}
static inline int d5wp_syndrome(const D5GBox *b,const int *rows){
    const int n=rows?19:b->n;
    if(!rows && n+b->p!=41)return D5G_OPEN;
    const int max_cost=rows?1:4;
    int degree[41]={0},edges=0,incident=0;
    int three=0,seven=0,eight=0;
    for(int gap=1;gap<n;gap++)for(int i=gap;i<n;i++){
        int j=i-gap;
        D5QRange v=b->pair[d5g_index(rows?rows[i]:i,rows?rows[j]:j)];
        if(!d5wp_possible(v))continue;
        int a=1+(!rows && i>=n-b->p),c=1+(!rows && j>=n-b->p);
        if(!degree[i])incident+=a;
        if(!degree[j])incident+=c;
        if(!rows){
            if(degree[i]<3 && degree[i]+c>=3)three+=a;
            if(degree[j]<3 && degree[j]+a>=3)three+=c;
            if(degree[i]<7 && degree[i]+c>=7)seven+=a;
            if(degree[j]<7 && degree[j]+a>=7)seven+=c;
            if(degree[i]<8 && degree[i]+c>=8)eight+=a;
            if(degree[j]<8 && degree[j]+a>=8)eight+=c;
        }
        degree[i]+=c;degree[j]+=a;edges+=a*c;
        if(rows?(incident>=13 && edges>=17):
           (incident>=29 && edges>=65 && (three>=17 || seven>=10 || eight>=7)))
            return D5G_OPEN;
    }
    if(edges<(rows?QS_LINES:QS_POINTS))return D5G_RANK;
    /* At least 25 degree <=2 points force 31 pins. In the
       orthogonal case the different supports give the same test. */
    if(!rows && three<17 && seven<10 && eight<7)return D5G_RANK;
    int count[5]={0};
    for(int i=0;i<n;i++)if(degree[i]<=max_cost)
        count[degree[i]]+=1+(!rows && i>=n-b->p);
    /* Among the cap+1 cheapest rows still available, one raises rank.
       At most r have already been erased. */
    int r=0;
    for(int k=0;k<4;k++){
        int left=qs_prefix_cap[k]/(rows?2:1)+r;
        int d=0;
        while(d<=max_cost && left>=count[d]){left-=count[d];++d;}
        r+=d;
        if(r>max_cost)return D5G_OPEN;
    }
    if(!r)return D5G_RANK;
    return edges<(rows?17:r+qs_point_floor[4-r])?D5G_RANK:D5G_OPEN;
}
static inline int d5wp_frame(const D5GBox *b){
    if(d5wp_syndrome(b,NULL)!=D5G_OPEN)return D5G_RANK;
    int row[17],n=0;
    if(b->n+b->p!=41 || b->p<15 || b->p>17)return D5G_OPEN;
    for(int j=b->n-b->p;j+1<b->n;j+=2)
        if(!d5wp_grid(b->pair[d5g_index(j+1,j)],150) && ++n>b->p-15)
            return D5G_OPEN;
    for(int i=0;i<b->p;i++)row[i]=b->n-b->p+i;
    if(b->p>=16 && d5wp_subset(b,row,b->p,0,b->p-16,150))return D5G_RANK;
    return d5wp_subset(b,row,b->p,0,b->p-15,d5wp_den[0])?D5G_RANK:D5G_OPEN;
}
/* Two endpoints extending the same nineteen compatible lines
   must have absolute product >=.9711 in the certified frames. */
static inline int d5wp_twenty(const D5GBox *b,uint64_t set){
    int row[19],n=0,bad=0;
    for(int i=0;i<b->n;i++)if((set>>i)&1u){
        if(n==19)return D5G_OPEN;
        row[n++]=i;
        if(!(n%2) && !d5wp_grid(b->pair[d5g_index(i,row[n-2])],280))++bad;
    }
    if(n!=19)return D5G_OPEN;
    if(d5wp_syndrome(b,row)!=D5G_OPEN)return D5G_RANK;
    for(int m=19-bad;m>=15;m--)
        if(d5wp_subset(b,row,19,0,19-m,d5wp_den[m-15]))return D5G_RANK;
    return D5G_OPEN;
}
/* Cubic sign correction in the four-space perpendicular to x+z.
   The projected quartic uses weight (1-y^2)^2 at height y. The two
   bounds apply to every twelve witnesses. See D5WitnessSigns.md. */
#include "d5_witness_heights.h"
static inline int d5wp_cubic(int m,int h,int cost){
    /* h/10000 bounds y^2. Include (m-11)/4+3h for the harmonic
       diagonal and round the total coefficient upwards. */
    if(m<12 || m>19 || h<0 || h>800 || cost<0 || cost>10000)return 0;
    int64_t u=10000;
    return (2000+250*(m-11))*u*u*u+3000*h*u*u+500*(m-1)*u*d5b_square(5000+h)+
        1000LL*(m-1)*h*(12500*u+2*h*u+d5b_square(h))<=cost*u*u*u;
}
static inline int d5wp_pole(int c,int t){
    /* 4 times the numerator of X^2 - (1-y^2)/4. */
    int64_t h=d5b_square(c);
    return h*1000000-8000000LL*c*t+(4000000+3*h)*d5b_square(t)<0;
}
static inline int d5wp_axis_proof(void){
    if(240*240>58000 || 807*807<650000 || 3350*299<1000000 ||
       299*49>15000 || 283*283<80000 || d5wp_height[0]!=132)return 0;
    for(int c=240;c<=807;c+=567)
        if(!d5wp_pole(c,132) || !d5wp_pole(c,283))return 0;
    /* Linearize -6 S^2/7 at T=m*h/10000, check both endpoints
       S=0,T in units of 1/(7*10^8). */
    static const int h[8]={175,289,380,463,529,576,625,676};
    static const int cost[8]={4030,4750,5420,6130,6820,7460,8100,8830};
    for(int k=0;k<8;k++){
        int m=12+k;
        int64_t t=m*h[k],bound=43750000LL*(m+1)*(m-11);
        if(d5wp_height[k]<132 || d5b_square(d5wp_height[k])>100*h[k] ||
           !d5wp_cubic(m,h[k],cost[k]) ||
           21000000LL*m+6*t*t>=bound || 70*cost[k]*t-6*t*t>=bound)return 0;
    }
    if(!d5wp_cubic(12,800,5590) || d5wp_cubic(12,175,3900) || d5wp_pole(807,100))return 0;
    return 360000+5590*80<812500 && 30*30*1000000LL < 58000LL*132*132;
}
static inline int d5wp_axis(const D5GBox *b,int i,int j,uint64_t set){
    D5QRange a=b->pair[d5g_index(i,j)];
    int64_t den=2LL*D5G_UNIT*(D5G_UNIT+a.lo),v[19];
    int n=0;
    /* Track the nineteen smallest upper bounds. Larger bounds than
       .08 cannot violate either test and need no insertion. */
    for(int y=0;y<b->n;y++)if((set>>y)&1){
        D5QRange r=b->pair[d5g_index(i,y)],s=b->pair[d5g_index(j,y)];
        int64_t h=d5b_max_sq(r.lo+s.lo,r.hi+s.hi);
        if(25*h>2*den)continue;
        int k=n;
        while(k && v[k-1]>h){
            if(k<19)v[k]=v[k-1];
            --k;
        }
        if(k<19)v[k]=h;
        if(n<19)++n;
    }
    if(n>=12){
        int64_t sum=0;
        for(int k=0;k<12;k++)sum+=v[k];
        if(25*sum<=2*den)return D5G_RANK;
        for(int k=11;k<n;k++)if(v[k]*1000000<=den*d5b_square(d5wp_height[k-11]))return D5G_RANK;
    }
    return D5G_OPEN;
}
static inline int d5wp_proof(void){
    if(!d5wp_axis_proof())return 0;
    if(!d5wp_stability(16,150,6) || D5G_UNIT%QS_GRID)return 0;
    for(int m=15;m<=19;m++)
        if(!d5wp_stability(m,d5wp_den[m-15],2) || d5wp_den[m-15]<280)return 0;
    /* t^2(1000t^2-296) and (1+t)(5t+3)^2(1000t-355). */
    if(!d5wp_lp(0,0,-296,0,1000,7) ||
       !d5wp_lp(-9*355,9000-39*355,39000-55*355,55000-25*355,25000,10) ||
       d5wp_lp(0,0,-296,0,1000,6) ||
       d5wp_lp(-9*355,9000-39*355,39000-55*355,55000-25*355,25000,9))
        return 0;
    int at=675;
    for(int j=0;j<(int)D5WP_LEN;j++){
        const D5WpBand *b=d5wp_band+j;
        int64_t l=b->lo,u=b->hi,e=b->eps,h=500-e;
        if(l!=at || u<=l || u>971 || e<1 || e>25)return 0;
        /* Low/low projection loss <=1/38. */
        if(2*e*e*38>1000*(1000-u) || 1000*20*20>=296*37*37)return 0;
        /* High/high, opposite orientations required. X^2 >= x/d,
           Y^2 <= y/f. The projected product decreases in each X. */
        int64_t x=2*h*h,d=1000*(1000+u),y=e*e,f=2000*(1000-u);
        if(2*h*h<=1000*(1000-l) ||
           x*1000000<460*460*d || 500000LL*1000000>550*550*1000LL*(1000+l) ||
           100*y>f || 510*550>=990*460)return 0;
        if(500*d*f-1000*x*f+1000*y*d>355*(d*f-x*f-y*d))return 0;
        /* Low/high or high/low. A cap with axial height >sqrt(3)/2
           has at most one line after orientation. Height >1 is impossible. */
        if(b->single!=19){
            int64_t z=1000*h-l*e;
            if((b->single!=0 && b->single!=1) || l*h<=1000*e ||
               4*z*z<=(4-b->single)*1000000*(1000000-l*l))return 0;
        }
        at=b->hi;
    }
    return at==971;
}

static inline int d5wp_kind(D5QRange r,int eps){
    int64_t a=(int64_t)r.lo*1000,b=(int64_t)r.hi*1000;
    int64_t l=(int64_t)eps*D5G_UNIT,h=(int64_t)(500-eps)*D5G_UNIT;
    return a>=-l && b<=l?0:a>=h || b<=-h?1:-1;
}

/* Every selected row, and each pair of selected rows, must already
   be compatible. Count only forced occupancies. An
   undecided row cannot increase a forced count. Try all overlapping
   depth bands and retain the box if any one survives. */
static inline int d5wp_bands(const D5GBox *b,int i,int j,uint64_t set){
    D5QRange a=b->pair[d5g_index(i,j)];
    int64_t lo=-1000LL*a.hi,hi=-1000LL*a.lo;
    if(lo<675LL*D5G_UNIT || hi>971LL*D5G_UNIT)return D5G_OPEN;
    for(int k=0;k<(int)D5WP_LEN;k++){
        const D5WpBand *v=d5wp_band+k;
        if(lo>(int64_t)v->hi*D5G_UNIT || hi<(int64_t)v->lo*D5G_UNIT)continue;
        int used[4]={0};
        for(int y=0;y<b->n;y++)if((set>>y)&1){
            int r=d5wp_kind(b->pair[d5g_index(i,y)],v->eps);
            int s=d5wp_kind(b->pair[d5g_index(j,y)],v->eps);
            if(r>=0 && s>=0)++used[2*r+s];
        }
        if(used[0]<=6 && used[3]<=9 &&
           used[1]<=v->single && used[2]<=v->single)return D5G_OPEN;
    }
    return D5G_RANK;
}
static inline int d5wp_test(const D5GBox *b,int i,int j,uint64_t set){
    D5QRange a=b->pair[d5g_index(i,j)];
    if(-1000LL*a.hi<675LL*D5G_UNIT || -1000LL*a.lo>971LL*D5G_UNIT)return D5G_OPEN;
    if(d5wp_axis(b,i,j,set)!=D5G_OPEN || d5wp_twenty(b,set)!=D5G_OPEN)return D5G_RANK;
    return d5wp_bands(b,i,j,set);
}
#endif
