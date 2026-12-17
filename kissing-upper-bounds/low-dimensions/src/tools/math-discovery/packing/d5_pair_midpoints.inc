/* Midpoint tensor and unnormalized difference axes.
   See D5PairMidpoints.md. The tests use all nonsingleton components
   together. Distinct product intervals are never rounded to matches. */
typedef struct {
    int gap[3],keep[3],active;
} MdMidpoint;

/* G is the proposed upper bound on the sum of 1+x.y, in thousandths.
   For h=1,2,3 leave 2h-1 vertices per nonsingleton component.
   Compare the remaining margin in units of 1/4000000 to
   .434 h sqrt(k G/2000). The other square terms round upwards. */
static int md_mid_forbidden(int k,int h,int r,int g){
    if(k<0 || k>19 || h<1 || h>3 || r<0 || r>8 || g<0 || g>130)return 0;
    int64_t left=11LL*4000000/14-2*(2843+1680*h)*g-
                 (1030*g*g+999)/1000-(h==3?4*1502*r:0);
    return left>0 && left*left>8000LL*434*434*h*h*k*g;
}
static int md_mid_limits(MdMidpoint *a,int s,int r){
    if(s<0 || s>19 || r<3 || r>8)return 0;
    for(int j=0;j<3;j++){
        int k=19-s-j*r,g=130;
        if(k<0)return 0;
        while(g>0 && !md_mid_forbidden(k,j+1,r,g))--g;
        if(g<(j==0?130:j==1?59:36))return 0;
        a->keep[j]=k;a->gap[j]=g;
    }
    a->active=1;
    return 1;
}
/* Bound 2 t^2(t^2-1/4) by .434 z+1.680 z^2 for a pair midpoint
   length z and t<=1/2+z(.867-z/2). On the cell [i,i+1]/1000
   use c/2000 for .867-z/2 and d/1000 for z(.867-z/2). */
static int md_mid_proof(void){
    if(4*867*867<3000000 || 2*434<867 || 260*260<65000 ||
       4*870*870<=3000000 || 35*2843<12*22000-35*(2200+2500) ||
       700*1030<1000*(700+224+35-240) || 6*(22000-130)<35*2750 ||
       4*1502<3*2002)return 0;
    for(int i=0;i<260;i++){
        int64_t c=1734-i,d=(c*(i+1)+1999)/2000;
        if(c*c*(2500000+4000*d+2*d*d)>1930000LL*4000000)return 0;
    }
    /* Any maximum matching of size 19, before choosing an extremal
       representative. The smaller bounds allow r=1 or 2 as well. */
    if(!md_mid_forbidden(19,1,8,130) || !md_mid_forbidden(18,2,8,54) ||
       !md_mid_forbidden(17,3,8,29))return 0;
    for(int r=3;r<=8;r++)for(int i=0;5*r+2*i+r-3<=41;i++){
        MdMidpoint a={0};
        int s=i+r-3;
        if(!md_mid_limits(&a,s,r))return 0;
        for(int j=0;j<3;j++){
            int g=a.gap[j],k=a.keep[j];
            if(!md_mid_forbidden(k,j+1,r,g) || md_mid_forbidden(k,j+1,r,g+1))return 0;
        }
    }
    return 1;
}
/* All edges with certified gap <= .130 form a matching. For each
   component keep its cheapest m/2-j edges. If this many are not
   forced, leave that particular inequality open. */
static int md_mid_box(const MdMidpoint *a,const D5GBox *b,int start,
                      int r,const int *order,unsigned tests){
    if(!a->active)return 1;
    const int u=D5G_UNIT;
    int sum[3]={0},have[3]={0};
    for(int k=0;k<r;k++){
        int m=order[k],n=0,total=0,first=0,second=0;
        uint64_t used=0;
        if(start<0 || m<5 || !(m&1) || start+m>b->n)return -1;
        for(int i=1;i<m;i++)for(int j=0;j<i;j++){
            int gap=u+b->pair[d5g_index(start+i,start+j)].hi;
            if(gap>130*u/1000)continue;
            if(gap<0)return -1;
            uint64_t ends=gx_bit(i)|gx_bit(j);
            if(used&ends)return 0;
            used|=ends;
            ++n;total+=gap;
            if(gap>first){second=first;first=gap;}
            else if(gap>second)second=gap;
        }
        if(n+2<m/2)return 1;
        for(int j=m/2-n;j<3;j++){
            int drop=n+j-m/2;
            sum[j]+=total-(drop?first:0)-(drop==2?second:0);
            have[j]+=m/2-j;
        }
        start+=m;
    }
    if(start!=b->n)return -1;
    for(int j=0;j<3;j++)if((tests>>j&1u) && have[j]==a->keep[j] &&
        1000LL*sum[j]<=(int64_t)a->gap[j]*u)return 0;
    return 1;
}
/* Compare adjacent representable bounds on the same order profile.
   These are controls on the cut, independent of the actual ranges. */
static int md_mid_boundary(MdMidpoint a,int r,const int *m,int offset){
    D5GBox b;
    for(int j=0;j<3;j++){
        if(!d5g_init(&b,41,0,1))return 0;
        int left=a.gap[j]*D5G_UNIT/1000,n=a.keep[j],pos=0,last=-1;
        pos=offset;
        for(int v=0;v<r;v++){
            for(int y=0;y<m[v]/2-j;y++){
                int i=pos+2*y,z=left/n;
                if(!d5g_mark(&b,i,i+1))return 0;
                last=d5g_index(i,i+1);
                b.pair[last].hi=-D5G_UNIT+z;
                left-=z;--n;
            }
            pos+=m[v];
        }
        if(pos!=41 || n || left || last<0 || !d5g_valid(&b) ||
           md_mid_box(&a,&b,offset,r,m,7)!=0 ||
           md_mid_box(&a,&b,offset,r,m,1u<<j)!=0)return 0;
        b.pair[last].hi++;
        /* Another subtotal can still exclude this box. */
        if(md_mid_box(&a,&b,offset,r,m,1u<<j)!=1)return 0;
    }
    return 1;
}
static int md_mid_controls(void){
    MdMidpoint a={0};
    int m[3]={11,13,17};
    if(!md_mid_proof() || !md_mid_limits(&a,0,3) ||
       !md_mid_boundary(a,3,m,0))return 0;
    puts("MIDPOINT41 mass=22 gap_sum_milli=130,59,36 general=130,54,29 endpoints=passed");
    return 1;
}
