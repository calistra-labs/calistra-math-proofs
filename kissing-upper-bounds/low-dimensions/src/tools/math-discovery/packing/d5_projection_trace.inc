/* Diagonal observations and a trace crossing. See D5ProjectionTrace.md.
   All positive conclusions use the integer checks below. */
#ifndef D5_PROJECTION_TRACE_INC
#define D5_PROJECTION_TRACE_INC
#include "d5_projection_trace_data.inc"

typedef struct {
    FwFilter f[2];
    int64_t total;
} FdBound;

static int fd_vertex(const FwTest *t,FdBound *a,int verbose){
    int64_t lo[13]={0},hi[13]={0};
    if(t->n!=7||t->m<80900000||t->m>83900000||t->hi<t->m||t->hi>86500000||
       t->l<20000000||t->l>26000000||t->b<52000000||t->b>70000000||
       t->s<410000000||t->s>420000000||t->t!=120000000||t->gap||
       fw_abs(t->mix)>TR||fw_abs(t->cyc)>2*TR)return 0;
    for(int j=0;j<FW_TERM;j++)if(t->pair[j][2]&&t->pair[j][0]!=4)return 0;
    for(int j=0;j<4;j++)if(t->w[j]<TR/5)return 0;
    if(fw_pair(t,0,lo,hi)<0||!fw_filter(a->f,7,t->v,t->l)||
       !fw_filter(a->f+1,7,t->w,t->b)||a->f[0].alpha>27000000||a->f[1].alpha>71000000)return 0;
    int64_t z=fw_poly(0,lo,hi)+tr_h(t->b,4000000);
    int64_t y=fw_poly(TR50,lo,hi)+tr_h(t->l,TR/4)+tr_h(t->b,250000);
    int64_t out=17*(fw_poly(TR,lo,hi)+t->l+tr_h(t->b,64000000)-2*tr_l(t->l,t->s)-tr_l(t->b,8LL*t->t/5))
        +5*tr_h(t->l,tr_h(t->s,t->s))+14*tr_h(t->b,tr_h(t->t,t->t))+272*z;
    a->total=out+34LL*t->mix+7LL*t->cyc;
    FwDiag diag={t,{a->f,a->f+1},{0},d5f_ce(y-z,2),0};
    if(verbose)printf("TRACE m%d s%d total%lld\n",t->m,t->s,(long long)a->total);
    return a->total<0&&fw_row_impl(t,1,a->f,a->f+1,t->mix,verbose,&diag)&&
        fw_row(t,2,a->f,a->f+1,t->cyc,verbose);
}

/* The means a,b,c of the three signed lags (first lag negated)
   satisfy 1042 a <= 650 + 464 b, c >= a-1, c <= -1/10. */
static int fd_sign(const FwTest *t,const FdBound *a,int first,int verbose){
    const int64_t *v=a->f[0].v;
    if(v[1]>0||v[2]>0||v[3]<0||1042*v[2]<464*v[1])return 0;
    int64_t x=first?t->m:d5f_mn(84650000,t->hi);
    int64_t y=first?TR/2:d5f_fl(1042*x-650LL*TR,464);
    int64_t z=first?x-TR:-TR/10;
    int64_t trace=(17LL*TR-5LL*t->s)*t->l+7LL*(TR*v[0]+2*(-x*v[1]+y*v[2]+z*v[3]));
    if(verbose)printf("TRACE endpoint s%d sign_bound%lld\n",t->s,(long long)trace);
    return first?trace>0:trace<0;
}

/* Bound the spectral change of the two normalized filters. The
   rational Gram matrices used for their synthesis sum to I up to a
   row sum of 10000/TR. Each entry rounds by at most four units. */
static int64_t fd_change(const FwTest *t,const FwTest *u,int e){
    int64_t l=e?t->b:t->l,m=e?u->b:u->l,delta=0;
    const int *v=e?t->w:t->v,*w=e?u->w:u->v;
    for(int j=0;j<4;j++){
        int64_t r=fw_abs(d5f_fl(TR*(int64_t)v[j],l)-d5f_fl(TR*(int64_t)w[j],m))+1;
        delta=d5f_mx(delta,r);
    }
    delta=tr_h(delta,TR+10000)+d5f_ce(28LL*TR,l)+d5f_ce(28LL*TR,m);
    return e?tr_h(28000000,delta):fw_abs((int64_t)t->s-u->s)+tr_h(175000000,delta);
}

static int fd_join(const FwTest *t,const FwTest *u,const FdBound *a,const FdBound *b,
                   int64_t *worst,int verbose){
    if(u->m!=t->m||u->hi!=t->hi)return 0;
    int64_t cost=0;
    for(int e=0;e<2;e++){
        int64_t d=fd_change(t,u,e),l=e?d5f_mx(t->b,u->b):d5f_mx(t->l,u->l);
        if(d>TR)return 0;
        cost+=d5f_ce(17*l*tr_h(d,d),4LL*(e?FD_C:FD_B));
    }
    int64_t bound=d5f_mx(a->total,b->total)+cost;
    *worst=d5f_mx(*worst,bound);
    if(verbose||bound>=0)printf("TRACE join s%d..%d cost%lld upper%lld\n",t->s,u->s,(long long)cost,(long long)bound);
    return bound<0;
}
static int fd_controls(void){
    FwTest t=fd_data[0];
    FdBound a;
    if(!fd_vertex(&t,&a,0)||!fd_sign(&t,&a,1,0)||fd_sign(&t,&a,0,0))return 0;
    t.w[0]=0;
    if(fd_vertex(&t,&a,0))return 0;
    t=fd_data[0];t.mix-=1000000;
    if(fd_vertex(&t,&a,0))return 0;
    t=fd_data[0];t.cyc+=1000000;
    if(fd_vertex(&t,&a,0))return 0;
    t=fd_data[0];t.pair[0][0]=10;
    if(fd_vertex(&t,&a,0))return 0;
    int64_t worst=INT64_MIN;
    t=fd_data[0];t.hi++;
    if(fd_join(&t,fd_data,&a,&a,&worst,0))return 0;
    puts("TRACE controls rejected reversed sign, invalid spectrum, mixed and total bounds, wrong degree and mismatched intervals.");
    return 1;
}
static int fd_cover(int verbose){
    const int count=(int)(sizeof(fd_data)/sizeof(fd_data[0]));
    FdBound a[2]={0};
    int reach=fw_max_floor(7),chains=0;
    int64_t worst=INT64_MIN;
    if(FD_Q!=12000000||FD_R!=4000000||FD_B!=142000000||FD_C!=128000000)return 0;
    for(int i=0;i<count;i++){
        const FwTest *t=fd_data+i;
        int first=!i||t->m!=t[-1].m,last=i+1==count||t->m!=t[1].m;
        FdBound *cur=a+(i&1);
        if(!fd_vertex(t,cur,verbose)){printf("TRACE failed vertex %d\n",i);return 0;}
        if(first){
            if(last||t->m>(reach-20)*100000||!fd_sign(t,cur,1,verbose))return 0;
            ++chains;
        }else if(!fd_join(t-1,t,a+((i-1)&1),cur,&worst,verbose))return 0;
        if(last){
            if(!fd_sign(t,cur,0,verbose)||t->hi<=reach*100000||t->hi%100000)return 0;
            reach=t->hi/100000;
            printf("TRACE excluded [%d,%d]/100000000\n",t->m,t->hi);
        }
    }
    if(reach<fw_min_cap(7)+20||!chains||worst>=0)return 0;
    printf("TRACE n7 chains=%d vertices=%d segments=%d upper=%lld/100000000 spread_strictly_above=20/1000\n",
        chains,count,count-chains,(long long)worst);
    return 1;
}
#endif
