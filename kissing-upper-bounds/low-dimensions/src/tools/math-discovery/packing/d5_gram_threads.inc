/* Bound a whole core by conditioning each hub on a largest incident
   magnitude. One distinguished incidence per hub must occur, even in
   a tie. Remaining incidences obey both the order and the angular mate. */
enum { UT_STEP=10, UT_BINS=d5f_scale/(2*UT_STEP), UT_R=8, UT_BANDS=37,
       UT_STATES=2*UT_BANDS, UT_PRICES=11, UT_KERNELS=3 };
static const int ut_boundaries[UT_BANDS+1]={
    50000,60000,65000,67500,70000,71500,73000,74500,76000,77500,79000,80000,81000,
    82000,83000,84000,85000,86000,86700,87500,88000,89000,90000,91000,92000,93000,
    94000,95000,95500,96000,96500,97000,97500,98000,98500,99000,99500,100000
};
static const int ut_price[UT_PRICES]={128,96,64,112,32,0,84,88,80,92,104};
typedef struct {
    int ci,price;
    int path[42][UT_STATES][UT_STATES];
    int star[16][UT_BANDS];
} UtLane;
typedef struct {
    UtLane *lane;
    int seven,n,extra[D5M_COUNT][42],budget[D5M_COUNT];
    int64_t by[3][3],left[3][9],tails[3][42][42];
} UtTables;
typedef struct { int lo,hi; } UtRange;
static int ut_domains(UtRange *v) {
    const int64_t unit=D5P3_E/d5f_scale;
    if(ut_boundaries[0]!=d5f_scale/2 || ut_boundaries[UT_BANDS]!=d5f_scale)return 0;
    for(int i=0;i<UT_BANDS;++i) {
        const int a=ut_boundaries[i],b=ut_boundaries[i+1];
        if(a>=b || a%UT_STEP || b%UT_STEP)return 0;
        int cap=(int)d5f_mn(b,d5f_ce(d5p3_mate_up(a*unit),unit));
        v[2*i]=(UtRange){0,(int)d5f_ce(cap-d5f_scale/2,UT_STEP)};
        v[2*i+1]=(UtRange){(a-d5f_scale/2)/UT_STEP,(b-d5f_scale/2)/UT_STEP};
        if(v[2*i].hi<1 || v[2*i].hi>UT_BINS)return 0;
    }
    return 1;
}
/* A prefix of i neighbors has minimum magnitude at most sqrt((i+1)/2i).
   Also project the sum of the last i-1 neighbors onto the center and
   the deepest neighbor. Its mean depth is at most
   (x+sqrt((1-x^2)(i+1)/(i-1)))/2 for deepest depth x. */
static int ut_order_upper(int i,int lo) {
    const int64_t S=d5f_scale;
    int64_t u=d5p3_sqrt_up(d5f_ce(S*S*(i+1),2*i));
    if(2LL*i*lo*lo>=(i-1)*S*S) {
        int64_t rad=d5p3_sqrt_up(d5f_ce((S*S-(int64_t)lo*lo)*(i+1),i-1));
        u=d5f_mn(u,d5f_ce(lo+rad,2));
    }
    return (int)u;
}
/* For depths z_i let T solve sum (z_i-T)_+ = T. Applying Cauchy to
   the neighbor sum with coefficients (z_i-T)_+ proves
   T^2 + sum (z_i-T)_+^2 <= 1/2. On a closed T interval, price that
   constraint and eliminate all incident depths separately. Each bound
   holds for the whole interval. Take the worst interval at the end. */
static int ut_schur(int out[16][UT_BANDS],const int *q) {
    enum { DZ=100, DT=100, N=d5f_scale/(2*DZ) };
    const int64_t S=d5f_scale;
    const int price[]={0,1,2,3,4,5,6,8,10,12,16,20,25,32,44,64,90};
    int high[16][UT_BANDS],first[UT_BANDS],end[UT_BANDS];
    if(2*N*DZ!=S)return 0;
    for(int b=0;b<UT_BANDS;++b) {
        first[b]=(ut_boundaries[b]-S/2)/DZ;
        end[b]=(int)d5f_ce(ut_boundaries[b+1]-S/2,DZ);
        if(first[b]<0 || first[b]>=end[b] || end[b]>N)return 0;
    }
    for(int i=2;i<=15;++i) {
        int cap=N;
        if(i>=3)for(int k=1;k<N;++k) {
            int a=(int)((S/2+k*DZ)*D5G_UNIT/S);
            if(d5g_projected_star(i,a)) { cap=k; break; }
        }
        for(int b=0;b<UT_BANDS;++b) {
            int z=ut_order_upper(i,ut_boundaries[b]);
            int last=(int)d5f_ce(z-S/2,DZ);
            high[i][b]=(int)d5f_mn(cap,d5f_mn(last,end[b]));
            if(high[i][b]<1)return 0;
            out[i][b]=0;
        }
    }
    for(int t=0;2LL*t*t<=S*S;t+=DT) {
        int64_t cell[16][UT_BANDS];
        for(int p=0;p<(int)(sizeof price/sizeof price[0]);++p) {
            const int r=price[p];
            int64_t val[N],prefix[N+1];
            prefix[0]=INT64_MIN;
            for(int k=0;k<N;++k) {
                int64_t z=S/2+k*DZ,delta=d5f_mx(z-t-DT,0);
                val[k]=q[z+DZ]*S-r*delta*delta;
                prefix[k+1]=d5f_mx(prefix[k],val[k]);
            }
            for(int b=0;b<UT_BANDS;++b) {
                int64_t mark=val[first[b]];
                for(int k=first[b]+1;k<end[b];++k)mark=d5f_mx(mark,val[k]);
                int64_t cost=mark+r*(S*S/2-(int64_t)t*t);
                for(int i=2;i<=15;++i) {
                    cost+=prefix[high[i][b]];
                    if(!p || cost<cell[i][b])cell[i][b]=cost;
                }
            }
        }
        for(int b=0;b<UT_BANDS;++b)for(int i=2;i<=15;++i) {
            if(cell[i][b]>out[i][b]*S)out[i][b]=(int)d5f_ce(cell[i][b],S);
        }
    }
    /* Lifted orthoplex at depth 1/sqrt(2) with all eight neighbors. */
    for(int b=0;b<UT_BANDS;++b)
        if(ut_boundaries[b]<=70710 && ut_boundaries[b+1]>=70711 && out[8][b]<8*q[70710])return 0;
    return 1;
}
static int ut_build(UtLane *t,const int *q,const int *mate,const UtRange *domain,
                    int *v,int *next) {
    const int c=t->price;
    if(c<0 || c>2*UT_R*UT_R)return 0;
    for(int i=0;i<UT_BANDS;++i) {
        int top=ut_boundaries[i+1],low=ut_boundaries[i];
        int cost=q[top];
        for(int d=2;d<=15;++d) {
            int bound=(int)d5f_mn(top,ut_order_upper(d,low));
            if(bound<d5f_scale/2 || bound>d5f_scale)return 0;
            cost+=q[bound];
            t->star[d][i]=cost;
        }
    }
    /* Each length-one entry is just a single kernel bound. Its
       coefficient depends on both hub weights and is applied later. */
    for(int first=0;first<UT_STATES;++first) {
        UtRange left=domain[first];
        for(int end=0;end<UT_STATES;++end) {
            int a=(int)d5f_mx(left.lo,domain[end].lo);
            int b=(int)d5f_mn(left.hi,domain[end].hi);
            t->path[1][first][end]=a>b?-1:q[d5f_scale/2+b*UT_STEP];
        }
        for(int j=0;j<UT_BINS;++j) {
            int b=d5f_scale/2+(j+1)*UT_STEP;
            v[j]=j>=left.lo && j<left.hi?c*q[b]:-1;
        }
        for(int L=2;L<=41;++L) {
            for(int j=1;j<UT_BINS;++j)if(v[j]<v[j-1])v[j]=v[j-1];
            int end_bin[UT_BINS];
            for(int j=0;j<UT_BINS;++j) {
                int prev=v[mate[j]],z=q[d5f_scale/2+(j+1)*UT_STEP];
                end_bin[j]=prev<0?-1:prev+c*z;
                next[j]=prev<0?-1:prev+2*UT_R*UT_R*z;
            }
            /* The odd states partition the grid, so these scans
               together traverse each terminal bin just once. */
            for(int end=1;end<UT_STATES;end+=2) {
                int mx=-1;
                for(int j=domain[end].lo;j<domain[end].hi;++j)
                    if(end_bin[j]>mx)mx=end_bin[j];
                t->path[L][first][end]=mx;
            }
            for(int j=1;j<UT_BINS;++j)if(end_bin[j]<end_bin[j-1])end_bin[j]=end_bin[j-1];
            for(int end=0;end<UT_STATES;end+=2)t->path[L][first][end]=end_bin[domain[end].hi-1];
            int *tmp=v; v=next; next=tmp;
        }
    }
    return 1;
}
/* Independent small controls. Exhaust all pairs of grid bins for
   length two. Touching domains of a direct link share their endpoint. */
static int ut_grid_control(const UtLane *t,const int *q,const UtRange *d) {
    const int64_t S=d5f_scale;
    for(int i=1;i<UT_STATES;i+=2) {
        for(int j=1;j<UT_STATES;j+=2) {
            int expected=-1;
            if(j==i || j==i+2 || j==i-2) {
                int u=d[i].hi<d[j].hi?d[i].hi:d[j].hi;
                expected=q[S/2+u*UT_STEP];
            }
            if(t->path[1][i][j]!=expected)return 0;
            int best=-1;
            for(int k=d[i].lo;k<d[i].hi;++k)for(int l=d[j].lo;l<d[j].hi;++l) {
                int64_t a=S/2+k*UT_STEP,b=S/2+l*UT_STEP;
                if(4*(a*a-a*b+b*b)>3*S*S)continue;
                int val=t->price*(q[a+UT_STEP]+q[b+UT_STEP]);
                if(val>best)best=val;
            }
            if(t->path[2][i][j]!=best)return 0;
        }
    }
    return 1;
}
static int ut_angular(UtTables *a,int ci,int n,int grid,int target,const int *q) {
    /* The tightened seven-cycle tree exceeds 150 million nodes on a
       single worker. Keep a finite cap for the larger serial replay. */
    uint64_t limit=n==7 && target>3900 ? 1500000000ULL : 150000000ULL;
    int ok=d5f_kernel_cover(n,grid,target,limit,q)==0;
    if(!ok)return 0;
    a->extra[ci][n]=100*target;
    printf("THREAD tail kernel=%d length=%d lower=%d/100000 verified\n",ci+1,n,100*target);
    return 1;
}
/* A signed bound on a compatible nonedge. Each interval endpoint is
   an integer multiple of 1/1000. The table stores upper bounds on J
   without replacing negative values by zero. */
static int *ut_chord_table(const D5fPair3Ctx *p,int k) {
    if(k<0 || k>=D5M_COUNT || !p->valid || p->unon[k]>=0 || p->f1[k]<=0)return NULL;
    int *tab=(int *)calloc(501*501,sizeof *tab);
    if(!tab)return NULL;
    const int *coeff=d5p3_certs[k].c;
    int64_t u=p->unon[k],D=p->f1[k]-u;
    int64_t error=d5p3_rem(d5p3_dd_scaled(coeff,0),D5P3_E/1000);
    for(int j=0;j<=500;++j) {
        int64_t top=d5p3_eval_up(coeff,0,0,0,j*(D5P3_E/1000));
        int h=(int)d5f_up((top+error-u)*d5f_scale,D);
        if(h>0)h=0;
        tab[j*501+j]=h;
        for(int i=0;i<j;++i)tab[i*501+j]=(int)d5f_mx(tab[i*501+j-1],h);
    }
    return tab;
}
static int ut_chord(UtTables *a,const D5fPair3Ctx *p,int k,int n,int grid,int target,const int *q) {
    if(n<5 || n>11 || !(n&1) || k<0 || k>=D5M_COUNT || d5f_scale!=100000)return 0;
    if(!q)return 0;
    int *tab=ut_chord_table(p,k);
    if(!tab)return 0;
    int ok=!d5f_kernel_chords(n,grid,target,90000000ULL,q,tab);
    free(tab);
    if(ok)a->extra[k][n]=(int)d5f_mx(a->extra[k][n],target*100);
    printf("CHORD kernel=%d n=%d target=%d/1000 verified=%d\n",k+1,n,target,ok);
    return ok;
}
static int ut_prepare(UtTables *a,int seven) {
    a->seven=seven;
    UtRange domain[UT_STATES];
    if(!ut_domains(domain))return 0;
    int z[42]={0},mate[UT_BINS],v[UT_BINS],next[UT_BINS];
    int last=UT_BINS-1;
    const int64_t S=d5f_scale;
    for(int j=0;j<UT_BINS;++j) {
        int64_t x=S/2+j*UT_STEP;
        while(last>=0) {
            int64_t y=S/2+last*UT_STEP;
            if(4*(x*x-x*y+y*y)<=3*S*S)break;
            --last;
        }
        if(last<0)return 0;
        mate[j]=last;
    }
    D5fPair3Ctx ctx={0};
    a->lane=(UtLane *)calloc(UT_PRICES*UT_KERNELS,sizeof *a->lane);
    int *q=(int *)calloc(S+1,sizeof *q);
    if(!q || !a->lane) { free(q);return 0; }
    int ok=d5p3_init(&ctx,z);
    for(int ci=0;ci<D5M_COUNT && ok;++ci) {
        if(!d5m_prefix(&ctx,ci,q,&a->budget[ci])) { ok=0; break; }
        if(seven) { if(ci==1)ok=ut_angular(a,1,7,768,3900,q); }
        else if(ci==1)ok=ut_chord(a,&ctx,1,5,1024,2977,q) && ut_angular(a,1,7,768,3900,q)
                && ut_angular(a,1,9,128,4900,q) && ut_angular(a,1,11,128,5910,q);
        if(!seven && ci==2)ok=ut_chord(a,&ctx,2,5,1024,2960,q);
        if(!seven && ci==3)ok=ut_chord(a,&ctx,3,5,1024,2970,q);
        if(!ok)break;
        if(ci==0)continue;
        if(ci>UT_KERNELS) { ok=0;break; }
        int schur[16][UT_BANDS];
        if(!ut_schur(schur,q)) { ok=0; break; }
        for(int p=0;p<UT_PRICES;++p) {
            UtLane *t=&a->lane[a->n++];
            t->ci=ci; t->price=ut_price[p];
            if(!ut_build(t,q,mate,domain,v,next) || (!p && !ut_grid_control(t,q,domain))) { ok=0;break; }
            for(int i=2;i<=15;++i)for(int b=0;b<UT_BANDS;++b)
                t->star[i][b]=(int)d5f_mn(t->star[i][b],schur[i][b]);
        }
    }
    d5p3_free(&ctx);
    free(q);
    if(ok)puts("THREAD direct and two-edge tables checked on every marked bin pair.");
    return ok && a->n==UT_PRICES*UT_KERNELS;
}
/* Measure the loss from a free interior vertex worth D^2, with
   its only weighted neighbor a hub. Charge the same star amount
   as on the uniform path. A negative residual charge can be dropped
   because the kernel majorant is nonnegative. */
enum { UT_D=2*UT_R };
static int64_t ut_loss(int x,int q,int y,int s,int price) {
    const int cx=2*UT_R*x-price,cy=2*UT_R*y-price;
    int64_t best=(int64_t)UT_D*UT_D*d5f_scale;
    for(int w=0;w<=UT_D;++w) {
        int64_t loss=(int64_t)(UT_D-w)*(UT_D-w)*d5f_scale;
        loss+=d5f_mx(0,2*x*w-cx)*q+d5f_mx(0,2*y*w-cy)*s;
        best=d5f_mn(loss,best);
    }
    return best;
}
static int64_t ut_alternative(int len,int x,int q,int y,int s,int price) {
    const int64_t unit=(int64_t)UT_D*UT_D*d5f_scale;
    int64_t gain=(len/2)*unit;
    if(len==2)gain-=ut_loss(x,q,y,s,price);
    else {
        int64_t left=ut_loss(x,q,0,0,price),right=ut_loss(y,s,0,0,price);
        if(len&1)gain-=d5f_mn(left,right);
        else gain-=d5f_mn(unit,left+right);
    }
    return (int64_t)(len-1)*3*UT_R*UT_R*d5f_scale-gain;
}
/* One marked incidence per hub. For a loop the two endpoint bits
   refer to the same hub. Length two can give a negative correction,
   so an empty state uses a sentinel below all realizable costs. */
#define UT_EMPTY (-(INT64_C(1)<<50))
static void ut_merge(const UtLane *t,const D5fHubGraph *g,int A,int B,int x,int y,
                     int flex,int64_t before[4]) {
    const int all=(1<<g->hubs)-1;
    int direct=g->n[2] && g->L[2][0]==1;
    before[0]=0; before[1]=before[2]=before[3]=UT_EMPTY;
    for(int group=0;group<3;++group)for(int j=group==2?direct:0;j<g->n[group];++j) {
        int len=g->L[group][j];
        int64_t after[4]={UT_EMPTY,UT_EMPTY,UT_EMPTY,UT_EMPTY};
        for(int k=0;k<4;++k) {
            if(group!=2 && k==3)continue;
            int first=2*(group==1?B:A)+(k&1);
            int last=2*(group?B:A)+(k>>1);
            int64_t cap=t->path[len][first][last];
            if(cap<0)continue;
            if(flex) {
                int q=t->path[1][first][first],s=t->path[1][last][last];
                cap=d5f_mn(cap,ut_alternative(len,group==1?y:x,q,group?y:x,s,t->price));
            }
            int add=group==2?k:(k?(1<<group):0);
            for(int mask=0;mask<=all;++mask)if(!(mask&add) && before[mask]!=UT_EMPTY) {
                int64_t bound=cap+before[mask];
                if(bound>after[mask|add])after[mask|add]=bound;
            }
        }
        for(int k=0;k<4;++k)before[k]=after[k];
    }
}
static int ut_bound(const UtLane *t,const D5fHubGraph *g,int used,int left,int A,int B,int flex) {
    int64_t before[4];
    const int h=g->hubs,all=(1<<h)-1;
    int direct=g->n[2] && g->L[2][0]==1;
    if(!flex)ut_merge(t,g,A,B,0,0,0,before);
    const int64_t S=d5f_scale;
    const D5mBounds *m=&g->tails->match[t->ci];
    int64_t star[2]={0,0};
    for(int i=0;i<h;++i) {
        int d=2*g->n[i]+g->n[2],a=d<5?d:5;
        star[i]=d5f_mn(d5f_ce((int64_t)d*m->star[a],a),t->star[d][i?B:A]);
    }
    int floor=(t->price+2*UT_R-1)/(2*UT_R);
    int start=flex?UT_R+4:UT_R;
    if(flex && floor<UT_R-3)floor=UT_R-3;
    for(int x=start;x>=floor;--x)for(int y=h==2?start:0;y>=(h==2?floor:0);--y) {
        const int ca=2*UT_R*x-t->price,cb=h==2?2*UT_R*y-t->price:0;
        if(flex)ut_merge(t,g,A,B,x,y,1,before);
        int64_t path=before[all];
        if(direct) {
            path=UT_EMPTY;
            int cost=(int)d5f_mx(0,2*x*y-ca-cb);
            for(int k=0;k<4;++k) {
                int q=t->path[1][2*A+(k&1)][2*B+(k>>1)];
                if(q<0 || before[all^k]==UT_EMPTY)continue;
                path=d5f_mx(path,before[all^k]+cost*q);
            }
        }
        if(path==UT_EMPTY)return 1;
        int64_t upper=path+star[0]*ca+star[1]*cb+
                      ((used-h)*UT_R*UT_R+x*x+y*y)*S;
        const int64_t w=(used-h)*UT_R+x+y;
        if(flex) {
            if(2*UT_D*w*S-upper>(int64_t)left*UT_D*UT_D)return 1;
        } else if(w*w*S*S>left*upper)return 1;
    }
    return 0;
}
#undef UT_EMPTY
static int ut_weight_controls(void) {
    int cases=0;
    const int64_t S=d5f_scale;
    for(int len=2;len<=5;++len)for(int p=0;p<UT_PRICES;++p)for(int k=0;k<8;++k) {
        int price=ut_price[p],q[6],x=8+(k%4),y=8+(k/3);
        int ca=2*UT_R*x-price,cb=2*UT_R*y-price;
        int size=1;
        for(int i=0;i<len;++i) {
            q[i]=(int)((13771LL*i+12113LL*k+19217LL*p)%S);
            if(i)size*=UT_D+1;
        }
        int64_t best=INT64_MIN;
        for(int code=0;code<size;++code) {
            int v=code,prev=x;
            int64_t value=(int64_t)ca*q[0]+(int64_t)cb*q[len-1];
            for(int i=1;i<len;++i) {
                int w=v%(UT_D+1);v/=UT_D+1;
                value+=S*w*(2*UT_D-w)-2LL*prev*w*q[i-1];
                prev=w;
            }
            value-=2LL*prev*y*q[len-1];
            if(value>best)best=value;
        }
        int64_t lower=(len-1)*3*UT_R*UT_R*S-ut_alternative(len,x,q[0],y,q[len-1],price);
        if(lower>best)return 0;
        ++cases;
    }
    printf("THREAD verified %d alternating-weight controls by exhaustive enumeration.\n",cases);
    return 1;
}
static int ut_exclude(UtTables *a,const D5fHubGraph *g,int used,const D5fTail *s) {
    const int h=g->hubs;
    for(int i=0;i<h;++i) {
        int d=2*g->n[i]+g->n[2];
        if(d<3 || d>15)return -1;
    }
    if(s->nc<2 && !(s->nc==1 && h==2 && !g->n[2]))return 0;
    int rem[D5M_COUNT]={0};
    for(int ci=0;ci<D5M_COUNT;++ci) {
        const D5mBounds *m=&g->tails->match[ci];
        if(m->budget!=a->budget[ci])return -1;
        rem[ci]=m->budget-s->p*d5f_scale;
        for(int j=0;j<s->nc;++j) {
            int n=s->L[j];
            rem[ci]-=(int)d5f_mx(m->cycle[n],a->extra[ci][n]);
        }
        if(d5m_half_weight(used,h,g->n[2] && g->L[2][0]==1,m->star[2])>rem[ci]) {
            ++a->by[h][0];
            return ci+1;
        }
    }
    int adaptive=0;
    for(int i=0;i<UT_BANDS;++i)for(int j=0;j<(h==1?1:UT_BANDS);++j) {
        int cut=0;
        for(int k=0;k<a->n && !cut;++k) {
            const UtLane *t=&a->lane[k];
            cut=ut_bound(t,g,used,rem[t->ci],i,j,0);
        }
        for(int k=0;k<a->n && !cut;++k) {
            const UtLane *t=&a->lane[k];
            if(ut_bound(t,g,used,rem[t->ci],i,j,1))cut=adaptive=1;
        }
        if(!cut) {
            if(a->seven) {
                printf("RESIDUE m=%d pair=%d band=%d,%d",used,s->p,i,j);
                for(int z=0;z<3;++z) {
                    printf(" [");
                    for(int u=0;u<g->n[z];++u)printf("%s%d",u?",":"",g->L[z][u]);
                    putchar(']');
                }
                putchar('\n');
            }
            if(s->nc==2)++a->tails[h][s->L[0]][s->L[1]];
            return 0;
        }
    }
    ++a->by[h][1+adaptive];
    return D5M_COUNT+1;
}

static int ut_seven_visit(const D5fHubGraph *g,int used,const D5fTail *s,void *ptr) {
    UtTables *t=(UtTables *)ptr;
    if(s->nc!=2 || s->L[0]!=7 || s->L[1]!=7)return 0;
    int cut=ut_exclude(t,g,used,s);
    return cut>=0;
}
/* Regenerate the special two-heptagon subfamily directly. This uses
   only its own cycle certificates and needs no saved list of survivors. */
static int ut_seven_pair(void) {
    UtTables a={0};
    D5fTails *ts=(D5fTails *)calloc(1,sizeof *ts);
    if(!ts)return 1;
    int ok=line_bound() && deep_controls() && d5f_shape_constants() &&
           d5m_proof(ts->match,0) && ut_prepare(&a,1);
    if(ok) {
        D5fTail init={0};
        d5f_tails(ts,0,5,init);
        if(ts->bad)ok=0;
        for(int j=0;j<=41;++j) {
            int kept=0;
            for(int k=0;k<ts->nt[j];++k) {
                D5fTail s=ts->tail[j][k];
                if(s.nc==2 && s.n7==2)ts->tail[j][kept++]=s;
            }
            ts->nt[j]=kept;
        }
        d5f_visit_branch=ut_seven_visit;d5f_visit_context=&a;
        if(ok)ok=d5f_branchcensus(ts,1) && d5f_branchcensus(ts,2);
        d5f_visit_branch=NULL;d5f_visit_context=NULL;
    }
    int open=0;
    if(ok)for(int h=1;h<=2;++h) {
        const int64_t pending=a.tails[h][7][7],closed=a.by[h][0]+a.by[h][1]+a.by[h][2];
        if(pending+closed!=(h==1?88:6073))ok=0;
        open|=pending!=0;
        printf("THREAD seven-pair hubs=%d checked=%lld closed=%lld open=%lld\n",h,
               (long long)(pending+closed),(long long)closed,(long long)pending);
    }
    free(a.lane);
    free(ts);
    return !ok || fflush(stdout) || ferror(stdout)?1:(open?3:0);
}
