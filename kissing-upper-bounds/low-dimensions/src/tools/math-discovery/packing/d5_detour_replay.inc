/* A length-three parallel ear from a to a+3 stops a choice of
   endpoints precisely when both attachments lie in T_g. Test every
   anchor directly. A graph satisfying this necessary condition
   need not have a geometric representation. */
static int d5_stopped(int k,int g,int a){
    int x=(a+k-g)%k,y=(a+3+k-g)%k;
    return (!x||(x&1))&&(!y||(y&1));
}
static int d5_matching(int k,int p,int damage){
    int stopped[42]={0};
    for(int j=0;j<p;j++){
        int a=damage?0:(4*j)%k,blocked=0;
        for(int g=0;g<k;g++)if(d5_stopped(k,g,a)){
            stopped[g]=1;blocked++;
        }
        if(blocked!=2)return -1;
    }
    for(int g=0;g<k;g++)if(!stopped[g]&&!stopped[(g+1)%k])return 0;
    return 1;
}
/* The marked component and the even part together have at most
   41 vertices. Remove a leaf with its neighbor whenever possible. */
static int d5_twin_alpha(const uint64_t *g,uint64_t m){
    if(!m)return 0;
    int pick=-1,best=-1;
    for(int j=0;m>>j;++j)if(m>>j&1u){
        int d=rc_bits(m&g[j]);
        if(d<=1){pick=j;best=d;break;}
        if(d>best){pick=j;best=d;}
    }
    m^=UINT64_C(1)<<pick;
    int a=1+d5_twin_alpha(g,m&~g[pick]);
    if(best<=1)return a;
    int b=d5_twin_alpha(g,m);
    return a>b?a:b;
}
static int d5_twin_match(const uint64_t *g,uint64_t m){
    if(!m)return 1;
    int i=0;
    while(!(m>>i&1u))++i;
    m^=UINT64_C(1)<<i;
    for(uint64_t a=m&g[i];a;a&=a-1)
        if(d5_twin_match(g,m^(a&-a)))return 1;
    return 0;
}
static int d5_short_nice(const uint64_t *g,uint64_t left,int start,int last,int depth,int k){
    if(depth>=k)return 0;
    if(depth>=3&&(depth&1)&&(g[last]>>start&1u)&&d5_twin_match(g,left))return 1;
    uint64_t next=left&g[last];
    for(int j=start+1;next>>j;++j)if(next>>j&1u)
        if(d5_short_nice(g,left^(UINT64_C(1)<<j),start,j,depth+1,k))return 1;
    return 0;
}
/* Degree-one and degree-two spherical moment relaxation, with no
   rank restriction. Scale the first moment by q=40^2. The first
   Gram factors are a_i (2 e_i - sum_{j~i} e_j)/40, completed by
   private diagonal entries. On each nonedge lift y to 1/4. */
static int d5_spherical(const uint64_t *g,int n){
    const int q=1600;
    int a[41];
    for(int i=0;i<n;++i){
        int d=rc_bits(g[i]);
        if(d<2||d>4)return 0;
        a[i]=18-d;
        if((4+d)*a[i]*a[i]>q)return 0;
    }
    for(int i=0;i<n;++i){
        int budget=15*q*q;
        for(int j=0;j<n;++j)if(i!=j){
            int edge=(g[i]>>j)&1u;
            int x=a[i]*a[j]*(rc_bits(g[i]&g[j])-4*edge);
            int y=edge?x*x:q*q/4;
            if(x< -q||x>q/2||(x< -q/2)!=edge||y<x*x)return 0;
            if(edge?2*y> -3*q*x-q*q:4*y>q*q)return 0;
            budget-=5*abs(4*y-q*q);
        }
        /* 4(5Y-J)-J is diagonally dominant. */
        if(budget<0)return 0;
    }
    return 1;
}
/* For a positive pivot, the integer Schur update truncates each
   quotient with error <1. Subtracting the remaining dimension on
   each diagonal pays for all errors by diagonal dominance. */
typedef int64_t D5ThetaMatrix[25][25];
static int d5_theta_psd(D5ThetaMatrix m,int n){
    for(int t=0;t<n;++t){
        if(m[t][t]<=0)return 0;
        for(int i=t;i<n;++i)for(int j=t;j<=i;++j)
            if(m[i][j]< -3000000000LL||m[i][j]>3000000000LL)return 0;
        for(int i=t+1;i<n;++i)for(int j=t+1;j<=i;++j)
            m[i][j]-=m[i][t]*m[j][t]/m[t][t]+(i==j?n-1-t:0);
    }
    return 1;
}
static int d5_theta_pair(Replay *r,int n,int k){
    const int scale=10000000,pairs=(41-n)/2;
    if(next_word(r)!=n||next_word(r)!=k)return 0;
    int upper=next_word(r);
    if(upper<scale||upper>15*scale)return 0;
    uint64_t adj[25];
    d5_twin(adj,n,k);
    D5ThetaMatrix a,b;
    int64_t sum=0,trace=0;
    for(int i=0;i<n;++i)for(int j=0;j<=i;++j){
        int x=next_word(r),y=i==j?upper-scale:next_word(r);
        int edge=(adj[i]>>j)&1u;
        if(x<0||x>scale||(edge&&x)||(!edge&&i!=j&&y> -scale))return 0;
        if(i==j){x+=10;trace+=x;}
        sum+=(i==j?1:2)*x;
        a[i][j]=100LL*x;b[i][j]=16LL*y;
    }
    if(r->bad||!d5_theta_psd(a,n)||!d5_theta_psd(b,n)||sum*scale>trace*upper)return 0;
    int target=20-pairs;
    int side=sum>target*trace?1:upper<target*scale?-1:0;
    printf("ROOT_THETA n=%d k=%d pairs=%d lower=%lld/%lld upper=%d/%d side20=%d\n",
           n,k,pairs,(long long)sum,(long long)trace,upper,scale,side);
    return side!=0;
}
static int d5_theta_replay(const char *path){
    Replay r={0};
    r.input=open_proof(path);
    if(!r.input)return 1;
    int good=next_word(&r)==0x35444831,models=0;
    for(int n=21;good&&n<=25;n+=2)for(int k=5;good&&2*k<n;k+=2){
        good=d5_theta_pair(&r,n,k);
        models+=good;
    }
    good=good&&proof_end(&r);
    if(fclose(r.input)||!good)return 1;
    printf("ROOT_THETA_CHECK models=%d excluded=0\n",models);
    return 0;
}
static int d5_model(const D5Placement *row){
    int n=row->m[0],k=row->ring[0];
    if(row->s!=row->i||row->r!=1||k<5||n>25||n<2*k+1)return 0;
    uint64_t g[25],all=(UINT64_C(1)<<n)-1;
    d5_twin(g,n,k);
    for(int j=0;j<n;++j){
        if(g[j]>>j&1u||!d5_twin_match(g,all^(UINT64_C(1)<<j)))return 0;
        for(int a=0;a<j;++a)if((g[j]>>a&1u)&&(g[j]&g[a]))return 0;
        if(d5_short_nice(g,all^(UINT64_C(1)<<j),j,j,1,k))return 0;
    }
    if(!d5_twin_match(g,all^((UINT64_C(1)<<k)-1))||!d5_spherical(g,n))return 0;
    int alpha=d5_twin_alpha(g,all)+row->i;
    /* Erase the two links across the rings. The pivot deletion
       now disconnects two odd sets and must fail. */
    g[k+2]&=~((UINT64_C(1)<<(k-3))|(UINT64_C(1)<<(k-1)));
    g[k-3]&=~(UINT64_C(1)<<(k+2));g[k-1]&=~(UINT64_C(1)<<(k+2));
    if(d5_twin_match(g,all^(UINT64_C(1)<<k))||d5_twin_alpha(g,all)+row->i<=alpha)return 0;
    printf("ROOT_MODEL pairs=%d core=%d ring=%d other=%d alpha=%d factor_critical=1 lifted_moments=2 geometry=0\n",
           row->i,n,k,n-1-k,alpha);
    return alpha==19;
}
/* D5FrameBarriers.md. Assume an independent twenty. Its saturated
   parts force every cut vertex off the isolated pairs into the twenty.
   Matching those twenty into their complement can miss any prescribed
   unpaired vertex there. Thus every component may host the sole mark. */
enum { DB_ALIVE,DB_PAIRS,DB_MARK,DB_ENDS,DB_SINGLES,DB_REUSE,DB_KINDS };
typedef struct {
    unsigned counts[DB_KINDS],allowed[8],tests,kept,cap[7];
} D5FrameScan;
/* A closed pentagon with seventeen compatible lines is realizable
   at the boundary. Verify every signed pair, including all contacts
   across the two sets, in the canonical frame at squared norm two. */
static int d5_closed_ring(int strict,int damage){
    RcRoot roots[20];rc_frame_roots(roots);
    RcPt x[39]={0};
    int slot[5]={0,0,2,2,4},n=0;
    if(damage)slot[4]=5;
    for(int j=0;j<5;j++){
        RcRoot r=roots[slot[j]];
        x[n].x[r.i]=(int8_t)(j&1?-1:1);
        x[n].x[r.j]=(int8_t)(x[n].x[r.i]*r.s);++n;
    }
    for(int j=0;j<20;j++)if(j!=0&&j!=2&&j!=4)
        for(int k=-1;k<=1;k+=2){
            x[n].x[roots[j].i]=(int8_t)k;
            x[n].x[roots[j].j]=(int8_t)(k*roots[j].s);++n;
        }
    int contacts=0;
    for(int i=0;i<n;i++){
        if(rc_dot(x+i,x+i)!=2)return 0;
        for(int j=0;j<i;j++){
            int d=rc_dot(x+i,x+j);
            if(d>1)return 0;
            if(i<5&&(i==j+1||i==j+4)){
                if(d> -1-strict)return 0;
                contacts+=d==-1;
            }else if(j>=5&&(i-5)/2==(j-5)/2){
                if(d!=-2)return 0;
            }else if(d< -1)return 0;
        }
    }
    return n==39&&contacts==3;
}
/* Assign one triangle to each non-star extension. Two different
   labels have at most one common slot. Enumerate linear triples. */
static unsigned d5_triangle_pack(unsigned b,unsigned start,unsigned used){
    unsigned best=0;
    for(unsigned a=start;a<(1u<<b);++a)if(rc_bits(a)==3){
        unsigned edges=0,pos=0;
        for(unsigned i=1;i<b;i++)for(unsigned j=0;j<i;j++,pos++)
            if((a>>i&1u)&&(a>>j&1u))edges|=1u<<pos;
        if(!(used&edges)){
            unsigned v=1+d5_triangle_pack(b,a+1,used|edges);
            if(v>best)best=v;
        }
    }
    return best;
}
/* Sort magnitudes decreasingly. The sum graph has edge ij for
   |x_i|+|x_j|>1. A difference above one forces a full star.
   The metric bounds in D5FrameBarriers.md justify the packing
   rules on signed slots for the seven possible sum graphs. */
static int d5_small_support(unsigned caps[7]){
    unsigned axes[5]={0},e[5][5]={{0}},n=0,classes=0;
    for(int j=1;j<5;j++)for(int i=0;i<j;i++){
        unsigned v=1u<<n++;
        e[i][j]=v;axes[i]|=v;axes[j]|=v;
    }
    unsigned tri=e[0][1]|e[0][2]|e[1][2],star=axes[0];
    unsigned paw=tri|e[0][3],diamond=paw|e[1][3];
    for(unsigned z=0;z<(1u<<n);++z){
        if(rc_bits(z)>6||((z&tri)!=tri&&(z&star)!=star))continue;
        int sorted=1;
        for(int i=0;i<4;i++)for(int j=i+1;j<5;j++)if(z&e[i][j]){
            if(i&&!(z&e[i-1][j]))sorted=0;
            if(j>i+1&&!(z&e[i][j-1]))sorted=0;
        }
        if(!sorted)continue;
        if(z!=tri&&z!=paw&&z!=diamond&&z!=(diamond|e[2][3])&&
           z!=star&&z!=(star|tri)&&z!=(star|diamond))return 0;
        ++classes;
    }
    if(classes!=7)return 0;
    for(unsigned b=0;b<=6;b++){
        unsigned bound=d5_triangle_pack(b,0,0);
        /* At most one star center. Of the extra slots j repeat
           arms and the others join leaves. At most two choices
           per repeated arm and at most one triangle per choice
           of a leaf edge and its two arms. */
        for(unsigned j=0;j+4<=b;j++){
            unsigned v=(1u<<j)*(1+b-4-j);
            if(v>bound)bound=v;
        }
        caps[b]=bound;
    }
    return caps[2]==0&&caps[3]==1&&caps[4]==1&&caps[5]==2&&caps[6]==4;
}
static int d5_barrier_reason(const D5Placement *g,int pairs,const unsigned cap[7]){
    const int b=g->s-pairs,t=g->i-pairs;
    int k=0,m=0;
    for(int j=0;j<g->r;++j)if(g->ring[j]){k=g->ring[j];m=g->m[j];}
    if(g->s==g->i&&t)return DB_PAIRS;
    int demanded=0;
    for(int j=0;j<g->r;++j){
        int n=g->m[j];
        if(n<k||(n==k&&m>k))return DB_MARK;
    }
    for(int j=0;j<g->r;++j){
        /* An alternating maximum set on a shortest nice ring
           leaves one adjacent pair outside. Its endpoints have
           different single neighbors on the ring. Their two extra
           neighbors each must be disjoint by triangle exclusion. */
        int h=(g->m[j]-k)/2;
        if(b+h<4)return DB_ENDS;
        /* At equality both endpoints have degree three into the
           frame. Each uses two entries from b+h. At most h of the
           two resulting pairs can involve a matched entry. */
        if(b+h==4&&h<2)demanded+=2-h;
    }
    if(b<=6&&(unsigned)t>cap[b])return DB_SINGLES;
    if(b==3&&t)demanded+=3;
    if(2*demanded>b*(b-1))return DB_REUSE;
    return DB_ALIVE;
}
static int d5_frame_controls(const unsigned cap[7]){
    D5Placement tie={1,0,2,{5,35},{0,5}},saturated={4,0,5,{5,5,5,7,15},{5}};
    D5Placement over={4,0,5,{5,5,5,5,17},{5}},many={6,5,2,{11,19},{0,9}};
    D5Placement loose={6,4,3,{9,9,13},{9}},tight={3,1,3,{7,7,23},{5}};
    if(!d5_closed_ring(0,0)||d5_closed_ring(1,0)||d5_closed_ring(0,1))return 0;
    if(d5_barrier_reason(&tie,0,cap)!=DB_MARK||
       d5_barrier_reason(&saturated,0,cap)!=DB_ALIVE||
       d5_barrier_reason(&over,0,cap)!=DB_REUSE||
       d5_barrier_reason(&many,0,cap)!=DB_SINGLES||
       d5_barrier_reason(&loose,0,cap)!=DB_ALIVE||
       d5_barrier_reason(&tight,0,cap)!=DB_REUSE)return 0;
    tie.ring[0]=5;tie.ring[1]=0;
    if(d5_barrier_reason(&tie,0,cap)!=DB_ENDS)return 0;
    printf("FRAME_CONTROLS ring=39 equality=3 strict_reject=1 damaged_reject=1 barriers=7 support=0,0,0,1,1,2,4\n");
    return 1;
}
static int d5_barrier_row(D5FrameScan *scan,const D5Placement *g,int limit,const char *row){
    unsigned mask=0;
    int reason=DB_PAIRS;
    for(int p=0;p<=g->i&&p<=limit;++p){
        if(g->s==g->i&&p!=g->i)continue;
        int r=d5_barrier_reason(g,p,scan->cap);
        ++scan->tests;
        if(!r){mask|=1u<<p;++scan->kept;++scan->allowed[p];}
        if(!p||g->s==g->i)reason=r;
    }
    if(mask)reason=DB_ALIVE;
    if(!mask&&!reason)return 0;
    ++scan->counts[reason];
    return printf("FRAME41 code=%d pairs_mask=%02x %s",reason,mask,row)>0;
}
static int d5_barrier_end(const D5FrameScan *scan,unsigned rows){
    unsigned total=0,kept=0;
    for(int j=0;j<DB_KINDS;++j)total+=scan->counts[j];
    for(int j=0;j<8;++j){
        printf("FRAME_PAIRS p=%d allowed=%u\n",j,scan->allowed[j]);kept+=scan->allowed[j];
    }
    if(total!=rows||kept!=scan->kept||kept>scan->tests)return 1;
    printf("FRAME_BARRIERS rows=%u pairs=%u mark=%u endpoints=%u singleton=%u reuse=%u "
           "alpha_le_19=%u alpha20_open=%u tests=%u kept=%u excluded=0 OPEN\n",
           total,scan->counts[DB_PAIRS],scan->counts[DB_MARK],scan->counts[DB_ENDS],
           scan->counts[DB_SINGLES],scan->counts[DB_REUSE],total-scan->counts[0],
           scan->counts[0],scan->tests,kept);
    return fflush(stdout)||ferror(stdout)?1:3;
}
#include "d5_abstract_replay.inc"
/* D5JointWindows.md. In an unmarked nine take a shortest nice
   cycle. The five case uses the incidence tape. A heptagon leaves
   one matched pair. Attachments two steps apart across the pair
   close a pentagon whose complement is a four-vertex path. */
static int d5_nine_rings(void){
    DaGraph g;
    if(!da_ring(&g,9)||!da_incident_edges(&g))return 0;
    g.may_drop=(UINT64_C(1)<<g.m)-2;
    if(da_incident_edges(&g))return 0;
    unsigned pairs=0,shorter=0;
    for(unsigned a=0;a<128;++a)for(unsigned b=0;b<128;++b){
        if((a&b)||(a&((a<<1)|(a>>6)))||(b&((b<<1)|(b>>6))))continue;
        if(a&((b<<2)|(b>>5)|(b>>2)|(b<<5))){++shorter;continue;}
        if(!da_ring(&g,7))return 0;
        g.n=9;
        if(!da_edge(&g,7,8))return 0;
        for(int j=0;j<7;j++){
            if((a>>j&1u)&&!da_edge(&g,j,7))return 0;
            if((b>>j&1u)&&!da_edge(&g,j,8))return 0;
        }
        if(!da_incident_edges(&g))return 0;
        ++pairs;
    }
    /* The C11 projective replays of D5ExposedSeven.md on 15 lines
       and D5SchurMeasures.md on 12 lines are independent premises. */
    printf("NINE41 heptagon=%u shorter=%u nonagon=1 singletons=12 extra=3\n",pairs,shorter);
    return pairs==225&&shorter==252&&4LL*866026*866026>3000000000000LL;
}
static int d5_nine_cut(const D5Placement *p){
    if(p->r!=2||p->s!=13||p->i!=12||p->m[0]!=7||p->m[1]!=9)return 0;
    /* A missing mark on the seven allows a bare heptagon. */
    int seven=p->ring[0]==5?397150:392040;
    return 10*(seven+494260)>=8863000;
}
/* Use the ring on the eleven only when its minimality is known.
   An unmarked eleven could have a nice five. The pentagon plus
   edge and pentagon plus population cases use different capacities. */
static int d5_eleven_cut(const D5Placement *p){
    return p->s==13&&p->i==12&&p->r==2&&p->m[0]==5&&p->m[1]==11&&
           p->ring[0]==0&&p->ring[1]==7&&
           p->i+(p->m[1]-3)/2==16&&10*(298450+133550)>=4320000&&
           10*(298450+587850)>=8863000;
}
static int d5_detour_check(const char* path,int frame_limit,int mode){
    static D5Abstract models;
    if(mode==3){
        memset(&models,0,sizeof models);
        if(!d5_abstract_controls())return 1;
    }
    const int joint=mode==1,barriers=mode==2,nine=mode==4,eleven=mode==5;
    if(nine&&!d5_nine_rings())return 1;
    D5FrameScan scan={0};
    if(barriers&&(frame_limit<0||frame_limit>7||!d5_small_support(scan.cap)||!d5_frame_controls(scan.cap)))return 1;
    unsigned cuts=0;
    if(joint&&!dg_joint_proof())return 1;
    D5Detours t={0};
    FILE *f=open_proof(path);
    if(!f)return 1;
    char row[192],prev[192]={0};
    int ok=1;
    while(fgets(row,sizeof row,f)){
        if(strcmp(prev,row)>=0){ok=0;break;}
        memcpy(prev,row,strlen(row)+1);
        D5Placement place;
        if(!d5_detour_row(&t,row,da_number,&place)){ok=0;break;}
        if(mode==3){
            if(!d5_abstract_row(&models,&place,prev)){ok=0;break;}
            continue;
        }
        if(barriers){
            if(!d5_barrier_row(&scan,&place,frame_limit,prev)){ok=0;break;}
            continue;
        }
        if(frame_limit==7&&place.s==place.i&&place.i>7&&!d5_model(&place)){ok=0;break;}
        if(nine||eleven){
            int gone=nine?d5_nine_cut(&place):d5_eleven_cut(&place);
            cuts+=(unsigned)gone;
            printf("%s%s41 %s",nine?"NINE":"ELEVEN",gone?"CUT":"LIVE",prev);
        }
        if(joint){
            int gone=dg_joint_eligible(1,place.s,place.i,place.r,place.m,place.ring);
            cuts+=(unsigned)gone;
            printf("%s %s",gone?"JOINTCUT41":"JOINTLIVE41",prev);
        }
    }
    if(ferror(f))ok=0;
    if(fclose(f)||!ok||!t.total)return 1;
    if(mode==3)return d5_abstract_end(&models,t.total);
    if(barriers)return d5_barrier_end(&scan,t.total);
    if(nine||eleven){
        if(t.total!=(nine?2476u:2473u)||cuts!=(nine?3u:1u)||fflush(stdout)||ferror(stdout))return 1;
        printf("JOINT_%s41 parent=%u excluded=%u left=%u OPEN\n",nine?"NINE":"ELEVEN",t.total,cuts,t.total-cuts);
        return fflush(stdout)||ferror(stdout)?1:3;
    }
    if(joint){
        if(t.total!=2477||cuts!=1||fflush(stdout)||ferror(stdout))return 1;
        printf("JOINT41 parent=%u excluded=%u left=%u\n",t.total,cuts,t.total-cuts);
        return fflush(stdout)||ferror(stdout)?1:3;
    }
    unsigned fit=0,shortfall=0,controls=0,short_groups=0;
    /* A common incident endpoint would force 4 a^2 <= 3. Check
       both sides of the exact rational separator. */
    if(4LL*866026*866026<=3000000000000LL||4LL*866025*866025>3000000000000LL)return 1;
    for(int k=5;k<=41;k+=2){
        int need=(k+3)/4;
        /* Each pair can stop at most two anchors, hence cover at
           most four vertices. Verify this even for unused starts. */
        for(int a=0;a<k;a++){
            int sum=0;
            for(int g=0;g<k;g++)sum+=d5_stopped(k,g,a);
            if(sum!=2)return 1;
        }
        if(d5_matching(k,need-1,0)||d5_matching(k,need,0)!=1||d5_matching(k,need,1))return 1;
        controls+=2;
        for(int p=0;p<=20;p++)if(t.rows[k][p]){
            int hit=d5_matching(k,p,0);
            if(hit!=(p>=need))return 1;
            if(hit)fit+=t.rows[k][p];else {shortfall+=t.rows[k][p];short_groups++;}
        }
    }
    printf("DETOUR41 rows=%u groups=%u parallel=%u shortfall=%u short_groups=%u controls=%u excluded=0 OPEN\n",
        t.total,t.groups,fit,shortfall,short_groups,controls);
    if(frame_limit>=0){
        unsigned restricted=0;
        /* When s=i, strict expansion forces every singleton to be
           paired with its antipode. Only the 20-line case is lost. */
        for(int i=frame_limit+1;i<=20;++i)if(t.sole[i]){
            restricted+=t.sole[i];
            printf("ROOT_LEDGER pairs=%d rows=%u max_independent=19\n",i,t.sole[i]);
        }
        printf("ROOT_LEDGER restricted=%u excluded=0 open=%u\n",restricted,t.total);
    }
    return fit+shortfall==t.total?3:1;
}
