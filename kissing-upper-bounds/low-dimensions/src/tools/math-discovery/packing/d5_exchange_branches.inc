/* A branch vertex has degree >= 3. Compress disjoint degree-two paths.
   Enumeration labels a graph by its sorted loop lengths at each hub, sorted
   joining path lengths, sorted isolated cycles and exact antipodal pair count. */
#ifndef D5_EXCHANGE_BRANCHES_H
#define D5_EXCHANGE_BRANCHES_H
typedef struct {int p,nc,n5,n7,n9,other,ind;int credit,L[8];} D5fTail;
typedef struct {D5fTail tail[42][512];int nt[42],bound[42];int bad;D5mBounds match[D5M_COUNT];} D5fTails;
static int d5m_tail_credit(const D5mBounds *m,const D5fTail *s) {
    int credit=s->p*d5f_scale;
    for(int i=0;i<s->nc;++i)credit+=m->cycle[s->L[i]];
    return credit;
}
static void d5f_tails(D5fTails *t,int used,int minlen,D5fTail s) {
    for(int p=0;2*p+used<=41;++p){int k=2*p+used,j=t->nt[k]++;
        if(j>=512){t->bad=1;return;}D5fTail val=s;val.p=p;t->tail[k][j]=val;}
    for(int n=minlen;n+used<=41;n+=2){D5fTail v=s;v.L[v.nc++]=n;v.ind+=(n-1)/2;
        v.credit+=t->bound[n];v.n5+=(n==5);v.n7+=(n==7);v.n9+=(n==9);v.other+=(n>9);
        d5f_tails(t,used+n,n,v);}
}
typedef struct {unsigned long long total,forest,balance,cap,ind,weight,open; } D5fBranchCounts;
typedef struct { int hubs,n[3],L[3][42];D5fTails *tails;D5fBranchCounts out;unsigned long long checked;int mismatch;} D5fHubGraph;
/* Optional consumers receive the residual graph description before any
   counts are reported. A failed reconstruction invalidates the census. */
typedef int (*D5fBranchVisit)(const D5fHubGraph *,int,const D5fTail *,void *);
static D5fBranchVisit d5f_visit_branch;
static void *d5f_visit_context;
static int d5f_huborder(const int *a,int na,const int *b,int nb) {
    int n=na<nb?na:nb;for(int i=0;i<n;++i)if(a[i]!=b[i])return a[i]<b[i];
    return na<=nb;
}
static int d5f_small_expand(const D5fHubGraph *g,int used) {
    unsigned adj[13]={0};int next=g->hubs;
    for(int grp=0;grp<3;++grp)for(int k=0;k<g->n[grp];++k){int u=grp==1?1:0,v=grp==2?1:u;
        for(int step=1;step<=g->L[grp][k];++step){int w=step==g->L[grp][k]?v:next++;
            if(w>=used||u==w||(adj[u]&(1u<<w)))return -1;
            adj[u]|=1u<<w;adj[w]|=1u<<u;u=w;}}
    if(next!=used)return -1;
    for(unsigned s=1;s<(1u<<used);++s){unsigned nb=0;int sn=0,nn=0;
        for(int i=0;i<used;++i)if(s&(1u<<i)){nb|=adj[i];++sn;}
        if(s&nb)continue;
        for(int i=0;i<used;++i)if(nb&(1u<<i))++nn;
        if(nn<=sn)return 0;}
    return 1;
}
static int d5f_path_ind(int L,int blocked){int n=L-1-blocked;return n>0?(n+1)/2:0;}
/* Keep selected induced odd cycles in the branch component. Every remaining
   chosen vertex is independent and has no deep edge to any selected cycle. */
static int d5f_core_credit(const D5fHubGraph *g,int simple,const int *bound){
    int h=g->hubs, t=g->n[2],direct=t&&g->L[2][0]==1, best=simple*d5f_scale;
    for(int a=-1;a<g->n[0];++a)for(int b=-1;b<g->n[1];++b){
        if(a<0&&b<0)continue;
        int ca=a>=0,cb=b>=0;
        for(int mask=0;mask<(1<<h);++mask){
            int xa=mask&1,xb=(mask>>1)&1;if((ca&&xa)||(cb&&xb))continue;
            int useA=ca||xa,useB=cb||xb;if(direct&&useA&&useB)continue;
            int s=(xa+xb)*d5f_scale;
            for(int j=0;j<2;++j)for(int k=0;k<g->n[j];++k){
                int l=g->L[j][k];s+=(j==0?k==a:k==b)?bound[l]:d5f_path_ind(l,2*(j==0?useA:useB))*d5f_scale;}
            for(int k=0;k<t;++k)s+=d5f_path_ind(g->L[2][k],useA+useB)*d5f_scale;
            if(s>best)best=s;
        }
    }
    for(int a=0;a<t;++a)for(int b=0;b<a;++b){
        int n=g->L[2][a]+g->L[2][b];if(!(n&1)||(direct&&b!=0))continue;
        int s=bound[n];
        for(int j=0;j<3;++j)for(int k=0;k<g->n[j];++k){if(j==2&&(k==a||k==b))continue;s+=d5f_path_ind(g->L[j][k],2)*d5f_scale;}
        if(s>best)best=s;
    }
    return best;
}

static void d5f_one_core(D5fHubGraph *g,int used) {
    int h=g->hubs,t=g->n[2],A=g->n[0],B=g->n[1];
    if(2*A+t<3||(h==2&&2*B+t<3))return;
    if(h==2&&!d5f_huborder(g->L[0],A,g->L[1],B))return;
    D5fBranchCounts *o=&g->out;D5fTails *tt=g->tails;
    int nt=tt->nt[41-used];o->total+=(unsigned)nt;
    int e=0,evenloop=0;
    for(int grp=0;grp<3;++grp)for(int k=0;k<g->n[grp];++k)if(!(g->L[grp][k]&1)){
        if(grp==2)++e;else ++evenloop;}
    if(used<=13){int predict=!evenloop&&e<=1&&!(h==2&&t>0&&!e&&(!A||!B));
        if(d5f_small_expand(g,used)!=predict)g->mismatch=1;
        ++g->checked;}
    if(e>1||evenloop){o->forest+=(unsigned)nt;return;}
    /* With two connected hubs and no even link, either the loop loads
       on both hubs are positive and equal, or the graph cannot be strict. */
    if(h==2&&t>0&&!e&&(!A||!B)){o->balance+=(unsigned)nt;return;}
    if(2*A+t>15||(h==2&&2*B+t>15)){o->cap+=(unsigned)nt;return;}
    int best=0;
    for(int mask=0;mask<(1<<h);++mask){
        if(mask==3&&t>0&&g->L[2][0]==1)continue;
        int s=(mask&1)+((mask>>1)&1);
        for(int grp=0;grp<3;++grp)for(int k=0;k<g->n[grp];++k){
            int len=g->L[grp][k],rem=len-1;
            rem-=grp==2?(mask&1)+((mask>>1)&1):2*((mask>>grp)&1);
            if(rem>0)s+=(rem+1)/2;
        }if(s>best)best=s;
    }
    int extra=d5f_core_credit(g,best,tt->bound);
    int match[D5M_COUNT];
    for(int i=0;i<D5M_COUNT;++i) {
        const D5mBounds *m=&tt->match[i];
        int direct=t>0 && g->L[2][0]==1;
        match[i]=d5f_core_credit(g,best,m->cycle);
        int row=d5m_half_weight(used,h,direct,m->star[2]);
        if(row>match[i])match[i]=row;
    }
    for(int j=0;j<nt;++j){D5fTail s=tt->tail[41-used][j];
        if(s.p+best+s.ind>=21){++o->ind;continue;}
        if((int64_t)s.p*d5f_scale+extra+s.credit>21LL*d5f_scale){++o->weight;continue;}
        int excluded=0;
        for(int i=0;i<D5M_COUNT;++i)
            if(match[i]+d5m_tail_credit(&tt->match[i],&s)>tt->match[i].budget)excluded=1;
        if(excluded)++o->weight;
        else {
            ++o->open;
            if(d5f_visit_branch && !d5f_visit_branch(g,used,&s,d5f_visit_context))g->mismatch=1;
        }
    }
}
static void d5f_loops(D5fHubGraph *g,int grp,int used,int least){
    if(grp==0&&g->hubs==2)d5f_loops(g,1,used,4);else d5f_one_core(g,used);
    for(int L=least;used+L-1<=41;++L){
        g->L[grp][g->n[grp]++]=L;d5f_loops(g,grp,used+L-1,L);--g->n[grp];}
}
static void d5f_links(D5fHubGraph *g,int used,int least){
    d5f_loops(g,0,used,4);
    for(int L=least;used+L-1<=41;++L){
        if(g->n[2]&&L+g->L[2][0]<4)continue;
        g->L[2][g->n[2]++]=L;d5f_links(g,used+L-1,L==1?2:L);--g->n[2];}
}
static int d5f_branchcensus(D5fTails *t,int hubs) {
    D5fHubGraph g={0};g.hubs=hubs;g.tails=t;
    if(hubs==1)d5f_loops(&g,0,1,4);else d5f_links(&g,2,1);
    D5fBranchCounts a=g.out;
    printf("branch_vertices=%d topologies=%llu even_thread=%llu contracted_balance=%llu deep_star_cap=%llu independent=%llu component_weight=%llu unresolved=%llu\n",hubs,a.total,a.forest,a.balance,a.cap,a.ind,a.weight,a.open);
    printf("Independent strict-neighborhood enumeration for %llu small branch cores: mismatches=%d\n",g.checked,g.mismatch);
    return !g.mismatch && a.forest+a.balance+a.cap+a.ind+a.weight+a.open==a.total;
}
#endif
