/* Universal Gram cover for the maximum-antipodes representative.
   A maximum matching with d exposed vertices can be chosen from d
   disjoint odd cycles and edges. A largest tight deletion separates
   the d cycles and places all other pairs. See D5GramMatchings.md. */
typedef struct {
    int depth,cut,ones,r,ring[8],slot[8];
    int assigned,energy,open;
    uint64_t mass;
    const D5fTail *shape;
    void *context;
    int (*screen)(const GbTable *,int,int,int,const int *,D5GBox *);
    int (*extra_check)(D5GBox *,void *);
    void *extra_data;
} GsCover;
static int gs_box(const GbTable *b,const GsCover *q,D5GBox *box) {
    const int cut=q->cut;
    if(!d5g_init(box,41,0,1))return 0;
    /* No restrictions at a deleted vertex except its own mate. */
    for(int i=1;i<41 && q->ones<cut;++i)for(int j=0;j<i && j<cut;++j)
        box->pair[d5g_index(i,j)].lo=-D5G_UNIT;
    int next=0,pos=cut,cycles=0,pairs=0;
    for(int i=0;i<q->ones;++i) {
        if(next>=cut || !d5g_mark(box,next++,pos++))return 0;
        /* With equal counts the singleton set is tight. Strict
           expansion forces each of these to be an exact antipode. */
        if(q->ones==cut)box->pair[d5g_index(next-1,pos-1)].hi=-D5G_UNIT;
        ++pairs;
    }
    for(int j=0;j<q->r;++j) {
        int n=b->order[j],ell=q->ring[j];
        if(pos+n>41 || ell>n || (ell && (!(ell&1) || ell<5)))return 0;
        for(int i=ell;i<n;++i)for(int k=0;k<i;++k)
            box->pair[d5g_index(pos+i,pos+k)].lo=-D5G_UNIT;
        if(ell) {
            for(int i=0;i<ell;++i)
                if(!d5g_mark(box,pos+i,pos+(i+1)%ell))return 0;
            ++cycles;
        } else {
            if(next>=cut || !d5g_mark(box,next++,pos))return 0;
            ++pairs;
        }
        for(int i=ell?ell:1;i<n;i+=2) {
            if(i+1>=n || !d5g_mark(box,pos+i,pos+i+1))return 0;
            ++pairs;
        }
        pos+=n;
    }
    if(pos!=41 || next!=cut || cycles!=q->shape->nc || pairs!=q->shape->p ||
       !d5g_valid(box))return 0;
    /* Every claimed cycle has two edges per row, every other row one.
       Verify independently that no vertex was left out or used twice. */
    int ring=0;
    for(int i=0;i<41;++i) {
        int degree=gx_size(box->deep[i]);
        if(degree!=1 && degree!=2)return 0;
        ring+=degree==2;
    }
    return ring+2*pairs==41;
}
static int gs_place(GbTable *b,GsCover *q,int at) {
    const D5fTail *s=q->shape;
    if(at<s->nc) {
        /* Equal lengths use increasing slots. Equal-order components
           are interchangeable before their first assignment. */
        int length=s->L[at],previous=-1;
        int first=at && s->L[at-1]==length?q->slot[at-1]+1:0;
        for(int j=first;j<q->r;++j) {
            int n=b->order[j];
            if(q->ring[j] || n<length || n==previous)continue;
            previous=n;q->ring[j]=length;q->slot[at]=j;
            if(!gs_place(b,q,at+1))return 0;
            q->ring[j]=0;
        }
        return 1;
    }
    D5GBox box;
    int gap=0;
    if(!gs_box(b,q,&box) || !gb_gap(b,q->ones,q->r,q->ring,&gap))return 0;
    ++q->assigned;
    if(gap<=0 && q->screen){
        gap=q->screen(b,q->cut,q->ones,q->r,q->ring,&box);
        if(gap<0)return 0;
    }
    if(gap>0){++q->energy;return 1;}
    /* The analytic pass counts full placements before box subdivision. */
    if(q->depth<0){++q->open;return 1;}
    GStats st={0};GShape shape={G_INPUT,0,0};
    st.extra_check=q->extra_check;st.extra_data=q->extra_data;
    /* Only the screened census chooses shortest marks. */
    if(q->screen && s->nc==1)st.min_mark=s->L[0];
    if(!gm_make(&st.cover,&box,NULL) || !g_tree(&box,shape,q->depth,&st))return 0;
    uint64_t units=0;
    for(int j=0;j<D5G_INVALID;++j)units+=st.mass[j];
    if(units!=(UINT64_C(1)<<q->depth))return 0;
    q->mass+=st.mass[0];
    if(st.mass[0])++q->open;
    return 1;
}
/* Independent enumeration by component instead of cycle. Assign
   nondecreasing lengths (unused last) within each equal-sized group. */
static int gs_literal(const GbTable *b,const D5fTail *s,int r,int j,int mask,int prior) {
    if(j==r)return mask==(1<<s->nc)-1;
    if(!j || b->order[j-1]!=b->order[j])prior=0;
    int total=gs_literal(b,s,r,j+1,mask,42),prev=0;
    for(int i=0;i<s->nc;++i) {
        int v=s->L[i];
        if((mask&(1<<i)) || v<prior || v==prev || v>b->order[j])continue;
        prev=v;
        total+=gs_literal(b,s,r,j+1,mask|(1<<i),v);
    }
    return total;
}
static int gs_visit(GbTable *b,int cut,int ones,int r) {
    GsCover *q=(GsCover *)b->context;
    const D5fTail *s=q->shape;
    if(ones+r-cut!=s->nc || ones>cut)return 1;
    if(r<s->nc)return 0;
    q->cut=cut;q->ones=ones;q->r=r;
    /* A sorted injection exists exactly when the largest components
       can hold the ordered cycles. Test this before symmetry reduction. */
    int possible=1,before=q->assigned;
    for(int j=0;j<s->nc;++j)if(s->L[j]>b->order[r-s->nc+j])possible=0;
    if(possible && cut>s->p)return 0;
    int expected=gs_literal(b,s,r,0,0,0);
    return (expected>0)==possible && gs_place(b,q,0) && q->assigned-before==expected;
}
static int gs_apply(int depth,const GyLedger *a,void *context,
                    int (*screen)(const GbTable *,int,int,int,const int *,D5GBox *)) {
    if(!gm_grid() || !g_ring_init())return 1;
    D5fTails *ts=(D5fTails *)calloc(1,sizeof *ts);
    if(!ts)return 1;
    D5fTail empty={0};
    d5f_tails(ts,0,5,empty);
    int ok=!ts->bad && ts->nt[41]==209;
    int profiles[9]={0},remain[9]={0},matrices[9]={0},energy[9]={0},open[9]={0};
    uint64_t mass[9]={0};
    for(int i=0;ok && i<ts->nt[41];++i) {
        const D5fTail *s=&ts->tail[41][i];
        int d=s->nc;
        if(d<1 || d>7 || !(d&1) || 2*(s->ind+s->p)+d!=41){ok=0;break;}
        ++profiles[d];
        if(d>5)continue;
        GsCover q={0};q.shape=s;q.depth=depth;q.screen=screen;q.context=context;
        GbTable b={0};b.a=a;b.context=&q;b.visit=gs_visit;
        if(!gb_walk(&b) || !q.assigned || q.energy+q.open>q.assigned){ok=0;break;}
        if(q.open)++remain[d];
        matrices[d]+=q.assigned;energy[d]+=q.energy;open[d]+=q.open;mass[d]+=q.mass;
        printf("SKELETON cycles=%d pairs=%d sizes",d,s->p);
        for(int j=0;j<d;++j)printf(" %d",s->L[j]);
        printf(" placements=%d energy=%d open=%d units=%llu\n",
               q.assigned,q.energy,q.open,(unsigned long long)q.mass);
    }
    free(ts);
    if(!ok)return 1;
    int pending=0;
    for(int d=1;d<=7;d+=2) {
        printf("SKELETON deficiency=%d shapes=%d unresolved=%d placements=%d energy=%d open=%d depth=%d open_units=%llu\n",
               d,profiles[d],remain[d],matrices[d],energy[d],open[d],depth,(unsigned long long)mass[d]);
        pending+=remain[d];
    }
    return fflush(stdout) || ferror(stdout)?1:pending?3:0;
}
static int gs_run(int depth,int strengthen) {
    GyLedger a={0};
    if(strengthen) {
        int rc=gd_ledger(&a,strengthen==2);
        if(rc || depth<0)return rc;
    } else if(!gb_init(&a) || !gb_proof(&a,0))return 1;
    return gs_apply(depth,&a,NULL,NULL);
}
