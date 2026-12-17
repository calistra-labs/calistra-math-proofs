/* Continuous shared-coordinate relaxation for a whole placement or a SAT cell.
   Coordinates are magnitudes in one frame. Orthants only enter the
   relative signs. All endpoints are integral multiples of 1/D5G_UNIT. */
typedef struct {
    D5QRange a[QS_N][5];
    D5GBox gram;
    D5GWitness w;
    unsigned char sign[QS_N],unknown[QS_N];
} QsFrame;
static int qs_tighten(D5QRange *x,D5BInt lo,D5BInt hi,D5GWitness *w){
    if(hi<x->lo || lo>x->hi || lo>hi)return 0;
    if(lo>x->lo){x->lo=(int)lo;w->narrowed++;}
    if(hi<x->hi){x->hi=(int)hi;w->narrowed++;}
    return 1;
}
static int qs_sphere(QsFrame *g,int i){
    const D5BInt unit=d5b_square(D5G_UNIT);
    D5BInt l=0,h=0;
    D5QRange *v=g->a[i];
    for(int k=0;k<5;k++){l+=d5b_square(v[k].lo);h+=d5b_square(v[k].hi);}
    if(l>unit || h<unit)return 0;
    for(int k=0;k<5;k++){
        D5BInt lo=unit-h+d5b_square(v[k].hi),hi=unit-l+d5b_square(v[k].lo);
        if(!qs_tighten(v+k,d5b_sqrt_floor(d5b_max(0,lo)),d5b_ceil_root(hi),&g->w))return 0;
    }
    return 1;
}
/* Bound one nonnegative factor of lo <= x*y <= hi. Zero belongs
   to the cover, so only divide by a strictly positive endpoint. */
static int qs_factor(D5QRange *x,D5QRange y,D5BInt lo,D5BInt hi,D5GWitness *w){
    if(hi<0 || (lo>0 && !y.hi))return 0;
    return qs_tighten(x,lo>0?d5b_down(lo,y.hi):0,y.lo?d5b_up(hi,y.lo):D5G_UNIT,w);
}
static int qs_chord(D5QRange *a,D5QRange *b,int opposite,int max,D5GWitness *w){
    if(opposite)return qs_tighten(a,0,max-b->lo,w) && qs_tighten(b,0,max-a->lo,w);
    return qs_tighten(a,b->lo-max,b->hi+max,w) && qs_tighten(b,a->lo-max,a->hi+max,w);
}
static int qs_common_pair(QsFrame *g,int i,int j){
    const int u=D5G_UNIT;
    const D5BInt unit=d5b_square(u);
    D5QRange *a=g->a[i],*b=g->a[j];
    const int parity=g->sign[i]^g->sign[j],free_mask=g->unknown[i]|g->unknown[j];
    D5BInt l=0,h=0,lo[5],hi[5],dist[2][5],least[2]={0,0};
    for(int k=0;k<5;k++){
        int opposite=(parity>>k)&1;
        D5BInt p=(D5BInt)a[k].lo*b[k].lo,q=(D5BInt)a[k].hi*b[k].hi;
        int either=(free_mask>>k)&1;
        l+=(lo[k]=opposite || either?-q:p);
        h+=(hi[k]=opposite && !either?-p:q);
        dist[opposite][k]=d5b_min_sq(a[k].lo-b[k].hi,a[k].hi-b[k].lo);
        dist[1-opposite][k]=either?dist[opposite][k]:d5b_square(a[k].lo+b[k].lo);
        for(int z=0;z<2;z++)least[z]+=dist[z][k];
    }
    if(!d5g_intersect(&g->gram,i,j,d5b_down(d5b_max(l,least[1]/2-unit),u),
         d5b_up(d5b_min(h,unit-least[0]/2),u),&g->w))return 0;
    D5QRange t=g->gram.pair[d5g_index(i,j)];
    D5BInt free2[2]={2*(unit-(D5BInt)u*t.lo)-least[0],2*(unit+(D5BInt)u*t.hi)-least[1]};
    if(free2[0]<0 || free2[1]<0)return 0;
    for(int k=0;k<5;k++){
        int opp=(parity>>k)&1;
        D5BInt L=(D5BInt)t.lo*u-h+hi[k],H=(D5BInt)t.hi*u-l+lo[k];
        int either=(free_mask>>k)&1,ambiguous=either && L<=0 && H>=0;
        if(ambiguous){
            H=d5b_max(H,-L);L=0;
        }else if(either){
            opp=H<0;
            /* Exactly one free sign can be fixed relative to its mate.
               With two unknown signs, retain just the parity here. */
            unsigned bit=1u<<k;
            if((g->unknown[i]^g->unknown[j])&bit){
                int a_id=(g->unknown[i]&bit)?i:j,b_id=a_id==i?j:i;
                g->unknown[a_id]&=(unsigned char)~bit;
                g->sign[a_id]|=(unsigned char)((g->sign[b_id]^(opp<<k))&bit);
                ++g->w.narrowed;
            }
        }
        if(!ambiguous && opp){D5BInt tmp=L;L=-H;H=-tmp;}
        if(!qs_factor(a+k,b[k],L,H,&g->w) || !qs_factor(b+k,a[k],L,H,&g->w))return 0;
        for(int z=0;z<2;z++){
            D5BInt d2=free2[z]+dist[z][k];
            int add=!ambiguous && (opp^z);
            int delta=add?a[k].hi+b[k].hi:(int)d5b_max(a[k].hi-b[k].lo,b[k].hi-a[k].lo);
            if(d2<d5b_square(delta)){
                /* d5b_ceil_root covers [0,u^2]. A sum of two
                   coordinates can reach 2u. Rescale outwards. */
                int d=d2>unit?2*d5b_ceil_root(d5b_up(d2,4)):d5b_ceil_root(d2);
                if(!qs_chord(a+k,b+k,add,d,&g->w))return 0;
            }
        }
    }
    return 1;
}
static int qs_sweep(QsFrame *g,D5QSProof *r){
    for(int pass=1;pass<=16;pass++){
        int before=g->w.narrowed;
        r->rounds=pass;
        for(int i=0;i<g->gram.n;i++){
            r->row=i;r->col=i;
            if(!qs_sphere(g,i))return 1;
        }
        for(int i=1;i<g->gram.n;i++)for(int j=0;j<i;j++){
            r->row=i;r->col=j;
            if(!qs_common_pair(g,i,j))return 2;
        }
        if(before==g->w.narrowed)break;
    }
    return 0;
}
/* Without choosing any bands, anchors, height bins or signs, put the
   first five rows (cyclically from start) in triangular form. Even a
   dependent prefix is legitimate: extend its span one axis at a time.
   A free sign keeps both parities until a strict residual forces one. */
static int qs_free_frame(QsFrame *g,int start,D5QSProof *r){
    int n=g->gram.n;
    if(start<0 || start>=n)return -1;
    for(int k=0;k<n;k++){
        int i=(start+k)%n;
        g->sign[i]=0;
        g->unknown[i]=(unsigned char)((1u<<(k<5?k:5))-1u);
        for(int h=0;h<5;h++)g->a[i][h]=(D5QRange){0,h<=k?D5G_UNIT:0};
    }
    g->a[start][0].lo=D5G_UNIT;
    g->w.narrowed=0;
    int code=qs_sweep(g,r);
    r->narrowed=g->w.narrowed;
    return code;
}
int cnc_d5_qs_root(const D5QSRow *row,D5QSProof *r){
    if(!row || !r)return -1;
    QsFrame g={0};
    *r=(D5QSProof){0};
    if(!d5g_init(&g.gram,QS_N,0,0))return -1;
    for(int i=1;i<QS_N;i++)for(int j=0;j<i;j++){
        int p=d5g_index(i,j);
        if(row->strict[p] && !d5g_mark(&g.gram,i,j))return -1;
        g.gram.pair[p]=(D5QRange){row->lower[p],row->upper[p]};
    }
    if(!d5g_valid(&g.gram))return -1;
    return qs_free_frame(&g,row->s+row->i,r);
}
static int qs_restrict_band(QsFrame *g,int i,int j,int kind){
    const int u=D5G_UNIT,bound[5]={-1000,-999,-500,450,500};
    if(kind==QS_FREE)return 1;
    if(kind==QS_COMPATIBLE)return d5g_intersect(&g->gram,i,j,-u/2,u/2,&g->w);
    if(kind==QS_DEEP)return d5g_mark(&g->gram,i,j);
    if(kind<0 || kind>3)return 0;
    if(kind<2 && !d5g_mark(&g->gram,i,j))return 0;
    return d5g_intersect(&g->gram,i,j,d5b_down((D5BInt)bound[kind]*u,1000),
                          d5b_up((D5BInt)bound[kind+1]*u,1000),&g->w);
}
static int qs_products(QsFrame *g,const D5QSRow *row,const D5QSChoice *m){
    const int u=D5G_UNIT;
    if(!d5g_init(&g->gram,QS_N,0,0))return -1;
    for(int i=1;i<QS_N;i++)for(int j=0;j<i;j++){
        int e=d5g_index(i,j),kind=m->kind[e];
        if(kind>3 || !(row->domain[e]&(1<<kind)) || row->lower[e]<-u ||
           row->upper[e]>u/2 || row->lower[e]>row->upper[e])return -1;
        if((row->strict[e] && kind>=2) || !qs_restrict_band(g,i,j,kind))return -1;
        if(!d5g_intersect(&g->gram,i,j,row->lower[e],row->upper[e],&g->w))return 3;
    }
    return 0;
}
/* A quartet of mutual [9/20,1/2] contacts has Gram eigenvalue
   >=7/20. Any two common contacts project to within sqrt(1/35).
   The two possible normal signs therefore admit at most two points.
   If the two are also contacts the six-point Gram has eigenvalue
   >=1/4, impossible in dimension five. Neither test fixes a frame. */
static int qs_occupancy(const uint64_t *touch,int n,int id[8]){
    for(int a=3;a<n;a++)for(int b=2;b<a;b++)if((touch[a]>>b)&1){
        uint64_t ab=touch[a]&touch[b];
        for(int c=1;c<b;c++)if((ab>>c)&1){
            uint64_t abc=ab&touch[c];
            for(int d=0;d<c;d++)if((abc>>d)&1){
                uint64_t common=abc&touch[d];
                if(!(common&(common-1)))continue;
                id[0]=a;id[1]=b;id[2]=c;id[3]=d;
                int count=0;
                for(int j=0;j<n;j++)if((common>>j)&1){
                    id[4+count++]=j;
                    if(count==2 && ((touch[j]>>id[4])&1))return 1;
                    if(count==3)return 2;
                }
            }
        }
    }
    /* Three mutual contacts give horizontal gap squared <= 3/160.
       Perpendicular radii squared are <=557/800. Among five planar
       residuals two have cosine >=3/10, giving total distance squared
       <=3/160+(7/5)(557/800)=1987/2000<1. */
    for(int a=2;a<n;a++)for(int b=1;b<a;b++)if((touch[a]>>b)&1){
        uint64_t ab=touch[a]&touch[b];
        for(int c=0;c<b;c++)if((ab>>c)&1){
            uint64_t common=ab&touch[c];
            if(!common)continue;
            int count=0;
            for(int j=0;j<n;j++)if((common>>j)&1){
                id[3+count++]=j;
                if(count==5){id[0]=a;id[1]=b;id[2]=c;return 4;}
            }
        }
    }
    return 0;
}
static int qs_pattern(QsFrame *g,const D5QSChoice *m,int id[8]){
    uint64_t touch[QS_N]={0};
    for(int i=1;i<QS_N;i++)for(int j=0;j<i;j++)if(m->kind[d5g_index(i,j)]==3){
        touch[i]|=UINT64_C(1)<<j;touch[j]|=UINT64_C(1)<<i;
    }
    int q=qs_occupancy(touch,QS_N,id);
    if(q)return q;
    D5GBox b=g->gram;
    D5GWitness w;
    int r=d5g_contract(&b,&w);
    return r==D5G_INVALID?-1:r==D5G_OPEN?0:3;
}
static int qs_condition(QsFrame *g,const D5QSChoice *m,const unsigned char *fixed){
    const int u=D5G_UNIT,edge[7]={0,0,2,4,6,7,8};
    int id[4],n=0;
    for(int i=0;i<g->gram.n;i++){
        int h=m->height[i];
        if(h>=QS_CELLS+(fixed!=NULL) || m->sign[i]>31)return -1;
        if(!h){if(n==4)return -1;id[n++]=i;}
        int mask=fixed?fixed[i]:31;
        g->unknown[i]=(unsigned char)(31^mask);
        g->sign[i]=(unsigned char)(m->sign[i]&mask);
        for(int k=0;k<5;k++)g->a[i][k]=(D5QRange){0,u};
        if(h<QS_CELLS)g->a[i][4]=(D5QRange){edge[h]*(u/8),edge[h+1]*(u/8)};
    }
    if(n!=4)return -1;
    /* The chosen quartet is in label order. Its triangular frame is
       independent of the SAT signs up to reflection of each axis. */
    D5QRange gram[6],frame[4][4];
    D5BInt total=0;
    for(int k=0;k<6;k++){
        int e=d5g_index(id[d5q_edges[k][0]],id[d5q_edges[k][1]]);
        gram[k]=g->gram.pair[e];total+=gram[k].hi;
    }
    if(800*total<=2253*(D5BInt)u)return 3;
    for(int k=0;k<6;k++){
        D5BInt lower=d5b_down(2253*(D5BInt)u,800)-total+gram[k].hi;
        if(!qs_tighten(&gram[k],lower,u/2,&g->w))return 3;
        g->gram.pair[d5g_index(id[d5q_edges[k][0]],id[d5q_edges[k][1]])]=gram[k];
    }
    if(!d5q_frame(gram,frame))return 3;
    for(int a=0;a<4;a++)for(int k=0;k<4;k++){
        int neg=((g->sign[id[a]]^g->sign[id[k]])>>k)&1;
        D5QRange t=frame[a][k];
        if(((g->unknown[id[a]]|g->unknown[id[k]])>>k)&1){
            if(!qs_tighten(&g->a[id[a]][k],0,d5b_max(-t.lo,t.hi),&g->w))return 3;
        }else if(!qs_tighten(&g->a[id[a]][k],neg?-t.hi:t.lo,neg?-t.lo:t.hi,&g->w))return 3;
    }
    return 0;
}
/* Replay a forbidden conjunction on a fresh box containing every
   placement with the stated literals. A marked quartet must consist
   of exactly the four labels, so omitting any further height is safe.
   For a band-only lemma even that quartet is forgotten. */
int cnc_d5_qs_lemma(const D5QSLemma *l){
    if(!l || l->n<2 || l->n>QS_N)return -1;
    QsFrame g={0};
    const D5QSChoice *b=&l->box;
    if(!d5g_init(&g.gram,l->n,0,0))return -1;
    int pivot=0,axes=0,known=0;
    for(int i=0;i<l->n;i++){
        if(l->label[i]>=QS_N || (i && l->label[i-1]>=l->label[i]) ||
           l->fixed[i]>31 || b->sign[i]>31 || b->height[i]>QS_CELLS)return -1;
        pivot+=!b->height[i];axes+=l->fixed[i]!=0;
        known+=b->height[i]!=QS_CELLS;
    }
    if((pivot || axes || known) && pivot!=4)return -1;
    uint64_t contact[QS_N]={0};
    for(int i=1;i<l->n;i++)for(int j=0;j<i;j++){
        int e=b->kind[d5g_index(i,j)];
        if(e>QS_COMPATIBLE || !qs_restrict_band(&g,i,j,e))return -1;
        if(e==3){
            contact[i]|=UINT64_C(1)<<j;
            contact[j]|=UINT64_C(1)<<i;
        }
    }
    D5QSProof proof={0};
    if(!pivot){
        if(qs_occupancy(contact,l->n,proof.witness))return 1;
        D5GWitness w;
        int r=d5g_contract(&g.gram,&w);
        if(r==D5G_INVALID)return -1;
        return r==D5G_OPEN?0:2;
    }
    int r=qs_condition(&g,b,l->fixed);
    if(r<0)return -1;
    if(r)return 3;
    return qs_sweep(&g,&proof)?4:0;
}
int cnc_d5_qs_shared(const D5QSRow *row,const D5QSChoice *m,D5QSProof *r){
    if(!row || !m || !r)return -1;
    QsFrame g={0};
    *r=(D5QSProof){0};
    int code=qs_products(&g,row,m);
    if(code<0)return -1;
    r->pattern=code?3:qs_pattern(&g,m,r->witness);
    if(r->pattern<0)return -1;
    if(!code)code=qs_condition(&g,m,NULL);
    if(!code)code=qs_sweep(&g,r);
    r->narrowed=g.w.narrowed;
    r->reason=code;
    return code;
}
/* The 40 D5 roots really do occupy one five-dimensional coordinate
   array. Their products are exact half integers. Perturb one entry
   away from its two forced common magnitudes to test rejection. */
int cnc_d5_qs_shared_controls(void){
    const int u=D5G_UNIT;
    QsFrame g={0};D5QSProof proof={0};
    uint64_t tri[8]={0},touch[7]={0};
    int id[8];
    for(int i=1;i<8;i++)for(int j=0;j<i && j<3;j++){
        tri[i]|=UINT64_C(1)<<j;tri[j]|=UINT64_C(1)<<i;
    }
    if(qs_occupancy(tri,7,id) || qs_occupancy(tri,8,id)!=4)return 0;
    for(int i=1;i<7;i++)for(int j=0;j<i && j<4;j++){
        touch[i]|=UINT64_C(1)<<j;touch[j]|=UINT64_C(1)<<i;
    }
    if(qs_occupancy(touch,6,id) || qs_occupancy(touch,7,id)!=2)return 0;
    touch[5]|=UINT64_C(1)<<4;touch[4]|=UINT64_C(1)<<5;
    if(qs_occupancy(touch,6,id)!=1)return 0;
    if(!d5g_init(&g.gram,40,0,0))return 0;
    int n=0;
    D5BInt square=d5b_square(u)/2;
    D5QRange v={d5b_sqrt_floor(square),d5b_ceil_root(square)};
    for(int i=1;i<5;i++)for(int j=0;j<i;j++)for(int h=0;h<4;h++){
        g.a[n][i]=g.a[n][j]=v;
        g.sign[n]=(unsigned char)(((h&1)<<i)|((h>>1)<<j));n++;
    }
    if(n!=40)return 0;
    for(int i=1;i<n;i++)for(int j=0;j<i;j++){
        int t=0;
        for(int k=0;k<5;k++)if(g.a[i][k].lo && g.a[j][k].lo)
            t+=((g.sign[i]^g.sign[j])>>k)&1?-u/2:u/2;
        g.gram.pair[d5g_index(i,j)]=(D5QRange){t,t};
    }
    QsFrame free_roots={0};
    free_roots.gram=g.gram;
    if(qs_free_frame(&free_roots,0,&proof) || !proof.narrowed)return 0;
    if(qs_sweep(&g,&proof)){printf("QS41CONTROL roots_failed at=%d,%d pass=%d\n",proof.row,proof.col,proof.rounds);return 0;}
    g.gram.pair[d5g_index(1,0)]=(D5QRange){u/2,u/2};
    if(qs_sweep(&g,&proof)!=2){puts("QS41CONTROL damaged_pair_failed");return 0;}
    /* Two separately realizable products with the very same unknown
       vector and opposite poles. Their magnitudes must agree. */
    QsFrame t={0};
    if(!d5g_init(&t.gram,3,0,0))return 0;
    t.a[0][0]=t.a[1][0]=(D5QRange){u,u};t.sign[1]=1;
    t.a[2][0]=t.a[2][1]=(D5QRange){0,u};
    t.gram.pair[0]=(D5QRange){-u,-u};
    t.gram.pair[1]=(D5QRange){u/2,u/2};
    t.gram.pair[2]=(D5QRange){-u/4,-u/4};
    QsFrame other=t;
    if(!qs_common_pair(&other,2,1) || !qs_common_pair(&t,2,0) || qs_common_pair(&t,2,1)){puts("QS41CONTROL joint_failed");return 0;}
    t.gram.pair[2]=(D5QRange){-u/2,-u/2};
    if(qs_sweep(&t,&proof)){printf("QS41CONTROL repaired_failed at=%d,%d pass=%d\n",proof.row,proof.col,proof.rounds);return 0;}
    return 1;
}
