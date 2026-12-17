/* Threshold graphs are subgraphs of the deep graph. In particular
   there is no assumption of expansion or of isolated antipodes after
   raising the cutoff. All capacities here refer to the signed J. */
#include "d5_pair_midpoints.inc"
enum { MdCount=10, MdInf=5000000 };
static const int md_depth[MdCount]={
    50000,50010,50100,50250,50500,51000,52000,53000,55000,60000
};
#include "d5_pair_counts.inc"
/* Comparisons use products, so the deepest pair comes first. A
   permutation acts on both endpoints, carrying any orientation
   chosen by the contact proof with it. */
typedef struct {
    int count,left[24],right[24];
    uint64_t used,words;
} MdOrder;
static int md_chain(MdOrder *a,int n,const int *v){
    if(n<2)return 1;
    if(n>20 || a->count+n-1>24)return 0;
    for(int i=1;i<n;i++){
        a->left[a->count]=v[i-1];
        a->right[a->count++]=v[i];
    }
    return 1;
}
static int md_pairs(MdOrder *a,const D5GBox *box,int n,const int *x,const int *y){
    if(n<2)return 1;
    if(n>20)return 0;
    int v[20];
    for(int j=0;j<n;j++){
        if(x[j]<0 || y[j]<0 || x[j]>=41 || y[j]>=41 || x[j]==y[j])return 0;
        uint64_t bits=gx_bit(x[j])|gx_bit(y[j]);
        if((bits&a->used) || !(box->deep[x[j]]&gx_bit(y[j])))return 0;
        a->used|=bits;
        v[j]=d5g_index(x[j],y[j]);
    }
    uint64_t span=UINT64_C(1)<<n;
    if(a->words%span)return 0;
    a->words=(a->words/span)*(n+1);
    return md_chain(a,n,v);
}
static int md_adjacent(MdOrder *a,const D5GBox *box,int start,int n){
    int x[20],y[20];
    if(n<0 || n>20)return 0;
    for(int j=0;j<n;j++){x[j]=start+2*j;y[j]=x[j]+1;}
    return md_pairs(a,box,n,x,y);
}
static int md_sort_box(const MdOrder *a,D5GBox *b,int *changes){
    for(int k=0;k<a->count;k++){
        D5QRange *l=b->pair+a->left[k],*r=b->pair+a->right[k];
        if(l->lo>r->hi || l->lo>=-D5G_UNIT/2)return 0;
        if(l->lo>r->lo){r->lo=l->lo;++*changes;}
    }
    for(int k=a->count-1;k>=0;k--){
        D5QRange *l=b->pair+a->left[k],*r=b->pair+a->right[k];
        if(l->hi>r->hi){l->hi=r->hi;++*changes;}
        if(l->lo>l->hi || r->lo>r->hi || r->lo>=-D5G_UNIT/2)return 0;
    }
    return 1;
}
typedef struct {
    De41 deep;
    MdOrder sort;
    MdMidpoint midpoint;
    PcCounts counts;
    int whole[8];
    int midpoint_rows,midpoint_boxes,midpoint_cuts;
    int sorted[4],propagated,conflicts;
    uint64_t before[4],after[4];
    int price[42],uniform[42],cost[MdCount],floor[MdCount][42][21];
    int tested[42][21],hist[4][MdCount][21];
    int full[4][MdCount],robust[4][MdCount],some[4][MdCount],required[8],mate[8];
    int offset,r,base[8],order[8],room[8],budget,rings,edges,boxes,cuts;
    int height_edges,height_sets,height_cuts;
} MdTable;

static int md_layout(MdTable *p,const D5GBox *box,const GsCover *q,int verbose){
    MdOrder *a=&p->sort;
    int i=q->ones,s=q->cut,r=q->r,d=i+r-s;
    int free_pairs=q->shape->p-(s==i?i:0);
    if(free_pairs<0 || free_pairs>20 || (d!=1 && d!=3))return 0;
    uint64_t raw=UINT64_C(1)<<free_pairs;
    *a=(MdOrder){0};a->words=raw;
    int x[20],y[20],start[8],cut[8],pos=s+i,next=i;
    if(s!=i){
        for(int j=0;j<i;j++){x[j]=j;y[j]=s+j;}
        if(!md_pairs(a,box,i,x,y))return 0;
    }
    for(int j=0;j<r;j++){
        int m=p->order[j],k=q->ring[j];
        start[j]=pos;cut[j]=-1;
        if(!k){
            cut[j]=next++;
            /* The first two residual pairs each touch the cut mate. */
            if(!md_adjacent(a,box,pos+1,2) ||
               !md_adjacent(a,box,pos+5,(m-5)/2))return 0;
        }else if(k<m){
            /* The first residual pair witnesses the contact. */
            if(!md_adjacent(a,box,pos+k+2,(m-k-2)/2))return 0;
        }else{
            /* Reflect a whole ring fixing its exposed last vertex.
               These two edges do not enter the pair-word count. */
            int ends[2]={d5g_index(pos,pos+1),d5g_index(pos+m-3,pos+m-2)};
            if(!md_chain(a,2,ends))return 0;
        }
        pos+=m;
    }
    if(pos!=41 || next!=s)return 0;
    /* Identical slots can be permuted as units with their cut mates
       or their first contact pairs as the independent sort keys. */
    unsigned seen=0;
    for(int j=0;j<r;j++){
        int k=q->ring[j],n=0;
        if(k==p->order[j] || (seen&(1u<<j)))continue;
        for(int h=j;h<r;h++)if(p->order[h]==p->order[j] && q->ring[h]==k){
            seen|=1u<<h;
            x[n]=k?start[h]+k:cut[h];
            y[n++]=k?start[h]+k+1:start[h];
        }
        if(!md_pairs(a,box,n,x,y))return 0;
    }
    if(a->words>raw || gx_size(a->used)>2*free_pairs)return 0;
    p->sorted[d]+=a->words<raw;
    p->before[d]+=raw;p->after[d]+=a->words;
    if(verbose)printf("PAIRORDER41 d=%d variable=%d raw=%llu sorted=%llu comparisons=%d\n",
        d,free_pairs,(unsigned long long)raw,(unsigned long long)a->words,a->count);
    return 1;
}

/* For cross entries <= q, b -> b/(1-q*b) turns the union
   into an additive calculation. Truncate a large summand instead
   of overflowing, then undo the shift after adding downward bounds. */
static int md_barrier(GbTable *b,int s,int i,int r){
    MdTable *p=(MdTable *)b->context;
    int n=b->points,k=(n+s-i-r)/2;
    if(k<0 || k>n/2 || i+r<=s)return 0;
    ++p->tested[n][k];
    const int64_t S=TC_UNIT,S2=S*S;
    for(int h=0;h<MdCount;h++){
        int64_t v=0,w=0,q=p->cost[h];
        for(int j=-1;j<r;j++){
            int mult=j<0?i:1;
            int64_t x=j<0?S:p->price[b->order[j]];
            if(x<=0 || x>41*S)return 0;
            v+=mult*x;
            int64_t den=S2-q*x;
            if(den>0)w+=mult*d5f_mn(50*S,x*S2/den);
        }
        if(v>41*S || w>2050*S || q<0 || q>S)return 0;
        int low=(int)(w*S2/(S2+q*w));
        /* The triangle-free positive cross graph charges at most
           half the square of total mass, even with nonuniform weights. */
        int alt=(int)(2*v*S2/(2*S2+q*v));
        if(low<alt)low=alt;
        /* Deep neighbors are independent. In a factor-critical part
           of order a their number is at most (a-1)/2. The rows in
           uniform[] are unit-mass proposals, not anchored estimates. */
        int64_t cross=(v*v+1)/2;
        for(int j=0;j<r;j++){
            int a=b->order[j];
            if(!p->uniform[a])continue;
            int64_t x=p->price[a],y=v-x;
            int64_t links=(y*y+1)/2+d5f_ce(2*x*y*(a/2),a);
            if(links<cross)cross=links;
        }
        /* A pole has at most 15 deep neighbors. Isolate the singleton
           mass from the rest when the degree cap improves on Mantel. */
        if(i>15){
            int64_t y=v-i*S;
            int64_t links=d5f_mn(i*15*S2,i*i*S2/2)+30*S*y+(y*y+1)/2;
            if(links<cross)cross=links;
        }
        int64_t extra=d5f_ce(q*cross,S2);
        int sparse=(int)(v*v/(v+extra));
        if(sparse>low)low=sparse;
        if(low<p->price[n])low=p->price[n];
        if(p->floor[h][n][k]>low)p->floor[h][n][k]=low;
    }
    return 1;
}
static int md_prepare(MdTable *p,const GyLedger *a,const int *ordinary){
    const int S=TC_UNIT;
    p->price[1]=S;
    p->price[5]=N43_FIVE*100;
    p->price[7]=N43_SEVEN*100;
    p->price[9]=C41_NINE;
    for(int m=11;m<=41;m+=2)
        p->price[m]=(int)d5f_mx(p->price[m-2],a->divided[1][m][1]);
    for(int m=17;m<=31;m+=2){
        if(ordinary[m]!=p->price[m])return 0;
        p->uniform[m]=1;
    }
    int dp[42][42]={{0}};
    dp[0][0]=1;
    for(int n=1;n<=41;n+=2)if(n!=3)
        for(int j=n;j<=41;j++)for(int r=1;r<=j;r++)dp[j][r]+=dp[j-n][r-1];
    for(int h=0;h<MdCount;h++){
        p->cost[h]=md_depth[h]==S/2?0:g_kernel[1][md_depth[h]];
        for(int m=4;m<=41;m++)for(int k=0;2*k<m;k++)p->floor[h][m][k]=MdInf;
    }
    for(int m=4;m<=41;m++){
        GbTable b={0};b.visit=md_barrier;b.context=p;
        if(!gb_walk_size(&b,m))return 0;
        for(int k=0;2*k<m;k++){
            int count=0;
            for(int s=0;s<=k;s++)count+=dp[m-s][m-2*k+s];
            if(!count || count!=p->tested[m][k])return 0;
        }
    }
    /* Take the minimum over every smaller matching. This also
       makes the table usable with upper bounds on matching size. */
    for(int h=0;h<MdCount;h++)for(int m=4;m<=41;m++)
        for(int k=1;2*k<m;k++)if(p->floor[h][m][k-1]<p->floor[h][m][k])
            p->floor[h][m][k]=p->floor[h][m][k-1];
    for(int h=0;h<MdCount;h++){
        int k=0;
        while(k<=20 && p->floor[h][41][k]>a->budget[1])k++;
        printf("GLOBALDEPTH41 t=%d cost=%d pairs=%d prices=",md_depth[h],p->cost[h],k);
        for(int j=0;j<=20;j++)printf("%s%d",j?",":"",p->floor[h][41][j]);
        putchar('\n');
        if(k>20 || (md_depth[h]==60000 && k<3) || (md_depth[h]==50500 && k<18) ||
           (md_depth[h]==52000 && k<17) || (md_depth[h]==55000 && k<14))return 0;
    }
    return 1;
}

/* Upper matching count from a spanning forest of possible edges.
   At every threshold each connected component of order a has room
   for at most floor(a/2) edges. The forest needs just m-1 links. */
static int md_piece(const MdTable *p,const D5GBox *b,int start,int m,int base){
    int best[41]={0},parent[41]={0},order[41]={0},edge[41]={0};
    const int64_t U=D5G_UNIT;
    int picked=0;
    for(int k=0;k<m;k++){
        int u=-1;
        for(int i=0;i<m;i++)if(best[i]>=0 && (u<0 || best[i]>best[u]))u=i;
        if(u<0)return -1;
        order[k]=u;edge[u]=best[u];best[u]=-1;
        if(k && (int64_t)edge[u]*TC_UNIT>U*md_depth[MdCount-1])picked++;
        for(int i=0;i<m;i++)if(best[i]>=0){
            int v=-b->pair[d5g_index(start+u,start+i)].lo;
            if(v>best[i]){best[i]=v;parent[i]=u;}
        }
    }
    if(picked==m-1)return base;
    for(int h=MdCount-1;h>=0;h--){
        int size[41],limit=0;
        for(int i=0;i<m;i++)size[i]=1;
        for(int k=m-1;k>0;k--){
            int v=order[k];
            if((int64_t)edge[v]*TC_UNIT>U*md_depth[h])size[parent[v]]+=size[v];
            else limit+=size[v]/2;
        }
        limit+=size[order[0]]/2;
        if(size[order[0]]==m)break;
        /* A disconnected graph of odd order cannot be factor-critical.
           Some vertex deletion leaves at least two odd components. */
        int broken=p->floor[h][m-1][m/2-1];
        if(broken>base)base=broken;
        if(p->floor[h][m][limit]>base)base=p->floor[h][m][limit];
    }
    return base;
}
/* The same access path as a live box. With all depths bounded by
   0.55 the strong graph is empty. Relaxing the bound on 20 disjoint
   edges must restore the upper matching count of 20. */
static int md_controls(MdTable *p){
    if(!d5wp_axis_proof() || !gx_height_controls() || !md_mid_controls())return 0;
    D5GBox b;
    if(!d5g_init(&b,41,0,1))return 0;
    int edge=-D5G_UNIT/2;
    for(int i=0;i<41;i++)for(int j=0;j<i;j++)
        b.pair[d5g_index(i,j)].lo=edge;
    int base=p->price[41];
    if(p->floor[0][40][19]>base)base=p->floor[0][40][19];
    if(md_piece(p,&b,0,41,base)!=41*TC_UNIT)return 0;
    for(int j=0;j<20;j++)b.pair[d5g_index(2*j,2*j+1)].lo=-D5G_UNIT;
    if(md_piece(p,&b,0,41,base)!=base)return 0;
    int t=md_depth[8];
    if(t!=55000 || p->floor[8][41][13]<=2118412)return 0;
    for(int i=0;i<41;i++)for(int j=0;j<i;j++)
        b.pair[d5g_index(i,j)].lo=-(int)((int64_t)t*D5G_UNIT/TC_UNIT);
    if(md_piece(p,&b,0,41,base)<=2118412)return 0;
    for(int j=0;j<20;j++)b.pair[d5g_index(2*j,2*j+1)].lo=-D5G_UNIT;
    if(md_piece(p,&b,0,41,base)!=base)return 0;
    MdOrder a={0};a.words=UINT64_C(1)<<17;
    for(int j=0;j<17;j++)if(!d5g_mark(&b,2*j,2*j+1))return 0;
    if(!md_adjacent(&a,&b,0,17) || a.words!=18 || a.count!=16)return 0;
    int first=d5g_index(0,1),last=d5g_index(32,33),changes=0;
    b.pair[first].lo=-(D5G_UNIT/8)*7;
    b.pair[last].hi=-(D5G_UNIT/8)*7;
    if(!md_sort_box(&a,&b,&changes) || changes!=32 ||
       b.pair[first].hi!=b.pair[last].lo)return 0;
    --b.pair[last].hi;--b.pair[last].lo;
    return !md_sort_box(&a,&b,&changes);
}
static int md_box(D5GBox *box,void *context){
    MdTable *p=(MdTable *)context;
    int sum=0,pos=p->offset,improved=0;
    ++p->boxes;
    if(!md_sort_box(&p->sort,box,&p->propagated)){++p->conflicts;return 0;}
    if(p->midpoint.active){
        ++p->midpoint_boxes;
        ++p->counts.boxes;
        int pass=md_mid_box(&p->midpoint,box,pos,p->r,p->order,7);
        if(pass<0)return -1;
        if(!pass){++p->midpoint_cuts;return 0;}
    }
    for(int j=0;j<p->r;j++){
        int m=p->order[j];
        if(pos<0 || m<5 || pos+m>box->n)return -1;
        int value=md_piece(p,box,pos,m,p->base[j]);
        if(value<0)return -1;
        if(p->midpoint.active){
            int v=pc_piece(&p->counts,box,pos,m,p->whole[j],value);
            if(!v){++p->counts.won;return 0;}
            if(v>value){++p->counts.gains;improved=1;value=v;}
        }
        if(value>p->room[j]){++p->cuts;p->counts.won+=improved;return 0;}
        sum+=value;pos+=m;
    }
    if(pos!=41)return -1;
    if(sum>p->budget){++p->cuts;p->counts.won+=improved;return 0;}
    int refined=0,deep_ceiling=de41_ceiling(&p->deep,box,&refined);
    if(deep_ceiling<0)return -1;
    CpGraph contact;
    int room=de41_room(&p->deep,box,deep_ceiling,&contact);
    if(room<0)return -1;
    if(!room){++p->deep.box_cuts;return 0;}
    if(refined<DE41_FLOOR || refined<contact.outer+DE41_BAND){++p->deep.detour_boxes;return 0;}
    if(refined<p->deep.min_edges || p->deep.top_high<p->deep.min_high){
        ++p->deep.extra_cuts;return 0;
    }
    room=de41_contacts(refined,contact.outer);
    ++p->deep.contact_boxes;
    if(cp_capacity(&contact,room).reason){++p->deep.capacity_cuts;return 0;}
    int ok=gx_heights(box,&p->height_edges,&p->height_sets);
    if(!ok)++p->height_cuts;
    return ok;
}
/* A whole induced odd cycle leaves (m-3)/2 independent vertices
   compatible with both endpoints of any designated edge. */
static int md_cycle(int m,int room){
    const int64_t S=TC_UNIT;
    int l=TC_UNIT/2,h=TC_UNIT;
    while(l<h){
        int t=(l+h)/2;
        if(2*S*S>(room-(m-3)/2*S)*(S+g_kernel[1][t]))l=t+1;
        else h=t;
    }
    return l-1;
}
/* On losing its near-perfect matching, the surviving subgraph of
   the cycle is a linear forest. An independent set of (m+3)/2
   vertices there has at most one fewer edges on the original ring. */
static int md_alternating(int m,int room){
    const int64_t S=TC_UNIT,n=(m+3)/2;
    int l=TC_UNIT/2,h=TC_UNIT;
    while(l<h){
        int t=(l+h)/2;
        if(n*n*S*S>room*(n*S+2*(n-1)*g_kernel[1][t]))l=t+1;
        else h=t;
    }
    return l-1;
}
static int md_attach(MdTable *p,const GbTable *b,GsCover *q,D5GBox *box,
                     int s,int i,int r,const int *price,int cap){
    p->budget=b->a->budget[1]-i*TC_UNIT;
    if(cap && cap<p->budget)p->budget=cap;
    int spare=p->budget;
    for(int j=0;j<r;j++){
        p->base[j]=price[j];p->order[j]=b->order[j];
        spare-=price[j];
    }
    if(spare<0)return 0;
    p->r=r;p->offset=s+i;
    q->extra_check=md_box;q->extra_data=p;
    D5GWitness w={0};
    int pos=s+i,count=0,clipped=0;
    for(int j=0;j<r;j++){
        int m=b->order[j];
        p->whole[j]=m==q->ring[j];
        if(p->midpoint.active){
            int max=pc_ceiling(&p->counts,m,p->whole[j],p->room[j]);
            if(max<D5G_UNIT)for(int v=1;v<m;v++)for(int u=0;u<v;u++){
                D5QRange a=box->pair[d5g_index(pos+u,pos+v)];
                if(a.lo>=-max)continue;
                if(!d5g_intersect(box,pos+u,pos+v,-max,D5G_UNIT,&w))return 0;
                ++clipped;++count;
            }
        }
        if(p->whole[j]){
            int t=p->required[j];
            /* No anchor is fixed on a whole marked cycle. Rotate
               the exposed vertex to m-1, then the matching is unique. */
            int u=p->mate[j];
            for(int k=0;k<m;k++){
                int z=k<m-1 && !(k&1)?u:t;
                if(z<=TC_UNIT/2)continue;
                if(!d5g_intersect(box,pos+k,pos+(k+1)%m,-D5G_UNIT,
                                  -(int64_t)z*D5G_UNIT/TC_UNIT,&w))return 0;
                count++;
            }
        }else if(!q->ring[j] && p->required[j]>TC_UNIT/2){
            /* The exposed vertex here is prescribed by the cut.
               Only full factor-criticality permits this relabeling. */
            for(int k=1;k<m;k+=2){
                if(!d5g_intersect(box,pos+k,pos+k+1,-D5G_UNIT,
                                  -(int64_t)p->required[j]*D5G_UNIT/TC_UNIT,&w))return 0;
                count++;
            }
        }
        pos+=m;
    }
    p->counts.rows+=clipped>0;p->counts.clips+=clipped;
    if(count){
        if(w.narrowed>count || !d5g_valid(box))return 0;
        p->rings+=w.narrowed>0;p->edges+=w.narrowed;
    }
    return pos==41 && md_layout(p,box,q,q->depth<0);
}

/* Exact min-plus convolution. Separate components cannot share an
   endpoint. A bound proved on the original component survives each
   threshold, even when none of its original edges survives. */
static int md_row(MdTable *p,const GbTable *b,int s,int i,int r,
                  const int *price,int d,int cap,int verbose){
    if(d!=1 && d!=3)return 0;
    p->midpoint.active=0;
    if(d==3){
        if(i+r-s!=d || !md_mid_limits(&p->midpoint,s,r))return 0;
        if(verbose && !md_mid_boundary(p->midpoint,r,b->order,s+i))return 0;
        ++p->midpoint_rows;
        if(verbose){
            const MdMidpoint *a=&p->midpoint;
            printf("AXIS22 keep=%d,%d,%d gap_sum_milli=%d,%d,%d\n",
                   a->keep[0],a->keep[1],a->keep[2],a->gap[0],a->gap[1],a->gap[2]);
        }
    }
    int budget=b->a->budget[1]-i*TC_UNIT;
    if(cap && cap<budget)budget=cap;
    int out[MdCount]={0},slack=budget;
    for(int j=0;j<r;j++){slack-=price[j];p->required[j]=p->mate[j]=TC_UNIT/2;}
    if(slack<0)return 0;
    /* A mixed ceiling restricts only the opposite side. Never add
       one of these bounds as a contribution in the convolution. */
    for(int j=0;j<r;j++)p->room[j]=slack+price[j];
    for(unsigned mask=1;mask<(1u<<r);mask++){
        int take=0,rest=i*TC_UNIT;
        for(int j=0;j<r;j++){
            if(mask&(1u<<j))take+=b->order[j];
            else rest+=price[j];
        }
        int left=b->a->limit[1][take]-rest;
        if(left<0)return 0;
        for(int j=0;j<r;j++)if(!(mask&(1u<<j)) && left+price[j]<p->room[j])
            p->room[j]=left+price[j];
    }
    const GsCover *q=(const GsCover *)b->context;
    for(int j=0;j<r;j++)if(q->ring[j]==b->order[j]){
        p->required[j]=md_cycle(b->order[j],p->room[j]);
        p->mate[j]=md_alternating(b->order[j],p->room[j]);
        if(p->required[j]<TC_UNIT/2)p->required[j]=TC_UNIT/2;
        if(p->mate[j]<p->required[j])p->mate[j]=p->required[j];
    }
    for(int h=0;h<MdCount;h++){
        int dp[21]={0},lim=0,forced=0;
        for(int j=0;j<r;j++){
            int m=b->order[j];
            if(m<5 || m>41 || !(m&1) || lim+m/2>20)return 0;
            int critical=p->required[j]>=md_depth[h] ||
                         p->floor[h][m-1][m/2-1]>p->room[j];
            if((critical || p->floor[h][m][m/2-1]>p->room[j]) && p->mate[j]<md_depth[h])
                p->mate[j]=md_depth[h];
            if(critical){
                ++forced;
                if(p->required[j]<md_depth[h])p->required[j]=md_depth[h];
            }
            for(int k=lim+m/2;k>=0;k--){
                int low=MdInf;
                for(int l=k>lim?k-lim:0;l<=m/2 && l<=k;l++){
                    int u=p->floor[h][m][l];
                    if(l<m/2 && (p->mate[j]>=md_depth[h] || u>p->room[j]))continue;
                    if(u<price[j])u=price[j];
                    if(dp[k-l]+u<low)low=dp[k-l]+u;
                }
                dp[k]=low;
            }
            lim+=m/2;
        }
        int k=0;
        while(k<=lim && dp[k]>budget)k++;
        if(k>lim)return 0;
        if(forced==r && k<lim)return 0;
        if(d==3 && md_depth[h]<=52000 && k!=lim)return 0;
        if(k==lim)for(int j=0;j<r;j++)if(p->mate[j]<md_depth[h])p->mate[j]=md_depth[h];
        p->full[d][h]+=k==lim;
        p->robust[d][h]+=forced==r;
        p->some[d][h]+=forced>0;
        out[h]=k;
        if(h && out[h]>out[h-1])return 0;
        ++p->hist[d][h][k+(s==i?i:0)];
    }
    if(d==3 && !pc_row(&p->counts,b->order,price,q->ring,s,r,budget,out,verbose))return 0;
    if(verbose){
        printf("DEPTH41 d=%d extra=%d internal=",d,s==i?i:0);
        for(int h=0;h<MdCount;h++)printf("%s%d",h?",":"",out[h]);
        printf(" robust=");
        for(int j=0;j<r;j++)printf("%s%d",j?",":"",p->required[j]);
        printf(" mate=");
        for(int j=0;j<r;j++)printf("%s%d",j?",":"",p->mate[j]);
        putchar('\n');
    }
    return 1;
}
static void md_report(const MdTable *p){
    pc_report(&p->counts);
    printf("AXIS22 coverage=%d boxes=%d rejected_boxes=%d\n",
           p->midpoint_rows,p->midpoint_boxes,p->midpoint_cuts);
    printf("HEIGHT41 edges=%d sets=%d rejected_boxes=%d\n",
           p->height_edges,p->height_sets,p->height_cuts);
    for(int d=1;d<=3;d+=2)
        printf("PAIRWORDS41 d=%d affected=%d raw=%llu sorted=%llu\n",d,p->sorted[d],
            (unsigned long long)p->before[d],(unsigned long long)p->after[d]);
    printf("PAIRBOX41 updates=%d conflicts=%d\n",p->propagated,p->conflicts);
    printf("DEPTHBOX41 placements=%d edges=%d boxes=%d cut=%d\n",p->rings,p->edges,p->boxes,p->cuts);
    for(int d=1;d<=3;d+=2)for(int h=0;h<MdCount;h++){
        printf("ROBUST41 d=%d t=%d matched=%d all=%d any=%d\n",d,md_depth[h],
               p->full[d][h],p->robust[d][h],p->some[d][h]);
        printf("DEPTHHIST41 d=%d t=%d counts=",d,md_depth[h]);
        for(int k=0;k<=20;k++)printf("%s%d",k?",":"",p->hist[d][h][k]);
        putchar('\n');
    }
}
