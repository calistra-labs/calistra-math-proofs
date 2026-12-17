/* Transfer to 41 points. All order and matching checks here apply
   before making any assumption on the number of hubs. */
extern int cnc_d5_component3_table(int *,int *,int [][3],int);
extern int cnc_d5_link_table(int *,int);
extern int cnc_d5_colour_table(int *,int);
extern int cnc_d5_joint_colours(int *,int *,int);

/* If the unscaled side has contribution B, its normalized F-energy
   is at most D/B+U. The other side has energy at most q. A negative
   cross bound -t gives B <= D/(t^2/q-U) by Cauchy-Schwarz. */
static int c41_cross(int cross[][3],int *limit){
    for(int m=5;m<=41;m++)if(cross[m][2] && cross[m][0]){
        TcShape s={cross[m][0],cross[m][1]};
        int64_t t=-tc_cross(s,tc_shape[0]);
        int64_t q=d5f_ce(100LL*cross[m][2],m);
        if(t<=0 || t>TR/5 || q<=0 || q>3*TR)return 0;
        int v=(int)((int64_t)TC_D*TC_UNIT/(t*t/q-TC_U));
        if(v<=0 || v>2118412)return 0;
        printf("CROSSLIMIT m=%d cross=%lld diagonal=%lld ceiling=%d\n",
               m,(long long)t,(long long)q,v);
        if(!limit[m] || v<limit[m])limit[m]=v;
    }
    return 1;
}
/* The quartic q(t)=t^2(4t^2-1)/3=(32 H(t)+3)/63,
   H=(7/8)P2+P4, has budget 21. Its clipped positive part is
   increasing in depth on [1/2,1]. */
static int c43_pentagons(int cross[][3]){
    if(cross[33][0] || cross[33][1] || cross[33][2]<=0)return 0;
    const int five=2930;
    if(!d5f_regular_allows(five)||d5f_regular_allows(five+1)||
       d5f_cover(4096,five,1))return 0;
    int large=(int)(63LL*33000000*TC_UNIT/(32LL*cross[33][2]+3LL*33000000));
    int excess=2*five*100+large-21*TC_UNIT;
    printf("QUARTIC43 pentagon=%d large=%d excess=%d\n",five*100,large,excess);
    return excess>0;
}
enum { C41_NINE=478500, C41_BRANCH=3963 };
#include "d5_matching_depth.inc"
typedef struct {
    int improved;
    int seen[42],raw[42],canon[42],left[42],short9[42];
    int high[42],largest[42],smax[42];
    const N43Core *proof;
} C41;

static int c41_visit(GbTable *b,int s,int i,int r){
    C41 *c=(C41 *)b->context;
    int d=i+r-s,gap=0;
    if(!gb_gap(b,i,r,NULL,&gap))return 0;
    if(gap<=0)gap=n43_split(b,i,r,gap);
    ++c->seen[d];
    if(i<=s)++c->canon[d];
    int cap=d5_cut_incidence_ceiling(i);
    if(cap){
        int sum=0;
        for(int j=0;j<r;j++){
            int m=b->order[j];
            sum+=m==5?N43_FIVE*100:b->a->divided[1][m][1];
        }
        if(sum>cap)return 1;
    }
    c->raw[d]+=gap<=0;
    if(i>s)return 1;
    if(gap>0 || (i==s && i>17))return 1;
    ++c->left[d];
    if(i>c->high[d])c->high[d]=i;
    if(s>c->smax[d])c->smax[d]=s;
    int cost=i*TC_UNIT;
    for(int j=0;j<r;j++){
        int m=b->order[j];
        if(m>c->largest[d])c->largest[d]=m;
        int v=m==5?N43_FIVE*100:b->a->divided[1][m][1];
        cost+=(int)d5f_mx(v,c->proof->small[1][m]);
    }
    int small=cost<=b->a->budget[1] && (!cap || cost-i*TC_UNIT<=cap);
    c->short9[d]+=small;
    if(d>=3 || c->improved){
        printf("%s d=%d s=%d i=%d parts=",c->improved==4?"CORE41":c->improved==3?"SWITCHCORE41":c->improved==2?"ANCHORCORE41":c->improved?"PREVCORE41":"BASE41",d,s,i);
        for(int j=0;j<r;j++)printf("%s%d",j?",":"",b->order[j]);
        printf(" gap=%d short9=%d\n",gap,small);
    }
    return 1;
}

static int c41_triples(const TcTable *t,int improved){
    int stop=improved?9:5;
    static const int rows[][4]={
        {1,5,7,7},{0,5,7,9},{0,7,7,7},
        {1,5,5,7},{0,5,5,9},{0,5,7,7},
        {1,5,5,5},{0,5,5,7},{0,5,5,5}
    };
    for(int j=0;j<9;j++){
        const int *r=rows[j];
        int m=41-2*r[0],base=r[0]*TC_UNIT;
        for(int i=1;i<=3;i++){
            int n=r[i];
            m-=n;base+=n==9?490000:t->cap[0][n];
        }
        if(m<20 || m>26 || m%2)return 0;
        int64_t best=INT64_MIN;
        for(int i=0;i<TC_N;i++){
            int v[2]={t->cap[i][m],base},k[2]={i,0};
            int64_t q;
            if(!tc_test_caps(t,v,k,2,&q))return 0;
            if(q>best)best=q;
        }
        if((best>0)!=(j<stop) || (t->cap[0][m]+base>2118412)!=(j<stop))return 0;
        printf("%s id=%d m=%d cap=%d base=%d excess=%d margin=%lld\n",improved?"THREE41":"BEFORE41",j+1,m,t->cap[0][m],base,t->cap[0][m]+base-2118412,(long long)best);
    }
    return 1;
}
/* Choose any three whole odd cycles, or two and p isolated pairs.
   Everything else forms a single arbitrary group. This argument needs
   neither maximality of p nor a lower bound on the hub component size. */
static int c41_separated(const GyLedger *a,const TcTable *t){
    int least3=INT32_MAX,least2=INT32_MAX,n3=0,n2=0,live=0;
    for(int j=5;j<=41;j+=2)for(int k=j;j+k<=41;k+=2){
        int c=a->cycle[1][j]+a->cycle[1][k];
        for(int l=k;j+k+l<=41;l+=2){
            int m=41-j-k-l;
            int g=c+a->cycle[1][l]-a->limit[1][m];
            if(m>=11)g=(int)d5f_mx(g,c+a->cycle[1][l]+t->cap[0][m]-a->budget[1]);
            if(g<least3)least3=g;
            ++n3;
        }
        for(int p=0;2*p+j+k<=41;p++){
            int m=41-j-k-2*p;
            int g=c+p*TC_UNIT-a->limit[1][m];
            /* Order nine transfers to arbitrary sets by the small
               component deletion lemma in D5GramDefect.md. */
            if(m>=9)g=(int)d5f_mx(g,c+p*TC_UNIT+t->cap[0][m]-a->budget[1]);
            if(m<=17 && g<least2)least2=g;
            if(g<=0){
                if(m<=17)printf("SEPARATED41 unresolved %d,%d p=%d m=%d g=%d\n",j,k,p,m,g);
                live++;
            }
            ++n2;
        }
    }
    printf("SEPARATED41 three=%d margin=%d two=%d margin_through_17=%d open=%d\n",
        n3,least3,n2,least2,live);
    return least3>0 && least2>0 && n3==123 && n2==444 && live==43;
}
/* An isolated odd cycle cannot meet a maximum-deficiency deletion.
   The paths left by deleting t>0 vertices supply at most t odd parts,
   losing the original unit of deficiency. It must be an entire marked
   component. Two isolated cycles force d=3 by parity and the census. */
/* A shortest mark can be chosen in any block with a nice odd
   cycle, since every other block matches away from its attachment.
   Thus all blocks have order >= k. Under the size restriction the
   marked block is either C_k or a larger noncycle of order 7 or 9. */
typedef struct {
    CpPrice star_price;
    int improved,open[8],restricted[8],shorter[8],tie[8],forced[8];
    int detached[8][4],isolated7[8],entries[8];
    int path[8],path_short[8],constrained[8],required[8],compatible[8];
    int frame_cut[8],frame_short[8],nine_cut[8],nine_short[8],mark7,mark9;
    int arc_cut[8],arc_short[8],window_cut[8],window_short[8],max_len;
    int link[44],link_cut[8],link_short[8],link_live[8];
    int colour[44],colour_cut[8],colour_short[8],live[8];
    int lift_cut[8],lift_short[8];
    int degree_cut[8],degree_short[8],remaining[8];
    int high[42],raised[8],passed[8],removed[8],removed_short[8];
    int need[8][4],named[8],linked[42],final_need[8][4];
    int joint_cut[8][4],joint_gain[8],final_rows[8],final_named[8];
    int stronger[8],least_excess[8],max_excess[8];
    int order_gap,order_rows,order_mixed,whole_order;
    ArPrices arc_price;
    MdTable depth;
    int zones[8],windows[8],lines[8],walks[8],narrow[8],longest;
    int mark[42][42];
    unsigned char seen[18][21][21];
} C41Pairs;
static int c41_marks(C41Pairs *p,const N43Core *aux,int nine){
    for(int k=5;k<=41;k+=2){
        int rest[44]={0};
        int branch7=p->improved==4?C41_BRANCH:p->improved==3?N43_BRANCH7:N43_SEVEN;
        if(!n43_compose(rest,NULL,k,nine))return 0;
        for(int n=k;n<=41;n+=2){
            int best=INT32_MAX/2;
            for(int j=k;j<=n && (j==k || j<=9);j+=2){
                int v=j==k?n43_cycle_price(k):j==9?nine:100*branch7;
                int r=rest[n+1-j];
                if(r<INT32_MAX/2 && r+v-TC_UNIT<best)best=r+v-TC_UNIT;
            }
            if(best<aux->small[1][n] || (n==k && best!=n43_cycle_price(k)))return 0;
            p->mark[k][n]=best;
        }
    }
    for(int n=5;n<=41;n+=2)p->mark[0][n]=aux->small[1][n];
    return 1;
}
static int c41_isolated(GyLedger *a,const D5mBounds *bounds,const C41Pairs *pairs){
    D5fTails *ts=(D5fTails *)calloc(1,sizeof *ts);
    if(!ts)return 0;
    D5fTail empty={0};
    d5f_tails(ts,0,5,empty);
    int ok=!ts->bad,live=0;
    for(int n=0;ok && n<=31;n++){
        if(n && n<7)continue;
        for(int j=0;j<ts->nt[41-n];j++){
            const D5fTail *s=&ts->tail[41-n][j];
            int t=s->nc;
            if(t!=2 && t!=3)continue;
            int closed=a->closed[t];
            if(!gy_profile(a,s,n,bounds)){ok=0;break;}
            if(t==3 || a->closed[t]>closed)continue;
            int k=s->L[0],l=s->L[1],p=s->p;
            if(k>l || l>41 || p>17){ok=0;break;}
            if(pairs && !pairs->seen[p][k/2][l/2])continue;
            live++;
            printf("TWO41 p=%d cycles=%d,%d core=%d\n",p,k,l,n);
        }
    }
    free(ts);
    printf("ISOLATED41 two=%d energy_open=%d open=%d projected=%d three=%d three_open=%d\n",
        a->total[2],a->total[2]-a->closed[2],live,pairs!=NULL,
        a->total[3],a->total[3]-a->closed[3]);
    return ok && a->total[2]==252 && a->closed[2]==209 && live==43 &&
        a->total[3]==312 && a->closed[3]==312;
}
/* A lone cut vertex matched into a pentagon must touch a
   marked component too. Otherwise its six-point component has
   an independent triple. Deleting the other three would replace
   one odd component by three at extra cost two, contradicting
   largest cardinality of the maximum-deficiency deletion.

   Choose minimum total cycle length, then minimum total order
   of the marked components. Switching the match exposes the
   pentagon, with a perfect matching left inside the new partner.
   1: strictly shorter, 2: only an order tie break is guaranteed.
   If the unmarked component is a heptagon it obeys the same
   switch, using the independent four-set test below. */
static int c41_switch(const GbTable *b,int r,const int *ring,int order){
    int free_slot=0,tie=0;
    for(int j=0;j<r;j++){
        if(!ring[j]){
            if(b->order[j]!=order)return 0;
            ++free_slot;
        }else{
            if(ring[j]<order || b->order[j]==order)return 0;
            if(ring[j]==order)tie=1;
        }
    }
    return free_slot==1?1+tie:0;
}
/* Maximum unmarked order bounds the alternative ring exposed by an
   alternating path through singleton matches. Use also the last tie
   break if the two possible lengths agree. */
static unsigned c41_detached(const GbTable *b,int r,const int *ring){
    int top=0;
    for(int j=0;j<r;j++)if(!ring[j] && b->order[j]>top)top=b->order[j];
    unsigned mask=0;
    for(int j=0;j<r;j++)if(ring[j]>top ||
       (ring[j]==top && b->order[j]>top && ring[j]))mask|=1u<<j;
    return mask;
}
static int c41_star8(void){
    unsigned long long nodes=0;
    int cap=d5m_cap(1,3);
    return 396000LL*(100000+cap)<=8LL*100000*100000 &&
           d5m_star(g_kernel[1],3,cap,0,&nodes);
}
static int c41_switch_check(void){
    for(int n=5;n<=7;n+=2){
        unsigned all=(1u<<n)-1;
        int checked=0;
        for(unsigned t=0;t<=all;t++){
            if(t&((t<<1)|(t>>(n-1))))continue;
            unsigned a=all^t;
            for(;;){
                if(bits(a)==n/2 && !(a&((a<<1)|(a>>(n-1)))))break;
                if(!a)return 0;
                a=(a-1)&(all^t);
            }
            ++checked;
        }
        if(checked!=(n==5?11:29))return 0;
    }
    GbTable b={0};
    b.order[0]=5;b.order[1]=9;
    int k[2]={0,7};
    if(c41_switch(&b,2,k,5)!=1)return 0;
    k[1]=5;if(c41_switch(&b,2,k,5)!=2)return 0;
    b.order[1]=5;if(c41_switch(&b,2,k,5))return 0;
    b.order[0]=7;b.order[1]=11;
    if(c41_switch(&b,2,k,7))return 0;
    k[1]=9;if(c41_switch(&b,2,k,7)!=1 || c41_detached(&b,2,k)!=2u)return 0;
    k[1]=7;if(c41_detached(&b,2,k)!=2u)return 0;
    b.order[1]=7;if(c41_detached(&b,2,k))return 0;
    k[0]=5;if(c41_detached(&b,2,k)!=3u)return 0;
    return c41_star8();
}

/* The same affine lower bound on an entire component covers a
   marked cycle with zero or two remaining vertices. Whole components
   may use the signed estimate. See D5PathReduction.md. */
static int c41_long_path(int m){
    return 573600+99450*((m-11)/2);
}
static int c41_near_cycles(const GyLedger *a){
    int margin=INT32_MAX,tuples=0;
    for(int m=5;m<=43;m+=2){
        int cycle=m==43?n43_cycle_price(m):a->cycle[1][m];
        int near=m==5?cycle:m==7?100*C41_BRANCH:m==9?C41_NINE:
                 m==11?579000:c41_long_path(m);
        int line=49725*m+26625;
        /* At 43 the full cycle already exceeds the entire budget.
           Only the one-edge remainder needs the affine inequality. */
        if((m==43?cycle<=a->budget[1]:cycle<line) || near<line){
            printf("NEARCYCLE41 insufficient m=%d cycle=%d near=%d line=%d\n",m,cycle,near,line);
            return 0;
        }
    }
    /* With matching deficit n-2*nu and n-nu=22 the orders of
       nonsingletons sum to 44-2*i-r, irrespective of the actual cut. */
    for(int r=1;r<=3;r++)for(int i=0;2*i+6*r<=44;i++){
        int sum=44-2*i-r;
        int gap=i*TC_UNIT+49725*sum+26625*r-a->budget[1];
        if(gap<margin)margin=gap;
        tuples++;
    }
    printf("NEARCYCLE41 tests=%d minimum_excess=%d\n",tuples,margin);
    return tuples==51 && margin==188;
}

/* Fix labels within each component, never across the cut.
   See D5PathReduction.md for the alternating-path restriction. */
static int c41_attach(const GbTable *b,int s,int i,int r,const int *ring,
                      D5GBox *box,int *required,int *compatible){
    D5GWitness check={0};
    int pos=s+i,edges=0;
    for(int j=0;j<r;j++){
        int m=b->order[j],k=ring[j],outside=m-k;
        if(!k){
            /* The root is matched into the cut. Its neighbors in two
               distinct residual pairs can lead the list of pairs. */
            if(m<5 || !d5g_mark(box,pos,pos+1) || !d5g_mark(box,pos,pos+3))return 0;
            edges+=2;
            for(int a=2;a<m;a+=2)
                if(!d5g_intersect(box,pos,pos+a,-D5G_UNIT/2,D5G_UNIT/2,&check))return 0;
        }else if(outside){
            int x=pos+k,y=x+1;
            if(outside<2 || !d5g_mark(box,pos,x))return 0;
            ++edges;
            for(int a=1;a<k;a++){
                int allow=k>2*outside+2 ? (!(a&1) && a<=outside) : (a>=2 && a<k-2);
                if(!allow && !d5g_intersect(box,pos+a,x,-D5G_UNIT/2,D5G_UNIT/2,&check))return 0;
                if(k>=7 && a!=1 && a!=3 &&
                   !d5g_intersect(box,pos+a,y,-D5G_UNIT/2,D5G_UNIT/2,&check))return 0;
            }
            for(int a=y;a<pos+m;a+=2)
                if(!d5g_intersect(box,pos,a,-D5G_UNIT/2,D5G_UNIT/2,&check))return 0;
        }
        pos+=m;
    }
    if(pos!=41 || !d5g_valid(box))return 0;
    *required=edges;
    *compatible=check.narrowed;
    return 1;
}

/* Keep a copy of each previous row even if path reduction removes it. */
static void c41_row(const char *label,const GbTable *b,int d,int s,int i,int r,const int *ring){
    printf("%s d=%d s=%d i=%d parts=",label,d,s,i);
    for(int j=0;j<r;j++)printf("%s%d",j?",":"",b->order[j]);
    printf(" rings=");
    for(int j=0;j<r;j++)printf("%s%d",j?",":"",ring[j]);
    putchar('\n');
}

/* Any lower bound valid for all groups of this order must hold on
   q D5 lines with both signs on all but possibly one line. For
   arbitrary weights the normalized energy is at least
   (10001-q)/(10000*q). Round the price ceiling up. */
static int c41_order_limit(C41Pairs *p,const GbTable *b,int r,int i,
                           const int *price,int ceiling,int verbose){
    int cost[8],sum=0,lines=i;
    for(int j=0;j<r;j++){
        int m=b->order[j],q=(m+1)/2;
        if(m==41){++p->whole_order;return r==1 && !i;}
        if(q<1 || q>20)return 0;
        cost[j]=(int)d5f_ce(INT64_C(10000)*TC_UNIT*q,10001-q);
        if(price[j]>cost[j])return 0;
        sum+=cost[j];lines+=q;
    }
    if(lines!=21 || sum>=ceiling)return 0;
    int left=ceiling-sum;
    if(!p->order_gap || left<p->order_gap)p->order_gap=left;
    ++p->order_rows;
    int mixed=INT32_MAX;
    for(unsigned set=1;set<(1u<<r);set++){
        int take=0,rest=i*TC_UNIT;
        for(int j=0;j<r;j++){
            if(set&(1u<<j))take+=b->order[j];
            else rest+=cost[j];
        }
        int gap=b->a->limit[1][take]-rest;
        if(gap<mixed)mixed=gap;
    }
    if(mixed>0)++p->order_mixed;
    if(verbose)printf("ORDERLIMIT41 ceiling=%d upper=%d gap=%d mixed=%d\n",ceiling,sum,left,mixed);
    return 1;
}

/* Allow a noncycle block of order at least eleven only in slots in
   mask. A component outside the mask must pay both the unrestricted
   price and the short-block bound, combined by maximum. All other
   components retain their unrestricted prices. Enumerate every mask
   before reporting a lower bound or a compulsory slot. */
static int c41_need(C41Pairs *p,const GbTable *b,int r,const int *ring,
                    const int *price,int room,int d,int small,int verbose,int final){
    if(room<0 || r<1 || r>8 || (d!=1 && d!=3))return 0;
    int delta[8]={0},min=9;
    unsigned all=0,forced=0;
    for(int j=0;j<r;j++){
        int m=b->order[j],k=ring[j],v=p->mark[k][m];
        if(m>=11 && k!=m)all|=1u<<j;
        if(v>price[j]){
            if(!(all&(1u<<j)))return 0;
            delta[j]=v-price[j];
            if(delta[j]>room)forced|=1u<<j;
        }
    }
    unsigned common=all;
    for(unsigned mask=all;;mask=(mask-1)&all){
        int64_t cost=0;
        for(int j=0;j<r;j++)if(!(mask&(1u<<j)))cost+=delta[j];
        if(cost<=room){
            int n=bits(mask);
            if(n<min)min=n;
            common&=mask;
        }
        if(!mask)break;
    }
    /* At most three components can have order at least eleven. */
    if(min>3 || common!=forced || bits(forced)>min || (!min && !small))return 0;
    if(final){
        ++p->final_need[d][min];
        p->final_named[d]+=forced!=0;
    }else{
        ++p->need[d][min];
        p->named[d]+=forced!=0;
    }
    if(verbose){
        printf("%s minimum=%d forced=%u delta=",final?"FINALNEED41":"BLOCKNEED41",min,forced);
        for(int j=0;j<r;j++)printf("%s%d",j?",":"",delta[j]);
        putchar('\n');
    }
    return 1+min;
}

/* Each marked ring is induced, even if other vertices in its
   component touch it. Use each bound once, then maximize. */
static int c41_screen(const GbTable *b,int s,int i,int r,const int *ring,D5GBox *box){
    if(i>s || r<1 || r>8 || !ring)return -1;
    if(i==s && i>17)return 1;
    GsCover *q=(GsCover *)b->context;
    C41Pairs *pairs=(C41Pairs *)q->context;
    int d=i+r-s;
    if(!pairs || d<1 || d>7)return -1;
    int sum=0,whole=i==s,bonus=0,arcs=0,gain=0;
    int price[8]={0};
    int current=pairs->improved==4,refine=pairs->improved>=3;
    int flip=refine && s==1 && !i ? c41_switch(b,r,ring,5):0;
    int branch=refine && s==1 && !i && c41_switch(b,r,ring,7);
    unsigned detached=refine && s>i?c41_detached(b,r,ring):0;
    if(refine && bits(detached)>d)return -1;
    int64_t floor=(int64_t)i*TC_UNIT;
    for(int j=0;j<r;j++){
        int m=b->order[j],k=ring[j];
        int v=m==5?N43_FIVE*100:b->a->divided[1][m][1];
        if(k<0 || k>m || (k && (!(k&1) || k<5)))return -1;
        if(m!=k)whole=0;
        int seven=(current?C41_BRANCH:N43_BRANCH7)*100;
        if(pairs->improved && m==7 && (k==5 || (!k && branch)) && v<seven)
            v=seven;
        /* Every noncycle seven contains a nice pentagon. Hence
           the forced noncycle is isolated together with x. The
           eight vertices have independence number at most three. */
        if(!k && branch && m==7 && v<396000)v=396000;
        if(refine && m==11 && k==9)v=(int)d5f_mx(v,current?579000:576000);
        if(k && v<b->a->cycle[1][k])v=b->a->cycle[1][k];
        if(current){
            int old=v,p=(m-k)/2;
            if(p==1 && k>=11){
                old=(int)d5f_mx(old,c41_long_path(m));
                bonus+=old-v;
            }
            int path=ar_bound(pairs->arc_price.prior,m,k);
            if(path>old){arcs+=path-old;old=path;}
            if(k && p>=1 && p<=3){
                int next=pairs->arc_price.bound[p][k];
                if(next>old){gain+=next-old;old=next;}
            }
            price[j]=old;
        }
        sum+=v;
        if(pairs->improved>=2)floor+=d5f_mx(v,pairs->mark[k][m]);
    }
    if(whole && (r!=1 || ring[0]<7 || ring[0]>15))return 1;
    int cap=d5_cut_incidence_ceiling(i);
    if(cap && sum>cap)return 1;
    if(i*TC_UNIT+sum>b->a->budget[1] || n43_split(b,i,r,0)>0)return 1;
    if(flip){
        if(flip==1)++pairs->shorter[d];else ++pairs->tie[d];
        return 1;
    }
    if(refine && s>i){
        if(bits(detached)>3)return -1;
        if(detached){
            /* Only unpaired cut rows are free in gs_box. Enforce
               the full component conclusion, including noncycle rows. */
            D5GWitness check={0};
            int start=s+i,expected=0;
            for(int j=0;j<r;j++){
                int end=start+b->order[j];
                if(detached&(1u<<j)){
                    if(!ring[j])return -1;
                    expected+=(end-start)*s;
                    for(int u=start;u<end;u++)for(int v=0;v<s;v++)
                        if(!d5g_intersect(box,u,v,-D5G_UNIT/2,D5G_UNIT/2,&check))return -1;
                }
                start=end;
            }
            if(start!=41 || check.narrowed!=expected || !d5g_valid(box))return -1;
            pairs->entries[d]+=expected;
        }
        ++pairs->detached[d][bits(detached)];
        pairs->isolated7[d]+=branch && bits(detached)!=d;
    }
    pairs->forced[d]+=branch;
    ++pairs->open[d];
    int small=pairs->improved>=2 && floor<=b->a->budget[1] &&
              (!cap || floor-i*TC_UNIT<=cap);
    pairs->restricted[d]+=small;
    if(q->depth<0)c41_row(current?"PREPATH41":refine?"WAS41":
        pairs->improved==2?"ANCHOR41":pairs->improved?"PRIOR41":"EARLY41",b,d,s,i,r,ring);
    if(current){
        if(i*TC_UNIT+sum+bonus>b->a->budget[1] || (cap && sum+bonus>cap)){
            if(!bonus)return -1;
            if(q->depth<0)c41_row("PATHCUT41",b,d,s,i,r,ring);
            return 1;
        }
        if(d==3){
            int total=0,spare=0;
            for(int j=0;j<r;j++){
                total+=ring[j];
                if(ring[j] && b->order[j]-ring[j]>=4)spare=1;
            }
            /* These are consequences, never reasons to drop a row. */
            if(total>37 || (s==i && !spare))return -1;
        }
        int edges=0,compatible=0;
        if(!c41_attach(b,s,i,r,ring,box,&edges,&compatible))return -1;
        ++pairs->path[d];
        pairs->path_short[d]+=small;
        pairs->constrained[d]+=edges>0;
        pairs->required[d]+=edges;
        pairs->compatible[d]+=compatible;
        if(q->depth<0)c41_row("PREFRAME41",b,d,s,i,r,ring);
        /* These are compatible groups after deleting the cut. Neither
           adjacency to the cut nor the order of the marks matters. */
        if(d==1 && r>0 && i>=12 && i+3*r==21 && b->order[r-1]==5){
            ++pairs->frame_cut[d];
            pairs->frame_short[d]+=small;
            if(q->depth<0)c41_row("FRAMECUT41",b,d,s,i,r,ring);
            return 1;
        }
        if(q->depth<0)c41_row("PRENINE41",b,d,s,i,r,ring);
        if(d==1 && r>=4 && r<=7 && i+3*r==21 && b->order[r-1]==5){
            for(int j=0;j<r;j++)if(b->order[j]!=5)return -1;
            ++pairs->nine_cut[d];
            pairs->nine_short[d]+=small;
            if(q->depth<0)c41_row("NINECUT41",b,d,s,i,r,ring);
            return 1;
        }
        if(q->depth<0)c41_row("PREARC41",b,d,s,i,r,ring);
        if(i*TC_UNIT+sum+bonus+arcs>b->a->budget[1] || (cap && sum+bonus+arcs>cap)){
            if(!arcs)return -1;
            ++pairs->arc_cut[d];
            pairs->arc_short[d]+=small;
            if(q->depth<0)c41_row("ARCCUT41",b,d,s,i,r,ring);
            return 1;
        }
        int zones,lines,walks,narrow;
        if(!ar_matrix(box,s,i,r,b->order,ring,&zones,&lines,&walks,&narrow))return -1;
        pairs->zones[d]+=zones;
        pairs->windows[d]+=zones>0;
        pairs->lines[d]+=lines;
        pairs->walks[d]+=walks;
        pairs->narrow[d]+=narrow;
        if(d==3){
            int len=0,anchor=0;
            for(int j=0;j<r;j++){
                len+=ring[j];
                anchor|=ring[j]==11 && b->order[j]==15;
            }
            if(len>35 || (len>=29 && i!=s) || (len==35 && (!anchor || s)))return -1;
            pairs->longest+=len==35;
        }
        if(d==1)for(int j=0;j<r;j++){
            pairs->mark7+=ring[j]>=7;
            pairs->mark9+=ring[j]>=9;
        }
        if(q->depth<0)c41_row("PREWINDOW41",b,d,s,i,r,ring);
        int value=sum+bonus+arcs+gain;
        if(q->depth<0){
            int slack=b->a->budget[1]-i*TC_UNIT-value;
            if(cap && cap-value<slack)slack=cap-value;
            printf("ROOM41 slack=%d price=",slack);
            for(int j=0;j<r;j++)printf("%s%d",j?",":"",price[j]);
            putchar('\n');
        }
        if(i*TC_UNIT+value>b->a->budget[1] || (cap && value>cap)){
            if(gain<=0)return -1;
            ++pairs->window_cut[d];
            pairs->window_short[d]+=small;
            if(q->depth<0)c41_row("WINDOWCUT41",b,d,s,i,r,ring);
            return 1;
        }
        if(d==3){
            int len=0;
            for(int j=0;j<r;j++)len+=ring[j];
            if(len>33)return -1;
            if(len>pairs->max_len)pairs->max_len=len;
        }
        /* Reprice whole compatible groups. Display the incoming ID
           even on a strict cut to make both directions of the join
           with the preceding signed ledger checkable. */
        if(q->depth<0)c41_row("PRELINK41",b,d,s,i,r,ring);
        int ceiling=b->a->budget[1]-i*TC_UNIT;
        if(cap && cap<ceiling)ceiling=cap;
        int base=value;
        for(int j=0;j<r;j++){
            int v=pairs->link[b->order[j]];
            if(v>price[j]){value+=v-price[j];price[j]=v;}
        }
        if(q->depth<0){
            printf("LINKROOM41 prior=%d gain=%d remaining=%d price=",ceiling-base,value-base,ceiling-value);
            for(int j=0;j<r;j++)printf("%s%d",j?",":"",price[j]);
            putchar('\n');
        }
        if(value>ceiling){
            if(base>ceiling)return -1;
            ++pairs->link_cut[d];pairs->link_short[d]+=small;
            if(q->depth<0)c41_row("LINKCUT41",b,d,s,i,r,ring);
            return 1;
        }
        ++pairs->link_live[d];
        if(q->depth<0)c41_row("PRECOLOUR41",b,d,s,i,r,ring);
        base=value;
        int check=0;
        for(int j=0;j<r;j++){
            /* Reproduce the old 6,272 inputs with the prior certified
               floors. A stronger certificate implies the old price. */
            int m=b->order[j],v=m==11?569172:m==13?662264:0;
            if(v>pairs->colour[m])return -1;
            if(v>price[j]){value+=v-price[j];price[j]=v;}
            check+=price[j];
        }
        if(check!=value || base>ceiling)return -1;
        if(q->depth<0){
            printf("COLOURROOM41 prior=%d gain=%d remaining=%d price=",ceiling-base,value-base,ceiling-value);
            for(int j=0;j<r;j++)printf("%s%d",j?",":"",price[j]);
            putchar('\n');
        }
        if(value>ceiling){
            ++pairs->colour_cut[d];pairs->colour_short[d]+=small;
            if(q->depth<0)c41_row("COLOURCUT41",b,d,s,i,r,ring);
            return 1;
        }
        if(q->depth<0)c41_row("PRELIFT41",b,d,s,i,r,ring);
        base=value;
        int total=0;
        for(int j=0;j<r;j++){
            /* Recover the 6,218 parent identifiers by weakening each
               complete matching table to its earlier integer floor. */
            int m=b->order[j],v=m==11?569825:m==13?662264:m==15?754441:0;
            if(v>pairs->colour[m])return -1;
            if(v>price[j]){value+=v-price[j];price[j]=v;}
            total+=price[j];
        }
        if(total!=value || base>ceiling)return -1;
        if(q->depth<0){
            printf("LIFTROOM41 prior=%d gain=%d remaining=%d price=",ceiling-base,value-base,ceiling-value);
            for(int j=0;j<r;j++)printf("%s%d",j?",":"",price[j]);
            putchar('\n');
        }
        if(value>ceiling){
            ++pairs->lift_cut[d];pairs->lift_short[d]+=small;
            if(q->depth<0)c41_row("LIFTCUT41",b,d,s,i,r,ring);
            return 1;
        }
        ++pairs->live[d];
        if(q->depth<0)c41_row("PREDEGREE41",b,d,s,i,r,ring);
        base=value;
        total=0;
        for(int j=0;j<r;j++){
            int m=b->order[j],k=ring[j],p=(m-k)/2;
            int v=pairs->colour[m];
            /* The five order-11 ear classes and the clean six-edge
               estimate are documented in D5PlacementPrices.md. */
            if(m==11 && k==9)v=(int)d5f_mx(v,579200);
            if(k>=9 && p>=2 && p<=3)v=(int)d5f_mx(v,pairs->arc_price.six[p][k]);
            if(v>price[j]){value+=v-price[j];price[j]=v;}
            total+=price[j];
        }
        if(total!=value || base>ceiling)return -1;
        if(q->depth<0){
            printf("DEGREEROOM41 prior=%d gain=%d remaining=%d price=",ceiling-base,value-base,ceiling-value);
            for(int j=0;j<r;j++)printf("%s%d",j?",":"",price[j]);
            putchar('\n');
        }
        if(value>base)++pairs->stronger[d];
        if(value>ceiling){
            int excess=value-ceiling;
            if(!pairs->degree_cut[d] || excess<pairs->least_excess[d])pairs->least_excess[d]=excess;
            if(excess>pairs->max_excess[d])pairs->max_excess[d]=excess;
            ++pairs->degree_cut[d];pairs->degree_short[d]+=small;
            if(q->depth<0)c41_row("DEGREECUT41",b,d,s,i,r,ring);
            return 1;
        }
        ++pairs->remaining[d];
        if(q->depth<0)c41_row("PREJOINT41",b,d,s,i,r,ring);
        base=value;total=0;
        for(int j=0;j<r;j++){
            int m=b->order[j],v=pairs->high[m];
            if(v>price[j]){value+=v-price[j];price[j]=v;}
            total+=price[j];
        }
        if(total!=value || base>ceiling)return -1;
        if(q->depth<0){
            printf("JOINTROOM41 prior=%d gain=%d remaining=%d price=",ceiling-base,value-base,ceiling-value);
            for(int j=0;j<r;j++)printf("%s%d",j?",":"",price[j]);
            putchar('\n');
        }
        if(value>base)++pairs->raised[d];
        if(value>ceiling){
            ++pairs->removed[d];pairs->removed_short[d]+=small;
            if(q->depth<0)c41_row("JOINTCUT41",b,d,s,i,r,ring);
            return 1;
        }
        ++pairs->passed[d];
        if(q->depth<0)c41_row("PRELINKED41",b,d,s,i,r,ring);
        int need=c41_need(pairs,b,r,ring,price,ceiling-value,d,small,q->depth<0,0)-1;
        if(need<0 || need>3)return -1;
        /* Each component supplies exactly one witness for the original
           signed F. Their cross terms are all nonpositive after shifting.
           Optimize within a slot before combining simultaneous gains. */
        base=value;total=0;
        int changed=0,largest=0;
        for(int j=0;j<r;j++){
            int v=pairs->linked[b->order[j]];
            if(v>price[j]){
                int u=v-price[j];
                if(u>largest)largest=u;
                value+=u;price[j]=v;++changed;
            }
            total+=price[j];
        }
        if(total!=value || base>ceiling)return -1;
        if(q->depth<0){
            printf("LINKEDROOM41 prior=%d gain=%d remaining=%d price=",ceiling-base,value-base,ceiling-value);
            for(int j=0;j<r;j++)printf("%s%d",j?",":"",price[j]);
            printf(" changed=%d largest=%d minimum=%d\n",changed,largest,need);
        }
        if(value>ceiling){
            ++pairs->joint_cut[d][need];
            pairs->joint_gain[d]+=base+largest<=ceiling;
            if(q->depth<0)c41_row("LINKEDCUT41",b,d,s,i,r,ring);
            return 1;
        }
        ++pairs->final_rows[d];
        if(c41_need(pairs,b,r,ring,price,ceiling-value,d,small,q->depth<0,1)<=need)return -1;
        if(d==1 && !c41_order_limit(pairs,b,r,i,price,ceiling,q->depth<0))return -1;
        if(!md_row(&pairs->depth,b,s,i,r,price,d,cap,q->depth<0) ||
           !md_attach(&pairs->depth,b,q,box,s,i,r,price,cap))return -1;
        De41 *de=&pairs->depth.deep;
        de->s=s;de->i=i;de->r=r;
        for(int j=0;j<r;j++){de->m[j]=b->order[j];de->k[j]=ring[j];}
        int refined=0,max_edges=de41_ceiling(de,box,&refined);
        if(max_edges<0 || d>3)return -1;
        if(!de->lowest[d] || de->lowest[d]>max_edges)de->lowest[d]=max_edges;
        for(int k=31;k<=36;k++)de->cuts[d][k-31]+=max_edges<k;
        CpGraph contact;
        int room=de41_room(de,box,max_edges,&contact);
        if(room<0)return -1;
        int drop=!room || (i==s && i>de41_antipodes(DE41_FLOOR,DE41_BAND));
        if(whole){
            if(!drop || max_edges!=i+ring[0])return -1;
            ++de->pure[d];
        }
        if(q->depth<0)
            printf("DEEPBOUND41 d=%d parent=%d ceiling=%d min_contact=%d forced_pairs=%d pure=%d cut=%d\n",
                   d,pairs->final_rows[d],max_edges,room?room:de41_contacts(max_edges,s==i?i:0),s==i?i:0,whole,drop);
        if(drop){
            if(q->depth<0)c41_row("DEEPCUT41",b,d,s,i,r,ring);
            return 1;
        }
        ++de->left[d];
        int min_c=room;
        de->contact[d][0]+=min_c>=161;
        de->contact[d][1]+=min_c>=165;
        de->contact[d][2]+=min_c>=175;
        de->contact[d][3]+=min_c>=190;
        if(i==s && i>de->pmax[d])de->pmax[d]=i;
        if(refined>max_edges || refined<0)return -1;
        int saving=max_edges-refined;
        de->sharper[d]+=saving>0;
        de->saved[d]+=saving;
        if(saving>de->gain[d])de->gain[d]=saving;
        int prior=room;
        room=de41_contacts(refined,contact.outer);
        if(room<prior)return -1;
        int lost=refined<DE41_FLOOR || refined<contact.outer+DE41_BAND;
        if(q->depth<0){
            c41_row("PRECONTACT41",b,d,s,i,r,ring);
            printf("DETOUR41 old=%d ceiling=%d saving=%d old_need=%d need=%d cut=%d\n",
                   max_edges,refined,saving,prior,room,lost);
        }
        if(lost){
            ++de->lost[d];
            if(q->depth<0)c41_row("DETOURCUT41",b,d,s,i,r,ring);
            return 1;
        }
        de->raises[d]+=room>prior;
        int excess=cp_minimum(&pairs->star_price,de,price,b->a->cycle[1],ceiling,0);
        int hubs=cp_minimum(&pairs->star_price,de,price,b->a->cycle[1],ceiling,1);
        if(excess<0 || hubs<0 || hubs>41)return -1;
        /* Independent test of the zero-high-degree face. Check the
           price scale here as the placement ledger is reset per stage. */
        int sub=0;
        if(pairs->star_price.row[2]!=49726 || pairs->star_price.row[3]!=49500)return -1;
        for(int j=0;j<r;j++){
            int m=b->order[j];
            sub+=(int)d5f_mx(price[j],m*(m==5?49726:49500));
        }
        if((hubs==0)!=(sub<=ceiling))return -1;
        /* The s matched cut vertices have at least s outgoing edges
           and degree sum at least 2s-i in the maximum-antipode code. */
        int graph=41-i+(s-i+1)/2;
        for(int j=0;j<r;j++)graph+=ring[j] && ring[j]<b->order[j];
        de->min_edges=(int)d5f_mx(DE41_FLOOR,41-i+(s-i+1)/2+excess);
        de->min_high=hubs;
        if(de->min_edges<graph)return -1;
        int no=refined<de->min_edges || de->top_high<hubs;
        if(q->depth<0)
            printf("DEGREEPLAN41 graph=%d internal_extra=%d floor=%d high=%d available=%d cut=%d\n",
                   graph,excess,de->min_edges,hubs,de->top_high,no);
        if(no){
            ++de->forced_cut[d];
            if(q->depth<0)c41_row("DEGREEPLANCUT41",b,d,s,i,r,ring);
            return 1;
        }
        ++de->hub[d][hubs];
        if(!de->edge_floor[d] || de->edge_floor[d]>de->min_edges)de->edge_floor[d]=de->min_edges;
        de->raised[d]+=de->min_edges>d5f_mx(graph,DE41_FLOOR);
        CpLimit bound=cp_capacity(&contact,room);
        if(bound.upper>contact.raw || bound.upper>348)return -1;
        if(q->depth<0){
            printf("CAPACITY41 raw=%d stars=%d paired=%d ceiling=%d required=%d reason=%d\n",
                   contact.raw,bound.stars,bound.partners,bound.upper,room,bound.reason);
        }
        if(bound.reason){
            if(q->depth<0)c41_row("CONTACTCUT41",b,d,s,i,r,ring);
            return 1;
        }
        int gap=bound.upper-room;
        if(!de->capacity[d] || de->closest[d]>gap)de->closest[d]=gap;
        if(!de->capacity[d] || de->least[d]>bound.upper)de->least[d]=bound.upper;
        ++de->capacity[d];
        de->tightened[d]+=bound.upper<contact.raw;
        if(q->depth<0){
            c41_row("LIVE41",b,d,s,i,r,ring);
#ifdef CNC_D5_QUARTET_ROWS
            if(!qs_row(de,box,d,refined,room,price,ceiling))return -1;
#endif
            printf("BLOCKS41 d=%d index=%d short9=%d isolated=%u attach=%d compatible=%d\n",
                d,pairs->final_rows[d],small,i==s?c41_detached(b,r,ring):detached,edges,compatible);
        }
    }
    if(d==3){
        if(i>17)return -1;
        for(int u=0;u<r;u++)if(ring[u]==b->order[u])
            for(int v=u+1;v<r;v++)if(ring[v]==b->order[v])
                for(int p=i==s?i:0;p<=i;p++)
                    pairs->seen[p][ring[u]/2][ring[v]/2]=1;
    }
    return 0;
}

static int c41_cycle_tables(N43Core *aux){
    int z[42]={0};D5fPair3Ctx ctx={0};
    if(!d5p3_init(&ctx,z))return 0;
    int ok=1;
    for(int k=0;k<D5M_COUNT && ok;k++)
        ok=d5m_cycles(&ctx,k,g_kernel[k],&aux->star[k]);
    d5p3_free(&ctx);
    return ok;
}

/* Independently recover the number of order profiles from the
   coefficient of the generating product on nonsingleton orders. */
static int c41_counts(const C41 *c){
    int lists[42][9]={{0}},total=0;
    lists[0][0]=1;
    for(int n=5;n<=41;n+=2)for(int j=n;j<=41;j++)
        for(int r=1;r<=8;r++)lists[j][r]+=lists[j-n][r-1];
    for(int d=1;d<=41;d+=2){
        int all=0,canonical=0;
        for(int s=0;2*s+d<=41;s++)for(int r=0;r<=8;r++){
            int i=d+s-r;
            if(i<0 || s+i>41)continue;
            int z=lists[41-s-i][r];
            all+=z;
            if(i<=s)canonical+=z;
        }
        if(all!=c->seen[d] || canonical!=c->canon[d] ||
           (d>3 && c->left[d]) || (d>5 && c->raw[d]))return 0;
        total+=all;
    }
    if(c->improved==3)
        return total==2238 && c->canon[3]==273 && c->left[1]==300 && c->left[3]==146 &&
               c->raw[1]==302 && c->raw[3]==206 && c->raw[5]==9 &&
               c->high[3]==6 && c->smax[3]==6 && c->largest[3]==31 &&
               c->short9[1]==300 && c->short9[3]==23;
    if(c->improved==4)
        return total==2238 && c->canon[3]==273 && c->left[1]==300 && c->left[3]==143 &&
               c->raw[1]==302 && c->raw[3]==203 && c->raw[5]==4 &&
               c->high[3]==6 && c->smax[3]==6 && c->largest[3]==31 &&
               c->short9[1]==300 && c->short9[3]==18;
    return total==2238 && c->canon[3]==273 && c->left[1]==300 &&
        c->left[3]==(c->improved==2?151:c->improved?164:187) && c->short9[3]==46 &&
        c->raw[3]==(c->improved==2?211:c->improved?226:255) &&
        c->high[3]==(c->improved==2?6:7) && c->smax[3]==c->high[3] &&
        c->raw[5]==(c->improved==2?10:c->improved?12:13);
}
/* At deficiency one on 43 points a cut of t has t+1 roots.
   At deficiency three on 41 points a cut of t-2 has the same
   roots and the same 42-2t increments. */
static int c41_block_counts(const N43Core *a,int nine){
    for(int t=0;t<=21;t++){
        unsigned mask=0;
        for(int h=0;2*t+8*h<=42;h++){
            int n=43-2*t-8*h;
            if(a->small[0][n]>=INT32_MAX/2)continue;
            int floor=t*TC_UNIT+h*(nine-TC_UNIT)+a->small[0][n];
            if(floor<=2118412)mask|=1u<<h;
            printf("ROOT43 s=%d nines=%d rest=%d lower=%d\n",t,h,n,floor);
            if(t>=2 && t<=8)
                printf("ROOT41 s=%d nines=%d rest=%d lower=%d\n",t-2,h,n,floor);
        }
        unsigned want=0;
        if(t==0 || t==1)want=(1u<<2)|(1u<<3)|(1u<<4);
        if(t==1)want|=1u<<5;
        if(t==2 || t==3)want=(1u<<3)|(1u<<4);
        if(t==5)want=1u<<4;
        if(mask!=want)return 0;
    }
    return 1;
}
extern int cnc_d5_twelve_table(int *,int);
static int c41_run(int placements){
    if(!de41_controls())return 1;
    puts("TRANSFER41 conditional on the local bounds in D5Gram43.md, D5Switch41.md, D5NearPerfect43.md, D5PathReduction.md, D5OneCycle.md, D5NineLines.md, D5RingArcs.md, D5RingWindows.md and D5PlacementPrices.md");
    TcTable t={0};
    if(!tc_controls() || !tc_init(&t,2) || !c41_triples(&t,0))return 1;
    GyLedger a={0};UtTables u={0};N43Core aux={0};
    if(!line_bound() || !g_ring_init() || !n43_blocks(&aux,NULL))return 1;
    for(int k=0;k<D5M_COUNT;k++){
        u.budget[k]=aux.star[k].budget=g_budget[k];
        for(int j=1;j<=5;j++)aux.star[k].star[j]=d5m_cap(k,j);
    }
    if(!c41_cycle_tables(&aux) || !gy_replay(&a,aux.star,&u,0)||a.budget[1]!=2118412)return 1;
    a.cycle[1][5]=N43_FIVE*100;
    a.cycle[1][7]=N43_SEVEN*100;
    a.cycle[1][9]=490000;
    a.cycle[1][11]=N43_CLIP11*100;
    for(int m=13;m<=41;m+=2)
        a.cycle[1][m]=(int)d5f_mx(a.cycle[1][m],TC_UNIT+48900*(m-1));
    if(!c41_near_cycles(&a) || !gl_lift(&a))return 1;
    for(int m=7;m<=29;m+=2)
        a.divided[1][m][1]=(int)d5f_mx(a.divided[1][m][1],t.cap[0][m]);
    C41Pairs pairs={0};
    int bounds[44]={0},extended[44]={0},cross[44][3]={{0}};
    if(!cnc_d5_component3_table(bounds,extended,cross,0) || bounds[13]<649687 || bounds[15]<749139)return 1;
    unsigned long long path_nodes=0;
    if(!p5_mass() || oc_pentagons()!=0)return 1;
    if(!gm_axis_controls() || !c41_switch_check() || TC_UNIT!=100000 || d5m_cap(1,2)!=101100 ||
       !d5m_star(g_kernel[1],2,101100,0,&path_nodes))return 1;
    for(int stage=0;stage<=4;stage++){
        const int nine=stage==4?C41_NINE:stage==3?477000:N43_NINE*100;
        if(stage==4){
            for(int m=11;m<=41;m++)if(extended[m])bounds[m]=extended[m];
            if(!c41_cross(cross,a.limit[1]))return 1;
        }
        if(stage>=3){
            if(!n43_compose(aux.small[1],NULL,5,nine) || (stage==4 && !c41_block_counts(&aux,nine)))return 1;
            a.divided[1][9][1]=(int)d5f_mx(a.divided[1][9][1],nine);
            t.cap[0][9]=(int)d5f_mx(t.cap[0][9],nine);
            if(a.limit[1][9]>a.budget[1]-nine)a.limit[1][9]=a.budget[1]-nine;
        }
        if(stage){
            /* Recover the previous screen by weakening the new
               certificates to the earlier published contributions. */
            for(int m=5;m<=41;m++)if(bounds[m]){
                if(stage==1 && m==11)continue;
                int value=stage==1 && m==13?649687:
                          stage==1 && m==15?749139:bounds[m];
                if(m<=33)t.cap[0][m]=(int)d5f_mx(t.cap[0][m],value);
                if(m%2)a.divided[1][m][1]=(int)d5f_mx(a.divided[1][m][1],value);
                int v=a.budget[1]-value;
                if(v<a.limit[1][m])a.limit[1][m]=v;
            }
            if(stage==2 && (!c41_triples(&t,1) || !c41_separated(&a,&t)))return 1;
        }
        C41 c={0};c.proof=&aux;c.improved=stage;
        GbTable b={0};b.a=&a;b.context=&c;b.visit=c41_visit;
        if(!gb_walk(&b))return 1;
        for(int d=1;d<=41;d+=2)if(c.seen[d])
            printf("%s d=%d before=%d raw=%d canonical=%d left=%d max_i=%d max_s=%d largest=%d short9=%d\n",
                stage==4?"COUNT41":stage==3?"SWITCHCOUNT41":stage==2?"ANCHORCOUNT41":stage?"PRECOUNT41":"INITIAL41",d,c.seen[d],c.raw[d],c.canon[d],
                c.left[d],c.high[d],c.smax[d],c.largest[d],c.short9[d]);
        if(!c41_counts(&c))return 1;
        if(placements==2 || (stage==4 && placements==1)){
            memset(&pairs,0,sizeof pairs);pairs.improved=stage;
            if(stage==4 && !cp_prices(&pairs.star_price))return 1;
            if(stage==4 && (!cnc_d5_link_table(pairs.link,0) || !cnc_d5_joint_colours(pairs.colour,pairs.linked,0) ||
                            !cnc_d5_twelve_table(pairs.high,0) ||
                            !ar_proof(&pairs.arc_price) ||
                            !md_prepare(&pairs.depth,&a,bounds) || !md_controls(&pairs.depth) ||
                             !pc_prepare(&pairs.depth.counts,pairs.depth.price,pairs.colour,a.budget[1],
                                         pairs.depth.floor,pairs.depth.cost) ||
                             !pc_controls(&pairs.depth.counts)))return 1;
            if(stage>=2 && !c41_marks(&pairs,&aux,nine))return 1;
            printf("COVER41 improved=%d analytic_only=%d\n",stage,placements==2);
            if(gs_apply(placements==2?-1:6,&a,&pairs,c41_screen)!=3)return 1;
            if(stage==3){
                if(pairs.open[1]!=2779 || pairs.restricted[1]!=1792 ||
                   pairs.shorter[1]!=15 || pairs.tie[1]!=1 || pairs.forced[1]!=14 ||
                   pairs.detached[1][0]!=1471 || pairs.detached[1][1]!=1132 ||
                   pairs.detached[1][2]!=0 || pairs.detached[1][3]!=0 || pairs.entries[1]!=95423 ||
                   pairs.open[3]!=5355 || pairs.restricted[3]!=165 ||
                   pairs.shorter[3]!=92 || pairs.tie[3]!=190 || pairs.forced[3]!=21 ||
                   pairs.detached[3][0]!=648 || pairs.detached[3][1]!=472 ||
                   pairs.detached[3][2]!=391 || pairs.detached[3][3]!=265 || pairs.entries[3]!=45033 ||
                   pairs.open[5] || pairs.open[7])return 1;
                continue;
            }
            if(stage==4){
                for(int d=1;d<=3;d+=2)
                    printf("SWITCH41 d=%d shorter=%d tie=%d forced7=%d open=%d short9=%d\n",
                           d,pairs.shorter[d],pairs.tie[d],pairs.forced[d],pairs.open[d],pairs.restricted[d]);
                for(int d=1;d<=3;d+=2)
                    printf("ISOLATION41 d=%d zero=%d one=%d two=%d three=%d entries=%d\n",d,
                           pairs.detached[d][0],pairs.detached[d][1],
                           pairs.detached[d][2],pairs.detached[d][3],pairs.entries[d]);
                for(int d=1;d<=3;d+=2)
                    printf("PATH41 d=%d before=%d removed=%d remaining=%d short9=%d constrained=%d required=%d compatible=%d\n",
                        d,pairs.open[d],pairs.open[d]-pairs.path[d],pairs.path[d],
                        pairs.path_short[d],pairs.constrained[d],pairs.required[d],pairs.compatible[d]);
                if(pairs.path[1]!=2779 || pairs.path_short[1]!=1792 ||
                   pairs.constrained[1]!=2774 || pairs.required[1]!=12896 ||
                   pairs.compatible[1]!=56414 || pairs.path[3]!=4474 || pairs.path_short[3]!=122 ||
                   pairs.constrained[3]!=4474 || pairs.required[3]!=12723 ||
                   pairs.compatible[3]!=119682)return 1;
                for(int d=1;d<=3;d+=2)
                    printf("FRAME41 d=%d before=%d removed=%d remaining=%d short9=%d\n",
                        d,pairs.path[d],pairs.frame_cut[d],pairs.path[d]-pairs.frame_cut[d],
                        pairs.path_short[d]-pairs.frame_short[d]);
                for(int d=1;d<=3;d+=2){
                    int pre=pairs.path[d]-pairs.frame_cut[d];
                    printf("NINE41 d=%d before=%d removed=%d remaining=%d short9=%d\n",
                        d,pre,pairs.nine_cut[d],pre-pairs.nine_cut[d],
                        pairs.path_short[d]-pairs.frame_short[d]-pairs.nine_short[d]);
                }
                for(int d=1;d<=3;d+=2){
                    int pre=pairs.path[d]-pairs.frame_cut[d]-pairs.nine_cut[d];
                    printf("ARC41 d=%d before=%d removed=%d remaining=%d short9=%d\n",
                        d,pre,pairs.arc_cut[d],pre-pairs.arc_cut[d],
                        pairs.path_short[d]-pairs.frame_short[d]-pairs.nine_short[d]-pairs.arc_short[d]);
                    int live=pre-pairs.arc_cut[d];
                    printf("WINDOW41 d=%d before=%d removed=%d remaining=%d short9=%d max_three=%d\n",
                        d,live,pairs.window_cut[d],live-pairs.window_cut[d],
                        pairs.path_short[d]-pairs.frame_short[d]-pairs.nine_short[d]-
                        pairs.arc_short[d]-pairs.window_short[d],pairs.max_len);
                    int before=live-pairs.window_cut[d];
                    printf("LINK41 d=%d before=%d removed=%d remaining=%d short9=%d\n",
                        d,before,pairs.link_cut[d],pairs.link_live[d],pairs.path_short[d]-
                        pairs.frame_short[d]-pairs.nine_short[d]-pairs.arc_short[d]-
                        pairs.window_short[d]-pairs.link_short[d]);
                    if(before!=(d==1?2773:3979) || pairs.link_cut[d]!=(d==1?0:92) ||
                       before!=pairs.link_live[d]+pairs.link_cut[d])return 1;
                    int prior=pairs.link_live[d]-pairs.colour_cut[d];
                    int short9=pairs.path_short[d]-pairs.frame_short[d]-pairs.nine_short[d]-
                        pairs.arc_short[d]-pairs.window_short[d]-pairs.link_short[d]-pairs.colour_short[d];
                    printf("COLOUR41 d=%d before=%d removed=%d remaining=%d short9=%d\n",
                        d,pairs.link_live[d],pairs.colour_cut[d],prior,short9);
                    printf("LIFT41 d=%d before=%d removed=%d remaining=%d short9=%d\n",
                        d,prior,pairs.lift_cut[d],pairs.live[d],short9-pairs.lift_short[d]);
                    printf("DEGREE41 d=%d before=%d removed=%d remaining=%d short9=%d\n",
                        d,pairs.live[d],pairs.degree_cut[d],pairs.remaining[d],
                        short9-pairs.lift_short[d]-pairs.degree_short[d]);
                    printf("EXCESS41 d=%d improved=%d min=%d max=%d\n",
                        d,pairs.stronger[d],pairs.least_excess[d],pairs.max_excess[d]);
                    if(pairs.stronger[d]<pairs.degree_cut[d] || pairs.stronger[d]>pairs.live[d] ||
                       pairs.least_excess[d]>pairs.max_excess[d] ||
                       (pairs.least_excess[d]>0)!=(pairs.degree_cut[d]>0))return 1;
                    if(pairs.live[d]!=(d==1?2773:3445) ||
                       pairs.live[d]!=pairs.degree_cut[d]+pairs.remaining[d])return 1;
                    printf("JOINT41 d=%d before=%d improved=%d removed=%d remaining=%d short9=%d\n",
                        d,pairs.remaining[d],pairs.raised[d],pairs.removed[d],pairs.passed[d],
                        short9-pairs.lift_short[d]-pairs.degree_short[d]-pairs.removed_short[d]);
                    const int *need=pairs.need[d];
                    printf("BLOCKTOTAL41 d=%d zero=%d one=%d two=%d three=%d named=%d\n",
                        d,need[0],need[1],need[2],need[3],pairs.named[d]);
                    if(need[0]+need[1]+need[2]+need[3]!=pairs.passed[d] ||
                       pairs.named[d]>pairs.passed[d]-need[0])return 1;
                    const int *cut=pairs.joint_cut[d],*now=pairs.final_need[d];
                    int removed=cut[0]+cut[1]+cut[2]+cut[3],rest=pairs.final_rows[d];
                    if(pairs.passed[d]!=(d==1?2773:3389) || need[2]+need[3]!=(d==1?0:1598) ||
                       removed+rest!=pairs.passed[d] || now[0]+now[1]+now[2]+now[3]!=rest ||
                       pairs.joint_gain[d]>removed || pairs.final_named[d]>rest-now[0])return 1;
                    for(int j=0;j<=3;j++)if(cut[j]>need[j])return 1;
                    printf("LINKED41 d=%d before=%d removed=%d joint_only=%d remaining=%d cuts=%d,%d,%d,%d\n",
                        d,pairs.passed[d],removed,pairs.joint_gain[d],rest,cut[0],cut[1],cut[2],cut[3]);
                    printf("FINALBLOCK41 d=%d zero=%d one=%d two=%d three=%d named=%d\n",
                        d,now[0],now[1],now[2],now[3],pairs.final_named[d]);
                    if(pairs.remaining[d]!=(d==1?2773:3407) ||
                       pairs.remaining[d]!=pairs.passed[d]+pairs.removed[d] ||
                       pairs.raised[d]<pairs.removed[d] || pairs.raised[d]>pairs.remaining[d])return 1;
                    if(prior!=pairs.lift_cut[d]+pairs.live[d] ||
                       pairs.lift_cut[d]!=(d==1?0:54) || pairs.colour_cut[d]!=(d==1?0:388))return 1;
                }
                for(int d=1;d<=3;d+=2)
                    printf("ARCBOX41 d=%d placements=%d zones=%d edges=%d triples=%d tightened=%d\n",
                        d,pairs.windows[d],pairs.zones[d],pairs.lines[d],pairs.walks[d],pairs.narrow[d]);
                if(pairs.arc_cut[1] || pairs.arc_short[1] || pairs.arc_cut[3]!=389 ||
                   pairs.arc_short[3] || pairs.longest!=4)return 1;
                printf("ORDERCEILING41 rows=%d least=%d mixed=%d whole=%d\n",
                       pairs.order_rows,pairs.order_gap,pairs.order_mixed,pairs.whole_order);
                if(pairs.order_rows!=2755 || pairs.whole_order!=18 || pairs.order_gap<=0)return 1;
                const De41 *de=&pairs.depth.deep;
                for(int d=1;d<=3;d+=2){
                    const int *z=de->cuts[d];
                    int parent=pairs.final_rows[d],left=de->left[d];
                    printf("DEEP41 d=%d before=%d min_ceiling=%d cuts31to36=%d,%d,%d,%d,%d,%d "
                           "applied=%d pure=%d removed=%d remaining=%d\n",d,parent,de->lowest[d],
                           z[0],z[1],z[2],z[3],z[4],z[5],DE41_FLOOR,de->pure[d],parent-left,left);
                    if(parent!=(d==1?2773:3301) || de->pure[d]!=(d==1?5:0) ||
                       left+z[DE41_FLOOR-31]>parent || de->pure[d]>z[0])return 1;
                    for(int t=1;t<6;t++)if(z[t-1]>z[t] || z[t]>parent)return 1;
                    const int *ct=de->contact[d];
                    if(ct[0]!=left || ct[1]>ct[0] || ct[2]>ct[1] || ct[3]>ct[2])return 1;
                    /* Preserve the pre-filter ID space in both replay modes.
                       Check independent floors even when the active floor is stronger. */
                    const int expected[6]={9,10,11,13,14,15};
                    for(int t=0;t<6;t++)if(z[t]!=(d==1?expected[t]:0))return 1;
                    if(left!=(d==1?2759:3301) || de->lowest[d]!=(d==1?24:53) ||
                       de->pmax[d]!=(d==1?15:5) || ct[1]!=(d==1?136:404) ||
                       ct[2]!=(d==1?77:55) || ct[3]!=(d==1?24:0))return 1;
                    printf("CONTACT41 d=%d subjects=%d ge161=%d ge165=%d ge175=%d ge190=%d max_tight_i=%d\n",
                           d,left,ct[0],ct[1],ct[2],ct[3],de->pmax[d]);
                }
                printf("DEEPTOTAL41 parent=%d open=%d rejected_boxes=%d\n",
                       pairs.final_rows[1]+pairs.final_rows[3],de->left[1]+de->left[3],de->box_cuts);
                for(int d=1;d<=3;d+=2){
                    printf("DETOURTOTAL41 d=%d parent=%d improved=%d saving=%d max_saving=%d raised=%d removed=%d\n",
                           d,de->left[d],de->sharper[d],de->saved[d],de->gain[d],de->raises[d],de->lost[d]);
                    int sum=0;
                    printf("DEGREETOTAL41 d=%d min_edges=%d raised=%d removed=%d high=",d,
                           de->edge_floor[d],de->raised[d],de->forced_cut[d]);
                    for(int h=0;h<=41;h++)if(de->hub[d][h]){
                        printf("%s%d=%d",sum?",":"",h,de->hub[d][h]);sum+=de->hub[d][h];
                    }
                    putchar('\n');
                    if(sum+de->forced_cut[d]+de->lost[d]!=de->left[d])return 1;
                    printf("CAPTOTAL41 d=%d parent=%d tightened=%d min_upper=%d min_gap=%d remaining=%d\n",
                           d,sum,de->tightened[d],de->least[d],de->closest[d],de->capacity[d]);
                    if(de->capacity[d]>sum || de->tightened[d]>de->capacity[d])return 1;
                    if(de->sharper[d]!=(d==1?1179:2676) || de->saved[d]!=(d==1?9933:16117) ||
                       de->gain[d]!=(d==1?64:30) || de->raises[d]!=(d==1?105:859) ||
                       de->lost[d]!=(d==1?1:0))return 1;
                }
                printf("CAPBOX41 detour_cuts=%d degree_cuts=%d tested=%d excluded=%d\n",
                       de->detour_boxes,de->extra_cuts,de->contact_boxes,de->capacity_cuts);
                md_report(&pairs.depth);
                if(pairs.max_len!=33 || pairs.window_cut[3]<90)return 1;
                if(pairs.windows[1]!=738 || pairs.zones[1]!=738 ||
                   pairs.lines[1]!=539 || pairs.walks[1]!=451 || pairs.narrow[1]!=9959 ||
                   pairs.windows[3]!=2016 || pairs.zones[3]!=2616 ||
                   pairs.lines[3] || pairs.walks[3] || pairs.narrow[3]!=17616)return 1;
                if(pairs.nine_cut[1]!=4 || pairs.nine_short[1]!=4 ||
                   pairs.nine_cut[3] || pairs.nine_short[3])return 1;
                printf("MARKED41 at_least7=%d at_least9=%d\n",pairs.mark7,pairs.mark9);
                if(pairs.mark7!=2099 || pairs.mark9!=1572)return 1;
                if(pairs.frame_cut[1]!=2 || pairs.frame_short[1]!=2 ||
                   pairs.frame_cut[3] || pairs.frame_short[3])return 1;
                if(pairs.isolated7[1] || pairs.isolated7[3])return 1;
                if(pairs.open[1]!=2779 || pairs.restricted[1]!=1792 ||
                   pairs.shorter[1]!=15 || pairs.tie[1]!=1 || pairs.forced[1]!=14 ||
                   pairs.detached[1][0]!=1471 || pairs.detached[1][1]!=1132 ||
                   pairs.detached[1][2]!=0 || pairs.detached[1][3]!=0 || pairs.entries[1]!=95423 ||
                   pairs.open[3]!=5078 || pairs.restricted[3]!=122 ||
                   pairs.shorter[3]!=88 || pairs.tie[3]!=183 || pairs.forced[3]!=21 ||
                   pairs.detached[3][0]!=593 || pairs.detached[3][1]!=429 ||
                   pairs.detached[3][2]!=368 || pairs.detached[3][3]!=203 || pairs.entries[3]!=37767 ||
                   pairs.open[5] || pairs.open[7])return 1;
                continue;
            }
            if(pairs.open[1]!=2795 || pairs.open[3]!=(stage==2?6010:stage?6550:7467) ||
               pairs.open[5] || pairs.open[7])return 1;
            if(stage==2){
                printf("BLOCKCOVER41 d1=%d d3=%d\n",pairs.restricted[1],pairs.restricted[3]);
                if(pairs.restricted[1]!=1800 || pairs.restricted[3]!=370)return 1;
            }
        }
    }
    /* The signed profile calculation admits arbitrary internal edges
       on the remaining hub vertices. Use even core energies as well. */
    for(int m=12;m<=28;m+=2)
        a.divided[1][m][1]=(int)d5f_mx(a.divided[1][m][1],t.cap[0][m]);
    if(!c41_isolated(&a,aux.star,placements?&pairs:NULL))return 1;
    puts("RESULT41 full_replay=0 status=OPEN");
    return fflush(stdout)||ferror(stdout)?1:3;
}

#include "d5_signed_transfer.h"

/* These floors require all marked counts, or every possible shortest
   nice cycle, for the indicated order. No fixed-energy result for orders
   nineteen and above is imported here. */
static int c43_supply(int m){
    /* G-S has factor-critical components. The eleven-point incidence
       proof applies here before any mark is needed. */
    if(m<7 || m>17 || !(m&1))return 0;
    D5QSRow row={0};
    row.r=1;row.m[0]=m;
    if(m==7||m==9){
        int price=m*TC_UNIT;
        for(int k=5;k<=m;k+=2){
            int b=d5q_ring_price(m,k,signedEnergy(m,k),2);
            if(b<price)price=b;
        }
        return price;
    }
    return d5q_ring_price(m,0,d5q_component(&row,D5_PRICE_LINK,0),2);
}

/* Let M be the number of points selected by a component mask and
   spend p singleton lines in the signed group, both signs of each.
   Keep any h of the M+2p points. The remaining price V-p*TC_UNIT
   is strictly less than L/10. Round before comparison
   and reuse tc_refine's existing subset sums for all seven bounds. */
static int c43_exterior(int limits[22][44]){
    for(int i=0;i<=21;i++)for(int m=5;m<=43;m++){
        int best=0;
        for(int h=15;h<=27;h+=2){
            int p=h>m?(h-m+1)/2:0;
            if(p>i)continue;
            int limit=d5q_outside(h,2);
            if(!limit||m+2*p<h||(p&&m+2*p-2>=h))return 0;
            int v=(limit-1)/10;
            if(10*v>=limit||10*(v+1)<limit)return 0;
            v+=p*TC_UNIT;
            if(!best||v<best)best=v;
        }
        limits[i][m]=best;
    }
    return !limits[4][5] && limits[5][5]==1844699 &&
           limits[0][15]==1344699 && limits[0][25]==878366 &&
           limits[0][27]==787714;
}

/* Apply the same nine-point and three-point bounds to the 43-point
   census without changing its reference table or full-replay mode. */
typedef struct {
    TcCensus before,previous,after,signed_groups;
    int small[44],short9[2],pentagons,rings[4];
    int equality[44],canonical[44];
} C43Compare;
/* The exterior of two small components can be completed with
   both signs of each singleton. This argument only needs G-S.
   It invokes the geometric statements, never a maximal-pairs
   assumption on the resulting 41 points. See D5ClippedBlocks43.md. */
static int c43_rings(const GbTable *b,int i,int r){
    if(r<2 || i<0 || b->order[1]>7)return 0;
    int a=b->order[0],m=b->order[1],outside=2*i;
    for(int j=2;j<r;j++)outside+=b->order[j];
    if(a<5 || a>m || !(a&1) || !(m&1))return -1;
    if(outside<41-a-m)return 0;
    if(a==5)return m==5?1:2; /* Twins, or both possible seven marks. */
    /* Two induced heptagons are excluded by the coupled proof.
       If one seven has a nice pentagon use the signed comparison. */
    int seven=c43_supply(7);
    int marked=d5q_ring_price(7,5,signedEnergy(7,5),2);
    if(marked!=397150 || seven!=392040 ||
       10*(marked+seven)<d5q_outside(27,2))return -1;
    return 3;
}
static int c43_filter(void *ptr,const GbTable *b,int s,int i,int r){
    C43Compare *c=(C43Compare *)ptr;
    int rc=tc_refine(&c->before,b,s,i,r);
    if(rc)return rc;
    int old=tc_refine(&c->previous,b,s,i,r);
    if(old<0)return old;
    if(!old){
        printf("WAS43 d=%d s=%d i=%d parts=",i+r-s,s,i);
        for(int j=0;j<r;j++)printf("%s%d",j?",":"",b->order[j]);
        putchar('\n');
    }
    rc=tc_refine(&c->after,b,s,i,r);
    if(rc<0)return rc;
    if(!rc && !s && !i && r==3 && b->order[0]==5 && b->order[1]==5 && b->order[2]==33){
        if(!c->pentagons)return -1;
        ++c->after.cut[1];
        rc=1;
    }
    if(!rc && old)return -1;
    if(!rc){
        printf("PARENT43 d=%d s=%d i=%d parts=",i+r-s,s,i);
        for(int j=0;j<r;j++)printf("%s%d",j?",":"",b->order[j]);
        putchar('\n');
        rc=tc_refine(&c->signed_groups,b,s,i,r);
        if(rc<0)return rc;
    }
    if(!rc){
        int kind=c43_rings(b,i,r);
        if(kind<0)return -1;
        if(kind){
            ++c->rings[kind];
            printf("RINGS43 kind=%d s=%d i=%d outside=%d\n",
                   kind,s,i,41-b->order[0]-b->order[1]);
            rc=1;
        }
    }
    if(!rc){
        int d=i+r-s;
        int small=c->signed_groups.eligible;
        c->short9[d/2]+=small;
        /* Replace the formal 43-point cut size by any smaller
           actual cut size. All comparisons concerned only G-S.
           If the actual code maximizes antipodes also require i<=cut. */
        if(d!=1 || i>s || s>21 || r>2)return -1;
        for(int cut=0;cut<=s;cut++){
            int n=43-s+cut,defect=i+r-cut;
            if(n+defect!=44 || n<22 || n>43)return -1;
            ++c->equality[n];
            if(i<=cut)++c->canonical[n];
        }
        printf("BLOCK43 d=%d s=%d short9=%d\n",d,s,small);
    }
    printf("%s d=%d s=%d i=%d parts=",rc?"REMOVED43":"LIVE43",i+r-s,s,i);
    for(int j=0;j<r;j++)printf("%s%d",j?",":"",b->order[j]);
    putchar('\n');
    return rc;
}
static int c43_run(void){
    TcTable t={0};
    if(!tc_controls() || !tc_init(&t,1) || !tc_static(&t))return 1;
    TcTable u=t;
    int bounds[44]={0},extended[44]={0},cross[44][3]={{0}};
    if(!cnc_d5_component3_table(bounds,extended,cross,0) || t.cap[0][9]!=475000)return 1;
    TcTable previous=t;
    previous.cap[0][9]=477000;
    for(int m=11;m<=33;m+=2)if(previous.cap[0][m]<bounds[m])previous.cap[0][m]=bounds[m];
    for(int m=11;m<=41;m++)if(extended[m])bounds[m]=extended[m];
    if(!c41_cross(cross,u.limit))return 1;
    u.cap[0][9]=C41_NINE;
    for(int m=11;m<=33;m+=2)if(u.cap[0][m]<bounds[m])u.cap[0][m]=bounds[m];
    C43Compare c={0};c.before.table=&t;c.after.table=&u;c.after.small=c.small;
    int small[44]={0};
    if(!n43_compose(small,NULL,5,477000))return 1;
    c.previous.table=&previous;c.previous.small=small;
    c.pentagons=c43_pentagons(cross);
    if(!c.pentagons || !n43_compose(c.small,NULL,5,485000))return 1;
    TcTable v=u;
    for(int m=7;m<=17;m+=2){
        int b=c43_supply(m);
        if(b>v.cap[0][m])v.cap[0][m]=b;
    }
    int limits[22][44]={{0}};
    /* Using an eleven and one line separately now yields strictly
       more than their thirteen-point regrouping, and keeps the line. */
    if(v.cap[0][11]!=580000 || v.cap[0][11]+TC_UNIT<=groupEnergy(13)||!c43_exterior(limits))return 1;
    c.signed_groups.outside=limits;
    c.signed_groups.table=&v;c.signed_groups.small=c.small;
    int rc=n43_replay(0,c43_filter,&c);
    printf("SPLIT43 seen=%d signed=%d exterior=%d small=%d\n",
           c.signed_groups.seen[0],c.signed_groups.cut[0]-c.signed_groups.exterior,c.signed_groups.exterior,c.short9[0]);
    if(rc!=3 || c.before.seen[0]!=261 || c.before.seen[1]!=34 ||
       c.before.cut[0]!=2 || c.before.cut[1]!=9 ||
       c.previous.seen[0]!=259 || c.previous.seen[1]!=25 ||
       c.previous.cut[0]!=48 || c.previous.cut[1]!=15 ||
       c.after.seen[0]!=259 || c.after.seen[1]!=25 ||
       c.after.cut[0]!=51 || c.after.cut[1]!=25 ||
       c.signed_groups.seen[0]!=208 || c.signed_groups.seen[1] ||
       c.signed_groups.cut[0]!=170 || c.signed_groups.cut[1] ||
       c.signed_groups.exterior!=81 ||
       c.short9[0]!=0 || c.short9[1]!=0)return 1;
    if(c.after.cut[1]!=c.after.seen[1] || c.after.cut[0]>=c.after.seen[0])return 1;
    if(c.rings[1]!=2 || c.rings[2]!=1 || c.rings[3]!=1)return 1;
    int rings=c.rings[1]+c.rings[2]+c.rings[3];
    static const int all[6]={2,5,14,23,33,34};
    static const int maximal[6]={0,0,0,0,28,34};
    for(int n=22;n<=43;n++){
        if(c.equality[n]!=(n<38?0:all[n-38]) ||
           c.canonical[n]!=(n<38?0:maximal[n-38]))return 1;
        if(c.equality[n])printf("EQUALITY43 n=%d pairs=%d orders=%d maximal_antipodes=%d\n",
                                n,n-22,c.equality[n],c.canonical[n]);
    }
    printf("GEOMETRY43 ring_cuts=%d nonsingletons_max=2\n",rings);
    puts("MATCH43 assumes_upper43=1 deficiency=1 deep_pairs=21 full_replay=0");
    printf("RESTRICT43 d1=%d d3=%d\n",c.short9[0],c.short9[1]);
    printf("REFINE43 before=284 removed1=%d removed3=%d remain=%d full_replay=0\n",
        c.after.cut[0]+c.signed_groups.cut[0]+rings,c.after.cut[1],
        c.signed_groups.seen[0]-c.signed_groups.cut[0]-rings);
    return fflush(stdout)||ferror(stdout)?1:3;
}
