/* A common Gram cover for every surviving entry, with the pairs
   expanded back to individual points. See D5GramMatchings.md. */
enum { GH_LIMIT=39 };
typedef struct {
    GShape shape;
    int graphs,external,direct,apart,prefix,exact;
} GhChart;
static int gh_tail(GShape s){return 41-(s.weak<0?-s.weak:s.weak);}

static int gh_init(const GhChart *c,D5GBox *b) {
    const int U=D5G_UNIT;
    GShape s=c->shape;
    int end=gh_tail(s);
    if(!d5g_init(b,41,0,1) || (s.size!=1 && s.size!=2) || end<s.size ||
       ((end-s.size)&1) || c->exact<0 || c->prefix<c->exact || 2*c->prefix>end-s.size)return 0;
    if(s.size==2 && c->direct) {
        if(c->apart)b->pair[0].lo=-U;
        else if(!d5g_mark(b,0,1))return 0;
    }
    for(int i=s.size;i<end;++i) {
        for(int j=0;j<s.size;++j)b->pair[d5g_index(i,j)].lo=-U;
        if((i-s.size)&1) {
            if(!d5g_mark(b,i,i-1))return 0;
            D5QRange *e=&b->pair[d5g_index(i,i-1)];
            int k=(i-s.size)/2;
            if(k<c->exact)e->hi=-U;
            else if(k<c->prefix)e->hi=-(int)((int64_t)GM_T*U/GM_UNIT);
            else if(s.weak>=0)e->hi=-(int)((int64_t)TQ_FLOOR*U/1000);
        } else if(i>s.size)b->pair[d5g_index(i,i-1)].lo=-U;
    }
    for(int i=end+1;i<41;++i)if(!d5g_mark(b,i-1,i))return 0;
    if(s.weak<0 && !d5g_mark(b,40,end))return 0;
    if(s.weak>0 && (!d5g_mark(b,0,end) || !d5g_mark(b,1,40)))return 0;
    return 1;
}

/* Place exact antipodes first, followed by the even-order paths.
   Reordering entire paths leaves all cross constraints of a chart
   valid. The endpoint test below checks attachment to either pole. */
static int gh_add(GhChart *charts,const GFamily *f) {
    D5GBox orig={0};
    if(!g_from_family(&orig,f) || orig.n+orig.p!=41)return 0;
    int order[41]={0,1},cursor=f->hub,src=f->hub,tail=-1,odd=0,largest[3]={0};
    for(int i=0;i<f->p;++i){order[cursor++]=orig.n-f->p+i;order[cursor++]=orig.n+i;}
    int pos=0;
    for(int group=0;group<3;++group)for(int j=0;j<f->n[group];++j) {
        int m=f->len[pos++]-1;
        if(m<0 || src+m>f->used)return 0;
        if(m&1) {
            if(tail>=0 || group!=2)return 0;
            odd=m;tail=src;
        } else {
            int size=m/2;
            for(int k=0;k<3;++k)if(size>largest[k]) {
                int v=largest[k];largest[k]=size;size=v;
            }
            for(int k=0;k<m;++k)order[cursor++]=src+k;
        }
        src+=m;
    }
    if(src!=f->used || f->nc>1)return 0;
    if(f->nc) {
        if(tail>=0 || f->cycles[0]<5 || !(f->cycles[0]&1))return 0;
        tail=f->used;odd=-f->cycles[0];
    }
    if((f->hub==1)!=(odd==0) || cursor!=41-(odd<0?-odd:odd))return 0;
    int end=cursor;
    while(cursor<41)order[cursor++]=tail++;
    int key=odd==0?0:odd>0?(odd+1)/2:21+(-odd-5)/2;
    if(key<0 || key>=GH_LIMIT)return 0;
    GhChart *c=&charts[key];
    GShape s={G_CHAIN,f->hub,odd};
    if(!c->graphs) {
        c->shape=s;c->prefix=20;c->exact=20;
    } else if(c->shape.weak!=odd || c->shape.size!=f->hub)return 0;
    /* At most 2 or 3 exceptional paths. Discarding the largest
       possible such lengths gives a guaranteed initial strong run. */
    int prefix=(end-f->hub)/2-largest[0]-largest[1]-(odd<0?largest[2]:0);
    if(prefix<f->p)return 0;
    if(c->prefix>prefix)c->prefix=prefix;
    if(c->exact>f->p)c->exact=f->p;
    ++c->graphs;c->external+=f->external;
    if(f->hub==2 && (orig.deep[0]&gx_bit(1)))++c->direct;else ++c->apart;
    uint64_t seen=0;
    for(int i=0;i<41;++i) {
        if(order[i]<0 || order[i]>=41 || (seen&gx_bit(order[i])))return 0;
        seen|=gx_bit(order[i]);
    }
    /* Check the unpermuted path blocks against the original graph.
       The stronger numerical restrictions follow from the lemmas. */
    GhChart plain=*c;plain.prefix=plain.exact=0;
    D5GBox shadow={0};
    if(!gh_init(&plain,&shadow))return 0;
    for(int i=0;i<41;++i) {
        int deg=0;
        for(int j=0;j<41;++j)if(i!=j) {
            int x=order[i],y=order[j];
            if(x<y){int v=x;x=y;y=v;}
            int edge=x>=orig.n?x-y==orig.p:!!(orig.deep[x]&gx_bit(y));
            deg+=edge;
            if(edge && shadow.pair[d5g_index(i,j)].lo>=-D5G_UNIT/2)return 0;
            if(!edge && (shadow.deep[i]&gx_bit(j)))return 0;
        }
        if(i<f->hub?(deg<3 || deg>15):deg!=(order[i]>=orig.n-orig.p?1:2))return 0;
    }
    return 1;
}

/* A non-hub has either its antipode alone or exactly two deep
   neighbors. In an undecided interval only a strict upper endpoint
   or an explicit edge flag can certify a deep neighbor. */
static int gh_degrees(D5GBox *b,GShape s) {
    int end=gh_tail(s),U=D5G_UNIT;
    for(int i=0;i<41;++i) {
        int possible=0,certain=0,maybeMate=0;
        for(int j=0;j<41;++j)if(i!=j) {
            D5QRange e=b->pair[d5g_index(i,j)];
            int known=(b->deep[i]&gx_bit(j))!=0 || e.hi< -U/2;
            possible+=e.lo< -U/2;
            certain+=known;
            if(known && e.lo>=-U/2)return 0;
            if(e.lo==-U)maybeMate=1;
        }
        int low=i<s.size?3:(maybeMate && i<end?1:2);
        int high=i<s.size?15:2;
        if(certain>high || possible<low)return 0;
        if(possible==1 && high==2) {
            for(int j=0;j<41;++j)if(i!=j) {
                D5QRange *p=&b->pair[d5g_index(i,j)];
                if(p->lo< -U/2) {
                    if(p->lo!=-U)return 0;
                    p->hi=-U;
                }
            }
        }
        if(certain<high && possible>low)continue;
        for(int j=0;j<41;++j)if(i!=j) {
            D5QRange *p=&b->pair[d5g_index(i,j)];
            if((b->deep[i]&gx_bit(j)) || p->hi< -U/2 || p->lo>=-U/2)continue;
            if(certain==high)p->lo=-U/2;
            if(possible==low) {
                if(p->lo>=-U/2)return 0;
                p->hi=-U/2;
                b->deep[i]|=gx_bit(j);b->deep[j]|=gx_bit(i);
            }
        }
    }
    return 1;
}
static int gh_apply(D5GBox *b,GShape s,const GInventory *a) {
    if(!gh_degrees(b,s))return 0;
    GmCover cover={0};
    if(!gm_after(&cover,b,a,s.size))return -1;
    if(!gm_contract(b,&cover))return 0;
    /* Count possible disjoint pairs in each run of still viable
       consecutive products. Allow one extra pair per pole, and
       one for the closing edge in a cycle. */
    for(int t=0;t<G_TRIALS;++t) {
        int total=s.size+(s.weak<0);
        for(int i=s.size;i<40;) {
            int x=-b->pair[d5g_index(i,i+1)].lo;
            if((int64_t)x*GM_UNIT>(int64_t)g_threshold[t]*D5G_UNIT){++total;i+=2;}
            else ++i;
        }
        if(total<a->minimum[t][s.size])return 0;
    }
    return 1;
}
/* A connector is either strictly deep or compatible. Equality goes
   to the compatible child. Return a pair index, with its two ends. */
static int gh_split(const D5GBox *b,GShape s,int *lo,int *hi) {
    int end=gh_tail(s);
    for(int i=s.size+2;i<end;i+=2) {
        D5QRange v=b->pair[d5g_index(i,i-1)];
        if(!(b->deep[i]&gx_bit(i-1)) && v.lo< -D5G_UNIT/2 && v.hi>=-D5G_UNIT/2) {
            *lo=i-1;*hi=i;
            return d5g_index(i,i-1);
        }
    }
    return -1;
}
