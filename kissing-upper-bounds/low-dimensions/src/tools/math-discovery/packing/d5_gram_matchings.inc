/* Projection onto threshold matchings for the entire branch census.
   No rounding of a continuous Gram entry to a matching is assumed.
   See D5GramMatchings.md for the weighted 23-line obstruction. */
enum { GM_T=86610, GM_K=20, GM_BAD=4, GM_UNIT=100000 };

/* For 17 compatible singletons and three compatible groups of two,
   weights 1 and 2/3 give W=21.  Verify every rational comparison in
   the proof, including the distance of a clean row from its grid. */
static int gm_grid(void) {
    const int64_t S=GM_UNIT,t=GM_T;
    if(d5f_scale!=GM_UNIT || 4*t*t<=3*S*S || t>87500)return 0;
    /* Round t^2 up at scale 10^6, then q(t) up at scale S. */
    int64_t z=d5f_ce(t*t,10000);
    int64_t q=d5f_ce(z*(4*z-1000000),30000000);
    int64_t e=d5f_ce(8*(q-S/2),3);
    if(e<0 || e>60)return 0;
    /* ||F-4.2I||^2 <= 9e/(5S).  Row error < .03, rounding
       error <= 3e/S.  Weighted rounded squares have step 1/12. */
    if(36*e*10000>=25*9*S)return 0;
    for(int i=0;i<=17;++i)for(int j=0;j<=6;++j) {
        int64_t d=192-15*i-10*j;
        if(d<0)d=-d;
        if(d*S<=60*(3000+3*e))return 0;
    }
    return 1;
}
typedef struct {
    int cost[42],covered,free,budget,gain;
} GmLaw;
static int gm_law(const GInventory *a,GmLaw *law) {
    if(!gm_grid() || !a->items || a->count!=289725)return 0;
    const GMatching *trial=&g_match[1][0];
    const int S=GM_UNIT;
    if(trial->budget!=g_budget[1] || g_budget[1]!=a->threads.budget[1])return 0;
    int q=g_kernel[1][GM_T];
    if(q<0 || q>S)return 0;
    law->gain=(int)((int64_t)S*(S-q)/(S+q));
    law->covered=a->blocks[1].star[2];
    law->free=trial->lost;
    law->budget=g_budget[1];
    if(law->covered<=law->free || law->free<=0 || law->budget!=a->blocks[1].budget)return 0;
    for(int n=5;n<=41;n+=2) {
        law->cost[n]=(int)d5f_mx(a->blocks[1].cycle[n],a->threads.extra[1][n]);
        if((39-n)*S/2+law->cost[n]+4*law->gain<=law->budget)return 0;
    }
    return 1;
}

/* Count labelled strong-edge subsets. Coefficients retain the occupied
   hub bits, the number of nonperfect even-order interiors (4 means >=4)
   and the number of selected edges. All counts fit: the core has at
   most 41 vertices and the incidence sum at its hubs is at most 30.
   Remove both hubs first, then each may choose at most 16 states. */
typedef uint64_t GmPoly[4][GM_BAD+1][GM_K+1];
typedef struct {
    uint64_t line[42][GM_K+1],cycle[42][GM_K+1];
} GmCounts;
static int gm_counts(GmCounts *t) {
    t->line[0][0]=t->line[1][0]=1;
    for(int n=2;n<=41;++n)for(int k=0;k<=n/2;++k) {
        uint64_t skip=t->line[n-1][k],take=k?t->line[n-2][k-1]:0;
        t->line[n][k]=skip+take;
        t->cycle[n][k]=skip+2*take;
    }
    return t->line[41][20]==21 && t->cycle[41][20]==41;
}
static int gm_transfer(const GmCounts *t,const GFamily *f,GmPoly dst) {
    GmPoly scratch={0};
    uint64_t (*a)[GM_BAD+1][GM_K+1]=dst,(*b)[GM_BAD+1][GM_K+1]=scratch;
    a[0][0][0]=1;
    int pos=0,r=f->hub;
    for(int g=0;g<3;++g)for(int j=0;j<f->n[g];++j) {
        int l=f->len[pos++],u=1<<(g==1),v=1<<(g!=0);
        if(!l || r+l-1>41 || (l==1 && g!=2))return 0;
        memset(b,0,sizeof(GmPoly));
        for(int p=0;p<(l==1?2:4);++p) {
            if(l==1 && p==1) {
                for(int bad=0;bad<=GM_BAD;++bad)for(int k=0;k<=r/2 && k<GM_K;++k)
                    b[3][bad][k+1]+=a[0][bad][k];
                continue;
            }
            if(p==3 && (u==v || l<3))continue;
            int h=((p&1)?u:0)|((p&2)?v:0),e=(p&1)+(p>>1),m=l-1-e;
            if(m<0)return 0;
            for(int mask=0;mask<(1<<f->hub);++mask)if(!(mask&h))
            for(int bad=0;bad<=GM_BAD;++bad)for(int k=0;k<=r/2;++k) {
                uint64_t num=a[mask][bad][k];
                if(!num)continue;
                for(int i=0;i<=m/2;++i) {
                    int miss=(l&1) && 2*i!=l-1;
                    int d=bad+(bad<GM_BAD && miss);
                    if(k+e+i>GM_K)return 0;
                    b[mask|h][d][k+e+i]+=num*t->line[m][i];
                }
            }
        }
        uint64_t (*tmp)[GM_BAD+1][GM_K+1]=b;b=a;a=tmp;
        r+=l-1;
    }
    if(r!=f->used)return 0;
    if(a!=dst)memcpy(dst,a,sizeof(GmPoly));
    return 1;
}

/* Literal subset enumeration, independent of the transfer recurrence. */
static int gm_crosscheck(const GmCounts *t,GFamily *f) {
    int n=f->hub,m=0,z=0,u[19],v[19],paths=0;
    unsigned required[19]={0};
    for(int g=0;g<3;++g)for(int j=0;j<f->n[g];++j) {
        int l=f->len[z++],p=g==1;
        if(m+l>19)return 0;
        for(int i=1;i<=l;++i) {
            u[m]=p; v[m]=p=i==l?(g!=0):n++;
            if((l&1) && !(i&1))required[paths]|=1u<<m;
            ++m;
        }
        paths+=l&1;
    }
    f->used=(unsigned char)n;
    GmPoly a={0},b={0};
    if(!gm_transfer(t,f,a))return 0;
    for(unsigned s=0;s<(1u<<m);++s) {
        uint64_t used=0;int valid=1,miss=0;
        for(int i=0;i<m;++i)if((s>>i)&1u) {
            uint64_t add=gx_bit(u[i])|gx_bit(v[i]);
            if(used&add) {valid=0;break;}
            used|=add;
        }
        if(!valid)continue;
        for(int j=0;j<paths;++j)miss+=(required[j]&s)!=required[j];
        if(miss>GM_BAD)miss=GM_BAD;
        ++b[used&((1u<<f->hub)-1)][miss][bits(s)];
    }
    return !memcmp(a,b,sizeof a);
}
static int gm_controls(const GmCounts *t) {
    int checks=0;
    for(int i=1;i<=9;++i)for(int j=i;j<=10;++j) {
        if(i==1 && j<=2)continue;
        GFamily f={0};f.hub=2;f.n[2]=2;
        f.len[0]=(unsigned char)i;f.len[1]=(unsigned char)j;
        if(!gm_crosscheck(t,&f))return 0;
        ++checks;
    }
    for(int i=3;i<=9;++i)for(int j=0;j<2;++j) {
        GFamily f={0};f.hub=2;f.n[0]=1;f.n[1]=1;f.n[2]=1;
        f.len[0]=5;f.len[1]=5;f.len[2]=(unsigned char)i;
        if(j) {f.hub=1;f.n[1]=0;f.n[0]=2;f.n[2]=0;f.len[1]=(unsigned char)(i|1);}
        if(!gm_crosscheck(t,&f))return 0;
        ++checks;
    }
    GFamily f={0};f.hub=2;f.n[2]=6;
    for(int i=0;i<6;++i)f.len[i]=3;
    if(!gm_crosscheck(t,&f))return 0;
    for(int n=5;n<=15;n+=2) {
        uint64_t cycle[GM_K+1]={0};
        for(unsigned s=0;s<(1u<<n);++s)
            if(!(s&(s<<1)) && !((s&1) && (s>>(n-1))))++cycle[bits(s)];
        if(memcmp(cycle,t->cycle[n],sizeof cycle))return 0;
        ++checks;
    }
    printf("MATCH verified %d complete matching polynomials against literal subsets.\n",checks+1);
    return 1;
}

typedef struct {
    uint64_t all,paths,local,kept;
    int graphs,open,touched,bymin[21],largest[21],floor;
} GmSummary;
/* The endpoint cost on an ordinary-to-hub edge is paid by the
   ordinary star. Choose hub weight v<=1/(2+2 B_2). */
static int gm_star_floor(const GmLaw *law,int r,int hubs,int direct,int tail) {
    const int64_t S=GM_UNIT;
    int64_t u=S*S/(S+law->free),c=S*S/(S+law->covered);
    int64_t v=c/2;
    int64_t base=tail+hubs*(2*v-d5f_ce(v*v,S))-direct*d5f_ce(2*v*v,S);
    for(int m=0;m<=r;++m)if(base+m*c+(r-m)*u<=law->budget)return m;
    return r+1;
}

/* For a defective path take from its first to its last failed pair.
   Interior weights 1/2, endpoint weights .78. The segment may consist
   of just one pair, so use the smaller of its gain and the endpoint
   constant. At either end of a longer segment q<=q(T). */
static int gm_segment(const GmLaw *law,int bad,int slots,int lost) {
    const int64_t S=GM_UNIT;
    if(!bad)return 0;
    if(lost<bad)lost=bad;
    int64_t a=78000,q=g_kernel[1][GM_T];
    int64_t endpoint=4*a-S-d5f_ce(2*a*a+2*(a-S/4)*q,S);
    int64_t margin=bad*d5f_mn(law->gain,endpoint);
    margin+=(lost-bad)*(S-law->free)/2;
    margin-=d5f_ce(d5f_mx(0,slots-lost)*(law->covered-S),2);
    return (int)d5f_mx(margin,bad*law->gain);
}

/* Core/tail split at each of the four certified kernels. A nonstrong
   direct edge is forced unless both hub bits are set. The isolated
   ring is charged the stronger of its unconditional angular cover
   and a bound for its own number of strong edges. */
static int gm_counts_fit(const GInventory *a,const GFamily *f,int direct,int mask,
                         int r,int covered,int n,int ring,int extra) {
    const int64_t S=GM_UNIT;
    for(int k=0;k<D5M_COUNT;++k) {
        const D5mBounds *m=&a->blocks[k];
        int64_t u=S*S/(S+g_match[k][0].lost),c=S*S/(S+m->star[2]);
        int64_t v=(covered?c:u)/2;
        int64_t cost=direct?(mask==3?S:g_kernel[k][GM_T]):0;
        int64_t hub=f->hub*2*v-d5f_ce((f->hub*S+2*cost)*v*v,S*S);
        int64_t cyclic=0;
        if(n)cyclic=d5f_mx(d5f_mx(m->cycle[n],a->threads.extra[k][n]),2*ring*c+(n-2*ring)*u);
        int64_t fixed=f->p*S+cyclic;
        int64_t body=covered*c+(r-covered)*u+hub;
        if(k==1)body=d5f_mx(body,(r+1)/2*S+extra);
        if(body+fixed>m->budget)return 0;
    }
    return 1;
}

/* The labelled edge order is that of the census expansion. Exact
   antipodal pairs have fixed status and contribute no multiplicity. */
static int gm_profile(const GInventory *inv,const GmCounts *t,const GmLaw *law,const GFamily *f,GmSummary *s) {
    GmPoly p={0};
    if(!gm_transfer(t,f,p))return 0;
    int r=f->used-f->hub,n=f->nc?f->cycles[0]:0;
    if(f->nc>1 || n+f->used+2*f->p!=41 || (n && (n<5 || !(n&1))))return 0;
    int tail=GM_UNIT*f->p+law->cost[n];
    int direct=f->n[2] && f->len[f->n[0]+f->n[1]]==1;
    int need=gm_star_floor(law,r,f->hub,direct,tail);
    int odd=0,slots=f->p,interior=0;
    for(int i=0;i<f->n[0]+f->n[1]+f->n[2];++i) {
        int l=f->len[i];
        odd+=!(l&1);
        slots+=l/2;
        if(l&1)interior+=l/2;
    }
    if(n?(f->hub!=2 || odd || 2*slots+n!=39):slots!=20)return 0;
    int cap=n?3:2;
    int min=41,max=0;
    uint64_t total=0,kept=0,paths=0,mult=1;
    if(n) {mult=0;for(int i=0;i<=n/2;++i)mult+=t->cycle[n][i];}
    for(int h=0;h<4;++h)for(int d=0;d<=GM_BAD;++d)for(int k=0;k<=f->used/2;++k) {
        if(!p[h][d][k])continue;
        uint64_t a=p[h][d][k]*mult;
        total+=a;
        if(d>cap)continue;
        paths+=a;
        int m=2*k-bits((unsigned)h);
        if(m<0 || m>r)return 0;
        if(m<need)continue;
        s->local+=a;
        /* k includes hub incidences and the possible odd-order path.
           Discount only the guaranteed hub edges. Overestimating the
           number in even-order interiors is safe. */
        int lost=interior-k+bits((unsigned)h)-(direct && h==3);
        int gain=gm_segment(law,d,interior,lost);
        for(int ring=0;ring<=n/2;++ring) {
            if(!gm_counts_fit(inv,f,direct,h,r,m,n,ring,gain))continue;
            kept+=p[h][d][k]*(n?t->cycle[n][ring]:1);
            int pairs=k+f->p+ring;
            if(min>pairs)min=pairs;
            if(max<pairs)max=pairs;
        }
    }
    if(!total || total<paths || paths<kept || max>20 || UINT64_MAX-s->all<total)return 0;
    s->all+=total;s->paths+=paths;s->kept+=kept;++s->graphs;
    if(kept<total)++s->touched;
    if(kept) {
        ++s->open;
        ++s->bymin[min];
        ++s->largest[max];
        if(min<s->floor)s->floor=min;
    }
    return 1;
}

/* This part uses no list of topologies, no antipodal exchanges and no
   four-dimensional degree bound. Charge edges between exceptional
   vertices in their own induced graph. The match count is allowed to
   include antipodes. h counts vertices of degree at least three. */
static int gm_any_hubs(GInventory *a) {
    const int64_t S=GM_UNIT;
    for(int j=0;j<G_TRIALS;++j) {
        printf("MATCH universal threshold=%d minimum_by_hubs_0_to_6",g_threshold[j]);
        for(int h=0;h<=6;++h) {
            int minimum=0;
            for(int k=0;k<D5M_COUNT;++k) {
                const D5mBounds *m=&a->blocks[k];
                const GMatching *t=&g_match[k][j];
                if(m->budget!=t->budget)return 0;
                int64_t low=S*S/(S+t->lost),high=S*S/(S+m->star[2]);
                int64_t all=h<2?0:h==2?S:m->star[h-1];
                int64_t weak=h==2?t->pale:(h==3?t->lost:all);
                if(high>low || weak>all)return 0;
                int possible=0;
                for(int count=0;count<=20;++count) {
                    for(int p=0;2*p<=h && p<=count;++p) {
                        /* At most 2(count-p) ordinary vertices covered.
                           No incident strong edge gives a larger weight. */
                        int c=(int)d5f_mn(41-h,2*(count-p));
                        int64_t v=(c?high:low)/2;
                        int64_t pay=h*S+2*p*all+(h-2*p)*weak;
                        int64_t lower=c*high+(41-h-c)*low+2*v*h-d5f_ce(pay*v*v,S*S);
                        if(lower<=m->budget){possible=1;break;}
                    }
                    if(possible) {if(count>minimum)minimum=count;break;}
                }
                if(!possible)return 0;
            }
            a->minimum[j][h]=minimum;
            printf(" %d",minimum);
        }
        putchar('\n');
    }
    /* Allow arbitrary hub counts, with cubic vertices charged as
       ordinary using their unrestricted degree-three cap. */
    for(int h=0;h<=4;++h) {
        int last=-1;
        for(int d=0;d<=41-h;++d) {
            int excluded=0;
            for(int k=0;k<D5M_COUNT;++k) {
                const D5mBounds *m=&a->blocks[k];
                const GMatching *t=&g_match[k][0];
                int64_t r=S*S/(S+t->lost),c=S*S/(S+m->star[3]);
                int64_t v=(d?d5f_mn(c,r):r)/2;
                int64_t q=h<2?0:h==2?t->pale:h==3?t->lost:m->star[h-1];
                if((41-h-d)*r+d*c+2*h*v-d5f_ce(h*(S+q)*v*v,S*S)>m->budget)excluded=1;
            }
            if(!excluded)break;
            last=d;
        }
        printf("MATCH no edge above 87500 degree4plus=%d excluded_cubic_prefix=%d\n",h,last);
    }
    return 1;
}

static int gm_census(GInventory *a,int controls) {
    GmLaw law={0};GmCounts t={0};GmSummary rows[2][2]={0};
    if(!gm_law(a,&law) || !gm_any_hubs(a) || !gm_counts(&t) || (controls && !gm_controls(&t)))return 1;
    printf("MATCH threshold=%d/%d tail_gain=%d budget=%d covered=%d free=%d\n",
           GM_T,GM_UNIT,law.gain,law.budget,law.covered,law.free);
    for(int j=0;j<2;++j)for(int n=0;n<2;++n)rows[j][n].floor=41;
    for(int i=0;i<a->count;++i) {
        const GFamily *f=&a->items[i];
        if(f->cut)continue;
        if(f->nc>1 || !gm_profile(a,&t,&law,f,&rows[f->external][f->nc]))return 1;
    }
    for(int j=0;j<2;++j)for(int n=0;n<2;++n) {
        const GmSummary *s=&rows[j][n];
        printf("MATCH degree15=%d isolated=%d graphs=%d constrained=%d open=%d matching_sets=%llu after_paths=%llu after_star=%llu kept=%llu minimum_histogram",
               j,n,s->graphs,s->touched,s->open,(unsigned long long)s->all,
               (unsigned long long)s->paths,(unsigned long long)s->local,(unsigned long long)s->kept);
        for(int k=0;k<=20;++k)printf(" %d",s->bymin[k]);
        printf(" maximum_histogram");
        for(int k=0;k<=20;++k)printf(" %d",s->largest[k]);
        putchar('\n');
    }
    return fflush(stdout) || ferror(stdout)?1:0;
}

/* Work directly on the conflict supergraph of a box. Remove all vertices
   of possible degree >2. A closed component can be replaced by alternate
   singletons, as can an odd-order path. Record the alternating pairs of
   every even-order path, including paths not incident with a hub. */
typedef struct {
    int n,base,start[GM_K+1],edge[GM_K],tail;
} GmCover;
static int gm_after(GmCover *g,const D5GBox *b,const GInventory *a,int poles) {
    uint64_t adj[D5G_MAX]={0},unused=0;
    gx_prepare(b,adj);
    uint64_t remove=gx_bit(poles)-1;
    for(int i=poles;i<b->n;++i)if(gx_size(adj[i]&~remove)<=2)unused|=gx_bit(i);
    int used=0;
    while(unused) {
        int first=-1;
        for(int j=0;j<b->n;++j)if(unused&gx_bit(j)) {
            first=j;if(gx_size(adj[j]&unused)<2)break;
        }
        if(first<0)return 0;
        int ring=gx_size(adj[first]&unused)==2;
        int path[D5G_MAX],m=0,i=first;
        for(;;) {
            path[m++]=i;
            unused^=gx_bit(i);
            uint64_t next=unused&adj[i];
            if(!next)break;
            for(i=0;i<b->n && !(next&gx_bit(i));++i){}
            if(i==b->n)return 0;
        }
        if(ring) {
            g->base+=m/2;
            if(a && (m&1) && m>=5) {
                int cost=(int)d5f_mx(a->blocks[1].cycle[m],a->threads.extra[1][m]);
                if(cost>m/2*GM_UNIT)g->tail+=cost-m/2*GM_UNIT;
            }
        } else {
            g->base+=(m+1)/2;
            if(!(m&1)) {
                if(used+m/2>GM_K)return 0;
                for(int j=0;j<m;j+=2)g->edge[used++]=d5g_index(path[j],path[j+1]);
                g->start[++g->n]=used;
            }
        }
    }
    return 1;
}
static int gm_make(GmCover *g,const D5GBox *b,const GInventory *a){
    return gm_after(g,b,a,0);
}
/* Compact one path to the weakest alternating pair for each kernel.
   A different choice of pair is legal for every term. Restore each
   possible target path in turn and narrow all its designated edges. */
static int gm_contract(D5GBox *b,const GmCover *g) {
    const int64_t S=GM_UNIT,u=D5G_UNIT;
    int high[GM_K],limit[GM_K]={0},weak=0;
    if(g->base>20)return 0;
    if(!g->n)return 1;
    for(int i=0;i<g->n;++i) {
        int hi=D5G_UNIT;
        for(int j=g->start[i];j<g->start[i+1];++j) {
            int h=-b->pair[g->edge[j]].lo;
            if(h<hi)hi=h;
        }
        high[i]=(int)d5f_mx(S/2,d5f_ce(hi*S,u));
        weak+=high[i]<=GM_T;
    }
    if(g->base==20 && weak>=3)return 0;
    for(int k=0;k<G_KERNELS;++k) {
        int cost[GM_K],left=(int)(g_budget[k]-g->base*S-(k==1?g->tail:0));
        for(int i=0;i<g->n;++i) {
            int q=g_kernel[k][high[i]];
            cost[i]=(int)(S*(S-q)/(S+q));
            left-=cost[i];
        }
        if(left<0)return 0;
        for(int i=0;i<g->n;++i) {
            int64_t available=left+cost[i];
            if(available>=S)continue;
            int l=GM_UNIT/2,r=high[i];
            while(l<r) {
                int mid=(l+r)/2,q=g_kernel[k][mid];
                if(S*(S-q)/(S+q)>available)l=mid+1;
                else r=mid;
            }
            /* A prefix indexed by l includes depths above (l-1)/S. */
            if(l-1>limit[i])limit[i]=l-1;
        }
    }
    for(int i=0;i<g->n;++i) {
        if(g->base==20 && weak==2 && high[i]>GM_T && limit[i]<GM_T)limit[i]=GM_T;
        if(!limit[i])continue;
        int cap= -(int)(limit[i]*u/S);
        for(int j=g->start[i];j<g->start[i+1];++j) {
            D5QRange *v=&b->pair[g->edge[j]];
            if(v->hi>cap)v->hi=cap;
            if(v->hi<v->lo)return 0;
        }
    }
    return 1;
}

/* D5OneCycle.md. Global excess on arbitrary directions, with weighted
   rows from tr_tilt. The final test uses the twelve-line certificate. */
enum { GM_GAP_SUM=335, GM_GAP_MAX=4800, GM_SUM18=200000 };
static int gm_axis_proof(void){
    const int64_t s=1000000,E=75000,D=180000,R=3580000,L=67380000;
    const int64_t hi=10514,lo=7944;
    if(!tr_tilt(TR_FLOOR) || 4*E*(hi*hi+lo*(2*hi-lo))>=
        3LL*21*10280*100000000 || 5*D<12*E)return 0;
    if(5*(R-3200000)*(R-3200000)<4*s*D || L<67200000+D)return 0;
    const int64_t u=2*GM_GAP_SUM,v=2*GM_GAP_MAX;
    if(v<u || 752*4*(u-1)<1000*(3*u+1) || 38640LL*38640*u<s*s ||
       4*866100LL*866100<3*s*s || 2*(886000-866100)<38640)return 0;
    /* A singleton's fourth moment off the diagonal is bounded by
       1/4 times its row sum plus half of the ordered excess. */
    if(4*37320LL*37320*u<(R+2*E)*s ||
       1504*R+1772*37320*u>=E*1000*u)return 0;
    if(157*v<2*752000 || 10210LL*10210*v<s*s ||
       2*(872000-866100)<10210 || 872*10210>8920000 ||
       157*L+2*8920*R>=E*s)return 0;
    return 1;
}

/* Only a shortest one-cycle cover may supply min_mark. Keep the
   four largest gaps to test nested subsets of 17 through 20 pairs.
   Exact pairs represented by single endpoints have zero gaps. */
static int gm_axis_marked(const D5GBox *b,int min_mark){
    const int u=D5G_UNIT;
    if(b->n+b->p!=41)return 1;
    int count=b->p,sum=0,top[4]={0};
    uint64_t used=0;
    for(int i=1;i<b->n-b->p;i++)for(int j=0;j<i;j++){
        int gap=u+b->pair[d5g_index(i,j)].hi;
        if(gap>u/GM_GAP_SUM)continue;
        uint64_t ends=gx_bit(i)|gx_bit(j);
        if(used&ends)return 0; /* two such neighbors violate the angle test */
        used|=ends;
        ++count;sum+=gap;
        for(int l=0;l<4 && gap;l++)if(gap>top[l]){
            int old=top[l];top[l]=gap;gap=old;
        }
    }
    for(int l=0;count>=17;--count,++l){
        int h=21-count;
        if(count==18 && (int64_t)GM_SUM18*sum<=u)return 0;
        if(h>2 && min_mark<=2*h-1)break;
        if(h*h*GM_GAP_SUM*sum<=u || h*h*GM_GAP_MAX*top[l]<=u)return 0;
        sum-=top[l];
    }
    return 1;
}
static int gm_axis_open(const D5GBox *b){return gm_axis_marked(b,0);}

static int gm_axis_controls(void){
    if(!gm_axis_proof())return 0;
    D5GBox b;
    int u=D5G_UNIT;
    if(!d5g_init(&b,22,19,0) || gm_axis_open(&b))return 0;
    if(!d5g_init(&b,41,0,0) || !gm_axis_open(&b))return 0;
    {
        for(int j=0;j<20;j++){
            int i=d5g_index(2*j,2*j+1);
            b.pair[i].hi=-u+u/GM_GAP_MAX;
        }
        if(!d5g_valid(&b) || gm_axis_open(&b))return 0;
        for(int j=0;j<20;j++)++b.pair[d5g_index(2*j,2*j+1)].hi;
        if(!gm_axis_open(&b))return 0;
        for(int j=0;j<19;j++)b.pair[d5g_index(2*j,2*j+1)].hi=-u+u/(4*GM_GAP_MAX);
        b.pair[d5g_index(38,39)].hi=u/2;
        if(gm_axis_open(&b))return 0;
        for(int j=0;j<19;j++)++b.pair[d5g_index(2*j,2*j+1)].hi;
        if(!gm_axis_open(&b))return 0;
    }
    for(int j=0;j<19;j++)b.pair[d5g_index(2*j,2*j+1)].hi=-u+100;
    b.pair[d5g_index(38,39)].hi=-u+u/GM_GAP_SUM-19*100;
    if(gm_axis_open(&b))return 0;
    ++b.pair[d5g_index(38,39)].hi;
    if(!gm_axis_open(&b))return 0;
    if(!d5g_init(&b,24,17,0))return 0;
    b.pair[d5g_index(0,1)].hi=-u+u/GM_SUM18;
    if(gm_axis_open(&b))return 0;
    ++b.pair[d5g_index(0,1)].hi;
    if(!gm_axis_open(&b))return 0;
    b.pair[d5g_index(2,3)].hi=-u+u/(4*GM_GAP_SUM)-u/GM_SUM18-1;
    if(gm_axis_open(&b))return 0;
    ++b.pair[d5g_index(2,3)].hi;
    if(!gm_axis_open(&b))return 0;
    /* Leaving 5 or 7 vertices is special only when it would strictly
       shorten the mark. Each threshold is checked from both sides. */
    for(int h=3;h<=4;h++){
        int n=21-h,k=2*h+1,limit=u/(h*h*GM_GAP_MAX);
        if(!d5g_init(&b,41,0,0))return 0;
        for(int j=0;j<n;j++)b.pair[d5g_index(2*j,2*j+1)].hi=-u+limit;
        if(!gm_axis_marked(&b,k-2)||gm_axis_marked(&b,k))return 0;
        for(int j=0;j<n;j++)++b.pair[d5g_index(2*j,2*j+1)].hi;
        if(!gm_axis_marked(&b,k))return 0;
        if(!d5g_init(&b,42-n,n-1,0))return 0;
        b.pair[d5g_index(0,1)].hi=-u+u/(h*h*GM_GAP_SUM);
        if(!gm_axis_marked(&b,k-2)||gm_axis_marked(&b,k))return 0;
        ++b.pair[d5g_index(0,1)].hi;
        if(!gm_axis_marked(&b,k))return 0;
    }
    if(!d5g_init(&b,20,20,0) || !gm_axis_open(&b))return 0;
    puts("AXES41 frame_excess_gt=75000/1000000 sum_den=335 max_den=4800 sum18_den=200000 marked=7,9 controls=PASS");
    return 1;
}

static int gm_cover_controls(void) {
    if(!gm_axis_controls())return 0;
    if(!gm_grid() || !g_ring_init())return 0;
    D5GBox b;
    /* Disjoint pairs on 0..5. Three hubs on 6..8 are attached to
       three independent leaves each. The other eight rows are free. */
    if(!d5g_init(&b,26,0,1))return 0;
    const int cap= -(int)((int64_t)D5G_UNIT*GM_T/GM_UNIT);
    for(int i=0;i<3;++i) {
        if(!d5g_mark(&b,2*i+1,2*i))return 0;
        if(i<2)b.pair[d5g_index(2*i+1,2*i)].lo=cap;
        for(int j=0;j<3;++j)if(!d5g_mark(&b,9+3*i+j,6+i))return 0;
    }
    GmCover g={0};
    if(!gm_make(&g,&b,NULL) || g.base!=20 || g.n!=3 || !gm_contract(&b,&g))return 0;
    if(b.pair[d5g_index(5,4)].hi>cap)return 0;
    b.pair[d5g_index(5,4)]=(D5QRange){cap,-D5G_UNIT/2};
    if(gm_contract(&b,&g))return 0;
    /* A possibly incompatible cross pair must invalidate the witness. */
    b.pair[d5g_index(25,24)].lo= -D5G_UNIT;
    GmCover h={0};
    if(!gm_make(&h,&b,NULL) || h.base!=19 || h.n!=4 || !gm_contract(&b,&h))return 0;
    puts("MATCH Gram controls passed for forced edges, three hubs and uncertain cross products.");
    return 1;
}
