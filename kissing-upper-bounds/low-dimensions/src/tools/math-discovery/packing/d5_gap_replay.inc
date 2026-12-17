/* Rebuild the original clauses. The only inference rule after them
   is checked by the same RUP replay as the angular certificates. */
static int dg_insert(Replay *r,Clause *db,int stride,const DgCut *cut){
    if(cut->size<=0||r->nclauses>=MAX_CLAUSES)return 0;
    Clause *row=db+stride*++r->nclauses;
    memset(row,0,(size_t)stride*sizeof(*row));
    for(int j=0;j<cut->size;j++){
        int v=cut->lit[j],a=(v<0?-v:v)-1;
        if(a<0||a>=stride*64)return 0;
        uint64_t b=UINT64_C(1)<<(a%64);
        if(v>0)row[a/64].pos|=b;else row[a/64].neg|=b;
    }
    return 1;
}
typedef struct {Replay *r;Clause *db;int stride;} DgRows;
static int dg_input(void *ctx,const DgCut *c){
    const DgRows *rows=(const DgRows*)ctx;
    return dg_insert(rows->r,rows->db,rows->stride,c);
}
static int dg_replay_frame(Replay *r,const DgFrame *d,Clause *db,int stride,int shadow[3]){
    DgCut c;
    r->nclauses=0;
    DgRows rows={r,db,stride};
    if(!dg_fixed(d,dg_input,&rows))return 0;
    while(!r->bad){
        int tag=next_word(r);
        if(!tag)return !r->bad&&check_rup(r,d->m,1,db,stride);
        if(tag==1){
            uint64_t set=next_mask(r);
            if(r->fault==1&&!r->damaged){r->damaged=1;set=0;}
            if(!dg_set(d,&c,set))return 0;
            r->leaves++;
        }else if(tag==5&&d->exchange==2){
            DgStar w={0};
            w.chosen=next_mask(r);
            w.allow=next_mask(r);
            w.point=next_word(r);
            if(r->fault==1&&!r->damaged){r->damaged=1;w.chosen=0;}
            if(r->fault==3&&!r->damaged){r->damaged=1;w.point=d->n;}
            if(r->fault==4&&!r->damaged){r->damaged=1;w.allow=w.chosen;}
            if(!dg_star(d,&c,&w))return 0;
            unsigned hits=0;
            for(uint64_t t=w.allow;t;t&=t-1)++hits;
            ++shadow[hits];
            r->leaves++;
        }else if(tag==4){
            int n=next_word(r),z[DG_P+2];
            if(n<1||n>d->p)return 0;
            sequence(r,z,n+2);
            if(r->fault==2&&!r->damaged){r->damaged=1;z[0]=d->n;}
            if(!dg_route(d,&c,n,z))return 0;
            r->nodes++;
        }else if(tag==2||tag==3){
            int n=next_word(r),z[DG_N];
            if(n<2||n>d->n)return 0;
            sequence(r,z,tag==2?d->n:n);
            if(r->fault==2&&!r->damaged){r->damaged=1;z[0]=d->n;}
            if(!(tag==2?dg_shorter(d,&c,n,z):dg_unit(d,&c,n,z)))return 0;
            r->nodes++;
        }else return 0;
        if(!dg_insert(r,db,stride,&c))return 0;
    }
    return 0;
}
static int dg_replay(const char *file,int k,int p,int exchange,int fault,int *flags){
    Replay r={0};
    r.input=open_proof(file);r.fault=fault;
    if(!r.input){fprintf(stderr,"REJECT unreadable lift %s\n",file);return 0;}
    int ok=next_word(&r)==(dg_large(k,p,exchange)?DG_SOURCE:exchange==2?DG_SHADOW:exchange?DG_EXCHANGE:DG_MAGIC)&&next_word(&r)==k&&next_word(&r)==p;
    r.packed=1;
    int frames=0,shadow[3]={0};
    for(int x=p;x>=dg_begin(k,exchange)&&ok;x--){
        int a=dg_large(k,p,exchange)?dg_begin(k,exchange)+p-x:x;
        for(int u=p;u>=a&&ok;u--){
        int t=dg_large(k,p,exchange)?p+a-u:u;
        DgFrame d;
        if(!dg_frame(&d,k,p,a,t,exchange)){ok=0;break;}
        int stride=(d.m+63)/64;
        Clause *db=(Clause*)malloc(sizeof(*db)*(MAX_CLAUSES+1)*(size_t)stride);
        if(!db){ok=0;break;}
        int parts=dg_parts(k,p,a,t,exchange);
        for(int j=0;ok&&j<parts;j++){
            d.part=j;
            ok=dg_replay_frame(&r,&d,db,stride,shadow);
            if(!ok&&!fault)fprintf(stderr,
                "REJECT lift frame k=%d p=%d r=%d t=%d part=%d variables=%d clauses=%d steps=%d words=%llu\n",
                k,p,a,t,j,d.m,r.nclauses,r.nsteps,r.words);
            frames++;
        }
        free(db);
        }
    }
    ok=ok&&proof_end(&r);
    if(fclose(r.input))ok=0;
    if(fault)return r.damaged&&!ok;
    if(!ok)fprintf(stderr,"REJECT lifts k=%d p=%d frames=%d words=%llu bytes=%llu\n",
                   k,p,frames,r.words,r.bytes);
    if(ok){
        printf("%s k=%d p=%d %s=%d frames=%d sets=%d cuts=%d steps=%d bytes=%llu\n",
               exchange==2?"SHADOWS":exchange?"EXCHANGES":"LIFTS",k,p,exchange?"size":"alpha",k/2+p+(exchange!=0),
               frames,r.leaves,r.nodes,r.nsteps,r.bytes);
        *flags=(r.leaves>0?1:0)|(r.nodes>0?2:0)|(exchange==2&&r.leaves>0?12:0);
        if(exchange==2)printf("SHADOW rows zero=%d one=%d two=%d\n",
            shadow[0],shadow[1],shadow[2]);
    }
    return ok;
}
static int dg_check(int argc,char **argv,int exchange){
    if(argc<5||argc>6||(argc==6&&strcmp(argv[5],"--controls")))return 2;
    int k=da_number(argv[2]),p=da_number(argv[3]),flags=0;
    if(!dg_request(k,p,exchange))return 2;
    if(!dg_replay(argv[4],k,p,exchange,0,&flags))return 1;
    if(argc==6){
        if(!dg_replay(argv[4],k,p,exchange,6,&flags))return 1;
        if((flags&1)&&!dg_replay(argv[4],k,p,exchange,1,&flags))return 1;
        if((flags&2)&&!dg_replay(argv[4],k,p,exchange,2,&flags))return 1;
        if((flags&4)&&!dg_replay(argv[4],k,p,exchange,3,&flags))return 1;
        if((flags&8)&&!dg_replay(argv[4],k,p,exchange,4,&flags))return 1;
        if(exchange==2)printf("SHADOW rejected invalid_center=%d excess_leaves=%d\n",
            (flags&4)!=0,(flags&8)!=0);
        printf("%s rejected future_hint=1 empty_set=%d invalid_vertex=%d\n",
               exchange==2?"SHADOWS":exchange?"EXCHANGES":"LIFTS",flags&1,(flags&2)!=0);
    }
    return 0;
}

/* The carrier of the exposed edges need not carry the mark.
   Two intact pentagons must remain outside the seven. */
static int dg_joint_eligible(int d,int s,int i,int n,const int *parts,const int *rings){
    if(d!=1||n!=3||s-i!=2||i+2!=13)return 0;
    int fives=0,seven=0,marked=0;
    for(int j=0;j<n;++j){
        if(parts[j]==5){++fives;marked+=rings[j]==5;}
        if(parts[j]==7&&!rings[j])++seven;
    }
    return fives==2&&seven==1&&marked==1;
}
/* A maximum alternating set with one extra endpoint. For k=5,
   append one of the matched endpoints avoiding all three anchors.
   Count incident successes, allowing different witnesses. */
static int dg_incident(int k,unsigned a,unsigned b){
    unsigned exposed=0;
    for(int i=0;i<k;++i){
        unsigned t=1u<<i;
        for(int j=1;j<k;j+=2)t|=1u<<((i+j)%k);
        int edges=0;
        for(int j=0;j<k;++j)if((t>>j&1u)&&(t>>((j+1)%k)&1u))++edges;
        if(edges!=1)return 0;
        if(k==7||!(a&t)||!(b&t))exposed|=1u<<i;
    }
    return (exposed&((exposed<<1)|(exposed>>(k-1))))!=0;
}
static int dg_joint_proof(void){
    /* Uses the --edge-pentagons 10 2 theorem. Check both rational
       sides of the Gram obstruction, including the open endpoint. */
    if(4LL*866026*866026<=3000000000000LL||4LL*866025*866025>3000000000000LL)return 0;
    int cases=0;
    if(!dg_incident(7,0,0)||dg_incident(5,31,31))return 0;
    for(unsigned a=0;a<32;++a)for(unsigned b=0;b<32;++b){
        if((a&b)||(a&((a<<1)|(a>>4)))||(b&((b<<1)|(b>>4))))continue;
        if(!dg_incident(5,a,b))return 0;
        ++cases;
    }
    int m[]={5,5,7},g[]={5,0,0},bad[]={0,0,5};
    if(!dg_joint_eligible(1,13,11,3,m,g)||dg_joint_eligible(1,13,11,3,m,bad)||
       dg_joint_eligible(1,12,10,3,m,g))return 0;
    m[1]=9;
    if(dg_joint_eligible(1,13,11,3,m,g))return 0;
    printf("JOINT_PROOF41 seven_cycle=1 attachments=%d controls=5\n",cases);
    return cases==81;
}

#ifdef CNC_D5_QUARTET_ROWS
/* Register a finite result only after the complete LRAT replay.
   No other row can inherit a theorem about a different mark. */
static struct {
    unsigned char proved[DG_N+1][DG_P+1];
    unsigned char strong[DG_N+1][DG_P+1];
    unsigned char shadow[DG_N+1][DG_P+1];
    int total,high,parent[4],cut[4],apply,excluded,saved;
    int improved[4],group[4],outside[4];
    int raised[4],heptagon[4],direct[4];
    int schur[4],fixed[4],lifted[4];
    int sparse[4],paired[4];
    int linked[4],excess[4],window[4],incident[4],matched[4],fifteen[4],rings[4],exposed[4],ear[4],coupled[4],twins[4],energy[4],mixed[4],seven[4],double_five[4];
} dg_ledger;
/* D5MatchedExterior.md. For every signed 17-set X there is a
   supply b(X) with b(X)<=8.608 and exterior ceiling b(X)+3.903.
   With two disjoint compatible sets, use the one with smaller b on
   the outside. Never assume the two matching counts agree.
   D5FifteenExterior.md gives the uniform 13.447 ceiling for 15.
   Enlarge smaller groups by doubling unused singleton lines, then
   remove those same lines from the exterior before testing its mass. */
/* The two short-graph receipts for the ear stage are replayed at
   entry. The exterior inequality is a separate --outside replay
   on 27 signed points. All three inputs are recorded in
   D5PentagonEar.md. Keep the parent passes on their original prices. */
#include "d5_signed_transfer.h"
static int dg_matched(const D5QSRow *row,int order,int updated,int *gone){
    /* D5RingExterior.md adds all signed bounds at this stage only.
       Multiply the component prices by ten before testing ceilings
       in millionths. Earlier partitions use the same integer units
       as their original output. */
    const int limit=d5q_outside(order,updated);
    if(!limit)return 0;
    int first=-1,second=-1,rest=100000*row->i,sum=rest,price[8];
    *gone=0;
    for(int j=0;j<row->r;j++){
        int m=row->m[j],b=d5q_component(row,D5_PRICE_LINK,j);
        b=d5q_ring_price(m,row->ring[j],b,updated);
        if(b<0||b>100000*m)return 0;
        price[j]=b;
        sum+=b;
        if(order!=17)continue;
        if(m<17)rest+=b;
        else if(first<0)first=j;
        else if(second<0)second=j;
        else return 0;
    }
    if(second>=0&&rest>=390300){
        printf("MATCHEDPAIR41 index=%d slots=%d,%d rest=%d gap=390300\n",
               dg_ledger.total,first,second,rest);
        *gone=1;
        return 1;
    }
    for(int j=0;j<row->r;j++){
        int pairs=row->m[j]<order?(order-row->m[j])/2:0;
        if(pairs>row->i)continue;
        int supply=sum-price[j]-100000*pairs;
        if(10*supply<limit)continue;
        if(updated)
            printf("%s index=%d slot=%d doubled=%d order=%d mass=%d limit=%d\n",
                   updated==2?"EARWIT41":"RINGEXTERIOR41",
                   dg_ledger.total,j,pairs,order,10*supply,limit);
        else
            printf("%sEXTERIOR41 index=%d slot=%d doubled=%d supply=%d cap=%d\n",
                   order==17?"MATCHED":"FIFTEEN",dg_ledger.total,j,pairs,supply,limit/10);
        *gone=1;
        break;
    }
    return 1;
}
static int dg_lifted(int m,int k){
    int p=(m-k)/2;
    return k>4*p+2||(k>=5&&p<=DG_P&&dg_ledger.proved[k][p]);
}
/* Each table entry requires the independent --outside proof
   in D5OutsideMeasures.md.
   Keep one signed component with enough doubled singletons to meet
   the outside order. All the other components, with all remaining
   singletons, give a compatible probability measure after scaling.
   Using additional singleton pairs cannot raise this supply. */
static int dg_outside(const D5QSRow *row,int stage,int schur,int *excluded){
    /* Columns are order, original ceiling and corrected ceiling.
       Every new ceiling requires its own C11 energy replay. */
    static const int bound[][3]={
        {17,12640000,12618000},{19,11670000,11624000},{21,10696000,10679000},
        {23,9803000,9773000},{25,8958000,8888000}
    };
    static const int capacity[][2]={{12,8863000},{13,7742000},{14,6620000}};
    /* Independent degree-16 replays in D5FiniteComplements.md. */
    static const int sparse[][2]={
        {17,12602000},{19,11593000},{21,10619000},
        {23,9690000},{25,8784000},{27,7892000}
    };
    const char *label=stage==D5_PRICE_LINK?"MARGINAL":schur==2?"SPARSE":schur?"SCHUR":stage==D5_PRICE_GROUP?"OUTSIDE":"HEPTAGON";
    int total=row->s+row->i,price[8],sum=0;
    if(row->s<row->i||row->i<0||row->r!=row->d+row->s-row->i)return 0;
    for(int j=0;j<row->r;j++){
        total+=row->m[j];
        price[j]=d5q_component(row,stage,j);
        if(price[j]<0||price[j]>100000*row->m[j])return 0;
        sum+=price[j];
    }
    if(total!=41)return 0;
    *excluded=0;
    unsigned count=schur==2?sizeof sparse/sizeof sparse[0]:sizeof bound/sizeof bound[0];
    for(unsigned a=0;a<count;a++){
        int m=schur==2?sparse[a][0]:bound[a][0];
        int limit=schur==2?sparse[a][1]:bound[a][1+schur];
        for(int j=0;j<row->r;j++){
            int pairs=m>row->m[j]?(m-row->m[j]+1)/2:0;
            if(pairs>row->i)continue;
            int mass=sum-price[j]+100000*(row->i-pairs);
            if(10*mass<limit)continue;
            /* The outside lower bound on E J is strict. */
            printf("%sWIT41 index=%d slot=%d doubled=%d points=%d "
                   "supply=%d cap=%d\n",label,dg_ledger.total,j,pairs,m,10*mass,limit);
            if(schur==1&&stage!=D5_PRICE_LINK)dg_ledger.fixed[row->d]++;
            *excluded=1;
            return 1;
        }
    }
    if(schur==2){
        /* At equality the cut consists precisely of the antipodes of
           the singletons. For a strict inequality do not infer this. */
        if(stage!=D5_PRICE_LINK&&row->s==row->i&&row->i>=11){
            printf("SPARSEPAIR41 index=%d pairs=%d limit=10\n",dg_ledger.total,row->i);
            dg_ledger.paired[row->d]++;
            *excluded=1;
        }
        return 1;
    }
    if(!schur)return 1;
    /* Slot -1 spends only singletons. Otherwise use an independent
       lift in one component. Never reuse ANY part of that component
       in the measure, even if the line test needs fewer witnesses. */
    for(unsigned a=0;a<sizeof capacity/sizeof capacity[0];a++){
        int w=capacity[a][0],limit=capacity[a][1];
        for(int j=-1;j<row->r;j++){
            if(j>=0&&!dg_lifted(row->m[j],row->ring[j]))continue;
            int lifted=j<0?0:row->m[j]/2;
            if(lifted>w)lifted=w;
            int singles=w-lifted;
            if(singles>row->i)continue;
            int mass=sum-(j<0?0:price[j])+100000*(row->i-singles);
            if(10*mass<limit)continue;
            printf("%sWIT41 index=%d slot=%d singles=%d lifted=%d "
                   "lines=%d supply=%d cap=%d\n",label,dg_ledger.total,j,singles,
                   lifted,w,10*mass,limit);
            if(j>=0&&stage!=D5_PRICE_LINK)dg_ledger.lifted[row->d]++;
            *excluded=1;
            return 1;
        }
    }
    return 1;
}
/* D5AlternatingWindows.md combines the signed ring and the endpoint
   deletion. Use the sufficient isolation test from D5Switch41.md. */
static int dg_window(const D5QSRow *row,int range){
    int biggest=0;
    for(int j=0;j<row->r;j++)
        if(!row->ring[j]&&row->m[j]>biggest)biggest=row->m[j];
    for(int j=0;j<row->r;j++){
        int m=row->m[j],k=row->ring[j],p=(m-k)/2;
        if(!k||k<biggest||(k==biggest&&k==m))continue;
        /* Only a whole isolated marked cycle may use the two
           inequalities at depth 675/1000. An exposure inside a
           larger component does not have the same exterior. */
        if(range==23){
            if(p||k!=23)continue;
            printf("COUPLEDWIT41 index=%d cycle=23 slot=%d outside=18 unmarked_max=%d\n",
                   dg_ledger.total,j,biggest);
            return 1;
        }
        if(range==33&&!p&&(k==33||k==31||k==29||k==27||k==25)){
            printf("ALTERNATINGWIT41 index=%d slot=%d cycle=%d outside=%d unmarked_max=%d\n",
                   dg_ledger.total,j,k,41-k,biggest);
            return 1;
        }
        /* k>B or k=B<m. The exterior is compatible even on the cut.
           Use the two-incident-edge result, never a 20-line shadow. */
        if(m>=range&&(k>4*p+2||(p<=DG_P&&dg_ledger.strong[k][p]))){
            printf("%sPAIR41 index=%d slot=%d order=%d cycle=%d pairs=%d "
                   "outside=%d unmarked_max=%d method=%s\n",range==33?"ALTERNATING":"INCIDENT",
                   dg_ledger.total,
                   j,m,k,p,41-m,biggest,k>4*p+2?"arc":"exchange");
            return 1;
        }
    }
    return 0;
}
/* D5ExposedMeasures.md uses equal weights of total mass 139/100. */
static int dg_exposed_mass(void){return da_exposed_mass(0);}
/* An exposed edge uses two vertices of a set of (m+1)/2 with no
   other edge. Keep the remaining (m-3)/2 as lines, all singletons
   as lines, and each other odd component in its entirety. */
enum { DG_PENTAGON=298000 };
static int dg_exposed(const D5QSRow *row,int other,int copies){
    if((copies!=1&&(copies!=2||other!=5))||row->d!=1||
       row->r!=copies+1||row->s!=row->i+copies)return 0;
    for(int j=0;j<row->r;j++){
        int m=row->m[j],k=row->ring[j],pairs=(m-k)/2;
        if(k<5)continue;
        int groups=0;
        for(int t=0;t<row->r;t++)if(t!=j&&row->m[t]==other&&!row->ring[t])groups++;
        int common=row->i+(m-3)/2;
        if(groups!=copies||2*common!=38-copies*(1+other))continue;
        /* The incidence theorem is independent of the choice of
           outside witnesses. Never infer it from an ordinary lift. */
        int arc=k>4*pairs+2;
        if(!arc&&(pairs>DG_P||!dg_ledger.strong[k][pairs]))continue;
        if(copies==2){
            /* Independent --edge-pentagons 10 2 replay. The
               witnesses need only be common to ONE edge at a time. */
            if(common!=13)continue;
            printf("DOUBLEFIVEWIT41 index=%d slot=%d m=%d k=%d p=%d method=%s "
                   "singletons=%d other_lines=%d common=13 pentagons=2\n",
                   dg_ledger.total,j,m,k,pairs,arc?"arc":"exchanges",
                   row->i,(m-3)/2);
            return 1;
        }
        if(other==7){
            /* The seven is factor-critical. Use the independent
               common-line tests for a nice five and for a bare seven.
               The two exposed edges can have different witnesses. */
            printf("SEVENWIT41 index=%d slot=%d m=%d k=%d p=%d method=%s "
                   "singletons=%d other_lines=%d common=15\n",
                   dg_ledger.total,j,m,k,pairs,arc?"arc":"exchanges",
                   row->i,(m-3)/2);
            return 1;
        }
        const int pentagon=DG_PENTAGON;
        if(pentagon+139000<432000)continue;
        printf("EXPOSEDWIT41 index=%d slot=%d m=%d k=%d p=%d method=%s "
               "singletons=%d other_lines=%d mass=%d cap=432000\n",
               dg_ledger.total,j,m,k,pairs,arc?"arc":"exchanges",
               row->i,(m-3)/2,pentagon+139000);
        return 1;
    }
    return 0;
}
/* Called only after checking the whole index at k=7, q=3. Updating
   the sum and the fixed-code comparison are distinct uses of the same
   price. If both work, charge only the direct comparison. */
/* D5CoupledCycles.md. With no deleted vertices both marked
   sevens are isolated in the original graph. In particular
   every one of the 27 other vertices is compatible with both. */
/* With s=i every cut vertex is the exact antipode of a
   singleton, so it too is compatible with both marked cycles.
   Keep the published heptagon stage on its original s=i=0 domain. */
static int dg_coupled(const D5QSRow *row,int cycle){
    if(cycle==7&&row->d==1)return dg_window(row,23);
    if(row->d!=3||row->s!=row->i||(cycle==7&&row->s))return 0;
    int first=-1;
    for(int j=0;j<row->r;j++){
        if(row->m[j]!=cycle||row->ring[j]!=cycle)continue;
        if(first<0){first=j;continue;}
        if(cycle==7)printf("COUPLEDWIT41 index=%d cycle=7 slots=%d,%d outside=27\n",
                           dg_ledger.total,first,j);
        else printf("TWINSWIT41 index=%d cycle=5 slots=%d,%d outside=31 antipodes=%d\n",
                    dg_ledger.total,first,j,row->i);
        return 1;
    }
    return 0;
}
static int dg_heptagon(const D5QSRow *row,int before){
    int d=row->d,after=d5q_balance(row,D5_PRICE_HEPTAGON);
    if(after<before||before>0)return 0;
    dg_ledger.raised[d]+=after>before;
    int gone=after>0;
    if(gone){
        printf("HEPTAGONEXCESS41 index=%d prior=%d excess=%d\n",
               dg_ledger.total,before,after);
        dg_ledger.direct[d]++;
    }else if(after>before&&!dg_outside(row,D5_PRICE_HEPTAGON,0,&gone))return 0;
    dg_ledger.heptagon[d]+=gone;
    d5q_write_id(gone?"HEPTAGONCUT41":"HEPTAGONLIVE41",row);
    if(!gone&&dg_ledger.apply>=6){
        if(!dg_outside(row,D5_PRICE_HEPTAGON,1,&gone))return 0;
        dg_ledger.schur[d]+=gone;
        d5q_write_id(gone?"SCHURCUT41":"SCHURLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=7){
        if(!dg_outside(row,D5_PRICE_HEPTAGON,2,&gone))return 0;
        dg_ledger.sparse[d]+=gone;
        d5q_write_id(gone?"SPARSECUT41":"SPARSELIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=8){
        int linked=d5q_balance(row,D5_PRICE_LINK);
        if(linked<after)return 0;
        if(linked>0){
            printf("MARGINALEXCESS41 index=%d prior=%d excess=%d\n",dg_ledger.total,after,linked);
            dg_ledger.excess[d]++;
            gone=1;
        }else if(linked>after){
            if(!dg_outside(row,D5_PRICE_LINK,2,&gone))return 0;
            if(!gone&&!dg_outside(row,D5_PRICE_LINK,1,&gone))return 0;
        }
        dg_ledger.linked[d]+=gone;
        d5q_write_id(gone?"MARGINALCUT41":"MARGINALLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=9){
        gone=dg_window(row,33);
        dg_ledger.window[d]+=gone;
        d5q_write_id(gone?"ALTERNATINGCUT41":"ALTERNATINGLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=10){
        /* The separate rank-two and rank-three covering estimates are
           not needed for this transfer. Only the signed gap at 31 is. */
        gone=dg_window(row,31);
        dg_ledger.incident[d]+=gone;
        d5q_write_id(gone?"INCIDENTCUT41":"INCIDENTLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=11){
        if(!dg_matched(row,17,0,&gone))return 0;
        dg_ledger.matched[d]+=gone;
        d5q_write_id(gone?"MATCHEDCUT41":"MATCHEDLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=12){
        if(!dg_matched(row,15,0,&gone))return 0;
        dg_ledger.fifteen[d]+=gone;
        d5q_write_id(gone?"FIFTEENCUT41":"FIFTEENLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=13){
        for(int order=15;order<=27&&!gone;order+=2)
            if(!dg_matched(row,order,1,&gone))return 0;
        dg_ledger.rings[d]+=gone;
        d5q_write_id(gone?"RINGCUT41":"RINGLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=14){
        gone=dg_exposed(row,5,1);
        dg_ledger.exposed[d]+=gone;
        d5q_write_id(gone?"EXPOSEDCUT41":"EXPOSEDLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=15){
        if(!dg_matched(row,27,2,&gone))return 0;
        dg_ledger.ear[d]+=gone;
        d5q_write_id(gone?"EARCUT41":"EARLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=16){
        gone=dg_coupled(row,7);
        dg_ledger.coupled[d]+=gone;
        d5q_write_id(gone?"COUPLEDCUT41":"COUPLEDLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=17){
        gone=dg_coupled(row,5);
        dg_ledger.twins[d]+=gone;
        d5q_write_id(gone?"TWINSCUT41":"TWINSLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=18){
        /* Phase 18 requires the independent --five-seven-energy
           certificate. The parity proof for the seven is read here. */
        if(row->d==3&&!row->s&&!row->i){
            int five=-1,seven=-1;
            for(int j=0;j<row->r;j++)if(row->ring[j]==5){
                if(row->m[j]==5)five=j;
                if(row->m[j]==7)seven=j;
            }
            if(five>=0&&seven>=0){
                gone=1;
                printf("ENERGYWIT41 index=%d slots=%d,%d order=5,7 mark=5,5 outside=29\n",
                       dg_ledger.total,five,seven);
            }
        }
        dg_ledger.energy[d]+=gone;
        d5q_write_id(gone?"ENERGYCUT41":"ENERGYLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=19){
        /* This stage uses the independently verified --five-seven-rings
           theorem. A shortest nice cycle spanning its component is
           induced. No cut vertex is allowed in the exterior here. */
        if(row->d==3&&!row->s&&!row->i){
            int five=-1,seven=-1;
            for(int j=0;j<row->r;j++)if(row->ring[j]==row->m[j]){
                if(row->m[j]==5)five=j;
                if(row->m[j]==7)seven=j;
            }
            if(five>=0&&seven>=0){
                gone=1;
                printf("MIXRINGWIT41 index=%d slots=%d,%d order=5,7 mark=5,7 outside=29\n",
                       dg_ledger.total,five,seven);
            }
        }
        dg_ledger.mixed[d]+=gone;
        d5q_write_id(gone?"MIXRINGCUT41":"MIXRINGLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=20){
        gone=dg_exposed(row,7,1);
        dg_ledger.seven[d]+=gone;
        d5q_write_id(gone?"SEVENCUT41":"SEVENLIVE41",row);
    }
    if(!gone&&dg_ledger.apply>=21){
        gone=dg_exposed(row,5,2);
        dg_ledger.double_five[d]+=gone;
        d5q_write_id(gone?"DOUBLEFIVECUT41":"DOUBLEFIVELIVE41",row);
    }
    return 1;
}
static int dg_row(const D5QSRow *row){
    int d=row->d;
    if((d!=1&&d!=3)||row->r<1||row->r>8)return 0;
    dg_ledger.total++;
    dg_ledger.high+=row->min_high>0;
    if(d5q_balance(row,D5_PRICE_HIGHER)>0)return 1;
    dg_ledger.parent[d]++;
    int rank=row->i,pent=0,lines=row->i;
    for(int i=0;i<row->r;i++){
        int m=row->m[i],k=row->ring[i];
        if(m<5||m>DG_N||!(m&1)||k<0||k>m||(k&&(!(k&1)||k<5)))return 0;
        if(m==5){rank+=3;pent++;continue;}
        if(dg_lifted(m,k)){
            rank+=m/2;
            lines+=m/2;
        }
    }
    if(rank!=lines+3*pent)return 0;
    if(rank>20){
        dg_ledger.cut[d]++;
        printf("GAPWIT41 index=%d lines=%d pentagons=%d rank=%d\n",
               dg_ledger.total,lines,pent,rank);
        d5q_write_id("GAPCUT41",row);
    }else{
        d5q_write_id("GAPLIVE41",row);
        if(dg_ledger.apply){
            /* Exactly one nontrivial odd component. One representative
               of each isolated line supplies the outside witnesses. */
            int cut=0;
            if(d==1&&row->r==1&&2*row->i+row->m[0]==41){
                int k=row->ring[0],p=(row->m[0]-k)/2;
                cut=k>4*p+2||(k>=5&&p<=DG_P&&dg_ledger.strong[k][p]);
            }
            dg_ledger.excluded+=cut;
            d5q_write_id(cut?"EXCHANGECUT41":"EXCHANGELIVE41",row);
            if(!cut&&dg_ledger.apply>=2){
                int saved=0;
                if(d==1&&row->r==1&&2*row->i+row->m[0]==41){
                    int k=row->ring[0],p=(row->m[0]-k)/2;
                    saved=k>3*p+1||(k>=5&&p<=DG_P&&dg_ledger.shadow[k][p]);
                }
                dg_ledger.saved+=saved;
                d5q_write_id(saved?"SHADOWCUT41":"SHADOWLIVE41",row);
                if(!saved&&dg_ledger.apply>=3){
                    int before=d5q_balance(row,D5_PRICE_HIGHER);
                    int after=d5q_balance(row,D5_PRICE_GROUP);
                    if(after<before)return 0;
                    dg_ledger.improved[d]+=after>before;
                    dg_ledger.group[d]+=after>0;
                    if(after>0)printf("GROUPEXCESS41 index=%d prior=%d excess=%d\n",
                                      dg_ledger.total,before,after);
                    d5q_write_id(after>0?"GROUPCUT41":"GROUPLIVE41",row);
                    if(after<=0&&dg_ledger.apply>=4){
                        int outside=0;
                        if(!dg_outside(row,D5_PRICE_GROUP,0,&outside))return 0;
                        dg_ledger.outside[d]+=outside;
                        d5q_write_id(outside?"OUTSIDECUT41":"OUTSIDELIVE41",row);
                        if(!outside&&dg_ledger.apply>=5&&!dg_heptagon(row,after))return 0;
                    }
                }
            }
        }
    }
    return 1;
}
static int dg_transfer(void){
    if(dg_ledger.apply>=14&&!dg_exposed_mass())return 1;
    int rc=cnc_d5_qs_replay(dg_row);
    if(rc!=3||dg_ledger.total!=6059||dg_ledger.high!=468||
       dg_ledger.parent[1]!=2758||dg_ledger.parent[3]!=1304)return 1;
    int a=dg_ledger.cut[1],b=dg_ledger.cut[3];
    printf("GAP41 parent=4062 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
           a,b,2758-a,1304-b,4062-a-b);
    int e=dg_ledger.excluded;
    if(dg_ledger.apply)
        printf("EXCHANGE41 parent=%d excluded1=%d excluded3=0 left1=%d left3=%d left=%d\n",
               4062-a-b,e,2758-a-e,1304-b,4062-a-b-e);
    int u=dg_ledger.saved;
    if(dg_ledger.apply>=2)
        printf("SHADOW41 parent=%d excluded1=%d excluded3=0 left1=%d left3=%d left=%d\n",
               4062-a-b-e,u,2758-a-e-u,1304-b,4062-a-b-e-u);
    int g=dg_ledger.group[1],h=dg_ledger.group[3];
    if(dg_ledger.apply>=3)
        printf("GROUP41 parent=%d improved1=%d improved3=%d excluded1=%d excluded3=%d "
               "left1=%d left3=%d left=%d\n",
               4062-a-b-e-u,dg_ledger.improved[1],dg_ledger.improved[3],
               g,h,2758-a-e-u-g,1304-b-h,4062-a-b-e-u-g-h);
    int x=dg_ledger.outside[1],y=dg_ledger.outside[3];
    if(dg_ledger.apply>=4){
        if(2758-a-e-u-g!=2669||1304-b-h!=962)return 1;
        printf("OUTSIDE41 parent=3631 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               x,y,2669-x,962-y,3631-x-y);
    }
    int v=dg_ledger.heptagon[1],w=dg_ledger.heptagon[3];
    if(dg_ledger.apply>=5){
        if(x!=0||y!=287)return 1;
        printf("HEPTAGON41 parent=3344 improved1=%d improved3=%d direct=%d "
               "outside=%d excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               dg_ledger.raised[1],dg_ledger.raised[3],dg_ledger.direct[1]+dg_ledger.direct[3],
               v+w-dg_ledger.direct[1]-dg_ledger.direct[3],v,w,2669-v,675-w,3344-v-w);
    }
    int l=dg_ledger.schur[1],r=dg_ledger.schur[3];
    if(dg_ledger.apply>=6){
        if(v!=0||w!=38)return 1;
        int fixed=dg_ledger.fixed[1]+dg_ledger.fixed[3];
        int lifts=dg_ledger.lifted[1]+dg_ledger.lifted[3];
        printf("SCHUR41 parent=3306 fixed=%d singleton=%d lifted=%d "
               "excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               fixed,l+r-fixed-lifts,lifts,l,r,2669-l,637-r,3306-l-r);
    }
    int m=dg_ledger.sparse[1],n=dg_ledger.sparse[3];
    if(dg_ledger.apply>=7){
        if(l!=13||r!=204)return 1;
        int paired=dg_ledger.paired[1]+dg_ledger.paired[3];
        printf("SPARSE41 parent=3089 fixed=%d paired=%d excluded1=%d excluded3=%d "
               "left1=%d left3=%d left=%d\n",m+n-paired,paired,m,n,2656-m,433-n,3089-m-n);
    }
    int left=4062-(a+b+e+u+g+h+x+y+v+w+l+r+m+n);
    if(dg_ledger.apply>=8){
        if(m!=7||n!=209||left!=2873)return 1;
        int first=dg_ledger.linked[1],third=dg_ledger.linked[3];
        int direct=dg_ledger.excess[1]+dg_ledger.excess[3];
        left-=first+third;
        printf("MARGINAL41 parent=2873 direct=%d outside=%d excluded1=%d excluded3=%d "
               "left1=%d left3=%d left=%d\n",direct,first+third-direct,
               first,third,2649-first,224-third,left);
    }
    if(dg_ledger.apply>=9){
        if(dg_ledger.linked[1]||dg_ledger.linked[3]!=71||left!=2802)return 1;
        int f=dg_ledger.window[1],t=dg_ledger.window[3];
        left-=f+t;
        printf("ALTERNATING41 parent=2802 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               f,t,2649-f,153-t,left);
    }
    if(dg_ledger.apply>=10){
        if(dg_ledger.window[1]!=37||dg_ledger.window[3]||left!=2765)return 1;
        int f=dg_ledger.incident[1],t=dg_ledger.incident[3];
        left-=f+t;
        printf("INCIDENT41 parent=2765 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               f,t,2612-f,153-t,left);
    }
    if(dg_ledger.apply>=11){
        if(dg_ledger.incident[1]!=15||dg_ledger.incident[3]||left!=2750)return 1;
        int f=dg_ledger.matched[1],t=dg_ledger.matched[3];
        left-=f+t;
        printf("MATCHED41 parent=2750 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               f,t,2597-f,153-t,left);
    }
    if(dg_ledger.apply>=12){
        if(dg_ledger.matched[1]||dg_ledger.matched[3]!=77||left!=2673)return 1;
        int f=dg_ledger.fifteen[1],t=dg_ledger.fifteen[3];
        left-=f+t;
        printf("FIFTEEN41 parent=2673 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               f,t,2597-f,76-t,left);
    }
    if(dg_ledger.apply>=13){
        if(dg_ledger.fifteen[1]||dg_ledger.fifteen[3]!=18||left!=2655)return 1;
        int f=dg_ledger.rings[1],t=dg_ledger.rings[3];
        left-=f+t;
        printf("RING41 parent=2655 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               f,t,2597-f,58-t,left);
    }
    if(dg_ledger.apply>=14){
        if(dg_ledger.rings[1]||dg_ledger.rings[3]!=27||left!=2628)return 1;
        int f=dg_ledger.exposed[1],t=dg_ledger.exposed[3];
        left-=f+t;
        printf("EXPOSED41 parent=2628 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               f,t,2597-f,31-t,left);
    }
    if(dg_ledger.apply>=15){
        if(dg_ledger.exposed[1]!=33||dg_ledger.exposed[3]||left!=2595)return 1;
        int f=dg_ledger.ear[1],t=dg_ledger.ear[3];
        left-=f+t;
        printf("EAR41 parent=2595 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               f,t,2564-f,31-t,left);
    }
    if(dg_ledger.apply>=16){
        if(dg_ledger.ear[1]||dg_ledger.ear[3]!=5||left!=2590)return 1;
        int f=dg_ledger.coupled[1],t=dg_ledger.coupled[3];
        left-=f+t;
        printf("COUPLED41 parent=2590 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               f,t,2564-f,26-t,left);
    }
    if(dg_ledger.apply>=17){
        if(dg_ledger.coupled[1]!=13||dg_ledger.coupled[3]!=5||left!=2572)return 1;
        int f=dg_ledger.twins[1],t=dg_ledger.twins[3];
        left-=f+t;
        printf("TWINS41 parent=2572 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               f,t,2551-f,21-t,left);
    }
    if(dg_ledger.apply>=18){
        if(dg_ledger.twins[1]||dg_ledger.twins[3]!=11||left!=2561)return 1;
        int f=dg_ledger.energy[1],t=dg_ledger.energy[3];
        left-=f+t;
        printf("ENERGY41 parent=2561 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               f,t,2551-f,10-t,left);
    }
    if(dg_ledger.apply>=19){
        if(dg_ledger.energy[1]||dg_ledger.energy[3]!=5||left!=2556)return 1;
        int f=dg_ledger.mixed[1],t=dg_ledger.mixed[3];
        left-=f+t;
        printf("MIXRING41 parent=2556 excluded1=%d excluded3=%d left1=%d left3=%d left=%d\n",
               f,t,2551-f,5-t,left);
    }
    if(dg_ledger.apply>=20){
        if(dg_ledger.mixed[1]||dg_ledger.mixed[3]!=5||left!=2551)return 1;
        int f=dg_ledger.seven[1],t=dg_ledger.seven[3];
        if(t)return 1;
        left-=f;
        printf("SEVEN41 parent=2551 excluded1=%d excluded3=0 left1=%d left3=0 left=%d\n",f,left,left);
    }
    if(dg_ledger.apply>=21){
        if(dg_ledger.seven[1]!=36||dg_ledger.seven[3]||left!=2515)return 1;
        int f=dg_ledger.double_five[1],t=dg_ledger.double_five[3];
        if(t)return 1;
        left-=f;
        printf("DOUBLEFIVE41 parent=2515 excluded1=%d excluded3=0 left1=%d left3=0 left=%d\n",f,left,left);
    }
    return fflush(stdout)||ferror(stdout)||left<0?1:left?3:0;
}
#endif
