// Standalone supplement for three-colour (4,4,6) witnesses, 2 <= n <= 256.
// C++20. Uses the C standard library only. No search-program code or certificate metadata.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifdef CALISTRA_MAPPED_INPUT
#include <MMapFileView.h>
#endif

namespace {
constexpr int cap=256, target[3]={4,4,6};
int n;
unsigned char edge[cap][cap];
uint64_t count_at[7];

// Standard builds read stdin. The optional fleet adapter reads the same bytes
// from a named file through the host's immutable memory mapping.
struct Input {
    const unsigned char* data=nullptr;
    size_t size=0, pos=0;
    int get() { return data ? (pos<size ? data[pos++] : EOF) : fgetc(stdin); }
    bool bad() const { return !data && ferror(stdin); }
};
bool end_record(Input& f) {
    int c=f.get();
    if(c=='\r') { if(f.get()!='\n') return false; c=f.get(); }
    else if(c=='\n') c=f.get();
    return c==EOF && !f.bad();
}
void put(int i,int j,int c) { edge[i][j]=edge[j][i]=static_cast<unsigned char>(c); }
bool upper(Input& f) {
    for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) {
        int c=f.get()-'0';
        if(c<0 || c>2) return false;
        put(i,j,c);
    }
    return end_record(f);
}
int sextet(Input& f) { const int x=f.get(); return x>=63 && x<=126 ? x-63 : -1; }
int order6(Input& f) {
    const int a=sextet(f); if(a!=63) return a;
    const int x=sextet(f),y=sextet(f),z=sextet(f);
    if(x<0 || x==63 || y<0 || z<0) return -1;
    const int m=x*4096+y*64+z;
    return m>=63 ? m : -1;
}
bool graph6(Input& f) {
    memset(edge,3,sizeof edge);
    for(int c=0;c<3;++c) {
        if(c && f.get()!=',') return false;
        const int m=order6(f);
        if(m<2 || m>cap || (c && m!=n)) return false;
        n=m;
        int word=0,left=0;
        for(int j=1;j<n;++j) for(int i=0;i<j;++i) {
            if(!left) { word=sextet(f); if(word<0) return false; left=6; }
            if((word>>--left)&1) { if(edge[i][j]!=3) return false; put(i,j,c); }
        }
        if(word & ((1<<left)-1)) return false;
    }
    for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) if(edge[i][j]>=3) return false;
    return end_record(f);
}
void encode(FILE* f) {
    for(int c=0;c<3;++c) {
        if(c) fputc(',',f);
        if(n<63) fputc(63+n,f);
        else { fputc('~',f); fputc(63+(n>>12),f); fputc(63+((n>>6)&63),f); fputc(63+(n&63),f); }
        int word=0,bits=0;
        for(int j=1;j<n;++j) for(int i=0;i<j;++i) {
            word=2*word+(edge[i][j]==c);
            if(++bits==6) { fputc(63+word,f); word=0; bits=0; }
        }
        if(bits) fputc(63+(word<<(6-bits)),f);
    }
    fputc('\n',f);
}
// A call represents an increasing prefix and an ordered list of all its
// common neighbours above the prefix. Every clique has exactly one such path.
void extend(int c,int depth,const int* candidate,int size) {
    for(int u=0;u<size;++u) {
        ++count_at[depth+1];
        if(depth+1==target[c]) continue;
        int next[cap],s=0;
        for(int v=u+1;v<size;++v)
            if(edge[candidate[u]][candidate[v]]==c) next[s++]=candidate[v];
        if(s) extend(c,depth+1,next,s);
    }
}
void count_colour(int c) {
    int vertices[cap];
    for(int v=0;v<n;++v) vertices[v]=v;
    memset(count_at,0,sizeof count_at);
    extend(c,0,vertices,n);
}
int review() {
    bool ok=true;
    for(int c=0;c<3;++c) {
        count_colour(c);
        printf("n=%d colour=%d",n,c);
        for(int j=2;j<=target[c];++j)
            printf(" K%d=%llu",j,static_cast<unsigned long long>(count_at[j]));
        putchar('\n');
        if(count_at[target[c]]) ok=false;
    }
    return ok ? 0 : 1;
}
bool selftest() {
    constexpr uint64_t choose[7]={1,6,15,20,15,6,1};
    for(int planted=0;planted<3;++planted) {
        n=6;
        for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) put(i,j,planted);
        for(int c=0;c<3;++c) {
            count_colour(c);
            for(int j=2;j<=target[c];++j)
                if(count_at[j]!=(c==planted?choose[j]:0)) return false;
        }
    }
    return true;
}
}
int main(int argc,char** argv) {
    if(argc==2 && !strcmp(argv[1],"--self-test")) {
        if(!selftest()) return 1;
        puts("PASS: every clique count on three monochromatic K6 inputs"); return 0;
    }
    if(argc<2) return 2;
    const bool g=!strcmp(argv[1],"--graph6");
    const bool e=!strcmp(argv[1],"--export");
    const bool u=!strcmp(argv[1],"--upper");
    const int expected=g ? 2 : 3;
    if((!g && !e && !u) || (argc!=expected && argc!=expected+1)) {
        fputs("usage: verify --upper N | --export N | --graph6 | --self-test (redirect stdin)\n",stderr); return 2;
    }
    if(!g) {
        char* rest=nullptr; const long m=strtol(argv[2],&rest,10);
        if(!*argv[2] || *rest || m<2 || m>cap) return 2;
        n=static_cast<int>(m);
    }
    Input f;
#ifdef CALISTRA_MAPPED_INPUT
    MMapFile backing;
    if(argc==expected+1) {
        if(!backing.openSnapshot(argv[expected]) || !backing.size()) return 2;
        f.data=backing.data(); f.size=backing.size();
    }
#else
    if(argc!=expected) { fputs("redirect the input file on stdin\n",stderr); return 2; }
#endif
    const bool valid=g ? graph6(f) : upper(f);
    if(!valid) { fputs("invalid or incomplete colouring\n",stderr); return 2; }
    if(e) { encode(stdout); return fflush(stdout)==0 ? 0 : 2; }
    return review();
}
