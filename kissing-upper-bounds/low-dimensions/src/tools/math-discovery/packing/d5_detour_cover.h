/* The input is a sorted projection of the ordered placements. This count
   is relative to that file. The parent proof owns the list of IDs. */
#ifndef D5_DETOUR_COVER_H
#define D5_DETOUR_COVER_H
#include <stdint.h>
#include <stdio.h>
#include <string.h>
typedef struct {unsigned rows[42][21],total,groups,sole[21];} D5Detours;
static inline int d5_detour_field(char **pos,char sep,int (*read_number)(const char*)){
    char *a=*pos,*b=strchr(a,sep);
    if(!b||a==b||b-a>2||*a<'0'||*a>'9'||
       (b-a==2&&(*a=='0'||a[1]<'0'||a[1]>'9')))return -1;
    *b=0;*pos=b+1;
    return read_number(a);
}
typedef struct {int s,i,r,m[8],ring[8];} D5Placement;
/* A graph-only obstruction to inferring a twentieth line from the
   cut and the shortest nice cycle. Two odd rings surround a pivot. */
static inline void d5_twin(uint64_t *g,int n,int k){
    for(int i=0;i<n;++i)g[i]=0;
    for(int i=0;i<k;++i)g[i]|=UINT64_C(1)<<((i+1)%k);
    for(int i=k+1;i<n;++i)g[i]|=UINT64_C(1)<<(i+1==n?k+1:i+1);
    g[k]=(UINT64_C(1)<<0)|(UINT64_C(1)<<(k-2))|(UINT64_C(1)<<(k+1))|(UINT64_C(1)<<(k+3));
    g[k+2]|=(UINT64_C(1)<<(k-3))|(UINT64_C(1)<<(k-1));
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)
        if(g[i]>>j&1u)g[j]|=UINT64_C(1)<<i;
}

static inline int d5_detour_row(D5Detours *out,char *row,int (*num)(const char*),D5Placement *place){
    if(strncmp(row,"d=1 s=",6))return 0;
    char *a=row+6;
    int s=d5_detour_field(&a,' ',num);
    if(s<0||s>20||strncmp(a,"i=",2))return 0;
    a+=2;
    int i=d5_detour_field(&a,' ',num);
    if(i<0||s<i||s-i>=8||strncmp(a,"parts=",6))return 0;
    a+=6;
    int r=s-i+1,n=s+i,mark=0,p=0;
    int *m=place->m;
    place->s=s;place->i=i;place->r=r;
    for(int j=0;j<r;j++){
        m[j]=d5_detour_field(&a,j+1==r?' ':',',num);
        if(m[j]<5||m[j]>41||!(m[j]&1)||(j&&m[j-1]>m[j]))return 0;
        n+=m[j];
    }
    if(n!=41||strncmp(a,"rings=",6))return 0;
    a+=6;
    for(int j=0;j<r;j++){
        int k=d5_detour_field(&a,j+1==r?'\n':',',num);
        place->ring[j]=k;
        if(!k)continue;
        if(mark||k<5||!(k&1)||k>m[j])return 0;
        mark=k;p=(m[j]-k)/2;
    }
    if(!mark||*a||out->total>=6059)return 0;
    if(!out->rows[mark][p]++)++out->groups;
    if(s==i)++out->sole[i];
    ++out->total;
    return 1;
}
#endif
