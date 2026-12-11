// Portable C++20 verifier for the two finite instances in the seven-layer paper.
// No certificate reader, search log, project library, or numerical dependency.
#include <stdint.h>
#include <stdio.h>
#include <string.h>
namespace {
constexpr int maxN=1967;
unsigned char adj[maxN][maxN], square[282];
int prime, order;
uint64_t nodes;
bool clique(const int* list,int count,int need,int col){
 ++nodes;if(need==0)return true;if(count<need)return false;if(need==1)return true;
 int rest[maxN];
 for(int i=0;i<=count-need;i++){
   int used=0;for(int j=i+1;j<count;j++)if(adj[list[i]][list[j]]==col)rest[used++]=list[j];
   if(used>=need-1 && clique(rest,used,need-1,col))return true;}
 return false;
}
bool contains(int col,int size,int &orbits){
 if(size<2)return true;
 int non=2;while(non<prime&&square[non])non++;
 const int rep[]={0,1,non};int common[maxN];orbits=0;nodes=0;
 // Translations fix the first vertex at (0,0). Square multipliers fixing it
 // are transitive on nonzero squares and on nonsquares in each layer.
 for(int i=0;i<7;i++)for(int x:rep){int u=i*prime+x;
  if(!u||adj[0][u]!=col)continue;++orbits;int n=0;
  for(int j=1;j<order;j++)if(j!=u&&adj[0][j]==col&&adj[u][j]==col)common[n++]=j;
  if(clique(common,n,size-2,col))return true;}return false;
}
}
int main(int argc,char**argv){
 if(argc!=2||(strcmp(argv[1],"101")&&strcmp(argv[1],"281")))return 2;
 prime=!strcmp(argv[1],"101")?101:281;order=prime*7;
 for(int i=1;i<prime;i++)square[(i*i)%prime]=1;
 const unsigned char rule[4][3]={{0,1,2},{1,0,0},{1,2,1},{0,1,2}};
 for(int i=0;i<order;i++){adj[i][i]=3;
  for(int j=i+1;j<order;j++){int d=j/prime-i/prime;if(d>3)d=7-d;
   int x=(j%prime-i%prime+prime)%prime;adj[i][j]=adj[j][i]=rule[d][x==0?0:(square[x]?1:2)];}}
 const int k[]={3,prime==101?7:9,prime==101?7:9};
 for(int c=0;c<3;c++){int orbits=0;bool found=contains(c,k[c],orbits);
  printf("FORBIDDEN\t%d\t%d\t%d\t%d\t%s\t%llu\n",prime,c,k[c],orbits,found?"FOUND":"ABSENT",(unsigned long long)nodes);if(found)return 1;
  bool smaller=contains(c,k[c]-1,orbits);printf("CONTROL\t%d\t%d\t%d\t%s\n",prime,c,k[c]-1,smaller?"PRESENT":"ABSENT");}
 return 0;
}
