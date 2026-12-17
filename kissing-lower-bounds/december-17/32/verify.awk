# Dense family in the coordinate order of H. Park (doi:10.5281/zenodo.25262138).
function require(ok,msg){if(!ok){print "FAIL",FILENAME,FNR,msg;exit 2}}
function weight(x){return wt[and(x,65535)]+wt[and(rshift(x,16),65535)]+wt[rshift(x,32)]}
function add(x,  y) {
  y=x
  for(i=31;i>=0 && y;i--)if(and(y,bit[i])){
    if(!pivot[i]){pivot[i]=y;basis[++rank]=x;return}
    y=xor(y,pivot[i])
  }
  require(0,"dependent generator")
}
function dense(   U,W,j,k,t,w,x,mn) {
  U[1]=169;U[2]=156;U[3]=135
  W[0]=204;W[1]=170;W[2]=240;W[3]=150
  delete pivot;delete basis;rank=0
  for(j=0;j<4;j++){
    add(255*byte[j])
    if(j)for(k=1;k<=3;k++)add(U[k]*(byte[j]+1))
  }
  for(k=0;k<4;k++)add(W[k]*(16843009-byte[k]))
  require(rank==17,"rank")
  mn=33;x=0;dcount=bit[rank]
  for(t=1;t<dcount;t++){
    x=xor(x,basis[lb[xor(t,t-1)]])
    w=weight(x);if(w<mn)mn=w
  }
  require(mn>=8,"dense distance")
  print "DENSE",dcount,"rank",rank,"minimum_distance",mn
}
BEGIN{
  for(k=0;k<=40;k++)bit[k]=2^k
  for(k=0;k<4;k++)byte[k]=2^(8*k)
  for(k=1;k<=40;k++)lb[bit[k]-1]=k
  for(k=1;k<65536;k++)wt[k]=wt[int(k/2)]+(k%2)
  base[32]=352992
}
BEGINFILE{
  d=32
  delete used;delete seen;delete sup;delete neg
  octads=oriented=0
  dense()
}
function parse(a,   x) {
  require(a~/^[0-9a-f]{10}$/,"hex syntax")
  x=strtonum("0x"a);require(x<bit[d],"axis range");return x
}
function octad(x,fill,   i,j,k,q,z,m) {
  require(weight(x)==8,"octad weight")
  z=0;for(i=0;i<d;i++)if(and(x,bit[i]))m[++z]=bit[i]
  for(i=1;i<=8;i++)for(j=i+1;j<=8;j++)for(k=j+1;k<=8;k++){
    q=x-m[i]-m[j]-m[k]
    require(!(q in used),"overlap with full")
    if(fill)used[q]=1
  }
}
NF==1{
  require(!oriented,"full must precede X")
  octad(parse($1),1);octads++
  next
}
{
  require(NF==3 && $1=="X","oriented syntax")
  s=parse($2);p=parse($3)
  if(!seen[s]++)octad(s,0)
  require(and(p,s)==p,"outside support")
  for(j=1;j<=oriented;j++){
    v=and(s,sup[j])
    require(weight(v)-2*weight(and(v,xor(p,neg[j])))<=4,"oriented dot")
  }
  sup[++oriented]=s;neg[oriented]=p
}
ENDFILE{
  roots=2*d*(d-1)
  pts=dcount+128*octads+oriented+roots
  require((!target || pts==target) && pts>=base[d] && length(used)==56*octads,"below target or bad count")
  print "PASS",FILENAME,d,pts,"gain",pts-base[d],"full",octads,"covered5",length(used),"oriented",oriented,"X_supports",length(seen),"X_pairs",oriented*(oriented-1)/2,"roots",roots
}
