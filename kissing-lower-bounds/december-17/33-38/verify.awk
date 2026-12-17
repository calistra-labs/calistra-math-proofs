# Independent check of the signed construction. 33..37 use the
# generators and translations in H. Park, doi:10.5281/zenodo.25262138.
function require(ok,msg){if(!ok){print "FAIL",FILENAME,FNR,msg;exit 2}}
function weight(x){return wt[and(x,65535)]+wt[and(rshift(x,16),65535)]+wt[rshift(x,32)]}
function appendrow(g,x) {gen[g,++nr[g]]=x}
function beginspace(){delete pv; delete basis;rank=0}
function push(x,    i) {
  for(i=39;i>=0 && x;i--)if(and(x,bit[i])) {
    if(!pv[i]){pv[i]=x;basis[++rank]=x;return}
    x=xor(x,pv[i])
  }
}
function span(g,msk,    i){for(i=1;i<=nr[g];i++)push(and(gen[g,i],msk))}
function weights(tr,msk,    x,i,w){
  minw=1000;maxw=0;x=and(tr,msk)
  require(rank<=23,"unexpected rank")
  for(i=0;i<bit[rank];i++){
    if(i)x=xor(x,basis[lb[xor(i,i-1)]])
    if(i || !self){
      w=weight(x);if(w<minw)minw=w;if(w>maxw)maxw=w
    }
  }
  words+=bit[rank]
}
function blocks(g,skip,    k,j,m,f,u) {
  f=-1
  for(j=0;j<4;j++)if(j!=skip){
    appendrow(g,255*byte[j]);support[g]+=255*byte[j]
    if(f>=0){for(k=1;k<=3;k++)appendrow(g,U[k]*(byte[j]+byte[f]))}else f=j
  }
  for(k=0;k<(skip<0?4:3);k++){
    m=0
    for(j=0;j<4;j++)if(j!=skip && (skip>=0 || j!=k))m+=byte[j]
    appendrow(g,W[k]*m)
  }
}
function extra(j,a,b,h,t,    g,sg) {
  for(sg=1;sg>=-1;sg-=2){
    g=++nf;blocks(g,j);shift[g]=(sg==1?h:t);twice[g]=bit[a]+bit[b]
    fixed[g,a]=2;fixed[g,b]=2*sg
  }
}
function form(n,    i,j,g,k,w,x,y,h,mask,ord,count,order){
  U[1]=169;U[2]=156;U[3]=135
  W[0]=204;W[1]=170;W[2]=240;W[3]=150
  nf=1
  if(n>=33 && n<=38)blocks(1,-1)
  if(n==33){
    g=++nf;blocks(g,0);shift[g]=strtonum("0x66cc0000")
    twice[g]=bit[0]+bit[32];fixed[g,0]=fixed[g,32]=2
  }
  if(n==38){
    extra(0,32,37,strtonum("0x00030600"),strtonum("0x00031d00"))
    extra(0,33,36,strtonum("0x00032800"),strtonum("0x00033300"))
    extra(0,34,35,strtonum("0x00034b00"),strtonum("0x00035000"))
    extra(1,33,37,strtonum("0x00060003"),strtonum("0x00060018"))
    extra(1,34,32,strtonum("0x0006002d"),strtonum("0x00060036"))
    extra(1,35,36,strtonum("0x0006004e"),strtonum("0x00060055"))
    extra(2,34,37,strtonum("0x00000509"),strtonum("0x00000512"))
    extra(2,35,33,strtonum("0x00000527"),strtonum("0x0000053c"))
    extra(2,36,32,strtonum("0x00000544"),strtonum("0x0000055f"))
    extra(3,35,37,strtonum("0x00000903"),strtonum("0x00000918"))
    extra(3,36,34,strtonum("0x0000092d"),strtonum("0x00000936"))
    extra(3,32,33,strtonum("0x0000094e"),strtonum("0x00000955"))
  }else if(n==36 || n==37){
    extra(0,32,33,strtonum("0x00030600"),strtonum("0x00031d00"))
    extra(0,34,35,strtonum("0x00032800"),strtonum("0x00033300"))
    extra(1,32,34,strtonum("0x00090003"),strtonum("0x00090018"))
    extra(1,33,35,strtonum("0x0009002d"),strtonum("0x00090036"))
    if(n==36){
      extra(2,32,35,strtonum("0x00000509"),strtonum("0x00000512"))
      extra(2,33,34,strtonum("0x00000527"),strtonum("0x0000053c"))
    }else{
      extra(2,32,35,strtonum("0x00000509"),strtonum("0x00000512"))
      extra(2,33,36,strtonum("0x00000527"),strtonum("0x0000053c"))
      extra(3,32,36,strtonum("0x00000a05"),strtonum("0x00000a1e"))
      extra(3,33,34,strtonum("0x00000a2b"),strtonum("0x00000a30"))
    }
  }else{
  if(n>=34 && n<=36)extra(0,32,33,strtonum("0x66cc0000"),strtonum("0xf0cc0000"))
  if(n==35 || n==36)extra(1,32,34,strtonum("0x66aa0000"),strtonum("0xf0aa0000"))
  if(n==35)extra(2,33,34,strtonum("0xaa00f000"),strtonum("0x3c00f000"))
  if(n==36){
    extra(0,34,35,strtonum("0xcc660000"),strtonum("0x5a660000"))
    extra(1,33,35,strtonum("0xaa660000"),strtonum("0x3c660000"))
  }
  }
}
function dense(n,    i,j,g,k,dot,msk,m,s){
  form(n)
  for(i=1;i<=nf;i++){
    require(weight(support[i])+4*weight(twice[i])==32 && !and(support[i],twice[i]),"norm")
    require(!and(shift[i],xor(bit[n]-1,support[i])),"coset")
    for(j=1;j<=i;j++){
      self=(i==j);msk=and(support[i],support[j]);m=weight(msk)
      beginspace();span(i,msk);if(!self)span(j,msk)
      weights(xor(shift[i],shift[j]),msk);densepairs++
      dot=0;for(k=0;k<n;k++)dot+=fixed[i,k]*fixed[j,k]
      if(self){
        require(rank==nr[i] && minw>=8,"intra-bank distance")
        if(twice[i])require(2*maxw-m-dot<=16,"opposite tails")
        dcount+=bit[rank]*(twice[i]?2:1)
      }else{
        if(n!=33)require(!and(support[i],twice[j]) && !and(support[j],twice[i]),"overlap")
        else require(j==1 && i==2 && fixed[2,0]==fixed[2,32],"split not orthogonal")
        require(m-2*minw+dot<=16 && 2*maxw-m-dot<=16,"cross-bank distance")
      }
    }
  }
  if(n==33)support[1]+=bit[32]
  require(dcount==denseN[n],"dense count")
  print "DENSE",n,dcount,"family pairs",densepairs,"xor words",words
}
BEGIN{
  for(k=0;k<=40;k++)bit[k]=2^k
  for(k=0;k<4;k++)byte[k]=2^(8*k)
  for(k=1;k<=40;k++)lb[bit[k]-1]=k
  for(k=1;k<65536;k++)wt[k]=wt[int(k/2)]+(k%2)
  denseN[33]=139264;denseN[34]=147456;denseN[35]=180224;denseN[36]=229376;denseN[37]=262144;denseN[38]=327680
  base[33]=374784;base[34]=403752;base[35]=456160;base[36]=526424;base[37]=561316;base[38]=662556
}
function checkload(mark,hub,   j,cost) {
  for(j=1;j<=nf;j++){
    cost=weight(and(mark,support[j]))+2*weight(and(mark,twice[j]))
    if(hub)cost+=2*(!!and(hub,support[j])+2*!!and(hub,twice[j]))
    require(cost<=8,"sign support")
    interfaces++
  }
}
BEGINFILE{
  d=ARGV[ARGIND];sub(/^.*_/,"",d);d+=0
  require(d>=33 && d<=38,"dimension")
  delete gen;delete nr;delete support;delete twice;delete fixed;delete shift;delete used;delete edges;delete hub;delete leaf;delete oct
  halves=0;words=dcount=densepairs=stars=edgeCount=octads=interfaces=0
  dense(d)
}
NF==1 || (NF==2 && $1=="H"){
  require(!stars && $NF~/^[0-9a-f]{9,10}$/,"octad syntax")
  x=strtonum("0x"$NF)
  require(weight(x)==8 && x<bit[d],"octad range")
  oct[++octads]=x
  if(NF==2){
    require(d==33 && and(x,1) && and(x,bit[32]),"split")
    # 0 and 32 must have opposite signs. Their fixed terms cancel
    # in the extra family. The other six entries contribute at most 6.
    # Against the split family the bound is 6 + sqrt(2) < 8.
    halves++
  }else checkload(x,0)
  z=0;for(i=0;i<d;i++)if(and(x,bit[i]))m[++z]=bit[i]
  for(i=1;i<=8;i++)for(j=i+1;j<=8;j++)for(k=j+1;k<=8;k++)require(!used[x-m[i]-m[j]-m[k]]++,"octad conflict")
  next
}
{
  require(NF==5,"bank syntax")
  for(i=1;i<=5;i++)require($i~/^([0-9]|[1-3][0-9])$/ && $i<d,"bank index")
  x=bit[$1];y=0
  for(i=2;i<=5;i++){
    require(!and(bit[$i],x+y),"repeat axis")
    y+=bit[$i]
    ee=x+bit[$i];if(!edges[ee]++)edgeCount++
  }
  checkload(y,x)
  for(i=1;i<=octads;i++)require(2*!!and(oct[i],x)+weight(and(oct[i],y))<=4,"octad-star")
  for(i=1;i<=stars;i++)require(4*(hub[i]==x)+2*!!and(hub[i],y)+2*!!and(leaf[i],x)+weight(and(leaf[i],y))<=4,"star-star")
  hub[++stars]=x;leaf[stars]=y
}
ENDFILE{
  roots=2*d*(d-1)-4*edgeCount
  pts=dcount+128*octads-64*halves+16*stars+roots
  require(pts>=base[d],"below target")
  print "PASS",d,pts,"gain",pts-base[d],"octads",octads,"half",halves,"banks",stars,"roots",roots,"covered5",length(used),"interfaces",interfaces
}
