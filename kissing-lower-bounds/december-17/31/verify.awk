# Independent exact replay of all changed regular rows.
# ROLES: delta text, uncompressed points.npy, uncompressed extra.npy.
function fail(s){failed=1;print "FAIL",s,FILENAME,FNR >"/dev/stderr";exit 2}
function reject(a,b, c){c=64-a
 if(b==0)return c<0
 return b>0?(c<0 || 2*b*b>c*c):(c<0 && 2*b*b<c*c)
}
function pair(i,t,  j,k,a,b) {
 a=b=0
 for(j=1;j<=nz[i];j++){
  k=pos[i,j]
  if(k<=24)a+=q[i,k]*p[k];else b+=q[i,k]*p[k]*(k==31?2:1)
 }
 if(t?reject(a,b):a+b>64)fail("contact")
 checks++
}
BEGIN{for(i=0;i<256;i++)value[sprintf("%c",i)]=(i>=128?i-256:i)}
BEGINFILE{RS=ARGIND==1?"\n":".{128}"}
ARGIND==1{
 if(FNR==1){
  if(!match($0,/^LEECH_Q31_RECORD dim=31 N0=251942 total=([0-9]+) delta=\+([0-9]+) delEq=([0-9]+) delTl=([0-9]+) add=([0-9]+)$/,h))fail("header")
  n=h[1]+0;gain=h[2]+0;neq=h[3]+0;r=neq+h[4];m=h[5]+0
  if(n!=251942+gain || gain!=m-r || gain<=0)fail("gain")
  next
 }
 if(NF!=32 || $1!=(FNR<=1+neq?"DEL_EQ":FNR<=1+r?"DEL_TL":"ADD_PT"))fail("row")
 key="";norm=tail=0
 for(k=1;k<=31;k++){
   x=$(k+1);if(x!~/^-?[0-9]+$/ || x< -11 || x>11)fail("coordinate")
   p[k]=x+0
   key=key sprintf("%c",(x+256)%256)
   norm+=x*x*(k==31?2:1)
   if(k>24)tail+=x*x
 }
 if(norm!=128 || (key in used))fail("norm or duplicate")
 used[key]=1
 if($1=="ADD_PT"){
  for(i=1;i<=kept;i++)pair(i,0)
  ++kept
  for(k=1;k<=31;k++)if(p[k]){q[kept,k]=p[k];pos[kept,++nz[kept]]=k}
 }else{
  if((!tail)!=($1=="DEL_EQ"))fail("layer")
  del[key]=1
 }
 next
}
FNR==1{
 if(RT!~/NUMPY/ || RT!~/[|]i1/ || RT!~/False/ || RT!~(ARGIND==2?"250150, 31":"1792, 31"))fail("npy")
 RS=".{31}";next
}
{
 if(length(RT)!=31 || length($0))fail("record size")
 if(ARGIND==2 && RT in del){delete del[RT];next}
 t=(ARGIND==3);norm=0
 for(k=1;k<=31;k++){
  p[k]=x=value[substr(RT,k,1)]
  norm+=x*x*(k==31?2:1)*(t && k>24?2:1)
 }
 if(norm!=128)fail("retained norm")
 for(i=1;i<=kept;i++)pair(i,t)
 retained++
}
ENDFILE{if(FNR-1!=(ARGIND==1?r+m:(ARGIND==2?250150:1792)))fail("size")}
END{if(failed)exit 2
 if(length(del)||retained+kept!=n||checks!=m*(n-m)+m*(m-1)/2 || ARGIND!=3)fail("coverage")
 print "PASS",n,"gain",gain,"removed",r,"added",m,"retained",retained,"checked changed pairs",checks
}
