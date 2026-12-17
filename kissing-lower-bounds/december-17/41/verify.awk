# Check the 41-dimensional extension with exact integer arithmetic.
# The 40-dimensional minimum and the lists of shell maxima are inputs.
function insist(b,k){if(!b){print "FAIL",k,"at",NR >"/dev/stderr";bad=1;exit 2}}
function det(A,n,   i,j,k,D,P,z,h) {
 for(i=1;i<=n;i++)for(j=1;j<=n;j++){insist(A[i,j]==A[j,i],"symmetry");D[i,j]=A[i,j]}
 h=1
 for(k=1;k<=n;k++){
   P=D[k,k];insist(P>0,"positivity")
   for(i=k+1;i<=n;i++)for(j=k+1;j<=n;j++){
     z=P*D[i,j]-D[i,k]*D[k,j]
     insist(z%h==0,"exact division")
     D[i,j]=int(z/h)
   }
   h=P
 }
 return h
}
function sep(x,s){return x<=0||x*x<=s}
function rem(x){return (x%18+18)%18}
$1=="M40Q1"{insist(NF==9&&!nh++,"free axes");for(j=1;j<=8;j++)kstart[j]=$(j+1)+1;next}
$1=="T"{insist(nh==1&&$2>0&&$2<6561&&$3>0&&!($2 in occ),"shell class");occ[$2]=$3;nt+=$3;next}
function delta(i,j,    k,q,z,a,b){
 z=0
 for(k=8;k>=1;k--){
  a=v[i,kstart[k]]
  b=j?v[j,kstart[k]]:0
  z=3*z+((a-b+3)%3)
 }
 return z
}
$1=="G"{
 i=$2+1;insist(i==++ng&&NF==42,"metric")
 for(k=1;k<=40;k++)G[i,k]=$(2+k)+0
 next
}
$1=="F"{
 i=$2+1;insist(i==++nf&&NF==52&&ng==40&&$4>0,"family")
 for(k=1;k<=6;k++)insist($(k+4)==0,"head")
 insist($11==$12,"span")
 h[i]=$12+0;r[i]=$3+0;pop[i]=$4+0
 f[i]=16*r[i]+2*h[i]*h[i]
 insist(f[i]<=288,"cap")
 for(k=1;k<=40;k++)v[i,k]=$(k+12)+0
 val=0
 for(k=1;k<=40;k++){
  w=0;for(j=1;j<=40;j++)w+=G[k,j]*v[i,j]
  insist(w%3==0,"kernel");u[i,k]=w;val+=w*v[i,k]
 }
 insist(rem(val-3*r[i])==0,"residue norm")
 if(r[i]==10)insist(occ[delta(i,0)]==pop[i],"multiplicity")
 for(j=1;j<=i;j++){
  s=0;eq=1
  for(k=1;k<=40;k++){s+=v[j,k]*u[i,k];if((v[i,k]-v[j,k])%3)eq=0}
  z=eq?(j!=i&&r[j]==r[i]?0:54):30+rem(3*(r[i]+r[j])-2*s-30)
  l=16*(3*(r[i]+r[j])-z)+12*h[i]*h[j]
  if(!sep(l,9*f[i]*f[j])){
   if(z!=30||!sep(l-16*18,9*f[i]*f[j]))insist(0,"family gap " i " " j)
   insist(!(delta(i,j) in occ),"occupied class " i " " j);need++
  }
  fp++
 }
 n+=pop[i];next
}
$1=="C"{insist(ng==40&&nf==151&&++nc==1&&$2==41&&$3==4&&$4==n&&$5==0&&$6==0,"count")
 q=$7+0;total=$8+0;insist(q>5&&q+n==total,"positive improvement");next
}
$1=="R"{
 i=++nr;insist(i<=q&&NF==90&&$2==10,"ray")
 for(k=1;k<=6;k++)insist($(k+82)==0,"head support")
 insist($89==$90,"polar axis")
 t[i]=$90+0
 a=b=0
 for(k=1;k<=40;k++){
  x[i,k]=$(42+k)+0
  w=m=0
  for(j=1;j<=40;j++){w+=G[k,j]*$(2+j);m+=G[k,j]*$(42+j)}
  insist(w%3==0,"anchor class")
  a+=w*$(2+k);b+=m*x[i,k];g[i,k]=m
 }
 insist(a==30&&b>0,"anchor norm")
 norm[i]=b+6*t[i]*t[i]
 for(j=1;j<i;j++){
  y=6*t[i]*t[j]
  for(k=1;k<=40;k++)y+=g[i,k]*x[j,k]
  insist(sep(2*y,norm[i]*norm[j]),"new pair");np++
 }
 print "RAY",i,"body norm",b,"head",t[i],"norm",norm[i]
 next
}
$1=="[M40-SHELL]"{
 i=$2+1;insist(i==++ns&&i<=nf&&$3==pop[i]&&NF==4+q,"shell")
 for(j=1;j<=q;j++){
  high=$(4+j)+0
  y=4*high+6*t[j]*h[i]
  insist(sep(2*y,3*norm[j]*f[i]),"cap " i " " j)
  ncaps++;pairs+=pop[i]
 }
 next
}
{insist(0,"unrecognized row")}
END{
 if(bad)exit 2
 insist(nt==30240&&length(occ)==1904&&need==2266&&ng==40&&nf==151&&ns==nf&&nr==q&&n==1460064&&fp==11476&&ncaps==151*q&&np==q*(q-1)/2,"coverage")
 d=det(G,40);insist(d==6561,"determinant")
 print "GRAM",d,"FAMILIES",fp,"required holes",need+0
 print "PASS 41D base",n,"added",q,"total",total,"maxima",ncaps,"represented products",pairs,"new pairs",np
}

