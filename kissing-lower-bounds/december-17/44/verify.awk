# Standalone integer cross-check of a 44D section given the source shell
# formulas and the direct maxima receipt. Run with LC_ALL=C gawk -M.
function insist(b,k){if(!b){print "FAIL",k,"at",NR >"/dev/stderr";bad=1;exit 2}}
function mod(x){return (x%324+324)%324}
function key(a,b,c,d){return sprintf("k%03d%03d%03d%03d",mod(a),mod(b),mod(c),mod(d))}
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
function classes(   a,b,c,d,x,y,z,t,s,h,l,o,J,i,k,j,m) {
 for(a=-4;a<=4;a++)for(b=-4;b<=4;b++)for(c=-4;c<=4;++c)for(d=-4;d<=4;d++){
   x=108*(2*a+b+c+d); y=54*(2*a+2*b+c+d)
   z=54*(2*a+b+2*c+d); t=54*(2*a+b+c+2*d)
   s=a*x+b*y+c*z+d*t
   if(s>972)continue
   h=key(x,y,z,t);o=key(-x,-y,-z,-t)
   if(!(h in sq)||s<sq[h])sq[h]=s
   neg[h]=o
 }
 insist(asorti(sq,J,"@ind_str_asc")==324,"D4")
 for(i=1;i<=324;i++){
   h=J[i];o=neg[h];ix[h]=i-1
   insist(sq[h]==sq[o]&&sq[h]%27==0,"short normal")
   if(!(h in orb)){orb[h]=orb[o]=++m}
   for(k=1;k<=4;k++)lab[h,k]=substr(h,3*k-1,3)+0
 }
 insist(m==164,"orbits")
 for(i=1;i<=328;i++){
   pop[i]=A[i,1];for(j=1;j<=4;j++)pop[i]+=A[i,j+1]*cnt[j]
   insist(pop[i]>=0,"population")
 }
}
function cross(V,i,W,j,   k,x){x=0;for(k=1;k<=48;k++)x+=V[i,k]*W[j,k];return x}
function dual(V,W,n,   i,j,k,x){for(i=1;i<=n;i++)for(j=1;j<=48;j++){x=0;for(k=1;k<=48;k++)x+=V[i,k]*G[k,j];W[i,j]=x}}
BEGIN {PREC=512; OFMT=CONVFMT="%.0f"}
$1=="G"{insist(NF==49,"gram");++ng;for(k=1;k<=48;k++)G[ng,k]=$(k+1)+0;next}
$1=="N"{insist(NF==49,"normal");++nn;for(k=1;k<=48;k++)N[nn,k]=$(k+1)+0;next}
$1=="C"{insist(NF==5,"calibration");++nc;for(k=1;k<=4;k++)C[nc,k]=$(k+1)+0;next}
$1=="P"{insist(NF==6,"population");++np;for(k=1;k<=5;k++)A[np,k]=$(k+1)+0;next}
$1=="L"{insist(NF==5,"label");L[++nl]=key($2,$3,$4,$5);next}
$1=="R"{insist(NF==2&&$2%27==0,"radius");R[++nr]=$2/27;next}
$1=="U"{insist(NF==2,"source count");U[++nu]=$2+0;next}
$1=="S"{
 if(!ns){
  insist(ng==48&&nn==4&&nc==4&&np==328&&nl==17&&nr==17&&nu==17,"sizes")
  insist(det(G,48)==1,"unimodular")
  for(k=1;k<=48;k++)insist(G[k,k]%2==0,"even")
  dual(N,NG,4)
  for(i=1;i<=4;i++)for(j=1;j<=4;j++)insist(cross(N,i,NG,j)==(i==j?6:(i==1||j==1?-3:0)),"D4 normal Gram")
 }
 insist(NF==49&&!seen[$0]++,"distinct slice")
 ns++;v=0
 for(i=1;i<=48;i++){
   W[1,i]=$(i+1)+0
   if(W[1,i]){
     b=G[i,i]*W[1,i]
     for(j=1;j<i;j++)b+=2*W[1,j]*G[i,j]
     v+=W[1,i]*b
   }
 }
 insist(v==6,"slice length")
 for(k=1;k<=4;k++)d[k]=cross(W,1,NG,k)
 insist(d[1]==3&&!d[2],"profile")
 for(j=1;j<=4;j++){
   e=C[j,1]==3?1:-1
   for(k=1;k<=4;k++)if(C[j,k]!=e*d[k])break
   if(k==5)cnt[j]++
 }
 next
}
$1=="B"{insist(NF==50&&$2==nb,"frame");++nb;for(k=1;k<=48;k++)B[nb,k]=$(k+2)+0;next}
$1=="F"{insist(NF==7&&!$7,"family");c=key($2,$3,$4,$5);++nf;cl[nf]=c;rad[nf]=$6+0;next}
$1=="T"{
 insist(NF==95&&$95==0,"ray")
 c=key($2,$3,$4,$5);++nt;ac[nt]=c;ar[nt]=$6+0
 for(k=1;k<=44;k++){anc[nt,k]=$(6+k)+0;q[nt,k]=$(50+k)+0}
 next
}
$1=="Z"{insist(NF==4&&$2==1&&$3==0,"head");total=$4+0;nz++;next}
$1=="H"{insist(NF==6&&$6>=0,"max");u=$2+1;v=$3+0;r=$4+0;insist(!used[u,v,r]++,"unique max");sz[u,v,r]=$5+0;high[u,v,r]=$6+0;nh++;next}
{insist(0,"unknown record")}
END{
 if(bad)exit 2
 insist(ns==1656&&!cnt[1]&&!cnt[2]&&!cnt[3]&&cnt[4]==134,"calibration counts")
 insist(nb==44&&nf==17&&nt>0&&nh==nf*nt&&nz==1,"ledger")
 classes()
 dual(B,BG,44)
 for(i=1;i<=44;i++){
   for(j=1;j<=4;j++)insist(cross(B,i,NG,j)==0,"complement")
   for(j=1;j<=44;j++)M[i,j]=cross(B,i,BG,j)
 }
 insist(det(M,44)==324,"frame determinant")
 for(i=1;i<=nl;i++)owner[L[i],R[i]]=U[i]
 for(i=1;i<=nf;i++){
   c=cl[i];r=rad[i];a=r+sq[c]/27
   insist((c in ix)&&r>0&&r<=72&&(a==72||a==96)&&!took[c,r]++,"valid family")
   p=pop[orb[c]+(a==96?164:0)]
   insist(p>0,"nonempty")
   P[i]=p;base+=p
   if(owner[c,r]==p)shared++
   for(j=1;j<i;j++){
     for(k=1;k<=4;k++)d[k]=lab[c,k]-lab[cl[j],k]
     b=key(d[1],d[2],d[3],d[4]);insist(b in ix,"difference")
     h=r+rad[j]-72+sq[b]/27
     if(h>0&&h*h>r*rad[j]){insist(pop[orb[b]]==0,"missing short difference");h-=24;lift++}
     insist(h<=0||h*h<=r*rad[j],"class bound")
     pairs++
   }
 }
 insist(base==4940961&&base+nt==total,"total")
 for(u=1;u<=nt;u++) {
   c=ac[u];insist(c in ix,"anchor class")
   for(k=1;k<=48;k++){
     x=y=0
     for(i=1;i<=44;i++){
       x+=anc[u,i]*B[i,k];y+=q[u,i]*B[i,k]
     }
     for(i=1;i<=4;i++)x+=lab[c,i]*N[i,k]
     insist(mod(x)==0,"anchor residue")
     Y[u,k]=y
   }
   s=0
   for(i=1;i<=44;i++)for(j=1;j<=44;j++)s+=anc[u,i]*M[i,j]*anc[u,j]
   insist(s==8748*ar[u],"anchor norm")
 }
 dual(Y,YG,nt)
 for(u=1;u<=nt;u++) {
   norm[u]=cross(Y,u,YG,u);insist(norm[u]>0,"positive ray")
   for(i=1;i<=4;i++)insist(cross(Y,u,NG,i)==0,"ray in complement")
   for(i=1;i<=nf;i++){
     n=ix[cl[i]];r=rad[i]
     insist(sz[u,n,r]==P[i],"matched population")
     v=high[u,n,r]
     insist(4*v*v<=norm[u]*8748*r,"direct maximum")
     products+=P[i]
   }
   for(j=1;j<u;j++){
     h=cross(Y,u,YG,j);insist(h<=0||4*h*h<=norm[u]*norm[j],"ray pair");rp++
   }
   printf "AMBIENT %d",u;for(k=1;k<=48;k++)printf " %.0f",Y[u,k];print ""
 }
 print "PASS","dimension",44,"base",base,"added",nt,"total",total,"original families",shared+0,"family pairs",pairs,"empty bins used",lift+0,"maxima",nh,"products represented",products,"new pairs",rp+0
}
