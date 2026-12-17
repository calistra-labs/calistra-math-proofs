BEGIN { PREC=512; base=119+3470 }
function bad(msg){ print "REJECT",msg; failed=1;exit 1 }
function ip(i,j,  k,c){ c=0;for(k=0;k<40;k++)c+=gx[i][k]*x[j][k];return c }
function safe(q,i,j,  v){v=q*s[i]*s[j]+6*(h0[i]*h0[j]+h1[i]*h1[j]+h2[i]*h2[j]);return v<=0||v*v<=9*nn[i]*nn[j]}
function inherited(i,j,  a,b,u,c,scale,q){
   if(!moved[i]&&!moved[j])return 1
   a=9*old[i]*old[j]
   b=6*(o0[i]*o0[j]+o1[i]*o1[j]+o2[i]*o2[j])
   scale=s[i]*s[j]
   q=int((sqrt(a)-b)/scale)
   u=q*scale+b
   while(u>0&&u*u>a){q--;u-=scale}
   u+=scale
   if(u<=0||u*u<=a)bad("floor")
   if(safe(q,i,j))return 1
   c=2*ip(i,j)
   q-=((q-c)%18+18)%18
   residue++
   if(safe(q,i,j))return 1
   if(!((i,j) in alt)||((q-alt[i,j])%18))bad("missing direct body maximum "i" "j)
   direct++
   return safe(alt[i,j],i,j)
}
$1=="meta"{D=$2+0;E=$3+0;nt=$4+0;decl=$5+0;next}
$1=="g"{if(NF!=42)bad("gram"); for(j=0;j<40;j++)G[$2][j]=$(j+3)+0;next}
$1=="p"{if(NF!=5)bad("pole");i=-1-$2;h0[i]=$3+0;h1[i]=$4+0;h2[i]=$5+0;nn[i]=$3*$3+$4*$4+$5*$5;if(nn[i]<=0)bad("pure");s[i]=1;next}
$1=="f"||$1=="i"{
 if(NF!=50)bad("width " NR " " NF)
 i=($1=="f"?0:119)+$2
 pop[i]=$4+0;r[i]=$3+0
 count+=$4
 s[i]=($1=="f"?D:E)
 o0[i]=$5+0;o1[i]=$6+0;o2[i]=$7+0;h0[i]=$8+0;h1[i]=$9+0;h2[i]=$10+0
 if(h0[i]!=o0[i]||h1[i]!=o1[i]||h2[i]!=o2[i]){moved[i]=1;if(i<119)mf++;else if(i<base)mt++}
 old[i]=r[i]*s[i]*s[i]+o0[i]*o0[i]+o1[i]*o1[i]+o2[i]*o2[i]
 nn[i]=r[i]*s[i]*s[i]+h0[i]*h0[i]+h1[i]*h1[i]+h2[i]*h2[i]
 for(j=0;j<40;j++)x[i][j]=$(11+j)+0
 for(j=0;j<40;j++){
    v=0;for(k=0;k<40;k++)v+=G[j][k]*x[i][k]
    if(v%3!=0)bad("dual "i)
    gx[i][j]=v
 }
 if(i>=119&&ip(i,i)!=30)bad("norm "i)
 if(i<119&&(ip(i,i)-3*r[i])%18)bad("residue "i)
 next
}
$1=="[M40-SHELL]"{
  if($2!=ns+0||NF!=4+nt-3470||$3!=pop[$2]||$4<=0)bad("shell " $2 " fields " NF)
  ns++
  for(m=5;m<=NF;m++)mx[$2,m-5]=$m+0
  next
}
$1=="[M40-REFINE]"{
  i=$2+0;j=$3+0
  if((i,j) in alt||NF!=5||i<0||i>=119||j<i||j>=base||$5!=pop[i]*(pop[j]-(i==j)))bad("refinement "i" "j)
  alt[i,j]=$4+0
  total+=$5
  next
}
END{
 if(failed)exit 1
 if(count+8!=decl||NR!=168+nt+119+length(alt)||ns!=119||Z<=0)bad("count")
 print "dimension",43,"points",decl,"families moved",mf,"individuals moved",mt,"new",nt-3470
 for(i=-8;i<0;i++)for(j=i+1;j<119+nt;j++){
    if(!safe(0,i,j))bad("pure "i" "j);pp++
 }
 for(i=0;i<119;i++)for(j=i;j<base;j++){
    if(!inherited(i,j))bad("inheritance "i" "j);ic++
 }
 if(direct!=length(alt))bad("unmatched direct extrema")
 print "pure comparisons",pp,"family cutoffs",ic,"residue adjustments",residue,"direct extrema",direct+0,"products",total+0
 for(i=base;i<119+nt;i++)for(j=0;j<119;j++){
    u=mx[j,i-base]
    if(u%Z)bad("ray has nonintegral anchor "i)
    q=2*int(u/Z)
    a=2*ip(i,j)
    if((q-a)%18!=0)bad("wrong residue "i" "j)
    if(!safe(q,i,j))bad("ray vs family "i" "j)
    coarse=3*r[j]-((3*r[j]-a)%18+18)%18
    if(!safe(coarse,i,j))refined++
    nf++
 }
 print "new vs family",nf,"with direct refinement",refined+0
 for(i=119;i<119+nt;i++)for(j=119;j<i;j++){
    if(!full&&i<base&&!moved[i]&&!moved[j])continue
    if(!safe(2*ip(i,j),i,j))bad("explicit "i" "j)
    pairs++
 }
 print "explicit pairs",pairs
 if(full&&pairs!=nt*(nt-1)/2)bad("pairs")
 print "PASS"
}
