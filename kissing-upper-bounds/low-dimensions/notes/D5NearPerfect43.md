# Deep matchings in five-dimensional kissing configurations

**Update.** The path reduction and global frame bound leave 7,253 placements at 41 points. The [signed order comparison](D5SignedOrder43.md) reduces the 208 order profiles at 43 points to 43. The tables below record the preceding stage. For this page's 41-point `LIVE41` digest use the current `PREPATH41` rows.

This is a continuation of the switching argument. The 41-point census and the 43-point census concern unit vectors in dimension five with distinct-point products at most $1/2$. A deep edge means a product below $-1/2$. For the original censuses use a representative maximizing the number of exact antipodal pairs, and choose the deletion and shortest marks as in the switching argument. The largest maximizing deletion $S$ of size $s$ leaves $i$ singletons and $r$ nonsingleton factor-critical components. Its matching deficiency is $d=i+r-s$. The 41-point list counts placements of marked cycles in these components. The 43-point list counts multisets of component orders with their cut and singleton counts. Both lists still have open entries.

**Matching bound.** In an arbitrary code of $n$ points, let $\nu$ denote the maximum number of disjoint deep edges. Then $n-\nu\le22$. In particular any 43-point code has a matching covering 42 points. We first show this for the chosen 43-point representative using local certificates. We then remove the choice of representative and transfer the result to other sizes using the independent bound $n\le43$.

## A bound shared by both censuses

Use the normalized zonals on the four-sphere and put
$$
 F=.88127P_2+P_4+.24657P_{10},\qquad U=-.10542153,\qquad D=F(1)-U=2.23326153.
$$
The [component proof](D5ComponentEnergy.md) gives the convention for contributions. A group with contribution $B$ admits nonnegative weights of mass one with $F$-energy at most $D/B+U$. Distinct groups with every cross product in $[-1/2,1/2]$ are compatible. Their contributions add, using weights proportional to the individual contributions. The sum is at most $21.18412$.

The new [degree ten rows](../src/tools/math-discovery/packing/d5_component3_extended.inc) use the ordinary three-point proof, with zero matching fee. They apply to arbitrary groups of the indicated order. In particular, the hypothesis about compatibility concerns only the interaction between groups. For a group of order $m$, let $Q$ be its ordered $F$-energy at unit weights divided by $m$. The exact test rounds $Q$ up to millionths and $mD/(Q-mU)$ down to hundred-thousandths.

| Order | Padding in millionths | Upper bound for $10^6 Q$ | Previous contribution | New contribution |
|---:|---:|---:|---:|---:|
| 23 | 218 | 2253699 | 10.85824 | 10.97919 |
| 25 | 93 | 2094200 | 11.65042 | 11.80436 |
| 27 | 125 | 1932724 | 12.41826 | 12.61701 |
| 29 | 156 | 1767866 | 13.24318 | 13.42246 |
| 31 | 437 | 1607293 | 14.05820 | 14.20020 |

One close example at 43 points has $s=i=1$ and orders $5,5,31$. The singleton, two pentagons and the last row give $1+2(2.995)+14.20020=21.19020$. The excess is $608/100000$. Another example has $s=i=0$ and orders $5,9,29$. Even with the previous nine-point bound its total is $2.995+4.770+13.42246=21.18746$, an excess of $334/100000$.

## Rescaling the large group

For the remaining comparisons use a second set of features only on the group of order $m$. For each $j=2,4,10$ let $f_j$ be the coefficient in $F$. The ordinary side uses $\sqrt{f_j}$ times the zonal feature vector. On the large group use $g_j/\sqrt{f_j}$ times the same feature vector with $g_4=1$. This gives the cross polynomial $G=\sum g_j P_j$ and the large-side polynomial $H=\sum(g_j^2/f_j)P_j$. Each feature vector exists by the addition theorem.

The verifier rounds the coefficients of $H$ upward to multiples of $10^{-5}$. Every zonal energy is nonnegative, so this can only enlarge the upper bound for the required energy. Replay the same three-point inequality for this polynomial, giving $H$-energy at most $Q/m$ for uniform probability weights. Independently bound $G(t)\le -T<0$ on the full compatible interval by the [mixed polynomial checker](../src/tools/math-discovery/packing/d5_three_components.c). The check uses the unrounded cross coefficients. With $B$ the total contribution on the ordinary side, Cauchy–Schwarz on the two weighted sums forces
$$
       T^2\ \le\ (D/B+U)\frac{Q}{m},
       \qquad B\ \le\ \frac{D}{T^2/(Q/m)-U}.
$$
Rounding $Q/m$ up and the positive quotient in the denominator down in units of $10^{-8}$ is safe. Finally round the bound for $B$ down to units of $10^{-5}$ because the tested lower bound for $B$ is an integer in these units. A strict excess rules out the profile. A mixed ceiling applies only to its chosen side. It is never used as an additive contribution on another side.

For $(5,7,31)$ take $g_2=.87932823$ and $g_{10}=.171$. This gives large-side coefficients rounded up to $.87740,1,.11860$. The [degree eleven row](../src/tools/math-discovery/packing/d5_cross3_data.inc) with padding 245 gives $Q\le1.470612$. The cross test gives $T=.10184548$. The upper bound on $Q/31$ is $.04743910$ and the resulting ceiling is $6.89128$. The pentagon and seven contribute at least $2.995+3.903=6.89800$, an excess of $672/100000$.

## Two pentagons and a group of 33

Change both sides together. The polynomial
$$
  H=(7/8)P_2+P_4,\qquad q(t)=\frac{32H(t)+3}{63}=\frac{t^2(4t^2-1)}3
$$
gives budget 21 since its constant zonal coefficient is $1/21$, the others are nonnegative and $q(t)\le0$ at compatible products. Its diagonal is one. The second row in the [same file](../src/tools/math-discovery/packing/d5_cross3_data.inc) uses a zero coefficient pair as the tag for this separate quartic calculation. The degree ten certificate with padding 152 gives $Q\le1.190113$ for $H$ on 33 vertices. Uniform weights therefore give a contribution at least
$$
  \frac{63\cdot33}{32(1.190113)+3\cdot33}\ge15.16592.
$$

For each pentagon use the angular weight cover on grid 1024 with the positive part of $q$. On $[1/2,1]$ it is increasing. The replay bounds the squared arguments and the polynomial upward in integer arithmetic. It visits 7,399,431 nodes with 3,699,716 weight leaves. The independent pentagon recursion also verifies $2.920$ on the same grid in 119,252,501 nodes. Consequently $2(2.920)+15.16592=21.00592>21$. This disposes of $(5,5,33)$.

## Consequence for a hypothetical 43-point code

**If a 43-point code exists in dimension five, every representative maximizing the number of exact antipodal pairs has 21 disjoint pairs with inner product strictly below $-1/2$.** These pairs need not be antipodal.

The original census excludes deficiencies at least five before any exchange. In the representative just specified, $i\le s$ and $i=s$ implies $s\le5$. The successive filters retain 34, 25 and 10 profiles of deficiency three before the new checks. Here are all ten final comparisons. Order multisets exclude the $i$ singletons.

| $s=i$ | Nonsingleton orders | Exclusion |
|---:|:---|:---|
| 0 | $5,5,33$ | Quartic |
| 0 | $5,7,31$ | Rescaled cross polynomial |
| 0 | $5,9,29$ | Ordinary energy |
| 0 | $5,11,27$ | Ordinary energy |
| 0 | $7,7,29$ | Ordinary energy |
| 0 | $7,9,27$ | Ordinary energy |
| 0 | $7,11,25$ | Ordinary energy |
| 1 | $5,5,31$ | Ordinary energy |
| 1 | $5,7,29$ | Ordinary energy |
| 1 | $5,9,27$ | Ordinary energy |

For the ordinary comparisons one may retain $4.770$ on nine and $5.62373$ on eleven. The other terms are the table above, $2.995$ on five, $3.903$ on seven and one per singleton. Only deficiency one remains. Thus $43-2\nu=1$.

## Removing the choice of representative

**For every such code of order $n$ and maximum deep matching size $\nu$, one has $n-\nu\le22$.** In particular an arbitrary code has at least 19 deep pairs at 41 points, 20 at 42 and 21 at 43. Each set of pairs is vertex-disjoint.

This step uses the independent upper bound of 43 from Tejasvi Singh Tomar's certificate (DOI 10.5281/zenodo.23638108), also obtained by the separate four-point verifier. We take that result as an input. No completion of a smaller code to 43 points is required.

Start with any code of size $n\le43$. Choose a largest deletion attaining the Tutte–Berge maximum, and let $d=n-2\nu$. Its remaining components have total size $m=n-s$. Use the formal cut size
$$
     t=43-m=s+43-n,\qquad d'=i+r-t=n+d-43=2(n-\nu)-43.
$$
If $n-\nu\ge22$, then $d'\ge1$ is odd. There are $i+r\ge t+1$ components, so $t\le21$ and this is an order tuple in the 43-point walk.

* Necessarily $i\le t$. Otherwise adjoin the negatives of all $i$ singletons to the remaining $m$ points. Each singleton is compatible with every other remaining point and its antipode is absent. The enlarged code would have $m+i>43$ points.
* If $i=t$, the same construction gives 43 points with at least $i$ exact antipodal pairs. The [six-pair exclusion](D5SixPairs.md) gives $i\le5$.
* After these two filters, every comparison uses the remaining components alone. In particular, the singleton bound charges $i$ compatible directions, the matching thresholds are internal to unions of remaining components, and the three-point tests use no cut vertex. The formal size $t$ only indexes the tuple. This is why omitting the actual cut vertices works even when $t>s$.

The order census excludes $d'\ge3$ and hence $n-\nu>22$. For equality, a surviving 43-point tuple with formal cut $t$ gives at most one tuple at size $n$, with actual cut size $s=t-(43-n)\ge0$. When the representative at size $n$ maximizes antipodal pairs, strict expansion gives the further filter $i\le s$. The verifier enumerates the actual cut sizes and checks the identity $n+d=44$ for each. The table counts necessary order descriptions only.

| Points | Pairs when equality holds | All order profiles | Profiles after requiring the most exact antipodal pairs |
|---:|---:|---:|---:|
| 34 | 12 | 3 | 0 |
| 35 | 13 | 9 | 0 |
| 36 | 14 | 21 | 0 |
| 37 | 15 | 40 | 0 |
| 38 | 16 | 72 | 0 |
| 39 | 17 | 116 | 2 |
| 40 | 18 | 167 | 54 |
| 41 | 19 | 197 | 143 |
| 42 | 20 | 207 | 202 |
| 43 | 21 | 208 | 208 |

Thus $n-\nu\le21$ for $n\le33$, and for representatives maximizing the number of antipodal pairs this holds up through $n=38$. A nonzero count does not assert existence.

## Two additional bounds for marked cycles

If a factor-critical component of order $n$ has shortest nice cycle of length $n-2$, it consists of an induced cycle, the matched edge off that cycle and edges from its two ends into the cycle. The ear enumeration now includes $n=7$. Each end needs a nonempty independent set of neighbors on the ring and these sets must be disjoint. A factor-critical triangle-free graph on $n$ vertices has degree at most $\lfloor n/2\rfloor$ since deleting a vertex leaves a perfect matching and its neighbors are independent. Reserve one incidence at the first **new** vertex for the matched edge. The old pentagon vertices may grow from degree two to degree three.

The enumeration gives five candidate classes at seven and 90 at eleven. After checking shortest nice length it retains five classes each. Equivalently, every factor-critical seven other than the cycle has a nice pentagon. The enumeration of all sevens independently has six classes including the cycle.

When two vertices are set aside during the seven-point cover, a triangle-free remainder on five vertices is either a pentagon or bipartite. Use the clipped bound $2.979$ in the first case. In the second an independent set of size three gives $3$. With the two-vertex extension and angular inequalities from the switching proof the replays give the following counts.

| Order | Mark | Lower bound | Grid | Visited nodes | Weight leaves | Direct Gram leaves |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 5 | 3.950 | 1,024 | 30,995,534 | 13,803,056 | 4,176 |
| 7 | 5 | 3.960 | 1,024 | 64,067,946 | 28,505,654 | 4,855 |
| 7 | 5 | 3.963 | 1,024 | 93,461,716 | 41,780,342 | 5,056 |
| 11 | 9 | 5.790 | 512 | 625,468,162 | 309,796,602 | 2,894 |

Each class is partitioned into 1,024 prefixes. The coverage bitmap and the task count must both pass. Every row reported zero open classes. At seven we use $3.963$ when a mark has length five, including when the marked block in the restricted recurrence has order seven. For the isolated eight-point group the seven-point subgraph alone now supplies $3.963$, improving the earlier $3.960$. The earlier stages retain their original bounds for comparison. At eleven the last row applies only with a nine-cycle mark. A trial at $3.975$ left an unresolved interval and timed out. It supplies no bound.

## The nine-point search

For a new nine-point trial, set aside any two vertices. A residual seven-cycle gives $3.903$. A different factor-critical seven gives $3.950$, by the first row above. This is deliberately fixed at that value for the nine-point replay. A seven that is not factor-critical gives $3.979$ by the induced graph argument with the clipped pentagon $2.979$. An independent four-set can still give $4$. The additional terms apply only to the new search range. The earlier archived covers retain their original inputs.

Each of the 170 factor-critical classes is now divided into $2^{13}=8192$ prefixes, for 1,392,640 tasks. The checker requires a full bitmap and exactly that task count per class. Each task starts with a fresh root and empty local cut cache. Down a prefix the visit count is the depth plus one, below the first periodic Gram call at visit 192. Both children include the split endpoint. Early acceptance closes a whole subtree. Repeated visits are included in the node limit for each class.

| Nine-point bound | Visited nodes | Weight leaves | Direct Gram leaves |
|---:|---:|---:|---:|
| 4.785 | 4,121,945,586 | 2,013,333,638 | 1,311,031 |

The $4.785$ cover closed all 170 classes. Its largest class by node count was number 11, with 380,428,580 visits. The attempt at $4.794$ did not give a complete cover. Only $4.785$ is transferred.

## What remains

The previous lists are reproduced before the new comparisons. The 41-point calculation keeps the order and switching conventions fixed. Its two rows concern the representative maximizing the number of antipodes. The 43-point calculation counts component order profiles. The last column applies the additional restriction that every noncycle block has order at most nine.

| Points | Deficiency | Object | Previous | Excluded now | Remaining | With block restriction |
|---:|---:|:---|---:|---:|---:|---:|
| 41 | 1 | Placements | 2,779 | 0 | 2,779 | 1,792 |
| 41 | 3 | Placements | 5,355 | 277 | 5,078 | 122 |
| 41 | All | Placements | 8,134 | 277 | 7,857 | 1,914 |
| 43 | 1 | Profiles | 211 | 3 | 208 | 44 |
| 43 | 3 | Profiles | 10 | 10 | 0 | 0 |
| 43 | All | Profiles | 221 | 13 | 208 | 44 |

For example, the previous 43-point profile with $t=6$, $i=3$ and orders $5,9,9,11$ already fails at $4.785$. The sum is $3+2.995+2(4.785)+5.62373=21.18873>21.18412$. The [anchored eleven-point estimate](D5ComponentEnergy.md) is used here.

At 41 points there are 300 order profiles of deficiency one and 143 of deficiency three, of which 300 and 18 respectively survive the block restriction. For each live 43-point profile with $t\ge i+2$, replace the cut size $t$ by $t-2$ and leave the components unchanged. The sorted result agrees row for row with the distinct deficiency-three profiles in the 41-point placement list. The 43-point calculation first reproduces the 295 and 284 earlier profiles, then retains 208 of the 284. A single factor-critical component of order 41 or 43 is still possible in its respective list. These counts are necessary conditions. They give no geometric realizations and do not lower the unrestricted upper bound of 43.
