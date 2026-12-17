# Deep-edge obstructions in dimensions five through seven

Let $G$ join the pairs of unit vectors with product strictly below $-1/2$ in a kissing code. Every other off-diagonal product is in $[-1/2,1/2]$. Three mutually adjacent vertices are impossible by the norm of their sum.

**No code at any of the following sizes has a deep graph consisting of bipartite components and odd cycles.** This permits bipartite components of arbitrary degree. More generally take any set $F$ of edges whose deletion gives such a graph. Define $Q(t)=t^2(4t^2-1)/3$ and $W(F)=\sum_{ij\in F}Q(x_i\cdot x_j)$, with each edge counted once.

| Dimension $d$ | $B$ | Size $n=2B+1$ | Necessary $2W(F)$ |
|---:|---:|---:|---:|
|5|21|43|$\ge0.449475$|
|6|36|73|$\ge0.414225$|
|7|63|127|$\ge0.350775$|

The unrestricted questions remain open. These are necessary conditions. The results for six and seven concern the first cardinality above each known construction. Any larger code has a subset of that cardinality.

## Energy calculation

On $S^{d-1}$ the coefficients of $Q$ on normalized degrees $0,2,4$ are
$$
\frac{10-d}{3d(d+2)},\qquad
\frac{(20-d)(d-1)}{3d(d+4)},\qquad
\frac{4(d^2-1)}{3(d+2)(d+4)} .
$$
They are positive, and the constant equals $1/B$. As in the [clipped energy argument](D5GramEnvelope.md), the objective $2\sum w_i-w^TKw$ with $K=\max(Q,0)$ entrywise is at most $B$ for $w\ge0$. This follows by completing the square in $\sum w_i$.

Work first in $G-F$, setting just the costs on $F$ to zero. Choose the larger independent side in a bipartite component, with unit weight. This contributes at least half its size, even for a singleton.

For an odd cycle of length $m=2k+1$, if an edge has depth $t=-x_i\cdot x_j\le4/5$, then $Q(t)\le208/625<1/3$. Give the endpoints weight $3/4$ and select $k-1$ other mutually nonadjacent sites avoiding their neighbors, with weight one. The contribution is at least
$$
k-1+3-\tfrac98(1+208/625)>m/2 .
$$

Otherwise all cycle depths exceed $4/5$. Let $t\le u$ be the two depths at a vertex. Projection onto the orthogonal complement of that vertex gives $t^2-tu+u^2\le3/4$. Indeed the product of the two neighbors is at least $tu-\sqrt{(1-t^2)(1-u^2)}$ and at most $1/2$. Thus $16/25\le x=t^2\le3/4$. Increase $u$ to its largest permitted value. This increases $Q(u)$ and makes the quadratic tight. With $z=tu$ one gets
$$
0.735\le z\le0.75.
$$
For the lower bound, $x^2-(0.735+0.75)x+0.735^2\le0$ at both endpoints and hence on the whole interval by convexity. This says the candidate $u=0.735/t$ lies below or at the upper root. The upper bound follows from $2tu\le t^2+u^2$. Therefore
$$
Q(t)+Q(u)\le1+\tfrac43(0.75-z)(z-0.5)\le1.0047 .
$$
Use weights $1/2$ everywhere on this cycle. Summing at the vertices gives a contribution at least $(0.75-1.0047/4)m=0.498825m$.

Restoring the edges costs at most $2W(F)$ because every weight used is at most one. Hence $B\ge0.498825n-2W(F)$. Exact antipodal pairs are isolated edges and contribute exactly one apiece. With $p$ such pairs the lower bound on $2W(F)$ increases by $0.00235p$ if those pairs are retained. Any independent vertex set $I$ with at most $|I|$ external neighbors can also be peeled off together with its neighbors. Taking $I$ at weight one and those neighbors at zero costs no cross energy on the rest.

## Equality on independent lines

An independent set has size at most $B$. At equality the two nonconstant harmonic sums vanish and every distinct product is $0$ or $\pm1/2$. For any unit vector $y$ this gives
$$
\sum_i (x_i\cdot y)^2=B/d,\qquad
\sum_i (x_i\cdot y)^4=3B/(d(d+2)).
$$
At $y=x_1$ there must be $4(B/d-1)$ other lines at absolute product $1/2$. This is nonintegral in dimension five, so the maximum is at most 20.

**In dimensions six and seven every further point off these lines has at least five and six deep neighbors in the set, respectively.** Here the original representatives keep their signs in the code. In the algebra one may reorient lines because only absolute products count. Any absolute product above $1/2$ with a further point must occur with negative sign in the original representatives.

Choose the nearest line $u$ to the further point and write $y=au+\sqrt{1-a^2}\,b$ for $b\perp u$, $\|b\|=1$. Then $1/2<a<1$, since otherwise one can add a line or the point was already on a line. Orient each line meeting $u$ nonorthogonally as $v$ with $u\cdot v=1/2$. The vector $u-v$ is unit and has product in $\{0,\pm1/2,\pm1\}$ with each line. It must represent a line already present since otherwise it extends the independent lines past $B$. This fixed-point-free pairing gives $p=2(B/d-1)$ pairs. Write their vectors as $u/2\pm z_j$ with $\|z_j\|^2=3/4$. Distinct pairs satisfy $|z_j\cdot z_k|\le1/4$ by the product restrictions on both signs.

Put $b_j=b\cdot z_j$. Polarizing the fourth moment above gives $\sum_i(x_i\cdot u)^2(x_i\cdot b)^2=B/(d(d+2))$, so
$$
\sum_j b_j^2=L=2B/(d(d+2)).
$$
A pair supplies an additional deep neighbor exactly when $b_j^2>h=(1-a)/(4(1+a))$. For all pairs $b_j^2\le a^2/(4(1-a^2))$ by maximality of $a$. On any $r$ pairs the sum of the squares is at most $(r+2)/4$ by the Gram row sum bound.

Assume there are at most $r$ exceptional pairs, padding the selection to $r$ if necessary. Use the following exact parameters.

| $d$ | $p$ | $L$ | $r$ | $c$ |
|---:|---:|---:|---:|---:|
|6|10|$3/2$|3|$78/100$|
|7|16|$2$|4|$75/100$|

For $1/2\le a\le c$ the upper bound $ra^2/(4(1-a^2))+(p-r)h$ is convex and strictly below $L$ at both ends. For $c\le a<1$ the upper bound $(r+2)/4+(p-r)h$ decreases and is already strictly below $L$ at $c$. Thus there are at least $r+1$ exceptional pairs in addition to the line $u$.

An immediate consequence concerns a code of $2B+1$ with $B$ independent lines and $P$ exact antipodal pairs. Each exact pair contributes one representative to any maximum independent set. The remaining $B+1-P$ points off the lines must contain two deep neighbors of one another, since otherwise together with one representative of each exact pair they exceed $B$ independent points. Their deep neighborhoods on the $B$ lines are disjoint by triangle-freeness and avoid the $P$ paired lines. Thus $B-P\ge2(r+2)$, giving **$P\le26$ in dimension six and $P\le51$ in dimension seven under the independent-set hypothesis**.

## First bound from 19 ordinary points

The 19-point test alone gives at most 26 exact antipodal pairs at 73 points in dimension six and 53 at 127 points in dimension seven. The [paired-line proof](#using-the-paired-lines-to-exclude-larger-groups) below improves these to **25 and 51**.

Put $B=36$ or $63$, respectively. A pair $\pm x$ is compatible with the rest of the code. Suppose we can retain $B-9$ exact pairs, counting any further pairs as ordinary points. This leaves $m=19$ ordinary points $Y$, which embed in $\mathbb R^7$ in either case. Use the **signed** $Q$ here. With the 19 points weighted uniformly to mass $b$, their energy is at most $b$ if
$$
 b\le m^2/\sum_{i,j\in Y}Q(y_i\cdot y_j).
$$
Take one unit-weight representative of each retained pair. All cross terms with the representatives are nonpositive. By the constant term of $Q$ in the actual ambient dimension, the total mass cannot exceed $B$. Thus $b>9$ suffices for a contradiction.

### The three-point certificate at 19

In dimension seven use normalized zonal polynomials $P_j$ and
$$
Q=\tfrac1{63}+\tfrac{64}{99}\left(\tfrac{117}{224}P_2+P_4\right).
$$
The integer coefficient $52233/100000$ rounds the ratio $117/224$ upward. Harmonic positivity makes this conservative for the sum over the entire group. The [three-point dual](D5ComponentEnergy.md#a-dual-inequality-on-the-whole-three-point-domain) carries over with the normalized $O(6)$ projected kernels. For pole products $x,y$ and pair product $z$ let $U=z-xy$ and $V=(1-x^2)(1-y^2)$. Starting at $R_0=1$, $R_1=U$, the normalized recurrence for $j\ge2$ is
$$
 (j+3)R_j=(2j+2)U R_{j-1}-(j-1)V R_{j-2}.
$$
It evaluates $V^{j/2}P^{(6)}_j(U/\sqrt V)$ by polynomial continuity. In the ordinary zonal recurrence the dimension is seven. Both recurrences check exact divisibility after scaling by $360360\cdot2^{14}$. Rational positive-definiteness checks, Bernstein subdivision and the optional matching allowance use the same integer owners as the earlier dual. The fee here is $218705/2^{37}$ and applies to depths at least $1775/2048$. Two such edges cannot meet since $2(1775/2048)^2-1>1/2$.

The [stored row](../src/tools/math-discovery/packing/quartic_component_data.inc) has degree six and 160 millionths of padding. It gives the upper bound $2766134/10^6$ on the ordered sum per site of $(52233/100000)P_2+P_4$, including the diagonal. Hence
$$
 b=\frac{19\cdot99\cdot63\cdot10^6}
 {64\cdot63\cdot2766134+99\cdot19\cdot10^6}
 >9.0918 .
$$
The numerator less nine times the denominator is exactly $1196529408$. This arithmetic is performed after replaying the certificate. A negative matrix diagonal and a lowered constant each have to fail.

### A shorter signed inequality for smaller groups

For a group of any size $m$ through dimension seven use
$$
F(t)=Q(t)+\frac{128t^5+32t^3-14t}{144}
 =\frac{1+(2t-1)(8t^2+8t+1)^2}{144}.
$$
The difference $144(F-Q)$ is a positive combination of $t^2(t^3-t/3)$, $t^3-t/3$ and $t$. These are positive definite kernels since $3/(d+2)\ge1/3$ and entrywise products preserve positivity. The pair bound is $1/144$ and $F(1)=290/144$. Consequently the uniform contribution is at least $144m/(m+289)$. At $m=2k+1\le15$ this is greater than $k$. At $m=17$ it equals eight but the energy comparison is strict. Equality requires every off-diagonal product to be $1/2$ or a root of $8t^2+8t+1$. It also forces the linear and cubic tensor sums to vanish. Evaluating $8t^3-7t-1=(t-1)(8t^2+8t+1)$ on any row gives sum $-17$. Only products $1/2$ contribute, each $-7/2$, requiring $34/7$ entries.

### Structure at 21 remaining points

Suppose the number of exact pairs is $B-10$. Delete all of them to obtain a graph $H$ on 21 vertices. For any nonempty independent set $I$ of $H$, its external neighborhood must have more than $|I|$ vertices. Otherwise replace its neighbors by antipodes of $I$, discarding as many additional unpaired points as necessary to keep 21 vertices. If $|I|>10$, the retained lines and $I$ already exceed $B$. In the other cases this constructs at least $B-9$ exact pairs, contradicting the 19-point result.

In particular $H$ has minimum degree two and no bipartite component. If disconnected, each component has at least five vertices. Split into two compatible groups of sizes $a,21-a$ with $5\le a\le10$. The verifier checks
$$
144a/(a+289)+144(21-a)/(310-a)>10
$$
in each case. Thus $H$ is connected.

**The matching number of $H$ is ten.** If its deficiency is at least three, take a largest maximizing deletion with size $s$. Connectedness and odd order imply $s\ge1$. With $i$ singletons, strict expansion gives $i<s$. Each other factor-critical component has size at least five. The count $s+i+5(s+3-i)\le21$ forces $s=1$, $i=0$ and four pentagons. Each contributes strictly more than $5/2$. A light edge gives this by the earlier cycle test. Otherwise the mean depth on a pentagon is at most $\cos(\pi/5)<0.81$ by the smallest eigenvalue of the cycle adjacency matrix. On $[4/5,1]$ the derivative of $Q$ is at most $14/3$. Thus the mean edge cost is at most $208/625+14/300<1/2$. Constant weights $1/2$ suffice. Four such contributions exceed ten, a contradiction.

If the maximum degree of $H$ is three or less, the degrees must be **twenty threes and one two**. For a vertex with $r=2,3$ deep neighbors of depths $t_j$, the interval check proves $\sum_j Q(t_j)<1.02090,1.11130$ respectively. For any nonnegative coefficients $a_j$,
$$
 \sum a_j t_j\le\sqrt{((\sum a_j)^2+\sum a_j^2)/2}
$$
by the product restriction between the neighbors. The checker orders the depths, rules out boxes where the lower endpoints violate this inequality and bounds the convex $Q$ above by secants on the other boxes. Rounded slopes are made safe by taking the larger endpoint intercept. It bisects until all cells are excluded or proved. Since the signed energy per site must reach $21/10$, even three degree-two vertices would fail by $18(1.11130)+3(1.02090)<21(1.1)$. The number of vertices of degree two must be odd.

### Two additional tests for the 21 points

**Every depth is below $0.999$.** For any two distinct points $u,v$ of $H$ let $Y=H-\{u,v\}$. Give $Y$ uniform mass $b$ from the 19-point proof and $u$ weight one. Together with the paired lines the budget gives
$$
 \sum_{y\in Y}Q(u\cdot y)\ge 19(b-9)/(2b)>0.095.
$$
If $a=-u\cdot v\ge0.999$, there are at most nine deep neighbors of $u$ in $Y$. Indeed all neighbors in $H$ are independent and at most ten can be added to the paired representatives. For the $r\le9$ in $Y$, write $t_j=-u\cdot y_j$. Individual projection along $v$ gives $t_j\le(a+\sqrt{3(1-a^2)})/2<0.54$. The sum of the $r$ neighbors has length at most $\sqrt{r(r+1)/2}$ and projection on $v$ at most $r/2$. Its projection onto $-u$ is maximal under these two bounds at projection $r/2$ on $v$, since $a\sqrt{r(r+1)/2}\ge r/2$. Hence
$$
\sum(t_j-1/2)\le \sqrt{(1-a^2)r(r+2)}/2<0.223 .
$$
By convexity $Q(t)\le0.405(t-1/2)$ on this short interval. The resulting upper bound $0.405\cdot0.223<0.095$ contradicts the signed row inequality.

**There is an injective ternary encoding of the 21 points.** Let $X$ contain one representative of each of the $p=B-10$ pairs, and write $Y$ now for all 21 points of $H$. The weights on $X,Y$ are $1,10/21$ respectively. The second stored row in the three-point proof uses $m=21$, degree nine and 110 millionths of padding. Its upper bound per site on the same nonconstant zonal combination is $2745039/10^6$. Thus with
$$
 b_{21}=\frac{21\cdot99\cdot63\cdot10^6}
 {64\cdot63\cdot2745039+99\cdot21\cdot10^6}
$$
the available excess $100/b_{21}-10$ is at most $\delta=0.037639$. In particular
$$
D=-\sum_{x\ne x'\in X}Q(x\cdot x')-\frac{20}{21}\sum_{x\in X,y\in Y}Q(x\cdot y)\le\delta .
$$
Both terms are nonnegative and the first sum is ordered. Indeed the full weighted energy is at least $B$ and at most $B+\delta-D$.

For a unit direction $u$ put $S=\sum w_i(u\cdot x_i)^2$ over both groups and $L_X=\sum_{x\in X}(u\cdot x)^2$. Let $a_2=(20-d)(d-1)/(3d(d+4))$. Cauchy–Schwarz on the nonconstant harmonic components of the weighted sum gives
$$
 |S-B/d|\le\frac{d-1}d\sqrt{\delta/a_2},\qquad
 \sum w_i Q(u\cdot x_i)\le1+\sqrt\delta<1.195.
$$
In particular $S>s$ in the table below. Cauchy–Schwarz on the two parts of the fourth moment gives
$$
 \frac{L_X^2}p+\frac{(S-L_X)^2}{10}\le\frac{S+3.585}4.
$$
If $L_X\le L$, the left side less the right side increases in $S\ge s$ and decreases in $L_X\le L$. At $(s,L)$ it is strictly positive in both rows, proving $L_X>L$.

| Dimension | $p$ | $s$ | $L$ | Minimum nonzero entries | Minimum squared distance |
|---:|---:|---:|---:|---:|---:|
|6|26|5.74|0.94|3|1|
|7|53|8.71|3.35|13|7|

For each $y\in Y$, round each coordinate of $(2x\cdot y)_{x\in X}$ to a nearest integer, giving $\sigma(y)\in\{-1,0,1\}^p$. For $|t|\le1/2$ and $q$ a nearest integer to $2t$, both $(2t-q)^2$ and $4t^2-q^2$ are at most $16(-Q(t))$, by the two intervals separated at $|t|=1/4$. Thus the sum of squares of **all** rounding errors is at most $16(21/20)\delta<0.633$. This gives $\|\sigma(y)\|^2>4L-0.633$. Before rounding two distinct columns are separated by more than $2\sqrt L$ because $\|y-z\|\ge1$. The error in a difference has norm less than $\sqrt{2\cdot0.633}<1.13$. Using $2\sqrt L>1.93,3.66$ respectively and rounding squared distances up to integers proves the last column. This converts a continuous necessary condition to a finite one. It does not exclude all such words.

## Using the paired lines to exclude larger groups

**A code of 73 points in dimension six has at most 25 exact antipodal pairs. A code of 127 points in dimension seven has at most 51.** This leaves at least 23 and 25 ordinary points respectively. The second conclusion holds without the independent-set hypothesis. Neither conclusion decides the unrestricted kissing number.

Retain $p=B-k$ pairs and take one representative of each in $X$. Give $X$ unit weights and the remaining $m=2k+1$ points $Y$ weight $\lambda=k/m$. Any further pairs may stay in $Y$. The total weight is $B$. Write $H$ for the signed weighted energy of $Q$ minus $B$. This is the sum of the two nonnegative contributions of degrees two and four. Write
$$
 D_y=-\sum_{x\in X}Q(x\cdot y)\ge0 .
$$
Nonpositive interactions between distinct representatives give
$$
 0\le H\le\lambda^2\sum_{y,z\in Y} Q(y\cdot z)-2\lambda\sum_{y\in Y}D_y-k .
$$
The previous uncharged 21-point calculation gave $H\le0.037639$ in either dimension. At 23 points in dimension seven use the first 23-point row below.

### A one-dimensional inequality

For $c=0.75,0.76,\ldots,0.99$ use
$$
 A=3/c-5+2c,\qquad C=1/c^3-2/c+1,\qquad g(r)=Ar^2-Cr^4 .
$$
The [integer calculation](../src/tools/math-discovery/packing/quartic_frame.h) rounds $A$ down and $C$ up to multiples of $10^{-5}$. For $|a|,|b|\le1/2$,
$$
 12\big(-Q(a)-Q(b)\big)\ \ge\ g(2a+2b).
$$
To see this, write $u=2a$, $v=2b$ and by simultaneous negation take $r=u+v\ge0$. At fixed $r$, $u^2-u^4+v^2-v^4$ is concave in $(u-v)^2$. Its minimum occurs at $u=v$ or at $u=1$ up to exchange. If $r\ge1$ then $g(r)\le0$ since $A\le C$. At $r=0$ the inequality follows directly. For $0<r\le1$ divide the two endpoint values by $r^2$ to get
$$
 1/2-r^2/8,\qquad 2/r-5+4r-r^2.
$$
The second function is convex in $r^2$, with second derivative $(3-2r^2)/(2r^5)$. Its tangent at $r=c$ in that variable is $A-Cr^2$. This also lies below the first function by testing $r^2=0,1$, since $A\le1/2$ and $A-C\le0$.

### Directional moments

For a distinct pair $y,z\in Y$ put $t=y\cdot z$, $h=2(1+t)$, and let $u$ be the unit direction of $y+z$ when $h>0$. At $h=0$ any unit direction works. By the one-dimensional inequality,
$$
 12(D_y+D_z)\ge\sum_{x\in X}g(2x\cdot(y+z)).
$$
To bound the right side below, first sum over the entire weighted code. If $S=\sum w_i(u\cdot x_i)^2$ and $U=\sum w_iQ(u\cdot x_i)$, this sum is
$$
 4hA S-4h^2 C(S+3U)=M S-N U,\qquad
 M=4h(A-hC),\quad N=12h^2 C.
$$
The contribution of $Y$ is at most $k A^2/(4C)$ by maximizing $g$. For a unit vector $u$, write $S=\mu+e$, $U=1+\rho e+f$, with $\mu=B/d$ and $\rho=d a_2/(d-1)$ using the two harmonic coefficients $a_2,a_4$ of $Q$. The terms $e,f$ come from degrees two and four respectively. The addition theorem and Cauchy–Schwarz separately at these degrees give
$$
 \frac{a_2d^2}{(d-1)^2} e^2+\frac{f^2}{a_4}\le H.
$$
Thus a proved bound $H\le H_0$ gives
$$
 12(D_y+D_z)\ge M\mu-N-
 \sqrt{(M-N\rho)^2s^2+N^2v^2}-kA^2/(4C)
$$
where $s,v$ round $(d-1)\sqrt{H_0/a_2}/d$ and $\sqrt{H_0a_4}$ upward to thousandths.

The calculation covers all 1,024 closed cells of $[-1,1/2]$ of equal length. For fixed code and direction the full sum is concave in $h$ since $S+3U$ is four times a nonnegative fourth moment. Take the lesser of the two endpoint bounds for each tangent. At each endpoint round $4hA$ down and $4h^2C$ up to millionths before forming $M,N$. This lowers the full sum because $S$ and $S+3U$ are nonnegative. For $a\ge b\ge0$ an upper bound on the Euclidean norm is the larger of $a+b/4$ and $0.86a+0.60b$. Compare their squares on the intervals split at $b/a=0.4$, or use zero when $a=0$. The square root is evaluated with this upper bound. Maximize the resulting lower bounds and zero to get a cell constant $L$.

### Charging all pairs at once

Use $w(t)=\max(0,2t^2-1)$ for $t\le1/2$. At any vertex, the sum of $w(t)$ over other vertices is at most one. Indeed let $r$ be the number with positive weight and put $b_i=-t_i$ on these neighbors. Projection of their linear combination with coefficients $b_i$ onto the negative vertex gives length at least $\sum b_i^2$. Its squared norm is at most $(r+1)\sum b_i^2/2$ since each pair product is at most $1/2$. This proves the assertion. Using **ordered** pairs, we have
$$
 \sum_{y\ne z}w(t)L(t)\le24\sum_y D_y.
$$
Consequently the initial inequality for $H$ holds with the cross term omitted if we replace $Q(t)$ on distinct pairs by $Q(t)-a_4 R(t)$ for any cell constants
$$
 0\le R(t)\le \frac{2m}{24k a_4}w(t)L(t).
$$
Here $R$ uses the minimum of $w$ on the cell, a downward rounding of the prefactor to thousandths and a final rounding down to millionths. The three-point proof subtracts $R$ exactly once per ordered pair by allowing it on the repeated-neighbor bound, in addition to the usual matching fee. See the [diagonal summation rule](D5ComponentEnergy.md#a-dual-inequality-on-the-whole-three-point-domain). The verifier checks the repeated-neighbor polynomial on all 1,024 cells, further rounding $R$ down to the $2^{-26}$ grid. It still checks the whole three-point Gram domain without restricting the other edges.

### Exact results

Let $a_4=N/D$ and let $q$ be the checked cost in millionths per site of the nonconstant combination $(a_2/a_4)P_2+P_4$ after the correction. The ratios are rounded up to $66667/100000$ and $52233/100000$. With $T=10^6 D Bm$ and $J=T-k(NBq+10^6 Dm)$ we have $H\le-kJ/T$. Positive $J$ is a contradiction. A nonpositive $J$ gives a new valid upper bound on $H$.

| Dimension | $m$ | Degree | Input bound in millionths | $q$ | $J$ | Result for $H$ |
|---:|---:|---:|---:|---:|---:|:---|
|6|21|10|37,639|2,599,825|441,000|Excluded|
|7|21|7|37,639|2,709,482|940,685,760|Excluded|
|7|23|8|No correction|2,732,909|−2,805,979,968|$\le0.215167$|
|7|23|9|224,000|2,676,639|−310,292,928|$\le0.023794$|
|7|23|9|25,000|2,662,249|327,932,352|Excluded|

The [five stored rows](../src/tools/math-discovery/packing/quartic_frame_data.inc) use the initial 21-point bound or the preceding 23-point bound. An input bound smaller than the previous proved upper bound fails replay. Each row must reject a negative matrix diagonal and a lower constant. Each corrected row must also fail with the correction removed.

### Matching at the new pair limits

**If there are exactly 25 pairs in dimension six or 51 in dimension seven, the remaining graph has a matching covering all but one point.** On $n=23$ or $25$ remaining points it has at most two components. With two, the smaller has size 7 or 8 at $n=23$, and size 7 through 12 at $n=25$.

As above, every nonempty independent set must have more external neighbors than its size. Otherwise replacement gives at least 26 or 52 pairs. This forces minimum degree at least two and forbids bipartite components. By triangle-freeness each component has at least five vertices. No component has six. It would have an induced pentagon, and the sixth vertex would have to see two nonadjacent vertices of that pentagon. The sixth vertex and their common neighbor on the pentagon would be an independent pair with only two external neighbors.

A component of order $a$ supplies at least $b(a)=144a/(a+289)$ to the budget $k=(n-1)/2$ by the signed inequality. This also holds for any group of components. With three or more components, divide them into three groups. By concavity the total is at least $2b(5)+b(n-10)>k$ for both values of $n$.

A pentagon supplies **at least 2.682**. If an edge has depth at most $0.72$, its quartic is at most $0.186$. Weight both endpoints by $1/1.186$ and their common nonneighbor by one. This gives at least $1+2/1.186>2.682$. Otherwise every depth is at most $0.962$ by the consecutive-edge constraint $t^2-tu+u^2\le3/4$ and its value at $t=0.72$, $u=0.962$. On this interval convexity and the two endpoint checks give $Q(t)\le0.186+2.68(t-0.72)$. The mean depth is below $0.81$ by the pentagon eigenvalue bound above, so the mean quartic is at most $0.4272$. Giving each vertex weight $1/2$ supplies at least $3.75-2.5(0.4272)=2.682$. All these are lower bounds for $2\sum w-w^TQw$, with compatible chords discarded. Distinct components contribute additively as lower bounds. Checking $b(a)+b(n-a)$ with this improved value at five gives the two-component restrictions.

For the matching assertion suppose deficiency $d\ge3$. Take a largest maximizing Tutte–Berge deletion of size $s$. If $s=0$ there would be at least three components. Otherwise the $i$ singletons after deletion have all their neighbors in the deleted set, so $i<s$. The other $r=s+d-i$ factor-critical components have odd order at least five. From $s+i+5r\le n\le25$ one obtains $d=3$, $i=s-1$, $r=4$. Give the singletons weight one, omit the deleted vertices, and apply the component bounds. The four orders can only be $5,5,5,5$, $5,5,5,7$, $5,5,5,9$ or $5,5,7,7$. In all six cases across the two values of $n$ the total exceeds $k$. The [integer check](../src/tools/math-discovery/packing/d5_three_components.c) rounds each contribution down to millionths. Its masks 384 and 8064 use bit $a$ for a possible smaller order. The masks do not assert feasibility of any split.
