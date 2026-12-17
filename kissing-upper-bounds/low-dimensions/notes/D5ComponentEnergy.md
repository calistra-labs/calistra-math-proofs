# Three-point energy bounds for components of a 41-point code

The [integer verifier](../src/tools/math-discovery/packing/d5_component3_certificate.c) proves bounds on the energy of **any** group of $m$ points. The vertices may have arbitrary deep edges within the group. To use different groups additively, their cross products must lie in $[-1/2,1/2]$. The order and placement census uses these bounds along with the previously established small-component estimates. The general 41-point problem remains open.

## A dual inequality on the whole three-point domain

Use $P_j(1)=1$ for the normalized zonal polynomials on $S^4$. Take
$$
 F=.88127 P_2+P_4+.24657P_{10},\qquad
 U=-.10542153,\qquad D=F(1)-U=2.23326153 .
$$
Here $F\le U$ on the cross interval. The signed selection proof justifies the common budget $21.18412$ after rounding up. If $Q$ bounds $m^{-1}\sum_{a,b}F(a\cdot b)$ from above, the unit weights supply at least
$$
 \frac{mD}{Q-mU}
$$
toward this budget. The sum includes the diagonal.

Choose $L=\sum_{j=1}^{12}\ell_j P_j$ with $\ell_j$ at least the corresponding coefficient of $F$. Fix a pole $a$ and set $x=a\cdot b$, $y=a\cdot c$, $z=b\cdot c$. With $v_k(t)=(1,t,\ldots,t^{d-k})^T$, use
$$
 K(x,y,z)=\sum_{k=0}^d v_k(x)^T B_k v_k(y)\frac{R_k(x,y,z)}{k+1}
$$
with symmetric positive semidefinite $B_k$. The integral recurrence is
$$
 R_0=1,\qquad R_1=2(z-xy),\qquad
 R_{k+1}=2(z-xy)R_k-(1-x^2)(1-y^2)R_{k-1}.
$$
This is the [projected harmonic kernel](D5SixPairs.md) for $S^3$ multiplied by the projection lengths to power $k$. At a zero projection use polynomial continuity. For each pole, the sum of $K$ over all ordered $b,c$ different from the pole is nonnegative. Indeed the feature vectors for each projection are tensored with $B_k^{1/2}v_k$ and summed before taking the squared norm. Here $b=c$ is included. The dependence on $z-xy$ retains the signs of all three products.

Let $\eta=2^{-16}$. Use $H(t)=K(t,t,1)$ for $2d\le12$. Otherwise prove separately that $K(t,t,1)-H(t)\le\eta$ on $[-1,1/2]$ with a polynomial $H$ of degree at most twelve. Write $e=0$ or $\eta$, respectively. Verify
$$
 \sum_{\rm cyc}\big(L(x)+H(x)+(m-2)K(x,y,z)-\beta\big)\le\eta
$$
on $[-1,1/2]^3$ intersected with $1+2xyz-x^2-y^2-z^2\ge0$. The three cyclic terms choose the three poles. Every ordered triple of distinct vertices satisfies these inequalities.

Divide the sum over ordered distinct triples by $3m(m-2)$. Each ordered pair occurs with $m-2$ choices of third point and all three cyclic sums give the same total. Replacing $H$ by the true diagonal costs at most $(m-1)e$. The repeated and distinct $K$ terms together are nonnegative. Add $L(1)$ for the pair diagonal. The addition theorem gives $\sum_{a,b}(L-F)(a\cdot b)\ge0$. Consequently
$$
 Q=L(1)+(m-1)(\beta+\eta/3+e)
$$
is valid. This proof does not require an internal matching, antipodal symmetry or a prescribed graph.

## Paying for a matching

Put $T=1775/2048$. Two edges of depth at least $T$ meeting at a vertex would force the opposite product to be at least $2T^2-1>1/2$. This follows by projecting along the common vertex and applying Cauchy to the two perpendicular parts. Thus the deep pairs at this threshold form a matching. For odd $m$ at most $m-1$ ordered pairs qualify.

Allow a nonnegative fee $\lambda$ in the axial inequality,
$
 K(t,t,1)-H(t)\le \eta+\lambda\,{\bf1}_{t\le -T}.
$
The same triple inequality now costs at most $(m-1)\lambda/m$ extra in $Q$. With $t=-1+3u/2$ the change occurs at $u=91/1024$. The checker subdivides exactly to that dyadic endpoint, imposing the stronger inequality on the right including the endpoint. On the left it rounds the fee down when adding it to the lower Bernstein coefficients. It rounds the final cost up. The two new fee rows use $27674738937$ and $15826838304$ respectively in units of $2^{-37}$.

## Marking an uncovered vertex

In an odd group choose one vertex $p$ missed by this matching. Its product with every other vertex is strictly greater than $-T$. Give it mass $\rho=w/100$ and give each of the $n=m-1$ ordinary vertices mass one. Round every coefficient of $F$ up to a multiple of $100/2^{37}$, giving $\widehat F$. The difference is of positive type, so this increases or preserves the total energy. For each $1\le j\le12$ take a positive semidefinite matrix
$
 \begin{pmatrix} a_j&g_j\\g_j&b_j\end{pmatrix}.
$
Put $L=\widehat F+\sum_j a_jP_j$, $G=\rho\widehat F+\sum_j g_jP_j$ and $b=\sum_j b_j$. This correction also has nonnegative total contribution, by using the harmonic feature sum of the ordinary vertices and the feature of $p$ as the two inputs. A signed polynomial $V$ of degree at most twelve will cancel between the two tests.

At an ordinary pole enlarge each matrix $B_k$ by appending $h_k=\max(0,h-k)$ rows and columns for the marked neighbor. Use the monomials of degrees zero through $h_k-1$ there. Denote the ordinary kernel by $K$, its marked-to-ordinary block by $C$ and the diagonal of the marked-to-marked block by $R(x)$, evaluated on $(x,x,1)$. All blocks use the same projected factor $R_k/(k+1)$. For the pole $p$ take an independent kernel $Z$ on ordinary neighbors. The verifier checks the **entire** enlarged matrices together. In particular the mixed term $C$ need not be nonnegative on its own.

For ordinary triples prove the previous cyclic inequality with $m$ replaced by $n$, $L$ replaced by $L+V$, and $H=H_K$. For the second test put $x=p\cdot a$, $y=p\cdot b'$ and $t=a\cdot b'$ for distinct ordinary vertices $a,b'$. On the Gram domain with $x,y>-T$ prove
$
\begin{aligned}
 2G(x)+2G(y)+H_Z(x)+H_Z(y)+R(x)+R(y)\\
 {}+2(n-1)\big[Z(x,y,t)+C(x,t,y)+C(y,t,x)-V(t)\big]\le\eta .
\end{aligned}
$
Both axial estimates use zero fee. For the marked rows the verifier charges $e=2^{-21}$ instead of $2^{-16}$ when an envelope is needed. It adds $2^{-16}-2^{-21}$ to the left side before applying the standard axial test. Only the second test discards boxes whose upper endpoint in either marked coordinate is at most $-T$. All straddling boxes retain the full Gram test.

Sum the first inequality over ordinary ordered distinct triples and divide by $3(n-2)$. Sum the second over ordinary ordered distinct pairs and divide by $2(n-1)$. The two copies of the ordered sum of $V$ cancel. At each ordinary pole the repeated ordinary terms, the distinct ordinary terms, both orders of the mixed terms and one marked diagonal now constitute a nonnegative square. The terms at the marked pole form another nonnegative square. Replacing the envelopes by the true diagonals costs at most $n(n-1)e+ne$ in total. Including the harmonic diagonals therefore gives the following upper bound on the original weighted $F$-energy,
$
 E=n\left[L(1)+(n-1)(\beta+e+\eta/3)+e+\eta/2\right]
       +\rho^2\widehat F(1)+b.
$
The contribution is at least $D/(E/(n+\rho)^2-U)$. Rounding in the integer checker is outward at each division.

The [marked rows](../src/tools/math-discovery/packing/d5_anchor3_data.inc) store $m,d,w,h$, the upward adjustments in millionths to $\beta$ and the constant of $V$, followed by the proposed $\beta$, the twelve triples $(a_j,g_j,b_j)$, the zonal coefficients of $V$ and the two kernel records. All signed coefficients use scale $2^{-37}$. The marked diagonal has degree at most $2(h-1)$ and enters the second test exactly.

| $m$ | $d$ | $w$ | $h$ | $10^8 E/(n+\rho)^2$ upper bound | Contribution |
|---:|---:|---:|---:|---:|---:|
| 11 | 9 | 110 | 7 | 29169219 | 5.62373 |
| 13 | 9 | 110 | 7 | 23419401 | 6.57585 |
| 15 | 9 | 110 | 7 | 19177806 | 7.51434 |
