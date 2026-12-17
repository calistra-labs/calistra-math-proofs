# A pentagon and a seven-site measure in dimension five

**Theorem.** In a kissing code of 41 unit vectors in real dimension
five, draw an edge for a product strictly below $-1/2$. There cannot
be two components of the following kinds simultaneously.

* One component is a pentagon.
* One is factor-critical of order seven and contains a nice pentagon.

Here factor-critical means that deletion of any one vertex leaves a
perfect matching. A nice cycle leaves a perfect matching on its
complement in the component.

The 29 other vectors have no restrictions on their deep graph. The
proof also gives a bound for *every* probability law on seven sites
in this setting. It imposes no shape condition on those sites for
the geometric part. In particular it does not assume an unproved
lower bound on the depth of their edges.

## Two independent inequalities

Use the normalized Gegenbauer polynomials of the four-sphere. Write
$$
 J(t)=\frac{10542153+88127000P_2(t)+100000000P_4(t)+24657000P_{10}(t)}
              {223326153},\qquad B=\frac{397150}{100000}.
$$
For probability weights $q$ on sites $y_1,\ldots,y_7$ put
$I(q)=\sum_{i,j}q_iq_jJ(y_i\cdot y_j)$. Include all coincidences.

**Graph inequality.** Under the seven-site hypothesis some $q$ has
$I(q)\le1/B$. Indeed, the two vertices $a,b$ off the pentagon are
adjacent. Each has a neighbor on the pentagon, since deleting its mate
leaves a perfect matching. No three deep edges form a triangle, by
the squared norm of the sum of three vectors. Thus the pentagon is
induced and the two attachment sets are nonempty, disjoint and
independent. If both sets are singletons, their cyclic distance is
one or two. Otherwise arrange the larger set at $0,2$. The other is
$\{1\},\{3\}$ or $\{1,3\}$ up to reflection, since 3 and 4 are
adjacent and interchangeable. These are precisely the five masks
$2,4,3,5,7$ of `da_graph` at order seven.

For those five masks the angular replay at the
price $B$ gives nonnegative weights $w$ such that
$2m-E(w)\ge B$, where $m=\sum_iw_i$ and $E$ is the ordered $J$-energy.
Equivalently one may use a mass-squared over energy lower bound.
In the first form, $m>0$ and
$$
 E(w)\le 2m-B\le m^2/B.
$$
Take $q_i=w_i/m$. The angular replay checks the interval witnesses
and the finite Boolean cover, including the proof steps. Its input
is separate from all semidefinite matrices below.

**Geometric inequality.** Let $A$ be a deep pentagon, $Y$ any seven
points and $X$ the remaining 29 vectors. Suppose every product
between different groups lies in $[-1/2,1/2]$. Within each group
the kissing constraint holds. Then **every** probability law on $Y$
satisfies $I(q)>1/B$. We prove this by contradiction below.

For two components as stated, the cross-group hypothesis follows
immediately from the definition of the deep graph. The inequalities
are contradictory, proving the theorem.

## Shared sampling law

Number the pentagon vertices $v_i$ modulo five. Use the same weights
as in the [two-pentagon calculation](D5PentagonTwins.md),
$$
 z_i=3+4v_i\cdot v_{i+1},\quad
 w_i=1+\frac{31}{100}(z_{i-1}+z_i)
       -\frac{31}{200}(z_{i-2}+z_{i+1})
       +\frac{31}{200}z_{i+2},\quad W=\sum_i w_i .
$$
The two neighbors of a vertex have sum of norm at most $\sqrt3$,
so $z_{i-1}+z_i\ge6-4\sqrt3>-1$. Hence $w_i\ge9/40$ and
$W/5\ge307/400$. Set $\alpha=43/100$, $\beta=57/100$.
Draw independently with probabilities $\alpha w_i/W$ on the
pentagon and $\beta q_i$ on the seven sites. A weight may vanish.

Choose the indices in $X$ uniformly without replacement and use up
to four independent formal draw indices. Each formal index carries
an independent fair sign, retained when the index recurs in a sum.
Distinct formal indices may select the same site. The
exterior four-point argument applies with
coordinates $(4t+1)/3,2t,t$ on exterior, cross and draw pairs.
These coordinates lie in $[-1,1]$. We use only the 419 nonnegative
forms in the file. We do not use an energy objective for this
symmetrized law. Its pair moments are retained through degree 24.

### The seven-site constraint

Restore the original orientations of the draws for the following
charts. An edge label between draws is 0 across groups, 1 on a
pentagon rim, 2 on a pentagon chord, 3 on a deep pair of $Y$, 4 on
a distinct compatible pair of $Y$ and 6 on a coincidence. The
coordinates are $3+4t$ for labels 1 and 3, $2t$ for 0, 2 and 4,
and the product is 1 for label 6. All masses are unconditional.
Let $d=\beta^2\sum q_i^2$ and let $L_r$ denote the restricted
ordered pair integral on label $r$. The scalar tests are
$$
 d\ge\beta^2/7,\qquad d+L_3(1)+L_4(1)=\beta^2,\qquad
 D=\beta^2/B-d-L_3(J)-L_4(J)\ge0.
$$
They follow from Cauchy–Schwarz, total mass and the assumed
$I(q)\le1/B$. In $L_r(J)$ the argument is the physical product $t$.
For the residual estimate $d,D\le1$ since $J$ has nonnegative
Gegenbauer coefficients, so $I(q)\ge0$. The reader uses the
following exact coefficients of $J$ in ascending powers of $t^2$,
with common denominator 4764291264.

`-19611, 19086875, -8423668750, 47680473750, -64709214375, 30197633375`

They follow by the normalized Gegenbauer recurrence. The reader
evaluates the pullback in the Chebyshev basis by multiplication and
outward interval arithmetic.

For the pair law on $A$, let $L$ average over the dihedral action
with multiplier $(5/W)^2$. It has mass below two and
$L(w_0W/5)=1$. The repeated mass is $\alpha^2 L(w_0^2)/5$.
For distance $j=1,2$, the corresponding integral of a function of
the product is $2\alpha^2 L(w_0w_j F(v_0\cdot v_j))/5$.
These factors count both directions. The repeated mass in the full
law adds $d$. The even signed draw-pair moments are now obtained
by summing all the chart integrals, including $Y$ and the cross
pairs. This conditions on a single pentagon, with the same
whole-pentagon Gram and interval tests as in the two-pentagon proof.

### Pinned laws and three-site words

For two draws keep both products with the same pole, which is
either an exterior point or another draw. Resolve the pair by
label, retaining the two pole coordinates. Average the signs on
the full exterior laws when recovering the chart sums. This gives
the degree-14 pinned identities. The homogeneous projected harmonic
recurrence is
$$
 H_0=1,\quad H_1=u=t_{ij}-t_{ip}t_{jp},\quad
 H_l=\frac{2l}{l+1}uH_{l-1}
       -\frac{l-1}{l+1}(1-t_{ip}^2)(1-t_{jp}^2)H_{l-2}.
$$
It is the addition formula on the four-dimensional orthogonal
complement of a unit pole $p$. In particular these kernels are
positive semidefinite even when an individual projection vanishes.
Multiply each field by a polynomial in its own pole coordinate.

The constant mode sums both groups. For fields invariant under
reversal also test the difference of the two group sums. For
sign-odd fields take the within-group squares separately and add.
Each nonzero pentagon frequency uses its full checked circulant
and omits cross pairs. In that test the seven-site summand has
the all-ones matrix plus $2^{-40}$ on its diagonal. On the pentagon
the diagonal of the checked matrix is likewise $1+2^{-40}$.
Thus both use the same charged coincident term. The calculation
uses no idealization of the rounded phase coefficients.

The following sorted labels exhaust the three-site possibilities.
Each word describes one ordering of its edge labels.
$$
\begin{array}{lllll}
666&006&116&001&112\\
122&226&002&336&003\\
334&344&446&004&444
\end{array}
$$
For $Y$, only the word 333 is ruled out for three distinct sites
in that group. For $A$ the successive arcs sum to five. Cross-group
triples have two cross pairs. To marginalize, fix the first pair
label and sum over distinct orderings of the other two labels. For
coincident products use $T_i T_j=(T_{i+j}+T_{|i-j|})/2$.
The within-group reconstruction divides by $\alpha$ or $\beta$
for a fixed distinct pair in that group. The single coincident
label can involve either group, so there is no such division for
that label.

The remaining degree-12 squares use a sampled site as pole.
For each shell about the pole, sum the projected fields over all
sites in the shell with their actual probabilities. Include the
uniform sum over $X$ as a further row. The square of this row
uses distinct exterior points with weight $28/29$ and an identical
point with weight $1/29$. The mixed terms use the pinned law with
one exterior point. All site-site entries use the three-site
words. On the opposite group and exterior rows use only fields
even under reversal. On the pentagon also take oriented shell
differences, assigning the two senses of each distance opposite
signs. Two such signs agree when the sites coincide or the distance
is the absolute difference of the shell radii. In the other cases
they disagree. For a pole in $Y$ these difference rows are zero.
This constructs every block as the average of a Gram matrix, with
the same pole used in both factors of every product.

### Outward contradiction

The standalone checker expands the positive forms plus 940
identities. The scalar coefficients of equalities are the binary64
numbers in the multiplier file interpreted exactly. Their signs
are unrestricted. The optimization slack has no term in the
reconstruction. As in the Schur correction proof,
each unabsorbed coefficient costs its outward absolute value,
multiplied by the mass bound for its functional. All Chebyshev
products have absolute value at most one.

| Part | Outward coefficient sum below | Multiplier |
|:--|--:|--:|
| Exterior except the constant | $4.260\cdot10^{-10}$ | 1 |
| Pair charts and scalars | $1.750\cdot10^{-14}$ | 1 |
| Pinned pairs | $9.910\cdot10^{-14}$ | 1 |
| Three-site words | $2.005\cdot10^{-13}$ | 1 |
| Whole pentagon including its mass | $1.873\cdot10^{-10}$ | 2 |

The constant has upper endpoint below $-0.0000248923517583$.
The 419 exterior matrices and 306 auxiliary matrices therefore give
$$
 0\le\text{sum of nonnegative forms}\le-0.00002489155092<0 .
$$
The geometric inequality follows.
