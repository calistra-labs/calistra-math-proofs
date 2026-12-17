# Two cycle obstructions with an unrestricted signed exterior

Take 41 unit vectors in $\mathbb R^5$ with off-diagonal products
at most $1/2$. The deep graph joins pairs whose product is strictly
below $-1/2$. Two sets are compatible if their cross products have
absolute value at most $1/2$.

**Theorem.** Neither of the following subconfigurations can occur.

1. An induced deep cycle of length 23 compatible with the other
   18 points.
2. Two disjoint induced deep cycles of length seven compatible
   with one another and with the other 27 points.

In each statement the remaining points retain their signs. Their
deep graph is arbitrary. All three inequalities below are strict
after charging the full residual on the closed charts. They
exclude whole graph families. The 41-point existence question
remains open.

## A cycle of length 23

Let $U=675/1000$, write the ring as $v_i$ modulo 23 and put
$t_i=v_i\cdot v_{i+1}$. The first certificate proves
$$
 Q_1+\frac1{23}\sum_i t_i^2-U^2<0
$$
when every $t_i$ belongs to $[-1,-U]$. Here $Q_1$ is nonnegative.
Hence some depth is below $U$. Rotate to make this the closing
edge. The twelve even positions $0,2,\ldots,22$ have just one
deep edge between their two ends. They form ten ordinary lines
and two exceptional lines. All twelve are compatible with the
18 exterior points. Write $t=v_0\cdot v_{22}$.

The second certificate proves
$$
 Q_2+Q_3+1-(t/U)^2<0,\qquad Q_2,Q_3\ge0
$$
on the interval $1/2\le |t|\le U$. This contradicts the first
certificate. In particular the two steps need no estimate for
the fraction of shallow edges.

Both readers use the alternating set construction.
The signed test uses the dihedral group on ring labels and a
separate permutation of the exterior. The line test independently
randomizes each line sign once per index. The second law deletes
one uniformly chosen exceptional endpoint and forgets which
surviving line was exceptional. An ordered sample containing $q$
exceptional indices survives $2-q$ of the two possible deletions.
The checker pulls each moment of the deleted sample back using
these counts, verifying total mass before merging coefficients.
A product of two edges incident to the same signed index uses the
same vector in both factors.

| Test | Full degree | Pair degree | Matrices | Reduced moments | Outward upper bound |
|:---|---:|---:|---:|---:|---:|
| Signed cycle | 12 | 24 | 597 | 19,417 | $-3.12854449$ |
| Exceptional pair and deletion | 8 and 16 | 16 and 24 | 960 and 419 | 3,335 on the fine law | $-0.03361623$ |

The second row charges the error in the full linked inequality.
In the producer the coefficient of a trace normalization has no
geometric term. Correct the physical row coefficients after
dropping that normalization. The two results above are from the
standalone reader, which computes the actual polynomial for each
row and has no optimization variables.

## Two heptagons

The [single-measure comparison](D5PentagonEar.md) would combine
two contributions of $3.92040$ to get $7.84080$. The available
exterior threshold is $7.877141$. Here one distribution has to
work in the exterior test, in both versions of a test with a fixed
pole, on ordered triples of sites and on the entire heptagon.
This preserves information about the positions of the two ends of
a chord even when only the distributions of their products with
a third point enter a calculation.

### Distribution on actual sites

Write $X$ for the 27 signed points. In each heptagon write $v_i$
for its seven sites in cyclic order. Let $a_i=-v_i\cdot v_{i+1}$
and $z_i=3-4a_i$. Use the following rational numbers on **each**
ring before normalizing, with indices taken modulo seven.
$$
\begin{aligned}
 (c_0,\ldots,c_6)&=(39000,-15600,6240,-4992,6240,-15600,39000)/100000,\\
 w_i &=1+\sum_{j=0}^6 c_j z_{i+j},\qquad W=\sum_iw_i,\qquad
 p_i=\frac{w_i}{2W}.
\end{aligned}
$$
Indeed $\|v_{i-1}+v_{i+1}\|\le\sqrt3$ gives
$z_{i-1}+z_i\ge6-4\sqrt3>-1$. Every $|z_i|\le1$, so
$w_i\ge1-.39-.312-.1248-.04992=.12328$. The mean of the $z_i$
is at least $-1/2$ and $\sum c_j=.54288$. Thus $W/7\ge.72856$.
Each ring has mass exactly $1/2$, regardless of the other one.

Let $Y$ denote an independent draw with these probabilities on
the fourteen sites. For the outer test attach an independent
fair sign to each draw. Use the signed exterior
construction with no energy objective.
An ordered sample of $r$ members of $X$ has distinct indices and
each such sample has weight $1/(27)_r$. Formal positions denoting
draws from $Y$ are independent, including when their sites happen
to coincide. The signs are fixed within each draw. The pair
coordinates used by the outer test on $XX,XY,YY$ are respectively
$(4t+1)/3,2t,t$ for the indicated dot product $t$. The four-point
part contains squares, interval and determinant localizers, the
addition formula, projected harmonic sums and two-row harmonic
sums. The finite-law argument and the
independent-draw contraction factors in the exterior construction
give a nonnegative sum for every positive semidefinite coefficient
matrix. The checker uses all 419 matrices from this law.

### Splitting a pair at a pole

Separate the latent sites of two draws by the relation $r$.
Use $*$ for a repeated site, $0$ for opposite rings, and
$r=1,2,3$ for shorter cyclic distance on the same ring.
For a pair on one ring use its original signs and allow a
simultaneous reversal of that ring. Signs of different rings are
independent. This refines the calculation of sign-invariant
moments of the outer law. For these moments the change of sign
convention has no effect. Define the internal coordinate $z$ by
$$
 t=1\ (r=*),\qquad t=(-3+z)/4\ (r=1),\qquad
 t=z/2\ (r=0,2,3).
$$
Every restricted law carries its probability mass. There is no
division by the probability of the restriction.

For a pole $u$, take either a uniform member of $X$ or another
independent signed draw from $Y$. Write $R=1/2$ or $1$ respectively
and $b=u\cdot v_i/R,\ c=u\cdot v_j/R$. On a common ring it
suffices to store $T_d(z)T_s(b)T_t(c)$ with $s+t$ even. On
opposite rings both $s+d$ and $t+d$ must be even. The pole sign
in this calculation is independent of the first two sites.
For a repeated site $b=c$, and
$$
 T_s(b)T_t(b)=\tfrac12(T_{s+t}(b)+T_{|s-t|}(b)).
$$
Expanding $T_d$ of the actual product affinely on each chart and
adding its five contributions recovers the original invariant
moment. The same operation without a pole gives the even pair
moments through degree 24. In particular the loose pair portion
is precisely the union of relations $0,2,3$. Its even moments
through degree 14 must agree with that union.

For every triple use squares, squares times $1-z^2$ or the
corresponding slack in another coordinate, and squares times
$1-\alpha^2-\beta^2-\gamma^2+2\alpha\beta\gamma$, where
$\alpha,\beta,\gamma$ are the three physical products. The
last factor is a Gram determinant. These are all nonnegative.
Reversals of signs split the squares by parity. Only terms
invariant under the permitted reversals remain.

### Projected harmonics with the same pole

For fixed $u$ put $r_i=v_i-(u\cdot v_i)u$, $A=r_i\cdot r_j$
and $B=\|r_i\|^2\|r_j\|^2$. The homogeneous addition formula
in the four-dimensional orthogonal complement gives the positive
semidefinite matrix with entries
$$
 H_0=1,\quad H_1=A,\quad
 H_f=\frac{2f}{f+1}A H_{f-1}-\frac{f-1}{f+1}B H_{f-2}.
$$
The diagonal is $\|r_i\|^{2f}$. The formula is polynomial also at
a zero projection.

For one parity $e$ use fields
$p_i T_{2j+e}(u\cdot v_i/R)$ times these harmonic features.
Multiply the feature Gram matrix entrywise by a positive
semidefinite matrix on the indices, sum over both indices, then
average the pole. These are squared tensor norms. We use constant
weights on each ring, the difference of the two constant modes,
and three circulants on each ring with no cross-ring terms.
For odd $f+e$ the average over the two ring signs kills the
cross terms. The three circulants use the entries of the
function `cu_phase`. Each is checked directly as a seven-by-seven
matrix. Their diagonal $1+2^{-40}$ is included in the expanded
coefficients. No assertion about the accuracy of cosines is
required. The pair split evaluates these sums including all
diagonal terms with their actual probabilities.

### Three draws with specified distances

For three independent sites write the three pair relations
in nondecreasing order, taking $*$ last. The possible words are
$$
 ***,\quad 00*,\quad 11*,\quad 001,\quad112,\quad123,\quad133,
 \quad22*,\quad002,\quad223,\quad33*,\quad003 .
$$
For three distinct sites in one ring one of the three smaller
arc lengths is the sum of the others or the three sum to seven.
A triple meeting both rings has exactly two cross pairs. This
explains the list including repetitions.

Store the integral for **one fixed order** of each word. The
sites are exchangeable. Permuting the slots of a triangle
permutes its three edges in all six ways, so sorting exponents
within equal relation labels preserves the integral. The two
coordinates of relation zero in a word $00r$ reverse sign
together. At a repeated site use the single nonconstant
coordinate and the Chebyshev product formula. The completely
repeated word has mass $\sum p_i^3$ with the sum over all sites.
The two-by-two matrix with first row $(1,\sum p_i^2)$ and second
row $(\sum p_i^2,\sum p_i^3)$ is positive semidefinite since it
is the second moment of $(1,p_i)$ under the probabilities $p_i$.

To reconstruct one pinned moment with a $Y$ pole, fix its pair
relation. Enumerate **distinct** orders for the other two
relations of a permitted word, using the physical products for
the pole coordinates. Add the chart expansions. This computes
the same invariant moment as the pinned law through degree 12.
For the constant pole field and two sites in the same ring one
can instead restrict the pole to their ring and multiply by two.
The conditional probability is exactly $1/2$. This includes the
case of a repeated site. `cu_glue` uses the same left-hand
moment for both versions.

### Keeping the whole ring

There is a final law on all seven vertices at once. Choose a
ring uniformly, then a uniform rotation and reflection. Denote
by $L(F)$ the expectation of $(7/W)^2 F$ without dividing by
the mean of the tilting factor. It is a positive functional of
mass at most $1/.72856^2<2$. Its normalization identity is
$L(w_0 W/7)=1$. The repeated mass, the rim integral of $F$,
and the distance-$d$ chord integral of $G$ have respective values
$$
 \frac{L(w_0^2)}{14},\qquad
 \frac{L(w_0w_1F(z_0))}{7},\qquad
 \frac{L(w_0w_dG(2v_0\cdot v_d))}{7},\quad d=2,3.
$$
For the first formula each starting site has one continuation.
Each nonzero distance has two. Substituting $p_i=w_i/(2W)$
and averaging the origin proves the formulas. Use degrees through
14 on the rim, and the mass and first moment on each chord.
Also use the rim formula directly in the expansion of every
even outer pair moment through degree 24. The other terms in
that expansion are the diagonal and the loose pair.

The $252$ by $252$ block is the Gram matrix of the seven actual
site vectors multiplied by 36 scalar functions of the seven
rim coordinates. The functions are $1$, the first two
Chebyshev polynomials of each coordinate and the 21 distinct
two-coordinate products of degree one in each. Additional
squares localize the rim and chord coordinates to $[-1,1]$.
For consecutive depths $a,b$ and the product $t$ between the
two other endpoints, $|t-ab|\le\sqrt{(1-a^2)(1-b^2)}$.
If $ab\ge1/2$, the bound $t\le1/2$ puts $1/2$ in that
interval. If $ab<1/2$, the difference between the two angles
$\arccos a,\arccos b$ is at most $\pi/3$, so its upper end
is again at least $1/2$. Thus $3/4-a^2-b^2+ab\ge0$. This is
the additional localizer. Larger univariate degrees are used in
squares involving a central edge and neighboring edges. Every
term in the final expansion has at most one chord. The checker
sums equivalent terms only under the dihedral action, which
preserves the tilted law.

### Strict contradiction

The [reader](D5CoupledCycles.md) adds the nonnegative
forms and arbitrary scalar multiples of the 773 equalities.
All matrix dimensions and auxiliary row labels are reconstructed.
Every multiplier is a finite binary64 value used as an exact
input to interval arithmetic. No slack for the numerical
optimization is a moment of a physical configuration. The
producer omits its singleton matrix and removes that coordinate
from the correction system. The verifier has no such coordinate.

The following are upper bounds on sums of absolute coefficients.
Every ordinary restricted moment has magnitude at most one.
The whole-ring column must be charged **twice**, including its
tilted constant. All endpoints in the table are rounded up.

| Terms | Bound |
|:---|---:|
| Outer residual | $4.963\cdot10^{-9}$ |
| Pairs and repeated sites | $1.037\cdot10^{-13}$ |
| Pinned pairs | $9.064\cdot10^{-13}$ |
| Ordered distance words | $1.452\cdot10^{-12}$ |
| 1,299 whole-ring moments before doubling | $2.225\cdot10^{-9}$ |
| Constant | $-0.00263252231466$ |
| Entire sum after charging all residuals, from interval replay | $-0.00263251290033$ |

The last number is negative, contradicting nonnegativity. This
argument allows degenerate Gram matrices and equality on every
compatible boundary. It uses no assumption about the signs of
the two cycles relative to one another.
