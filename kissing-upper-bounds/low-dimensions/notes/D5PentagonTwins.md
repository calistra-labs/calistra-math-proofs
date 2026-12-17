# Two pentagons in a five-dimensional kissing code

**Theorem.** Let 41 unit vectors in real dimension five have pairwise inner
products at most $1/2$. Put an edge at each product strictly below $-1/2$.
There cannot be two components of this graph that are cycles of order five.
The deep edges among the other 31 points are unrestricted.

This extends the [two-heptagon argument](D5CoupledCycles.md) to a different
number of sites and different rational weights. It applies also when the
31 exterior points include an antipodal pair. It leaves the existence
of a 41-point code open.

## Proof

Let $X$ be the 31 exterior points. Give the vertices $v_i$ of each pentagon
their cyclic order, with indices modulo five. All cross products between
the three groups have absolute value at most $1/2$. Within a pentagon this
also holds at distance two. Define
$$
 z_i=3+4\,v_i\cdot v_{i+1},\qquad
 w_i=1+\frac{31}{100}(z_{i-1}+z_i)
       -\frac{31}{200}(z_{i-2}+z_{i+1})
       +\frac{31}{200}z_{i+2},\qquad W=\sum_i w_i .
$$
Each $z_i$ is in $[-1,1]$. Since $\|v_{i-1}+v_{i+1}\|\le\sqrt3$,
$$
 z_{i-1}+z_i\ge6-4\sqrt3>-1.
$$
It follows that $w_i\ge 9/40$. The mean of the $z_i$ is at least $-1/2$,
so $W/5\ge307/400$. In particular $(5/W)^2<2$.

Draw a site $Y$ by giving each pentagon probability $1/2$ and then using
probability $w_i/W$ within the chosen pentagon, with its own value of $W$.
Draws are independent, including when a site is repeated. For the exterior
calculation attach an independent fair sign to each draw, retaining it
whenever the same index appears again in a product. Sample the members
of $X$ uniformly without replacement. Distinct exterior indices need not
be distinct lines.

### Positive forms

The exterior test uses the pair coordinates
$(4t+1)/3$, $2t$ and $t$ for exterior pairs, exterior-to-site pairs
and signed site pairs. Here $t$ denotes the relevant inner product.
Each coordinate is in $[-1,1]$. Use the four-point forms of the
[two-cycle proof](D5CoupledCycles.md) at degree 16 with pair degree
24. All 419 exterior matrices enter as nonnegative forms. No numerical
objective or energy inequality is needed.

For clarity, the following are the changes to the inner laws in that
proof. Resolve a pair of sites by its distance. Label distinct
pentagons by 0, the rim by 1, the chords by 2 and repetition by 6.
A distance-one pair uses coordinate $z_i$. A chord or cross pair uses
$2t$ before averaging the auxiliary signs. Repetition gives $t=1$
in the original orientation. Keep the two products to a common pole
chosen from $X$ or from a third independent draw. This gives the
two pinned laws through degree 14.

The projected spherical polynomials in the four-dimensional orthogonal
complement of the pole give positive forms by the addition theorem.
Multiply the one-site factors by powers in the pole coordinate and
sum over the sites. The constant mode, the difference of the two
pentagon sums and the two nonconstant circulant modes give squared
norms or sums of squared norms. In each nonconstant mode the reader
checks the full five-by-five circulant by the outward matrix test.
Its diagonal is $1+2^{-40}$ and is used at that value, including on
repeated sites. This handles the rounding of the two nontrivial
cosines without assuming exact trigonometric evaluations.

For three ordered draws the sorted distance words are exactly
$$
 (6,6,6),\ (0,0,6),\ (1,1,6),\ (0,0,1),\
 (1,1,2),\ (1,2,2),\ (2,2,6),\ (0,0,2).
$$
Indeed, for three distinct sites on a single pentagon the successive
arc lengths can only partition five as $1+1+3$ or $1+2+2$.
A word represents a single ordering of its edge distances. To recover
a pinned pair fix its distance and sum over distinct orderings of the
two remaining distances. When the pole must lie on the same pentagon
as the given pair, the sum is multiplied by two because each pentagon
has probability $1/2$. Repeated edges use the Chebyshev product rule.
These identities use moments through degree 12 and include the separate
normalization of each pentagon. In particular, the two incident edges
at a pole share that pole.

### Whole-pentagon consistency

Choose a pentagon uniformly and a uniform rotation and reflection of
its labels. Put $L(F)=\mathbb E[(5/W)^2 F]$. This positive functional
has mass below two. Averaging over the origin gives $L(w_0W/5)=1$.
The repeated-site mass and the integrals restricted to the rim and
chords, respectively, are
$$
 \frac{L(w_0^2)}{10},\qquad
 \frac{L(w_0w_1 F(z_0))}{5},\qquad
 \frac{L(w_0w_2 G(2v_0\cdot v_2))}{5}.
$$
To see this, sum $w_iw_j/(4W^2)$ over the ordered pairs on each ring.
Each starting vertex has one continuation on the diagonal and two
at each of distances one and two. The reader uses the rim moments
through degree 14 and the mass and first moment of the chords.
It also expands the even signed site-pair moments through degree 24.

For the simultaneous Gram matrix use the functions $1$, $T_1(z_i)$,
$T_2(z_i)$ and $T_1(z_i)T_1(z_j)$ for $i<j$. There are 21 functions.
Multiplying each by each of the five actual vectors gives a positive
Gram matrix of order 105. Further squares restrict the coordinates to
their closed intervals, enforce the consecutive-edge inequality
$3/4-a^2-b^2+ab\ge0$ for adjacent depths $a,b$ as in
[D5CoupledCycles](D5CoupledCycles.md), and test higher rim moments.
The dihedral identifications preserve $L$.

### Strict inequality

The [standalone reader](D5CoupledCycles.md) checks the 419 exterior
matrices and 225 additional matrices. It inserts 618 unrestricted
multipliers of exact equalities. The search slack does not occur in
the reader. Each term before collection is a nonnegative form or an
identity equal to zero. The following bounds round the sums of absolute
residual coefficients up.

| Functional | Coefficient sum below | Charge factor |
|:--|--:|--:|
| Exterior, excluding the constant | $7.268\cdot10^{-9}$ | 1 |
| Restricted pairs | $1.626\cdot10^{-12}$ | 1 |
| Pinned pairs | $1.349\cdot10^{-11}$ | 1 |
| Three-site words | $1.368\cdot10^{-12}$ | 1 |
| Tilted pentagon, including its mass | $1.155\cdot10^{-8}$ | 2 |

These factors follow from $|T_j(u)|\le1$ on
$[-1,1]$, the probability normalizations and $L(1)<2$.
The constant has upper endpoint below $-0.0022717316720$.
The reader obtains the following strict contradiction after charging
all residuals, with the right endpoint rounded up here.
$$
 0\le \text{sum of forms}\le -0.00227170129 < 0.
$$
