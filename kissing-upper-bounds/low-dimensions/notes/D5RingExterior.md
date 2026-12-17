# Odd cycles and a compatible measure outside nineteen signed points

Consider unit vectors in $\mathbb R^5$ with all distinct-point
products at most $1/2$. Call groups compatible when all products
across the groups have **absolute value** at most $1/2$. Write
$$
 J(t)=\frac{10542153+88127000P_2(t)+100000000P_4(t)+24657000P_{10}(t)}
 {223326153},\qquad I(\mu)=\iint J(x\cdot y)\,d\mu(x)d\mu(y),
$$
where $P_j(1)=1$ are the spherical polynomials for this dimension.
A group supplies $b$ if a nonnegative measure of mass $b$ on it
has energy at most $b$, including all diagonal terms.

**Theorem.** A probability measure compatible with nineteen signed
points has $I(\mu)>10^6/11586400$. The following supplies hold for
the indicated components of the deep graph, whose edges have product
strictly below $-1/2$.

| Component | Supply | Condition |
|:---|---:|:---|
| 7 | 3.92040 | Factor-critical |
| 7 | 3.97150 | Factor-critical with a nice pentagon |
| 9 | 4.95000 | Induced nine-cycle |
| 15 | 7.66630 | No graph condition |

These bounds exclude every marking of $7+15+19$ and $7+9+25$ and
the markings of $7+7+27$ that use a pentagon in a seven. The table
does not give 4.95 for an arbitrary nine. The parent
census defines the placement identifiers.
Existence at 41 remains open.

## Short rings and one pair

In a factor-critical component removal of any vertex leaves a
perfect matching. A nice odd cycle leaves a perfect matching on
its complement. A shortest such cycle is induced since a chord cuts
off a shorter odd cycle with an even path left to match. The
alternating path argument supplies such a cycle.
There are no triangles since the squared norm of a sum of the three
vertices would be negative. A seven therefore has either a nice
pentagon or an induced seven-cycle.

In the pentagon case write $x,y$ for the other two vertices.
They are adjacent. Both must touch the pentagon since removing one
still leaves a perfect matching. Their neighbor sets $A,B$ on
the pentagon are nonempty, disjoint and independent. Each has at
most two members. If both have one member we may take $A=\{0\}$
and $B=\{1\}$ or $\{3\}$ by rotating and reflecting the pentagon.
Otherwise swap $x,y$ if necessary and take $A=\{0,2\}$. Then
$B\subseteq\{1,3,4\}$ cannot contain both 3 and 4. Reflection about
1 exchanges them. This gives precisely the five rows of
the one-pair construction, now
also at $k=5$. Every missing edge in each row is compatible.
The argument is independent of the choice of signs of any points
in other components.

For the three angular bounds use the signed interval
proof with the Gram multipliers.
In particular the integer tree on each selected sector bounds
$2\sum_i w_i-\sum_{ij} w_iw_jJ(x_i\cdot x_j)$ from below, with
a nonnegative choice of weights on that leaf. For mass $M$ and
energy $E$, the inequality $2M-E\ge b>0$ implies $M>0$ and
$bE\le 2bM-b^2\le M^2$. Rescaling the weights by $b/M$ gives the
claimed supply. The interval proof includes the signed savings
on compatible pairs. It makes no claim that replacing the kernel
by its positive part preserves the numbers.

Calistra SAT selects sectors and emits LRAT, using the native
parity basis for odd edge sets. Calistra SMT can propose
permutations. The C11 verifier checks the edge masks, symmetries,
rational leaf enclosures and Boolean refutation. The tree sizes
below count nodes and leaves in the replay.

| Order | Ring | Shape | Sectors | Nodes | Leaves | LRAT steps |
|---:|---:|:---|---:|---:|---:|---:|
| 7 | 5 | 2 | 20 | 834 | 427 | 18 |
| 7 | 5 | 3 | 16 | 136 | 76 | 26 |
| 7 | 5 | 4 | 13 | 119 | 66 | 21 |
| 7 | 5 | 5 | 24 | 298 | 161 | 23 |
| 7 | 5 | 7 | 12 | 70 | 41 | 349 |
| 7 | 7 | cycle | 5 | 4145 | 2075 | 17 |
| 9 | 9 | cycle | 9 | 493 | 251 | 382 |

Each file also gave six rejections including a bad parity
endpoint, a future LRAT hint and an invalid permutation.

## Selecting the angular targets

The proposal command `--basis-cycle-fields` uses an entire
cyclic Gram matrix. For each rim edge let $z_i=4x_i\cdot x_{i+1}+3$
and for each chord let $z_{ij}=2x_i\cdot x_j$. These variables lie
in $[-1,1]$. A product of two polynomials in the rim variables
times a single Gram entry needs at most one chord. Averaging the
matrix over rotations and reflections identifies the coefficients
of all such products on the same orbit. The contractions include
the squared norms of sums of polynomial multiples of all the
vertices simultaneously. For successive rim products $a,b$ use
$3/4-a^2-b^2+ab\ge0$, since the closing cosine $1/2$ lies between
the two extreme cosines permitted by the angles
$\arccos(-a),\arccos(-b)$. Their sum is at least $\pi/3$ and their
absolute difference at most $\pi/3$.

The proposed weights can depend on every rim edge. In bounding
them from below, use $z_{i-1}+z_i\ge6-4\sqrt3>-1$ on the
incident terms and the absolute sum of the remaining coefficients.
On H100 the seven-cycle proposal gave about 3.920485 and the nine
about 4.95324. These are search diagnostics. Only the independent
angular certificates give the rational bounds above.

## Fifteen signed points and the exterior of nineteen

For the fifteen use exactly the linked
marginals at the higher mass 7.66630.
All eight possible counts of marked pairs pass. The upper endpoint
in the last case is below $-0.0000041081$. This argument uses a
nonnegative combination of the energy tests for the trial weights,
so at least one of the weights passes. It requires no uniformity of
the weights among different components.

For nineteen, mark the pairs with product below $-905/1000$. Two
marked edges cannot meet since their other ends would have product
greater than $2(905/1000)^2-1>1/2$. The count $p$ lies from zero
to nine. Use the exterior argument
with nineteen fixed indices and four labels for independent draws
from the symmetrized measure. Reflection preserves compatibility and
energy. The labels can coincide in their values. A word of $r$
distinct labels with $k$ specified draw positions has fine patterns
with conditional probabilities
$$
           \frac{(19-2p)_v(p)_w 2^w}{(19)_{r-k}},
$$
where $v$ counts uncovered signed vertices and $w$ counts different
marked pairs used. Each represented pair has two choices of first
endpoint. The second endpoint, when present, is forced. Summing these
probabilities gives one. The fine and coarse laws thus represent
the very same integral after the interval coordinate changes.
The diagonal convention for formal draws and the ordinary diagonal
of the finite population are as in the measure proof.

For each $p$ the reader bounds $Q_f+Q_c+10^6/11586400-I(\mu)$
from above, where $Q_f,Q_c$ are sums of nonnegative block
contractions. Degrees are 8 and 16 in the fine law and 14 and 24
in the coarse law, listing the four-index and lower-arity ceilings.
The reader regenerates all 10,546 coarse terms and bounds terms
beyond the shared range in the original coordinates. The omitted
cost is below $6\cdot10^{-13}$ in every row. It changes coordinates
on retained terms and charges all nonconstant coefficients by
absolute magnitude. Each Chebyshev product has absolute value at
most one. Upper endpoints below have been rounded toward zero.

| $p$ | Positive blocks | Upper bound |
|---:|---:|---:|
| 0 | 772 | $-0.0003994393$ |
| 1 | 1087 | $-0.0001283235$ |
| 2 | 1264 | $-0.0000493013$ |
| 3 | 1313 | $-0.0000691493$ |
| 4 | 1325 | $-0.0000408097$ |
| 5 | 1325 | $-0.0000454804$ |
| 6 | 1325 | $-0.0000455734$ |
| 7 | 1325 | $-0.0000495263$ |
| 8 | 1313 | $-0.0000855077$ |
| 9 | 1141 | $-0.0001344606$ |

All ten rows are strictly negative, proving the claimed energy
inequality.
