# A pentagon, a seven-cycle with one matched pair and 27 other points

Consider a code of unit vectors in $\mathbb R^5$ with distinct-point
inner products at most $1/2$. Join vertices whose inner product is
strictly below $-1/2$. Call two groups compatible if every product
between the groups has absolute value at most $1/2$.

**Theorem.** Three mutually compatible groups with the following
properties cannot coexist.

* Five vertices induce a cycle.
* Nine vertices induce a factor-critical graph with a shortest nice
  odd cycle of length seven.
* There are 27 more signed points, with arbitrary deep graph.

A nice cycle is one whose complement in the graph has a perfect
matching. The result rules out every surviving placement on
$5+9+27$ in the parent list. It leaves
the existence question at 41 open.

## Proof

Use the positive-type kernel
$$
 J(t)=\frac{10542153+88127000P_2(t)+100000000P_4(t)+24657000P_{10}(t)}
 {223326153},
 \qquad I(\mu)=\iint J(y\cdot z)\,d\mu(y)\,d\mu(z),
$$
where $P_j$ is the spherical polynomial in dimension five with
$P_j(1)=1$. All energies include the diagonal. The kernel
test gives $J\le0$ on $[-1/2,1/2]$.

### Short components

For a pentagon the signed angular certificate gives nonnegative
weights with $2M-I(w)\ge2.98450$ where $M$ is their total mass.
For the specified nine it gives $2M-I(w)\ge4.89300$. The weights
can depend on the Gram matrix.

Here is the graph reduction. Three deep edges on three points are
impossible by taking the squared norm of their sum. A chord of the
seven-cycle would leave a shorter nice odd cycle using the even arc
between its ends. The interior of the unused arc can be paired. The
two remaining vertices $x,y$ are adjacent by niceness. Each must
touch the cycle since removing its mate leaves a perfect matching.
Their neighbor sets $A,B$ on the cycle are nonempty, independent and
disjoint. For $a\in A$ and $b\in B$ the even arc together with
$a,x,y,b$ is a nice odd cycle. Thus the odd arc from $a$ to $b$ has
length at most three.

Fix $b$. The possible neighbors of $x$ have offsets $-3,-1,1,3$
from $b$. Two of them separated by four or six along this list of
positions give a shorter nice odd cycle via $x$ and the complementary
arc. Match $b$ to $y$ and pair the even strings on its two sides.
The same argument applies at the other end. Therefore either both
sets are singletons or we may choose $A=\{0,2\}$. In the second case
$B\subseteq\{-1,1,3\}$ cannot contain both extremes. Reflect about 1.
This yields the five rows for the nine below. The ring edges and
$xy$ are mandatory. Pairs outside this edge list and the given
attachments are compatible.

| Order | Mask | $A$ | $B$ | Replay nodes | Leaves | LRAT steps |
|---:|---:|:---|:---|---:|---:|---:|
| 5 | 0 | — | — | 115 | 59 | 6 |
| 9 | 2 | 0 | 1 | 1,352 | 702 | 566 |
| 9 | 3 | 0,2 | 1 | 898 | 468 | 783 |
| 9 | 4 | 0 | 3 | 56,994 | 28,512 | 517 |
| 9 | 5 | 0,2 | 3 | 14,964 | 7,512 | 780 |
| 9 | 7 | 0,2 | 1,3 | 1,309 | 669 | 1,099 |

Node counts are the totals printed by the reader for each shape.
The signed angular verifier proves these bounds
on the entire continuous domains. Calistra SAT and the XOR basis
supply the odd supports and sectors. The standalone reader checks
the supports, Gram and interval inequalities on the leaves, the
symmetries and the refutations covering the sectors. A partial list
of valid support inequalities suffices since every one holds over
the entire graph domain. The sector covers must be complete.

For either bound $b$, $M>0$ and
$bI(w)\le 2bM-b^2\le M^2$. Rescale the weights by $b/M$. The new
mass is $b$ and the energy is at most $b$. Combining the two
measures gives total mass $7.87750$ and energy at most that mass by
compatibility. Dividing by the mass gives a probability measure
$\mu$ compatible with the 27 points and
$$
 I(\mu)\le 100000/787750.
$$

### A sharper inequality outside 27 points

For **any** probability measure $\mu$ compatible with the 27 points
the third certificate gives
$$
 I(\mu)>1000000/7877141.
$$
This contradicts the previous display. All displayed thresholds are
exact rationals. The slack in the mass comparison is $0.000359$.

The test uses the signed exterior construction.
Sample from 27 signed indices without replacement and use up to four
independent draws from $\mu$. Two draws can give the same point. Give
each draw an independent fair sign, constant throughout a product of
entries involving that draw. The energy is unchanged since $J$ is even.
The three pair intervals are $[-1,1/2]$ for distinct signed points,
$[-1/2,1/2]$ across populations, and $[-1,1]$ between draws. Transform
each interval affinely to $[-1,1]$.

Let $Q$ be the sum of nonnegative expectations reconstructed from
the coefficient matrices. Localizing factors are nonnegative on the
corresponding charts. The projected harmonic and two-row forms are
squared norms as in the compatible-measure proof.
The reader checks positivity of the matrices with outward arithmetic.
It expands $Q-I(\mu)$ in products of Chebyshev polynomials. If
$I(\mu)\le 1000000/7877141$, the constant in the upper bound on $Q$
is below $-6.63128\cdot10^{-9}$. Every remaining expectation has
absolute value at most one. The total outward charge is below
$1.756\cdot10^{-9}$, giving $Q<0$ and proving the claim.

| Family | Count |
|:---|---:|
| Localizing forms | 318 |
| Spherical harmonics | 24 |
| Projected harmonics | 44 |
| Two-row forms | 33 |
| Distinct moments in replay | 19,185 |

The previous mass threshold was $7.891866$. Even combining $4.893$
with the earlier $2.995$ pentagon bound would fall short of that
threshold. The new search uses the degree-18 layer on all-signed
quartets with a single-edge leading term, keeping mixed quartets
at degree 16. Pair and triple coordinates go up to degree 24.
Two-pole and two-row forms use degree 16. The producer removes
empty quartet equations after building the forms, keeping all pair
and triple indices. The 31,778 formal equations reduce to 19,185.
A Schur correction operates on the physical Gram blocks before
export. The checker derives the basis and residual independently
from the recorded polynomials and matrices.
