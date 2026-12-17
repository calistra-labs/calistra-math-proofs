# Two matched pairs outside a shortest nice cycle in dimension five

**Result.** Every factor-critical nine in a putative 41-point code
contributes at least 4.85 to the compatible component bound.
An eleven whose shortest nice cycle has length seven contributes at
least 5.80. The first assertion includes unmarked nines and those with
a five-cycle. The second requires the specified shortest cycle.

Starting from the 5,185 IDs in that proof, the bounds remove 242 and
148 further IDs in sequence. All 390 exclusions have deficiency three.
**4,795 IDs remain in 388 order profiles.** This includes all 2,758
deficiency-one IDs and 2,037 deficiency-three IDs. These are necessary
conditions on possible placements. An ID gives no existence assertion,
and this calculation leaves the 41-point exclusion open.

The contribution of a component with Gram matrix $G$ means the maximum
of $2\sum w_i-w^T J[G]w$ over nonnegative weights, with $J$ and
the budget defined in D5ArcProof. Every leaf supplies
weights that work on its whole angular box. A single set of weights
need not work on every leaf.

## Hypotheses and graph coverage

Use the barrier, matching and shortest marking in the
deep graph. Edges have product strictly below $-1/2$. Every other
off-diagonal product lies in $[-1/2,1/2]$. Three deep edges on a
triangle would make the squared norm of the sum of its three vectors
negative. All nonsingleton components after deleting the barrier are
odd and factor-critical.

A nice odd cycle has a perfect matching on its complement in the
component. Such a cycle exists by the alternating path argument.
Take a shortest nice cycle. It has no chord, since a chord with the
even arc makes a shorter odd cycle with the interior of the skipped
arc perfectly matchable. Even a component without a mark in the
census admits this auxiliary choice. For nine vertices the possible
lengths are 5, 7 and 9. The last two have bounds 4.87 and 4.925 by
one outside pair and the nine-cycle cover.
Thus a 4.85 bound for length five applies to **all** nines by taking the
minimum. Existing stronger marked bounds remain in force.

Let the ring length be $k$, and the order $k+4$. Number the ring from
zero around the cycle and put two disjoint matched edges after it.
There are $4k+4$ remaining possible edges, four between the two pairs
and the rest incident to the ring. Assign each a variable. For every
triangle whose edges are all possible add the negative clause on its
variable edges. Chords are absent throughout. For each endpoint $t$
outside the ring write $C(t)$ for the disjunction of its links to
the ring, and $a,b$ for the other pair. Deleting the mate of $t$ leaves
a perfect matching. Either $t$ meets the ring in that matching or
it meets one of $a,b$ and the other meets the ring. Thus impose
$$
 C(t)\ \vee\ (ta\wedge C(b))\ \vee\ (tb\wedge C(a)).
$$
Distributing gives four positive clauses per endpoint. Only necessity
is used. Each ring vertex has degree at most four. A paired endpoint
can meet at most one vertex in the other pair and an independent subset
of the cycle. Its degree is at most $2+\lfloor k/2\rfloor$.

The C++20 producer asks Calistra SMT for vertex permutations preserving
the ring and the two matched edges as a graph. It uses the finite
image domains, injectivity and adjacency tests of the one-pair proof.
Calistra SAT solves the remaining incidence formula. A graph model
can be covered in three ways.

1. Prove the angular bound below for that exact graph, exhausting the
   strong-edge matchings with a second SAT instance and an inner LRAT
   refutation.
2. Exhibit a shorter nice pentagon when $k=7$. The witness is a
   permutation listing the pentagon vertices, then the matched pairs
   on the complement. This excludes every superset of the required
   variable edges under the shortest-cycle hypothesis. In particular
   this step alone says nothing about a component with a length-five
   mark.
3. Reuse a proved graph with another choice of cycle and complement
   matching. The energy bound is a property of the entire graph.
   The checker transports every adjacency and every nonadjacency through
   the supplied bijection. It requires all fixed edges and all fixed
   absences of the new template.

For the last two cases the producer uses a SAT variable for each
position and possible vertex, one required image for each position,
no shared images and adjacency implications for the cycle and matched
pairs. The square array forces a bijection. The least cycle vertex
comes first, its next vertex precedes its previous one in numerical
order, and the matched pairs and their ends are ordered. These
symmetry breaks are only search aids. An incomplete search simply
leaves more models to cover. For each witness use its distinct images
under the verified template permutations. Only the shorter-cycle case
allows a monotone negative clause. Both other cases give complete
assignment blocks, including literals for absent edges. A fresh
native LRAT proof on the resulting formula is mandatory after
incremental search.

## Two additional constraints on all products

Use the one-pair arithmetic, with the same budget
$21.18412$, kernel $J$, dependent angle guards, integer Schur test and
positive weights allowing zero. The extra clipped star caps at
degrees four and five are respectively $1.155$ and $1.315$. Replay
each required degree with `d5m_star`. The proof needs the signed
kernel internally. A bound for a clipped sum is also an upper bound
for the corresponding signed sum.

Let $G$ be the Gram matrix and set $P_3(x)=(7x^3-3x)/4$. The
degree-three spherical harmonic addition theorem on $S^4$ implies
$(P_3(G_{ij}))\succeq0$. Independently, changing signs at each step
around the chosen odd cycle gives a path from a unit vector to its
negative on the sphere. Hence $\sum_{e\in C}\theta_e\ge\pi$ for
$\theta_e=\arccos(-G_{ij})$ on deep edges $e=ij$.

In addition to the original subtractions use
$$
 -\langle R_3,P_3[G]\rangle
 -\lambda\left(\sum_{e\in C}\theta_e/\pi -1\right),
 \qquad R_3\succeq0,\quad\lambda\ge0 .
$$
The constant gains $\lambda-\operatorname{tr} R_3$. At an edge of
depth $a$ the maximized expression to subtract gains
$-2(R_3)_{ij}P_3(a)$, and on the cycle it also gains
$\lambda\theta_e/\pi$. For each missing pair subtract the maximum
of $Ax+BP_3(x)$ over $|x|\le1/2$ with $A=-2R_{ij}$ and
$B=-2(R_3)_{ij}$. Oddness makes the choice of simultaneous sign immaterial.
The endpoint value in absolute value is $|16A-5B|/32$. The only
possible additional maximum has
$$
 x^2=\frac{3B-4A}{21B}\in(0,1/4),
 \qquad |Ax+BP_3(x)|=|3B-4A|\,|x|/6 .
$$
If $B=0$ only the endpoint is needed. Round the squared argument up at
scale $10^{12}$ and take the integer ceiling square root. Division
with remainder avoids an oversized intermediate product.

The half-angle chart of the first proof gains two
columns. For $v=u/65536\in[0,.578]$, compute $P_3(a)$ by integer
multiplication at scale $10^8$. Its first derivative in $a$ has
magnitude at most $4.5$, and its second at most $10.5$. The same
second derivative bound of 440 used for $J(a)$ in $v$ suffices by
the chain rule. For $2\arctan(v)/\pi$ the second derivative magnitude
is below six. Use the first 16 alternating terms through degree 31,
truncating at scale $10^9$. The omitted tail is bounded by
$.578^{33}/33<10^{-9}$. The factor $636619772/10^9$ differs from
$2/\pi$ by less than $10^{-9}$, as can be checked from
$\pi=16\arctan(1/5)-4\arctan(1/239)$ by ten alternating terms and
the first omitted terms. With $z$ the truncated square of the
truncated argument, $|z-v^2|<3\cdot10^{-9}$. Iterated powers have
error below $7\cdot10^{-9}$ by induction, using $.578^2<.335$.
Each term loses at most one further unit at that scale. Both final
columns therefore have error less than two units at scale $10^6$
including the last truncation. The checker charges these errors
before comparing the leaf bound.

Both positive semidefinite multipliers have entries bounded by $8Q$
for $Q=8192^2$. In the cubic test $|A|,|B|\le16Q$, so the numerator
before scaling has magnitude at most $112Q$ and the denominator
at most $336Q$. Their products by $10^6$ fit in signed 64 bits.
The aggregate edge coefficient bound of $1024Q$ in the earlier proof
includes both new columns. Even on the full chart the correction is
less than $18.4\cdot10^6$ per unit of coefficient. Allowing for
the endpoint values, compatible pairs, vertex terms and both traces
keeps the sum below $2\cdot10^{18}$. No numerical conic stopping rule,
eigenvalue estimate or SAT/SMT status enters this calculation.
