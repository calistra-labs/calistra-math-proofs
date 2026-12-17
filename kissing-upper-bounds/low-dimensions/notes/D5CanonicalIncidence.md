# A proof of coverage for deep graphs with a nice cycle

Let $X$ be an odd set of unit vectors in $\mathbb R^5$ with
$x\cdot y\le 1/2$ for distinct members. Join the pairs with product
strictly below $-1/2$. Suppose this graph is factor-critical and let
$k$ be the length of a shortest odd cycle whose deletion leaves a
perfect matching. Write $q=(|X|-k)/2$. This page concerns $k=5,7,9$
with two complementary pairs and $k=5,7$ with three.

For the signed polynomial $J$ of the angular proof
write
$$
 B(X)=\max_{w\ge0}\left(2\sum_i w_i-\sum_{i,j}w_i w_j J(x_i\cdot x_j)\right).
$$
There are two separate assertions to check. The first gives a list
of graphs, or families of graphs, covering every possible $X$ up
to relabeling. The second proves a lower bound for $B(X)$ on each
member of the list. Only the conjunction establishes a uniform
contribution to the placement census.

## Incidence formula

Fix the ring in order, followed by the complementary pairs with the
two ends of each pair consecutive. These are required edges. A chord
would cut off a shorter odd cycle using the even arc, leaving the
interior of the other arc perfectly matched. Thus the ring has no
chords. The remaining Boolean variables specify all incidences from
the ring to the pairs and between different pairs. A triangle would
make the squared norm of its three vectors' sum negative. Forbid the
conjunction of the free edges of each potential triangle.

A factor-critical graph of order at least three is connected. In
fact, deleting a vertex of one component forces all others to have
even order, which is impossible for a disconnected odd graph if
deletions in all components work. At least one ring-to-pair incidence
must therefore be present. Order the incidence variables first by
whether they meet the ring, then by larger endpoint and smaller
endpoint in increasing order, using vertex labels starting at zero.
Among all choices of a shortest nice ring, the matching and their
orientations, choose a lexicographically greatest word, with one
greater than zero. Its first incidence is $(0,k)$ and is present.

With two pairs the [sixteen reachability clauses](D5PairedArcs.md)
also hold. The remaining clauses of the outer formula are justified
as follows.

* **Alternating paths.** For an exterior endpoint $t$, delete its
  mate. Superpose a perfect matching of the remaining graph and the
  old exterior matching with the deleted pair removed. The path from
  $t$ must first meet a ring vertex after alternating between a new
  matching edge and an old one. The only possible other ends of an
  alternating path are on the ring. For any set $D$ of exterior
  vertices containing $t$ but not its mate, there is a step from
  $D$ to the ring or a step from $D$ to a different exterior pair
  whose other endpoint is outside $D$. The latter step cannot go to
  the pair of $t$. The checker constructs this positive clause from
  $t,D$. The producer finds violations by reachability.
* **Shorter nice cycles.** An explicit permutation lists an odd
  cycle of length $5\le l<k$, followed by a matching of its
  complement. Forbid all completions containing its required edges.
  The checker tests the whole permutation and reconstructs the mask.
* **Lexicographic improvement.** Require some variable edges $Y$,
  forbid others $Z$, and exhibit a permutation. In every completion
  the images of the required ring and matching must be present.
  For a candidate shortest nice cycle, absence of chords follows as
  above. Scan the two words in parallel. An unchanged variable
  compares equal. At any other position the new bit must be forced
  one or the old bit forced zero. At some position both must hold.
  Thus the first strict difference is an increase in every
  completion, even when it occurs before the displayed strict
  comparison. The selected word cannot contain this pattern.
* **An obligation.** A record with edge mask $E$ and optional mask
  $O\subseteq E$ represents every completion containing $E\setminus O$
  and avoiding the complement of $E$. Its blocking clause is justified
  only after this obligation has a proof. There is no requirement that
  every completion be factor-critical. Extra graphs are harmless.

The final refutation proves that a greatest word must fall into at
least one obligation. The number of obligations can depend on which
valid clauses were found. It is neither a count of isomorphism classes
nor a count of 41-point placements.

## Native proposal and independent proof

The C++20 producer uses Calistra SMT for permutations preserving the
three pair states of each template. A second Calistra SAT formula
finds embeddings of cycles and complementary matchings, including
different choices of the ring. Its assignment matrix has a nonempty
row for each position and at most one position per vertex. Since
the matrix is square these conditions give a permutation. Adjacency
clauses require the new ring and matching. The ordering constraints
used to propose embeddings and the limit on permutations play no
role in replay. A missed permutation can cause more obligations.

Calistra SAT proposes uncovered words and extends them under positive
assumptions when optional edges are requested. It also searches the
strong matchings inside each obligation. The reduced XOR equations
produce odd supports as in the signed proof.
For each final formula the producer reconstructs its input clauses
without search assumptions and obtains an addition-only LRAT proof.
The ISO C11 program reconstructs every justification. It verifies
each LRAT addition by assuming the negation of the clause, requiring
unit propagation at every hint before the last and a conflict at
the last. It checks clause IDs, literal ranges and distinctness, and
requires a last empty clause. The C11 program links no solver.

A graph exceeding the angular format is a failure to obtain a
certificate. There is no axiom discarding a graph because its degree,
edge count or running time exceeds a limit. For a degree-six star
sum the bounds over five-element subsets. This gives
$6(1.315)/5=1.578$. Every angular subproblem still has the
full compatible-pair interval on nonedges and
the absence option on droppable edges.

## Four vertices at once

Consider two required strong edges of depths $a,b$ and two required
cross edges of depths $x,y$ that complete a square. Strong edges are
a matching. The remaining two products are at most $1/2$. Hence
the squared norm of the sum of the four vectors gives
$$
 0\le\left\|\sum_i v_i\right\|^2\le6-2(a+b+x+y).
$$
The curvature check proves that $J$ is increasing and convex on the
relevant positive interval. Since $x,y\ge1/2$, the largest sum of
their costs given their sum occurs with one at $1/2$. Also
$J(1/2)\le0$. Thus
$$
 J(x)+J(y)\le J(1/2)+J(5/2-a-b)
 \le \tfrac12 J(5/2-2a)+\tfrac12 J(5/2-2b).
$$
All the new polynomial arguments lie in $[1/2,5/2-\sqrt 3]$.
We use only squares with both cross edges mandatory. This guard
counts a square once for its two strong edges. Its multiplier is
nonnegative, bounded by $8Q$ for $Q=8192^2$. In the upper estimate
of the weighted loss, subtract the corresponding multiple of
$J(x)+J(y)$ and add it on the two strong columns as displayed.

With $u=\tan(\theta/2)$ the depth is $a=(1-u^2)/(1+u^2)$. On the
strong arc $|a'|\le1$ and $|a''|\le4$. The new column has curvature
at most $(4\cdot91+8\cdot8)/2=214$, covered by the existing 440
allowance. The depth rounding in units of $10^{-8}$ changes the
argument by less than $2\cdot10^{-8}$. The derivative bound 8,
the ten truncated multiplications in the power recurrence, and
truncation to integer micro-units after halving cost less than
two micro-units together. The extra column participates in the
same $1024Q$ bound on absolute edge coefficients. It is used only
on the strong arc. The checker rejects a negative multiplier.

## Simultaneous bounds at one vertex

Fix a strong partner of depth $a$ at a center $x$. Denote the partner
by $y$, so $-x=a y+b v$ with $b=\sqrt{1-a^2}$ and $v$ a unit vector
perpendicular to $y$. This expression works also for $a=1$ with
arbitrary perpendicular $v$. For the sum $w$ of any $l$ of the other
deep neighbors we have
$
 y\cdot w\le l/2,\qquad \|w\|^2\le l(l+1)/2.
$
Maximizing $(-x)\cdot w$ over this ball cut by a half-space gives
$
 \sum_{j=1}^l t_j\le H_l=\tfrac12(la+b\sqrt{l(l+2)}).
$
Indeed the unconstrained maximizer has projection
$a\sqrt{l(l+1)/2}>l/2$, and on the boundary the perpendicular
radius is $\sqrt{l(l+2)}/2$. Use the $l$ largest depths in turn.
The increments of $H_l$ decrease since $\sqrt{l(l+2)}$ is concave.
Each increment is at least $(a+b)/2\ge1/2$. Thus even with missing
optional neighbors padded at depth $1/2$ the sorted depths are
weakly majorized by
$
 U=\tfrac12(a+\sqrt3 b),\qquad
 V=\tfrac12 a+(\sqrt2-\tfrac12\sqrt3)b
 \quad\text{repeated }d-2\text{ times}.
$
Here $d$ includes the partner. These are the first two increments,
using the larger second increment in place of all subsequent ones.
Both values lie in $[1/2,1]$. The bound also gives
$\sum J(t_j)\le J(U)+(d-2)J(V)$. For each hinge $(t-c)_+$ the
sum is the maximum over prefix lengths of the prefix sum minus $lc$.
Apply the prefix inequalities, then integrate the hinges against
$J''(c)\ge0$ and use $J'(1/2)\ge0$. The constant terms agree. For
an absent edge charged zero in the guarded sum the verifier allows
one micro-unit for $-J(1/2)$. This bound uses the same two existing
depth columns and their energy columns. At degree at least four
the new record has two more nonnegative multipliers per strong
endpoint, in depth and energy order after its individual and pair
multipliers. Six neighbors require at most sixteen guards. In
addition the unconditional star inequality at degree six follows by
summing all six five-element bounds and dividing by five.

## Eleven vertices, with or without a recorded mark

**Theorem.** If the deep graph of an eleven-point code is
factor-critical, then $B(X)\ge 5.80$. The bound holds with the
same $J$ as the other contributions in the census. No degree
assumption or special choice of the other components is needed.

To see that a nice odd cycle exists, choose a vertex $v$ and a
neighbor $u$ in the component. Superpose perfect matchings
after deleting $v$ and after deleting $u$, respectively.
Their symmetric difference
has exactly one open path, between $u$ and $v$, of even length.
Close it with $uv$. The first matching restricted to the vertices
off this cycle is perfect. The cycle has length at least five by
triangle-freeness. Take a shortest nice odd cycle. The four
possibilities have the following independent proofs.

| Length | Lower bound | Proof |
|---:|---:|---|
| 5 | 5.80 | The exact incidence index and the two angular replays below |
| 7 | 5.82 | Signed arcs |
| 9 | 5.87 | One remaining pair |
| 11 | 5.91 | [Induced cycle](D5GramEnvelope.md) |

A zero mark in the ledger gives no information about this length.
Taking the minimum proves the stated bound in that case too. At
length eleven the chord argument makes the component an induced
cycle. An estimate with the clipped kernel is also valid for $J$
since the weights are nonnegative.
