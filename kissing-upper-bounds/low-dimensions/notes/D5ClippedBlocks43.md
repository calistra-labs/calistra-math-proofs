# A large block is necessary in dimension five

For a kissing code $X$ of $n\le43$ points in $\mathbb R^5$, write $G$ for the graph of products strictly below $-1/2$ and $\nu$ for its matching number. Choose a maximum-cardinality set $S$ attaining the Tutte–Berge deficiency $d=n-2\nu$. Then the components of $G-S$ are odd and factor-critical.

**If $n-\nu\ge22$, at least one block of $G-S$ has order at least eleven and is not a cycle.** In particular this applies at 43 points. This removes all 23 possibilities under the small-block hypothesis of the [earlier calculation](D5SignedOrder43.md). The 23 form a subscreen of the old 43, so these two counts must never be added.

The unrestricted transfer below leaves **34 order profiles**. It includes the single component of order 43. There is no improvement to the unrestricted numerical upper bound here.

## Clipped block calculation

Use the normalized kernel
$$
J=\frac{10542153+88127000P_2+100000000P_4+24657000P_{10}}{223326153},
\quad K(t)=\max(0,J(t)).
$$
For nonnegative weights define $P(A)=\max_w(2\sum_i w_i-w^TK_A w)$. As in [the envelope proof](D5GramEnvelope.md), $J$ is nonpositive on $[-1/2,1/2]$ and harmonic positivity applied to $J$ gives
$P(A)\le223326153/10542153<21.18412$.
The clipping comparison needs nonnegative weights. It does not require $K$ to be positive semidefinite. Compatible sets add exactly. Joining at a cut vertex loses at most one. Indeed, if the two optimal weights there are $a\ge b$ in $[0,1]$, reducing $a$ to $b$ costs $(a-b)^2$, and removing the duplicate contribution costs $2b-b^2$. Their sum is at most one.

Each block is factor-critical by restricting the perfect matchings after deleting any vertex of the block. Each branch outside the block at an attachment has even order, as seen by deleting that attachment. Thus none can use a matching edge to the block when a vertex of the block is deleted. There are no bridge blocks. A nontrivial block has a nice odd cycle by superposing matchings with adjacent holes and closing the alternating path. The omitted vertices are perfectly matched. A shortest such cycle is induced since a chord cuts off an odd cycle with a matchable path left over. Triangles are impossible by squaring the sum of three unit vectors.

### Reusing the angular witnesses

The signed certificates of [the ring proof](D5RingExterior.md) and [the paired proof](D5PairedArcs.md) are used as witness sources. Each leaf is rechecked. In the clipped mode of `da_check_energy`, a fixed nonedge already has zero kernel cost. The signed saving on compatible chords is disabled. For every possible deep edge, including optional edges, charge $2w_iw_j/10^6$ on the original weights. This dominates every clipping loss. In fact the numerator of $J(1/2)$ at denominator $1024\cdot4764291264$ is $-285789$, and the derivative check in `curvature` gives monotonicity on $[1/2,1]$. The conditional reductions can only decrease the weights. Charging even absent pairs is conservative. The command checks the archive header against its original target and prints only the lower bound actually replayed in this mode.

| Block order | Shortest nice cycle | Archive price | Checked clipped price |
|---:|---:|---:|---:|
|5|5|2.98450|2.96200|
|7|5|3.97150|3.94000|
|7|7|3.92040|3.91000|
|9|5|4.90000|4.85000|
|9|7|4.89300|4.85000|
|9|9|4.95000|4.85000|

For cycles of orders 11 through 43, `ge_cycle_edges` uses the [edge-only consecutive-pair bound](D5GramEnvelope.md). Together these checks give $P(B)\ge1+0.48125(|B|-1)$ on each allowed block. Each block adds $|B|-1$ vertices to the rooted block decomposition. With $s=|S|$ and $q=s+d$ components, including singletons, this gives
$$
P(X)\ge P(X-S)\ge q+0.48125(n-s-q).
$$
For $n+d\ge44$, $n\le43$ and $s\ge0$ this is at least $21.21250$. The excess over the rounded ceiling is $0.02838$. The integer scan covers all 2,024 admissible triples, including tuples without a graph realization.

## Unrestricted order transfer

The [previous order proof](D5SignedOrder43.md) supplies the 208 parent rows and the signed whole-component comparisons. They use the original $J$. Never glue their signed lower bounds at cut vertices.

1. Use the [eleven-point incidence theorem](D5CanonicalIncidence.md#eleven-vertices-with-or-without-a-recorded-mark) at **5.80000** even for an unmarked eleven. This is a factor-critical component. The previous generic price of 5.77660 lost this hypothesis. The direct and exterior tests now remove 89 and 81 rows respectively. Two earlier exterior cuts move to the direct test. The five additional contradictions have the following values, with the last column a strict upper bound.

| $s$ | Singletons $i$ | Orders | Outside contribution | Must be below |
|---:|---:|:---|---:|---:|
|2|0|5,11,25|8.79500|8.783668|
|2|0|11,11,19|11.60000|11.586400|
|2|0|11,13,17|12.53300|12.511000|
|2|0|11,15,15|13.46630|13.447000|
|4|3|11,25|8.80000|8.783668|

2. After deleting $S$, both signs of each singleton can be used. A singleton is compatible with everything retained, including the other singletons. The resulting code has $43-s+i$ points. For each row below this equals 41. Apply the following geometric statements directly, without requiring maximal antipodes for the 41 points.

| $s$ | $i$ | Orders | Reason |
|---:|---:|:---|:---|
|2|0|5,5,31|[Two pentagons](D5PentagonTwins.md)|
|3|1|5,5,29|Same proof, with one antipodal pair completing the 31 exterior points|
|2|0|5,7,29|A seven with a nice pentagon fails the [energy test](D5PentagonEnergy.md). Otherwise it is an [induced heptagon](D5MixedRings.md).|
|2|0|7,7,27|If either has a nice pentagon then $3.97150+3.92040>7.877141$ by the [exterior test](D5PentagonEar.md). Otherwise use the [two-heptagon theorem](D5CoupledCycles.md).|

These cases exhaust all surviving rows with at least three nonsingleton components. Thus $r\le2$ and $s-i=r-1\le1$. With the [smaller-code transfer](D5NearPerfect43.md), equality $n-\nu=22$ has the following counts. The formal cut at 43 adds no geometric points. Only the actual singleton lines can supply extra signs.

| $n$ | All order descriptions | With maximum exact antipodes |
|---:|---:|---:|
|38|2|0|
|39|5|0|
|40|14|0|
|41|23|0|
|42|33|28|
|43|34|34|
