# Matching and cycles that meet at a vertex

**Theorem.** Suppose 41 unit vectors in \(\mathbb R^5\) have all distinct-point products at most \(1/2\). Join two vertices by a deep edge exactly when their product is strictly below \(-1/2\). If any two simple cycles of this graph have at most one common vertex, the graph has a matching of size **20**. The hypothesis permits arbitrarily many hubs, disconnected graphs, bridges, even cycles and isolated vertices. This theorem holds before antipodal exchanges.

More generally, **any shortfall from 20 forces a 2-connected, factor-critical subgraph with at least nine vertices and more edges than vertices**. This follows from the block argument below.

After choosing a representative maximizing the number of antipodal pairs, the complete one- and two-hub census now forces a matching of size **20** even when cycles can overlap along paths. In particular the two hubs must be in the same component. The [new verifier](../src/tools/math-discovery/packing/d5_gram_envelope.inc) removes all 463 previously open descriptions with disconnected hubs. The pure cycles and the remaining branching graphs still require a global contradiction.

## A nonnegative energy

Use kernel 2 and the normalization \(J\) from the small component proof. Set
\[
 K_{ij}=\max(0,J(x_i^\top x_j)),\qquad
 P(A)=\max_{w\ge0}\left(2\sum_{i\in A}w_i-\sum_{i,j\in A} w_iw_j K_{ij}\right).
\]
The diagonal of \(K\) is one, and \(K\) vanishes on distinct nonadjacent vertices. We use harmonic positivity only for \(J\). In fact, if \(W=\sum w_i\), the quadratic term with \(K\) is at least the one with \(J\), hence at least \(W^2/21.18412\). Completing the square gives \(P(A)\le21.18412\). Since the quadratic term also dominates \(\sum w_i^2\), a maximum exists. Any maximizing weight is in \([0,1]\) by one-variable optimization with the other weights held fixed. For nonzero trial weights of energy \(Q\), rescaling by \(W/Q\) gives \(P(A)\ge W^2/Q\).

### Joining two groups at a vertex

Let \(A\cap B=\{v\}\), with no deep edge between \(A-\{v\}\) and \(B-\{v\}\). Then
\[
                  P(A\cup B)\ge P(A)+P(B)-1 .
\]
Choose maximizing weights on the two groups, with values \(a\ge b\) at the common vertex, interchanging groups if necessary. If \(a>0\), it is the unconstrained maximum of a quadratic in this coordinate with leading coefficient \(-1\). Reducing it to \(b\) costs exactly \((a-b)^2\). If \(a=0\) no change is needed. Use the common value \(b\) in the union. The only overcounted term is \(2b-b^2\). The total loss is at most \((1-b)^2+2b-b^2=1\). With disjoint groups and no cross edges, the contributions add exactly.

The same argument gives \(P(A\cup B)\ge P(A)+P(B)-|I|\) with any intersection \(I=A\cap B\) and no deep edges between the exclusive parts. Write \(x,y\) for the optimizing weights on \(A,B\) and \(z\) for their coordinatewise minimum on \(I\). Put \(r=x_I-z\) and \(t=y_I-z\). These nonnegative vectors have disjoint supports. Reducing \(x_I\) to \(z\) costs \(r^\top K_Ir\) by stationarity wherever \(r_i>0\). There \((K_Ir)_i\le1-z_i\) since \((K_Ax)_i=1\) and all entries of \(K\) are nonnegative. This bounds the loss by \(\sum_{r_i>0}(1-z_i)^2\). The analogous bound for \(t\) uses disjoint indices. Removing the duplicated contribution on \(I\) costs at most \(\sum_i(2z_i-z_i^2)\), so the total loss is at most \(|I|\). Only the single-vertex case is needed below.

Clipping to nonnegative entries is important. It gives the bound \(a\le1\) for the maximizing weight. In particular, the order-five chord bound of 2.977 uses negative entries and is deliberately absent from this argument.

## One bound for every odd cycle

For each induced odd cycle of order \(n=5,7,\ldots,41\), the verifier proves
\[
                  P(C_n)\ge 1+0.48(n-1).
\]
Triangles are impossible by the negative squared norm of the sum of their vectors. For the general estimate cut a shallowest edge of the cycle. Write \(n=2k+1\). The other \(2k\) edges can be paired consecutively. If the two depths in any pair are \(x\le y\), the angle inequality gives
\[
 x\le\sqrt3/2<0.86603,\qquad
 y\le M(x)=(x+\sqrt{3(1-x^2)})/2.
\]
The function \(M\) decreases on this range. Let \(S=100000\) and \(p[i]\) be the [monotone upper bound](../src/tools/math-discovery/packing/d5_odd_matching.inc) for \(SK\) on depths at most \(i/S\). On \(x\in[i/S,(i+1)/S]\), an upper bound for the scaled pair cost is \(p[i+1]+p[\lceil S M(i/S)\rceil]\), with the argument of \(p\) rounded outward. Scanning \(i\) from 86602 down to 50000 gives all suffix maxima.

At each multiple of 100, cover the case where the shallowest edge has depth in \([i/S,(i+100)/S]\). Take \(u=p[i+100]/S\) for its cost and \(z\) for the maximum pair cost divided by \(2S\), rounded up to a multiple of \(1/S\). Give the two ends of the cut weight one and alternate weights \(1,t\) along the path between them. The [existing weight test](../src/tools/math-discovery/packing/d5_odd_matching.inc) tries \(t=0,1/64,\ldots,1\), giving
\[
 P(C_n)\ \ge\ \frac{(k+1+kt)^2}{k+1+2u+kt^2+4kzt}.
\]
The alternative \(k-1+2/(1+u)\) uses both ends plus \(k-1\) mutually compatible vertices compatible with both. Take the best bound in each interval and the worst interval. All lower bounds round down.

The shorter cycles also use the [angular verifier](../src/tools/math-discovery/packing/d5_exchange_families.h) with the same nonnegative prefix and no chord table. On each accepted cell it verifies either that the cell is impossible or that specific nonnegative weights suffice. The grid applies to enclosing intervals for continuous angles.

| Order | General estimate | Standalone replay | Full census |
| ---: | ---: | ---: | ---: |
| 5 | 2.66621 | 2.962 at grid 768 | 2.962 at grid 768 |
| 7 | 3.73320 | 3.880 at grid 512 | 3.900 at grid 768 |
| 9 | 4.80020 | 4.900 at grid 128 | 4.900 at grid 128 |
| 11 | 5.86720 | 5.86720 | 5.910 at grid 128 |

Orders 13 through 41 pass the general estimate alone. The full census reuses its checked angular results at 7, 9 and 11. Both runs check all 19 lower bounds before using the uniform inequality.

## The deletion and its blocks

For a graph \(G\) on these 41 vertices let \(d=41-2\nu(G)\), where \(\nu\) is its maximum matching size. Suppose \(d\ge3\). Use the Tutte–Berge deletion that attains this deficiency and has largest cardinality \(s\) among such deletions. The remaining graph has exactly \(q=s+d\) components. All are odd and factor-critical. This means that removing any vertex of a component leaves a perfect matching there.

If a connected factor-critical component has a cut vertex \(v\), split it there into two connected induced subgraphs sharing only \(v\), grouping whole components of the deletion of \(v\) on the two sides. Each side without \(v\) has a perfect matching, so has even order. After removal of any vertex on the first side other than \(v\), the remaining vertices of that side outside \(v\) have odd cardinality. A perfect matching therefore has to match \(v\) into the first side. Restricting the matching to that side proves the required property. The same reasoning works on the other side. Both subgraphs are factor-critical.

Repeat this operation. Every nonsingleton terminal subgraph is an induced, 2-connected factor-critical block of odd order at least five. In a graph where simple cycles intersect only at single vertices, each such block is a cycle. Indeed, a chord would make two cycles sharing both endpoints. If some vertices lie outside a chosen cycle of the block, each connected piece outside has at least two different neighbors on the cycle, since a sole neighbor would be a cut vertex. A path through that piece between two attachment vertices gives the same contradiction.

A singleton has value one. At each join, orders add with one subtracted, and the lower bounds on \(P\) add with at most one subtracted. Consequently a component of order \(m\) has value at least \(1+0.48(m-1)\). Give the \(s\) deleted vertices weight zero. Adding the contributions of the \(q\) components now gives
\[
 P(G)\ge q+0.48(41-s-q)\ge 21.24+0.04s>21.18412.
\]
This proves the theorem. The verifier checks the inequality for every integer pair \(0\le s\le19\) and \(s+3\le q\le41-s\). The least excess is \(5588/100000\).

### A necessary large block with arbitrary branching

There is a stronger conclusion. **If a maximum matching leaves three or more vertices uncovered, the remaining graph after any largest maximizing deletion has an induced 2-connected factor-critical subgraph of order at least nine that is not a cycle.** In particular, these cases require two distinct branching vertices within that subgraph. A cycle together with a chord or an additional path as above exhibits two such vertices. This condition applies with no restriction on initial hub count, including before exchange.

At order five, every vertex of a factor-critical triangle-free graph has degree two. The proof by matching independent neighborhoods is in the small component proof. At order seven, the same verifier with target 3.872 and grid 1024 covers all six graph types. This gives a bound for \(P\) with clipped entries. Its energy majorants are nonnegative, its nonedge terms are zero, and its simultaneous loss estimate remains valid for \(K\). Indeed, on cell \(j\) the nonnegative majorant \(V_{j-1}\) bounds both \(SJ\) and zero, so the calculation of \(V_l-V_{j-1}\) already bounds the loss for \(SK\). No signed chord estimate enters that seven-vertex check.

If every terminal block were a cycle or had order at most seven, use the common rate \(359/750\) in place of \(0.48\). This works at order seven since \(1+6(359/750)=3.872\), and the cycle rate is higher. The same sum then has minimum
\[
 3+\frac{38\cdot359}{750}>21.18412 .
\]
After rounding the left side down to units of \(10^{-5}\) the excess is \(521/100000\). This proves the claim. The verifier tests the rates by integer cross multiplication. It covers the order-seven cases in 24,687,544 search nodes, with 12,238,315 successful weight checks and 672 direct Gram separations after retaining the angular boundary cells.

## The one- and two-hub descriptions

Use the representative maximizing antipodal pairs and the existing enumeration. Each exact antipodal pair gives an isolated edge. In the remaining graph a loop at a hub is a simple cycle through that hub with no other hubs on it. A link is a path joining two different hubs. Length counts edges. After earlier exclusions the loops all have odd length. At most one odd cycle is isolated. The new check verifies the following cases against the maximum nonzero degree in the [matching polynomial recurrence](../src/tools/math-discovery/packing/d5_gram_matchings.inc) for each open description, allowing all deep edges.

* With one hub, pair the interiors of the loops and leave the hub exposed.
* With two hubs and no isolated odd cycle there is exactly one even link. Match one hub with the first vertex of that link and pair the remaining interior vertices consecutively. All other interiors have even order. The second hub is exposed.
* With one isolated odd cycle and two connected hubs every link is odd. A perfect matching on the hub component must use precisely one link to match both hubs. In fact its interior has even order, so a link must use both end edges or neither, with a direct link counted as a single edge. A loop cannot use both ends. Each chosen link gives exactly one perfect matching, with all other interiors paired consecutively. The verifier checks this coefficient as well as the matching size. The isolated cycle leaves one exposed vertex.
* With one isolated odd cycle and disconnected hubs each hub has its own set of odd loops. There are three odd components, leaving exactly three vertices unmatched. The graph meets the hypothesis of the first theorem.

Only the last group is newly excluded here. Each description also gets its own lower bound using the individual cycle estimates, subtracting one for each join. The smallest excess over the budget is \(23988/100000\). One tight description has no antipodal pairs, an isolated 7-cycle, two 5-cycles meeting at one hub and four 7-cycles meeting at another. Its bound is
\[
 3.9+(2\cdot2.962-1)+(4\cdot3.9-3)=21.424.
\]

| Residual family | Before this test | Excluded | Remaining | Remaining with the external degree bound |
| --- | ---: | ---: | ---: | ---: |
| One hub | 590 | 0 | 590 | 590 |
| Two hubs, no isolated cycle | 183,046 | 0 | 183,046 | 180,903 |
| Connected hubs and one isolated cycle | 43,683 | 0 | 43,683 | 43,643 |
| Disconnected hubs and one isolated cycle | 463 | 463 | 0 | 0 |
| Total | 227,782 | 463 | 227,319 | 225,136 |

The final column applies [Tomar's four-dimensional bound](https://www.mefyi.com/papers/kissing-numbers-five-seven/) as in the projection calculation. The external proof is not replayed here. None of the 463 cuts uses it. These are descriptions of graphs and are counted separately from the placements in the universal matrix cover.

## General Gram placements

For the unrestricted hub cover, retain the earlier order-nine estimate of 4.594, replace the order-seven contribution by the certified 3.872 and strengthen the induced cycle contributions by the new edge-only estimates where they improve them. Contributions used directly on mutually compatible components may still use signed chords. The rate used in the shared-vertex proof always uses nonnegative entries.

Among the 273 representative deletion profiles with three unmatched vertices, 232 now remain, down from 242. The number of profiles open before imposing the representative condition at five unmatched vertices falls from 75 to 64. All representative profiles with five unmatched vertices remain excluded. The unconditional bound before exchange remains 18 disjoint deep edges.

| Unmatched | Lists | Lists open | Placements | Excluded by component bounds | Open at depth six |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 19 | 19 | 2,809 | 0 | 2,809 |
| 3 | 123 | 102 | 9,768 | 1,052 | 8,716 |
| 5 | 60 | 0 | 1,279 | 1,279 | 0 |
| 7 | 7 | 0 | 0 | 0 | 0 |
| Total | 209 | 121 | 13,856 | 2,331 | 11,525 |

This removes 179 further placements compared with the earlier small component replay. Relative to the initial 12,549 placements, 1,024 have been excluded in the two steps. The still-open placements include many possible graph descriptions. Their count cannot be added to the branching census.
