# Component orders for 43 kissing points in dimension five

**Update.** See [the large-block obstruction](D5ClippedBlocks43.md) for the present verifier. It eliminates the 23 restricted cases and leaves 34 unrestricted profiles using additional whole-component tests. This page records the prior 43-profile stage and the original replay instructions.

The 208 profiles in [the matching argument](D5NearPerfect43.md) reduce to **43 necessary profiles**. Of these, 23 pass the separate test that uses the stronger bounds for short marked cycles. A profile counts a multiset of orders together with the cut and singleton counts. There is no assertion that any of the 43 is realizable. The one-component profile of order 43 is still present. The numerical upper bound remains 43.

## Transfer to smaller codes

Use the graph on the vectors with an edge for an inner product strictly below $-1/2$. Write $\nu$ for its matching number. A largest set attaining the Tutte–Berge deficiency leaves odd factor-critical components. Keep the notation $s$ for this cut size at 43, $i$ for the singleton count and $r$ for the other component count. The inherited result is $n-\nu\le22$, using the independent bound $n\le43$. For equality at size $n$, use the formal cut size $s=43-n+\lvert S\rvert$ as in [the prior transfer](D5NearPerfect43.md). Every new comparison uses only points outside the actual cut. In particular no deleted point supplies a line for the grouping step below.

| $n$ | $\nu$ at equality | Possible order descriptions | After also maximizing exact antipodal pairs |
|---:|---:|---:|---:|
| 38 | 16 | 2 | 0 |
| 39 | 17 | 6 | 0 |
| 40 | 18 | 16 | 0 |
| 41 | 19 | 32 | 8 |
| 42 | 20 | 42 | 37 |
| 43 | 21 | 43 | 43 |

**Every such code on at most 37 points satisfies $n-\nu\le21$.** Indeed each surviving profile has $s\le5$, so $n\ge43-s\ge38$ is necessary for equality. At 38 the only two possibilities are $s=5$ with four singletons and orders $5,29$, or five singletons and order 33. Both have an empty actual cut and fail the additional requirement $i\le\lvert S\rvert$ for a representative maximizing exact antipodes.

**For a representative maximizing the number of exact antipodal pairs, $n-\nu\le21$ holds through $n=40$.** In this case the singleton count cannot exceed the actual cut size. The last column discards every tuple violating this necessary condition.

## Combining signed groups

Use normalized spherical polynomials on $S^4$. Define
$$
 J=\frac{10542153+88127000P_2+100000000P_4+24657000P_{10}}{223326153}.
$$
A contribution $b$ means that nonnegative weights can have both total mass $b$ and ordered $J$-energy at most $b$. A lower contribution can always be obtained by scaling down. Distinct components are compatible because all their cross products lie in $[-1/2,1/2]$. On this interval $J\le0$, so contributions add. The constant term gives an upper bound $223326153/10542153$ for total mass. Integer contributions in units of $10^{-5}$ are conservatively bounded by 2118412 in total. For $i$ singleton lines the incidence test gives an additional ceiling on the remaining contribution.

Take the stronger of the earlier bound and the following entries. The earlier contributions used here at orders 5, 11 and 19 are respectively 299500, 562373 and 931875 in these units. No cycle type or matching count is assumed when taking a minimum.

| Order | Contribution in units of $10^{-5}$ | Evidence |
|---:|---:|:---|
| 7 | 392040 | Shortest nice cycle 5 gives 397150, cycle 7 gives 392040 |
| 9 | 489300 | Shortest nice cycles 5, 7 and 9 give 490000, 489300 and 495000 |
| 11 | 577660 | All six marked counts at threshold 905000 |
| 13 | 673300 | All seven marked counts at threshold 905000 |
| 15 | 766630 | All eight counts in the linked test |
| 17 | 860000 | All nine counts in the same test |

The tests on [rings](D5RingExterior.md) and [pentagon ears](D5PentagonEar.md) use a complementary matching to the nice cycle. The five-cycle proof at order nine covers 164 shapes with two matched pairs. The group of size 13 requires only separation, so the same test applies when the group is disconnected. Every absolute product above the marking threshold comes from a deep edge. Two such edges cannot meet since $2(0.905)^2-1>1/2$. This explains the range of counts. The interval verifiers include equality at the thresholds.

Summing the improved contributions rules out **87** profiles. For example the orders $5,5,13,17$ already require $2(299500)+673300+860000=2132300$ when $i=0$.

### A compatible complement

For a signed group of $h$ separate points let $L_h$ denote a strict upper bound on the compatible contribution outside it in **millionths**.

| $h$ | 15 | 17 | 19 | 21 | 23 | 25 | 27 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $L_h$ | 13447000 | 12511000 | 11586400 | 10619000 | 9690000 | 8783668 | 7877141 |

These are the fifteen, matched, [ring](D5RingExterior.md), finite complement and [ear](D5PentagonEar.md) bounds. For the first three sizes take the weakest upper limit over all possible marked counts. All signed points must have pair products at most $1/2$. The absolute cross-product condition concerns the outside group.

Select a nonempty subset of whole nonsingleton components of total order $m$. Let $V$ count the contributions of the remaining components and **all** singleton lines in units of $10^{-5}$. Each singleton is compatible with every other point outside the cut. Thus both signs can join the selected group, including both signs of several distinct singletons. Spend
$$
 p=\max(0,\lceil(h-m)/2\rceil)
$$
lines, skipping $h$ if $p>i$. Retain any $h$ of the selected $m+2p$ points. Discard unused points of this group, even if some belong to a component only partially retained. The outside retains none of the $p$ lines spent here. Necessarily
$$
 10(V-100000p)<L_h,\qquad
 V\le100000p+\lfloor(L_h-1)/10\rfloor .
$$
Using more lines for this $h$ only weakens this comparison. Cache the minimum right side for each $(i,m)$ and use the existing subset sums. This excludes **78** more profiles. In the case $7,15,19$ the first two terms supply 1158670 while the last permits at most 1158639.

### The eleven-point comparison

Use the signed group verification for $m=11$ and the same threshold $a=905/1000$. For each marked count $p$, compare weight strategies indexed by $r$. With $u=11-2p$, assign a weight $55/(55+ru)$ to each matched endpoint and $(5+r)11/(55+ru)$ to each unmatched point. These weights have sum 11. The verifier checks a nonnegative combination of the energy tests at $b=5.77660$ together with the signed moment identities. A negative upper endpoint after accounting for all residuals forces at least one of the strategies to have $J$-energy below $11^2/b$. Scaling the weights by $b/11$ proves the claimed contribution. For zero marks all strategies coincide.

| Marked pairs | Degrees | Strategies | Conservative upper bound including residual |
|---:|:---|---:|---:|
| 0 | 16, 24 | 1 | $-0.0230828$ |
| 1 | 12, 20 | 9 | $-0.0105453$ |
| 2 | 10, 18 | 9 | $-0.0041722$ |
| 3 | 10, 18 | 9 | $-0.0016648$ |
| 4 | 10, 18 | 9 | $-0.0000321$ |
| 5 | 10, 18 | 9 | $-0.0030408$ |

Check all six files together with `verify-d5-projective --controls --group 11 all 905000 577660` followed by `k252-45ed397d-11-0.om` through `k252-45ed397d-11-5.om` in order. The GPU produced proposals. Only the independent verifier determines acceptance. For instance the orders $7,11,23$ give $392040+577660=969700$ against 968999.

With the previous eleven-point contribution of 562373, attaching both signs of a free singleton line raised the joint contribution to 673300 by the thirteen-point test. That route left 53 profiles. At 570000 it left 49. Using the final eleven-point proof and a separate free line gives $577660+100000>673300$ and retains all the ways to spend that line. Thus adjoining a line to an eleven is now dominated. The order verifier no longer needs to branch on that choice.

The independent ledger enumerates which components to keep outside, how many lines to attach and how many to spend inside. It uses zero for orders above 19 and still rejects exactly these 165 profiles. The production verifier also retains all earlier checks. A nonpositive margin in one comparison never implies realizability.

## The separate quartic comparison

The earlier removal of $5,5,33$ uses a different polynomial
$$
 q(t)=t^2(4t^2-1)/3=(32((7/8)P_2(t)+P_4(t))+3)/63.
$$
Its budget is 21. Cross terms between compatible groups are nonpositive. Use only the positive part inside a pentagon, with $t=-\cos\theta$ on its edges. The five angles lie in $[0,\pi/3]$, adjacent angles sum to at least $\pi/3$ and all five sum to at least $\pi$. Indeed alternating signs along the lifted path places consecutive points at these angles, second neighbors at distance at least $\pi/3$, and the last endpoint at the antipode of the first. The nonedges within the induced cycle have nonpositive $q$.

Write $x=3B\theta/\pi$. Rotate to put a minimum $x$ first and reflect to put the smaller of its two neighbors second. Both choices allow ties. Apply only these weak inequalities, the adjacent inequalities and the full sum bound to the boxes. At each endpoint the scaled cosine uses the degree-eight alternating Taylor upper bound at a downward-rounded squared angle. This polynomial decreases in the squared angle on the interval in question. Its positive terms round up and its negative terms round toward zero. The quartic increases with squared cosine on $[1/4,1]$.

For an interval spanning $h$ bins, the chord through the upper endpoints, plus $\frac23(h/B)^2$, majorizes
$$
 Q(\theta)=\tfrac13+\tfrac12\cos(2\theta)+\tfrac16\cos(4\theta).
$$
Indeed $Q''\ge-14/3$ and the linear interpolation error is at most $(7\pi^2/108)(h/B)^2$ on the upper side. A rising rounded chord may be replaced by the left endpoint since $Q$ decreases. For fixed nonnegative weights $w_i$, the necessary increment over the lower endpoints is $\max(0,3B-\sum_i x_{i,\rm low})$. Spend it in order of increasing weighted slope loss $w_iw_{i+1}\Delta Q_i/h_i$, skipping zero widths. The fractional linear allocation is exact by exchanging increments. The demand and widths are integers. It gives an upper bound on the **weighted sum**, so no separate claim is made for any one resulting entry. Round the error up and any subtracted decrease down.

The iteration proposes weights between 0 and 1000. Acceptance requires the exact integer comparison
$$
 1000 S(\textstyle\sum_i w_i)^2\ge
 g\left(S\sum_i w_i^2+2\sum_i Q_i w_iw_{i+1}\right)
$$
with positive denominator, $S=100000$ and $g=2930$. Both products are below $10^{16}$ even using $Q_i\le2S$ and $g\le3100$ here. Subdivision includes both endpoints of each child. The cover with $B=4096$ has 47,897 nodes and 23,949 witnessed leaves. The separate 33-point contribution is 15.16592. This gives $2(2.930)+15.16592=21.02592>21$.

**The largest guaranteed thousandth for this clipped pentagon test is 2.930.** A regular planar pentagram has edge products $-\cos(\pi/5)$ and other products $\cos(2\pi/5)$. Its clipped matrix is the identity plus $(2+\sqrt5)/12$ times the cycle adjacency. It is positive definite by strict diagonal dominance, and uniform weights minimize energy at fixed mass by cyclic symmetry. The exact capacity $30/(8+\sqrt5)$ is below 2.931. This obstruction concerns the clipped test alone. The signed energy test above retains the negative terms that clipping discards.
