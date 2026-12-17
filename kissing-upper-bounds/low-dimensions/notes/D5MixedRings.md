# An incompatible pentagon and heptagon in dimension five

**Theorem.** The deep graph of a 41-point kissing code in real
dimension five cannot have both an induced pentagon component and
an induced heptagon component. Here every vector has norm one, every
product of distinct vectors is at most $1/2$, and the deep edges
are precisely the pairs with product strictly less than $-1/2$.

We need only the product restrictions within the two polygons and
the fact that all products from either polygon to the other groups
are in $[-1/2,1/2]$. The other 29 points may have any deep graph.
In particular, no matching or antipodality condition on those 29
points enters the geometric proof.

The [seven-site inequality](D5PentagonEnergy.md) tests a low energy
law on the second component. A heptagon need not supply that
inequality. Here we retain the seven individual positions. We make
the distributions of ordered triples agree with the geometry of
**both** entire polygons, using a third power of the normalizing
factor. This is important even though the triple degree is only eight.

## Construction of the positive forms

Use $n=5,7$ and index the corresponding vertices $v_i$ modulo $n$.
Define
$$
 z_i=3+4\langle v_i,v_{i+1}\rangle,\qquad
 w_i=1+\sum_{j=0}^{n-1}c_j z_{i+j},\qquad W=\sum_i w_i.
$$
The two lists $100000\,c$ in order starting at $j=0$ are

* $(31000,-15500,15500,-15500,31000)$,
* $(39000,-15600,6240,-4992,6240,-15600,39000)$.

All the $z_i$ lie in $[-1,1]$. As the two neighbors of $v_i$ have
sum of norm at most $\sqrt3$, one has $z_{i-1}+z_i\ge6-4\sqrt3>-1$.
This gives the respective bounds $w_i\ge0.225,0.12328$. Summing
the neighbor inequalities gives $\sum z_i\ge-n/2$, hence
$W/n\ge0.7675,0.72856$ respectively.

Put $p_5=42/100$ and $p_7=58/100$. Draw a polygon site with
probability $p_n w_i/W$, independently at every fresh draw index.
Use the exterior construction on the 29
remaining points sampled uniformly without replacement. Give each
formal draw its own fair sign, retained every time that index occurs.
In the exterior laws the three coordinates on exterior, cross and
draw pairs are $(4t+1)/3,2t,t$ respectively, where $t$ is the signed
product. All lie in $[-1,1]$. The exterior contribution consists
of 419 positive matrices of the degree-16 system, including draw
pair moments through degree 24.

### Oriented pair and triple laws

Use the original site orientations in the auxiliary laws. Label a
cross-polygon pair 0, a coincident pair 6, a pentagon pair by its
cyclic distance 1 or 2 and a heptagon pair by two plus its cyclic
distance. Labels 1 and 3 have coordinate $3+4t$. The other distinct
pairs have coordinate $2t$. A coincidence has product 1.

Retain each pair and its products with one common pole through
degree 12. The pole can be an exterior point or an independent site.
Link the sign-invariant moments to the exterior laws by the affine
Chebyshev pullbacks, adding the coincident mass explicitly. The
invariant moments on one polygon have even total pole degree.
On a cross pair the three individual degrees have the same parity.
These rules follow by reversing a whole polygon or the pole. Use
the positive squares, interval localizers and physical Gram determinant
$1-a^2-b^2-c^2+2abc$ on each chart for the three physical products
$a,b,c$. With a coincidence use the univariate law and the formula
$2T_iT_j=T_{i+j}+T_{|i-j|}$.

On each kind of pole use the homogeneous four-dimensional projected
harmonics given in [the companion proof](D5PentagonEnergy.md). In
the constant mode, square the sum of the two polygon fields. Also
square their difference when the fields are even under sign reversal.
For odd fields omit cross terms, giving the sum of two squares.
The other modes use the pairs of frequencies
$$
 (a,b)\in\{0,1,2\}\times\{0,1,2,3\},\quad (a,b)\ne(0,0).
$$
Use a separate circulant on each polygon and zero between them.
The reader checks each of the five nonconstant circulants outward.
A zero frequency in such a pair uses the all-ones matrix plus
$2^{-40}I$. Thus every diagonal has charge $1+2^{-40}$ in these
eleven tests. Each resulting weight matrix is positive semidefinite.
Its entrywise product with a field Gram matrix is positive
semidefinite by tensoring the underlying vectors.

For three independent draws the following sorted words describe
one ordered assignment of the three labels each.
$$
\begin{array}{rrrrrr}
666&006&116&001&112&122\\
226&002&336&003&334&345\\
355&446&004&445&556&005
\end{array}
$$
Indeed a triple in both groups has two cross pairs, and three
distinct points in a single polygon cut it into three positive
arcs summing to its length. For five the partitions are $113,122$.
For seven they are $115,124,133,223$. Replacing each arc length by
the shorter distance and applying the label convention gives the
table. The other words occur when sites coincide. The matrix of
the first two moments of the mass at a randomly drawn site has
off-diagonal entry the double-coincidence probability and bottom
diagonal entry the triple-coincidence probability.

Use the same localizers on the three-site words through degree
eight. Reconstruct the pinned law for a drawn pole by summing over
all distinct orderings of the two remaining labels, fixing the
first label. For a distinct pair on one polygon the additional
reconstruction restricted to that polygon divides by $p_n$.
With a site as pole, take squares of sums over each shell, including
the opposite group and uniform exterior as in the companion proof.
In the exterior square the two weights are $28/29$ for distinct
points and $1/29$ for a repeat. Also take shell differences within
the pole's own polygon, assigning opposite signs to the two senses
of a given distance. Signs agree for a repeat or when the mutual
distance equals the absolute difference of radii. Opposite senses
give the shorter of the sum of radii and its complement, which
cannot equal that difference on an odd polygon. This proves the
signed entry rule in `cu_spokes`.

### Consistency with the complete polygons

For each polygon let
$$
 L_n(F)=\mathop{\rm avg}_{D_n}\big[(n/W)^3 F\big]
$$
where the average relabels the polygon by all rotations and
reflections. Both functionals have mass less than three by the
bounds on $W/n$. Use the following identities for each separately.

* The normalization is $L_n(w_0(W/n)^2)=1$.
* The diagonal pair mass contributed by this polygon is
  $p_n^2L_n(w_0^2W/n)/n$. For a distance $j>0$ and a function of
  the corresponding pair, the integral is
  $2p_n^2 L_n(w_0w_j(W/n)F)/n$.
* The contribution to 666 is $p_n^3 L_n(w_0^3)/n^2$. The single
  common 666 identity adds the contributions of both polygons.
  For each other tested word on positions $(0,i,j)$, the integral
  is $2p_n^3 L_n(w_0w_iw_j F)/n^2$.

To see the factors, cancel the excess $W/n$ in the first two
formulas. A coincidence has $n$ placements, a directed distance
has $2n$ and each tested ordered triple except 666 has $2n$.
The latter triples consist of a repeat and a distinct site, three
successive sites, or the pentagon positions $(0,1,3)$. In each
case specifying the first site and one of two senses fixes every
site given the ordered labels. This count introduces no factorial
for equal label values.

The reader `cu_tilt` links the following entries. Write
$u_{ij}=2\langle v_i,v_j\rangle$ for a chord.

* For each polygon use the repeated rim through $T_8$, the repeated
  chords through $T_1$ and the entirely repeated word.
* At $(0,1,2)$ use $T_i(z_0)T_j(z_1)T_b(u_{02})$ for
  $0\le i\le4$, $i\le j$, $i+j\le5$, $b=0,1$ and $i+b>0$.
* At $(0,1,3)$ on the pentagon also use $T_i(z_0)u_{30}$ for
  $0\le i\le4$.

There are 35 contributions on five sites and 32 on seven, with
one shared multiplier. Along with two normalizations and 537
other identities this gives 605 free multipliers.

For each $L_n$, multiply the entire physical Gram matrix by the
outer product of the row of rim polynomials and integrate. The
row contains 1, $T_1,T_2$ of each rim variable and every product
of two distinct rim variables. On the pentagon add $T_3$ of each
variable and $T_2$ of one times $T_1$ of another. The row lengths
are 46 and 36. Also use scalar squares multiplied by $(1\pm x)/2$
on each rim or chord coordinate and the consecutive-depth constraint
$3/4-a^2-b^2+ab\ge0$ for depths $a,b$.
If $ab\le1/2$, then $(a-b)^2+ab\le1/4+1/2$. Otherwise the Gram
determinant $1-a^2-b^2-t^2+2abt$ is increasing for $t\le1/2$.
Its value at the actual endpoint product is nonnegative. Its value
at $1/2$ is exactly the asserted slack.

Finally, `cu_wheel` takes additional square rows indexed by
$T_i(z_0)$ times 1 or a single other rim variable. For $i\le7$ add
also the two adjacent $T_2$ factors and use $1-z_j^2$ on the
central or either adjacent variable. For $i\le12$ use $1-z_0^2$.
Averaging these nonnegative forms is valid with the same $L_n$.
The reader identifies moments only by exact dihedral equivalence
and the Chebyshev product rule. It finishes and charges one table
before reusing its storage for the other.

## Outward proof

The Schur replay treats the file entries as
exact dyadic proposals. The standalone reader verifies positivity
of all matrices and adds the identities with their supplied
multipliers. Every unresolved Chebyshev coefficient is charged
by an outward absolute bound, since every coordinate lies in
$[-1,1]$. The last charge covers both polygon tables separately.
The printed `rim_moments=2481` refers to the last table only.

| Part | Upper bound on coefficient sum | Mass bound |
|:--|--:|--:|
| Nonconstant exterior | $4.143\cdot10^{-7}$ | 1 |
| Pair charts | $4.227\cdot10^{-8}$ | 1 |
| Pinned pairs | $1.341\cdot10^{-7}$ | 1 |
| Three-site words | $2.698\cdot10^{-8}$ | 1 |
| Both complete polygon tables including their constants | $4.865\cdot10^{-8}$ | 3 |

The constant is at most $-0.00102447569005$. Using the full precision
sums, the 419 exterior and 566 auxiliary matrices imply
$$
 0\le\text{sum of nonnegative forms}\le-0.0010237122648<0.
$$
This proves the theorem. The search objective, the numerically
computed eigenvalues and the stopping rule have no part in the
inequality.
