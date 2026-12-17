# Six antipodal pairs rule out 43 points in dimension five

The [standalone C11 verifier](../src/tools/math-discovery/packing/verify_d5_six_pairs.c) checks a typed three-point bound. For unit vectors in \(\mathbb R^5\) with pairwise products at most \(1/2\), six disjoint exact antipodal pairs imply at most 42 vectors. Choose the six pairs and any further 31 points from any proposed larger example. Extra antipodes among the 31 points are allowed. This leaves the cases of zero through five pairs open.

In the 43-point census, strict expansion gives \(p=i=s\) when \(i=s\). This excludes seven of the original 417 profiles, those with \(s=i=6,\ldots,12\) and just one remaining component of order \(43-2s\). For \(i<s\), only \(p\le i\) is known from the singleton count.

## Data and arithmetic

The [embedded upper triangles](../src/tools/math-discovery/packing/d5_six_pairs_data.inc) adapt certificate A from Uchral Nyam-Osor, [A kissing configuration in dimension five with at least 43 points has at most five antipodal pairs, v3.5](https://doi.org/10.5281/zenodo.24298324), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [supplement](https://zenodo.org/api/records/24298324/files/paircap_supplement.zip/content) contains §2 of the proof in `paper_source.md` and the original rational matrices in `certificate/k6d12_a.json`. The separate [Lean development](https://zenodo.org/records/24286088) checks the original certificate. This replay checks the modified integer data directly.

For each matrix \(F_{a,j}\), round entries times \(2^{q_j}\) to the nearest integer, ties away from zero, with \(q_j=\max(37,31+2j)\). Add \(13-j\) to the rounded diagonal. For \(E_j,c_j,F_0,G_P,G_U\) use exponent 53 and add one to the rounded diagonal of each \(E_j\) only. These diagonal corrections dominate the spectral norm of the rounding error by the row sum bound. The replay independently checks every required pivot.

Read the upper triangles by rows, including the diagonal, in the order \(F_{P,0},\ldots,F_{P,12},F_{U,0},\ldots,F_{U,12}\), then even \(E_2,\ldots,E_{12}\), odd scalars \(c_1,\ldots,c_{11}\), and finally \(F_0,G_P,G_U\). The SHA-256 digests are

| Input | SHA-256 |
|---|---|
| Supplement ZIP | `5769a49d8701fa02b64bab3c8f9a1032bc00e2566f06abf156370cfbaabc91ab` |
| Original rational certificate | `67af11d407c37d4b313a54a0c0342791b4ea62aee8db3d76304667597416d6d0` |
| 3,491 adapted integers, one signed decimal per line, LF including the last line | `73b337cc23611b10b05f9da2651cdd8503f9514d91c3859baa8498e5599f6e72` |

## Why the inequality holds

Let \(P\) consist of the twelve chosen points and \(U\) the other 31, with \(\nu=(12,31)\). For a pole \(e\) of type \(a\) and points \(y,z\) of types \(b,c\), write \(u=e\cdot y,\ v=e\cdot z,\ t=y\cdot z\). Put \(R_0=1,\ R_1=2(t-uv)\) and
\[
 R_{j+1}=2(t-uv)R_j-(1-u^2)(1-v^2)R_{j-1}.
\]
The ordered triple and pair kernels are
\[
 K_{abc}(u,v,t)=G_a[b,c]+\sum_{j=0}^{12}\frac{R_j}{j+1}
  \sum_{i,l=0}^{12-j}F_{a,j}[(b,i),(c,l)]u^iv^l,
\]
\[
 f_{bc}(t)=F_0[b,c]+\sum_{j=2,4,\ldots,12} E_j[b,c]P_j(t)
     +[b=c=U]\sum_{j=1,3,\ldots,11} c_j P_j(t).
\]
Here \(P_0=1,\ P_1=t,\ (j+3)P_{j+1}=(2j+3)tP_j-jP_{j-1}\) on \(S^4\).

By the spherical harmonic addition theorem, \(P_j(y\cdot z)\) is a Gram kernel. For fixed \(e\), \(R_j/(j+1)\) is the corresponding kernel on \(S^3\) evaluated at the normalized projections into \(e^\perp\), multiplied by the product of the projection lengths to power \(j\). At zero projection length use the polynomial continuation. Multiplying these features by type indicators and the powers \(u^i\) shows that the sums over all ordered tuples including coincidences are nonnegative after subtracting the free \(F_0,G_a\) contributions. This uses the verified 26 positive definite blocks \(F_{a,j}\), six positive definite \(E_j\) and six nonnegative \(c_j\).

Restore the all-equal terms to the constant and collect all two-point terms:
\[
 D=\sum_a\nu_a(f_{aa}(1)+K_{aaa}(1,1,1))-
   \nu^\top\left(F_0+\sum_a\nu_aG_a\right)\nu,
\]
\[
 h_{ab}(s)=f_{ab}(s)+K_{abb}(s,s,1)+K_{aab}(1,s,s)+K_{aba}(s,1,s),
 \qquad H_{ab}=h_{ab}+h_{ba}.
\]
Let \(\Phi\) sum the six orders of \(K\) on three distinct points. Symmetry in the two non-poles reduces this to twice the sum over three poles. Thus the sum of \(D\), all unordered \(H\) and all unordered \(\Phi\) is nonnegative.

For the six special pairs the exact count is
\[
  D+6H_{PP}(-1)=\frac{-3361484940820285}{2^{53}}.
\]
The verifier proves \(H,\Phi\le2^{-16}\) for all other terms. Even charging this allowance for every one of the \(903-6=897\) ordinary pairs and \(12341\) triples gives
\[
  D+6H_{PP}(-1)+13238\cdot2^{-16}
  =\frac{-1542068074757949}{2^{53}}<0.
\]

## Closed domains and integer replay

A distinct product involving a chosen point lies in \([-1/2,1/2]\) unless its partner is present. Among the other points the interval is \([-1,1/2]\). Use these intervals for each coordinate of the four triple boxes, intersected with
\[
 \Delta=1+2uvt-u^2-v^2-t^2\ge0.
\]
A triple containing a chosen pair is of type \(PPP\) or \(PPU\). Put its chosen pair first and check \((-1,s,-s)\) for every \(s\in[-1/2,1/2]\). Other antipodes are covered by the inclusive \(UU\) intervals. This gives three ordinary pair tests, two slice tests and four triple tests.

The verifier reuses integer arithmetic, binomials, wide multiplication and exact fraction-free positive definite checks from [the C11 three-point verifier](../src/tools/math-discovery/packing/bv3_c11_verifier.c). No floating-point result enters a decision. The common monomial multiplier is \(W=360360\cdot2^{67}\). The factors \(j+1\) divide 360360. The zonal recurrence in dimension five is checked for exact division at every step. Every exponent is at most 12 per variable, or 24 after a two-coordinate substitution.

For an interval with endpoints \(a/2,1/2\), expand powers using \(s=(a+(1-a)x)/2\) and represent the power \(x^j\) by degree-\(n\) Bernstein coefficients \(\binom{i}{j}/\binom{n}{j}\) at \(i\ge j\), zero otherwise. Each axis clears denominators by \(2^n L_n\), where \(L_{12}=27720\) and \(L_{24}=1070845776\). The largest possible shift entry is bounded by \(5^{24}\), and every second-transform entry is at most \(L_n\). Accumulation uses arbitrary precision.

For each resulting control \(B_i\) of the unscaled polynomial, store
\[
 q_i=1024-\left\lceil 2^{26}B_i\right\rceil.
\]
Thus \(2^{-26}q_i\) bounds the corresponding control of \(2^{-16}-H\) or \(2^{-16}-\Phi\) from below. Check the signed range before converting to 64 bits. On midpoint subdivision round every de Casteljau average toward minus infinity. The root range check guarantees each sum fits, and averages stay within the input range.

For a triple, compute exact degree-12 controls \(d_i\) of \(\Delta\), scaled by \(19008\cdot4096^3\). At the shared depth limit of 33 cyclic splits there are eleven subdivisions per axis, so the endpoints always lie on the grid of spacing \(1/4096\). For endpoints \(a/4096,b/4096\) with \(w=b-a\), the controls of the coordinate and its square are
\[
 \frac{12a+iw}{12\cdot4096},\qquad
 \frac{132a^2+22iaw+i(i-1)w^2}{132\cdot4096^2}.
\]
Products across independent axes give the full determinant controls. Each magnitude is at most six times the determinant scale.

All \(q_i\ge0\) close a domain immediately. Otherwise seek \(\lambda\ge0\) with \(q_i\ge\lambda d_i\) for every index. This suffices on the Gram-feasible part because Bernstein basis functions are nonnegative. Each negative \(q_i\) requires a negative \(d_i\). Take the maximum ratio over those indices and compare it to every ratio with \(d_i>0\) by exact unsigned wide products. This also handles a box entirely outside the Gram region. If the test fails, split and require both children. Exhaustion of the node or depth budget rejects the proof.
