# Integer exclusions from three-point kissing certificates

The 16 December 2026 run used 35 archived Kremer certificates in dimensions 13 through 48 except 24. Against the [Cohn table](https://cohn.mit.edu/kissing-numbers/) captured at 11:35 UTC, 26 verified upper bounds decreased and nine matched. None meets its lower bound. A previous certificate can prove a stronger result when we keep positive contributions that were discarded in its original analysis.

[Qiyuan Gu, Sections 5 and 7](https://doi.org/10.5281/zenodo.25225801) supplies the comparison with retained slack, a two-colour inequality and an active-set argument. The implementation adds a signed one-variable correction on the triple domain, chooses a moment subspace by exact integer comparisons and checks the final exclusion at the requested cardinality. In dimension 42 it proves an upper bound of 106456831, a decrease of 75105 from Gu and the chart. The ties in dimensions 18, 19 and 23 remain open for improvement.

## Inequality checked

Write $N$ for the proposed number of unit vectors, $m=N-1$, $P=m(m-1)$ and $M=\max(0,P-3\lfloor m^2/4\rfloor)$. Use the normalized Gegenbauer basis $P_i(1)=1$ in the ambient dimension. The input provides a PSD matrix $b$, nonnegative coefficients $a_i$ of $A$ and PSD three-point blocks $G_k$ defining the symmetric kernel $S$. The verifier proves positive pivots and checks the integer factorization identities. The pair and triple remainders are

$$
p(t)=-1-2b_{01}-b_{11}-A(t)-3S(t,t,1),\qquad
q(u,v,t)=-b_{11}-S(u,v,t).
$$

Set $R=1+b_{00}+A(1)+S(1,1,1)$ and $B=(1,m)b(1,m)^T$. The domain for each distinct pair is $[-1,1/2]$. The triple also satisfies $\Delta=1+2uvt-u^2-v^2-t^2\ge0$. Splitting the sums with repeated indices gives

$$
R=N+B+E+N^{-1}\sum_{x\ne y} p(x\cdot y)+N^{-1}\sum_{x,y,w\text{ distinct}}q(u,v,t),
$$

where $E$ is the sum of the full pair and triple kernels divided by $N$. Both sums here use ordered indices. Prove $p\ge\alpha$ by outward Bernstein subdivision, retaining a signed maximum for $-p$. Let $H(t)=\sum_{i=1}^d h_i P_i(t)$. Prove throughout the Gram domain

$$
q(u,v,t)\ge\beta+[H(u)+H(v)+H(t)]/3+\eta\,1_{\rm mono}.
$$

The optional colour term has $\eta\ge0$. Colour a pair by membership in the specified interval. A vertex with $r$ incident edges of one colour accounts for $r(m-r)$ mixed wedges. Each non-monochromatic triangle accounts for two such wedges, so at least $NM$ ordered triples are monochromatic. Only boxes forced to have both colours may skip the extra inequality. All final rows below use $\eta=0$.

By the addition formula $z_i=N^{-1}\sum_{x,y}P_i(x\cdot y)\ge0$. Convexity over the anchor of the $k=0$ block and positivity of the remaining blocks give

$$
E\ge v^TG_0v+\sum_{i\ge1}a_i z_i\ge e,\qquad
v=(N,C_1(1)z_1,\ldots,C_d(1)z_d)^T,
$$

with $C_i$ the unnormalized Gegenbauer polynomials. The exact Schur calculation forms **twice** this quadratic in reverse degree order followed by 1 and $N$. It omits nonnegative terms beyond degree $d$. It minimizes freely over a suffix or over chosen indices. The remainder has a PSD quadratic part by the Schur complement. At the actual $N$, all linear coefficients of the remaining nonnegative moments must be nonnegative to use the constant. Otherwise use zero. Exact cross-products round the retained positive constant down in units of $2^{-32}$. The probe size only selects pivots. An incorrect selection can weaken the result.

Summing the correction over ordered distinct triples and dividing by $N$ contributes $(N-2)\sum h_i(z_i-1)$. Choose $0\le\rho\le1$ with $(1-\rho)a_i+(N-2)h_i\ge0$ for every $i$. The discarded fraction of the quadratic then pays for every negative linear coefficient. Consequently

$$
R\ge N+B+m\alpha+P\beta+M\eta+\rho e-(N-2)\sum h_i.
$$

If the lower endpoint on the right exceeds the upper endpoint for $R$, $N$ points are impossible. A larger code contains an $N$-point subset. The size search needs only the last successful exclusion. With signed corrections the checker refuses a fallback to an uncorrected triple bound.

