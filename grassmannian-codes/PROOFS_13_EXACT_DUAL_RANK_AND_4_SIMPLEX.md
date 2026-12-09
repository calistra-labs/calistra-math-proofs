# Complete Self-Contained Proofs: 13 Exact Dual-Rank Grassmannian Entries and 4 Exact Simplex-Bound Attainment Cases

This document provides complete, self-contained mathematical proofs for all **17 exact optimality claims** in `grassmannian-codes/`:

- **Part I (13 exact dual-rank sub-simplex entries):** Purely algebraic closed-form proof (zero floating-point dependence) of both the upper bound $d_c^2 \le n - \frac{Nn - m}{(N - 1)^2}$ and exact attainment for all $N \ge 2$, $n \ge 2$ with $1 \le d := Nn - m < n$, covering all 13 entries in `upper-bounds/dual_rank_13_exact_closures.txt` and `submission/upper_bounds_1305_table_updates.csv`.
- **Part II (4 exact simplex-bound attainment cases):** Complete mathematical proof of the $\mathbb{Z}_g$-equivariant Welch–Rankin row-sum elimination lemma, the polar-chart $C^2$ second-derivative bound $L = \max(10\sqrt{n} + 12,\, 5N)\,\rho_R^2$ on $\max_r \|Z_r\|_F \le 0.1$, and the Newton–Kantorovich / Krawczyk existence theorem certified in standalone strict ISO C11 (`verify_grassmannian_kant.c`) for $\mathrm{Gr}(3,6)\,N{=}17$, $\mathrm{Gr}(3,7)\,N{=}23$, $\mathrm{Gr}(2,10)\,N{=}28$, and $\mathrm{Gr}(2,16)\,N{=}49$.

Throughout, a packing of $N$ subspaces $V_1, \dots, V_N \in \mathrm{Gr}(n, m)$ is represented by orthonormal $n$-frames $U_i \in \mathbb{R}^{m \times n}$ ($U_i^\top U_i = I_n$) with orthogonal projections $P_i = U_i U_i^\top \in \mathrm{Sym}_m(\mathbb{R})$ ($\operatorname{tr}(P_i) = n$, $P_i^2 = P_i$). The squared chordal distance is
$$
d_c^2(V_i, V_j) \;=\; \frac{1}{2}\|P_i - P_j\|_F^2 \;=\; n - \operatorname{tr}(P_i P_j) \;=\; n - \|U_i^\top U_j\|_F^2.
$$

---

## Part I: Exact Dual-Rank Sub-Simplex Theorem (All 13 Exact Entries)

### Theorem 1 (Dual-Rank Sub-Simplex Upper Bound)
Let $V_1, \dots, V_N \in \mathrm{Gr}(n, m)$ ($N \ge 2$, $n \ge 1$) satisfy $d := Nn - m \ge 1$. Then
$$
\min_{1 \le i < j \le N} d_c^2(V_i, V_j) \;\le\; \frac{1}{\binom{N}{2}} \sum_{1 \le i < j \le N} d_c^2(V_i, V_j) \;\le\; n - \frac{Nn - m}{(N - 1)^2} \;=\; n - \frac{d}{(N - 1)^2}.
$$

#### Proof
Form the concatenated frame matrix $U = [U_1 \mid \dots \mid U_N] \in \mathbb{R}^{m \times Nn}$ and its $Nn \times Nn$ block Gram matrix $G = U^\top U \in \mathrm{Sym}_{Nn}(\mathbb{R})$, whose $(i, j)$ block is $U_i^\top U_j \in \mathbb{R}^{n \times n}$ with diagonal blocks $G_{ii} = I_n$. Set $H := G - I_{Nn}$, so $H_{ii} = 0$ for all $i \in \{1, \dots, N\}$, $H_{ij} = U_i^\top U_j$ for $i \ne j$, and
$$
\sum_{i \ne j} \operatorname{tr}(P_i P_j) \;=\; \sum_{i \ne j} \|U_i^\top U_j\|_F^2 \;=\; \sum_{i=1}^N \|H_i\|_F^2,
$$
where $H_i := [H_{i,1} \mid \dots \mid \widehat{H_{i,i}} \mid \dots \mid H_{i,N}] \in \mathbb{R}^{n \times (N-1)n}$ is the $i$-th block row of $H$ with its zero diagonal block removed.

1. **Kernel subspace of dimension $d$.** Since $\operatorname{rank}(U) \le m$, we have $\dim \ker(U) \ge Nn - m = d$. Choose an orthonormal basis of a $d$-dimensional subspace of $\ker(U)$ as the columns of a matrix $W \in \mathbb{R}^{Nn \times d}$ with $W^\top W = I_d$ and $U W = 0$. Partition $W$ into $N$ blocks $W_1, \dots, W_N \in \mathbb{R}^{n \times d}$. Then $G W = U^\top U W = 0$, so $H W = (G - I_{Nn}) W = -W$. For each $i \in \{1, \dots, N\}$, letting $W_{-i} \in \mathbb{R}^{(N-1)n \times d}$ stack all blocks $W_j$ ($j \ne i$), the $i$-th block row of $H W = -W$ reads
   $$
   H_i W_{-i} = -W_i.
   $$

2. **Strict positive definiteness of $I_d - A_i$.** Define $A_i := W_i^\top W_i \in \mathrm{Sym}_d(\mathbb{R})$. From $W^\top W = I_d$ we have
   $$
   \sum_{i=1}^N A_i = I_d, \qquad W_{-i}^\top W_{-i} = \sum_{j \ne i} W_j^\top W_j = I_d - A_i \succeq 0.
   $$
   If $v \in \ker(I_d - A_i)$, then $\|W_{-i} v\|_2^2 = v^\top (I_d - A_i) v = 0 \implies W_{-i} v = 0 \implies W_i v = -H_i W_{-i} v = 0 \implies v^\top A_i v = 0$, whence $\|v\|_2^2 = v^\top (A_i + (I_d - A_i)) v = 0 \implies v = 0$. Thus $I_d - A_i \succ 0$ is strictly positive definite, all eigenvalues $\alpha_{i,1}, \dots, \alpha_{i,d}$ of $A_i$ lie strictly in $[0, 1)$, and $W_{-i}$ has full column rank $d$.

3. **Orthogonal projection lower bound on $\|H_i\|_F^2$.** Let $Q_i := W_{-i} (W_{-i}^\top W_{-i})^{-1} W_{-i}^\top = W_{-i} (I_d - A_i)^{-1} W_{-i}^\top$, which is an orthogonal projection ($Q_i^2 = Q_i = Q_i^\top$). Because right-multiplication by an orthogonal projection does not increase Frobenius norm,
   $$
   \|H_i\|_F^2 \;\ge\; \|H_i Q_i\|_F^2 \;=\; \operatorname{tr}\!\bigl(H_i W_{-i} (I_d - A_i)^{-1} W_{-i}^\top H_i^\top\bigr) \;=\; \operatorname{tr}\!\bigl(W_i (I_d - A_i)^{-1} W_i^\top\bigr) \;=\; \operatorname{tr}\!\bigl(A_i (I_d - A_i)^{-1}\bigr) \;=\; \sum_{r=1}^d \frac{\alpha_{i,r}}{1 - \alpha_{i,r}}.
   $$

4. **Jensen's inequality.** The function $\phi(x) = \frac{x}{1 - x}$ is strictly convex on $[0, 1)$ since $\phi''(x) = \frac{2}{(1 - x)^3} > 0$. Across all $Nd$ eigenvalues $\{\alpha_{i,r}\}$, the mean is
   $$
   \bar{\alpha} \;=\; \frac{1}{Nd} \sum_{i=1}^N \sum_{r=1}^d \alpha_{i,r} \;=\; \frac{1}{Nd} \sum_{i=1}^N \operatorname{tr}(A_i) \;=\; \frac{\operatorname{tr}(I_d)}{Nd} \;=\; \frac{1}{N}.
   $$
   By Jensen's inequality,
   $$
   \sum_{i \ne j} \operatorname{tr}(P_i P_j) \;=\; \sum_{i=1}^N \|H_i\|_F^2 \;\ge\; \sum_{i=1}^N \sum_{r=1}^d \phi(\alpha_{i,r}) \;\ge\; Nd \,\phi\!\left(\frac{1}{N}\right) \;=\; Nd \cdot \frac{1/N}{1 - 1/N} \;=\; \frac{dN}{N - 1}.
   $$
   Dividing by $N(N - 1)$ yields $\frac{1}{\binom{N}{2}} \sum_{i < j} \operatorname{tr}(P_i P_j) \ge \frac{d}{(N - 1)^2}$, and therefore
   $$
   \min_{1 \le i < j \le N} d_c^2(V_i, V_j) \;\le\; \frac{1}{\binom{N}{2}} \sum_{1 \le i < j \le N} d_c^2(V_i, V_j) \;=\; n - \frac{1}{\binom{N}{2}} \sum_{1 \le i < j \le N} \operatorname{tr}(P_i P_j) \;\le\; n - \frac{d}{(N - 1)^2}. \qquad \square
   $$

---

### Theorem 2 (Exact Closed-Form Algebraic Attainment for $1 \le d < n$)
Whenever $N \ge 2$, $n \ge 2$, and $1 \le d := Nn - m < n$, the bound of Theorem 1 is attained **equidistantly and exactly** by an explicit closed-form packing in $\mathrm{Gr}(n, m)^N$.

#### Proof (Explicit Construction)
Observe the exact dimension partition
$$
m \;=\; Nn - d \;=\; d(N - 1) + N(n - d),
$$
with $d \ge 1$ and $n - d \ge 1$. Decompose $\mathbb{R}^m$ into $d + N$ mutually orthogonal coordinate subspaces:
$$
\mathbb{R}^m \;=\; \left(\bigoplus_{c=1}^{d} \mathbb{R}^{N-1}\right) \;\oplus\; \left(\bigoplus_{i=1}^{N} \mathbb{R}^{n-d}\right).
$$
Let $s_1, \dots, s_N \in \mathbb{R}^{N-1}$ be the $N$ unit vertices of a regular $(N - 1)$-simplex, constructed explicitly via the scaled Helmert matrix: for $r \in \{1, \dots, N - 1\}$ and $i \in \{1, \dots, N\}$,
$$
(s_i)_r \;=\; \begin{cases}
\sqrt{\dfrac{N}{(N - 1)\,r(r + 1)}} & \text{if } i \le r, \\[8pt]
-\sqrt{\dfrac{N\,r}{(N - 1)(r + 1)}} & \text{if } i = r + 1, \\[6pt]
0 & \text{if } i > r + 1.
\end{cases}
$$
Direct telescoping summation verifies $\|s_i\|_2^2 = \frac{N}{N-1}\bigl(\frac{i-1}{i} + \sum_{r=i}^{N-1}\bigl(\frac{1}{r} - \frac{1}{r+1}\bigr)\bigr) = 1$ for every $i$, and for $1 \le i < j \le N$:
$$
\langle s_i, s_j \rangle \;=\; \frac{N}{N - 1}\left(-\frac{1}{j} + \sum_{r=j}^{N-1}\left(\frac{1}{r} - \frac{1}{r+1}\right)\right) \;=\; \frac{N}{N - 1}\left(-\frac{1}{N}\right) \;=\; -\frac{1}{N - 1}.
$$
Now define the $i$-th frame $U_i \in \mathbb{R}^{m \times n}$ ($i = 1, \dots, N$) by:
- placing $s_i$ into the $c$-th $\mathbb{R}^{N-1}$ block for column $c \in \{1, \dots, d\}$, and
- placing the $n - d$ standard basis vectors of the $i$-th $\mathbb{R}^{n-d}$ block into columns $d + 1, \dots, n$.

Then:
1. **Exact orthonormality:** The $n$ columns of $U_i$ have pairwise disjoint coordinate supports and unit Euclidean norm, so $U_i^\top U_i = I_n$ identically.
2. **Exact equidistant chordal distance:** For every $1 \le i < j \le N$, the padding columns lie in disjoint $\mathbb{R}^{n-d}$ blocks and contribute $0$, while each of the $d$ simplex blocks contributes $\langle s_i, s_j \rangle = -\frac{1}{N-1}$ on the diagonal:
   $$
   U_i^\top U_j \;=\; \operatorname{diag}\!\Bigl(\underbrace{-\tfrac{1}{N-1}, \dots, -\tfrac{1}{N-1}}_{d},\; \underbrace{0, \dots, 0}_{n-d}\Bigr)
   \;\implies\;
   \operatorname{tr}(P_i P_j) \;=\; \|U_i^\top U_j\|_F^2 \;=\; \frac{d}{(N - 1)^2}.
   $$
   Hence $d_c^2(V_i, V_j) = n - \frac{d}{(N - 1)^2}$ for every pair $i \ne j$, matching Theorem 1 with equality. $\square$

---

### Proposition 3 (Strict Improvement over the Simplex Bound & Complete 13-Row Table)
For all $N \ge 2$ and $1 \le d = Nn - m < n$, the dual-rank sub-simplex value strictly improves on the Conway–Hardin–Sloane simplex bound $B_{\text{simp}} = \frac{N}{N-1}\frac{n(m-n)}{m}$ by the exact algebraic identity
$$
B_{\text{simp}} - \left(n - \frac{d}{(N - 1)^2}\right) \;=\; \frac{d(n - d)}{m(N - 1)^2} \;>\; 0.
$$
*Proof:* Substituting $m = Nn - d$ into the numerator over $m(N - 1)^2$ gives
$$
Nn(Nn - d - n)(N - 1) - n(Nn - d)(N - 1)^2 + d(Nn - d) = n(N - 1)(-d) + d(Nn - d) = d(n - d) > 0. \qquad \square
$$

Every one of the 13 exact entries in `upper-bounds/dual_rank_13_exact_closures.txt` and `submission/upper_bounds_1305_table_updates.csv` satisfies $1 \le d = Nn - m < n$ and is proved permanently exact by Theorems 1–2 (and cross-checked in 106-bit DD in `upper-bounds/dual_rank_13_exact_closures.txt`):

| # | $\mathrm{Gr}(n, m)$ | $N$ | $d = Nn - m$ | Pad $n - d$ | Decomposition $\mathbb{R}^m$ | Exact $d_c^{2*}$ | Decimal | Simplex Bound | Strict Margin $\frac{d(n-d)}{m(N-1)^2}$ |
|---:|---|---:|---:|---:|---|---:|---:|---:|---:|
| 1 | $\mathrm{Gr}(2, 5)$ | 3 | 1 | 1 | $\mathbb{R}^2 \oplus (\mathbb{R}^1)^{\oplus 3}$ | **$7/4$** | `1.7500000000` | `9/5` (`1.8000000000`) | `1/20` |
| 2 | $\mathrm{Gr}(2, 7)$ | 4 | 1 | 1 | $\mathbb{R}^3 \oplus (\mathbb{R}^1)^{\oplus 4}$ | **$17/9$** | `1.8888888889` | `40/21` (`1.9047619048`) | `1/63` |
| 3 | $\mathrm{Gr}(3, 7)$ | 3 | 2 | 1 | $(\mathbb{R}^2)^{\oplus 2} \oplus (\mathbb{R}^1)^{\oplus 3}$ | **$5/2$** | `2.5000000000` | `18/7` (`2.5714285714`) | `1/14` |
| 4 | $\mathrm{Gr}(3, 8)$ | 3 | 1 | 2 | $\mathbb{R}^2 \oplus (\mathbb{R}^2)^{\oplus 3}$ | **$11/4$** | `2.7500000000` | `45/16` (`2.8125000000`) | `1/16` |
| 5 | $\mathrm{Gr}(2, 9)$ | 5 | 1 | 1 | $\mathbb{R}^4 \oplus (\mathbb{R}^1)^{\oplus 5}$ | **$31/16$** | `1.9375000000` | `35/18` (`1.9444444444`) | `1/144` |
| 6 | $\mathrm{Gr}(3, 10)$ | 4 | 2 | 1 | $(\mathbb{R}^3)^{\oplus 2} \oplus (\mathbb{R}^1)^{\oplus 4}$ | **$25/9$** | `2.7777777778` | `14/5` (`2.8000000000`) | `1/45` |
| 7 | $\mathrm{Gr}(2, 11)$ | 6 | 1 | 1 | $\mathbb{R}^5 \oplus (\mathbb{R}^1)^{\oplus 6}$ | **$49/25$** | `1.9600000000` | `108/55` (`1.9636363636`) | `1/275` |
| 8 | $\mathrm{Gr}(3, 11)$ | 4 | 1 | 2 | $\mathbb{R}^3 \oplus (\mathbb{R}^2)^{\oplus 4}$ | **$26/9$** | `2.8888888889` | `32/11` (`2.9090909091`) | `2/99` |
| 9 | $\mathrm{Gr}(2, 13)$ | 7 | 1 | 1 | $\mathbb{R}^6 \oplus (\mathbb{R}^1)^{\oplus 7}$ | **$71/36$** | `1.9722222222` | `77/39` (`1.9743589744`) | `1/468` |
| 10 | $\mathrm{Gr}(3, 13)$ | 5 | 2 | 1 | $(\mathbb{R}^4)^{\oplus 2} \oplus (\mathbb{R}^1)^{\oplus 5}$ | **$23/8$** | `2.8750000000` | `75/26` (`2.8846153846`) | `1/104` |
| 11 | $\mathrm{Gr}(3, 14)$ | 5 | 1 | 2 | $\mathbb{R}^4 \oplus (\mathbb{R}^2)^{\oplus 5}$ | **$47/16$** | `2.9375000000` | `165/56` (`2.9464285714`) | `1/112` |
| 12 | $\mathrm{Gr}(2, 15)$ | 8 | 1 | 1 | $\mathbb{R}^7 \oplus (\mathbb{R}^1)^{\oplus 8}$ | **$97/49$** | `1.9795918367` | `208/105` (`1.9809523810`) | `1/735` |
| 13 | $\mathrm{Gr}(3, 16)$ | 6 | 2 | 1 | $(\mathbb{R}^5)^{\oplus 2} \oplus (\mathbb{R}^1)^{\oplus 6}$ | **$73/25$** | `2.9200000000` | `117/40` (`2.9250000000`) | `1/200` |

---

## Part II: Exact Simplex-Bound Attainment Proofs (All 4 Cases)

The four previously open/unclear rows
$$
\mathrm{Gr}(3,6)\,N{=}17\;\left(d_c^{2*}=\tfrac{51}{32}\right),\quad
\mathrm{Gr}(3,7)\,N{=}23\;\left(d_c^{2*}=\tfrac{138}{77}\right),\quad
\mathrm{Gr}(2,10)\,N{=}28\;\left(d_c^{2*}=\tfrac{224}{135}\right),\quad
\mathrm{Gr}(2,16)\,N{=}49\;\left(d_c^{2*}=\tfrac{343}{192}\right)
$$
attain **100% of the Conway–Hardin–Sloane simplex bound**
$$
d_c^2(V_1, \dots, V_N) \;\le\; d_{\text{simp}}^2 \;:=\; \frac{N}{N - 1}\frac{n(m - n)}{m} \;=\; n - s_*, \qquad s_* \;:=\; \frac{n(Nn - m)}{m(N - 1)}.
$$
Because all four cases are overdetermined without symmetry (unconstrained slack $-1, -2, -1, -10$), exact existence of a simplex-attaining configuration is proved via **$\mathbb{Z}_g$-equivariant Newton–Kantorovich / Krawczyk contraction** on the Grassmannian polar chart, independently verified in zero-dependency strict ISO C11 (`verify_grassmannian_kant.c`) using compiler-independent 106-bit Double-Double ball arithmetic (`ddi_t`).

### Theorem 4 (Welch–Rankin Equality Criterion)
A tuple of $N$ orthonormal $n$-frames $Q = (Q_0, \dots, Q_{N-1})$ in $\mathbb{R}^m$ with projections $P_i = Q_i Q_i^\top$ attains the simplex bound $d_c^2(P_i, P_j) = d_{\text{simp}}^2$ for all $i \ne j$ if and only if:
1. **Tight-frame condition:** $T(Q) := \sum_{i=0}^{N-1} P_i - \frac{Nn}{m} I_m = 0$, and
2. **Equichordality:** $S_{ij}(Q) := \operatorname{tr}(P_i P_j) = s_*$ for all $0 \le i < j < N$.

Moreover, $T(Q) = 0$ implies the $N$ exact **Welch row-sum identities**
$$
\sum_{j \ne i} \bigl(S_{ij}(Q) - s_*\bigr) \;=\; \operatorname{tr}\!\left(P_i \sum_{j=0}^{N-1} P_j\right) - n - (N - 1)s_* \;=\; \operatorname{tr}\!\left(P_i \cdot \frac{Nn}{m} I_m\right) - n - (N - 1)s_* \;=\; \frac{Nn^2}{m} - n - \frac{n(Nn - m)}{m} \;=\; 0
$$
for every $i \in \{0, \dots, N - 1\}$. $\square$

---

### Lemma 5 ($\mathbb{Z}_g$-Equivariant Welch–Rankin Row-Sum Elimination)
Let $\sigma \in \mathrm{O}(m)$ have order $g \in \{2, 3\}$:
- For $g = 2$: $\sigma = \operatorname{diag}(+I_a, -I_b)$ with $a + b = m$.
- For $g = 3$: $\sigma = \operatorname{diag}(I_a, R_{2\pi/3}^{\oplus c})$ with $a + 2c = m$ and $R_{2\pi/3} = \begin{pmatrix}-1/2 & -\sqrt{3}/2 \\ \sqrt{3}/2 & -1/2\end{pmatrix}$.

Let $Q = (Q_0, \dots, Q_{N-1})$ be a $\sigma$-equivariant configuration consisting of $f$ fixed subspaces ($P_i = \sigma P_i \sigma^\top$ for $0 \le i < f$) and $k$ free orbits of size $g$ ($Q_{f + jg + s} = \sigma^s Q_{f + jg}$ for $0 \le j < k$, $s \in \{0, \dots, g - 1\}$), with $N = f + gk$. Then:
1. $S = \sum_{i=0}^{N-1} P_i$ automatically commutes with $\sigma$, so $T(Q) = 0$ holds on all of $\mathrm{Sym}_m(\mathbb{R})$ if and only if $T(Q)$ vanishes on the $\sigma$-invariant symmetric coordinates ($a(a+1)/2 + b(b+1)/2$ entries for $g=2$; $a(a+1)/2 + c^2$ real entries for $g=3$, since $\sigma$-commuting symmetric $2c \times 2c$ blocks are Hermitian matrices over $\mathbb{C} \cong \mathbb{R}[R_{2\pi/3}]$).
2. By $\sigma$-invariance of $\operatorname{tr}(P_i P_j)$, every orbit of unordered pairs shares a single value of $\Delta_{ij} := S_{ij}(Q) - s_*$. Suppose $T(Q) = 0$ and $\Delta_{ij} = 0$ for every pair-orbit representative **except** the following $f + k$ dropped pair orbits:
   - All $k$ **intra-orbit** pair classes $\{(f + jg, f + jg + 1)\}$ ($0 \le j < k$).
   - Among fixed-rep pairs (and one fixed-to-free edge when $f \in \{1, 2\}$):
     - **Case $f = 2$, $k \ge 1$** ($\mathrm{Gr}(3,6)\,N{=}17$ and $\mathrm{Gr}(3,7)\,N{=}23$, $g = 3$): drop $(0, 1)$ and the orbit of $(0, f)$.
     - **Case $f \ge 3$** ($\mathrm{Gr}(2,10)\,N{=}28$ with $f=10$ and $\mathrm{Gr}(2,16)\,N{=}49$ with $f=13$, $g = 2$): drop the unicyclic graph $E_{\text{drop}} = \{(0, r) : 1 \le r \le f - 1\} \cup \{(1, 2)\}$ on fixed vertices $\{0, \dots, f - 1\}$.

Then $\Delta_{ij} = 0$ for **all** $\binom{N}{2}$ pairs $(i, j)$.

#### Proof
By Theorem 4, $T(Q) = 0$ enforces $\sum_{j \ne i} \Delta_{ij} = 0$ at every vertex $i$.
- **Case $f = 2$, $k \ge 1$:**
  - At fixed vertex $i = 1$, the *only* dropped incident edge is $(0, 1)$, so its row sum reduces to $\Delta_{0,1} = 0$.
  - At fixed vertex $i = 0$, the remaining dropped incident edges are the $g$ equivalent edges $(0, f + s)$ ($0 \le s < g$), so its row sum reduces to $g\,\Delta_{0, f} = 0 \implies \Delta_{0, f} = 0$.
  - At each free orbit representative $i = f + jg$ ($0 \le j < k$), the only remaining dropped incident edges are its $g - 1 \in \{1, 2\}$ intra-orbit neighbors $f + jg + s$ ($1 \le s < g$), all equal to $\Delta_{\text{intra}, j}$ (for $g = 3$, $\sigma^2 = \sigma^{-1}$ maps the pair $(0, 2)$ to $(1, 0)$). Hence $(g - 1)\,\Delta_{\text{intra}, j} = 0 \implies \Delta_{\text{intra}, j} = 0$.
- **Case $f \ge 3$:**
  - For each fixed vertex $r \in \{3, \dots, f - 1\}$, the *only* dropped incident edge is $(0, r)$, so its row sum forces $\Delta_{0, r} = 0$.
  - The remaining dropped edges among fixed vertices are the 3-cycle $\{(0, 1), (0, 2), (1, 2)\}$, whose row sums at vertices $0, 1, 2$ give
    $$
    \Delta_{01} + \Delta_{02} = 0, \qquad \Delta_{01} + \Delta_{12} = 0, \qquad \Delta_{02} + \Delta_{12} = 0.
    $$
    The coefficient matrix has determinant $2 \ne 0$, forcing $\Delta_{01} = \Delta_{02} = \Delta_{12} = 0$.
  - Finally, at each free orbit representative $f + jg$ ($0 \le j < k$), the only remaining dropped edges are its $g - 1$ intra-orbit edges, forcing $(g - 1)\,\Delta_{\text{intra}, j} = 0 \implies \Delta_{\text{intra}, j} = 0$. $\square$

---

### Theorem 6 (Polar-Chart $C^2$ Bound & Newton–Kantorovich / Krawczyk Existence)
Let $Q = (Q_0, \dots, Q_{R-1})$ be the unique $\sigma$-equivariant polar orthonormal factors of the certificate's $R = f + k$ representative frames ($Q_r = U_r (U_r^\top U_r)^{-1/2}$), and let $G_{\text{sym}}(Q) \in \mathbb{R}^M$ denote the reduced system of Lemma 5 ($M = P_{\text{sym}} - f - k + K_T^{\text{sym}}$ equations, with $M \le D_{\text{eff}}^{\text{sym}}$). Parameterize a neighborhood of $Q$ in the $\sigma$-equivariant product Grassmannian via the exact polar retraction
$$
Q_r(Z_r) \;:=\; (Q_r + Z_r)\bigl(I_n + Z_r^\top Z_r\bigr)^{-1/2}, \qquad Q_r^\top Z_r = 0,
$$
where $Z_r$ ranges over the $\sigma$-equivariant tangent space at $Q_r$, spanned by coordinates $x \in \mathbb{R}^D$. Let $J(Q) \in \mathbb{R}^{M \times D}$ be the exact Jacobian of $G_{\text{sym}}$ at $Z = 0$, let $R \in \mathbb{R}^{D \times M}$ be an explicit approximate right-inverse, and define the map $\Phi(y) := G_{\text{sym}}(Q(R y))$ for $y \in \mathbb{R}^M$ with $\|y\|_\infty \le r_Y$.

1. **Rigorous $C^2$ bound on $\max_r \|Z_r\|_F \le r_0 := 0.1$:**
   Notice that the projection $P_r(Z_r) = Q_r(Z_r) Q_r(Z_r)^\top$ satisfies the exact rational identity (independent of the matrix square root):
   $$
   P_r(Z_r) \;=\; A(Z_r)\,M(Z_r)^{-1}\,A(Z_r)^\top, \qquad A(Z_r) := Q_r + Z_r, \quad M(Z_r) := I_n + Z_r^\top Z_r \succeq I_n.
   $$
   Along any tangent direction $H_r$ ($Q_r^\top H_r = 0$), writing $M' = Z_r^\top H_r + H_r^\top Z_r$ ($\|M'\|_F \le 2 r_0 \|H_r\|_F$) and $M'' = 2 H_r^\top H_r$ ($\|M''\|_F \le 2 \|H_r\|_F^2$), and using $\|M^{-1}\|_2 \le 1$ and $\|A M^{-1}\|_2 \le \|A M^{-1/2}\|_2 \|M^{-1/2}\|_2 = 1 \cdot \|M^{-1/2}\|_2 \le 1$:
   - First derivative:
     $$
     \|P_r'\|_F \;=\; \bigl\|H_r M^{-1} A^\top + A M^{-1} H_r^\top - A M^{-1} M' M^{-1} A^\top\bigr\|_F \;\le\; (2 + 2 r_0)\|H_r\|_F \;=\; 2.2\,\|H_r\|_F.
     $$
   - Second derivative:
     $$
     P_r'' \;=\; 2 H_r M^{-1} H_r^\top - 2 H_r M^{-1} M' M^{-1} A^\top - 2 A M^{-1} M' M^{-1} H_r^\top - A M^{-1} M'' M^{-1} A^\top + 2 A M^{-1} M' M^{-1} M' M^{-1} A^\top,
     $$
     so for $\|Z_r\|_F \le r_0 = 0.1$:
     $$
     \|P_r''\|_F \;\le\; \bigl(2 + 4 r_0 + 4 r_0 + 2 + 8 r_0^2\bigr)\|H_r\|_F^2 \;=\; 4.88\,\|H_r\|_F^2 \;<\; 5\,\|H_r\|_F^2.
     $$
   - Therefore, for every entry $T_{ab}$ of $T(Q) = \sum_{i=0}^{N-1} P_i - \frac{Nn}{m} I_m$ and every pairwise overlap $S_{ij}(Q) = \operatorname{tr}(P_i P_j)$ (since $\|P_i\|_F = \|P_j\|_F = \sqrt{n}$):
     $$
     |T_{ab}''| \;\le\; \sum_{i=0}^{N-1} \|P_i''\|_F \;\le\; 5N \max_r \|H_r\|_F^2,
     $$
     $$
     |S_{ij}''| \;=\; \bigl|\operatorname{tr}(P_i'' P_j + P_i P_j'' + 2 P_i' P_j')\bigr| \;\le\; \bigl(2 \cdot 4.88\sqrt{n} + 2 \cdot 2.2^2\bigr) \max_r \|H_r\|_F^2 \;=\; (9.76\sqrt{n} + 9.68)\max_r \|H_r\|_F^2 \;<\; (10\sqrt{n} + 12)\max_r \|H_r\|_F^2.
     $$
   - Letting $\rho_R \ge \sup_{\|y\|_\infty \le 1} \max_r \|Z_r(R y)\|_F$, polarization gives the uniform Lipschitz bound on $\|D\Phi(y_1) - D\Phi(y_2)\|_{\infty \to \infty}$ over $\|y\|_\infty \le r_Y$ (provided $\rho_R r_Y \le 0.1$):
     $$
     L \;:=\; \max\bigl(10\sqrt{n} + 12,\; 5N\bigr)\,\rho_R^2.
     $$

2. **Krawczyk / Newton–Kantorovich Contraction:**
   Suppose outward 106-bit `DDI` enclosures verify:
   - $\eta \ge \|\Phi(0)\|_\infty = \|G_{\text{sym}}(Q)\|_\infty$,
   - $\kappa \ge \|I_M - D\Phi(0)\|_{\infty \to \infty} = \|I_M - J(Q) R\|_{\infty \to \infty} < \frac{1}{2}$,
   - $h_K := \frac{2 \eta L}{(1 - \kappa)^2} < 1$,
   - $r_Y := \frac{2\eta}{1 - \kappa}(1 + 10^{-6})$ satisfies $r_{\text{frame}} := \rho_R r_Y \le 0.1$ and the strict Krawczyk inequality
     $$
     \frac{\eta}{1 - \kappa} + \frac{L r_Y^2}{2(1 - \kappa)} \;<\; r_Y.
     $$
   Define the simplified Newton operator $K(y) := y - \Phi(y)$ on the closed $\ell_\infty$ ball $B := \{y \in \mathbb{R}^M : \|y\|_\infty \le r_Y\}$. By the mean-value theorem on $B$, for all $y \in B$:
   - $\|D K(y)\|_{\infty \to \infty} = \|I_M - D\Phi(y)\|_{\infty \to \infty} \le \|I_M - D\Phi(0)\|_{\infty \to \infty} + \|D\Phi(0) - D\Phi(y)\|_{\infty \to \infty} \le \kappa + L r_Y$.
   - Writing $\Phi(y) = \Phi(0) + D\Phi(0)\,y + \int_0^1 (D\Phi(ty) - D\Phi(0))\,y\,dt$,
     $$
     \|K(y)\|_\infty \;=\; \|(I_M - D\Phi(0)) y - \Phi(0) - \int_0^1 (D\Phi(ty) - D\Phi(0)) y\,dt\|_\infty \;\le\; \kappa r_Y + \eta + \tfrac{1}{2} L r_Y^2 \;<\; r_Y.
     $$
   Since $\kappa + L r_Y < \kappa + \frac{2 \eta L}{1 - \kappa} < \kappa + (1 - \kappa) = 1$, $K : B \to B$ is a strict Banach contraction on the complete metric space $(B, \|\cdot\|_\infty)$. By the Banach fixed-point theorem, $K$ has a unique fixed point $y^* \in B$, i.e., $\Phi(y^*) = G_{\text{sym}}(Q(R y^*)) = 0$. By Lemma 5 and Theorem 4, $Q^* := Q(R y^*)$ is an **exact** $\sigma$-equivariant packing in $\mathrm{Gr}(n, m)^N$ attaining $d_c^2(V_i^*, V_j^*) = d_{\text{simp}}^2$ identically for all $0 \le i < j < N$. $\square$

---

### Certified Verification Receipts for All 4 Simplex Attainment Cases

All four certificates are independently verified from scratch (including polar projection shift `pShift`, tangent-complement defect `qShift`, orbit symmetry error `orbErr`, entrywise Jacobian enclosures, and exact $\kappa, \eta, \rho_R, L, h_K, r_{\text{frame}}$ bounds) by `verify_grassmannian_kant.c` (see `kant_c11_verification_receipt.txt`):

| # | $\mathrm{Gr}(n, m)$ | $N$ | Exact $d_c^{2*}$ | Symmetry Spec `g:a:bc:f:nA:nB:k` | `D / M` (slack) | $\eta \le$ | $\kappa \le$ | $\rho_R \le$ | $L \le$ | $h_K$ | Ball $r_{\text{frame}} \le$ | Certificate File |
|---:|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | $\mathrm{Gr}(3, 6)$ | 17 | **$51/32$** | `3:2:2:2:1:1:5` | `51 / 45` (`+1`) | `8.423e-31` | `5.706e-12` | `6.908e+01` | `4.057e+05` | **`6.834e-25`** | `1.164e-28` | `certs/grassmannian_m6_n3_N17.cert.json` |
| 2 | $\mathrm{Gr}(3, 7)$ | 23 | **$138/77$** | `3:3:2:2:1:1:7` | `92 / 85` (`+0`) | `1.579e-30` | `7.680e-11` | `2.648e+02` | `8.063e+06` | **`2.547e-23`** | `8.364e-28` | `certs/grassmannian_m7_n3_N23.cert.json` |
| 3 | $\mathrm{Gr}(2, 10)$ | 28 | **$224/135$** | `2:8:2:10:2:0:9` | `264 / 235` (`+0`) | `1.360e-30` | `2.479e-09` | `1.405e+03` | `2.763e+08` | **`7.517e-22`** | `3.821e-27` | `certs/grassmannian_m10_n2_N28.cert.json` |
| 4 | $\mathrm{Gr}(2, 16)$ | 49 | **$343/192$** | `2:12:4:13:2:0:18` | `764 / 692` (`+0`) | `2.192e-30` | `8.102e-08` | `8.163e+03` | `1.633e+10` | **`7.156e-20`** | `3.578e-26` | `certs/grassmannian_m16_n2_N49.cert.json` |

#### Independent Zero-Dependency Reproduction
```sh
"$C11_COMPILER" -std=c11 -pedantic-errors -Wall -Wextra -Werror -ffp-contract=off \
  verify_grassmannian_kant.c -lm -o verify_grassmannian_kant

./verify_grassmannian_kant certs/grassmannian_m6_n3_N17.cert.json 3:2:2:2:1:1:5
./verify_grassmannian_kant certs/grassmannian_m7_n3_N23.cert.json 3:3:2:2:1:1:7
./verify_grassmannian_kant certs/grassmannian_m10_n2_N28.cert.json 2:8:2:10:2:0:9
./verify_grassmannian_kant certs/grassmannian_m16_n2_N49.cert.json 2:12:4:13:2:0:18
./verify_grassmannian_kant --tamper-test certs/grassmannian_m6_n3_N17.cert.json 3:2:2:2:1:1:5
./verify_grassmannian_kant --tamper-test certs/grassmannian_m10_n2_N28.cert.json 2:8:2:10:2:0:9
```
