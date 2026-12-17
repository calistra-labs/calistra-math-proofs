# Third-Party Notices & Mathematical Baseline Citations

The Ramsey manuscript and original certificate data use CC BY 4.0. Its verification
software uses the Calistra Labs MIT License. [Ramsey license and source credits](ramsey-lower-bounds/LICENSE.txt)

For the other proof packs, the certificates, standalone verifiers, LaTeX manuscripts,
and audit documentation in this repository are released under the [MIT License](LICENSE).
The following published mathematical benchmarks and references establish the external
baselines cited in `README.md`, `AUDIT_SUMMARY.md`, and `paper/`.

1. **Kissing-Number Upper-Bound Baselines (`kissing-upper-bounds/`)**
   - Henry Cohn, *Table of Kissing Numbers*, MIT (`https://cohn.mit.edu/kissing-numbers/`),
     tabulating the best known lower and upper bounds on $\tau(d)$ (referenced as
     of December 6, 2026: $\tau(12) \le 1354$, $\tau(13) \le 2063$, $\tau(14) \le 3173$,
     $\tau(15) \le 4853$, $\tau(16) \le 7319$, $\tau(17) \le 10974$, $\tau(18) \le 16406$).
   - J.-F. Cai, Y. Jiang, J. Luo and W.-H. Yu provide earlier certificates for dimensions 12 and 14. [Certificate archive](https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/tree/521f79881183fc4852e0b096de0bebd6321d596d)
   - K. Hashimoto provides earlier certificates for dimensions 13 and 17. [Zenodo record](https://doi.org/10.5281/zenodo.24815979)
   - C. Bachoc and F. Vallentin, *New upper bounds for kissing numbers from semidefinite
     programming*, J. Amer. Math. Soc. **21** (2008), 909–924 (`arXiv:math/0608426`).
   - H. D. Mittelmann and F. Vallentin, *High-accuracy semidefinite programming bounds
     for kissing numbers*, Experiment. Math. **19** (2010), 175–179.
   - M. Machado and F. M. de Oliveira Filho, *Improving the semidefinite programming
     bound for the kissing number by exploiting polynomial symmetry*, Experiment. Math.
     **27** (2018), 362–369.

2. **Inviscid 1D gCLM Self-Similar Blowup Literature (`inviscid-gclm-blowup/`)**
   - P. M. Lushnikov, D. A. Silantyev, and M. Siegel, *Collapse versus blow-up and
     global existence in the generalized Constantin–Lax–Majda equation*, J. Nonlinear
     Sci. **31** (2021), Article 82 (`arXiv:2010.01201`), which numerically identified
     the focusing-to-expanding transition near $a_c \approx 0.6890665$.
   - T. Huang, Z. Qin, Y. Wang, and D. Wei, *Self-similar blowup for the generalized
     Constantin–Lax–Majda equation* (2024), establishing non-constructive existence
     of interiorly smooth self-similar profiles for $a \le 1$.

## Kissing numbers · 17 December 2026

The six-pair coefficient data incorporate a modified version of certificate A from Uchral Nyam-Osor, [A kissing configuration in dimension five with at least 43 points has at most five antipodal pairs, v3.5](https://doi.org/10.5281/zenodo.24298324). The embedded integer adaptation remains under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the [changes and rounding](kissing-upper-bounds/low-dimensions/notes/D5SixPairs.md).

The [December 17 lower bounds](kissing-lower-bounds/december-17/) use parent data from [Alexey Kravatskiy](https://github.com/alexlegeartis/KissingNumbers) under the [included MIT license](kissing-lower-bounds/december-17/LICENSE-Kravatskiy.txt). Other mathematical sources are cited in the construction notes. Comparison figures come from [Henry Cohn’s table](https://cohn.mit.edu/kissing-numbers/) and [Qiyuan Gu](https://doi.org/10.5281/zenodo.25225801).
