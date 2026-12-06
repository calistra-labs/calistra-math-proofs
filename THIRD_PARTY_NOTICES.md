# Third-Party Notices & Mathematical Baseline Citations

All certificates, independent strict ISO C11 verifiers, LaTeX manuscripts, and
audit documentation in this repository are released under the MIT License
(see `LICENSE`). This repository contains no third-party code or datasets; the
following published mathematical benchmarks and references establish the external
baselines cited in `README.md`, `AUDIT_SUMMARY.md`, and `paper/`:

1. **Kissing-Number Upper-Bound Baselines (`kissing-upper-bounds/`)**
   - Henry Cohn, *Table of Kissing Numbers*, MIT (`https://cohn.mit.edu/kissing-numbers/`),
     tabulating the best known lower and upper bounds on $\tau(d)$ (referenced as
     of December 6, 2026: $\tau(12) \le 1355$, $\tau(13) \le 2064$, $\tau(14) \le 3174$,
     $\tau(15) \le 4853$, $\tau(16) \le 7319$, $\tau(17) \le 10978$, $\tau(18) \le 16406$).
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
