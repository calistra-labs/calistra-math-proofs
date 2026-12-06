# arXiv Submission Packages

Two self-contained single-file LaTeX manuscripts (zero external `.sty` or `.bib`
dependencies; standard `article`, `fontenc`, `geometry`, `amsmath`, `amssymb`,
`amsthm`, `booktabs`, `array`, `hyperref` packages only):

1. **`calistra-kissing-upper-bounds-7d.tex`** — 7-dimension Euclidean kissing-number
   upper-bound improvements ($d = 12 \dots 18$, combined $-32$ over Henry Cohn's MIT table).
   - Recommended arXiv categories: primary `math.MG` (Metric Geometry); cross-list `math.OC`, `math.CO`.
2. **`calistra-inviscid-gclm-ac.tex`** — 12-digit rigorous IVT enclosure of the
   inviscid 1D gCLM focusing-to-expanding transition $a_c \in (0.689066533700, 0.689066533702)$
   and 492-patch continuous branch on $[0.58, 0.70]$.
   - Recommended arXiv categories: primary `math.AP` (Analysis of PDEs); cross-list `math.NA`.

## Compiling to PDF

```sh
pdflatex calistra-kissing-upper-bounds-7d.tex
pdflatex calistra-kissing-upper-bounds-7d.tex
pdflatex calistra-inviscid-gclm-ac.tex
pdflatex calistra-inviscid-gclm-ac.tex
```
