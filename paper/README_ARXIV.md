# arXiv manuscript drafts

| Source | Scope | Suggested primary category |
|---|---|---|
| `calistra-kissing-upper-bounds-7d.tex` | Seven certified bounds. Four lower the December 6 MIT table by a combined 25 in dimensions 15–18 and three reproduce listed bounds. | math.MG |
| `calistra-inviscid-gclm-ac.tex` | Under weighted-space local well-posedness, the IVT encloses at least one zero in (0.689066533700, 0.689066533702). | math.AP |

Compile each manuscript twice for references.

```sh
for paper in *.tex; do
    pdflatex -halt-on-error "$paper" && pdflatex -halt-on-error "$paper" || exit 1
done
```
