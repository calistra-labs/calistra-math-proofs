# Kissing numbers in dimensions 5–48

**17 December 2026** · [Comparison data](december-17/bounds.tsv) · [Constructions](../kissing-lower-bounds/december-17/) · [Open cases](low-dimensions/)

We compared 42 unresolved dimensions with [Henry Cohn’s table](https://cohn.mit.edu/kissing-numbers/) on 17 December at 11:56 UTC. Dimensions 8 and 24 are solved and omitted. A construction puts a floor on the answer. An upper certificate gives a ceiling. An exact solution requires both to agree.

* **41 upper certificates** improve 32 of the table’s upper bounds and match nine. We have no new unrestricted upper bound for dimension 5.
* **30 upper improvements** remain against the better of the table and [Qiyuan Gu’s results](https://doi.org/10.5281/zenodo.25225801) in our comparison. Gu gives 865 for dimension 11 and 1,347 for dimension 12. Our certificates there give 866 and 1,352.
* **13 constructions** exceed the table’s lower bounds. In dimension 37 the gain is 32,188 spheres. In dimension 45, adding 51 gives 7,656,005.
* **All 42 intervals remain open.** These comparisons are dated. They do not imply adoption by the table or priority over every other result.

## Reproduce the upper bounds

Run these from the repository root. Use a POSIX shell, a C11 compiler with IEEE binary64 arithmetic and standard Unix tools. Keep strict floating-point behavior.

```sh
sha256sum -c SHA256SUMS
sh kissing-upper-bounds/verify-moments.sh
sh kissing-upper-bounds/verify-low.sh
sh verify_wave5.sh
```

1. [Three-point certificates](december-17/derivation.md) cover 35 dimensions from 13 through 48, excluding 24. The [parameter file](december-17/parameters.tsv) selects the original certificate, retained floor, moment probe and signed corrections. The verifier checks the stated integer and repeats the calculation with the next smaller integer, which must fail at the final comparison. This tests what those inputs certify. A different certificate could be stronger. See [margins](december-17/margins.tsv) and [checker source](low-dimensions/src/tools/math-discovery/packing/bv3_c11_verifier.c).
2. [Small dimensions](low-dimensions/) contain separate **restricted** obstructions at 43, 73 and 127 points. The order calculation deliberately returns 3 with 34 survivors.
3. [Wave 5](wave5/) supplies the six **unrestricted** upper bounds for dimensions 6, 7, 9, 10, 11 and 12. The [Wave 5 script](../verify_wave5.sh) uses the release assets. Run it with network access for the initial download. Its original comparison is dated 12 December.

## Comparison by dimension

A dash means this release supplies no value in that column. The reduction is the table upper bound minus our certificate. The Gu column contains the additional comparison values used here.

| Dimension | Cohn lower | Construction | Gain | Cohn upper | Certificate | Reduction | Gu |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 40 | — | — | 43 | — | — | — |
| 6 | 72 | — | — | 76 | 75 | 1 | — |
| 7 | 126 | — | — | 132 | 130 | 2 | — |
| 9 | 306 | — | — | 363 | 361 | 2 | — |
| 10 | 510 | — | — | 552 | 550 | 2 | — |
| 11 | 604 | — | — | 867 | 866 | 1 | 865 |
| 12 | 841 | — | — | 1,354 | 1,352 | 2 | 1,347 |
| 13 | 1,154 | — | — | 2,062 | 2,062 | 0 | — |
| 14 | 1,932 | — | — | 3,172 | 3,172 | 0 | — |
| 15 | 2,564 | — | — | 4,851 | 4,851 | 0 | — |
| 16 | 4,320 | — | — | 7,312 | 7,312 | 0 | — |
| 17 | 5,730 | — | — | 10,951 | 10,951 | 0 | — |
| 18 | 8,358 | — | — | 16,368 | 16,368 | 0 | 16,368 |
| 19 | 12,460 | — | — | 24,366 | 24,366 | 0 | 24,366 |
| 20 | 19,448 | — | — | 36,128 | 36,128 | 0 | — |
| 21 | 31,560 | — | — | 53,423 | 53,422 | 1 | — |
| 22 | 49,896 | — | — | 80,638 | 80,634 | 4 | — |
| 23 | 93,150 | — | — | 122,084 | 122,084 | 0 | 122,084 |
| 25 | 197,595 | — | — | 264,296 | 264,281 | 15 | — |
| 26 | 201,236 | — | — | 366,121 | 366,102 | 19 | — |
| 27 | 210,108 | — | — | 519,809 | 519,758 | 51 | — |
| 28 | 225,072 | — | — | 749,409 | 749,121 | 288 | — |
| 29 | 232,515 | — | — | 1,073,065 | 1,072,949 | 116 | — |
| 30 | 249,336 | [249,516](../kissing-lower-bounds/december-17/30/) | 180 | 1,535,145 | 1,534,672 | 473 | — |
| 31 | 251,942 | [252,010](../kissing-lower-bounds/december-17/31/) | 68 | 2,211,182 | 2,209,208 | 1,974 | — |
| 32 | 352,992 | [353,024](../kissing-lower-bounds/december-17/32/) | 32 | 3,157,062 | 3,156,581 | 481 | — |
| 33 | 374,784 | [375,484](../kissing-lower-bounds/december-17/33-38/) | 700 | 4,488,275 | 4,486,401 | 1,874 | — |
| 34 | 403,752 | [403,960](../kissing-lower-bounds/december-17/33-38/) | 208 | 6,415,039 | 6,408,358 | 6,681 | — |
| 35 | 456,160 | [456,236](../kissing-lower-bounds/december-17/33-38/) | 76 | 9,129,495 | 9,110,559 | 18,936 | — |
| 36 | 526,424 | [536,664](../kissing-lower-bounds/december-17/33-38/) | 10,240 | 12,987,549 | 12,914,734 | 72,815 | — |
| 37 | 561,316 | [593,504](../kissing-lower-bounds/december-17/33-38/) | 32,188 | 18,346,983 | 18,332,877 | 14,106 | — |
| 38 | 662,556 | [681,864](../kissing-lower-bounds/december-17/33-38/) | 19,308 | 26,346,940 | 26,061,649 | 285,291 | — |
| 39 | 834,464 | — | — | 37,486,355 | 37,262,308 | 224,047 | — |
| 40 | 1,205,680 | — | — | 53,564,135 | 53,163,832 | 400,303 | — |
| 41 | 1,460,066 | [1,460,070](../kissing-lower-bounds/december-17/41/) | 4 | 76,092,464 | 75,693,698 | 398,766 | — |
| 42 | 1,991,475 | — | — | 106,531,936 | 106,456,831 | 75,105 | 106,531,936 |
| 43 | 2,921,434 | [2,921,612](../kissing-lower-bounds/december-17/43/) | 178 | 153,703,238 | 152,809,387 | 893,851 | — |
| 44 | 4,940,961 | [4,940,964](../kissing-lower-bounds/december-17/44/) | 3 | 219,273,067 | 213,523,086 | 5,749,981 | — |
| 45 | 7,655,954 | [7,656,005](../kissing-lower-bounds/december-17/45/) | 51 | 313,338,129 | 305,760,626 | 7,577,503 | — |
| 46 | 13,387,797 | — | — | 432,000,814 | 431,453,713 | 547,101 | — |
| 47 | 23,766,960 | — | — | 600,426,299 | 600,268,411 | 157,888 | — |
| 48 | 52,416,000 | — | — | 847,279,348 | 846,960,383 | 318,965 | — |
