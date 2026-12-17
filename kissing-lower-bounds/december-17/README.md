# Larger kissing configurations in 13 dimensions

**17 December 2026** · [Both sides of the interval](../../kissing-upper-bounds/) · [Cohn table](https://cohn.mit.edu/kissing-numbers/)

The table below uses the same 17 December comparison throughout. The files in each directory describe one construction or several alternatives. All counts are lower bounds. A larger arrangement could still exist.

| Dimension | Table | Points | Gain |
| ---: | ---: | ---: | ---: |
| [30](30/) | 249,336 | 249,516 | +180 |
| [31](31/) | 251,942 | 252,010 | +68 |
| [32](32/) | 352,992 | 353,024 | +32 |
| [33](33-38/) | 374,784 | 375,484 | +700 |
| [34](33-38/) | 403,752 | 403,960 | +208 |
| [35](33-38/) | 456,160 | 456,236 | +76 |
| [36](33-38/) | 526,424 | 536,664 | +10,240 |
| [37](33-38/) | 561,316 | 593,504 | +32,188 |
| [38](33-38/) | 662,556 | 681,864 | +19,308 |
| [41](41/) | 1,460,066 | 1,460,070 | +4 |
| [43](43/) | 2,921,434 | 2,921,612 | +178 |
| [44](44/) | 4,940,961 | 4,940,964 | +3 |
| [45](45/) | 7,655,954 | 7,656,005 | +51 |

## What the files establish

Each directory has a SHA-256 manifest. A checksum verifies the file bytes. It does not establish the geometry. Check the individual notes for coordinates, scale factors, parent data and arithmetic assumptions.

* **30** includes all integer coordinates, the exchange from the parent and an audit of 31,128,992,370 unordered pairs. The squared norms must be 128 and every off-diagonal dot product at most 64.
* **31** includes the parent and an exchange. The GNU Awk script checks the 45,849,167 pairs affected by the additions. This step assumes the retained parent is valid.
* **32–38** include GNU Awk checkers for the compact signed constructions. Dimension 32 includes three alternatives and the prior count as a control.
* **41, 43 and 44** include data and arithmetic checks using GNU Awk with GMP and MPFR. Read the local notes for the exact scope, including the family maxima or lattice assumptions taken as inputs.
* **45** includes the witness, a direct verification transcript and four rejected corruptions. The full direct checker is outside this release.

The archived direct commands using Calistra executables document how the receipts were produced. Those executables are not part of the public package. The AWK checks run separately.

## Attribution

Parent configurations and data from [Alexey Kravatskiy’s KissingNumbers](https://github.com/alexlegeartis/KissingNumbers) retain their [MIT license](LICENSE-Kravatskiy.txt). The individual notes cite the relevant constructions, including [H. Park’s sign families](https://doi.org/10.5281/zenodo.25262138).
