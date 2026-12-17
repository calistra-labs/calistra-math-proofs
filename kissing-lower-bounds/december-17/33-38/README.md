# Signed octad lower bounds

Each file named a_N specifies a construction in N dimensions. Dimensions 33 to 35 use
H. Park's sign families from [the paper and data](https://doi.org/10.5281/zenodo.25262138)
in the printed coordinate order. All indices start at zero. This archive
changes the octads and star families. Park attributes the underlying
weight-eight codes in dimensions 33, 34, 35 and 37 to Qihong Lin.
The weight-eight inputs for 37D and 38D are from [Brouwer's table](https://aeb.win.tue.nl/codes/Andw.html).
The 36D search starts from Park's 36D octads. All six constructions
use Gu's decomposition into binary blocks as defined in Park's paper.

In 36D through 38D we replace the tail families. Keep the 131,072 sign
vectors of D on the first 32 positions. Read every row below as in
Park's Table 5. On the 24 coordinates outside omitted block i take
the signs given by D_i plus h in binary. A set bit means minus one.
Append 2 at a and 2 or minus 2 at b for the first or second shift,
respectively. Set all other coordinates to zero. Include negatives.
Each row supplies 16,384 points. The checker regenerates the codes
from the three byte generators and the four translation words.

| n | i | a | b | h plus | h minus |
|---|---|---|---|---|---|
| 36,37 | 0 | 32 | 33 | 00030600 | 00031d00 |
| 36,37 | 0 | 34 | 35 | 00032800 | 00033300 |
| 36,37 | 1 | 32 | 34 | 00090003 | 00090018 |
| 36,37 | 1 | 33 | 35 | 0009002d | 00090036 |
| 36,37 | 2 | 32 | 35 | 00000509 | 00000512 |
| 36 | 2 | 33 | 34 | 00000527 | 0000053c |
| 37 | 2 | 33 | 36 | 00000527 | 0000053c |
| 37 | 3 | 32 | 36 | 00000a05 | 00000a1e |
| 37 | 3 | 33 | 34 | 00000a2b | 00000a30 |
| 38 | 0 | 32 | 37 | 00030600 | 00031d00 |
| 38 | 0 | 33 | 36 | 00032800 | 00033300 |
| 38 | 0 | 34 | 35 | 00034b00 | 00035000 |
| 38 | 1 | 33 | 37 | 00060003 | 00060018 |
| 38 | 1 | 34 | 32 | 0006002d | 00060036 |
| 38 | 1 | 35 | 36 | 0006004e | 00060055 |
| 38 | 2 | 34 | 37 | 00000509 | 00000512 |
| 38 | 2 | 35 | 33 | 00000527 | 0000053c |
| 38 | 2 | 36 | 32 | 00000544 | 0000055f |
| 38 | 3 | 35 | 37 | 00000903 | 00000918 |
| 38 | 3 | 36 | 34 | 0000092d | 00000936 |
| 38 | 3 | 32 | 33 | 0000094e | 00000955 |
No priority, publication or global optimality is asserted.

A line with one hexadecimal mask gives all 128 signings of the eight
entries of magnitude two with even sign parity. A line beginning with H in dimension 33 specifies the same construction on its hexadecimal mask with opposite signs on positions zero and 32. This leaves 64 signings. Those positions cancel against the fixed tail and contribute at most twice the square root of two against the split family. A line with five integers
gives both signs of a centre of magnitude four, followed by four leaves
of magnitude two with even sign parity. On every unordered pair of axes
not used for a centre and one of its leaves, include all four signings of
the root with magnitude four on each axis. Every point has norm squared
32. The required inner product bound is 16.

Two octads have at most four common positions. A sign change within one
octad or in the leaves of one star changes at least two entries. Within a
star a change of centre sign alone reduces the product by 32. For the
other comparisons use the sum of absolute products. A retained root
meets at most one of a centre and a leaf of the same star. In 33D splitting
axis zero between zero and 32 is an isometry, and its two contributions
against the fixed part of the second family cancel. For the signed layer
against sparse rows rounding both split magnitudes up to one is safe.

From this directory run `sha256sum -c SHA256SUMS`, then
`gawk -f verify.awk a_*`. The check regenerates the dense families and
enumerates the binary differences on each common set of sign positions.
When reversing an entire vector both the signs and its fixed coordinates
change. On each common support of size m the extremal products follow
from m minus twice the extreme Hamming weights plus the fixed product.
The checker also visits all five-subsets of each octad, checks all
interfaces, star pairs and root counts. Witnesses, timing logs and the separate arithmetic replay are recorded by digest.

The comparison uses [Henry Cohn's table](https://cohn.mit.edu/kissing-numbers/)
on December 16, 2026. The results are constructive lower bounds.

