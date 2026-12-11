# Explicit lower bounds for 22 classical Ramsey numbers

This supplement accompanies version 1.1 of the five-page manuscript dated 11 December 2026. The PDF is deposited alongside this supplement. Its self-contained LaTeX source is at the top level of this archive. All 22 primary bounds are in the main text. The four consequences of the seven-layer construction are additional to that count.

## Check a single result

A quick first check is the 206-vertex coloring for R(4,4,6). From the extracted directory, on a system with a standard C++20 compiler, run

```
c++ -std=c++20 -O2 verification/verify.cpp -o verify446
./verify446 --self-test
./verify446 --upper 206 < formats/n206.edges
./verify446 --graph6 < formats/n206.g6list
```

Both input formats give the three lines in `verification/expected446.txt`. The largest cliques in colors 0, 1 and 2 have sizes 3, 3 and 5, respectively. The ASCII edge list is the upper triangle in the order (0,1), (0,2), ..., (204,205). The graph6 file is one line with three comma-separated strings in the same color order. It can also be read by the Ramsey Graph Repository. The predecessor is the repository's normalized 203-vertex encoding credited to Julien Courties. Its downloaded graph6 line has SHA-256 `b4742b4ada8869ce436d0d39593e33e60045c158f33eb803e2b53a8f439dafbd`. [Public coloring and conventions](https://www.ramseygraphs.org/coloring/4-4-6-203-1)

## Check all 22 certificates

```
sha256sum -c SHA256SUMS
cc -std=c11 -O3 -DRAMSEY_ARCHIVE_CHECKSUMS verification/verify_ramsey_standalone.c -o verify22
./verify22 --batch-list certificates/files.txt --tamper-test
```

The last line of a successful full run is `[ISO-C11-BATCH] pass=22/22 fail=0`. The checker also accepts an individual JSON file, for example `./verify22 certificates/R-6-15.json --tamper-test`. For the explicit witnesses it searches the supplied edge data. For the other 18 it validates the base and fiber sizes, checks the color bounds of the base, and checks both new clique cutoffs using the fiber graph and the maximum number of outer vertices allowed in a clique. Some searches visit over a billion recursive nodes. The archive build uses the file checksums in the manifest. The clique checks are the same as those in the native C11 version.

`bounds.tsv` gives the tuple, number of vertices, lower bound, public comparison, encoding, verification digest and path for each primary result. For explicit colorings the verification digest covers the upper-triangle digits without a newline. For factorized inputs it covers the original compact JSON record stripped of trailing whitespace. `SHA256SUMS` covers the full files as delivered. The full-file and verification digests can therefore differ.

In a single-layer factorized record the base is monochromatic if `base_type` is `complete`. Otherwise `base_ut` gives the upper-triangle colors on `base_n` vertices. The entry in `flips` gives the split color `sp`, fiber order `q`, the upper bound `a_ub` and its binary upper triangle `g_ut`. The output preserves the relative order of the unsplit colors, renumbers them consecutively starting at zero, then appends the paper's two colors u and v, in that order. Give the product vertex (i,x) number i*q+x. The diagonals of the fiber adjacency matrices are zero. Apply Section 5 to reconstruct any individual edge.

`verification/independent-runs.tsv` contains one native SHA-256 ISO C11 result and one native C++20 result per certificate in this release. Each line includes the tuple, bound, digest, batch identifier, and corresponding verifier output. `verification/replay-cpp.txt` and `verification/replay-c11.txt` give the full replay logs for all 22 `certificates/R-*.json` files. The C11 and C++20 project checkers share the same factorized branch-and-bound algorithm; an independent zero-pruning exact enumeration additionally cross-checked all Paley fibers with q <= 389. The deliberate tamper cases exercise a forbidden-clique check. All these runs took place within the project.

The C++20 replay checked all 22 certificates in one batch run. The single-threaded archive-mode C11 replay checked all 22 `certificates/R-*.json` files across parallel worker processes and assembled one native output line per certificate in `certificates/files.txt` order.

## Rebuild both seven-layer graphs directly from the rule

```
c++ -std=c++20 -O2 verification/seven_layer_cliques.cpp -o layer
./layer 101
./layer 281
```

Expected outputs are in `verification/standalone-101.tsv` and `standalone-281.tsv`. Each reports three forbidden cliques absent and three cliques of one smaller size present. The `layer101.tsv` and `layer281.tsv` files give the full-edge comparisons, degree counts and numerical lifts. The four corollaries in Section 3 then follow from the cited lemma.

## Comparison data

The numerical priority review is dated 11 December 2026. See `comparisons/README.md` for its construction rules, sources and limits. All dates and priority comparisons refer to that review. A stronger predecessor would change the relevant priority statement while the finite lower-bound certificate would remain usable.

## Compact definitions of the remaining field graphs

The source `verification/finite_field_edges.cpp` regenerates the (6,15) upper triangle directly from the 21 four-symbol entries in Section 4. It also generates the labeled quadratic-residue or nonresidue upper triangle of any fiber in Table 1. The program writes just the edge digits, in row order, without a newline.

```
c++ -std=c++20 -O2 verification/finite_field_edges.cpp -o fieldedges
./fieldedges six "$(cat verification/blocks-67.txt)" > six.edges
jq -j '.upper_tri' certificates/R-6-15.json > archived-six.edges
cmp six.edges archived-six.edges
./fieldedges square 829 > fiber.edges
jq -j '.flips[0].g_ut' certificates/R-16-20.json > archived-fiber.edges
cmp fiber.edges archived-fiber.edges
```

`verification/field-rules.tsv` identifies the exact variant and digest for each row tested. In the six-block graph, the class index of a nonzero difference is the exponent of the generator 2 modulo 3. In a Paley fiber any nonsquare field multiplier interchanges the square and nonsquare encodings. These relabelings preserve equality of field coordinates on different fibers as required by the split rule.

`comparisons/outer-graphs.tsv` gives the original graph and contributor credited by the Ramsey Graph Repository for all eight uses of a nontrivial outer graph. The upper triangle of every downloaded adjacency matrix matches the certificate's `base_ut` in its given labeling. For example, the 356-vertex coloring used twice is due to E. Kuznetsov. The 240-vertex coloring is due to Craig Beisel. The new sizes tabulated in the paper refer to the full product graphs. [Ramsey Graph Repository](https://www.ramseygraphs.org/numbers)

## Standard graph files for review

The 14 files in `formats/repository/` use Brendan McKay's graph6 convention. Each of the three explicit multicolour witnesses is one line with one comma-separated string per color. The 402-vertex witness and the ten monochromatic-base products are ordinary two-color graph6, with color 0 as edges and color 1 as nonedges. Use `xz -dk` to decompress the ten files ending in `.g6.xz`. Every decoded edge of the four explicit files was compared with the original certificate. For each of the ten product graphs, the expanded bit stream was compared with the labeled finite-field rule in the manuscript using the recorded square/nonsquare choice. `formats/repository/graph-file-checks.tsv` lists the SHA-256 digests of stored and uncompressed files. [Graph6 specification](https://users.cecs.anu.edu.au/~bdm/data/formats.txt)

The eight other three-color certificates are in compact, lossless form. Section 5 gives their edge rule and vertex numbering. A three-color graph6 line for the 138,484-vertex witness would exceed 4.79 GB. A reviewer can check the compact certificate and proof directly.

`review-index.tsv` gives the claimed bound, comparison and witness paths for every primary result.
