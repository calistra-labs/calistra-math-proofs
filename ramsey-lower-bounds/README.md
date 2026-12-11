# Explicit lower bounds for 22 classical Ramsey numbers

**Chance Kremer · Version 1.1 · 11 December 2026**

The paper gives eleven two-color and eleven three-color Ramsey lower bounds. Four are explicit colorings. The 206-vertex coloring establishes **R(4,4,6) ≥ 207**, the 402-vertex graph establishes **R(6,15) ≥ 403**, and two seven-layer colorings establish **R(3,7,7) ≥ 708** and **R(3,9,9) ≥ 1,968**. Eighteen more bounds follow from a one-color split with a Paley fiber (exhaustive over primes q ≡ 1 mod 4 through q = 1401). Four additional corollaries include R(8,8,8) ≥ 6,772. [Read the preprint](Ramsey-22-preprint.pdf) · [Table of all 22 bounds](supplement/bounds.tsv)

Each table row gives the witness size, lower bound, strongest earlier comparison found by 11 December 2026, and certificate. The supplement documents the prior constructions considered. Two project verifiers (sharing the same factorized branch-and-bound algorithm, supplemented by an independent zero-pruning exact enumeration for all Paley fibers with q ≤ 389) checked all 22 certificates. Independent review of the mathematics and of record priority is pending. [Comparison sources and derivations](supplement/comparisons/README.md) · [Verification results](supplement/verification/independent-runs.tsv)

## Reproduce the bounds

Download the supplement ZIP from the versioned release or open the `supplement` directory in this repository. From the root of the extracted supplement, verify the file hashes and run the checker.

```text
sha256sum -c SHA256SUMS
cc -std=c11 -O3 -DRAMSEY_ARCHIVE_CHECKSUMS verification/verify_ramsey_standalone.c -o verify22
./verify22 --batch-list certificates/files.txt --tamper-test
```

A complete run reports `[ISO-C11-BATCH] pass=22/22 fail=0`. Readers can start with R(4,4,6) using the short C++ checker and the supplied graph6 coloring. Fourteen witnesses also have standard graph6 files. The other eight three-color witnesses have compact certificates that specify every edge. [Verification instructions](supplement/README.md) · [Witnesses and file paths](supplement/review-index.tsv)

## Citation and reuse

Cite Chance Kremer, *Explicit lower bounds for 22 classical Ramsey numbers*, version 1.1 (2026). Zenodo reserved **10.5281/zenodo.25099774** for this version. The DOI resolves upon publication of the Zenodo record. [Zenodo DOI](https://doi.org/10.5281/zenodo.25099774) · [Version 1.1 release and checksums](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/ramsey-lower-bounds-22-v1.1)

The manuscript and original certificate data use CC BY 4.0. The verifier code uses the repository's MIT License. The supplement credits the earlier graphs used in the constructions. [License and attribution](LICENSE.txt) · [Outer graph credits](supplement/comparisons/outer-graphs.tsv)
