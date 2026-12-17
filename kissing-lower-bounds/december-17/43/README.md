# A 43-dimensional configuration of 2921612 unit vectors

The minimum angle is at least 60 degrees. This gives a lower bound. The comparison value is 2,921,434 in [Cohn's table](https://cohn.mit.edu/kissing-numbers/) captured on 16 December 2026. No public acceptance or optimality is implied.

The parent in inputs/k31 is the 12 December configuration of 2,921,383 points from [KissingNumbers](https://github.com/alexlegeartis/KissingNumbers/tree/main/verifications/improved/dim41-43-affine-sections/). Use configuration_43.npz together with its matching original heads_43.npz. The NPZ inputs fix the integer data. The full replay checks the separations from these data, including the unchanged part of the parent. The input hashes and the previous proof receipt are included for provenance.

The new data is logs/k209c12a1.out. It supplies full family heads, a sparse list of replacements for individual heads indexed from zero, the retained pure indices and new integer rays. The equivalent complete replacement for the original heads file is results/k209c12a1.heads_43.npz. Every new body here is equal to its integral anchor times the scale. Its head numerator in the replacement archive is the integer product of the ray numerator and the ratio between the individual denominator and that scale. The original 3,165 individual bodies in configuration_43.npz come first. No floating coordinates are needed.

From here sha256sum -c SHA256SUMS checks file integrity. To replay on the Calistra farm, stage both original input archives and the witness file on an open CPU worker and pass their staged paths to cnc-p48-d4-hunt with the following options.

    --m40-tilt-hunt configuration_43.npz --m40-heads heads_43.npz --verify-m40-witness k209c12a1.out --threads 23 --tamper-test --recount-m40

The replay in logs/direct.log counted all 119 families, checked every new ray against every reconstructed family member, and rejected the corrupted inputs. The search is numerical. All accepted body representatives have integer residue, norm and distinctness checks. The checker verified that the reduced primal form has minimum 6 and enumerated the nonzero dual vectors through squared norm 30 with an integral lower factor. In a nonzero difference class, evenness and the dual condition fix the norm modulo 18. For a missing short shell, the next possible norm gives a lower bound. In class zero a nonzero difference has squared norm at least 54. Equal bodies are treated separately. Twice each body product equals three times the sum of the two radii minus the squared norm of the difference. Individual-to-family constraints also test whether each short difference can attain the requested family radius. The SELF line accounts for all 420,070 family pairs including mixed pairs. Pure and explicit pairs are checked directly. The run separately recomputed body-product maxima when the new cutoff would weaken a residue-rounded parent guarantee.

The second arithmetic implementation used GNU Awk with GMP and MPFR on the farm. It uses the body-product maxima from the direct enumeration and the old cutoffs for unchanged constraints. It does not separately prove the lattice minimum. It also checks all individual pairs from scratch. The input is formed by concatenating results/k209c12a1.readback and results/k209c12a1v.maxima in that order. Run the following command from this directory.

    cat results/k209c12a1.readback results/k209c12a1v.maxima | LC_ALL=C gawk -M -v PREC=512 -v Z=100000000 -v full=1 -f replay/g209cross.awk

The recorded output follows.

dimension 43 points 2921612 families moved 74 individuals moved 1319 new 229
pure comparisons 30572 family cutoffs 420070 residue adjustments 25240 direct extrema 1689 products 197162955
new vs family 27251 with direct refinement 1960
explicit pairs 6839451
PASS
