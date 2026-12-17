# A kissing configuration in dimension 44 with 4,940,964 points

This lower bound improves the 4,940,961 on [Cohn's table](https://cohn.mit.edu/kissing-numbers/) by 3. Comparison on 16 December 2026. No proof of optimality or change to the published table is claimed.

## Construction

Use [Kravatskiy's P48m data](https://github.com/alexlegeartis/KissingNumbers/tree/503be7909b8fbc948c4c4d1db8b5f3afd015ee9c/verifications/improved/dim44-d4-section). The two NPZ files here are unchanged except for their names. The lattice has Gram matrix G and minimum squared norm six. Its four scaled D4 normals are the rows of N. We use the source verification of this minimum and its affine population identities.

Retain the original seventeen projected families. Each F row specifies a label of four integers, a radius parameter r, and a zero head. Write K = N G Nᵀ and X = {x − v K⁻¹ N with v = x G Nᵀ and x integral}. Select the points of X with v adj(K) equal to that label modulo 324 and squared norm r/12. Normalize them. Append the 3 rows marked AMBIENT from ambient.txt, normalizing each with G. Their coordinates are integral in the supplied ambient basis. Each belongs to the 44-dimensional real orthogonal complement. There is no unit-length rounding step.

## Checks

For each family pair the difference of two bodies lifts to a lattice vector by adding a shortest normal representative. Such a representative has squared length at most 3, so its four inner products with the normals are integers of absolute value at most 4. Enumerating that box suffices. If the minimum normal squared length multiplied by twelve is q, the projected difference has squared length at least (72−q)/12. Thus it suffices to check r+s−72+q ≤ √(rs). Within one family a nonzero difference lies in the lattice. All seventeen squared radii are at most six. The checker counts 136 cross-family comparisons and reports whether any empty short bins were needed.

The shell search retained each body's 44 coordinates multiplied by 324 in the kernel basis B in frame.txt. Its squared norm in that basis is 8748r. A T row in rows.txt gives four label entries, the anchor radius parameter, the 44 anchor coordinates, 44 coordinates z for a new ray and a final zero. The ambient vector equals zB. Write M = B G Bᵀ. For every ray and family the direct check takes the largest nonnegative product h of zM with the scaled bodies, or zero if all products are negative. The required inequality is 4h² ≤ 8748r z M zᵀ. Two new rays use twice their signed product and the product of their squared norms. Negative products always pass.

The direct replay in direct.log read all 14,822,883 new-to-existing products. It also checked 3 new-to-new pairs. Each H row in rows.txt gives the zero-based ray and class numbers, r, the population and h. The new points are checked against all of each family, independent of the search's contact selection.

## Reproduction

From this directory run

    sha256sum -c SHA256SUMS
    LC_ALL=C gawk -M -v PREC=512 -f verify.awk source.txt frame.txt rows.txt

This standalone cross-check uses the recorded maxima. It checks the two Gram determinants and positivity, the normal subspace, the 1,656 supplied section points and four calibration counts, class lengths, family populations, the 136 cross-family tests, anchor residues, ray norms, every maximum inequality and every new pair. Its output must match ambient.txt. To regenerate the maxima on a Calistra worker, build the native cnc-p48-d4-hunt target with the 44D checker and run

    cnc-p48-d4-hunt --fam-dir 44families.npz --sec-npz 44ambient.npz --verify-d44-witness witness.json --threads 24

The full source rows have tags G, N, C, P, L, R, U, S. These correspond respectively to gram, normals, calibrations, affine_counts, labels, radii, populations, section_points from the two archives. Rows follow the archive order. The R fields use the original unit of 1/324.

