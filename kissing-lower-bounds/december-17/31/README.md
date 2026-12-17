# A kissing configuration of 252010 points in dimension 31

Start with the [Kravatskiy parent](https://github.com/alexlegeartis/KissingNumbers/tree/503be7909b8fbc948c4c4d1db8b5f3afd015ee9c/verifications/improved/dim28-31-quaternary-frames/).
The [Cohn table](https://cohn.mit.edu/kissing-numbers/) checked on 16 December
2026 has 251942. Delete 114 regular rows listed as DEL_EQ or DEL_TL and
append the 182 ADD_PT rows from exchange.txt. Retain all 1792 extra rows.
The improvement is 68. This establishes feasibility. The optimum remains open.

The parent arrays store signed bytes. In points.npy and the text rows
multiply the last coordinate by sqrt(2). In extra.npy multiply the last
coordinate by 2 and the preceding six by sqrt(2). All squared norms
are 128 before normalization. Divide by sqrt(128) for unit vectors.
Within either array products are integers. A mixed product is
a + b sqrt(2), where a is the sum over the first 24 coordinates and
b is the sum over the last seven with weight two on the last.
Compare 64-a to b sqrt(2) by checking signs before squaring.

Verify the package with sha256sum -c SHA256SUMS. To independently
check all 45849167 pairs touching at least one addition, run

    unzip -p coordinates31.npz points.npy >points.npy
    unzip -p coordinates31.npz extra.npy >extra.npy
    LC_ALL=C gawk -f verify.awk exchange.txt points.npy extra.npy

That check assumes validity of the retained parent rows. For all 31754394045
unordered pairs use the native Calistra verifier from this work.

    cnc-leech-universal-sat --dim 31 --quad31 --dir coordinates31.npz --apply-rec exchange.txt --threads 12 --waves 0

The two corresponding receipts are changed-pairs.log and complete-replay.log.
