# 249,516 kissing points in dimension 30

This integer configuration proves a lower bound. The [comparison table](https://cohn.mit.edu/kissing-numbers/) listed 249,336 when checked on December 16, 2026 at 22:05 UTC. The gain is 180. No assertion of optimality or public acceptance is made.

The file points.npy is the entire set, with shape (249516, 30) and signed little-endian 16-bit entries. Every squared norm equals 128. Every off-diagonal inner product is at most 64. Dividing by the square root of 128 gives unit vectors with angular separation at least 60 degrees. Use at least 32-bit accumulation. The two replays test all 31,128,992,370 unordered pairs, including pairs of retained points.

The parent is the [Kravatskiy 30D frame exchange](https://github.com/alexlegeartis/KissingNumbers/tree/503be7909b8fbc948c4c4d1db8b5f3afd015ee9c) from verifications/improved/dim29-30-frame-exchanges. In exchange.txt the DEL_EQ and DEL_TL entries are exact rows of the parent to remove. Add the ADD_PT rows. Either replay suffices to check the bound. The first uses only the final coordinates. The second uses only the parent and the exchange. The two checks used different releases of the same solver. Both use the same integer validity test.

    sha256sum -c SHA256SUMS
    CNC_TIMING=1 cnc-leech-universal-sat --dim 30 --dir . --threads 17 --waves 0 --audit
    CNC_TIMING=1 cnc-leech-universal-sat --dim 30 --dir parent.npz --threads 17 --waves 0 --apply-rec exchange.txt

The first search moves a 256-point group of midpoint lifts, then assigns antipodal pairs of tail directions to whole 32-point frames. It reaches 249,404. The next search takes 20 improving moves in a union of reflected copies and reaches 249,432. Two further searches gain 31 and 45 points. One batched search from 249,432 recovers the same 249,508 points in a different order. An exchange that allows 16 displaced points per search branch replaces 30 points with 34 and reaches 249,512. The same moves are found with the optional pure family disabled. Reflected proposals then add four more by exchanging 20 for 24. Checking both runs against the 249,508 points gives the same net exchange of 50 for 58. Across all steps the net exchange is 2,846 for 3,026 against the original 249,336. The search logs give the frame assignment and local exchanges. The integer checks depend only on the resulting points.
