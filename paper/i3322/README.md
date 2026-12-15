# A thousand-place interval for I3322 and a strict step in the NPA hierarchy

**Chance Kremer** · Calistra Labs · 12 December 2026 · Version 1.0

<p align="center">
  <picture>
    <source media="(max-width: 640px)" srcset="https://raw.githubusercontent.com/calistra-labs/calistra-math-proofs/main/paper/i3322/pages/value-narrow.png">
    <img width="100%" src="pages/value.png" alt="The I3322 quantum limit begins 0.250875384513976… The certified interval has width 10⁻¹⁰⁰⁰.">
  </picture>
</p>

**[Read the PDF](I3322-interval-and-NPA-separation.pdf)** &nbsp;·&nbsp; [Verify the proof](#quick-replay) &nbsp;·&nbsp; [Zenodo](https://doi.org/10.5281/zenodo.25138207)

The proof establishes the first **1,000 decimal places** of the largest quantum violation of the I3322 Bell inequality, with the classical bound set to zero.

Adding **24 rows** to the level-five NPA moment matrix closes more than **99.9999999%** of the gap between its upper bound and the quantum limit.

<details>
<summary><strong>See all 1,000 decimal places</strong></summary>

Read left to right in groups of ten. The digits are truncated after the 1,000th place.

<samp>0.2508753845 1397653561 7336610945 9512989013 2197397147 6475582238 3263952753 9999348303 2101992541 6140280741 5497771274 6817252742 1108235535 6895984678 6842164568 5806171274 2747212176 8536923451 6526819638 6511472396 0042521890 7839935340 9293624806 5672059846 8243103257 8028224158 1163782741 1760959554 0944910466 9345173624 7064475574 1237040015 7128689540 9627106555 6414425637 7571907915 7268162624 6918259560 1023698433 6185399618 4199108268 1722431301 0677201246 3799242824 6133310264 4449908485 6856825886 2537206399 4818238500 4021948561 1428516346 9641636253 8480791162 8998896471 9545413864 0840141453 0510142385 7177010128 7645280228 0488413381 7892686443 3211704225 9320983186 5546152498 8248757983 8887124780 9673411871 4388559918 7186090880 5252405874 5088291676 4667862084 9760643339 4021152572 4644550743 2914172038 7633236733 9516494919 7987082499 8595874686 0256055519 5291827199 8959473037 1836373380 1554453836 3446050993 6647303085 6002047015 4886381408 7537891954 3507017937 7572540585 7345927918 4090455889 0175657230 5986760090 4529150339 4878593767 2770588095 2794392410</samp>

[Download both interval endpoints](https://github.com/calistra-labs/calistra-math-proofs/releases/download/i3322-npa-v1/interval.txt)

</details>

<p align="center"><a href="I3322-interval-and-NPA-separation.pdf"><img width="920" src="I3322-page-1.png" alt="Page 1 of 7. Results and comparison with prior work. Open the full PDF."></a></p>

<details>
<summary><strong>Continue reading · Pages 2–7</strong></summary>

<p align="center"><a href="pages/page-2.png"><img width="920" src="pages/page-2.png" alt="Page 2 of 7. From scalar inequalities to Bell bounds. Open at full resolution."></a></p>

<p align="center"><a href="pages/page-3.png"><img width="920" src="pages/page-3.png" alt="Page 3 of 7. A scalar certificate on the whole square. Open at full resolution."></a></p>

<p align="center"><a href="pages/page-4.png"><img width="920" src="pages/page-4.png" alt="Page 4 of 7. Checking the continuum with integer signs. Open at full resolution."></a></p>

<p align="center"><a href="pages/page-5.png"><img width="920" src="pages/page-5.png" alt="Page 5 of 7. A dimension bound for each requested accuracy. Open at full resolution."></a></p>

<p align="center"><a href="pages/page-6.png"><img width="920" src="pages/page-6.png" alt="Page 6 of 7. Why the fifth and sixth levels differ. Open at full resolution."></a></p>

<p align="center"><a href="pages/page-7.png"><img width="920" src="pages/page-7.png" alt="Page 7 of 7. The decimal interval and verification instructions. Open at full resolution."></a></p>

</details>

[Proof archive](https://github.com/calistra-labs/calistra-math-proofs/releases/download/i3322-npa-v1/i3322-npa-v1.tar.gz) · [LaTeX](main.tex) · [Checksums](https://github.com/calistra-labs/calistra-math-proofs/releases/download/i3322-npa-v1/SHA256SUMS)

## Quick replay

**[Download the proof archive](https://github.com/calistra-labs/calistra-math-proofs/releases/download/i3322-npa-v1/i3322-npa-v1.tar.gz)** · [Expected output](https://github.com/calistra-labs/calistra-math-proofs/releases/download/i3322-npa-v1/REPLAY.txt) · [Release files](https://github.com/calistra-labs/calistra-math-proofs/releases/tag/i3322-npa-v1)

The archive contains the same paper as `main.pdf`, its LaTeX source, the witnesses, the certificates and the C11 checkers. The checks run offline on little-endian x86-64 Linux with a C11 compiler. They require no GPU, Calistra installation or external solver.

<details>
<summary>Run the C11 checks</summary>

Run these commands from the directory containing the downloaded archive.

```sh
set -eu
echo '421f949355cc351478c4735f4456864a1d9f887ad57bc7cf5bc7648c5f1deb41  i3322-npa-v1.tar.gz' | sha256sum -c -
tar -xzf i3322-npa-v1.tar.gz
cd i3322
sha256sum -c SHA256SUMS
cc -O2 -std=c11 -pedantic-errors chain1000_c11.c -o chain
./chain chain1000.txt > checked.txt
cmp checked.txt interval.txt

cc -O2 -std=c11 -fno-fast-math -ffp-contract=off i3322_model_c11.c -o model -lm
./model lo5.csdp1 hiTight.csdp1
```

The final line should read `PASS NPA5 - NPA6 >= 24693800475 / 10^48`. The model program includes the CSDP1 verifier and the integer arithmetic it needs. Compile each program separately. The two SDP tools expect IEEE binary64, round-to-nearest arithmetic, gradual underflow and a POSIX monotonic clock for timing. Keep floating-point contraction disabled. The integer checker uses only ISO C11 headers, exact-width integer types and checked fixed-capacity arithmetic.

</details>

<details>
<summary>What the checks establish</summary>

* **The quantum value.** The first integer in `chain1000.txt` is M. The next 801 integers specify edge labels on a grid with denominator 2^3712. The finite, spatial and commuting suprema lie strictly between M/10^1000 and (M+1)/10^1000. The checker verifies a real strategy of local dimension 32,001, the estimates for its shorter prefixes, and a scalar inequality on the full square. It prints both endpoints to standard output only on success. The argument on pages 2–5 shows why these finite checks imply an operator bound and absolute error below 10^(-k) in local dimension 32k+1 for 1 ≤ k ≤ 1,000.

* **The hierarchy.** `lo5.csdp1` certifies feasible moments in the order-five relaxation. This score may exceed all physical scores. `hiTight.csdp1` gives an upper bound for order five extended by 24 sixth-order words. Every full order-six point restricts to the extension. The numerical separation therefore holds for full orders five and six, even though the order-six optimum was never computed.

* **Model binding.** The checker enumerates reduced reflection words and signed orbits. It sums all pairs of terms in the projected columns, rebuilds the Bell objective and both sets of matrix constraints, and checks dimensions, traces, zero shifts, offsets into sparse rows, indices and coefficients. It rejects a changed objective with a recomputed checksum. It then verifies positive semidefiniteness and the residual claims on those same bytes. It translates the archived binary64 limbs to exact dyadic integers and checks the outward decimal roundings. This checker is specific to these two claims and their archive layout.

</details>

<details>
<summary>Additional checks</summary>

```sh
cc -O2 -std=c11 -fno-fast-math -ffp-contract=off csdp1_c11_verifier.c -o csdp1 -lm
./csdp1 lo5.csdp1 --tamper-test --claim-test
./csdp1 hiTight.csdp1 --tamper-test --claim-test

sed '1s/10$/11/' chain1000.txt > higher.txt
sed '1s/10$/09/' chain1000.txt > lower.txt
head -n 801 chain1000.txt > short.txt
for f in higher.txt lower.txt short.txt
do
    rc=0
    ./chain "$f" > negative.txt || rc=$?
    test "$rc" -eq 1
    test ! -s negative.txt
done
```

The generic CSDP1 tests deliberately print failure diagnostics for corrupted subcases. Require both test passes and exit code zero on each intact file. The generic program alone cannot identify a Bell model. Its historical output label includes 2RDM. The independent model comparison is essential. The expected receipt excerpts are in `REPLAY.txt`.

</details>

## Scope and citation

Independent peer review is pending. The dimension bounds are sufficient. The paper leaves the minimum dimension and the attainment question open. See the paper for the mathematical reductions and its discussion of prior work.

Kremer, Chance (2026). *A thousand-place interval for I3322 and a strict step in the NPA hierarchy* (Version 1.0). Zenodo. [10.5281/zenodo.25138207](https://doi.org/10.5281/zenodo.25138207)

The paper is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The verification software uses the [MIT license](../../LICENSE).
