# A thousand-place interval for I3322 and a strict step in the NPA hierarchy

**Chance Kremer** · Calistra Labs · 12 December 2026 · Version 1.0

**[Read the paper (PDF)](I3322-interval-and-NPA-separation.pdf)** &nbsp; · &nbsp; [LaTeX](main.tex) &nbsp; · &nbsp; [Zenodo](https://doi.org/10.5281/zenodo.25138207)

---

**Quantum limit**<br>
The paper gives the first 1,000 decimal places of the quantum limit for the I3322 Bell inequality with classical bound zero. The finite-dimensional, spatial and commuting-operator values all lie in the same interval of width 10⁻¹⁰⁰⁰.

**NPA hierarchy**<br>
Adding 24 rows to the level-five moment matrix proves that the level-six NPA bound is tighter by at least **2.4693800475 × 10⁻³⁸**. The argument uses the fact that every feasible level-six matrix restricts to the smaller extension.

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
