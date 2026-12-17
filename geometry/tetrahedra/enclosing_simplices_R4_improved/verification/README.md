# Checking T60’s enclosure bounds

[T60 guide](../README.md) · [Manuscript](../enclosing_simplices_R4_improved.pdf) · [TeX](../enclosing_simplices_R4_improved.tex) · [T59 checks](../../enclosing_simplices_R4/verification/README.md) · [Reading order](../../README.md#four-dimensional-extension)

## What the supplied checks cover

- [Integer verifier](verify_certificates_R4.cpp) checks radical and root brackets, then subdivides five ordered parameters to test the centrally symmetric estimate in Theorem 1.4. It uses the compiler extension `__int128_t`. The [supplied log](certificate_output.txt) records 6,305 nodes, 560 infeasible boxes and 2,593 certified terminal boxes. The target H₂ ≥ 247/25 yields the volume ratio bound 6400/247.
- [Python benchmarks](verify_identities_and_benchmarks.py) use floating-point arithmetic, NumPy and SciPy for the tangent and saddle calculations, pentagon and arc inequalities, determinant identities and numerical enclosure examples. The proof for arbitrary prisms and cones is in section 7 of the paper. Numerical optimization on examples cannot establish that general lower bound.

The [checksums](../SHA256SUMS) cover all six other supplied files. The intake checks verified the files and independently checked the arithmetic below. The programs were not run during intake. The box counts above come from the supplied log.

## Reading the constants

The [PDF](../enclosing_simplices_R4_improved.pdf) has 29 pages. Use the exact expressions in Theorems 1.1–1.4 when comparing results. Some decimal labels in the figures and tables round to nearest, which can reverse the direction needed for a bound.

- **General bodies.** Let L = $\frac{8}{19}\sqrt[4]{54\cdot41^3}-\frac{984}{95}$. Raising the positive quantities to the fourth power gives 8.13575885 < L < 8.13575886. Thus H ≥ L gives ρ₄ ≤ 256/L < 31.466027. The label H ≥ 8.135759 on [page 14](../enclosing_simplices_R4_improved.pdf#page=14) rounds L upward.
- **Opposite scale ν ≤ 8/9.** The lower bound $\sqrt[4]{137564}-2155/200$ lies between 8.48366589 and 8.48366590. This tighter bracket justifies the upper bound 30.175635 printed in the log.
- **Equal opposite volumes.** The polynomial (4 − r)³(8/5 − r) − 27 decreases on [0, 1] and changes sign between 0.786424096 and 0.786424097. Substitution gives 256/(16 − 10r²) < 26.081540 at the root.

For the determinant expansion on [page 24](../enclosing_simplices_R4_improved.pdf#page=24), use the addition described in parentheses. Adding the remaining rows to the merged row yields first entry d + 1 and zero horizontal part because the horizontal normals sum to zero.
