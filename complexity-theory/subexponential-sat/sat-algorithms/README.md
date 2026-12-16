# SAT algorithms, density and exponent barriers

[Subexponential SAT](../README.md) · [Complexity theory](../../README.md) · [Overview and notation](../../complexity-overview.pdf#page=151) · [LaTeX source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Use the independent integer-clique algorithm for a bound in variables or clauses. For density-sensitive exact counting, compare the two parity constructions. The conditional compression study identifies what a faster general algorithm would require.

The Claude manuscript ([318](claude-2o-n-3sat/eth.pdf)) is independent of the Boolean-network refinements. Compare [319](sat_density_improvement/density_aware_sat_improvement.pdf), [325](eth_density_refinement/report.pdf) for the density law. Study 325 also treats additive Max-SAT approximation. The compression target in [320](3sat_asymptotic_analysis/report/report.pdf) remains conditional.

## Papers

Study numbers follow Part VII. The network coefficients use the [normalized wire scale](../README.md#compare-like-quantities) unless a different parameter is specified. The later [Study 18](../../counting/sat/subexponential_sat/subexponential_sat.pdf) gives stronger contraction bounds on overlapping inputs.

| Study | Problem and package | Where to start | Files |
| --- | --- | --- | --- |
| 318 | [Subexponential exact counting by integer cliques](claude-2o-n-3sat/README.md) | Anthropic’s independent algorithm counts satisfying assignments by evaluating signed integer cliques. The two bounds use variables and clauses, respectively. | [PDF](claude-2o-n-3sat/eth.pdf) · [Reconstructed TeX](claude-2o-n-3sat/eth_reconstructed.tex) |
| 319 | [Density-sensitive exact counting for fixed-width CNF](sat_density_improvement/README.md) | Powered expander checks lower the numerator to log log log n at density Θ(log log n), assuming the cited contraction and counting results. | [PDF](sat_density_improvement/density_aware_sat_improvement.pdf) · [TeX](sat_density_improvement/density_aware_sat_improvement.tex) |
| 320 | [Limits of mode enumeration and conditional compression](3sat_asymptotic_analysis/README.md) · [Reading guide](3sat_asymptotic_analysis/READING.md) | An abstract inventory admits at least 2^(M/(8√u)) feasible tuples. A faster general count would require an additional compression theorem. | [PDF](3sat_asymptotic_analysis/report/report.pdf) · [TeX](3sat_asymptotic_analysis/report/report.tex) |
| 325 | [Sparse parity checks and additive Max-SAT approximation](eth_density_refinement/README.md) | Density-dependent checks use O(n log(2+B)) wires for m ≤ Bn at polylogarithmic density. Sampling gives an additive Max-SAT guarantee. | [PDF](eth_density_refinement/report.pdf) · [TeX](eth_density_refinement/report.tex) |

## Related topics

[Recovery precision and collision packing](../precision-and-packing/README.md) · [Cauchy modes and exact kernel algorithms](../cauchy-kernels/README.md) · [Adaptive schedules and contraction trees](../adaptive-contraction/README.md) · [Affine geometry and support certificates](../affine-plans/README.md) · [Rectangular products and degree-sensitive contraction](../rectangular-contraction/README.md)
