# SAT algorithms, density and exponent barriers

[Subexponential SAT](../README.md) · [Complexity theory](../../README.md) · [Overview and notation](../../complexity-overview.pdf#page=151) · [LaTeX source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Use the independent integer-clique algorithm for a bound in variables or clauses. For density-sensitive exact counting, start with the joint parity construction. The conditional compression study identifies what a faster general algorithm would require.

The Claude manuscript ([318](claude-2o-n-3sat/eth.pdf)) is independent of the Boolean-network refinements. Compare [319](eth_density_refinement/report.pdf), [325](eth_density_refinement/report.pdf) in one paper for the density law and additive Max-SAT approximation. The compression target in [320](3sat_asymptotic_analysis/report/report.pdf) remains conditional.

## Papers

The 4 studies below refer to 3 manuscripts in Part VII. The network coefficients use the [normalized wire scale](../README.md#compare-like-quantities) unless a different parameter is specified. For the integral crossing construction see [Study 18](../../counting/sat/subexponential_sat/subexponential_sat.pdf). [Study 360](../adaptive-contraction/balanced_grids/balanced_grids.pdf) improves the coefficients for counting by incidence blocks.

| Study | Problem and package | Where to start | Files |
| --- | --- | --- | --- |
| 318 | [Subexponential exact counting by integer cliques](claude-2o-n-3sat/README.md) | Use the smaller of the clause and variable bounds for distinct clauses on occurring variables. Free variables contribute a power of two. | [PDF](claude-2o-n-3sat/eth.pdf) · [Reconstructed TeX](claude-2o-n-3sat/eth_reconstructed.tex) |
| 319 | [Density-sensitive exact counting for fixed-width CNF](sat_density_improvement/README.md) | Theorem 1.1 in the joint paper uses density-sensitive expander checks and a scalar parity lift. Lemma 5.1 replaces the exhaustive greedy search with polynomially many queries. | [PDF](eth_density_refinement/report.pdf) · [TeX](eth_density_refinement/report.tex) |
| 320 | [Limits of mode enumeration and conditional compression](3sat_asymptotic_analysis/README.md) · [Reading guide](3sat_asymptotic_analysis/READING.md) | Section 8 isolates the missing compressed deformation and recursive closure. It requires compatible lifts and enough residue-distinct evaluations to recover full jets. | [PDF](3sat_asymptotic_analysis/report/report.pdf) · [TeX](3sat_asymptotic_analysis/report/report.tex) |
| 325 | [Sparse parity checks and additive Max-SAT approximation](eth_density_refinement/README.md) | Lemma 5.1 constructs polynomially many candidate rows. Corollary 7.1 gives randomized additive Max-SAT approximation. Study 319 covers the density theorem in the same paper. | [PDF](eth_density_refinement/report.pdf) · [TeX](eth_density_refinement/report.tex) |

## Related topics

[Recovery precision and collision packing](../precision-and-packing/README.md) · [Cauchy modes and exact kernel algorithms](../cauchy-kernels/README.md) · [Adaptive schedules and contraction trees](../adaptive-contraction/README.md) · [Affine geometry and support certificates](../affine-plans/README.md) · [Rectangular products and degree-sensitive contraction](../rectangular-contraction/README.md)
