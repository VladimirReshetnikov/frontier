# Rectangular products and degree-sensitive contraction

[Subexponential SAT](../README.md) · [Complexity theory](../../README.md) · [Overview and notation](../../complexity-overview.pdf#page=151) · [LaTeX source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Compare the matrix bounds used for each contraction tree, the degree promised at the root and the cost of arithmetic in the required ring. For an estimate per literal occurrence use the equality-tree construction.

For exact ring arithmetic compare [347](subsat_rectangular/report.pdf), [356](3sat_rectangular_research/report.pdf), [359](sat_rectangular_refinement/report.pdf). Study 354 separates degree and consistency. Studies 357 and 358 develop parallel refinements from an earlier snapshot. For the occurrence scale compare the branching of [355](../affine-plans/3sat_partial_affine/report.pdf) with the equality trees of [356](3sat_rectangular_research/report.pdf).

## Papers

Study numbers follow Part VII. The network coefficients use the [normalized wire scale](../README.md#compare-like-quantities) unless a different parameter is specified. The later [Study 18](../../counting/sat/subexponential_sat/subexponential_sat.pdf) gives stronger contraction bounds on overlapping inputs.

| Study | Problem and package | Where to start | Files |
| --- | --- | --- | --- |
| 347 | [Rectangular tables and optimal independent-jet precision](subsat_rectangular/README.md) · [Reading guide](subsat_rectangular/READING.md) | Rectangular products bring both cached coefficients below 34. Symmetrization shows why arbitrary Hermite-node multiplicities give no leading precision gain. | [PDF](subsat_rectangular/report.pdf) · [TeX](subsat_rectangular/report.tex) |
| 354 | [Support consistency and degree-sensitive recursion](3sat_consistency/README.md) · [Reading guide](3sat_consistency/READING.md) | Consistent support choices improve the generic cached pair to 29.747 and 28.330. At degree at most ⌈s^0.51⌉ a separate schedule permits 13.690 and 12.798. | [PDF](3sat_consistency/report.pdf) · [TeX](3sat_consistency/report.tex) |
| 356 | [Exact rectangular products and a sparse equality encoding](3sat_rectangular_research/README.md) | Equality trees use asymptotically one wire per literal occurrence. With the stated characteristic-zero inputs, both coefficients are below 10.337 on the occurrence scale. | [PDF](3sat_rectangular_research/report.pdf) · [TeX](3sat_rectangular_research/report.tex) |
| 357 | [Rectangular portfolios and separable matching potentials](eth_rectangular_portfolios/README.md) | Four plans give a generic cached pair below 30.492 and 28.854. A separate streamed schedule gives 46.072. Separable updates use linear work in the label count. | [PDF](eth_rectangular_portfolios/report.pdf) · [TeX](eth_rectangular_portfolios/report.tex) |
| 358 | [Minimax contraction via support convex hulls](sat_minimax/README.md) | An exact convex-hull characterization gives cached time coefficient 30.088 using the classical matrix bounds, or 28.973 with the stronger characteristic-zero input. | [PDF](sat_minimax/report.pdf) · [TeX](sat_minimax/report.tex) |
| 359 | [Weighted triples and characteristic-zero rectangular products](sat_rectangular_refinement/README.md) · [Reading guide](sat_rectangular_refinement/READING.md) | Weighted triples give 29.777 with the preceding matrix bounds. The stronger characteristic-zero input and a new schedule give time 28.434 and space 28.306. | [PDF](sat_rectangular_refinement/report.pdf) · [TeX](sat_rectangular_refinement/report.tex) |

## Related topics

[SAT algorithms, density and exponent barriers](../sat-algorithms/README.md) · [Recovery precision and collision packing](../precision-and-packing/README.md) · [Cauchy modes and exact kernel algorithms](../cauchy-kernels/README.md) · [Adaptive schedules and contraction trees](../adaptive-contraction/README.md) · [Affine geometry and support certificates](../affine-plans/README.md)
