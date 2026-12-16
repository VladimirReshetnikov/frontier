# Rectangular products and degree-sensitive contraction

[Subexponential SAT](../README.md) · [Complexity theory](../../README.md) · [Overview and notation](../../complexity-overview.pdf#page=151) · [LaTeX source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Compare the matrix bounds used for each contraction tree, the degree promised at the root and the cost of arithmetic in the required ring. For an estimate per literal occurrence use the equality-tree construction.

For exact ring arithmetic compare [347](subsat_rectangular/report.pdf), [356](3sat_rectangular_research/report.pdf), [359](sat_rectangular_refinement/report.pdf). Study 354 separates degree and consistency. Studies 357 and 358 develop parallel refinements from an earlier snapshot. For the occurrence scale compare the branching of [355](../affine-plans/3sat_partial_affine/report.pdf) with the equality trees of [356](3sat_rectangular_research/report.pdf).

## Papers

The 6 studies below refer to 5 manuscripts in Part VII. The network coefficients use the [normalized wire scale](../README.md#compare-like-quantities) unless a different parameter is specified. For the integral crossing construction see [Study 18](../../counting/sat/subexponential_sat/subexponential_sat.pdf). [Study 360](../adaptive-contraction/balanced_grids/balanced_grids.pdf) uses the rectangular multiplication bound for the final nine-site contraction.

| Study | Problem and package | Where to start | Files |
| --- | --- | --- | --- |
| 347 | [Rectangular tables and optimal independent-jet precision](subsat_rectangular/README.md) · [Reading guide](subsat_rectangular/READING.md) | Corollary 5.4 solves the finite integer jet-precision problem by balancing a tree of binary residue classes. Rectangular multiplication gives both cached coefficients below 34. | [PDF](subsat_rectangular/report.pdf) · [TeX](subsat_rectangular/report.tex) |
| 354 | [Support consistency and degree-sensitive recursion](3sat_consistency/README.md) · [Reading guide](3sat_consistency/READING.md) | Sections 7–10 give the exact local ten-group optimum, the generic pair (29.747, 28.330) and the degree-sensitive continuation. | [PDF](sat_rectangular_refinement/report.pdf) · [TeX](sat_rectangular_refinement/report.tex) |
| 356 | [Exact rectangular products and a sparse equality encoding](3sat_rectangular_research/README.md) | The cached coefficient 10.337 holds up to root degree ⌈s^(4/25)⌉. Equality trees use L+o(L) wires. For 3-CNF compare Study 18, Corollary 1.3. | [PDF](3sat_rectangular_research/report.pdf) · [TeX](3sat_rectangular_research/report.tex) |
| 357 | [Rectangular portfolios and separable matching potentials](eth_rectangular_portfolios/README.md) | The cached coefficient 12.016 holds through root degree ⌈s^(36/125)⌉. Compare Study 343 for the sharper streamed separator and Study 340 for interleaved matching updates. | [PDF](eth_rectangular_portfolios/report.pdf) · [TeX](eth_rectangular_portfolios/report.tex) |
| 358 | [Minimax contraction via support convex hulls](sat_minimax/README.md) | Use the convex-hull minimax formula for a finite menu. Theorem 6.1 of Study 18 rules out the proposed polynomial-size crossing improvement over fields. | [PDF](sat_minimax/report.pdf) · [TeX](sat_minimax/report.tex) |
| 359 | [Weighted triples and characteristic-zero rectangular products](sat_rectangular_refinement/README.md) · [Reading guide](sat_rectangular_refinement/READING.md) | Theorems 5.1–5.2 organize pair and triple certificates. Theorem 7.3 gives the exact ten-group optimum. The stronger matrix inputs in Theorem 1.1 give (28.434, 28.306). | [PDF](sat_rectangular_refinement/report.pdf) · [TeX](sat_rectangular_refinement/report.tex) |

## Related topics

[SAT algorithms, density and exponent barriers](../sat-algorithms/README.md) · [Recovery precision and collision packing](../precision-and-packing/README.md) · [Cauchy modes and exact kernel algorithms](../cauchy-kernels/README.md) · [Adaptive schedules and contraction trees](../adaptive-contraction/README.md) · [Affine geometry and support certificates](../affine-plans/README.md)
