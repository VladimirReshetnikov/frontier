# Cauchy modes and exact kernel algorithms

[Subexponential SAT](../README.md) · [Complexity theory](../../README.md) · [Overview and notation](../../complexity-overview.pdf#page=151) · [LaTeX source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Compare the two-adic weight of a Cauchy mode with the arithmetic cost of producing its feature table. The full-block construction changes the mode slope. Later papers accelerate the exact local calculations.

Compare [323](cauchy_mode_improvement/report.pdf), [332](eth_recursive_refinement/report.pdf), [330](eth_joint_cauchy/report.pdf) for factorial, residue and full-block modes. For the cost of actually building tables follow [335](subexponential_sat_kernel_improvements/report.pdf), [338](sat_frontier_improvements/report.pdf), [341](eth_adaptive_exact_kernels/report.pdf), [348](sat_affine_cauchy/report.pdf). The prefix recurrence in [336](../adaptive-contraction/subsat_contraction_tree/report/report.pdf) is filed with contraction trees.

## Papers

The 7 studies below refer to 7 manuscripts in Part VII. The network coefficients use the [normalized wire scale](../README.md#compare-like-quantities) unless a different parameter is specified. For the integral crossing construction see [Study 18](../../counting/sat/subexponential_sat/subexponential_sat.pdf). [Study 360](../adaptive-contraction/balanced_grids/balanced_grids.pdf) bounds the total cost of evaluating the crossing factors during a rectangular recursion.

| Study | Problem and package | Where to start | Files |
| --- | --- | --- | --- |
| 323 | [Factorial Cauchy modes for exact contraction](cauchy_mode_improvement/README.md) | An integral Cauchy factorization divides the matched leading exponent coefficient by √3 while keeping the same column tiles. | [PDF](cauchy_mode_improvement/report.pdf) · [TeX](cauchy_mode_improvement/report.tex) |
| 330 | [Full crossing blocks and integral Cauchy modes](eth_joint_cauchy/README.md) | Whole-block separation raises the mode slope from 3 to 4. Caching with Strassen multiplication trades space for time. | [PDF](eth_joint_cauchy/report.pdf) · [TeX](eth_joint_cauchy/report.tex) |
| 332 | [A missing residue class in the Cauchy kernel](eth_recursive_refinement/README.md) · [Reading guide](eth_recursive_refinement/READING.md) | Excluding a missing residue class raises the guaranteed two-adic mode slope to 64/21 without adding families. | [PDF](eth_recursive_refinement/report.pdf) · [TeX](eth_recursive_refinement/report.tex) |
| 335 | [Smith valuations and projective coefficient filters](subexponential_sat_kernel_improvements/README.md) · [Reading guide](subexponential_sat_kernel_improvements/READING.md) | Smith elimination minimizes the number of light modes at every precision on a fixed crossing matrix. Projective filters omit one grid dimension. | [PDF](subexponential_sat_kernel_improvements/report.pdf) · [TeX](subexponential_sat_kernel_improvements/report.tex) |
| 338 | [Variable arities and quadratic Cauchy feature tables](sat_frontier_improvements/README.md) | An eight-group cache trades memory for time. Incremental updates fill both N-by-N Cauchy tables in O(N²+L) operations with one unit inversion. | [PDF](sat_frontier_improvements/report.pdf) · [TeX](sat_frontier_improvements/report.tex) |
| 341 | [Streamed conditioning and fused Cauchy transitions](eth_adaptive_exact_kernels/README.md) | Streamed separators give time coefficient 55.332 in polynomial space. Fusing Cauchy transitions reduces the quadratic multiplication count, with linear setup. | [PDF](eth_adaptive_exact_kernels/report.pdf) · [TeX](eth_adaptive_exact_kernels/report.tex) |
| 348 | [Affine and cyclic plans with fast Cauchy transforms](sat_affine_cauchy/README.md) | Affine and cyclic plans give the pair 30.414 and 29.467. At odd nodes the fast Cauchy transform and its transpose need only logarithmically many guard bits. | [PDF](sat_affine_cauchy/report.pdf) · [TeX](sat_affine_cauchy/report.tex) |

## Related topics

[SAT algorithms, density and exponent barriers](../sat-algorithms/README.md) · [Recovery precision and collision packing](../precision-and-packing/README.md) · [Adaptive schedules and contraction trees](../adaptive-contraction/README.md) · [Affine geometry and support certificates](../affine-plans/README.md) · [Rectangular products and degree-sensitive contraction](../rectangular-contraction/README.md)
