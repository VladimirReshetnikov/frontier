# SAT, Max-SAT and circuit counting

[Complexity theory](../../README.md) · [Exact and approximate counting](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Source archive dates](../../../REGISTRY.md)

To compare fixed-width density, streamed recursion and cached tables with the bounds in [Study 18](subexponential_sat/subexponential_sat.pdf) and [Study 360](../../subexponential-sat/adaptive-contraction/balanced_grids/balanced_grids.pdf), see [subexponential SAT and exact contraction](../../subexponential-sat/README.md).

For CNF, start with the parity and incidence paper. For ordered finite-state constraints, use the compiler. The Hamming-layer paper supplies the weighted score method used in graph deletion and coloring. See also [equilibrium selection](../../computation-and-information/models-and-reductions/tfnp_equilibria_oracle_lp/README.md) for the linear-clause reduction.

## Papers

The numbers match the [overview](../../complexity-overview.tex). Follow a title for supporting programs and data.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 18 | [Exact SAT counts by density and by incidence blocks](subexponential_sat/README.md) | Choose a density or block parameter. Section 9 handles signed variable and clause weights. | [PDF](subexponential_sat/subexponential_sat.pdf) · [TeX](subexponential_sat/subexponential_sat.tex) |
| 19 | [Counting finite-state constraints by occurrences](subexponential_sat_progress/README.md) | Compile ordered state paths with repeated occurrences and compare streamed and cached costs. | [PDF](subexponential_sat_progress/subexponential_sat_progress.pdf) · [TeX](subexponential_sat_progress/subexponential_sat_progress.tex) |
| 20 | [Shallow circuits with unrestricted wiring](layer_count/README.md) | Count by Hamming layer with unrestricted wiring. Theorem 10.1 handles signed scores. | [PDF](layer_count/layer_count.pdf) · [TeX](layer_count/layer_count.tex) |
| 21 | [Low violation counts and small hitting sets](sparse_outputs/README.md) | Count violations and hitting sets with several descriptions of the same output. | [PDF](sparse_outputs/sparse_outputs.pdf) · [TeX](sparse_outputs/sparse_outputs.tex) |

## Related topics

[Projected counting and sampling](../projected-counting/README.md) · [Graph algorithms and exact counting](../graph-algorithms/README.md) · [Algorithms for ordinal arithmetic](../../algebra-and-transforms/ordinal-arithmetic/README.md)
