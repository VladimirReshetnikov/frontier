# Tensor crossings and partial-transpose rank

[Up one level](../README.md) · [Library](../../../README.md) · [Source dates](../../../REGISTRY.md)

A cut separates the two ends of each wire and turns a tensor into a matrix. These papers ask how small the ranks of the summands can be if each summand may use a different cut and only certain cuts are allowed. For the use of two cuts in exact network contraction, follow the [integral crossing in Study 18](../../counting/sat/subexponential_sat/subexponential_sat.pdf) and the [rectangular recursion in Study 360](../../subexponential-sat/adaptive-contraction/balanced_grids/balanced_grids.pdf).

**Reading order.** Begin with the simultaneous two-rank construction over arbitrary fields. For three wires, compare deleting a cut with assigning separate budgets to ordinary and transposed terms, then vary the wire dimensions. For equal wires in powers of two, read the cut-count theorem before the asymmetric Hadamard budget region.

[Theorem overview](../../complexity-overview.pdf) · [TeX source](../../complexity-overview.tex)

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 287 | [Hadamard cuts and asymmetric rank budgets](hadamard_rank_allocation/README.md) | Determines the full asymmetric budget region for any nonempty subset of Sylvester–Hadamard cuts on a dyadic number of equal wires, conditional on the price and crossing inputs. | [PDF](hadamard_rank_allocation/paper.pdf) · [TeX](hadamard_rank_allocation/paper.tex) |
| 288 | [Partial transposes of the three-factor identity](partial_transpose_rank/README.md) | Trades the rank of the ordinary term against equal rank budgets for three singleton partial transposes. Also bounds cancellation in compressed decompositions. | [PDF](partial_transpose_rank/paper.pdf) · [TeX](partial_transpose_rank/paper.tex) |
| 289 | [The missing-cut penalty and fusion of restricted families](restricted_crossing_research/README.md) | Classifies two-cut tradeoffs and combines restricted families with sharp geometric certificates. Study 291 supplies the complete three-cut allocation with two equal rates. | [PDF](restricted_crossing_research/paper.pdf) · [TeX](restricted_crossing_research/paper.tex) |
| 290 | [Simultaneous crossing decompositions over all fields](simultaneous_crossing_law_2026-11-30/README.md) | Uses restricted Heisenberg operators to control two ranks of each piece, including in characteristic two. Euclidean prices supply the matching weighted lower bound. | [PDF](simultaneous_crossing_law_2026-11-30/paper.pdf) · [TeX](simultaneous_crossing_law_2026-11-30/paper.tex) |
| 291 | [Rank allocation with two equal wire dimensions](tensor_rank_allocation_2026-12-01/README.md) | Gives exact constrained budgets for three cuts and for two classes of cuts. A weighted triangle supplies the Perron eigenvalue obstruction in the unequal case. | [PDF](tensor_rank_allocation_2026-12-01/paper.pdf) · [TeX](tensor_rank_allocation_2026-12-01/paper.tex) |
| 292 | [How many transversal cuts are necessary?](uncrossing_few_cut_types/README.md) | Sylvester cut families attain the unrestricted rate. Weighted orthogonal arrays characterize equality of the semidefinite obstruction. | [PDF](uncrossing_few_cut_types/paper/paper.pdf) · [TeX](uncrossing_few_cut_types/paper/paper.tex) |

## Related topics

[Graph tensors and shared resources](../graph-tensors/README.md) · [Coarsening and tensor spectra](../coarsening/README.md) · [Tensors, matrices and data movement](../rank-and-data-movement/README.md)
