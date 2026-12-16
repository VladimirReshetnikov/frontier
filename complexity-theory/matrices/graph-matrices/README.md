# Graph structure and matrix algorithms

[Complexity theory](../../README.md) · [Matrix algorithms and functions](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Choose by graph parameter. Tree paths, feedback edges, multiple versions and sparse neighborhoods support different matrix methods. Generic rigidity uses algebraic identity testing.

**Reading order.** The tree-path algorithm is the starting point for the cycle-rank extension. The versioned triangle paper studies graph histories. For generic rigidity, see the permanent-based hitting set in study 39.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 123 | [Batched path outer products on a tree](tree_path_complexity/README.md) | Classifies tree-path matrix sums via incidence signatures, including scalar readouts and centered cross-covariances. The cycle-rank study extends the comparison. | [PDF](tree_path_complexity/paper.pdf) · [TeX](tree_path_complexity/paper.tex) |
| 124 | [Path matrix statistics beyond trees](cycle_rank_path_statistics/README.md) | Extends tree-path outer-product sums to graphs with cycles. Quantifies the cost of treating edge-incidence signatures independently. | [PDF](cycle_rank_path_statistics/paper.pdf) · [TeX](cycle_rank_path_statistics/paper.tex) |
| 125 | [Counting weighted four-cycles and edge sensitivity](four_cycle_research/README.md) | Counts weighted four-cycles by degree classes, including edge-conditioned distributions and sensitivities. Applies to length-four permutation profiles. | [PDF](four_cycle_research/paper.pdf) · [TeX](four_cycle_research/paper.tex) |
| 126 | [Cross-version sparse products and triangle traces](persistent_triangle_research/README.md) | Reduces offline dot products across branching matrix versions to static masked multiplication. Includes dynamic triangle histories and adaptive thin queries. | [PDF](persistent_triangle_research/paper.pdf) · [TeX](persistent_triangle_research/paper.tex) |
| 127 | [Power laws for clique extension](clique_extension_research/README.md) | Optimizes a three-way clique-extension recurrence. Includes signed weighted counts of four- and five-cliques with edge sensitivities. | [PDF](clique_extension_research/paper.pdf) · [TeX](clique_extension_research/paper.tex) |
| 128 | [Recognizing generic global rigidity](deterministic_global_rigidity/README.md) | Reduces generic global rigidity to polynomial identity testing with an integer stress certificate. Uses the hitting sets from the permanent-hardness paper. | [PDF](deterministic_global_rigidity/deterministic_global_rigidity.pdf) · [TeX](deterministic_global_rigidity/deterministic_global_rigidity.tex) |

## Related topics

[Rectangular products and graph speedups](../matrix-algorithms/README.md) · [Product correction, chains and powering](../matrix-products/README.md) · [Spectral invariants and matrix functions](../matrix-functions/README.md) · [Sparse and structured linear algebra](../sparse-matrix-functions/README.md) · [Graph algorithms and exact counting](../../counting/graph-algorithms/README.md)
