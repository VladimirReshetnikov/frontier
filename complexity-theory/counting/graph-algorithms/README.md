# Graph algorithms and exact counting

[Complexity theory](../../README.md) · [Exact and approximate counting](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Source archive dates](../../../REGISTRY.md)

Choose the class that must remain after vertex deletion. For paths and tours, distinguish finding a witness, listing distinct weights and counting every object. The bounded-degree and split papers share a vertex-cover routine and the signed [Hamming-layer method](../sat/layer_count/README.md).

## Papers

The numbers match the [overview](../../complexity-overview.tex). Follow a title for supporting programs and data.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 24 | [Deletion to prescribed degrees and vertex covers](bounded_degree_counts/README.md) | Use active incidences or a sparse Hamming layer to count signed deletions at fixed degree caps. | [PDF](bounded_degree_counts/bounded_degree_counts.pdf) · [TeX](bounded_degree_counts/bounded_degree_counts.tex) |
| 25 | [Counting every deletion that breaks all cycles](feedback_sets/README.md) | Count all feedback vertex sets, with signed weights and long-path compression. | [PDF](feedback_sets/feedback_sets.pdf) · [TeX](feedback_sets/feedback_sets.tex) |
| 26 | [Pseudoforests and the bicircular Tutte polynomial](pseudoforests/README.md) | Compute bicircular Tutte and induced pseudoforest coefficients in polynomial space. | [PDF](pseudoforests/pseudoforests.pdf) · [TeX](pseudoforests/pseudoforests.tex) |
| 27 | [Split partitions, deletion counts and coloring](split_polar_counts/README.md) | Count each deletion once. For coloring, compare sparsity with the number of distinct outside profiles (neighborhood and color list). | [PDF](split_polar_counts/split_polar_counts.pdf) · [TeX](split_polar_counts/split_polar_counts.tex) |
| 28 | [Paths, cycles and excess over shortest distance](long_paths/README.md) | Find paths and cycles by length or by excess over shortest distance. | [PDF](long_paths/long_paths.pdf) · [TeX](long_paths/long_paths.tex) |
| 29 | [Distinct tour costs on arbitrary digraphs](tour_spectra/README.md) | Enumerate distinct Hamiltonian tour costs and witnesses without matrix structure. | [PDF](tour_spectra/tour_spectra.pdf) · [TeX](tour_spectra/tour_spectra.tex) |
| 30 | [Permanents and tours in dense structured matrices](dense_counts/README.md) | Get multiplicities for structured tours, or use simultaneous transfers to count matchings. | [PDF](dense_counts/dense_counts.pdf) · [TeX](dense_counts/dense_counts.tex) |

## Counting graph structures · 187–197

Compare exact counting with relative approximation. The graph guides distinguish vertex sets, spanning structures, degree quotas and long paths.

**Reading order.** The connected-subset counter leads to the connectivity-gate and linear-hashing papers. For degree constraints compare forest counts with the Euler-tour reduction. Path matrices have a separate topic.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 187 | [Relative counting of connected vertex sets](connected_counting_research/README.md) | This conditional relative approximation algorithm handles arbitrary density. The connectivity-gates paper improves the exponent and expands the set of predicates. | [PDF](connected_counting_research/paper.pdf) · [TeX](connected_counting_research/paper.tex) |
| 188 | [Approximation with connectivity gates](connectivity_complexity_breakthrough/README.md) | A linear-variable parity projector improves relative counting of connected sets and permits negated connectivity gates. Separate exact algorithms require structural restrictions. | [PDF](connectivity_complexity_breakthrough/paper.pdf) · [TeX](connectivity_complexity_breakthrough/paper.tex) |
| 189 | [Linear hashing for connected subsets](../../hardness-and-inference/inference-hardness/complexity_transfers_2026-12-02/README.md) | Circuit hashing and singleton isolation improve the connected-set exponent. This companion to the connectivity-gates result emphasizes sampling and explicit time limits. | [PDF](../../hardness-and-inference/inference-hardness/complexity_transfers_2026-12-02/linear_hash_connectivity.pdf) · [TeX](../../hardness-and-inference/inference-hardness/complexity_transfers_2026-12-02/linear_hash_connectivity.tex) |
| 190 | [Degree-constrained spanning forests](degree_constrained_forests/README.md) | Signed cycle cancellation and arc-set ranking give conditional exact counting, unranking and sampling for degree-constrained spanning trees and forests. | [PDF](degree_constrained_forests/forest.pdf) · [TeX](degree_constrained_forests/forest.tex) |
| 191 | [Euler tours by cycle rank](euler_tour_cycle_rank/README.md) | A parsimonious reduction to degree-constrained arborescences handles mixed Euler tours, prefix counts, ranking and uniform generation. | [PDF](euler_tour_cycle_rank/paper.pdf) · [TeX](euler_tour_cycle_rank/paper.tex) |
| 192 | [Approximate counting with degree quotas](quota_factor_research/README.md) | Multiplicity normalization and matching dual certificates handle degree quotas, binary costs and weighted sampling of optimal factors. | [PDF](quota_factor_research/quota_factors.pdf) · [TeX](quota_factor_research/quota_factors.tex) |
| 193 | [Degree-constrained directed spanning forests](../../algebra-and-transforms/algebra-multiplication/proveit_complexity_results_2026-12-02/README.md) | Counts weighted directed forests using low-rank corrections and feedback edges, with a faster conditional contraction algorithm. | [PDF](../../algebra-and-transforms/algebra-multiplication/proveit_complexity_results_2026-12-02/forests/forest_degree_profiles.pdf) · [TeX](../../algebra-and-transforms/algebra-multiplication/proveit_complexity_results_2026-12-02/forests/forest_degree_profiles.tex) |
| 194 | [Deletion to bounded arboricity](bounded_arboricity_complexity/README.md) | Signed orientations give conditional subexponential algorithms for bounded arboricity and pseudoarboricity. Canonical roots also count induced pseudoforests with a prescribed number of unicyclic components. | [PDF](bounded_arboricity_complexity/paper.pdf) · [TeX](bounded_arboricity_complexity/paper.tex) |
| 195 | [Exact connectivity profiles by independence number](exact_connectivity_and_hidden_state_reconstruction_2026-12-02/README.md) | Component-color interpolation counts connected sets exactly on dense graphs of small independence number. Distance certificates handle bounded induced-path length. | [PDF](exact_connectivity_and_hidden_state_reconstruction_2026-12-02/papers/exact_component_profiles.pdf) · [TeX](exact_connectivity_and_hidden_state_reconstruction_2026-12-02/papers/exact_component_profiles.tex) |
| 196 | [Minimal domination and minimal multicovers](signed_multicover_research/README.md) | A signed projection avoids one variable per incidence in dense minimal multicover counting. Applications include uniform generation of minimal dominating sets. | [PDF](signed_multicover_research/paper.pdf) · [TeX](signed_multicover_research/paper.tex) |
| 197 | [Reliability of cubic bipartite networks](reliability_research/README.md) | An edge-cover encoding transfers formal hardness to residual node reliability. A separate boundary specialization permits conditional exact counting by survivor count. | [PDF](reliability_research/paper.pdf) · [TeX](reliability_research/paper.tex) |

See also [123 · Batched path outer products on a tree](../../matrices/graph-matrices/tree_path_complexity/paper.pdf) · [199 · Hamiltonian sums by sparse entry count](../permanents/sparse_lowrank_hamiltonian/main.pdf).

## Other papers in these packages

- [Study 62 · Hidden linear systems at the optimal query horizon](exact_connectivity_and_hidden_state_reconstruction_2026-12-02/papers/sharp_matrix_query_realization.pdf) in [Queries, testing and Boolean degree](../../computation-and-information/query-complexity/README.md)

## Related topics

[Permanents and Hamiltonian sums](../permanents/README.md) · [Integer constraints, flows and matroids](../integer-counting/README.md) · [Partition functions and interaction rank](../partition-functions/README.md) · [Projected counting and sampling](../projected-counting/README.md) · [Graph structure and matrix algorithms](../../matrices/graph-matrices/README.md)

[SAT, Max-SAT and circuit counting](../sat/README.md) · [Spectra of oriented Cayley graphs](../../../combinatorics-and-probability/cayley-graphs/README.md) · [Tensors, matrices and data movement](../../tensors/rank-and-data-movement/README.md)
