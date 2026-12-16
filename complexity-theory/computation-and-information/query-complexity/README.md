# Queries, testing and Boolean degree

[Complexity theory](../../README.md) · [Computation and information](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Cost can mean observed entries, calls to a value-and-gradient oracle or the degree of a Boolean output. Read the access model before comparing exponents.

**Reading order.** The coin paper uses qualitative violations of the square-root degree bound. The Fourier paper gives a quantitative two-parameter violation.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 60 | [Coin discrimination by exact real degree](coin_degree_research/README.md) | Oddization converts the quantitative Fourier envelope into an explicit upper bound on the coin exponent. | [PDF](coin_degree_research/coin_degree.pdf) · [TeX source](coin_degree_research/coin_degree.tex) |
| 61 | [First-level Fourier sums at bounded degree](quantitative_fourier_degree_research/README.md) | Fixed batches amplify variance and quantify the failure of a square-root bound as dimension increases. | [PDF](quantitative_fourier_degree_research/paper.pdf) · [TeX](quantitative_fourier_degree_research/paper.tex) |
| 62 | [Hidden linear systems at the optimal query horizon](compressed-matrix-queries/README.md) | Recover a minimal system at horizon 2r−1. First-column detection in characteristic zero permits one probe of order (q+2)D. | [PDF](compressed-matrix-queries/papers/sharp_matrix_query_realization.pdf) · [TeX](compressed-matrix-queries/papers/sharp_matrix_query_realization.tex) · [Shared files](../../../source-manifests/bundles/exact_connectivity_and_hidden_state_reconstruction_2026-12-02/README.md) |
| 63 | [Label queries for Ising sampling on trees](ising_query_phase_transition_2026-12-03/README.md) | Exact equivariant Ising sampling has a sharp threshold for the expected number of distinct labels inspected. | [PDF](ising_query_phase_transition_2026-12-03/paper.pdf) · [TeX](ising_query_phase_transition_2026-12-03/paper.tex) |
| 64 | [One-sided testing of ordered matrices](ordered_matrix_testing/README.md) | Sparse transversals of forbidden copies imply lower bounds even with correlated nonadaptive queries. | [PDF](ordered_matrix_testing/paper.pdf) · [TeX](ordered_matrix_testing/paper.tex) |
| 65 | [Query exponents for log-concave normalization](normalization_query_phase_diagram_2026-12-01/README.md) | Curvature and target accuracy determine the exponent of value-and-gradient queries for a normalizing integral. | [PDF](normalization_query_phase_diagram_2026-12-01/normalization_complexity.pdf) · [TeX](normalization_query_phase_diagram_2026-12-01/normalization_complexity.tex) |

See also [Boolean degree and Fisher information](../../../combinatorics-and-probability/probability/exact_degree_statistical_information/README.md).

## Further results · 273–274

Distinguish recovering ranks from subfield queries from learning about a permutation through an irreducible representation.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 273 | [Query complexity of irreducible permutation oracles](permutation-queries/README.md) | Assuming the tensor-square and staircase inputs, two queries identify an unknown permutation in a suitably chosen irreducible representation for degrees at least three except four and nine. The staircase family gives sharp ancillary resource tradeoffs. | [PDF](permutation-queries/quantum_permutation_queries.pdf) · [TeX](permutation-queries/quantum_permutation_queries.tex) · [Shared files](../../../source-manifests/bundles/proveit_holonomy_and_quantum_queries_2026-12-01/README.md) |
| 274 | [Rank spectra and optimal subfield queries](../../../number-theory/elliptic-ranks/rank-spectrum-queries/README.md) | Reconstructs a minimal elliptic rank pattern from quadratic-subfield rank queries with an optimal leading term. Two quadratic Gauss sums then evaluate a requested intermediate rank. | [PDF](../../../number-theory/elliptic-ranks/rank-spectrum-queries/papers/rank_spectra.pdf) · [TeX](../../../number-theory/elliptic-ranks/rank-spectrum-queries/papers/rank_spectra.tex) · [Shared files](../../../source-manifests/bundles/rank_spectra_and_operator_bounds_2026-12-01/README.md) |

## Related topics

[Boolean and arithmetic circuits](../circuits/README.md) · [Counting and lower bounds for dense circuits](../cnf-counting/README.md) · [Automata, search and proof systems](../models-and-reductions/README.md) · [Sign-rank of projective incidence](../sign-rank/README.md) · [Channel inference and population recovery](../population-recovery/README.md)
