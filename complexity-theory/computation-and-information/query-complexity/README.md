# Queries, testing and Boolean degree

[Complexity theory](../../README.md) · [Computation and information](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Cost can mean observed entries, calls to a value-and-gradient oracle or the degree of a Boolean output. Read the access model before comparing exponents.

**Reading order.** The coin paper uses qualitative violations of the square-root degree bound. The Fourier paper gives a quantitative two-parameter violation.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 60 | [Coin discrimination by exact real degree](coin_degree_research/README.md) | Balanced Boolean gates amplify bias below the inverse-square degree scale, even with fixed symmetric gate noise. | [PDF](coin_degree_research/coin_degree.pdf) · [TeX](coin_degree_research/coin_degree.tex) |
| 61 | [First-level Fourier sums at bounded degree](quantitative_fourier_degree_research/README.md) | Fixed batches amplify variance and quantify the failure of a square-root bound as dimension increases. | [PDF](quantitative_fourier_degree_research/paper.pdf) · [TeX](quantitative_fourier_degree_research/paper.tex) |
| 62 | [Hidden linear systems at the optimal query horizon](../../counting/graph-algorithms/exact_connectivity_and_hidden_state_reconstruction_2026-12-02/README.md) | Matrix probes recover minimal hidden-state representations over every characteristic. Ordinary word queries may require exponentially many probes. | [PDF](../../counting/graph-algorithms/exact_connectivity_and_hidden_state_reconstruction_2026-12-02/papers/sharp_matrix_query_realization.pdf) · [TeX](../../counting/graph-algorithms/exact_connectivity_and_hidden_state_reconstruction_2026-12-02/papers/sharp_matrix_query_realization.tex) |
| 63 | [Label queries for Ising sampling on trees](ising_query_phase_transition_2026-12-03/README.md) | Exact equivariant Ising sampling has a sharp threshold for the expected number of distinct labels inspected. | [PDF](ising_query_phase_transition_2026-12-03/paper.pdf) · [TeX](ising_query_phase_transition_2026-12-03/paper.tex) |
| 64 | [One-sided testing of ordered matrices](ordered_matrix_testing/README.md) | Sparse transversals of forbidden copies imply lower bounds even with correlated nonadaptive queries. | [PDF](ordered_matrix_testing/paper.pdf) · [TeX](ordered_matrix_testing/paper.tex) |
| 65 | [Query exponents for log-concave normalization](normalization_query_phase_diagram_2026-12-01/README.md) | Curvature and target accuracy determine the exponent of value-and-gradient queries for a normalizing integral. | [PDF](normalization_query_phase_diagram_2026-12-01/normalization_complexity.pdf) · [TeX](normalization_query_phase_diagram_2026-12-01/normalization_complexity.tex) |

See also [Boolean degree and Fisher information](../../../combinatorics-and-probability/probability/exact_degree_statistical_information/README.md).

## Related topics

[Boolean and arithmetic circuits](../circuits/README.md) · [Counting and lower bounds for dense circuits](../cnf-counting/README.md) · [Automata, search and proof systems](../models-and-reductions/README.md) · [Sign-rank of projective incidence](../sign-rank/README.md) · [Channel inference and population recovery](../population-recovery/README.md)
