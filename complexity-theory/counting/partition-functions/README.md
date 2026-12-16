# Partition functions and interaction rank

[Complexity theory](../../README.md) · [Exact and approximate counting](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Start with low-rank pair interactions, adaptive bases or histogram constraints. The weighted sum may record an entire energy distribution.

**Reading order.** The adaptive-rank algorithm develops the low-rank pair-interaction method by choosing the contraction basis locally. Continue to [Study 360](../../subexponential-sat/adaptive-contraction/balanced_grids/balanced_grids.pdf) for a polynomial-space algorithm at the adaptive interaction-rank bound for explicit signed rational spin systems.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 216 | [Low-rank pair interactions on large domains](rank_interaction_counting/README.md) | A conditional exact counting algorithm charges interaction ranks on a reduced graph and allows signed weights. The adaptive contraction paper extends the degree regime. | [PDF](rank_interaction_counting/main.pdf) · [TeX](rank_interaction_counting/main.tex) |
| 217 | [Adaptive contraction by interaction rank](adaptive_rank_research/README.md) | Compare adaptive contraction and fixed profiles for partition sums, surviving-site marginals and exact sampling. | [PDF](adaptive_rank_research/paper.pdf) · [TeX](adaptive_rank_research/paper.tex) |
| 218 | [Certified histograms for quadratic energies](quadratic_sparsification_research/README.md) | Spectral sparsification and exact surrogate counts certify threshold bounds, constrained optima, quantiles and log partition functions for dense quadratic systems. | [PDF](quadratic_sparsification_research/paper.pdf) · [TeX](quadratic_sparsification_research/paper.tex) |
| 219 | [Histogram constraints and block cycle rank](block_holant_research/README.md) | A conditional polynomial-space algorithm contracts typed histogram constraints by block cycle rank, covering degree lists and unbounded-width weighted CNF. | [PDF](block_holant_research/paper.pdf) · [TeX](block_holant_research/paper.tex) |
| 220 | [Potts polynomials and spin-glass energy counts](subexponential_exact_counting/README.md) | Use the full original input length for preprocessing, account for isolates and test infeasibility before optimizing. | [PDF](subexponential_exact_counting/subexponential_exact_counting.pdf) · [TeX source](subexponential_exact_counting/subexponential_exact_counting.tex) |

## Related topics

[Graph algorithms and exact counting](../graph-algorithms/README.md) · [Permanents and Hamiltonian sums](../permanents/README.md) · [Integer constraints, flows and matroids](../integer-counting/README.md) · [Projected counting and sampling](../projected-counting/README.md) · [Spin systems and local observables](../../hardness-and-inference/spin-models/README.md)
