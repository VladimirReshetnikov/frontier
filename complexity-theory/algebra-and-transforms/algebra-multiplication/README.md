# Algebra multiplication and quivers

[Complexity theory](../../README.md) · [Algebra and transforms](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Start with products in incidence and path algebras. Two approaches to the cost of an individual quiver use masks and path potentials. Budgeted products couple several blocks.

**Reading order.** For incidence products read the general poset paper before the Boolean improvement. For quivers, the longest-path law leads to two parallel instance analyses using masks and potentials. The budgeted paper uses both.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 90 | [Incidence products on product posets](incidence_complexity/README.md) | Introduces spectral decompositions for product posets and establishes the monotone lower bound. Read the adaptive endpoint paper for a faster Boolean specialization. | [PDF](incidence_complexity/paper.pdf) · [TeX](incidence_complexity/paper.tex) |
| 91 | [Adaptive Boolean incidence multiplication](boolean_incidence_improvement/README.md) | Improves the product-poset bound with adaptive endpoint partitions and an integer certificate for the Boolean lattice. | [PDF](boolean_incidence_improvement/paper.pdf) · [TeX](boolean_incidence_improvement/paper.tex) |
| 92 | [A longest-path law for acyclic quivers](path_algebra_complexity_2026-12-02/README.md) | Establishes a worst-case dimension and height law for path algebras. Two related papers analyze the finer rectangular profile. | [PDF](path_algebra_complexity_2026-12-02/paper.pdf) · [TeX](path_algebra_complexity_2026-12-02/paper.tex) |
| 93 | [Reversing the path-algebra block decomposition](path_algebra_instance_law/README.md) | Uses two depths and binary masks for a reverse reduction. The companion approach isolates products with a logarithmic potential. | [PDF](path_algebra_instance_law/paper.pdf) · [TeX](path_algebra_instance_law/paper.tex) |
| 94 | [Instance bounds from a path potential](path_algebra_instance_law_2/README.md) | Isolates independent rectangular products by a monotone potential and gives a structural cost bound for each acyclic quiver. | [PDF](path_algebra_instance_law_2/paper.pdf) · [TeX](path_algebra_instance_law_2/paper.tex) |
| 95 | [Budgeted products and quiver layers](budgeted_tensor_sum_quiver_complexity_2026-12-03/README.md) | Prices heterogeneous matrix batches with resource constraints and applies the result to quiver layers with separate input and output budgets. | [PDF](budgeted_tensor_sum_quiver_complexity_2026-12-03/paper.pdf) · [TeX](budgeted_tensor_sum_quiver_complexity_2026-12-03/paper.tex) |
| 96 | [Counting hardness of group-algebra rank](../../games-and-optimization/optimization/asymptotic_complexity_barriers_2026-12-02/README.md) | Reduces ternary weight enumerators to asymptotic convolution rank and derives approximation hardness for the exponent. | [PDF](../../games-and-optimization/optimization/asymptotic_complexity_barriers_2026-12-02/group_rank.pdf) · [TeX](../../games-and-optimization/optimization/asymptotic_complexity_barriers_2026-12-02/group_rank.tex) |
| 97 | [Hard products with easy one-element calculus](asymptotic_complexity_research_2026-12-02/README.md) | Separates binary multiplication from inversion and unary rational functions in local algebras with radical cube zero. | [PDF](asymptotic_complexity_research_2026-12-02/papers/local_algebras.pdf) · [TeX](asymptotic_complexity_research_2026-12-02/papers/local_algebras.tex) |
| 98 | [Multiplication beyond a semisimple quotient](proveit_complexity_results_2026-12-02/README.md) | Controls multiplication and inversion in square-zero extensions by a quotient rank budget and a one-variable price profile. | [PDF](proveit_complexity_results_2026-12-02/algebra/paper.pdf) · [TeX](proveit_complexity_results_2026-12-02/algebra/paper.tex) |
| 99 | [Permutation-invariant operator multiplication](symmetric_operator_complexity_2026-12-03/README.md) | Analyzes symmetric qubit operators in natural coordinates and identifies when a scalar trace retains full multiplication cost. | [PDF](symmetric_operator_complexity_2026-12-03/paper.pdf) · [TeX](symmetric_operator_complexity_2026-12-03/paper.tex) |
| 100 | [Universal rank in local Gorenstein algebras](gorenstein_tensor_complexity_2026-12-02/README.md) | Shows when multiplication in local Gorenstein algebras captures arbitrary three-tensor rank, with a threshold at radical cube zero. | [PDF](gorenstein_tensor_complexity_2026-12-02/paper.pdf) · [TeX](gorenstein_tensor_complexity_2026-12-02/paper.tex) |

## Other papers in these packages

- [Study 105 · Sparse two-local Hamiltonians without degree bounds](asymptotic_complexity_research_2026-12-02/papers/quantum_degree_removal.pdf) in [Quantum simulation and observables](../quantum-computation/README.md)
- [Study 83 · Arithmetic cost of one cubic coefficient](asymptotic_complexity_research_2026-12-02/papers/scalar_coefficients.pdf) in [Fourier algorithms and convolution](../fourier-algorithms/README.md)
- [Study 193 · Degree-constrained directed spanning forests](proveit_complexity_results_2026-12-02/forests/forest_degree_profiles.pdf) in [Graph algorithms and exact counting](../../counting/graph-algorithms/README.md)

## Related topics

[Computational number theory and lattice algorithms](../computational-number-theory/README.md) · [Fourier algorithms and convolution](../fourier-algorithms/README.md) · [Quantum simulation and observables](../quantum-computation/README.md)
