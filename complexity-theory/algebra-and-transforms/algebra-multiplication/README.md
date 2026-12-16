# Algebra multiplication and quivers

[Complexity theory](../../README.md) · [Algebra and transforms](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Start with products in incidence and path algebras. Two approaches to the cost of an individual quiver use masks and path potentials. Budgeted products couple several blocks.

**Reading order.** Studies 90 and 91 share a product-poset treatment. Follow the path-algebra instance bounds in 93 and 94 from deterministic coloring to the reverse constructions.

Study numbers follow [Parts V and VIII of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 90 | [Incidence products on product posets](incidence_complexity/README.md) | Introduces spectral decompositions for product posets and establishes the monotone lower bound. See Sections 4–5 for the faster adaptive Boolean bound. | [PDF](incidence_complexity/paper.pdf) · [TeX source](incidence_complexity/paper.tex) |
| 91 | [Faster Boolean incidence multiplication](boolean_incidence_improvement/README.md) | Specialize the product-poset algorithm to the Boolean lattice and compare its exponential base. | [PDF](incidence_complexity/paper.pdf) · [TeX source](incidence_complexity/paper.tex) |
| 92 | [A longest-path law for acyclic quivers](path_algebra_complexity_2026-12-02/README.md) | Establishes a worst-case dimension and height law for path algebras. Studies 93–94 share the finer instance analysis. | [PDF](path_algebra_complexity_2026-12-02/paper.pdf) · [TeX](path_algebra_complexity_2026-12-02/paper.tex) |
| 93 | [Path algebra bounds from instance structure](path_algebra_instance_law/README.md) | Uses two depths and binary masks for a reverse reduction. The companion approach isolates products with a logarithmic potential. | [PDF](path_algebra_instance_law/paper.pdf) · [TeX source](path_algebra_instance_law/paper.tex) |
| 94 | [Coloring and reverse block constructions](path_algebra_instance_law_2/README.md) | Compare coloring and reverse constructions for instance-dependent path-algebra multiplication. | [PDF](path_algebra_instance_law/paper.pdf) · [TeX source](path_algebra_instance_law/paper.tex) |
| 95 | [Budgeted products and quiver layers](budgeted_tensor_sum_quiver_complexity_2026-12-03/README.md) | Prices heterogeneous matrix batches with resource constraints and applies the result to quiver layers with separate input and output budgets. | [PDF](budgeted_tensor_sum_quiver_complexity_2026-12-03/paper.pdf) · [TeX](budgeted_tensor_sum_quiver_complexity_2026-12-03/paper.tex) |
| 96 | [Counting hardness of group-algebra rank](group-algebra-rank/README.md) | Reduces ternary weight enumerators to asymptotic convolution rank and derives approximation hardness for the exponent. | [PDF](group-algebra-rank/group_rank.pdf) · [TeX](group-algebra-rank/group_rank.tex) · [Shared files](../../../source-manifests/bundles/asymptotic_complexity_barriers_2026-12-02/README.md) |
| 97 | [Hard products with easy one-element calculus](local-algebra-products/README.md) | Separates binary multiplication from inversion and unary rational functions in local algebras with radical cube zero. | [PDF](local-algebra-products/papers/local_algebras.pdf) · [TeX](local-algebra-products/papers/local_algebras.tex) · [Shared files](../../../source-manifests/bundles/asymptotic_complexity_research_2026-12-02/README.md) |
| 98 | [Multiplication beyond a semisimple quotient](radical-batch-profiles/README.md) | Controls multiplication and inversion in square-zero extensions by a quotient rank budget and a one-variable price profile. | [PDF](radical-batch-profiles/paper.pdf) · [TeX](radical-batch-profiles/paper.tex) · [Shared files](../../../source-manifests/bundles/proveit_complexity_results_2026-12-02/README.md) |
| 99 | [Permutation-invariant operator multiplication](symmetric_operator_complexity_2026-12-03/README.md) | Analyzes symmetric qubit operators in natural coordinates and identifies when a scalar trace retains full multiplication cost. | [PDF](symmetric_operator_complexity_2026-12-03/paper.pdf) · [TeX](symmetric_operator_complexity_2026-12-03/paper.tex) |
| 100 | [Universal rank in local Gorenstein algebras](gorenstein_tensor_complexity_2026-12-02/README.md) | Shows when multiplication in local Gorenstein algebras captures arbitrary three-tensor rank, with a threshold at radical cube zero. | [PDF](gorenstein_tensor_complexity_2026-12-02/paper.pdf) · [TeX](gorenstein_tensor_complexity_2026-12-02/paper.tex) |
| 362 | [Ore products, holonomic recurrences and Hermite–Padé bases](ore_holonomic_pade_complexity/README.md) | Products of differential and shift operators, p-curvature, batches of recurrence solutions and shifted Hermite–Padé order bases. Separate the scalar embedding from its proposed extension to several rows. | [PDF](ore_holonomic_pade_complexity/ore_holonomic_pade_complexity.pdf) · [TeX](ore_holonomic_pade_complexity/ore_holonomic_pade_complexity.tex) · [Verifier](ore_holonomic_pade_complexity/verify_ore_holonomic_pade_complexity.py) |

## Differential and shift operators

[Study 362](ore_holonomic_pade_complexity/README.md) treats noncommutative multiplication in normal order and its applications to recurrences and p-curvature. Compare [Study 266](../../matrices/matrix-products/power_series_polynomial_matrix_complexity/README.md) on polynomial matrix circuits and [Study 363](../../matrices/matrix-products/polynomial_matrix_multivariate_sylvester_complexity/README.md) on approximant bases. The two papers give the same exponent curve in different conventions. The scalar construction in Section 5.1 of Study 362 and the multirow claim in Section 5.2 require separate arguments. The [overview, page 179](../../complexity-overview.pdf#page=179) explains the obstruction to the proposed folding step.

## Related topics

[Computational number theory and lattice algorithms](../computational-number-theory/README.md) · [Fourier algorithms and convolution](../fourier-algorithms/README.md) · [Quantum simulation and observables](../quantum-computation/README.md)
