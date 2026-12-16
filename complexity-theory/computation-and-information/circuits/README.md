# Boolean and arithmetic circuits

[Complexity theory](../../README.md) · [Computation and information](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Source archive dates](../../../REGISTRY.md)

Start with arithmetic circuits for size and depth, then compare lower bounds for restricted polynomial families. For sharper dimension-only interval bounds see [Fourier circuits](../../algebra-and-transforms/fourier-algorithms/fourier_depth/README.md).

## Papers

The numbers match the [overview](../../complexity-overview.tex). Follow a title for supporting programs and data.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 01 | [From polynomial products to barrel shifters](sqrtlog_package/README.md) | Derive Boolean arithmetic from polynomial products and compare routing with coding. | [PDF](sqrtlog_package/paper.pdf) · [TeX](sqrtlog_package/paper.tex) |
| 02 | [Shallow arithmetic and undirected network coding](boolean_arithmetic_network_coding/README.md) | Separate the constructive integer algorithms from the nonuniform finite-field result in Theorem 1.2(2). | [PDF](boolean_arithmetic_network_coding/boolean_arithmetic_network_coding.pdf) · [TeX](boolean_arithmetic_network_coding/boolean_arithmetic_network_coding.tex) |
| 03 | [Permanent hardness with consecutive exponents](vandermonde/README.md) | Study permanent reductions with Vandermonde structure. | [PDF](vandermonde/vandermonde.pdf) · [TeX](vandermonde/vandermonde.tex) |
| 04 | [Arithmetic hardness at a single spin](boundary_spins/README.md) | Track which partition functions retain arithmetic hardness after fixing a spin. | [PDF](boundary_spins/boundary_spins.pdf) · [TeX](boundary_spins/boundary_spins.tex) |
| 05 | [Summing Cartesian products of intervals](box_circuits/README.md) | Analyze interval products on grids and density-dependent lower bounds. | [PDF](box_circuits/box_circuits.pdf) · [TeX](box_circuits/box_circuits.tex) |

## Circuit bounds and identity testing · 39–47

For black-box polynomial identity testing, compare characteristic zero with the individual-degree restriction in small characteristic. The permanent also supplies a lower bound for exact smooth computation.

**Reading order.** For identity testing, compare the permanent input in characteristic zero with the Hamiltonian-cycle input in small characteristic. The equal-gcd article was supplied alongside the circuit lower bound. Its main question is combinatorial.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 39 | [Permanent hardness and black-box identity testing](pit-from-permanent-hardness/README.md) | Approximate permanent hardness supplies deterministic integer hitting sets in characteristic zero, including border circuits. | [PDF](pit-from-permanent-hardness/paper/paper.pdf) · [TeX](pit-from-permanent-hardness/paper/paper.tex) |
| 40 | [Hitting sets in small characteristic](finite_characteristic_complexity_2026-12-02/README.md) | Individual output degree below the characteristic permits black-box testing even when intermediate degrees grow freely. | [PDF](finite_characteristic_complexity_2026-12-02/paper.pdf) · [TeX](finite_characteristic_complexity_2026-12-02/paper.tex) |
| 41 | [Clause-sensitive SAT and a circuit lower bound](clause-sensitive-circuit-bounds/README.md) | A clocked clause-violation test transfers SAT time bounds to circuits even for noncomputable size cutoffs. | [PDF](clause-sensitive-circuit-bounds/paper.pdf) · [TeX](clause-sensitive-circuit-bounds/paper.tex) · [Shared files](../../../source-manifests/bundles/ai_theorem_consequences_2026-12-01/README.md) |
| 42 | [Equal pairwise gcds and the sunflower base](../../../ramsey-theory/equal-gcd-ramsey/equal-gcd-sunflowers/README.md) | Identifies the growth constant for sets avoiding r integers with the same pairwise gcd. | [PDF](../../../ramsey-theory/equal-gcd-ramsey/equal-gcd-sunflowers/paper.pdf) · [TeX](../../../ramsey-theory/equal-gcd-ramsey/equal-gcd-sunflowers/paper.tex) · [Shared files](../../../source-manifests/bundles/ai_theorem_consequences_2026-12-01/README.md) |
| 43 | [Exact smooth circuits on positive-measure sets](smoothness-separation/README.md) | Smooth-circuit agreement forces a degree-component representation. Integer separators quantify the derivative gap. | [PDF](smoothness-separation/papers/smoothness_separation.pdf) · [TeX](smoothness-separation/papers/smoothness_separation.tex) · [Shared files](../../../source-manifests/bundles/asymptotic_complexity_research_2026-12-02_2/README.md) |
| 44 | [Finite test sets for border hardness](robust_border_complexity/README.md) | Random rational grids turn border lower bounds into finite-precision separation on linearly many points, even with complex circuit constants. | [PDF](robust_border_complexity/paper.pdf) · [TeX](robust_border_complexity/paper.tex) |
| 45 | [Formal cut hardness on expanders](expander_cut_research/README.md) | Clique minors transfer formal hardness to expander cut polynomials even when selected finite-field evaluations are easy. | [PDF](expander_cut_research/paper.pdf) · [TeX](expander_cut_research/paper.tex) |
| 46 | [Parallel complexity of Markov returns](markov_parallel_complexity/README.md) | Short-tree hardness transfers to Markov returns even with regular division. Coefficient separation gives an effective precision threshold. | [PDF](markov_parallel_complexity/markov_parallel_complexity.pdf) · [TeX source](markov_parallel_complexity/markov_parallel_complexity.tex) |
| 47 | [Rowwise codes for noncommutative determinants](row_code_complexity/README.md) | Compare row kernels of equal rank. Triangular constants and inversion preserve colored-path hardness. | [PDF](row_code_complexity/row_code_complexity.pdf) · [TeX source](row_code_complexity/row_code_complexity.tex) |

See also [128 · Recognizing generic global rigidity](../../matrices/graph-matrices/deterministic_global_rigidity/deterministic_global_rigidity.pdf) · [61 · First-level Fourier sums at bounded degree](../query-complexity/quantitative_fourier_degree_research/paper.pdf).

## Further results · 267

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 267 | [Border hardness and numerical anti-concentration](numerical-border-hardness/README.md) | A border circuit lower bound limits the success probability of randomized real arithmetic programs as the requested accuracy increases. The permanent application uses the cited border separation. | [PDF](numerical-border-hardness/robust_arithmetic_lower_bounds.pdf) · [TeX](numerical-border-hardness/robust_arithmetic_lower_bounds.tex) · [Shared files](../../../source-manifests/bundles/numerical_hardness_and_spin_currents_2026-12-01/README.md) |


## Papers filed elsewhere

- [Study 266 · Power-series composition and polynomial matrix circuits](../../matrices/matrix-products/power_series_polynomial_matrix_complexity/README.md) · [PDF](../../matrices/matrix-products/power_series_polynomial_matrix_complexity/power_series_polynomial_matrix_complexity.pdf) · [TeX](../../matrices/matrix-products/power_series_polynomial_matrix_complexity/power_series_polynomial_matrix_complexity.tex) · [Product correction, chains and powering](../../matrices/matrix-products/README.md)

## Related topics

[Counting and lower bounds for dense circuits](../cnf-counting/README.md) · [Automata, search and proof systems](../models-and-reductions/README.md) · [Sign-rank of projective incidence](../sign-rank/README.md) · [Queries, testing and Boolean degree](../query-complexity/README.md) · [Channel inference and population recovery](../population-recovery/README.md) · [SAT, Max-SAT and circuit counting](../../counting/sat/README.md)

[Fourier algorithms and convolution](../../algebra-and-transforms/fourier-algorithms/README.md) · [Tensors, matrices and data movement](../../tensors/rank-and-data-movement/README.md) · [SAT, Max-SAT and circuit counting](../../counting/sat/README.md)

Distinguish formal hardness from evaluation. Study 40 requires individual degree below the characteristic. The growing cut exponents in 45 fall outside this range, even though field evaluations simplify. Study 39 uses characteristic zero. Study 44 separates one fixed target from smaller circuits.
