# Automata, search and proof systems

[Complexity theory](../../README.md) · [Computation and information](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Source archive dates](../../../REGISTRY.md)

Check the available information first. The papers distinguish a faithful alphabet encoding, explicit circuits, a violated constraint and a single message in an interactive proof.

## Papers

The numbers match the [overview](../../complexity-overview.tex). Follow a title for supporting programs and data.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 31 | [The cost of a binary alphabet](automata_logspace_nc_pit/README.md) | Compare faithful encodings, rational coin simulation and noncommutative identity tests. | [PDF](automata_logspace_nc_pit/automata_logspace_nc_pit.pdf) · [TeX](automata_logspace_nc_pit/automata_logspace_nc_pit.tex) |
| 32 | [Total search and the cost of oracle access](tfnp_equilibria_oracle_lp/README.md) | Count total search solutions and equilibria. Distinguish violated rows from implicit slab queries. | [PDF](tfnp_equilibria_oracle_lp/tfnp_equilibria_oracle_lp.pdf) · [TeX](tfnp_equilibria_oracle_lp/tfnp_equilibria_oracle_lp.tex) |
| 33 | [When can a sum-check message recover its parent?](unitarity_and_sumcheck/README.md) | Test transcript dependence, cut dimension and simulation with a bounded causal cone. | [PDF](unitarity_and_sumcheck/unitarity_and_sumcheck.pdf) · [TeX](unitarity_and_sumcheck/unitarity_and_sumcheck.tex) |

## Automata, space and computational models · 54–57

Compare paging with cell-by-cell replay for RAM simulation. For two-way automata, distinguish positive recognition of a concatenation from recognition of its complement.

**Reading order.** Compare the serial replay and paging simulations. The word segmentation results in study 57 complement the fixed-alphabet simulation in study 31.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 54 | [Model checking, tropical systems and shortest paths](model_checking_tropical_shapley_apsp_2026-12-01/README.md) | Connects parity and mean-payoff games to model checking, max-plus systems and Shapley games. Separate reductions cover min-plus convolution and knapsack. | [PDF](model_checking_tropical_shapley_apsp_2026-12-01/paper.pdf) · [TeX](model_checking_tropical_shapley_apsp_2026-12-01/paper.tex) |
| 55 | [Space for data-dependent random access](asymptotic_complexity_research_2026-12-02_2/README.md) | Serial replay bounds the work space of a RAM simulation, including data-dependent addresses. | [PDF](asymptotic_complexity_research_2026-12-02_2/papers/serial_memory_space.pdf) · [TeX](asymptotic_complexity_research_2026-12-02_2/papers/serial_memory_space.tex) |
| 56 | [Space simulation by paging random access](random_access_space_2026-12-02/README.md) | Derives a two-thirds-power space simulation for random-access machines from a weighted-path evaluator. Includes multidimensional tape machines. | [PDF](random_access_space_2026-12-02/paper.pdf) · [TeX](random_access_space_2026-12-02/paper.tex) |
| 57 | [Two-way state costs of word segmentation](word_segmentation/README.md) | Kleene star, projection and identifying two letters incur double-exponential deterministic state costs. | [PDF](word_segmentation/word_segmentation.pdf) · [TeX](word_segmentation/word_segmentation.tex) |

## Other papers in these packages

- [Study 43 · Exact smooth circuits on positive-measure sets](asymptotic_complexity_research_2026-12-02_2/papers/smoothness_separation.pdf) in [Boolean and arithmetic circuits](../circuits/README.md)
- [Study 164 · A parity law for tensor contraction](asymptotic_complexity_research_2026-12-02_2/papers/tensor_contraction.pdf) in [Tensor network contraction](../../tensors/networks/README.md)

## Related topics

[Boolean and arithmetic circuits](../circuits/README.md) · [Counting and lower bounds for dense circuits](../cnf-counting/README.md) · [Sign-rank of projective incidence](../sign-rank/README.md) · [Queries, testing and Boolean degree](../query-complexity/README.md) · [Channel inference and population recovery](../population-recovery/README.md) · [Equilibria and stochastic games](../../games-and-optimization/games/README.md)

[Boolean and arithmetic circuits](../circuits/README.md) · [Projected counting and sampling](../../counting/projected-counting/README.md)
