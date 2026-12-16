# Integer constraints, flows and matroids

[Complexity theory](../../README.md) · [Exact and approximate counting](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

For capacities and marginals compare total mass with local degree. For submodular flows distinguish all optimal solutions from their visible restrictions and Gibbs-weighted samples.

**Reading order.** Total-capacity counting is extended by the dense global constraints paper. For optimal submodular flows, read the full counter before the projection onto visible coordinates.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 208 | [Counting by total row capacity](mass_budget_counting/README.md) | Incidence-mass compression controls the cost of nonnegative integer counting by capacity and density. See also the extension to dense global constraints. | [PDF](mass_budget_counting/paper.pdf) · [TeX](mass_budget_counting/paper.tex) |
| 209 | [Dense constraints at sparse capacity cost](dense_global_capacity/README.md) | Finite differences add dense global constraints to capacity-mass counting. Separate filters cover modular conditions and finite monoid summaries. | [PDF](dense_global_capacity/paper.pdf) · [TeX](dense_global_capacity/paper.tex) |
| 210 | [Approximate counting of optimal submodular flows](submodular_flow_research/README.md) | Two ports per arc suffice for binary-capacity submodular flow counting. The projected-flow extension handles arbitrary visible restrictions of optimal solutions. | [PDF](submodular_flow_research/paper.pdf) · [TeX](submodular_flow_research/paper.tex) |
| 211 | [Distinct visible restrictions of optimal flows](projected_flow_complexity/README.md) | A projection theorem extends full submodular flow counting to visible coordinates, selected imbalances and laminar totals. It includes deterministic tests for extendability. | [PDF](projected_flow_complexity/paper.pdf) · [TeX](projected_flow_complexity/paper.tex) |
| 212 | [Common bases and determinant partition sums](determinant_partition_research/README.md) | A signed compiler counts products of selected determinants and common bases of sparse regular matroids, including common spanning trees. | [PDF](determinant_partition_research/paper.pdf) · [TeX](determinant_partition_research/paper.tex) |
| 213 | [Exact budgets in projected delta-matroid networks](exact_delta_network/README.md) | Projected linear delta-matroids support exact abelian budgets under a hitting-set assumption. A shared auxiliary matching chain handles hidden indices. | [PDF](exact_delta_network/paper.pdf) · [TeX](exact_delta_network/paper.tex) |
| 214 | [Gibbs weights on bounded integral flows](gibbs_flow_research/README.md) | Convex interpolation and hinge gadgets reduce weighted flow counting and sampling to contingency tables, including large binary capacities. | [PDF](gibbs_flow_research/paper.pdf) · [TeX](gibbs_flow_research/paper.tex) |
| 215 | [Global monoid constraints on Pfaffian networks](pfaffian_monoid_complexity/README.md) | A Pfaffian over a monoid algebra handles global constraints on graph factors and matroid parity under a quantitative hitting-set premise. | [PDF](pfaffian_monoid_complexity/paper.pdf) · [TeX](pfaffian_monoid_complexity/paper.tex) |

## Related topics

[Graph algorithms and exact counting](../graph-algorithms/README.md) · [Permanents and Hamiltonian sums](../permanents/README.md) · [Partition functions and interaction rank](../partition-functions/README.md) · [Projected counting and sampling](../projected-counting/README.md) · [Integer, convex and semidefinite optimization](../../games-and-optimization/optimization/README.md)
