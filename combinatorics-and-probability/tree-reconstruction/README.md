# Broadcasting and reconstruction on trees

[Up one level](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

How much do noisy observations at the boundary of a tree reveal about its root? Terminal selection, finite depth, repeated experiments and random environments lead to different resource measures.

**Reading order.** Use sparse reconstruction to choose observation sites. On regular trees, read the finite-depth Gaussian law before the weak-disorder Gamma limit. The observation-budget paper combines both limits to optimize repetitions after learning the environment.

## Papers

| Paper and guide | Problem and result | Files | Source date (Pacific) |
| --- | --- | --- | --- |
| [Observation budgets for disordered tree reconstruction](disordered-tree-budgets/README.md) | Combining the four-state Gamma and repeated-experiment Gaussian limits yields three regimes for minimum expected observation cost when the environment is known. The paper computes the crossover at the critical shape parameter. | [PDF](disordered-tree-budgets/paper.pdf) · [TeX](disordered-tree-budgets/paper.tex) · [Shared files](../../source-manifests/bundles/proveit_new_results_2026-12-01/README.md) | 2026-12-01 |
| [Critical scaling for four-state broadcasts on regular trees](four_state_critical_scaling_2026-11-30/README.md) | Under the preserved-posterior moment bound, the posterior at depth N has a Gaussian limit after scaling by the fourth root of N. Repeating the broadcast on the square-root scale gives an explicit recovery curve. | [PDF](four_state_critical_scaling_2026-11-30/four_state_critical_scaling.pdf) · [TeX](four_state_critical_scaling_2026-11-30/main.tex) | 2026-12-01 |
| [Gamma limits in disordered tree reconstruction](disordered-tree-limits/README.md) | Assuming the posterior-saving theorem, four-state broadcasting with weak generation-wise disorder yields a Gaussian–Gamma posterior limit. Almost-sure reconstruction can coexist with infinite mean repetition cost. | [PDF](disordered-tree-limits/disordered_tree_reconstruction.pdf) · [TeX](disordered-tree-limits/disordered_tree_reconstruction.tex) · [Shared files](../../source-manifests/bundles/reconstruction_and_bath_research_2026-12-01/README.md) | 2026-12-01 |
| [Sparse terminal observations on noisy trees](sparse_reconstruction_2026-11-30/README.md) | Greedy terminal selection exactly optimizes nonlinear capacity at each budget. With the cited posterior comparison, this gives sharp information estimates for four-state broadcasting on finite trees and a reconstruction threshold in a common random environment. | [PDF](sparse_reconstruction_2026-11-30/paper.pdf) · [TeX](sparse_reconstruction_2026-11-30/paper.tex) | 2026-12-01 |

## Related topics

[Ising models and sampling barriers](../spin-systems/README.md) · [Information inequalities and experimental design](../statistical-information/README.md) · [Channel inference and population recovery](../../complexity-theory/computation-and-information/population-recovery/README.md)
