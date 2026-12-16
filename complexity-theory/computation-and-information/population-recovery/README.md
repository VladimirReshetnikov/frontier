# Channel inference and population recovery

[Complexity theory](../../README.md) · [Computation and information](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Start with deletion traces, then spectral trace for product channels. Two inverse-Fisher approaches sharpen the high-accuracy regime. The companion studies treat couplings and spectral quantiles.

**Reading order.** Use study 67 for asymmetric channels and fixed accuracy. Studies 68 and 69 share a local theorem, then distinguish observed coupling from hidden common noise. Study 66 treats grouped deletions.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 66 | [Grouped deletion traces and population recovery](deletion_population_research/README.md) | Polynomially many traces of each latent word can still leave nearly exponential sample complexity. | [PDF](deletion_population_research/paper.pdf) · [TeX](deletion_population_research/paper.tex) |
| 67 | [Spectral trace for noisy product observations](spectral_population_recovery_2026-12-02/README.md) | Use the product law as a benchmark for asymmetric global estimates and independent fixed-error packings. | [PDF](spectral_population_recovery_2026-12-02/paper.pdf) · [TeX source](spectral_population_recovery_2026-12-02/paper.tex) |
| 68 | [Inverse Fisher geometry of population recovery](inverse_fisher_population_recovery_2026-12-03/README.md) | The local law removes polynomial losses for product channels and optimizes observed couplings. | [PDF](inverse_fisher_population_recovery_2026-12-03/paper.pdf) · [TeX source](inverse_fisher_population_recovery_2026-12-03/paper.tex) |
| 69 | [Hidden reliability and endpoint laws](noisy_channel_minimax_2026-12-03/README.md) | Hidden common noise has a separate endpoint law with polynomial corrections. Compare additive noise and segmented traces. | [PDF](inverse_fisher_population_recovery_2026-12-03/paper.pdf) · [TeX source](inverse_fisher_population_recovery_2026-12-03/paper.tex) |
| 70 | [Displacement of a spectral quantile transition](../../tensors/graph-tensors/proveit_boundary_and_capacity_2026-12-01/README.md) | Two-band exponential tilting explains the shift between exponential and half-normal slack in a small-deviation problem. | [PDF](../../tensors/graph-tensors/proveit_boundary_and_capacity_2026-12-01/spectral_quantiles/paper.pdf) · [TeX](../../tensors/graph-tensors/proveit_boundary_and_capacity_2026-12-01/spectral_quantiles/paper.tex) |
| 71 | [Information in a binary channel summary](binary_information_channels_2026-12-03/README.md) | A soft coordinate attains the sharp mutual-information curve for symmetric binary-input channels. | [PDF](binary_information_channels_2026-12-03/paper.pdf) · [TeX](binary_information_channels_2026-12-03/paper.tex) |
| 72 | [Truncation in simultaneous Euclidean couplings](../../algebra-and-transforms/computational-number-theory/gram_and_transport_research_2026-11-30/README.md) | Sharpens the simultaneous coupling bound to square-root growth for squared Euclidean cost. Also treats other powers and finite-cycle minimax examples. | [PDF](../../algebra-and-transforms/computational-number-theory/gram_and_transport_research_2026-11-30/sharp_transport/sharp_transport.pdf) · [TeX](../../algebra-and-transforms/computational-number-theory/gram_and_transport_research_2026-11-30/sharp_transport/sharp_transport.tex) |

See also [Boolean degree and Fisher information](../../../combinatorics-and-probability/probability/exact_degree_statistical_information/README.md).

## Related topics

[Boolean and arithmetic circuits](../circuits/README.md) · [Counting and lower bounds for dense circuits](../cnf-counting/README.md) · [Automata, search and proof systems](../models-and-reductions/README.md) · [Sign-rank of projective incidence](../sign-rank/README.md) · [Queries, testing and Boolean degree](../query-complexity/README.md) · [Gaussian, optical and local inference](../../hardness-and-inference/inference-hardness/README.md)
