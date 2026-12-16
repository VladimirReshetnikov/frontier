# Integer mixtures and causal discovery

[Up one level](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

Recover an integer mixing matrix from an exact covariance, independent samples or contaminated observations. Check whether a causal order is known and which restrictions are imposed on source moments.

**Reading order.** Begin with the integer causal recovery paper for exact recognition by Schur complements. The Gaussian recovery paper sharpens the sample rate and stability radius. The robust extension uses its clean-sample converse and treats adaptive replacements.

## Papers

| Paper and guide | Problem and result | Files | Source date (Pacific) |
| --- | --- | --- | --- |
| [Exact discovery of integer causal models from covariance](integer-causal-recovery/README.md) | In fixed units, integer coefficients and uncorrelated errors make an acyclic linear model identifiable from its covariance. A recursive Schur-complement algorithm recognizes rational instances in polynomial bit complexity. | [PDF](integer-causal-recovery/causal_lattice.pdf) · [TeX](integer-causal-recovery/causal_lattice.tex) · [Shared files](../../source-manifests/bundles/research_theorems_2026-11-30/README.md) | 2026-12-01 |
| [Optimal samples for integer Gaussian source recovery](integer_gaussian_recovery_2026-12-01/README.md) | For a unimodular mixing matrix and variance ratio at most κ, the optimal sample order is n + κ log(n/δ) at error probability δ. With a known causal order, successive regression and integer rounding attain the rate efficiently. | [PDF](integer_gaussian_recovery_2026-12-01/paper.pdf) · [TeX](integer_gaussian_recovery_2026-12-01/paper.tex) | 2026-12-02 |
| [Robust integer unmixing under sample contamination](robust_integer_unmixing_2026-12-03/README.md) | Under directional moment bounds, clipped variance comparisons recover a unimodular mixing matrix from the same order of samples as in the Gaussian case. The paper gives sharp contamination scales for finite moments and subgaussian tails. | [PDF](robust_integer_unmixing_2026-12-03/paper.pdf) · [TeX](robust_integer_unmixing_2026-12-03/paper.tex) | 2026-12-03 |

## Related topics

[Information inequalities and experimental design](../statistical-information/README.md) · [Channel inference and population recovery](../../complexity-theory/computation-and-information/population-recovery/README.md) · [Computational number theory and lattice algorithms](../../complexity-theory/algebra-and-transforms/computational-number-theory/README.md)
