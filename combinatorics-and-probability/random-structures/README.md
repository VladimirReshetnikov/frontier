# Random sets, spectral samples and matrix rank

[Up one level](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

Look here for intersections and collisions of random digit sets, memory under graph updates and rank deficiency after random observations. The common issue is how shared randomness changes probabilities relative to independent sampling.

**Reading order.** For stick sums, distinguish independent environments in the intersection theorem from two draws in one environment in the collision theorem. For graph resampling, see the hypergraph-noise paper under the Boolean cube. For a symmetric random matrix with additional rows, start with the separate rank-deficiency paper.

## Papers

| Paper and guide | Problem and result | Files | Source date (Pacific) |
| --- | --- | --- | --- |
| [A shared renewal clock for overlapping random series](renewal-small-balls/README.md) | Under a concentration and drift condition, a common renewal counter controls logarithmic small-ball masses up to logarithmic error. The number-theoretic applications assume the stated Poisson–Dirichlet limit for prime predecessors. | [PDF](renewal-small-balls/renewal_small_balls.pdf) · [TeX](renewal-small-balls/renewal_small_balls.tex) · [Shared files](../../source-manifests/bundles/renewal_and_convexity_2026-12-01/README.md) | 2026-12-01 |
| [Critical intersections of random stick sums](critical_stick_intersections/README.md) | At the dimension threshold, independent Poisson–Dirichlet digit sets share only the forced alphabet points. The analysis transfers to common invariant subsets of Ewens permutations and, conditionally on the prime-predecessor theorem, to divisor exponents. | [PDF](critical_stick_intersections/critical_stick_intersections.pdf) · [TeX](critical_stick_intersections/critical_stick_intersections.tex) | 2026-12-01 |
| [Saturation of random stick-breaking collision moments](stick-breaking-intermittency/README.md) | The moment exponent for close sample pairs is the minimum of q and 1 − a^q, where a is the digit agreement probability. The paper proves a Pareto tail for squared density norm and uses the prime-predecessor input for divisor applications. | [PDF](stick-breaking-intermittency/papers/intermittency_collision.pdf) · [TeX](stick-breaking-intermittency/papers/intermittency_collision.tex) · [Shared files](../../source-manifests/bundles/proveit_memory_and_intermittency_2026-12-01/README.md) | 2026-12-01 |
| [Joint density energies in a shared environment](joint-density-moments/README.md) | Characterizes all finite mixed moments of squared density norms for several digit laws using the same random stick lengths. Ordered prefix tests replace the full family of subset inequalities. | [PDF](joint-density-moments/joint_density_moments.pdf) · [TeX](joint-density-moments/joint_density_moments.tex) · [Shared files](../../source-manifests/bundles/proveit_research_extensions_2026-12-01/README.md) | 2026-12-03 |
| [Critical collision laws for random arithmetic measures](critical-collisions/README.md) | A uniform logarithmic error estimate relates the collision probability of a random digit measure to a running Poisson-clock maximum. At criticality its process limit is a Brownian maximum. | [PDF](critical-collisions/paper.pdf) · [TeX](critical-collisions/paper.tex) · [Shared files](../../source-manifests/bundles/proveit_extensions_2026-12-01/README.md) | 2026-12-03 |
| [Brownian records at the collision threshold](collision-records/README.md) | An exact-scale renewal bound yields a Brownian running-maximum limit for collisions of random digit sums. The companion energy result gives an exponential law near the transition. | [PDF](collision-records/papers/critical_collision_laws.pdf) · [TeX](collision-records/papers/critical_collision_laws.tex) · [Shared files](../../source-manifests/bundles/proveit_fluctuation_theorems_2026-12-01/README.md) | 2026-12-03 |
| [Rank deficiency after independent random observations](sharp_random_rank_laws/README.md) | Under the stated sign-matrix and biased-column estimates, total information controls rank-deficiency rates for a symmetric random core with additional independent rows. The paper also obtains second-nullity rates and transfers rectangular bounds to small positive semidefinite updates. | [PDF](sharp_random_rank_laws/paper.pdf) · [TeX](sharp_random_rank_laws/paper.tex) | 2026-12-03 |


## Papers filed elsewhere

- [Noise scales of minimally sensitive hypergraph properties](../boolean-cube/hypergraph-noise/README.md) · [PDF](../boolean-cube/hypergraph-noise/papers/noise_hierarchy.pdf) · [TeX](../boolean-cube/hypergraph-noise/papers/noise_hierarchy.tex) · [Hamming weights and conditional variance on the Boolean cube](../boolean-cube/README.md)

## Related topics

[Arithmetic progressions and sparse Ramsey theory](../../ramsey-theory/arithmetic-ramsey/README.md) · [Hamming weights and conditional variance on the Boolean cube](../boolean-cube/README.md) · [Ising models and sampling barriers](../spin-systems/README.md)
