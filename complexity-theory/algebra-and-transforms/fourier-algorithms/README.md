# Fourier algorithms and convolution

[Complexity theory](../../README.md) · [Algebra and transforms](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Source archive dates](../../../REGISTRY.md)

Choose between computing a transform, multiplying in the group algebra and sharing a circuit across many inputs. For finite groups, start with the general transform and batch bounds, then use the Bruhat construction for additional composition factors.

## Papers

The numbers match the [overview](../../complexity-overview.tex). Follow a title for supporting programs and data.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 06 | [Fourier circuits of logarithmic depth](fourier_depth/README.md) | Find shallow arithmetic circuits and dimension-only bounds for intervals and sparse rows. | [PDF](fourier_depth/fourier_depth.pdf) · [TeX](fourier_depth/fourier_depth.tex) |
| 07 | [Why convolution can cost more than a transform](nonabelian_harmonic_complexity/README.md) | Compare Wedderburn rank, abelian restrictions and the exponent of iterated binary wreath products. | [PDF](nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.pdf) · [TeX](nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex) |
| 08 | [Bases and unrestricted batches of Fourier transforms](finite-group-transforms/README.md) | Use Theorems 19–20 for unrestricted batches and Theorem 17 for degree estimates. | [PDF](finite-group-transforms/finite_group_fft.pdf) · [TeX](finite-group-transforms/finite_group_fft.tex) · [Shared files](../../../source-manifests/bundles/complexity_results/README.md) |
| 09 | [Fourier circuits beyond solvable groups](fourier_extensions/README.md) | Follow Bruhat cells, Weil representations and groups with rank-one composition factors. | [PDF](fourier_extensions/bruhat_fft.pdf) · [TeX](fourier_extensions/bruhat_fft.tex) |
| 10 | [Which group sums should be cached?](summary_complexity/README.md) | Choose intermediate group sums to store for repeated queries. | [PDF](summary_complexity/summary_complexity.pdf) · [TeX](summary_complexity/summary_complexity.tex) |
| 11 | [How far matrix batch costs depart from additivity](../../tensors/rank-and-data-movement/matrix-batches/README.md) | Compare joint cost with the sum of individual rectangular multiplication costs. | [PDF](../../tensors/rank-and-data-movement/matrix-batches/matrix_batches.pdf) · [TeX](../../tensors/rank-and-data-movement/matrix-batches/matrix_batches.tex) · [Shared files](../../../source-manifests/bundles/complexity_results/README.md) |

## Group transforms and convolution · 80–89

For nonabelian groups compare basis changes with products, characteristic restrictions and twisted algebras. The parabolic transform follows the rank-one construction in study 09.

**Reading order.** The parabolic transform paper (88) takes up the rank-two problem discussed in study 09. The perfect centerless construction strengthens the characteristic separation for convolution.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 80 | [Characteristic gaps in nonabelian convolution](characteristic_convolution/README.md) | Expanding a central cocycle in nilpotent variables gives a modular algorithm. Alternating commutator ranks control the complementary characteristic regime. | [PDF](characteristic_convolution/paper.pdf) · [TeX](characteristic_convolution/paper.tex) |
| 81 | [Characteristic gaps in perfect centerless groups](perfect_centerless_complexity_2026-12-02/README.md) | Extends characteristic-sensitive convolution to perfect centerless groups with a continuously tunable exponent gap. | [PDF](perfect_centerless_complexity_2026-12-02/paper.pdf) · [TeX](perfect_centerless_complexity_2026-12-02/paper.tex) |
| 82 | [A return probability on binary Heisenberg groups](heisenberg-return-probabilities/README.md) | Exposes matrix multiplication in a three-step return probability despite fixed earlier returns and nearly uniform steps. | [PDF](heisenberg-return-probabilities/papers/return_probabilities.pdf) · [TeX](heisenberg-return-probabilities/papers/return_probabilities.tex) · [Shared files](../../../source-manifests/bundles/proveit_complexity_2026-12-02/README.md) |
| 83 | [Arithmetic cost of one cubic coefficient](scalar-cubic-coefficients/README.md) | A single coefficient retains Fourier-scale cost except in characteristics two and three. A real-variable extension identifies a quadratic threshold. | [PDF](scalar-cubic-coefficients/papers/scalar_coefficients.pdf) · [TeX](scalar-cubic-coefficients/papers/scalar_coefficients.tex) · [Shared files](../../../source-manifests/bundles/asymptotic_complexity_research_2026-12-02/README.md) |
| 84 | [Binary tensor-product transforms](binary_kernel_complexity/README.md) | Counts nonmonomial factors to price binary transforms, including Boolean zeta and Möbius transforms in characteristic two. | [PDF](binary_kernel_complexity/paper.pdf) · [TeX](binary_kernel_complexity/paper.tex) |
| 85 | [Entropy and rare blocks in nonabelian convolution](nonabelian_convolution_complexity/README.md) | Explains when rare Fourier blocks change the cost of matrix-valued convolution on direct powers of a fixed group. | [PDF](nonabelian_convolution_complexity/paper.pdf) · [TeX](nonabelian_convolution_complexity/paper.tex) |
| 86 | [Exact Gaussian convolution with bounded delay](gaussian_convolution_latency/README.md) | Quantifies the price of low latency for one fixed Gaussian kernel and its causal inverse, uniformly across batch sizes. | [PDF](gaussian_convolution_latency/paper.pdf) · [TeX](gaussian_convolution_latency/paper.tex) |
| 87 | [Hidden returns, star comparisons and twisted convolution](hidden_complexity_2026-12-02/README.md) | Studies three sources of hidden cost in tensor conversion, reversible Markov chains and twisted XOR convolution. The commutation rank sets the Fourier transition. | [PDF](hidden_complexity_2026-12-02/report.pdf) · [TeX](hidden_complexity_2026-12-02/report.tex) |
| 88 | [Parabolic transforms beyond rank one](parabolic_lie_fft/README.md) | Use the parabolic transform with the exceptional transvection class, torus weights, and central-character twists. | [PDF](parabolic_lie_fft/parabolic_lie_fft.pdf) · [TeX source](parabolic_lie_fft/parabolic_lie_fft.tex) |
| 89 | [Subset convolution and component polynomials](subset_transform_complexity_2026-12-01/README.md) | Applies faster Boolean transforms to graph coloring, partition profiles and weighted components. The binary-kernel paper handles characteristic-two transform lower bounds. | [PDF](subset_transform_complexity_2026-12-01/subset_transform_complexity.pdf) · [TeX](subset_transform_complexity_2026-12-01/subset_transform_complexity.tex) |

## Papers filed elsewhere

- [Binary convolution with arbitrary nuisance coefficients](../../../combinatorics-and-probability/statistical-information/binary_convolution_research/README.md) · [PDF](../../../combinatorics-and-probability/statistical-information/binary_convolution_research/binary_convolution.pdf) · [TeX](../../../combinatorics-and-probability/statistical-information/binary_convolution_research/binary_convolution.tex) · [Information inequalities and experimental design](../../../combinatorics-and-probability/statistical-information/README.md)

## See also in other topics

- [Study 305 · Hardness of finding the nearest torus eigenfunction zero](../../../analysis/fourier-support/nearest-zero-hardness/README.md) · [PDF](../../../analysis/fourier-support/nearest-zero-hardness/fourier_radius.pdf) · [TeX](../../../analysis/fourier-support/nearest-zero-hardness/fourier_radius.tex) · [Shared files](../../../source-manifests/bundles/euler_agreement_and_fourier_zeros/README.md) · [Fourier zeros and minimal support radii](../../../analysis/fourier-support/README.md)
- [Tail thresholds for Fourier sampling at prime logarithms](../../../number-theory/analytic/prime-recovery/prime-sampling/README.md) · [PDF](../../../number-theory/analytic/prime-recovery/prime-sampling/prime_sampling.pdf) · [TeX](../../../number-theory/analytic/prime-recovery/prime-sampling/prime_sampling.tex) · [Shared files](../../../source-manifests/bundles/proveit_threshold_results_2026-11-28/README.md) · [Reconstruction from prime samples](../../../number-theory/analytic/prime-recovery/README.md)


## Related topics

[Computational number theory and lattice algorithms](../computational-number-theory/README.md) · [Algebra multiplication and quivers](../algebra-multiplication/README.md) · [Quantum simulation and observables](../quantum-computation/README.md) · [Tensors, matrices and data movement](../../tensors/rank-and-data-movement/README.md)

[Tensors, matrices and data movement](../../tensors/rank-and-data-movement/README.md) · [Boolean and arithmetic circuits](../../computation-and-information/circuits/README.md) · [Fabius and Rvachev functions](../../../analysis/fabius-rvachev/README.md) · [Spectra of oriented Cayley graphs](../../../combinatorics-and-probability/cayley-graphs/README.md)

## References in the parabolic transform paper

The bibliography of [study 88](parabolic_lie_fft/parabolic_lie_fft.pdf) uses earlier GitHub paths and study numbers. Follow the titles to the local papers.

- 07 · [Why convolution can cost more than a transform](nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.pdf)
- 08 · [Bases and unrestricted batches of Fourier transforms](finite-group-transforms/finite_group_fft.pdf) includes unrestricted Fourier batches.
- 09 · [Fourier circuits beyond solvable groups](fourier_extensions/bruhat_fft.pdf)
- 11 · [How far matrix batch costs depart from additivity](../../tensors/rank-and-data-movement/matrix-batches/matrix_batches.pdf)
