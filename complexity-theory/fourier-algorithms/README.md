# Fourier algorithms and convolution

[Complexity theory](../README.md) · [Theorem overview](../complexity-overview.pdf) · [Source archive dates](../../REGISTRY.md)

Choose between computing a transform, multiplying in the group algebra and sharing a circuit across many inputs. For finite groups, start with the general transform and batch bounds, then use the Bruhat construction for additional composition factors.

## Papers

The numbers match the [overview](../complexity-overview.tex). Follow a title for supporting programs and data.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 06 | [Fourier circuits of logarithmic depth](fourier_depth/README.md) | Find shallow arithmetic circuits and dimension-only bounds for intervals and sparse rows. | [PDF](fourier_depth/fourier_depth.pdf) · [TeX](fourier_depth/fourier_depth.tex) |
| 07 | [Why convolution can cost more than a transform](nonabelian_harmonic_complexity/README.md) | Compare Wedderburn rank, abelian restrictions and the exponent of iterated binary wreath products. | [PDF](nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.pdf) · [TeX](nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex) |
| 08 | [Bases and unrestricted batches of Fourier transforms](complexity_results/README.md) | Use Theorems 19–20 for unrestricted batches and Theorem 17 for degree estimates. | [PDF](complexity_results/finite_group_fft.pdf) · [TeX](complexity_results/finite_group_fft.tex) |
| 09 | [Fourier circuits beyond solvable groups](fourier_extensions/README.md) | Follow Bruhat cells, Weil representations and groups with rank-one composition factors. | [PDF](fourier_extensions/bruhat_fft.pdf) · [TeX](fourier_extensions/bruhat_fft.tex) |
| 10 | [Which group sums should be cached?](summary_complexity/README.md) | Choose intermediate group sums to store for repeated queries. | [PDF](summary_complexity/summary_complexity.pdf) · [TeX](summary_complexity/summary_complexity.tex) |
| 11 | [How far matrix batch costs depart from additivity](complexity_results/README.md) | Compare joint cost with the sum of individual rectangular multiplication costs. | [PDF](complexity_results/matrix_batches.pdf) · [TeX](complexity_results/matrix_batches.tex) |

## Related topics

[Tensors, matrices and data movement](../tensors/README.md) · [Boolean and arithmetic circuits](../circuits/README.md) · [Fabius and Rvachev functions](../../analysis/fabius-rvachev/README.md) · [Spectra of oriented Cayley graphs](../../combinatorics-and-probability/cayley-graphs/README.md)
