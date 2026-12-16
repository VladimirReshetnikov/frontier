# Fourier algorithms and convolution

[Library](../../README.md) › [Complexity theory and algorithms](../README.md) · [Archive registry](../../REGISTRY.md)

The problem here is the cost of computing a transform. Start with the finite group papers for representation-theoretic methods, or the arbitrary-field paper for circuit depth. Two packages pair a group FFT paper with a paper on batches.

**Reading order.** The Bruhat FFT package includes the earlier finite group FFT as a reference. Read the solvable-group result first, then the extensions to other composition factors.

The tables below follow the subject matter. ZIP modification times are in Pacific time. See the [registry](../../REGISTRY.md) for exact chronological order.

## Reports

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Group Fourier transforms and rectangular matrix batches](complexity_results/README.md) | Pairs a paper on solvable-group FFTs and general circuit lower bounds with one on direct sums of rectangular matrix products. | [Group FFT PDF](complexity_results/finite_group_fft.pdf) · [Matrix batches PDF](complexity_results/matrix_batches.pdf) | 2026-12-14 20:51:03 |
| [Finite group FFTs and batched lower bounds](fourier_extensions/README.md) | Extends the solvable-group analysis to groups with PSL(2,q) composition factors and studies lower bounds for batches of independent transforms. | [Bruhat FFT PDF](fourier_extensions/bruhat_fft.pdf) · [Unrestricted batches PDF](fourier_extensions/unrestricted_batches.pdf) | 2026-12-15 11:28:46 |
| [Fourier transforms on nonabelian groups](nonabelian_harmonic_complexity/README.md) | Compares the arithmetic complexity of finite group convolution and Fourier transforms using Wedderburn decompositions and asymptotic tensor rank. | [PDF](nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.pdf) · [TeX](nonabelian_harmonic_complexity/nonabelian_harmonic_complexity.tex) | 2026-12-15 10:35:23 |
| [Logarithmic-depth Fourier circuits over arbitrary fields](fourier_depth/README.md) | Studies size bounds for shallow Fourier circuits over arbitrary fields, with applications to multiplication and multidimensional box sums. | [PDF](fourier_depth/fourier_depth.pdf) · [TeX](fourier_depth/fourier_depth.tex) | 2026-12-14 17:00:45 |
| [Precomputed summaries for grouped Fourier transforms](summary_complexity/README.md) | Asks how storing scalar summaries changes the online arithmetic cost of Fourier transforms applied to sums of input groups. | [PDF](summary_complexity/summary_complexity.pdf) · [TeX](summary_complexity/summary_complexity.tex) | 2026-12-13 16:15:10 |

## Related topics

[Tensors, matrices and data movement](../tensors/README.md) · [Boolean and arithmetic circuits](../circuits/README.md) · [Fabius and Rvachev functions](../../analysis/fabius-rvachev/README.md) · [Spectra of oriented Cayley graphs](../../combinatorics-and-probability/cayley-graphs/README.md)
