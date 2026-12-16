# Sparse and structured linear algebra

[Complexity theory](../../README.md) · [Matrix algorithms and functions](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

For Laplacians and Gaussian normalization, separate planarity, bounded treewidth and expansion. For dense structured matrices, look for displacement rank and compressed output.

**Reading order.** For bounded treewidth, begin with the Laplacian results and then the general inverse problem. The expander and planar results impose different restrictions.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 145 | [Treewidth bounds for Laplacian statistics](treewidth_laplacian_research/README.md) | Bounds scalar partition functions and selected inverse data by treewidth. A positive block chain gives matching worst-case exponents. | [PDF](treewidth_laplacian_research/paper.pdf) · [TeX](treewidth_laplacian_research/paper.tex) |
| 146 | [Full Laplacian inversion and all-pairs resistances](treewidth_inverse_research_2026-12-02/README.md) | Locates the square-root treewidth threshold for full inverses. Also removes the separator-depth logarithm for determinants and selected inverse entries. | [PDF](treewidth_inverse_research_2026-12-02/paper.pdf) · [TeX](treewidth_inverse_research_2026-12-02/paper.tex) |
| 147 | [Compressed Moore--Penrose inversion](cauchy_pseudoinverse_research_2026-12-03/README.md) | Computes compressed pseudoinverses by a structured nullspace algorithm, including singular systems and batched least squares. | [PDF](cauchy_pseudoinverse_research_2026-12-03/paper.pdf) · [TeX](cauchy_pseudoinverse_research_2026-12-03/paper.tex) |
| 148 | [Gaussian determinants on degree-three graphs](sparse_gaussian_9_8/README.md) | Constructs sparse, well-conditioned Gaussian matrices with sharp determinant and inverse-block costs. Contrasts exact covariance with randomized additive approximation. | [PDF](sparse_gaussian_9_8/paper.pdf) · [TeX](sparse_gaussian_9_8/paper.tex) |
| 149 | [Gaussian normalization on every bounded-degree expander](expander-gaussian-hardness/README.md) | Transfers graph minors to exact Gaussian log normalizers, entropy, likelihood and rooted forests on expanders. | [PDF](expander-gaussian-hardness/papers/expander_gaussian_hardness.pdf) · [TeX](expander-gaussian-hardness/papers/expander_gaussian_hardness.tex) · [Shared files](../../../source-manifests/bundles/asymptotic_complexity_2026-12-02/README.md) |
| 150 | [Scalar costs for Cauchy-like matrices](cauchy_displacement_research_2026-12-02/README.md) | Uses a collision limit to prove determinant, inverse-trace and batched application bounds in terms of Cauchy displacement width. | [PDF](cauchy_displacement_research_2026-12-02/paper.pdf) · [TeX](cauchy_displacement_research_2026-12-02/paper.tex) |
| 151 | [Shifted planar Laplacians and local covariance](planar_laplacian_complexity_2026-12-02/README.md) | Sharp bounds for fixed-mass Laplacian determinants, local Gaussian variances and rooted forests on a planar family. | [PDF](planar_laplacian_complexity_2026-12-02/planar_laplacian_complexity.pdf) · [TeX](planar_laplacian_complexity_2026-12-02/planar_laplacian_complexity.tex) |
| 152 | [Thermal statistics on bounded-degree expanders](spectral_complexity_2026-12-03/README.md) | Extends expander lower bounds to heat traces and entropy through analytic differentials. Also studies approximation at bounded thermal spectral width. | [PDF](spectral_complexity_2026-12-03/paper.pdf) · [TeX](spectral_complexity_2026-12-03/paper.tex) |
| 153 | [Weighted spanning trees through grid minors](planar_spanning_tree_complexity/README.md) | Derives grid-minor and treewidth barriers for ordinary weighted spanning trees and inclusion probabilities. | [PDF](planar_spanning_tree_complexity/paper.pdf) · [TeX](planar_spanning_tree_complexity/paper.tex) |

## Related topics

For rectangular Cauchy-like operators and Moore–Penrose actions see [Study 363](../matrix-products/polynomial_matrix_multivariate_sylvester_complexity/README.md), Section 6. Compare its endpoint results with Studies 147 and 150 here.

[Rectangular products and graph speedups](../matrix-algorithms/README.md) · [Product correction, chains and powering](../matrix-products/README.md) · [Graph structure and matrix algorithms](../graph-matrices/README.md) · [Spectral invariants and matrix functions](../matrix-functions/README.md)
