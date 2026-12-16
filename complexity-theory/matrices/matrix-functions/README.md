# Spectral invariants and matrix functions

[Complexity theory](../../README.md) · [Matrix algorithms and functions](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Start with one trace, determinant coefficient, angle or stationary variance. Check whether eigenvalues, factorizations or projectors are supplied.

**Reading order.** For affine defect, begin with the few-eigenvalue model, then read the extension to arbitrary spectra. For principal angles, compare frames and projectors before adding spare ambient dimension.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 129 | [Principal angles from frames versus projectors](principal_angle_complexity/README.md) | Compares orthonormal frames with dense projectors. Classifies when rational functions of principal-angle moments have quadratic cost. | [PDF](principal_angle_complexity/paper.pdf) · [TeX](principal_angle_complexity/paper.tex) |
| 130 | [Principal-angle statistics with spare ambient dimension](principal_angle_complexity_2026-12-03/README.md) | Studies a single principal-angle spectral statistic for two frames with linear unused ambient dimension. Includes a Hessian reduction and approximation results. | [PDF](principal_angle_complexity_2026-12-03/paper.pdf) · [TeX](principal_angle_complexity_2026-12-03/paper.tex) |
| 131 | [Affine defect for few known eigenvalues](affine_defect_matrix_functions/README.md) | Classifies dense spectral evaluation by affine defect on orbits with few eigenvalues. Even three specified eigenvalues can give full matrix multiplication cost. | [PDF](affine_defect_matrix_functions/paper.pdf) · [TeX](affine_defect_matrix_functions/paper.tex) |
| 132 | [Affine defect on arbitrary spectra](affine_defect_arbitrary_spectra/README.md) | Extends affine-defect lower bounds to arbitrary spectra and matches them for low-degree rational interpolants. Includes simple spectra close to a scalar matrix. | [PDF](affine_defect_arbitrary_spectra/paper.pdf) · [TeX](affine_defect_arbitrary_spectra/paper.tex) |
| 133 | [Drazin inverses after finite memory loss](asymptotic_complexity_research_2026-12-02_3/README.md) | Eventual rank governs the Drazin inverse and spectral projection. For doubly stochastic chains, the paper separates two-step from three-step memory loss. | [PDF](asymptotic_complexity_research_2026-12-02_3/papers/finite_memory_complexity.pdf) · [TeX](asymptotic_complexity_research_2026-12-02_3/papers/finite_memory_complexity.tex) |
| 134 | [A single coefficient of a determinant series](determinant_coefficient_complexity/README.md) | Exposes independent matrix products through one determinant coefficient over arbitrary fields. Separates the first two orders from the general series. | [PDF](determinant_coefficient_complexity/paper.pdf) · [TeX](determinant_coefficient_complexity/paper.tex) |
| 135 | [Classifying rational functions of matrix traces](trace_invariant_complexity/README.md) | Classifies rational trace invariants by essential word length. Includes symmetric, zero-diagonal and well-conditioned correlation matrices. | [PDF](trace_invariant_complexity/paper.pdf) · [TeX](trace_invariant_complexity/paper.tex) |
| 136 | [Computing log-determinant barrier curvature](barrier_curvature_research/README.md) | Distinguishes full log-determinant Hessians, higher spectral moments and matrix-free actions by the number of directions. | [PDF](barrier_curvature_research/paper.pdf) · [TeX](barrier_curvature_research/paper.tex) |
| 137 | [Hiding global spectral invariants in a block cycle](cyclic_spectral_complexity_2026-12-03/README.md) | Constructs nearly identity correlation matrices with fixed proper block spectra. Characteristic coefficients and trace powers become hard at the cycle length. | [PDF](cyclic_spectral_complexity_2026-12-03/paper.pdf) · [TeX](cyclic_spectral_complexity_2026-12-03/paper.tex) |
| 138 | [Low-rank Gaussian normalization versus full inversion](proveit_asymptotic_complexity_2026-12-01_2/README.md) | Compares determinant, latent covariance, score and full inverse costs for low-rank Gaussian updates. | [PDF](proveit_asymptotic_complexity_2026-12-01_2/lowrank_gaussian/lowrank_gaussian_complexity.pdf) · [TeX](proveit_asymptotic_complexity_2026-12-01_2/lowrank_gaussian/paper.tex) |
| 139 | [Matrix and Fourier costs in determinant coefficients](determinant_complexity_2026-12-02/README.md) | Adds the Fourier cost of high series orders and proves a batch lower bound for well-conditioned symmetric inputs. | [PDF](determinant_complexity_2026-12-02/paper.pdf) · [TeX](determinant_complexity_2026-12-02/paper.tex) |
| 140 | [One variance under rank-one forcing](stationary_variance_complexity_2026-12-02/README.md) | Compares exact and approximate stationary variance in continuous and discrete Lyapunov equations with rank-one forcing. | [PDF](stationary_variance_complexity_2026-12-02/paper.pdf) · [TeX](stationary_variance_complexity_2026-12-02/paper.tex) |
| 141 | [Pole rank and one Sylvester solution entry](sylvester_pole_rank/README.md) | A pole-count criterion for resolvent sums explains why one entry of a rank-one Sylvester solution can retain full multiplication cost. | [PDF](sylvester_pole_rank/paper.pdf) · [TeX](sylvester_pole_rank/paper.tex) |
| 142 | [Remote coefficients of a log determinant](remote_logdet_research/README.md) | Separates matrix dimension from the cost of accessing a distant coefficient in a formal log determinant. | [PDF](remote_logdet_research/paper.pdf) · [TeX](remote_logdet_research/paper.tex) |
| 143 | [Scalar statistics of banded matrices and Gram matrices](scalar_matrix_complexity_2026-12-01/README.md) | Sharp bandwidth bounds for exact scalar invariants. Also treats rectangular Gram statistics and quartic Gram energy. | [PDF](scalar_matrix_complexity_2026-12-01/paper.pdf) · [TeX](scalar_matrix_complexity_2026-12-01/paper.tex) |
| 144 | [The first unknown spectral moment](spectral_moment_hiding_2026-12-03/README.md) | Hides one spectral moment behind prescribed earlier values. Treats individual correlation matrices, products and half-rank projections. | [PDF](spectral_moment_hiding_2026-12-03/paper.pdf) · [TeX](spectral_moment_hiding_2026-12-03/paper.tex) |

## Other papers in these packages

- [Study 172 · Star tensors and polynomial comparison](asymptotic_complexity_research_2026-12-02_3/papers/tensor_order_complexity.pdf) in [Tensor conversion rates and decision problems](../../tensors/conversion/README.md)
- [Study 111 · Reporting every witness of a thin product](proveit_asymptotic_complexity_2026-12-01_2/witness_index/thin_product_witness_index.pdf) in [Rectangular products and graph speedups](../matrix-algorithms/README.md)

## Related topics

[Rectangular products and graph speedups](../matrix-algorithms/README.md) · [Product correction, chains and powering](../matrix-products/README.md) · [Graph structure and matrix algorithms](../graph-matrices/README.md) · [Sparse and structured linear algebra](../sparse-matrix-functions/README.md) · [Sign-rank of projective incidence](../../computation-and-information/sign-rank/README.md)
