# Rectangular products and graph speedups

[Complexity theory](../../README.md) · [Matrix algorithms and functions](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Look here for bottleneck paths, dominance, witnesses, threshold products and online latency. Compare the allowed preprocessing, output and shape of each rectangular product.

**Reading order.** The papers on rectangular products give parallel applications, including different upper bounds for max-min products. Compare the output and preprocessing assumptions.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 106 | [Asymmetric sparse products, dominance and common ancestors](sparse_dominance_lca_exponents_2026-12-02/README.md) | Handles unequal input sparsities via their geometric mean. Derives explicit bounds for dominance, minimum witnesses and directed acyclic graph ancestors. | [PDF](sparse_dominance_lca_exponents_2026-12-02/paper.pdf) · [TeX](sparse_dominance_lca_exponents_2026-12-02/paper.tex) |
| 107 | [Bottleneck paths, equality products and dynamic rank](matrix_speedups_extended/README.md) | Applies rectangular products to bottleneck paths, all-pairs Hamming distances, dynamic rank and output-sensitive Boolean multiplication. | [PDF](matrix_speedups_extended/matrix_speedups_extended.pdf) · [TeX](matrix_speedups_extended/matrix_speedups_extended.tex) |
| 108 | [Closed-form bounds for dynamic inverse and paths](exact_rectangular_matrix_exponents/README.md) | Optimizes rectangular products for dynamic inversion, small-weight shortest paths, sparse multiplication and dominance queries. | [PDF](exact_rectangular_matrix_exponents/exact_rectangular_matrix_exponents.pdf) · [TeX](exact_rectangular_matrix_exponents/exact_rectangular_matrix_exponents.tex) |
| 109 | [Latency limits for exact matrix queries](online_matrix_latency_complexity/README.md) | Quantifies the effect of buffering on exact streaming matrix-vector multiplication, including scalar readouts after unrestricted smooth preprocessing. | [PDF](online_matrix_latency_complexity/paper.pdf) · [TeX](online_matrix_latency_complexity/paper.tex) |
| 110 | [Rectangular products for shortest paths and witnesses](rectangular_mm_speedups/README.md) | Analyzes rectangular algorithms for small-weight directed shortest paths, dominance, sparse products and Boolean witnesses with a bit-cost transfer. | [PDF](rectangular_mm_speedups/rectangular_mm_speedups.pdf) · [TeX](rectangular_mm_speedups/rectangular_mm_speedups.tex) |
| 111 | [Reporting every witness of a thin product](../matrix-functions/proveit_asymptotic_complexity_2026-12-01_2/README.md) | Indexes thin Boolean products for adaptive set intersection reporting. Lists all witnesses up to a cap and reports overflow beyond it. | [PDF](../matrix-functions/proveit_asymptotic_complexity_2026-12-01_2/witness_index/thin_product_witness_index.pdf) · [TeX](../matrix-functions/proveit_asymptotic_complexity_2026-12-01_2/witness_index/paper.tex) |
| 112 | [Weighted threshold products and quantiles](weighted_threshold_research/README.md) | Uses deterministic pivot selection for weighted equality and threshold products. Includes exact quantiles and shortest-path partition derivatives. | [PDF](weighted_threshold_research/paper.pdf) · [TeX](weighted_threshold_research/paper.tex) |

## Related topics

[Product correction, chains and powering](../matrix-products/README.md) · [Graph structure and matrix algorithms](../graph-matrices/README.md) · [Spectral invariants and matrix functions](../matrix-functions/README.md) · [Sparse and structured linear algebra](../sparse-matrix-functions/README.md)
