# Rectangular products and graph speedups

[Complexity theory](../../README.md) · [Matrix algorithms and functions](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

For transfers of rectangular multiplication to two-adic contraction, see [the rectangular SAT studies](../../subexponential-sat/rectangular-contraction/README.md).

Look here for bottleneck paths, dominance, witnesses, threshold products and online latency. Compare the allowed preprocessing, output and shape of each rectangular product.

**Reading order.** Use 106 for sparse products, dominance and minimum witnesses, 107–108 for bottleneck paths and dynamic updates, 110 for weighted paths and 111 for reporting all witnesses. The bottleneck proof uses a separate two-level search.

Study numbers follow [Parts V and VI of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 106 | [Asymmetric sparse products, dominance and common ancestors](sparse_dominance_lca_exponents_2026-12-02/README.md) | Separate formal sparse-product lower bounds from support-dependent evaluation. Use labeled ties for dominance. | [PDF](sparse_dominance_lca_exponents_2026-12-02/paper.pdf) · [TeX source](sparse_dominance_lca_exponents_2026-12-02/paper.tex) |
| 107 | [Bottleneck paths, equality and sparse Boolean products](matrix_speedups_extended/README.md) | Ordered buckets for bottlenecks, heavy and light symbols for Hamming distances, and output-sensitive Boolean products. | [PDF](matrix_speedups_extended/matrix_speedups_extended.pdf) · [TeX](matrix_speedups_extended/matrix_speedups_extended.tex) |
| 108 | [Dynamic inversion, determinants and reachability](dynamic_fault_tolerant_matrix_inverse_complexity/README.md) | Two ordered rebuilds optimize worst-case updates under invertibility-preserving entry changes. Small Schur tests handle simultaneous changes and rank. | [PDF](dynamic_fault_tolerant_matrix_inverse_complexity/dynamic_fault_tolerant_matrix_inverse_complexity.pdf) · [TeX](dynamic_fault_tolerant_matrix_inverse_complexity/dynamic_fault_tolerant_matrix_inverse_complexity.tex) |
| 109 | [Latency limits for exact matrix queries](online_matrix_latency_complexity/README.md) | Causal windows force repeated multiplication work with twice differentiable gates, even for scalar bilinear, quadratic and Gaussian readouts. | [PDF](online_matrix_latency_complexity/paper.pdf) · [TeX](online_matrix_latency_complexity/paper.tex) |
| 110 | [Weighted paths, triangles and cliques](rectangular_mm_speedups/README.md) | A fixed path per ordered pair suffices for bridging. The bit-cost analysis also covers sparse triangles and fixed cliques. | [PDF](rectangular_mm_speedups/rectangular_mm_speedups.pdf) · [TeX source](rectangular_mm_speedups/rectangular_mm_speedups.tex) |
| 111 | [Reporting every witness of a thin product](thin-product-witnesses/README.md) | Indexes thin Boolean products for adaptive set intersection reporting. Lists all witnesses up to a cap and reports overflow beyond it. | [PDF](thin-product-witnesses/thin_product_witness_index.pdf) · [TeX](thin-product-witnesses/paper.tex) · [Shared files](../../../source-manifests/bundles/proveit_asymptotic_complexity_2026-12-01_2/README.md) |
| 112 | [Weighted threshold products and quantiles](weighted_threshold_research/README.md) | Uses deterministic pivot selection for weighted equality and threshold products. Includes exact quantiles and shortest-path partition derivatives. | [PDF](weighted_threshold_research/paper.pdf) · [TeX](weighted_threshold_research/paper.tex) |
| 316 | [Fault oracles, shortest paths and delayed determinants](dynamic_fault_tolerant_matrix_inverse_complexity/README.md) | Dynamic distances and small fault batches use different models. Under the rectangular law, smooth rank-one determinant updates reach a latency plateau at delay n. | [PDF](dynamic_fault_tolerant_matrix_inverse_complexity/dynamic_fault_tolerant_matrix_inverse_complexity.pdf) · [TeX](dynamic_fault_tolerant_matrix_inverse_complexity/dynamic_fault_tolerant_matrix_inverse_complexity.tex) |

Read 108 for the ordered rebuilding schedule, then 316 for distances, faults and delayed determinants in the same paper. Contrast 109, where larger buffers continue to improve the square-query exponent. For static parallel depth see [division-free determinants](../matrix-functions/division_free_parallel_determinant_complexity/README.md).

## Related topics

Compare the matrix query and witness models in Studies 109 and 111 with the sparse attention index in [Study 361](../matrix-products/attention_learning_optimization_complexity/README.md). The latter depends on the precise thin-product parameters.

[Product correction, chains and powering](../matrix-products/README.md) · [Graph structure and matrix algorithms](../graph-matrices/README.md) · [Spectral invariants and matrix functions](../matrix-functions/README.md) · [Sparse and structured linear algebra](../sparse-matrix-functions/README.md)
