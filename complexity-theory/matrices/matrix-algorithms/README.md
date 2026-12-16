# Rectangular products and graph speedups

[Complexity theory](../../README.md) · [Matrix algorithms and functions](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Look here for bottleneck paths, dominance, witnesses, threshold products and online latency. Compare the allowed preprocessing, output and shape of each rectangular product.

**Reading order.** Use 106 for sparse products, dominance and minimum witnesses, 107–108 for bottleneck paths and dynamic updates, 110 for weighted paths and 111 for reporting all witnesses. The bottleneck proof uses a separate two-level search.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 106 | [Asymmetric sparse products, dominance and common ancestors](sparse_dominance_lca_exponents_2026-12-02/README.md) | Separate formal sparse-product lower bounds from support-dependent evaluation. Use labeled ties for dominance. | [PDF](sparse_dominance_lca_exponents_2026-12-02/paper.pdf) · [TeX source](sparse_dominance_lca_exponents_2026-12-02/paper.tex) |
| 107 | [Bottleneck paths, equality and dynamic inversion](matrix_speedups_extended/README.md) | Use the two-level bucket proof for bottlenecks. Compare equality, dynamic inversion, and output-sensitive Boolean products. | [PDF](matrix_speedups_extended/matrix_speedups_extended.pdf) · [TeX source](matrix_speedups_extended/matrix_speedups_extended.tex) |
| 108 | [Dynamic determinants and reachability](exact_rectangular_matrix_exponents/README.md) | Determinants, rank updates and reachability share a Woodbury argument with a specified horizon and singularity test. | [PDF](matrix_speedups_extended/matrix_speedups_extended.pdf) · [TeX source](matrix_speedups_extended/matrix_speedups_extended.tex) |
| 109 | [Latency limits for exact matrix queries](online_matrix_latency_complexity/README.md) | Quantifies the effect of buffering on exact streaming matrix-vector multiplication, including scalar readouts after unrestricted smooth preprocessing. | [PDF](online_matrix_latency_complexity/paper.pdf) · [TeX](online_matrix_latency_complexity/paper.tex) |
| 110 | [Weighted paths, triangles and cliques](rectangular_mm_speedups/README.md) | A fixed path per ordered pair suffices for bridging. The bit-cost analysis also covers sparse triangles and fixed cliques. | [PDF](rectangular_mm_speedups/rectangular_mm_speedups.pdf) · [TeX source](rectangular_mm_speedups/rectangular_mm_speedups.tex) |
| 111 | [Reporting every witness of a thin product](../matrix-functions/proveit_asymptotic_complexity_2026-12-01_2/README.md) | Indexes thin Boolean products for adaptive set intersection reporting. Lists all witnesses up to a cap and reports overflow beyond it. | [PDF](../matrix-functions/proveit_asymptotic_complexity_2026-12-01_2/witness_index/thin_product_witness_index.pdf) · [TeX](../matrix-functions/proveit_asymptotic_complexity_2026-12-01_2/witness_index/paper.tex) |
| 112 | [Weighted threshold products and quantiles](weighted_threshold_research/README.md) | Uses deterministic pivot selection for weighted equality and threshold products. Includes exact quantiles and shortest-path partition derivatives. | [PDF](weighted_threshold_research/paper.pdf) · [TeX](weighted_threshold_research/paper.tex) |

## Related topics

[Product correction, chains and powering](../matrix-products/README.md) · [Graph structure and matrix algorithms](../graph-matrices/README.md) · [Spectral invariants and matrix functions](../matrix-functions/README.md) · [Sparse and structured linear algebra](../sparse-matrix-functions/README.md)
