# Product correction, chains and powering

[Complexity theory](../../README.md) · [Matrix algorithms and functions](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Compare verification with recovery of a low-rank error. For a long product or a power, locate the promise on the factors, intermediate ranks or final output.

**Reading order.** Read low-rank verification before folded correction and the rank-residual paper. The last gives sharper bounds for integer inputs with cancellation.

Study numbers follow [Parts V, VI and VIII of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 113 | [Verifying products with low-rank errors](rank_error_verification/README.md) | Tests a product with a dense low-rank error. Proves optimality for explicit folded measurements and a real scalar norm. | [PDF](rank_error_verification/paper.pdf) · [TeX](rank_error_verification/paper.tex) |
| 114 | [Decoding folded syndromes for product correction](folded_rank_correction/README.md) | Converts a low-rank verification syndrome into exact error recovery using dyadic online convolution and rank-reducing pivots. | [PDF](folded_rank_correction/paper.pdf) · [TeX](folded_rank_correction/paper.tex) |
| 115 | [Rank-sensitive correction with arbitrary cancellations](rank_residual_research/README.md) | Improves folded-syndrome correction for integer inputs with adaptive rank detection. Handles sums of products and compressed versus dense residuals. | [PDF](rank_residual_research/paper.pdf) · [TeX](rank_residual_research/paper.tex) |
| 116 | [Correcting products with small displacement rank](displacement_rank_law/README.md) | Uses displacement structure of a product residual. Gives matching bounds for reconstruction, norm and positive definite determinant or inverse. | [PDF](displacement_rank_law/paper.pdf) · [TeX](displacement_rank_law/paper.tex) |
| 117 | [Joint dimension and exponent costs for powering](optimal_matrix_powering/README.md) | Studies dense formal matrix powers over fixed fields. Separates dimension and exponent length and distinguishes evaluated finite-field inputs. | [PDF](optimal_matrix_powering/matrix_powering.pdf) · [TeX](optimal_matrix_powering/matrix_powering.tex) |
| 118 | [One attention loss with variable labels](attention-loss/README.md) | The variable-label loss has the rectangular multiplication exponent even for bounded-arity C² gates. The proof covers independent batches and softmax labels. For fixed labels, a separate exp–log argument gives a sharp gate count. | [PDF](attention-loss/papers/attention_loss_complexity.pdf) · [TeX](attention-loss/papers/attention_loss_complexity.tex) |
| 119 | [Output sparsity in products of dense chains](sparse_chain_complexity/README.md) | Shows why two and three factors have distinct quadratic thresholds for sparse final output. Includes heterogeneous chains and cancellations. | [PDF](sparse_chain_complexity/paper.pdf) · [TeX](sparse_chain_complexity/paper.tex) |
| 120 | [Powering low-rank perturbations of scalar matrices](sharp_matrix_powering_laws/README.md) | Trace differentiation extends the perturbation-power lower bound to arbitrary explicit factors of bounded width. | [PDF](sharp_matrix_powering_laws/paper.pdf) · [TeX source](sharp_matrix_powering_laws/paper.tex) |
| 121 | [Rank-adaptive recovery of a matrix chain](low_rank_product_research/README.md) | Uses a Wronskian rank condenser to recover low-rank products despite cancellations among dense factors. Separates skeleton and dense output costs. | [PDF](low_rank_product_research/paper.pdf) · [TeX](low_rank_product_research/paper.tex) |
| 122 | [Rigidity of optimal linear product sketches](matrix_sketch_rank_2026-12-03/README.md) | Characterizes measurement spaces minimizing the cost of linear sketches of a matrix product. Gives entropy-sensitive bounds for coordinate patterns. | [PDF](matrix_sketch_rank_2026-12-03/paper.pdf) · [TeX](matrix_sketch_rank_2026-12-03/paper.tex) |

See also [158 · Logarithmic savings in heterogeneous batches](../../tensors/rank-and-data-movement/heterogeneous_matrix_batches/paper.pdf).

## Further results · 266

The power-series study treats polynomial coefficients, composition and inversion. For fixed chains with a small final rank, use Study 121.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 266 | [Power-series composition and polynomial matrix circuits](power_series_polynomial_matrix_complexity/README.md) | Two-scale Taylor expansion and Frobenius circuits give different composition bounds by characteristic. The polynomial matrix results compare multiplication, inversion and determinant costs over arbitrary fields. | [PDF](power_series_polynomial_matrix_complexity/power_series_polynomial_matrix_complexity.pdf) · [TeX](power_series_polynomial_matrix_complexity/power_series_polynomial_matrix_complexity.tex) |
| 314 | [A scalar output from tied attention layers](attention-loss/README.md) | For tied softmax residual layers, a final token forces every reachable layer. Counts depend on the mask and the rational rank of inverse temperatures. Joint Hessians recover simultaneous products from one trajectory. | [PDF](attention-loss/papers/attention_loss_complexity.pdf) · [TeX](attention-loss/papers/attention_loss_complexity.tex) |
| 361 | [Gated attention, ridge regression and conic optimization](attention_learning_optimization_complexity/README.md) | Segment products handle zero decay gates. Compare gated attention with tied softmax, then follow ridge regression, leave-one-out residuals and interior-point costs. See the parameter checks below. | [PDF](attention_learning_optimization_complexity/attention_learning_optimization_complexity.pdf) · [TeX](attention_learning_optimization_complexity/attention_learning_optimization_complexity.tex) · [Verifier](attention_learning_optimization_complexity/verify_attention_learning_optimization_complexity.py) |
| 363 | [Polynomial matrix bases, multivariate series and Sylvester systems](polynomial_matrix_multivariate_sylvester_complexity/README.md) | Popov and Hermite forms, approximant and kernel bases, composition in several variables, Cauchy-like matrices and singular Sylvester and Stein systems. | [PDF](polynomial_matrix_multivariate_sylvester_complexity/polynomial_matrix_multivariate_sylvester_complexity.pdf) · [TeX](polynomial_matrix_multivariate_sylvester_complexity/polynomial_matrix_multivariate_sylvester_complexity.tex) · [Verifier](polynomial_matrix_multivariate_sylvester_complexity/verify_polynomial_matrix_multivariate_sylvester.py) |

Studies 118 and 314 share one paper. Start with 314 for tied layers and exponential depth, or 118 for the variable-label loss and its Hessian. Compare the [entropy paper](../../computation-and-information/models-and-reductions/entropy_pressure/README.md) for logarithm counts.

## Reading the applications of rectangular products

- **Attention and learning.** Compare [Studies 118 and 314](attention-loss/README.md) on softmax layers with [Study 361](attention_learning_optimization_complexity/README.md) on gated causal products. The latter also computes ridge leverage scores and leave-one-out residuals. Its verifier imports NumPy and SymPy. Catalog Input 1.2 uses $q=(H(\theta)+\theta\ln9)/\ln4$ with natural logarithms. The verifier tests conservative rounding for the three operating points. See [the overview, page 178](../../complexity-overview.pdf#page=178) for the limits of the sparse-query and optimization claims.
- **Polynomial matrices.** Start with [Study 266](power_series_polynomial_matrix_complexity/README.md) for the basic circuit costs. [Study 363](polynomial_matrix_multivariate_sylvester_complexity/README.md) studies normal forms and multivariate series. The unweighted Hermite staircase counts coefficient writes. Independent superdiagonal weights give a separate scalar circuit lower bound. See [page 180](../../complexity-overview.pdf#page=180) for the field assumptions. Compare the order bases in [Study 362](../../algebra-and-transforms/algebra-multiplication/ore_holonomic_pade_complexity/README.md) for a different scalar reduction.

## Related topics

[Rectangular products and graph speedups](../matrix-algorithms/README.md) · [Graph structure and matrix algorithms](../graph-matrices/README.md) · [Spectral invariants and matrix functions](../matrix-functions/README.md) · [Sparse and structured linear algebra](../sparse-matrix-functions/README.md) · [Tensors, matrices and data movement](../../tensors/rank-and-data-movement/README.md)
