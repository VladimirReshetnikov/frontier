# Tensors, matrices and data movement

[Complexity theory](../../README.md) · [Tensor rank and conversion](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Source archive dates](../../../REGISTRY.md)

Identify the resource being charged. The papers cover tensor rank, arithmetic operations, word and bit costs, and transfers between memory levels. For joint rather than separate rectangular products, see [matrix batches](matrix-batches/matrix_batches.pdf).

## Papers

The numbers match the [overview](../../complexity-overview.tex). Follow a title for supporting programs and data.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 12 | [Minimum cuts localize contraction costs](cuts_and_circuits/README.md) | Locate contraction costs in a tensor network using cuts. | [PDF](cuts_and_circuits/cuts_and_circuits.pdf) · [TeX](cuts_and_circuits/cuts_and_circuits.tex) |
| 13 | [How much rank can a flattening miss?](odd_tensor_rank/README.md) | Estimate the loss from flattening odd-order tensors. | [PDF](odd_tensor_rank/odd_tensor_rank.pdf) · [TeX](odd_tensor_rank/odd_tensor_rank.tex) |
| 14 | [Bilinear transforms read by a finite automaton](local_bilinear/README.md) | Compute regular-language restrictions on a family of bilinear maps. | [PDF](local_bilinear/local_bilinear.pdf) · [TeX](local_bilinear/local_bilinear.tex) |
| 15 | [When local rank loss cancels the Fourier overhead](singular_tensor_transforms/README.md) | Determine when rank loss offsets Fourier costs. | [PDF](singular_tensor_transforms/singular_tensor_transforms.pdf) · [TeX](singular_tensor_transforms/singular_tensor_transforms.tex) |
| 16 | [Rank as a third matrix dimension](matrix_decompositions_pseudoinverse/README.md) | Use rank-sensitive PLUQ and pseudoinverse estimates, including the optimum square saving. | [PDF](matrix_decompositions_pseudoinverse/matrix_decompositions_pseudoinverse.pdf) · [TeX](matrix_decompositions_pseudoinverse/matrix_decompositions_pseudoinverse.tex) |
| 17 | [How often must a matrix leave fast memory?](euclidean_io_complexity/README.md) | Compare block transfers, packed rectangular tiles and cache-oblivious multiplication. | [PDF](euclidean_io_complexity/euclidean_io_complexity.pdf) · [TeX](euclidean_io_complexity/euclidean_io_complexity.tex) |

## Tensor rank and rectangular batches · 154–160

Compare direct sums and products, restrictions on block dimensions and geometric bounds. The single-matrix and memory models remain in studies 12 to 17.

**Reading order.** The circumradius argument leads to the planar three-cluster study. The heterogeneous batch paper is followed by the sharper leading constant in the game and batching paper. The bounded-dimension classification is closely related to study 15.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 154 | [Circumradius bounds for rectangular tensors](circumradius_law_2026-12-02/README.md) | The circumdiameter gives the optimal Euclidean spectral lower bound. Acute formats beat all flattenings. | [PDF](circumradius_law_2026-12-02/paper.pdf) · [TeX](circumradius_law_2026-12-02/paper.tex) |
| 155 | [Three clusters for planar spectral placements](tensor_three_cluster_research/README.md) | Resolves the planar odd-order question from the circumradius paper and gives algorithms for general weighted formats. | [PDF](tensor_three_cluster_research/paper.pdf) · [TeX](tensor_three_cluster_research/paper.tex) |
| 156 | [Bounded-dimension tensor transforms](tensor-transform-classification/README.md) | Binary transform bounds extend to bounded local dimension and robust batches. A further classification allows singular factors without zero columns. | [PDF](tensor-transform-classification/paper.pdf) · [TeX](tensor-transform-classification/paper.tex) · [Shared files](../../../source-manifests/bundles/ProveIt_Asymptotic_Complexity_2026-12-01/README.md) |
| 157 | [Asymptotic rank of matrix multiplication sums](asymptotic_sum_formula/README.md) | A common curved-simplex optimization measures savings from batching different rectangular matrix products. | [PDF](asymptotic_sum_formula/paper/paper.pdf) · [TeX](asymptotic_sum_formula/paper/paper.tex) |
| 158 | [Logarithmic savings in heterogeneous batches](heterogeneous_matrix_batches/README.md) | Quantifies logarithmic batching gains and gives a deterministic approximation scheme using a universal price grid. | [PDF](heterogeneous_matrix_batches/paper.pdf) · [TeX](heterogeneous_matrix_batches/paper.tex) |
| 159 | [Rank savings in heterogeneous Kronecker products](sharp_kronecker_rank_law/README.md) | Gives the three regimes of attainable Kronecker-product savings and identifies a penalty from genuine direct sums. | [PDF](sharp_kronecker_rank_law/paper.pdf) · [TeX](sharp_kronecker_rank_law/paper.tex) |
| 160 | [Rectangular obstructions to the triple product property](matrix_multiplication_obstructions/README.md) | Connects reciprocal triangle inequalities for rectangular exponents with group-theoretic obstructions to matrix multiplication. | [PDF](matrix_multiplication_obstructions/Matrix%20Multiplication%20Obstructions.pdf) · [TeX](matrix_multiplication_obstructions/matrix_multiplication_obstructions.tex) |

See also [252 · Mean-payoff games and sharp batch amortization](../../games-and-optimization/games/mean-payoff-certificates/research.pdf).

## Rectangular batches

[Study 11 · How far matrix batch costs depart from additivity](matrix-batches/README.md) · [PDF](matrix-batches/matrix_batches.pdf) · [TeX](matrix-batches/matrix_batches.tex) · The joint cost, extremal shapes and stability estimates for batches appear in Study 11. The paper keeps its original overview number.

## Related topics

[Tensor network contraction](../networks/README.md) · [Graph tensors and shared resources](../graph-tensors/README.md) · [Tensor conversion rates and decision problems](../conversion/README.md) · [Coarsening and tensor spectra](../coarsening/README.md) · [Product correction, chains and powering](../../matrices/matrix-products/README.md) · [Fourier algorithms and convolution](../../algebra-and-transforms/fourier-algorithms/README.md)

[Fourier algorithms and convolution](../../algebra-and-transforms/fourier-algorithms/README.md) · [Boolean and arithmetic circuits](../../computation-and-information/circuits/README.md) · [Graph algorithms and exact counting](../../counting/graph-algorithms/README.md)
