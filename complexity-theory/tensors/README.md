# Tensors, matrices and data movement

[Complexity theory](../README.md) · [Theorem overview](../complexity-overview.pdf) · [Source archive dates](../../REGISTRY.md)

Identify the resource being charged. The papers cover tensor rank, arithmetic operations, word and bit costs, and transfers between memory levels. For joint rather than separate rectangular products, see [matrix batches](../fourier-algorithms/complexity_results/matrix_batches.pdf).

## Papers

The numbers match the [overview](../complexity-overview.tex). Follow a title for supporting programs and data.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 12 | [Minimum cuts localize contraction costs](cuts_and_circuits/README.md) | Locate contraction costs in a tensor network using cuts. | [PDF](cuts_and_circuits/cuts_and_circuits.pdf) · [TeX](cuts_and_circuits/cuts_and_circuits.tex) |
| 13 | [How much rank can a flattening miss?](odd_tensor_rank/README.md) | Estimate the loss from flattening odd-order tensors. | [PDF](odd_tensor_rank/odd_tensor_rank.pdf) · [TeX](odd_tensor_rank/odd_tensor_rank.tex) |
| 14 | [Bilinear transforms read by a finite automaton](local_bilinear/README.md) | Compute regular-language restrictions on a family of bilinear maps. | [PDF](local_bilinear/local_bilinear.pdf) · [TeX](local_bilinear/local_bilinear.tex) |
| 15 | [When local rank loss cancels the Fourier overhead](singular_tensor_transforms/README.md) | Determine when rank loss offsets Fourier costs. | [PDF](singular_tensor_transforms/singular_tensor_transforms.pdf) · [TeX](singular_tensor_transforms/singular_tensor_transforms.tex) |
| 16 | [Rank as a third matrix dimension](matrix_decompositions_pseudoinverse/README.md) | Use rank-sensitive PLUQ and pseudoinverse estimates, including the optimum square saving. | [PDF](matrix_decompositions_pseudoinverse/matrix_decompositions_pseudoinverse.pdf) · [TeX](matrix_decompositions_pseudoinverse/matrix_decompositions_pseudoinverse.tex) |
| 17 | [How often must a matrix leave fast memory?](euclidean_io_complexity/README.md) | Compare block transfers, packed rectangular tiles and cache-oblivious multiplication. | [PDF](euclidean_io_complexity/euclidean_io_complexity.pdf) · [TeX](euclidean_io_complexity/euclidean_io_complexity.tex) |

## Related topics

[Fourier algorithms and convolution](../fourier-algorithms/README.md) · [Boolean and arithmetic circuits](../circuits/README.md) · [Graph algorithms and exact counting](../graph-algorithms/README.md)
