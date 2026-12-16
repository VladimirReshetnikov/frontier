# Graph algorithms and exact counting

[Complexity theory](../README.md) · [Theorem overview](../complexity-overview.pdf) · [Source archive dates](../../REGISTRY.md)

Choose the class that must remain after vertex deletion. For paths and tours, distinguish finding a witness, listing distinct weights and counting every object. The bounded-degree and split papers share a vertex-cover routine and the signed [Hamming-layer method](../sat/layer_count/README.md).

## Papers

The numbers match the [overview](../complexity-overview.tex). Follow a title for supporting programs and data.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 24 | [Deletion to prescribed degrees and vertex covers](bounded_degree_counts/README.md) | Use active incidences or a sparse Hamming layer to count signed deletions at fixed degree caps. | [PDF](bounded_degree_counts/bounded_degree_counts.pdf) · [TeX](bounded_degree_counts/bounded_degree_counts.tex) |
| 25 | [Counting every deletion that breaks all cycles](feedback_sets/README.md) | Count all feedback vertex sets, with signed weights and long-path compression. | [PDF](feedback_sets/feedback_sets.pdf) · [TeX](feedback_sets/feedback_sets.tex) |
| 26 | [Pseudoforests and the bicircular Tutte polynomial](pseudoforests/README.md) | Compute bicircular Tutte and induced pseudoforest coefficients in polynomial space. | [PDF](pseudoforests/pseudoforests.pdf) · [TeX](pseudoforests/pseudoforests.tex) |
| 27 | [Split partitions, deletion counts and coloring](split_polar_counts/README.md) | Count each deletion once. For coloring, compare sparsity with the number of distinct outside profiles (neighborhood and color list). | [PDF](split_polar_counts/split_polar_counts.pdf) · [TeX](split_polar_counts/split_polar_counts.tex) |
| 28 | [Paths, cycles and excess over shortest distance](long_paths/README.md) | Find paths and cycles by length or by excess over shortest distance. | [PDF](long_paths/long_paths.pdf) · [TeX](long_paths/long_paths.tex) |
| 29 | [Distinct tour costs on arbitrary digraphs](tour_spectra/README.md) | Enumerate distinct Hamiltonian tour costs and witnesses without matrix structure. | [PDF](tour_spectra/tour_spectra.pdf) · [TeX](tour_spectra/tour_spectra.tex) |
| 30 | [Permanents and tours in dense structured matrices](dense_counts/README.md) | Get multiplicities for structured tours, or use simultaneous transfers to count matchings. | [PDF](dense_counts/dense_counts.pdf) · [TeX](dense_counts/dense_counts.tex) |

## Related topics

[SAT, Max-SAT and circuit counting](../sat/README.md) · [Spectra of oriented Cayley graphs](../../combinatorics-and-probability/cayley-graphs/README.md) · [Tensors, matrices and data movement](../tensors/README.md)
