# Permanents and Hamiltonian sums

[Complexity theory](../../README.md) · [Exact and approximate counting](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Start with sparse corrections to low-rank matrices. Compare global sparsity, feedback edges and block structure. For dense positive matrices look for spectral and balancing conditions.

**Reading order.** Use the block Hamiltonian paper for sparse entries, feedback edges and block-local bounds. Studies 204–205 treat involutions and more general spectra together.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 198 | [Sparse-plus-low-rank permanents and hafnians](sparse_lowrank_exact_research/README.md) | A cycle-rank kernel and Wick evaluation compute exact permanents and hafnians of dense matrices with structured sparse corrections. | [PDF](sparse_lowrank_exact_research/main.pdf) · [TeX](sparse_lowrank_exact_research/main.tex) |
| 199 | [Hamiltonian sums with sparse perturbations](sparse_lowrank_hamiltonian/README.md) | The global sparse-entry budget is a specialization of the block algorithm. | [PDF](block_local_hamiltonian_2026-12-02/paper.pdf) · [TeX source](block_local_hamiltonian_2026-12-02/paper.tex) |
| 200 | [Feedback edges and Hamiltonian routing](hamiltonian_feedback_rank_2026-12-01/README.md) | Signed routing, edge participation and weighted paths refine the feedback-edge estimate. | [PDF](block_local_hamiltonian_2026-12-02/paper.pdf) · [TeX source](block_local_hamiltonian_2026-12-02/paper.tex) |
| 201 | [Hamiltonian counting by block rank](block_local_hamiltonian_2026-12-02/README.md) | Signed exterior messages replace the total feedback-edge count by the maximum over biconnected blocks for sparse-plus-low-rank Hamiltonian counting. | [PDF](block_local_hamiltonian_2026-12-02/paper.pdf) · [TeX source](block_local_hamiltonian_2026-12-02/paper.tex) |
| 202 | [Cycle profiles of sparse-plus-low-rank matrices](cycle_profile_research/README.md) | Cycle-space expansion computes the full alpha-permanent polynomial. At fixed rank, evaluating at a fixed positive integer has a better conditional bound than full interpolation. | [PDF](cycle_profile_research/paper.pdf) · [TeX](cycle_profile_research/paper.tex) |
| 203 | [Length distributions for sparse-plus-low-rank paths](cycle-length-profiles/README.md) | An inactive-vertex state extends feedback-rank Hamiltonian counting to all lengths, specified vertices, unranking and weighted sampling. | [PDF](cycle-length-profiles/paper.pdf) · [TeX](cycle-length-profiles/paper.tex) · [Shared files](../../../source-manifests/bundles/ProveIt_Asymptotic_Complexity_2026-12-01/README.md) |
| 204 | [Permanent hardness on involutions](spectral_permanent_research/README.md) | Orthogonal involutions give a symmetric instance of the two-point spectrum construction. | [PDF](spectral_permanent_no_exceptions_2026-12-01/paper.pdf) · [TeX source](spectral_permanent_no_exceptions_2026-12-01/paper.tex) |
| 205 | [Permanent hardness on two-point spectra](spectral_permanent_no_exceptions_2026-12-01/README.md) | A rotation identity removes the exceptions in the fixed-orbit paper, including rational parameters and half-rank projections. | [PDF](spectral_permanent_no_exceptions_2026-12-01/paper.pdf) · [TeX source](spectral_permanent_no_exceptions_2026-12-01/paper.tex) |
| 206 | [Hamiltonian cycles in balanced positive matrices](balanced_hamiltonian_permanents/README.md) | The sharp inverse-linear Hamiltonian-to-permanent ratio for positive matrices supports approximation by rejection sampling. See also diagonal scaling and weighted cycle counts. | [PDF](balanced_hamiltonian_permanents/balanced_hamiltonian_permanents.pdf) · [TeX](balanced_hamiltonian_permanents/balanced_hamiltonian_permanents.tex) |
| 207 | [Permanent hardness close to identity](near_identity_permanent/README.md) | A row-balanced auxiliary block transfers permanent hardness to matrices of fixed diagonal near identity. The paper also quantifies the precision required for bit hardness. | [PDF](near_identity_permanent/paper.pdf) · [TeX](near_identity_permanent/paper.tex) |

See also [226 · The permanent on one checkerboard color](../../hardness-and-inference/matching-hardness/checkerboard-permanent/checkerboard.pdf).

## Further results · 293–294

For restricted input families, compare low-rank perturbations of symmetric circulants with prescribed spectra. The elliptic twist application encodes perfect matching counts as densities.

| Study | Problem | Where to start | Files |
| --- | --- | --- | --- |
| 293 | [Permanents of rank-one perturbations of symmetric circulants](circulant-permanents/README.md) | A fixed binary rank-one update encodes the generic permanent via homogeneous components. The generic border lower bound transfers to the permanent and, in even dimensions, the hafnian over characteristic-zero fields. | [PDF](circulant-permanents/circulant.pdf) · [TeX](circulant-permanents/circulant.tex) · [Shared files](../../../source-manifests/bundles/elliptic_ramsey_and_related_results/README.md) |
| 294 | [Perfect matchings as simultaneous twist-rank densities](../../../number-theory/elliptic-ranks/twist-rank-densities/README.md) | Under Goldfeld density, realizes affine binary codes as common twist-rank laws. A fixed elliptic curve array turns the permanent into a weighted rank statistic. | [PDF](../../../number-theory/elliptic-ranks/twist-rank-densities/twist-ranks.pdf) · [TeX](../../../number-theory/elliptic-ranks/twist-rank-densities/twist-ranks.tex) · [Shared files](../../../source-manifests/bundles/twist-ranks-and-split-forests/README.md) |

## Related topics

[Graph algorithms and exact counting](../graph-algorithms/README.md) · [Integer constraints, flows and matroids](../integer-counting/README.md) · [Partition functions and interaction rank](../partition-functions/README.md) · [Projected counting and sampling](../projected-counting/README.md) · [Matching and spanning tree hardness](../../hardness-and-inference/matching-hardness/README.md)
