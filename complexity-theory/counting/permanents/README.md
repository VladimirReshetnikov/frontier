# Permanents and Hamiltonian sums

[Complexity theory](../../README.md) · [Exact and approximate counting](../README.md) · [Theorem overview](../../complexity-overview.pdf) · [Overview source](../../complexity-overview.tex) · [Registry](../../../REGISTRY.md)

Start with sparse corrections to low-rank matrices. Compare global sparsity, feedback edges and block structure. For dense positive matrices look for spectral and balancing conditions.

**Reading order.** Begin with sparse-plus-low-rank permanents, then Hamiltonian sums by sparse entries, feedback edges and individual blocks. Cycle profiles and path distributions give other outputs. For spectral estimates read the initial paper before the no-exceptions version.

Study numbers follow [Part V of the overview](../../complexity-overview.tex). Each title opens its package. The file links open the individual paper.

| Study | Problem | What to look for | Files |
| --- | --- | --- | --- |
| 198 | [Sparse-plus-low-rank permanents and hafnians](sparse_lowrank_exact_research/README.md) | A cycle-rank kernel and Wick evaluation compute exact permanents and hafnians of dense matrices with structured sparse corrections. | [PDF](sparse_lowrank_exact_research/main.pdf) · [TeX](sparse_lowrank_exact_research/main.tex) |
| 199 | [Hamiltonian sums by sparse entry count](sparse_lowrank_hamiltonian/README.md) | A determinant filter extends sparse-plus-low-rank matching counts to a single cycle. The feedback-rank paper improves the dependence on the sparse part. | [PDF](sparse_lowrank_hamiltonian/main.pdf) · [TeX](sparse_lowrank_hamiltonian/main.tex) |
| 200 | [Hamiltonian sums by feedback edges](hamiltonian_feedback_rank_2026-12-01/README.md) | Tree and corridor compression replace sparse entry count by feedback edge number. The block-local extension further replaces the total by the maximum over blocks. | [PDF](hamiltonian_feedback_rank_2026-12-01/main.pdf) · [TeX](hamiltonian_feedback_rank_2026-12-01/main.tex) |
| 201 | [Hamiltonian sums with block-local sparse corrections](block_local_hamiltonian_2026-12-02/README.md) | Signed exterior messages replace the total feedback-edge count by the maximum over biconnected blocks for sparse-plus-low-rank Hamiltonian counting. | [PDF](block_local_hamiltonian_2026-12-02/paper.pdf) · [TeX](block_local_hamiltonian_2026-12-02/paper.tex) |
| 202 | [Cycle profiles of sparse-plus-low-rank matrices](cycle_profile_research/README.md) | Cycle-space expansion computes the full alpha-permanent polynomial. At fixed rank, evaluating at a fixed positive integer has a better conditional bound than full interpolation. | [PDF](cycle_profile_research/paper.pdf) · [TeX](cycle_profile_research/paper.tex) |
| 203 | [Length distributions for sparse-plus-low-rank paths](ProveIt_Asymptotic_Complexity_2026-12-01/README.md) | An inactive-vertex state extends feedback-rank Hamiltonian counting to all lengths, specified vertices, unranking and weighted sampling. | [PDF](ProveIt_Asymptotic_Complexity_2026-12-01/counting_extensions/paper.pdf) · [TeX](ProveIt_Asymptotic_Complexity_2026-12-01/counting_extensions/paper.tex) |
| 204 | [Local hardness on fixed spectral orbits](spectral_permanent_research/README.md) | An orthogonal filter and Cayley curves establish conditional hardness on fixed spectral orbits. The rotation paper removes the finite exceptional set. | [PDF](spectral_permanent_research/paper.pdf) · [TeX](spectral_permanent_research/paper.tex) |
| 205 | [Every balanced two-point spectrum](spectral_permanent_no_exceptions_2026-12-01/README.md) | A rotation identity removes the exceptions in the fixed-orbit paper, including rational parameters and half-rank projections. | [PDF](spectral_permanent_no_exceptions_2026-12-01/paper.pdf) · [TeX](spectral_permanent_no_exceptions_2026-12-01/paper.tex) |
| 206 | [Hamiltonian cycles in balanced positive matrices](balanced_hamiltonian_permanents/README.md) | The sharp inverse-linear Hamiltonian-to-permanent ratio for positive matrices supports approximation by rejection sampling. See also diagonal scaling and weighted cycle counts. | [PDF](balanced_hamiltonian_permanents/balanced_hamiltonian_permanents.pdf) · [TeX](balanced_hamiltonian_permanents/balanced_hamiltonian_permanents.tex) |
| 207 | [Permanent hardness close to identity](near_identity_permanent/README.md) | A row-balanced auxiliary block transfers permanent hardness to matrices of fixed diagonal near identity. The paper also quantifies the precision required for bit hardness. | [PDF](near_identity_permanent/paper.pdf) · [TeX](near_identity_permanent/paper.tex) |

See also [226 · The permanent on one checkerboard color](../../hardness-and-inference/matching-hardness/checkerboard-permanent/checkerboard.pdf).

## Other papers in these packages

- [Study 156 · Bounded-dimension tensor transforms](ProveIt_Asymptotic_Complexity_2026-12-01/tensor_transform_classification/paper.pdf) in [Tensors, matrices and data movement](../../tensors/rank-and-data-movement/README.md)

## Related topics

[Graph algorithms and exact counting](../graph-algorithms/README.md) · [Integer constraints, flows and matroids](../integer-counting/README.md) · [Partition functions and interaction rank](../partition-functions/README.md) · [Projected counting and sampling](../projected-counting/README.md) · [Matching and spanning tree hardness](../../hardness-and-inference/matching-hardness/README.md)
