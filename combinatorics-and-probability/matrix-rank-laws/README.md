# Rank and nullity laws over finite fields

[Combinatorics and probability](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

These papers ask what random matrix ranks reveal under compression, changes of coordinates or selection of principal submatrices. The binary orthogonal case gives two applications to labelled self-dual codes.

## Papers and reading order

Begin with rank mixing and compressed observations. Compare the simplex of rank laws after k queries with the Grassmannian examples of hidden bias. In the binary orthogonal model, extreme nullity controls erasures and pair swaps address sampling bias. The symplectic result allows growing radicals.

| Study and reading guide | Research question and result | Files |
| --- | --- | --- |
| [Return probabilities and mixing of finite-field matrix ranks](grassmann_return_mixing/README.md) | For positive-type laws of linear group actions, a sharp Grassmann incidence bound controls subspace containment by excess return probabilities. Bounded relative excess returns give total variation error O_q(q^(-(n−m)/2)) from the uniform nullity law for an m by m compression in dimension n > m. | [PDF](grassmann_return_mixing/return_mixing.pdf) · [TeX](grassmann_return_mixing/return_mixing.tex) |
| [Random pair swaps for uniform self-dual codes](pair_swap_universality/README.md) | Independently swapping t prescribed coordinate pairs in a systematic binary self-dual code drawn from a uniform orthogonal matrix removes the sampling bias exactly when t tends to infinity. Within this scheme the optimal number of additional random bits grows logarithmically in inverse error. | [PDF](pair_swap_universality/paper.pdf) · [TeX](pair_swap_universality/paper.tex) |
| [Poisson extremes of binary orthogonal submatrix nullities](orthogonal-poisson/README.md) | For a uniform binary orthogonal matrix of size n = r²+t with fixed integer t, the number of complementary pairs of principal submatrices with nullity at least r has a Poisson limit. The maximum nullity is asymptotically r or r−1, which gives the critical law for matched erasures in systematic self-dual codes. | [PDF](orthogonal-poisson/orthogonal_poisson.pdf) · [TeX](orthogonal-poisson/orthogonal_poisson.tex) · [Shared files](../../source-manifests/bundles/proveit_threshold_results_2026-11-28/README.md) |
| [Rank camouflage on finite Grassmannians](rank_camouflage/README.md) | For m-dimensional subspaces of an n-dimensional space with n at least 2m, the maximum family whose cross-compressions have uniform rank laws but whose self-compressions are biased equals the number of m-spaces minus the number of (m−1)-spaces. The bound assumes a positive-type law on invertible maps and matching lower kernel moments. | [PDF](rank_camouflage/rank_camouflage.pdf) · [TeX](rank_camouflage/rank_camouflage.tex) |
| [A rank-sensitive Fourier bound for compressed matrix laws](rank_profile_grh_2026-11-28/README.md) | Gaussian-binomial fixed-space moments or frame collisions control the full distribution of a matrix block, with a sharp rank-dependent constant over the binary field. The filtered symplectic application is unconditional, while the construction from two filtered primes uses Dirichlet GRH. | [PDF](rank_profile_grh_2026-11-28/paper.pdf) · [TeX](rank_profile_grh_2026-11-28/paper.tex) |
| [Study 311 · Rank ambiguity after adaptive matrix queries](rank_query_rigidity/README.md) | For a random finite-field map uniform on each set of k independent inputs, the possible nullity laws form a simplex with an exact total variation diameter. In the square case two extremal laws give identical transcripts for up to k adaptive classical queries and separate perfectly at k + 1. | [PDF](rank_query_rigidity/paper.pdf) · [TeX](rank_query_rigidity/paper.tex) |
| [Symplectic compressions with growing radicals](symplectic_universality/README.md) | At fixed field size and even total frame dimension with fixed critical offset, two cross-dimension slacks control the distance from the nondegenerate limiting profile. When both tend to infinity the same profile holds even if both radicals grow unboundedly, including in characteristic two. | [PDF](symplectic_universality/paper.pdf) · [TeX](symplectic_universality/paper.tex) |

## See also in other topics

- [Study 307 · Noisy alternating pairings and graph recovery](../../complexity-theory/computation-and-information/query-complexity/optimal_noisy_tensor_polynomial_recovery/README.md) · [PDF](../../complexity-theory/computation-and-information/query-complexity/optimal_noisy_tensor_polynomial_recovery/paper.pdf) · [TeX](../../complexity-theory/computation-and-information/query-complexity/optimal_noisy_tensor_polynomial_recovery/paper.tex) · [Queries, testing and Boolean degree](../../complexity-theory/computation-and-information/query-complexity/README.md)

## Related topics

[Schur powers, interpolation and code distance](../schur-products/README.md) · [Spanning by translates and cyclic coverings](../translate-selection/README.md) · [Testing dependence in symplectic graph observations](../symplectic-observations/README.md) · [Queries, testing and Boolean degree](../../complexity-theory/computation-and-information/query-complexity/README.md)
