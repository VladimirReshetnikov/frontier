# Spanning by translates and cyclic coverings

[Combinatorics and probability](../README.md) · [Library](../../README.md) · [Source dates](../../REGISTRY.md)

Given moment bounds for a linear map and a finite group action, how much dimension can a prescribed number of translates span? Coordinate subspaces turn the missing dimension into the number of uncovered points in a cyclic group.

## Papers and reading order

Begin with the moment bounds for a fixed number of translates. Compare cyclic examples with sampling without replacement, then study erasures. The covering result counts shift runs to sharpen the loss in prime cyclic groups.

| Study and reading guide | Research question and result | Files |
| --- | --- | --- |
| [Optimal span of a fixed number of translates](grh_optimal_translate_spanning/README.md) | Under near-isometry and second-moment bounds, clipping the singular values yields a rank guarantee of R(1−(1−L/R)^t) for t translates, with L and R determined by the two defects. Cyclic examples match the bound to lower order at fixed t. | [PDF](grh_optimal_translate_spanning/optimal_translate_spanning.pdf) · [TeX](grh_optimal_translate_spanning/optimal_translate_spanning.tex) |
| [Erasing translated subspaces under a spectral gap](grh_spectral_erasure_2026-11-28/README.md) | For a translated family spanning dimension r, deleting a fraction δ below one leaves dimension at least r(1−δ)/(1−λδ), where λ is the gap of a normalized overlap operator. Equality cases and examples quantify how much erasure can remove a block of dimensions. | [PDF](grh_spectral_erasure_2026-11-28/spectral_erasure.pdf) · [TeX](grh_spectral_erasure_2026-11-28/spectral_erasure.tex) |
| [Sharp translate selection and cyclic coverings](translate_selection/README.md) | Two moment assumptions give the optimal dimension-independent fraction spanned by a fixed number of translates, with cyclic examples attaining the limiting bound. Counting runs of shifts in prime cyclic groups reduces the second-order loss in a covering construction from 7 log log k to 2 log log k plus a bounded term. | [PDF](translate_selection/translate_selection.pdf) · [TeX](translate_selection/translate_selection.tex) |

## Related topics

[Rank and nullity laws over finite fields](../matrix-rank-laws/README.md) · [Positive filters with prescribed transform zeros](../../analysis/positive-filters/README.md) · [Spectra and walks on Cayley graphs](../cayley-graphs/README.md) · [Equitable partitions and singular values of bipartite graphs](../spectral-design/README.md)
