# Novelty and source audit

**Date:** 29 November 2026.  
**Pinned repository:** `VladimirReshetnikov/ProveIt`, commit `a385421fbe12f2b79297ad0fd97522313ce7b692`.

## Scope of the repository comparison

The research session inventoried all **92 incoming ZIP archives** in `Analysis/GeneralizedRiemannHypothesis/docs/incoming` at the pinned commit. Searchable text was extracted from 91 archives; `positive_filters.zip` contains only `positive_filters.pdf` and therefore contributed no TEX/Markdown/text payload to that extraction. The article snapshot contains **32 section TEX files**, together with `remarkable-results.tex` and the article README.

Local text searches covered the article and the extracted incoming material for the pair-swap construction, information transversals, random orthogonal graph codes, uniform self-dual codes, and total variation comparisons. No duplicate of the proposed pair-swap mixing theorem was found. This was a targeted source comparison, not an assertion that every theorem in the repository was independently verified.

The directly relevant sources were read in detail:

- `Article/sections/cmp.tex`, especially finite-field frame counts, orthogonal-compression kernel moments, and the symplectic sampling discussion.
- `docs/incoming/proveit_threshold_results_2026-11-28.zip`, specifically the extracted `proveit_threshold_results/orthogonal_poisson/orthogonal_poisson.tex`. Its orthogonal graph-code setting motivates transfer to the full uniform binary self-dual-code ensemble.

The new proof rederives the needed regular-frame count and uses only single-support kernel moments. It does not import the incoming report's multi-support Poisson assertion.

## Proposed contribution

The proposed new result is the following quantitative equivalence of ensembles:

1. Start with a uniformly random `n x n` binary orthogonal matrix and its systematic self-dual graph code.
2. Fix **any** `t` of the `n` coordinate pairs, and swap the two coordinates in each allowed pair independently with probability one half. Leave the other pairs fixed.
3. The resulting distribution on the entire labelled self-dual-code space is within `8 (sqrt(3)/2)^t sqrt(1+2^(t-n))`, hence within `8 sqrt(2) (sqrt(3)/2)^t`, in total variation of uniform.
4. Along sequences with `n` tending to infinity, the distance tends to zero **exactly when `t` tends to infinity**. For fixed `t`, the limiting lower bound `1-prod_{j=t+1}^infinity(1-2^-j)` prevents convergence to uniform.
5. For each fixed `t`, the exact limiting total variation is an explicit finite sum over all binary `t x t` matrices, using their numbers of nonsingular principal minors. The first values are `1-gamma`, `1-3 gamma/2`, and `(13-21 gamma)/16` for `t=0,1,2`.

The proof provides an exact likelihood in terms of the number of allowed information transversals, an exact second-moment formula, and a uniform principal-minor estimate. The necessity argument counts isotropic subspaces supported on the untouched output coordinates and compares their moments to rectangular independent binary matrices; a separate two-moment calculation supplies a finite lower bound. The number of permitted pair swaps may diverge arbitrarily slowly; no positive proportion of the pairs needs to be used. Consequently every statistic invariant under the allowed pair swaps has asymptotically the same law in the graph ensemble and the uniform self-dual-code ensemble, with one explicit bound valid for all such statistics.

The classical orthogonal parametrization, the self-dual mass formula, and uniform group-orbit sampling are **not** claimed as new. The new result is not described as the first sampler for self-dual codes.

## Literature comparison

### Gerald J. Janusz (2007)

*Parametrization of self-dual codes by orthogonal matrices*, Finite Fields and Their Applications **13** (2007), 450--491. DOI: [10.1016/j.ffa.2006.05.001](https://doi.org/10.1016/j.ffa.2006.05.001).

The publisher abstract and indexed article text were inspected. This work proves that the full orthogonal group `O(2n,2)` acts transitively on binary self-dual codes, describes stabilizers and double cosets, and recovers the mass count. It already supplies the classical group-action basis for exact uniform sampling. The present claim instead concerns the bias of the half-size orthogonal graph chart, its removal by independent swaps within any diverging number of prescribed coordinate pairs, and the necessity of that divergence.

### K. Ishizuka (2026)

*Uniform sampling of linear codes with prescribed hull dimension*, [arXiv:2611.03578v2](https://arxiv.org/abs/2611.03578v2), especially Sections 3.2 and 4 as cited in the pinned repository's bibliography.

The repository cites this work for form-prescribed sampling. That sampling framework is prior work and is not the novelty claim here. The proposed theorem supplies a specific comparison between the systematic orthogonal graph ensemble and the full labelled binary self-dual ensemble, via the information-transversal likelihood and an explicit total variation estimate.

### Other relevant sampling work

Martin R. Albrecht, Benjamin Bencina, and Russell W. F. Lai, *Algorithms for Sampling Self-Orthogonal and Totally Self-Orthogonal Codes in Odd Characteristic*, [arXiv:2610.08664](https://arxiv.org/abs/2610.08664), 6 October 2026. Its abstract describes exact uniform sampling with prescribed hull data in odd characteristic. The binary pair-swap result does not claim to solve the general characteristic-two hull-and-type problem discussed in that work.

## Assessment and limits

Targeted web searches using binary self-dual codes, information sets and transversals, orthogonal matrices, systematic ensembles, and total variation did not locate the same pair-swap mixing result. The exact formulation also was not found in the inspected repository text.

**Literature-wide priority is not certified.** The theorem should be evaluated on its precise statement and proof. It is an unconditional coding-theory result arising from methods in the supplied repository; it is not a claimed resolution of a famous open conjecture, a new proof of RH, a security claim, or a Lean-verified theorem.
