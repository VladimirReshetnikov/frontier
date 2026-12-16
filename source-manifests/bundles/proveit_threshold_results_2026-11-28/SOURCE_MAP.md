# Repository inputs and new conclusions

## Pinned snapshot

Repository: <https://github.com/VladimirReshetnikov/ProveIt>

Commit: `22cb158b557d0da140ca73059e58aeb3e887f832`

Research subtree: `Analysis/GeneralizedRiemannHypothesis/`

The working source inventory includes 32 TeX section files from the consolidated article and text extracted from 63 incoming ZIP archives. This inventory supported targeted searches and close reading of relevant sections; it is not a claim that every page or every proof was independently verified. The accompanying JSON inventories record hashes and paths.

## Matrix paper

Primary source:
<https://github.com/VladimirReshetnikov/ProveIt/blob/22cb158b557d0da140ca73059e58aeb3e887f832/Analysis/GeneralizedRiemannHypothesis/Article/sections/cmp.tex>

| Input or question | Role in the new paper |
| --- | --- |
| `spn:lem:fibre`, `spn:eq:fibre-bounds` | Regular-frame orbit method and nearly uniform Gram-fibre counts; needed proofs are reproduced in the note. |
| `spn:eq:comp` | Complementary principal submatrices have equal nullity. |
| `spn:eq:overlap` | Two-support witness estimate; the note provides the counting proof in the form used. |
| `spn:thm:threshold` | Location of the maximum; sufficient estimates are proved in the note. |
| `spn:q:binary`, critical-window portion | Resolved by the Poisson limit and the explicit two-point law at n = r² + t. |
| `spn:q:binary`, separate fixed-gap product portion | Not addressed. |

New arguments: Fourier mixing of masked Gram sums; a projection-defect bound for common relations; uniform cluster factorization, including the all-ones exception; and a multiscale bound on the total contribution of clustered factorial-moment tuples.

Applications proved directly in the note: erasure ambiguity for `C_Q = {(x,Qx)}` and the entropy formula `H(A_S) = n − 2 dim ker Q[S]` for its uniform code state. These conclusions concern this ensemble and these matched coordinate cuts, not arbitrary self-dual codes or arbitrary stabilizer states.

All of this paper is independent of RH and GRH.

## Fourier-sampling paper

Primary source:
<https://github.com/VladimirReshetnikov/ProveIt/blob/22cb158b557d0da140ca73059e58aeb3e887f832/Analysis/GeneralizedRiemannHypothesis/Article/sections/chz.tex>

| Input or question | Role in the new paper |
| --- | --- |
| `rec:thm:blur` | Existing exponential-strip recovery threshold; motivation and comparison. |
| `rec:cor:blurend` | Existing uniqueness with polynomial discounts at the critical exponential moment; strictly extended here. |
| `rec:lem:blurspec` | Fourier atoms of primitive Dirichlet zero measures; used only in the GRH application. |
| Closing question on critical weights in `chz:sec:open` | Answered for the complete logarithmic-power family, and for the next logarithmic family away from the equality case. |

New arguments: inward analytic changes of variable that preserve divergent sums over prime zeros, a canonical product over prime powers with a specific damping factor, a contour estimate retaining the leading constant, and positive probability-law constructions with arbitrary finite moment matching.

Established external inputs: the Blaschke condition (proved in the note from Jensen's formula), elementary prime counting, the prime number theorem in arithmetic progressions, uniqueness of Fourier transforms of finite measures, and the arithmetic explicit formula. The note cites primary mathematical expositions or papers for these inputs.

Unconditional conclusions: both sampling thresholds and all positive counterexamples. GRH-dependent conclusions: recovery and ambiguity of finite mixtures of real Dirichlet zero-ordinate measures. The character family is finite and consists of distinct primitive characters.

Not resolved: the exact constant-equality case C = π/2 in the second logarithmic family, all other slowly varying weights, or stable recovery from finite noisy data.

## Novelty boundaries

The two papers are presented as new research developments from the inspected snapshot. An external priority search is recorded separately. No claim is made that the search exhausts all publications, equivalent formulations, or unpublished work. No classical named conjecture is claimed solved beyond the precisely stated repository questions and weight families.
