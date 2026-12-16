# Contribution and prior-work boundary

## Proposed result

The research claim is the exact geometry and diameter of a finite Gaussian-moment fiber: an optimal finite-support comparison coefficient; a complete explicit simplex for the moments of a uniform rectangular matrix; its exact total-variation diameter; and identification of two classical linearized-polynomial ensembles as an attaining pair. The matrix interpretation describes the rank-law projection of the k-good distribution polytope, not that full polytope.

The error-in-moments inequality is a quantitative companion. The adaptive-query interpretation follows directly from k-goodness; it is not presented as a separately new oracle or coding theorem. The results are unconditional and use an intermediate kernel-counting idea from the supplied GRH development.

## Established ingredients

- Gaussian-binomial inversion, q-moment determinacy, and alternating q-Bonferroni estimates are established. See A. N. Alekseichuk, *On the uniqueness of the moment problem in the class of q-distributions* (1998), DOI https://doi.org/10.4213/dm406.
- Yue Xu and Xiuwu Zhu, *Asymptotic independence of class-group 4-ranks in correlated pairs of imaginary quadratic fields*, arXiv:2608.00387v1, Section 4.1 and Theorem 4.3, provides quantitative truncated Gaussian-binomial inversion. The quadratic decay exponent alone is not a novelty claim. Author text: https://xiuwuzhu.com/pub/joint.pdf.
- K-good random matrices and their relationship with minimum-support MRD distributions are established in Shengtian Yang and Thomas Honold, *Good random matrices over finite fields* (2012), DOI https://doi.org/10.3934/amc.2012.6.203.
- Delsarte's rank-metric framework, Gabidulin's linearized-polynomial construction, and Moore interpolation are established. See DOI https://doi.org/10.1016/0097-3165(78)90015-8 and https://www.mathnet.ru/eng/ppi967.

## Comparison with the inspected ProveIt corpus

All repository comparisons use commit `06f515036a46eec66ed1302fd297899c1359391e`.

`Lean/grh/src/New/Spanning/SecondMoment/PositiveType.lean` contains `New.re_sum_addChar_dotProduct_mul_le`, `New.card_le_card_filter_vecMul_eq_zero`, and `New.card_mul_sum_det_eq_zero_le`. The relevant idea is that counting objects inside a kernel gives bounds stronger than viewing singularity as an isolated event.

`Article/sections/cmp.tex` already contains the ordered-frame coefficient estimate (`spn:lem:positive-coefficient`), full matrix-law comparison (`spn:thm:tv`), and factorial kernel moments (`spn:thm:factorial-kernel`). Those results are credited as predecessors and are not repackaged as new here.

The exact archive path for the motivating question is:

`Analysis/GeneralizedRiemannHypothesis/docs/incoming/grassmann_return_mixing.zip`

Its member `return_mixing.tex`, final item under **Further research questions**, asks for optimal truncation error when only low-dimensional returns are controlled. The present theorem answers the associated finite-moment information question. It does not verify the source's particular arithmetic family against a new stabilizer hypothesis or claim a shortening of the GRH proof.

The duplication check covered selected current Article sections and approximately thirty incoming research archives, including the Grassmann return and symplectic compression reports. The inspected material did not supply the combined explicit simplex and exact finite diameter formulation proved here. Full paths, exact source identifiers, immutable URLs, and byte hashes are recorded in `source_map.json`.

## Priority and verification limits

This was a targeted source and literature comparison, not an exhaustive worldwide priority search. The phrase **proposed contribution** is intentional. The correctness of the finite theorem is supported by the mathematical proof, independent proof review, and exact finite checks; those do not establish historical originality.

No fresh Lean compilation of this theorem or kernel replay of the supplied GRH development was performed. RH and GRH are not assumptions of the new finite-field theorem.
