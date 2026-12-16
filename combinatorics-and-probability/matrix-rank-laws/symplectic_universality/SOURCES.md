# Source provenance

Repository: https://github.com/VladimirReshetnikov/ProveIt

Inspected paths under `Analysis/GeneralizedRiemannHypothesis/` (main branch, 28 November 2026):

- [`Lean/grh/src/New/Spanning/SecondMoment/PositiveType.lean`](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/New/Spanning/SecondMoment/PositiveType.lean), Git blob `4d2620aa4016da421f523e453ab1b340c780cdec`. Relevant lemmas: `New.re_sum_addChar_dotProduct_mul_le`, `New.card_mul_sum_det_eq_zero_le`. Method: finite additive-character orthogonality for controlling singular compressions under positive-type weights.
- [`Lean/grh/GUIDE.md`](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/GUIDE.md), Git blob `c0dd5155ee6cd7acd7f3b2e24e4bc2993561a0ab`.
- [`docs/guide/README.md`](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/docs/guide/README.md), Git blob `c45e4c5a6fec73ca53fd336f11cdedd9555fcca1`.
- [`Article/sections/cmp.tex`](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Article/sections/cmp.tex), Git blob `5c573a478a5b1863a3892a4e07cf2ef2df99fe09`. Relevant labels: `spn:thm:complete-law`, `spn:lem:gram-monotone`, `spn:thm:offset-profile`, `spn:q:symplectic`.

The blob hashes identify file contents, not repository commits. The hyperlinks track main and may change. The paper rederives the inherited likelihood and rank-walk formulas for completeness; new components are the conditional Gaussian-binomial inversion for the uniform triple law, the Fourier estimate for a random restriction of a degenerate form with added Gram noise, and the resulting cross-slack universality theorem.

Related literature inspected: Fulman & Goldstein (2015), DOI 10.1214/13-AOP889; Jimmy He (2020), DOI 10.5802/alco.131. These establish related rank-distribution and symplectic-walk results, but are not used as unproved inputs. No claim of exhaustive literature priority is made.
