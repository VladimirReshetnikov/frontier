# Source correspondence

Read via the GitHub connector on 2026-11-28, branch `main` of `VladimirReshetnikov/ProveIt`. The recorded Git blob IDs identify the contents read; these are not asserted to be the current HEAD commit.

Base: https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/

| File relative to base | Git blob ID, when recorded | Connection |
|---|---|---|
| `Lean/grh/README.md` | `17adccf139e062c3cf59658b6176d302b1963acb` | Scope of the Dirichlet theorems; original verification record; build requirements. |
| `docs/guide/README.md` | `c45e4c5a6fec73ca53fd336f11cdedd9555fcca1` | Guide provenance and qualification on replay. |
| `Lean/grh/src/New/Spanning/SecondMoment/FewTranslates.lean` | `d2484c22de0e6be37a7a08229d0e9e4408549255` | `IsNearIsometry`, `inner_hilbertSchmidtVector_translate`, `sq_sum_hilbertSchmidtNorm_orthoProj_comp_le`, `isSpread_of_second_moment`; Hilbert–Schmidt Gram identity and group averaging. |
| `Lean/grh/src/New/Spanning/SecondMoment/SpanningTheorem.lean` | `4b47ff63873e2e0b0a349be79900a1e47e5b1933` | `isNearIsometry_e₀_comp_scaledPoincare` (line 257), `targetDim_mul_sum_hilbertSchmidtNorm_sq_le` (line 288), `isSpread_goodPoincare` (line 339). Raw constants 5/b^4 and 9/b^4. |
| `docs/guide/chapters/rank.tex` | `5412a5ea4dc993dfbf7132fedbc9b5abfc7ac11a` | Two moment estimates and selection budget. |
| `Lean/grh/src/New/Reduction/MainInequality.lean` | `2043c5196ef402e8f74a651b687ead38562d05cc` | Determinant comparison and role of selected short forms; the present work does not modify this arithmetic step. |
| `Lean/grh/src/Main.lean` | `1adf4187a938510363cdb0dde0a6d628ff39c600` | `riemannHypothesis`, `LFunction_eq_zero_re` and half-plane theorem. Only needed for prime application. |
| `Article/sections/spn.tex` | `c73b6febb4930ce7381df22806077baf35e387f0` | Prior project results on greedy rank, sharp total rank, and selection certificates. The new note does not claim these as new. |
| `Article/sections/prd.tex` | Not recorded here | Existing smooth prime sampling and sparse character codes; distinguished from the spectral rank-defect law and general block-valued sampling here. |

The key added operation is to restrict the covariance to its actual range and conjugate each translate by the inverse square root. The resulting normalized positive-type kernel has stochastic row sums, hence admits a spectral Poincaré bound. The original moment hypotheses guarantee a lower bound on the range dimension before normalization. They do not certify the new spectral-gap parameter.

## Literature consulted

- Holmes and Paulsen, *Optimal frames for erasures*, Linear Algebra Appl. 377 (2004), 31–51, https://doi.org/10.1016/j.laa.2003.07.012.
- Kutyniok, Pezeshki, Calderbank and Liu, *Robust dimension reduction, fusion frames, and Grassmannian packings*, Appl. Comput. Harmon. Anal. 26 (2009), 64–76, https://arxiv.org/abs/0709.2340.
- Devriendt and Mulas, *Uniform density in matroids, matrices and graphs*, Australas. J. Combin. 94 (2026), 145–176, https://arxiv.org/abs/2306.15267.
- Rado's independent-representative theorem and standard explicit-formula estimates (see bibliography).

The related literature makes clear that uniform density, frame erasures, and Rado's theorem are classical/established. No exhaustive novelty search was performed.
