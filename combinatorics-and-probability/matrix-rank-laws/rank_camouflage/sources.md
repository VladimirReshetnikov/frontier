# Source notes

Repository: https://github.com/VladimirReshetnikov/ProveIt

Observed main commit: `06f515036a46eec66ed1302fd297899c1359391e`. Paths below are relative to `Analysis/GeneralizedRiemannHypothesis/`.

| File | Inspected blob | Role |
|---|---|---|
| `Lean/grh/src/New/Spanning/SecondMoment/PositiveType.lean` | `4d2620aa4016da421f523e453ab1b340c780cdec` | Positive-type tensor norm, stabilizer masses, singular minors; full file read. |
| `Lean/grh/src/New/Spanning/SecondMoment/FewTranslates.lean` | `d2484c22de0e6be37a7a08229d0e9e4408549255` | Hilbert–Schmidt second-moment motivation; opening and relevant definitions read. |
| `docs/guide/chapters/rank.tex` | `5412a5ea4dc993dfbf7132fedbc9b5abfc7ac11a` | Guide chapter on Theorem B and finite averaging; read. |
| `Article/sections/cmp.tex` | `5c573a478a5b1863a3892a4e07cf2df99fe09` | Targeted heading/keyword scan for previously developed positive-type and rank-blindness results; not a full audit. |
| `Article/sections/spn.tex` | `c73b6febb4930ce7381df22806077baf35e387f0` | Targeted scan of spanning and frame results. |

The first, third and fourth blob identifiers were cross-checked against the observed main commit. Files were retrieved via GitHub. The full GRH proof was not rebuilt. The note transfers an internal technique, not the terminal RH/GRH statements.

Related mathematical literature located in a targeted search:

- M. K. Srinivasan, The Goldman–Rota identity and the Grassmann scheme, https://arxiv.org/abs/1304.6244.
- M. Braun, M. Kiermaier, A. Wassermann, q-Analogs of Designs: Subspace Designs, https://eref.uni-bayreuth.de/id/eprint/44594/.
- B. Lv, K. Wang, The eigenvalues of q-Kneser graphs, https://www.sciencedirect.com/science/article/pii/S0012365X11005504.

Background on independently checked RH and Dirichlet GRH proofs: https://math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/ and https://leanprover-community.github.io/blog/posts/riemann-hypothesis/. These are not premises of the new theorem.

The classical ingredients of the new note are established. The specific sharp extremal formulation and realization are the proposed contribution. No exhaustive prior-art or priority search was performed.
