# Provenance and dependency notes

Read via the GitHub connector, branch `main`, on 2026-11-29:

- `Analysis/GeneralizedRiemannHypothesis/README.md`, blob `6e142fd434789b145cb89dfd8af05a4178993d33`: describes the merged article and its verification scope.
- `Analysis/GeneralizedRiemannHypothesis/Article/README.md`: table of sections and explanation that the merge was not an independent mathematical audit.
- `Analysis/GeneralizedRiemannHypothesis/Article/sections/gra.tex`, blob `3eada5eb1cc95b2590223a4d9d223699d65765a4`: the relevant input and open question.
  - Lines 856 and following: `gra:thm:cutoff`.
  - Lines 916 and following: `gra:thm:moments`, all-rank valuation formula; rederived in the report.
  - Lines 1057 and following: `gra:thm:extremal`, rank-two upper bound.
  - Lines 1242 and following: `gra:thm:rigidity`, equality classification in rank two and exclusion in higher rank.
  - Lines 3200 and following: explicitly asks for the maximal first nonzero moment index in rank at least three.

Source URL: https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Article/sections/gra.tex

The report uses the graph-tower moment problem as its starting point and proves a general determinant degree comparison. Its main theorem is independent of RH/GRH. The graph application rederives the moment formula using the matrix-tree theorem and cyclotomic valuation. The base-packing corollary invokes the standard Edmonds theorem. The effective prime-distribution addendum is conditional on the standard Dirichlet GRH explicit-formula estimate; no assertion of independently checked upstream RH/GRH is made.

A targeted literature search surfaced H. Li and X. Liu, arXiv:2606.24349, on minimal dependencies of same-degree powers of linear forms. This is relevant adjacent research; we have not proved that all possible earlier results or implications are absent. The new manuscript answers the dimension-only sharp bound and exact stated finite-field cases; it does not classify all equality cases or determine the maximum at every other finite field. No claimed resolution of a famous named conjecture.
