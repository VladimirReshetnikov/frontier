# Source provenance and comparison

Inspected during preparation of the manuscript, 13 December 2026. The
paper distinguishes imported theorems from the proposed reductions.
Source inspection is not a claim that external proof-assistant projects
were built in this session.

## 1. Quantitative ordinary model counting

- Repository: <https://github.com/anthropics/formal-math>
- Inspected main commit: `6bb031d7ecd6f25331359cd20e5d4333f389da9b`
- Statement: `eth/MainResults.lean`
- Statement blob: `1c62a550fa1e4cbec65bb7112f92ad67589afddc`
- Pinned link: <https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/eth/MainResults.lean>
- Related catalog: <https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems/web>

The imported statement supplies one deterministic uniform exact-counting
machine and the minimum of the clause-sensitive and variable-sensitive
rates. Its nondegenerate statement assumes width `k>=1`, at least four
occurring variables, at least two distinct clauses, and no repeated
clauses. The reduction removes repetitions, tracks free variables, and
handles bounded and constant formulas directly. Merely knowing that ETH
is false would not provide this quantitative counting guarantee.

## 2. Scalar Boolean tensor contraction

- Repository: <https://github.com/openai/math>
- Main commit observed during research: `0a7d702ba75db81ba09de7600adeefcd637588c1`
- Quantitative source inspected at commit: `3344da59991ed94f9ba711217b29c1d760badfa6`
- Path: `preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex`
- Blob: `80389ac39d987133b71b2ddc2593e6fcdd99871a`
- Pinned link: <https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-reduction.tex>

The paper uses the source theorem labelled `thm:tensor-contraction`, in
the scalar case `ell=1`. Its ring is integers modulo `2^P`; precision is
linear in the size parameter. The graph is bipartite, has linearly many
edges and polynomially many vertices, maximum degree at most
`ceil(s^(9/10))`, and a uniform local-entry evaluation bound. Both time
and polynomial space are explicit hypotheses/conclusions used in the
arithmetic part. The source is an imported manuscript theorem; the paper
does not infer its formal verification from a different SAT statement.

## 3. Parsimonious multiplication encoding

- Akshima, Renas Bacho, Yu-Hsuan Huang, Eike Kiltz, Aysan Nishaburi,
  Samin Nooripoor, Noah Tittelbach, Emiel Wiedijk, *A Subexponential Time
  Algorithm for Elliptic Curve Discrete Logarithm*, version 1.0,
  2 December 2026.
- Paper: <https://opencryptology.org/2026/3187.pdf>
- Repository: <https://github.com/bochum-crypto/subexponential-ecdl>
- Inspected commit: `de03d4b7e49c94086d2132d87af71a3fbb7b528d`
- Paper blob: `9d8bb7af97d9d77a6496e7d4a8da12483980f64f`
- Declaration path: `lean/ECDLog/Mult/Network.lean`
- Declaration: `ECDLog.mulLang_hasParsimoniousEncoding`
- Related composition file: `lean/ECDLog/Encodings/ModArith.lean`
- Pinned tree: <https://github.com/bochum-crypto/subexponential-ecdl/tree/de03d4b7e49c94086d2132d87af71a3fbb7b528d>

Theorem 3 gives the full-integer product relation, with `w`-bit factors,
`2w`-bit product, at most `550(w+1)` edges and degree at most
`136(w+1)^(3/4)`. Parsimony means precisely one internal extension for a
correct product and none for an incorrect one. This wire bound is what
the arithmetic reduction needs; a bit-time multiplication bound alone
does not establish the required encoding size.

## 4. Established mathematical background

- A. Frank and É. Tardos, *An application of simultaneous Diophantine
  approximation in combinatorial optimization*, Combinatorica 7(1),
  49–65 (1987). <https://doi.org/10.1007/BF02579200>
- M. Etscheid, S. Kratsch, M. Mnich, H. Röglin, *Polynomial Kernels for
  Weighted Problems* (2015). <https://arxiv.org/abs/1507.03439>
  Theorem 1 states the compression bound; Section 6 already applies
  monomial lifting to preserve pairwise polynomial comparisons. That
  mechanism is credited, not claimed as new.
- S. Kunis, T. Römer, U. von der Ohe, *Learning algebraic decompositions
  using Prony structures*, Advances in Applied Mathematics 118, 102044
  (2020). <https://arxiv.org/abs/1907.01547>
  <https://doi.org/10.1016/j.aam.2020.102044>
  The exact Hankel reconstruction belongs to the classical Prony family.
- J.-M. Lagniez and P. Marquis, *A Recursive Algorithm for Projected
  Model Counting*, AAAI 33, 1536–1543 (2019).
  <https://cdn.aaai.org/ojs/3967/3967-13-7026-1-10-20190703.pdf>
  Establishes the projected-counting context and a different ordinary
  counter based decomposition.
- K. L. Manders and L. Adleman, *NP-Complete decision problems for binary
  quadratics*, JCSS 16(2), 168–184 (1978).
  <https://doi.org/10.1016/0022-0000(78)90044-2>
  Used only for the stated binary-quadratic hardness context.

## 5. Supplied manuscripts considered

The research also inspected the supplied `hexagon_complexity_catalog(2).tex`
and the archives `sparse_outputs(1).zip`, `perfect_projection(1).zip`,
`feedback_sets(1).zip`, `long_paths(1).zip`, `tour_spectra(1).zip`, and the
newly supplied `dense_counts(1).zip`. These files are not redistributed.

| Prior manuscript | Relationship to this result |
|---|---|
| `perfect_projection` | Already gives exact projected sampling and randomized approximate counts without the small-spectrum condition. The present emphasis is deterministic exact counts, learned multiplicity histograms, indexing, and exact distribution comparison. |
| `dense_counts` | Exact structured dense matrix counts and a completeness test for cost histograms. Its number of distinct output costs differs from the number of distinct positive preimage multiplicities used here. The variance certificate is related motivation. |
| `tour_spectra` | Uses an output-sensitive cost spectrum. A spectrum of cost values and a spectrum of fiber cardinalities can have very different sizes. |
| `sparse_outputs` | Related use of scalar contraction and sparse-output counting, but not the adaptive multiplicity reconstruction proved here. |
| `feedback_sets` and `long_paths` | Prior graph-algorithm applications; they are not premises of this paper. |

The new attachment was incorporated into the comparison and acknowledgments.
The proof has no dependency on its correctness.

## 6. Novelty and verification boundaries

The proposed contribution combines a width-preserving replica compiler,
adaptive exact completeness, explicit bit and replica bounds, root-free
projected counts, reusable visible-fiber projectors, full joint distribution
access, and arithmetic applications with coefficient-height independence
in the exponential factor. Classical Prony reconstruction and pairwise
coefficient compression are explicitly credited.

Targeted searches considered projected model counting, collision moments,
small support moment reconstruction, bounded fiber multiplicity, exact
distribution distance, and polynomial integer compression. They did not
locate the specific guarantees stated here. This bounded search cannot
certify priority or replace independent expert review. The new proofs have
not been formalized, and no external Lean build was replayed. The included
programs check the new reductions with small exact backends, not the
asymptotic implementations of the external algorithms.
