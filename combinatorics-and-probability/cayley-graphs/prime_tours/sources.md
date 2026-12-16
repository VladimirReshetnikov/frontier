# Source and dependency notes

Source repository: https://github.com/VladimirReshetnikov/ProveIt

The following files were fetched from `main` through the GitHub connector. Blob IDs identify the retrieved contents. Paths below are relative to `Analysis/GeneralizedRiemannHypothesis/`.

| Path | Retrieved Git blob ID | Relevance |
| --- | --- | --- |
| `Lean/grh/src/Statements.lean` | `1cd1bce93344065936b2b392b23306254e0785ef` | `DirichletLNonvanishingRightOfHalf`, `DirichletLZerosOnLine`, `PrimitiveDirichletLZerosOnLine` |
| `Lean/grh/src/Main.lean` | `1adf4187a938510363cdb0dde0a6d628ff39c600` | `LFunction_ne_zero_of_half_lt_re`, `LFunction_eq_zero_re`, `riemannHypothesis` |
| `Lean/grh/src/New/Reduction/Zeros/PrimeError.lean` | `79cda7c15e646349c7c614ecde90943642637085` | `New.primeRemainder`, `New.isPolar_primeRemainder`, `New.LSeries_lambdaKResidueClass_eq_add_logDerivMean`: ramp sums, orthogonality, poles of smoothed prime observables |
| `Lean/grh/src/New/Reduction/OneSidedBound.lean` | `5af4fc38ba0f457b395de3b4dc387437511e3993` | `eventually_primeRemainder_le_rpow`, `grh`: proof conclusion |
| `Lean/grh/src/New/Reduction/Zeros/Criterion.lean` | `5c06362a50e044d491423fb3d830bae6a50c0075` | `New.LFunction_ne_zero_of_primeRemainder_le`: one-sided zero test |
| `Lean/grh/src/New/Reduction/Zeros/PrimeCutoff.lean` | `e028db9eef508cc20b186afc3e8bb29490772c75` | signed cutoff selection; not an input to our proof |
| `docs/guide/chapters/transform.tex` | `e7937da658b6038668972a67096f4420aff61330` | integrated ramp transform |
| `Article/sections/prd.tex` | `a4ff48dfa321b88dc17d6d368d81551db83352b5` | Related universal small-bias lemma and short rainbow routing (`dir:lem:codesample`, `dir:thm:routing`, `dir:cor:routing`) |
| `Article/sections/gra.tex` | `3eada5eb1cc95b2590223a4d9d223699d65765a4` | Related graph tower results |
| `Article/sections/grw.tex` | `cfcd1ffe7c33f8ad87327ff8f69327fde4f07f5e` | Related Cayley walk and graph polynomial results |
| `Lean/grh/README.md` | `17adccf139e062c3cf59658b6176d302b1963acb` | Source attribution and reported upstream checks |

Useful entry points:

- https://github.com/VladimirReshetnikov/ProveIt/tree/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh
- https://github.com/VladimirReshetnikov/ProveIt/tree/main/Analysis/GeneralizedRiemannHypothesis/docs/guide
- https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Article/sections/prd.tex

## External graph theorems

1. Draganić, Kim, Lee, Munhá Correia, Pavez-Signé, Sudakov, *Hamilton cycles in pseudorandom graphs: resilience and approximate decompositions*, arXiv:2507.22807 (2025). https://arxiv.org/abs/2507.22807 . Theorem 1.5 (resilience), Theorem 1.8 (packing and covering), also their random Cayley graph discussion (Theorems 1.10–1.11).
2. Aigner-Horev, Hefetz, Person, *Resilience of rainbow Hamilton cycles in pseudorandom graphs*, arXiv:2609.26655 (2026). https://arxiv.org/abs/2609.26655 . Theorem 1.10 (conflict-free spread law), absolute Dirac subgraph case. The spread conclusion, not the global rainbow assertion, is used.
3. Jao, Miller, Venkatesan, *Expander graphs based on GRH with an application to elliptic curve cryptography*, Journal of Number Theory 129 (2009), 1491–1504. https://doi.org/10.1016/j.jnt.2008.11.006 . Prior art for the GRH-to-Cayley-expansion method.

Other classical analytical and probabilistic references are listed in the manuscript. The current ProveIt proof was not rebuilt, the external graph preprints were not independently verified in full, and the literature/corpus survey is not exhaustive.
