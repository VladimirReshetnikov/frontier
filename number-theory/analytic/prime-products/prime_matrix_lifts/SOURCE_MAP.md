# Source provenance and dependency boundary

Repository: `VladimirReshetnikov/ProveIt`, branch `main`, inspected via the GitHub connector on 28 November 2026. Below, paths are relative to `Analysis/GeneralizedRiemannHypothesis/`. Blob hashes are those returned by the connector, allowing exact comparison even if the branch advances. The whole current checkout was not rebuilt or audited.

| File | Blob SHA | Role |
| --- | --- | --- |
| [Lean/grh/src/Main.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/Main.lean) | `1adf4187a938510363cdb0dde0a6d628ff39c600` | `LFunction_ne_zero_of_half_lt_re`, `LFunction_eq_zero_re_of_isPrimitive`, public RH theorem |
| [Lean/grh/src/Statements.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/Statements.lean) | `1cd1bce93344065936b2b392b23306254e0785ef` | Mathlib-language proposition types; no extra hypothesis on the conductor |
| [Lean/grh/src/New/Reduction/Zeros/PrimeError.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/New/Reduction/Zeros/PrimeError.lean) | `79cda7c15e646349c7c614ecde90943642637085` | `LSeries_lambdaKResidueClass`, `LSeries_lambdaKResidueClass_eq_add_logDerivMean`, `integral_primeRemainder`; shifted smoothing inspiration |
| [Lean/grh/src/New/Reduction/Zeros/Criterion.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/New/Reduction/Zeros/Criterion.lean) | `5c06362a50e044d491423fb3d830bae6a50c0075` | `New.LFunction_ne_zero_of_primeRemainder_le`; source passes from one-sided estimates to nonvanishing |
| [Lean/grh/src/New/Reduction/OneSidedBound.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/New/Reduction/OneSidedBound.lean) | `5af4fc38ba0f457b395de3b4dc387437511e3993` | Arithmetic-to-analytic interface; inspected initial portion |
| [Lean/grh/GUIDE.md](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/GUIDE.md) | `c0dd5155ee6cd7acd7f3b2e24e4bc2993561a0ab` | Map of the proof architecture; inspected relevant sections |
| [Lean/grh/README.md](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/README.md) | `17adccf139e062c3cf59658b6176d302b1963acb` | Build and upstream validation description |
| [docs/guide/chapters/transform.tex](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/docs/guide/chapters/transform.tex) | `e7937da658b6038668972a67096f4420aff61330` | Human-readable transform, residue formula, smoothing |
| [docs/guide/README.md](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/docs/guide/README.md) | `c45e4c5a6fec73ca53fd336f11cdedd9555fcca1` | Pinned guide and upstream comparison; explicitly distinguishes current checkout from upstream kernel checks |
| [Article/README.md](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Article/README.md) | `e17eb36e0a3b2ab13ebf65a988d0abbf4a0332ad` | Related-work index |
| [Article/sections/prd.tex](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Article/sections/prd.tex) | `a4ff48dfa321b88dc17d6d368d81551db83352b5` | Theorem headings inspected to identify overlap with scalar prime products, routing, deletion, and codes |

## Exact logical chain

1. Public Dirichlet GRH statement (source theorem, taken as given).
2. Classical completed L-function, Hadamard factorization, local zero count, Mellin inversion; shift the ramp contour to real part 1/4. These standard analytic inputs are separately described and cited, not asserted to exist in the source as one combined formal lemma.
3. Subtract three ramps to obtain a compact nonnegative triangular prime weight on (X/2, X), with uniform character bias.
4. Finite abelian Fourier inversion and relative collision bound give exact-length products of distinct primes, even after deletions.
5. Unconditional CRT and six-unit matrix chart encode every invertible modular matrix with a bounded positive prefix and four fixed shears.
6. Replace unit parameters by disjoint prime products; positivity, determinant, height, and resilience follow.

The new theorem does not establish a nonabelian GRH, nor does it require one. It is conditional only on the public Dirichlet GRH input and ordinary classical mathematics. The source README identifies independent upstream checks of revision `72fead102f663d5c7a407964a13dc0cf9d977207`; no fresh Lean kernel check was performed for the current checkout or the new result.
