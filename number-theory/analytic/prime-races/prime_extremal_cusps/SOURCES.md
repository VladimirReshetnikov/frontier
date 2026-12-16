# Source audit and scope

Fetched through the GitHub connection on November 28, 2026 from the user-supplied ProveIt paths (ref `main`). Blob IDs below identify the inspected content. The directory listing of `docs/incoming` was also inspected to look for overlapping projects, but the contents of its binary ZIP files were not retrieved or compared. No claim of novelty relative to all repository archives or all literature is made.

Root: <https://github.com/VladimirReshetnikov/ProveIt/tree/main/Analysis/GeneralizedRiemannHypothesis>

## Inspected source files

Paths are relative to `Analysis/GeneralizedRiemannHypothesis/`. The links identify the current branch paths; the hashes record the fetched content even if the branch changes.

| File | Git blob SHA-1 | Role |
|---|---|---|
| [Lean/grh/README.md](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/README.md) | `17adccf139e062c3cf59658b6176d302b1963acb` | Build/check reports, attribution, upstream pin |
| [Lean/grh/GUIDE.md](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/GUIDE.md) | `c0dd5155ee6cd7acd7f3b2e24e4bc2993561a0ab` | Proof map and definitions |
| [Lean/grh/src/Statements.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/Statements.lean) | `1cd1bce93344065936b2b392b23306254e0785ef` | Standard Mathlib-facing GRH propositions |
| [Lean/grh/src/Main.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/Main.lean) | `1adf4187a938510363cdb0dde0a6d628ff39c600` | GRH theorem exports |
| [Lean/grh/src/New/Reduction/OneSidedBound.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/New/Reduction/OneSidedBound.lean) | `5af4fc38ba0f457b395de3b4dc387437511e3993` | `New.grh`, one-sided input to criterion |
| [Lean/grh/src/New/Reduction/Zeros/Criterion.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/New/Reduction/Zeros/Criterion.lean) | `5c06362a50e044d491423fb3d830bae6a50c0075` | `New.LFunction_ne_zero_of_primeRemainder_le`, Landau argument and quadratic-twist noncancellation |
| [Lean/grh/src/New/Reduction/Zeros/PrimeError.lean](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/New/Reduction/Zeros/PrimeError.lean) | `79cda7c15e646349c7c614ecde90943642637085` | Definitions, transform, poles and growth; relevant sections inspected |
| [docs/guide/README.md](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/docs/guide/README.md) | `c45e4c5a6fec73ca53fd336f11cdedd9555fcca1` | Source attribution and checked snapshots |
| [docs/guide/chapters/transform.tex](https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/docs/guide/chapters/transform.tex) | `e7937da658b6038668972a67096f4420aff61330` | Human-readable prime-remainder transform and residue normalization |

## Exact declarations reused conceptually

- `LFunction_eq_zero_re : DirichletLZerosOnLine` in `Main.lean`, ultimately from `New.grh`; this is the hypothesis used in the report.
- `New.lambdaKResidueClass`, `New.primeRemainder`, `New.primeRemainder_eq_sum_posPart` in `PrimeError.lean`: same prime-power ramp weight as the new report.
- `New.LSeries_lambdaKResidueClass_eq_add_logDerivMean`, `New.integral_primeRemainder`, `New.ofReal_re_logDerivMean_one`: Dirichlet series, Laplace transform and centering constant.
- `New.tendsto_logDerivMean_residue`, `New.isPolar_primeRemainder`: residues of the weighted remainder; on GRH their denominator is `1/4 + gamma^2`.

The report derives the analogous unweighted identity and arbitrary reduced-residue formulas from the same ramp and logarithmic-derivative calculation. It does not call any Lean theorem programmatically or assert that the new result is already formalized. The source code inspected reports independent upstream checks; the local checkout was not built or independently replayed.

## Literature and priority search

The classical inputs are documented in the report's bibliography. Targeted web searches covered:

- zero counts of Dirichlet L-functions, conductors and multiplicities: [Bennett–Martin–O'Bryant–Rechnitzer](https://doi.org/10.1090/mcom/3599);
- explicit formulas and Fourier transforms of zeros (Guinand–Weil);
- limiting distributions and almost periodicity in prime races: [Akbary–Ng–Shahabi](https://arxiv.org/abs/1306.1657), [Rubinstein–Sarnak](https://doi.org/10.1080/10586458.1994.10504289);
- smoothed prime remainders, extremal returns, cusp expansions and conductors.

The exact composite theorem (extremal rigidity + all-residue cusp classification + universal quadratic-twist cusp) was not located in those searches. The proof is a proposed new application, not a priority certification. Many underlying analytic ideas are established results.
