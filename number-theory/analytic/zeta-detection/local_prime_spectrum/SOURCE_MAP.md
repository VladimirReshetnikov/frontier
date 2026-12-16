# Source dependency and Lean integration plan

Retrieved via the GitHub connector from `VladimirReshetnikov/ProveIt`, branch `main`, 2026-11-28. The blob hashes identify the exact file contents retrieved; the branch may have moved during inspection. This is not a local build log or a claim of formal verification of the extension.

Prefix: `Analysis/GeneralizedRiemannHypothesis/`.

| Path under prefix | Retrieved Git blob SHA | Reused declarations / information |
|---|---|---|
| `Lean/grh/src/Main.lean` | `1adf4187a938510363cdb0dde0a6d628ff39c600` | `riemannHypothesis`, `LFunction_ne_zero_of_half_lt_re`, `LFunction_eq_zero_re` |
| `Lean/grh/src/Statements.lean` | `1cd1bce93344065936b2b392b23306254e0785ef` | `DirichletLNonvanishingRightOfHalf` (line 6), `DirichletLZerosOnLine` (line 10) |
| `Lean/grh/src/Lib/Analytic/EntireLFunction.lean` | `1f4354050330c61245ab1c075c32f3ead9baa9ce` | `New.LSeriesHasSum_mul_vonMangoldt` (line 143), `New.tendsto_sub_mul_logDeriv_entireL_analyticOrderNatAt` (line 180) |
| `Lean/grh/src/Lib/Analytic/LaplaceMoments.lean` | `486a828c1308d9474aefa9f170b08ebedc1611ac` | `New.iteratedDeriv_laplaceOn`, `New.iteratedDeriv_laplace`; inspiration, not a required logical input |
| `Lean/grh/src/Lib/Analytic/SignedLaplaceCutoff.lean` | `bab029f7b66f68a41314034f116d450a6cefdfb6` | `New.eventually_exists_signed_gammaWindow`; positive-kernel inspiration |
| `Lean/grh/src/New/Reduction/Zeros/PrimeError.lean` | `79cda7c15e646349c7c614ecde90943642637085` | `New.integral_primeRemainder` (line 355), `New.tendsto_logDerivMean_residue` (line 452), `New.isPolar_primeRemainder` (line 479) |
| `Lean/grh/src/New/Reduction/Zeros/PrimeCutoff.lean` | `e028db9eef508cc20b186afc3e8bb29490772c75` | `New.eventually_exists_primeRemainder_signed_window` |
| `Lean/grh/src/New/Reduction/Zeros/Criterion.lean` | `5c06362a50e044d491423fb3d830bae6a50c0075` | `New.LFunction_ne_zero_of_primeRemainder_le` |
| `Lean/grh/src/New/Reduction/OneSidedBound.lean` | `5af4fc38ba0f457b395de3b4dc387437511e3993` | `New.grh` |
| `docs/guide/chapters/transform.tex` | `e7937da658b6038668972a67096f4420aff61330` | Laplace identity, pole residues, positive moment interpretation |
| `docs/guide/README.md` | `c45e4c5a6fec73ca53fd336f11cdedd9555fcca1` | Upstream comparison; independent checks of upstream rather than fresh checks of ProveIt |
| `Lean/grh/README.md` | `17adccf139e062c3cf59658b6176d302b1963acb` | Build instructions and five endpoint theorems |

For any path use `https://github.com/VladimirReshetnikov/ProveIt/blob/main/Analysis/GeneralizedRiemannHypothesis/<path>` or retrieve the precise blob through `https://api.github.com/repos/VladimirReshetnikov/ProveIt/git/blobs/<sha>` with appropriate repository access. Independent checks: https://math.mit.edu/~drew/shortgrh/ and https://math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/ .

## Proposed Lean decomposition (not compiled)

The extension should import `Main` and `Lib.Analytic.EntireLFunction`. The residue and Dirichlet-series lemmas already exist. The classical Hadamard product for the completed primitive Dirichlet L-functions and summability of `(1 + gamma^2)⁻¹` must be located or formalized; their availability in the current Mathlib/ProveIt tree was not confirmed. Do not use `Challenge.lean`, which intentionally contains `sorry` and is not an import of the proof.

1. `LocalSpectrum/Kernel.lean`: define `boxDensity h`, its `m`-fold real convolution, the complex Fourier and bilateral Laplace transforms. Prove support, integral, positivity, norm and derivative bounds. For a constructive alternative, define the compact spline via the truncated-power formula and establish equivalence to convolution. Generalize the sinc tail estimate for an arbitrary real spectral shift.
2. `LocalSpectrum/ExplicitFormula.lean`: derive the positive-support test identity from the Hadamard logarithmic derivative and Fourier inversion, proving termwise interchange via the uniform absolute majorant used in the paper. Treat imprimitive Euler factors explicitly. Reuse `LSeriesHasSum_mul_vonMangoldt`, and use `LFunction_eq_zero_re` to identify the completed zero ordinates. Formalize the trivial-zero gamma expansion; this and the order-one product are substantial analytic obligations.
3. `LocalSpectrum/PrimeOnly.lean`: define the finite prime statistic (paper equations (1)–(2)), separate exponent 2 from exponent >=3, apply the formula to the square test, prove the uniform exponential error. Separate the elementary geometric convergence arguments from the analysis.
4. `LocalSpectrum/FiniteGrid.lean`: prove a generic theorem for a locally finite multiset of real frequencies with weighted inverse-square summability. A finite set of characters gives a common spectral gap on a compact interval. Show the sinc tails, threshold retention, disjoint clustering, and O(1/m) maximizer localization. The proof is independent of analytic number theory at this stage.
5. `LocalSpectrum/Main.lean`: instantiate the generic grid theorem using the prime formula and proved GRH. State the fixed-query rounding corollary and the arbitrary-divergence window corollary. Check axioms with `#print axioms` on the new theorem. No `axiom` or `sorry` should be admitted in the completed implementation.

Suggested mathematical interface (notation-level only, not Lean code):

```
local_prime_filter :
  ∀ fixed q h T, ∃ C, ∀ χ mod q, ∀ m ≥ 8, ∀ V with 1 ≤ V-m*h,
    ∀ τ with |τ| ≤ T,
      ‖primeStatistic χ h m V τ - zeroSpectrumSum χ h m V τ‖
        ≤ C * exp (-(V-m*h)/12)

local_prime_grid_reconstruction :
  ∀ fixed q h T, ∀ integer-valued m(V) → ∞ with m(V)*h ≤ V/2 eventually,
    eventually ∀ χ mod q,
      components (thresholdedGrid (primeStatistic χ ...))
      correspond bijectively to distinct zero ordinates in [-T,T],
      with rounded multiplicities equal and maximizing grid location O(1/m(V)).
```

The manuscript is a classical human proof, not a Lean proof. There is no Lean executable in the current container. The Python demonstration is a floating-point example, not proof or a substitute for kernel verification.
