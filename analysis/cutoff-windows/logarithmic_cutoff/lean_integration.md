# Formalization interface and source audit

Status: design note only, not compiled or formalized. The container has no Lean executable. The paper supplies the ordinary mathematical proof.

Repository: https://github.com/VladimirReshetnikov/ProveIt/tree/main/Analysis/GeneralizedRiemannHypothesis/Lean/grh

All blob hashes below were returned by the GitHub connector for `main`. They identify the inspected contents; branch URLs may change.

| Source under `Lean/grh/src` | Declaration or role | Blob |
|---|---|---|
| `Lib/Analytic/SignedLaplaceCutoff.lean` | `New.HasAnalyticLaplaceGerm`; `New.eventually_exists_signed_gammaWindow` (lines 170–174) | `bab029f7b66f68a41314034f116d450a6cefdfb6` |
| `Lib/Analytic/LaplaceMoments.lean` | `iteratedDeriv_laplace` (line 84) | `486a828c1308d9474aefa9f170b08ebedc1611ac` |
| `New/Reduction/Zeros/PrimeError.lean` | `abs_primeRemainder_exp_le_linear` (188); `primeRemainder_sub_bounds` (256); `integral_primeRemainder` (355); `ofReal_re_logDerivMean_one` (400) | `79cda7c15e646349c7c614ecde90943642637085` |
| `New/Reduction/Zeros/PrimeCutoff.lean` | `primeRemainder_hasAnalyticLaplaceGerm` (private); `eventually_exists_primeRemainder_signed_window` | `e028db9eef508cc20b186afc3e8bb29490772c75` |
| `New/Reduction/OneSidedBound.lean` | `eventually_exists_fixed_ratio`, `eventually_primeRemainder_natCast_le` | `5af4fc38ba0f457b395de3b4dc387437511e3993` |

Human-readable source: `docs/guide/chapters/transform.tex`, blob `e7937da658b6038668972a67096f4420aff61330`. Existing merged article's `Article/sections/ana.tex`, blob `2657411277c95449b1232d2c333f61e267e81b05`, subsection Auxiliary windows, was consulted for overlap.

## Suggested new theorem (pseudocode, not Lean source)

In `Lib/Analytic/LogarithmicLaplaceCutoff.lean`, formulate a two-function specialization first:

```
for measurable f, g : real -> real,
  if both satisfy |f(v)|, |g(v)| <= C * (1+v) for v >= 0,
  and HasAnalyticLaplaceGerm f and HasAnalyticLaplaceGerm g,
  then for each b : Nat, there exists K > 0 such that
  eventually for A -> infinity,
    for every real c with |c| <= A^6,
    there exists v in [A,A+K*log(A)] with
      f(v)-c*g(v) <= 1/A^b.
```

A finite-family average theorem with polynomial growth is the natural generalization. The source `HasAnalyticLaplaceGerm` matches the paper's germ hypothesis: use the eventual equality and `AnalyticAt` to pick a small positive common disk. Restrict functions to the nonnegative ray; the endpoint 0 is null for Lebesgue integrals.

Suggested lemma boundaries:

1. Gaussian inversion on a shifted vertical line, via the real Fourier transform of a Gaussian, and exchange of integrals justified by an integrable product majorant.
2. Polynomial-growth bound for the Laplace transform on `Re z = 1/X`.
3. Cauchy's rectangle contour shift wholly inside the germ disk, splitting the integral into a finite vertical segment and its tails. Prove segment bounds by the real part of the exponent.
4. Gaussian weighted tail inequality with variance `K * log X`, and renormalization on the truncated interval.
5. Existence of a point below the average tolerance, followed by the continuity/absolute-value corollary if desired.
6. Apply the existing private prime-remainder germ lemma in `PrimeCutoff.lean`; the rest of the arithmetic comparison can retain its current theorem signature by interval inclusion for sufficiently large A. Alternatively expose the stronger window as a new declaration.

For a formalization of the sharpness theorem, independent of the arithmetic path, use finite polynomial coefficient bounds, the sinc Fourier representation as a convolution of two uniform measures, a total-variation summable series of measures, and the Cauchy-transform formula for the Laplace germ. The lower bound requires only a geometric series and elementary trigonometric bounds. The exact schedule theorem requires constructing an unbounded separated subsequence from failure of divergence.

No theorem identifiers other than the inspected existing source declarations are asserted to exist. The proposed contour argument is not verified in Lean. The original source README reports checks of the pinned upstream version; this note did not repeat those checks on the current checkout.
