# Verification, provenance, and scientific scope

## What the report establishes

The report gives analytical proofs of two mathematical statements.

1. **Sparse simultaneous prime balance, conditional on Dirichlet GRH.** Fix a finite list of `d` reduced residue classes `(q_j,a_j)`. Let

   \[
   E_{q,a}(x)=\frac{\psi(x;q,a)-x/\varphi(q)}{\sqrt{x}},\qquad
   \beta_{q,a}=\frac{2}{\varphi(q)}\sum_{\chi\bmod q}
   \overline{\chi(a)}\operatorname{ord}_{s=1/2}L(s,\chi).
   \]

   Under GRH for the primitive characters inducing the characters of the fixed moduli, including RH for the conductor-one character, there are constants `C_0>1`, `A>0`, and `X_0` such that every `X>=X_0` admits at most `d+1` common cutoffs in `[X,C_0 X]` and strictly positive weights of total mass one for which every averaged corrected error has absolute value at most `A(1+log X)/sqrt X`. After enlarging the constants, the cutoffs may be integers. No simplicity, central nonvanishing, or linear independence hypothesis on zeros is imposed.

2. **Local positive balance, unconditional.** A finite real vector of measurable functions of fixed polynomial growth, whose Laplace transforms extend holomorphically to a disk about zero, has a common positive averaging rule with at most `d+1` nodes in `T+O(log T)` and error at most `T^{-N}`, for every fixed `N`. The report gives an explicit window/error tradeoff and an explicit admissible constant. A Gaussian contour proof and a separate positive sinc-power proof establish logarithmic localization.

The prime result uses additional structure: a positive smoothing of the critically normalized error is an absolutely convergent Fourier series without a constant term, up to a residual of size `O((1+t)e^{-t/2})`. A positive density cancels the Fourier vector exactly on every interval of one sufficiently large fixed length. Unfolding the smoothing and finite positive compression then give the stated arithmetic conclusion.

The error order in the prime result is optimal for arbitrary fixed lists and a fixed multiplicative window. For the list `(1,1),(2,1)`, the corrected normalized errors differ by

\[
\frac{\lfloor\log x/\log 2\rfloor\log 2}{\sqrt{x}}.
\]

Their central corrections agree. Every common nonnegative averaging rule supported in `[X,CX]` therefore has maximum residual at least `(log X-log 2)/(2 sqrt(CX))`. This obstruction does not use GRH or nonvanishing of `zeta(1/2)`.

## Source pin and the level of source verification

The inspected repository is [VladimirReshetnikov/ProveIt](https://github.com/VladimirReshetnikov/ProveIt), at the exact commit

`ce67454d4cffeda1deda91a351761ebf1b902655`.

The Lean project is `Analysis/GeneralizedRiemannHypothesis/Lean/grh`. Its `lean-toolchain` requests `leanprover/lean4:v4.35.0`. The checked-out commit and the relevant declaration texts were inspected directly. Important files are:

- `src/Main.lean` and `src/Statements.lean`, for the RH and Dirichlet-GRH declarations and their precise meanings;
- `src/Lib/Analytic/SignedLaplaceCutoff.lean`, for `New.HasAnalyticLaplaceGerm` and `New.eventually_exists_signed_gammaWindow`;
- `src/Lib/Analytic/LaplaceMoments.lean`, for differentiation of Laplace integrals;
- `src/New/Reduction/Zeros/PrimeCutoff.lean` and `PrimeError.lean`, for the centered prime transform, signed cutoff specialization, and residue calculations.

`Main.lean` contains `LFunction_eq_zero_re : DirichletLZerosOnLine`. The type in `Statements.lean` asserts that, for every positive modulus and every Dirichlet character, a zero in the open critical strip has real part `1/2`. This matches the number-theoretic hypothesis used by the report.

**The full GRH project was not rebuilt in this task. A Lean executable was unavailable on the execution environment's PATH.** Source inspection, the repository's own claims, text scans, and any recorded build metadata are not an independent Lean kernel check of the project. The report therefore states the prime result with its GRH dependency explicit. It neither independently certifies the repository's global RH/GRH development nor resolves the broader question of its acceptance.

The new theorems in this archive are analytical proofs, not completed Lean formalizations. No new Lean kernel verification or external peer review is claimed. `formalization.md` records the obligations still needed for a formal proof.

## What was reviewed mathematically

The analytical review covered the central-zero sign and cancellation, the conductor-one and imprimitive corrections, coincident Fourier frequencies, inversion only on the spectral subspace, exact finite positive compression for measurable functions, unfolding of the positive smoothing, integer rounding, and the powers-of-two lower bound. The Gaussian proof's parameter range and explicit constant were checked term by term. The independent sinc-power argument supplies a second route to logarithmic localization.

This review is evidence supporting the written proofs; it is not a formal proof certificate. In particular, the explicit-formula step uses classical analytic-number-theory facts, with sources cited in the report.

## Novelty and attribution

The precise combined formulations and the sharpness comparison were derived during this task. Targeted searches and comparisons did not locate an identical statement. **Priority and literature-wide novelty remain unestablished.** The following ingredients are classical, and the report does not claim them as new:

- positive finite quadrature and Caratheodory compression;
- Laplace-continuation and localized-convolution methods in Tauberian theory;
- uniform mean properties of absolutely convergent Fourier series;
- Dirichlet-character orthogonality and the prime explicit formula.

Primary comparators include [Bayer--Teichmann, The proof of Tchakaloff's theorem](https://people.math.ethz.ch/~jteichma/tchakaloff120405.pdf), [Debruyne--Vindas on Ingham's theorem](https://arxiv.org/abs/1705.00667), [Debruyne's quantified Tauberian theorem](https://arxiv.org/abs/2411.03809), and [Ernvall-Hytonen--Palojarvi's explicit GRH bounds](https://arxiv.org/abs/2003.01925). The repository's nearby prime-window report is discussed separately in the manuscript. Methodological overlap is acknowledged there.

## What the finite computations certify

`code/numerical_demo.py` gives numerical illustrations. Floating-point mean preservation and plotted curves are not proofs of the asymptotic statements.

`code/verify_prime_certificate.py` is a separate verifier for four integer cutoffs and four exact rational positive weights. It recomputes prime powers by a deterministic sieve, encloses logarithms using a series with an explicit tail bound, encloses square roots using integer square roots, and propagates outward bounds using Python integers. It does not trust the numerical demonstration's floating-point output. The exact intervals are recorded in `data/prime_certificate.json`.

The certified instance uses classes `(3,1),(3,2),(4,1)`, cutoffs `247428,249270,250594,254609`, and weights with common denominator `10^12`. For these exact inputs the three residuals are strictly smaller than `10^{-13}` in absolute value. The verifier computes the uncorrected errors; the report separately proves that the three central corrections vanish, using grouped Dirichlet series and the alternating eta series.

**The integer certificate certifies only that finite example.** It does not verify GRH, the eventual existence theorem, a useful numerical value of `C_0` or `X_0`, or any conclusion for other cutoffs. It is not itself a Lean-verified certificate; its mathematical enclosure argument and the Python implementation remain part of its trust boundary.

## Limits of the conclusions

The prime result concerns weighted prime-power counts, a fixed finite list of moduli, freely chosen common positive weights, and several cutoffs. It does not establish simultaneous smallness at one cutoff, equal-weight sampling, specified orderings of ordinary prime counts, or uniformity for moduli growing with `X`. The constants are existential and may be large. The general `d+1` support bound and the window constant are not claimed to be optimal. Particular lists may permit smaller errors or exact cancellation even though the universal error order has a matching obstruction.
