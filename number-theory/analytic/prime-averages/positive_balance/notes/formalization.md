# Formalization plan and dependency boundaries

## Status and intended end points

This is a plan for a future Lean formalization of the report. It contains no placeholder Lean proofs and makes no claim that the new results have been compiled or checked by Lean. The full source GRH build was not rerun; no Lean executable was available on PATH in this task.

The source snapshot is ProveIt commit `ce67454d4cffeda1deda91a351761ebf1b902655`, under `Analysis/GeneralizedRiemannHypothesis/Lean/grh`, requesting Lean `v4.35.0`.

There should be three separately checkable end points:

1. An unconditional finite-dimensional positive-balancing theorem for absolutely convergent Fourier series, together with finite positive compression.
2. An unconditional local-Laplace-germ theorem with the report's quantitative Gaussian estimate and logarithmic-window corollary.
3. A prime-balancing theorem parameterized by the exact Dirichlet-GRH proposition, followed by an optional wrapper instantiating that proposition with the repository's theorem after the repository has been independently rebuilt and audited.

Keeping the conditional arithmetic statement separate makes its analytic proof usable independently of any particular claimed proof of GRH.

## Existing declarations actually inspected

The names below occur in the pinned source. Their scope matters.

| Source declaration | Inspected content | Use and limitation |
| --- | --- | --- |
| `New.HasAnalyticLaplaceGerm` in `Lib/Analytic/SignedLaplaceCutoff.lean` | An analytic germ at zero agreeing, for nearby positive real parts, with the complex Laplace integral of a real function over `Ioi 0`. | A suitable compatibility notion. Measurability and growth are separate hypotheses, not fields of this definition. |
| `New.eventually_exists_signed_gammaWindow` in the same file | For two measurable functions with a common linear growth bound and analytic germs, eventual existence of `v` in `[a^2,a^4]` with `f(v)-c g(v)<=a^{-b}`, uniformly for `0<=c<=a^{12}`. | Establishes the source idea. It does not already give simultaneous vector cancellation or logarithmic windows. |
| `New.iteratedDeriv_laplaceOn` in `Lib/Analytic/LaplaceMoments.lean` | Derivatives of a half-plane Laplace integral insert powers of the integration variable, assuming integrability throughout the half-plane. | Potentially reusable for polynomial growth once its integrability hypothesis is supplied. |
| `New.iteratedDeriv_laplace` in the same file | A convenience specialization with a linear growth bound. | It should not be cited as if its current statement already handled arbitrary polynomial growth. |
| `New.eventually_exists_primeRemainder_signed_window` in `New/Reduction/Zeros/PrimeCutoff.lean` | A signed cutoff for the source's two smoothed remainders in `[A,A^2]`, with `0<=c<=A^6`. | Useful source specialization, not the unsmoothed critically normalized prime theorem. |
| `primeRemainder_hasAnalyticLaplaceGerm` and `exists_analyticAt_centered_transform` in that file | Private lemmas constructing the centered germ. | They cannot simply be imported as public APIs under their displayed source names. A reusable public theorem would need an intentional refactor or a new proof. |
| `New.integral_primeRemainder`, `New.tendsto_sub_mul_logDerivMean`, and `New.tendsto_logDerivMean_residue` in `PrimeError.lean` | The source's weighted smoothed transform and its zero residues, expressed with analytic orders. | Useful patterns for integral and residue calculations; their observables and parameters differ from this report's. |
| `DirichletLZerosOnLine` in `Statements.lean` | For a positive modulus and any character, every zero with `0<Re(s)<1` has `Re(s)=1/2`. | The natural explicit assumption for the conditional prime theorem. |
| `LFunction_eq_zero_re` and `riemannHypothesis` in `Main.lean` | Top-level declarations asserting Dirichlet GRH and Mathlib's RH proposition. | Candidate final instantiations only after an independent successful build and dependency audit. |

The source's `primeRemainder` is built from a quadratic-character-weighted smoothed sum and is centered at the logarithmic-derivative value at one. It is not the function `(psi(x;q,a)-x/phi(q))/sqrt(x)`. Identifying these two observables would be an incorrect shortcut.

## 1. Fix the representations and the statement boundary

Represent a finite real vector by a finite-dimensional real inner-product space, or by functions on `Fin d` with an explicitly chosen norm. Use the supremum norm for the final coordinatewise conclusions and the Euclidean norm for Gram-matrix estimates; record the finite-dimensional norm comparison where needed.

The scalar source germ is defined for functions on all real numbers, integrated over `Ioi 0`. The report uses functions on `[0,infinity)`. Extend a function by zero on negative arguments, and prove that its value at zero does not affect the Lebesgue integral. Preserve the pointwise polynomial bound on nonnegative arguments, because the compression conclusion selects actual values.

For finitely many scalar germs, extract a common positive disk radius and a common bound on a compact rectangle. This is an existence bridge from `AnalyticAt` to the quantitative hypotheses of the report; it is not an assertion that the source already supplies the needed numerical radius.

For the arithmetic statement, encode positive moduli with the source's `NeZero` requirement and include modulus one. Define the finite prime-power sum using the von Mangoldt function and natural-number cutoffs before extending it to real cutoffs through the floor. Define central multiplicities with the library's analytic-order machinery, checking the function is analytic and not locally identically zero at `1/2`.

## 2. Prove exact finite positive compression

This lemma is shared by both main arguments and can be formalized independently of analytic number theory.

- For a probability measure and a measurable bounded map into a finite-dimensional real space, prove that the integral lies in the convex hull of actual image values, not merely its closure.
- To cross the closure boundary, formalize the supporting-hyperplane argument: a nonnegative affine functional with zero integral vanishes almost everywhere. Restrict to that full-measure set and descend in affine dimension.
- Apply a finite-dimensional Caratheodory theorem, or prove the elementary affine-dependence reduction, to obtain at most `d+1` nodes. Discard zero weights so the surviving weights are strictly positive.
- Preserve a prescribed full-measure subset in the statement. This makes endpoint conventions and exclusions of countable jump sets easy to manage later.

The ambient space and selected domain should be kept explicit. A theorem giving approximation by convex combinations would not suffice for the exact moment-preservation step used here.

## 3. Formalize the Fourier-balancing lemma

Use a countable index set with injective real frequencies after grouping equal ordinates, an absolutely summable family of complex vectors, and conjugation symmetry ensuring a real-valued sum. Establish uniform convergence and boundedness.

The substantive obligations are:

1. Prove the translation-uniform estimate for the mean of `exp(i omega t)` when `omega` is nonzero.
2. Pass that estimate through the absolutely summable single series and the absolutely summable double series. This gives uniform convergence of interval means to zero and of uncentered Gram matrices to their limiting matrix.
3. Identify the real spectral subspace `V` spanned by the real and imaginary coefficients. Show that the limiting Gram operator is positive definite on `V`, including the case of coincident frequencies after grouping.
4. Treat `V={0}` separately. Otherwise choose one interval length working for every translation, prove a uniform inverse bound for the Gram operator restricted to `V`, and construct the density from the manuscript.
5. Check its pointwise bounds, total mass one, and exact zero vector mean. The denominator is positive by the same estimate that bounds the numerator away from zero.

Do not invert the Gram matrix on the whole ambient space unless full rank has been proved. No linear independence theorem for zero ordinates is needed or should be added as an assumption.

## 4. Formalize the Gaussian local-germ proof

The Gaussian proof is the shortest route to the report's explicit tradeoff. Its main obligations are:

- Prove polynomial-growth integrability against positive-rate exponentials and against Gaussian kernels. Keep the integral bound `C e k! a^{-k-1}` for `0<a<=1` explicit.
- Establish the Gaussian inversion identity by Fubini and the Fourier transform of a Gaussian. The integral starts on a positive vertical line, so no distributional boundary-value theory is required.
- Parameterize the finite contour rectangle inside the disk of holomorphy, prove the contour deformation, and bound its horizontal and left edges. Bound the two remaining vertical tails directly by polynomial growth.
- Prove the spatial Gaussian-tail bound, the lower bound greater than one half for the retained mass, and all parameter implications from `T>=max(1,4/R)` and `2/R<=H<=T/2`.
- Assemble the explicit `K_0` from the manuscript, restrict and normalize the Gaussian, and apply finite positive compression.
- Substitute `H=8(N+k+2) log(T)/R` and prove the eventual inequalities giving the logarithmic-window corollary.

The independent sinc-power appendix can be formalized later as a cross-check. It requires additional convolution and weak-derivative infrastructure for compactly supported splines. It is not a missing hypothesis in the Gaussian argument.

## 5. Formalize the arithmetic bridge under an explicit GRH assumption

The largest new analytic obligation is the smoothed explicit formula for the report's actual observable. The inspected source declarations do not already provide that theorem in the required form.

The bridge must supply:

- Character orthogonality for every reduced residue class and the logarithmic-derivative Dirichlet series in the absolutely convergent half-plane.
- A nonnegative smooth kernel supported in `[0,1]`, its entire transform, and rapid decay on fixed vertical strips.
- Smoothed Perron inversion, including agreement of ordinary and half-weight prime-power conventions after integration.
- A contour shift to real part `-1/4`, suitable common horizontal heights, a zero-count bound, logarithmic-derivative estimates, and the vanishing horizontal contributions.
- All residues: the principal pole at one, nontrivial zeros with multiplicity, and the at-most-double pole at zero. The last gives the retained `O((1+t)e^{-t/2})` term.
- The exact correction from an imprimitive character to its inducing primitive character, bounded by `O_q(1+log x)` before critical normalization.
- The sign and factor of the central contribution: each central zero contributes `-2` times its multiplicity. Prove the reality of `beta` by character conjugation and its invariance under removal of Euler factors.
- Absolute summability of the noncentral smoothed zero series, and grouping of equal ordinates across the whole finite list.

Once this bridge is proved, apply the Fourier lemma, form the probability measure obtained by adding the positive smoothing variable, prove Fubini's identity, and compress its vector integral. Translate from `t` to `x=exp(t)`.

The optional local-germ arithmetic application also needs the GRH prime-number-theorem bound to get polynomial growth after critical normalization. Prove the combined transform identity first in its domain of absolute termwise convergence, then continue the combined expression. Do not split the growing uncentered terms in the smaller half-plane where their separate integrals diverge.

## 6. Finish the integer and sharpness statements

The integer-cutoff argument is elementary but part of the actual theorem. Prove that replacing `x` by its ceiling changes the normalized prime-power error by `O((1+log x)/sqrt x)`, uniformly within the fixed multiplicative window. Merge duplicate cutoffs and preserve positive weights and the support bound.

For the matching lower bound, prove the exact difference between the modulus-one and odd-class sums by enumerating the powers of two. Prove equality of the two central multiplicities from `L_2(s)=(1-2^{-s}) zeta(s)` at `s=1/2`, then apply the triangle inequality to their positively averaged difference. This proof does not require a theorem that `zeta(1/2)` is nonzero.

## Completion criteria

A completed formalization should record the exact Lean and dependency versions, build the new files from a clean checkout, and inspect the transitive axioms of the exported results. The conditional prime theorem should expose its GRH proposition as an explicit hypothesis; the unconditional wrapper importing `Main.lean` should be a separate final artifact. The general local and Fourier theorems should have no GRH dependency. Any admitted lemma or unchecked external computation must remain visible in the status report rather than being described as a finished formal proof.

The current Python integer certificate could separately motivate a verified finite arithmetic checker, but formalizing that checker would certify only its fixed finite example. It would not discharge the analytic or GRH obligations above.
