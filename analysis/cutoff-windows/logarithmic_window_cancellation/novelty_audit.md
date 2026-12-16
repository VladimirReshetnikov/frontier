# Source and novelty audit: logarithmic positive-averaging windows

This is a research audit, not a claim of exhaustive historical priority. It records the distinction between the proposed theorem, the supplied repository, and several close primary literature sources.

## Pinned source

Repository: `VladimirReshetnikov/ProveIt`.

Commit: `fc45ff3bda61ac55a2d6a098ad09df4d4d4d3d46` (2026-11-29 02:12:20 UTC).

The current merged Article contains 32 section files, all downloaded to a temporary audit copy and searched. The Article README describes a merger of 242 reports into 1,140 pages with 1,517 results; those are the repository's counts, not independently recomputed counts. The included `audit/theorem_and_heading_index.tsv` inventories section headings and theorem-like statements, and `audit/pin_and_source_manifest.json` records Git object identifiers. Full repository sources can be retrieved from the pinned links below. Seventeen proposal README files were also reviewed.

Pinned main source path:

https://github.com/VladimirReshetnikov/ProveIt/tree/fc45ff3bda61ac55a2d6a098ad09df4d4d4d3d46/Analysis/GeneralizedRiemannHypothesis

The new argument is motivated by `Lean/grh/src/Lib/Analytic/SignedLaplaceCutoff.lean`, in particular `HasAnalyticLaplaceGerm` and `eventually_exists_signed_gammaWindow`. It isolates the analytic-germ/positive-kernel mechanism and does not use RH or GRH as a premise. The audit does not certify the repository's RH/GRH proof.

## Proposed result and the defensible novelty boundary

For a finite vector of polynomially bounded real measurable functions on the positive half-line, whose unilateral Laplace transforms extend holomorphically across a fixed disk about zero, one explicit common positive probability density on every sufficiently late interval of radius `C log T` has vector average at most `T^(-B)`, for each prescribed `B>0`. The density depends only on the analytic radius, growth exponent, precision, and center. Positive quadrature compresses its vector average to at most `d+1` actual sample values. For continuous vectors, the classical Fenchel–Eggleston refinement improves this to `d` samples. Continuity also gives a scalar near-zero point for every scalar combination. Explicit periodic examples show that neither node count can be reduced within the analytic-germ class; the underlying convex-geometric bounds themselves are classical.

A matching order-of-growth obstruction is supplied by a single bounded smooth real function for each prescribed precision exponent: it has a fixed compact Fourier band separated from zero, a uniformly bounded analytic Laplace germ, and infinitely many positive plateaus of radius proportional to `log T`, with heights larger than the requested algebraic error. Hence no universal `o(log T)` window works.

No exact statement of this combination was found in the pinned Article corpus or the primary papers inspected below. That is a bounded search result, not proof of world-first priority. The positive-kernel principle, convolution-of-intervals cutoff construction, finite-dimensional positive quadrature, suboscillation construction, and existence of long zero-free intervals all have predecessors and should not be described individually as new.

## Closest existing repository results: excluded repeats

| Source and label | Existing result | Difference from the proposed theorem |
|---|---|---|
| `Article/sections/ana.tex`, `ana:thm:window` | A common positive truncated Gamma average on `[t,Lt]` has exponential precision, for suitable exponentially bounded functions and analytic continuation; continuous vectors admit `d+1` atoms. | The proposed theorem exploits polynomial growth to obtain additive logarithmic rather than linear window radius. Positive common averaging and `d+1`-node compression are already present. |
| Same section, `ana:thm:schedule` | For a broad polar class and an exponential precision target, the universal window-schedule condition is `H(t)/t -> infinity`. | Different growth and error regime. The proposed logarithmic radius does not contradict this theorem. |
| `Article/sections/flu.tex`, `zer:lem:laplace` | Positive common averages on `[T,(1+tau)T]` can be exponentially small when a vector Laplace transform is holomorphic near zero and in the right half-plane. | This is a particularly close linear-window antecedent. |
| Same section, `zer:cor:smoothbalance` | Smoothed fixed-modulus prime-error vectors have exact convex balancing in bounded logarithmic-coordinate windows, even with a ball of attainable target vectors. | Extra arithmetic almost-periodic structure is essential. Applying our generic result to these same normalized prime errors would not be a new prime-race consequence. |
| `Article/sections/fil.tex`, `rec:thm:uniformavg` | Positive filters annihilate low frequencies of an absolutely summable trigonometric series and suppress higher frequencies; logarithmic support in the cutoff yields doubly logarithmic precision width. | Requires a specified discrete spectral set and its counting properties. |
| Same section, `rec:thm:polylogavg` | Under the source's GRH input, corrected prime-ramp averages can achieve arbitrary algebraic precision using `O(log log X)` dilation width and finitely many positive nodes. | Again a specialized arithmetic spectral construction. It must not be repackaged as a new application of our theorem. |

Pinned links to the three closest files:

- https://github.com/VladimirReshetnikov/ProveIt/blob/fc45ff3bda61ac55a2d6a098ad09df4d4d4d3d46/Analysis/GeneralizedRiemannHypothesis/Article/sections/ana.tex
- https://github.com/VladimirReshetnikov/ProveIt/blob/fc45ff3bda61ac55a2d6a098ad09df4d4d4d3d46/Analysis/GeneralizedRiemannHypothesis/Article/sections/flu.tex
- https://github.com/VladimirReshetnikov/ProveIt/blob/fc45ff3bda61ac55a2d6a098ad09df4d4d4d3d46/Analysis/GeneralizedRiemannHypothesis/Article/sections/fil.tex

The other corpus sections cover spanning completion, Li moments and heat semigroups, nonabelian reductions, particular Galois groups, degree-two Artin representations, prime races, zero recovery and character recovery, Hermitian couplings, Euler-factor matching, published GRH consequences, small-prime products and codes, quadratic class groups, CM coefficients, sparse singular-modulus equations, progression-free sets, graph towers and quantum walks, random matrix compressions, torsion specialization, coefficient fields, Lubin–Tate jets, and Selmer/K-theory. None of the theorem-title and targeted full-text searches revealed the proposed generic logarithmic-window theorem.

## Primary literature inspected

### Eremenko, 2025

A. Eremenko, *Oscillation of functions and analytic continuation of Laplace transforms*, January 8, 2025.

https://www.math.purdue.edu/~eremenko/Pdf/laplace.pdf

Theorem 2 relates continuation across an imaginary segment to maximum density of sign changes. The paper is a direct conceptual antecedent connecting oscillation and Laplace continuation. The inspected statements do not give the proposed amplitude-sensitive, every-center, positive finite-window quadrature theorem.

### Eremenko–Novikov, 2004

A. Eremenko and D. Novikov, *Oscillation of Fourier integrals with a spectral gap*, Journal de Mathématiques Pures et Appliquées 83 (2004), 313–365. DOI: 10.1016/S0021-7824(03)00064-3.

Author PDF: https://www.math.purdue.edu/~eremenko/dvi/novik1011.pdf

Example 1 constructs a bounded, integrable real entire function with a prescribed compact spectral gap and zero-free intervals of unbounded length. Thus arbitrarily long sign-preserving intervals are not new. The construction and example as stated do not give the quantitative polynomial-height versus logarithmic-radius lower bound, with a single fixed function and fixed global norm/germ bounds, needed for the proposed sharpness result. Their main oscillation theorem concerns sign-change density, not an exclusion of sparse small-amplitude positive plateaus.

### Chremmos–Chen–Fikioris, 2017

I. Chremmos, Y. Chen, G. Fikioris, *Suboscillations with arbitrary shape*, Journal of Physics A: Mathematical and Theoretical, DOI: 10.1088/1751-8121/aa7c67.

https://arxiv.org/abs/1705.02977

https://arxiv.org/pdf/1705.02977

This paper constructs functions with a fixed compact band separated from zero that approximate arbitrary analytic profiles on any specified finite interval. Its method combines a carrier, an approximating polynomial, and a band-limited envelope. It is an explicit predecessor for the suboscillatory packet idea. The proposed lower proof instead uses a truncated reciprocal-binomial polynomial and records an elementary exponential normalization bound, then glues translated packets into one function with the required quantitative plateaus. The individual idea of a nearly constant high-pass packet should be credited rather than claimed new.

### Debruyne, 2026

G. Debruyne, *A general quantified Ingham–Karamata Tauberian theorem*, Advances in Mathematics 493 (2026), 110920. DOI: 10.1016/j.aim.2026.110920.

https://arxiv.org/abs/2411.03809

https://arxiv.org/pdf/2411.03809

Lemma 3.2 and Section 4.4 of the inspected preprint construct a sequence of Fourier cutoffs by convolving interval densities, control derivatives through order `n` by powers of `Cn`, and integrate by parts `n` times. These are direct predecessors of the upper proof technique. The main theorem imposes a Tauberian regularity condition and global transform boundary hypotheses to obtain pointwise decay; the inspected statements do not assert the proposed compact positive average on every logarithmic window from merely a local analytic germ. The technique should be presented as a transparent specialization and adaptation of familiar cutoff methods, not as an invented analytic principle.

### Other nearby results

G. Debruyne and J. Vindas, *Optimal Tauberian constant in Ingham's theorem for Laplace transforms*, https://arxiv.org/abs/1705.00667, establishes sharp finite-band Tauberian constants for antiderivative asymptotics. M. Mitkovski and A. Poltoratski, *Determinacy for measures*, https://people.math.wisc.edu/~poltoratski/Determinacy.pdf, Theorem 1.7 controls sign changes through uniform sequences associated with a spectral gap. These confirm the established setting but do not match the proposed window-and-amplitude formulation in the inspected statements.

## Independent mathematical audit of the current proof notes

The upper estimate was checked directly: the `2n`-fold interval convolution has the claimed compact frequency support; its weak derivatives through order `n` have the asserted `L1` norm; Cauchy's derivative estimates and Leibniz' rule give the stated transform term; the denominator lower bound and polynomially weighted sinc tail yield the displayed constants. The vector estimate is naturally in the maximum norm. Euclidean norm introduces a factor `sqrt(d)`, absorbed by a slightly stronger precision exponent or the eventual threshold.

The continuous `d`-node improvement is the established Fenchel–Eggleston theorem applied to the connected image of an interval. A third-party Lean implementation was located at https://github.com/matteonerini/infotheorylib/blob/095e96d7fcc3b52f04fb1c5e3de377111bc039b8/InfoTheoryLib/ForMathlib/FenchelEggleston.lean . Its source was inspected, not compiled here. It is a candidate dependency for future formalization, not evidence that the new analytic theorem has been formalized.

The lower construction was also checked: the reciprocal-binomial remainder estimate, coefficient norm, fixed spectral band, positive envelope bound, interference estimate of order `T_n^(-2)`, and analytic-germ norm bound are consistent. For each prescribed `B`, one fixed function works at infinitely many centers. The fixed band and the bounds on the function and germ are independent of `B`. This is exactly enough to rule out any universally valid `o(log T)` window for prescribed algebraic precision.

## Suggested wording

“We derive a self-contained logarithmic-window refinement of the source's positive Laplace-kernel mechanism, and prove that its window order is sharp. We have not found this exact formulation in the pinned repository or the primary works reviewed here. This is a source-relative novelty claim; exhaustive historical priority and Lean formalization are not asserted.”

