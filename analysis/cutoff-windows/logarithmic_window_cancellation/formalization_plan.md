# Formalization roadmap

## Status and scope

This document is an implementation plan. The accompanying mathematical proofs have not been translated into, compiled by, or kernel-checked in Lean. The package contains no placeholder Lean modules and does not claim a completed formalization.

The existing source declarations `New.HasAnalyticLaplaceGerm` and `New.eventually_exists_signed_gammaWindow` were inspected at ProveIt commit `fc45ff3bda61ac55a2d6a098ad09df4d4d4d3d46`, in `Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/Lib/Analytic/SignedLaplaceCutoff.lean`. The source condition gives a holomorphic germ at zero agreeing locally, from the right, with the unilateral Laplace integral. `New/Reduction/Zeros/PrimeCutoff.lean` contains the private arithmetic bridge `primeRemainder_hasAnalyticLaplaceGerm`. The proposed analytic theorem needs no arithmetic bridge and no RH or GRH assumption.

Every new identifier below is a **proposed name**, not an assertion that Mathlib or the repository already contains that declaration. Before implementation, inspect the exact pinned Lean toolchain and dependency versions; locate usable library facts by their statements, rather than assuming names or APIs.

## Mathematical targets

Let `d >= 1`, let `m` be a nonnegative integer, and suppose measurable functions `f_j : [0,infinity) -> R` obey `|f_j(t)| <= C(1+t)^m`, with `C >= 0`. Suppose their Laplace transforms `H_j(s)` extend holomorphically to `|s| < r`, where `r > 0`. Set

`M = max_j sup_{|s| <= 3r/4} |H_j(s)|`, `a = r/4`.

For `n >= m+1`, put

`K_n(u) = sinc(a*u/n)^(2n)`, `h_n = 8n/r`,

where `sinc(x) = sin(x)/x` for `x != 0` and `sinc(0)=1`. For `T >= h_n`, normalize the nonnegative density `K_n(t-T)` on `[T-h_n,T+h_n]` to a probability measure `nu_(T,n)`. The first target is the explicit coordinate bound

`|integral f_j dnu_(T,n)| <= (3rM/16)*(8n/(rT))^n + 3C*2^(m+1)*(1+T)^m*4^(-n)`.

For every `B > 0`, choose

`n(T) = ceil(((B+m+2)/log 4) * log(T+2))`.

The second target is that, for every sufficiently large `T`, the maximum norm of the average is at most `T^(-B)`, with half-width at most

`[8(B+m+2)/(r log 4)]*log(T+2) + 8/r`.

The same probability density works for all coordinates. Exact quadrature requires at most `d+1` sample values in the measurable case and at most `d` in the continuous case. Both observation counts are sharp. A separate bounded smooth scalar example proves that the window order cannot universally be reduced to `o(log T)` at a prescribed algebraic accuracy.

## Implementation stages

### 1. Data and the link to the source germ

Represent vectors initially as `Fin d -> R`, with coordinatewise measurability and the maximum norm; take real functions defined on all of `R` but impose assumptions only on the nonnegative half-line. Explicitly relate the integral over `t > 0` in the source definition to integration over `[0,infinity)`; the endpoint is a Lebesgue null set.

Proposed declarations: `PolynomialGrowthOnNonneg`, `LaplaceDiskData`, and `analyticLaplaceGerms_finite_disk_data`.

The last lemma extracts a common positive disk radius and a finite bound `M` from finitely many instances of the source germ condition. An explicit-radius theorem should take disk data directly; the qualitative germ theorem should be a corollary. The identity theorem, polynomial-growth integrability for `Re s > 0`, and finite shrinking of neighborhoods must be discharged explicitly.

### 2. Positive sinc kernel and interval convolutions

Define the uniform density on `[-delta,delta]`, where `delta=a/n`, and its `2n`-fold convolution `P_n`. Establish mass one, nonnegativity, support in `[-2a,2a]`, and

`K_n(u) = integral P_n(xi)*exp(i*xi*u) dxi`.

Proposed names: `sincPower_nonneg`, `intervalConvolution_probability`, `intervalConvolution_support`, and `sincPower_fourier_representation`.

Fix the Fourier convention at this stage. The paper uses `exp(i*xi*u)`, without a `2*pi` factor; any Fourier API using another normalization needs an explicit conversion lemma.

### 3. Derivative estimates without hidden regularity assumptions

Prove that the weak derivatives through order `n` belong to `L1` and satisfy `||D^j P_n||_1 <= (n/a)^j`. One route is convolution of finite signed measures. Another, potentially easier to implement, is the explicit finite-difference formula: if `R_k` is the `k`-fold interval convolution, then

`D^j P_n(x) = (2*delta)^(-j) * sum_{k=0}^j (-1)^k*binom(j,k)*R_(2n-j)(x+(j-2k)*delta)`

almost everywhere. The `L1` estimate follows by the triangle inequality and translation invariance. Prove the recurrence for interval averages and absolute continuity, then derive the formula. Handle `n=1` separately if the chosen classical-derivative API otherwise requires more continuity. A piecewise polynomial proof is an alternative; distribution theory is not mandatory.

Proposed names: `intervalConvolution_weakDerivative_formula` and `intervalConvolution_derivative_L1_bound`.

### 4. Abel limiting identity

For `epsilon > 0`, establish the integral identity using absolute-integrability estimates and Fubini. Then let `epsilon` tend to zero to obtain

`integral_0^infinity f_j(v)*K_n(v-T) dv = integral P_n(xi)*H_j(-i*xi)*exp(-i*T*xi) dxi`.

On the time side, `2n > m+1` supplies the integrable polynomially weighted tail. On the frequency side, the support lies inside the disk of continuation and `H_j(epsilon-i*xi)` is uniformly bounded for small positive `epsilon`. Record both dominating functions.

Proposed name: `laplace_sincPower_abel_identity`.

### 5. Cauchy estimates and repeated integration by parts

For `|xi| <= r/2`, Cauchy's estimate on radius `r/4` gives `|H_j^(k)(-i*xi)| <= M*k!*(4/r)^k`. Combine it with stage 3, the product rule, and `k! <= n^k` for `k <= n`. The compactly supported product has an `n`-th weak derivative of `L1` norm at most `M*(8n/r)^n`.

Prove an appropriate compact-support integration-by-parts lemma, or apply the classical formula interval by interval after verifying cancellation at all knots. In particular, compact support alone is not a substitute for checking the derivative regularity and boundary terms. The result is an unnormalized mean bounded by `M*(8n/(rT))^n`.

Proposed names: `laplaceDisk_cauchy_derivative_bound`, `bspline_laplace_product_derivative_bound`, and `sincPower_full_mean_bound`.

### 6. Truncation, normalization, and the logarithmic schedule

Prove the denominator bound `integral_(-h_n)^(h_n) K_n >= 16/(3r)` using the elementary sinc lower bound and Bernoulli's inequality. Bound the removed tails by integrating powers of `|u|` outside `h_n`; all exponents and denominators should remain explicit. Normalize only after positivity and finiteness are established.

Proposed names: `sincPower_window_mass_lower`, `sincPower_polynomial_tail_bound`, `positiveWindow_explicit_error`, and `eventually_logWindow_average_small`.

The asymptotic step must verify `n(T) >= m+1` and `h_n(T) <= T` eventually, deal with the ceiling, and bound each error term separately. Its threshold may depend on `C,M,r,m,B`; its chosen density and displayed width do not depend on the functions or their coordinate count.

### 7. Required finite quadrature and continuous-path refinement

For measurable vectors, prove a finite-dimensional barycenter lemma showing that the expectation belongs to the actual convex hull of sample values, not merely its closure. A separation argument followed by induction on affine dimension gives this: a supporting functional vanishing at the expectation vanishes almost everywhere, reducing the dimension. Apply Caratheodory after the induction. This also permits excluding a prescribed null set.

Proposed names: `integral_mem_convexHull_ae_range` and `positiveWindow_quadrature_le_dim_succ`.

For continuous vectors, the image of the compact interval is compact and connected. Apply the Fenchel–Eggleston strengthening of Caratheodory to obtain at most `d` nodes. This refinement is a required target of the final report, not merely an optional enhancement. The scalar `d=1` conclusion is a near-zero value in the window.

Proposed names: `connectedImage_convex_combination_le_dim` and `positiveWindow_continuous_quadrature_le_dim`.

A candidate third-party implementation was located in Matteo Nerini's `InfoTheoryLib/ForMathlib/FenchelEggleston.lean`, at commit `095e96d7fcc3b52f04fb1c5e3de377111bc039b8`. Its documented declaration `exists_convex_combination_le_finrank` has the required connected-set conclusion. This is not being represented as a Mathlib declaration. Its source was inspected but not compiled here; version compatibility, license preservation, dependencies, and the kernel-check result must be established before reuse. Alternatively, formalize the connectedness/barycentric proof directly. Source URL: https://github.com/matteonerini/infotheorylib/blob/095e96d7fcc3b52f04fb1c5e3de377111bc039b8/InfoTheoryLib/ForMathlib/FenchelEggleston.lean .

### 8. Sharpness as independent modules

Formalize the report's reciprocal-binomial polynomial estimate and coefficient norm first. Then construct its compact-band localized functions as Fourier transforms of finite measures; prove convergence of the translated measure series in total variation, the fixed spectral support, the analytic Laplace representation, and the positive plateaus. The quantifiers must remain: for each `B>0`, one fixed function obstructs every radius schedule `h(T)=o(log T)` at infinitely many centers. Finite numerical checks cannot establish this infinite assertion.

Proposed names: `suboscillationPolynomial_bounds`, `localizedPacket_fixedSpectrum`, `packetSeries_analyticLaplaceGerm`, and `logWindow_order_obstruction`.

For observation-count sharpness, use exactly the simplex and star in the report: `v_0=(-1,...,-1)`, `v_j=e_j`. The measurable periodic example visits all vertices equally. The continuous example travels from `v_0` to `v_j` and back in two time intervals of length `tau=1/[d(d+1)]`, with dwell time `(d-1)*tau` at the leaf. Verify period one and zero mean. Missing barycentric labels force maximum-norm error at least `1/(2d-1)`. Separately prove the periodic Laplace quotient and its removable singularity at zero. The continuous example needs `d` observations, while the measurable example needs `d+1`; handle `d=1` explicitly.

Proposed names: `meanZero_periodic_hasAnalyticLaplaceGerm`, `simplex_missing_vertex_gap`, `star_missing_arm_gap`, and `positive_quadrature_node_counts_sharp`.

## Completion criteria

An eventual formalization should include exact version pins, successful builds of every new module, and the final theorem statements with all hypotheses visible. Audit the final declarations' axioms and transitive imports using Lean's own reporting facilities. There must be no unproved placeholders or assumptions containing the desired conclusion. External source inspection, numerical experiments, and exact finite arithmetic checks should remain separately labeled from kernel verification. Only after these steps may the new results be described as Lean-verified.
