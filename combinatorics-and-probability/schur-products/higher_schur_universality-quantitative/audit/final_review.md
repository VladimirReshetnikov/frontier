# Independent manuscript proof review

Date: 28 November 2026.

## Result of the review

I reviewed the assembled manuscript `paper.tex` and sections 01–07, its principal source argument, the quantitative appendix before and after integration, and the accompanying verification program and outputs. I found no unresolved mathematical gap in the stated all-finite-field fixed-degree kernel theorem, the stretched-exponential estimate, or the Schur-power and Reed–Muller corollaries under their stated assumptions.

This is an additional automated mathematical review within the same research session. It is not independent human peer review, formal verification, or a guarantee against undiscovered errors. The published analytic-rank/partition-rank theorem is used as an external input, rather than reproved. No Lean proof of the new statements was built or included.

## Main logical chain checked

### 1. Complete kernel law

The strengthened Fourier criterion uses a uniform lower bound on `Pr(f(x) != 0)`, rather than an absolute Fourier gap. This distinction is necessary: constants and nonconstant trace-zero functions can have additive-character bias of modulus one. The proof sums the Fourier coefficients on the span of exceptional vectors as a whole, obtaining an actual vanishing probability; it does not apply an invalid strict absolute-bias estimate to every polynomial.

The exceptional-span count `|B|^r q^((s-r)D)` cancels the main probability factor at `N=D+u`. Fixed-dimensional subspace-inclusion discrepancies therefore tend to zero. The manuscript then uses truncated Gaussian Möbius inversion and a first-moment tail bound to recover total variation on all actual subspaces. Moment convergence alone would not justify this positioned-subspace conclusion; the needed additional inversion argument is present.

### 2. All finite fields and small characteristic

The support estimate `Pr(f(x) != 0) >= q^(-d)` is valid for every nonzero reduced polynomial of degree at most `d`. The leading-coefficient induction accounts for the restriction that every individual exponent is below `q`.

For `q=p^a`, writing the field trace of `f` in `am` prime-field coordinates does not increase total degree. Its `d`-fold additive derivative is a multilinear tensor. Repeated Cauchy–Schwarz gives the required lower bound on its bias. The tensor-counting step counts actual partition-rank decompositions; it does not count arbitrary outer functions in a functional-rank representation.

The map from reduced polynomials to these tensors need not be injective. The manuscript needs only its fiber bound. Evaluating the tensor on distinct original coordinate directions recovers `Tr(c_I z)` for each degree-`d` squarefree coefficient. Nondegeneracy of the trace pairing recovers `c_I`. All remaining monomials have support at most `d-1`, so their number is `O(m^(d-1))`. This argument works when `p <= d`, including binary cubics and nonprime finite fields, without dividing by `d!`.

The resulting exceptional set has logarithmic size `O(m^(d-1)(log D)^b_d)` at cutoff `D^(-2)`, which is `o(D)` when `D >= delta m^d`. All estimates are uniform over the coefficient subspace `E_m`.

### 3. Quantitative comparison

For `alpha=1/[4(b_d+1)]`, cutoff `epsilon=exp(-m^alpha)`, and `M=floor(m^alpha/(8 log q))`, the growing-order estimates are valid through `s=2M+1`. In particular,

- `D q^s epsilon = o(1)` uniformly in that range;
- `s log_q |B| = O(m^(d-3/4)) = o(D)`;
- `M^2 = o(D)`.

The proof retains the crucial Gaussian factor in
`Delta_s <= C D epsilon q^(-s(s+u-1)) + exp(-cD)`.
After multiplying the Möbius coefficient and flag count, the exponent is
`-k^2-kj-j^2/2+(1-u)k+(1/2-u)j`, whose double series is summable for fixed `u`.
The truncation remainder uses moments of order at most `2M+1`, and has quadratic decay in `M`. The first-moment dimension tail is `O(q^(-M))`. These bounds establish `C exp(-c m^alpha)` for the full positioned-kernel distance. No practical small threshold or numerical values of the constants are asserted.

### 4. Nullity normalization and code models

The finite rectangular-matrix nullity formula and its limiting law have the correct sign convention for negative offsets. Maximal rank corresponds to nullity `max(0,-u)` and has limiting probability `gamma_infinity/gamma_|u|`.

The coefficient space of the `d`th Schur power is correctly taken to be the image of homogeneous degree-`d` polynomials as functions. Its reduced-monomial basis consists of positive degrees at most `d` congruent to `d` modulo `q-1`. In particular, for binary fields its dimension is the sum of binomial coefficients from degree 1 through `d`, excluding the constant. Formal homogeneous dimension is not incorrectly used in small characteristic.

The independent-generator model is conditioned on full row rank to obtain a uniform code. The conditioning cost tends to zero at the fixed-degree threshold because `d>=2`. Systematic generators instead impose `m` deterministic constraints and reduce the coefficient space to `E_m^0` of dimension `D-m`. The positioned-kernel comparison for that model is correctly restricted to `E_m^0`. The manuscript does not claim the output Schur-power code itself is uniform.

The all-lengths maximum-rank profile is justified by monotonicity on both sides of the threshold, the fixed-offset theorem at the two endpoints, and the uniform lower bound `gamma_infinity` on the generator-full-rank probability. This conclusion is qualitative away from fixed offsets; no unsupported quantitative estimate uniform in every offset is claimed.

The additional raw-matrix comparison is correct: an evaluation matrix has at most `q^(mN)` possible values, so its total variation distance from a uniform `N` by `D` matrix is at least `1-q^(-N(D-m))`, tending to one in the stated regime. There is no contradiction with convergence of the kernels.

### 5. Reed–Muller erasures

The elementary duality proof for `RM_q(d,m)` has the correct exponent and complementary dimension count. Restricting the parity-check matrix to `N=D+u` erased coordinates gives ambiguity dimension `J=u+R`, where `R` is the coefficient-kernel dimension. Hence the limit is `pi_(q,-u)`, rather than `pi_(q,u)`. Unique recovery is impossible when `u>0`, and for `u<=0` its limiting probability is the stated infinite product.

Sampling a uniform erased set is obtained by conditioning independent points to be distinct. The collision cost `O(m^(2d)q^(-m))` is absorbed by the claimed stretched-exponential estimate. The interpretation in terms of maximum-likelihood uniqueness is precise and does not assert an efficient decoding algorithm.

## Verification and source checks

I examined the program's finite-field arithmetic, Gaussian inversion checks, exact rectangular rank counts, reduced homogeneous bases, trace-polarization tests, positioned-kernel dynamic programs, and Monte Carlo sampling conventions. The reported checks are consistent with the proofs. In particular, the binary cubic simulations use the constant-free Schur function space, whereas the full Reed–Muller coefficient space includes the constant. Small-sample collision effects are reported explicitly, and the numerical experiments are not presented as a proof of an asymptotic assertion.

The repository source already contains the quadratic relation-space theorem and Schur-square law. The manuscript credits those results and reproduces the strengthened argument it needs, so it does not depend on an unreviewed RH or GRH claim. The Milićević Theorem 3 and Janzer Theorem 1.10 inputs were checked in their primary PDFs. Randriambololona's Problem 23 was checked in the author-hosted extended paper. The fixed-degree versus variable-degree distinction is maintained.

The related-work description of Bhandari–Harsha–Saptharishi–Srinivasan matches its primary abstract: it includes growing degrees and samples a fixed proportion below the dimension threshold. The description of Guruswami–Mosheiff matches its local-property and stochastic-channel transfer scope. A minor bibliography issue was reported and corrected: the published Guruswami–Mosheiff paper is 38 pages, not 37. This does not affect any argument.

The separate `novelty_audit.md` records the bounded repository and literature comparison. No claim of exhaustive priority, an externally recognized breakthrough, external peer review, or Lean verification follows from this review.
