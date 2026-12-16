# Verification and scope

Review date: 28 November 2026 (client date).

## The mathematical claim delivered

For each fixed finite field and fixed degree at least two, sufficiently large subspaces of reduced polynomial functions have the same complete coefficient-kernel distribution, in total variation at each fixed offset from square dimension, as independent uniform equations. The comparison extends to the whole future nested kernel process. It yields the exact constant-offset law for every fixed Schur power of a random linear code, uniform rank comparison over all code lengths, and a universal interpolation-overhead law with convergence of all fixed moments.

The hypothesis on a general subspace of dimension D in n variables is

    D / [n^(d-1) (1 + log_q D) (1 + log_q(2 + log_q D))] -> infinity.

There is no characteristic restriction relative to the degree. Schur powers use the functional dimension D_q(k,d), after the identities X_i^q = X_i have been removed. In the binary case this dimension is the sum of binomial(k,j) for 1 <= j <= d, with the usual zero convention.

## Proof review

Two separate AI-assisted review passes examined the completed manuscript. Neither found a remaining substantive error or missing hypothesis. These passes are additional checks, not a claim of independent human refereeing or a machine-checked theorem.

The reviews specifically checked:

1. **Small characteristic.** The d-fold formal difference is multilinear in its increment blocks in every characteristic. Distinct-coordinate directions recover each squarefree degree-d coefficient with coefficient one. The remaining polarization fibers have dimension O(n^(d-1)); division by d! is unnecessary.
2. **Counting biased functions.** The Gowers inequality, the external partition-rank bound, direct counting of multilinear factor coefficients, and the fiber bound give the stated exceptional-family size. The argument does not count arbitrary outer functions of lower-degree polynomials.
3. **The zero-probability criterion.** The Fourier sum over the span of the exceptional vectors is retained as an actual simultaneous-zero probability. This remains valid when individual nonzero Fourier coefficients have absolute value one, including constants and extension-field trace phenomena.
4. **Complete kernels.** The Gaussian-binomial partial sum, its sign, flag count, and summed inversion remainder recover exact subspace probabilities. The argument proves more than convergence of rank moments.
5. **The infinite future process.** A good initial kernel remains good under taking subspaces. Coupling the restricted functionals and bounding the expected iid absorption time controls the whole future path, including absorption.
6. **Uniform random codes.** Conditioning an iid generator on full row rank is negligible near the polynomial threshold. Over all lengths it is instead handled using the uniform positive lower bound on that conditioning probability. No negligible-conditioning assertion is made at length k.
7. **All lengths and the infinite product.** Prefix monotonicity controls lengths outside a fixed central window. The omitted tail of the finite iid maximal-rank product is bounded by q^(-D)/(q-1), uniformly in length.
8. **Interpolation moments.** A line-count union bound supplies a uniform exponential tail. Moment convergence is not inferred from weak convergence alone.
9. **Sharpness and special models.** The common-factor example disproves general universality at dimension of order n^(d-1). Systematic generators compare kernels within the fixed subspace forced by their identity columns. Distinct and projective sampling use collision bounds at a fixed offset.

## External dependencies and provenance

The repository is pinned at commit `1cc12846e422a552c874341eb0f718f426535be2`. Its relation-space criterion and quadratic applications supply the method being extended. The higher-power question occurs under `spn:q:codes` in `Analysis/GeneralizedRiemannHypothesis/Article/sections/cmp.tex`.

The deep external theorem used is Moshkovitz–Zhu, *Quasi-linear relation between partition and analytic rank*, arXiv:2211.05780v2, Theorem 2. The paper states the imported result explicitly. Janzer's earlier polynomial bound is sufficient for the full polynomial-space and Schur-power corollaries, though the sharper arbitrary-subspace dimension condition uses Moshkovitz–Zhu.

No RH or GRH theorem is assumed. The repository's RH development was not rebuilt. No completed Lean formalization of the new result is included. The file `formalization/PLAN.md` records the outstanding formalization work, including the deep external dependency.

## Executed exact checks

`code/exact_checks.py` completed successfully using integers and `fractions.Fraction`:

- 468 Gaussian-binomial partial-sum identities;
- 196 finite iid rank normalizations;
- 784 Gaussian moments;
- direct enumeration of 689 binary matrices of sizes at most 3 by 3;
- 90 homogeneous-monomial reductions against the functional dimension formula;
- four exact structured evaluation models, with canonical row-space distributions, iid mass on unattained subspaces, and independent occupancy and coefficient-zero-count checks.

These computations test finite identities and examples, not the asymptotic theorem. The deliberately small structured examples can be far from the limiting law. For example, binary cubic functions in three variables have functional dimension seven; seven random samples give full rank with exact probability 315/131072. This is approximately 0.002403, far below the corresponding 7 by 7 iid probability of approximately 0.291056. The manuscript reports this discrepancy rather than treating small simulations as proof of convergence.

`code/limit_laws.py` computes the displayed limiting probabilities and moment values with exact rational enclosures. The infinite-product enclosures use 100 factors and a geometric tail bound. The figures visualize the derived limiting laws and do not fit data.

## Novelty assessment

The precise theorem was not found in the inspected repository or targeted prior-art search. The search covered higher Schur powers, polynomial evaluation kernels, constant-offset rank distributions, finite-field Veronese matrices, and affine/projective Reed–Muller puncturing. It included older random-square results, known binary threshold results, puncturing universality, and recent higher-power and binary-rank literature. `source_manifest.json` records the reviewed sources and the exact repository snapshot.

The contribution asserted is the constant-offset distribution and complete relation-space/process comparison, including small characteristic and the correct Frobenius quotient. Qualitative binary rank thresholds away from the critical window already have substantial prior work. The result supplies the fixed-field, fixed-degree asymptotic branch of Randriambololona's Problem 23. It does not settle the growing-degree question or provide exact finite-size probabilities.

An unsuccessful targeted search is not a worldwide novelty certificate. Priority remains provisional, and the label “breakthrough” is not established by the search or the internal reviews.

## Delivery checks

The PDF was built with three successful compilation passes. `build_summary.json` records the final build result. All pages were rendered for visual inspection, with detailed inspection of the theorem statements, central inversion argument, figure, numerical tables, and evidence section. `visual_review.json` records the final PDF hash and page count. `SHA256SUMS` covers the delivered files; the ZIP was tested for integrity.
