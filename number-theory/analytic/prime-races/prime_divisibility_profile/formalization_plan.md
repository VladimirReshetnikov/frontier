# Lean integration plan (uncompiled)

## Interface and dependency order

The supplied checkout has `src/Main.lean` importing `New.Main`, with the theorem
`LFunction_eq_zero_re : DirichletLZerosOnLine`, defined in `src/Statements.lean`.
The theorem is directly applicable to primitive inducing characters. No changes to
`Main` or the existing proof are required. Use a downstream module. The following
are mathematical contracts, not assertions that particular Lean API names already exist.

1. `Ramp/Centering`: define a finite sum over natural numbers ≤ floor(x), with
   the von Mangoldt weight and complex Dirichlet characters. Prove finite partial
   summation, absolute integrability of the centered tail, and its expression
   in terms of `L'/L(1)` for nonprincipal characters. Treat principal character
   separately to account for all finite Euler factors.
2. `Ramp/ExplicitFormula`: state the integrated explicit formula for primitive
   inducing characters, with zero multiplicities and the order-one Hadamard
   product. Obtain the uniform GRH character Chebyshev estimate using the usual
   zero counting and truncated formula (paper, Section 3). Existing ramp-transform
   code in `New/Reduction/Zeros/PrimeError.lean` is an anchor, not a direct proof
   of the untwisted explicit formula. The contour argument and zero multiset
   enumeration are the main analytic formalization work.
3. `Ramp/Recurrence`: general theorem for a summable family of nonnegative real
   masses, real frequencies, and finite list of unit-modulus complex coefficients.
   Prove uniform convergence by the Weierstrass M-test. For finite truncations,
   prove relatively dense recurrence via compactness of the closure of the image
   of the one-parameter subgroup in a finite torus. This is independent of GRH.
4. `Ramp/Extremal`: for identity coefficient identically 1, use the real part
   of each exponential and weighted Cauchy–Schwarz. The scalar stability lemma
   follows from `norm(exp(iθ)-1)^2 = 2*(1-cos θ)`.
5. `Ramp/PrimeProfile`: evaluate zero mass through the Hadamard difference at 1
   and 0; use the completed functional equation, exact digamma special values,
   and the ζ mass. Use character orthogonality for the finite q² truncation;
   bound the two progression tails by a harmonic sum. All constants in the
   final q-aspect asymptotic must be uniform.
6. `Ramp/Recover`: for a prime q and `1 ≤ n < m ≤ M < q/2`, the least positive
   representatives r,s of `m/n`, `n/m` satisfy `n*r = m + k*q` and
   `m*s = n + l*q` with k≥0, l≥1. Split on n∣m; if n∤m then k≥1.
   Consequently the reconstruction estimate is elementary. The threshold
   theorem only uses positivity of log 2 and the definition of von Mangoldt.

## Main mathematical target

For `q` tending to infinity through primes, with
`M(q) = floor(sqrt(q)/log(q))`, eventually for every real lower cutoff X,
there exists `x ≥ X` (indeed an integer x is possible) such that for every
`1 ≤ n < m ≤ M(q)`, the reading
`-(m/n) * E_q(x; m*n⁻¹)` exceeds `log(2)/2` iff `m = n*p^k`
for some prime p and integer k ≥ 1. Here `E_q` is defined in equation (1)
of the manuscript and its centering must be the exact one, not a numerical
approximation. All zero multiplicities, including ordinate 0, are retained.

## Verification status

Only the mathematical proof and finite numerical calculations were completed.
The plan is deliberately not presented as Lean syntax: no untested declaration
names, `sorry`, fabricated compiler output, or hidden axioms are introduced.
