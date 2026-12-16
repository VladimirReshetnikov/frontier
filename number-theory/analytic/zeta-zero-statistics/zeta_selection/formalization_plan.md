# Formalization plan and exact proof boundary

This is a plan, not a completed Lean formalization. No file in this package asserts
that the new asymptotic results have been compiled or kernel checked. There are no
`sorry`-filled files presented as finished proofs.

## Existing source interface

At ProveIt commit fc45ff3bda61ac55a2d6a098ad09df4d4d4d3d46:

- `Analysis/GeneralizedRiemannHypothesis/Lean/grh/src/Main.lean` exports
  `riemannHypothesis : RiemannHypothesis`.
- `src/Statements.lean` records the public zeta and Dirichlet L-function statements.
- `src/Lib/General/LinearAlgebra/MinorProducts.lean` contains
  `New.det_mul_eq_sum_minors`, the finite Cauchy–Binet interface.
- `src/Lib/General/LinearAlgebra/GramDeterminant.lean` supplies positive Gram
  determinant identities and bounds.

The proposed development uses the first theorem for the xi factorization and the
finite minor viewpoint for its combinatorial definition. It need not import the
automorphic objects into the probability lemmas.

## Suggested modules

1. **FiniteWeightedSubsets**
   Define the elementary symmetric sum over finite subsets of fixed cardinality.
   Prove positivity, coefficient-of-product identity, decomposition over a partition,
   and the exact conditional Bernoulli formula. Use nonnegative real weights and
   require a positive normalizer explicitly. The supplied rational calculation
   independently checks these identities on a finite example.

2. **SummableWeightedSubsets**
   For a countable sequence of positive summable weights, define the law on Finset Nat
   of cardinality n. Prove normalizer <= (sum weights)^n/n!, passage from finite
   products, and equivalence with independent Bernoulli occupation conditioned on
   count n. Distinct labels must be retained when heights repeat.

3. **BernoulliLocalLimit**
   Formalize the countable triangular-array local limit theorem used in the paper.
   Key inequality: the characteristic-function modulus is at most
   exp(-2 V sin(t/2)^2). The conclusion must be uniform over integer evaluation points.
   A central limit theorem alone does not establish the conditioning step.

4. **RareBlockConditioning**
   Prove the total-variation comparison for the entire low/high configuration when
   expected low vacancies plus expected high occupations stay bounded. Center the
   middle count after removing the deterministic number of low labels. This module
   should be independent of zeta and of regular variation.

5. **SpectralCounting**
   State the positive deterministic spectrum and counting asymptotic. Prove the
   Stieltjes integration estimates for inverse-square tails, low square moments,
   mean and variance. The zeta specialization needs a formal Riemann–von Mangoldt
   count or an explicit hypothesis until that dependency is available.

6. **OppositeEdges**
   Prove Poisson approximation via generating functions, the joint boundary count
   theorem, and the minimum/maximum limit. The finite-dimensional count theorem is
   sufficient for the central displayed result. A full point-process topology can
   be added separately.

7. **BulkConditioning**
   Prove the uniform empirical CDF law. For Gaussian fluctuations use conditional
   Fourier inversion and exact Bernoulli centering. State finite-dimensional bridge
   convergence; do not silently strengthen it to functional convergence.

8. **XiCoefficientBridge**
   From the supplied RH theorem and standard analytic properties of xi, obtain the
   paired Hadamard product and coefficient normalizer. Then instantiate the abstract
   probability theorem. Also prove the exact coefficient ratio for the maximum tail.

## Primary specification of the main theorem

For a labelled spectrum gamma with the specified counting asymptotic, let P_n be the
probability law on n-element Finsets with weights product (gamma j)^(-2). Let R_n solve
sum R_n^2/(R_n^2+(gamma j)^2)=n. Define a_n and b_n as in the paper. For every x>=0 and
y>0, the probability of the conjunction

    every j with gamma j <= a_n*x is selected,
    every selected j satisfies gamma j <= b_n*y

tends to exp(-x^3-1/y). This event formulation avoids fragile choices of argmin and
argmax during the first formalization stage. Minima and maxima can be recovered as
corollaries.

## Build scope

This session inspected source declarations and mathematical dependencies but did not
rebuild the supplied RH development. A full build requires its pinned Lean toolchain
and Mathlib dependencies. The current session has not established that all required
probability and Hadamard-product interfaces already exist in those dependencies.
