# Lean formalization plan

Status: design and dependency map only. This archive does not contain or
claim a compiled Lean proof of the new theorem.

## Existing source boundary

The pinned ProveIt development provides the following exact declarations:

- New.HasAnalyticLaplaceGerm in Lib/Analytic/SignedLaplaceCutoff.lean.
- New.iteratedDeriv_laplaceOn and New.iteratedDeriv_laplace in
  Lib/Analytic/LaplaceMoments.lean.
- New.eventually_exists_signed_gammaWindow in
  Lib/Analytic/SignedLaplaceCutoff.lean.
- New.abs_primeRemainder_exp_le_linear,
  New.integral_primeRemainder,
  New.ofReal_re_logDerivMean_one, and
  New.primeRemainder_sub_bounds in New/Reduction/Zeros/PrimeError.lean.

The specialization primeRemainder_hasAnalyticLaplaceGerm in
New/Reduction/Zeros/PrimeCutoff.lean is private in the inspected source.
An integration should expose an appropriate public wrapper or reproduce
that short analytic-germ proof; it should not assume that the private
declaration is an existing public API.

## Upper-bound module

1. Extend the polynomial-growth majorant used to justify the Laplace
   integral. The general half-plane moment lemma already abstracts the
   needed integrability condition. A degree-m polynomial is dominated by
   a finite sum of powers times an exponential.

2. Define the integer-shape Gamma density
   h^k t^(k-1) exp(-ht)/(k-1)! for t >= 0, with k >= 1 and h > 0.
   Prove mass one and the exact moments. It is sufficient to work with
   restricted Lebesgue integrals; a probability-distribution abstraction
   is optional.

3. Establish the Cauchy-disk geometry:

       |z-h|^2 <= h^2+r^2/4 and Re(z) <= 0 imply |z| <= r/2.

   On the boundary:

       |z|^2 = 2h Re(z)+r^2/4.

   Outside |z| <= r/sqrt(2), this gives Re(z) > r^2/(8h).
   These steps are elementary real inequalities after expanding norms.

4. Glue the germ and right-half-plane transform using equality on their
   overlap. Bound the germ by compactness and the remaining circle by
   the explicit polynomial Laplace majorant.

5. Apply the Cauchy derivative estimate at order k-1 and the existing
   Laplace moment identity. Do not use derivative order k: the Gamma
   shape is k.

6. Prove the two elementary Chernoff estimates and the degree-2m moment
   estimate, then use Cauchy-Schwarz for the weighted tails.

7. Restrict and normalize the Gamma measure. Its retained mass is at
   least 1/2 under rL >= 8 log 4. The explicit measure depends only on
   r,T,L, so the finite-family corollary follows by applying the same
   measure to each coordinate.

8. Finish the eventual inequalities using growth of positive powers
   over logarithms. The universal schedule proof uses the shifted
   center U=T+h(T)/2 and halfwidth L=h(T)/4.

This route avoids a Fourier inversion or contour-deformation library in
the upper theorem. The proof still needs an actual Cauchy estimate;
the infinite-order choice cannot be obtained by simply reusing a
fixed-order eventual bound whose threshold depends on that order.

## Lower-bound module

The lower proof is a separate harmonic-analysis construction.

1. Define the infinite product of squared sinc functions. Prove local
   uniform convergence from summability of squared widths.
2. Obtain the compact Fourier probability measure as the law of an
   absolutely convergent sum of bounded independent variables, or
   equivalently a weak limit of finite convolutions.
3. Formalize the explicit real and complex-strip product bounds.
4. Define the negative-binomial polynomial with integer coefficients.
   Prove the finite coefficient norm and the arc estimate.
5. Use the entire extension R_n(z), the symmetric exponential sum.
   A real-part operator at complex arguments is not holomorphic.
6. Select centers by induction from an arbitrary unbounded bad set.
   The old-tail estimate uses beta > theta. The future-tail estimate
   uses n_(j+1) >= 4n_j+6.
7. Sum the packet series in every Schwartz seminorm and establish its
   compact Fourier support.
8. Use the finite Fourier measure to obtain the Laplace germ by
   integrating 1/(z-i xi).

This part requires more library infrastructure than the upper estimate.
It should be formalized separately rather than represented by axioms
hidden in the analytic interface.

## Quantifier tests to preserve

- The accuracy is exp(-T^theta), with T the starting scale.
- The universal equivalence ranges over all positive germ radii.
- A fixed common radius allows a sufficiently large fixed multiple of
  T^theta.
- The counterexample is one fixed function on infinitely many windows.
- Vector cancellation is a positive average, not a single simultaneous
  zero of every coordinate.
- Continuity is used for exact finite-node representation and for the
  absolute-value scalar selection.
- Abstract sharpness is not sharpness for the arithmetic subfamily.
