# Reflected transfer review

The transfer theorem used with the new finite constants was checked directly
against the supplied geometric proofs. No gap was found in the following steps.

- The hull C_lambda=conv(P,lambda K+(1-lambda)F), F=-P/3, has supporting
  depths a_i=lambda alpha_i and chosen contacts c_i=lambda p_i+(1-lambda)f_i.
  The off-diagonal coordinates of f_i are 1/3; its i coordinate is zero.
- A complementary excursion contracts exactly to
  b#=(lambda b-(1-lambda)/3)_+. The clipped-pair lemma is valid in all three
  cases (two, one, or zero positive clipped quantities). Its linear endpoint
  is saturated in the scalar transfer but strict at the actual lambda<kappa.
- The upper row cap follows by applying the original one-contact bound to
  lambda p_i+(1-lambda)v_j in K. Its j coordinate is N_ij+2(1-lambda)/3.
  The piecewise elementary implication for min(1,theta/u) is correct in the
  three ranges u<=theta0, theta0<=u<=theta, and u>=theta.
- Summing the row caps gives (1+a_i)^2<=3 theta0, so the transferred contacts
  satisfy the new finite depth restriction as well as its coordinate bounds.
- The corner triangle lies in lambda K+(1-lambda)F. The corner inequality
  applies with the ORIGINAL K, whose minimum enclosing volume is 27|P|;
  it is not necessary to assert that the reflected hull is in minimum position.
- The reflected budget g_F=1+(1/3)sum b_ij <=4sqrt(theta)-3 follows from
  the complementary-pair inequality. Its proof correctly uses b,c<=1 and
  the decreasing function -2p+p^2 for p=bc/(b+c)<=1/2.
- The pair-defect mixed-volume bound is valid for arbitrary chosen contacts.
  In the polygonal proof, the support-chain determinant sum is nonnegative
  because the projected convex body contains the origin, and is at least the
  endpoint determinant by the shoelace formula. Perturbing each selected
  contact by -4epsilon v_i makes it a unique minimizer, with diagonal decrease
  3epsilon and all off-diagonal increases epsilon; continuity returns the
  arbitrary-contact assertion.
- Expanding V(P,B_lambda,B_lambda) for
  B_lambda=lambda K+(1-lambda)P gives the defect upper bound
  lambda^2(r-1)+D0(1-2lambda). Replacing r by R and increasing lambda to kappa
  is justified: D_original<=r-1<R-1 implies lambda(R-1)>D0, so the derivative
  2lambda(R-1)-2D0 stays positive throughout that interval.
- The finite outward corner threshold tau0 is greater than theta0 and its
  defect threshold C0 is greater than R0-1-D0. Therefore using the weaker
  scalar transfer comparisons in the paper is sufficient to exclude both
  alternatives, with strictness supplied by the geometric counterexample.

This review is separate from the scalar certificates, which check all rational
inequalities at the final Gamma and theta, and from the completed finite
execution, which supplies the algebraic alternative on the full continuous
domain. None substitutes for either of those premises.
