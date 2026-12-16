# Independent audit of the 31/20 refinement

Audited material (using the final archive paths):
- `tetrahedral_contact_refinement.tex`: product-support, contact-refinement, and verification sections.
- `code/verify_upper_155.cpp`: the primary interval evaluator.
- `verification/primary_verification.log` and both independent case logs.

## Status

No mathematical soundness defect was found in the new reductions or in the inspected optimized interval evaluator. The initial mathematical audit was conditional on completion of the finite traversal. That condition has now been met: both complete executions cover all 125 cases, with every per-case node count in agreement. A final review of the assembled manuscript also found no substantive issue. The recorded totals are 20,401,569 nodes, 10,195,203 proof leaves, 5,644 empty leaves, and maximum depth 30.

## Product-support and depth-gap argument

The product maximizer has all three used coordinates positive. The derivative of the logarithm gives a supporting tetrahedron with volume 27 times their product times |P|, so original minimum-enclosure minimality implies row product at least one. AM-GM gives diagonal deficits d_i <= L-3.

The integrated elementary refinement is correct. At L<=77/25, the threshold X_ij>7/10 follows from 99127/100000<1. The polynomial H(s)=1-e*s^2/3+e^2*s-e^3 is decreasing and concave on the relevant interval. The diagonal-deficit coupling and positive cross terms yield row gap-product lower bounds u_i. All u_i are positive. The logarithmic derivative bound is in the correct direction, and its exact rational margin is positive. Multiplicity two of every directed edge among the eight 3-cycles gives the stated 24334/15625 corner threshold. The elementary proof has been integrated correctly, with delta_i replacing the earlier potentially confusing z_i notation.

## Centroid interpolation margins

For c_i=lambda*p_i+(1-lambda)*f_i, the designated coordinate is -a_i, so c_i is a genuine support contact of the normalized body B. The baseline lower margin comes from z_j(p_i)>=-alpha_j, while the paired margin comes from z_j(p_i)>=alpha_i-c_ij. Nonnegativity of c_ij justifies replacement of lambda by kappa in the negative term.

The alternative point c_i^(j)=lambda*p_i+(1-lambda)*v_j remains in B and has the same designated coordinate -a_i. Its j-coordinate is N_ij+2(1-lambda)/3. The single-contact corner argument therefore applies with the same depth a_i. This proves the upper margin simultaneously for every coordinate of the originally selected c_i; it does not require a single alternative point realizing all upper comparisons. Summing those three upper bounds gives exactly (1+a_i)^2+6 epsilon(1+a_i)<=3 theta.

## Five-rectangle cover

The cases max(b,c)<=1/2, 1/2<max<=21/40, and max>21/40 are exhaustive. The mixing weights 11/20 and 2/3 give respectively the exact smaller-coordinate caps 220/459 and 4/9. Their rational enlargements 11983/25000 and 22223/50000 are correct. Both orientations occur among the five rectangles. Applying the cover to the three complementary pairings gives all 125 cap assignments; simultaneous relabeling used to sort the depths preserves coverage.

## Interval evaluator

- Lower and upper bounds use outward rounding in the correct directions, including negative constants.
- The strengthened depth-cap rejection is exactly the stated inequality, cleared of denominators.
- Twelve endpoint descriptions cover every actual vertex of each planar box section. Residual intersections are conservative. Retaining impossible extra descriptions only weakens the acceptance test.
- All retained lower coordinates are nonnegative in the covered root domain, including lower bounds originating from upper endpoint functions.
- Duplicate removal and coordinatewise dominance pruning are sound because every tested cycle polynomial has nonnegative coefficients. A finite nonempty partial order has a minimal element; pruning cannot erase all representatives of a nonempty row polygon.
- The sum of the altered weights is 12+(k_m-2)(2-a_m). The code takes the correct upper endpoint according to the sign of k_m-2. All individual lower weights remain nonnegative.
- Regrouping the acceptance sum as 2*sum+(k_m-2)*term_m is exact. Although this expression can display a negative coefficient, after combining like terms its coefficients are precisely the nonnegative k_i. It is not an invalid interval subtraction.
- A single weight candidate must survive every retained vertex tuple. The code implements this quantifier order correctly through the active-candidate set.
- Closed bisections cover their parent. Depth-limit and endpoint-limit failures are rejected, never accepted.
- The manuscript's coarse 128-bit overflow bound is valid: 50000*8*6*(4D)^3*D<2^124 for D=2^24. All other arithmetic products are smaller.

## Reproducibility edits completed

The initial source header and several comments described an older calculation. The final source comments now match the actual 31/20, 125-case computation.

The final primary program validates optional range arguments by 0<=begin<end<=125, explicitly identifies [begin,end), and distinguishes full verification from a partial check. The independent program also validates the range and prints the completed range in its summary. The original complete primary-run log retains its original success wording; its 125 recorded case indices establish its scope. The constants-and-record checker verifies complete coverage of both implementations with no gaps.
