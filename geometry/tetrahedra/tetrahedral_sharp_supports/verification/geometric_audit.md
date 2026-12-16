# Independent geometric and finite-interface audit

Reviewed strongest supplied report: `inputs/report_1/tetrahedral_local_envelopes/tetrahedral_local_envelopes.tex` and primary verifier `inherited/reflected_contact_hulls/code/verify_contacts.cpp`.

## Conclusion

No invalid geometric reduction or continuous-domain acceptance step was found in the reviewed theorem at theta=81809/50000. This is a mathematical and source-level audit, not an independent execution of the full 125-case forest and not a proof-assistant formalization. The inherited full execution and arithmetic audit remain part of the computer-assisted premise.

## Geometric checks

1. A bounded-volume enclosing tetrahedron has bounded vertices, by containing the cone over a fixed interior disk. This gives existence of the minimum enclosure.
2. Strict separation of a missing facet centroid yields a valid tilted facet with volume denominator product(1+kappa*d_j)>1, proving the centroid contacts.
3. The normalization P subset K subset -3P and V(K,P,P)/|P|=1+D is consistent, with m(K)=27|P| and 3<=1+D<=r.
4. The mixed-area arc identity has the correct factor: planar mixed area of two segments is half their parallelogram area. Its telescoping endpoint coefficients yield a zero-diagonal matrix whose determinant is the sum of the two directed 3-cycles.
5. The zero-gap perturbation in the corner theorem is legitimate because the first mixed-volume competitor inequality does not require the perturbed triangle to remain in K. Containment is used only after taking the continuity limit.
6. The elementary one-contact corner only requires a point with one nonpositive barycentric coordinate. It does not require the point to minimize that coordinate on K. It therefore applies to the interpolated points used in the transfer row-cap proof.
7. Pair-excursion facet grouping has nonnegative geometric group weights even though the reduced coefficient matrix can have negative entries. Complementary pair deformations have disjoint blocks and retain the all-ones eigenvector; their two block determinants multiply on the quotient.
8. The pair-defect identity has no missing factor of two. The six projected chain increments sum to 4L, the atom support identity has terms 2*increments+8*det, |P|=8/3, and the mixed-volume formula has factor 1/3. Thus V(P,Q,Q)/|P|=L+sum A_ij. Origin containment and chord closure separately supply A_ij>=0 and A_ij>=a_i*a_j-N_ij*N_ji.
9. Arbitrary chosen contacts and ties are handled by the stated outward perturbation, followed by continuity and monotonicity.
10. The reflected hull C_lambda has precisely depths lambda*alpha_i and excursion (lambda*b-(1-lambda)/3)_+. The contacts stay in K and C_lambda subset lambda*K+(1-lambda)*P.
11. The reflected mixed budget g_F=1+(sum b_ij)/3 and bound 4*sqrt(theta)-3 have the correct constants. In the complementary sum proof p=bc/(b+c)<=1/2 because each excursion is at most 1.
12. In the defect transfer, F(lambda)=lambda^2*(R-1)+D0*(1-2*lambda) is increasing on the actual interval [D0/Dorig,kappa], because lambda*(R-1)>D0 follows from Dorig<r-1<R-1. This justifies replacing lambda by kappa; it is not being asserted on all of [0,kappa].

## Finite-interface checks at GN=DN

At the fixed inherited tuple TN/TD=327/200 and DN/DD=GN/DD=16922/8192:

- The budget function is identically ceil(Q*RN/RD); its endpoint(DN,GN) equals the full budget, so min(full,max(endpoint1,endpoint2))=full.
- The contraction test becomes exactly the necessary one-contact cap (1+a_i)^2<=3*theta0, with no new analytic depth premise.
- Lower row bounds use lower depth endpoints and upward cap rounding; upper bounds use upper column depths and a reciprocal cap evaluated at a lower row depth. Both enlarge the domain.
- Minimum-index inequalities are relaxed outward and all 3 possible minima, including ties, are included. Four minimum-value bins include all boundaries.
- Every polygon vertex is an intersection of the row-sum plane and two active constraints, with determinant magnitude 1, 2, or 3. Scale S=6Q makes Cramer vertices exact. The bounded polygon has a vertex whenever nonempty, including degenerate line/point cases.
- Pure-defect products retain signed raw N coordinates and maximize bilinear products over all endpoint combinations. Matching edges ensure no row is used twice in the projected endpoint calculation.
- The combined certificate uses one fixed candidate for all row-vertex tuples. Each candidate expression is separately affine in each row and affine in the depth vector. This is the necessary existential-candidate/universal-tuples order.
- The lazy tuple cache recomputes the corner excluding row 3 whenever the first 3 row indices change, which occurs when the fourth-row index resets to zero.
- Greedy depth allocation minimizes the affine expression on the enlarged box intersected with the sum plane. Sorted-order constraints can be omitted for the minimization because doing so only enlarges its domain.
- Resource limits or unresolved cells return failure. Successful root counts alone do not suffice unless source identity, exact parameters, all 125 roots, and zero unresolved leaves are retained.

## Bottleneck and possible extension

The scalar clipped-pair bound cannot be improved from its current hypotheses: b=theta-1, c=0, t=1 attains 2/3+lambda*(theta-2/3). The finite cover contains a maximum coordinate cap theta0-1=0.635, so its endpoint still enforces that condition even though other transfer tests have slack.

A possible geometric extension is replacing symmetric F=-P/3 by an excursion-adapted convex hull of points f_i in facet z_i=0. If q_ij=min_F(z_i+z_j), contraction becomes (lambda*b_ij-(1-lambda)*q_ij)_+. Writing y_ij=z_j(f_i), one needs y_ij>=q_ij and y_ij<=1-q_kl for complementary pairs, with row sums 1. In particular sum_{j!=i}q_ij<=1, so three simultaneously demanding incident pairs cannot all improve on q=1/3. A uniform improvement therefore needs a further geometric exclusion of such star patterns or a case-dependent finite theorem. No proof of that exclusion has been established here.
