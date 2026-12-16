# Independent review of the geometric foundation

**Date:** 11 December 2026  
**Reviewed manuscript:** `output/tetrahedral_contact_floors/tetrahedral_contact_floors.tex`  
**Scope:** Sections 2–7 and the reflected-contact-hull transfer section (Section 14 in the reviewed organization).  
**Method:** Independent mathematical reconstruction of the stated identities, implications, sign conventions, and degeneracy arguments. No new numerical traversal was performed.

## Conclusion

I found **no substantive mathematical flaw** in the reviewed foundation or in its use by the reflected transfer. The arguments below support the precise claims made in the manuscript. This review is not a proof-assistant formalization and does not independently reimplement the finite contact traversal.

## 1. Minimum enclosure and facet-centroid contact

The existence proof correctly bounds each vertex of a volume-bounded minimizing sequence: the enclosure contains the cone joining that vertex to a radius-`rho` disk through an interior ball center. This gives the stated lower bound on enclosure volume proportional to the vertex distance. Subsequential convergence preserves enclosure of the compact body, and the limit cannot be degenerate because the body has interior.

For the facet-centroid variation, strict separation gives `sum_{j!=i} d_j>0`. On the original body, the modified inequality holds because its residual is at least `(1+kappa d_i)y_i>=0`. Choosing `kappa` sufficiently small makes all factors `1+kappa d_j` positive. The three edges from the retained opposite vertex are individually scaled by their reciprocals, so the stated volume product and its decreasing first variation are correct. This does not require differentiability of the body's boundary.

The homothety from an enclosing tetrahedron to its facet-centroid tetrahedron has ratio `-1/3`, giving `S=-3P`. The formulas for `z_i`, the area vectors `u_i=-2v_i`, and `V(K,P,P)=(1+D)|P|` have the correct normalizations. The opposite-support tetrahedron and mixed-volume monotonicity give `3<=1+D<=r` independently of the later tilted-support construction.

## 2. Mixed-area competitors

The measure normalization agrees with the coefficient `2t V_2` in planar area expansion, so the atom masses are planar mixed areas and the support formula is `3V(K,A,B)=sum mu_u h_K(u)`. Translation invariance implies the zero vector sum. A direction exposing a point of `P` contributes zero mixed area, as used in the normal-skeleton argument.

In the four-normal formula, the variables `s_i=h_K(w_i)-<w_i,x>` send the supporting tetrahedron to `s_i>=0, sum s_i<=H`; its Jacobian is the determinant in the denominator. A positive determinant of three group vectors and the zero-sum relation imply independence of every triple. Sublinearity of the support function gives the competitor inequality with the stated factor `9/2`.

## 3. Corner-simplex inequality

The edge-arc vector identity has the correct factor and orientation. Projection perpendicular to the tetrahedral edge converts each mixed-area atom into half the edge length times the right-angle rotation of the projected support edge. The chain telescopes. The coefficients in the resulting combination of `u_i,u_l` are nonnegative because the two endpoint points minimize their respective coordinates.

The determinant of the displayed zero-diagonal coefficient matrix is the sum of the two directed triangular products, with positive signs. Multiplication by `|det(u_j,u_k,u_l)|=(9/2)|P|^2` yields the stated corner bound.

The zero-gap limit is legitimate. Replacing `q_x` by `q_x+epsilon(v_m-v_x)` increases all six off-diagonal gaps by `epsilon`. The perturbed triangle need not remain inside `K`: the first mixed-area competitor inequality does not use that inclusion. Inclusion is invoked only after taking the limit, when mixed-volume monotonicity is applied to the original triangle. This addresses the principal degeneracy issue in this argument.

## 4. Complementary excursions

The outer bounds `p_h<=1` imply that the complementary coordinates are positive whenever `p_i+p_j<0`. Consequently the stated facet assignment covers all facets of the five-point hull exactly once. The coefficients in the matrix representation may have negative signs, but the actual area-vector grouping has no negative multiplicities.

The block matrix preserves the all-ones kernel of the four area vectors. Its determinant on the three-dimensional quotient is therefore `1+b`. Combining the two groupings with weights `lambda,1-lambda` acts on disjoint blocks, yielding precisely `(1+lambda b)(1+(1-lambda)c)`. The support budget follows from sublinearity and mixed-volume monotonicity. The zero-coordinate and zero-excursion cases pass through the stated limiting or undeformed constructions.

## 5. One-contact bounds

For the chosen three points, the six gaps are indeed `N_li,N_lk,a_l,1,1+a_l,0`, and their corner determinant is `(1+a_l)N_li`. At least one permissible `k` exists because the other two coordinates sum to `1+a_l-N_li>=a_l>=0`.

The proof uses only the point's negative coordinate, membership in `K`, and the outer coordinate bounds. The manuscript's added remark therefore correctly extends it to a point that is not a global depth minimizer. This extension is necessary, and sufficient, for the upper-row cap in the reflected transfer. Negative `N_li` cause no difficulty because their positive upper bound is automatic.

## 6. Pair-defect mixed-volume estimate

On a lower-left projected support chain, the coordinate increments have the stated signs. The atom vector and support value give

`h_Q(b_s)=2[(y_s-y_{s+1})+(x_{s+1}-x_s)]+8 det(p_s,p_{s+1})`.

Summing the linear increments over all six pairs gives `4L`; together with `|P|=8/3` and the factor `3` in the mixed-volume formula, this yields exactly `V(P,Q,Q)/|P|=L+sum A_ij`.

The chain orientation is counterclockwise. Because the origin belongs to the projection, each oriented edge has the origin on its interior side, giving nonnegative cross products. Closing the chain by its chord gives `A_ij>=det(p_0,p_N)` by the shoelace formula. Combining the two inequalities produces the required positive part, including when either off-diagonal contact coordinate is negative.

For arbitrary chosen contacts, the perturbation `c_i-4epsilon v_i` lowers its own coordinate by `3epsilon` and raises its other coordinates by `epsilon`. Hence the selected minimizers are unique on the perturbed hull, which still contains `P`. That hull need not lie in `K`: continuity first produces the estimate on the unperturbed contact hull, and monotonicity is used only afterwards. This correctly handles nonunique contacts and nonsmooth bodies.

## 7. Reflected-contact-hull transfer

The inclusions `P subset C_lambda subset B_lambda subset K` follow because `F subset P subset K` and `P subset B_lambda`. The affine-coordinate minima give exactly `a_i=lambda alpha_i` and the displayed contacts. The complementary excursion is exactly the clipped expression `(lambda b-(1-lambda)/3)_+`.

The clipped-pair expansion is algebraically correct. Its quadratic remainder is nonpositive when both clipped quantities are positive; one-positive and zero-positive cases are covered separately. The maximum with `1` is needed, and the proof includes it.

For `S(P,F)`, the six relevant edges have perpendicular directions and lengths `2sqrt(2)` and `2sqrt(2)/3`, so their planar mixed area is `4/3` and their vector masses are `(u_i+u_j)/3`. The support values give `g_F=1+(sum b_ij)/3`. For complementary excursions, the substitution `t=b/(b+c)` and the monotonicity of `-2p+p^2` on `[0,1/2]` justify `b+c<=4(sqrt(theta)-1)`; the needed upper bound on `b+c` follows from the endpoint excursion bounds and `theta<2`.

The transferred upper-row cap uses the auxiliary point `lambda p_i^*+(1-lambda)v_j`, whose `i`th coordinate is `-a_i` and whose `j`th coordinate exceeds `N_ij` by `2(1-lambda)/3`. The arbitrary-negative-point remark validates applying the elementary corner construction here. The three-case scalar implication converting the `theta` cap into a `theta_0` cap is correct. Relabeling depths does not lose a cap case because every pairing and both cap orientations are included.

For contact corners, the mixed-volume budget is `lambda r+(1-lambda)g_F`; its comparison with `kappa R+(1-kappa)G` is strict because `r<R`, `lambda<kappa`, and `R>G`. For defects, expansion of `V(P,B_lambda,B_lambda)` gives exactly `lambda^2(r-1)+D_0(1-2lambda)` after subtracting `1+D_0`. Its replacement by the value at `kappa` is justified: throughout the comparison interval,

`2lambda(R-1)-2D_0>0`

because `lambda>=D_0/D_orig` and `R-1>D_orig`, the latter following from `1+D_orig<=r<R`. Thus both alternatives of the finite theorem are strictly excluded under the four transfer conditions.

## Optional editorial clarification

The transfer displays `3 T_m^(1/3)<=V(K,P,Q_m)/|P|` for every contact corner, while the earlier corner theorem is stated for `T_m>0`. When `T_m=0`, that display follows directly from mixed-volume nonnegativity. Adding this short sentence would make the zero-determinant case explicit; it is not a gap requiring a change to the argument.
