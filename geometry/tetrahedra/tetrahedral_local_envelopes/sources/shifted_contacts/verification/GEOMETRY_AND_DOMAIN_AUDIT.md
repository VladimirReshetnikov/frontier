# Independent review of the common geometry and exact-domain verifier

## Scope and conclusion

The common geometric argument in the three supplied reports was read in full, with particular attention to the corner-simplex inequality, paired-excursion competitors, pairwise contact defects, support-depth gap, reflected interpolation, and the continuous-domain proof. No fatal mathematical error was found in these steps. This is an independent mathematical and source review, not a proof-assistant formalization.

The newer weighted tangent diagonal cap and shifted-product row estimate in Section 8 of the paper were also independently checked. Their scalar polynomial identities and signs were reproduced using exact symbolic arithmetic. Both estimates are valid in their stated parameter ranges.

## Minimum-enclosure position

Existence follows by bounding every vertex of a volume-bounded enclosing tetrahedron using its cone over an interior ball's central disc. Facet-centroid contact follows by a separating affine function and an infinitesimal facet tilt. The determinant of the tilted simplex has the stated product formula because the three nonfixed vertices move on the corresponding three edges. The derivative has the sign required to contradict minimality.

Normalizing the four facet centroids gives `P subset K subset -3P`, with `m(K)=27|P|`. Original depths `alpha_i=-min_K z_i`, augmented depth `L=1+sum alpha_i`, and mixed volume `V(K,P,P)=L|P|` must remain distinct from subsequently contracted depths. The opposite-support tetrahedron is a translate of `LP`, so `L>=3`. Monotonicity gives `L<=r=|K|/|P|`.

## Corner-simplex competitor

On an open normal arc between two facet normals of `P`, the mixed area vectors telescope after projection perpendicular to the corresponding edge. The resulting vector coefficients are coordinate differences between endpoint support points. Their signs are nonnegative when the chosen points minimize the corresponding coordinates. Grouping the three arcs among three selected facet indices and putting all other atoms in a fourth group gives four vectors summing to zero. The determinant in the three selected facet-vector basis is exactly the sum of the two directed three-cycle products.

The four-normal volume formula follows from support-slack coordinates, yielding `m(K) <= V(K,P,Q)^3/(|P|^2 T)`. When `Q subset K`, mixed-volume monotonicity gives the simpler `r^3>=27T`.

The zero-gap perturbation in the reports is legitimate. It need not preserve `Q subset K` because the first, mixed-volume form of the competitor is valid for an arbitrary auxiliary triangle; continuity is applied before monotonicity is used on the unperturbed triangle. This ordering is essential and is respected in the supplied argument.

## Paired excursions

For a point whose two-coordinate sum is negative, the complementary two coordinates are positive because each coordinate is at most one. The new facets of its hull with `P` can therefore be assigned to the four groups exactly as stated. Negative entries in the resulting coefficient matrix are not negative area weights: all actual facet weights in the grouping remain nonnegative. The deformation fixes the all-ones relation between the four original area vectors, so its full determinant equals the determinant induced on the three-dimensional quotient.

Convex combinations of two grouped facet measures for complementary pairs act on disjoint two-by-two blocks. Their determinant is `(1+t b)(1+(1-t)c)`, with support budget bounded by `3|K|`. This justifies the complementary-excursion domain and its individual endpoints. Its symmetric rectangular covers may be applied independently to the three complementary matchings. Because both orientations occur, depth sorting loses no case.

## Pairwise contact defects

For unique coordinate minima, the mixed area measure has no atoms at the facet-normal endpoints and is supported on the six open edge arcs. Projecting to a pair of barycentric coordinates gives a convex lower-left chain. Its edge vectors yield the exact identity

`V(P,Q,Q)/|P| = L + sum A_ij`,

where `A_ij` is the directed determinant sum along that chain. The origin belongs to the projection because `P subset Q`; hence every oriented edge determinant is nonnegative. Closing the chain by its chord gives

`A_ij >= max(0, alpha_i alpha_j - N_ij N_ji)`.

The perturbation `c_i -> c_i-4 epsilon v_i` creates a unique minimum for coordinate i while changing its depth by `3 epsilon` and every off-diagonal coordinate by `epsilon`. Applying the unique-contact estimate to the perturbed contact hull and then taking the limit correctly handles arbitrary choices of contacts. Monotonicity is used only after that limit.

The same reasoning validates the optional intermediate-contact defect in the compatibility report: a single intermediate projected point lies either above the endpoint chord (where the old chord bound suffices) or in the convex cap below it (where triangle area is bounded by cap area). No simultaneous maximum may be inserted into the row-vertex certificate without additional reasoning; a fixed raw choice for each pair is safe.

## Support optimality and the new analytic refinement

A maximum of the three off-diagonal positive coordinates' product supplies a logarithmic tangent inequality. Its enclosing tetrahedron forces the product to be at least one. At an actual opposite-depth contact, the tangent's reciprocal-weighted sum is at most three. The weighted Cauchy inequality preserves this information as a lower bound on the corresponding weighted arithmetic sum.

The new coefficient `1/5` is proved only for `theta<=4107/2500` and retained gap parameter `321/5000<=e<=7/100`. It is sufficient to analyze `t>e-e^2/5`; smaller actual t already obeys the diagonal cap. This restriction is respected. The bootstrap bound on the off-diagonal coordinates, the sharper cubic variance estimate, the capped-contact variance, and the final polynomial contradiction are all sound. Exact expansions reproduced the stated fifth-degree polynomial and its positive lower endpoint and derivative bounds.

The newer shifted-product inequality also checks out. With `S=sum p-3` and `C=product(p-1)`, the product condition gives `sum(p-1)^2<=2S+S^2` whenever `C<0`. AM-GM of the squared deviations yields `C>=-(4/25)S` on `S<=7/100`. The exact identity

`product(p-d)=(1-d)^3+(1-d)(product p-1)-d(1-d)S+d C`

then gives the improved affine bound in `S`. The row-product monotonicity estimate retains positive lower factors and yields the stated sixth-degree depth polynomial. The subsequent eight-cycle AM-GM argument uses every directed gap exactly twice.

## Reflected interpolation and transfer

The chosen contact `lambda p_i+(1-lambda)f_i` is a true depth contact of `lambda K+(1-lambda)P`. Its row bounds follow from the original excursion restrictions and from comparing it with the point interpolated toward an individual vertex. Both points remain inside the original body. The sharper upper-coordinate bound therefore uses the original minimum-enclosure position without incorrectly attributing it to the contracted body.

The exact reflected mixed-volume formulas follow from six bisector atoms, and for a reflected face, three such atoms plus one facet-normal atom. The face budget is convex in the interpolation parameter and increasing in its depth argument, so replacing the depth by the box upper endpoint and maximizing at interval endpoints is safe. The common whole-simplex budget is valid separately for every corner; the minimum of four distinct face budgets would not be a common budget and is not used.

The interpolated mixed-volume defect cap is monotone on the actual interpolation interval because `lambda>D/(R-1)`. Transporting original matching defects is also valid; for a matching its residual decreases throughout that interval. In the frozen main certificate `GN=DN`, both defect formulations coincide, and only the ordinary raw matching sum enters the implementation.

## Continuous-domain implementation

1. Depth contraction uses necessary inequalities only. Finite passes need not reach a fixed point for soundness.
2. Each row is enclosed by an outward-rounded bounded polygon. Row-chamber and raw-coordinate-bin constraints are relaxed in the correct direction. The bins apply to `N_ij=Y_ij-a_j`, not directly to the gap `Y_ij`.
3. Intersections of the sum plane with two independent active constraints enumerate every row vertex, including lower-dimensional polygons. Signed coordinate and difference normals give denominators dividing six; the scale `6Q` therefore represents every vertex exactly.
4. A candidate polynomial is separately affine in complete rows and affine in the depths. One fixed candidate must survive all row-vertex tuples. The source has the correct existential-candidate/universal-tuple ordering; lazy caching does not change it.
5. The affine minimum on a box and sum plane is obtained exactly by greedy allocation. Dropping depth order in that minimization safely enlarges the domain. The cheap coefficient bound is below the exact minimum and is used only when already nonnegative.
6. The pure matching-defect interval test is valid on the actual coupled branch domain. It is not claimed to hold on the larger independent row-envelope product. The separate row-envelope pure-defect test checks every endpoint tuple of the matching coordinates and then performs the exact depth minimization.
7. Closed depth splits, all minimum-index chambers, and closed value bins cover all real configurations, including ties and shared boundaries. An unresolved leaf, depth limit, or node cap returns failure. A successful run of only selected cases is never the full universal proof.
8. The rectangular excursion cover is built by outward rounding a rational consequence of a fixed complementary-pair weight. The central square and the two larger-maximum bins cover all possible ordered pairs. Complete coverage requires all 125 oriented cap arrays.

## Numerical research versus proof

Floating-point linear programming was used only to suggest extra fixed integer candidate weights. At the examined 1.64 failure boxes, LP found positive margins and simple weights with one or two zero corner coefficients. These suggestions were subsequently tested by exact integer calculations over the entire failing depth box and all outer row vertices. Neither the LP optimum nor any sampled point is a premise of the universal theorem.

A fresh parameter set or source change still requires a matching arithmetic audit and a complete successful traversal. The old logs cannot be relabeled with new thresholds. The recorded source digest, command line, complete case coverage, and all tree-accounting identities must agree.
