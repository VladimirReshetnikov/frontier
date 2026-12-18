# Minimum-volume enclosing tetrahedra

[Library](../../README.md) › [Geometry and topology](../README.md) · [Archive registry](../../REGISTRY.md)

How much more volume does a tetrahedron need to enclose a convex body in three dimensions? A cube needs a factor of **9/2**. The strongest unrestricted upper bound reported here is **57982058496/11059540903** (about **5.2427183917**). Under central symmetry the best reported bound is **54000/10997** (about **4.91043**).

For the original question and the conjectured extremal case, see [Tetrahedron Circumscribing on Wolfram MathWorld](https://mathworld.wolfram.com/TetrahedronCircumscribing.html).

**[Read the overview](tetrahedra-overview.pdf)** · [Standalone LaTeX source](tetrahedra-overview.tex) · [Review and successor map](#review-and-successor-map) · [Lean 4 proofs](Lean/README.md)

The [unrestricted Lean theorem](Lean/EnclosingTetrahedron/UniformHull.lean) improves the Chakerian–Kanazawa bound in every dimension $d\ge3$. The [proof guide](Lean/UNIFORM-BOUNDS.md) explains the two edge groupings and the finite hull argument by disjoint simplices.

The [Lean proof guide](Lean/GAP-STARS.md) explains a separate analytic route to **1350/229** (about **5.89520**) using two choices of four points. The formal proof uses no numerical certificate. A [standalone check](Lean/External/README.md) covers one of the arithmetic lemmas in T57.

The overview follows the arguments in 60 papers, translates their notation and distinguishes analytic results, finite certificates and numerical explorations. The T numbers below match the paper index in the overview. They follow the mathematics. For the 69 original ZIPs in time order, see the [registry](../../REGISTRY.md). All times below are Pacific.

- **Exact cases and obstructions** · Start with T01–T04 for the cube, prisms, stability and projections. Continue with T38 and T40 on symmetry, T39 on bodies between a cube and its edge-tangent rhombic dodecahedron, T46 on nonunique minima, T49 on trapezoids and T50 on cube–octahedron intersections.
- **How the bounds fell** · T05–T10 move facets. T11–T36 turn mixed areas into contact inequalities. T37 changes the optimization and predates the last two depth papers. T43 is followed chronologically by T03–T04. T44–T45 introduce contact-plane closure and reflected images.
- **Current estimates** · T47–T54 use projected areas, endpoints, cycles and cuts. T54 gives the central-symmetry bound. T55 is the December 15 version of *Four sections*. T56–T58 reuse its finite calculation. T58 treats nearly isotropic shapes separately and improves the estimate on the exterior. Its [verification notes](tetrahedral_john_duality/verification/README.md) and [inherited calculation](tetrahedral_john_duality/inherited/README.md) document the two dependencies. See T53 for the converse of the common-section lemma.
- **Four dimensions** · Read the [joint T59–T60 paper](#four-dimensional-extension) or [pages 23–24 of the overview](tetrahedra-overview.pdf#page=23) for five common sections, the twenty gaps and exact prism and cone ratios.
- **Five dimensions** · See [T61](#five-dimensional-extension) and [page 25 of the overview](tetrahedra-overview.pdf#page=25) for six common sections, reflected simplices and an exact interval check.

**Jump to a section**

- [The cube conjecture, stability and special projections](#the-cube-conjecture-stability-and-special-projections)
- [Near-minimal enclosures and facet centroids](#near-minimal-enclosures-and-facet-centroids)
- [Mixed areas, excursions and early contact bounds](#mixed-areas-excursions-and-early-contact-bounds)
- [Tangent supports, compatibility and reflected hulls](#tangent-supports-compatibility-and-reflected-hulls)
- [Tilts, variance and finite contact domains](#tilts-variance-and-finite-contact-domains)
- [Supporting depths and mixed budgets](#supporting-depths-and-mixed-budgets)
- [Gap products, inscribed simplices and edge weights](#gap-products-inscribed-simplices-and-edge-weights)
- [Contact planes, reflections and method barriers](#contact-planes-reflections-and-method-barriers)
- [Projected supports, endpoints and cycles](#projected-supports-endpoints-and-cycles)
- [Four-section bounds and refinements](#four-section-bounds-and-refinements)
- [Four-dimensional extension](#four-dimensional-extension)
- [Five-dimensional extension](#five-dimensional-extension)

## The cube conjecture, stability and special projections

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [T01 · The universal enclosure problem and the cube conjecture](tetrahedral_enclosure/README.md) | Introduces the classical interval from 9/2 to 9 and distinguishes the exact result for parallelepipeds from the general problem. | [PDF](tetrahedral_enclosure/tetrahedral_enclosure.pdf) · [TeX](tetrahedral_enclosure/tetrahedral_enclosure.tex) | 2026-12-10 14:18:17 |
| [T02 · Minimum-volume circumscribed tetrahedra](circumscribed_tetrahedron/README.md) | Investigates the cube conjecture for enclosing three-dimensional convex bodies, with exact examples for parallelepipeds and reductions for prisms. | [PDF](circumscribed_tetrahedron/tetrahedron.pdf) · [TeX](circumscribed_tetrahedron/tetrahedron.tex) | 2026-12-10 14:18:51 |
| [T03 · Cube stability and cyclic symmetry](tetrahedral_stability/README.md) | Studies the sharp 9/2 ratio under cyclic and sign symmetry, local stability near cubes and the effect of triangular projections. | [PDF](tetrahedral_stability/tetrahedral_stability.pdf) · [TeX](tetrahedral_stability/tetrahedral_stability.tex) | 2026-12-11 20:52:59 |
| [T04 · Bodies with a parallelogram projection](tetrahedral_projections/README.md) | Reduces the sharp 9/2 volume question for bodies projecting to parallelograms to a concave function on a square and examines equality. | [PDF](tetrahedral_projections/tetrahedral_projections.pdf) · [TeX](tetrahedral_projections/tetrahedral_projections.tex) | 2026-12-11 21:59:58 |

## Near-minimal enclosures and facet centroids

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [T05 · An explicit improvement below nine](tetrahedral_bound_improvement/README.md) | Uses approximate facet contacts and reflected tetrahedra to reduce the classical volume bound from nine to 8.99992. | [PDF](tetrahedral_bound_improvement/tetrahedral_bound_improvement.pdf) · [TeX](tetrahedral_bound_improvement/tetrahedral_bound_improvement.tex) | 2026-12-10 14:52:48 |
| [T06 · Directional stability from three facet tilts](tetrahedral_directional_bound/README.md) | Uses signed support estimates from three extremal tilts to control deviations from the facet centroids of a nearly minimal enclosure. | [PDF](tetrahedral_directional_bound/tetrahedral_directional_bound.pdf) · [TeX](tetrahedral_directional_bound/tetrahedral_directional_bound.tex) | 2026-12-10 15:11:52 |
| [T07 · Four families of tilted enclosures](tetrahedral_refinement/README.md) | Refines the directional control of facet centroids by comparing four families of tilted supporting tetrahedra. | [PDF](tetrahedral_refinement/tetrahedral_refinement.pdf) · [TeX](tetrahedral_refinement/tetrahedral_refinement.tex) | 2026-12-10 15:20:06 |
| [T08 · Averaging near-minimal tetrahedra](tetrahedral_centroid_averaging/README.md) | Averages nearly minimizing configurations to strengthen the enclosure estimate obtained from directional control at the facet centroids. | [PDF](tetrahedral_centroid_averaging/tetrahedral_centroid_averaging.pdf) · [TeX](tetrahedral_centroid_averaging/tetrahedral_centroid_averaging.tex) | 2026-12-10 15:48:32 |
| [T09 · Averaging near-minimal star contacts](tetrahedral_star_contacts/README.md) | Uses opposite supports in averaged star configurations to improve the estimate derived from near-minimal tetrahedra. | [PDF](tetrahedral_star_contacts/star_contacts.pdf) · [TeX](tetrahedral_star_contacts/star_contacts.tex) · [Lean](Lean/README.md) | 2026-12-10 15:51:45 |
| [T10 · Localization on the normal skeleton](tetrahedral_normal_skeleton/README.md) | Uses localization in the space of normals and linearized averaging over four stars to bound the ratio below 35/4. | [PDF](tetrahedral_normal_skeleton/tetrahedral_normal_skeleton.pdf) · [TeX](tetrahedral_normal_skeleton/tetrahedral_normal_skeleton.tex) | 2026-12-10 16:43:45 |

## Mixed areas, excursions and early contact bounds

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [T11 · Competitors from mixed area measures](tetrahedral_mixed_area_competitors/README.md) | Constructs alternative tetrahedra from mixed area measures to compare enclosure volumes and derive the 144/17 estimate. | [PDF](tetrahedral_mixed_area_competitors/tetrahedral_mixed_area_competitors.pdf) · [TeX](tetrahedral_mixed_area_competitors/tetrahedral_mixed_area_competitors.tex) | 2026-12-10 18:03:11 |
| [T12 · Paired excursions and star enclosures](tetrahedral_paired_excursions/README.md) | Groups the area vectors of a five-point polytope to control paired barycentric excursions and average the competing star enclosures. | [PDF](tetrahedral_paired_excursions/paired_excursions.pdf) · [TeX](tetrahedral_paired_excursions/paired_excursions.tex) | 2026-12-10 18:27:05 |
| [T13 · Mixed-area support deficits](tetrahedral_support_deficits/README.md) | Refines contact certificates by tracking deficits in the support estimates from mixed-area competitors and normal-skeleton localization. | [PDF](tetrahedral_support_deficits/paper.pdf) · [TeX](tetrahedral_support_deficits/paper.tex) | 2026-12-10 18:27:29 |
| [T14 · Contracted contacts and weighted corner sums](tetrahedral_below_eight/README.md) | Combines the corner-simplex inequality with paired barycentric excursions to obtain a universal bound below eight. | [PDF](tetrahedral_below_eight/tetrahedral_below_eight.pdf) · [TeX](tetrahedral_below_eight/tetrahedral_below_eight.tex) | 2026-12-10 18:48:58 |
| [T15 · Balanced contacts below eight](tetrahedral_balanced_contacts/README.md) | Combines a contact normalization with a finite inequality to study the first reductions below eight in the enclosure ratio. | [PDF](tetrahedral_balanced_contacts/tetrahedral_balanced_contacts.pdf) · [TeX](tetrahedral_balanced_contacts/tetrahedral_balanced_contacts.tex) | 2026-12-10 18:49:08 |
| [T16 · Weighted cycles of contacts](tetrahedral_weighted_cycles/README.md) | Uses paired excursions and weighted contact cycles to combine estimates from normal localization, mixed areas and star enclosures. | [PDF](tetrahedral_weighted_cycles/tetrahedral_weighted_cycles.pdf) · [TeX](tetrahedral_weighted_cycles/tetrahedral_weighted_cycles.tex) | 2026-12-10 18:50:05 |
| [T17 · A quantitative contact depth gap](tetrahedral_contact_refinement/README.md) | Refines the relation between support depth and contact coordinates after the weighted cycle and paired excursion bounds. | [PDF](tetrahedral_contact_refinement/tetrahedral_contact_refinement.pdf) · [TeX](tetrahedral_contact_refinement/tetrahedral_contact_refinement.tex) | 2026-12-10 20:00:33 |
| [T18 · Complementary excursion splittings](tetrahedral_complementary_pairs/README.md) | Selects an edge with a small excursion and tracks how complementary pairs divide the available barycentric displacement. | [PDF](tetrahedral_complementary_pairs/tetrahedral_complementary_pairs.pdf) · [TeX](tetrahedral_complementary_pairs/tetrahedral_complementary_pairs.tex) | 2026-12-10 20:01:01 |
| [T19 · Mixed-volume budgets on reflected faces](tetrahedral_reflected_budget/README.md) | Retains the support budget of each corner triangle separately in the estimate obtained from the quantitative depth gap. | [PDF](tetrahedral_reflected_budget/tetrahedral_reflected_budget.pdf) · [TeX](tetrahedral_reflected_budget/tetrahedral_reflected_budget.tex) | 2026-12-10 20:42:32 |
| [T20 · Retained depth and defect certificates](tetrahedral_retained_depth/README.md) | Keeps depth information in the finite verification and measures the defect from equality in the contact inequalities. | [PDF](tetrahedral_retained_depth/tetrahedral_retained_depth.pdf) · [TeX](tetrahedral_retained_depth/tetrahedral_retained_depth.tex) | 2026-12-10 20:42:41 |

## Tangent supports, compatibility and reflected hulls

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [T21 · Tangent-plane surplus and certificate transfer](tetrahedral_tangent_transfer/README.md) | Combines the reflected-face and retained-depth calculations and transfers their finite certificates through a tangent-plane surplus estimate. | [PDF](tetrahedral_tangent_transfer/tetrahedral_tangent_transfer.pdf) · [TeX](tetrahedral_tangent_transfer/tetrahedral_tangent_transfer.tex) | 2026-12-10 21:41:47 |
| [T22 · Compatibility of supports and contacts](tetrahedral_support_compatibility/README.md) | Tests whether independently estimated support and contact data can coexist and uses the resulting restrictions in a finite bound. | [PDF](tetrahedral_support_compatibility/tetrahedral_support_compatibility.pdf) · [TeX](tetrahedral_support_compatibility/tetrahedral_support_compatibility.tex) | 2026-12-10 21:41:57 |
| [T23 · Tangent support at a coordinate minimum](tetrahedral_tangent_refinement/README.md) | Applies a product maximizer’s tangent inequality at the opposite coordinate minimum to refine the analytic depth gap. | [PDF](tetrahedral_tangent_refinement/tetrahedral_tangent_refinement.pdf) · [TeX](tetrahedral_tangent_refinement/tetrahedral_tangent_refinement.tex) | 2026-12-10 21:47:50 |
| [T24 · Support optimality and contact subdivision](tetrahedral_support_coupling/README.md) | Subdivides the contact domain and imposes optimality conditions on the supports using the retained-depth certificate as a starting point. | [PDF](tetrahedral_support_coupling/tetrahedral_support_coupling.pdf) · [TeX](tetrahedral_support_coupling/tetrahedral_support_coupling.tex) | 2026-12-10 21:48:00 |
| [T25 · Weighted tangents and shifted contacts](tetrahedral_shifted_contacts/README.md) | Tests the product-support tangent with nonuniform weights and shifts contact coordinates to strengthen the diagonal estimates. | [PDF](tetrahedral_shifted_contacts/tetrahedral_shifted_contacts.pdf) · [TeX](tetrahedral_shifted_contacts/tetrahedral_shifted_contacts.tex) | 2026-12-11 10:37:16 |
| [T26 · Reflected contact hulls](tetrahedral_reflected_contact_hulls/README.md) | Combines reflected hulls of contact points with a finite comparison to refine the bound from support optimality and subdivision. | [PDF](tetrahedral_reflected_contact_hulls/tetrahedral_reflected_contact_hulls.pdf) · [TeX](tetrahedral_reflected_contact_hulls/tetrahedral_reflected_contact_hulls.tex) | 2026-12-11 10:37:22 |

## Tilts, variance and finite contact domains

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [T27 · Joint tilted-support inequalities](tetrahedral_tilted_variance/README.md) | Combines the transformed product constraint and row variance, joining local variance estimates to a global inequality. | [PDF](tetrahedral_tilted_variance/tetrahedral_tilted_variance.pdf) · [TeX](tetrahedral_tilted_variance/tetrahedral_tilted_variance.tex) | 2026-12-11 11:19:25 |
| [T28 · Weighted tilted variance](tetrahedral_tilted_variance_weighted/README.md) | Uses a weighted tangent inequality and a variance correction for shifted row products, revisiting three earlier support calculations. | [PDF](tetrahedral_tilted_variance_weighted/tetrahedral_tilted_variance.pdf) · [TeX](tetrahedral_tilted_variance_weighted/tetrahedral_tilted_variance.tex) | 2026-12-11 11:19:52 |
| [T29 · Asymmetric tilted contacts](tetrahedral_asymmetric_contacts/README.md) | Relaxes symmetry between tilted contacts and tests a refined finite certificate against the local product envelope bound. | [PDF](tetrahedral_asymmetric_contacts/tetrahedral_asymmetric_contacts.pdf) · [TeX](tetrahedral_asymmetric_contacts/tetrahedral_asymmetric_contacts.tex) | 2026-12-11 11:49:11 |
| [T30 · Quartic certificates for contact supports](tetrahedral_sharp_supports/README.md) | Keeps the full transformed-product constraint in a quartic certificate and rechecks the three earlier tilted-support calculations. | [PDF](tetrahedral_sharp_supports/tetrahedral_sharp_supports.pdf) · [TeX](tetrahedral_sharp_supports/tetrahedral_sharp_supports.tex) | 2026-12-11 11:49:50 |
| [T31 · Supporting depths and tilted products](tetrahedral_depth_caps/README.md) | Links the available supporting depths to tilted product inequalities and compares them with earlier local and variance certificates. | [PDF](tetrahedral_depth_caps/tetrahedral_depth_caps.pdf) · [TeX](tetrahedral_depth_caps/tetrahedral_depth_caps.tex) | 2026-12-11 11:53:06 |
| [T32 · Coupling the depth caps](tetrahedral_coupled_depths/README.md) | Links previously separate depth constraints in the finite contact domain and audits the transfer between the analytic and finite estimates. | [PDF](tetrahedral_coupled_depths/tetrahedral_coupled_depths.pdf) · [TeX](tetrahedral_coupled_depths/tetrahedral_coupled_depths.tex) | 2026-12-11 12:21:55 |

## Supporting depths and mixed budgets

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [T33 · Cubic contact amplification](tetrahedral_cubic_amplification/README.md) | Refines the depth profile argument using a cubic comparison to bring the proposed volume bound just below 7.63. | [PDF](tetrahedral_cubic_amplification/tetrahedral_cubic_amplification.pdf) · [TeX](tetrahedral_cubic_amplification/tetrahedral_cubic_amplification.tex) | 2026-12-11 12:59:22 |
| [T34 · Contact floors for supporting depths](tetrahedral_contact_floors/README.md) | Tracks the two largest original supporting depths and imposes lower bounds on contact coordinates to tighten the finite comparison. | [PDF](tetrahedral_contact_floors/tetrahedral_contact_floors.pdf) · [TeX](tetrahedral_contact_floors/tetrahedral_contact_floors.tex) | 2026-12-11 13:14:32 |
| [T35 · The two largest supporting depths](tetrahedral_two_depths/README.md) | Splits into cases according to the second-largest depth, improving either the largest row’s coordinate caps or the second row’s diagonal estimate. | [PDF](tetrahedral_two_depths/tetrahedral_two_depths.pdf) · [TeX](tetrahedral_two_depths/tetrahedral_two_depths.tex) | 2026-12-11 14:14:45 |
| [T36 · Mixed support budgets](tetrahedral_mixed_budgets/README.md) | Combines support constraints from different contacts in one finite calculation to refine the cubic amplification estimate. | [PDF](tetrahedral_mixed_budgets/tetrahedral_mixed_budgets.pdf) · [TeX](tetrahedral_mixed_budgets/tetrahedral_mixed_budgets.tex) | 2026-12-11 14:15:05 |

## Gap products, inscribed simplices and edge weights

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [T37 · Joint products of barycentric gaps](tetrahedral_gap_products/README.md) | Maximizes a product of twelve directed gaps to obtain four supporting planes and a determinant expansion over rooted spanning trees. | [PDF](tetrahedral_gap_products/tetrahedral_gap_products.pdf) · [TeX](tetrahedral_gap_products/tetrahedral_gap_products.tex) | 2026-12-11 14:13:09 |
| [T38 · Weighted corners and second moments](tetrahedral_weighted_corners/README.md) | Weights four supporting inequalities by cube roots of determinants and uses a second moment to control variation in a characteristic polynomial. | [PDF](tetrahedral_weighted_corners/tetrahedral_weighted_corners.pdf) · [TeX](tetrahedral_weighted_corners/tetrahedral_weighted_corners.tex) | 2026-12-11 15:12:05 |
| [T39 · Variance of matching averages](tetrahedral_matching_variance/README.md) | Keeps the variance of three matching averages in the determinant estimate and supplies a finite verification using affine inequalities. | [PDF](tetrahedral_matching_variance/tetrahedral_matching_variance.pdf) · [TeX](tetrahedral_matching_variance/tetrahedral_matching_variance.tex) | 2026-12-11 15:54:00 |
| [T40 · Using a maximal inscribed simplex](tetrahedral_maximal_simplex/README.md) | Chooses a maximum-volume inscribed tetrahedron as a coordinate frame and bounds a second simplex using gap products and a cubic mean. | [PDF](tetrahedral_maximal_simplex/tetrahedral_maximal_simplex.pdf) · [TeX](tetrahedral_maximal_simplex/tetrahedral_maximal_simplex.tex) | 2026-12-11 16:37:56 |
| [T41 · Signed edge weights](tetrahedral_signed_edges/README.md) | Tracks both appearances of each support excess, including negative coefficients, using a maximum-volume inscribed tetrahedron and four additional points. | [PDF](tetrahedral_signed_edges/tetrahedral_signed_edges.pdf) · [TeX](tetrahedral_signed_edges/tetrahedral_signed_edges.tex) | 2026-12-11 17:31:18 |
| [T42 · Tangent-weighted stars](tetrahedral_tangent_stars/README.md) | Changes the weights of the star tests while retaining the twelve-gap maximization and studies a 25/4 bound. | [PDF](tetrahedral_tangent_stars/tetrahedral_tangent_stars.pdf) · [TeX](tetrahedral_tangent_stars/tetrahedral_tangent_stars.tex) | 2026-12-11 18:45:01 |
| [T43 · Eliminating scale at fixed shape](tetrahedral_shape/README.md) | Reduces the grouping bounds to the smallest scale allowed by the tree inequality and controls ratios of tangent coefficients. | [PDF](tetrahedral_shape/tetrahedral_shape.pdf) · [TeX](tetrahedral_shape/tetrahedral_shape.tex) | 2026-12-11 19:43:26 |

## Contact planes, reflections and method barriers

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [T44 · Closing a tetrahedron with a contact plane](tetrahedral_contact_planes/README.md) | Scales three edge normals so a prescribed supporting plane closes the tetrahedron, leading to a bound of 128/21. | [PDF](tetrahedral_contact_planes/tetrahedral_contact_planes.pdf) · [TeX](tetrahedral_contact_planes/tetrahedral_contact_planes.tex) | 2026-12-11 22:39:24 |
| [T45 · Reflections and a bound below six](tetrahedral_reflections/README.md) | Inscribes a positive definite image of the reflected centroid tetrahedron and studies its determinant after eliminating scale. | [PDF](tetrahedral_reflections/tetrahedral_reflections.pdf) · [TeX](tetrahedral_reflections/tetrahedral_reflections.tex) | 2026-12-11 23:07:01 |
| [T46 · Barriers to two enclosure methods](tetrahedral_barriers/README.md) | Tests the limits of the methods behind the 1125/188 bound and distinguishes new inequalities from unfinished numerical explorations. | [PDF](tetrahedral_barriers/tetrahedral_barriers.pdf) · [TeX](tetrahedral_barriers/tetrahedral_barriers.tex) | 2026-12-12 07:59:09 |
| [T47 · Tilting the contact planes](tetrahedral_tilts/README.md) | Adds contact normals of a maximal reflected image to triples of edge normals and uses column weights to eliminate unknown supports. | [PDF](tetrahedral_tilts/tetrahedral_tilts.pdf) · [TeX](tetrahedral_tilts/tetrahedral_tilts.tex) | 2026-12-12 07:59:31 |
| [T48 · Projected areas and mixed-volume increments](tetrahedral_areas/README.md) | Compares the tetrahedron of facet centroids with an inscribed image using projected areas, with separate estimates under central symmetry. | [PDF](tetrahedral_areas/tetrahedral_areas.pdf) · [TeX](tetrahedral_areas/tetrahedral_areas.tex) | 2026-12-12 08:39:51 |
| [T49 · Tilted reflected stars and mixed-volume ceilings](tetrahedral_tilted_reflections/README.md) | Uses tilted reflected-star inequalities and mixed-volume ceilings to study the 360/61 enclosure bound. | [PDF](tetrahedral_tilted_reflections/tetrahedral_tilted_reflections.pdf) · [TeX](tetrahedral_tilted_reflections/tetrahedral_tilted_reflections.tex) | 2026-12-12 09:26:07 |

## Projected supports, endpoints and cycles

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [T50 · Endpoint inequalities for projected supports](tetrahedral_endpoints/README.md) | Evaluates paired supports at a common edge parameter and separates the analytic symmetric argument from the general computer-assisted bound. | [PDF](tetrahedral_endpoints/tetrahedral_endpoints.pdf) · [TeX](tetrahedral_endpoints/tetrahedral_endpoints.tex) | 2026-12-12 10:09:33 |
| [T51 · Adaptive tilts and exposed faces](tetrahedral_adaptive_tilts/README.md) | Controls both ends of projected chains using the exposed faces of a convex body and adjusts support tilts to obtain a 27/5 volume bound. | [PDF](tetrahedral_adaptive_tilts/tetrahedral_adaptive_tilts.pdf) · [TeX](tetrahedral_adaptive_tilts/tetrahedral_adaptive_tilts.tex) | 2026-12-12 12:01:30 |
| [T52 · Facet-centroid profiles and limits of star tests](tetrahedral_profiles/README.md) | Investigates an exact area identity, twisted tests and the limits of star inequalities alongside the work on signed projections. | [PDF](tetrahedral_profiles/tetrahedral_profiles.pdf) · [TeX](tetrahedral_profiles/tetrahedral_profiles.tex) | 2026-12-12 12:02:01 |
| [T53 · Cycles of supporting planes](tetrahedral_cycles/README.md) | Uses cycles to control the usable portion of a support profile, treating centrally symmetric and unrestricted bodies separately. | [PDF](tetrahedral_cycles/tetrahedral_cycles.pdf) · [TeX](tetrahedral_cycles/tetrahedral_cycles.tex) | 2026-12-12 12:45:04 |
| [T54 · Directed cuts and tetrahedral contact heights](tetrahedral_cuts/README.md) | Bounds the volume of enclosing tetrahedra using planar projections, directed inequalities, and the heights of contact points on convex bodies. | [PDF](tetrahedral_cuts/tetrahedral_cuts.pdf) · [TeX](tetrahedral_cuts/tetrahedral_cuts.tex) | 2026-12-12 15:04:46 |

## Four-section bounds and refinements

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [T55 · Four sections of a convex body, December 15](tetrahedral_four_sections_2026-12-15/README.md) | Gives an unrestricted bound of 540/103 and examines equal-volume enclosures with reversed normals. | [PDF](tetrahedral_four_sections_2026-12-15/tetrahedral_four_sections.pdf) · [TeX](tetrahedral_four_sections_2026-12-15/tetrahedral_four_sections.tex) | 2026-12-15 12:35:13 |
| [T56 · Tighter margins for tetrahedral enclosure](tetrahedral_margins/README.md) | Tracks correlations between affine factors in the four-section computation and studies how the opposite enclosure’s volume affects the ratio bound. | [PDF](tetrahedral_margins/tetrahedral_margins.pdf) · [TeX](tetrahedral_margins/tetrahedral_margins.tex) | 2026-12-15 13:30:38 |
| [T57 · Cyclic edge cones for tetrahedral enclosure](tetrahedral_cyclic_cones/README.md) | Studies how directed cycles, conical lifting via Farkas’ lemma, and exact rational certificates refine bounds for minimum-volume enclosing tetrahedra. | [PDF](tetrahedral_cyclic_cones/tetrahedral_cyclic_cones.pdf) · [TeX](tetrahedral_cyclic_cones/tetrahedral_cyclic_cones.tex) | 2026-12-15 18:04:17 |
| [T58 · Section-John duality and coupled curvature](tetrahedral_john_duality/README.md) | Uses contact normals to control signed sections. Combining two quadratic identities with a curvature bound gains another 54 units of 2⁻³² in the lower bound on Hₚ relative to T57. | [PDF](tetrahedral_john_duality/tetrahedral_john_duality.pdf) · [TeX](tetrahedral_john_duality/tetrahedral_john_duality.tex) | 2026-12-16 20:04:50 |

The two supplied guides under T58’s `inherited/` retain the T57 breadcrumb label “Cyclic edge cones”. Their parent links open T58. The archived traversal code, output and four-section reference in that directory match T57’s copies.

## Four-dimensional extension

[Minimum-volume enclosing simplices in four dimensions](enclosing_simplices_R4/README.md) brings the two methods together. T59 extends the twelve gaps of [T37](tetrahedral_gap_products/README.md) to twenty. T60 controls ten projected areas using just five section heights. The resulting upper bound is **256000000/8135759** for all bodies. Equal opposite volumes give a bound below **26.08154**. Central symmetry permits a separate integer check giving **6400/247**.

A prism over a three-dimensional body has exactly 64/27 times the base ratio. A cone preserves the ratio. The [Lean development](Lean/README.md) proves these laws in arbitrary dimension at unit height and the exact 4-cube ratio 32/3. For an arbitrary compact convex body in four dimensions with interior, [`Sections.enclosing_simplex_four`](Lean/EnclosingTetrahedron/LayerComparison.lean) gives five optimal vertices and proves the factor 256000000/8135759 from first principles.

| Study | Files | ZIP modification times (Pacific) |
| --- | --- | --- |
| [T59–T60 · Enclosing 4-simplices](enclosing_simplices_R4/README.md) | [PDF](enclosing_simplices_R4/enclosing_simplices_R4.pdf) · [TeX](enclosing_simplices_R4/enclosing_simplices_R4.tex) · [Checks](enclosing_simplices_R4/verification/README.md) | 2026-12-17 11:07:59 and 14:16:12 |

## Five-dimensional extension

[T61 · Minimum-volume enclosing simplices in five dimensions](enclosing_simplices_R5/README.md) extends the gap and section arguments of [T59–T60](#four-dimensional-extension). The unit cube needs volume **625/24**. For general convex bodies the six-section estimate gives a factor below **251.566557**. If that estimate were nearly sharp, the same contact points would force a reflected simplex inside the body. Its presence improves the bound to **78125/313 < 249.600639**. With central symmetry the whole reflection fits and the bound is **375/(2·3^(1/5)) < 150.514044**.

| Study | Paper and proof | Pacific file date |
| --- | --- | --- |
| [T61 · Enclosing 5-simplices](enclosing_simplices_R5/README.md) | [PDF](enclosing_simplices_R5/enclosing_simplices_R5.pdf) · [TeX](enclosing_simplices_R5/enclosing_simplices_R5.tex) · [Theorem 4.4](enclosing_simplices_R5/enclosing_simplices_R5.pdf#page=18) · [Integer checker](enclosing_simplices_R5/verification/verify_reflection.py) | 2026-12-17 17:56:21 |

## Review and successor map

A stronger constant alone does not justify dropping a paper. The table lists the eight cases where later arguments also cover the distinctive lemmas, methods and examples. Linked IDs give the main reading destination. Other IDs locate complementary arguments. Dates, hashes and Git tags remain in [archives.tsv](../../archives.tsv). The [reference manifest](../../source-manifests/tetrahedra-references.tsv) identifies duplicate attachments and the ZIP still needed by a test.

| Original ZIP | Read | Where the argument survives |
| --- | --- | --- |
| `tetrahedral_enclosure_improved.zip` | [T09](tetrahedral_star_contacts/README.md) | The moving facet, uniform error body, width identity and star product survive in T06–T07 and T09–T10. T07 optimizes the product even with a variable reverse scale. |
| `tilted_star_enclosure.zip` | [T10](tetrahedral_normal_skeleton/README.md) | T09 carries forward joint interpolation of the shifted intercept and the direction. T05 and T07 retain the translated hull, box and equal-volume estimates. T10 strengthens the tilted tests. |
| `tetrahedral_tilted_support.zip` | [T27](tetrahedral_tilted_variance/README.md) | T27–T29 strengthen the exponentially tilted product, variance argument and common shift. T27 keeps clipping and T36 gives the original-depth cap. |
| `tetrahedral_local_envelopes.zip` | [T31](tetrahedral_depth_caps/README.md) | T31 replaces the nine local bands with 57, retaining the weighted dual and degree-five Bernstein test. T29 keeps the monotone shift argument. |
| `tetrahedral_convex_certificates.zip` | [T33](tetrahedral_cubic_amplification/README.md) | T33 includes the same 125 cases, enriched defect weights and 19,699,686-node proof at the same finite parameters. It strengthens the tangent and moment estimates. |
| `tetrahedral_depth_profiles.zip` | [T33](tetrahedral_cubic_amplification/README.md) | T33 replaces the 29 depth bands with 63, preserves the moving floors, saturation, affine products and finite proof, and retains the cubic terms. |
| `tetrahedral_signed_projections.zip` | [T51](tetrahedral_adaptive_tilts/README.md) | The signed jump estimate, row and triangle tests, variance argument and polar obstruction survive in T51. A common choice of its six coefficients recovers the scalar test. T52 also uses the earlier verification method. |
| `tetrahedral_four_sections.zip` | [T55](tetrahedral_four_sections_2026-12-15/README.md) | T55 retains the common sections, complementary pairs, separately convex area test and equal-volume result. The stronger global calculation replaces 1800/341 with 540/103. |

Three details matter when comparing results. The continuum of cube minimizers in T46 supplies a counterexample to the finite count previously used as an illustration in T49. The determinant calculation is in the overview. The spherical partition value in T11 was a numerical guess. T15 gives its exact value in Appendix A. The [two-cycle area argument](tetrahedra-overview.pdf#page=21) in T57, Corollary 3.3, rules out geometric realization of the three witnesses with exactly the gains used in T55, Section 9. The example remains valid for the reduced inequalities.

## Related topics

[Shortest paths and rigid motion](../convex-bodies/README.md)
