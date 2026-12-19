# Proof modules for enclosing tetrahedra

[Project and build instructions](../README.md) · [Public module](../EnclosingTetrahedron.lean) · [T09 manuscript](../../tetrahedral_star_contacts/star_contacts.pdf)

## Enclosing simplices

### Bounds in every dimension

Start with [UniformHull](UniformHull.lean) for the unrestricted ratio and the minimizing vertices. The [proof guide](../UNIFORM-BOUNDS.md) explains the finite packing and lists the remaining inputs for the independent polar estimate. The following modules use the namespace `EnclosingTetrahedron.Uniform`.

| Module | Mathematical role |
| --- | --- |
| [UniformDeterminants](UniformDeterminants.lean) | Permutation averaging, signs of row selections, directed Laplacians and signless determinants. |
| [UniformAllocations](UniformAllocations.lean) | Two edge groupings and the resulting determinant factors. |
| [UniformSupport](UniformSupport.lean) | Maximization of the gap product and a lower bound on the sum of supporting levels. |
| [UniformFrame](UniformFrame.lean) | Existence of optimal affine coordinates and transfer to the enclosure ratio. |
| [UniformContact](UniformContact.lean) | Facet centroid contact by separation and first variation. |
| [UniformFinite](UniformFinite.lean) | Finite configurations in a minimizing frame and reduction to a hull inequality. |
| [HullPacking](HullPacking.lean) | Recursion along exposed planar chords, compact approximation of open simplices and the rank-two volume calculation. |
| [HullZones](HullZones.lean) | Separation by minimum scale and tight coordinates. Assembly of the two sides of each projected chain. |
| [HullAccounting](HullAccounting.lean) | Addition of the disjoint pieces and cancellation of the endpoint determinants. |
| [UniformHull](UniformHull.lean) | Removal of ties, the finite hull inequality, the unrestricted bound and a minimum-volume simplex in every dimension at least three. |
| [UniformComparison](UniformComparison.lean) | Crossover at dimension six and the unconditional parallelotope bound. |
| [UniformProducts](UniformProducts.lean) | Four-dimensional bodies and lifting estimates by prisms and cones. |
| [UniformMoments](UniformMoments.lean) | Selection of a large determinant by successive integrations. |
| [UniformPolar](UniformPolar.lean) | Enclosures from width directions, with explicit volume hypotheses for the polar estimate. |

### Four-dimensional proof and basic constructions

For the [four-dimensional study](../../enclosing_simplices_R4/README.md), start with `Sections.enclosing_simplex_four` in [LayerComparison](LayerComparison.lean) for the minimum simplex and `Sections.ratio_bound` for the unrestricted volume ratio. Both take only compactness, convexity and nonempty interior. The separate equal-volume calculation takes scalar inputs.

| Module | Mathematical role |
| --- | --- |
| [SimplexRows](SimplexRows.lean) | Bounds differences of cofactors by deleting or merging rows of a system of barycentric coordinates. |
| [SimplexProducts](SimplexProducts.lean) | Controls the vertical determinant expansion and constructs matching enclosures for prisms and cones. |
| [SimplexMinimum](SimplexMinimum.lean) | Passes to infima, proves compact sets admit enclosures and iterates the prism law on cubes. |
| [SimplexMeasure](SimplexMeasure.lean) | Integrates the slices of a cone and computes the volume of the coordinate simplex and affine preimages. |
| [SimplexRatios](SimplexRatios.lean) | Divides by body volume and evaluates examples in four dimensions. |
| [SimplexAffine](SimplexAffine.lean) | Proves affine invariance and the exact parallelotope ratio. |
| [SimplexHull](SimplexHull.lean) | Identifies the infimum with the Lebesgue volumes of all enclosing vertex simplices. |
| [FiveSections](FiveSections.lean) | Uses two supporting lines to solve the equal-volume saddle problem. |
| [CommonSections](CommonSections.lean) | Uses an affine lower bound and four degree-eight identities for the unrestricted estimate. |
| [SectionSeparation](SectionSeparation.lean) | Separates attainable heights and scores from a convex epigraph. The separating functional produces a competing simplex. |
| [SectionFrame](SectionFrame.lean) | Varies diagonal weights to prove centroid contact, compares the five coordinate charts and obtains a common height in each. |
| [SectionExistence](SectionExistence.lean) | Maximizes the determinant on a compact set of fitting affine maps using an interior ball. |
| [SectionAreas](SectionAreas.lean) | Covers each missing planar region by two triangles and computes their measures, including zero determinants. |
| [SectionGeometry](SectionGeometry.lean) | Constructs the full unrestricted section data, proves the projected-area lower bound for every scale and reduces the ratio estimate to a volume comparison. |
| [ParallelVolume](ParallelVolume.lean) | Uses cubic facet volumes and a first variation formula to bound the volume of a four-dimensional parallel body. |
| [LayerComparison](LayerComparison.lean) | Covers the losses from two or more small coordinates, proves the volume comparison and constructs an optimal enclosing simplex with the stated bound. |

## From barycentric gaps to a factor below six

Start with [Six.lean](Six.lean) for the main theorem or the [mathematical guide](../GAP-STARS.md) for the motivation and all thresholds. The two analytic arguments share the normalization, joint maximization and mixed-area calculation.

| Module | Role in the argument |
| --- | --- |
| [BalancedSupports.lean](BalancedSupports.lean) | Turns the minimum enclosure volume into a cubic inequality for four balanced normals. |
| [GapProducts.lean](GapProducts.lean) | Maximizes the product of twelve barycentric gaps and takes the four first variations. |
| [GapDeterminant.lean](GapDeterminant.lean) | Expands the tangent determinant into 64 terms and proves the product and triangle bounds by AM–GM. |
| [GapTangent.lean](GapTangent.lean) | Applies the slack formula to bound the tangent determinant by 64. |
| [HullRep.lean](HullRep.lean) | Eliminates the simplex coordinates to give a finite half-space description even for a degenerate hull. |
| [EdgeCut.lean](EdgeCut.lean) | Finds the five possible normal rays of the sum of the reference simplex with a truncation. |
| [EdgeProjections.lean](EdgeProjections.lean) | Uses that cut to measure each part of a normal arc. Proves the six-support bound including ties and lower-dimensional hulls. |
| [GapCorners.lean](GapCorners.lean) and [GapBound.lean](GapBound.lean) | Close the triangle argument for the analytic bound in [T37](../../tetrahedral_gap_products/tetrahedral_gap_products.tex). |
| [GapCap.lean](GapCap.lean) | Bounds any one entry from the product and row sums. |
| [GapLoss.lean](GapLoss.lean) | Uses two tangents to the logarithm to bound the sum of four losses from large column maxima. |
| [TiltedGapStars.lean](TiltedGapStars.lean) | Bounds the sum of four independently tilted star tests by twice the six-support sum. |
| [StarEstimates.lean](StarEstimates.lean) | Verifies the determinant bounds at the endpoints and interpolates in the row sum. |
| [Six.lean](Six.lean) | Chooses between opposite supports and the joint maximizer and obtains 1350/229. |

## Arithmetic and trust

[ConditionalBounds.lean](ConditionalBounds.lean) converts normalized lower bounds to enclosure ratios. Its statements for T57 and T58 require explicit hypotheses. [Partition104.lean](Partition104.lean) states the T57 inequality for the 65 partitions and proves the reserve calculation under that hypothesis. The [external replay](../External/README.md) supplies the arithmetic hypothesis only during an optional run. [Audit.lean](Audit.lean) rejects unexpected dependencies in the default proofs.

## Foundations and T09

The section and equation numbers below follow [the T09 paper](../../tetrahedral_star_contacts/star_contacts.tex).

| Module | Role in the argument |
| --- | --- |
| [Certificates.lean](Certificates.lean) | Defines the rational constants, the functions `C_fun` and `gamma_fun`, and the numerical comparisons used to close the certificate in Section 8. |
| [FourierMotzkin.lean](FourierMotzkin.lean) | Develops support functions, separation, and Fourier–Motzkin elimination. Proves closure properties for half-space representations and decreasing polytope approximation of compact convex bodies. |
| [PolytopeVolume.lean](PolytopeVolume.lean) | Uses orthogonal slicing to define face volumes, differentiate volume under Minkowski addition, and derive vector-area cancellation and the pyramid formula. |
| [MixedVolume.lean](MixedVolume.lean) | Develops mixed area `V2` and mixed volume `V3`, including symmetry, multilinearity and monotonicity. Computes the reference tetrahedron and cuboctahedron data and proves `mixedVolume_inclusion_bound`. |
| [Normalization.lean](Normalization.lean) | Defines the minimum-volume problem. Proves existence, facet-centroid contact (Lemma 2) and affine normalization to `P_tet ⊆ K' ⊆ S_tet` with `minEnclosingVol K' = 72`. |
| [TiltedStars.lean](TiltedStars.lean) | Constructs the four tilted supporting tetrahedra and bounds their average width and individual vertex degrees in Section 3. |
| [InterceptEstimates.lean](InterceptEstimates.lean) | Proves the intercept product inequality in Section 4 (Lemma 3) and the extremal product and interpolation estimates used in Lemma 4. |
| [UniformCentroid.lean](UniformCentroid.lean) | Proves the uniform centroid bound in Lemma 4 and translates it into a containment of tetrahedra. |
| [DirectionalCentroid.lean](DirectionalCentroid.lean) | Sharpens Lemma 4 using the three intercepts in the chosen direction. |
| [DirectionalBounds.lean](DirectionalBounds.lean) | Combines these estimates with the mixed-volume comparison in Section 5 and proves initial localization using Lemma 5. |
| [TemplateAndMain.lean](TemplateAndMain.lean) | Proves the barycentric cap and improved width bound in Section 6. Establishes the template inclusions in Section 7 (Lemma 8, equation 19), closes Theorem 1 using the estimates of Sections 7–8 and proves the cube result of Section 9. |
