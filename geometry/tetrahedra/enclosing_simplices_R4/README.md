# Minimum-volume enclosing simplices in four dimensions

[Tetrahedra guide](../README.md#four-dimensional-extension) · [Paper](enclosing_simplices_R4.pdf) · [LaTeX](enclosing_simplices_R4.tex) · [Survey, pages 23–24](../tetrahedra-overview.pdf#page=23) · [Lean](../Lean/README.md) · [Verification](verification/README.md)

How large must a simplex be to enclose a convex body? Divide the least enclosing volume by the volume of the body. The four-dimensional cube needs a factor of **32/3**. Whether this is the worst case remains open in this collection.

| Question | Result | Where to look |
| --- | --- | --- |
| What can five contact points tell us? | The geometric mean of twenty gaps is at least one. A tree determinant and a partition of the ten edges give the upper bound 64/⁴√6. | Sections 2–3, including the star inequalities |
| What holds for every body? | The ratio is at most **256000000/8135759**, about 31.46602548. | Section 4, five common sections and four polynomial checks |
| What if the opposite simplex has equal volume? | The ratio is below **26.08154**. The exact minimum of the section relaxation follows from two tangents. | Section 5, including stability near equality |
| What does central symmetry add? | A pentagon inequality and a finite integer check give **6400/247**. Thirty arcs give a separate mixed-volume identity. | Section 6 and the [integer verifier](verification/verify_certificates_R4.cpp) |
| Which special bodies have exact answers? | A prism in dimension d multiplies the base ratio by (d/(d−1))^(d−1). A cone preserves it. Iteration gives d^d/d! for parallelotopes. | Sections 7–8, also covering products of two planar bodies, the cross-polytope and ℓₚ balls |

The [formal proofs](../Lean/EnclosingTetrahedron/README.md#enclosing-simplices) establish the unrestricted four-dimensional bound and the product laws for unit height. [`Sections.enclosing_simplex_four`](../Lean/EnclosingTetrahedron/LayerComparison.lean) proves that a minimizing enclosure exists and its volume is at most 256000000/8135759 times the body volume. See Section 4 for the common-height argument by separation and the direct comparison with body volume. Section 9 distinguishes this proof from the separate equal-volume and symmetry calculations.

The [registry](../../../REGISTRY.md) keeps the two December 17, 2026 sources in order. T59 was modified at 11:07:59 Pacific and T60 at 14:16:12. Both lead to this paper. [SHA256SUMS](SHA256SUMS) covers the reading copy and checks.
