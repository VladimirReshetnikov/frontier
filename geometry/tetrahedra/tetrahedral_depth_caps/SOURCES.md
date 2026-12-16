# Sources and attribution

## Supplied reports

The [input manifest](verification/input_manifest.json) gives the exact byte sizes and SHA-256 hashes of all three uploads. The [input guide](inputs/README.md) and [source guide](sources/README.md) identify the two tilted-variance archives and their TeX and PDF files. The [reference map](../../../source-manifests/tetrahedra-references.tsv) gives the original locations of the first ZIP and its local-envelope manuscript.

| Upload | Actual report title | Final threshold theta | Upper endpoint (rounded) |
| --- | --- | --- | --- |
| tetrahedral_local_envelopes(2).zip | Tilted Supports and Local Product Envelopes for Tetrahedral Enclosures | 81809/50000 | 7.637750773632378 |
| tetrahedral_tilted_variance(1)(2).zip | Tilted Variance and a Stronger Tetrahedral Enclosure Bound | 409/250 | 7.638030876468966 |
| tetrahedral_tilted_variance(3).zip | Joint Tilted-Support Inequalities for a Sharper Tetrahedral Enclosure Bound | 81791/50000 | 7.638311020399449 |

All three reports are dated 11 December 2026. The comparison uses their final bounds, not the strongest statement encountered earlier in their text.

The new paper builds on the first report's local-envelope framework, the second report's centered-variance estimates, and the third report's joint tilted-support perspective. Shared background, including facet-centroid normalization, contact caps, corner-volume inequalities, reflected contacts, finite coverage, transfer, and the parallelepiped example, is restated with attribution. The new mean-retention bounds, supporting-depth dichotomy, multiplicative amplification, and selected constants are derived explicitly in the paper.

## Inherited finite theorem

The complete package `inherited/reflected_contact_hulls/` is reproduced unchanged from the supplied reports. Its report, *Reflected Contact Hulls and Stronger Tetrahedral Enclosure Bounds*, is dated 10 December 2026. It supplies the fixed finite theorem at theta0 = 327/200 and D0 = 8461/4096.

The source `code/verify_contacts.cpp` in that inherited package has SHA-256:

    2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b

See `PROOF_STATUS.md` for the exact boundary between the inherited full traversal, its new record/domain audit, selected fresh replays, and the new scalar certificates. The new paper does not represent the inherited full traversal as a fresh execution.

## External mathematical literature

The bibliography in the paper gives full citations. Primary sources used for context and attribution include:

- G. D. Chakerian, *Minimum area of circumscribed polygons*, Elemente der Mathematik 28 (1973), 108–111, especially Corollary 5. https://doi.org/10.5169/seals-29458
- A. Kanazawa, *On the minimal volume of simplices enclosing a convex body*, Archiv der Mathematik 102 (2014), 489–492. https://doi.org/10.1007/s00013-014-0616-6
- D. Galicer, M. Merzbacher, and D. Pinasco, *The minimal volume of simplices containing a convex body*, Journal of Geometric Analysis 29 (2019), 717–732. https://arxiv.org/abs/1707.03246 ; https://doi.org/10.1007/s12220-018-0016-4
- V. Klee, *Facet-centroids and volume minimization*, Studia Scientiarum Mathematicarum Hungarica 21 (1986), 143–147. Journal scan: https://real-j.mtak.hu/5463/1/StudScientMath_21.pdf
- R. Schneider, *Convex Bodies: The Brunn–Minkowski Theory*, second expanded edition, Cambridge University Press, 2014. https://www.cambridge.org/core/books/convex-bodies-the-brunnminkowski-theory/400F6173EE613859F144E9598DDD8BDF

Published background is distinguished from the supplied research reports. Bibliographic context is not an exhaustive priority survey. The claimed quantitative improvement is relative to the actual three attachments.

## New computational material

All new acceptance decisions are exact integer or rational comparisons. The primary checker builds the polynomials directly; the independently written checker reconstructs them by exact interpolation and imports no primary mathematical module. Floating-point exploration and the figure guide interpretation only. They do not certify the theorem.
