# Sources and attribution

## Direct inputs, all read in this work

1. **Reflected Contact Hulls and Stronger Tetrahedral Enclosure Bounds**,
   supplied report dated 10 December 2026. Current attachment:
   `tetrahedral_reflected_contact_hulls(1).zip`.
   Final threshold 81753/50000; final endpoint 7.639494303617012726....
   Supplies the strongest completed finite theorem and reflected-hull transfer.
   Complete source package retained under `inherited/reflected_contact_hulls`.
2. **Tilted Product Supports and Effective Excursions for Minimum Enclosing
   Tetrahedra**, supplied report dated 10 December 2026. Current attachment:
   `tetrahedral_tilted_support.zip`.
   Final threshold 16307/10000; final endpoint 7.646296812523909668....
   Supplies the tilted logarithmic objective, transformed product constraint,
   and centered-variance approach. Retained under `sources/tilted_support`.
3. **Weighted Tangents and Shifted Contacts for a Sharper Tetrahedral Enclosure
   Bound**, supplied report dated 10 December 2026. Current attachment:
   `tetrahedral_shifted_contacts(1).zip`.
   Final threshold 102191/62500; final endpoint 7.639500533363332424....
   Supplies the motivation and inequalities for retaining product information
   in the common-shift step. Retained under `sources/shifted_contacts`.

Input ZIP SHA-256 hashes are in `verification/input_provenance.json`.
The theorem is compared with the actual final endpoints above.

## Primary public literature checked, 11 December 2026

- G. D. Chakerian, *Minimum area of circumscribed polygons*, Elemente der
  Mathematik 28 (1973), 108-111, Corollary 5.
  https://doi.org/10.5169/seals-29458
  Original digitized text:
  https://gdz.sub.uni-goettingen.de/fulltext/PPN378850199_0028/00000115?_format=xml
  Establishes the n^(n-1) enclosing-simplex bound.
- A. Kanazawa, *On the minimal volume of simplices enclosing a convex body*,
  Archiv der Mathematik 102 (2014), 489-492.
  https://doi.org/10.1007/s00013-014-0616-6
  Author institutional research record:
  https://waseda.elsevierpure.com/en/publications/on-the-minimal-volume-of-simplices-enclosing-a-convex-body/
  Confirms the same general volume bound and publication metadata.
- D. Galicer, M. Merzbacher, and D. Pinasco, *The minimal volume of simplices
  containing a convex body*, Journal of Geometric Analysis 29 (2019), 717-732.
  https://arxiv.org/pdf/1707.03246
  https://doi.org/10.1007/s12220-018-0016-4
  Introduction discusses the three-dimensional problem, parallelepiped value
  9/2, and classical bounds. The main theorem gives asymptotic estimates with
  unspecified absolute constants.
- V. Klee, *Facet-centroids and volume minimization*, Studia Scientiarum
  Mathematicarum Hungarica 21 (1986), 143-147.
  https://real-j.mtak.hu/5463/1/StudScientMath_21.pdf
  Original journal scan confirms the facet-centroid result and metadata.
- R. Schneider, *Convex Bodies: The Brunn-Minkowski Theory*, second expanded
  edition, Cambridge University Press, 2014, especially Chapter 5.
  https://www.cambridge.org/core/books/convex-bodies-the-brunn-minkowski-theory/400F6173EE613859F144E9598DDD8BDF
  Mixed-volume terminology and standard properties; publisher metadata checked.

The literature check is contextual. It is not an exhaustive priority search.
The new mathematical contributions are established by the proof and certificates
in this package, not by the public literature citations.
