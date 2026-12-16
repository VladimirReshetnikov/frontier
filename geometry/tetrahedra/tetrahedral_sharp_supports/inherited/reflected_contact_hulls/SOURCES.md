# Sources and provenance

## Direct research inputs

The three user-supplied archives were read from their provided local copies.
Their exact file sizes and SHA-256 hashes are in
verification/input_provenance.json.

1. **Support-Contact Compatibility and a Sharper Tetrahedral Enclosure Bound**
   (tetrahedral_support_compatibility(2).zip).
   Final threshold 1621/1000; endpoint 7.661518204120625....
   Useful ingredients: the 2/11 product-support slack and the sharp
   complementary-excursion sum estimate.
2. **Tangent Support and Tetrahedral Enclosures**
   (tetrahedral_tangent_refinement(2).zip).
   Final threshold 162511/100000; endpoint 7.655053939568934....
   Useful ingredient: preserving the improved diagonal cap in the shifted
   row-product argument.
3. **Support Optimality and Contact Subdivision for Tetrahedral Enclosures**
   (tetrahedral_support_coupling(2).zip).
   Final threshold 326001/200000; endpoint 7.647383398388997....
   This is the strongest numerical baseline. Its primary exact verifier
   is reused byte for byte with new parameters and a new complete run.
   Its mathematical reductions and independent verifier are also used
   with explicit attribution and the documented startup change.

The paper reconstructs the geometric arguments needed for its result.
The new complete finite run establishes the larger target 327/200.
The new weighted-AM–GM certificate and reflected-contact-hull transfer
establish the final target 81753/50000. Earlier forests are not substituted
for the new run.

## Public literature checked

- G. D. Chakerian, “Minimum area of circumscribed polygons,”
  Elemente der Mathematik 28 (1973), 108–111, Corollary 5.
  https://doi.org/10.5169/seals-29458
  Primary digitized text:
  https://gdz.sub.uni-goettingen.de/fulltext/PPN378850199_0028/00000115?_format=xml
- A. Kanazawa, “On the minimal volume of simplices enclosing a convex body,”
  Archiv der Mathematik 102 (2014), 489–492.
  https://doi.org/10.1007/s00013-014-0616-6
  Author institutional record:
  https://waseda.elsevierpure.com/en/publications/on-the-minimal-volume-of-simplices-enclosing-a-convex-body/
- D. Galicer, M. Merzbacher, and D. Pinasco,
  “The minimal volume of simplices containing a convex body,”
  Journal of Geometric Analysis 29 (2019), 717–732.
  https://arxiv.org/abs/1707.03246
  https://arxiv.org/html/1707.03246v2
  https://doi.org/10.1007/s12220-018-0016-4
- V. Klee, “Facet-centroids and volume minimization,”
  Studia Scientiarum Mathematicarum Hungarica 21 (1986), 143–147.
  Primary journal scan indexed in the literature search:
  https://real-j.mtak.hu/5463/1/StudScientMath_21.pdf
- R. Schneider, Convex Bodies: The Brunn–Minkowski Theory,
  second expanded edition, Cambridge University Press, 2014.
  Publisher's page:
  https://www.cambridge.org/core/books/convex-bodies-the-brunnminkowski-theory/400F6173EE613859F144E9598DDD8BDF

The public-source check establishes the historical context and identifies
standard geometric background. It is targeted research rather than an
exhaustive priority search. The numerical improvement is explicitly
relative to the three supplied reports.
