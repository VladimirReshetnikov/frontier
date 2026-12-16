# Sources, attribution, and provenance

## Actual attached reports

The baseline comparison uses the final theorem of each attachment, rather than older bounds quoted within it.

| Uploaded archive | Final target theta | SHA-256 |
|---|---|---|
| tetrahedral_coupled_depths.zip | 16257362402/9919921875 | 3730190cac6fbce83a974432c81de5c8615a411a80841344fc811d2f6a294c90 |
| tetrahedral_depth_profiles(3).zip | 40694834/24796875 | 8851bf2d13af43f090f43a5c7f37a7c1d851565ede3a161a28a3b244ec837c0c |
| tetrahedral_cubic_amplification(2).zip | 13565334/8265625 | bff531eb7fcddffa0cb31acbe7d64c1c175c66da5ea945d018507940724e56ed |

The manuscript describes the original three-paper inventory. The [source guide](sources/README.md) lists the coupled-depth and cubic manuscripts. The [reference map](../../../source-manifests/tetrahedra-references.tsv) locates the archived depth-profile manuscript. [Cubic contact amplification](../tetrahedral_cubic_amplification/README.md) extends that profile argument.

## Inherited mathematics and code

The paper reconstructs minimum-enclosure normalization, the mixed-area corner inequalities, complementary excursion bounds, the pair-defect volume inequality, tilted supports, rational diagonal duals, sharp centered-variance envelopes, affine pair envelopes, full cubic amplification, and reflected transfer from the supplied reports, especially the cubic report. These ingredients are attributed in the manuscript.

The finite source is the enriched engine included in the depth-profiles and cubic reports. It is reused byte for byte. The larger nonnegative defect-multiplier family belongs to that inherited source. The new result uses a fresh complete execution at a different threshold, not a change in its acceptance logic.

The primary polynomial helper and its independent helper are copied from the cubic attachment. The primary profile checker generalizes that report's architecture to the two-depth branches and four unequal diagonal caps. The independent verifier retains its rational interpolation method and separately reconstructs the new geometric caps, duals, and vertices. These are extensions of supplied proof software, not unrelated implementations from scratch.

The scalar audit, execution driver, finite parameter and record audits, and independent arithmetic companion are either extended or parameterized versions of the supplied software. Their source is delivered in full.

## New contribution

1. Pointwise contact inequalities coupling the two largest original depths.
2. A complete split at second depth 4/5, with a second distinguished contact row in the high branch.
3. Two separately verified analytic parameter sets, including an improvement with the inherited finite theorem.
4. A fresh complete finite theorem at theta0=821/500 and retained depth 529/256.
5. The resulting exact universal endpoint and complete transfer at the saturated pair budget.

## Published context checked

- Daniel Galicer, Mariano Merzbacher, Damián Pinasco, The minimal volume of simplices containing a convex body: https://arxiv.org/abs/1707.03246 and https://arxiv.org/pdf/1707.03246 . The introduction discusses the parallelepiped value 9/2 and the Chakerian/Kanazawa general bound; the main results address higher-dimensional asymptotics.
- Atsushi Kanazawa, On the minimal volume of simplices enclosing a convex body, Archiv der Mathematik 102 (2014), 489–492, doi:10.1007/s00013-014-0616-6. The institutional research record states the n^(n−1) volume bound.
- Victor Klee, Facet-centroids and volume minimization, Studia Scientiarum Mathematicarum Hungarica 21 (1986), 143–147; the article metadata and primary journal scan identify the classical facet-centroid result.
- G.D. Chakerian, Minimum area of circumscribed polygons, Elemente der Mathematik 28 (1973), 108–111, doi:10.5169/seals-29458; the enclosing-simplex corollary is also described in Galicer–Merzbacher–Pinasco.
- Rolf Schneider, Convex Bodies: The Brunn–Minkowski Theory, second expanded edition, 2014; standard mixed-volume notation and representation formulas.

The numerical priority claim is relative to the actual supplied reports. No exhaustive worldwide priority claim is made.
