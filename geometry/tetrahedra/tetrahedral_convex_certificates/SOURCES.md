# Sources, attribution, and provenance

## Five supplied reports

The package preserves all five input ZIP archives byte for byte. Descriptive package names distinguish the uploads with numbered filenames.

| Original upload | Preserved copy | Report and final threshold |
|---|---|---|
| `tetrahedral_local_envelopes.zip` | `inputs/local_envelopes.zip` | *Tilted Supports and Local Product Envelopes for Tetrahedral Enclosures*; `theta=81809/50000`. |
| `tetrahedral_tilted_variance.zip` | `inputs/joint_tilted_variance.zip` | *Joint Tilted-Support Inequalities for a Sharper Tetrahedral Enclosure Bound*; `theta=81791/50000`. |
| `tetrahedral_tilted_variance(1).zip` | `inputs/weighted_tilted_variance.zip` | *Tilted Variance and a Stronger Tetrahedral Enclosure Bound*; `theta=409/250`. |
| `tetrahedral_sharp_supports(1).zip` | `inputs/sharp_supports.zip` | *Sharper Contact Certificates for Tetrahedral Enclosures*; `theta=163723/100000`. |
| `tetrahedral_asymmetric_contacts(2).zip` | `inputs/asymmetric_contacts.zip` | *Asymmetric Tilted Contacts and Stronger Finite Certificates for Tetrahedral Enclosures*; `theta=81859/50000`. |

The sharp-support report has the strongest final upper bound among the five. The exact input identities are:

```text
30982a9107c119865e48a9932147d98ba4569b6101b4986117af967e422e9258  inputs/local_envelopes.zip
45f66d53caebf507c8053682104df284ee07035efa44d480be2d1d0a6e6a56ef  inputs/joint_tilted_variance.zip
5fb515484b20c466c0c9dbd1be1effdb21c1ad2b7d9e71fc26fadc966e19613d  inputs/weighted_tilted_variance.zip
c5c319b224102274c39a5521f019005fc317cea75b68fca8affb5e4392a6a317  inputs/sharp_supports.zip
de8281968b59889979cacea5e418651a799d3f3e9ee6f5b0e57a46c07b0649e1  inputs/asymmetric_contacts.zip
```

The same names, hashes, and byte sizes are recorded in `verification/input_manifest.json`. Nested inherited reports and their original verification artifacts remain inside these unmodified archives.

## Mathematical and computational dependencies

The local-envelope report supplies the main early framework: tilted supports, centered-variance reduction, symmetric-product coupling, local shifted-product envelopes, common-shift row amplification, and reflected-hull transfer. The joint tilted-support and numbered tilted-variance reports provide complementary product and diagonal reductions. All five supplied final endpoints are compared in the paper.

The asymmetric-contact report supplies the general full-product rational convex dual and the stronger two-sided bounds for a contact of greatest original depth. The final proof applies that same dual to both uniform and distinguished rows with new parameters. Its contact lower bound depends on the actual sum `L`; the proof retains this dependence when extending the weights to a fixed endpoint sum. The new independent diagonal checker reconstructs the exact dual arithmetic without importing its producer.

The sharp-support report supplies the sharper centered-variance envelope criterion, affine pair-product certificates, and sixteen-vertex row amplification. Its polynomial certificate routines and independent rational-interpolation checker are reused at the new parameter tuple. The new envelope has two intervals, the affine-pair certificate has three, and all sixteen aggregation vertices have strictly positive margins. These constructions are adaptations and combinations of the supplied methods, rather than new claims of priority for the underlying lemmas.

The inherited report *Reflected Contact Hulls and Stronger Tetrahedral Enclosure Bounds* supplies the developed geometric interface and starting primary finite verifier. The present manuscript reconstructs the required centroid, mixed-area, corner, excursion, and pair-defect arguments. The untouched starting C++ source is included as `sources/verify_contacts_inherited.cpp`.

The new primary source adds nonnegative defect multipliers after the original candidate family. `verification/primary_source.diff` records the entire change. The revised arithmetic auditor covers the larger weights. A new complete 125-case traversal establishes the finite theorem at `theta0=41/25`, `D0=529/256`, with 19,699,686 visited nodes. The first three inputs have finite bases at `327/200`; both later inputs have completed finite records at `409/250`. None of those older records is substituted for the new traversal.

The selected independent finite source is identified separately by its invocation manifest and diff. Its altered startup guard permits a finite-only algebraic check with `GN=DN`; it does not supply an analytic original-depth lemma. Its weaker thresholds and single-case scope are stated in `verification/FINITE_ONLY_SCOPE.md`.

## Published background

These primary references provide historical context and standard convex-geometric background. The paper gives the full bibliography and precise uses.

- G. D. Chakerian, *Minimum area of circumscribed polygons*, **Elemente der Mathematik 28** (1973), 108–111. [DOI: 10.5169/seals-29458](https://doi.org/10.5169/seals-29458). Corollary 5 gives the general enclosing-simplex bound used for historical comparison.
- A. Kanazawa, *On the minimal volume of simplices enclosing a convex body*, **Archiv der Mathematik 102** (2014), 489–492. [DOI: 10.1007/s00013-014-0616-6](https://doi.org/10.1007/s00013-014-0616-6).
- D. Galicer, M. Merzbacher, and D. Pinasco, *The minimal volume of simplices containing a convex body*, **Journal of Geometric Analysis 29** (2019), 717–732. [DOI: 10.1007/s12220-018-0016-4](https://doi.org/10.1007/s12220-018-0016-4); [arXiv:1707.03246](https://arxiv.org/abs/1707.03246).
- V. Klee, *Facet-centroids and volume minimization*, **Studia Scientiarum Mathematicarum Hungarica 21** (1986), 143–147. [Primary journal volume](https://real-j.mtak.hu/5463/1/StudScientMath_21.pdf). The needed special case is proved in the new manuscript.
- R. Schneider, *Convex Bodies: The Brunn–Minkowski Theory*, second expanded edition, Cambridge University Press, 2014. [DOI: 10.1017/CBO9781139003858](https://doi.org/10.1017/CBO9781139003858).

The explicit numerical improvement is measured against all five supplied reports. The published-source review is not an exhaustive worldwide priority claim, and those public references do not themselves certify the new numerical threshold.
