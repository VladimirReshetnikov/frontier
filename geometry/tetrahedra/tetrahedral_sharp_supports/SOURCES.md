# Sources, provenance, and attribution

## The three supplied archives

The [input manifest](verification/input_manifest.json) records the original names, sizes and SHA-256 hashes. The paths in the manuscript and the table refer to the original delivery. The [input guide](inputs/README.md) lists the two local ZIPs. The [reference map](../../../source-manifests/tetrahedra-references.tsv) locates the archived first input. Its local-envelope method is developed further in [Supporting depths and tilted products](../tetrahedral_depth_caps/README.md).

| Original path | Original uploaded name | Main report | Final threshold | Upper endpoint |
|---|---|---|---:|---:|
| `inputs/input_1.zip` | `tetrahedral_local_envelopes(3).zip` | *Tilted Supports and Local Product Envelopes for Tetrahedral Enclosures* | 81809/50000 | 7.6377507736323777... |
| `inputs/input_2.zip` | `tetrahedral_tilted_variance(1)(3).zip` | *Tilted Variance and a Stronger Tetrahedral Enclosure Bound* | 409/250 | 7.6380308764689661... |
| `inputs/input_3.zip` | `tetrahedral_tilted_variance(4).zip` | *Joint Tilted-Support Inequalities for a Sharper Tetrahedral Enclosure Bound* | 81791/50000 | 7.6383110203994495... |

All three current reports are dated 11 December 2026. The first archive supplies the strongest final endpoint among the current attachments. The comparisons in this paper use those actual final results, rather than the attachments' older common baseline.

The original archive hashes are:

```text
input_1.zip
30982a9107c119865e48a9932147d98ba4569b6101b4986117af967e422e9258

input_2.zip
5fb515484b20c466c0c9dbd1be1effdb21c1ad2b7d9e71fc26fadc966e19613d

input_3.zip
45f66d53caebf507c8053682104df284ee07035efa44d480be2d1d0a6e6a56ef
```

## Mathematical dependencies inherited from the reports

The supplied reports develop the minimum-enclosure normalization, mixed-area competitor construction, corner inequalities, complementary excursions, contact-coordinate caps, contact-defect bounds, tilted logarithmic supports, and reflected-hull transfer. The present manuscript reconstructs these arguments and attributes their use.

The strongest current report contributes the local shifted-product envelope framework and its use in depth authorization. The tilted-variance reports contribute variance estimates, transformed-product coupling, and the idea of reducing a positive product inequality to finitely many vertices through concavity. The present paper combines these ingredients and improves the diagonal and two-factor estimates.

All three archives include the earlier report *Reflected Contact Hulls and Stronger Tetrahedral Enclosure Bounds*, dated 10 December 2026. Its source package is preserved separately under `inherited/reflected_contact_hulls/`. This earlier package supplies the finite verification engine, its continuous-domain justification, and the complete original finite records at theta_0=327/200 and D_0=8461/4096.

The copied finite source is unchanged. Its SHA-256 is

```text
2bba2e7cb83400ba669f7ee3ed1ca949794e2d75d2911e2c311c6589c38baa9b
```

The present paper does not attribute its new finite conclusion to that old execution. It executes the same engine over the complete new domain at theta_0=409/250, with a new cap cover and thresholds, and supplies a new arithmetic and complete-record audit.

## Work newly completed for this paper

The new components are:

1. A diagonal obstruction that retains the full transformed tilted-product constraint, certified by rational quartic polynomials.
2. A smaller contact-coordinate cap, and hence a stronger diagonal bound, for the row of largest original supporting depth.
3. A shifted-product envelope using the sharp centered-variance relation and exact coefficients throughout the row-excess domain.
4. An affine two-factor product estimate from local coordinate barriers.
5. A sixteen-vertex amplification justified by separate concavity.
6. A fresh complete 125-case finite computation at theta_0=409/250, containing 20,431,471 visited nodes and no unresolved cases.
7. New exact scalar-transfer checks, polynomial certificates, independent coefficient reconstructions, and finite parameter and arithmetic audits.

The two new conclusions are deliberately separated. The analytic refinement with the inherited finite theorem gives theta=10227/6250. Combining the analysis with the newly executed finite theorem gives the main theta=163723/100000. `PROOF_STATUS.md` describes their respective evidence and trust boundaries.

## Published mathematical background

The bibliography in the manuscript gives the following public references. They provide historical context and the classical convex-geometric framework. The explicit improvement claimed by this paper is relative to the supplied reports.

### Chakerian

G. D. Chakerian, *Minimum area of circumscribed polygons*, **Elemente der Mathematik** 28 (1973), 108-111. Corollary 5 supplies the classical enclosing-simplex estimate used for comparison; in dimension three it gives the upper bound 9.

[DOI and primary journal scan](https://doi.org/10.5169/seals-29458)

### Kanazawa

A. Kanazawa, *On the minimal volume of simplices enclosing a convex body*, **Archiv der Mathematik** 102 (2014), 489-492. This is another source for the general enclosing-simplex bound.

[Publisher DOI](https://doi.org/10.1007/s00013-014-0616-6)

### Galicer, Merzbacher, and Pinasco

D. Galicer, M. Merzbacher, and D. Pinasco, *The minimal volume of simplices containing a convex body*, **Journal of Geometric Analysis** 29 (2019), 717-732. The paper discusses the three-dimensional problem and the parallelepiped ratio, as well as higher-dimensional asymptotic results.

[Publisher DOI](https://doi.org/10.1007/s12220-018-0016-4) · [Author manuscript, arXiv:1707.03246](https://arxiv.org/abs/1707.03246)

### Klee

V. Klee, *Facet-centroids and volume minimization*, **Studia Scientiarum Mathematicarum Hungarica** 21 (1986), 143-147. This supplies the classical facet-centroid principle. The manuscript also gives the specific perturbation proof needed here.

[Primary journal scan](https://real-j.mtak.hu/5463/1/StudScientMath_21.pdf)

### Schneider

R. Schneider, *Convex Bodies: The Brunn-Minkowski Theory*, second expanded edition, Encyclopedia of Mathematics and its Applications 151, Cambridge University Press, 2014. Chapter 5 supplies the mixed-volume and mixed-area conventions used in the paper.

[Publisher's page](https://www.cambridge.org/core/books/convex-bodies-the-brunnminkowski-theory/400F6173EE613859F144E9598DDD8BDF)

## Numerical and bibliographic scope

The exact decrease of the upper endpoint from the strongest current attachment is

```text
(36450000/81809)^(1/3) - (72900000/163723)^(1/3)
= 0.0016331147379519926591836861...
```

The main checker proves the endpoint comparison by exact rational cube inequalities and provides a rigorous decimal enclosure. Plotted curves and displayed decimal expansions are explanatory.

No exhaustive worldwide priority claim is made. The new theorem is a computer-assisted result whose geometric, analytic, and finite-computation dependencies are documented explicitly. The unsuccessful 1.638 finite exploration is retained for transparency and supplies no proof premise.
