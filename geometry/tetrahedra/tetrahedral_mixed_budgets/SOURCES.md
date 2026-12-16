# Sources and attribution

## Actual attachments

The exact filenames, byte sizes, and SHA-256 hashes are recorded in
`verification/input_manifest.json`.

1. `tetrahedral_cubic_amplification(3).zip` — **Cubic Contact Amplification and
   Sharper Tetrahedral Enclosures**. Strongest input, final upper endpoint
   `(2008546875/4521778)^(1/3) = 7.629994853874368535...`.
2. `tetrahedral_depth_profiles(4).zip` — **Supporting-Depth Profiles and Sharper
   Tetrahedral Enclosures**. Final endpoint
   `(18076921875/40694834)^(1/3) = 7.630067850434815548...`.
3. `tetrahedral_coupled_depths(1).zip` — **Coupled Depth Caps and a Stronger Finite
   Domain for Tetrahedral Enclosures**. Final endpoint
   `(7231623046875/16257362402)^(1/3) = 7.633585326628922501...`.

The [source guide](sources/README.md) lists the cubic and coupled-depth papers.
The [reference map](../../../source-manifests/tetrahedra-references.tsv) locates the archived depth-profile paper.
[Cubic contact amplification](../tetrahedral_cubic_amplification/README.md)
develops the profile argument and includes the enriched finite proof.

## Reused and new components

The minimum-enclosure geometry, mixed-area corner construction, complementary
excursion restrictions, contact-defect inequality, tilted objective,
depth-profile actual-contact caps, strengthened convex dual, sharp variance
row envelope, full cubic row expansion, and reflected corner/defect budgets
are reconstructed from the supplied reports with attribution in the paper.

The two active affine pair pieces, their restricted polynomial checks and
boxwise grid amplification are new. The frozen 63 profile endpoints follow
the cubic-amplification report; all other rational profile data and tangent
points are recomputed at the new target and tilt.

The following helper modules are inherited from the strongest report and
included for transparency:

- `code/verify_depth_strata.py`
- `code/certify_sharp_envelope.py`
- `code/sharp_independent.py`
- `code/verify_strata_independent.py`

The primary piecewise checker uses the first two. The independent checker
uses only the separately written independent reconstruction module; it never
imports primary proof-formula code. The legacy script entry points are not
the final reproduction command; use `code/verify_all.py`.

The mixed support-budget theorem, monotone coupled axis transfer, direct
rectangle-gap tests, exact original-depth row maximum, support-circuit
restrictions, and adjustable reflected-hull identity are new deductions in
this work.

## Finite engine and new execution

The finite engine is copied byte for byte from the strongest archive:

```text
5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c
```

Its extra 95 nonnegative candidate weights originated in the enriched-contact
finite package embedded in the depth-profiles report. We do not claim that
source extension as new. The present work executes that engine on all 125
roots at the new tuple `821 500 16940 8192 16940`. The new completed records,
parameter audit, source review, independent arithmetic audit, and complete
record audit are included.

The inherited original source before the late candidate extension is also
included as `finite/verify_contacts_inherited.cpp`. The generic arithmetic
auditor verifies that removing the recognized late extension recovers its
fixed source hash. The Python reproduction wrappers retain their original
algorithms, with defaults adjusted to the current parameter tuple and paths.

## Primary published context

- G. D. Chakerian, *Minimum area of circumscribed polygons*, Elemente der
  Mathematik 28 (1973), 108–111. Corollary 5 gives the enclosing-simplex bound.
  https://doi.org/10.5169/seals-29458
- A. Kanazawa, *On the minimal volume of simplices enclosing a convex body*,
  Archiv der Mathematik 102 (2014), 489–492.
  https://doi.org/10.1007/s00013-014-0616-6
- D. Galicer, M. Merzbacher, and D. Pinasco, *The minimal volume of simplices
  containing a convex body*, Journal of Geometric Analysis 29 (2019), 717–732.
  https://doi.org/10.1007/s12220-018-0016-4
  https://arxiv.org/abs/1707.03246
  Page 2 discusses the parallelepiped value 9/2 and the historical bounds.
- V. Klee, *Facet-centroids and volume minimization*, Studia Scientiarum
  Mathematicarum Hungarica 21 (1986), 143–147.
  https://real-j.mtak.hu/5463/1/StudScientMath_21.pdf
- R. Schneider, *Convex Bodies: The Brunn–Minkowski Theory*, second expanded
  edition, Cambridge University Press, 2014. Mixed volumes and area measures.
  https://doi.org/10.1017/CBO9781139003858

The numerical improvement is asserted relative to the actual supplied reports.
The literature check supplies primary mathematical context, not an exhaustive
worldwide priority claim.
