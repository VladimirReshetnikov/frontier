# Sources and attribution

## Supplied reports

All five attachments were read from the provided local copies. Original
archive names, byte counts, and SHA-256 hashes are recorded in
`verification/input_provenance.json`.

| Report | Supplied archive | Final upper endpoint |
| --- | --- | ---: |
| Supporting Depths and Tilted Products for Tetrahedral Enclosures | tetrahedral_depth_caps(1).zip | 7.637561889170921... |
| Asymmetric Tilted Contacts and Stronger Finite Certificates for Tetrahedral Enclosures | tetrahedral_asymmetric_contacts.zip | 7.636195394593653... |
| Sharper Contact Certificates for Tetrahedral Enclosures | tetrahedral_sharp_supports(1).zip | 7.636117658894425... |
| Supporting-Depth Profiles and Sharper Tetrahedral Enclosures | tetrahedral_depth_profiles(2).zip | 7.630067850434815... |
| Cubic Contact Amplification and Sharper Tetrahedral Enclosures | tetrahedral_cubic_amplification(1).zip | 7.629994853874368... |

The fourth and fifth attachments were supplied during the investigation with
the message “new bound.” The fifth report's final theorem is the comparison
baseline. The new result is 7.629921860107262296..., which improves that
latest endpoint by 0.0000729937671062385473....

The fourth archive also contains *Enriched Contact Certificates and Asymmetric
Tilted Supports for Tetrahedral Enclosures*, whose endpoint is
7.630916566245876... and whose completed finite theorem is inherited by the
depth-profile and cubic reports. The [reference map](../../../source-manifests/tetrahedra-references.tsv) gives the tagged locations of the
depth-profile and enriched-contact manuscripts. The other four papers are
available in the [source guide](sources/README.md). The [cubic report](../tetrahedral_cubic_amplification/README.md)
extends the profile argument and includes the enriched finite proof.

## Inherited mathematics and code

The minimum-enclosure position, mixed-area competitors, corner inequality,
paired excursions, elementary corner caps, contact-defect estimate, and
reflected-hull transfer are reconstructed from the supplied reports with
classical attribution. Their proofs are included in the paper.

The sharp centered-variance envelope and its two exact polynomial implementations
come from the sharp-support lineage. They are reused with the final case-specific
parameters and the barrier ell=31/50. The new branch checker retains the full
quadratic and cubic row expansion and checks all 816 deficit-box vertices.

The rational full-product dual comes from the asymmetric-contact report.
The late cubic-amplification report already contains moving contact floors,
relaxed formal reciprocal weights, the positive logarithmic dual derivative,
the complete cubic row expansion, and the sixteen-vertex argument. These are
shared refinements. The further improvement here uses the two greatest
original depths to construct 51 exhaustive cases, with case-specific common
shifts and two forced contact deficits in the high-second-depth cases.

The complete finite dependency under `finite/` is copied byte for byte from the
depth-profile archive, and all 146 files match the latest cubic archive
byte for byte. Its source SHA-256 is

    5c93ff1ff9ad3c61b880094deb7a4962cedebe095cc0f48893b65809935d430c

The source adds five nonnegative defect multipliers to the earlier engine.
The exact source difference, complete 125-case records, and original provenance
are included. Fresh current audits appear under `verification/finite_replay/`
and in the integrated replay receipt. The full 1.64 native traversal is supplied,
not newly executed for this result. Historical wording inside that dependency
belongs to its source report.

## Published primary sources

These sources provide the classical framework and context; they do not supply
the new numerical endpoint.

- G. D. Chakerian, *Minimum area of circumscribed polygons*, Elemente der Mathematik 28 (1973), 108–111. Corollary 5 gives the general enclosing-simplex estimate. [DOI and journal scan](https://doi.org/10.5169/seals-29458).
- A. Kanazawa, *On the minimal volume of simplices enclosing a convex body*, Archiv der Mathematik 102 (2014), 489–492. [Publisher DOI](https://doi.org/10.1007/s00013-014-0616-6).
- D. Galicer, M. Merzbacher, and D. Pinasco, *The minimal volume of simplices containing a convex body*, Journal of Geometric Analysis 29 (2019), 717–732. [Author manuscript](https://arxiv.org/abs/1707.03246), [PDF](https://arxiv.org/pdf/1707.03246), [DOI](https://doi.org/10.1007/s12220-018-0016-4).
- V. Klee, *Facet-centroids and volume minimization*, Studia Scientiarum Mathematicarum Hungarica 21 (1986), 143–147. [Primary journal scan](https://real-j.mtak.hu/5463/1/StudScientMath_21.pdf).
- R. Schneider, *Convex Bodies: The Brunn–Minkowski Theory*, second expanded edition, Cambridge University Press, 2014. [Publisher](https://www.cambridge.org/core/books/convex-bodies-the-brunnminkowski-theory/400F6173EE613859F144E9598DDD8BDF).

Primary and institutional sources were checked on 11 December 2026.
No exhaustive worldwide bibliographic priority claim is made.
