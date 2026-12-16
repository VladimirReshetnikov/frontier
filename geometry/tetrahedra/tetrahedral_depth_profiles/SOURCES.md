# Sources and provenance

## Supplied reports

All four current attachments were read. The comparison uses each report’s final theorem, rather than the older comparison in its introduction. Byte-preserved top-level TeX and PDF manuscripts are included under `sources/`. Exact archive hashes and per-manuscript hashes are in `verification/input_manifest.json`. Nested historical archives are not duplicated.

### Supporting Depths and Tilted Products for Tetrahedral Enclosures

Upload: `tetrahedral_depth_caps(3).zip`.

Archive SHA-256:

```text
b51f34a9c5dba2910f6be3a7e50ecb46cbd78f76a760a43ee97588b6cc1fa6f2
```

### Asymmetric Tilted Contacts and Stronger Finite Certificates for Tetrahedral Enclosures

Upload: `tetrahedral_asymmetric_contacts(2).zip`.

Archive SHA-256:

```text
de8281968b59889979cacea5e418651a799d3f3e9ee6f5b0e57a46c07b0649e1
```

### Sharper Contact Certificates for Tetrahedral Enclosures

Upload: `tetrahedral_sharp_supports(3).zip`.

Archive SHA-256:

```text
c5c319b224102274c39a5521f019005fc317cea75b68fca8affb5e4392a6a317
```

### Enriched Contact Certificates and Asymmetric Tilted Supports for Tetrahedral Enclosures

Upload: `tetrahedral_convex_certificates.zip`.

Archive SHA-256:

```text
74bef348246214160186de8b8f84ab4ae49eb51ce7de6795f9e10fecc0d6b019
```

## Which contribution comes from which report

- **Depth-cap report:** conditioning on the largest original supporting depth.
- **Asymmetric-contact report:** rational convex dual for the complete transformed-product constraint, and two-sided information at the distinguished actual contact.
- **Sharp-support report:** sharp centered third-moment envelope, affine pair bounds, separate concavity, and sixteen-vertex amplification.
- **Enriched-contact report:** the complete finite theorem at `theta0=41/25`, `D0=529/256`, including all 125 successful records and the enlarged defect multiplier family. Its source and records are retained in `finite/`, with provenance and fresh audits. The primary source diff is also included as `verification/primary_source.diff`.
- **This paper:** coordinated closed depth profiles, two further actual-contact lower bounds, new interval-specific rational witnesses, improved total-depth authorization `Gamma=2.0688`, and the exact reflected transfer endpoint `theta=40694834/24796875`.

The foundational geometry is reconstructed in the paper with explicit attribution. Both scalar transfer programs and the independent finite source review were checked at the final parameters.

## Primary published references

These provide historical background and standard geometric machinery. The numerical improvement claimed in this paper is relative to the four supplied reports, without an exhaustive worldwide priority claim.

1. G. D. Chakerian, **Minimum area of circumscribed polygons**, *Elemente der Mathematik* 28 (1973), 108–111. The general enclosing-simplex bound appears in Corollary 5. [DOI](https://doi.org/10.5169/seals-29458); [digitized primary text](https://gdz.sub.uni-goettingen.de/fulltext/PPN378850199_0028/00000115?_format=xml).

2. A. Kanazawa, **On the minimal volume of simplices enclosing a convex body**, *Archiv der Mathematik* 102 (2014), 489–492. [DOI](https://doi.org/10.1007/s00013-014-0616-6).

3. D. Galicer, M. Merzbacher, and D. Pinasco, **The minimal volume of simplices containing a convex body**, *Journal of Geometric Analysis* 29 (2019), 717–732. [DOI](https://doi.org/10.1007/s12220-018-0016-4); [arXiv manuscript](https://arxiv.org/abs/1707.03246).

4. V. Klee, **Facet-centroids and volume minimization**, *Studia Scientiarum Mathematicarum Hungarica* 21 (1986), 143–147. The paper here proves the specific facet-centroid statement needed, so its validity is not left to an inaccessible citation.

5. R. Schneider, **Convex Bodies: The Brunn–Minkowski Theory**, second expanded edition, Encyclopedia of Mathematics and its Applications 151, Cambridge University Press, 2014. [Publisher](https://www.cambridge.org/core/books/convex-bodies-the-brunnminkowski-theory/400F6173EE613859F144E9598DDD8BDF).

The public-source review used primary papers and publisher or author records. Figures in this package are generated from exact certificate data; their floating-point plotting coordinates do not participate in the proof.
