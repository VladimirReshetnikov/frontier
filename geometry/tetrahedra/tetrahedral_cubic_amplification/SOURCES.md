# Sources and provenance

## Four actual attachments

The exact original names, byte sizes, and SHA-256 hashes appear in
**verification/input_manifest.json**.

| Uploaded archive | Final target \(\theta\) | Upper endpoint |
|---|---:|---:|
| tetrahedral_depth_caps(2).zip | \(216324158/132203125\) | \(7.637561889170921352\ldots\) |
| tetrahedral_asymmetric_contacts(1).zip | \(81859/50000\) | \(7.636195394593653699\ldots\) |
| tetrahedral_sharp_supports(2).zip | \(163723/100000\) | \(7.636117658894425730\ldots\) |
| tetrahedral_depth_profiles(1).zip | \(40694834/24796875\) | \(7.630067850434815548\ldots\) |

The final row is the strongest input, supplied during the investigation.
The current paper compares against its final theorem.
The [source guide](sources/README.md) lists TeX and PDF copies of the first three reports.
The [reference map](../../../source-manifests/tetrahedra-references.tsv) locates the depth-profile manuscript and the
embedded enriched-contact report in their tagged archives.

## Finite provenance

The depth-profiles archive includes the manuscript *Enriched Contact
Certificates and Asymmetric Tilted Supports for Tetrahedral Enclosures*,
whose endpoint was \(7.630916566245876732\ldots\). More importantly for
this paper, it supplies the completed finite theorem at
\(\theta_0=41/25,\ D_0=529/256\).

The entire finite package is retained unchanged under **finite/**.
Its internal README and provenance describe that preceding packaging.
The current attachment chain and freshly executed audits are explained in
**verification/finite_scope.md**. The proof does not rely on partial
working runs made before the stronger attachment arrived.

The geometric framework, profile architecture, elementary distinguished
contact cap, and finite theorem are inherited and explicitly credited.
The current improvement retains total-depth dependence, relaxes the
diagonal dual's sufficient conditions, and uses the full cubic row
expansion with a finer certified depth partition.

## Primary published references

1. G. D. Chakerian, *Minimum area of circumscribed polygons*,
   Elemente der Mathematik 28 (1973), 108–111.
   [DOI](https://doi.org/10.5169/seals-29458).

2. A. Kanazawa, *On the minimal volume of simplices enclosing a convex body*,
   Archiv der Mathematik 102 (2014), 489–492.
   [DOI](https://doi.org/10.1007/s00013-014-0616-6).

3. D. Galicer, M. Merzbacher, and D. Pinasco,
   *The minimal volume of simplices containing a convex body*,
   Journal of Geometric Analysis 29 (2019), 717–732.
   [DOI](https://doi.org/10.1007/s12220-018-0016-4);
   [arXiv](https://arxiv.org/abs/1707.03246).

4. V. Klee, *Facet-centroids and volume minimization*,
   Studia Scientiarum Mathematicarum Hungarica 21 (1986), 143–147.
   [Primary journal scan](https://real-j.mtak.hu/5463/1/StudScientMath_21.pdf).

5. R. Schneider, *Convex Bodies: The Brunn–Minkowski Theory*,
   second expanded edition, Cambridge University Press, 2014.
   [DOI](https://doi.org/10.1017/CBO9781139003858).

These references supply historical context and standard convex-geometric
results. The new endpoint is established by the paper's proofs and exact
certificates. No exhaustive worldwide priority claim is made.
