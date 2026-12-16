# Sources and provenance

Research date: **10 December 2026**, America/Los_Angeles.

## Supplied manuscripts

The following three uploaded archives were read. Their TEX sources and
verification code were inspected, and all three supplied verifiers were rerun
successfully. They are cited as MA, NS, and PE in the paper. The new theorem's
proof is self-contained in the paper and its included verifier; it does not
require any of the older large binary certificates.

| Label | Uploaded archive | Stated upper endpoint |
|---|---|---:|
| MA | `tetrahedral_mixed_area_competitors(2).zip` | `144/17` |
| NS | `tetrahedral_normal_skeleton(2).zip` | `5625/643` |
| PE | `tetrahedral_paired_excursions(1).zip` | `27000/3281` |

Input SHA-256 digests:

```text
218d08a6a0b95f0ccb9e5e9a83e574ccb6db8d9c10f16a09eede768602758acc  tetrahedral_mixed_area_competitors(2).zip
37537a198b1fcd38009acdf9546dc759d08e1187917a768ed7a9336c09b15c0b  tetrahedral_normal_skeleton(2).zip
c6defe3af775f0e6ab17c03f4b0871733ce45ef2fde32243d729685bcafad72a  tetrahedral_paired_excursions(1).zip
```

MA's supplied verifier reported 2,324,902 internal nodes, 2,324,889 strategy
leaves, 14 empty leaves, and no depth-sum alternative leaves. This implies the
unrounded endpoint `9*(5/6)^(1/3)` recorded in the paper. A repairable sign typo
in its intermediate chord calculation is identified and corrected there.
NS's exact rational checks and PE's exact breakpoint, cube-root, and rectangle
checks also passed. No material defect was found in their geometric arguments.

## Primary literature

1. G. D. Chakerian, *Minimum area of circumscribed polygons*, Elemente der
   Mathematik **28** (1973), 108–111, Corollary 5.
   DOI: https://doi.org/10.5169/seals-29458.
   The original scanned article was consulted for the general
   `n^(n-1)` enclosure ratio.

2. A. Kanazawa, *On the minimal volume of simplices enclosing a convex body*,
   Archiv der Mathematik **102** (2014), 489–492.
   DOI: https://doi.org/10.1007/s00013-014-0616-6.
   Publication details were checked against the official university record;
   the theorem and historical comparison were also checked in the primary
   paper by Galicer, Merzbacher, and Pinasco.

3. D. Galicer, M. Merzbacher, D. Pinasco, *The minimal volume of simplices
   containing a convex body*, Journal of Geometric Analysis **29** (2019),
   717–732.
   https://arxiv.org/abs/1707.03246, version 2;
   https://doi.org/10.1007/s12220-018-0016-4.
   Its introduction states the three-dimensional problem, the parallelepiped
   ratio `9/2`, and the classical upper bound. These statements provide the
   historical background, not a claim that the targeted search exhausts all
   later literature.

4. M. Lassak, *Parallelotopes of maximum volume in a simplex*, Discrete &
   Computational Geometry **21** (1999), 449–462.
   https://doi.org/10.1007/PL00009432.
   The paper's maximum-parallelotope theorem supplies the lower-endpoint
   background; the present paper also gives a complete determinant proof.

5. V. Klee, *Facet-centroids and volume minimization*, Studia Scientiarum
   Mathematicarum Hungarica **21** (1986), 143–147.
   Original journal scan: https://real-j.mtak.hu/5463/1/StudScientMath_21.pdf.
   The facet-centroid corollary was checked. The present paper reproves the
   needed enclosing-tetrahedron case directly.

6. R. Schneider, *Convex Bodies: The Brunn–Minkowski Theory*, second expanded
   edition, Cambridge University Press, 2014, Chapter 5.
   Official publisher: https://doi.org/10.1017/CBO9781139003858.
   Standard mixed-volume properties and the mixed-area representation are
   cited; the exact polytope identities needed here are explained in the paper.

## New material and attribution

The corner construction is inherited from MA, its normal-skeleton interpretation
from NS, and the paired deformation from PE. The new principal argument is the
exact total-depth normalization followed by the row-hexagon reduction and the
weighted four-cycle inequality. The polynomial proof and all included code
were developed for this investigation. The rational examples delimit the
finite-grid method and are not claims about the true extremal convex body.

No claim of global bibliographic priority is made.
