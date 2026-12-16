# Source and access record

The two attached ZIP archives were inspected directly, including their full
LaTeX sources, README files, and exact arithmetic verification scripts. The
scripts were read and then rerun successfully. The source reports are distinct
from the historical manuscripts cited within them.

1. **A Quantitative Improvement for Universal Tetrahedral Enclosure**,
   `tetrahedral_bound_improvement(1).zip`, source
   `tetrahedral_bound_improvement/tetrahedral_bound_improvement.tex`.
   Its bound is 112499/12500. Its centroid-tilt argument, reflected-hull
   volume identity, box estimate, and prism result were reviewed. The hull
   identity is independently rederived in the new paper and combined with
   the new special-case star estimate.
2. **An Explicit Improvement of the Universal Tetrahedral Enclosure Bound**,
   `tetrahedral_enclosure_improved(2).zip`, source
   `tetrahedral_improvement.tex`. Its bound is 90000/10097. The normalization,
   mixed-volume identity, four star enclosures, uniform centroid-tilt estimate,
   and parameter proof are the immediate starting point for the new result.

Targeted external literature check:

- Daniel Galicer, Mariano Merzbacher, Damián Pinasco, *The minimal volume
  of simplices containing a convex body*, J. Geom. Anal. 29 (2019), 717–732.
  https://arxiv.org/pdf/1707.03246 (v2, 17 July 2019), pp. 1–2, opened and
  the second page visually inspected. This establishes the context and
  records the 4.5 conjecture, the classical dimension-dependent bound, and
  the asymptotic result with an unspecified absolute constant.
  DOI: https://doi.org/10.1007/s12220-018-0016-4
- Atsushi Kanazawa, *On the minimal volume of simplices enclosing a convex
  body*, Arch. Math. 102 (2014), 489–492. The Waseda institutional abstract
  confirms the n^(n-1) bound:
  https://waseda.elsevierpure.com/en/publications/on-the-minimal-volume-of-simplices-enclosing-a-convex-body/
  DOI: https://doi.org/10.1007/s00013-014-0616-6
- Eric W. Weisstein, *Tetrahedron Circumscribing*, MathWorld,
  https://mathworld.wolfram.com/TetrahedronCircumscribing.html. This is a
  secondary source describing the conjecture, not a proof of a current
  world-record upper bound.
- Chakerian, Lassak and Schneider are cited in the input reports and
  bibliography. Their historical attributions are also supported by the
  Galicer–Merzbacher–Pinasco paper. The main theorem uses only standard
  mixed-volume facts (Schneider) and proves the specific geometric steps.

The literature check is targeted, not exhaustive. The paper establishes an
improvement over the two supplied manuscripts; it does not claim priority
against every unpublished or published estimate. The proof is independent
of whether a stronger estimate exists elsewhere.
