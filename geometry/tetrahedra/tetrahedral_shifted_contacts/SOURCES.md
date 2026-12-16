# Sources and provenance

## Supplied reports

The investigation used all three attached archives. Their exact byte sizes
and SHA-256 digests are in `verification/input_sources.json`.

| Supplied report | Threshold theta | Upper endpoint 9 theta^(-1/3) |
| --- | ---: | ---: |
| Support-contact compatibility | 1621/1000 | 7.661518204120625... |
| Tangent support refinement | 162511/100000 | 7.655053939568934... |
| Support optimality and contact subdivision | 326001/200000 | 7.647383398388997... |

The support-coupling report is the strongest supplied numerical baseline.
Its `verify_contacts.cpp` is reused unchanged, with a new complete execution
at theta0=327/200. The independent verifier is adapted from the supplied
independent implementation only by changing its analytic depth-gap gate;
the original and adapted gate are compared in the delivered unified diff.

The present paper gives self-contained proofs of the mathematical reductions
it uses. It does not rely on unverified claims of earlier runs at the new
parameters. The three original ZIP files are identified but not duplicated
inside this archive.

## Primary literature

The literature search provides the classical setting and attribution. It
is not claimed to be an exhaustive search for every improvement of the
three-dimensional constant.

1. G. D. Chakerian, *Minimum area of circumscribed polygons*, Elemente der
   Mathematik 28 (1973), 108–111, especially Corollary 5.
   DOI: https://doi.org/10.5169/seals-29458
   Primary digitization: https://www.e-periodica.ch/cntmng?pid=edm-001%3A1973%3A28%3A%3A237
   This supplies the classical n^(n−1) enclosing-simplex bound.
2. A. Kanazawa, *On the minimal volume of simplices enclosing a convex body*,
   Archiv der Mathematik 102 (2014), 489–492.
   DOI: https://doi.org/10.1007/s00013-014-0616-6
   This gives another approach to the classical bound.
3. D. Galicer, M. Merzbacher and D. Pinasco, *The minimal volume of simplices
   containing a convex body*, Journal of Geometric Analysis 29 (2019),
   717–732.
   Primary preprint: https://arxiv.org/abs/1707.03246
   PDF: https://arxiv.org/pdf/1707.03246
   DOI: https://doi.org/10.1007/s12220-018-0016-4
   Its introduction states the three-dimensional problem and the
   parallelepiped lower bound 9/2, and discusses the earlier universal bound.
4. V. Klee, *Facet-centroids and volume minimization*, Studia Scientiarum
   Mathematicarum Hungarica 21 (1986), 143–147.
   Primary journal scan: https://real-j.mtak.hu/5463/1/StudScientMath_21.pdf
   Relevant to the contact-centroid condition for a minimum-volume enclosure.
5. R. Schneider, *Convex Bodies: The Brunn–Minkowski Theory*, second expanded
   edition, Cambridge University Press, 2014, Chapter 5.
   Publisher: https://www.cambridge.org/core/books/convex-bodies-the-brunnminkowski-theory/400F6173EE613859F144E9598DDD8BDF
   Standard background for mixed volumes and the Alexandrov–Fenchel
   inequality used in the geometric reduction.

## What is new in this archive

The weighted tangent estimate d <= e−e^2/5, the stronger shifted-product
bound leading to Psi, the completed theta0=327/200 finite run, and the
centroid-offset transfer to theta=102191/62500 are the contributions of
this investigation relative to the three supplied reports.

The exact final result is (45562500/102191)^(1/3). All displayed decimals are
approximations. `code/check_constants.py` certifies rational decimal brackets
by cubing both endpoints, so the numeric displays do not depend on trusting
a floating-point cube-root evaluation.
