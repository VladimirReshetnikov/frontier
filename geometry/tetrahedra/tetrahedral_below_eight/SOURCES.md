# Sources and provenance

Research date: 10 December 2026 (America/Los_Angeles).

## Supplied reports

All three reports were read, and their supplied verification programs were rerun. The paper reconstructs the geometric inputs used in the new proof rather than assuming any earlier numerical upper bound.

### Normal-Skeleton Localization and Linearized Four-Star Averaging

- Archive: `tetrahedral_normal_skeleton.zip`.
- Reported upper endpoint: `5625/643`.
- SHA-256: `37537a198b1fcd38009acdf9546dc759d08e1187917a768ed7a9336c09b15c0b`.

### Competitor Tetrahedra from Mixed Area Measures

- Archive: `tetrahedral_mixed_area_competitors.zip`.
- Reported upper endpoint: `144/17`.
- SHA-256: `218d08a6a0b95f0ccb9e5e9a83e574ccb6db8d9c10f16a09eede768602758acc`.

### Paired Barycentric Excursions and Averaged Star Enclosures

- Archive: `tetrahedral_paired_excursions(2).zip`.
- Reported upper endpoint: `27000/3281`.
- SHA-256: `c6defe3af775f0e6ab17c03f4b0871733ce45ef2fde32243d729685bcafad72a`.

## Primary literature

1. G. D. Chakerian, **Minimum area of circumscribed polygons**, Elemente der Mathematik 28 (1973), 108–111, Corollary 5. https://doi.org/10.5169/seals-29458

2. A. Kanazawa, **On the minimal volume of simplices enclosing a convex body**, Archiv der Mathematik 102 (2014), 489–492. https://doi.org/10.1007/s00013-014-0616-6

3. D. Galicer, M. Merzbacher, and D. Pinasco, **The minimal volume of simplices containing a convex body**, Journal of Geometric Analysis 29 (2019), 717–732. https://doi.org/10.1007/s12220-018-0016-4 . Author preprint: https://arxiv.org/abs/1707.03246 (version 2). The introduction discusses the classical universal bound, the three-dimensional parallelepiped ratio 9/2, and the extremal question.

4. M. Lassak, **Parallelotopes of maximum volume in a simplex**, Discrete & Computational Geometry 21 (1999), 449–462. https://doi.org/10.1007/PL00009432 . Its maximum-volume parallelotope statement gives the lower endpoint 9/2 in three dimensions; the paper also supplies an elementary direct proof of this endpoint.

5. R. Schneider, **Convex Bodies: The Brunn–Minkowski Theory**, second expanded edition, Cambridge University Press, 2014, Chapter 5. Publisher: https://www.cambridge.org/core/books/convex-bodies-the-brunnminkowski-theory/400F6173EE613859F144E9598DDD8BDF . Background for mixed-volume monotonicity, continuity, and mixed-area measures.

## Attribution and verification scope

The normal-skeleton localization comes from the first report; the corner-simplex construction comes from the mixed-area report; the individual and complementary paired-excursion inequalities come from the newest report. The exact depth-sum contraction, weighted row-polygon reduction, and the 149/100 finite inequality are developed in the present paper.

The sources were used to establish mathematical context and audit the geometric ingredients. No exhaustive claim of bibliographic priority is made. The delivered proof uses exact integer computation for its final continuous-domain inequality; it is not a proof-assistant formalization.
