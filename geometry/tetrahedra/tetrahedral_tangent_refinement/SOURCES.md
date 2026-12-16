# Sources and provenance

## Supplied research reports

- *Retained Depth and Defect Certificates for Tetrahedral Enclosures*, supplied as `tetrahedral_retained_depth(3).zip`. Its strongest enclosure endpoint is the cube root of 450, using threshold 81/50. The mathematical reductions, exact verifier source, audits, and existing execution records were inspected.
- *Reflected-Face Mixed-Volume Budgets for Minimum Enclosing Tetrahedra*, supplied as `tetrahedral_reflected_budget(1).zip`. Its strongest endpoint is `9*(200/319)^(1/3)`, using threshold 319/200. Its reflected mixed-volume identities and normalization distinctions were inspected.

The source ZIP and principal LaTeX hashes are recorded in `verification/input_source_hashes.json`. The new report reproduces the geometric reductions with attribution. The contact-chamber diagram is reproduced from the retained-depth report. Newly proved analytic statements are distinguished from these inherited foundations. The strongest endpoint in the new paper uses a fresh 729-case finite certificate at 13/8, followed by an analytic transfer to 162511/100000. The separate inherited-certificate appendix is an independent intermediate result, not a substitute for the fresh proof.

## Primary public literature consulted

- G. D. Chakerian, *Minimum area of circumscribed polygons*, Elemente der Mathematik 28 (1973), 108–111, Corollary 5. DOI: https://doi.org/10.5169/seals-29458. Its relation to the simplex enclosure bound was also checked in the Galicer–Merzbacher–Pinasco paper below.
- A. Kanazawa, *On the minimal volume of simplices enclosing a convex body*, Archiv der Mathematik 102 (2014), 489–492. DOI: https://doi.org/10.1007/s00013-014-0616-6. The author's institutional record states the `n^(n-1)` volume bound: https://waseda.elsevierpure.com/en/publications/on-the-minimal-volume-of-simplices-enclosing-a-convex-body/ .
- D. Galicer, M. Merzbacher, and D. Pinasco, *The minimal volume of simplices containing a convex body*, Journal of Geometric Analysis 29 (2019), 717–732. Full primary preprint: https://arxiv.org/pdf/1707.03246 . The introduction discusses the three-dimensional question, the parallelepiped ratio 9/2, and the Chakerian–Kanazawa estimate. The higher-dimensional asymptotic theorem has an unspecified absolute constant; it was not treated as an explicit numerical three-dimensional improvement.
- V. Klee, *Facet-centroids and volume minimization*, Studia Scientiarum Mathematicarum Hungarica 21 (1986), 143–147. Primary journal scan: https://real-j.mtak.hu/5463/1/StudScientMath_21.pdf . The theorem and corollary were available through indexed primary-source text; direct retrieval of the complete scan was inconsistent. The required tetrahedral special case is proved in the paper.
- R. Schneider, *Convex Bodies: The Brunn–Minkowski Theory*, second expanded edition, 2014, Chapter 5. Standard mixed-volume background, also cited in the supplied reports. The polytopal formulas needed for the argument are explained locally.

The public search was a targeted contextual check, including searches for recent related bounds. It did not establish worldwide bibliographic priority for the new inequalities or endpoint. No assertion of a fully solved extremal problem is made.

## Verification status

The final proof audit and execution record identify the completed new-threshold checks. The initial reports' old records are not presented as newly run computations. Numerical exploration, unsuccessful trials, and explanatory plotting are excluded from proof acceptance.
