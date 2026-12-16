# Sources and access record

Prepared 10 December 2026.

## Supplied reports

The attached archives were read from their supplied workspace copies. Their original LaTeX sources, companion code, and recorded verification results were inspected; their arithmetic checkers were rerun successfully.

### Report A

Archive: tetrahedral_bound_improvement.zip

Paper: A Quantitative Improvement for Universal Tetrahedral Enclosure: Approximate facet contacts, reflected tetrahedra, and an explicit upper bound below nine.

Theorem: 9/2 <= v_* <= 112499/12500 = 8.99992.

Relevant material: affine normalization, approximate centroid contacts, exact reflected-tetrahedron hull volume, inscribed-parallelepiped enclosure estimate, cube determinant proof, prism formula.

### Report B

Archive: tetrahedral_enclosure_improved(1).zip

Paper: An explicit improvement of the universal tetrahedral enclosure bound: Quantitative facet-centroid contact and mixed volumes of opposite simplices.

Theorem: 9/2 <= v_* <= 90000/10097 = 8.913538674853917...

Relevant material: opposite supporting tetrahedron, finite facet tilts, the mixed-volume width identity, four star enclosures, a rational parameter certificate, cube determinant proof.

## Primary literature examined

1. G. D. Chakerian, “Minimum area of circumscribed polygons,” Elemente der Mathematik 28 (1973), 108–111. DOI: https://doi.org/10.5169/seals-29458
   - Corollary 5 states the n^(n−1) simplex enclosure bound.
   - The full-text scan/OCR page containing the corollary was accessible through the Göttingen digital library:
     https://gdz.sub.uni-goettingen.de/fulltext/PPN378850199_0028/00000115?_format=xml
   - E-Periodica's direct PDF route presented a verification page, so the available primary scan text and the citation in Galicer–Merzbacher–Pinasco were used.

2. A. Kanazawa, “On the minimal volume of simplices enclosing a convex body,” Archiv der Mathematik 102 (2014), 489–492. DOI: https://doi.org/10.1007/s00013-014-0616-6
   - The institutional research record supplied the abstract and bibliographic details:
     https://keio.elsevierpure.com/en/publications/on-the-minimal-volume-of-simplices-enclosing-a-convex-body/
   - Direct DOI retrieval did not provide the paper's full text. The classical theorem was also cross-checked against the Galicer–Merzbacher–Pinasco paper.

3. M. Lassak, “Parallelotopes of maximum volume in a simplex,” Discrete & Computational Geometry 21 (1999), 449–462. DOI: https://doi.org/10.1007/PL00009432
   - Full publisher PDF examined:
     https://link.springer.com/content/pdf/10.1007/PL00009432.pdf
   - Theorem 1 and its corollary give the exact simplex/parallelotope ratio. The new paper also includes a self-contained determinant proof for dimension three.

4. D. Galicer, M. Merzbacher, and D. Pinasco, “The minimal volume of simplices containing a convex body,” Journal of Geometric Analysis 29 (2019), 717–732. DOI: https://doi.org/10.1007/s12220-018-0016-4
   - Full preprint examined:
     https://arxiv.org/pdf/1707.03246
   - Version 2, 17 July 2019. Introduction, Problem 1.1, and Theorem 1.3 provide the historical context, the three-dimensional cube question, and the asymptotic result.
   - Author-hosted published version also located:
     https://danielgalicer.weebly.com/uploads/1/0/1/6/101699952/minimal_volume_simplex_jga.pdf

5. F. Bihan and I. Soprunov, “Criteria for strict monotonicity of the mixed volume of convex polytopes,” Advances in Geometry 19 (2019), 527–540.
   - Full preprint examined:
     https://arxiv.org/pdf/1702.07676
   - Version 2, 5 December 2017. Introduction and Section 2 record the standard mixed-volume properties and the support-face formula.
   - Author publication list cross-checked:
     https://academic.csuohio.edu/soprunov-ivan/research/

6. R. Schneider, Convex Bodies: The Brunn–Minkowski Theory, second expanded edition, Cambridge University Press, 2014, Chapter 5.
   - Standard reference for mixed volumes, cited by the primary papers above. The whole book was not retrieved.

## Scope of the search

Searches included the specific published works, “minimal volume simplices enclosing a convex body,” “tetrahedron circumscribed 9/2,” and recent explicit three-dimensional enclosure bounds.

No proof of the 9/2 conjecture was located in the primary sources examined. The present theorem is a demonstrated improvement over the two attachments. This record is not a claim that every publication or preprint on the problem was surveyed.

## Attribution

The paper reproduces the classical normalization and cube obstruction with attribution, explains which tools come from each attachment, and gives complete derivations of the new tilted-enclosure and directional-contact refinements. No third-party full text is included in the archive.

