# Source-access record

Research completed 10 December 2026. The mathematical proof is contained in the paper. This file records the materials used to establish the starting point and assess the literature.

## Supplied reports

1. **The least universal volume of a circumscribed tetrahedron: The cube conjecture, exact examples, and variational reductions.** Source tetrahedron.tex and compiled PDF, in circumscribed_tetrahedron(1).zip. The text, including the prism formula and finite approximation argument, was reviewed directly.
2. **The Universal Tetrahedral Enclosure Problem: Rigorous bounds and the 9/2 conjecture.** Source tetrahedral_enclosure.tex, compiled PDF, verification code, and source notes, in tetrahedral_enclosure(1).zip. The classical bounds and contact-only counterexample were reviewed directly.

Both report dates are 10 December 2026. They are user-supplied manuscripts, not treated as published research.

## Primary sources

### Galicer, Merzbacher, and Pinasco

The minimal volume of simplices containing a convex body, Journal of Geometric Analysis 29 (2019), 717–732.

- https://arxiv.org/abs/1707.03246
- https://arxiv.org/pdf/1707.03246
- https://doi.org/10.1007/s12220-018-0016-4

The primary PDF introduction was read directly. It records the three-dimensional cube conjecture, the classical bound, and the asymptotic problem. Its unspecified absolute constants do not supply a smaller explicit three-dimensional number.

### Chakerian

Minimum area of circumscribed polygons, Elemente der Mathematik 28 (1973), 108–111.

- https://doi.org/10.5169/seals-29458
- https://www.e-periodica.ch/cntmng?pid=edm-001%3A1973%3A28%3A%3A237
- https://gdz.sub.uni-goettingen.de/fulltext/PPN378850199_0028/00000115?_format=xml

Corollary 5 was verified through indexed primary-source text and the explicit attribution in the later primary paper. Direct digitization access sometimes returned a verification page. The new paper reconstructs the three-dimensional proof in full.

### Kanazawa

On the minimal volume of simplices enclosing a convex body, Archiv der Mathematik 102 (2014), 489–492.

- https://doi.org/10.1007/s00013-014-0616-6
- https://waseda.elsevierpure.com/en/publications/on-the-minimal-volume-of-simplices-enclosing-a-convex-body/

The institutional publication abstract directly confirms the n^(n−1) estimate. The subscription full text was not relied on as if it had been read.

### Lassak

Parallelotopes of maximum volume in a simplex, Discrete & Computational Geometry 21 (1999), 449–462.

- https://doi.org/10.1007/PL00009432
- https://link.springer.com/content/pdf/10.1007/PL00009432.pdf

The primary abstract and theorem statement verify the exact ratio d!/d^d for an inscribed parallelotope. The new paper includes an independent elementary determinant proof in dimension three.

### Bihan and Soprunov

Criteria for strict monotonicity of the mixed volume of convex polytopes, arXiv:1702.07676v2 (2017).

- https://arxiv.org/abs/1702.07676
- https://arxiv.org/pdf/1702.07676

The primary PDF supplies the standard normalization, monotonicity, and support formula for mixed volumes. The new proof does not invoke a strictness criterion from this work.

### Zhou and Suri

Algorithms for a minimum volume enclosing simplex in three dimensions, SIAM Journal on Computing 31(5) (2002), 1339–1357.

- https://doi.org/10.1137/S0097539799363992
- https://epubs.siam.org/doi/abs/10.1137/S0097539799363992

The primary journal abstract directly states the exact Theta(N^4) algorithm and O(N + epsilon^(-6)) approximation algorithm. These optimize a specified polytope and do not establish a universal extremal bound.

## Scope of the search

No explicit published three-dimensional upper bound below nine was located in the primary materials and searches examined. This is not an exhaustive claim of priority. The new result is supported by the proofs and exact certificate in the paper, independently of whether an equivalent bound has appeared elsewhere.
