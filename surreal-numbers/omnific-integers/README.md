# Omnific integers and Hahn series

[Library](../../README.md) › [Surreal numbers, surcomplex numbers and omnific integers](../README.md) · [Archive registry](../../REGISTRY.md)

The first five algebra papers in the table are listed in series order. Begin with finite polynomial towers and divisibility for the ring theory. Papers IV and V move to special linear groups and factorization lengths.

**Reading order.** The archive times match the authors’ numbering I–V, from polynomial towers through refinement, common multiples, matrix groups and shear lengths.

The tables below follow the subject matter. ZIP modification times are in Pacific time. See the [registry](../../REGISTRY.md) for exact chronological order.

## Reports

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Polynomial towers in the omnific integers](omnific_towers/README.md) | Studies finite tuples via towers of polynomial rings, with applications to lifting integral points, primitive Fermat triples and vector bundles. | [PDF](omnific_towers/omnific_towers.pdf) · [TeX](omnific_towers/omnific_towers.tex) | 2026-12-12 11:32:53 |
| [Refinement and divisor classes in Hahn series](omnific_refinement/README.md) | Asks when equal products in Hahn integer parts admit a common refinement and computes divisor classes for rings of germs. | [PDF](omnific_refinement/omnific_refinement.pdf) · [TeX](omnific_refinement/omnific_refinement.tex) | 2026-12-12 12:34:11 |
| [Common multiples of omnific integers](omnific_intersections/README.md) | Classifies intersections of principal ideals in Conway’s omnific integers and their Gaussian extension, with applications to surcomplex involutions. | [PDF](omnific_intersections/omnific_intersections.pdf) · [TeX](omnific_intersections/omnific_intersections.tex) | 2026-12-12 13:16:12 |
| [Rank and quotients of omnific matrix groups](omnific_matrix_groups/README.md) | Compares two-row and larger special linear groups through free quotients, homomorphisms to set-sized groups, commutator length and algebraic K-theory. | [PDF](omnific_matrix_groups/omnific_matrix_groups.pdf) · [TeX](omnific_matrix_groups/omnific_matrix_groups.tex) | 2026-12-12 14:05:20 |
| [Shear lengths over the omnific integers](omnific_lengths/README.md) | Studies the shortest factorizations of matrices into shears, commutators and unipotents using differential forms on polynomial loops. | [PDF](omnific_lengths/omnific_lengths.pdf) · [TeX](omnific_lengths/omnific_lengths.tex) | 2026-12-12 14:41:00 |
| [Divisorial intersections, syzygies and unipotent factorizations](omnific_divisors_syzygies/README.md) | Continues III and V with countable intersections, indecomposable lattices and the rank spectrum of polynomial loops. | [PDF](omnific_divisors_syzygies/omnific_divisors_syzygies.pdf) · [TeX](omnific_divisors_syzygies/omnific_divisors_syzygies.tex) | 2026-12-17 07:01:51 |
| [Sums of squares of omnific integers](omnific_squares/README.md) | Asks which positive elements are sums of squares and how many squares they need. | [PDF](omnific_squares/omnific_squares.pdf) · [TeX](omnific_squares/omnific_squares.tex) | 2026-12-17 07:02:58 |

## Where to continue after the original series

The monograph answers different questions in separate chapters. After Paper III, start with [monomial families](omnific_divisors_syzygies/omnific_divisors_syzygies.pdf#page=8), [cyclotomic intersections](omnific_divisors_syzygies/omnific_divisors_syzygies.pdf#page=12) or [higher-rank syzygies](omnific_divisors_syzygies/omnific_divisors_syzygies.pdf#page=16). After Paper V, go directly to [bounded-rank unipotent factors](omnific_divisors_syzygies/omnific_divisors_syzygies.pdf#page=21). See also the supplied [symbolic checks](omnific_divisors_syzygies/verify_omnific_results.py) and [recorded output](omnific_divisors_syzygies/verification_output.txt).

The squares paper is independent of this continuation. For its exact constant-term hypothesis, read [Theorems A and B](omnific_squares/omnific_squares.pdf#page=2) alongside the [comparison with polynomial towers](../REVIEW.md).

## Square lengths at finite support

The [sequel](square-lengths/README.md) takes up the questions in Section 9 of the squares paper. It shows that a finite sum of monomials can require arbitrarily many squares even when infinite series are allowed in representations. For the proposed Motzkin test the answer is exactly three. A different polynomial stays strictly positive under every real specialization but admits no representation. The paper also determines how changing the scale of a monomial denominator affects length.

[PDF](square-lengths/square_lengths.pdf) · [TeX](square-lengths/square_lengths.tex) · [Exact checks](square-lengths/check_lengths.py)

## When do common powers give a sum of squares?

[Power substitutions for nonnegative bivariate polynomials](power-substitutions/README.md) continues the finite-support study. The answer is affirmative in bidegree at most $(2,2)$ and whenever the positive monomial curves supporting a single monomial after square removal are parallel in logarithmic coordinates. The [simultaneous approximation proof](power-substitutions/power_substitutions.pdf#page=12) handles competing edge roots and arbitrary interior zeros. Even strictly positive sextics can require arbitrarily large powers. The general real case remains open here.

[PDF](power-substitutions/power_substitutions.pdf) · [TeX](power-substitutions/power_substitutions.tex) · [Checks](power-substitutions/check_powers.py)

## Ramsey patterns

[Ramsey patterns on the omnific integers](monomial-patterns/README.md) asks what colorings can prevent when the step transfers a unit between two powers of $\omega$. Five powers are necessary and sufficient to force a three-term progression with two colors. The paper also gives a word test and proves that recognizing patterns forced for every set-sized palette is NP-complete. [PDF](monomial-patterns/monomial_patterns.pdf) · [TeX](monomial-patterns/monomial_patterns.tex) · [Finite checks](monomial-patterns/check_patterns.py)

For distances in the omnific lattice, see [the parity theorem](../distance-geometry/ramsey-triangles/ramsey_triangles.pdf#page=11). Related integer problems appear in [arithmetic Ramsey theory](../../ramsey-theory/arithmetic-ramsey/README.md).

## Related topics

[Surreal and surcomplex distance geometry](../distance-geometry/README.md)

The [SurrealNumbers collection](../SurrealNumbers/docs/surreal/README.md) includes the earlier reports on Diophantine geometry, set-sized quotients, automorphisms, continued fractions, groups and lattices. The [review](../REVIEW.md) links several questions there to the later algebra papers. For topological presentations see [Polish models of omnific arithmetic](../SurrealNumbers/docs/foundations-and-computation/polish-models-of-omnific-arithmetic/README.md).
