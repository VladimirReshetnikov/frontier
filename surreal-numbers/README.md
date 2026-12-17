# Surreal numbers, surcomplex numbers and omnific integers

[Review of all 69 SurrealNumbers papers](SurrealNumbers/docs/RESULTS.md) · [Catalogue PDF](SurrealNumbers/docs/manifest.pdf) · [Catalogue TeX](SurrealNumbers/docs/manifest.tex)

Start with the review for proof corrections, stronger results and the relationship between the probability, arithmetic, operator and field-theory papers.

[Library](../README.md) · [Archive registry](../REGISTRY.md) · [Results and proof checks](REVIEW.md)

This collection brings together the algebra and geometry of Conway’s surreal numbers and their extensions. Start with the omnific integers for divisibility and matrix groups, or with distance geometry for the surcomplex plane and surreal three-space.

## Choose a problem

### [Omnific integers and Hahn series](omnific-integers/README.md) (10)

The first five papers are listed in series order. Begin with finite polynomial towers and divisibility for the ring theory. Papers IV and V move to special linear groups and factorization lengths.

Continue from Papers III and V to [divisorial intersections, syzygies and unipotent factorizations](omnific-integers/omnific_divisors_syzygies/README.md) for infinite families, higher-rank lattices and intermediate rank bounds. Read [sums of squares](omnific-integers/omnific_squares/README.md) independently for the Pythagoras number, the role of the constant term and examples from polynomial rings. Continue to [square lengths at finite support](omnific-integers/square-lengths/README.md) for exact Fermat lengths, a two-square criterion and the role of Archimedean scales. [Power substitutions](omnific-integers/power-substitutions/README.md) uses simultaneous approximation of Gram matrices to treat the two-variable question. A possible counterexample must restrict to a single monomial on two nonparallel curves in logarithmic coordinates after square removal.

For the connection to surcomplex numbers, see Paper III, [Common multiples of omnific integers](omnific-integers/omnific_intersections/README.md). It uses intersections of principal ideals to study surcomplex involutions.

### [Surreal and surcomplex distance geometry](distance-geometry/README.md) (7)

Read the first three papers in order for rigidity over the surreal numbers, beginning in the surcomplex plane. The extension paper also treats Euclidean near-isometries. For chromatic numbers, start with [coloring the surcomplex plane](distance-geometry/surcomplex_coloring/README.md).

## Three Ramsey questions

- Which exact triangles can a coloring avoid in every dimension? The [triangle classification](distance-geometry/ramsey-triangles/README.md) also treats realizable edge lengths in the omnific lattice.
- What changes when the dimension is fixed? [Separated scales](distance-geometry/ramsey-scales/README.md) treats simultaneous constraints on one color, many lengths and several shapes.
- Which steps force an arithmetic progression? [Monomial patterns](omnific-integers/monomial-patterns/README.md) starts with five powers of $\omega$ and two colors.

See the [Ramsey theory guide](../ramsey-theory/README.md) for neighboring problems over the reals and integers.

## SurrealNumbers project

The [project guide](SurrealNumbers/README.md) connects 69 reports to a common Lean library. The [catalogue](SurrealNumbers/docs/manifest.pdf) and [reader’s guide](SurrealNumbers/docs/README.md) describe the mathematics. The [source record](../source-manifests/bundles/SurrealNumbers/README.md) lists the reports separately and distinguishes the shared material.

| Topic | Reports | Starting points |
| --- | ---: | --- |
| [Surreal numbers and omnific arithmetic](SurrealNumbers/docs/surreal/README.md) | 26 | Hahn evaluation, birthdays, probability, group quotients and lattices |
| [Surcomplex analysis, geometry and algebra](SurrealNumbers/docs/surcomplex/README.md) | 28 | Holomorphic functions, trigonometry, dynamics, spectra and automorphisms |
| [Surquaternions](SurrealNumbers/docs/surquaternions/README.md) | 1 | Noncommutative multiplication, geometry and supports |
| [Surreal scales in physics](SurrealNumbers/docs/physics/README.md) | 2 | Spacetime, singularities, quantum and gauge models |
| [Foundations and computation](SurrealNumbers/docs/foundations-and-computation/README.md) | 12 | Field models, computability, universes, well-orderings and Polish presentations |

Use the [Lean module guide](SurrealNumbers/Surreal/README.md) for the 930 project modules and the [formalization ledger](SurrealNumbers/docs/FORMALIZATION.md) to check coverage of specific statements. The supplied papers and the Ramsey papers have different proof status. The [subject review](REVIEW.md) traces the connections.

## Related topics

[Dissections and color patterns](../geometry/discrete-geometry/README.md) · [Set theory, computability and linear orders](../logic-and-algebra/foundations/README.md)
