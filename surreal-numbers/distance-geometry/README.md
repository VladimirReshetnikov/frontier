# Surreal and surcomplex distance geometry

[Library](../../README.md) › [Surreal numbers, surcomplex numbers and omnific integers](../README.md) · [Archive registry](../../REGISTRY.md)

Read the first three papers in order for rigidity over the surreal numbers, beginning in the surcomplex plane. The extension paper also treats Euclidean near-isometries. For chromatic numbers, start with the last paper in the table and continue to the Ramsey papers below.

**Reading order.** The distance-graph, automatic rigidity and three-space papers form a trilogy in that order. The coloring paper falls between the last two timestamps and addresses a separate question.

The tables below follow the subject matter. ZIP modification times are in Pacific time. See the [registry](../../REGISTRY.md) for exact chronological order.

## Reports

| Study and package guide | Problem | Open | ZIP modified |
| --- | --- | --- | --- |
| [Recovering the surcomplex plane from distances](surcomplex_distance_graphs/README.md) | Studies how injective maps preserving unlabelled monomial-distance edges constrain midpoints, field embeddings, and semilinear similarities in the surcomplex plane. | [PDF](surcomplex_distance_graphs/surcomplex_distance_graphs.pdf) · [TeX](surcomplex_distance_graphs/surcomplex_distance_graphs.tex) | 2026-12-12 15:17:03 |
| [Automatic rigidity of surcomplex distance graphs](surcomplex_rigidity/README.md) | Uses finite edge configurations to test whether edge-preserving maps must be injective and studies graph automorphisms and realization complexity. | [PDF](surcomplex_rigidity/surcomplex_rigidity.pdf) · [TeX](surcomplex_rigidity/surcomplex_rigidity.tex) | 2026-12-12 15:54:18 |
| [Monomial distance rigidity in surreal three-space](surreal_space_rigidity/README.md) | Extends the Beckman–Quarles rigidity question to three surreal dimensions using the geometry of edge links and distant apexes. | [PDF](surreal_space_rigidity/surreal_space_rigidity.pdf) · [TeX](surreal_space_rigidity/surreal_space_rigidity.tex) | 2026-12-12 18:27:25 |
| [Extending near-isometries of the surcomplex plane](surcomplex_extensions/README.md) | Investigates when motions with infinitesimal relative distance errors extend globally, using tests on configurations of two, four, or six points. | [PDF](surcomplex_extensions/surcomplex_extensions.pdf) · [TeX](surcomplex_extensions/surcomplex_extensions.tex) | 2026-12-14 15:05:14 |
| [Coloring the surcomplex plane at separated scales](surcomplex_coloring/README.md) | Relates chromatic numbers for multiple Conway monomial distances to lexicographic powers of the ordinary Euclidean unit-distance graph. | [PDF](surcomplex_coloring/surcomplex_coloring.pdf) · [TeX](surcomplex_coloring/surcomplex_coloring.tex) | 2026-12-12 16:34:09 |

## Ramsey theory over the surreals

The two papers below were written in the library. Choose by which parameter is allowed to change.

- **Fixed dimension, several scales.** [Ramsey theory at separated surreal scales](ramsey-scales/README.md) proves a rule for combining color constraints, then forces a triangle of side $1$ or $\omega$ with seven colors in three-space. [PDF](ramsey-scales/ramsey_scales.pdf) · [TeX](ramsey-scales/ramsey_scales.tex) · [Density certificate](ramsey-scales/verify_triangle.py)
- **Fixed pattern, growing dimension.** [Which triangles are Ramsey over the surreal numbers?](ramsey-triangles/README.md) uses the ratio of circumradius to longest side, exhibits a tetrahedron with four Ramsey faces that itself fails the test, and gives a parity classification for the omnific lattice. [PDF](ramsey-triangles/ramsey_triangles.pdf) · [TeX](ramsey-triangles/ramsey_triangles.tex)

For real configurations, see [Euclidean Ramsey theory](../../ramsey-theory/euclidean/README.md).

## Related topics

[Omnific integers and Hahn series](../omnific-integers/README.md) · [Dissections and color patterns](../../geometry/discrete-geometry/README.md)

For coordinates and rotations see [Euclidean three-space](../SurrealNumbers/docs/surreal/euclidean-three-space/README.md). For the circle identities see [surcomplex trigonometry](../SurrealNumbers/docs/surcomplex/trigonometry/README.md) and the [Lean modules](../SurrealNumbers/Surreal/README.md).
