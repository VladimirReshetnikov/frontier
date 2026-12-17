# Which triangles are Ramsey over the surreal numbers?

[Distance geometry](../README.md) · [Euclidean Ramsey theory](../../../ramsey-theory/euclidean/README.md) · [Omnific integers](../../omnific-integers/README.md)

[Read the paper](ramsey_triangles.pdf) · [LaTeX source](ramsey_triangles.tex)

Fix a triangle, including its side lengths. Can we force an exact copy in a single color by increasing the number of coordinates? A right triangle with one infinitesimal leg can be forced. An infinitesimally flat triangle can fail even when its three vertices are affinely independent.

## Reading guide

- **Pages 1–5** classify triples over real closed ordered fields, including the surreals. A noncollinear triple is Ramsey exactly when the circumradius divided by the longest side is bounded by an ordinary integer. The paper constructs finite witnesses and gives a twelve-color obstruction for every failing triple, including every collinear one.
- **Pages 6–8** bound the size and radius of witnesses. For any fixed positive rational excess, witnesses on a sphere that much larger in relative radius than the circumcircle have uniform size and dimension bounds at a fixed color count and bounded radius ratio.
- **Pages 9–10** give a necessary circumsphere test on every subset, a tetrahedron with four Ramsey faces that fails this test, and a sufficient condition on the dot products of normalized directions. A general characterization for larger simplices remains open here.
- **Page 11** classifies all realizable lengths for monochromatic segments and regular simplices in omnific lattices. The constant coefficient of the squared length must be even. The paper also treats right triangles and triangles with purely infinite legs.
- **Page 12** compares the bounds with ordinary Euclidean results and gives references.

The companion [Ramsey theory at separated surreal scales](../ramsey-scales/ramsey_scales.pdf) fixes the ambient dimension and varies scales. For the underlying distance graph question, see [Coloring the surcomplex plane at separated scales](../surcomplex_coloring/README.md).

The source is self-contained for compilation. Run pdfLaTeX twice with a separate output directory to resolve its references.

The [Lean example of a symmetric triangle](../../SurrealNumbers/Surreal/Surcomplex/SymmetricHeightTriangle.lean) proves infinite circumradius for a unit base and infinitesimal height. Theorem 1 here gives a twelve-color obstruction for that example. The Lean module covers the geometric calculation.
