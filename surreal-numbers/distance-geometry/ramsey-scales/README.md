# Ramsey theory at separated surreal scales

[Distance geometry](../README.md) · [Surreal numbers](../../README.md) · [Euclidean Ramsey theory](../../../ramsey-theory/euclidean/README.md)

[Read the paper](ramsey_scales.pdf) · [LaTeX source](ramsey_scales.tex) · [Integer certificate](verify_triangle.py)

Can seven colors prevent a monochromatic equilateral triangle of side $1$ or $\omega$ in surreal three-space? They cannot. For a different example, in a finite coloring of the surcomplex plane one color realizes every positive length outside finitely many leading exponents. The same color works for all those lengths.

## Reading routes

| Pages | Question | Main step |
| --- | --- | --- |
| 1–3 | What does looking at one scale forget? | Theorem 2.1 identifies the coloring constraints at finitely many separated scales with a lexicographic product of real problems. The shapes have independent residues and at most as many vertices as the dimension. |
| 3–6 | How can a tiny motion preserve an exact copy? | Average rotations of coordinate planes in two orders. With all other vertices fixed, move one vertex through many nearby positions to eliminate the error terms. |
| 6–10 | Which coloring costs multiply? | Integer costs iterate by multicoloring. Fractional costs multiply exactly. A uniform density bound gives one color that contains every admissible shape at all but logarithmically many monomial scales. |
| 10–12 | Why seven colors? | Two tetrahedra sharing a face bound the density of a set avoiding unit equilateral triangles in real three-space by $11/26$. This suffices. The certificate improves it to $133/333$. The analytic construction gives a finite witness for all sufficiently large real ratios. |
| 13–14 | Can the same color contain whole sums of simplices? | A quantitative recurrence inequality yields a sequence of simplices whose finite initial sums each have a monochromatic translate. The translation can change with the length of the sum. Page 14 also gives the obstruction for infinite lists of colors in dimension at least three. |
| 14–16 | Where does character rigidity enter? | The appendix derives the projection step from the [algebraic-plane character theorem](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-Euclidean-plane-is-not-five-colorable-September-23-2026/build/sections/spectral.tex#L64-L70). |

## Reproducing the bound

Run `python verify_triangle.py` with Python 3.8 or later. It uses integers and rational numbers to certify the positive-axis estimate, including interpolation between grid points and the unbounded tail. The rest of the argument is a written proof. Compile the source twice with pdfLaTeX to resolve references.

The [two-point predecessor](../surcomplex_coloring/README.md) studies graphs on the surcomplex plane. For a fixed triangle in growing dimension, read the [triangle classification](../ramsey-triangles/README.md). For prescribed additive steps, see [Ramsey patterns on the omnific integers](../../omnific-integers/monomial-patterns/README.md).
