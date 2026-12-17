# Ramsey patterns on the omnific integers

[Omnific integers and Hahn series](../README.md) · [Surreal numbers](../../README.md) · [Ramsey theory](../../../ramsey-theory/README.md) · [Library](../../../README.md)

[Read the paper](monomial_patterns.pdf) · [LaTeX source](monomial_patterns.tex) · [Finite checks](check_patterns.py)

When does coloring every omnific integer force a monochromatic configuration whose coordinates are chosen monomials? The first example concerns three equally spaced points with step $\omega^\alpha-\omega^\beta$. If there are two to four allowed exponents, two colors can prevent every such progression. With five or more, exactly three colors are needed.

## Reading guide

| Pages | Question | Result |
| --- | --- | --- |
| 1–2 | Why five exponents? | Translating the sums of pairs forces a monochromatic triangle, then a progression. A quadratic coloring modulo three gives the matching upper bound. |
| 3–5 | What can any set of colors force? | A finite integer matrix specifies the points. Permute its columns together, allow additional common sites, add a constant in each column, then erase zeros. The same ordered word must occur on every row. A successful table always has a polynomial-size certificate. |
| 6–7 | How hard is recognition? | Theorem 5 proves NP-completeness even for a single matrix with exactly three ones and two twos in every row. Two separator columns divide the possible locations of vertices into the three colors of a graph. |
| 8 | Can extra sites matter? | A seven-column matrix needs an eighth site although that site contributes the same amount to every point. |
| 9–11 | What changes for finite palettes? | For binary matrices it suffices to color ordinary integer translates of the row sizes. Balanced signed steps distinguish pairs from three-term progressions. For support sizes divisible by six, the bounds for triples leave a choice between three and four colors. |
| 12 | Which assumptions enter? | The paper separates the finite lattice arguments from the class-sized supply of sites, gives references and explains the extensions to the surreal and surcomplex numbers. |

The recognition theorem concerns forcing for **every set-sized palette**. A negative answer yields a single countable avoiding coloring. Theorem 3 gives a separate characterization for a prescribed finite palette, with infinitely many constraints. The class statements use Global Choice. All uses of Erdős–Rado are on sets.

## Checking the examples

Run `python check_patterns.py` with Python 3.10 or later. The script needs only the standard library.

- Branching on 175 points and 440 triples rules out a two-coloring of the five-site witness. The residue checks cover all 256 and 243 vectors for the four-site and five-site colorings, respectively.
- After the translation reduction in Section 7, all 15,120 unpadded trials fail. A single inserted column gives the common word.
- The script inspects all 720 orders of the six initial columns of the graph reduction. It also enumerates all 1,024 labeled simple graphs on five vertices and builds the full constant reading for each of the 958 three-colorable graphs. The proof handles arbitrary graphs, translations and padding.

The source compiles in two passes with pdfLaTeX and shell escape disabled. This research paper was written directly in the library. Its claims have written proofs and finite checks, without a formal verification or a claim of publication priority.

For comparison, the [separated-scales paper](../../distance-geometry/surcomplex_coloring/README.md) studies colorings that constrain Euclidean distances on the surcomplex plane.

For an omnific lattice in several coordinates, the [triangle paper](../../distance-geometry/ramsey-triangles/README.md) gives a parity test for the edge length of a regular simplex when the dimension may grow.
