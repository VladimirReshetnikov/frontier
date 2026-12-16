# A staircase in Dirichlet zero sums from two Euler factors

Read **paper.pdf**. The exact two-shift formula is Theorem 1.1. The conductor estimate and the sharp frequency spread appear in Sections 5 and 6. The figure and Section 4 give the complete profile through cutoff 25 for the two primitive quartic characters of conductor 7297.

## Rebuild the manuscript

Keep the files together. With a standard TeX Live installation, run

    pdflatex -interaction=nonstopmode -halt-on-error paper.tex
    pdflatex -interaction=nonstopmode -halt-on-error paper.tex

The file paper.tex includes conductors.tex, extremizers.tex, and the vector figure staircase.pdf.

## Reproduce the example

With Python 3.10 or newer, NumPy, and Matplotlib 3.6 or newer, run

    python verify.py

This regenerates example.json and staircase.pdf. Integer computations verify the prime modulus, the generator, the quartic character values at every prime power through 25, and the interval endpoints. The script checks the tridiagonal determinant recurrence in rational arithmetic and checks the path decomposition in 2,240 integer-mesh cases. It independently calculates the numerical heights from the signed and unsigned matrices, then integrates the prime-side autocorrelations of 20 explicit smooth packets of both signs. The numerical tests use no tables of Dirichlet zeros.

## Mathematical dependencies and verification status

The manuscript uses the primitive Dirichlet critical-line theorem in src/Main.lean and the quadratic-twist subtraction in the guide's transform chapter. The repository links in the bibliography are pinned to commit 3539256748da9d6686c2845bb3e5acedb4f9fc5c. Weil's explicit formula, the bounded prime gap theorem, and the GRH bound for the least prime in a coset are identified at their points of use.

The staircase, its frequency-spread law, and the conductor jump count have mathematical proofs in the manuscript. They have not been formalized in Lean. The finite checks cover the examples and operator calculations. They do not replay the upstream Lean proof. The comparison with Bombieri's first-distinguishing-prime example and related work is discussed at the end of the paper.
