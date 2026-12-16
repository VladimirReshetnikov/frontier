One game, any table of favorites

league.pdf is the complete mathematical paper. The theorem and a four-sided
die example are on page 1. Pages 2–6 prove the interpolation theorem. Page 7
gives the prime-number calendar and the result for repeated heats. Pages 8–9
treat finite dice and restrictions on an infinite table. Page 10 discusses
related work and further questions.

Rebuild from this directory with a standard TeX Live installation:
    pdflatex league.tex
    pdflatex league.tex

The included vector figure is sufficient to compile the manuscript.
To regenerate the figure with Python 3, NumPy and Matplotlib:
    python harmonic_selection.py

To reproduce the exact four-sided die odds using Python's standard library:
    python small_cycle.py

With NumPy and SciPy installed, the following additional checks compute an
eight-sided die example, verify a repeated-gap interpolation over the
rationals, and compare numerical integration of a single phase loop with
its exact Fourier coefficients:
    python example.py

The proof of the infinite result is analytic. The numerical checks illustrate
specific finite parts of the construction and are independent of the PDF build.
