Arithmetic lower bounds from a single boundary of a spin lattice
Research manuscript, 14 December 2026

The PDF is self-contained. The LaTeX source includes the bibliography
and the three TikZ figures. To rebuild with a standard full TeX Live
installation, run the following command in the unpacked directory.

    latexmk -pdf -interaction=nonstopmode -halt-on-error boundary_spins.tex

Alternatively, run pdflatex three times. No shell escape is needed.

For the independent finite computations, run

    python3 verify.py

The script requires only the Python standard library. Run with assertions
enabled. The expected console output is in verification.txt.

Section 2.1 states the external lower bound used for the quantitative
circuit consequences. The finite checks concern the constructions and
do not certify the cited theorems or the full asymptotic proofs.
