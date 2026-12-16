Computing entropy rates and matrix pressure
Polynomial time in the number of bits at fixed dimension
16 December 2026

The paper is self-contained in entropy_pressure.tex. It uses pdfLaTeX and
standard packages distributed with TeX Live, including Latin Modern,
microtype, mathtools, titlesec, fancyhdr and hyperref. No external graphics,
bibliography files or shell escape are required.

Build from this directory with

    pdflatex -halt-on-error entropy_pressure.tex
    pdflatex -halt-on-error entropy_pressure.tex

Run the reproducible checks with Python 3.12 or later. They need only the
standard library. Leave assertions enabled.

    python3 check_moments.py
    python3 check_hardness.py
    python3 check_reset.py
    python3 check_carpet.py
    python3 check_rates.py

The first script implements small positive cubature steps. The next two
test polynomial-precision counting reductions with simulated rate oracles.
The fourth verifies the bounded-degree encoding of large multiplicities.
The fifth uses integer interval arithmetic to enclose two infinite series
from the two-state model and the resulting divergence rate.

Section 10 reports the outputs and assumptions. These scripts are finite
checks of the arguments. The general algorithms and the proofs of their
asymptotic bit complexity appear in the manuscript. No external service
or dataset is needed.
