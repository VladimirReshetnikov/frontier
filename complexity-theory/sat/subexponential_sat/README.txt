Subexponential SAT by local parity tests and quadratic bounds
14 December 2026

Read subexponential_sat.pdf for the paper and references to the source
manuscripts. The single LaTeX file includes the bibliography and both
TikZ diagrams. Build with a recent TeX Live installation using

    latexmk -pdf -interaction=nonstopmode -halt-on-error subexponential_sat.tex

The four checks use Python 3.10 or newer and only the standard library.
Keep the scripts together because check_grid imports check_crossing.
Run in this directory, with Python assertions enabled.

    python3 -B check_hosts.py
    python3 -B check_crossing.py
    python3 -B check_grid.py
    python3 -B check_bounds.py

The captured results are in checks.txt. Random samples use fixed seeds.
The programs check the following parts of the mathematical argument.

    check_hosts.py       Compressed parity queries and exact Boolean counts
    check_crossing.py    Integral pairing, shifts, telescoping and rank caps
    check_grid.py        Both factorizations on small four-site networks
    check_bounds.py      Affine-plane certificate and coefficient inequalities

The finite checks are intended to help reproduce the calculations in the
paper. They cover individual reductions and estimates. They do not give
an end-to-end implementation, formal verification, or time benchmarks.

SHA256SUMS lists hashes for the seven other files and this README.
