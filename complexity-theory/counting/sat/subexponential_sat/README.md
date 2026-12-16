# Subexponential SAT by parity tests, cyclic cores and tensor contraction

[Topic](../README.md) · [Paper](subexponential_sat.pdf) · [LaTeX source](subexponential_sat.tex) · [Overview](../../../complexity-overview.pdf)

For fixed-width formulas, use Theorem 1.1 and the density parameter. For arbitrary-width CNF, use the largest cycle rank of a biconnected incidence block in Theorem 1.2. Theorem 9.1 extends this parameter to signed variable and clause weights. Corollary 9.2 applies the contraction costs to the [finite-state compiler](../subexponential_sat_progress/README.md).

- Theorem 4.1 gives the quantitative contraction interface. Sections 9–12 explain precision, exact signed reconstruction and weighted constraints.
- For tree pruning, path compression and digit lifting, see the cyclic construction and the [certificates](cycles/README.md).
- For [weighted examples](weighted/README.md), compare bridge messages, transfer matrices and modular reconstruction. A weighted sum can vanish by cancellation.

Build the manuscript with pdfLaTeX and repeat until references stabilize. The [recorded checks](checks.txt) cover finite examples, including the crossing and host inequalities.

## Checking the constants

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
