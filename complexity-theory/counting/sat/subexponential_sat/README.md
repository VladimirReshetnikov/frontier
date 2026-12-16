# Subexponential SAT by parity tests, cyclic cores and tensor contraction

[Topic](../README.md) · [Paper](subexponential_sat.pdf) · [LaTeX source](subexponential_sat.tex) · [Overview](../../../complexity-overview.pdf)

Theorem 4.1 gives coefficients 3.131 in polynomial space and 1.827 with cached tables at small multiplicity. Section 5 absorbs each diagonal factor along one axis before the terminal clique contraction. For 3-CNF, Corollary 1.3 converts block rank to normalized occurrences or clauses. Section 6 gives the rank obstruction for proposed crossing improvements.

[Study 360, Balanced rectangular grids for exact tensor contraction](../../../subexponential-sat/adaptive-contraction/balanced_grids/balanced_grids.pdf) ([TeX](../../../subexponential-sat/adaptive-contraction/balanced_grids/balanced_grids.tex)) uses the integral crossing construction with balanced rows and columns. Compare Theorem 4.1 here with Theorem 1.1 there, then follow the application to counting by incidence blocks.

For the October estimates in the comparison table, see [the SAT guide](../../../subexponential-sat/README.md). The cited predecessors on [rectangular portfolios](../../../subexponential-sat/rectangular-contraction/eth_rectangular_portfolios/report.tex) · [weighted triples](../../../subexponential-sat/rectangular-contraction/sat_rectangular_refinement/report.tex) · [low-degree streaming](../../../subexponential-sat/affine-plans/sat_pairwise_certificates/report.tex) · [equality networks](../../../subexponential-sat/rectangular-contraction/3sat_rectangular_research/report.tex) use different degree and storage assumptions. The table in Section 1 of this paper uses the unrounded constants from its cost analysis.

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
