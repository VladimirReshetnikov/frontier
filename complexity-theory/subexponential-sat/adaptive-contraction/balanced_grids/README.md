# Balanced rectangular grids for exact tensor contraction

[Adaptive schedules](../README.md) · [SAT comparison](../../README.md) · [Study 360 in the overview](../../../complexity-overview.pdf#page=176)

Read the [paper](balanced_grids.pdf) or its [LaTeX source](balanced_grids.tex). The [verification program](verify.py) reproduces the finite calculations. This study was written in the library. It has no incoming archive.

## Results and dependencies

- **Theorem 1.1** gives deterministic exact contraction of Boolean-wire networks under explicit entry and ring assumptions. With at most $s$ wires, degrees $d_v$ and multiplicities $m_{uv}$, define

  $$
  J=\min\left\{\sqrt{s},\frac{s^2}{\sum_v d_v^2},\frac{s}{\sqrt{\sum_{u<v} m_{uv}^2}}\right\}.
  $$

  As $J$ grows, the exponent is $(C+o(1))s/\sqrt{2\log_2 J}$. The coefficient is **2.184** in polynomial space and **1.781** with ordinary tables. For modular coefficients and their truncated polynomial extensions, fast tables give **1.33533** using [Uznański’s matrix theorem](https://arxiv.org/html/2610.10494v2).
- **Sections 2–5** prove simultaneous balance for both candidate grid directions and charge every child lookup. They use the integral crossing of [Study 18](../../../counting/sat/subexponential_sat/subexponential_sat.tex) and the linear flags of [Study 342](../sat_adaptive_bounds/report/report.tex).
- **Theorem 6.1** proves the sharp nine-site minimax price for the specified plan family. It builds on [affine plans](../../cauchy-kernels/sat_affine_cauchy/report.tex) and [support certificates](../../rectangular-contraction/sat_rectangular_refinement/report.tex). The statement is specific to the given cost model.
- **Corollaries 7.1–7.2** apply the contractor to exact SAT counting by clause density, variable count and incidence-block cycle rank.
- **Theorem 8.1 and Corollary 8.2** extend the [adaptive interaction-rank bound](../../../counting/partition-functions/adaptive_rank_research/paper.tex) to polynomial space. The block version covers nonnegative sampling and marginals on the graph actually represented. Section 8 also compares two conditioning strategies on explicit examples.

## Reproduction

Run the following from this directory with Python 3.10 or later and a LaTeX installation providing pdfLaTeX. No Python dependencies outside the standard library are required.

    python -B verify.py
    pdflatex -no-shell-escape -halt-on-error balanced_grids.tex
    pdflatex -no-shell-escape -halt-on-error balanced_grids.tex
    pdflatex -no-shell-escape -halt-on-error balanced_grids.tex

The program verifies the plan comparisons, covariance matrix, shape inequalities on a finite range, numerical enclosures and sample grid constructions. The signed six-site example evaluates to −4941 by three routes. Section 9 gives the evaluation order and the scope of these checks. The asymptotic assertions rest on the mathematical proof and the cited inputs.
