# Logarithmic Windows for Simultaneous Cancellation

Prepared on 28 November 2026.

## Result

A finite family of polynomially bounded real functions whose unilateral
Laplace transforms extend holomorphically through zero admits arbitrarily
accurate positive cancellation in every sufficiently large window of radius
O(log T) around a prescribed centre T.

The report gives an explicit averaging density and finite-parameter error
bound. The mean can be reproduced with at most d+1 observations for d
measurable functions, or d observations when they are continuous. Both counts
are optimal. A single bounded integrable real entire function with a fixed
spectral gap shows that no o(log T) window can work universally.

The result is unconditional analysis inspired by the analytic-germ and
positive-kernel interface in the cited GRH proof. The particular formulation
and sharpness package are new relative to the inspected repository.
Worldwide priority is not certified; the report and novelty audit identify
close classical antecedents.

## Files

- report.pdf: complete mathematical report.
- report.tex and sections/: all LaTeX sources.
- figures/: standalone PDF and PNG research figure.
- code/check_sharpness.py: exact integer checks of the packet polynomials.
- code/check_node_counts.py: exact rational checks of the simplex examples.
- code/worked_example.py: exact finite bound, high-precision illustration,
  two-node compression example, and figure generation.
- results/: recorded verification outputs and build information.
- formalization_plan.md: proposed Lean proof decomposition and status.
- novelty_audit.md: repository overlap and primary-literature comparison.
- sources.json: immutable repository references and external sources.
- audit/: theorem/heading index and pinned Git source manifest.
- requirements.txt: versions used for the numerical illustration.
- SHA256SUMS: hashes of the delivered contents, excluding this manifest.

## Reproduce

The two algebra checkers need only Python's standard library:

    python3 code/check_sharpness.py
    python3 code/check_node_counts.py

The illustration uses Python 3 with mpmath, NumPy and Matplotlib:

    python3 -m pip install -r requirements.txt
    python3 code/worked_example.py

To compile the paper, from this directory with a normal TeX Live installation:

    latexmk -pdf -interaction=nonstopmode -halt-on-error report.tex

The already supplied figures are sufficient for rebuilding the PDF, so the
Python numerical dependencies are not required just to compile the report.
No network access is required for the checkers or for a TeX installation
that already has the listed packages.

## Verification limits

The analytic proofs are human-readable proofs in the report. The finite
checks verify their stated algebraic subclaims; the high-precision integrals
are numerical illustrations and are not interval certificates. The package
does not claim a complete Lean formalization or a new kernel build of the
large GRH project.

The source snapshot inspected was ProveIt commit
fc45ff3bda61ac55a2d6a098ad09df4d4d4d3d46.
No changes were pushed to the repository.
