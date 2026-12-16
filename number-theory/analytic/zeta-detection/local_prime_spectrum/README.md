# Local prime reconstruction of Dirichlet L-function zeros

Research note, 28 November 2026. Mathematical proof using Dirichlet GRH and standard analytic facts.

Contents:
- `local_prime_spectrum.tex` / `local_prime_spectrum.pdf`: complete manuscript with main theorem, proof, numerical illustration, and references.
- `SOURCE_MAP.md`: exact Git blob hashes, inspected declarations, dependency notes, and proposed Lean formalization decomposition.
- `demo.py`: runnable prime-only statistic demo (Python 3, NumPy, SciPy). No L-function evaluations or zero tables are used to compute it.
- `demo.csv`, `demo.txt`: recorded full grid values and console output, respectively.
- `SHA256SUMS`: checksums of these deliverables.

Rebuild the PDF from the LaTeX source with two runs of `pdflatex -interaction=nonstopmode -halt-on-error local_prime_spectrum.tex`.

Run `python demo.py` (requires NumPy and SciPy). The default sieve goes to 1,202,604. This is a floating-point illustration, not a certified computation and not the general asymptotic clustering algorithm. It reports local maxima at a deliberately small test scale. Exact reconstruction requires sufficiently large windows and adequate precision.

The novel aspect proposed is the specific local prime-only filtering and reconstruction package, not the classical ingredients; publication priority is not established. The formal extension and current ProveIt checkout have not been kernel-checked here. No repository files were changed.
