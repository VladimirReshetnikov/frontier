# Universal cutoff law for simultaneous prime products

Research note, 2026-11-29.

- `paper.tex`, `paper.pdf`: self-contained mathematical argument for the finite-group results, with arithmetic transfer through the repository's stated Dirichlet-GRH quotient theorem.
- `verify.py`: deterministic finite-state verification and numerical experiments (Python 3 + NumPy).
- `experiments.csv`: calculated total variation, predicted Gaussian profile, de-Poissonization error, and chi-square distance.
- `verification.txt`: output of the verification run.
- `SHA256SUMS`: checksums for the five files above.

Build the PDF: `pdflatex -halt-on-error paper.tex` twice. Run checks: `python verify.py` (NumPy required). The test script independently enumerates small labelled allocations with integer counts and compares the Fourier expressions numerically, then uses histogram DP at larger sizes.

The repository's `prd.tex` blob a4ff48dfa321b88dc17d6d368d81551db83352b5 identifies the exact source and open question. The new finite-group proof is unconditional; its number-theoretic applications use Dirichlet GRH and the stated quotient theorem. They resolve the balanced logarithmic critical regime of the repository's many-product question, not the unrestricted dense or unbalanced problem. The proof is not Lean-checked; targeted prior-art search does not establish exhaustive novelty. No modifications were made to GitHub.
