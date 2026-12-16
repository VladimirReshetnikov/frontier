The first prime-square jump at the closed p-adic boundary
=======================================================
report.tex and report.pdf give the unconditional proof, the pure-support
spectrum at the square, and the exact maximum one term after the square.
There is no Lean formalization. The brief correction on page 1 is to an
algebraic rewriting in the previous packet, not to any of its results.

Run python3 verify.py using only the Python standard library. Exact integer
arithmetic checks the valuation inequality and compares the theoretical
bounds and pure spectra with weighted Pascal elimination. Results are
recorded in replay-results.txt; they are checks, not substitutes for proof.
