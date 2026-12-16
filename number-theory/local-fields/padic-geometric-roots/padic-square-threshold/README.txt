The first prime-square jump at the closed p-adic boundary
=======================================================
report.tex and report.pdf give the unconditional proof, the two pure-support
spectra at the square, and the exact maximum one term after the square.
There is no Lean formalization. The last section counts distinct roots
when multiplicities are allowed.

Run python3 verify.py using only the Python standard library. Exact integer
arithmetic checks the valuation inequality and compares the theoretical
bounds and pure multiplicity spectra with weighted Pascal elimination. Results are
recorded in replay-results.txt; they are checks, not substitutes for proof.
