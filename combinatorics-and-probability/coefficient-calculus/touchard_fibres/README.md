# Fibres of the Touchard polynomials

Research paper dated 14 December 2026. The PDF and its single-file TeX source
include the statements, proofs, source comparison and bibliography.

## Contents

* touchard_fibres.pdf is the compiled paper.
* touchard_fibres.tex contains the complete source with inline bibliography.
* verify.py checks the finite computations with Python's standard library.
* results.txt records the expected output of the checker.

## Reproduce the computations

Use Python 3.9 or newer. Run `python3 verify.py` from the extracted directory.
The output should agree with results.txt. The checks use exact integer arithmetic.
They include independent complete-period counts and two separate evaluations
of the four large-index congruences. The analytic arguments are given in the
paper. The checks are not a formalization of the proofs.

## Build

Run `tectonic touchard_fibres.tex` with a current Tectonic installation, or
run XeLaTeX on the source twice with a full TeX Live installation including
Libertinus and unicode-math. No external graphics or BibTeX run are needed.
The distributed PDF was compiled with Tectonic.

## Reading guide

* Sections 1 to 5 give the four-occurrence theorem and exact histograms.
* Sections 6 and 7 describe the odd roots and divisibility densities.
* Sections 8 and 9 can be read after Section 2 for the odd-prime results.
* Section 10 gives inverse images to 128 bits and verification methods.

The sharp bounds on the interpolation space are upper bounds for ordinary
indices. The paper leaves open whether any ordinary index beyond 2 is a zero
of the complementary Bell sequence. The count in Theorem 9.3 uses the base
period hypothesis stated there.
