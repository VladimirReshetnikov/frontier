# Exact Fabius values and their q-analogs

A self-contained research manuscript with exact examples and arithmetic checks.

## Reading guide

- Sections 2 and 3 derive single-value and whole-grid formulas. Section 2.4 treats the signed extension beyond the unit interval.
- Sections 4 through 6 develop the inversion polynomials, scalar normalization, evaluations at roots of unity, Gaussian factorial congruences and cyclic actions.
- Section 7 gives the single-polynomial sample at q^(2m)/2, the sharp threshold 2/3 and the error above it.
- Section 8 separates the proven cases of the raw cyclotomic conjecture from the remaining cases.
- Sections 9 through 11 deal with the atomic functions, digit recovery and two-adic distances.
- Section 12 compares related work and lists open questions.

## Build

The TeX source includes all references and draws the graph with TikZ.
With Tectonic run

    tectonic fabius_exact.tex

A full TeX installation with the Palatino and AMS packages and TikZ can also compile the source. Use multiple passes for cross-references and the contents page.

## Run the checks

Use Python 3.10 or newer with assertions enabled. No third-party modules are required.

    python verify.py
    python residual.py --verify

The first command tests the exact identities over rational numbers and prints examples. Its output is included in verify.txt. The second verifies all 511 rows of residual.csv, testing 196351 positive residual degrees over finite fields. The mathematical reduction that justifies these tests is given in Section 8. The programs are independent of the manuscript build.

Regenerate the certificate in a separate file with

    python residual.py 512 > regenerated.csv

## Evaluate a dyadic argument

For example, the following command evaluates F(3/8) on the increasing branch and prints 73/288.

    python verify.py 3 3

The command arguments are n and m for F(m/2^n). The implementation uses the CDF convention outside the unit interval. See check_midpoints for the signed extension. Inside Python, dyadic(n,m) returns one exact value, grid(n) returns the complete level, and approx(x,n) returns a rational approximation and a rigorous error for a Fraction input in the unit interval. For rational q use q_sample(Fraction(p,d),m). This represents the exact geometric sample for q at most 2/3 and the upper expression of Section 7 for larger q.

The manuscript gives conventional proofs. Computational checks are finite. The general raw cyclotomic conjecture remains open in the paper.
