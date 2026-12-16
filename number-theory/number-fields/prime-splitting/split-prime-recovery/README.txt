Recovering a Galois field from sparse split-prime sums
Research note prepared for Vladimir Reshetnikov, 28 November 2026

Read split-prime-recovery.pdf. Its eight pages contain the definitions,
theorems, proofs, source links, and the scope of the verification.
split-prime-recovery.tex is the complete editable source. On a standard
TeX Live installation with Latin Modern and AMS packages, rebuild with

    pdflatex -interaction=nonstopmode -halt-on-error split-prime-recovery.tex
    pdflatex -interaction=nonstopmode -halt-on-error split-prime-recovery.tex

Two independent Python 3 scripts require only the standard library.

    python3 checks.py
    python3 prime_example.py

checks.py verifies finite identities with fractions.Fraction. It tests exact
annihilation of competing geometric sequences, the square-prime correction
in three groups, and inversion of the central order and complex signature.

prime_example.py evaluates finite split-prime sums for Q(i) and Q(sqrt(-3))
at five radii from 32 through 64. It compares quadratures on two complex
contours. These values illustrate the definition at small radii.
checks-output.txt and prime-example-output.txt record sample runs.
Rounding in the last column can vary with the math library.

The source references and classical inputs appear in the PDF. The new
reconstruction and separation theorems have a mathematical proof in the
manuscript. The code is a set of checks on examples and identities.
