# The complexity of ordinal arithmetic below epsilon zero

The paper studies ordinary addition, multiplication and exponentiation on
fully expanded hereditary Cantor normal forms with binary coefficients.
The main complexity table counts one symbol per bracket and binary digit.
Section 11 discusses other representations and cost models.

## Files

- cnf_complexity.pdf is the compiled paper.
- cnf_complexity.tex is the self-contained LaTeX source, including references.
- cnf.py implements the formulas and size and access queries.
- counts.py enumerates code lengths, checks the rational bounds on the
  counting constant and calculates the product maxima.
- check.py tests the arithmetic, codec, queries and counting routines.

## Rebuild

Use a current TeX Live installation with Latin Modern, AMS packages,
mathtools, geometry, microtype, booktabs, tabularx, enumitem, xcolor,
fancyhdr, titlesec, listings, hyperref and bookmark. No shell escape,
external figures or BibTeX are needed. In the extracted directory run

    pdflatex -halt-on-error cnf_complexity.tex
    pdflatex -halt-on-error cnf_complexity.tex

## Reproduce the checks

Use Python 3.10 or later, with assertions enabled and no third-party packages.

    python3 check.py
    python3 counts.py

The sign certificate uses exact rational arithmetic. Decimal arithmetic
only selects candidate bracket endpoints and prints approximations.

## Example

    from cnf import *
    x = add(OMEGA, ONE)
    y = nat(7)
    print(encode(mul(x, y)))
    print(power_size(x, y))             # 57
    print(power_term_at(x, y, 0))       # (nat(7), 1)
    print(power_symbol_at(x, y, 0))     # [

Terms and symbols are indexed from zero. The empty tuple represents zero.
The code uses Python tuples and arbitrary-precision integers. It illustrates
the formulas and is not a simulation of the multitape model. Python recursion
limits apply to deep trees. Use validated CNFs as inputs to arithmetic.
The full power can be exponentially long. For infinite bases, power_size
predicts its length without expanding all blocks. For a finite base the
fallback computes the actual integer power. The two indexed query functions
require an infinite base.
