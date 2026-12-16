# Uniform asymptotics for Lerch collisions

This is the standalone sequel to *Collisions of Lerch zeros and the Szegő curve*.
It can be read and compiled without the earlier manuscript or any network access.

- `lerch_spectrum.pdf` is the typeset paper.
- `lerch_spectrum.tex` contains the complete source, linked bibliography and TikZ plot.
- `verify.py` contains independent numerical and symbolic checks.
- `checks.txt` records a complete successful run.

## Compiling

Use a full TeX Live installation with pdfLaTeX, Latin Modern, TikZ and the standard LaTeX packages listed in the preamble. Run the command below three times to resolve the cross-references.

```sh
pdflatex -halt-on-error -interaction=nonstopmode lerch_spectrum.tex
```

## Checking

The recorded run used Python 3.12.16, mpmath 1.3.0 and SymPy 1.14.0. With the dependencies installed, run the following in the extracted directory. Keep assertions enabled.

```sh
python3 verify.py
```

The tests use direct partial theta sums, the original Lerch series or its reciprocal, Taylor division for the middle labels, finite differences and exact discriminants, and Gauss–Legendre quadrature in the Lambert parametrization. The higher-order examples use the construction with r = 1 and deliberately include some labels outside the asymptotic cutoffs. The labels in the right-hand tests are specified by m = k - n. A line beginning with “cubic errors”, “four-pole iteration errors” or “quadratic errors” gives the absolute errors in the shift and then the logarithmic radius. In the quadratic case the shift can equally be measured in p = a - 1.

The calculations use high precision for comparison. They do not certify interval enclosures or prove the asymptotic claims. The proofs, assumptions and unresolved questions appear in the paper.

