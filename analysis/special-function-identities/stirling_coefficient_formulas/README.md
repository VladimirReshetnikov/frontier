# Stirling coefficients by extraction, inversion and recurrence

[Gamma asymptotics and sinc integrals](../README.md) · [PDF](stirling_coefficient_formulas.pdf) · [LaTeX](stirling_coefficient_formulas.tex) · [Exact checks](check_coefficients.py)

For the asymptotic expansion of the gamma function, Sections 1–2 derive two elementary coefficient formulas and their partition sums. Sections 3–7 give the Bernoulli recurrence, odd partitions, associated Stirling numbers, the inverse-series convolution and the determinant. Section 8 converts the triple sum both ways. Section 9 uses the odd part of the inverse to reduce the degree of extraction from 2n to n.

Run `python check_coefficients.py` to compare five formulas for indices 0 through 16 over the rationals. Compile `stirling_coefficient_formulas.tex` twice with pdfLaTeX.

[Source dates](../../../REGISTRY.md) · [Absolute sinc integrals](../sinc_integrals/README.md)
