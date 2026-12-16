# Degree and discriminant from optimal zeta-zero filters

[Topic](../README.md) · [PDF](positive_filters.pdf) · [TeX](positive_filters_reconstructed.tex)

The paper estimates the least interval width supporting a probability measure whose Laplace transform vanishes with multiplicities at centered zeta zeros in a fixed ratio of heights. For number fields the slope and intercept of optimal dyadic width recover the degree and absolute discriminant.

## Editions and numerical check

[Original PDF](positive_filters.pdf) preserves the supplied manuscript of 28 November 2026. The [editable LaTeX reconstruction](positive_filters_reconstructed.tex) follows its eight sections, proofs and references. Page breaks differ. Compile twice with pdfLaTeX.

The source ZIP contained the PDF alone. Its text mentions a verification program. The library supplies an independent [exact arithmetic check](check_table.py) for Table 1. Run `python check_table.py` with Python 3.9 or newer in this folder. It reads the reconstructed table, checks the lower loads at all 200 breakpoints, verifies the tail estimate and bounds the cost by 0.236798230916. The check covers the numerical certificate in Section 6. The proof of the covering argument is in the paper.

## Files

- [`check_table.py`](check_table.py)
