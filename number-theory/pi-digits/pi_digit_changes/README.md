# Digit changes and prediction in the expansions of pi

The PDF is the paper. The single TeX source includes all references and has no external figures. The manuscript gives a quantitative weakening of normality. It does not establish limiting digit frequencies.

## Build

Use a standard TeX Live installation with the recommended and extra LaTeX packages and Latin Modern. Run the following command three times, or use latexmk.

    pdflatex -halt-on-error -interaction=nonstopmode pi_digit_changes.tex

## Reproduce the finite checks

Use Python 3.10 or later with assertions enabled. No external Python packages are required.

    python3 check.py

The expected output is in checks.txt. The script checks finite instances of the ordered-basis lemma, the scaled row expansion, elementary parameter inequalities, a BBP error estimate via independent Machin bounds, and the subset Fourier identity. It is not a proof checker for the article.

## Reading guide

- Sections 1 and 2 state the bounds on the digits and derive them from a quantitative exceptional-set theorem.
- Sections 3 to 5 prove that theorem. Lemmas 3.3 and 3.4 give the geometric changes to the interpolation argument.
- Sections 6 and 7 discuss uniform distributions under sampling, then relate the exact shifts to the BBP recurrence.
- Section 8 shows how the same scale bounds can coexist with binary bias and discusses the scope of Schanuel's theorem.

The references link to the original papers and the ProveIt catalog. The SHA256SUMS file covers the TeX source, the compiled PDF, this README, the verification script and its transcript.

