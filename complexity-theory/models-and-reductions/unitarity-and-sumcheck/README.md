# Can unitarity derandomize sum-check?

Research note, 5 December 2026. The PDF and the self-contained LaTeX source present the same paper. References are linked in the PDF and included in the source.

## Contents

- unitarity-and-sumcheck.pdf — paper
- unitarity-and-sumcheck.tex — LaTeX source
- artifacts/check_sumcheck.py — exact path-pair sum and exhaustive four-round transcript check over the field of seven elements
- artifacts/check_sumcheck.txt — expected output
- artifacts/check_transfer_rank.py — reversible gate simulation, exact rational ranks, Walsh orthogonality and the dimension bound at error 1/6
- artifacts/transfer_rank_output.txt — expected output
- supplied-claim.txt — the technical text supplied for analysis, with line breaks normalized

## Rebuild

With a standard TeX Live installation, run the following in the extracted directory.

    latexmk -pdf unitarity-and-sumcheck.tex

Tectonic also supports this source.

    tectonic unitarity-and-sumcheck.tex

## Reproduce the calculations

Use Python 3.10 or newer, with its standard library. Run without the optimization flag so the assertions are executed.

    python3 artifacts/check_sumcheck.py
    python3 artifacts/check_transfer_rank.py

To compare against the captured outputs on a system with diff, run

    python3 artifacts/check_sumcheck.py | diff -u artifacts/check_sumcheck.txt -
    python3 artifacts/check_transfer_rank.py | diff -u artifacts/transfer_rank_output.txt -

The first calculation checks the displayed messages for the variable order a,b,c,d. The proof treats all orderings by symmetry. The second checks sizes up to five data bits. Its final column evaluates the proven lower-bound formula, rounded up, and does not compute the optimum approximate rank numerically.
