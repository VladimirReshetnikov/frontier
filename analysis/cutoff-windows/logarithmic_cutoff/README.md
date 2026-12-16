# Sharp logarithmic cutoff windows

Research note for ProveIt, 28 November 2026.

## Files

- `logarithmic_cutoff.tex`: full statement, proof, counterexample, arithmetic transfer, citations, and further questions.
- `logarithmic_cutoff.pdf`: compiled paper.
- `check_construction.py` and `check_results.txt`: exact finite arithmetic checks of constants and illustrative numerical sampling (not a formal proof).
- `lean_integration.md`: source anchors and a proposed formalization interface. No Lean code is claimed to compile.

Rebuild with `pdflatex -interaction=nonstopmode -halt-on-error logarithmic_cutoff.tex` twice. Run `python3 check_construction.py` to reproduce the checks.

The main mathematical result is unconditional. It replaces the general source's polynomial-size window with a logarithmic window under the same local-germ hypotheses and proves that logarithmic order is necessary. It does not assert a new zero-free region or a new best fixed-modulus prime bound. Priority in the literature is not established; this is a candidate research contribution. No repository changes were made, and no Lean build or kernel replay was performed.
