# Subexponential SAT Counting by Cyclic-Core Compression

Research manuscript, 14 December 2026. The principal new result is a structural exact-counting bound with polynomial space, using the maximum cycle rank of an incidence-graph component after bridge deletion. A precision audit of the October 25 OpenAI quantitative contraction proof and a digit-polynomial/CRT lifting theorem allow arbitrary integer weights to be handled without putting their bit length into the exponential parameter.

## Files

- `paper.tex`: complete LaTeX source (single file, embedded bibliography).
- `paper.pdf`: compiled 18-page manuscript.
- `verify.py`: exact finite reference checks. The modular contraction oracle is brute force, not the fast source contractor. The CNF tests use direct equality factors, not an implementation of the full bounded-degree tree expansion.
- `verification.json` / `verification_optimized.json`: actual check outputs, identical in normal and optimized Python.
- `provenance.json`: source paths and blob identifiers retrieved from GitHub.
- `SHA256SUMS.txt`: file checksums.

## Reproduce

From this directory, using Python 3.10+ and a standard TeX Live installation:

```sh
python3 verify.py > new-results.json
python3 -O verify.py > new-results-optimized.json
cmp verification.json new-results.json
cmp new-results.json new-results-optimized.json
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
sha256sum -c SHA256SUMS.txt  # use on the original archive, before rebuilding files
```

The source theorem (and the particular quantitative proof used to relax its hypotheses) is imported; neither a complete fast implementation nor a Lean proof is supplied. The result improves structural parameter dependence, not the unrestricted worst-case exponent for fixed-width SAT. No practical crossover or measured end-to-end improvement is claimed. No GitHub repository files were modified.
