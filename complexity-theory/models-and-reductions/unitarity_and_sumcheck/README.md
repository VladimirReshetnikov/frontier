# Can unitarity derandomize sum-check?

Research note, December 5, 2026.

## Contents

- `unitarity_and_sumcheck.pdf` is the typeset paper.
- `unitarity_and_sumcheck.tex` is its standalone LaTeX source, including the bibliography and links to the primary sources.
- `quoted_passage.txt` reproduces the supplied passage with plain-text math and line breaks.
- `checks.py` contains exact, independent finite checks for the circuit, polynomial, and rank examples.
- `check_results.txt` records the output of the checks.
- `SHA256SUMS` gives SHA-256 digests for the other files.

## Reproduce the calculations

Run these commands in the extracted directory with Python 3.8 or newer.

```sh
python3 checks.py
python3 checks.py | diff - check_results.txt
```

The script uses only the Python standard library. Its small state-vector simulations store integer amplitudes with an explicit common scale. The transcript checks interpolate from Boolean tables independently of the algebraic formulas in the paper. The program also verifies the adjoint-and-copy identity on every gate string of length at most four in a specified four-gate alphabet. Finite examples supplement the general proofs.

## Typeset the paper

On an ordinary TeX installation, use either command.

```sh
latexmk -pdf unitarity_and_sumcheck.tex
```

```sh
tectonic unitarity_and_sumcheck.tex
```

The included PDF was built using Tectonic. A local installation with the standard LaTeX, AMS, geometry, booktabs, xcolor and hyperref packages can also use pdfLaTeX twice.

## Integrity

```sh
sha256sum -c SHA256SUMS
```
