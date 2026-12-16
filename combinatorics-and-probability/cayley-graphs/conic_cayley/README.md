# Conic rigidity at the first connected spectral threshold

Research package, 2026-12-05.

- `paper.tex`: self-contained LaTeX manuscript, including complete proofs of the connected minimum, equality classification, labelled count, and all-rank ternary extension.
- `paper.pdf`: compiled eight-page manuscript.
- `verify.py`: dependency-free exact arithmetic checks (Python 3.9+). It checks the explicit conic Fourier sums at 15 primes from 3 through 107, random invertible coordinate transports, the exhaustive small-support census at p=3, and ternary simplices in ranks 2–8.
- `verification.txt`: output of the executed checks.
- `conic_checks.csv`: computed summaries. The labelled count column is evaluation of the proved formula, not exhaustive enumeration except where the text explicitly identifies the p=3 census.
- `SHA256SUMS`: checksums for all the above files.

## Reproduce

```sh
python3 verify.py
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
pdflatex -interaction=nonstopmode -halt-on-error paper.tex
sha256sum -c SHA256SUMS  # use on the delivered files before recompiling PDF
```

The seed for coordinate transports is fixed. The proof is mathematical and unconditional; the script corroborates finite cases, not the general proof. No formal proof-assistant checking or worldwide priority claim is made.

## Repository context

The explicit open question is in `grh/Article/sections/grw.tex`, lines 2552–2563 at revision `6bc010c747fc54a4b5b7ea2ff9228e812ca3654b`, blob `cfcd1ffe7c33f8ad87327ff8f69327fde4f07f5e`:
https://github.com/VladimirReshetnikov/RH/blob/6bc010c747fc54a4b5b7ea2ff9228e812ca3654b/grh/Article/sections/grw.tex#L2552-L2563

The package makes no changes to the GitHub repository. Literature references and further research questions are included in the paper.
