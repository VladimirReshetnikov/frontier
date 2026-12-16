OPTIMAL NOISY RECOVERY FROM PAIRINGS, TENSORS AND POLYNOMIALS

See README.md for assumptions, navigation and scope. The proof uses
the polynomial partition-rank theorem of Milicevic and Janzer for
general tensors and polynomials. Alternating pairings also have a
direct rank-count proof and certified numerical examples in Section 8.

paper.tex and paper.pdf    Complete paper with figure and references
code/ and evidence/        General arithmetic checks and source inventory
pairings/                  Pairing checks, graph certificates and figure
SHA256SUMS.txt             Package checksums, excluding this file

REPRODUCE
Requires Python 3 standard library and a working TeX Live installation.
From this directory:

  python3 code/verify_tensor_exact.py
  python3 code/verify_polynomial_and_alternating.py
  python3 code/verify_likelihood_bounds.py
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error paper.tex
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error paper.tex
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error paper.tex

Three LaTeX passes settle the table of contents and cross-references from
a clean build; alternatively use latexmk -pdf paper.tex.

See pairings/README.md for graph certificates and figure regeneration.
The scripts print their exact results and write JSON beside the scripts.
The delivered reference outputs are under evidence/. The polynomial script
imports field arithmetic from verify_tensor_exact.py, so keep these files
together. All arithmetic in the recorded finite validations is exact;
deterministically sampled directions are distinguished from exhaustive
checks. The tests do not establish asymptotic bounds or validate the entire
external inverse theorem.

SOURCE REVISION
VladimirReshetnikov/ProveIt
c47209b280d82973a0d818d093198b9e1a46f6fc

The incoming comparison covers all 63 ZIP files at this revision, examining
their TeX/Markdown contents. It is a search and targeted reading, not a
complete line-by-line review of the 1140-page merged article.
