OPTIMAL NOISY RECOVERY FROM TENSOR AND POLYNOMIAL EVALUATIONS
Research note prepared for Vladimir Reshetnikov, November 28, 2026

Read paper.pdf for the complete proof and source discussion.

RESULT
For tensors of every fixed order over a fixed finite field, random product
evaluations with fixed independent nonuniform additive noise attain the
optimal fixed-length sample count through a bounded additive remainder:

  D/C + sqrt(D*V/C^3)*Phi^(-1)(1-epsilon) - log_q(D)/(2*C) + O(1).

The same formula holds for all reduced polynomial functions of any fixed
degree, with a necessary additional aperiodicity assumption on the noise.
The tensor theorem allows arbitrary nonuniform noise, including periodic
noise. The polynomial obstruction is proved precisely in Section 7.

The converse applies to arbitrary adaptive field-valued fixed-length
queries. Achievability uses nonadaptive evaluations and maximum likelihood.
This is a statistical/existence theorem; no efficient decoder is claimed.
The field, degree/order, noise distribution, and target error are fixed.

DEPENDENCIES AND STATUS
The proof is unconditional and does not assume RH or GRH. Its external deep
input is the published Milicevic/Janzer polynomial partition-rank theorem.
The repository already proves the bilinear case and provides noiseless
polynomial bias-counting ideas. Those are credited explicitly. The new
result extends the noisy theorem to all fixed-order tensors and all
fixed-degree polynomial functions, including small characteristic.

A bounded source and literature comparison did not locate the same full
statement. Worldwide priority and field-wide breakthrough status remain
unestablished. This archive contains a human-readable proof and exact
finite checks, not a complete Lean proof.

FILES
paper.tex                 Complete LaTeX source, including bibliography.
paper.pdf                 Compiled and visually inspected report.
code/                     Three exact Python verification programs.
evidence/                 Recorded exact outputs, source inventory,
                          review notes, and scope of the comparison.
SHA256SUMS.txt            Checksums for all delivered files except itself.

REPRODUCE
Requires Python 3 standard library and a working TeX Live installation.
From this directory:

  python3 code/verify_tensor_exact.py
  python3 code/verify_polynomial_and_alternating.py
  python3 code/verify_likelihood_bounds.py
  pdflatex -interaction=nonstopmode -halt-on-error paper.tex
  pdflatex -interaction=nonstopmode -halt-on-error paper.tex
  pdflatex -interaction=nonstopmode -halt-on-error paper.tex

Three LaTeX passes settle the table of contents and cross-references from
a clean build; alternatively use latexmk -pdf paper.tex.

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
