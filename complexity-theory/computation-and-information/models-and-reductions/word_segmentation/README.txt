The state cost of word segmentation
Tight bounds for Kleene star and projection on two-way automata
15 December 2026

word_segmentation.pdf   Typeset manuscript
word_segmentation.tex   Standalone source with inline figures and references
verify.py               Finite checks using the Python standard library
checks.txt              Expected output of the checks

Build from the directory containing the TeX file with a standard TeX Live
installation including Latin Modern, TikZ, and the usual LaTeX packages.

    pdflatex -interaction=nonstopmode -halt-on-error word_segmentation.tex
    pdflatex -interaction=nonstopmode -halt-on-error word_segmentation.tex
    pdflatex -interaction=nonstopmode -halt-on-error word_segmentation.tex

No separate bibliography tool, external graphics, or network access is needed.

Run the reproducible finite tests using Python 3.9 or newer with assertions
enabled. No third-party packages are needed.

    python3 verify.py

Section 10 explains the coverage. These checks are separate from a formal
proof. For the exact assumptions about relation liveness, see Section 2.
Section 8 states which Boolean circuit resources are charged.
