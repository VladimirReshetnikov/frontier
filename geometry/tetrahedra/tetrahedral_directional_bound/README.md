# Directional stability and an improved universal tetrahedral enclosure bound

Research note, 10 December 2026.

The paper proves the interval

    9/2 <= v_* <= 22500/2551 = 8.820070560564...

improving the supplied report's upper bound 90000/10097 = 8.913538674853....
The conjectural sharp constant 9/2 remains unresolved.

## Contents

- `tetrahedral_directional_bound.tex`: standalone LaTeX paper with bibliography.
- `tetrahedral_directional_bound.pdf`: compiled paper.
- `verify.py`: exact-arithmetic verification of the numerical certificate and elementary finite identities (Python 3 standard library only).
- `verification.txt`: recorded successful verification output.

## Build and verify

In a standard TeX Live or MiKTeX environment:

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_directional_bound.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_directional_bound.tex
    python3 verify.py

The continuous geometric implications are proved analytically in the paper. The script is not a formal proof assistant. A targeted literature check was performed, but neither exhaustive priority verification nor independent peer review was performed. The result is a proven improvement over the attached report subject to independent review of the mathematical argument.
