# An explicit improvement of the universal tetrahedral enclosure bound

Research note, 10 December 2026.

The paper establishes the explicit interval

    9/2 <= v_* <= 90000/10097 = 8.913538674853918...

improving the upper bound 9 in the supplied reports. A simpler parameter
certificate yields 6750/757. It also proves the stronger conditional bound
27/(2*cuberoot(54)-3) for bodies whose opposite parallel enclosure is also
minimal, including all centrally symmetric bodies.

The result does not establish the conjectured sharp constant 9/2. A targeted
literature check was performed, not an exhaustive priority search; independent
mathematical review is recommended before publication.

## Contents

- `tetrahedral_improvement.tex` — standalone LaTeX paper, including bibliography.
- `tetrahedral_improvement.pdf` — compiled PDF.
- `verify.py` — exact rational arithmetic and finite geometric checks, Python 3 standard library only.
- `verification.txt` — recorded successful verification output.

The continuous geometric implications are established by the analytic proofs
in the paper; the script checks the numerical certificates, finite facet
geometry, and all 1728 reduced-incidence determinant triples. It is not a
formal proof assistant and does not check the entire argument.

## Build and verify

From this directory with a standard TeX Live or MiKTeX installation:

    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_improvement.tex
    pdflatex -interaction=nonstopmode -halt-on-error tetrahedral_improvement.tex
    python3 verify.py

No external graphics or bibliography database are required.
