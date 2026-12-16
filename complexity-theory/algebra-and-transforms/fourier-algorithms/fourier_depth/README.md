# Fourier circuits over arbitrary fields at logarithmic depth

The paper is a 36-page research manuscript dated 14 December 2026.

## Reading guide

- Theorems 1.1 and 1.2 give the transform, multiplication and box bounds.
- Sections 3 through 8 prove the quantitative binary transform estimate.
- Sections 9 through 11 transfer it to polynomial multiplication and general Fourier transforms.
- Section 12 proves the sparse and interval upper bounds.
- Sections 13 and 14 contain the rank-distance lower bound and a family of cubic expander matrices.
- Section 15 describes the finite checks and open problems.

The upper constructions are nonuniform. The general lower-bound input is attributed in the paper. The paper contains no claim of formal verification. Earlier results and their sources are identified in the embedded bibliography.

## Build the PDF

Use a standard TeX Live installation with pdfLaTeX, Latin Modern, TikZ and latexmk. Run the following in the extracted directory.

    latexmk -pdf -interaction=nonstopmode -halt-on-error fourier_depth.tex

Three passes of pdflatex also suffice. No external images, bibliography processor, network access or shell escape are required.

## Run the checks

Use Python 3.10 or later with assertions enabled. Keep all files together. No third-party packages are needed. The expected output is in checks.txt.

    python3 check_arms.py
    python3 check_clocks.py
    python3 check_cubic.py
    python3 check_repair.py
    python3 check_route.py
    python3 check_sparse.py

The routing test imports check_arms.py. The other programs work independently. All use exact arithmetic. The checks are small examples of the individual identities and constructions. They do not generate the full recursive circuits or verify asymptotic bounds.
