# Fast box sums on grids of arbitrary shape

The 22-page manuscript proves a circuit-size bound for all Cartesian products
of interval lists. The main statement is Theorem 1.1. The only external
asymptotic circuit input is the batched Fourier theorem stated in Section 2.
The proof of the interval bound ends in Section 8. Sections 9–11 extend the
result to arbitrary tree transitions, quasiseparable matrices and convolutions.

## Files

- box_circuits.pdf is the compiled paper.
- box_circuits.tex is the self-contained LaTeX source, with TikZ figures
  and an embedded bibliography.
- check_fourier.py verifies the small Fourier construction.
- check_paths.py checks the tree reduction, including the matching decomposition.
- check_layers.py constructs and evaluates the elementary layers for the
  row-sparse factorization. It imports functions from check_paths.py.
- checks.txt records the expected output from these three scripts.

## Rebuild

With a standard TeX Live installation including latexmk, pdfLaTeX and TikZ,
run the following command in the extracted directory.

    latexmk -pdf -interaction=nonstopmode -halt-on-error box_circuits.tex

Three passes of pdflatex also suffice. No bibliography program, network
access, or shell escape is needed.

## Reproduce the checks

Use Python 3.10 or later without optimization flags. No third-party packages
are required. Keep the three scripts in the same directory.

    python3 check_fourier.py
    python3 check_paths.py
    python3 check_layers.py

The finite checks are illustrative and deterministic. They do not verify
the imported Fourier theorem or the asymptotic proof. No fast general
Fourier implementation is bundled. The paper measures the size of
nonuniform linear circuits, with no guarantee for numerical stability
or bit running time.
