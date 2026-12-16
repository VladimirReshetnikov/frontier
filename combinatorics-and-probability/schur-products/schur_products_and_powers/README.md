# Rank and minimum distance of random Schur products and powers

The complete research manuscript is in paper.pdf. The entry point for the LaTeX source is paper.tex. Keep codes.tex, distance.tex, powers.tex, endmatter.tex and the figures directory beside it.

## Results in the paper

- Theorem 2.1 compares the entire span-rank process for rank-one matrices and its prescribed-overlap extension with the dense process, with exponentially small error in the larger factor dimension.
- Theorem 3.1 transfers rank distributions to uniform code pairs of specified dimensions. Corollary 3.2 gives the Poisson and Gaussian coordinate-loss regimes.
- Theorem 4.1 gives the fixed-rate minimum-distance law for products and squares. Corollary 4.4 identifies the geometric type of the minimizers away from the transition.
- Theorem 5.1 gives the minimum-distance law for every fixed Schur power over every finite field. The same section treats products of several independent codes and random puncturings of affine and projective Reed–Muller codes.

## Rebuild

Run the following twice from this directory with a standard TeX Live installation.

    pdflatex -halt-on-error paper.tex

The vector figure is included. To regenerate it, run the following with Python, Matplotlib and NumPy.

    python3 figures/plot_distance.py

## Finite checks

Both verification programs use only the Python standard library. Run them without Python optimization flags to enable all assertions.

    python3 checks.py
    python3 extension_field.py

The combined output is recorded in checks.txt. The scripts check small exact distributions and arithmetic examples. The manuscript contains the general proofs.

## Research status

The arguments build on the adapted quadratic evaluations and polar-rank estimates in ProveIt's file Analysis/GeneralizedRiemannHypothesis/Article/sections/cmp.tex at revision cba59855fd810837367c863d7a37f4d7ea48fd04. They require no analytic number theory hypothesis.

The bibliography identifies the external mathematical inputs. A targeted comparison located the published questions and the related work on random squares, low-bias puncturing and Reed–Muller minimum weights. Priority remains provisional. The proofs are human-readable mathematical arguments, with finite computational checks and no Lean formalization.

