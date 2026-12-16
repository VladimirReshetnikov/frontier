# Distance and rank of random Schur powers

Open **schur_powers.pdf** for the paper. Theorem 1.1 gives the distance curve. Theorem 1.2 gives the critical distribution of all polynomial relations. Appendix A proves the second-order result for binary powers. Appendix B treats products with a fixed-dimensional factor.

## Rebuild

With a standard TeX Live installation, run the following commands from this directory. The complete vector figure is included.

    pdflatex -halt-on-error schur_powers.tex
    pdflatex -halt-on-error schur_powers.tex

The main file inputs binary_flats.tex and fixed_factor.tex. To regenerate the vector figure, run python3 plot_phase.py with matplotlib and NumPy installed.

## Reproduce the finite checks

The three scripts below require only Python 3.10 or later and its standard library. Run each normally so that assertions are active.

    python3 check.py
    python3 flat_checks.py
    python3 simulation.py

Compare their output with checks.txt, flat_checks.txt, and simulation.txt, respectively. The first two scripts use exact enumeration. The third uses seeded pseudorandom sampling, reports full deficiency histograms and Wilson intervals, and computes an exact upper bound arising from repeated or zero columns. The computational outputs test finite identities and illustrate convergence at selected sizes. The paper proves the limit claims.

## Provenance

The starting point is the relation-space comparison, quadratic application and higher-power question in Analysis/GeneralizedRiemannHypothesis/Article/sections/cmp.tex at ProveIt commit 261d0f2bc3ea4c75f58a8406dd3ab75f82cd89a6. The external questions are Problems 23 and 24 in Hugues Randriambololona's *Linear independence of rank 1 matrices and the dimension of ∗-products of codes*, arXiv:1501.05978. The bibliography gives the other mathematical inputs and related work.
