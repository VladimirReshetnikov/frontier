# The bounded cost of making all coefficients positive

Read paper/positive-powers.pdf for the complete research note. The LaTeX source is paper/positive-powers.tex, together with its section files and the vector figure in the same directory.

## Main results

For the critical repeated-pair problem in ProveIt, the minimum binomial exponent has bounded excess over its limiting slope. The paper gives the second-order correction, an exact eventual ceiling law at every rational slope, and the limiting distribution at the remaining slopes. It also derives the asymptotic number of negative coefficients below the threshold. At the quartic parameter 4 sqrt(2) − 5, exactly two additional binomial factors suffice for all sufficiently large powers.

## Rebuild the PDF

With a standard TeX Live distribution, run the following commands from the archive root.

    cd paper
    latexmk -pdf positive-powers.tex

The figure is already included. Its source is checks/plot_example.py and requires Matplotlib.

## Reproduce the checks

The sign tests use Python 3.11 or later and the standard library. Run from the archive root.

    python3 checks/check_thresholds.py | diff - checks/examples.tsv
    python3 checks/check_quadratic.py | diff - checks/quadratic_examples.tsv
    python3 checks/quartic_constant.py

The checks folder explains the integer recurrence, its independent verification, and the exact arithmetic over Z[sqrt(2)]. The quadrature script reproduces the decimal value of the integral in Section 6. To recreate the vector figure, run python3 checks/plot_example.py paper/three-peaks.pdf.

## Provenance and scope

The source for the first-order theorem and the open remainder question is Article/sections/fil.tex under Analysis/GeneralizedRiemannHypothesis in VladimirReshetnikov/ProveIt, at commit 068faff42113a228ce24c04733308f6854e43511. The manuscript links to that version. The proof is unconditional and human-readable. Exact sign tests supplement the analytic proof. The eventual thresholds have no explicit starting index in this note.
