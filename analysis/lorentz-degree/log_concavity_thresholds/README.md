# The logarithmic cost of log-concavity

Read **threshold.pdf** for the full proof. The main source is **threshold.tex**, with included files **geometry.tex**, **tails.tex**, **higher.tex** and **pf.tex**. Keep the source files and the figure in the same directory.

## Mathematical scope

The logarithmic smoothing threshold, its bounded transition, the geometric range of powers for the explicit quartic, and the fixed-order Pólya frequency thresholds are the contributions of this report. The paper credits the earlier positive-coefficient results and the pinned ProveIt source. The proof is unconditional and human-readable. The exact finite checks use ordinary Python. There is no Lean formalization in the archive.

## Build the paper

With a standard TeX Live installation, from this directory run

    latexmk -pdf threshold.tex

The finished figure is included. Regenerating it requires Python and Matplotlib.

    python3 plot_shape.py

## Run the exact checks

Use Python 3.11 or later. The following programs need only the standard library. They can be run in any order from this directory.

    python3 check.py | diff - positivity_results.txt
    python3 check_shape.py | diff - shape_results.txt
    python3 check_minors.py | diff - minor_results.txt
    python3 check_hierarchy.py | diff - hierarchy_results.txt

check.py works in the integers and in the quadratic ring Z[√2]. check_shape.py tests positivity and strict log-concavity and cross-checks against direct expansion. check_minors.py evaluates consecutive order-three determinants at integer exponents near the predicted transition. check_hierarchy.py tests strict positivity of consecutive minors through orders one to four and compares its determinant calculation with permutation expansion on small examples. Decimal logarithms used in prediction columns have no role in sign decisions.
