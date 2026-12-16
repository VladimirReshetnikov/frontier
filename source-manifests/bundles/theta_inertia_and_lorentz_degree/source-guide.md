# Central derivatives, theta signs, and a companion theorem on positive polynomials

## Main paper

Open **theta/theta_inertia.pdf** for the sharp threshold and the full limiting count of negative eigenvalues. Theorem 1 applies to every fixed primitive quadratic Dirichlet character. Theorem 2 covers analytic signed kernels with a double-exponential tail. The recovery results use the full limiting count as the matrix growth rate varies. The last sections give the conductor-53 and conductor-197 examples, an infinite arithmetic family, and further questions.

- **theta/theta_inertia.tex** is the complete paper source.
- **theta/conductor_53.pdf** is its vector figure. The figure plots the analytical limiting curve.
- **theta/verify_conductor_53.py** certifies the unique positive logarithmic crossing, the critical coefficient, and positivity of every even central derivative.
- **theta/verify_conductor_197.py** certifies both positive logarithmic crossings and proves every forward difference of every shift of the ordinary even central derivatives is positive.
- **theta/verify_six_by_six.py** certifies the negative quadratic form of an explicitly specified 6-by-6 derivative matrix.
- **theta/plot_conductor_53.py** regenerates the figure with NumPy and Matplotlib.

## Companion paper

**lorentz/lorentz.pdf** and **lorentz/lorentz.tex** give the exact eventual Lorentz degree of the repository's scaled Chebyshev polynomials. The paper also determines the limiting distribution of the bounded rounding error and proves a two-parameter limiting theorem.

- **lorentz/check_boundary.py** verifies the exceptional Bernstein coefficient and its separation from the other fixed indices.
- **lorentz/finite_degrees.py** independently checks the degrees in the finite table using integer arithmetic.

## Reproduction

In the theta directory, run the following with Python 3 and a standard LaTeX installation.

    python3 verify_conductor_53.py
    python3 verify_conductor_197.py
    python3 verify_six_by_six.py
    pdflatex theta_inertia.tex
    pdflatex theta_inertia.tex

The prebuilt vector figure is included. To regenerate it, run python3 plot_conductor_53.py first.

In the lorentz directory, run the following.

    python3 check_boundary.py
    python3 finite_degrees.py
    pdflatex lorentz.tex
    pdflatex lorentz.tex

All five verification programs use only the Python standard library. Run with assertions enabled, as in the commands above. The 6-by-6 integration certificate uses outward enclosures of correctly rounded decimal exponentials. The other four certificates use integer and rational arithmetic for their assertions. Both PDFs and all five checks were produced successfully. The general analytic statements have human-readable proofs. No Lean formalization is supplied.

## Sources and scope

Both papers use the ProveIt snapshot **1cc12846e422a552c874341eb0f718f426535be2**. The repository questions are in [the section on central derivatives](https://github.com/VladimirReshetnikov/ProveIt/blob/1cc12846e422a552c874341eb0f718f426535be2/Analysis/GeneralizedRiemannHypothesis/Article/sections/li.tex) and [the section on the Lorentz degree](https://github.com/VladimirReshetnikov/ProveIt/blob/1cc12846e422a552c874341eb0f718f426535be2/Analysis/GeneralizedRiemannHypothesis/Article/sections/zfg.tex). The article identifies the labels **li:q:central** and **zfg:sec:open**. Both proofs are independent of any statement about the locations of zeros of L-functions.

A targeted prior-work check covered the source sections, related papers cited in the manuscripts, and keyword searches of the TeX and Markdown in the 54 then-pending archives in the project's docs/incoming directory. The pending paper *The bounded cost of making all coefficients positive* addresses powers of a fixed quadratic factor. The companion here addresses the varying scaled Chebyshev family specified in zfg.tex. The exact assertions in this archive were not located in that search. Historical priority and independent peer review remain open.
