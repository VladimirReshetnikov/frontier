# The second term in the Hankel positivity threshold for Dirichlet theta kernels

Open **hankel_threshold.pdf** for the theorems and proofs. Its TeX source is self-contained. It compiles with two runs of `pdflatex hankel_threshold.tex` in this directory, using standard LaTeX packages and Latin Modern.

Run `python3 check_conductor53.py` with Python 3 and mpmath 1.3.0 or later, with assertions enabled. The script encloses the rightmost sign change, the coefficients and the linear bounds, then checks the first negative Hankel degree at five shifts using outward-rounded interval arithmetic. The recorded output is in **certificate-output.txt**. The finite computation and the asymptotic proof are independent.

The prior leading-order result appears in the ProveIt manuscript *Hearing the sign of a Dirichlet theta function*. The bibliography gives commit-pinned links to that manuscript and the source article. The new results are the second-order asymptotic, bounds at linear order, and a lower bound on negative inertia inside the shrinking transition region. The paper also gives the general signed-kernel theorem and finite arithmetic certificates.
