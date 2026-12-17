# Power substitutions for nonnegative bivariate polynomials

[Omnific integers](../README.md) · [PDF](power_substitutions.pdf) · [LaTeX](power_substitutions.tex) · [Finite checks](check_powers.py)

If a real polynomial is nonnegative for positive inputs, does replacing both variables by their $d$th powers make it a sum of real polynomial squares for some $d$? This study continues the [question about finite supports](../square-lengths/square_lengths.pdf#page=12). The general bivariate problem remains unresolved here.

## Reading guide

- [Theorems 1 and 2](power_substitutions.pdf) separate existence for an individual polynomial from a bound uniform in its degree. An edge is exceptional when the terms on that edge alone vanish together as a sum at a positive point.
- [The width criterion](power_substitutions.pdf#page=3) permits some nonparallel exceptional edges. Pages 4–7 explain how to approximate Gram matrices by rational powers while respecting every coefficient equation. Interior zeros are allowed.
- [Theorem 5](power_substitutions.pdf#page=9) covers **every polynomial of degree at most two in each variable**. At most four squares suffice. This includes the Motzkin example after taking square roots of its variables.
- [The sextic family](power_substitutions.pdf#page=11) defeats every prescribed finite list of powers, even for strictly positive integer polynomials. Each individual member admits a certificate with at most eight squares.
- [The last page](power_substitutions.pdf#page=12) explains the consequence for omnific integers and why an infinitesimal counterexample over a larger real closed field does not settle the real case.

## Verification

Run `python check_powers.py` with SymPy to enumerate the polygons in the small-degree proof, verify the square completions and rectangle identities, and check examples of Gram corrections and rescaling. These checks supplement the written arguments. The proofs use Marshall’s strip theorem and univariate polynomial matrix factorization. There is no formal verification or claim of a general decision procedure.

Compile `power_substitutions.tex` twice with pdfLaTeX and shell escape disabled.
