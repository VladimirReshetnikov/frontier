# Power substitutions for nonnegative bivariate polynomials

[Omnific integers](../README.md) · [PDF](power_substitutions.pdf) · [LaTeX](power_substitutions.tex) · [Finite checks](check_powers.py)

If a real polynomial is nonnegative for positive inputs, does replacing both variables by their $d$th powers make it a sum of real polynomial squares for some $d$? This study continues the [question about finite supports](../square-lengths/square_lengths.pdf#page=12). The general bivariate problem remains unresolved here.

## Reading guide

- [Theorems 1 and 2](power_substitutions.pdf) separate existence for an individual polynomial from a bound uniform in its degree. An edge is exceptional when the terms on that edge alone vanish together as a sum at a positive point.
- [The width criterion](power_substitutions.pdf#page=3) permits some nonparallel exceptional edges. Pages 4–7 explain how to approximate Gram matrices by rational powers while respecting every coefficient equation. Interior zeros are allowed.
- [Theorem 5](power_substitutions.pdf#page=9) covers **every polynomial of degree at most two in each variable**. At most four squares suffice. This includes the Motzkin example after taking square roots of its variables.
- [The sextic family](power_substitutions.pdf#page=11) defeats every prescribed finite list of powers, even for strictly positive integer polynomials. Each individual member admits a certificate with at most eight squares.
- **[Theorem 6, simultaneous approximation](power_substitutions.pdf#page=12)** gives the broadest geometric criterion. Remove square factors and check the curves $X^pY^q=c>0$ arising from positive edge roots. Keep only those where the entire remainder becomes a monomial. If their exponent vectors span at most one direction, a power works.
- [The four-edge example](power_substitutions.pdf#page=21) defeats both axial width tests and any prescribed finite list of powers. The [bounded dimension result](power_substitutions.pdf#page=22) and [two-curve normalization](power_substitutions.pdf#page=23) describe the unresolved compatibility problem.
- [The last page](power_substitutions.pdf#page=24) explains the consequence for omnific integers and why an infinitesimal counterexample over a larger real closed field does not settle the real case.

## Verification

Run `python check_powers.py` with SymPy to enumerate the polygons in the small-degree proof, verify the square completions and rectangle identities, and check examples of Gram corrections, rescaling, derivative interpolation and the four-edge family. These checks supplement the written arguments. The proofs use Marshall’s strip theorem and univariate polynomial matrix factorization. There is no formal verification or claim of a general decision procedure.

Compile `power_substitutions.tex` twice with pdfLaTeX and shell escape disabled.
