# Square lengths at finite support in the omnific integers

[Omnific integers and Hahn series](../README.md) · [Surreal numbers](../../README.md) · [PDF](square_lengths.pdf) · [LaTeX](square_lengths.tex) · [Checks](check_lengths.py)

A finite sum of monomials can need arbitrarily many squares, even allowing infinite series in a representation. This paper asks when passing to that larger ring changes the minimum. It builds on [Sums of squares of omnific integers](../omnific_squares/README.md) and [Polynomial towers](../omnific_towers/README.md).

## Questions from the squares paper

The numbers refer to the [questions in Section 9](../omnific_squares/omnific_squares.pdf#page=14).

| Question | What the paper establishes |
| --- | --- |
| 1. Several independent scales | The [proposed Motzkin example](square_lengths.pdf#page=6) needs exactly three squares. A [four-variable example](square_lengths.pdf#page=7) takes values at least one at all real points but is no sum of squares. |
| 2. Fermat sums | [Theorem 4 and Corollary 5](square_lengths.pdf#page=4) give length $n$ for $n$ rationally independent positive real exponents. |
| 3. Definability | Remains open. Unbounded lengths alone do not decide first-order definability. |
| 4. Small supports | The [finite-support ring](square_lengths.pdf#page=4) has infinite Pythagoras number. |
| 5. Minimal denominators | [Theorem 12](square_lengths.pdf#page=10) gives scale invariance even for arbitrary supports. [Corollary 13](square_lengths.pdf#page=11) gives a threshold for finite supports in terms of layer lengths. |
| 6. Other forms | [Two-square descent](square_lengths.pdf#page=5) bounds the root degree by two. [Page 4](square_lengths.pdf#page=4) treats integral positive definite forms by rotation, and [pages 8–9](square_lengths.pdf#page=8) handle several scales. |

For the bivariate question in Section 11, see [Power substitutions for nonnegative bivariate polynomials](../power-substitutions/README.md). Its [simultaneous approximation theorem](../power-substitutions/power_substitutions.pdf#page=12) isolates the remaining difficulty in restrictions to monomial curves. Even in degree six the first successful power can be arbitrarily large.

## Proof status and reproduction

These are written proofs. Passing from infinite summands to finite outer sums uses [Abramov’s polynomial presentation](https://github.com/gaearon/conway-refinement), also proved in Section 3 of [Paper I](../omnific_towers/omnific_towers.tex). No Lean proof of the new statements is included.

Run `python check_lengths.py` with SymPy installed. It checks the Motzkin identities, the half Newton triangle, the initial forms through degree substitution 12, conjugation on binomial factors through degree 100 and a polynomial reflection. These finite checks supplement the general arguments. Compile `square_lengths.tex` twice with pdfLaTeX and shell escape disabled.
