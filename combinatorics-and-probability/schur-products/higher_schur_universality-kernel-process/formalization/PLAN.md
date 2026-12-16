# Formalization map — not an implemented Lean proof

The archive contains no claimed machine-checked proof of the asymptotic theorem. This file identifies a faithful route; identifiers below are descriptive mathematical names, not asserted Mathlib declarations.

## Finite algebra

1. Define reduced polynomial functions on `(Fin n -> F_q)` using exponent vectors with individual entries below q and total degree at most d. Prove evaluation injectivity and the exponent-reduction rule.
2. Define the d-fold additive difference as a finite subset sum. Prove multilinearity by expansion of monomials and cancellation of terms missing an increment block.
3. Prove recovery of squarefree degree-d coefficients using directions on distinct coordinate axes. Bound the dimension and cardinality of the polarization kernel by the low-support monomial count.
4. Prove the coarse support bound by induction on variables and the univariate root bound.
5. Define multilinear partition rank. Bound the cardinality of tensors with a decomposition of at most R partition terms by counting the coefficient arrays of the factors. Combine with the polarization fibers.

## External analytic-combinatorial dependency

The major imported theorem is Moshkovitz-Zhu's quasi-linear comparison of partition rank and analytic rank. A full Lean completion must either formalize that theorem and its dependencies, or explicitly parameterize the result by the precise rank bound. An assumed theorem must not be presented as an axiom-free completion. Janzer's older polynomial bound suffices for the full-space/code-power corollaries and offers an alternative dependency, not a way to remove the dependency.

## Finite probability and subspace inversion

1. Use finite probability distributions on the dual of a finite-dimensional vector space. Establish character orthogonality and the formula for the probability a subspace is annihilated.
2. Count exceptional subspaces according to the span of their intersection with a bad set. Keep the Fourier sum over that span intact to use the zero-probability gap.
3. Prove the Gaussian-binomial partial-sum identity and flag-counting identity. The accompanying exact checks exercise these identities, but do not formalize them.
4. Formalize the truncated Möbius inversion inequality and the common sign of the remainder.
5. Use asymptotic estimates, a dimension-tail bound, and finite truncation to obtain total variation for the complete kernel distribution. A theorem proving only moment or dimension convergence would be weaker than the result in the paper.

## Processes and code models

1. Couple the next restricted evaluation with a uniform functional on a good kernel. Bound the mismatch probability by Fourier inversion and the expected uniform absorption time.
2. Identify the rank process and its geometric waiting times. Prove moment convergence using the uniform zero-probability tail, not merely weak convergence.
3. Define Schur powers as spans of pointwise products. Prove the exact reduced monomial basis and the threshold D_q(k,d), including binary/Frobenius cases.
4. Handle uniform codes by conditioning an iid generator on full row rank. Near the transition the conditioning error vanishes; uniformly over all lengths use its positive lower bound instead.

## Boundaries that must survive formalization

- Kernel universality is on reduced polynomial function coordinates, not unreduced homogeneous coefficients.
- Whole-kernel comparison is near the transition; the all-length assertion is about rank laws.
- Systematic generators compare kernels within the subspace forced by their fixed columns.
- The field and degree are fixed in the asymptotic limit.
- No RH or GRH theorem is needed.
