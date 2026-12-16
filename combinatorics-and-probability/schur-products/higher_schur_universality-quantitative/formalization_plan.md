# Formalization plan — not a Lean proof

No Lean source or Lean-checked theorem is claimed in this archive. A Lean
compiler was not available in the research environment. This document is a
dependency and scope plan for a future full formalization. It deliberately
does not include stubs with `sorry`, pretend certificates, or axioms presented
as completed proofs.

## Target statement

For a fixed prime-power field `Fq`, fixed degree `d >= 2`, fixed integer `u`,
and fixed positive `delta`, consider reduced polynomial function subspaces
`E_m` with `dim(E_m) >= delta*m^d`. Let `K_m` be the kernel of evaluation at
`dim(E_m)+u` iid uniform points, and let `U_m` be a uniform matrix of the same
dimensions. The target is total-variation convergence of the laws of these
submodules, uniformly in the coefficient spaces, together with the stated
stretched-exponential bound.

The spaces change with `m`, so define a finite probability space separately
for each `m`; the scalar sequence of total-variation distances then tends to
zero. For negative `u`, restrict the family to sufficiently large `m` so
`dim(E_m)+u` is a valid natural sample size.

## Finite algebra and counting

1. Identify reduced multivariate polynomials with functions on `Fq^m`;
   prove injectivity using the univariate root bound and induction.
2. Prove the support lower bound `Pr[f(x) != 0] >= q^(-d)` for every
   nonzero reduced polynomial of total degree at most `d`.
3. Construct the canonical additive character through the trace to `Fp`,
   and prove finite-character orthogonality on each coefficient subspace.
4. Define Gaussian binomial coefficients by counting subspaces. Prove the
   product formula, the two recurrences, the containment-count identity,
   and the truncated Möbius sum used in Section 2.
5. Count matrices of each rank via factorizations and bases, deriving the
   finite rectangular nullity formula with correct negative-offset indexing.
6. Prove the reduced homogeneous basis formula, including the positive
   exponent reduction modulo `q-1`, and the systematic residual-space lemma.
7. Prove Reed–Muller duality by summing monomials, then translate erasure
   ambiguity to the nullity of the restricted parity-check matrix.

## Analytic rank and polynomial bias

1. Express the trace of each polynomial in prime-field coordinates without
   increasing its total degree.
2. Prove that its `d`-fold additive derivative is a multilinear tensor and
   is independent of the base point.
3. Formalize the iterated Cauchy–Schwarz/Gowers inequality relating bias
   to the mean character of that tensor.
4. Prove squarefree coefficient recovery by evaluating on distinct
   original-coordinate axes and using nondegeneracy of the trace pairing.
5. Count the remaining lower-support coefficients and tensors of bounded
   partition rank to obtain the explicit biased-function bound.

### Deep external dependency

The polynomial bound of partition rank in terms of analytic rank must be
formalized or imported from a genuinely verified development. It cannot be
silently replaced by an axiom in a purported unconditional Lean proof.
An interim development could state the main theorem *conditional on* a
precisely typed version of this published theorem, with that dependency
visibly exposed. Such a conditional development would not be described as
a complete formalization of the unconditional research theorem.

## Probability and limiting arguments

1. Formalize the independent-row sampling law and subspace-containment
   probabilities through finite products.
2. Split subspaces by the dimension of the span of their exceptional
   Fourier vectors; prove the aggregate containment estimates.
3. Prove truncated inversion errors uniformly over all subspaces of a
   given dimension, followed by the first-moment dimension-tail bound.
4. For the quantitative theorem, prove the growing-moment estimates up to
   `2M+1`, summability of the Gaussian weights, and all asymptotic comparisons.
5. Prove convergence and positivity of the infinite product `gamma_infinity`
   and convergence of the finite matrix law in total variation.
6. Formalize conditioning/coupling bounds for full-rank generators and
   sampling without replacement. Combine with monotonicity for the uniform
   all-length maximum-rank profile.

## Useful finite verification targets

The executable checks in `checks/verify.py` can guide unit examples for
Gaussian inversion, rank enumeration, field arithmetic, and trace recovery.
They are not proof certificates. A formal development should prove the
general lemmas first and only then use examples as regression checks.
