# Source audit

Inspection date: 13 December 2026.

This records the mathematical dependency and the source interfaces inspected for the accompanying paper. It is not a replay of the upstream proof build.

## Repository snapshots

- ProveIt: `734ca6d57353663146439e54b2dacb56b54c7079`.
- External OpenAI repository: `0a7d702ba75db81ba09de7600adeefcd637588c1`.
- The ProveIt web catalog describes a December 1 snapshot and points to an earlier OpenAI revision, `3344da59991ed94f9ba711217b29c1d760badfa6`. Following the external repository revealed the newer family 382 used here.

Catalog links:

- [ProveIt theorem catalog](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems)
- [ProveIt web catalog](https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems/web)

## Decisive mathematical input

The coefficient field F is generated over the algebraic numbers by iterated integrals along piecewise C1 paths with algebraic endpoints on smooth affine curves over the algebraic numbers. The exact source definition is reproduced in the public theorem interface.

The needed integer subspace theorem states: for dimension d >= 2, a finite set S of rational primes, independent archimedean forms with coefficients in F, and independent algebraic finite-place forms at S, every positive epsilon admits finitely many proper rational linear subspaces covering all nonzero integer vectors x such that

    product_i |L_infinity,i(x)| * product_{p in S} product_i |L_p,i(x)|_p
        <= ||x||_infinity^(-epsilon).

There is no primitivity requirement. The subspaces are defined over Q. These two details are necessary for the proof in the manuscript.

Pinned primary references:

- [Family 382 scope](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md)
- [Actual implementation](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean)
- [Comparator specification](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/CurvePeriodSubspace.lean)
- [Comparator-to-implementation correspondence](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/CurvePeriodSubspace.json)

The declaration used is `OAI.NumberTheory.Transcendence.CurvePeriods.integer_subspace`.

The comparator is deliberately a theorem specification with `sorry` placeholders. The correspondence identifies the implementation file, where the exported proof is present and invokes the assembled curve-period theorem. That implementation file contains no `sorry`. The correspondence lists `propext`, `Quot.sound`, and `Classical.choice` as the allowed axioms. Those metadata and the visible proof are not a substitute for replaying the comparator and all imports; no such replay was performed here.

Selected assembly interfaces were inspected, including `PolynomialApproximation.lean`, `Projective/Spec.lean`, and the proof assembly file. No quantitative bound on the number, height, or location of the exceptional subspaces is exposed by the public statement. The paper therefore derives qualitative limits and no effective complexity rate.

## Membership of pi

[PeriodBasic.lean](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Curves/PeriodBasic.lean) contains `Curves.pi_mem_periodField`.

The mathematical argument is elementary: integrate dz/z on G_m around the unit circle to obtain 2*pi*i, then divide by the algebraic number 2*i. Equivalently, integrate along the path from 1 to -1 to obtain i*pi. The formal source uses logarithm membership and exp(i*pi) = -1. This does not require Schanuel's theorem.

The field is closed under integer translations and integer powers, so the same input applies to the fractional part of pi and its positive integer powers. The joint theorem in the paper additionally uses rational linear independence of 1 and distinct powers of pi, which follows from the classical transcendence of pi.

## Inspected alternatives

| Source | Scope found | Relation to the normality task |
| --- | --- | --- |
| OpenAI 017, pi exponent | mu(pi) = 2, with an ineffective threshold | Already relevant to the prior paper; does not by itself imply the new signed sparse-denominator result. |
| OpenAI 382, polynomial and simultaneous approximation | Sharp laws for fixed degree and coefficient height | No direct digit-frequency estimate; the full subspace theorem is the useful stronger interface. |
| OpenAI 382, Schanuel and period relations | Algebraic independence and period relations | No applicable lacunary exponential-sum bound found. |
| OpenAI 015, torus packets | Equidistribution of arithmetic packets | No identification of those packet averages with the single orbit {b^n*pi}. |
| OpenAI 007, multiplicative correlations | Liouville/Elliott-type affine correlations with specific hypotheses | The required lacunary phase was not shown to satisfy the multiplicative-function hypotheses. |
| Anthropic zeta-zero catalog | Zero distribution statements | No demonstrated transfer to pi digit frequencies. |
| AxiomMath totally real ERH catalog | Number-field nonvanishing statements | No demonstrated transfer; not used in the paper. |

The exact reviewed ProveIt web paths include:

- `openai/number-theory/017-the-irrationality-exponent-of-is-2/017.1-the-irrationality-exponent-of-pi-is-2.md`
- `openai/number-theory/015-torus-packet-equidistribution-in-prime/015.1-equidistribution-of-prime-degree-torus.md`
- `openai/number-theory/007-ordinary-two-point-correlations/007.1-ordinary-two-point-correlations.md`
- `anthropic/number-theory/zeta-zeros/statements.md`
- `axiommath/number-theory/erh-totally-real/statements.md`

The broad Monodromy preprint was inspected for context, but the exact exported subspace theorem was not located there under that title. The manuscript accordingly cites the precise Lean implementation and scope page without inventing a paper section.

## Earlier paper and the new dependency

The current attachment is the manuscript titled "Digit changes and prediction in the expansions of pi", dated 12 December 2026. It already states the bound G(N) = (log N)^(3/2)/log log N and several predictor and subset-mixing conclusions. The new paper does not claim the weaker statement that the number of changes grows faster than log N as its advance. Its main new consequences use the stronger full subspace theorem and do not depend on the attachment's new quantitative interpolation estimates.

The source manifest includes hashes for the uploaded archive and its TEX/PDF contents. The archive and full third-party sources are not duplicated in the deliverable.

## Logical scope

- The new theorems are complete mathematical deductions from the exact imported theorem, not a new Lean verification.
- The scalar biased counterexample satisfies every scalar sparse-multiplier conclusion and has binary one-frequency 1/4; it does not assert the full imported theorem, membership in F, or the joint separation property for powers of its random variable.
- Superlinear factor complexity is weaker than normality. The local statement L(N) = o(N) is additional arithmetic information and is not itself implied by normality.
- The required normality bridge remains cancellation of the Weyl sums sum exp(2*pi*i*h*b^n*pi) for every fixed nonzero integer h.

## Classical primary references

- Adamczewski and Bugeaud, [On the complexity of algebraic numbers I](https://annals.math.princeton.edu/2007/165-2/p04), Annals of Mathematics 165 (2007), 547-565.
- Christol, Kamae, Mendes France and Rauzy, [Suites algebriques, automates et substitutions](https://numdam.org/articles/10.24033/bsmf.1926/), Bull. Soc. Math. France 108 (1980), 401-419.
- Bailey, Borwein and Plouffe, [On the rapid computation of various polylogarithmic constants](https://doi.org/10.1090/S0025-5718-97-00856-9), Math. Comp. 66 (1997), 903-913.
- Lagarias, [On the normality of arithmetical constants](https://arxiv.org/abs/math/0101055), Experimental Mathematics 10 (2001), 355-368.
