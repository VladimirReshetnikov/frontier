# Upstream inputs and verification scope

Prepared for the accompanying manuscript on 13 December 2026 (America/Los_Angeles). The machine-readable companion is source_manifest.json.

## Status of the mathematical input

The accompanying manuscript gives proofs of deductions from an explicitly stated, imported curve-period Subspace Theorem. This archive is not an independent formal verification certificate for that theorem. The distinction matters: the arithmetic input is substantially stronger than the classical Subspace Theorem restricted to algebraic coefficients.

The imported result is the declaration OAI.NumberTheory.Transcendence.CurvePeriods.integer_subspace in the OpenAI math repository, pinned to commit 0a7d702ba75db81ba09de7600adeefcd637588c1 (commit timestamp 2026-12-12T17:28:30Z). Its actual solution file is:

https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean

The coefficient field is generated over the algebraic numbers by the specified iterated integrals on smooth affine curves over the algebraic numbers, along the allowed paths with algebraic endpoints. The statement permits coefficients from this field at the archimedean place and algebraic coefficients at finitely many nonarchimedean places. For fixed independent systems of linear forms and each positive exponent, the integer vectors satisfying the corresponding sufficiently small product inequality lie in finitely many proper rational linear subspaces. The manuscript needs only coordinate forms at primes dividing its fixed integer base.

The forms, coefficient data, finite set of primes, and exponent are fixed before application. No effective threshold or uniform quantitative bound in these parameters is inferred. The asserted field is not identified here with the ordinary Kontsevich–Zagier period ring; closure of a field under reciprocals is a separate issue.

## Actual proofs and Comparator targets

The release contains both solution declarations and Comparator challenge declarations. The challenge source is an interface/target and contains intentional sorry placeholders. Those placeholders are not presented as proofs. The associated JSON points to the solution module above and names the projective_subspace and integer_subspace declarations:

https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/CurvePeriodSubspace.json

https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/CurvePeriodSubspace.lean

The metadata lists propext, Quot.sound, and Classical.choice as permitted axioms and has enable_nanoda set to false. These are observations about upstream configuration, not results of a Comparator run conducted for this manuscript.

The actual integer_subspace wrapper rewrites the coefficient-field identification and invokes curve_period_subspace_theorem_int. The inspected source chain includes:

- CurvePeriods/ApproximationAndSubspace.lean: public theorem wrappers and field identification.
- CurvePeriods/PolynomialApproximation.lean: the assembled curve-period approximation and Subspace Theorem interface.
- Proofs/PolynomialApproximation.lean: supporting assembly.
- CurvePeriods/Projective/Spec.lean: projective statement definitions and hypotheses.
- CurvePeriods/Projective/Proof.lean: projective theorem wrapper and dependencies.
- CurvePeriods/Projective/Integer.lean: integer specialization and rational-subspace conclusion.
- Curves/PeriodBasic.lean: the pi_mem_periodField membership lemma.

All paths in this list are relative to lean/OAI/NumberTheory/Transcendence/. The manifest records exact repository paths, pinned URLs, and Git blob identifiers. Inspection of a finite list of source files is not a complete audit of the transitive proof dependency graph.

## Admission of pi and its powers

The actual membership declaration inspected is OAI.NumberTheory.Transcendence.Curves.pi_mem_periodField:

https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/Curves/PeriodBasic.lean

That source obtains membership through the logarithmic period construction and algebraic operations. The paper also explains membership using the elementary integral pi = 4 integral_0^1 dt/(1+t^2), on the affine line with the poles i and -i removed. This has algebraic differential data and algebraic endpoints. Positive integer powers of pi belong to the same field by its field operations. The rational linear independence of 1, pi, ..., pi^D follows from the transcendence of pi. No algebraic independence of those powers is asserted or needed.

## What was checked for this manuscript

The research process inspected the exact arithmetic statement and hypotheses, the proof wrappers and selected supporting files above, the pi membership lemma, and the logical use of these inputs in the new sparse-multiplier argument. An independent manuscript-level check addressed cancellation of large powers, clustering of bounded exponent gaps, comparison of the actual coefficient height with the top surviving power, linear independence of the local forms, extraction of a rational subspace relation, and degeneracies in the cross-expansion application.

No fresh build of the entire upstream Lean project, independent kernel replay, Comparator run, full transitive axiom audit, or formalization of the manuscript's new digit arguments was completed here. Consequently the paper identifies the curve-period Subspace Theorem as its imported input, and its conclusions should be read with that stated dependency. Finite numerical checks cannot establish any of the asymptotic digit conclusions.

## Related sources and their scope

| Source | Role and limit |
| --- | --- |
| Boris Adamczewski and Yann Bugeaud, On the complexity of algebraic numbers I. Expansions in integer bases, Annals of Mathematics 165 (2007), 547–565; https://doi.org/10.4007/annals.2007.165.547 | Classical Subspace Theorem methods for digit complexity of algebraic irrational numbers. This supplies methodological background. Its original algebraicity hypothesis does not itself admit pi. |
| Yin-Kai Yu, Ridout's theorem for pi, arXiv:2612.11441v1; https://arxiv.org/html/2612.11441v1 | December 2026 finite-prime approximation theorem and stated digit consequences for pi. The separate aiXiv identifier 2612.02830 must not be mistaken for its arXiv identifier. The present sparse-multiplier proof uses the stronger full curve-period Subspace Theorem. |
| Shawn Krisman, Lacunary series are transcendental over the field of curve periods, Hexagon 2612.01588v1; https://hexagonmath.org/2612.01588v1 | A related December 2026 application of the same arithmetic input, including sparse powers and exponent clustering. Its paper also explicitly notes the exclusion of irrational automatic numbers from the curve-period field via existing digit-complexity methods. Accordingly nonautomaticity of pi is not claimed here as a new priority result. |
| Dave Goel, The Block Complexity of Algebraic Numbers Is Effectively Superlinear, Hexagon 2612.01123v1; https://hexagonmath.org/2612.01123v1 | Quantitative claims for algebraic numbers based on effective algebraic-coefficient inputs. No effective bound from this paper is transferred to pi or to arbitrary curve-period coefficients. |
| Stefan Ringer, The Erdos–Borwein constant and the digits of Lambert series, Hexagon 2612.01141v1; https://hexagonmath.org/2612.01141v1 | Context concerning specific Lambert-series digit distributions and the Bailey–Crandall conjecture discussed there. Its coefficient hypotheses and results are not substituted for the BBP rational-perturbation hypothesis relevant to pi. |

The newer manuscripts are cited with their stated scope and dependencies. Their complete proofs and any associated formal-development claims were not independently certified here. Searches and comparisons do not establish global novelty or priority for every corollary of the imported theorem.

## Rights and redistribution

The pinned OpenAI lean/LICENSE file states the Apache License, Version 2.0:

https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/LICENSE

The primary landing pages identify CC BY 4.0 for the Krisman and Ringer papers, and CC BY-SA 4.0 for the Goel paper. The Yu arXiv landing page identifies an arXiv perpetual non-exclusive license. These statements describe the upstream records that were inspected; they do not set the license of the newly written accompanying manuscript.

No third-party manuscript PDF, repository source tree, or Lean development is bundled in this archive. This file and source_manifest.json provide attribution, stable links, provenance, and verification limits instead.

