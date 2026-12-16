# Source and dependency audit

This audit records what was inspected and what the paper imports. The new
mathematical deductions are proved in the manuscript. Source inspection is
distinguished from an independent rebuild of a formal proof.

## Pinned upstream input

The principal source is OpenAI/math commit
`2c4c41bc28c6b9ea621a8ca587988cfff55c269c`, titled
“Add December 12 mathematics manuscripts and Lean formalizations.” Its
[family 382 scope page](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/docs/382.md)
identifies the relevant period-field approximation and Subspace Theorems.

The exact exported integer-vector theorem is
`OAI.NumberTheory.Transcendence.CurvePeriods.integer_subspace` in
[ApproximationAndSubspace.lean](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean).

Its hypotheses permit independent linear forms with curve-period coefficients
at infinity and independent algebraic-coefficient forms at a fixed finite set
of p-adic places. Nonzero integer vectors satisfying the stated small-product
inequality are contained in finitely many proper rational subspaces.

Features needed by this paper were checked explicitly:

- Integer vectors need not be primitive.
- The exceptional subspaces are defined over the rationals.
- Coordinate forms are permitted at the finite places.
- The dimension and finite prime set are fixed in each application.
- The coefficient field is defined from iterated integrals on smooth affine
  curves over the algebraic numbers, with algebraic path endpoints.
- The exported result contains no effective threshold for the new limits.

The general field definition is matched to the implementation by a proved
equality in the exported source. Membership of pi in that field is proved by
`Curves.pi_mem_periodField` in
[PeriodBasic.lean](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/OAI/NumberTheory/Transcendence/Curves/PeriodBasic.lean).
The proof uses logarithmic periods and exp(i*pi)=-1. No invocation of Schanuel
is needed merely for this membership, nor for the rational independence of
distinct nonnegative integer powers of pi.

## Formal source status

The actual solution imports
[CurvePeriods/PolynomialApproximation.lean](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/OAI/NumberTheory/Transcendence/CurvePeriods/PolynomialApproximation.lean),
which exports the assembled period theorems. The assembly is in
[Proofs/PolynomialApproximation.lean](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/OAI/NumberTheory/Transcendence/Proofs/PolynomialApproximation.lean).
The inspected exported, assembly, and pi-membership files have actual proof
bodies and contain no `sorry` or explicit `axiom` declaration.

Comparator targets are separate from solutions. The target
`ComparatorChallenges/CurvePeriodSubspace.lean` deliberately contains
placeholders; its [JSON configuration](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/ComparatorChallenges/CurvePeriodSubspace.json)
points to the actual solution and permits `propext`, `Quot.sound`, and
`Classical.choice`. The configuration has `enable_nanoda` set to false.
Target placeholders must not be confused with holes in the solution.

**No independent full Lean build, Comparator run, or complete audit of the
transitive upstream dependency graph was performed.** The paper's arithmetic
conclusions are deductions from the identified imported theorem. Its exact
statement and the deductions are available for review separately.

The default-main versions of the exported Subspace Theorem file,
`PiApproximation.lean`, and family 382 scope page were also fetched; their
returned Git blob hashes matched the pinned versions. The manifest records
the precise inspected source identities.

## Other linked results

[Family 017](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/docs/017.md)
states that the irrationality exponent of pi is two. It was already used by
the supplied drafts. The newer
[PiApproximation.lean](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/OAI/NumberTheory/Transcendence/CurvePeriods/PiApproximation.lean)
states the optimal fixed-degree polynomial and simultaneous-approximation
exponents. Those statements constrain approximation but do not estimate the
lacunary Fourier sum at a fixed multiplier.

The linked Schanuel and algebraic-independence results concern exact algebraic
relations. The paper uses the stronger applicable approximation/Subspace
Theorem interface rather than inferring digit frequencies from algebraic
independence. Screening the pinned manuscript index and the relevant inspected
sources did not identify the additional fixed-multiplier cancellation estimate
needed for normality. This is a statement about the inspected sources, not an
exhaustive negative theorem about every internal lemma in the repository.

## ProveIt catalogs

The [theorem index](https://github.com/VladimirReshetnikov/ProveIt/blob/main/docs/theorems/README.md)
explains that its packages collect manuscripts and that finding a proof in a
paper is distinct from independently reviewing it. The
[web catalog](https://github.com/VladimirReshetnikov/ProveIt/blob/main/docs/theorems/web/README.md)
is a December 1 snapshot pinned to OpenAI commit
`3344da59991ed94f9ba711217b29c1d760badfa6`. It therefore does not replace
direct inspection of the requested December release. Both indexes were read;
their Git blob hashes are recorded in the manifest.

## Eight attached manuscripts and the prior baseline

| Supplied main paper | Relevant contribution already present |
|---|---|
| `pi_digit_changes` | Explicit digit-change and prediction-error lower bounds; quantitative interpolation and BBP analysis |
| `pi_local_blocks` | Finite local complexity near the coefficient-three threshold; quantitative edit bounds for that comparison class; averaged multipliers |
| `pi_hierarchical_digits` | Explicit separation from two-template hierarchical words and related finite certificates |
| `pi_sparse_complexity` | Curve-period Subspace Theorem; bounded signed one-base sparse separation; superlinear factor complexity and o(N) early repeats |
| `pi_block_complexity` | Sparse denominators, early repeats, state/Hamming consequences, and higher-order BBP tail corrections |
| `pi_sparse_blocks` | Joint sparse separation for powers of pi and a BBP pair-count criterion |
| `pi_weighted_blocks` (added during this research) | Weighted integer-coordinate separation, arbitrary smooth parts and variable coefficients, exponential packing on a fixed number of disjoint blocks, and joint motif ensembles |
| `pi_common_denominators` (added during this research) | Overlap-sensitive common-denominator laws, joint box counts, scalar digit-count central limits and Poisson run laws; a full-field sparse-generator construction not imported here |

Fixed-base superlinear factor complexity and o(N) early repeats are credited
to the earlier papers. The seventh attachment changes the novelty comparison:
its weighted theorem already contains arbitrary fixed-prime smooth-height
separation. The current paper does not claim that special case as a new
advance over all eight inputs.

### Comparison with the added weighted-block manuscript

The actual LaTeX source of `pi_weighted_blocks(2).zip` was read, including its
weighted elimination proof, sparse corollaries, packing statements, and joint
multiplier and motif-frequency results. For a fixed period-coefficient form
L, its weighted theorem bounds the nonzero value of L times the product of
the prime-to-S parts of its constrained integer coordinates from below by
C times a negative arbitrarily small power of the vector height. All
coordinates can be constrained, or one coordinate with nonzero coefficient
may be unconstrained. Setting the constrained coordinates to S-smooth
integers makes their prime-to-S factors equal one. Thus our fixed-coefficient
smooth-height lemma is already included in that theorem.

Its packing theorem uses a fixed number r of disjoint macroscopic blocks and
an exponentially growing coefficient box. The current sharp `B_h` statement
instead treats linearly many blocks, permits substantial overlap, and keeps
the relation order h fixed; it includes the spacing endpoint and exact
permutation/repetition accounting. These are different parameter regimes.

The added manuscript also supplies strong simultaneous, arbitrary-lag motif
laws over subexponential multiplier windows, including several periods and
bases. The current work derives the explicit circular Gaussian fluctuation
law for Fourier sums, with exact-resonance counting and all fixed mixed
moments. This is presented as an additional consequence, not as a claim that
multiplier ensembles or higher-order averaging were absent from prior work.
The current manuscript also proves Brownian convergence of the centered
digit-count path. This uses the seventh paper's quantitative joint digit
comparison as an explicit imported consequence of CPST, then proves
finite-dimensional convergence and tightness in continuous-path space.
Other focal deductions are cancellation descent to the intrinsic denominator
and the edit-distance statement for every fixed linear-complexity coefficient.
Uniform labeled mixed-radix nonrepetition is another digital consequence of
the available arithmetic separation.

The review used the actual LaTeX sources. Relevant finite arguments and
sparse reductions were checked; the large geometric interpolation machinery
was not independently reconstructed in full. No general certification of
every claim in all eight papers is asserted.

### Comparison with the added common-denominator manuscript

The eighth source gives an overlap-sensitive common-denominator law, a sharper
absolute box-count estimate, and scalar central limit and Poisson run laws.
Those results are credited as prior work. The path-space Brownian theorem here
extends scalar digit-count limits and includes uniform fourth-moment increment
bounds. Neither its proof nor any other deduction in the current manuscript
uses the eighth paper's full-field sparse-generator construction. The scalar
Bernoulli and missing-word barriers in our manuscript are independently proved
and deliberately have a narrower arithmetic conclusion.

`source_manifest.json` contains SHA256 hashes for each original ZIP and its
main LaTeX file, hashed directly from the archive. This identifies the exact
versions used without redistributing the large upstream source tree.

## Numerical evidence

All new pi-dependent floors are certified by exact rational interval bounds.
The independent 65,536-bit Machin certificate produces a digit file identical
byte-for-byte to the binary prefix in the supplied sparse-blocks archive.
Its SHA256 is
`7b37d46f57e7d0c2b77e95f40d6b09131042e689b9492db2e2a1c0b1f9d02801`.

Finite computations include genuine exceptions and carry resonances. They
illustrate and check the finite constructions; they do not verify an
asymptotic theorem or the imported Subspace Theorem. See `CHECKS.md` and the
machine-readable outputs for the precise positive and negative findings.
