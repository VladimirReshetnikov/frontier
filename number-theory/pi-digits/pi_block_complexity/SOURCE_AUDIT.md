# Source and dependency audit

Research date: 13 December 2026, America/Los_Angeles.

## Decisive source

Repository: <https://github.com/openai/math>

Pinned commit: `0a7d702ba75db81ba09de7600adeefcd637588c1`.

Actual proof interface:

<https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean>

Git blob SHA: `39015677d52b776faaa865abecef822794b4f269`.

The theorem used is
`OAI.NumberTheory.Transcendence.CurvePeriods.integer_subspace`.
It invokes the proved lower-level result
`curve_period_subspace_theorem_int`. This proof interface contains an
actual proof, not a `sorry` placeholder.

The coefficient field is generated over the algebraic numbers by iterated
integrals of regular algebraic forms on smooth affine curves, with algebraic
endpoints. The paper gives the direct membership proof
`pi = 4 * integral_0^1 dt/(1+t^2)`. The repository also proves membership
through a logarithm of -1 and division by algebraic i.

## Hypotheses checked against the source

The integer-vector theorem requires:

- Dimension at least two.
- A fixed finite set of rational primes.
- Independent archimedean forms with coefficients in the curve-period field.
- Independent finite-place forms with algebraic coefficients.
- A positive fixed exponent in a product inequality bounded by a negative
  power of the ordinary sup norm of the integer vector.

It concludes containment in finitely many proper rational linear subspaces.
No additional genericity condition excludes pi.

Our application has dimension s+1, where 1 <= s <= K. Its archimedean forms
are the first s coordinate forms and

    xi*(C_1 X_1 + ... + C_s X_s) - X_(s+1).

Their determinant is -1. At each prime dividing the base we use coordinate
forms. The forms become fixed after subsequence extraction and exponent
clustering; the argument does not apply a fixed-forms theorem to moving
coefficients. Finite-place factors cancel the archimedean base powers.
The rational exceptional subspace gives a rational relation, whose limit
contradicts the irrationality of xi.

## Comparator statements and proof modules

Scope document:

<https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/382.md>

Challenge statements:

<https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/CurvePeriodSubspace.lean>

Comparator configuration:

<https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/CurvePeriodSubspace.json>

The challenge statements intentionally end in `sorry`. The solution is
the separate OAI module. The configuration identifies both target theorems
and permits `propext`, `Quot.sound`, and `Classical.choice`. It disables
nanoda in the original configuration; the independent report says nanoda
was nevertheless run successfully on the exported solution.

## Reported independent verification

Andrew Sutherland's report:

<https://math.mit.edu/~drew/leopoldt/>

The retrieved page reports an update at 2026-12-12 23:36 UTC, the same
repository commit, Lean v4.34.1, and Mathlib `d13f23b7`. It attributes the
checks to runs with Claude Code.

For CurvePeriodSubspace it reports successful challenge/solution comparison,
con-leche, con-ron, nanoda, Lean's default kernel, Lean's paranoid kernel,
and a comparator run. The reported solution closure contains 951 repository
modules and 281,692 repository lines above Mathlib. Its solution export has
reported uncompressed SHA-256
`745e0e5ec799007eec36a4d2573a9ef78f83d512c854181b8376cc2c0a4ccd18`.

At the retrieved update, whole-closure fresh leanchecker and lean4lean
replays were still running. A bundled lean4lean export route could not read
the older-format export. Neither is represented here as a completed
successful check.

**We did not rebuild or rerun this upstream proof closure.** We inspected
the exported theorem, proof interface, scope, configuration, and independent
report. Our new sparse-multiplier and digit deductions have human-readable
proofs in the paper; they are not part of the imported Lean certificate.

## The user-specified catalog

ProveIt was inspected at commit
`734ca6d57353663146439e54b2dacb56b54c7079`:

<https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems>

<https://github.com/VladimirReshetnikov/ProveIt/tree/734ca6d57353663146439e54b2dacb56b54c7079/docs/theorems/web>

Its older snapshot did not include the decisive current family-382
interface. Following the linked upstream repository exposed the new result.
The catalog labels its contents as research claims with varying verification
status. Our paper does not adopt all those claims.

Scope screening included approximation, periods and Schanuel, correlations
of multiplicative functions, mixing and pointwise averages, and two-base
dynamics. No inspected theorem directly supplies cancellation of the
single-orbit sums `sum_(n<N) exp(2*pi*i*h*b^n*pi)`.

## The attachment's separate role

The supplied archive was `pi_digit_changes(3).zip`.

| Extracted file | SHA-256 |
|---|---|
| `pi_digit_changes.tex` | `b2806b928abdd9455100c0764131a2d4fc4bf2cbba1803b2d9faeb4492cbcf4c` |
| `pi_digit_changes.pdf` | `91cffff2f4a7a57bd00fedd7b86fe536297e13470a767efd6df5bd27d8796077` |
| `check.py` | `7b8c84017d31bd1baf3562d0ab19431c992a036d04f11953bf01d0f9eb8e7e30` |

We read the proof, reviewed its main geometric and determinant steps, and
ran its finite checks. No definite fatal flaw was found. This audit is not
a formal verification. Only the new explicit state/error tradeoff uses its
exceptional-scale theorem (QE). The main superlinear-complexity, orbit
separation, and N-o(N) state-count results instead use CPST.

The attachment's checks reported 144,669 ordered-basis cases, 4,320 cleared
row coefficients, a positive exact parameter margin, BBP tail checks, and
25,488 sampling identities. Finite checks do not certify its geometry or
asymptotic interpolation theorem.

## Primary references

- Adamczewski and Bugeaud, *On the complexity of algebraic numbers I*:
  <https://annals.math.princeton.edu/wp-content/uploads/annals-v165-n2-p04.pdf>.
  This is attribution and background. The new paper proves the transfer
  rather than silently dropping the original algebraicity hypothesis.
- Bailey, Borwein, and Plouffe, *On the rapid computation of various
  polylogarithmic constants*:
  <https://doi.org/10.1090/S0025-5718-97-00856-9>.
- Lagarias, *On the normality of arithmetical constants*:
  <https://arxiv.org/html/math/0101055v2>.
- Bailey and Crandall, *Random generators and normal numbers*:
  <https://www.davidhbailey.com/dhbpapers/bcnormal.pdf>.
- Yu, *The base-b irrationality exponent of pi is one*:
  <https://arxiv.org/abs/2612.06532>.
- Yu, *Ridout's theorem for pi*:
  <https://arxiv.org/html/2612.11441v1>.

## What this archive independently proves and computes

The finite-word inequality, all-order BBP correction, transfer estimates,
and biased counterexample have complete elementary proofs in the paper.
The finite prefix is certified by a BBP interval and exact computation.
These require neither CPST nor QE.

The infinite sparse-denominator and pi block-complexity results are rigorous
deductions from CPST. No explicit rate is transferred from an algebraic-only
quantitative Subspace Theorem. We make no normality, positive digit-density,
or publication-priority claim.
