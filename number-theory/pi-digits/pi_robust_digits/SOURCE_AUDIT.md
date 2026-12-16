# Source audit

Prepared 13 December 2026 (user's local date).

## Imported theorem actually used

The arithmetic input used for the new assertions about pi is the integer-vector form of the
curve-period Subspace Theorem, specialized to coordinate forms at the
selected finite primes. It is stated explicitly in the paper. The exact
requested commit was inspected:

https://github.com/openai/math/commit/2c4c41bc28c6b9ea621a8ca587988cfff55c269c

Actual solution:

https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean

The theorem `integer_subspace` has a proof body invoking
`curve_period_subspace_theorem_int`, after identifying the period-field
definitions. The statement permits all nonzero integer vectors, without
a primitivity hypothesis; its subspaces are rational. It permits
curve-period coefficients at infinity and algebraic coefficients at the
finite places. The paper only needs finite-place coordinate forms.

The challenge file contains intentional placeholders. The companion
JSON points to the actual solution module:

https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/ComparatorChallenges/CurvePeriodSubspace.json

The JSON lists permitted axioms `propext`, `Quot.sound`, and
`Classical.choice`. This is configuration, not a new validation receipt.
No fresh full Lean build or dependency/axiom audit was performed.

## Other recent arithmetic results

The actual pi-approximation solution was also inspected:

https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/lean/OAI/NumberTheory/Transcendence/CurvePeriods/PiApproximation.lean

It states the optimal fixed-degree polynomial approximation scale and
simultaneous approximation to pi and its powers. Its degree parameter is
fixed before the height threshold. Those statements do not themselves
estimate the growing-degree polynomial represented by a radix-orbit
Fourier sum. Schanuel-type exact algebraic independence likewise does
not supply the missing cancellation upper bound.

## ProveIt catalog

Both the top-level theorem catalog and the web catalog were inspected:

https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems

https://github.com/VladimirReshetnikov/ProveIt/tree/main/docs/theorems/web

The web index identifies its snapshot as 1 December 2026 and lists 375
OpenAI families. The current upstream family 382 therefore needed direct
inspection. The top-level catalog distinguishes the presence of a proof
in a research paper from independent verification of that proof. This
paper makes the same distinction and does not certify the catalog as a
whole.

## BBP and the exact three-frequency comparison

The classical primary sources are Bailey--Borwein--Plouffe's 1997
formula paper and Lagarias's 2001 analysis of the dynamical reduction.
The specific missing estimate concerns the intact BBP head at the initial
condition corresponding to pi. Results for components, averages over
multipliers, or almost every initial point do not automatically give it.

Yu's comparison certificate was inspected in:

https://github.com/YinkaiYu/math/blob/4775d28dc98cb043aff5f45c5df87b5c3bc66cb9/papers/06-ergodic-optimization-cantor-gauss/paper/main.tex

Theorem `thm:four-norms` (2) and Section `sec:three-saddle` give the
Wiener-normalized 179/1000 threshold for frequencies 1, 4, and 25.
This result was already in the commit cited by the attachments; it is
not a new source update. The present work supplies different exact
coefficients and a separately checked 23/125 certificate. Its discovery
used numerical optimization; its proof uses only rational arithmetic.

The BBP barrier source inspected was:

https://github.com/YinkaiYu/math/blob/4775d28dc98cb043aff5f45c5df87b5c3bc66cb9/papers/05-bbp-interpolation-normality-barriers/paper/main.tex

It distinguishes component cancellation from cancellation of the intact
phase and contains counterexamples to the attempted inference. We do
not claim that no future use of those methods can help.

## Attachments

All eight supplied ZIP archives (including the added weighted-block and common-denominator papers) were unpacked. Their LaTeX manuscripts,
source audits, relevant theorem statements, and principal reductions
were compared. Their identities and hashes are recorded in
`checks/attachment_manifest.json`.

The present proof avoids depending on the lengthy quantitative geometric
interpolation appendices. The finite checks in those archives were not
treated as a verification of their infinite arguments. The new robust
edit theorem uses the exact period Subspace Theorem and elementary
combinatorics; it extends the earlier edit theorem's coefficient below
three to every fixed linear complexity coefficient, with an ineffective
rate. For two-template comparisons, the older explicit G(N) rate remains
stronger than the rate asserted here.

## Limitations

- No full or simple normality theorem for pi is proved.
- No lower or upper asymptotic frequency for a specific pi digit is
  proved without an additional unproved Fourier-average hypothesis.
- Our elementary square-position examples satisfy bounded-sparse separation
  (also the specified exp(o(sqrt M)) coefficient extension), not necessarily
  the full weighted theorem. The separately imported sparse-field examples
  from the eighth attachment satisfy the entire integer field statement.
- The exponential word count across many multiples is not an
  exponential single-pi factor-complexity bound.
- The new results are advances relative to the attachments; exhaustive
  literature priority is not asserted.

## Attribution update after the new attachment

The user added `pi_weighted_blocks(1).zip` during the investigation.
It already proves the weighted prime-to-S approximation theorem used
here, as well as modular block packing and joint multiplier ensembles.
The present paper credits that theorem and includes its own alternate
coordinate-basis proof for completeness. The robust edit theorem, explicit common-prefix and affine block
consequences, nearly full additive block order, and exact 0.184
recurrence certificate are the principal contributions developed here.
The elementary square-position construction is included for its short
proof, with the stronger result of the eighth attachment credited below. The zero-entropy barrier has weaker
arithmetic hypotheses than the newest paper's subexponential-coefficient
barrier; no domination of that entire theorem is claimed.

## Update after the eighth attachment

The user also supplied `pi_common_denominators(1).zip`. Its main
common-denominator law, moving-coefficient reduction, and sparse-field
construction were read in detail. Its theorem `thm:law` concerns the least
denominator of rational points lying anywhere in specified radix
cylinders. This differs from the denominator of a cylinder's exact left
endpoint, which our additive-order theorem studies. The manuscript
explains both scales and credits the cylinder law.

The new attachment's `thm:barrier` and `cor:norate` are stronger arithmetic
obstructions than our elementary square-position examples. We explicitly
import its sparse-field theorem when deducing the sharpness of our
qualitative edit rate. We do not reprove that theorem in this archive,
claim its construction as ours, or treat a finite computation as a check
of its lattice argument. The new edit proof itself, its affine
uniformity, and the block-order proof do not rely on the sparse-field
construction.
