# Scalar-11 consumer route (design, uncompiled)

Pin `161683ec208cf08df64e35d3e159e0d74dd7407f`. The first sibling is
`lean/Scalar11TransferAudit.lean`. It calls `near_remainder_of_selected_far`
with the same far window and numerator as the existing volume consumer.

Propagate its interface outward in the following order. At each level copy the
existing theorem, keep the guards and conclusion, replace `terminal` and the
rank/volume/gain-only arguments by the scalar hypothesis using the **same**
configuration, place counts, n, nearRank n, log denominator and log numerator.
Keep numerical base/rank/scale guards that are actually used in the conclusion.

1. `PrimeRemainderPairedRankBound.paired_rank_bound`: replace the call to
   `paired_near_bound` by the sibling; keep the scale/place inequalities and
   denominator and polynomial loss cancellation. Search the actual source
   for intervening wrappers and give them analogous scalar siblings.
2. `PrimeRemainderNearPowerBound.paired_near_power_bound`: replace the
   determinant-dependent call, preserve its near power calculation and 11-unit
   bound.
3. `PrimeRemainderCofinalNearScale.cofinal_near_bound`: instantiate the scalar
   version at the same near scale.
4. `PrimeRemainderCofinalWeightBase.near_bound_at_weight_base`: use the exact
   `logNumerator M q N`, `logDenominator M N` terms and weight-base guards.
5. `PrimeRemainderAdmissibleSeparation.near_bound_at_original_scales`: keep
   selected-cutoff separation (including positivity) and use scalar version.
6. `PrimeRemainderCofinalPlaces.near_bound_with_computed_places`: use the
   computed u,c and place ratio and invoke scalar version. Export
   `near_bound_of_scalar11` with the signature of `TerminalScalarReduction`
   `near_bound_of_scalar`, changing only the scalar coefficient 10 to 11.

This is a proposed refactoring, not an assertion that these wrappers were
implemented or elaborated. If importing `TerminalScalarReduction` into an
upstream module causes an import cycle, move only the three term definitions
into a lower-level module (or add all siblings in a new Completion file).
Keep the original theorems unchanged. The actual ten-unit research target can
use the existing `near_bound_of_scalar` immediately.
