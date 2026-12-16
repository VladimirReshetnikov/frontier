import IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalJoinRows

/-!
# A ten-unit comparator from a stronger level allowance

Proposed extension against RH commit
161683ec208cf08df64e35d3e159e0d74dd7407f.

Validation status: the polynomial certificates have been checked independently
by exact symbolic arithmetic. This file has NOT been elaborated by Lean in the
research environment: no Lean executable or matching compiled dependencies was
available. It contains no `sorry`, axiom, standard-model reflection, or changes
to either repository toolchain. A successful Lean 4.32 build is still required
before treating these declarations as checked object-language derivations.

The new hypothesis is `2 * levelNumerator <= U`. The existing join assumes only
`levelNumerator <= U`. No theorem here establishes this stronger inequality,
the height budget, or the upper row for the actual prime-remainder terms.
-/

set_option autoImplicit false

namespace LeanProofs.IPRA.AnalyticNumberTheory.GRH.TerminalScalarTen

open_ipra
open TerminalSignedComparison (upperVolume lowerVolume original_rank_budget)
open TerminalLongFormBudget (rankFactor completionCost heightBudget completion_budget)
open TerminalJoinRows (shortPos shortNeg upper_volume_at_short_halves)

variable {n : ℕ} {Γ : List (Fm PTm n)}

/-- The long row with eight loss units, rather than the existing nine. -/
def lowerVolumeEight (r v H U vp vm gp gm e : PTm n) : Fm PTm n :=
  le (v*H+two*r*gp+vm) (vp+num 8*v*U+two*r*gm+e)

/-- A doubled level allowance saves one unit in the existing long row. -/
theorem lower_volume_eight_of_height_and_index
    (N level levelNumerator r v H U vp vm gp gm idx el : PTm n)
    (hrv : Γ ⊢[PRAAx] le r v)
    (rank : Γ ⊢[PRAAx] le (rankFactor N level*v) ((rankFactor N level+one)*r))
    (levelPay : Γ ⊢[PRAAx] le (two*levelNumerator) U)
    (indexPay : Γ ⊢[PRAAx] le idx (num 3*v*U))
    (height : Γ ⊢[PRAAx]
      heightBudget N level levelNumerator r v H U vp vm gp gm idx el) :
    Γ ⊢[PRAAx] lowerVolumeEight r v H U vp vm gp gm el := by
  have complete := completion_budget N level levelNumerator r v hrv rank
  unfold heightBudget at height
  unfold lowerVolumeEight
  ipra_le sl height + sl complete + 𝔞 v * sl levelPay + 2 * sl indexPay

/-- The existing rank and rounding allowances, with the eight-unit long row,
give the requested ten-unit scalar inequality. -/
theorem scalar_ten_of_lower_eight
    {r v H U T W vp vm gp gm eu el : PTm n}
    (hr : Γ ⊢[PRAAx] le one r)
    (hrv : Γ ⊢[PRAAx] le r v)
    (rank : Γ ⊢[PRAAx] le (num 10*v) (num 11*r))
    (reserve : Γ ⊢[PRAAx] le (num 10*(eu+el)) (r*U))
    (upper : Γ ⊢[PRAAx] upperVolume r H U T W vp vm gp gm eu)
    (lower : Γ ⊢[PRAAx] lowerVolumeEight r v H U vp vm gp gm el) :
    Γ ⊢[PRAAx] le T (W+num 10*U) := by
  unfold upperVolume at upper
  unfold lowerVolumeEight at lower
  have scaled : Γ ⊢[PRAAx]
      le ((num 10*r)*T) ((num 10*r)*(W+num 10*U)) := by
    ipra_le 10 * sl upper + 10 * sl lower + 10 * 𝔞 H * sl hrv +
      8 * 𝔞 U * sl rank + sl reserve + 𝔞 r * 𝔞 U
  have positive : Γ ⊢[PRAAx] le one (num 10*r) := by
    ipra_le sl hr + 9 * 𝔞 r
  exact Common.mul_cancel_le positive scaled

/-- A direct replacement for the generic scalar consumer of the height
budget. The stronger level allowance is the only changed arithmetic guard. -/
theorem scalar_ten_of_height_budget
    (N level levelNumerator r v H U T W vp vm gp gm idx eu el : PTm n)
    (hr : Γ ⊢[PRAAx] le one r)
    (hrv : Γ ⊢[PRAAx] le r v)
    (hN : Γ ⊢[PRAAx] le one N)
    (hLevel : Γ ⊢[PRAAx] le (num 5) level)
    (rank : Γ ⊢[PRAAx] le (rankFactor N level*v) ((rankFactor N level+one)*r))
    (reserve : Γ ⊢[PRAAx] le (num 10*(eu+el)) (r*U))
    (levelPay : Γ ⊢[PRAAx] le (two*levelNumerator) U)
    (indexPay : Γ ⊢[PRAAx] le idx (num 3*v*U))
    (upper : Γ ⊢[PRAAx] upperVolume r H U T W vp vm gp gm eu)
    (height : Γ ⊢[PRAAx]
      heightBudget N level levelNumerator r v H U vp vm gp gm idx el) :
    Γ ⊢[PRAAx] le T (W+num 10*U) :=
  scalar_ten_of_lower_eight hr hrv
    (original_rank_budget r v N level hrv hN hLevel rank) reserve upper
    (lower_volume_eight_of_height_and_index N level levelNumerator r v H U vp vm gp gm idx el
      hrv rank levelPay indexPay height)

/-- At the short halves no independent upper-volume hypothesis is needed. -/
theorem scalar_ten_at_short_halves
    (N level levelNumerator r v H U T W gp gm idx eu el : PTm n)
    (hr : Γ ⊢[PRAAx] le one r)
    (hrv : Γ ⊢[PRAAx] le r v)
    (hN : Γ ⊢[PRAAx] le one N)
    (hLevel : Γ ⊢[PRAAx] le (num 5) level)
    (rank : Γ ⊢[PRAAx] le (rankFactor N level*v) ((rankFactor N level+one)*r))
    (reserve : Γ ⊢[PRAAx] le (num 10*(eu+el)) (r*U))
    (levelPay : Γ ⊢[PRAAx] le (two*levelNumerator) U)
    (indexPay : Γ ⊢[PRAAx] le idx (num 3*v*U))
    (height : Γ ⊢[PRAAx]
      heightBudget N level levelNumerator r v H U
        (shortPos r H U W gp eu) (shortNeg r T gm) gp gm idx el) :
    Γ ⊢[PRAAx] le T (W+num 10*U) :=
  scalar_ten_of_height_budget N level levelNumerator r v H U T W
    (shortPos r H U W gp eu) (shortNeg r T gm) gp gm idx eu el
    hr hrv hN hLevel rank reserve levelPay indexPay
    (upper_volume_at_short_halves r H U T W gp gm eu) height

/-- Alternative exact interface: keep the existing nine-unit lower row,
but pay the retained codimension-and-rounding excess explicitly. -/
theorem scalar_ten_of_retained_slack
    {r v H U T W vp vm gp gm eu el : PTm n}
    (hr : Γ ⊢[PRAAx] le one r)
    (upper : Γ ⊢[PRAAx] upperVolume r H U T W vp vm gp gm eu)
    (lower : Γ ⊢[PRAAx] lowerVolume r v H U vp vm gp gm el)
    (slack : Γ ⊢[PRAAx]
      le (r*H+num 9*v*U+eu+el) (v*H+num 9*r*U)) :
    Γ ⊢[PRAAx] le T (W+num 10*U) := by
  unfold upperVolume at upper
  unfold lowerVolume at lower
  have scaled : Γ ⊢[PRAAx] le (r*T) (r*(W+num 10*U)) := by
    ipra_le sl upper + sl lower + sl slack
  exact Common.mul_cancel_le hr scaled

end LeanProofs.IPRA.AnalyticNumberTheory.GRH.TerminalScalarTen
