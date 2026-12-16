import IPRADerivations.AnalyticNumberTheory.GRH.Terminal.Comparison.TerminalLongFormBudget

/-! Proposed (uncompiled) extension of the generic iPRA comparator.
No reference GRH imports. The statements are object-language derivations. -/
set_option autoImplicit false
namespace LeanProofs.IPRA.AnalyticNumberTheory.GRH.TerminalTightAudit
open_ipra
open TerminalSignedComparison (upperVolume lowerVolume retained original_rank_budget)
open TerminalLongFormBudget (rankFactor completionCost completion_budget heightBudget)
variable {n : ℕ} {Γ : List (Fm PTm n)}

def lowerVolume8 (r v H U vp vm gp gm e : PTm n) : Fm PTm n :=
  le (v*H+two*r*gp+vm) (vp+num 8*v*U+two*r*gm+e)

/-- Preserve the codimension term instead of discarding it. -/
theorem main_inequality_of_codim_payment {r v H U t s vp vm gp gm eu el : PTm n}
    (hr : Γ ⊢[PRAAx] le one r)
    (hu : Γ ⊢[PRAAx] upperVolume r H U t s vp vm gp gm eu)
    (hl : Γ ⊢[PRAAx] lowerVolume r v H U vp vm gp gm el)
    (pay : Γ ⊢[PRAAx] le (num 9*v*U+r*H+eu+el) (num 9*r*U+v*H)) :
    Γ ⊢[PRAAx] le t (s+num 10*U) := by
  have rows := retained hu hl
  have sum : Γ ⊢[PRAAx] le (r*t+v*H) (r*(s+num 10*U)+v*H) := by
    ipra_le sl rows + sl pay
  exact Common.mul_cancel_le hr (le_of_add_le_add_right sum)

/-- Tightened long allowance, same explicit rounding reserve. -/
theorem main_inequality_tight {r v H U t s vp vm gp gm eu el : PTm n}
    (hr : Γ ⊢[PRAAx] le one r) (hrv : Γ ⊢[PRAAx] le r v)
    (hcard : Γ ⊢[PRAAx] le (num 10*v) (num 11*r))
    (herror : Γ ⊢[PRAAx] le (num 10*(eu+el)) (r*U))
    (hu : Γ ⊢[PRAAx] upperVolume r H U t s vp vm gp gm eu)
    (hl : Γ ⊢[PRAAx] lowerVolume8 r v H U vp vm gp gm el) :
    Γ ⊢[PRAAx] le t (s+num 10*U) := by
  let A := r*H+r*U+num 8*v*U+eu+el
  let B := v*H+num 10*r*U
  have h01 := mul_le_mul_right (num 10*H) hrv
  have h02 := mul_le_mul_right (num 8*U) hcard
  have extra : Γ ⊢[PRAAx] le zero (r*U) := zero_le _
  have scaled : Γ ⊢[PRAAx] le (num 10*A) (num 10*B) := by
    dsimp only [A,B]
    ipra_le sl h01 + sl h02 + sl herror + sl extra
  have reserve := Common.mul_cancel_le (Common.one_le_succ (num 9)) scaled
  unfold upperVolume at hu
  unfold lowerVolume8 at hl
  have sum : Γ ⊢[PRAAx] le (r*t+v*H) (r*(s+num 10*U)+v*H) := by
    dsimp only [A,B] at reserve
    ipra_le sl hu + sl hl + sl reserve
  exact Common.mul_cancel_le hr (le_of_add_le_add_right sum)

/-- The reference's two separate level charges fit in one loss unit. -/
theorem lower_volume8_of_height_and_index
    (N level levelNumerator r v H U vp vm gp gm idx err : PTm n)
    (hrv : Γ ⊢[PRAAx] le r v)
    (rank : Γ ⊢[PRAAx] le (rankFactor N level*v) ((rankFactor N level+one)*r))
    (levelPay : Γ ⊢[PRAAx] le (two*levelNumerator) U)
    (indexPay : Γ ⊢[PRAAx] le idx (num 3*v*U))
    (height : Γ ⊢[PRAAx] heightBudget N level levelNumerator r v H U vp vm gp gm idx err) :
    Γ ⊢[PRAAx] lowerVolume8 r v H U vp vm gp gm err := by
  have complete := completion_budget N level levelNumerator r v hrv rank
  have scale := mul_le_mul_left v levelPay
  have index := mul_le_mul_left two indexPay
  unfold heightBudget at height
  unfold lowerVolume8
  ipra_le sl height + sl complete + sl scale + sl index

end LeanProofs.IPRA.AnalyticNumberTheory.GRH.TerminalTightAudit
