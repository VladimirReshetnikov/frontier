import IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalScalarReduction

/-! Proposed sibling of paired_near_bound; no volume/rank premises.
Not compiled in this environment. -/
set_option autoImplicit false
namespace LeanProofs.IPRA.AnalyticNumberTheory.GRH.Scalar11TransferAudit
open_ipra
open LeanProofs.IPRA.AnalyticNumberTheory.Totient (phi)
open PrimeRemainderCenterName (source)
open PrimeRemainderHarmonicBound (remainderDen remainderNeg remainderPos)
open PrimeRemainderPairedIntegerWindow (paired_integer_window)
open PrimeRemainderPairedNearBound (selectedCutoff nearSource)
open PrimeRemainderPairedSourceConfiguration (Inputs originalSource)
open PrimeRemainderOneSidedTransfer (near_remainder_of_selected_far)
open SignedGammaWindowSelection.Grid (scalarAt)
open TerminalScalarReduction (leftAmount rightAmount lossUnit)
variable {Γ : List (Fm PTm 1)}

private theorem scalar_variable (f : PTm 1) : scalarAt f (var 0) = f := by
  have η : (fun _ : Fin 1 => (var 0 : PTm 1)) = var := by
    funext i
    fin_cases i
    rfl
  simp only [scalarAt, η, Syn.subst_id]

theorem paired_near_bound_of_scalar11 (s : Inputs) (u c n m logB logDen : PTm 1)
    (srcF : Γ ⊢[PRAAx] source s.leftModulus s.twist)
    (srcG : Γ ⊢[PRAAx] source s.rightModulus s.twist)
    (scale : Γ ⊢[PRAAx] le
      (PrimeRemainderPairScale.pairScaleFloor s.leftModulus s.rightModulus s.twist s.length s.exponent)
      s.geometry.scale)
    (hu : Γ ⊢[PRAAx] le one u)
    (place : Γ ⊢[PRAAx] le (c*s.leftModulus) (u*pw s.geometry.scale (num 12)))
    (scalar : Γ ⊢[PRAAx] le (leftAmount s u c n m logDen)
      (rightAmount s u c n m logDen+num 11*lossUnit s u c n logB)) :
    let x : PTm 1 := var 0
    let f := originalSource s s.leftModulus
    let near := nearSource s n
    let cp := scalarAt f.centerPos x
    let cn := scalarAt f.centerNeg x
    let B := pw s.geometry.scale s.exponent
    let D := remainderDen near x
    let J := m*pw logDen (num 4)
    let H := num 11*phi (scalarAt near.modulus x)*c*pw logB (num 4)
    Γ ⊢[PRAAx] le (B*J*u*remainderPos near x cn)
      (B*J*u*remainderNeg near x cp+D*(B*H+J*(num 3*u+two*c))) := by
  intro x f near cp cn B D J H
  let N := selectedCutoff s u c
  let g := originalSource s s.rightModulus
  have window := paired_integer_window s u c srcF srcG scale hu place
  have positive : Γ ⊢[PRAAx] le one N :=
    le_trans (pw_one_le Common.one_le_two _) window.andE₁.andE₁
  have qf : Γ ⊢[PRAAx] le one (scalarAt f.arithmetic.modulus x) := by
    simp only [x, scalar_variable]
    exact srcF.andE₁
  have qg : Γ ⊢[PRAAx] le one (scalarAt g.arithmetic.modulus x) := by
    simp only [x, scalar_variable]
    exact srcG.andE₁
  -- If elaboration needs help, expose the signedAmount let-prefix by change.
  have nearBound := near_remainder_of_selected_far near f g x N cp cn u c B H (u*J)
    positive qf qg window.andE₂
    (le_congr (.eqRefl _) (by unfold H J; ipra_ring) scalar)
  exact Common.mul_cancel_le hu (le_congr (by ipra_ring) (by ipra_ring) nearBound)

end LeanProofs.IPRA.AnalyticNumberTheory.GRH.Scalar11TransferAudit
