import IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalDeterminantValuationModels

/-! A proposed direct bridge for the iPRA project at 6ec4407de.
Adapted to the bindings of TerminalDeterminantValuationNet and
TerminalDeterminantPrincipalNet. Not elaborated here. -/

set_option autoImplicit false
set_option maxHeartbeats 2200000
set_option maxRecDepth 7600

namespace LeanProofs.IPRA.AnalyticNumberTheory.GRH.TerminalDeterminantProduct

open_ipra
open LeanProofs.IPRA.Analysis
open LeanProofs.IPRA.Foundations.ModelCompleteness (PRAModel)
open TerminalModelGuard (theory maximal)
open TerminalModelNumerals (Generated)
open TerminalContext (Uses close)
open TerminalRateAccount (prepend)
open PolynomialBisection (zle_trans zle_scale)
open Products (fact)
open FinalLevelPlaceCount (fullCount)
open FinalLevelTargetPower (levelPower)
open NearRowsCofinal (cutoffCoordinate)
open PrimeRemainderCofinalPlaces (totalPlaceCount)
open PrimeRemainderHarmonicBound (logNum)
open PrimeRemainderPairedSourceConfiguration (Inputs)
open TerminalAmountReserve (level)
open TerminalGainArchScaledJet (jet)
open TerminalGainCofinalSource (data)
open TerminalGainFold (weighted)
open TerminalGainWeight (column)
open TerminalJoinNearBound (loss)
open TerminalRateClearing (denominator)
open TerminalRateDirection (periodAt)
open TerminalSourceCredit (count)
open RationalSupMetric (denominatorOf)

theorem original_net_mono {Γ : List (Fm PTm 1)}
    (E F D m c H a p P r v ℓ U : PTm 1) (arch W W' : ZT 1)
    (hw : Γ ⊢[PRAAx] zle W W')
    (net : Γ ⊢[PRAAx] originalNet E F D m c H a p P r v ℓ U arch W') :
    Γ ⊢[PRAAx] originalNet E F D m c H a p P r v ℓ U arch W := by
  unfold originalNet at net ⊢
  ipra_zle 𝔞 (E*D) * zsl hw + zsl net

variable (s : Inputs) (t B I Q h r v : PTm 1) (arch : ZT 1)

/-- Only the weighted sum changes. The price always sees the exact row. -/
def upperNet (U : ZB) :=
  let x := cutoffCoordinate
  let p := TerminalGainArchCofinal.level s x t I
  let z := data s x t B p
  let A := valuationClearing z h
  let R := valuationRow z Q h r
  let extra := succ (denominatorOf Q)
  let fee := principalPrice s t B I A h r R extra
  let M := fee.mesh
  let L := fee.horizon
  let E := levelPower (fullCount s.leftModulus x)
  let H := jet M L E (periodAt s x t I M L) (x*z.base)
  originalNet E (fact L) (denominator s x t B) z.lifts (totalPlaceCount x)
    H (x*z.base) (logNum M (fact L) p) (clearing z A) r v (level s x t B)
    (loss s x t B) arch ((weighted U (column M L)).sum (count z+extra) (var 0))

theorem principal_net_of_unsplit {M : PRAModel} {y : M.V} (gen : Generated M y) (U : ZB)
    (rows : let z := data s cutoffCoordinate t B (TerminalGainArchCofinal.level s cutoffCoordinate t I)
      localStacks z Q h r (count z+succ (denominatorOf Q)) U (theory M y))
    (joint : upperNet s t B I Q h r v arch U ∈ theory M y) :
    let z := data s cutoffCoordinate t B (TerminalGainArchCofinal.level s cutoffCoordinate t I)
    principalNet s t B I (valuationClearing z h) h r (valuationRow z Q h r)
      (succ (denominatorOf Q)) v arch ∈ theory M y := by
  intro z
  have hw := valuation_residual_le gen s t B I Q h r U rows
  have use := prepend hw (prepend joint (by simp [Uses] : Uses (theory M y) []))
  refine close (maximal M y) use ?_
  exact original_net_mono _ _ _ _ _ _ _ _ _ _ _ _ _ arch _ _ Prf.hyp0 Prf.hyp1

#print axioms original_net_mono
#print axioms principal_net_of_unsplit

end LeanProofs.IPRA.AnalyticNumberTheory.GRH.TerminalDeterminantProduct
