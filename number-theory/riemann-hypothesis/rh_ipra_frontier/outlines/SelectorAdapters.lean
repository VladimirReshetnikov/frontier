import IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingFiniteSelector
import IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingThetaOriginalJet
import IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullCouplingThetaSelector
import IPRADerivations.AnalyticNumberTheory.GRH.Completion.TerminalNullJetFloor
import IPRADerivations.Analysis.LinearAlgebra.Determinants.RationalPrimeSumFloor

/-! Proposed adapters for two selector paths. Adapted from TerminalNullCouplingThetaProductFloor
in VladimirReshetnikov/RH at d0a904f4e. For the iPRA project only. Not elaborated here. -/

set_option autoImplicit false
set_option maxHeartbeats 2650000
set_option maxRecDepth 7000

namespace LeanProofs.IPRA.AnalyticNumberTheory.GRH.TerminalNullFrame.LiftDual

open_ipra
open LeanProofs.IPRA.Analysis
open LeanProofs.IPRA.Foundations.MasterCertificate (entry)
open Primes (prime)
open MinorSource (records sites targets width)
open MinorSubst (volume)
open TerminalFillingTraceLabelCounts (traceHeightSum)
open SourceEvaluation (fillings)
open LeanProofs.ConciseIPRA
open LeanProofs.IPRA.Foundations.ModelCompleteness (PRAModel)
open TerminalModelGuard (theory maximal)
open TerminalModelNumerals (Generated)
open TerminalContext (Uses close)
open TerminalJetExponential (scales)
open RationalPrimeValuation (nonzero)
open RationalPrimeSumFloor (atLeast)
open TerminalRateAccount (prepend item)
open ReplayLinear (gridWidth tariffsAt)
open SiteRead (tableBounds fullNetwork fullLabels)
open GradeBudget (enough histogram)

variable {Γ : List (Fm PTm 1)}

variable {M : PRAModel} {x : M.V} (a : FamilyNetwork 1)

theorem comparison_product_floor (g : Generated M x) (hp : prime a.p ∈ theory M x)
    (D I C : PTm 1) (hI : le I D ∈ theory M x) (hs : scales a.p D I C ∈ theory M x)
    (perm : a.permutation ∈ theory M x) (lim : a.limited ∈ theory M x)
    (b : PTm 1) (hb : le b a.N ∈ theory M x)
    (i V G Z w : PTm 1) (L : PTm 2) (c : PTm 1) (k : ZT 1)
    (columns : tableBounds V a.m a.Q b ∈ theory M x) :
    let A := fullNetwork a V b
    let W := tariffsAt A b
    let E := fullLabels A.m A.Q
    let T := records A.records E V G Z A.m A.Q b
    let Y := targets T A.records A.Q
    let r := width A.records A.Q
    let d := traceHeightSum Y r r
    let U := volume A.Q b A.m
    let R := A.changedRow (fillings T A.records A.Q) r d U L
    lt i A.words ∈ theory M x →
    tupleFits A.Q A.base A.records i ∈ theory M x →
    enough (histogram A V) A.counts A.Q A.N ∈ theory M x →
    le (MinorBudget.total MinorBudget.chargeBody A.records W V A.Q) w ∈ theory M x →
    LiftSubst.Theta.comparison a (theory M x) b D d L →
    (nonzero c ∈ theory M x → nonzero (entry R i) ∈ theory M x →
      selectorTariff A.p A.J D I C d (slotCost A.p A.Q b d) w A.fees
        (k - RationalPrimeValuation.value A.p c) ∈ theory M x) →
    atLeast A.p k (RationalArithmetic.multiply c (entry R i)) ∈ theory M x := by
  intro A W E T Y r d U R hi fits num charge compare tariff nz
  change nonzero (RationalArithmetic.multiply c (entry R i)) ∈ theory M x at nz
  have nil : Uses (theory M x) [] := by simp [Uses]
  have factors := close (maximal M x) (prepend nz nil)
    (RationalPrimeFactors.factors c (entry R i) Prf.hyp0)
  have hc : nonzero c ∈ theory M x := factors.1
  have hn : nonzero (entry R i) ∈ theory M x := factors.2
  have est := theta_selector a g hp D I C hI hs perm lim b hb i V G Z w L columns
    hi fits num charge hn compare
  have ctx := prepend hp (prepend hs (prepend hc (prepend hn (prepend (tariff hc hn)
    (prepend est nil)))))
  exact close (maximal M x) ctx
    (selector_product_floor A.p A.J D I C d (slotCost A.p A.Q b d) w A.fees c (entry R i) k
      (item ctx 0) (item ctx 1) (item ctx 2) (item ctx 3) (item ctx 4) (item ctx 5)).andE₂

theorem finite_product_floor (g : Generated M x) (hp : prime a.p ∈ theory M x)
    (D I C : PTm 1) (hI : le I D ∈ theory M x) (hs : scales a.p D I C ∈ theory M x)
    (perm : a.permutation ∈ theory M x) (lim : a.limited ∈ theory M x)
    (b : PTm 1) (hb : le b a.N ∈ theory M x)
    (i V G Z w : PTm 1) (L : PTm 2) (c : PTm 1) (k : ZT 1)
    (columns : tableBounds V a.m a.Q b ∈ theory M x) :
    let A := fullNetwork a V b
    let W := tariffsAt A b
    let E := fullLabels A.m A.Q
    let T := records A.records E V G Z A.m A.Q b
    let Y := targets T A.records A.Q
    let r := width A.records A.Q
    let d := traceHeightSum Y r r
    let U := volume A.Q b A.m
    let R := A.changedRow (fillings T A.records A.Q) r d U L
    lt i A.words ∈ theory M x →
    tupleFits A.Q A.base A.records i ∈ theory M x →
    enough (histogram A V) A.counts A.Q A.N ∈ theory M x →
    le (MinorBudget.total MinorBudget.chargeBody A.records W V A.Q) w ∈ theory M x →
    LiftSubst.finiteSource a (theory M x) b D d L →
    (nonzero c ∈ theory M x → nonzero (entry R i) ∈ theory M x →
      selectorTariff A.p A.J D I C d (slotCost A.p A.Q b d) w A.fees
        (k - RationalPrimeValuation.value A.p c) ∈ theory M x) →
    atLeast A.p k (RationalArithmetic.multiply c (entry R i)) ∈ theory M x := by
  intro A W E T Y r d U R hi fits num charge src tariff nz
  change nonzero (RationalArithmetic.multiply c (entry R i)) ∈ theory M x at nz
  have nil : Uses (theory M x) [] := by simp [Uses]
  have factors := close (maximal M x) (prepend nz nil)
    (RationalPrimeFactors.factors c (entry R i) Prf.hyp0)
  have hc : nonzero c ∈ theory M x := factors.1
  have hn : nonzero (entry R i) ∈ theory M x := factors.2
  have est := finite_selector a g hp D I C hI hs perm lim b hb i V G Z w L columns
    hi fits num charge hn src
  have ctx := prepend hp (prepend hs (prepend hc (prepend hn (prepend (tariff hc hn)
    (prepend est nil)))))
  exact close (maximal M x) ctx
    (selector_product_floor A.p A.J D I C d (slotCost A.p A.Q b d) w A.fees c (entry R i) k
      (item ctx 0) (item ctx 1) (item ctx 2) (item ctx 3) (item ctx 4) (item ctx 5)).andE₂

#print axioms comparison_product_floor
#print axioms finite_product_floor

end LeanProofs.IPRA.AnalyticNumberTheory.GRH.TerminalNullFrame.LiftDual
