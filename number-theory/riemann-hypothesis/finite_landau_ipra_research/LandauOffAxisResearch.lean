import IPRADerivations.AnalyticNumberTheory.GRH.Completion.VerticalBoundAbstract
import IPRADerivations.AnalyticNumberTheory.GRH.Completion.RealSegmentClose
import IPRADerivations.AnalyticNumberTheory.GRH.Completion.RealSegmentRoots

/-!
Candidate object-level lemmas for the finite Landau continuation.
Target: RH repository commit 161683ec208cf08df64e35d3e159e0d74dd7407f,
PRA project only (Lean 4.32). This file was source-reviewed, NOT elaborated.
No new axioms, sorry, or standard-model interpretation are intended.
The hypotheses below are derivations, not assertions about natural numbers in Lean.
-/

set_option autoImplicit false
set_option maxHeartbeats 1600000

namespace LeanProofs.IPRA.AnalyticNumberTheory.GRH.LandauOffAxisResearch

open_ipra
open LeanProofs.IPRA.Analysis
open GaussianRationalHorner (qzero qadd qmul canonical)
open GaussianRationalMetric (qsub bounded distanceBounded)
open GaussianRationalReciprocal (bound_congr bounded_sum bounded_difference bounded_product)
open GaussianRationalLowerBounds (lower)
open ScheduleGuardsUnit (cancel_lower)
open scoped Fm

variable {n : ℕ} {Γ : List (Fm PTm n)}

private theorem sum_unit (z w A B : PTm n)
    (hz : Γ ⊢[PRAAx] bounded z A one)
    (hw : Γ ⊢[PRAAx] bounded w B one) :
    Γ ⊢[PRAAx] bounded (qadd z w) (A+B) one :=
  bound_congr (.eqRefl _) (by ipra_ring) (by ipra_ring)
    (bounded_sum _ _ _ _ _ _ (by ipra_pos) (by ipra_pos) hz hw)

private theorem diff_unit (z w A B : PTm n)
    (hz : Γ ⊢[PRAAx] bounded z A one)
    (hw : Γ ⊢[PRAAx] bounded w B one) :
    Γ ⊢[PRAAx] bounded (qsub z w) (A+B) one :=
  bound_congr (.eqRefl _) (by ipra_ring) (by ipra_ring)
    (bounded_difference _ _ _ _ _ _ (by ipra_pos) (by ipra_pos) hz hw)

private theorem product_unit (z w A B : PTm n)
    (hz : Γ ⊢[PRAAx] bounded z A one)
    (hw : Γ ⊢[PRAAx] bounded w B one) :
    Γ ⊢[PRAAx] bounded (qmul z w) (A*B) one :=
  bound_congr (.eqRefl _) (.eqRefl _) (by ipra_ring)
    (bounded_product _ _ _ _ _ _ (by ipra_pos) (by ipra_pos) hz hw)

/-- Transfer a unit-denominator modulus bound over a certified distance. -/
theorem transfer_unit (z w A E : PTm n)
    (hz : Γ ⊢[PRAAx] canonical z)
    (hw : Γ ⊢[PRAAx] bounded w A one)
    (close : Γ ⊢[PRAAx] distanceBounded z w E one) :
    Γ ⊢[PRAAx] bounded z (A+E) one :=
  bound_congr (GaussianRationalLinearProduct.add_sub_right w z hz)
    (.eqRefl _) (.eqRefl _) (sum_unit w (qsub z w) A E hw close)

/-- Abstract real-foot bound: Dlog*P = P', |P| >= 1/D,
    |P'| <= A and root sum within E of Dlog. -/
theorem root_modulus_of_log_margin (Su Dlog P Pd A D E : PTm n)
    (hD : Γ ⊢[PRAAx] le one D)
    (hSu : Γ ⊢[PRAAx] canonical Su)
    (hLog : Γ ⊢[PRAAx] canonical Dlog)
    (hP : Γ ⊢[PRAAx] lower P one D)
    (hPd : Γ ⊢[PRAAx] bounded Pd A one)
    (link : Γ ⊢[PRAAx] qmul Dlog P ≐ Pd)
    (close : Γ ⊢[PRAAx] distanceBounded Su Dlog E one) :
    Γ ⊢[PRAAx] bounded Su (A*D+E) one := by
  have hprod : Γ ⊢[PRAAx] bounded (qmul Dlog P) A one :=
    bound_congr link.eqSymm (.eqRefl _) (.eqRefl _) hPd
  have hlog : Γ ⊢[PRAAx] bounded Dlog (A*D) one :=
    bound_congr (.eqRefl _) (.eqRefl _) (by ipra_ring)
      (cancel_lower Dlog P A one one D hLog (by ipra_pos) (by ipra_pos) hD hP hprod)
  exact transfer_unit Su Dlog (A*D) E hSu hlog close

/-- Forward counterpart of VerticalBoundAbstract.window_two_sided.
    Applicable to normalized foot data (Lam = 1) or to arbitrary charts.
    No positivity or real sign is needed for this algebraic estimate. -/
theorem forward_window_bound
    (W G Hp Hm lam C k Su St E1 E2 Bp Bm Bc Ku Lu Lt Lam : PTm n)
    (hW : Γ ⊢[PRAAx] canonical W)
    (hG : Γ ⊢[PRAAx] canonical G)
    (hHp : Γ ⊢[PRAAx] bounded Hp Bp one)
    (hHm : Γ ⊢[PRAAx] bounded Hm Bm one)
    (hC : Γ ⊢[PRAAx] bounded C Bc one)
    (hk : Γ ⊢[PRAAx] bounded k Ku one)
    (hSu : Γ ⊢[PRAAx] bounded Su Lu one)
    (hSt : Γ ⊢[PRAAx] bounded St Lt one)
    (hlam : Γ ⊢[PRAAx] bounded lam Lam one)
    (model : Γ ⊢[PRAAx] distanceBounded G (qsub C (qmul k (qsub Su St))) E2 one)
    (agree : Γ ⊢[PRAAx] distanceBounded W (qmul lam (qsub G (qsub Hp Hm))) E1 one) :
    Γ ⊢[PRAAx] bounded W (Lam*(Bc+Ku*(Lu+Lt)+E2+(Bp+Bm))+E1) one := by
  have hs := diff_unit Su St Lu Lt hSu hSt
  have hk' := product_unit k (qsub Su St) Ku (Lu+Lt) hk hs
  have hc := diff_unit C (qmul k (qsub Su St)) Bc (Ku*(Lu+Lt)) hC hk'
  have hg := transfer_unit G (qsub C (qmul k (qsub Su St))) (Bc+Ku*(Lu+Lt)) E2 hG hc model
  have hh := diff_unit Hp Hm Bp Bm hHp hHm
  have hf := diff_unit G (qsub Hp Hm) (Bc+Ku*(Lu+Lt)+E2) (Bp+Bm) hg hh
  have ha := product_unit lam (qsub G (qsub Hp Hm)) Lam (Bc+Ku*(Lu+Lt)+E2+(Bp+Bm)) hlam hf
  exact transfer_unit W (qmul lam (qsub G (qsub Hp Hm))) _ E1 hW ha agree

#print axioms transfer_unit
#print axioms root_modulus_of_log_margin
#print axioms forward_window_bound

end LeanProofs.IPRA.AnalyticNumberTheory.GRH.LandauOffAxisResearch
