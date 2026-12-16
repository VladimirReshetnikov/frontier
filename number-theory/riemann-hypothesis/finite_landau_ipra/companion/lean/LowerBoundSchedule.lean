import IPRADerivations.Core.Powers
import IPRADerivations.Core.OrderCertificates

/-!
# Lower-bound-only scheduling and a finite dyadic tail

Research companion, revision 161683ec208cf08df64e35d3e159e0d74dd7407f.
All conclusions below are object-language PRA derivations. In particular,
the variable-length geometric sum is proved by PRA quantifier-free induction.
No natural-number evaluation or standard-model soundness theorem is used.

STATUS: kernel-checked with Lean 4.32.0, compiler commit
8c9756b28d64dab099da31a4c09229a9e6a2ef35. The printed theorem dependencies
contain only propext, Classical.choice (where used), and Quot.sound;
no sorryAx or additional axiom occurs. See the accompanying build logs.

`binarySum N / 2^(K+N)` codes the finite dyadic tail
sum_{j=1}^N 2^(-K-j). The bound proved below has no factor N.
-/

set_option autoImplicit false

namespace LeanProofs.IPRA.FiniteLandauSchedule

open LeanProofs.ConciseIPRA
open Syn
open scoped Fm
open ConciseIPRA.PTm (app zero succ)
open LeanProofs.IPRA.PTm (num monus pred)

variable {n : Nat} {Γ : List (Fm PTm n)}
local notation "𝔞" t:max => Groth.ι (Q.mk Γ t)
private abbrev two : PTm n := succ (succ zero)

abbrev binaryBody : PTm 2 := pw two (var 0)
abbrev binarySum (N : PTm n) : PTm n := ap2 (sumF binaryBody) N zero

theorem binary_sum_zero : Γ ⊢[PRAAx] binarySum (zero : PTm n) ≐ zero :=
  sum_zero binaryBody zero

theorem binary_sum_succ (N : PTm n) :
    Γ ⊢[PRAAx] binarySum (succ N) ≐ binarySum N + pw two N := by
  simpa only [binaryBody, pw, subst_ap2, ConciseIPRA.PTm.subst_succ,
    ConciseIPRA.PTm.subst_zero, Syn.subst_var, Matrix.cons_val_zero]
    using sum_succ (Γ := Γ) binaryBody N zero

abbrev binarySumIdentity : Fm PTm 1 :=
  binarySum (var 0) + one ≐ pw two (var 0)

theorem binary_sum_identity_open : ([] : List (Fm PTm 1)) ⊢[PRAAx] binarySumIdentity := by
  refine ind _ trivial ?_ ?_
  · pw_subst
    apply deriveNat
    have hs := natEq (binary_sum_zero (Γ := []) (n := 0))
    have hp := natEq (pw_zero (Γ := []) (two : PTm 0))
    ipra_simps
    linear_combination hs - hp
  · pw_subst
    apply deriveNat
    have hi := natEq (Γ := [binarySumIdentity]) Prf.hyp0
    have hs := natEq (binary_sum_succ (Γ := [binarySumIdentity]) (var 0))
    have hp := natEq (pw_succ (Γ := [binarySumIdentity]) two (var 0))
    ipra_simps
    linear_combination hi + hs - hp

theorem binary_sum_identity (N : PTm n) :
    Γ ⊢[PRAAx] binarySum N + one ≐ pw two N := by
  have h := inst (Γ := Γ) binary_sum_identity_open (![N] : Fin 1 → PTm n)
  simpa only [binarySumIdentity, binarySum, Fm.subst_eq, PTm.subst_add, subst_ap2,
    Syn.subst_var, Matrix.cons_val_zero, ConciseIPRA.PTm.subst_zero,
    ConciseIPRA.PTm.subst_succ] using h

theorem binary_sum_below_power (N : PTm n) :
    Γ ⊢[PRAAx] le (binarySum N) (pw two N) :=
  le_congr (.eqRefl _) (binary_sum_identity N) (le_add_right (binarySum N) one)

/-- Cleared finite dyadic tail: `binarySum N / 2^(K+N) ≤ 1/2^K`.
The upper endpoint N can be arbitrarily large; the bound is independent of N. -/
theorem dyadic_tail_cleared (K N : PTm n) :
    Γ ⊢[PRAAx] le (pw two K * binarySum N) (pw two (K+N)) :=
  le_congr (.eqRefl _) (pw_add two K N).eqSymm
    (mul_le_mul_left (pw two K) (binary_sum_below_power N))

/-- A deliberately generous closed schedule, indexed by the number r of
remaining transitions. Use base=1024 for a 512-fold predecessor demand. -/
abbrev backwardDemand (base floor r : PTm n) : PTm n :=
  pw base r * succ floor

theorem backward_demand_floor (base floor r : PTm n)
    (hb : Γ ⊢[PRAAx] le one base) :
    Γ ⊢[PRAAx] le floor (backwardDemand base floor r) :=
  le_trans (le_succ_self floor)
    (le_congr (one_mul _) (.eqRefl _)
      (mul_le_mul_right (succ floor) (pw_one_le hb r)))

/-- Each earlier stage pays a 512-fold later demand plus the same fixed
overhead. This is an inequality of PRA terms, not a semantic recurrence. -/
theorem backward_demand_step (base floor r : PTm n)
    (hb : Γ ⊢[PRAAx] le (num 513) base) :
    Γ ⊢[PRAAx] le (num 512 * backwardDemand base floor r + floor)
      (backwardDemand base floor (succ r)) := by
  have hb1 : Γ ⊢[PRAAx] le one base :=
    le_trans (le_of_eq_add (d := num 512) (by ipra_ring)) hb
  have hf := backward_demand_floor base floor r hb1
  have step : Γ ⊢[PRAAx] backwardDemand base floor (succ r) ≐
      base * backwardDemand base floor r :=
    (congrMul (pw_succ base r) (.eqRefl _)).eqTrans (by ipra_ring)
  refine le_congr (.eqRefl _) step.eqSymm ?_
  ipra_le 𝔞 (backwardDemand base floor r) * sl hb + sl hf

private theorem sixty_four_power (p : PTm n) :
    Γ ⊢[PRAAx] pw (num 64) p ≐ pw two (num 6*p) :=
  ((congrAp2 powF (.eqRefl p) (pw_numeral (Γ := Γ) 2 6)).eqSymm).eqTrans
    (pw_pow two (num 6) p)

/-- With a geometric denominator 64^p, the demand cost 2^(5p+b+5)
leaves p bits of reserve. A ≤ 2^a and a+b+5 ≤ p are lower bounds only. -/
theorem geometric_gap_exact (A a b p : PTm n)
    (hA : Γ ⊢[PRAAx] le A (pw two a))
    (reserve : Γ ⊢[PRAAx] le (a+b+num 5) p) :
    Γ ⊢[PRAAx] le (A*pw two (num 5*p+b+num 5)) (pw (num 64) p) := by
  have exp : Γ ⊢[PRAAx] le (a+(num 5*p+b+num 5)) (num 6*p) := by
    ipra_le sl reserve
  have product : Γ ⊢[PRAAx] le (A*pw two (num 5*p+b+num 5))
      (pw two (a+(num 5*p+b+num 5))) :=
    le_congr (.eqRefl _) (pw_add two a (num 5*p+b+num 5)).eqSymm
      (mul_le_mul_right (pw two (num 5*p+b+num 5)) hA)
  exact le_trans product
    (le_congr (.eqRefl _) (sixty_four_power p).eqSymm
      (pw_le_pw_exp (le_succ_self one) exp))

/-- The quotient remainder costs four extra bits: if k ≤ 5p+4, then
p ≥ a+b+9 pays A*2^(k+b+5) with 64^p. In the analytic application
p is the actual d'+1=floor(k/5); its quotient identity remains separate. -/
theorem geometric_gap_remainder (A a b k p : PTm n)
    (hA : Γ ⊢[PRAAx] le A (pw two a))
    (hk : Γ ⊢[PRAAx] le k (num 5*p+num 4))
    (reserve : Γ ⊢[PRAAx] le (a+b+num 9) p) :
    Γ ⊢[PRAAx] le (A*pw two (k+b+num 5)) (pw (num 64) p) := by
  have exp : Γ ⊢[PRAAx] le (a+(k+b+num 5)) (num 6*p) := by
    ipra_le sl hk + sl reserve
  have product : Γ ⊢[PRAAx] le (A*pw two (k+b+num 5))
      (pw two (a+(k+b+num 5))) :=
    le_congr (.eqRefl _) (pw_add two a (k+b+num 5)).eqSymm
      (mul_le_mul_right (pw two (k+b+num 5)) hA)
  exact le_trans product
    (le_congr (.eqRefl _) (sixty_four_power p).eqSymm
      (pw_le_pw_exp (le_succ_self one) exp))

theorem geometric_gap_with_positive_factor (A a b k p e : PTm n)
    (hA : Γ ⊢[PRAAx] le A (pw two a))
    (hk : Γ ⊢[PRAAx] le k (num 5*p+num 4))
    (reserve : Γ ⊢[PRAAx] le (a+b+num 9) p)
    (he : Γ ⊢[PRAAx] le one e) :
    Γ ⊢[PRAAx] le (A*pw two (k+b+num 5)) (e*pw (num 64) p) :=
  le_trans (geometric_gap_remainder A a b k p hA hk reserve)
    (le_congr (one_mul _) (.eqRefl _) (mul_le_mul_right (pw (num 64) p) he))

/-- A strict join requirement and an independent real-precision floor can
both be met after the stage count T has been fixed. -/
abbrev realPrecision (floor base T demand : PTm n) : PTm n :=
  floor + succ (pw base T * demand)

theorem real_precision_floor (floor base T demand : PTm n) :
    Γ ⊢[PRAAx] le floor (realPrecision floor base T demand) :=
  le_add_right floor _

theorem real_precision_join (floor base T demand : PTm n) :
    Γ ⊢[PRAAx] lt (pw base T * demand) (realPrecision floor base T demand) :=
  le_add_left (succ (pw base T * demand)) floor

theorem real_precision_upward (floor base T demand P : PTm n)
    (hP : Γ ⊢[PRAAx] le (realPrecision floor base T demand) P) :
    Γ ⊢[PRAAx] le floor P ⋏ lt (pw base T * demand) P :=
  .andI (le_trans (real_precision_floor floor base T demand) hP)
    (le_trans (real_precision_join floor base T demand) hP)

/-- A later principal length can pay two unrelated already-fixed floors. -/
theorem final_length_two_floors (cover start slack : PTm n) :
    Γ ⊢[PRAAx] le cover (cover+start+slack) ⋏ le start (cover+start+slack) :=
  .andI (le_trans (le_add_right cover start) (le_add_right (cover+start) slack))
    (le_trans (le_add_left start cover) (le_add_right (cover+start) slack))

theorem finite_dyadic_tail_closed : ([] : List (Fm PTm 0)) ⊢[PRAAx]
    univ 2 (le (pw two (var 0) * binarySum (var 1)) (pw two (var 0+var 1))) :=
  closeUniv 2 (dyadic_tail_cleared (var 0) (var 1))

#print axioms binary_sum_identity_open
#print axioms dyadic_tail_cleared
#print axioms backward_demand_step
#print axioms geometric_gap_exact
#print axioms geometric_gap_remainder
#print axioms geometric_gap_with_positive_factor
#print axioms real_precision_upward
#print axioms final_length_two_floors
#print axioms finite_dyadic_tail_closed

end LeanProofs.IPRA.FiniteLandauSchedule
