import IPRADerivations.Analysis.RationalArithmetic.Complex.GaussianPositiveAxisBound
import IPRADerivations.Analysis.FiniteOperations.FiniteSums.GaussianPositiveRadiusFiniteSum

/-!
# A scalar upper cap for the nonnegative comparator suffices

Companion to the finite Landau continuation report, source revision
161683ec208cf08df64e35d3e159e0d74dd7407f.

STATUS: kernel-checked with Lean 4.32.0, compiler commit
8c9756b28d64dab099da31a4c09229a9e6a2ef35. Printed theorem dependencies
are propext, Classical.choice, and Quot.sound; no sorryAx or additional
axiom occurs. See the accompanying build logs.

The premise `up` is an upper bound on the WINDOW COMPARATOR itself.
An upper bound on the real part of the untwisted ROOT SUM does not supply it.
-/

set_option autoImplicit false

namespace LeanProofs.IPRA.AnalyticNumberTheory.GRH.PositiveWindowCap

open_ipra
open LeanProofs.IPRA.Analysis
open GaussianRationalHorner (canonical)
open GaussianRationalMetric (bounded)
open GaussianPositiveRealArithmetic (positive)
open GaussianPositiveRadiusFiniteSum (boundBy)
open RationalCubeMidpoint (fraction)

variable {n : Nat} {Γ : List (Fm PTm n)}

/-- A scalar upper bound on a nonnegative real comparator gives
the same modulus bound for every Gaussian rational it dominates. -/
theorem dominated_of_scalar_upper (z v A B : PTm n)
    (dom : Γ ⊢[PRAAx] boundBy z v)
    (hB : Γ ⊢[PRAAx] le one B)
    (up : Γ ⊢[PRAAx] RationalArgmin.rationalLE (fstT v) (fraction A B)) :
    Γ ⊢[PRAAx] bounded z A B := by
  have cleared := GaussianRationalMetric.comparison_to_cleared
    (fstT v) (fraction A B) (GaussianPositiveRealArithmetic.numerator (fstT v)) A
    (RationalSupMetric.denominatorOf (fstT v)) B
    (GaussianPositiveRealArithmetic.natural_representation (fstT v) dom.andE₁.andE₂)
    (RationalCubeMidpoint.fraction_represents A B hB) up
  exact GaussianCoefficientNameBounds.bounded_radius_mono _ _ _ _ _
    (RationalArgmin.denominator_positive _) hB
    (le_congr (mul_comm _ _) (.eqRefl _) cleared) dom.andE₂

/-- The form directly accepting the project's one-sided rational upper
predicate. Canonicality is unnecessary: the comparison is on values. -/
theorem dominated_of_upper (z v A B : PTm n)
    (dom : Γ ⊢[PRAAx] boundBy z v)
    (hB : Γ ⊢[PRAAx] le one B)
    (up : Γ ⊢[PRAAx] RationalValueBounds.upper (fstT v)
      (fstT (GaussianRationalHorner.qzero : PTm n)) A B) :
    Γ ⊢[PRAAx] bounded z A B :=
  GaussianRationalReciprocal.bound_congr (.eqRefl _) (by ipra_ring) (by ipra_ring)
    (GaussianPositiveRadiusFiniteSum.enlarge_radius z v
      (fstT (GaussianRationalHorner.qzero : PTm n)) zero one A B dom (le_refl one) hB
      (RationalGaussianRealPart.real_zero_represents one) up)

/-- Retain the comparator cap alongside the dominated value. This makes
explicit where the two-sided bound comes from: positivity is part of
`boundBy z v`, not a conclusion inferred from a one-sided root-sum bound. -/
theorem comparator_and_dominated (z v A B : PTm n)
    (dom : Γ ⊢[PRAAx] boundBy z v)
    (hc : Γ ⊢[PRAAx] canonical v)
    (hB : Γ ⊢[PRAAx] le one B)
    (up : Γ ⊢[PRAAx] RationalArgmin.rationalLE (fstT v) (fraction A B)) :
    Γ ⊢[PRAAx] bounded v A B ⋏ bounded z A B :=
  .andI ((GaussianPositiveAxisBound.bounded_iff_scalar_le v A B hc dom.andE₁ hB).iffMpr up)
    (dominated_of_scalar_upper z v A B dom hB up)

#print axioms dominated_of_scalar_upper
#print axioms dominated_of_upper
#print axioms comparator_and_dominated

end LeanProofs.IPRA.AnalyticNumberTheory.GRH.PositiveWindowCap
