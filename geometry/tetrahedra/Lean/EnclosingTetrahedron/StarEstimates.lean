import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic

/-!
# Rational star estimates for the enclosure bound

For the contacts with the opposite supporting planes, use the actual heights
`a i` as the star coefficients. A small tilt `d i` keeps the determinant
away from zero when a single height is large. Near the minimum opposite
scale the joint gap maximizer permits capping the coefficients at 39/20
or even using the constant 27/20 when its row sum is small.

All determinant comparisons below are cubed. The scalar arguments use
polynomial identities and order inequalities over the reals.
-/

namespace EnclosingTetrahedron
noncomputable section

/-- Sufficient conditions for the four star inequalities to give twice the
normalized volume at least 1129/125. Here `D` gives lower bounds for the four
support sums, `c` the coefficients of the stars, and `d` the extra tilts. -/
def StarBudget (a : Fin 4 → ℝ) (A S : ℝ) (c d D : Fin 4 → ℝ) : Prop :=
  (∀ i, 0 ≤ d i) ∧ (∀ i, 0 ≤ S - c i + d i) ∧
  (∀ i, (D i)^3 ≤ 27 * (c i)^2 * (S - c i + d i)) ∧
  1129/125 ≤ S * (A - 3) + ∑ i, (c i * (a i - A) - d i * a i + D i)

private def target (A x : ℝ) : ℝ := 4 * x + 3/4 + (A - 3)/2 - x^2 + 1/125

private lemma cube_le_cube {x y : ℝ} (h : x ≤ y) : x^3 ≤ y^3 :=
  (show Odd (3 : ℕ) from ⟨1, rfl⟩).strictMono_pow.monotone h

/-- Center the difference of cubes at x = 3/2. The remaining quartic factor
is at least 5 to the left of the center and nonnegative to the right. -/
private lemma small_height {x : ℝ} (h : 1 ≤ x) (h' : x ≤ 11/5) :
    target (151/50) x ^ 3 ≤ 27 * x^2 * (151/50 - x) := by
  let t := x - 3/2
  have hl : -1/2 ≤ t := by unfold t; linarith
  have hu : t ≤ 7/10 := by unfold t; linarith
  let Q := t^4 - (3*t + 5277/500)*t^2 - 223/250*t + 1930743/250000
  have hp : 0 ≤ t^2*Q + 283257/250000*t + 14640021/125000000 := by
    rcases le_total t 0 with ht | ht
    · have hb : 5 ≤ Q := by
        have ht2 : t^2 ≤ 1/4 := by nlinarith
        unfold Q
        linarith only [mul_nonpos_of_nonpos_of_nonneg ht (sq_nonneg t), ht2, ht,
          sq_nonneg (t^2)]
      linarith only [mul_le_mul_of_nonneg_left hb (sq_nonneg t), ht, sq_nonneg (t + 3/25)]
    · have hb : 0 ≤ Q := by
        have ht2 : t^2 ≤ 49/100 := by nlinarith
        unfold Q
        linarith only [mul_le_mul_of_nonneg_right hu (sq_nonneg t), ht2, hu, sq_nonneg (t^2)]
      linarith only [mul_nonneg (sq_nonneg t) hb, ht]
  unfold Q t at hp
  unfold target
  linarith only [hp]

/-- Once the cubed inequality holds at B, it propagates to every larger A
in the needed interval. -/
private lemma raise_scale {x A B : ℝ} (hx : 1 ≤ x) (hx' : x ≤ 3)
    (hB : 151/50 ≤ B) (hBA : B ≤ A) (hA : A ≤ 1129/250) (h : B = 151/50 ∨ 2 ≤ x)
    (hbase : target B x ^ 3 ≤ 27 * x^2 * (B - x)) :
    target A x ^ 3 ≤ 27 * x^2 * (A - x) := by
  have h0 : 0 ≤ target B x := by unfold target; nlinarith
  have h1 : target B x ≤ target A x := by unfold target; linarith
  have h2 : target A x ≤ 23/5*x := by unfold target; nlinarith
  have h3 : target B x ≤ 19/5*x := by
    unfold target
    rcases h with rfl | h <;> nlinarith
  have hcoef : 0 ≤ 54*x^2 - (target A x ^ 2 + target A x * target B x + target B x ^ 2) := by
    linarith only [pow_le_pow_left₀ (h0.trans h1) h2 2, pow_le_pow_left₀ h0 h3 2,
      mul_le_mul h2 h3 h0 ((h0.trans h1).trans h2), sq_nonneg x]
  have hm := mul_nonneg (sub_nonneg.mpr hBA) hcoef
  unfold target at *
  linarith only [hm, hbase]

/-- The tilted estimate with the fourth coefficient fixed at 2/3. -/
private lemma fixed_tilt {A x : ℝ} (hA : 25/8 ≤ A) (hx : 11/5 ≤ x) (hx' : x ≤ 3) :
    (target A x + (x + 2/3 - A)*x)^3 ≤ 27*x^2*(2/3) := by
  have h : target A x + (x + 2/3 - A)*x ≤ 37/24*x + 33/40 := by
    unfold target
    nlinarith only [mul_nonneg (sub_nonneg.mpr hA) (show 0 ≤ x - 1/2 by linarith)]
  apply le_trans (cube_le_cube h)
  have hp : 0 ≤ 1266325*x^2 - 388860*x - 78669 := by nlinarith
  linarith only [mul_nonneg (sub_nonneg.mpr hx') hp]

/-- At A = 25/8 the untilted inequality still holds through x = A - 2/3.
Use an affine upper bound on the target, which is a concave quadratic. -/
private lemma transition {x : ℝ} (hx : 11/5 ≤ x) (hx' : x ≤ 59/24) :
    target (25/8) x ^ 3 ≤ 27*x^2*(25/8 - x) := by
  have ht : target (25/8) x ≤ 17/3 - 2/5*x := by
    unfold target
    linarith only [sq_nonneg (x - 11/5)]
  have ht' : target (25/8) x ≤ 24/5 := by linarith
  have h0 : 0 ≤ target (25/8) x := by unfold target; nlinarith
  have hm : 1 ≤ x^2 - 2/3*x - 59/36 := by nlinarith
  linarith only [mul_le_mul_of_nonneg_right (pow_le_pow_left₀ h0 ht' 2) h0, ht, hx',
    mul_le_mul_of_nonneg_left hm (sub_nonneg.mpr hx')]

private lemma direct_row {A x : ℝ} (hx : 1 ≤ x) (hx' : x ≤ 3)
    (hA : 151/50 ≤ A) (hA' : A ≤ 1129/250) (h : x ≤ 11/5 ∨ 25/8 ≤ A) :
    ∃ d : ℝ, 0 ≤ d ∧ (target A x + d*x)^3 ≤ 27*x^2*(A - x + d) := by
  by_cases hsmall : x ≤ 11/5
  · refine ⟨0, le_rfl, ?_⟩
    simpa only [zero_mul, add_zero] using
      raise_scale hx hx' le_rfl hA hA' (Or.inl rfl) (small_height hx hsmall)
  have hx2 : 11/5 ≤ x := le_of_not_ge hsmall
  have hb := h.resolve_left hsmall
  by_cases htilt : A ≤ x + 2/3
  · refine ⟨x + 2/3 - A, sub_nonneg.mpr htilt, ?_⟩
    rw [show A - x + (x + 2/3 - A) = 2/3 by ring]
    exact fixed_tilt hb hx2 hx'
  refine ⟨0, le_rfl, ?_⟩
  rw [zero_mul, add_zero, add_zero]
  rcases le_total x (59/24) with hxl | hxr
  · exact raise_scale hx hx' (by norm_num) hb hA' (Or.inr (by linarith)) (transition hx2 hxl)
  · apply raise_scale hx hx' (B := x + 2/3) (by linarith) (by linarith) hA' (Or.inr (by linarith))
    simpa only [sub_self, zero_mul, add_zero, add_sub_cancel_left] using
      fixed_tilt (A := x + 2/3) (by linarith) hx2 hx'

/-- The opposite contacts suffice when every height is moderate or the
opposite enclosure is sufficiently large. -/
theorem star_budget_direct {a : Fin 4 → ℝ} {A : ℝ}
    (ha : ∀ i, 1 ≤ a i ∧ a i ≤ 3) (hs : ∑ i, a i = A + 3)
    (hA : 151 / 50 ≤ A) (hA' : A ≤ 1129 / 250) (h : (∀ i, a i ≤ 11 / 5) ∨ 25 / 8 ≤ A) :
    ∃ d D, StarBudget a A A a d D := by
  choose d hd hD using fun i =>
    direct_row (ha i).1 (ha i).2 hA hA' (h.imp_left fun hall => hall i)
  refine ⟨d, fun i => target A (a i) + d i * a i, hd, fun i =>
    add_nonneg (sub_nonneg.mpr ((ha i).2.trans (by linarith))) (hd i), hD, ?_⟩
  have he (i : Fin 4) :
      a i * (a i - A) - d i * a i + (target A (a i) + d i * a i) =
        (4 - A)*a i + (3/4 + (A - 3)/2 + 1/125) := by unfold target; ring
  simp_rw [he]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, hs, Finset.sum_const]
  simp only [Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, Nat.cast_ofNat]
  linarith

private def cappedTarget (x : ℝ) : ℝ := if x ≤ 39/20 then target (151/50) x else 239/50

private lemma capped_row {x S : ℝ} (hx : 1 ≤ x) (hS : 151/50 ≤ S) :
    cappedTarget x ^ 3 ≤ 27 * (min x (39/20))^2 * (S - min x (39/20)) := by
  unfold cappedTarget
  split
  next h =>
    rw [min_eq_left h]
    exact (small_height hx (by linarith)).trans
      (mul_le_mul_of_nonneg_left (sub_le_sub_right hS _) (by positivity))
  next h =>
    rw [min_eq_right (le_of_not_ge h)]
    linarith

/-- Near the minimum opposite scale the joint maximizer permits the cap.
One height at least 11/5 contributes 27/100 beyond the linear estimate,
which covers the entire possible loss of at most 15/64. -/
theorem star_budget_capped {a : Fin 4 → ℝ} {A S : ℝ}
    (ha : ∀ i, 1 ≤ a i ∧ a i ≤ 3) (hs : ∑ i, a i = A + 3)
    (hA : 3 ≤ A) (hA' : A ≤ 25 / 8) (hS : 151/50 ≤ S) (_hSA : S ≤ A)
    (h : ∃ i, 11 / 5 ≤ a i) :
    ∃ d D, StarBudget a A S (fun i => min (a i) (39 / 20)) d D := by
  obtain ⟨k, hk⟩ := h
  let c (i : Fin 4) := min (a i) (39/20)
  refine ⟨fun _ => 0, fun i => cappedTarget (a i), fun _ => le_rfl,
    fun i => by linarith [min_le_right (a i) (39/20)],
    fun i => by simpa only [add_zero] using capped_row (ha i).1 hS, ?_⟩
  have hc (i : Fin 4) : c i ≤ a i - (if i = k then 1/4 else 0) := by
    by_cases hi : i = k
    · subst i
      rw [if_pos rfl]
      exact (min_le_right _ _).trans (by linarith)
    · rw [if_neg hi, sub_zero]
      exact min_le_left _ _
  have hc_sum := Finset.sum_le_sum (s := Finset.univ) fun i _ => hc i
  rw [Finset.sum_sub_distrib, hs] at hc_sum
  simp only [Finset.sum_ite_eq', Finset.mem_univ, if_true] at hc_sum
  have hr (i : Fin 4) :
      a i + 3/4 + (if i = k then 27/100 else 0) - (A - 3)*c i ≤
        c i*(a i - A) - 0*a i + cappedTarget (a i) := by
    unfold cappedTarget c
    by_cases hi : a i ≤ 39/20
    · rw [if_pos hi]
      have hne : i ≠ k := by rintro rfl; linarith
      rw [min_eq_left hi, if_neg hne]
      unfold target
      linarith
    · rw [if_neg hi, min_eq_right (le_of_not_ge hi)]
      split
      next he => subst i; linarith
      next => linarith
  have hr_sum := Finset.sum_le_sum (s := Finset.univ) fun i _ => hr i
  rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_add_distrib, hs,
    ← Finset.mul_sum, Finset.sum_const] at hr_sum
  simp only [Finset.sum_ite_eq', Finset.mem_univ, if_true, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul, Nat.cast_ofNat] at hr_sum
  have h1 : ∑ i, c i - S - 1 ≤ 15/8 := by linarith only [hc_sum, hA', hS]
  have h2 := mul_le_mul_of_nonneg_left h1 (sub_nonneg.mpr hA)
  linarith only [h2, hA', hr_sum]

/-- The smallest row sums permit a single coefficient for all four stars. -/
theorem star_budget_small {a : Fin 4 → ℝ} {A S : ℝ}
    (hs : ∑ i, a i = A + 3) (hA : 3 ≤ A) (hA' : A ≤ 25/8) (hS : 3 ≤ S) :
    ∃ d D, StarBudget a A S (fun _ => 27/20) d D := by
  refine ⟨fun _ => 0, fun _ => 108/25, fun _ => le_rfl, fun _ => by linarith,
    fun _ => by linarith, ?_⟩
  simp only [zero_mul, sub_zero, Finset.sum_add_distrib, ← Finset.mul_sum,
    Finset.sum_sub_distrib, hs, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
    nsmul_eq_mul, Nat.cast_ofNat]
  linarith only [hA', mul_le_mul_of_nonneg_right hS (sub_nonneg.mpr hA)]

end
end EnclosingTetrahedron
