import EnclosingTetrahedron.GapCap
import Mathlib.Analysis.SpecialFunctions.Log.Deriv

/-!
# A joint allowance for large column maxima

A unit gap product bounds the sum of the errors in a tangent-line
approximation to log. A second tangent bounds the loss on any one
entry of a column. Only that column's largest entry is needed.
-/

namespace EnclosingTetrahedron
noncomputable section

private lemma log_small :
    -(513 / 10000 : ℝ) ≤ Real.log (19/20) ∧ Real.log (19/20) ≤ -(41/800) := by
  have h := abs_le.mp (Real.abs_log_sub_add_sum_range_le
    (x := (1:ℝ)/20) (by norm_num) 4)
  norm_num [Finset.sum_range_succ] at h
  constructor <;> linarith

private lemma log_large : Real.log (3/2) ≤ (203:ℝ)/500 := by
  have h := (abs_le.mp (Real.abs_log_sub_add_sum_range_le
    (x := -(1:ℝ)/2) (by norm_num) 13)).2
  norm_num [Finset.sum_range_succ] at h
  linarith

private def cost (x : ℝ) : ℝ := 20/19*x - 1 - 41/800 - Real.log x

private lemma cost_nonneg {x : ℝ} (hx : 0 < x) : 0 ≤ cost x := by
  have h := Real.log_le_sub_one_of_pos (show 0 < x / (19/20) by positivity)
  rw [Real.log_div hx.ne' (by norm_num)] at h
  unfold cost
  linarith [log_small.2]

/-- The price paid when a star coefficient exceeds its baseline. -/
def gapLoss (c : ℝ) : ℝ :=
  if c ≤ 6/5 then 0 else (20/19 - 2/3)*c - 2287/5000

private lemma loss_le_cost {x : ℝ} (hx : 0 < x) : gapLoss x ≤ cost x := by
  unfold gapLoss
  split
  · exact cost_nonneg hx
  have h := Real.log_le_sub_one_of_pos (show 0 < x / (3/2) by positivity)
  rw [Real.log_div hx.ne' (by norm_num)] at h
  unfold cost
  linarith [log_large]

/-- Cap each column separately. The sum of the four losses is controlled
by S, even when no single uniform cap is sufficiently sharp. -/
theorem gap_loss_bound {G : Fin 4 → Fin 4 → ℝ} {S : ℝ} {a : Fin 4 → ℝ}
    (hg : ∀ i j, i ≠ j → 0 < G i j) (h0 : ∀ i, G i i = 0)
    (hs : ∀ i, ∑ j, G i j = S) (hp : 1 ≤ gapProduct G)
    (hu : S ≤ 783/250) (ha : ∀ i j, G j i ≤ a i) :
    ∃ c : Fin 4 → ℝ, (∀ i j, G j i ≤ c i) ∧
      (∀ i, 6/5 ≤ c i ∧ c i ≤ 2 ∧ (c i = 6/5 ∨ c i ≤ a i)) ∧
      ∑ i, gapLoss (c i) ≤ 4 * (20/19*S - 3*(1 + 41/800)) := by
  have hcap := (gap_cap_of_product (U := 783/250) (c := 2) hg h0 hs hp
    (by norm_num) (by norm_num) (by norm_num)).2 hu
  let E (i j : Fin 4) := if i = j then (0:ℝ) else cost (G i j)
  have hn (i j) : 0 ≤ E i j := by
    unfold E
    split
    · exact le_rfl
    next hij => exact cost_nonneg (hg i j hij)
  choose k _ hk using fun i => Finset.exists_max_image Finset.univ
    (fun j => G j i) Finset.univ_nonempty
  let c (i) := max (6/5) (G (k i) i)
  refine ⟨c, fun i j => (hk i j (Finset.mem_univ j)).trans (le_max_right _ _),
    fun i => ⟨le_max_left _ _, max_le (by norm_num) (hcap _ _), ?_⟩, ?_⟩
  · rcases le_total (G (k i) i) (6/5) with h | h
    · exact Or.inl (max_eq_left h)
    · exact Or.inr ((max_eq_right h).trans_le (ha i _))
  have col (i) : gapLoss (c i) ≤ ∑ j, E j i := by
    by_cases h : G (k i) i ≤ 6/5
    · rw [show c i = 6/5 from max_eq_left h, gapLoss, ite_eq_left le_rfl]
      exact Finset.sum_nonneg fun j _ => hn j i
    have hi : k i ≠ i := by
      intro he
      rw [he, h0] at h
      norm_num at h
    apply le_trans _ (Finset.single_le_sum (s := Finset.univ) (f := fun j => E j i)
      (fun j _ => hn j i) (Finset.mem_univ (k i)))
    rw [show c i = G (k i) i from max_eq_right (le_of_not_ge h)]
    simpa only [E, ite_eq_right hi] using loss_le_cost (hg _ _ hi)
  have row (i) : ∑ j, E i j = 20/19*S - 3*(1 + 41/800) -
      Real.log (∏ j ∈ Finset.univ.erase i, G i j) := by
    have hx := hs i
    rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i), h0, zero_add] at hx
    rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i), show E i i = 0 by simp [E],
      zero_add, Real.log_prod (fun j hj => (hg i j (Finset.mem_erase.mp hj).1.symm).ne')]
    have he : ∑ j ∈ Finset.univ.erase i, E i j =
        ∑ j ∈ Finset.univ.erase i, cost (G i j) :=
      Finset.sum_congr rfl fun j hj => ite_eq_right (Finset.mem_erase.mp hj).1.symm
    rw [he]
    simp only [cost, Finset.sum_sub_distrib, ← Finset.mul_sum, hx, Finset.sum_const]
    norm_num
    ring
  apply le_trans (Finset.sum_le_sum fun i _ => col i)
  rw [Finset.sum_comm]
  simp_rw [row]
  rw [Finset.sum_sub_distrib, ← Real.log_prod (fun i _ =>
    (Finset.prod_pos fun j hj => hg i j (Finset.mem_erase.mp hj).1.symm).ne')]
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
    Nat.cast_ofNat]
  exact sub_le_self _ (Real.log_nonneg hp)

end
end EnclosingTetrahedron
