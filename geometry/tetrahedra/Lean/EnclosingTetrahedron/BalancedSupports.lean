import EnclosingTetrahedron.Normalization

/-!
# Balanced half spaces in a minimum frame

The enclosing condition alone gives a cubic bound on the determinant. This form
covers redundant inequalities and does not require the offsets to be tight.
-/

open MeasureTheory Set
open scoped RealInnerProductSpace

namespace EnclosingTetrahedron

/-- In the normalization where the least enclosure has volume 72, the
slack volume formula gives the constant 6 × 72. -/
theorem balanced_slack_bound {K : Set (Rd 3)} (hmin : minEnclosingVol K = 72)
    (n : Fin 4 → Rd 3) (h : Fin 4 → ℝ) (hsum : ∑ i, n i = 0)
    (hencl : ∀ x ∈ K, ∀ i, ⟪n i, x⟫ ≤ h i) (hpos : 0 < ∑ i, h i) :
    432 * |(Matrix.of fun i j : Fin 3 => n i.castSucc j).det| ≤ (∑ i, h i) ^ 3 := by
  by_cases hd : (Matrix.of fun i j : Fin 3 => n i.castSucc j).det = 0
  · rw [hd, abs_zero, mul_zero]
    exact pow_nonneg hpos.le _
  obtain ⟨hT, hv⟩ := volume_slack_tetrahedron n h hsum hd hpos
  have hbb : BddBelow { v : ℝ | ∃ T, IsTetrahedron T ∧ K ⊆ T ∧ v = (volume T).toReal } :=
    ⟨0, by rintro _ ⟨_, _, _, rfl⟩; exact ENNReal.toReal_nonneg⟩
  have hle : 72 ≤ (volume {x | ∀ i, ⟪n i, x⟫ ≤ h i}).toReal := by
    rw [← hmin]
    exact csInf_le hbb ⟨_, hT, fun x hx => hencl x hx, rfl⟩
  rw [hv] at hle
  have := (le_div_iff₀ (mul_pos (by norm_num) (abs_pos.mpr hd))).mp hle
  linarith

end EnclosingTetrahedron
