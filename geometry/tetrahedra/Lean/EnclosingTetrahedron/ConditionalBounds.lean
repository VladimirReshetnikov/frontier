import EnclosingTetrahedron.Normalization

/-!
# Passing from a normalized lower bound to an enclosure ratio

In the library convention the inner tetrahedron has volume 8/3 and a
minimum enclosure has volume 72. The ratio 27/r is invariant under the
change of length unit used in T55--T58. Each theorem below states its
remaining hypotheses explicitly.
-/

open MeasureTheory Set
namespace EnclosingTetrahedron
noncomputable section

/-- A lower bound on volume in every minimum frame. -/
def NormalizedLower (R : ℝ) : Prop :=
  ∀ K : Set (Rd 3), IsCompact K → Convex ℝ K → P_tet ⊆ K → K ⊆ S_tet →
    minEnclosingVol K = 72 → (∀ i : Fin 4, supportFun K (vertP i) = 3) →
    3 ≤ L_param K → L_param K ≤ (volume K).toReal / (8 / 3) →
    R ≤ (volume K).toReal / (8 / 3)

theorem of_normalized {R : ℝ} (hR : 0 < R) (lower : NormalizedLower R)
    {K : Set (Rd 3)} (hc : IsCompact K) (hv : Convex ℝ K)
    (hi : (interior K).Nonempty) :
    minEnclosingVol K ≤ (27 / R) * (volume K).toReal := by
  obtain ⟨J, jc, jv, pj, js, jm, eq, hs, hL, hLr⟩ := exists_normalized_body hc hv hi
  have hl := lower J jc jv pj js jm hs hL hLr
  have hvol : 0 < (volume K).toReal := by
    obtain ⟨c, hc'⟩ := hi
    obtain ⟨r, hr, hb⟩ := Metric.isOpen_iff.mp isOpen_interior c hc'
    exact ENNReal.toReal_pos
      ((Metric.measure_ball_pos volume c hr).trans_le (measure_mono (hb.trans interior_subset))).ne'
      hc.measure_lt_top.ne
  rw [← div_le_iff₀ hvol, eq]
  exact div_le_div_of_nonneg_left (by norm_num) hR hl

theorem six_of_normalized (h : NormalizedLower (9 / 2))
    {K : Set (Rd 3)} (hc : IsCompact K) (hv : Convex ℝ K)
    (hi : (interior K).Nonempty) :
    minEnclosingVol K ≤ 6 * (volume K).toReal := by
  convert of_normalized (by norm_num) h hc hv hi using 1
  norm_num

theorem t57_of_normalized (h : NormalizedLower (22119081752 / 2^32))
    {K : Set (Rd 3)} (hc : IsCompact K) (hv : Convex ℝ K)
    (hi : (interior K).Nonempty) :
    minEnclosingVol K ≤ (14495514624 / 2764885219 : ℝ) * (volume K).toReal := by
  convert of_normalized (by norm_num) h hc hv hi using 1
  norm_num

theorem t58_of_normalized (h : NormalizedLower (11059540903 / 2^31))
    {K : Set (Rd 3)} (hc : IsCompact K) (hv : Convex ℝ K)
    (hi : (interior K).Nonempty) :
    minEnclosingVol K ≤ (57982058496 / 11059540903 : ℝ) * (volume K).toReal := by
  convert of_normalized (by norm_num) h hc hv hi using 1
  norm_num

/-- Separate the determinant of an inscribed image from the numerical
test on its shape. The cubic inequality avoids computing a cube root. -/
theorem first_pass_scale {a δ F r : ℝ} (ha : 0 < a) (hdet : 1 ≤ a ^ 3 * δ)
    (hmixed : a * F ≤ r) (hcheck : 729 * δ ≤ 8 * F ^ 3) : 9 / 2 ≤ r := by
  have hm := mul_le_mul_of_nonneg_left hcheck (pow_nonneg ha.le 3)
  have hh : (9 / 2 : ℝ) ^ 3 ≤ (a * F) ^ 3 := by
    rw [mul_pow]
    linarith only [hm, hdet]
  exact ((show Odd 3 from ⟨1, rfl⟩).pow_le_pow.mp hh).trans hmixed

end
end EnclosingTetrahedron
