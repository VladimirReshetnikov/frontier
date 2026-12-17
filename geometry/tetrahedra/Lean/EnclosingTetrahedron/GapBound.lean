import EnclosingTetrahedron.ConditionalBounds
import EnclosingTetrahedron.EdgeProjections
import EnclosingTetrahedron.GapCorners
import EnclosingTetrahedron.GapTangent

/-!
# The analytic gap-product bound of T37

The joint maximizer supplies the tangent tetrahedron. Its determinant
bounds the product of the twelve directed gaps from below. A triangle of
large weight then forces a large volume via the six-support inequality.
-/

open MeasureTheory Set
open scoped RealInnerProductSpace

namespace EnclosingTetrahedron

theorem gap_support_sum {K : Set (Rd 3)} (hc : IsCompact K) (hv : Convex ℝ K)
    (hp : P_tet ⊆ K) {q : Fin 4 → Rd 3} (hq : ∀ i, q i ∈ K)
    (hg : ∀ i j, i ≠ j → 0 ≤ gap q i j) :
    ∑ i, ∑ j, supportFun K ((-gap q i j / 4) • vertP i + (-gap q j i / 4) • vertP j) ≤
      2 * ((volume K).toReal / (8/3)) := by
  have he (i j) : ⟪vertP j, q i - q j⟫ / 4 = gap q i j := by
    rw [inner_sub_right]
    unfold gap baryP
    ring
  have h := edge_support_sum_le_of_nonneg K q hc hv hp hq
    (fun i j hij => by rw [he]; exact hg i j hij)
  simpa only [he, mul_div_assoc] using h

/-- The analytic part of T37 gives r³ ≥ 54 before any subdivision. -/
theorem normalized_gap_cube {K : Set (Rd 3)} (hc : IsCompact K) (hv : Convex ℝ K)
    (hp : P_tet ⊆ K) (hm : minEnclosingVol K = 72)
    (hr : 0 < (volume K).toReal / (8/3)) : 54 ≤ ((volume K).toReal / (8/3)) ^ 3 := by
  obtain ⟨q, hq, hg, ht⟩ := exists_gap_tangent hc hv hp
  exact gap_corner_bound hc hm hg (gapProduct_ge_one hg (gapDet_le hm ht)) hr
    (gap_support_sum hc hv hp hq (fun i j hij => (hg i j hij).le))

/-- The factor 9/∛2 of T37, Sections 2–4. -/
theorem enclosing_tetrahedron_bound_gap_product {K : Set (Rd 3)} (hc : IsCompact K)
    (hv : Convex ℝ K) (hi : (interior K).Nonempty) :
    minEnclosingVol K ≤ (9 / (2 : ℝ) ^ ((3 : ℝ)⁻¹)) * (volume K).toReal := by
  have h : NormalizedLower (3 * (2 : ℝ) ^ ((3 : ℝ)⁻¹)) := by
    intro J hjc hjv hp _ hm _ hL hLr
    have hb := normalized_gap_cube hjc hjv hp hm (by linarith)
    have hcub : ((2 : ℝ) ^ ((3 : ℝ)⁻¹)) ^ 3 = 2 := by
      simpa using Real.rpow_inv_natCast_pow (by norm_num : (0 : ℝ) ≤ 2) (by decide : (3 : ℕ) ≠ 0)
    apply (show Odd 3 from ⟨1, rfl⟩).pow_le_pow.mp
    rw [mul_pow, hcub]
    linarith
  have hh := of_normalized (by positivity) h hc hv hi
  convert hh using 1
  ring

end EnclosingTetrahedron
