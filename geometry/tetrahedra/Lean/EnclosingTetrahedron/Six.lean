import EnclosingTetrahedron.GapBound
import EnclosingTetrahedron.GapLoss
import EnclosingTetrahedron.StarEstimates
import EnclosingTetrahedron.TiltedGapStars

/-!
# A factor below six from two choices of contact points

At opposite scale at least 783/250, use opposite supports. Below this
threshold, approximate log by two tangents at the joint gap maximizer.
The resulting bound controls all four column maxima together.
-/

open MeasureTheory Set
open scoped RealInnerProductSpace

namespace EnclosingTetrahedron
noncomputable section

private theorem heights {K : Set (Rd 3)} (hc : IsCompact K) (hp : P_tet ⊆ K)
    (hu : ∀ i, supportFun K (vertP i) = 3) :
    ∃ (a : Fin 4 → ℝ) (p : Fin 4 → Rd 3),
      (∀ i, 1 ≤ a i ∧ a i ≤ 3) ∧ (∑ i, a i = L_param K + 3) ∧
      (∀ x ∈ K, ∀ i, 0 ≤ 1 - baryP i x ∧ 1 - baryP i x ≤ a i) ∧
      (∀ i, p i ∈ K) ∧ (∀ i, 1 - baryP i (p i) = a i) := by
  let a := fun i => (3 + supportFun K (-vertP i)) / 4
  choose p hmem he using fun i =>
    exists_mem_inner_eq_supportFun hc ⟨0, hp zero_mem_P_tet⟩ (-vertP i)
  have heq (i) : 1 - baryP i (p i) = a i := by
    have h := he i
    rw [inner_neg_left] at h
    unfold a baryP
    linarith
  have hbound (x) (hx : x ∈ K) (i) : 0 ≤ 1 - baryP i x ∧ 1 - baryP i x ≤ a i := by
    have h := inner_le_supportFun hc hx (-vertP i)
    rw [inner_neg_left] at h
    have h' := inner_le_supportFun hc hx (vertP i)
    rw [hu] at h'
    unfold a baryP
    constructor <;> linarith
  refine ⟨a, p, ?_, ?_, hbound, hmem, heq⟩
  · intro i
    have hlo := supportFun_mono hc ⟨0, zero_mem_P_tet⟩ hp (-vertP i)
    rw [P_tet_supportFun_neg_vertP] at hlo
    constructor
    · unfold a
      linarith
    rw [← heq]
    have hb := Finset.single_le_sum (s := Finset.univ) (f := fun j => 1 - baryP j (p i))
      (fun j _ => (hbound _ (hmem i) j).1) (Finset.mem_univ i)
    rw [Finset.sum_sub_distrib, sum_baryP] at hb
    norm_num at hb
    linarith
  · simp only [a, L_param, ← Finset.sum_div, Finset.sum_add_distrib, Finset.sum_const,
      Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, Nat.cast_ofNat]
    ring

/-- Combine the column losses with the four determinant bounds.
The total price is a quadratic in the excess row sum S - 3. -/
private theorem joint_stars {a c : Fin 4 → ℝ} {A S : ℝ}
    (hs : ∑ i, a i = A + 3) (hA : A ≤ 783/250) (hS : 3 ≤ S) (hSA : S ≤ A)
    (hc : ∀ i, 6/5 ≤ c i ∧ c i ≤ 2 ∧ (c i = 6/5 ∨ c i ≤ a i))
    (hl : ∑ i, gapLoss (c i) ≤ 4 * (20/19*S - 3*(1 + 41/800))) :
    ∃ d D : Fin 4 → ℝ, (∀ i, 0 ≤ d i) ∧ (∀ i, 0 ≤ S - c i + d i) ∧
      (∀ i, (D i)^3 ≤ 27 * (c i)^2 * (S - c i + d i)) ∧
      229/25 ≤ S * (A - 3) + ∑ i, (c i * (a i - A) - d i * a i + D i) := by
  let s := S - 3
  have h0 : 0 ≤ s := sub_nonneg.mpr hS
  have h1 : s ≤ 33/250 := by unfold s; linarith
  let w := 23/25 - 7/4*s
  let B := 103/25 + 37/50*s
  let D (i) := B + (c i - 6/5)*(783/250-c i) - w * gapLoss (c i)
  refine ⟨fun _ => 0, D, fun _ => le_rfl, fun i => by linarith [(hc i).2.1], ?_, ?_⟩
  · intro i
    obtain ⟨hx, hu, _⟩ := hc i
    rw [add_zero, show S - c i = 3+s-c i by unfold s; ring]
    unfold D gapLoss
    split
    next he =>
      rw [le_antisymm he hx, sub_self, zero_mul, add_zero, mul_zero, sub_zero]
      exact baseline_cube h0 h1
    next => exact joint_cube h0 h1 hx hu
  have row (i) : 6/5*(a i - A) + B - w * gapLoss (c i) ≤
      c i * (a i - A) - 0 * a i + D i := by
    unfold D
    obtain ⟨hx, _, he | he⟩ := hc i
    · rw [he]
      linarith
    · linarith only [mul_nonneg (sub_nonneg.mpr hx)
        (show 0 ≤ a i - c i + (783/250 - A) by linarith)]
  have tot := Finset.sum_le_sum (s := Finset.univ) fun i _ => row i
  rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
    Finset.sum_sub_distrib, hs] at tot
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
    Nat.cast_ofNat] at tot
  have cost := mul_le_mul_of_nonneg_left hl (show 0 ≤ w by unfold w; linarith)
  have worst := mul_nonneg (sub_nonneg.mpr hA) (show 0 ≤ 3/5 - s by linarith)
  have sq := sq_nonneg (s - 1/20)
  unfold B w s at *
  linarith only [tot, cost, worst, sq, h1, h0]

/-- Improved normalized volume estimate from the two gap systems. -/
theorem normalized_lower_joint_stars : NormalizedLower (229 / 50) := by
  intro K hc hv hp _ hm hu hA hAr
  by_cases hlarge : 229 / 50 ≤ L_param K
  · exact hlarge.trans hAr
  obtain ⟨a, p, ha, hs, hy, hmem, he⟩ := heights hc hp hu
  have aux (q : Fin 4 → Rd 3) (hq : ∀ i, q i ∈ K)
      (hg : ∀ i j, i ≠ j → 0 ≤ gap q i j)
      (S : ℝ) (hrow : ∀ i, ∑ j, gap q i j = S)
      (c : Fin 4 → ℝ) (hcap : ∀ i j, gap q j i ≤ c i)
      (hb : ∃ d D : Fin 4 → ℝ, (∀ i, 0 ≤ d i) ∧ (∀ i, 0 ≤ S - c i + d i) ∧
        (∀ i, (D i)^3 ≤ 27 * (c i)^2 * (S - c i + d i)) ∧
        229/25 ≤ S * (L_param K - 3) +
          ∑ i, (c i * (a i - L_param K) - d i * a i + D i)) :
      229/50 ≤ (volume K).toReal / (8/3) := by
    obtain ⟨d, D, hd, hpos, hD, hlo⟩ := hb
    have hbound := GapStar.bound hc hp hm hy hs hrow (gap_self q) c d D hcap hd hpos hD
    linarith only [hlo.trans (hbound.trans (gap_support_sum hc hv hp hq hg))]
  by_cases h : 783/250 ≤ L_param K
  · have hrow (i) : ∑ j, gap p i j = L_param K := by
      rw [gap_row_sum]
      have hh : ∑ j, (1 - baryP j (p j)) = ∑ j, a j :=
        Finset.sum_congr rfl fun j _ => he j
      rw [Finset.sum_sub_distrib, hs] at hh
      norm_num at hh
      linarith
    refine aux p hmem ?_ _ hrow a ?_ (direct_stars ha hs h (le_of_not_ge hlarge))
    · intro i j _
      unfold gap
      linarith [(hy _ (hmem i) j).2, he j]
    · intro i j
      unfold gap
      linarith [(hy _ (hmem j) i).1, he i]
  have hA' : L_param K ≤ 783/250 := le_of_not_ge h
  obtain ⟨q, hq, hg, ht⟩ := exists_gap_tangent hc hv hp
  have hprod := gapProduct_ge_one hg (gapDet_le hm ht)
  let S := 1 - ∑ i, baryP i (q i)
  have hrow (i) : ∑ j, gap q i j = S := gap_row_sum q i
  have hSA : S ≤ L_param K := by
    have hh := Finset.sum_le_sum (s := Finset.univ) fun i _ => (hy _ (hq i) i).2
    rw [Finset.sum_sub_distrib, hs] at hh
    norm_num at hh
    unfold S
    linarith
  have hS := (gap_cap hg (gap_self q) hrow hprod).1
  have hcol (i j) : gap q j i ≤ a i := by
    unfold gap
    linarith [(hy _ (hq j) i).1, (hy _ (hq i) i).2]
  obtain ⟨c, hcap, hc', hl⟩ := gap_loss_bound hg (gap_self q) hrow hprod (hSA.trans hA') hcol
  exact aux q hq (fun i j hij => (hg i j hij).le) S hrow c hcap
    (joint_stars hs hA' hS hSA hc' hl)

/-- Joint control of the column maxima gives a ratio at most 1350/229. -/
theorem enclosing_tetrahedron_bound_joint_stars {K : Set (Rd 3)} (hc : IsCompact K)
    (hv : Convex ℝ K) (hi : (interior K).Nonempty) :
    minEnclosingVol K ≤ (1350/229 : ℝ) * (volume K).toReal := by
  convert of_normalized (by norm_num) normalized_lower_joint_stars hc hv hi using 1
  norm_num

theorem normalized_lower_gap_stars : NormalizedLower (1129/250) := by
  intro K hc hv hp hsub hm hu hA hAr
  exact le_trans (by norm_num) (normalized_lower_joint_stars K hc hv hp hsub hm hu hA hAr)

/-- The two choices of contact points give a ratio at most 6750/1129. -/
theorem enclosing_tetrahedron_bound_gap_stars {K : Set (Rd 3)} (hc : IsCompact K)
    (hv : Convex ℝ K) (hi : (interior K).Nonempty) :
    minEnclosingVol K ≤ (6750/1129 : ℝ) * (volume K).toReal := by
  convert of_normalized (by norm_num) normalized_lower_gap_stars hc hv hi using 1
  norm_num

theorem normalized_lower_nine_halves : NormalizedLower (9 / 2) := by
  intro K hc hv hp hsub hm hu hA hAr
  exact le_trans (by norm_num) (normalized_lower_gap_stars K hc hv hp hsub hm hu hA hAr)

/-- Every three-dimensional convex body admits an enclosing tetrahedron
of volume at most six times its own volume. -/
theorem enclosing_tetrahedron_bound_six {K : Set (Rd 3)} (hc : IsCompact K)
    (hv : Convex ℝ K) (hi : (interior K).Nonempty) :
    minEnclosingVol K ≤ 6 * (volume K).toReal :=
  six_of_normalized normalized_lower_nine_halves hc hv hi

end
end EnclosingTetrahedron
