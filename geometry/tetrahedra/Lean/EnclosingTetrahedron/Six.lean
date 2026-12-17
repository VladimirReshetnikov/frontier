import EnclosingTetrahedron.GapBound
import EnclosingTetrahedron.GapCap
import EnclosingTetrahedron.StarEstimates
import EnclosingTetrahedron.TiltedGapStars

/-!
# A factor below six from two choices of contact points

Use opposite supports when the opposite enclosure is sufficiently far
above the minimum. In the remaining cases we need
smaller gaps than those contacts guarantee. The joint optimum of T37
has product at least one and small row sums, so every entry is bounded.
Both systems feed the very same four determinant estimates.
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

/-- Improved normalized volume estimate from the two gap systems. -/
theorem normalized_lower_gap_stars : NormalizedLower (1129 / 250) := by
  intro K hc hv hp _ hm hu hA hAr
  by_cases hlarge : 1129 / 250 ≤ L_param K
  · exact hlarge.trans hAr
  obtain ⟨a, p, ha, hs, hy, hmem, he⟩ := heights hc hp hu
  have aux (q : Fin 4 → Rd 3) (hq : ∀ i, q i ∈ K)
      (hg : ∀ i j, i ≠ j → 0 ≤ gap q i j)
      (S : ℝ) (hrow : ∀ i, ∑ j, gap q i j = S)
      (c : Fin 4 → ℝ) (hcap : ∀ i j, gap q j i ≤ c i)
      (hb : ∃ d D, StarBudget a (L_param K) S c d D) :
      1129/250 ≤ (volume K).toReal / (8/3) := by
    obtain ⟨d, D, hd, hpos, hD, hlo⟩ := hb
    have hbound := GapStar.bound hc hp hm hy hs hrow (gap_self q) c d D hcap hd hpos hD
    linarith only [hlo.trans (hbound.trans (gap_support_sum hc hv hp hq hg))]
  by_cases h : 151/50 ≤ L_param K ∧ ((∀ i, a i ≤ 11/5) ∨ 25/8 ≤ L_param K)
  · have hrow (i) : ∑ j, gap p i j = L_param K := by
      rw [gap_row_sum]
      have hh : ∑ j, (1 - baryP j (p j)) = ∑ j, a j :=
        Finset.sum_congr rfl fun j _ => he j
      rw [Finset.sum_sub_distrib, hs] at hh
      norm_num at hh
      linarith
    refine aux p hmem ?_ _ hrow a ?_ (star_budget_direct ha hs h.1 (le_of_not_ge hlarge) h.2)
    · intro i j _
      unfold gap
      linarith [(hy _ (hmem i) j).2, he j]
    · intro i j
      unfold gap
      linarith [(hy _ (hmem j) i).1, he i]
  have hA' : L_param K ≤ 25 / 8 := by
    by_contra! hgt
    exact h ⟨by linarith, Or.inr hgt.le⟩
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
  obtain ⟨hS, hcap⟩ := gap_cap hg (gap_self q) hrow hprod
  by_cases hsmall : S ≤ 151 / 50
  · have hcap' := gap_cap_small hg (gap_self q) hrow hprod hsmall
    exact aux q hq (fun i j hij => (hg i j hij).le) S hrow _
      (fun i j => hcap' j i) (star_budget_small hs hA hA' hS)
  have hbig : 151 / 50 ≤ S := le_of_not_ge hsmall
  have hx : ∃ i, 11/5 ≤ a i := by
    by_contra! hx
    exact h ⟨hbig.trans hSA, Or.inl (fun i => (hx i).le)⟩
  have hb := star_budget_capped ha hs hA hA' hbig hSA hx
  refine aux q hq (fun i j hij => (hg i j hij).le) S hrow _ (fun i j => le_min ?_ ?_) hb
  · unfold gap
    linarith [(hy _ (hq j) i).1, (hy _ (hq i) i).2]
  exact hcap (hSA.trans hA') j i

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
