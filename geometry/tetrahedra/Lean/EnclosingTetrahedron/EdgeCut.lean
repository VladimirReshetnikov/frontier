import EnclosingTetrahedron.HullRep

/-!
# A truncated tetrahedron for measuring one normal arc

The cut zⱼ + t zᵢ ≥ t moves only one of the six open normal arcs.
We give the half spaces of its Minkowski sum with P explicitly, by
splitting a point of the sum in barycentric coordinates.
-/

open Set Topology
open scoped RealInnerProductSpace Pointwise

namespace EnclosingTetrahedron
noncomputable section

def epCut (i j : Fin 4) (t : ℝ) : Set (Rd 3) :=
  P_tet ∩ {x | ⟪-vertP j + t • (-vertP i), x⟫ ≤ 1 - 3*t}

variable {i j : Fin 4} {t : ℝ}

theorem epCut_int (_hij : i ≠ j) (_ht : 0 < t) (ht' : t < 1 / 4) :
    (interior (epCut i j t)).Nonempty := by
  refine ⟨0, ?_⟩
  rw [epCut, interior_inter]
  refine ⟨zero_mem_interior_P_tet, ?_⟩
  apply mem_interior_iff_mem_nhds.mpr
  have hopen : IsOpen {x : Rd 3 | ⟪-vertP j + t • (-vertP i), x⟫ < 1 - 3*t} :=
    isOpen_lt (continuous_const.inner continuous_id) continuous_const
  have hzero : (0 : Rd 3) ∈ {x : Rd 3 | ⟪-vertP j + t • (-vertP i), x⟫ < 1 - 3*t} := by
    rw [mem_ofPred_eq, inner_zero_right]
    linarith
  refine Filter.mem_of_superset (hopen.mem_nhds hzero) ?_
  intro x hx
  rw [mem_ofPred_eq] at hx ⊢
  exact hx.le

theorem epCut_rep (hij : i ≠ j) (ht : 0 < t) (ht' : t < 1 / 4) :
    HasHRep (epCut i j t) :=
  hasHRep_linear_cut P_tet_hasHRep _ _ ((epCut_int hij ht ht').mono interior_subset)

private theorem epCut_split (hij : i ≠ j) (ht : 0 < t) (ht' : t < 1 / 4)
    (x : Rd 3) (hx : ∀ k, ⟪-vertP k, x⟫ ≤ 2)
    (hw : ⟪-vertP j + t • (-vertP i), x⟫ ≤ 2 - 2*t) :
    x ∈ P_tet + epCut i j t := by
  let B := fun k => (2 + ⟪vertP k, x⟫) / 4
  have hB (k) : 0 ≤ B k := by
    have hh := hx k
    rw [inner_neg_left] at hh
    unfold B
    linarith
  have hpair : t ≤ B j + t * B i := by
    simp only [inner_add_left, inner_smul_left, RCLike.conj_to_real, inner_neg_left] at hw
    unfold B
    linarith
  let b := min (B i) 1
  let c := t * (1 - b)
  have hb : 0 ≤ b := le_min (hB i) zero_le_one
  have hb' : b ≤ 1 := min_le_right _ _
  have hc : 0 ≤ c := mul_nonneg ht.le (sub_nonneg.mpr hb')
  have hc' : c ≤ B j := by
    by_cases hi : B i ≤ 1
    · simp only [c, b, min_eq_left hi]
      linarith
    · simpa [c, b, min_eq_right (le_of_not_ge hi)] using hB j
  have hbc : b + c ≤ 1 := by
    unfold c
    nlinarith
  let m := (1 - b - c) / (2 - b - c)
  have hm : 0 ≤ m := div_nonneg (by linarith) (by linarith)
  have hm' : m ≤ 1 := (div_le_one (by linarith : 0 < 2 - b - c)).mpr (by linarith)
  have hm'' : m * (2 - b - c) = 1 - b - c :=
    div_mul_cancel₀ _ (by linarith : 2 - b - c ≠ 0)
  let y := b • vertP i + c • vertP j + m • (x - b • vertP i - c • vertP j)
  let a := fun k => (if k = i then b else 0) + (if k = j then c else 0)
  have ha (k) : 0 ≤ a k ∧ a k ≤ B k := by
    by_cases hi : k = i
    · subst k
      simpa [a, hij] using And.intro hb (show b ≤ B i from min_le_left _ _)
    by_cases hj : k = j
    · subst k
      simpa [a, hij.symm] using And.intro hc hc'
    simpa [a, hi, hj] using hB k
  have hinner (k l : Fin 4) : ⟪vertP k, vertP l⟫ = if k = l then 3 else -1 := by
    by_cases h : k = l
    · rw [ite_eq_left h, h, vertP_inner_self]
    · rw [ite_eq_right h, vertP_inner_ne h]
  have hy (k) : a k ≤ baryP k y ∧ baryP k y ≤ B k := by
    have hid : baryP k y = a k + m * (B k - a k) := by
      simp only [baryP, y, B, a, inner_add_right, inner_sub_right, inner_smul_right, hinner]
      split_ifs <;> linarith
    rw [hid]
    have hh := sub_nonneg.mpr (ha k).2
    constructor
    · exact le_add_of_nonneg_right (mul_nonneg hm hh)
    · linarith [mul_le_of_le_one_left hh hm']
  refine ⟨x-y, ?_, y, ⟨?_, ?_⟩, sub_add_cancel _ _⟩
  · intro k
    have h := (hy k).2
    simp only [baryP, B] at h
    rw [inner_sub_right, inner_neg_left, inner_neg_left]
    linarith
  · intro k
    have h := (ha k).1.trans (hy k).1
    unfold baryP at h
    rw [inner_neg_left]
    linarith
  · have hi := (hy i).1
    have hj := (hy j).1
    simp [a, hij, hij.symm, baryP, c] at hi hj
    simp only [mem_ofPred_eq, inner_add_left, inner_smul_left, RCLike.conj_to_real, inner_neg_left]
    linarith [mul_le_mul_of_nonneg_left hi ht.le]

/-- Besides the four original directions only the new cut direction is needed. -/
theorem epCut_sum (hij : i ≠ j) (ht : 0 < t) (ht' : t < 1 / 4) :
    ∃ U, IsHPolytope U (P_tet + epCut i j t) ∧ ∀ u ∈ U, ∃ s : ℝ, 0 < s ∧
      ((∃ k, u = s • (-vertP k)) ∨ u = s • (-vertP j + t • (-vertP i))) := by
  classical
  let w := -vertP j + t • (-vertP i)
  let D := P_tet + epCut i j t
  obtain ⟨_, hD⟩ := P_tet_hasHRep.add (epCut_rep hij ht ht')
  have hw : w ≠ 0 := by
    intro he
    have hh := congrArg (fun v => ⟪v, vertP j⟫) he
    simp only [w, inner_add_left, inner_smul_left, RCLike.conj_to_real,
      inner_neg_left, vertP_inner_ne hij, vertP_inner_self, inner_zero_left] at hh
    linarith
  have hp := norm_pos_iff.mpr hw
  let U := insert (‖w‖⁻¹ • w) U_P
  have hs (u : Rd 3) (hu : u ∈ U_P) : ∃ k, u = (1 / Real.sqrt 3) • (-vertP k) := by
    obtain ⟨k, _, rfl⟩ := Finset.mem_image.mp hu
    exact ⟨k, by simp only [normalP, smul_neg, neg_smul]⟩
  refine ⟨U, ⟨hD.1, hD.2.1, ?_, ?_⟩, ?_⟩
  · intro u hu
    rcases Finset.mem_insert.mp hu with rfl | h
    · simp [norm_smul, inv_mul_cancel₀ hp.ne']
    exact P_tet_isHPolytope.2.2.1 u h
  · ext x
    constructor
    · exact fun hx u _ => inner_le_supportFun hD.isCompact hx u
    intro hx
    have hb (v : Rd 3) (s : ℝ) (hp' : 0 < s) (hu : s • v ∈ U) (b : ℝ)
        (hb' : ∀ z ∈ D, ⟪v, z⟫ ≤ b) : ⟪v, x⟫ ≤ b := by
      have h := hx _ hu
      rw [inner_smul_left, RCLike.conj_to_real, supportFun_smul_dir hD.isCompact hD.1 hp'.le] at h
      exact ((le_of_mul_le_mul_left h hp')).trans
        ((supportFun_le_iff hD.isCompact hD.1 v b).mpr hb')
    refine epCut_split hij ht ht' x (fun k => ?_) ?_
    · apply hb _ (1 / Real.sqrt 3) (by positivity)
      · apply Finset.mem_insert_of_mem
        exact Finset.mem_image.mpr ⟨k, Finset.mem_univ _, by simp [normalP]⟩
      rintro _ ⟨p, hp₁, y, hy, rfl⟩
      rw [inner_add_right]
      linarith [hp₁ k, hy.1 k]
    · apply hb w ‖w‖⁻¹ (inv_pos.mpr hp) (Finset.mem_insert_self _ _)
      rintro _ ⟨p, hp₁, y, hy, rfl⟩
      rw [inner_add_right]
      have hw' : ⟪w, y⟫ ≤ 1 - 3*t := hy.2
      have hp' : ⟪w, p⟫ ≤ 1 + t := by
        simp only [w, inner_add_left, inner_smul_left, RCLike.conj_to_real]
        linarith [hp₁ j, mul_le_mul_of_nonneg_left (hp₁ i) ht.le]
      linarith
  · intro u hu
    rcases Finset.mem_insert.mp hu with rfl | h
    · exact ⟨_, inv_pos.mpr hp, Or.inr rfl⟩
    exact ⟨_, by positivity, Or.inl (hs u h)⟩

end
end EnclosingTetrahedron
