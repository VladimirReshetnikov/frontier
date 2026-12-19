import EnclosingTetrahedron.Certificates
import EnclosingTetrahedron.Normalization

/-!
# Tilted supporting stars

Section 3 bounds the volumes of four supporting tetrahedra. Averaging gives
`star_avg_bound`. At zero tilt the same construction gives `degree_lower_bound`
for each vertex separately.
-/

open MeasureTheory Filter Topology Set
open scoped RealInnerProductSpace Pointwise

namespace EnclosingTetrahedron

noncomputable section

/-! ### Section 3: Four tilted supporting stars -/

/-- The four normals of the `i`-th tilted supporting star with parameter `α`. -/
def starNormal (α : ℝ) (i : Fin 4) : Fin 4 → Rd 3
  | 0 => -(vertP i 0) • EuclideanSpace.single 0 (1 : ℝ) + α • vertP i
  | 1 => -(vertP i 1) • EuclideanSpace.single 1 (1 : ℝ) + α • vertP i
  | 2 => -(vertP i 2) • EuclideanSpace.single 2 (1 : ℝ) + α • vertP i
  | 3 => (1 - 3 * α) • vertP i

/-- Supporting offset `h_{ij} = h_K(n_{ij})` of the `i`-th tilted star. -/
def starOffset (α : ℝ) (K : Set (Rd 3)) (i j : Fin 4) : ℝ :=
  supportFun K (starNormal α i j)

/-- Total intercept sum `H_i = ∑_j h_{ij}` of the `i`-th tilted star. -/
def starH (α : ℝ) (K : Set (Rd 3)) (i : Fin 4) : ℝ :=
  ∑ j : Fin 4, starOffset α K i j

/-- The `i`-th tilted supporting star tetrahedron `T_i = { x | ∀ j, ⟪n_{ij}, x⟫ ≤ h_{ij} }`. -/
def starTet (α : ℝ) (K : Set (Rd 3)) (i : Fin 4) : Set (Rd 3) :=
  { x | ∀ j : Fin 4, ⟪starNormal α i j, x⟫ ≤ starOffset α K i j }

lemma sum_starNormal (α : ℝ) (i : Fin 4) : ∑ j : Fin 4, starNormal α i j = 0 := by
  ext k
  fin_cases i <;> fin_cases k <;>
  · simp [Fin.sum_univ_four, starNormal, vertP]
    ring

lemma starNormal_det (α : ℝ) (i : Fin 4) :
    (Matrix.of fun r c : Fin 3 => starNormal α i r.castSucc c).det = -(1 - 3 * α) := by
  fin_cases i <;>
  · rw [Matrix.det_fin_three]
    simp [starNormal, vertP]
    ring

/-- The vertex obtained from `vertP i` by keeping coordinate `j` and flipping the other two. -/
private def flipVert (i : Fin 4) (j : Fin 3) : Fin 4 :=
  match i, j with
  | 0, 0 => 1 | 0, 1 => 2 | 0, 2 => 3
  | 1, 0 => 0 | 1, 1 => 3 | 1, 2 => 2
  | 2, 0 => 3 | 2, 1 => 0 | 2, 2 => 1
  | 3, 0 => 2 | 3, 1 => 1 | 3, 2 => 0

private lemma starNormal_decomp (α : ℝ) (i : Fin 4) (j : Fin 3) :
    starNormal α i j.castSucc =
      (1 - 2 * α) • (-(vertP i j) • EuclideanSpace.single j (1 : ℝ)) +
      α • (-vertP (flipVert i j)) := by
  ext k
  fin_cases i <;> fin_cases j <;> fin_cases k <;>
    simp [starNormal, flipVert, vertP] <;> ring

/-- Every tilted star `T_i` (`0 ≤ α < 1/3`) contains `K`, is a tetrahedron of volume
`H_i^3 / (6 * (1 - 3α))`, and satisfies `H_i^3 ≥ 432 * (1 - 3α)` when `minEnclosingVol K = 72`. -/
theorem starTet_props {K : Set (Rd 3)} (hKcomp : IsCompact K) (hPK : P_tet ⊆ K)
    (hmin : minEnclosingVol K = 72) {α : ℝ} (_hα0 : 0 ≤ α) (hα1 : α < 1 / 3) (i : Fin 4) :
    IsTetrahedron (starTet α K i) ∧ K ⊆ starTet α K i ∧
    0 < starH α K i ∧
    (volume (starTet α K i)).toReal = (starH α K i) ^ 3 / (6 * (1 - 3 * α)) ∧
    432 * (1 - 3 * α) ≤ (starH α K i) ^ 3 := by
  have h13 : 0 < 1 - 3 * α := by linarith
  have hKsub : K ⊆ starTet α K i := fun x hx j => inner_le_supportFun hKcomp hx (starNormal α i j)
  -- `starH α K i > 0` because `0 ∈ interior P_tet ⊆ K` and `starNormal α i 3 = (1 - 3α) • vertP i`.
  have hH_pos : 0 < starH α K i := by
    have h0K : (0 : Rd 3) ∈ K := hPK zero_mem_P_tet
    have hnn : ∀ j : Fin 4, 0 ≤ starOffset α K i j := fun j => by
      have := inner_le_supportFun hKcomp h0K (starNormal α i j)
      simpa [starOffset] using this
    have h3 : 0 < starOffset α K i 3 := by
      have := inner_le_supportFun hKcomp (hPK (vertP_mem_P_tet i)) (starNormal α i 3)
      simp only [starOffset, starNormal, inner_smul_left, RCLike.conj_to_real, vertP_inner_self] at this ⊢
      linarith
    have hsum : starH α K i = starOffset α K i 0 + starOffset α K i 1 +
        starOffset α K i 2 + starOffset α K i 3 := by simp [starH, Fin.sum_univ_four, add_assoc]
    linarith [hnn 0, hnn 1, hnn 2]
  have hdet_ne : (Matrix.of fun r c : Fin 3 => starNormal α i r.castSucc c).det ≠ 0 := by
    rw [starNormal_det]; linarith
  obtain ⟨hT, hvol⟩ := volume_slack_tetrahedron (starNormal α i) (starOffset α K i)
    (sum_starNormal α i) hdet_ne hH_pos
  rw [starNormal_det, abs_neg, abs_of_pos h13] at hvol
  change (volume (starTet α K i)).toReal = (starH α K i) ^ 3 / (6 * (1 - 3 * α)) at hvol
  have hSbdd : BddBelow { vol : ℝ | ∃ T, IsTetrahedron T ∧ K ⊆ T ∧ vol = (volume T).toReal } :=
    ⟨0, by rintro _ ⟨_, _, _, rfl⟩; exact ENNReal.toReal_nonneg⟩
  have hge : 72 ≤ (volume (starTet α K i)).toReal := by
    rw [← hmin]; exact csInf_le hSbdd ⟨starTet α K i, hT, hKsub, rfl⟩
  rw [hvol] at hge
  have hcube : 432 * (1 - 3 * α) ≤ (starH α K i) ^ 3 := by
    have := (le_div_iff₀ (by positivity : (0 : ℝ) < 6 * (1 - 3 * α))).mp hge
    linarith
  exact ⟨hT, hKsub, hH_pos, hvol, hcube⟩

/-- **Tilted-star average inequality** (eq. 5 of `report.tex`):
`(1/4) ∑_i H_i ≤ (1 - 2α) B + 3 - 9α + 3α L`. -/
theorem star_avg_bound {K : Set (Rd 3)} (hKcomp : IsCompact K) (hKne : K.Nonempty)
    (hsup_v : ∀ i : Fin 4, supportFun K (vertP i) = 3)
    {α : ℝ} (hα0 : 0 ≤ α) (hα1 : α < 1 / 3) :
    (1 / 4 : ℝ) * ∑ i : Fin 4, starH α K i ≤
      (1 - 2 * α) * B_param K + 3 - 9 * α + 3 * α * L_param K := by
  have h12 : 0 ≤ 1 - 2 * α := by linarith
  have h13 : 0 ≤ 1 - 3 * α := by linarith
  have hle_j : ∀ (i : Fin 4) (j : Fin 3),
      starOffset α K i j.castSucc ≤
        (1 - 2 * α) * supportFun K (-(vertP i j) • EuclideanSpace.single j (1 : ℝ)) +
        α * supportFun K (-vertP (flipVert i j)) := by
    intro i j
    unfold starOffset
    rw [starNormal_decomp α i j]
    calc supportFun K ((1 - 2 * α) • (-(vertP i j) • EuclideanSpace.single j (1 : ℝ)) +
            α • (-vertP (flipVert i j)))
        ≤ supportFun K ((1 - 2 * α) • (-(vertP i j) • EuclideanSpace.single j (1 : ℝ))) +
          supportFun K (α • (-vertP (flipVert i j))) :=
            supportFun_subadd_dir hKcomp hKne _ _
      _ = (1 - 2 * α) * supportFun K (-(vertP i j) • EuclideanSpace.single j (1 : ℝ)) +
          α * supportFun K (-vertP (flipVert i j)) := by
            rw [supportFun_smul_dir hKcomp hKne h12, supportFun_smul_dir hKcomp hKne hα0]
  have h3 : ∀ i : Fin 4, starOffset α K i 3 = 3 * (1 - 3 * α) := fun i => by
    simp only [starOffset, starNormal, supportFun_smul_dir hKcomp hKne h13, hsup_v i]; ring
  have hsum_le : ∑ i : Fin 4, starH α K i ≤
      4 * ((1 - 2 * α) * B_param K + 3 - 9 * α + 3 * α * L_param K) := by
    have h00 := hle_j 0 0; have h01 := hle_j 0 1; have h02 := hle_j 0 2
    have h10 := hle_j 1 0; have h11 := hle_j 1 1; have h12' := hle_j 1 2
    have h20 := hle_j 2 0; have h21 := hle_j 2 1; have h22 := hle_j 2 2
    have h30 := hle_j 3 0; have h31 := hle_j 3 1; have h32 := hle_j 3 2
    have hc0 : (0 : Fin 3).castSucc = (0 : Fin 4) := rfl
    have hc1 : (1 : Fin 3).castSucc = (1 : Fin 4) := rfl
    have hc2 : (2 : Fin 3).castSucc = (2 : Fin 4) := rfl
    simp only [hc0, hc1, hc2, vertP, flipVert, Matrix.cons_val_zero, Matrix.cons_val_one,
      Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, neg_neg, one_smul, neg_one_smul] at h00 h01 h02 h10 h11 h12' h20 h21 h22 h30 h31 h32
    simp only [starH, B_param, L_param, vertP, Fin.sum_univ_four, Fin.sum_univ_three, h3]
    linarith
  linarith

/-- Degree sum `d_i = ∑_{j ≠ i} b_{ij}` from Section 3 (eq. 6). -/
def dParam (K : Set (Rd 3)) (i : Fin 4) : ℝ :=
  ∑ j ∈ Finset.univ.erase i, bParam K i j

lemma bParam_symm (K : Set (Rd 3)) (i j : Fin 4) : bParam K i j = bParam K j i := by
  simp only [bParam, add_comm (vertP i) (vertP j)]

lemma sum_dParam_eq {K : Set (Rd 3)} (hKcomp : IsCompact K) (hKne : K.Nonempty) :
    ∑ i : Fin 4, dParam K i = 2 * (B_param K - 3) := by
  rw [B_param_eq_three_add_sum_bParam hKcomp hKne]
  simp only [dParam, Fin.sum_univ_four]
  have h0 : (Finset.univ.erase (0 : Fin 4)) = {1, 2, 3} := by decide
  have h1 : (Finset.univ.erase (1 : Fin 4)) = {0, 2, 3} := by decide
  have h2 : (Finset.univ.erase (2 : Fin 4)) = {0, 1, 3} := by decide
  have h3 : (Finset.univ.erase (3 : Fin 4)) = {0, 1, 2} := by decide
  rw [h0, h1, h2, h3]
  simp only [Finset.sum_insert, Finset.mem_insert, Finset.mem_singleton, Fin.reduceEq,
    or_self, not_false_eq_true, Finset.sum_singleton]
  rw [bParam_symm K 1 0, bParam_symm K 2 0, bParam_symm K 2 1,
    bParam_symm K 3 0, bParam_symm K 3 1, bParam_symm K 3 2]
  ring

/-- At `α = 0`, `H_i = 6 + 2 d_i` and hence `d_cap < dParam K i` (eq. 6 of `report.tex`). -/
theorem degree_lower_bound {K : Set (Rd 3)} (hKcomp : IsCompact K) (hPK : P_tet ⊆ K)
    (hmin : minEnclosingVol K = 72) (hsup_v : ∀ i : Fin 4, supportFun K (vertP i) = 3)
    (i : Fin 4) :
    starH 0 K i = 6 + 2 * dParam K i ∧ d_cap < dParam K i := by
  have h01 : -(vertP 0 + vertP 1) = (2 : ℝ) • (-EuclideanSpace.single 0 (1 : ℝ)) := by
    ext k; fin_cases k <;> norm_num [vertP]
  have h02 : -(vertP 0 + vertP 2) = (2 : ℝ) • (-EuclideanSpace.single 1 (1 : ℝ)) := by
    ext k; fin_cases k <;> norm_num [vertP]
  have h03 : -(vertP 0 + vertP 3) = (2 : ℝ) • (-EuclideanSpace.single 2 (1 : ℝ)) := by
    ext k; fin_cases k <;> norm_num [vertP]
  have h12 : -(vertP 1 + vertP 2) = (2 : ℝ) • (EuclideanSpace.single 2 (1 : ℝ)) := by
    ext k; fin_cases k <;> norm_num [vertP]
  have h13 : -(vertP 1 + vertP 3) = (2 : ℝ) • (EuclideanSpace.single 1 (1 : ℝ)) := by
    ext k; fin_cases k <;> norm_num [vertP]
  have h23 : -(vertP 2 + vertP 3) = (2 : ℝ) • (EuclideanSpace.single 0 (1 : ℝ)) := by
    ext k; fin_cases k <;> norm_num [vertP]
  have hH_eq : starH 0 K i = 6 + 2 * dParam K i := by
    have he0 : (Finset.univ.erase (0 : Fin 4)) = {1, 2, 3} := by decide
    have he1 : (Finset.univ.erase (1 : Fin 4)) = {0, 2, 3} := by decide
    have he2 : (Finset.univ.erase (2 : Fin 4)) = {0, 1, 3} := by decide
    have he3 : (Finset.univ.erase (3 : Fin 4)) = {0, 1, 2} := by decide
    match i with
    | 0 =>
      simp only [starH, starOffset, dParam, he0, Fin.sum_univ_four, Finset.sum_insert,
        Finset.mem_insert, Finset.mem_singleton, Fin.reduceEq, or_self, not_false_eq_true,
        Finset.sum_singleton, starNormal, zero_smul, add_zero, mul_zero, sub_zero,
        one_smul, hsup_v 0, bParam, h01, h02, h03,
        supportFun_smul_dir hKcomp ⟨0, hPK zero_mem_P_tet⟩ (by norm_num : (0 : ℝ) ≤ 2)]
      simp only [vertP, WithLp.ofLp_toLp, Matrix.cons_val_zero, Matrix.cons_val_one,
        Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, neg_one_smul]
      ring
    | 1 =>
      simp only [dParam, he1, Finset.sum_insert, Finset.mem_insert, Finset.mem_singleton,
        Fin.reduceEq, or_self, not_false_eq_true, Finset.sum_singleton]
      rw [bParam_symm K 1 0]
      simp only [starH, starOffset, Fin.sum_univ_four, starNormal, zero_smul, add_zero, mul_zero,
        sub_zero, one_smul, hsup_v 1, bParam, h01, h12, h13,
        supportFun_smul_dir hKcomp ⟨0, hPK zero_mem_P_tet⟩ (by norm_num : (0 : ℝ) ≤ 2)]
      simp only [vertP, WithLp.ofLp_toLp, Matrix.cons_val_zero, Matrix.cons_val_one,
        Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, neg_neg, one_smul, neg_one_smul]
      ring
    | 2 =>
      simp only [dParam, he2, Finset.sum_insert, Finset.mem_insert, Finset.mem_singleton,
        Fin.reduceEq, or_self, not_false_eq_true, Finset.sum_singleton]
      rw [bParam_symm K 2 0, bParam_symm K 2 1]
      simp only [starH, starOffset, Fin.sum_univ_four, starNormal, zero_smul, add_zero, mul_zero,
        sub_zero, one_smul, hsup_v 2, bParam, h02, h12, h23,
        supportFun_smul_dir hKcomp ⟨0, hPK zero_mem_P_tet⟩ (by norm_num : (0 : ℝ) ≤ 2)]
      simp only [vertP, WithLp.ofLp_toLp, Matrix.cons_val_zero, Matrix.cons_val_one,
        Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, neg_neg, one_smul, neg_one_smul]
      ring
    | 3 =>
      simp only [dParam, he3, Finset.sum_insert, Finset.mem_insert, Finset.mem_singleton,
        Fin.reduceEq, or_self, not_false_eq_true, Finset.sum_singleton]
      rw [bParam_symm K 3 0, bParam_symm K 3 1, bParam_symm K 3 2]
      simp only [starH, starOffset, Fin.sum_univ_four, starNormal, zero_smul, add_zero, mul_zero,
        sub_zero, one_smul, hsup_v 3, bParam, h03, h13, h23,
        supportFun_smul_dir hKcomp ⟨0, hPK zero_mem_P_tet⟩ (by norm_num : (0 : ℝ) ≤ 2)]
      simp only [vertP, WithLp.ofLp_toLp, Matrix.cons_val_zero, Matrix.cons_val_one,
        Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, neg_neg, one_smul, neg_one_smul]
      ring
  refine ⟨hH_eq, ?_⟩
  have ⟨_, _, hHpos, _, hcube⟩ := starTet_props hKcomp hPK hmin le_rfl (by norm_num) i
  rw [hH_eq] at hHpos hcube
  have h54 : (54 : ℝ) ≤ (3 + dParam K i) ^ 3 := by linarith
  have hlt : (3 + d_cap) ^ 3 < (3 + dParam K i) ^ 3 := cert_d_cap.trans_le h54
  by_contra hle
  push Not at hle
  have h3pos : 0 < 3 + dParam K i := by linarith
  have hpow : (3 + dParam K i) ^ 3 ≤ (3 + d_cap) ^ 3 :=
    pow_le_pow_left₀ h3pos.le (by linarith) 3
  linarith

end

end EnclosingTetrahedron
