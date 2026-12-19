import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import EnclosingTetrahedron.TiltedStars
import EnclosingTetrahedron.DirectionalCentroid

/-!
# Mixed-volume comparison and initial localization

Section 5 combines the tilted stars of Section 3 with the directional
centroid estimates of Section 4. The opposite supporting tetrahedron
`oppTet` yields `master_comparison`. Lemma 5 (`F_b0_antitone`) then gives
the first bounds on `L_param` and `B_param` in `initial_bounds`.
-/

open MeasureTheory Filter Topology Set
open scoped RealInnerProductSpace Pointwise

namespace EnclosingTetrahedron

noncomputable section

/-- Translation vector of the opposite supporting tetrahedron `T_opp K = t_opp K + L(K) • P_tet`. -/
def t_opp (K : Set (Rd 3)) : Rd 3 :=
  (1 / 4 : ℝ) • ∑ i : Fin 4, supportFun K (-vertP i) • (-vertP i)

/-- The opposite supporting tetrahedron `T_opp K = { x | ∀ i, ⟪-vertP i, x⟫ ≤ h_K(-vertP i) }`. -/
def oppTet (K : Set (Rd 3)) : Set (Rd 3) :=
  { x | ∀ i : Fin 4, ⟪-vertP i, x⟫ ≤ supportFun K (-vertP i) }

lemma inner_neg_vertP_t_opp (K : Set (Rd 3)) (i : Fin 4) :
    ⟪-vertP i, t_opp K⟫ + L_param K = supportFun K (-vertP i) := by
  simp only [t_opp, L_param, inner_smul_right, inner_sum, inner_neg_left, inner_neg_right, neg_neg]
  have hsplit := Finset.add_sum_erase Finset.univ (fun j => supportFun K (-vertP j) * ⟪vertP i, vertP j⟫)
    (Finset.mem_univ i)
  have hothers : ∑ j ∈ Finset.univ.erase i, supportFun K (-vertP j) * ⟪vertP i, vertP j⟫ =
      -∑ j ∈ Finset.univ.erase i, supportFun K (-vertP j) := by
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun j hj => ?_
    rw [vertP_inner_ne (Finset.ne_of_mem_erase hj).symm]; ring
  rw [vertP_inner_self, hothers] at hsplit
  have hsum_all := Finset.add_sum_erase Finset.univ (fun j => supportFun K (-vertP j)) (Finset.mem_univ i)
  linarith

lemma oppTet_eq_vadd_smul {K : Set (Rd 3)} (hL : 0 < L_param K) :
    oppTet K = t_opp K +ᵥ (L_param K • P_tet) := by
  ext x; constructor
  · intro hx
    refine ⟨x - t_opp K, ⟨(L_param K)⁻¹ • (x - t_opp K), ?_, smul_inv_smul₀ hL.ne' _⟩,
      by dsimp [vadd_eq_add]; abel⟩
    intro i
    rw [inner_smul_right, inner_sub_right, inv_mul_le_iff₀ hL]
    linarith [hx i, inner_neg_vertP_t_opp K i]
  · rintro ⟨_, ⟨p, hp, rfl⟩, rfl⟩ i
    change ⟪-vertP i, t_opp K + L_param K • p⟫ ≤ supportFun K (-vertP i)
    rw [inner_add_right, inner_smul_right]
    have h1 := hp i
    have h2 := inner_neg_vertP_t_opp K i
    nlinarith

lemma oppTet_eq_convexHull {K : Set (Rd 3)} (hL : 0 < L_param K) :
    oppTet K = convexHull ℝ (Set.range fun i : Fin 4 => t_opp K + L_param K • vertP i) := by
  rw [oppTet_eq_vadd_smul hL, P_tet_eq_convexHull]
  let Slin : Rd 3 ≃ₗ[ℝ] Rd 3 :=
    { toFun := fun x => L_param K • x
      invFun := fun x => (L_param K)⁻¹ • x
      left_inv := fun x => inv_smul_smul₀ hL.ne' x
      right_inv := fun x => smul_inv_smul₀ hL.ne' x
      map_add' := fun x y => smul_add (L_param K) x y
      map_smul' := fun c x => by rw [smul_smul, mul_comm, ← smul_smul]; rfl }
  let A : Rd 3 ≃ᵃ[ℝ] Rd 3 := Slin.toAffineEquiv.trans (AffineEquiv.vaddConst ℝ (t_opp K))
  have h1 : t_opp K +ᵥ (L_param K • convexHull ℝ (Set.range vertP)) =
      A '' convexHull ℝ (Set.range vertP) := by
    ext x; simp [A, Slin, Set.mem_vadd_set, Set.mem_smul_set, vadd_eq_add, add_comm]
  rw [h1, ← AffineEquiv.coe_toAffineMap, AffineMap.image_convexHull, ← Set.range_comp]
  congr 1; ext x; simp [A, Slin, vadd_eq_add, add_comm]

lemma oppTet_volume {K : Set (Rd 3)} (hL : 0 < L_param K) :
    (volume (oppTet K)).toReal = (L_param K) ^ 3 * (8 / 3) := by
  rw [oppTet_eq_vadd_smul hL, measure_vadd, Measure.addHaar_smul, finrank_euclideanSpace_fin,
    abs_of_pos (pow_pos hL 3), ENNReal.toReal_mul, ENNReal.toReal_ofReal (pow_nonneg hL.le 3),
    volume_P_tet]

/-- **Master mixed-volume comparison** (eq. 12 of `report.tex`):
if every normalized affine functional on `oppTet K` satisfies `h ≥ η + σ * (θ - 2)` with
`c = 2σ - η ≥ 0` and `λ = η + 2σ - 1 > 0`, then `r ≥ L * (λ * B - c * L)`. -/
theorem master_comparison {K : Set (Rd 3)} (hKcomp : IsCompact K) (hKconv : Convex ℝ K)
    (hPK : P_tet ⊆ K) (hL_pos : 0 < L_param K)
    {η σ : ℝ} (hc_nn : 0 ≤ 2 * σ - η) (hlam_pos : 0 < η + 2 * σ - 1)
    (hminor : ∀ (v : Fin 4 → Rd 3) (u : Rd 3) (c_off h : ℝ),
      AffineIndependent ℝ v →
      convexHull ℝ (Set.range v) = oppTet K →
      ⟪u, v 0⟫ + c_off = 0 →
      (∀ j : Fin 3, 0 ≤ ⟪u, v j.succ⟫ + c_off) →
      (∀ j : Fin 3, ⟪u, v j.succ⟫ + c_off ≤ 1) →
      (∃ j : Fin 3, ⟪u, v j.succ⟫ + c_off = 1) →
      (∀ x ∈ K, ⟪u, x⟫ + c_off ≤ h) →
      η + σ * (((⟪u, v 1⟫ + c_off) + (⟪u, v 2⟫ + c_off) + (⟪u, v 3⟫ + c_off)) - 2) ≤ h) :
    L_param K * ((η + 2 * σ - 1) * B_param K - (2 * σ - η) * L_param K) ≤
      (volume K).toReal / (8 / 3) := by
  let L := L_param K
  let c := 2 * σ - η
  let lam := η + 2 * σ - 1
  have hPcomp := P_tet_isHPolytope.isCompact
  have hPne : P_tet.Nonempty := ⟨0, zero_mem_P_tet⟩
  have hnegPcomp : IsCompact (-P_tet) := hPcomp.neg
  have hnegPne : (-P_tet).Nonempty := ⟨0, by simp [zero_mem_P_tet]⟩
  have hKne : K.Nonempty := ⟨0, hPK zero_mem_P_tet⟩
  -- Prove the Minkowski inclusion `t_opp K +ᵥ (0 • P_tet + (L * lam) • (-P_tet)) ⊆ K + (L * c) • P_tet + 0 • (-P_tet)`.
  have hincl_base : t_opp K +ᵥ ((L * lam) • (-P_tet)) ⊆ K + (L * c) • P_tet := by
    refine subset_of_supportFun_le
      ((hnegPcomp.smul (L * lam)).vadd (t_opp K))
      (hKcomp.add (hPcomp.smul (L * c)))
      (hKne.add hPne.smul_set)
      (hKconv.add (P_tet_isHPolytope.convex.smul _)) fun u => ?_
    by_cases hu : u = 0
    · subst hu
      have h0 : ∀ S : Set (Rd 3), S.Nonempty → supportFun S 0 = 0 := fun S ⟨x, hx⟩ => by
        simp only [supportFun, inner_zero_left]
        have : (fun _ : Rd 3 => (0 : ℝ)) '' S = {0} := by
          ext r; simp only [Set.mem_image, Set.mem_singleton_iff]
          exact ⟨by rintro ⟨_, _, rfl⟩; rfl, by rintro rfl; exact ⟨x, hx, rfl⟩⟩
        rw [this, csSup_singleton]
      rw [h0 _ hnegPne.smul_set.vadd_set, h0 _ (hKne.add hPne.smul_set)]
    · let v : Fin 4 → Rd 3 := fun i => t_opp K + L • vertP i
      have hAI : AffineIndependent ℝ v := by
        rw [affineIndependent_iff_tetEdgeMatrix_det_ne_zero]
        have hdet : (tetEdgeMatrix v).det = L ^ 3 * (tetEdgeMatrix vertP).det := by
          rw [Matrix.det_fin_three, Matrix.det_fin_three]
          simp only [tetEdgeMatrix, Matrix.of_apply, v, PiLp.add_apply, PiLp.smul_apply, smul_eq_mul,
            add_sub_add_left_eq_sub, Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
          ring
        have hPdet : (tetEdgeMatrix vertP).det = -16 := by
          rw [Matrix.det_fin_three]; simp [tetEdgeMatrix, vertP]; norm_num
        rw [hdet, hPdet]; exact mul_ne_zero (pow_ne_zero 3 hL_pos.ne') (by norm_num)
      have hv_hull : convexHull ℝ (Set.range v) = oppTet K := (oppTet_eq_convexHull hL_pos).symm
      obtain ⟨i₀, _, hi₀⟩ := Finset.exists_min_image Finset.univ (fun i : Fin 4 => ⟪u, v i⟫) Finset.univ_nonempty
      obtain ⟨i₁, _, hi₁⟩ := Finset.exists_max_image Finset.univ (fun i : Fin 4 => ⟪u, v i⟫) Finset.univ_nonempty
      let p_u := supportFun P_tet u
      let q_u := supportFun (-P_tet) u
      have hmax_v : ⟪u, v i₁⟫ = ⟪u, t_opp K⟫ + L * p_u := by
        have h1 : ∀ i, ⟪u, v i⟫ = ⟪u, t_opp K⟫ + L * ⟪u, vertP i⟫ := fun i => by
          simp [v, inner_add_right, inner_smul_right]
        have hsupP : p_u = ⟪u, vertP i₁⟫ := by
          refine le_antisymm ?_ (inner_le_supportFun hPcomp (vertP_mem_P_tet i₁) u)
          rw [supportFun_le_iff hPcomp hPne]
          intro x hx
          rw [P_tet_eq_convexHull] at hx
          exact (convexHull_min (by
            rintro _ ⟨i, rfl⟩
            have := hi₁ i (Finset.mem_univ i)
            rw [h1 i, h1 i₁] at this
            exact le_of_mul_le_mul_left (by linarith : L * ⟪u, vertP i⟫ ≤ L * ⟪u, vertP i₁⟫) hL_pos)
            (convex_halfSpace_le (innerSL ℝ u).isLinear _)) hx
        rw [h1 i₁, hsupP]
      have hmin_v : ⟪u, v i₀⟫ = ⟪u, t_opp K⟫ - L * q_u := by
        have h1 : ∀ i, ⟪u, v i⟫ = ⟪u, t_opp K⟫ + L * ⟪u, vertP i⟫ := fun i => by
          simp [v, inner_add_right, inner_smul_right]
        have hsupnP : q_u = -⟪u, vertP i₀⟫ := by
          dsimp only [q_u]; rw [supportFun_neg hPcomp hPne]
          refine le_antisymm ?_ (by
            have := inner_le_supportFun hPcomp (vertP_mem_P_tet i₀) (-u)
            rwa [inner_neg_left] at this)
          rw [supportFun_le_iff hPcomp hPne]
          intro x hx
          rw [P_tet_eq_convexHull] at hx
          exact (convexHull_min (by
            rintro _ ⟨i, rfl⟩
            change ⟪-u, vertP i⟫ ≤ -⟪u, vertP i₀⟫
            rw [inner_neg_left]
            have := hi₀ i (Finset.mem_univ i)
            rw [h1 i, h1 i₀] at this
            linarith [le_of_mul_le_mul_left (by linarith : L * ⟪u, vertP i₀⟫ ≤ L * ⟪u, vertP i⟫) hL_pos])
            (convex_halfSpace_le (innerSL ℝ (-u)).isLinear _)) hx
        rw [h1 i₀, hsupnP]; ring
      have hpq_pos : 0 < p_u + q_u := by
        have h0P : (0 : Rd 3) ∈ interior P_tet := zero_mem_interior_P_tet
        obtain ⟨r, hr, hb⟩ := Metric.isOpen_iff.mp isOpen_interior 0 h0P
        have hunorm : 0 < ‖u‖ := norm_pos_iff.mpr hu
        have hmem : (r / (2 * ‖u‖)) • u ∈ P_tet := interior_subset (hb (by
          rw [Metric.mem_ball, dist_eq_norm, sub_zero, norm_smul, Real.norm_eq_abs,
            abs_of_pos (by positivity)]
          have : r / (2 * ‖u‖) * ‖u‖ = r / 2 := by field_simp [hunorm.ne']
          linarith))
        have h1 := inner_le_supportFun hPcomp hmem u
        rw [inner_smul_right, real_inner_self_eq_norm_sq] at h1
        have hp_pos : 0 < p_u := lt_of_lt_of_le (by positivity) h1
        have hq_nn : 0 ≤ q_u := by
          have := inner_le_supportFun hnegPcomp (by simp [zero_mem_P_tet] : (0 : Rd 3) ∈ -P_tet) u
          simpa using this
        linarith
      let range_u : ℝ := L * (p_u + q_u)
      have hrange_pos : 0 < range_u := mul_pos hL_pos hpq_pos
      let σp : Equiv.Perm (Fin 4) := Equiv.swap 0 i₀
      let v' : Fin 4 → Rd 3 := v ∘ σp
      have hAI' : AffineIndependent ℝ v' := hAI.comp_embedding σp.toEmbedding
      have hv'_hull : convexHull ℝ (Set.range v') = oppTet K := by
        have hr : Set.range v' = Set.range v := by
          ext y; exact ⟨by rintro ⟨k, rfl⟩; exact ⟨σp k, rfl⟩,
            by rintro ⟨k, rfl⟩; exact ⟨σp.symm k, by simp [v']⟩⟩
        rw [hr]; exact hv_hull
      let u' : Rd 3 := range_u⁻¹ • u
      let c_off : ℝ := -(⟪u, v i₀⟫) / range_u
      have h0 : ⟪u', v' 0⟫ + c_off = 0 := by
        simp only [u', c_off, v', σp, Function.comp_apply, Equiv.swap_apply_left, inner_smul_left,
          RCLike.conj_to_real]
        field_simp [hrange_pos.ne']; ring
      have hw0 : ∀ j : Fin 3, 0 ≤ ⟪u', v' j.succ⟫ + c_off := fun j => by
        simp only [u', c_off, inner_smul_left, RCLike.conj_to_real]
        have hge := hi₀ (σp j.succ) (Finset.mem_univ _)
        have : range_u⁻¹ * ⟪u, v' j.succ⟫ + -(⟪u, v i₀⟫) / range_u =
            (⟪u, v (σp j.succ)⟫ - ⟪u, v i₀⟫) / range_u := by dsimp [v']; ring
        rw [this]; exact div_nonneg (sub_nonneg.mpr hge) hrange_pos.le
      have hw1 : ∀ j : Fin 3, ⟪u', v' j.succ⟫ + c_off ≤ 1 := fun j => by
        simp only [u', c_off, inner_smul_left, RCLike.conj_to_real]
        have hle := hi₁ (σp j.succ) (Finset.mem_univ _)
        have hdiff : ⟪u, v i₁⟫ - ⟪u, v i₀⟫ = range_u := by
          rw [hmax_v, hmin_v]; dsimp [range_u]; ring
        have : range_u⁻¹ * ⟪u, v' j.succ⟫ + -(⟪u, v i₀⟫) / range_u =
            (⟪u, v (σp j.succ)⟫ - ⟪u, v i₀⟫) / range_u := by dsimp [v']; ring
        rw [this]; exact (div_le_one hrange_pos).mpr (by linarith)
      have hmax : ∃ j : Fin 3, ⟪u', v' j.succ⟫ + c_off = 1 := by
        have hne : σp.symm i₁ ≠ 0 := by
          intro h0'; have := congrArg σp h0'; simp [σp] at this
          have hdiff : ⟪u, v i₁⟫ - ⟪u, v i₀⟫ = range_u := by rw [hmax_v, hmin_v]; dsimp [range_u]; ring
          rw [this] at hdiff; linarith
        refine ⟨(σp.symm i₁).pred hne, ?_⟩
        simp only [u', c_off, v', Function.comp_apply, Fin.succ_pred, Equiv.apply_symm_apply,
          inner_smul_left, RCLike.conj_to_real]
        have hdiff : ⟪u, v i₁⟫ - ⟪u, v i₀⟫ = range_u := by rw [hmax_v, hmin_v]; dsimp [range_u]; ring
        field_simp [hrange_pos.ne']; linarith
      let h_val : ℝ := (supportFun K u - ⟪u, v i₀⟫) / range_u
      have hK_le : ∀ x ∈ K, ⟪u', x⟫ + c_off ≤ h_val := fun x hx => by
        simp only [u', c_off, h_val, inner_smul_left, RCLike.conj_to_real]
        have hle := inner_le_supportFun hKcomp hx u
        have : range_u⁻¹ * ⟪u, x⟫ + -(⟪u, v i₀⟫) / range_u = (⟪u, x⟫ - ⟪u, v i₀⟫) / range_u := by ring
        rw [this]; exact div_le_div_of_nonneg_right (sub_le_sub_right hle _) hrange_pos.le
      have hm := hminor v' u' c_off h_val hAI' hv'_hull h0 hw0 hw1 hmax hK_le
      -- Compute `θ = 4 * q_u / (p_u + q_u)` using `∑ i, vertP i = 0`.
      have hθ_eq : (⟪u', v' 1⟫ + c_off) + (⟪u', v' 2⟫ + c_off) + (⟪u', v' 3⟫ + c_off) =
          4 * q_u / (p_u + q_u) := by
        have htot : ∑ i : Fin 4, ⟪u, v' i⟫ = 4 * ⟪u, t_opp K⟫ := by
          change ∑ i : Fin 4, ⟪u, v (σp i)⟫ = 4 * ⟪u, t_opp K⟫
          rw [Equiv.sum_comp σp (fun i => ⟪u, v i⟫)]
          simp only [v, inner_add_right, inner_smul_right, Finset.sum_add_distrib,
            ← Finset.mul_sum, ← inner_sum, sum_vertP, inner_zero_right, mul_zero, add_zero,
            Finset.sum_const, Finset.card_univ, Fintype.card_fin, ← Nat.cast_smul_eq_nsmul ℝ]
          norm_num
        rw [Fin.sum_univ_four] at htot
        have hv'0 : ⟪u, v' 0⟫ = ⟪u, v i₀⟫ := by simp [v', σp]
        have hsum3 : ⟪u, v' 1⟫ + ⟪u, v' 2⟫ + ⟪u, v' 3⟫ - 3 * ⟪u, v i₀⟫ = 4 * (L * q_u) := by
          linarith [hmin_v, hv'0, htot]
        simp only [u', c_off, inner_smul_left, RCLike.conj_to_real]
        have h1 : range_u⁻¹ * ⟪u, v' 1⟫ + -(⟪u, v i₀⟫) / range_u +
            (range_u⁻¹ * ⟪u, v' 2⟫ + -(⟪u, v i₀⟫) / range_u) +
            (range_u⁻¹ * ⟪u, v' 3⟫ + -(⟪u, v i₀⟫) / range_u) =
            (⟪u, v' 1⟫ + ⟪u, v' 2⟫ + ⟪u, v' 3⟫ - 3 * ⟪u, v i₀⟫) / range_u := by ring
        rw [h1, hsum3]
        have hLne : L ≠ 0 := hL_pos.ne'
        dsimp only [range_u]; field_simp [hLne, hpq_pos.ne']
      rw [hθ_eq] at hm
      -- Multiply `hm` by `range_u = L * (p_u + q_u) > 0`!
      have hmul := mul_le_mul_of_nonneg_right hm hrange_pos.le
      rw [show h_val * range_u = supportFun K u - ⟪u, v i₀⟫ from div_mul_cancel₀ _ hrange_pos.ne',
        hmin_v] at hmul
      have hLHS_alg : (η + σ * (4 * q_u / (p_u + q_u) - 2)) * range_u =
          L * (lam * q_u - c * p_u) + L * q_u := by
        dsimp only [range_u, lam, c]; field_simp [hpq_pos.ne']; ring
      rw [hLHS_alg] at hmul
      rw [supportFun_vadd (hnegPcomp.smul (L * lam)) hnegPne.smul_set,
        supportFun_smul_nonneg hnegPcomp hnegPne (mul_nonneg hL_pos.le hlam_pos.le),
        supportFun_add hKcomp hKne (hPcomp.smul (L * c)) hPne.smul_set,
        supportFun_smul_nonneg hPcomp hPne (mul_nonneg hL_pos.le hc_nn)]
      dsimp only [p_u, q_u] at hmul ⊢
      linarith
  have hincl : t_opp K +ᵥ ((0 : ℝ) • P_tet + (L * lam) • (-P_tet)) ⊆
      K + (L * c) • P_tet + (0 : ℝ) • (-P_tet) := by
    have h0P : (0 : ℝ) • P_tet = {0} := zero_smul_set_eq hPne
    have h0nP : (0 : ℝ) • (-P_tet) = {0} := zero_smul_set_eq hnegPne
    simp only [h0P, h0nP, zero_singleton_add, add_zero_singleton]
    exact hincl_base
  have hbd := mixedVolume_inclusion_bound hKcomp hKconv hPK le_rfl (mul_nonneg hL_pos.le hlam_pos.le)
    (mul_nonneg hL_pos.le hc_nn) le_rfl hincl
  linarith

/-- **Lemma 5 (Monotonic localization, parameterized in `e`):**
For `3 < X < b₀ < 6`, `X^3 < 32`, `X^4 < 108`, let `e_X ∈ (0, 1/6)` satisfy `C_fun e_X = (X/3)^3`.
Then for any `e ∈ [0, e_X]` with `L = 3 * (C_fun e)^(1/3)`,
`X * ((1/3 + e_X - 2 * gamma_fun e_X) * b₀ - (3 * e_X - 2 * gamma_fun e_X) * X) ≤
 L * ((1/3 + e - 2 * gamma_fun e) * b₀ - (3 * e - 2 * gamma_fun e) * L)`. -/
theorem F_b0_antitone {X b₀ e e_X : ℝ}
    (h3X : 3 < X) (hXb : X < b₀) (hb6 : b₀ < 6) (hX4 : X ^ 4 < 108)
    (he0 : 0 ≤ e) (heeX : e ≤ e_X) (heX1 : e_X < 1 / 6)
    (hCeX : C_fun e_X = (X / 3) ^ 3) :
    let L := 3 * (C_fun e) ^ (1 / 3 : ℝ)
    X * ((1 / 3 + e_X - 2 * gamma_fun e_X) * b₀ - (3 * e_X - 2 * gamma_fun e_X) * X) ≤
      L * ((1 / 3 + e - 2 * gamma_fun e) * b₀ - (3 * e - 2 * gamma_fun e) * L) := by
  let L_of : ℝ → ℝ := fun t => 3 * (C_fun t) ^ (1 / 3 : ℝ)
  let g : ℝ → ℝ := fun t =>
    L_of t * (b₀ / 3 + t * (b₀ - 3 * L_of t) + 2 * gamma_fun t * (L_of t - b₀))
  have hLeX : L_of e_X = X := by
    dsimp only [L_of]; rw [hCeX, ← Real.rpow_natCast, ← Real.rpow_mul (by linarith : (0 : ℝ) ≤ X / 3)]
    norm_num; ring
  have hL_ge3 : ∀ t ∈ Set.Icc (0 : ℝ) e_X, 3 ≤ L_of t := fun t ht => by
    have hC1 : 1 ≤ C_fun t := by
      rcases eq_or_lt_of_le ht.1 with rfl | hp
      · rw [C_fun_zero]
      · rw [← C_fun_zero]; exact (C_fun_strictMonoOn ⟨le_rfl, by norm_num⟩ ⟨ht.1, ht.2.trans heX1.le⟩ hp).le
    have hpow : 1 ≤ (C_fun t) ^ (1 / 3 : ℝ) := Real.one_le_rpow hC1 (by norm_num)
    dsimp [L_of]; linarith
  have hL_leX : ∀ t ∈ Set.Icc (0 : ℝ) e_X, L_of t ≤ X := fun t ht => by
    have hCle : C_fun t ≤ C_fun e_X := by
      rcases eq_or_lt_of_le ht.2 with rfl | hlt
      · exact le_rfl
      · exact (C_fun_strictMonoOn ⟨ht.1, ht.2.trans heX1.le⟩ ⟨he0.trans heeX, heX1.le⟩ hlt).le
    have hpow : (C_fun t) ^ (1 / 3 : ℝ) ≤ (C_fun e_X) ^ (1 / 3 : ℝ) :=
      Real.rpow_le_rpow (div_nonneg (by norm_num) (C_denom_pos ht.1 (ht.2.trans heX1.le)).le) hCle (by norm_num)
    rw [← hLeX]; dsimp [L_of]; linarith
  -- Compute `HasDerivAt g (g' t) t` on `t ∈ Ioo 0 e_X` and show `g' t ≤ 0`.
  have hcont : ContinuousOn g (Set.Icc 0 e_X) := by
    have hCcont : ContinuousOn C_fun (Set.Icc 0 e_X) :=
      C_fun_continuousOn.mono fun t ht => ⟨ht.1, ht.2.trans heX1.le⟩
    have hLcont : ContinuousOn L_of (Set.Icc 0 e_X) :=
      continuousOn_const.mul (hCcont.rpow_const fun t ht => Or.inl
        (div_pos (by norm_num) (C_denom_pos ht.1 (ht.2.trans heX1.le))).ne')
    have hGcont : ContinuousOn gamma_fun (Set.Icc 0 e_X) := by
      intro t ht
      unfold gamma_fun
      refine (continuousWithinAt_id.sub continuousWithinAt_const).add
        (continuousWithinAt_const.div (continuousWithinAt_const.mul ?_) ?_)
      · exact (Real.continuous_sqrt.comp (by fun_prop : Continuous fun s : ℝ => 1 + 3 * s)).continuousWithinAt
      · exact mul_ne_zero (by norm_num : (3 : ℝ) ≠ 0) (Real.sqrt_pos.mpr (by linarith [ht.1])).ne'
    exact hLcont.mul ((continuousOn_const.add (continuousOn_id.mul (continuousOn_const.sub
      (continuousOn_const.mul hLcont)))).add ((continuousOn_const.mul hGcont).mul
      (hLcont.sub continuousOn_const)))
  have hanti : AntitoneOn g (Set.Icc 0 e_X) := by
    refine antitoneOn_of_deriv_nonpos (convex_Icc 0 e_X) hcont ?_ ?_
    · -- Differentiable on `Ioo 0 e_X`
      intro t ht
      rw [interior_Icc] at ht
      have h13 : 0 < 1 + 3 * t := by linarith [ht.1]
      have h23 : 0 < 2 - 3 * t := by linarith [ht.2.trans heX1]
      have hCpos : 0 < C_fun t := div_pos (by norm_num) (C_denom_pos ht.1.le (ht.2.trans heX1).le)
      have hCdiff : DifferentiableAt ℝ C_fun t := by
        unfold C_fun
        have hd : DifferentiableAt ℝ (fun s : ℝ => (1 + 3 * s) * (2 - 3 * s) ^ 2) t := by
          fun_prop
        exact (differentiableAt_const 4).div hd (C_denom_pos ht.1.le (ht.2.trans heX1).le).ne'
      have hLdiff : DifferentiableAt ℝ L_of t :=
        (hCdiff.rpow_const (Or.inl hCpos.ne')).const_mul 3
      have hGdiff : DifferentiableAt ℝ gamma_fun t := by
        unfold gamma_fun
        have hlin : HasDerivAt (fun s : ℝ => 1 + 3 * s) 3 t := by
          have := ((hasDerivAt_id t).const_mul 3).const_add 1
          exact this.congr_deriv (by ring)
        have hsq : DifferentiableAt ℝ (fun s : ℝ => Real.sqrt (1 + 3 * s)) t :=
          (hlin.sqrt h13.ne').differentiableAt
        exact (differentiableAt_id.sub (differentiableAt_const _)).add
          ((differentiableAt_const 2).div (hsq.const_mul 3) (mul_ne_zero (by norm_num : (3 : ℝ) ≠ 0) (Real.sqrt_pos.mpr h13).ne'))
      exact (hLdiff.mul (((differentiableAt_const _).add (differentiableAt_id.mul
        ((differentiableAt_const _).sub (hLdiff.const_mul 3)))).add
        ((hGdiff.const_mul 2).mul (hLdiff.sub (differentiableAt_const _))))).differentiableWithinAt
    · -- `deriv g t ≤ 0` on `Ioo 0 e_X`
      intro t ht
      rw [interior_Icc] at ht
      have ht_icc : t ∈ Set.Icc (0 : ℝ) e_X := ⟨ht.1.le, ht.2.le⟩
      have h13 : 0 < 1 + 3 * t := by linarith [ht.1]
      have h23 : 0 < 2 - 3 * t := by linarith [ht.2.trans heX1]
      have hden_pos : 0 < (1 + 3 * t) * (2 - 3 * t) ^ 2 := C_denom_pos ht.1.le (ht.2.trans heX1).le
      have hCpos : 0 < C_fun t := div_pos (by norm_num) hden_pos
      -- Derivative of `C_fun`: `C'(t) = 27 t / ((1 + 3t)(2 - 3t)) * C_fun t`
      have hCderiv : HasDerivAt C_fun (27 * t / ((1 + 3 * t) * (2 - 3 * t)) * C_fun t) t := by
        have hdenom : HasDerivAt (fun s : ℝ => 4 - 27 * s ^ 2 + 27 * s ^ 3) (-27 * t * (2 - 3 * t)) t := by
          have h1 : HasDerivAt (fun s : ℝ => s ^ 2) (2 * t) t := by
            simpa using hasDerivAt_pow 2 t
          have h2 : HasDerivAt (fun s : ℝ => s ^ 3) (3 * t ^ 2) t := by
            simpa using hasDerivAt_pow 3 t
          have h3 := ((hasDerivAt_const t (4 : ℝ)).sub (h1.const_mul 27)).add (h2.const_mul 27)
          exact h3.congr_deriv (by ring)
        have hCeq : C_fun = fun s => 4 / (4 - 27 * s ^ 2 + 27 * s ^ 3) := by
          ext s; unfold C_fun; rw [C_denom_expand]
        rw [hCeq]
        have hdiv := (hasDerivAt_const t (4 : ℝ)).div hdenom (by rw [← C_denom_expand]; exact hden_pos.ne')
        refine hdiv.congr_deriv ?_
        simp_rw [← C_denom_expand]
        field_simp [h13.ne', h23.ne', hden_pos.ne']
        ring
      -- Derivative of `L_of`: `L'(t) = L_of t * 9 * t / ((1 + 3t)(2 - 3t))`
      let L' : ℝ := L_of t * (9 * t / ((1 + 3 * t) * (2 - 3 * t)))
      have hLderiv : HasDerivAt L_of L' t := by
        have hpow := hCderiv.rpow_const (p := (1 / 3 : ℝ)) (Or.inl hCpos.ne')
        have hmul := hpow.const_mul 3
        refine hmul.congr_deriv ?_
        dsimp only [L', L_of]
        have hsub : (1 / 3 : ℝ) - 1 = (1 / 3 : ℝ) + (-1 : ℝ) := by norm_num
        rw [hsub, Real.rpow_add hCpos, Real.rpow_neg_one]
        field_simp [hCpos.ne', h13.ne', h23.ne']
        ring
      -- Derivative of `gamma_fun`: `γ'(t) = 1 - 1 / ((1 + 3t) * √(1 + 3t)) ≥ 0`
      let γ' : ℝ := 1 - 1 / ((1 + 3 * t) * Real.sqrt (1 + 3 * t))
      have hGderiv : HasDerivAt gamma_fun γ' t := by
        unfold gamma_fun
        have hlin : HasDerivAt (fun s : ℝ => 1 + 3 * s) 3 t := by
          have := ((hasDerivAt_id t).const_mul 3).const_add 1
          exact this.congr_deriv (by ring)
        have hsq : HasDerivAt (fun s : ℝ => Real.sqrt (1 + 3 * s)) (3 / (2 * Real.sqrt (1 + 3 * t))) t :=
          hlin.sqrt h13.ne'
        have hdiv := (hasDerivAt_const t (2 : ℝ)).div (hsq.const_mul 3)
          (mul_ne_zero (by norm_num : (3 : ℝ) ≠ 0) (Real.sqrt_pos.mpr h13).ne')
        have htot := ((hasDerivAt_id t).sub (hasDerivAt_const t (2 / 3 : ℝ))).add hdiv
        refine htot.congr_deriv ?_
        dsimp only [γ']
        have hspos : 0 < Real.sqrt (1 + 3 * t) := Real.sqrt_pos.mpr h13
        have hsq2 : Real.sqrt (1 + 3 * t) ^ 2 = 1 + 3 * t := Real.sq_sqrt h13.le
        field_simp [hspos.ne', h13.ne']
        nlinarith [hsq2]
      -- Assemble `HasDerivAt g g' t`.
      have hgderiv : HasDerivAt g
          (L' * (b₀ / 3 + t * (b₀ - 6 * L_of t) + 2 * gamma_fun t * (2 * L_of t - b₀)) +
            L_of t * (b₀ - 3 * L_of t) + 2 * L_of t * γ' * (L_of t - b₀)) t := by
        have h1 : HasDerivAt (fun s => b₀ - 3 * L_of s) (-3 * L') t :=
          ((hasDerivAt_const t b₀).sub (hLderiv.const_mul 3)).congr_deriv (by ring)
        have h2 : HasDerivAt (fun s => s * (b₀ - 3 * L_of s)) (1 * (b₀ - 3 * L_of t) + t * (-3 * L')) t :=
          (hasDerivAt_id t).mul h1
        have h3 : HasDerivAt (fun s => 2 * gamma_fun s * (L_of s - b₀))
            ((2 * γ') * (L_of t - b₀) + (2 * gamma_fun t) * L') t :=
          (hGderiv.const_mul 2).mul ((hLderiv.sub (hasDerivAt_const t b₀)).congr_deriv (by ring))
        have h4 := hLderiv.mul (((hasDerivAt_const t (b₀ / 3)).add h2).add h3)
        refine h4.congr_deriv ?_
        dsimp only [Pi.add_apply]; ring
      rw [hgderiv.deriv]
      -- Bound every term!
      have hLt3 : 3 ≤ L_of t := hL_ge3 t ht_icc
      have hLtX : L_of t ≤ X := hL_leX t ht_icc
      have hL'_pos : 0 < L' := by
        dsimp only [L']; exact mul_pos (by linarith) (div_pos (by linarith [ht.1]) (mul_pos h13 h23))
      -- Show `L' < 3`: `L_of t ^ 3 = 108 / ((1 + 3t)(2 - 3t)^2)`, so `L' = L_of t ^ 4 * 3t(2 - 3t) / 36 < 108 / 36 = 3`!
      have hL'_lt3 : L' < 3 := by
        have hL3 : (L_of t) ^ 3 = 108 / ((1 + 3 * t) * (2 - 3 * t) ^ 2) := by
          dsimp only [L_of, C_fun]
          rw [mul_pow, ← Real.rpow_natCast ((4 / ((1 + 3 * t) * (2 - 3 * t) ^ 2)) ^ (1 / 3 : ℝ)),
            ← Real.rpow_mul (div_nonneg (by norm_num) hden_pos.le)]
          norm_num; ring
        have hL'eq : L' = (L_of t) ^ 4 * (3 * t * (2 - 3 * t)) / 36 := by
          have h1 : (L_of t) ^ 4 = L_of t * (L_of t) ^ 3 := by ring
          rw [h1, hL3]
          dsimp only [L']
          field_simp [h13.ne', h23.ne']
          ring
        have hLt4 : (L_of t) ^ 4 < 108 :=
          (pow_le_pow_left₀ (by linarith) hLtX 4).trans_lt hX4
        have h3t23 : 3 * t * (2 - 3 * t) < 1 := by
          nlinarith [sq_pos_of_neg (by linarith [ht.2.trans heX1] : 3 * t - 1 < 0)]
        rw [hL'eq]
        nlinarith [pow_pos (by linarith : 0 < L_of t) 4, mul_pos (by linarith [ht.1] : 0 < 3 * t) h23]
      have hγ'_nn : 0 ≤ γ' := by
        dsimp only [γ']
        have hge1 : 1 ≤ (1 + 3 * t) * Real.sqrt (1 + 3 * t) := by
          have hsq : 1 ≤ Real.sqrt (1 + 3 * t) := Real.sqrt_one.symm.le.trans (Real.sqrt_le_sqrt (by linarith [ht.1]))
          nlinarith [ht.1]
        have hdiv : 1 / ((1 + 3 * t) * Real.sqrt (1 + 3 * t)) ≤ 1 := div_le_one_of_le₀ hge1 (by positivity)
        linarith
      have hmid_le0 : t * (b₀ - 6 * L_of t) + 2 * gamma_fun t * (2 * L_of t - b₀) ≤ 0 := by
        have hγle := gamma_fun_le_self ht.1.le
        have h2Lb : 0 ≤ 2 * L_of t - b₀ := by linarith
        nlinarith [ht.1]
      have hlast_le0 : 2 * L_of t * γ' * (L_of t - b₀) ≤ 0 := by
        have : L_of t - b₀ ≤ 0 := by linarith
        nlinarith [mul_nonneg (by linarith : 0 ≤ 2 * L_of t) hγ'_nn]
      have hmain : L' * (b₀ / 3) + L_of t * (b₀ - 3 * L_of t) < 0 := by
        have h1 : L' * (b₀ / 3) < b₀ := by nlinarith
        have h2 : b₀ + L_of t * (b₀ - 3 * L_of t) < 0 := by
          have : b₀ + L_of t * (b₀ - 3 * L_of t) =
              (4 * b₀ - 27) + (b₀ - 18) * (L_of t - 3) - 3 * (L_of t - 3) ^ 2 := by ring
          nlinarith [sq_nonneg (L_of t - 3)]
        linarith
      nlinarith
  have hge := hanti ⟨he0, heeX⟩ ⟨he0.trans heeX, le_rfl⟩ heeX
  dsimp only [g] at hge
  rw [hLeX] at hge
  linarith

/-- Every facet of the opposite supporting tetrahedron `oppTet K` meets `K`. -/
private lemma oppTet_facet_meets_K {K : Set (Rd 3)} (hKcomp : IsCompact K) (hKne : K.Nonempty)
    (hLpos : 0 < L_param K) {v : Fin 4 → Rd 3}
    (hv_hull : convexHull ℝ (Set.range v) = oppTet K)
    (hKW : K ⊆ convexHull ℝ (Set.range v)) :
    ∃ x ∈ K, x ∈ convexHull ℝ (Set.range fun j : Fin 3 => v j.succ) := by
  have hv_sub : ∀ k : Fin 4, v k ∈ oppTet K := fun k => hv_hull ▸ subset_convexHull ℝ _ (Set.mem_range_self k)
  have hw_sub_v : ∀ i : Fin 4, ∃ k : Fin 4, v k = t_opp K + L_param K • vertP i := by
    intro i
    let wi := t_opp K + L_param K • vertP i
    have hwi_in : wi ∈ convexHull ℝ (Set.range v) := by
      rw [hv_hull, oppTet_eq_convexHull hLpos]
      exact subset_convexHull ℝ _ (Set.mem_range_self i)
    have hmax_wi : ∀ x ∈ oppTet K, ⟪vertP i, x⟫ ≤ ⟪vertP i, wi⟫ ∧
        (⟪vertP i, x⟫ = ⟪vertP i, wi⟫ → x = wi) := by
      intro x hx
      rw [oppTet_eq_vadd_smul hLpos] at hx
      rcases hx with ⟨_, ⟨p, hp, rfl⟩, rfl⟩
      change ⟪vertP i, t_opp K + L_param K • p⟫ ≤ ⟪vertP i, t_opp K + L_param K • vertP i⟫ ∧ _
      rw [inner_add_right, inner_add_right, inner_smul_right, inner_smul_right, vertP_inner_self]
      have hp_le : ⟪vertP i, p⟫ ≤ 3 := by
        have := inner_le_supportFun P_tet_isHPolytope.isCompact hp (vertP i)
        rwa [P_tet_supportFun_vertP i] at this
      refine ⟨by nlinarith, fun heq => ?_⟩
      dsimp only [vadd_eq_add] at heq
      rw [inner_add_right, inner_smul_right] at heq
      have hp3 : ⟪vertP i, p⟫ = 3 := by nlinarith
      have hp_eq : p = vertP i := by
        have hsum : ∑ j : Fin 4, ⟪-vertP j, p⟫ = 0 := by
          rw [← sum_inner]
          have : ∑ j : Fin 4, -vertP j = 0 := by rw [Finset.sum_neg_distrib, sum_vertP, neg_zero]
          rw [this, inner_zero_left]
        have hsplit := Finset.add_sum_erase Finset.univ (fun j => ⟪-vertP j, p⟫) (Finset.mem_univ i)
        rw [inner_neg_left, hp3] at hsplit
        have hothers : ∀ j ∈ Finset.univ.erase i, ⟪-vertP j, p⟫ = 1 := by
          intro j hj; by_contra hne
          have hlt : ⟪-vertP j, p⟫ < 1 := lt_of_le_of_ne (hp j) hne
          have hsum_lt : ∑ k ∈ Finset.univ.erase i, ⟪-vertP k, p⟫ < 3 := by
            calc ∑ k ∈ Finset.univ.erase i, ⟪-vertP k, p⟫
                < ∑ _k ∈ Finset.univ.erase i, (1 : ℝ) :=
                  Finset.sum_lt_sum (fun k _ => hp k) ⟨j, hj, hlt⟩
              _ = 3 := by simp
          linarith
        ext r
        have h0 := hothers 0; have h1 := hothers 1; have h2 := hothers 2; have h3 := hothers 3
        simp only [inner_neg_left, inner_vertP_eq] at h0 h1 h2 h3 hp3
        match i with
        | 0 =>
          specialize h1 (by simp); specialize h2 (by simp); specialize h3 (by simp)
          match r with
          | 0 => change p 0 = 1; linarith
          | 1 => change p 1 = 1; linarith
          | 2 => change p 2 = 1; linarith
        | 1 =>
          specialize h0 (by simp); specialize h2 (by simp); specialize h3 (by simp)
          match r with
          | 0 => change p 0 = 1; linarith
          | 1 => change p 1 = -1; linarith
          | 2 => change p 2 = -1; linarith
        | 2 =>
          specialize h0 (by simp); specialize h1 (by simp); specialize h3 (by simp)
          match r with
          | 0 => change p 0 = -1; linarith
          | 1 => change p 1 = 1; linarith
          | 2 => change p 2 = -1; linarith
        | 3 =>
          specialize h0 (by simp); specialize h1 (by simp); specialize h2 (by simp)
          match r with
          | 0 => change p 0 = -1; linarith
          | 1 => change p 1 = -1; linarith
          | 2 => change p 2 = 1; linarith
      rw [hp_eq]; rfl
    have hex_k : ∃ k : Fin 4, ⟪vertP i, wi⟫ ≤ ⟪vertP i, v k⟫ := by
      by_contra hall; push Not at hall
      obtain ⟨k_max, _, hk_max⟩ := Finset.exists_max_image Finset.univ
        (fun k : Fin 4 => ⟪vertP i, v k⟫) Finset.univ_nonempty
      have hlt : ⟪vertP i, v k_max⟫ < ⟪vertP i, wi⟫ := hall k_max
      have hle_wi : ⟪vertP i, wi⟫ ≤ ⟪vertP i, v k_max⟫ :=
        (convexHull_min (by rintro _ ⟨k, rfl⟩; exact hk_max k (Finset.mem_univ k))
          (convex_halfSpace_le (innerSL ℝ (vertP i)).isLinear _)) hwi_in
      linarith
    obtain ⟨k, hk⟩ := hex_k
    have ⟨hle, heq⟩ := hmax_wi (v k) (hv_sub k)
    exact ⟨k, heq (le_antisymm hle hk)⟩
  choose idx hidx using hw_sub_v
  have hidx_inj : Function.Injective idx := by
    intro i j hij
    have h1 : t_opp K + L_param K • vertP i = t_opp K + L_param K • vertP j := by
      rw [← hidx i, ← hidx j, hij]
    have h2 : vertP i = vertP j := by
      have h3 : L_param K • vertP i = L_param K • vertP j := add_left_cancel h1
      exact smul_right_injective (Rd 3) hLpos.ne' h3
    by_contra hne
    have := vertP_inner_ne hne
    rw [h2, vertP_inner_self] at this; norm_num at this
  have hidx_surj : Function.Surjective idx := Finite.injective_iff_surjective.mp hidx_inj
  obtain ⟨i₀, hi₀'⟩ := hidx_surj 0
  have hi₀ : t_opp K + L_param K • vertP i₀ = v 0 := by rw [← hidx i₀, hi₀']
  obtain ⟨x, hxK, hx_att⟩ := supportFun_attained hKcomp hKne (-vertP i₀)
  refine ⟨x, hxK, ?_⟩
  have hxW := hKW hxK
  rw [convexHull_fin4_eq_vadd_image] at hxW
  rcases hxW with ⟨_, ⟨a, ⟨ha0, ha1, ha2, hasum⟩, rfl⟩, rfl⟩
  have hv0_lt : ⟪-vertP i₀, v 0⟫ < supportFun K (-vertP i₀) := by
    rw [← hi₀]
    simp only [inner_add_right, inner_smul_right, inner_neg_left, vertP_inner_self]
    have h1 := inner_neg_vertP_t_opp K i₀
    rw [inner_neg_left] at h1
    linarith
  have hvs_le : ∀ j : Fin 3, ⟪-vertP i₀, v j.succ⟫ ≤ supportFun K (-vertP i₀) := fun j =>
    (hv_hull ▸ subset_convexHull ℝ _ (Set.mem_range_self j.succ)) i₀
  have hlin : ⟪-vertP i₀, v 0 +ᵥ tetEdgeMap v a⟫ =
      (1 - a 0 - a 1 - a 2) * ⟪-vertP i₀, v 0⟫ +
      a 0 * ⟪-vertP i₀, v 1⟫ + a 1 * ⟪-vertP i₀, v 2⟫ + a 2 * ⟪-vertP i₀, v 3⟫ := by
    have h1 : v 0 +ᵥ tetEdgeMap v a =
        (1 - a 0 - a 1 - a 2) • v 0 + a 0 • v 1 + a 1 • v 2 + a 2 • v 3 := by
      ext r
      rw [vadd_eq_add, PiLp.add_apply, tetEdgeMap_apply, Fin.sum_univ_three]
      simp only [PiLp.add_apply, PiLp.smul_apply, smul_eq_mul,
        Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
      have hs2 : Fin.succ (2 : Fin 3) = (3 : Fin 4) := rfl
      rw [hs2]; ring
    rw [h1]; simp only [inner_add_right, inner_smul_right]
  dsimp only at hx_att ⊢
  rw [hlin] at hx_att
  have hs0 : (0 : Fin 3).succ = 1 := rfl
  have hs1 : (1 : Fin 3).succ = 2 := rfl
  have hs2 : (2 : Fin 3).succ = 3 := rfl
  have hv1 := hvs_le 0; rw [hs0] at hv1
  have hv2 := hvs_le 1; rw [hs1] at hv2
  have hv3 := hvs_le 2; rw [hs2] at hv3
  have hw0_eq : 1 - a 0 - a 1 - a 2 = 0 := by
    by_contra hne
    have hpos0 : 0 < 1 - a 0 - a 1 - a 2 := lt_of_le_of_ne (by linarith) (Ne.symm hne)
    nlinarith
  have hcomb : v 0 +ᵥ tetEdgeMap v a =
      Finset.univ.centerMass (fun j : Fin 3 => a j) (fun j : Fin 3 => v j.succ) := by
    rw [Finset.centerMass_eq_of_sum_1 _ _ (by simp [Fin.sum_univ_three]; linarith)]
    ext r
    rw [vadd_eq_add, PiLp.add_apply, tetEdgeMap_apply, Fin.sum_univ_three, Fin.sum_univ_three]
    simp only [PiLp.add_apply, PiLp.smul_apply, smul_eq_mul,
      Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
    rw [hs2]
    have hdiff : v 0 r + ((v 1 r - v 0 r) * a 0 + (v 2 r - v 0 r) * a 1 + (v 3 r - v 0 r) * a 2) -
        (a 0 * v 1 r + a 1 * v 2 r + a 2 * v 3 r) = (1 - a 0 - a 1 - a 2) * v 0 r := by ring
    rw [hw0_eq, zero_mul] at hdiff
    linarith
  rw [hcomb]
  exact Finset.centerMass_mem_convexHull _
    (fun j _ => by match j with | 0 => exact ha0 | 1 => exact ha1 | 2 => exact ha2)
    (by simp [Fin.sum_univ_three]; linarith)
    (fun j _ => Set.mem_range_self j)

/-- **Initial localization** (eq. 16 of `report.tex`):
if `P_tet ⊆ K ⊆ S_tet`, `minEnclosingVol K = 72`, `h_K(v_i) = 3`, `3 ≤ L ≤ r`, and `r ≤ R_val`,
then `l_val < L_param K ≤ R_val` and `b_val < B_param K < B0_val`. -/
theorem initial_bounds {K : Set (Rd 3)} (hKcomp : IsCompact K) (hKconv : Convex ℝ K)
    (hPK : P_tet ⊆ K) (hmin : minEnclosingVol K = 72)
    (hsup_v : ∀ i : Fin 4, supportFun K (vertP i) = 3)
    (h3L : 3 ≤ L_param K) (hLr : L_param K ≤ (volume K).toReal / (8 / 3))
    (hrR : (volume K).toReal / (8 / 3) ≤ R_val) :
    l_val < L_param K ∧ L_param K ≤ R_val ∧ b_val < B_param K ∧ B_param K < B0_val := by
  have hLR : L_param K ≤ R_val := hLr.trans hrR
  have hLpos : 0 < L_param K := by linarith
  have hKne : K.Nonempty := ⟨0, hPK zero_mem_P_tet⟩
  -- Step 1: `b_val < B_param K` from `α = 1/13` star average bound!
  have hbB : b_val < B_param K := by
    have havg := star_avg_bound hKcomp hKne hsup_v (α := 1 / 13) (by norm_num) (by norm_num)
    have hHstar_i : ∀ i : Fin 4, Hstar_cubed ≤ (starH (1 / 13) K i) ^ 3 := fun i => by
      have ⟨_, _, _, _, hcube⟩ := starTet_props hKcomp hPK hmin (α := 1 / 13) (by norm_num) (by norm_num) i
      dsimp only [Hstar_cubed]; linarith
    have hHpos_i : ∀ i : Fin 4, 0 < starH (1 / 13) K i := fun i =>
      (starTet_props hKcomp hPK hmin (α := 1 / 13) (by norm_num) (by norm_num) i).2.2.1
    by_contra hBle; push Not at hBle
    have havg_le : (1 / 4 : ℝ) * ∑ i : Fin 4, starH (1 / 13) K i ≤ Hbar_fn b_val R_val := by
      have hfn : (1 - 2 * (1 / 13 : ℝ)) * B_param K + 3 - 9 * (1 / 13 : ℝ) +
          3 * (1 / 13 : ℝ) * L_param K = Hbar_fn (B_param K) (L_param K) := by
        dsimp [Hbar_fn]; ring
      rw [hfn] at havg
      have hmono : Hbar_fn (B_param K) (L_param K) ≤ Hbar_fn b_val R_val := by
        dsimp [Hbar_fn]; linarith
      exact havg.trans hmono
    -- Some `i` has `starH (1/13) K i ≤ Hbar_fn b_val R_val`, contradicting `Hbar_fn b_val R_val ^ 3 < Hstar_cubed`!
    have hex : ∃ i : Fin 4, starH (1 / 13) K i ≤ Hbar_fn b_val R_val := by
      by_contra hall; push Not at hall
      have hsum : 4 * Hbar_fn b_val R_val < ∑ i : Fin 4, starH (1 / 13) K i := by
        rw [Fin.sum_univ_four]; linarith [hall 0, hall 1, hall 2, hall 3]
      linarith
    obtain ⟨i, hi⟩ := hex
    have hpow : (starH (1 / 13) K i) ^ 3 ≤ (Hbar_fn b_val R_val) ^ 3 :=
      pow_le_pow_left₀ (hHpos_i i).le hi 3
    linarith [hHstar_i i, cert_Hstar_gt_Hbar_b_R]
  -- Helper: from `L_param K ∈ [3, X]` and `b₀ ≤ B_param K`, get the lower bound `F_{b₀}(X) ≤ r`!
  have hF_lower : ∀ (X b₀ E G : ℝ),
      3 < X → X < b₀ → b₀ < 6 → X ^ 4 < 108 → (X / 3) ^ 3 < 32 / 27 →
      L_param K ≤ X → b₀ ≤ B_param K →
      0 ≤ E → E < 1 / 6 → (X / 3) ^ 3 < C_fun E →
      0 < G + 2 / 3 - E → 4 < 9 * (1 + 3 * E) * (G + 2 / 3 - E) ^ 2 →
      X * ((1 / 3 + E - 2 * G) * b₀ - (3 * E - 2 * G) * X) < (volume K).toReal / (8 / 3) := by
    intro X b₀ E G h3X hXb hb6 hX4 hX32 hLX hb0B hE0 hE1 hCE hGpos hGsq
    -- Get `e` for `L_param K` and `e_X` for `X`!
    have hρL1 : 1 ≤ (L_param K / 3) ^ 3 := by
      have : 1 ≤ L_param K / 3 := by linarith
      exact one_le_pow₀ this
    have hρL32 : (L_param K / 3) ^ 3 < 32 / 27 :=
      (pow_le_pow_left₀ (by linarith) (div_le_div_of_nonneg_right hLX (by norm_num)) 3).trans_lt hX32
    obtain ⟨e, ⟨⟨he0, he1⟩, hCe⟩, _⟩ := exists_unique_e_of_rho hρL1 hρL32
    have hρX1 : 1 ≤ (X / 3) ^ 3 := one_le_pow₀ (by linarith)
    obtain ⟨e_X, ⟨⟨heX0, heX1⟩, hCeX⟩, _⟩ := exists_unique_e_of_rho hρX1 hX32
    have heeX : e ≤ e_X := by
      by_contra hgt; push Not at hgt
      have hCgt := C_fun_strictMonoOn ⟨heX0, heX1.le⟩ ⟨he0, he1.le⟩ hgt
      rw [hCe, hCeX] at hCgt
      have hpow : (L_param K / 3) ^ 3 ≤ (X / 3) ^ 3 :=
        pow_le_pow_left₀ (by linarith) (div_le_div_of_nonneg_right hLX (by norm_num)) 3
      linarith
    have heXE : e_X < E := by
      by_contra hge; push Not at hge
      rcases eq_or_lt_of_le hge with rfl | hlt
      · linarith
      · have := C_fun_strictMonoOn ⟨hE0, hE1.le⟩ ⟨heX0, heX1.le⟩ hlt
        linarith
    -- Apply `master_comparison` with `η = 2/3 - e`, `σ = 1/3 + e - gamma_fun e`!
    let η := 2 / 3 - e
    let σ := 1 / 3 + e - gamma_fun e
    have hc_nn : 0 ≤ 2 * σ - η := by
      have : 2 * σ - η = 3 * e - 2 * gamma_fun e := by dsimp [η, σ]; ring
      rw [this]; linarith [gamma_fun_le_self he0]
    have hlam_pos : 0 < η + 2 * σ - 1 := by
      have : η + 2 * σ - 1 = 1 / 3 + e - 2 * gamma_fun e := by dsimp [η, σ]; ring
      rw [this]; linarith [gamma_fun_le_self he0, he1]
    have hmaster := master_comparison hKcomp hKconv hPK hLpos (η := η) (σ := σ) hc_nn hlam_pos ?_
    · have hB_mono : L_param K * ((1 / 3 + e - 2 * gamma_fun e) * b₀ -
          (3 * e - 2 * gamma_fun e) * L_param K) ≤ (volume K).toReal / (8 / 3) := by
        have h1 : η + 2 * σ - 1 = 1 / 3 + e - 2 * gamma_fun e := by dsimp [η, σ]; ring
        have h2 : 2 * σ - η = 3 * e - 2 * gamma_fun e := by dsimp [η, σ]; ring
        rw [h1, h2] at hmaster
        have hpos_c : 0 < 1 / 3 + e - 2 * gamma_fun e := by linarith
        nlinarith [mul_pos hLpos hpos_c]
      have hL_eq : L_param K = 3 * (C_fun e) ^ (1 / 3 : ℝ) := by
        rw [hCe, ← Real.rpow_natCast, ← Real.rpow_mul (by linarith : (0 : ℝ) ≤ L_param K / 3)]
        norm_num; ring
      have hanti := F_b0_antitone h3X hXb hb6 hX4 he0 heeX heX1 hCeX
      rw [← hL_eq] at hanti
      have hG_gt : gamma_fun e_X < G :=
        (gamma_fun_strictMonoOn ⟨heX0, heX1.le⟩ ⟨hE0, hE1.le⟩ heXE).trans
          (gamma_lt_of_sq_gt hE0 hGpos hGsq)
      -- Since `b₀ - 3X < 0` and `X - b₀ < 0`, replacing `e_X < E` and `γ(e_X) < G` strictly decreases the RHS!
      have hstrict : X * ((1 / 3 + E - 2 * G) * b₀ - (3 * E - 2 * G) * X) <
          X * ((1 / 3 + e_X - 2 * gamma_fun e_X) * b₀ - (3 * e_X - 2 * gamma_fun e_X) * X) := by
        have hdiff : ((1 / 3 + e_X - 2 * gamma_fun e_X) * b₀ - (3 * e_X - 2 * gamma_fun e_X) * X) -
            ((1 / 3 + E - 2 * G) * b₀ - (3 * E - 2 * G) * X) =
            (E - e_X) * (3 * X - b₀) + 2 * (G - gamma_fun e_X) * (b₀ - X) := by ring
        have hpos_d : 0 < (E - e_X) * (3 * X - b₀) + 2 * (G - gamma_fun e_X) * (b₀ - X) :=
          add_pos (mul_pos (sub_pos.mpr heXE) (by linarith))
            (mul_pos (mul_pos (by norm_num) (sub_pos.mpr hG_gt)) (sub_pos.mpr hXb))
        exact mul_lt_mul_of_pos_left (by linarith) (by linarith : 0 < X)
      linarith
    · -- Verify `hminor` via `directional_centroid_bound`!
      intro v u' c_off h hAI hv_hull h0 hw0 hw1 hmax hK_le
      have hKW : K ⊆ convexHull ℝ (Set.range v) := by
        rw [hv_hull]; intro x hx i; exact inner_le_supportFun hKcomp hx (-vertP i)
      have hCe' : C_fun e = (volume (convexHull ℝ (Set.range v))).toReal / minEnclosingVol K := by
        rw [hv_hull, oppTet_volume hLpos, hmin, hCe]; ring
      have hsupp0 : ∃ x ∈ K, x ∈ convexHull ℝ (Set.range fun j : Fin 3 => v j.succ) :=
        oppTet_facet_meets_K hKcomp hKne hLpos hv_hull hKW
      have hdir := directional_centroid_bound hAI hKW (by linarith) u' c_off h e h0 hw0 hw1 hmax
        hK_le hsupp0 he0 he1 hCe'
      have heq : η + σ * (((⟪u', v 1⟫ + c_off) + (⟪u', v 2⟫ + c_off) + (⟪u', v 3⟫ + c_off)) - 2) =
          ((⟪u', v 1⟫ + c_off) + (⟪u', v 2⟫ + c_off) + (⟪u', v 3⟫ + c_off)) / 3 -
          e * (3 - ((⟪u', v 1⟫ + c_off) + (⟪u', v 2⟫ + c_off) + (⟪u', v 3⟫ + c_off))) -
          gamma_fun e * (((⟪u', v 1⟫ + c_off) + (⟪u', v 2⟫ + c_off) + (⟪u', v 3⟫ + c_off)) - 2) := by
        dsimp only [η, σ]; ring
      linarith
  -- Step 2: `B_param K < B0_val` (first row of table)
  have hB_lt_B0 : B_param K < B0_val := by
    by_contra hge; push Not at hge
    have hlt := hF_lower R_val B0_val E_R G_R (by norm_num [R_val]) (by norm_num [R_val, B0_val])
      (by norm_num [B0_val]) (by norm_num [R_val]) (by norm_num [R_val])
      hLR hge (by norm_num [E_R]) (by norm_num [E_R]) cert_C_E_R cert_G_R_pos cert_G_R_sq
    linarith [cert_old_R, hrR]
  -- Step 3: `l_val < L_param K` (second row of table)
  have hl_lt_L : l_val < L_param K := by
    by_contra hle; push Not at hle
    have hlt := hF_lower l_val b_val E_l G_l (by norm_num [l_val]) (by norm_num [l_val, b_val])
      (by norm_num [b_val]) (by norm_num [l_val]) (by norm_num [l_val])
      hle hbB.le (by norm_num [E_l]) (by norm_num [E_l]) cert_C_E_l cert_G_l_pos cert_G_l_sq
    linarith [cert_old_l, hrR]
  exact ⟨hl_lt_L, hLR, hbB, hB_lt_B0⟩

end

end EnclosingTetrahedron
