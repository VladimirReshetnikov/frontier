import Mathlib.Analysis.MeanInequalities
import EnclosingTetrahedron.Certificates
import EnclosingTetrahedron.Normalization

/-!
# Intercept estimates

Lemma 3 of Section 4 bounds the product of the three intercepts of a
supporting plane. The extremal product estimate and the concavity of the
geometric mean then let us interpolate between endpoint configurations.
-/

open MeasureTheory Filter Topology Set
open scoped RealInnerProductSpace Pointwise

namespace EnclosingTetrahedron

noncomputable section

/-- **Lemma 3 (Intercept inequality, polynomial form):**
Let `W = convexHull ℝ (Set.range v)` be a tetrahedron enclosing `K` with `0 < minEnclosingVol K`
and `ρ = (volume W).toReal / minEnclosingVol K`. Let `ℓ x = ⟪u, x⟫ + c_off` be an affine
functional with `ℓ (v 0) = 0`, `w j = ℓ (v j.succ) ≥ 0` (`j : Fin 3`), and `∀ x ∈ K, ℓ x ≤ h`.
Then for every `c₀ ≥ 0` with `0 ≤ h + c₀`,
`(w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀) ≤ ρ * (h + c₀) ^ 3`. -/
theorem intercept_ineq {K : Set (Rd 3)} {v : Fin 4 → Rd 3} (hAI : AffineIndependent ℝ v)
    (hKW : K ⊆ convexHull ℝ (Set.range v)) (hmin_pos : 0 < minEnclosingVol K)
    (u : Rd 3) (c_off h c₀ : ℝ)
    (h0 : ⟪u, v 0⟫ + c_off = 0)
    (hw : ∀ j : Fin 3, 0 ≤ ⟪u, v j.succ⟫ + c_off)
    (hK_le : ∀ x ∈ K, ⟪u, x⟫ + c_off ≤ h)
    (hc₀ : 0 ≤ c₀) (hhc₀ : 0 ≤ h + c₀) :
    let w : Fin 3 → ℝ := fun j => ⟪u, v j.succ⟫ + c_off
    let ρ : ℝ := (volume (convexHull ℝ (Set.range v))).toReal / minEnclosingVol K
    (w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀) ≤ ρ * (h + c₀) ^ 3 := by
  intro w ρ
  have hρ_pos : 0 < ρ := by
    have hSbdd : BddBelow { vol : ℝ | ∃ T, IsTetrahedron T ∧ K ⊆ T ∧ vol = (volume T).toReal } :=
      ⟨0, by rintro _ ⟨_, _, _, rfl⟩; exact ENNReal.toReal_nonneg⟩
    have hge : minEnclosingVol K ≤ (volume (convexHull ℝ (Set.range v))).toReal :=
      csInf_le hSbdd ⟨_, ⟨v, hAI, rfl⟩, hKW, rfl⟩
    exact div_pos (hmin_pos.trans_le hge) hmin_pos
  by_cases hprod0 : (w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀) = 0
  · rw [hprod0]; positivity
  · have hw_pos : ∀ j : Fin 3, 0 < w j + c₀ := fun j => by
      have hnn : 0 ≤ w j + c₀ := by linarith [hw j]
      refine lt_of_le_of_ne hnn fun heq => hprod0 ?_
      match j with
      | 0 => simp [← heq]
      | 1 => simp [← heq]
      | 2 => simp [← heq]
    have hhc₀_pos : 0 < h + c₀ := by
      refine lt_of_le_of_ne hhc₀ fun heq => ?_
      -- If `h + c₀ = 0`, then `K` would sit in `{ ∑ (w_j + c₀) y_j ≤ 0 } ∩ { y_j ≥ 0 } = { v 0 }`,
      -- which is contained in arbitrarily small tetrahedra, contradicting `0 < minEnclosingVol K`.
      have hK_eq : ∀ x ∈ K, x = v 0 := by
        intro x hx
        have hxW := hKW hx
        rw [convexHull_fin4_eq_vadd_image] at hxW
        rcases hxW with ⟨_, ⟨a, ⟨ha0, ha1, ha2, hasum⟩, rfl⟩, rfl⟩
        have hlin : ⟪u, v 0 +ᵥ tetEdgeMap v a⟫ + c_off =
            w 0 * a 0 + w 1 * a 1 + w 2 * a 2 := by
          have h1 : v 0 +ᵥ tetEdgeMap v a =
              v 0 + a 0 • (v 1 - v 0) + a 1 • (v 2 - v 0) + a 2 • (v 3 - v 0) := by
            ext k
            rw [vadd_eq_add, PiLp.add_apply, tetEdgeMap_apply, Fin.sum_univ_three]
            simp only [PiLp.add_apply, PiLp.sub_apply, PiLp.smul_apply, smul_eq_mul,
              Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
            have hs2 : Fin.succ (2 : Fin 3) = (3 : Fin 4) := rfl
            rw [hs2]
            ring
          rw [h1]
          simp only [inner_add_right, inner_smul_right, inner_sub_right]
          have hs2 : Fin.succ (2 : Fin 3) = (3 : Fin 4) := rfl
          dsimp only [w, Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
          rw [hs2, show ⟪u, v 0⟫ = -c_off by linarith]
          ring
        have hle := hK_le _ hx
        dsimp only at hle
        rw [hlin] at hle
        have hsum_le : (w 0 + c₀) * a 0 + (w 1 + c₀) * a 1 + (w 2 + c₀) * a 2 ≤ 0 := by nlinarith
        have ha00 : a 0 = 0 := by nlinarith [hw_pos 0, hw_pos 1, hw_pos 2]
        have ha10 : a 1 = 0 := by nlinarith [hw_pos 0, hw_pos 1, hw_pos 2]
        have ha20 : a 2 = 0 := by nlinarith [hw_pos 0, hw_pos 1, hw_pos 2]
        have ha_zero : a = 0 := by ext k; match k with | 0 => exact ha00 | 1 => exact ha10 | 2 => exact ha20
        dsimp only
        rw [ha_zero, map_zero]; simp
      -- A singleton `{v 0}` is contained in `v 0 + ε • P_tet` of arbitrarily small volume!
      have hSbdd : BddBelow { vol : ℝ | ∃ T, IsTetrahedron T ∧ K ⊆ T ∧ vol = (volume T).toReal } :=
        ⟨0, by rintro _ ⟨_, _, _, rfl⟩; exact ENNReal.toReal_nonneg⟩
      have hle_eps : ∀ ε : ℝ, 0 < ε → minEnclosingVol K ≤ ε ^ 3 * (8 / 3) := by
        intro ε hε
        let Tε : Set (Rd 3) := v 0 +ᵥ (ε • P_tet)
        have hTε : IsTetrahedron Tε := by
          have hP_AI : AffineIndependent ℝ vertP := by
            rw [affineIndependent_iff_tetEdgeMatrix_det_ne_zero, Matrix.det_fin_three]
            simp [tetEdgeMatrix, vertP]; norm_num
          let Slin : Rd 3 ≃ₗ[ℝ] Rd 3 :=
            { toFun := fun x => ε • x
              invFun := fun x => ε⁻¹ • x
              left_inv := fun x => inv_smul_smul₀ hε.ne' x
              right_inv := fun x => smul_inv_smul₀ hε.ne' x
              map_add' := fun x y => smul_add ε x y
              map_smul' := fun c x => by rw [smul_smul, mul_comm, ← smul_smul]; rfl }
          let A : Rd 3 ≃ᵃ[ℝ] Rd 3 := Slin.toAffineEquiv.trans (AffineEquiv.vaddConst ℝ (v 0))
          have himg : A '' P_tet = Tε := by
            ext x; simp [A, Slin, Tε, Set.mem_vadd_set, Set.mem_smul_set, vadd_eq_add, add_comm]
          rw [← himg]
          exact isTetrahedron_image_affineEquiv A ⟨vertP, hP_AI, P_tet_eq_convexHull⟩
        have hKsub : K ⊆ Tε := fun x hx => by
          rw [hK_eq x hx]
          exact ⟨0, ⟨0, zero_mem_P_tet, smul_zero ε⟩, by simp⟩
        have hvolε : (volume Tε).toReal = ε ^ 3 * (8 / 3) := by
          simp only [Tε, measure_vadd, Measure.addHaar_smul, finrank_euclideanSpace_fin,
            abs_of_pos (pow_pos hε 3), ENNReal.toReal_mul, ENNReal.toReal_ofReal (pow_nonneg hε.le 3),
            volume_P_tet]
        rw [← hvolε]
        exact csInf_le hSbdd ⟨Tε, hTε, hKsub, rfl⟩
      let ε : ℝ := min 1 (minEnclosingVol K / 10)
      have hε : 0 < ε := lt_min zero_lt_one (by positivity)
      have h1 := hle_eps ε hε
      have hε1 : ε ≤ 1 := min_le_left _ _
      have hε2 : ε ≤ minEnclosingVol K / 10 := min_le_right _ _
      have hε3 : ε ^ 3 ≤ ε := by
        calc ε ^ 3 = ε ^ 2 * ε := by ring
          _ ≤ 1 * ε := mul_le_mul_of_nonneg_right (by nlinarith) hε.le
          _ = ε := one_mul ε
      linarith
    -- Build the scaled enclosing tetrahedron `W' = conv(v')` with `v' 0 = v 0` and
    -- `v' (j + 1) = v 0 + ((h + c₀) / (w j + c₀)) • (v (j + 1) - v 0)`.
    let s : Fin 3 → ℝ := fun j => (h + c₀) / (w j + c₀)
    have hs_pos : ∀ j : Fin 3, 0 < s j := fun j => div_pos hhc₀_pos (hw_pos j)
    let v' : Fin 4 → Rd 3
      | 0 => v 0
      | 1 => v 0 + s 0 • (v 1 - v 0)
      | 2 => v 0 + s 1 • (v 2 - v 0)
      | 3 => v 0 + s 2 • (v 3 - v 0)
    have hK_sub_v' : K ⊆ convexHull ℝ (Set.range v') := by
      intro x hx
      have hxW := hKW hx
      rw [convexHull_fin4_eq_vadd_image] at hxW ⊢
      rcases hxW with ⟨_, ⟨a, ⟨ha0, ha1, ha2, hasum⟩, rfl⟩, rfl⟩
      have hlin : ⟪u, v 0 +ᵥ tetEdgeMap v a⟫ + c_off =
          w 0 * a 0 + w 1 * a 1 + w 2 * a 2 := by
        have h1 : v 0 +ᵥ tetEdgeMap v a =
            v 0 + a 0 • (v 1 - v 0) + a 1 • (v 2 - v 0) + a 2 • (v 3 - v 0) := by
          ext k
          rw [vadd_eq_add, PiLp.add_apply, tetEdgeMap_apply, Fin.sum_univ_three]
          simp only [PiLp.add_apply, PiLp.sub_apply, PiLp.smul_apply, smul_eq_mul,
            Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
          have hs2 : Fin.succ (2 : Fin 3) = (3 : Fin 4) := rfl
          rw [hs2]
          ring
        rw [h1]
        simp only [inner_add_right, inner_smul_right, inner_sub_right]
        have hs2 : Fin.succ (2 : Fin 3) = (3 : Fin 4) := rfl
        dsimp only [w, Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
        rw [hs2, show ⟪u, v 0⟫ = -c_off by linarith]
        ring
      have hle := hK_le _ hx
      dsimp only at hle
      rw [hlin] at hle
      let a' : Rd 3 := !₂[(s 0)⁻¹ * a 0, (s 1)⁻¹ * a 1, (s 2)⁻¹ * a 2]
      refine ⟨tetEdgeMap v' a', ⟨a', ?_, rfl⟩, ?_⟩
      · refine ⟨mul_nonneg (inv_nonneg.mpr (hs_pos 0).le) ha0,
          mul_nonneg (inv_nonneg.mpr (hs_pos 1).le) ha1,
          mul_nonneg (inv_nonneg.mpr (hs_pos 2).le) ha2, ?_⟩
        change (s 0)⁻¹ * a 0 + (s 1)⁻¹ * a 1 + (s 2)⁻¹ * a 2 ≤ 1
        have hinv : ∀ j : Fin 3, (s j)⁻¹ = (w j + c₀) / (h + c₀) := fun j => inv_div _ _
        rw [hinv 0, hinv 1, hinv 2]
        have hnum : (w 0 + c₀) * a 0 + (w 1 + c₀) * a 1 + (w 2 + c₀) * a 2 ≤ h + c₀ := by nlinarith
        have hsum_eq : (w 0 + c₀) / (h + c₀) * a 0 + (w 1 + c₀) / (h + c₀) * a 1 +
            (w 2 + c₀) / (h + c₀) * a 2 =
            ((w 0 + c₀) * a 0 + (w 1 + c₀) * a 1 + (w 2 + c₀) * a 2) / (h + c₀) := by ring
        rw [hsum_eq, div_le_one hhc₀_pos]
        exact hnum
      · ext k
        dsimp only
        rw [vadd_eq_add, vadd_eq_add, PiLp.add_apply, PiLp.add_apply, tetEdgeMap_apply, tetEdgeMap_apply,
          Fin.sum_univ_three, Fin.sum_univ_three]
        simp only [Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
        have hs2 : Fin.succ (2 : Fin 3) = (3 : Fin 4) := rfl
        rw [hs2]
        simp only [v', a', PiLp.add_apply, PiLp.sub_apply, PiLp.smul_apply, smul_eq_mul,
          add_sub_cancel_left, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
          Matrix.head_cons, Matrix.tail_cons]
        have h1 : s 0 * (v 1 k - v 0 k) * ((s 0)⁻¹ * a 0) = (v 1 k - v 0 k) * a 0 := by
          field_simp [(hs_pos 0).ne']
        have h2 : s 1 * (v 2 k - v 0 k) * ((s 1)⁻¹ * a 1) = (v 2 k - v 0 k) * a 1 := by
          field_simp [(hs_pos 1).ne']
        have h3 : s 2 * (v 3 k - v 0 k) * ((s 2)⁻¹ * a 2) = (v 3 k - v 0 k) * a 2 := by
          field_simp [(hs_pos 2).ne']
        linarith
    have hdet' : (tetEdgeMatrix v').det = s 0 * s 1 * s 2 * (tetEdgeMatrix v).det := by
      rw [Matrix.det_fin_three, Matrix.det_fin_three]
      simp only [tetEdgeMatrix, Matrix.of_apply, Fin.succ_zero_eq_one, Fin.succ_one_eq_two]
      have hs2 : Fin.succ (2 : Fin 3) = (3 : Fin 4) := rfl
      rw [hs2]
      simp only [v', PiLp.add_apply, PiLp.sub_apply, PiLp.smul_apply, smul_eq_mul,
        add_sub_cancel_left]
      ring
    have hAI' : AffineIndependent ℝ v' := by
      rw [affineIndependent_iff_tetEdgeMatrix_det_ne_zero, hdet']
      exact mul_ne_zero (mul_ne_zero (mul_ne_zero (hs_pos 0).ne' (hs_pos 1).ne') (hs_pos 2).ne')
        ((affineIndependent_iff_tetEdgeMatrix_det_ne_zero v).mp hAI)
    have hSbdd : BddBelow { vol : ℝ | ∃ T, IsTetrahedron T ∧ K ⊆ T ∧ vol = (volume T).toReal } :=
      ⟨0, by rintro _ ⟨_, _, _, rfl⟩; exact ENNReal.toReal_nonneg⟩
    have hge : minEnclosingVol K ≤ (volume (convexHull ℝ (Set.range v'))).toReal :=
      csInf_le hSbdd ⟨_, ⟨v', hAI', rfl⟩, hK_sub_v', rfl⟩
    rw [volume_convexHull_fin4, hdet', abs_mul,
      abs_of_pos (mul_pos (mul_pos (hs_pos 0) (hs_pos 1)) (hs_pos 2))] at hge
    have hvolW : (volume (convexHull ℝ (Set.range v))).toReal = |(tetEdgeMatrix v).det| / 6 :=
      volume_convexHull_fin4 v
    have hs_prod : s 0 * s 1 * s 2 = (h + c₀) ^ 3 / ((w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀)) := by
      dsimp only [s]; rw [div_mul_div_comm, div_mul_div_comm]; ring
    have hprod_pos : 0 < (w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀) :=
      mul_pos (mul_pos (hw_pos 0) (hw_pos 1)) (hw_pos 2)
    have hge' : 1 ≤ ρ * ((h + c₀) ^ 3 / ((w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀))) := by
      have h1 : s 0 * s 1 * s 2 * |(tetEdgeMatrix v).det| / 6 =
          (s 0 * s 1 * s 2) * (volume (convexHull ℝ (Set.range v))).toReal := by rw [hvolW]; ring
      rw [h1, hs_prod] at hge
      dsimp only [ρ]
      rw [div_mul_eq_mul_div, one_le_div hmin_pos]
      linarith
    have h2 : 1 ≤ (ρ * (h + c₀) ^ 3) / ((w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀)) := by
      rwa [← mul_div_assoc] at hge'
    exact (one_le_div hprod_pos).mp h2

/-- Second part of **Lemma 3**: for `0 ≤ k < 1` (with `h ≤ 1`), `∏_j (1 + k (w_j - h)) ≤ ρ`. -/
theorem intercept_prod_le {K : Set (Rd 3)} {v : Fin 4 → Rd 3} (hAI : AffineIndependent ℝ v)
    (hKW : K ⊆ convexHull ℝ (Set.range v)) (hmin_pos : 0 < minEnclosingVol K)
    (u : Rd 3) (c_off h k : ℝ)
    (h0 : ⟪u, v 0⟫ + c_off = 0)
    (hw : ∀ j : Fin 3, 0 ≤ ⟪u, v j.succ⟫ + c_off)
    (hK_le : ∀ x ∈ K, ⟪u, x⟫ + c_off ≤ h)
    (hh_le1 : h ≤ 1) (hk0 : 0 ≤ k) (hk1 : k < 1) :
    let w : Fin 3 → ℝ := fun j => ⟪u, v j.succ⟫ + c_off
    let ρ : ℝ := (volume (convexHull ℝ (Set.range v))).toReal / minEnclosingVol K
    (1 + k * (w 0 - h)) * (1 + k * (w 1 - h)) * (1 + k * (w 2 - h)) ≤ ρ := by
  intro w ρ
  rcases eq_or_lt_of_le hk0 with rfl | hkp
  · simp only [zero_mul, add_zero, mul_one]
    have hSbdd : BddBelow { vol : ℝ | ∃ T, IsTetrahedron T ∧ K ⊆ T ∧ vol = (volume T).toReal } :=
      ⟨0, by rintro _ ⟨_, _, _, rfl⟩; exact ENNReal.toReal_nonneg⟩
    have hge : minEnclosingVol K ≤ (volume (convexHull ℝ (Set.range v))).toReal :=
      csInf_le hSbdd ⟨_, ⟨v, hAI, rfl⟩, hKW, rfl⟩
    exact (one_le_div hmin_pos).mpr hge
  · let c₀ : ℝ := k⁻¹ - h
    have hc₀ : 0 ≤ c₀ := by
      have h1 : 1 < k⁻¹ := one_lt_inv₀ hkp |>.mpr hk1
      dsimp [c₀]; linarith
    have hhc₀ : h + c₀ = k⁻¹ := by dsimp [c₀]; ring
    have hineq := intercept_ineq hAI hKW hmin_pos u c_off h c₀ h0 hw hK_le hc₀
      (by rw [hhc₀]; exact inv_nonneg.mpr hkp.le)
    rw [hhc₀] at hineq
    have hmul : (1 + k * (w 0 - h)) * (1 + k * (w 1 - h)) * (1 + k * (w 2 - h)) =
        k ^ 3 * ((w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀)) := by
      dsimp only [c₀]; field_simp [hkp.ne']; ring
    rw [hmul]
    calc k ^ 3 * ((w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀))
        ≤ k ^ 3 * (ρ * (k⁻¹) ^ 3) := mul_le_mul_of_nonneg_left hineq (pow_nonneg hkp.le 3)
      _ = ρ := by field_simp [hkp.ne']

/-- Extremal lower bound on `(w₀ + c₀)(w₁ + c₀)(w₂ + c₀)` for `w_j ∈ [0, 1]` with `max w_j = 1`
and `θ = w₀ + w₁ + w₂`. -/
theorem prod_ge_extremal {w : Fin 3 → ℝ} (hw0 : ∀ j, 0 ≤ w j) (hw1 : ∀ j, w j ≤ 1)
    (hmax : ∃ j : Fin 3, w j = 1) {c₀ : ℝ} (hc₀ : 0 ≤ c₀) :
    let θ := w 0 + w 1 + w 2
    (θ ≤ 2 → (1 + c₀) * (θ - 1 + c₀) * c₀ ≤ (w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀)) ∧
    (2 ≤ θ → (1 + c₀) ^ 2 * (θ - 2 + c₀) ≤ (w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀)) := by
  intro θ
  have h2 : ∀ a b : ℝ, 0 ≤ a → a ≤ 1 → 0 ≤ b → b ≤ 1 →
      (a + b ≤ 1 → (a + b + c₀) * c₀ ≤ (a + c₀) * (b + c₀)) ∧
      (1 ≤ a + b → (1 + c₀) * (a + b - 1 + c₀) ≤ (a + c₀) * (b + c₀)) := by
    intro a b ha0 ha1 hb0 hb1
    exact ⟨fun _ => by nlinarith, fun _ => by nlinarith⟩
  obtain ⟨j₀, hj₀⟩ := hmax
  match j₀ with
  | 0 =>
    have ⟨hlo, hhi⟩ := h2 (w 1) (w 2) (hw0 1) (hw1 1) (hw0 2) (hw1 2)
    refine ⟨fun hle => ?_, fun hge => ?_⟩
    · have h1 := hlo (by dsimp [θ] at hle; linarith)
      have hθ : θ - 1 = w 1 + w 2 := by dsimp [θ]; linarith
      rw [hj₀, hθ]; nlinarith [hw0 0]
    · have h1 := hhi (by dsimp [θ] at hge; linarith)
      have hθ : θ - 2 = w 1 + w 2 - 1 := by dsimp [θ]; linarith
      rw [hj₀, hθ]; nlinarith [hw0 0]
  | 1 =>
    have ⟨hlo, hhi⟩ := h2 (w 0) (w 2) (hw0 0) (hw1 0) (hw0 2) (hw1 2)
    refine ⟨fun hle => ?_, fun hge => ?_⟩
    · have h1 := hlo (by dsimp [θ] at hle; linarith)
      have hθ : θ - 1 = w 0 + w 2 := by dsimp [θ]; linarith
      rw [hj₀, hθ]; nlinarith [hw0 1]
    · have h1 := hhi (by dsimp [θ] at hge; linarith)
      have hθ : θ - 2 = w 0 + w 2 - 1 := by dsimp [θ]; linarith
      rw [hj₀, hθ]; nlinarith [hw0 1]
  | 2 =>
    have ⟨hlo, hhi⟩ := h2 (w 0) (w 1) (hw0 0) (hw1 0) (hw0 1) (hw1 1)
    refine ⟨fun hle => ?_, fun hge => ?_⟩
    · have h1 := hlo (by dsimp [θ] at hle; linarith)
      have hθ : θ - 1 = w 0 + w 1 := by dsimp [θ]; linarith
      rw [hj₀, hθ]; nlinarith [hw0 2]
    · have h1 := hhi (by dsimp [θ] at hge; linarith)
      have hθ : θ - 2 = w 0 + w 1 - 1 := by dsimp [θ]; linarith
      rw [hj₀, hθ]; nlinarith [hw0 2]

/-- **3-variable geometric mean concavity** (purely algebraic via 3-variable AM–GM):
for `a_i, b_i ≥ 0` and `t ∈ [0, 1]`, if `A^3 ≤ a₁ a₂ a₃` and `B^3 ≤ b₁ b₂ b₃` (`A, B ≥ 0`), then
`((1 - t) A + t B)^3 ≤ ((1 - t) a₁ + t b₁) * ((1 - t) a₂ + t b₂) * ((1 - t) a₃ + t b₃)`. -/
theorem geomMean3_concave_interp {a₁ a₂ a₃ b₁ b₂ b₃ A B t : ℝ}
    (ha₁ : 0 ≤ a₁) (ha₂ : 0 ≤ a₂) (ha₃ : 0 ≤ a₃)
    (hb₁ : 0 ≤ b₁) (hb₂ : 0 ≤ b₂) (hb₃ : 0 ≤ b₃)
    (hA : 0 ≤ A) (hB : 0 ≤ B)
    (hA3 : A ^ 3 ≤ a₁ * a₂ * a₃) (hB3 : B ^ 3 ≤ b₁ * b₂ * b₃)
    (ht0 : 0 ≤ t) (ht1 : t ≤ 1) :
    ((1 - t) * A + t * B) ^ 3 ≤
      ((1 - t) * a₁ + t * b₁) * ((1 - t) * a₂ + t * b₂) * ((1 - t) * a₃ + t * b₃) := by
  let x₁ := (1 - t) * a₁ + t * b₁
  let x₂ := (1 - t) * a₂ + t * b₂
  let x₃ := (1 - t) * a₃ + t * b₃
  have hx₁ : 0 ≤ x₁ := by dsimp [x₁]; nlinarith
  have hx₂ : 0 ≤ x₂ := by dsimp [x₂]; nlinarith
  have hx₃ : 0 ≤ x₃ := by dsimp [x₃]; nlinarith
  by_cases hx0 : x₁ = 0 ∨ x₂ = 0 ∨ x₃ = 0
  · -- If some `x_i = 0`, then either `t = 0` (so `a_i = 0`, `A = 0`), `t = 1` (`B = 0`), or both `a_i = b_i = 0`.
    have hzero_case : ∀ {a b : ℝ}, 0 ≤ a → 0 ≤ b → (1 - t) * a + t * b = 0 →
        ((1 - t) * a = 0 ∧ t * b = 0) := fun ha hb h =>
      ⟨by nlinarith, by nlinarith⟩
    have hAB0 : (1 - t) * A + t * B = 0 := by
      rcases hx0 with h1 | h2 | h3
      · obtain ⟨ha0, hb0⟩ := hzero_case ha₁ hb₁ h1
        have h1' : (1 - t) * A = 0 := by
          rcases mul_eq_zero.mp ha0 with h | h
          · rw [h, zero_mul]
          · rw [h, zero_mul, zero_mul] at hA3
            have hA0 : A = 0 := eq_zero_of_pow_eq_zero (le_antisymm hA3 (pow_nonneg hA 3))
            rw [hA0, mul_zero]
        have h2' : t * B = 0 := by
          rcases mul_eq_zero.mp hb0 with h | h
          · rw [h, zero_mul]
          · rw [h, zero_mul, zero_mul] at hB3
            have hB0 : B = 0 := eq_zero_of_pow_eq_zero (le_antisymm hB3 (pow_nonneg hB 3))
            rw [hB0, mul_zero]
        linarith
      · obtain ⟨ha0, hb0⟩ := hzero_case ha₂ hb₂ h2
        have h1' : (1 - t) * A = 0 := by
          rcases mul_eq_zero.mp ha0 with h | h
          · rw [h, zero_mul]
          · rw [h, mul_zero, zero_mul] at hA3
            have hA0 : A = 0 := eq_zero_of_pow_eq_zero (le_antisymm hA3 (pow_nonneg hA 3))
            rw [hA0, mul_zero]
        have h2' : t * B = 0 := by
          rcases mul_eq_zero.mp hb0 with h | h
          · rw [h, zero_mul]
          · rw [h, mul_zero, zero_mul] at hB3
            have hB0 : B = 0 := eq_zero_of_pow_eq_zero (le_antisymm hB3 (pow_nonneg hB 3))
            rw [hB0, mul_zero]
        linarith
      · obtain ⟨ha0, hb0⟩ := hzero_case ha₃ hb₃ h3
        have h1' : (1 - t) * A = 0 := by
          rcases mul_eq_zero.mp ha0 with h | h
          · rw [h, zero_mul]
          · rw [h, mul_zero] at hA3
            have hA0 : A = 0 := eq_zero_of_pow_eq_zero (le_antisymm hA3 (pow_nonneg hA 3))
            rw [hA0, mul_zero]
        have h2' : t * B = 0 := by
          rcases mul_eq_zero.mp hb0 with h | h
          · rw [h, zero_mul]
          · rw [h, mul_zero] at hB3
            have hB0 : B = 0 := eq_zero_of_pow_eq_zero (le_antisymm hB3 (pow_nonneg hB 3))
            rw [hB0, mul_zero]
        linarith
    rw [hAB0, zero_pow (by norm_num)]; positivity
  · push Not at hx0
    have hx₁p : 0 < x₁ := lt_of_le_of_ne hx₁ (Ne.symm hx0.1)
    have hx₂p : 0 < x₂ := lt_of_le_of_ne hx₂ (Ne.symm hx0.2.1)
    have hx₃p : 0 < x₃ := lt_of_le_of_ne hx₃ (Ne.symm hx0.2.2)
    have hamgm : ∀ u v w : ℝ, 0 ≤ u → 0 ≤ v → 0 ≤ w →
        u * v * w ≤ ((u + v + w) / 3) ^ 3 := by
      intro u v w hu hv hw
      have h := Real.geom_mean_le_arith_mean3_weighted
        (by norm_num : (0 : ℝ) ≤ 1 / 3) (by norm_num : (0 : ℝ) ≤ 1 / 3)
        (by norm_num : (0 : ℝ) ≤ 1 / 3) hu hv hw (by norm_num)
      have hrhs : (1 / 3 : ℝ) * u + (1 / 3 : ℝ) * v + (1 / 3 : ℝ) * w = (u + v + w) / 3 := by ring
      rw [hrhs] at h
      have hpow := pow_le_pow_left₀ (by positivity) h 3
      have hlhs : (u ^ (1 / 3 : ℝ) * v ^ (1 / 3 : ℝ) * w ^ (1 / 3 : ℝ)) ^ 3 = u * v * w := by
        rw [mul_pow, mul_pow]
        have hr : ∀ z : ℝ, 0 ≤ z → (z ^ (1 / 3 : ℝ)) ^ (3 : ℕ) = z := fun z hz => by
          rw [← Real.rpow_natCast, ← Real.rpow_mul hz]; norm_num
        rw [hr u hu, hr v hv, hr w hw]
      rwa [hlhs] at hpow
    have hA_bound : A ^ 3 / (x₁ * x₂ * x₃) ≤ ((a₁ / x₁ + a₂ / x₂ + a₃ / x₃) / 3) ^ 3 := by
      calc A ^ 3 / (x₁ * x₂ * x₃) ≤ (a₁ * a₂ * a₃) / (x₁ * x₂ * x₃) :=
            div_le_div_of_nonneg_right hA3 (by positivity)
        _ = (a₁ / x₁) * (a₂ / x₂) * (a₃ / x₃) := by ring
        _ ≤ ((a₁ / x₁ + a₂ / x₂ + a₃ / x₃) / 3) ^ 3 :=
            hamgm _ _ _ (div_nonneg ha₁ hx₁) (div_nonneg ha₂ hx₂) (div_nonneg ha₃ hx₃)
    have hB_bound : B ^ 3 / (x₁ * x₂ * x₃) ≤ ((b₁ / x₁ + b₂ / x₂ + b₃ / x₃) / 3) ^ 3 := by
      calc B ^ 3 / (x₁ * x₂ * x₃) ≤ (b₁ * b₂ * b₃) / (x₁ * x₂ * x₃) :=
            div_le_div_of_nonneg_right hB3 (by positivity)
        _ = (b₁ / x₁) * (b₂ / x₂) * (b₃ / x₃) := by ring
        _ ≤ ((b₁ / x₁ + b₂ / x₂ + b₃ / x₃) / 3) ^ 3 :=
            hamgm _ _ _ (div_nonneg hb₁ hx₁) (div_nonneg hb₂ hx₂) (div_nonneg hb₃ hx₃)
    let M := (x₁ * x₂ * x₃) ^ (1 / 3 : ℝ)
    have hM_pos : 0 < M := Real.rpow_pos_of_pos (by positivity) _
    have hM3 : M ^ 3 = x₁ * x₂ * x₃ := by
      dsimp only [M]; rw [← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]; norm_num
    have hA_lin : A / M ≤ (a₁ / x₁ + a₂ / x₂ + a₃ / x₃) / 3 := by
      by_contra hgt; push Not at hgt
      have hpow : ((a₁ / x₁ + a₂ / x₂ + a₃ / x₃) / 3) ^ 3 < (A / M) ^ 3 :=
        pow_lt_pow_left₀ hgt (by positivity) (by norm_num)
      rw [div_pow A M 3, hM3] at hpow; linarith
    have hB_lin : B / M ≤ (b₁ / x₁ + b₂ / x₂ + b₃ / x₃) / 3 := by
      by_contra hgt; push Not at hgt
      have hpow : ((b₁ / x₁ + b₂ / x₂ + b₃ / x₃) / 3) ^ 3 < (B / M) ^ 3 :=
        pow_lt_pow_left₀ hgt (by positivity) (by norm_num)
      rw [div_pow B M 3, hM3] at hpow; linarith
    have hcomb : ((1 - t) * A + t * B) / M ≤ 1 := by
      calc ((1 - t) * A + t * B) / M = (1 - t) * (A / M) + t * (B / M) := by ring
        _ ≤ (1 - t) * ((a₁ / x₁ + a₂ / x₂ + a₃ / x₃) / 3) +
            t * ((b₁ / x₁ + b₂ / x₂ + b₃ / x₃) / 3) := by nlinarith
        _ = (x₁ / x₁ + x₂ / x₂ + x₃ / x₃) / 3 := by dsimp [x₁, x₂, x₃]; ring
        _ = 1 := by rw [div_self hx₁p.ne', div_self hx₂p.ne', div_self hx₃p.ne']; norm_num
    have hleM : (1 - t) * A + t * B ≤ M := (div_le_one hM_pos).mp hcomb
    calc ((1 - t) * A + t * B) ^ 3 ≤ M ^ 3 := pow_le_pow_left₀ (by nlinarith) hleM 3
      _ = x₁ * x₂ * x₃ := hM3

end

end EnclosingTetrahedron
