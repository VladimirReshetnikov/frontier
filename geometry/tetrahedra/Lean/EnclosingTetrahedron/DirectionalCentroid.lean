import EnclosingTetrahedron.UniformCentroid

/-!
# Directional centroid estimate

The second part of Lemma 4 sharpens the uniform centroid estimate using
the positions of the three nonzero intercepts of the supporting plane.
-/

open MeasureTheory Filter Topology Set
open scoped RealInnerProductSpace Pointwise

namespace EnclosingTetrahedron

noncomputable section

/-- **Lemma 4, part 2 (Directional centroid control for supporting `W`, eq. 10 of `report.tex`):**
If `W` is supporting (in particular, the facet omitting `v 0` meets `K`), `1 ≤ ρ < 32/27`, and
`C_fun e = ρ`, then `h ≥ θ / 3 - e * (3 - θ) - gamma_fun e * (θ - 2)`. -/
theorem directional_centroid_bound {K : Set (Rd 3)} {v : Fin 4 → Rd 3} (hAI : AffineIndependent ℝ v)
    (hKW : K ⊆ convexHull ℝ (Set.range v)) (hmin_pos : 0 < minEnclosingVol K)
    (u : Rd 3) (c_off h e : ℝ)
    (h0 : ⟪u, v 0⟫ + c_off = 0)
    (hw0 : ∀ j : Fin 3, 0 ≤ ⟪u, v j.succ⟫ + c_off)
    (hw1 : ∀ j : Fin 3, ⟪u, v j.succ⟫ + c_off ≤ 1)
    (hmax : ∃ j : Fin 3, ⟪u, v j.succ⟫ + c_off = 1)
    (hK_le : ∀ x ∈ K, ⟪u, x⟫ + c_off ≤ h)
    (hsupp0 : ∃ x ∈ K, x ∈ convexHull ℝ (Set.range fun j : Fin 3 => v j.succ))
    (he0 : 0 ≤ e) (he1 : e < 1 / 6)
    (hCe : C_fun e = (volume (convexHull ℝ (Set.range v))).toReal / minEnclosingVol K) :
    let θ := (⟪u, v 1⟫ + c_off) + (⟪u, v 2⟫ + c_off) + (⟪u, v 3⟫ + c_off)
    θ / 3 - e * (3 - θ) - gamma_fun e * (θ - 2) ≤ h := by
  let w : Fin 3 → ℝ := fun j => ⟪u, v j.succ⟫ + c_off
  let θ : ℝ := w 0 + w 1 + w 2
  let ρ : ℝ := (volume (convexHull ℝ (Set.range v))).toReal / minEnclosingVol K
  let γ : ℝ := gamma_fun e
  change θ / 3 - e * (3 - θ) - γ * (θ - 2) ≤ h
  have hθ_ge1 : 1 ≤ θ := by
    have hw0' := hw0 0; have hw1' := hw0 1; have hw2' := hw0 2
    have hs0 : (0 : Fin 3).succ = 1 := rfl
    have hs1 : (1 : Fin 3).succ = 2 := rfl
    have hs2 : (2 : Fin 3).succ = 3 := rfl
    rw [hs0] at hw0'; rw [hs1] at hw1'; rw [hs2] at hw2'
    obtain ⟨j₀, hj₀⟩ := hmax
    match j₀ with
    | 0 => rw [hs0] at hj₀; dsimp only [θ, w]; rw [hs0, hs1, hs2]; linarith
    | 1 => rw [hs1] at hj₀; dsimp only [θ, w]; rw [hs0, hs1, hs2]; linarith
    | 2 => rw [hs2] at hj₀; dsimp only [θ, w]; rw [hs0, hs1, hs2]; linarith
  have hθ_le3 : θ ≤ 3 := by
    have hw0' := hw1 0; have hw1' := hw1 1; have hw2' := hw1 2
    have hs0 : (0 : Fin 3).succ = 1 := rfl
    have hs1 : (1 : Fin 3).succ = 2 := rfl
    have hs2 : (2 : Fin 3).succ = 3 := rfl
    rw [hs0] at hw0'; rw [hs1] at hw1'; rw [hs2] at hw2'
    dsimp only [θ, w]; rw [hs0, hs1, hs2]; linarith
  have hγ_nn : 0 ≤ γ := gamma_fun_nonneg he0 he1.le
  have hγ_le_e : γ ≤ e := gamma_fun_le_self he0
  rcases le_total θ 2 with hθ2 | hθ2
  · have hunif := uniform_centroid_bound hAI hKW hmin_pos u c_off h e h0 hw0 hw1 hmax hK_le he0 he1 hCe
    change θ / 3 - e ≤ h at hunif
    have hdiff : (θ / 3 - e) - (θ / 3 - e * (3 - θ) - γ * (θ - 2)) = (2 - θ) * (e - γ) := by ring
    nlinarith
  · -- On `[2, 3]`: let `z₁ = ρ^(-1/2) ∈ (0, 1]`.
    have hρ_pos : 0 < ρ := by dsimp only [ρ]; rw [← hCe]; exact div_pos (by norm_num) (C_denom_pos he0 he1.le)
    have hρ_ge1 : 1 ≤ ρ := by
      dsimp only [ρ]; rw [← hCe]
      rcases eq_or_lt_of_le he0 with rfl | hp
      · rw [C_fun_zero]
      · rw [← C_fun_zero]; exact (C_fun_strictMonoOn ⟨le_rfl, by norm_num⟩ ⟨he0, he1.le⟩ hp).le
    let z₁ : ℝ := (Real.sqrt ρ)⁻¹
    have hz₁_pos : 0 < z₁ := inv_pos.mpr (Real.sqrt_pos.mpr hρ_pos)
    have hz₁_le1 : z₁ ≤ 1 := inv_le_one_of_one_le₀ (Real.sqrt_one.symm.le.trans (Real.sqrt_le_sqrt hρ_ge1))
    -- Facet contact on `conv(v 1, v 2, v 3)` gives `h ≥ θ - 2`!
    have hfacet : θ - 2 ≤ h := by
      obtain ⟨x, hxK, hxF⟩ := hsupp0
      have hmin_w : ∀ j : Fin 3, θ - 2 ≤ w j := fun j => by
        have hw0' := hw1 0; have hw1' := hw1 1; have hw2' := hw1 2
        have hs0 : (0 : Fin 3).succ = 1 := rfl
        have hs1 : (1 : Fin 3).succ = 2 := rfl
        have hs2 : (2 : Fin 3).succ = 3 := rfl
        rw [hs0] at hw0'; rw [hs1] at hw1'; rw [hs2] at hw2'
        match j with
        | 0 => dsimp only [θ, w]; rw [hs0, hs1, hs2]; linarith
        | 1 => dsimp only [θ, w]; rw [hs0, hs1, hs2]; linarith
        | 2 => dsimp only [θ, w]; rw [hs0, hs1, hs2]; linarith
      have hF_ge : ∀ y ∈ convexHull ℝ (Set.range fun j : Fin 3 => v j.succ), θ - 2 ≤ ⟪u, y⟫ + c_off := by
        have hsub : convexHull ℝ (Set.range fun j : Fin 3 => v j.succ) ⊆
            { y : Rd 3 | θ - 2 - c_off ≤ ⟪u, y⟫ } := by
          refine convexHull_min ?_ (convex_halfSpace_ge (innerSL ℝ u).isLinear _)
          rintro _ ⟨j, rfl⟩
          change θ - 2 - c_off ≤ ⟪u, v j.succ⟫
          linarith [hmin_w j]
        intro y hy
        have h1 : θ - 2 - c_off ≤ ⟪u, y⟫ := hsub hy
        linarith
      exact (hF_ge x hxF).trans (hK_le x hxK)
    -- At `θ = 2 + z₁`, the claimed line equals `z₁`!
    have hline_at_z1 : (2 + z₁) / 3 - e * (3 - (2 + z₁)) - γ * (2 + z₁ - 2) = z₁ := by
      have hγ_eq : γ = (2 / 3 - e) * (Real.sqrt ρ - 1) := by
        dsimp only [γ, ρ]; rw [← hCe]; exact gamma_fun_eq_mul_sqrt he0 he1.le
      rw [hγ_eq]
      have hsq : Real.sqrt ρ * z₁ = 1 := mul_inv_cancel₀ (Real.sqrt_pos.mpr hρ_pos).ne'
      have : (2 + z₁) / 3 - e * (3 - (2 + z₁)) - (2 / 3 - e) * (Real.sqrt ρ - 1) * (2 + z₁ - 2) - z₁ =
          (2 / 3 - e) * (1 - Real.sqrt ρ * z₁) := by ring
      rw [hsq] at this
      linarith
    rcases le_total (2 + z₁) θ with hθ_hi | hθ_lo
    · -- For `θ ≥ 2 + z₁`, the facet line `θ - 2` dominates the claimed line (slope `1` vs `1/3 + e - γ < 1`)!
      have hslope : 1 / 3 + e - γ ≤ 1 := by linarith
      have hdiff : (θ - 2) - (θ / 3 - e * (3 - θ) - γ * (θ - 2)) =
          (θ - (2 + z₁)) * (1 - (1 / 3 + e - γ)) := by
        have : (θ / 3 - e * (3 - θ) - γ * (θ - 2)) - z₁ =
            (θ - (2 + z₁)) * (1 / 3 + e - γ) := by linarith [hline_at_z1]
        linarith
      linarith [mul_nonneg (sub_nonneg.mpr hθ_hi) (sub_nonneg.mpr hslope)]
    · -- For `2 ≤ θ ≤ 2 + z₁`, interpolate via `intercept_ineq` + `prod_ge_extremal` + `geomMean3_concave_interp`!
      rcases eq_or_lt_of_le he0 with rfl | he_pos
      · -- `e = 0`, so `γ = 0`, and `uniform_centroid_bound` gives `θ/3 ≤ h` directly!
        have hunif := uniform_centroid_bound hAI hKW hmin_pos u c_off h 0 h0 hw0 hw1 hmax hK_le le_rfl he1 hCe
        change θ / 3 - 0 ≤ h at hunif
        have hγ0 : γ = 0 := by dsimp [γ, gamma_fun]; norm_num
        rw [hγ0]; linarith
      · -- `0 < e < 1/6`: interpolate between `(θ = 2, c₀ = c_2)` and `(θ = 2 + z₁, c₀ = 0)`!
        let p : ℝ := 1 / 3 + e
        let q : ℝ := 2 / 3 - e
        have hp : 0 < p := by dsimp [p]; linarith
        have hq : 0 < q := by dsimp [q]; linarith
        have hpq : p * q ≠ 0 := (mul_pos hp hq).ne'
        let k₀ : ℝ := e / (p * q)
        have hk₀_pos : 0 < k₀ := div_pos he_pos (mul_pos hp hq)
        let c₂ : ℝ := k₀⁻¹ - q
        have h1kq : 1 - k₀ * q = (1 / 3) / p := by
          dsimp only [k₀]; field_simp [hpq, hp.ne', hq.ne']; dsimp only [p, q]; ring
        have h1kp : 1 + k₀ * p = (2 / 3) / q := by
          dsimp only [k₀]; field_simp [hpq, hp.ne', hq.ne']; dsimp only [p, q]; ring
        have hc₂_pos : 0 < c₂ := by
          have : c₂ = (1 - k₀ * q) / k₀ := by dsimp only [c₂]; field_simp [hk₀_pos.ne']
          rw [this, h1kq]; positivity
        have hc₂_eq : (1 + c₂) ^ 2 * c₂ = ρ * (q + c₂) ^ 3 := by
          have hC2 : (1 - k₀ * q) * (1 + k₀ * p) ^ 2 = ρ := by
            dsimp only [ρ]; rw [← hCe, h1kq, h1kp]
            have hCeq : C_fun e = (4 / 27) / (p * q ^ 2) := by
              dsimp only [C_fun]
              have hp3 : 1 + 3 * e = 3 * p := by dsimp [p]; ring
              have hq3 : 2 - 3 * e = 3 * q := by dsimp [q]; ring
              rw [hp3, hq3]; field_simp [hp.ne', hq.ne']; ring
            rw [hCeq]; field_simp [hp.ne', hq.ne']; ring
          have h1 : q + c₂ = k₀⁻¹ := by dsimp [c₂]; ring
          have h2 : 1 + c₂ = k₀⁻¹ * (1 + k₀ * p) := by dsimp [c₂, p, q]; field_simp [hk₀_pos.ne']; ring
          have h3 : c₂ = k₀⁻¹ * (1 - k₀ * q) := by dsimp [c₂]; field_simp [hk₀_pos.ne']
          rw [h1, h2, h3, ← hC2]; ring
        -- Interpolation parameter `t = (θ - 2) / z₁ ∈ [0, 1]`.
        let t : ℝ := (θ - 2) / z₁
        have ht0 : 0 ≤ t := div_nonneg (by linarith) hz₁_pos.le
        have ht1 : t ≤ 1 := (div_le_one hz₁_pos).mpr (by linarith)
        let c₀ : ℝ := (1 - t) * c₂
        have hc₀ : 0 ≤ c₀ := mul_nonneg (by linarith) hc₂_pos.le
        let L_val : ℝ := (1 - t) * q + t * z₁
        have hL_eq : L_val = θ / 3 - e * (3 - θ) - γ * (θ - 2) := by
          have h1 : θ - 2 = t * z₁ := (div_mul_cancel₀ _ hz₁_pos.ne').symm
          have h2 : z₁ - q = z₁ * (1 / 3 + e - γ) := by dsimp [q]; linarith [hline_at_z1]
          have h3 : (θ / 3 - e * (3 - θ) - γ * (θ - 2)) - q = (θ - 2) * (1 / 3 + e - γ) := by
            dsimp [q]; ring
          have h4 : (θ / 3 - e * (3 - θ) - γ * (θ - 2)) - q = t * (z₁ - q) := by
            rw [h3, h1, mul_assoc, ← h2]
          dsimp only [L_val]; linarith
        -- Apply `geomMean3_concave_interp` with `A = ρ^(1/3) * (q + c₂)`, `B = ρ^(1/3) * z₁`!
        let R3 : ℝ := ρ ^ (1 / 3 : ℝ)
        have hR3_pos : 0 < R3 := Real.rpow_pos_of_pos hρ_pos _
        have hR3_cube : R3 ^ 3 = ρ := by
          dsimp [R3]; rw [← Real.rpow_natCast, ← Real.rpow_mul hρ_pos.le]; norm_num
        have hB3 : (R3 * z₁) ^ 3 = 1 * 1 * z₁ := by
          rw [mul_pow, hR3_cube]
          have hsq : Real.sqrt ρ ^ 2 = ρ := Real.sq_sqrt hρ_pos.le
          dsimp only [z₁]
          have hne : Real.sqrt ρ ≠ 0 := (Real.sqrt_pos.mpr hρ_pos).ne'
          field_simp [hne]; linarith
        have hinterp := geomMean3_concave_interp
          (a₁ := 1 + c₂) (a₂ := 1 + c₂) (a₃ := c₂)
          (b₁ := 1) (b₂ := 1) (b₃ := z₁)
          (A := R3 * (q + c₂)) (B := R3 * z₁) (t := t)
          (by linarith) (by linarith) hc₂_pos.le
          zero_le_one zero_le_one hz₁_pos.le
          (by positivity) (by positivity)
          (by rw [mul_pow, hR3_cube]; linarith [hc₂_eq])
          (by rw [hB3])
          ht0 ht1
        have hLHS_eq : (1 - t) * (R3 * (q + c₂)) + t * (R3 * z₁) = R3 * (L_val + c₀) := by
          dsimp only [L_val, c₀]; ring
        have hRHS_eq : ((1 - t) * (1 + c₂) + t * 1) * ((1 - t) * (1 + c₂) + t * 1) *
            ((1 - t) * c₂ + t * z₁) = (1 + c₀) ^ 2 * (θ - 2 + c₀) := by
          have h1 : t * z₁ = θ - 2 := div_mul_cancel₀ _ hz₁_pos.ne'
          dsimp only [c₀]; rw [h1]; ring
        rw [hLHS_eq, hRHS_eq, mul_pow, hR3_cube] at hinterp
        have hprod_ge := (prod_ge_extremal hw0 hw1 hmax hc₀).2 hθ2
        have hhhc₀ : 0 ≤ h + c₀ := by linarith [hfacet, hc₀]
        have hineq := intercept_ineq hAI hKW hmin_pos u c_off h c₀ h0 hw0 hK_le hc₀ hhhc₀
        have hcube_le : (L_val + c₀) ^ 3 ≤ (h + c₀) ^ 3 := by
          have : ρ * (L_val + c₀) ^ 3 ≤ ρ * (h + c₀) ^ 3 := hinterp.trans (hprod_ge.trans hineq)
          exact le_of_mul_le_mul_left this hρ_pos
        have hL_le_h : L_val ≤ h := by
          by_contra hgt; push Not at hgt
          have hpow : (h + c₀) ^ 3 < (L_val + c₀) ^ 3 :=
            pow_lt_pow_left₀ (by linarith) hhhc₀ (by norm_num)
          linarith
        linarith

end

end EnclosingTetrahedron
