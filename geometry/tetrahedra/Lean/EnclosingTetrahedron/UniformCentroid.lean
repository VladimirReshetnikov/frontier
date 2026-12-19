import EnclosingTetrahedron.InterceptEstimates

/-!
# Uniform centroid estimate

The first part of Lemma 4 controls a supporting plane in every direction
by the same function of the volume ratio. The inclusion in `centroid_tet_subset`
translates this estimate to the original tetrahedron.
-/

open MeasureTheory Filter Topology Set
open scoped RealInnerProductSpace Pointwise

namespace EnclosingTetrahedron

noncomputable section

set_option maxHeartbeats 400000 in
/-- **Lemma 4, part 1 (Uniform centroid control, eq. 9 of `report.tex`):**
If `1 ≤ ρ < 32/27` and `e ∈ [0, 1/6)` satisfies `C_fun e = ρ`, then `h ≥ θ / 3 - e`. -/
theorem uniform_centroid_bound {K : Set (Rd 3)} {v : Fin 4 → Rd 3} (hAI : AffineIndependent ℝ v)
    (hKW : K ⊆ convexHull ℝ (Set.range v)) (hmin_pos : 0 < minEnclosingVol K)
    (u : Rd 3) (c_off h e : ℝ)
    (h0 : ⟪u, v 0⟫ + c_off = 0)
    (hw0 : ∀ j : Fin 3, 0 ≤ ⟪u, v j.succ⟫ + c_off)
    (hw1 : ∀ j : Fin 3, ⟪u, v j.succ⟫ + c_off ≤ 1)
    (hmax : ∃ j : Fin 3, ⟪u, v j.succ⟫ + c_off = 1)
    (hK_le : ∀ x ∈ K, ⟪u, x⟫ + c_off ≤ h)
    (he0 : 0 ≤ e) (he1 : e < 1 / 6)
    (hCe : C_fun e = (volume (convexHull ℝ (Set.range v))).toReal / minEnclosingVol K) :
    ((⟪u, v 1⟫ + c_off) + (⟪u, v 2⟫ + c_off) + (⟪u, v 3⟫ + c_off)) / 3 - e ≤ h := by
  let w : Fin 3 → ℝ := fun j => ⟪u, v j.succ⟫ + c_off
  let θ : ℝ := w 0 + w 1 + w 2
  let ρ : ℝ := (volume (convexHull ℝ (Set.range v))).toReal / minEnclosingVol K
  change θ / 3 - e ≤ h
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
  rcases eq_or_lt_of_le he0 with rfl | he_pos
  · -- `e = 0` means `ρ = 1`, so `W` is a minimum enclosing tetrahedron!
    rw [C_fun_zero] at hCe
    by_contra hlt; push Not at hlt
    have hgap : 0 < θ - 3 * h := by linarith
    have hineq_all : ∀ c₀ : ℝ, 0 ≤ c₀ → 0 ≤ h + c₀ →
        (w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀) ≤ (h + c₀) ^ 3 := fun c₀ hc₀ hhc₀ => by
      have := intercept_ineq hAI hKW hmin_pos u c_off h c₀ h0 hw0 hK_le hc₀ hhc₀
      dsimp only at this
      rw [← hCe, one_mul] at this; exact this
    -- Pick large `c₀ > max 0 (-h)` so the `c₀^2 (θ - 3h)` term dominates.
    let M : ℝ := |w 0 * w 1 + w 0 * w 2 + w 1 * w 2 - 3 * h ^ 2| + |w 0 * w 1 * w 2 - h ^ 3| + 1
    let c₀ : ℝ := max (max 0 (-h)) (2 * M / (θ - 3 * h) + 1)
    have hc₀_0 : 0 ≤ c₀ := (le_max_left 0 (-h)).trans (le_max_left _ _)
    have hhc₀ : 0 ≤ h + c₀ := by linarith [(le_max_right 0 (-h)).trans (le_max_left _ (2 * M / (θ - 3 * h) + 1))]
    have hc₀_big : 2 * M / (θ - 3 * h) + 1 ≤ c₀ := le_max_right _ _
    have hc₀_ge1 : 1 ≤ c₀ := by
      have : 0 ≤ 2 * M / (θ - 3 * h) := div_nonneg (by dsimp [M]; positivity) hgap.le
      linarith
    have h1 := hineq_all c₀ hc₀_0 hhc₀
    have hexp : (w 0 + c₀) * (w 1 + c₀) * (w 2 + c₀) - (h + c₀) ^ 3 =
        c₀ ^ 2 * (θ - 3 * h) + c₀ * (w 0 * w 1 + w 0 * w 2 + w 1 * w 2 - 3 * h ^ 2) +
        (w 0 * w 1 * w 2 - h ^ 3) := by dsimp [θ]; ring
    have hdom : c₀ * (θ - 3 * h) > 2 * M := by
      have h2 := (div_le_iff₀ hgap).mp (by linarith : 2 * M / (θ - 3 * h) ≤ c₀ - 1)
      linarith
    have hA1 : -|w 0 * w 1 + w 0 * w 2 + w 1 * w 2 - 3 * h ^ 2| ≤
        w 0 * w 1 + w 0 * w 2 + w 1 * w 2 - 3 * h ^ 2 := neg_abs_le _
    have hA2 : -|w 0 * w 1 * w 2 - h ^ 3| ≤ w 0 * w 1 * w 2 - h ^ 3 := neg_abs_le _
    have hpos : 0 < c₀ ^ 2 * (θ - 3 * h) + c₀ * (w 0 * w 1 + w 0 * w 2 + w 1 * w 2 - 3 * h ^ 2) +
        (w 0 * w 1 * w 2 - h ^ 3) := by
      dsimp only [M] at hdom
      nlinarith [abs_nonneg (w 0 * w 1 + w 0 * w 2 + w 1 * w 2 - 3 * h ^ 2),
        abs_nonneg (w 0 * w 1 * w 2 - h ^ 3)]
    linarith
  · -- `0 < e < 1/6`: use `k₀ = e / (p * q)` with `p = 1/3 + e`, `q = 2/3 - e`!
    by_contra hlt; push Not at hlt
    let p : ℝ := 1 / 3 + e
    let q : ℝ := 2 / 3 - e
    have hp : 0 < p := by dsimp [p]; linarith
    have hq : 0 < q := by dsimp [q]; linarith
    let k₀ : ℝ := e / (p * q)
    have hk₀_pos : 0 < k₀ := div_pos he_pos (mul_pos hp hq)
    have hk₀_lt1 : k₀ < 1 := by
      dsimp only [k₀, p, q]
      rw [div_lt_one (by nlinarith)]
      nlinarith
    have hh_le1 : h ≤ 1 := by linarith
    have hprod := intercept_prod_le hAI hKW hmin_pos u c_off h k₀ h0 hw0 hK_le hh_le1 hk₀_pos.le hk₀_lt1
    -- Rewrite `hprod` with `c₀ = k₀⁻¹ - h > k₀⁻¹ - (θ/3 - e)`!
    -- Even better: `1 + k₀ (w_j - h) > 1 + k₀ (w_j - (θ/3 - e))` since `h < θ/3 - e`!
    let h₀ : ℝ := θ / 3 - e
    have hfac_lt : ∀ j : Fin 3, 1 + k₀ * (w j - h₀) < 1 + k₀ * (w j - h) := fun j => by
      dsimp only [h₀]; nlinarith
    have hpq : p * q ≠ 0 := (mul_pos hp hq).ne'
    have h1kq_eq : 1 - k₀ * q = (1 / 3) / p := by
      dsimp only [k₀]; field_simp [hpq, hp.ne', hq.ne']; dsimp only [p, q]; ring
    have h1kq_nn : 0 ≤ 1 - k₀ * q := by rw [h1kq_eq]; positivity
    -- Check `0 < 1 + k₀ (w j - h₀)` for all `j`: since `w j ≥ 0` and `h₀ ≤ 1 - e`,
    -- `1 - k₀ h₀ ≥ 1 - k₀ (1 - e) > 0`!
    have h1kh0_pos : ∀ j : Fin 3, 0 < 1 + k₀ * (w j - h₀) := fun j => by
      have h1 : 1 - k₀ * (1 - e) = (2 / 9 - 2 / 3 * e) / (p * q) := by
        dsimp only [k₀]; field_simp [hpq, hp.ne', hq.ne']; dsimp only [p, q]; ring
      have hpos1 : 0 < 1 - k₀ * (1 - e) := by rw [h1]; exact div_pos (by linarith) (mul_pos hp hq)
      have hwj := hw0 j
      dsimp only [h₀]; nlinarith
    have hstrict : (1 + k₀ * (w 0 - h₀)) * (1 + k₀ * (w 1 - h₀)) * (1 + k₀ * (w 2 - h₀)) < ρ := by
      calc (1 + k₀ * (w 0 - h₀)) * (1 + k₀ * (w 1 - h₀)) * (1 + k₀ * (w 2 - h₀))
          < (1 + k₀ * (w 0 - h)) * (1 + k₀ * (w 1 - h)) * (1 + k₀ * (w 2 - h)) := by
            have h01 := mul_lt_mul'' (hfac_lt 0) (hfac_lt 1) (h1kh0_pos 0).le (h1kh0_pos 1).le
            exact mul_lt_mul'' h01 (hfac_lt 2) (mul_nonneg (h1kh0_pos 0).le (h1kh0_pos 1).le) (h1kh0_pos 2).le
        _ ≤ ρ := hprod
    -- By `prod_ge_extremal` with `c₀' = k₀⁻¹ - h₀ ≥ 0`, bound the product from below at the extremal triple!
    let c₀' : ℝ := k₀⁻¹ - h₀
    have hc₀'_nn : 0 ≤ c₀' := by
      have h1 : 0 < 1 - k₀ * h₀ := by
        have hpos1 : 0 < 1 - k₀ * (1 - e) := by
          have : 1 - k₀ * (1 - e) = (2 / 9 - 2 / 3 * e) / (p * q) := by
            dsimp only [k₀]; field_simp [hpq, hp.ne', hq.ne']; dsimp only [p, q]; ring
          rw [this]; exact div_pos (by linarith) (mul_pos hp hq)
        dsimp [h₀]; nlinarith
      dsimp only [c₀']
      have : k₀ * (k₀⁻¹ - h₀) = 1 - k₀ * h₀ := by field_simp [hk₀_pos.ne']
      exact nonneg_of_mul_nonneg_right (by linarith) hk₀_pos
    have hfac_eq : (1 + k₀ * (w 0 - h₀)) * (1 + k₀ * (w 1 - h₀)) * (1 + k₀ * (w 2 - h₀)) =
        k₀ ^ 3 * ((w 0 + c₀') * (w 1 + c₀') * (w 2 + c₀')) := by
      dsimp only [c₀']; field_simp [hk₀_pos.ne']; ring
    -- Key algebraic identity at `θ = 2`: `(1 - k₀ q) * (1 + k₀ p)^2 = C_fun e = ρ`!
    have hC_at_2 : (1 - k₀ * q) * (1 + k₀ * p) ^ 2 = ρ := by
      dsimp only [ρ]; rw [← hCe]
      have h1 : 1 - k₀ * q = (1 / 3) / p := h1kq_eq
      have h2 : 1 + k₀ * p = (2 / 3) / q := by
        dsimp only [k₀]; field_simp [hpq, hp.ne', hq.ne']; dsimp only [p, q]; ring
      rw [h1, h2]
      have hCeq : C_fun e = (4 / 27) / (p * q ^ 2) := by
        dsimp only [C_fun]
        have hp3 : 1 + 3 * e = 3 * p := by dsimp [p]; ring
        have hq3 : 2 - 3 * e = 3 * q := by dsimp [q]; ring
        rw [hp3, hq3]; field_simp [hp.ne', hq.ne']; ring
      rw [hCeq]; field_simp [hp.ne', hq.ne']; ring
    -- Use `geomMean3_concave_interp` on `[1, 2]` and `[2, 3]`!
    -- At `θ = 1`: `(1 + k₀(1 - (1/3 - e))) * (1 + k₀(0 - (1/3 - e)))^2 = ρ + 4 k₀^3 / 27 ≥ ρ`.
    have hC_at_1 : ρ ≤ (1 + k₀ * (1 - (1 / 3 - e))) * (1 - k₀ * (1 / 3 - e)) ^ 2 := by
      rw [← hC_at_2]
      have hdiff : (1 + k₀ * (1 - (1 / 3 - e))) * (1 - k₀ * (1 / 3 - e)) ^ 2 -
          (1 - k₀ * q) * (1 + k₀ * p) ^ 2 = 4 * k₀ ^ 3 / 27 := by
        dsimp only [p, q]; ring
      linarith [show 0 ≤ 4 * k₀ ^ 3 / 27 by positivity]
    -- At `θ = 3`: `(1 + k₀ e)^3 ≥ ρ` by AM–GM: `1 + k₀ e = ((1 - k₀ q) + 2(1 + k₀ p)) / 3`!
    have hC_at_3 : ρ ≤ (1 + k₀ * e) ^ 3 := by
      rw [← hC_at_2]
      have ha1 : 0 ≤ 1 - k₀ * q := h1kq_nn
      have ha2 : 0 ≤ 1 + k₀ * p := by positivity
      have ham := Real.geom_mean_le_arith_mean3_weighted
        (by norm_num : (0 : ℝ) ≤ 1 / 3) (by norm_num : (0 : ℝ) ≤ 1 / 3)
        (by norm_num : (0 : ℝ) ≤ 1 / 3) ha1 ha2 ha2 (by norm_num)
      have hpow := pow_le_pow_left₀ (by positivity) ham 3
      have hlhs : ((1 - k₀ * q) ^ (1 / 3 : ℝ) * (1 + k₀ * p) ^ (1 / 3 : ℝ) *
          (1 + k₀ * p) ^ (1 / 3 : ℝ)) ^ 3 = (1 - k₀ * q) * (1 + k₀ * p) ^ 2 := by
        rw [mul_pow, mul_pow]
        have hr : ∀ z : ℝ, 0 ≤ z → (z ^ (1 / 3 : ℝ)) ^ (3 : ℕ) = z := fun z hz => by
          rw [← Real.rpow_natCast, ← Real.rpow_mul hz]; norm_num
        rw [hr _ ha1, hr _ ha2]; ring
      have hrhs : (1 / 3 : ℝ) * (1 - k₀ * q) + (1 / 3 : ℝ) * (1 + k₀ * p) +
          (1 / 3 : ℝ) * (1 + k₀ * p) = 1 + k₀ * e := by dsimp [p, q]; ring
      rw [hlhs, hrhs] at hpow
      exact hpow
    have ⟨hlo, hhi⟩ := prod_ge_extremal hw0 hw1 hmax hc₀'_nn
    have hρ_pos : 0 < ρ := by dsimp only [ρ]; rw [← hCe]; exact div_pos (by norm_num) (C_denom_pos he0 he1.le)
    let R3 := ρ ^ (1 / 3 : ℝ)
    have hR3_nn : 0 ≤ R3 := by positivity
    have hR3_cube : R3 ^ 3 = ρ := by
      dsimp [R3]; rw [← Real.rpow_natCast, ← Real.rpow_mul hρ_pos.le]; norm_num
    have h1k3e_nn : 0 ≤ 1 - k₀ * (1 / 3 - e) := by
      have : 1 - k₀ * q ≤ 1 - k₀ * (1 / 3 - e) :=
        sub_le_sub_left (mul_le_mul_of_nonneg_left (by dsimp [q]; linarith) hk₀_pos.le) 1
      linarith
    rcases le_total θ 2 with hθ2 | hθ2
    · -- `1 ≤ θ ≤ 2`: interpolate between `θ = 1` and `θ = 2` with `t = θ - 1 ∈ [0, 1]`.
      have hge_ext := hlo hθ2
      have hprod_ge : (1 + k₀ * (1 - h₀)) * (1 + k₀ * (θ - 1 - h₀)) * (1 - k₀ * h₀) ≤
          (1 + k₀ * (w 0 - h₀)) * (1 + k₀ * (w 1 - h₀)) * (1 + k₀ * (w 2 - h₀)) := by
        rw [hfac_eq]
        have heq : (1 + k₀ * (1 - h₀)) * (1 + k₀ * (θ - 1 - h₀)) * (1 - k₀ * h₀) =
            k₀ ^ 3 * ((1 + c₀') * (θ - 1 + c₀') * c₀') := by
          dsimp only [c₀']; field_simp [hk₀_pos.ne']; ring
        rw [heq]
        exact mul_le_mul_of_nonneg_left hge_ext (pow_nonneg hk₀_pos.le 3)
      have hinterp := geomMean3_concave_interp
        (a₁ := 1 + k₀ * (1 - (1 / 3 - e))) (a₂ := 1 - k₀ * (1 / 3 - e)) (a₃ := 1 - k₀ * (1 / 3 - e))
        (b₁ := 1 + k₀ * p) (b₂ := 1 + k₀ * p) (b₃ := 1 - k₀ * q)
        (A := R3) (B := R3) (t := θ - 1)
        (add_nonneg zero_le_one (mul_nonneg hk₀_pos.le (by linarith))) h1k3e_nn h1k3e_nn
        (by positivity) (by positivity) h1kq_nn
        hR3_nn hR3_nn
        (by rw [hR3_cube, show (1 + k₀ * (1 - (1 / 3 - e))) * (1 - k₀ * (1 / 3 - e)) *
          (1 - k₀ * (1 / 3 - e)) = (1 + k₀ * (1 - (1 / 3 - e))) * (1 - k₀ * (1 / 3 - e)) ^ 2 by ring]; exact hC_at_1)
        (le_of_eq (by rw [hR3_cube, ← hC_at_2]; ring))
        (by linarith) (by linarith)
      have hlin1 : (1 - (θ - 1)) * R3 + (θ - 1) * R3 = R3 := by ring
      have hlin2 : ((1 - (θ - 1)) * (1 + k₀ * (1 - (1 / 3 - e))) + (θ - 1) * (1 + k₀ * p)) *
          ((1 - (θ - 1)) * (1 - k₀ * (1 / 3 - e)) + (θ - 1) * (1 + k₀ * p)) *
          ((1 - (θ - 1)) * (1 - k₀ * (1 / 3 - e)) + (θ - 1) * (1 - k₀ * q)) =
          (1 + k₀ * (1 - h₀)) * (1 + k₀ * (θ - 1 - h₀)) * (1 - k₀ * h₀) := by
        dsimp only [p, q, h₀]; ring
      rw [hlin1, hR3_cube, hlin2] at hinterp
      linarith
    · -- `2 ≤ θ ≤ 3`: interpolate between `θ = 2` and `θ = 3` with `t = θ - 2 ∈ [0, 1]`.
      have hge_ext := hhi hθ2
      have hprod_ge : (1 + k₀ * (1 - h₀)) ^ 2 * (1 + k₀ * (θ - 2 - h₀)) ≤
          (1 + k₀ * (w 0 - h₀)) * (1 + k₀ * (w 1 - h₀)) * (1 + k₀ * (w 2 - h₀)) := by
        rw [hfac_eq]
        have heq : (1 + k₀ * (1 - h₀)) ^ 2 * (1 + k₀ * (θ - 2 - h₀)) =
            k₀ ^ 3 * ((1 + c₀') ^ 2 * (θ - 2 + c₀')) := by
          dsimp only [c₀']; field_simp [hk₀_pos.ne']; ring
        rw [heq]
        exact mul_le_mul_of_nonneg_left hge_ext (pow_nonneg hk₀_pos.le 3)
      have hinterp := geomMean3_concave_interp
        (a₁ := 1 + k₀ * p) (a₂ := 1 + k₀ * p) (a₃ := 1 - k₀ * q)
        (b₁ := 1 + k₀ * e) (b₂ := 1 + k₀ * e) (b₃ := 1 + k₀ * e)
        (A := R3) (B := R3) (t := θ - 2)
        (by positivity) (by positivity) h1kq_nn
        (by positivity) (by positivity) (by positivity)
        hR3_nn hR3_nn
        (le_of_eq (by rw [hR3_cube, ← hC_at_2]; ring))
        (by rw [hR3_cube, show (1 + k₀ * e) * (1 + k₀ * e) * (1 + k₀ * e) =
          (1 + k₀ * e) ^ 3 by ring]; exact hC_at_3)
        (by linarith) (by linarith)
      have hlin1 : (1 - (θ - 2)) * R3 + (θ - 2) * R3 = R3 := by ring
      have hlin2 : ((1 - (θ - 2)) * (1 + k₀ * p) + (θ - 2) * (1 + k₀ * e)) *
          ((1 - (θ - 2)) * (1 + k₀ * p) + (θ - 2) * (1 + k₀ * e)) *
          ((1 - (θ - 2)) * (1 - k₀ * q) + (θ - 2) * (1 + k₀ * e)) =
          (1 + k₀ * (1 - h₀)) ^ 2 * (1 + k₀ * (θ - 2 - h₀)) := by
        dsimp only [p, q, h₀]; ring
      rw [hlin1, hR3_cube, hlin2] at hinterp
      linarith

/-- Unnormalized Minkowski inclusion (eq. 11 of `report.tex`):
if `Q_W` is the facet-centroid tetrahedron of `W = conv(v)` enclosing `K` and `C_fun e = ρ`,
then `Q_W ⊆ K + e • (W + (-W))`. -/
theorem centroid_tet_subset {K : Set (Rd 3)} (hKcomp : IsCompact K) (hKconv : Convex ℝ K)
    (hKne : K.Nonempty) (hmin_pos : 0 < minEnclosingVol K)
    {v : Fin 4 → Rd 3} (hAI : AffineIndependent ℝ v)
    (hKW : K ⊆ convexHull ℝ (Set.range v))
    {e : ℝ} (he0 : 0 ≤ e) (he1 : e < 1 / 6)
    (hCe : C_fun e = (volume (convexHull ℝ (Set.range v))).toReal / minEnclosingVol K) :
    let W := convexHull ℝ (Set.range v)
    let Q_W := convexHull ℝ (Set.range fun i : Fin 4 => (1 / 3 : ℝ) • ∑ j ∈ Finset.univ.erase i, v j)
    Q_W ⊆ K + e • (W + (-W)) := by
  intro W Q_W
  have hWcomp : IsCompact W := (Set.finite_range v).isCompact_convexHull (𝕜 := ℝ)
  have hWne : W.Nonempty := ⟨v 0, subset_convexHull ℝ _ (Set.mem_range_self 0)⟩
  have hQWcomp : IsCompact Q_W := (Set.finite_range _).isCompact_convexHull (𝕜 := ℝ)
  have hQWne : Q_W.Nonempty := ⟨_, subset_convexHull ℝ _ (Set.mem_range_self (0 : Fin 4))⟩
  have hRHScomp : IsCompact (K + e • (W + (-W))) :=
    hKcomp.add ((hWcomp.add hWcomp.neg).smul e)
  have hRHSconv : Convex ℝ (K + e • (W + (-W))) :=
    hKconv.add (((convex_convexHull ℝ _).add (convex_convexHull ℝ _).neg).smul e)
  have hRHSne : (K + e • (W + (-W))).Nonempty := hKne.add (hWne.add hWne.neg).smul_set
  refine subset_of_supportFun_le hQWcomp hRHScomp hRHSne hRHSconv fun u => ?_
  by_cases hu : u = 0
  · subst hu
    have h0 : ∀ S : Set (Rd 3), S.Nonempty → supportFun S 0 = 0 := fun S ⟨x, hx⟩ => by
      simp only [supportFun, inner_zero_left]
      have : (fun _ : Rd 3 => (0 : ℝ)) '' S = {0} := by
        ext r; simp only [Set.mem_image, Set.mem_singleton_iff]
        exact ⟨by rintro ⟨_, _, rfl⟩; rfl, by rintro rfl; exact ⟨x, hx, rfl⟩⟩
      rw [this, csSup_singleton]
    rw [h0 _ hQWne, h0 _ hRHSne]
  · -- Pick vertices `i₀, i₁` minimizing and maximizing `⟪u, v i⟫`.
    obtain ⟨i₀, _, hi₀⟩ := Finset.exists_min_image Finset.univ (fun i : Fin 4 => ⟪u, v i⟫) Finset.univ_nonempty
    obtain ⟨i₁, _, hi₁⟩ := Finset.exists_max_image Finset.univ (fun i : Fin 4 => ⟪u, v i⟫) Finset.univ_nonempty
    let m₀ := ⟪u, v i₀⟫
    let M₀ := ⟪u, v i₁⟫
    have hmM : m₀ < M₀ := by
      have hle : m₀ ≤ M₀ := hi₀ i₁ (Finset.mem_univ i₁)
      refine lt_of_le_of_ne hle fun heq => hu ?_
      -- If `⟪u, v i⟫ = m₀` for all `i`, then `u ⊥ (v j.succ - v 0)` for all `j`, so `u = 0`!
      have hconst : ∀ i : Fin 4, ⟪u, v i⟫ = m₀ := fun i =>
        le_antisymm (heq ▸ hi₁ i (Finset.mem_univ i)) (hi₀ i (Finset.mem_univ i))
      have hdet := (affineIndependent_iff_tetEdgeMatrix_det_ne_zero v).mp hAI
      have hbij : Function.Bijective (tetEdgeMap v) := by
        have hinj := linearMap_injective_of_det_ne_zero (by rw [tetEdgeMap_det]; exact hdet)
        exact ⟨hinj, LinearMap.surjective_of_injective hinj⟩
      obtain ⟨a, ha⟩ := hbij.2 u
      have huu : ⟪u, u⟫ = 0 := by
        nth_rw 2 [← ha]
        have h1 := eq_sum_single_fin3 a
        rw [h1, map_sum, inner_sum]
        refine Finset.sum_eq_zero fun j _ => ?_
        rw [map_smul, tetEdgeMap_apply_single, inner_smul_right, inner_sub_right, hconst, hconst,
          sub_self, mul_zero]
      exact inner_self_eq_zero.mp huu
    let σ : Equiv.Perm (Fin 4) := Equiv.swap 0 i₀
    let v' : Fin 4 → Rd 3 := v ∘ σ
    have hAI' : AffineIndependent ℝ v' := hAI.comp_embedding σ.toEmbedding
    have hrange' : Set.range v' = Set.range v := by
      ext y; exact ⟨by rintro ⟨k, rfl⟩; exact ⟨σ k, rfl⟩,
        by rintro ⟨k, rfl⟩; exact ⟨σ.symm k, by simp [v']⟩⟩
    have hW' : convexHull ℝ (Set.range v') = W := by rw [hrange']
    let u' : Rd 3 := (M₀ - m₀)⁻¹ • u
    let c_off : ℝ := -m₀ / (M₀ - m₀)
    have hpos : 0 < M₀ - m₀ := sub_pos.mpr hmM
    have h0 : ⟪u', v' 0⟫ + c_off = 0 := by
      simp only [u', c_off, v', σ, Function.comp_apply, Equiv.swap_apply_left, inner_smul_left,
        RCLike.conj_to_real]
      dsimp only [m₀]; field_simp [hpos.ne']; ring
    have hw0 : ∀ j : Fin 3, 0 ≤ ⟪u', v' j.succ⟫ + c_off := fun j => by
      simp only [u', c_off, inner_smul_left, RCLike.conj_to_real]
      have hge := hi₀ (σ j.succ) (Finset.mem_univ _)
      have : (M₀ - m₀)⁻¹ * ⟪u, v' j.succ⟫ + -m₀ / (M₀ - m₀) = (⟪u, v (σ j.succ)⟫ - m₀) / (M₀ - m₀) := by
        dsimp [v']; ring
      rw [this]; exact div_nonneg (sub_nonneg.mpr hge) hpos.le
    have hw1 : ∀ j : Fin 3, ⟪u', v' j.succ⟫ + c_off ≤ 1 := fun j => by
      simp only [u', c_off, inner_smul_left, RCLike.conj_to_real]
      have hle := hi₁ (σ j.succ) (Finset.mem_univ _)
      have : (M₀ - m₀)⁻¹ * ⟪u, v' j.succ⟫ + -m₀ / (M₀ - m₀) = (⟪u, v (σ j.succ)⟫ - m₀) / (M₀ - m₀) := by
        dsimp [v']; ring
      rw [this]; exact (div_le_one hpos).mpr (sub_le_sub_right hle m₀)
    have hmax : ∃ j : Fin 3, ⟪u', v' j.succ⟫ + c_off = 1 := by
      have hne : σ.symm i₁ ≠ 0 := by
        intro h0'; have := congrArg σ h0'; simp [σ] at this
        have heq : M₀ = m₀ := by dsimp [M₀, m₀]; rw [this]
        linarith
      refine ⟨(σ.symm i₁).pred hne, ?_⟩
      simp only [u', c_off, v', Function.comp_apply, Fin.succ_pred, Equiv.apply_symm_apply,
        inner_smul_left, RCLike.conj_to_real]
      dsimp only [M₀] at hpos ⊢; field_simp [hpos.ne']; ring
    let h_val : ℝ := (supportFun K u - m₀) / (M₀ - m₀)
    have hK_le : ∀ x ∈ K, ⟪u', x⟫ + c_off ≤ h_val := fun x hx => by
      simp only [u', c_off, h_val, inner_smul_left, RCLike.conj_to_real]
      have hle := inner_le_supportFun hKcomp hx u
      have : (M₀ - m₀)⁻¹ * ⟪u, x⟫ + -m₀ / (M₀ - m₀) = (⟪u, x⟫ - m₀) / (M₀ - m₀) := by ring
      rw [this]; exact div_le_div_of_nonneg_right (sub_le_sub_right hle m₀) hpos.le
    have hub := uniform_centroid_bound hAI' (hW'.symm ▸ hKW) hmin_pos u' c_off h_val e h0 hw0 hw1
      hmax hK_le he0 he1 (hW'.symm ▸ hCe)
    -- Compute `supportFun Q_W u ≤ ((⟪u, v' 1⟫ + ⟪u, v' 2⟫ + ⟪u, v' 3⟫) / 3)` and
    -- `supportFun (W + (-W)) u = M₀ - m₀`.
    have hQW_le : supportFun Q_W u ≤ (⟪u, v' 1⟫ + ⟪u, v' 2⟫ + ⟪u, v' 3⟫) / 3 := by
      have hQWne : Q_W.Nonempty := ⟨_, subset_convexHull ℝ _ (Set.mem_range_self 0)⟩
      rw [supportFun_le_iff hQWcomp hQWne]
      intro x hx
      have hsub_half : Q_W ⊆ { z : Rd 3 | ⟪u, z⟫ ≤ (⟪u, v' 1⟫ + ⟪u, v' 2⟫ + ⟪u, v' 3⟫) / 3 } := by
        refine convexHull_min ?_ (convex_halfSpace_le (innerSL ℝ u).isLinear _)
        rintro _ ⟨i, rfl⟩
        change ⟪u, (1 / 3 : ℝ) • ∑ j ∈ Finset.univ.erase i, v j⟫ ≤ _
        rw [inner_smul_right, inner_sum]
        have htot : ∑ j : Fin 4, ⟪u, v j⟫ = ⟪u, v' 0⟫ + ⟪u, v' 1⟫ + ⟪u, v' 2⟫ + ⟪u, v' 3⟫ := by
          rw [← Equiv.sum_comp σ (fun j => ⟪u, v j⟫), Fin.sum_univ_four]
          rfl
        have hsplit := Finset.add_sum_erase Finset.univ (fun j => ⟪u, v j⟫) (Finset.mem_univ i)
        have hge_i : ⟪u, v' 0⟫ ≤ ⟪u, v i⟫ := by
          simp only [v', σ, Function.comp_apply, Equiv.swap_apply_left]; exact hi₀ i (Finset.mem_univ i)
        linarith
      exact hsub_half hx
    have hWW : supportFun (W + (-W)) u = M₀ - m₀ := by
      rw [supportFun_add hWcomp hWne hWcomp.neg hWne.neg, supportFun_neg hWcomp hWne]
      have hsupW : supportFun W u = M₀ := by
        refine le_antisymm ?_ (inner_le_supportFun hWcomp (subset_convexHull ℝ _ (Set.mem_range_self i₁)) u)
        rw [supportFun_le_iff hWcomp hWne]
        intro x hx
        exact (convexHull_min (by rintro _ ⟨i, rfl⟩; exact hi₁ i (Finset.mem_univ i))
          (convex_halfSpace_le (innerSL ℝ u).isLinear M₀)) hx
      have hsupnW : supportFun W (-u) = -m₀ := by
        refine le_antisymm ?_ (by
          have := inner_le_supportFun hWcomp (subset_convexHull ℝ _ (Set.mem_range_self i₀)) (-u)
          rwa [inner_neg_left] at this)
        rw [supportFun_le_iff hWcomp hWne]
        intro x hx
        exact (convexHull_min (by
          rintro _ ⟨i, rfl⟩; change ⟪-u, v i⟫ ≤ -m₀; rw [inner_neg_left]; linarith [hi₀ i (Finset.mem_univ i)])
          (convex_halfSpace_le (innerSL ℝ (-u)).isLinear (-m₀))) hx
      rw [hsupW, hsupnW]; ring
    rw [supportFun_add hKcomp hKne ((hWcomp.add hWcomp.neg).smul e) (hWne.add hWne.neg).smul_set,
      supportFun_smul_nonneg (hWcomp.add hWcomp.neg) (hWne.add hWne.neg) he0, hWW]
    -- Multiply `hub` by `M₀ - m₀ > 0`!
    have hsum_u' : (⟪u', v' 1⟫ + c_off) + (⟪u', v' 2⟫ + c_off) + (⟪u', v' 3⟫ + c_off) =
        (⟪u, v' 1⟫ + ⟪u, v' 2⟫ + ⟪u, v' 3⟫ - 3 * m₀) / (M₀ - m₀) := by
      simp only [u', c_off, inner_smul_left, RCLike.conj_to_real]; ring
    rw [hsum_u'] at hub
    have hmul := mul_le_mul_of_nonneg_right hub hpos.le
    dsimp only [h_val] at hmul
    have h1 : ((⟪u, v' 1⟫ + ⟪u, v' 2⟫ + ⟪u, v' 3⟫ - 3 * m₀) / (M₀ - m₀) / 3 - e) * (M₀ - m₀) =
        (⟪u, v' 1⟫ + ⟪u, v' 2⟫ + ⟪u, v' 3⟫) / 3 - m₀ - e * (M₀ - m₀) := by
      field_simp [hpos.ne']
    have h2 : (supportFun K u - m₀) / (M₀ - m₀) * (M₀ - m₀) = supportFun K u - m₀ :=
      div_mul_cancel₀ _ hpos.ne'
    rw [h1, h2] at hmul
    linarith

end

end EnclosingTetrahedron
