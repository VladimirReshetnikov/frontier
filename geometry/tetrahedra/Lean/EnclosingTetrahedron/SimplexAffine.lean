import EnclosingTetrahedron.SimplexRatios

/-!
# Changing the affine frame

The formulas for height one extend to arbitrary heights, translations and
shears. The cube calculation applies to all nonsingular affine images.
-/

open MeasureTheory Set Matrix
noncomputable section
namespace EnclosingTetrahedron.Simplex

variable {n : ℕ} {K : Set (Vec n)}

def transform (A : Mat n n) (b : Vec n) (x : Vec n) := A *ᵥ x + b

lemma val_eq (A : Mat n n) (b x : Vec n) : val A b x = transform A b x := by
  ext i; simp [val, transform, mulVec, dotProduct, add_comm]

lemma transform_comp (A B : Mat n n) (b c x : Vec n) :
    transform A b (transform B c x) = transform (A * B) (transform A b c) x := by
  simp [transform, mulVec_add, mulVec_mulVec, add_assoc]

lemma transform_compact (hk : IsCompact K) (A : Mat n n) (b : Vec n) :
    IsCompact (transform A b '' K) := by
  apply hk.image
  change Continuous (fun x => Matrix.toLin' A x + b)
  exact (Matrix.toLin' A).continuous_of_finiteDimensional.add continuous_const

lemma volume_transform (K : Set (Vec n)) (A : Mat n n) (b : Vec n) :
    (volume (transform A b '' K)).toReal = |A.det| * (volume K).toReal := by
  have he : (fun x => x + b) ⁻¹' (transform A b '' K) = Matrix.toLin' A '' K := by
    ext y
    simp [transform]
  rw [← measure_preimage_add_right volume b, he, Measure.addHaar_image_linearMap,
    LinearMap.det_toLin', ENNReal.toReal_mul, ENNReal.toReal_ofReal (abs_nonneg _)]

lemma minimum_transform_le (hk : IsCompact K) (A : Mat n n) (b : Vec n) (hd : A.det ≠ 0) :
    |A.det| * minimum K ≤ minimum (transform A b '' K) := by
  apply le_csInf (enclosable (transform_compact hk A b))
  rintro _ ⟨B,c,hf,hp,rfl⟩
  have fit : Fits K (B*A) (transform B c b) 1 := by
    intro x hx
    have hh := hf _ ⟨x,hx,rfl⟩
    simp only [val_eq, transform_comp] at hh ⊢
    exact hh
  have h := minimum_le fit (by rw [det_mul, abs_mul]; exact mul_pos hp (abs_pos.mpr hd))
  rw [det_mul, abs_mul, le_div_iff₀ (by have := abs_pos.mpr hd; positivity)] at h
  rw [le_div_iff₀ (by positivity)]
  linarith

theorem minimum_transform (hk : IsCompact K) (A : Mat n n) (b : Vec n) (hd : A.det ≠ 0) :
    minimum (transform A b '' K) = |A.det| * minimum K := by
  refine le_antisymm ?_ (minimum_transform_le hk A b hd)
  have hi : A⁻¹.det ≠ 0 := by simp [Matrix.det_nonsing_inv, hd]
  have h := minimum_transform_le (transform_compact hk A b) A⁻¹ (-(A⁻¹ *ᵥ b)) hi
  have he : transform A⁻¹ (-(A⁻¹ *ᵥ b)) '' (transform A b '' K) = K := by
    rw [image_image]
    simp [nonsing_inv_mul A (isUnit_iff_ne_zero.mpr hd), transform,
      mulVec_add, mulVec_mulVec]
  rw [he, Matrix.det_nonsing_inv, Ring.inverse_eq_inv, abs_inv, inv_mul_le_iff₀ (abs_pos.mpr hd)] at h
  exact h

theorem ratio_transform (hk : IsCompact K) (A : Mat n n) (b : Vec n) (hd : A.det ≠ 0) :
    ratio (transform A b '' K) = ratio K := by
  rw [ratio, minimum_transform hk A b hd, volume_transform, mul_div_mul_left _ _ (abs_pos.mpr hd).ne',
    ratio]

theorem parallelotope_four (A : Mat 4 4) (b : Vec 4) (hd : A.det ≠ 0) :
    ratio (transform A b '' cube 4) = 32 / 3 := by
  rw [ratio_transform (K := cube 4) isCompact_Icc A b hd, ratio_cube_four]

end EnclosingTetrahedron.Simplex
