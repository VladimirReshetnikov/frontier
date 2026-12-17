import EnclosingTetrahedron.SimplexAffine
import Mathlib.Analysis.Convex.Combination

/-!
# Equivalence with the vertex definition of an enclosing simplex

This identifies the coordinate infimum with an infimum over every family
of n+1 affinely independent vertices, measured by Lebesgue volume.
-/
open Matrix MeasureTheory Set
noncomputable section
namespace EnclosingTetrahedron.Simplex
variable {n : ℕ}

def edges (v : Fin (n+1) → Vec n) : Mat n n :=
  Matrix.of fun i j => v j.succ i - v 0 i

lemma independent (v : Fin (n+1) → Vec n) :
    AffineIndependent ℝ v ↔ (edges v).det ≠ 0 := by
  rw [affineIndependent_iff_linearIndependent_vsub ℝ v 0,
    ← linearIndependent_equiv (finSuccAboveEquiv 0),
    ← isUnit_iff_ne_zero, ← Matrix.isUnit_iff_isUnit_det,
    ← Matrix.linearIndependent_cols_iff_isUnit]
  have he : ((fun i : {i : Fin (n+1) // i ≠ 0} => v i -ᵥ v 0) ∘ finSuccAboveEquiv 0) =
      (edges v).col := by
    ext i j
    simp [edges, Matrix.col, finSuccAboveEquiv_apply]
  rw [he]

lemma hull_eq (v : Fin (n+1) → Vec n) :
    convexHull ℝ (range v) = transform (edges v) (v 0) '' standard n := by
  refine Set.Subset.antisymm (convexHull_min ?_ ?_) ?_
  · rintro _ ⟨k,rfl⟩
    cases k using Fin.cases with
    | zero => exact ⟨0, standard_zero _, by simp [transform]⟩
    | succ i =>
      refine ⟨fun j => if j = i then 1 else 0, ⟨fun j => by dsimp; split <;> norm_num, by simp⟩, ?_⟩
      ext j
      simp [transform, edges, mulVec, dotProduct, mul_ite]
  · rintro _ ⟨x,hx,rfl⟩ _ ⟨y,hy,rfl⟩ a b ha hb hab
    refine ⟨a • x + b • y, ⟨?_, ?_⟩, ?_⟩
    · exact fun i => add_nonneg (mul_nonneg ha (hx.1 i)) (mul_nonneg hb (hy.1 i))
    · simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, Finset.sum_add_distrib, ← Finset.mul_sum]
      linarith [mul_le_mul_of_nonneg_left hx.2 ha, mul_le_mul_of_nonneg_left hy.2 hb]
    · change Matrix.toLin' (edges v) (a • x + b • y) + v 0 =
        a • (Matrix.toLin' (edges v) x + v 0) + b • (Matrix.toLin' (edges v) y + v 0)
      rw [map_add, map_smul, map_smul, smul_add, smul_add, add_add_add_comm, ← add_smul,
        hab, one_smul]
  · rintro _ ⟨x,hx,rfl⟩
    let w : Vec (n+1) := join (1-∑ i, x i) x
    have hw : ∀ i ∈ Finset.univ, 0 ≤ w i := by
      intro i _
      cases i using Fin.cases with
      | zero => exact sub_nonneg.mpr hx.2
      | succ i => exact hx.1 i
    have hs : ∑ i, w i = 1 := by simp [w, join, Fin.sum_univ_succ]
    have he : Finset.univ.centerMass w v = transform (edges v) (v 0) x := by
      rw [Finset.centerMass_eq_of_sum_1 _ _ hs]
      ext i
      simp only [Fin.sum_univ_succ, Pi.add_apply, Pi.smul_apply, Finset.sum_apply,
        w, join, Fin.cons_zero, Fin.cons_succ, smul_eq_mul, transform, mulVec,
        dotProduct, edges, of_apply, sub_mul, Finset.sum_sub_distrib]
      simp_rw [mul_comm (x _) (v _ i)]
      rw [← Finset.mul_sum]
      ring
    rw [← he]
    exact Finset.centerMass_mem_convexHull _ hw (by linarith) (fun i _ => mem_range_self i)

lemma region_image (A : Mat n n) (b : Vec n) (hd : A.det ≠ 0) :
    region A b = transform A⁻¹ (-(A⁻¹ *ᵥ b)) '' standard n := by
  have hu := isUnit_iff_ne_zero.mpr hd
  ext x
  change val A b x ∈ standard n ↔ _
  rw [val_eq]
  constructor
  · intro hx
    exact ⟨_,hx,by simp [transform, mulVec_add, mulVec_mulVec, A.nonsing_inv_mul hu]⟩
  · rintro ⟨y,hy,rfl⟩
    simpa [transform, mulVec_add, mulVec_neg, mulVec_mulVec, A.mul_nonsing_inv hu, add_assoc] using hy

lemma image_region (A : Mat n n) (b : Vec n) (hd : A.det ≠ 0) :
    transform A b '' standard n = region A⁻¹ (-(A⁻¹ *ᵥ b)) := by
  rw [region_image _ _ (by simp [Matrix.det_nonsing_inv, hd]), A.nonsing_inv_nonsing_inv (isUnit_iff_ne_zero.mpr hd)]
  simp [mulVec_neg, mulVec_mulVec, A.mul_nonsing_inv (isUnit_iff_ne_zero.mpr hd)]

/-- Full vertex-based statement, with no restriction on the orientation or
the location of the enclosing simplex. -/
theorem minimum_eq_hull_inf (K : Set (Vec n)) :
    minimum K = sInf {w : ℝ | ∃ v : Fin (n+1) → Vec n, AffineIndependent ℝ v ∧
      K ⊆ convexHull ℝ (range v) ∧ w = (volume (convexHull ℝ (range v))).toReal} := by
  rw [minimum_eq_volume_inf]
  congr 1
  ext w
  constructor
  · rintro ⟨A,b,hd,hk,rfl⟩
    let c := -(A⁻¹ *ᵥ b)
    let v : Fin (n+1) → Vec n := Fin.cons (α := fun _ => Vec n) c fun j => (A⁻¹).col j + c
    have he : edges v = A⁻¹ := by
      ext i j; simp [edges, v, Matrix.col]
    have hv : convexHull ℝ (range v) = region A b := by
      rw [hull_eq, he, region_image A b hd]; rfl
    refine ⟨v, (independent v).2 ?_, by rw [hv]; exact hk, by rw [hv]⟩
    rw [he]; simp [Matrix.det_nonsing_inv, hd]
  · rintro ⟨v,hi,hk,rfl⟩
    have hd := (independent v).mp hi
    rw [hull_eq, image_region _ _ hd] at hk ⊢
    exact ⟨_,_,by simp [Matrix.det_nonsing_inv, hd],hk,rfl⟩

end EnclosingTetrahedron.Simplex
