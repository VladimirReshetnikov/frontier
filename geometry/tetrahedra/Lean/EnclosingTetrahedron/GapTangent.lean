import EnclosingTetrahedron.GapProducts
import EnclosingTetrahedron.GapDeterminant
import EnclosingTetrahedron.BalancedSupports

/-!
# Volume of the enclosure given by the gap tangents

Section 3 of T37. The normals of the four tangent planes have zero sum.
Their first three rows factor as the reduced gap Laplacian times the three
reference normals. The determinant bound for balanced half spaces therefore
controls the same determinant that occurs in the rooted-tree calculation.
-/

open Set
open scoped RealInnerProductSpace

namespace EnclosingTetrahedron
noncomputable section

private lemma gapWeight_eq (q : Fin 4 → Rd 3) (i j : Fin 4) :
    gapWeight (gap q) i j =
      (if i = j then ∑ k, (gap q k i)⁻¹ else 0) - (gap q i j)⁻¹ := by
  rcases eq_or_ne i j with rfl | hij
  · rw [gapWeight, ite_eq_left rfl, ite_eq_left rfl,
      ← Finset.add_sum_erase _ (fun k => (gap q k i)⁻¹) (Finset.mem_univ i)]
    simp
  · simp [gapWeight, hij]

private lemma gapWeight_col_sum (q : Fin 4 → Rd 3) (j : Fin 4) :
    ∑ i, gapWeight (gap q) i j = 0 := by
  simp only [gapWeight_eq, Finset.sum_sub_distrib, Finset.sum_ite_eq',
    Finset.mem_univ, ite_true, sub_self]

private lemma gapTangent_weights (q : Fin 4 → Rd 3) (i : Fin 4) (x : Rd 3) :
    gapTangent q i x =
      -(∑ j, gapWeight (gap q) i j * (baryP j x - baryP j (q j))) := by
  simp only [gapTangent, gapWeight_eq, sub_mul, ite_mul, zero_mul,
    Finset.sum_sub_distrib, Finset.sum_ite_eq, Finset.mem_univ, ite_true, neg_sub]
  congr 1
  exact Finset.sum_congr rfl fun j _ => by rw [div_eq_mul_inv, mul_comm]

/-- Use normals scaled to remove the denominator four in the barycentric coordinates. -/
private def gapNormal (q : Fin 4 → Rd 3) (i : Fin 4) : Rd 3 :=
  ∑ j, gapWeight (gap q) i j • (-vertP j)

private lemma gapNormal_sum (q : Fin 4 → Rd 3) : ∑ i, gapNormal q i = 0 := by
  unfold gapNormal
  rw [Finset.sum_comm]
  simp only [← Finset.sum_smul, gapWeight_col_sum, zero_smul, Finset.sum_const_zero]

private lemma gapNormal_inner (q : Fin 4 → Rd 3) (i : Fin 4) (x : Rd 3) :
    ⟪gapNormal q i, x⟫ = 4 * (gapTangent q i x - gapTangent q i 0) := by
  rw [gapTangent_weights, gapTangent_weights, neg_sub_neg, ← Finset.sum_sub_distrib,
    Finset.mul_sum, gapNormal, sum_inner]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [inner_smul_left, RCLike.conj_to_real, inner_neg_left]
  simp only [baryP, inner_zero_right]
  ring

private lemma gapNormal_det (q : Fin 4 → Rd 3) :
    (Matrix.of fun i j : Fin 3 => gapNormal q i.castSucc j).det = gapDet (gap q) * (-4) := by
  let A := Matrix.of fun i j : Fin 3 =>
    gapWeight (gap q) i.castSucc j.castSucc - gapWeight (gap q) i.castSucc 3
  let B := Matrix.of fun i j : Fin 3 => (-vertP i.castSucc) j
  have h3 : vertP 3 = -(vertP 0 + vertP 1 + vertP 2) := by
    apply eq_neg_of_add_eq_zero_right
    simpa only [Fin.sum_univ_four] using sum_vertP
  have hM : (Matrix.of fun i j : Fin 3 => gapNormal q i.castSucc j) = A * B := by
    ext i j
    simp only [A, B, Matrix.mul_apply, Matrix.of_apply, gapNormal,
      Fin.sum_univ_four, Fin.sum_univ_three, h3,
      show (0 : Fin 3).castSucc = 0 by rfl, show (1 : Fin 3).castSucc = 1 by rfl,
      show (2 : Fin 3).castSucc = 2 by rfl]
    simp
    ring
  have hB : B.det = -4 := by
    rw [Matrix.det_fin_three]
    simp [B, vertP]
    norm_num
  rw [hM, Matrix.det_mul, hB]
  rfl

/-- Minimality of the normalized enclosing tetrahedron bounds the tangent determinant. -/
theorem gapDet_le {K : Set (Rd 3)} (hmin : minEnclosingVol K = 72)
    {q : Fin 4 → Rd 3} (ht : ∀ i x, x ∈ K → gapTangent q i x ≤ 3) :
    gapDet (gap q) ≤ 64 := by
  let h (i : Fin 4) := 12 - 4 * gapTangent q i 0
  have hs : ∑ i, h i = 48 := by
    simp only [h, Finset.sum_sub_distrib, ← Finset.mul_sum, sum_gapTangent,
      Finset.sum_const, Finset.card_univ, Fintype.card_fin]
    norm_num
  have he : ∀ x ∈ K, ∀ i, ⟪gapNormal q i, x⟫ ≤ h i := by
    intro x hx i
    rw [gapNormal_inner]
    dsimp only [h]
    linarith [ht i x hx]
  have hb := balanced_slack_bound hmin (gapNormal q) h (gapNormal_sum q) he
    (by rw [hs]; norm_num)
  rw [gapNormal_det, hs, abs_mul, abs_neg, abs_of_pos (by norm_num : (0 : ℝ) < 4)] at hb
  linarith [le_abs_self (gapDet (gap q))]

end
end EnclosingTetrahedron
