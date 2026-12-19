import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

/-!
# The tangent determinant and directed triangles (T37, Sections 2–4)

The twelve gaps are the off-diagonal entries of a 4 by 4 array. We compute
the determinant on the zero-sum hyperplane in three coordinates. The
expansion groups the 64 rooted trees into 16 rows. Each row uses each of
the twelve directed edges exactly once, so a four-term arithmetic–geometric
mean inequality suffices. The calculation uses no real roots or external
certificates.
-/

namespace EnclosingTetrahedron

noncomputable section

/-- Product of the twelve gaps. The diagonal entries are ignored. -/
def gapProduct (G : Fin 4 → Fin 4 → ℝ) : ℝ :=
  ∏ i : Fin 4, ∏ j ∈ Finset.univ.erase i, G i j

/-- The column Laplacian of the reciprocal gaps, with arrow j → i weighted by 1/Gᵢⱼ. -/
def gapWeight (G : Fin 4 → Fin 4 → ℝ) (i j : Fin 4) : ℝ :=
  if i = j then ∑ k ∈ Finset.univ.erase i, (G k i)⁻¹ else -(G i j)⁻¹

/-- Eliminate the last coordinate using the zero-sum relation. -/
def gapDet (G : Fin 4 → Fin 4 → ℝ) : ℝ :=
  (Matrix.of fun i j : Fin 3 =>
    gapWeight G i.castSucc j.castSucc - gapWeight G i.castSucc 3).det

/-- Sum of the two oriented three-cycle monomials on a triangle. -/
def gapTriangle (G : Fin 4 → Fin 4 → ℝ) (i j k : Fin 4) : ℝ :=
  G i j * G j k * G k i + G i k * G k j * G j i

private lemma erase0 : Finset.univ.erase (0 : Fin 4) = {1, 2, 3} := by decide
private lemma erase1 : Finset.univ.erase (1 : Fin 4) = {0, 2, 3} := by decide
private lemma erase2 : Finset.univ.erase (2 : Fin 4) = {0, 1, 3} := by decide
private lemma erase3 : Finset.univ.erase (3 : Fin 4) = {0, 1, 2} := by decide

lemma gapProduct_eq (G : Fin 4 → Fin 4 → ℝ) :
    gapProduct G =
      (G 0 1 * G 0 2 * G 0 3) * (G 1 0 * G 1 2 * G 1 3) *
      (G 2 0 * G 2 1 * G 2 3) * (G 3 0 * G 3 1 * G 3 2) := by
  simp only [gapProduct, Fin.prod_univ_four, erase0, erase1, erase2, erase3,
    Finset.prod_insert, Finset.mem_insert, Finset.mem_singleton, Fin.reduceEq,
    or_self, not_false_eq_true, Finset.prod_singleton, mul_assoc]

private lemma four_terms {x a b c d : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (h : x ^ 4 < (a * b) * (c * d)) : 4 * x < a + b + c + d := by
  have pair (y z : ℝ) : y * z ≤ ((y + z) / 2) ^ 2 := by nlinarith [sq_nonneg (y - z)]
  by_contra! hle
  apply h.not_ge
  calc
    (a * b) * (c * d) ≤ ((a + b) / 2) ^ 2 * ((c + d) / 2) ^ 2 :=
      mul_le_mul (pair a b) (pair c d) (by positivity) (by positivity)
    _ = ((a + b) / 2 * ((c + d) / 2)) ^ 2 := by rw [mul_pow]
    _ ≤ ((((a + b) / 2 + (c + d) / 2) / 2) ^ 2) ^ 2 :=
      pow_le_pow_left₀ (by positivity) (pair _ _) 2
    _ = (((a + b + c + d) / 4)) ^ 4 := by ring
    _ ≤ x ^ 4 := pow_le_pow_left₀ (by positivity) (by linarith) 4

/- The individual triples here are the rooted directed trees. The identity
   below verifies the expansion directly, so no enumeration theorem is needed. -/
private def trees (a b c d e f g h i j k l : ℝ) : ℝ :=
  (a*b*c + d*e*f + g*h*i + j*k*l) +
  (a*b*f + c*d*e + g*h*l + i*j*k) +
  (a*b*i + c*d*h + e*f*j + g*k*l) +
  (a*b*j + c*e*k + d*h*i + f*g*l) +
  (a*c*e + b*f*j + d*h*l + g*i*k) +
  (a*c*g + b*h*i + d*e*k + f*j*l) +
  (a*c*l + b*d*k + e*g*i + f*h*j) +
  (a*e*f + b*d*i + c*g*k + h*j*l) +
  (a*e*i + b*j*k + c*d*l + f*g*h) +
  (a*e*j + b*i*k + c*g*h + d*f*l) +
  (a*f*g + b*h*j + c*k*l + d*e*i) +
  (a*f*l + b*c*d + e*g*k + h*i*j) +
  (a*g*i + b*d*f + c*h*l + e*j*k) +
  (a*g*l + b*c*k + d*f*h + e*i*j) +
  (a*i*j + b*c*h + d*k*l + e*f*g) +
  (a*j*l + b*f*h + c*e*g + d*i*k)

set_option maxHeartbeats 2000000 in
private lemma tree_expansion (G : Fin 4 → Fin 4 → ℝ) :
    gapDet G = trees
      (G 0 1)⁻¹ (G 0 2)⁻¹ (G 0 3)⁻¹ (G 1 0)⁻¹ (G 1 2)⁻¹ (G 1 3)⁻¹
      (G 2 0)⁻¹ (G 2 1)⁻¹ (G 2 3)⁻¹ (G 3 0)⁻¹ (G 3 1)⁻¹ (G 3 2)⁻¹ := by
  simp only [gapDet, Matrix.det_fin_three, Matrix.of_apply,
    show (0 : Fin 3).castSucc = 0 by rfl, show (1 : Fin 3).castSucc = 1 by rfl,
    show (2 : Fin 3).castSucc = 2 by rfl]
  simp only [gapWeight, Fin.reduceEq, ite_true, ite_false, erase0, erase1, erase2,
    Finset.sum_insert, Finset.mem_insert, Finset.mem_singleton, or_self,
    not_false_eq_true, Finset.sum_singleton, trees]
  ring

set_option maxHeartbeats 2000000 in
private lemma trees_gt {x a b c d e f g h i j k l : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hf : 0 < f) (hg : 0 < g) (hh : 0 < h)
    (hi : 0 < i) (hj : 0 < j) (hk : 0 < k) (hl : 0 < l)
    (hprod : x ^ 4 < (a*b*c) * (d*e*f) * (g*h*i) * (j*k*l)) :
    64 * x < trees a b c d e f g h i j k l := by
  have hs : 64 * x =
      4*x + 4*x + 4*x + 4*x + 4*x + 4*x + 4*x + 4*x +
      4*x + 4*x + 4*x + 4*x + 4*x + 4*x + 4*x + 4*x := by ring
  rw [hs, trees]
  repeat' apply add_lt_add
  all_goals
    apply four_terms <;> first | positivity | exact hprod.trans_eq (by ac_rfl)

private lemma gapDet_gt {G : Fin 4 → Fin 4 → ℝ} (hG : ∀ i j, i ≠ j → 0 < G i j)
    {x : ℝ} (hp : x ^ 4 < (gapProduct G)⁻¹) :
    64 * x < gapDet G := by
  rw [tree_expansion]
  rw [gapProduct_eq] at hp
  simp only [mul_inv] at hp
  apply trees_gt
  all_goals first | exact hp | exact inv_pos.mpr (hG _ _ (by decide))

lemma gapProduct_pos {G : Fin 4 → Fin 4 → ℝ} (hG : ∀ i j, i ≠ j → 0 < G i j) :
    0 < gapProduct G := by
  exact Finset.prod_pos fun i _ => Finset.prod_pos fun j hj =>
    hG i j (Finset.mem_erase.mp hj).1.symm

theorem gapDet_pos {G : Fin 4 → Fin 4 → ℝ} (hG : ∀ i j, i ≠ j → 0 < G i j) :
    0 < gapDet G := by
  simpa using gapDet_gt hG (x := 0) (by simpa using inv_pos.mpr (gapProduct_pos hG))

/-- The determinant comparison forces the geometric mean of the gaps to be at least one. -/
theorem gapProduct_ge_one {G : Fin 4 → Fin 4 → ℝ} (hG : ∀ i j, i ≠ j → 0 < G i j)
    (h : gapDet G ≤ 64) : 1 ≤ gapProduct G := by
  by_contra! hlt
  have hp : (1 : ℝ) ^ 4 < (gapProduct G)⁻¹ := by
    rw [one_pow, one_lt_inv₀ (gapProduct_pos hG)]
    exact hlt
  exact h.not_gt (by simpa using gapDet_gt hG hp)

/-- The product of the eight directed triangle monomials counts each gap twice. -/
theorem exists_gapTriangle_ge_two {G : Fin 4 → Fin 4 → ℝ}
    (hG : ∀ i j, i ≠ j → 0 < G i j) (h : 1 ≤ gapProduct G) :
    ∃ i j k : Fin 4, i < j ∧ j < k ∧ 2 ≤ gapTriangle G i j k := by
  by_contra! hlt
  let A := fun (i j k : Fin 4) => G i j * G j k * G k i
  let B := fun (i j k : Fin 4) => A i j k * A i k j
  have bound (i j k : Fin 4) (hij : i < j) (hjk : j < k) :
      0 < B i j k ∧ B i j k < 1 := by
    have ha : 0 < A i j k :=
      mul_pos (mul_pos (hG i j hij.ne) (hG j k hjk.ne)) (hG k i (hij.trans hjk).ne')
    have hb : 0 < A i k j :=
      mul_pos (mul_pos (hG i k (hij.trans hjk).ne) (hG k j hjk.ne')) (hG j i hij.ne')
    have hs : A i j k + A i k j < 2 := hlt i j k hij hjk
    refine ⟨mul_pos ha hb, ?_⟩
    dsimp only [B]
    nlinarith [sq_nonneg (A i j k - A i k j),
      mul_pos (sub_pos.mpr hs) (show 0 < 2 + (A i j k + A i k j) by positivity)]
  obtain ⟨p₁, h₁⟩ := bound 0 1 2 (by decide) (by decide)
  obtain ⟨p₂, h₂⟩ := bound 0 1 3 (by decide) (by decide)
  obtain ⟨p₃, h₃⟩ := bound 0 2 3 (by decide) (by decide)
  obtain ⟨p₄, h₄⟩ := bound 1 2 3 (by decide) (by decide)
  have hmul : ∀ {x y : ℝ}, x < 1 → 0 < y → y < 1 → x*y < 1 := by
    intro x y hx hy hy'
    exact (mul_lt_of_lt_one_left hy hx).trans hy'
  have hp := hmul (hmul (hmul h₁ p₂ h₂) p₃ h₃) p₄ h₄
  have heq : B 0 1 2 * B 0 1 3 * B 0 2 3 * B 1 2 3 = gapProduct G ^ 2 := by
    rw [gapProduct_eq]
    dsimp only [B, A]
    ring
  rw [heq] at hp
  exact hp.not_ge (one_le_pow₀ h)

end
end EnclosingTetrahedron
