import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

/-!
# Enclosing simplices via affine coordinates

A nonsingular affine map into the unit coordinate simplex describes an
enclosure by its inverse image. The omitted barycentric coordinate is one
minus the sum. Its linear determinant is the reciprocal of the factorial
times the enclosing volume. We allow singular maps when bounding determinants.

This file proves the row-merging step of T60, §7. The implicit coordinate has
cofactor zero. Thus differences involving it require just deleting a row.
-/
open Finset Matrix Filter Topology
noncomputable section
namespace EnclosingTetrahedron.Simplex

abbrev Vec (n : ℕ) := Fin n → ℝ
abbrev Mat (m n : ℕ) := Matrix (Fin m) (Fin n) ℝ

variable {m n : ℕ} {K : Set (Vec n)} {D w : ℝ}

def val (A : Mat m n) (b : Vec m) (x : Vec n) (i : Fin m) : ℝ :=
  b i + ∑ k, A i k * x k

def Fits (K : Set (Vec n)) (A : Mat m n) (b : Vec m) (w : ℝ) : Prop :=
  ∀ x ∈ K, (∀ i, 0 ≤ val A b x i) ∧ ∑ i, val A b x i ≤ w

def Bound (K : Set (Vec n)) (D : ℝ) : Prop :=
  ∀ (A : Mat n n) (b : Vec n), Fits K A b 1 → |A.det| ≤ D

lemma Bound.scale (h : Bound K D) (A : Mat n n) (b : Vec n)
    (hw : 0 ≤ w) (hf : Fits K A b w) : |A.det| ≤ w^n * D := by
  have aux : ∀ t : ℝ, w < t → |A.det| ≤ t^n * D := by
    intro t ht
    have hp := hw.trans_lt ht
    have eq (x : Vec n) (i : Fin n) :
        val (t⁻¹ • A) (t⁻¹ • b) x i = t⁻¹ * val A b x i := by
      simp [val, mul_add, mul_sum, mul_assoc]
    have fit : Fits K (t⁻¹ • A) (t⁻¹ • b) 1 := by
      intro x hx
      simp only [eq, ← mul_sum]
      exact ⟨fun i => mul_nonneg (by positivity) ((hf x hx).1 i),
        (inv_mul_le_iff₀ hp).2 (by rw [mul_one]; exact (hf x hx).2.trans ht.le)⟩
    have H := h _ _ fit
    rw [det_smul, Fintype.card_fin, abs_mul, abs_of_pos (by positivity : 0 < (t⁻¹)^n),
      inv_pow, inv_mul_le_iff₀ (by positivity : 0 < t^n)] at H
    exact H
  exact ge_of_tendsto ((tendsto_id.mono_left nhdsWithin_le_nhds : Tendsto id (𝓝[>] w)
    (𝓝 w)).pow n |>.mul_const D) (eventually_mem_nhdsWithin.mono fun t ht => aux t ht)

def col (c : Vec (n+1)) (A : Mat (n+1) n) : Mat (n+1) (n+1) :=
  Matrix.of fun i => Fin.cons (α := fun _ => ℝ) (c i) (A i)

def cof (A : Mat (n+1) n) (i : Fin (n+1)) : ℝ :=
  (-1)^i.val * (A.submatrix i.succAbove id).det

lemma expansion (c : Vec (n+1)) (A : Mat (n+1) n) :
    (col c A).det = ∑ i, c i * cof A i := by
  rw [det_succ_column_zero]
  apply sum_congr rfl
  intro i _
  have he : (col c A).submatrix i.succAbove Fin.succ = A.submatrix i.succAbove id := by
    ext; simp [col]
  rw [he]
  simp only [col, of_apply, Fin.cons_zero, cof]
  ring

lemma minor (h : Bound K D) (hw : 0 ≤ w) {A : Mat (n+1) n} {b : Vec (n+1)}
    (hf : Fits K A b w) (i : Fin (n+1)) : |cof A i| ≤ w^n * D := by
  rw [cof, abs_mul, abs_neg_one_pow, one_mul]
  apply h.scale _ (b ∘ i.succAbove) hw
  intro x hx
  obtain ⟨hp, hs⟩ := hf x hx
  rw [Fin.sum_univ_succAbove _ i] at hs
  exact ⟨fun j => hp _, (le_add_of_nonneg_left (hp i)).trans hs⟩

lemma merge (h : Bound K D) (hD : 0 ≤ D) (hw : 0 ≤ w) {A : Mat (n+1) n}
    {b : Vec (n+1)} (hf : Fits K A b w) (i j : Fin (n+1)) :
    |cof A i - cof A j| ≤ w^n * D := by
  by_cases hij : j = i
  · rw [hij, sub_self, abs_zero]; positivity
  let B := A.updateRow j (A j + A i)
  let u : Vec (n+1) := fun k => if k = i then 1 else 0
  let v : Vec (n+1) := fun k => if k = j then 1 else 0
  have eq : (col (u-v) A).updateRow j (col (u-v) A j + col (u-v) A i) = col u B := by
    ext k l
    by_cases hk : k = j
    · subst k
      cases l using Fin.cases <;> simp [col, B, u, v, hij, Ne.symm hij, updateRow_apply]
    · cases l using Fin.cases <;> simp [col, B, v, hk, updateRow_apply]
  have det := det_updateRow_add_self (col (u-v) A) hij
  rw [eq, expansion, expansion] at det
  simp [u, v, sub_mul, sum_sub_distrib, ite_mul] at det
  rw [← det, cof, abs_mul, abs_neg_one_pow, one_mul]
  let b' : Vec n := fun k => b (i.succAbove k) + if i.succAbove k = j then b i else 0
  apply h.scale _ b' hw
  intro x hx
  obtain ⟨hp, hs⟩ := hf x hx
  have e (k : Fin n) : val (B.submatrix i.succAbove id) b' x k =
      val A b x (i.succAbove k) + if i.succAbove k = j then val A b x i else 0 := by
    by_cases hk : i.succAbove k = j
    · simp [val, B, b', hk, updateRow_apply, add_mul, sum_add_distrib]; ring
    · simp [val, B, b', hk, updateRow_apply]
  simp only [e, sum_add_distrib]
  refine ⟨fun k => add_nonneg (hp _) (by split <;> simp [hp]), ?_⟩
  have add : (∑ k : Fin n, if i.succAbove k = j then val A b x i else 0) = val A b x i := by
    have hh := Fin.sum_univ_succAbove (fun k => if k = j then val A b x i else (0:ℝ)) i
    simpa [Ne.symm hij] using hh.symm
  rw [add, add_comm, ← Fin.sum_univ_succAbove]
  exact hs

/-- A linear functional on the difference of two subprobability vectors
is controlled by its oscillation on the coordinate vertices and zero. -/
lemma oscillation {a p q : Vec (n+1)} {L B : ℝ}
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 ≤ q i)
    (sp : ∑ i, p i ≤ L) (sq : ∑ i, q i ≤ L)
    (hB : 0 ≤ B) (ha : ∀ i, |a i| ≤ B) (hd : ∀ i j, |a i - a j| ≤ B) :
    |∑ i, (p i - q i) * a i| ≤ L * B := by
  obtain ⟨i, _, hi⟩ := exists_max_image univ a univ_nonempty
  obtain ⟨j, _, hj⟩ := exists_min_image univ a univ_nonempty
  let u := max (a i) 0
  let l := min (a j) 0
  have hu : 0 ≤ u := le_max_right _ _
  have hl : l ≤ 0 := min_le_right _ _
  have gap : u - l ≤ B := by
    unfold u l
    have h₁ := (abs_le.mp (hd i j)).2
    have h₂ := (abs_le.mp (ha i)).2
    have h₃ := (abs_le.mp (ha j)).1
    rcases le_total (a i) 0 with e|e <;> rcases le_total (a j) 0 with f|f
    · rw [max_eq_right e, min_eq_left f]; linarith
    · rw [max_eq_right e, min_eq_right f]; linarith
    · rw [max_eq_left e, min_eq_left f]; exact h₁
    · rw [max_eq_left e, min_eq_right f]; linarith
  have bound (r : Vec (n+1)) (hr : ∀ k, 0 ≤ r k) (sr : ∑ k, r k ≤ L) :
      L * l ≤ ∑ k, r k * a k ∧ ∑ k, r k * a k ≤ L * u := by
    constructor
    · refine (mul_le_mul_of_nonpos_right sr hl).trans ?_
      rw [sum_mul]
      exact sum_le_sum fun k hk => mul_le_mul_of_nonneg_left
        ((min_le_left _ _).trans (hj k hk)) (hr k)
    · refine le_trans ?_ (mul_le_mul_of_nonneg_right sr hu)
      rw [sum_mul]
      exact sum_le_sum fun k hk => mul_le_mul_of_nonneg_left
        ((hi k hk).trans (le_max_left _ _)) (hr k)
  have hb := mul_le_mul_of_nonneg_left gap ((sum_nonneg fun k _ => hp k).trans sp)
  obtain ⟨p₁,p₂⟩ := bound p hp sp
  obtain ⟨q₁,q₂⟩ := bound q hq sq
  simp only [sub_mul, sum_sub_distrib]
  rw [abs_le]
  constructor <;> linarith

theorem vertical (h : Bound K D) (hD : 0 ≤ D) (hw : 0 ≤ w) {A : Mat (n+1) n}
    {b p q : Vec (n+1)} {L : ℝ} (hf : Fits K A b w)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 ≤ q i)
    (sp : ∑ i, p i ≤ L) (sq : ∑ i, q i ≤ L) :
    |(col (p-q) A).det| ≤ L * (w^n * D) := by
  rw [expansion]
  exact oscillation hp hq sp sq (by positivity) (minor h hw hf) (merge h hD hw hf)

end EnclosingTetrahedron.Simplex
