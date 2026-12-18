import EnclosingTetrahedron.UniformSupport
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.LinearAlgebra.Matrix.Determinant.Misc

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# A determinant from second moments

We integrate one column at a time. This avoids a product probability
space and also works for nonsmooth bodies and discrete distributions.
-/
open MeasureTheory Filter
variable {d : ℕ}
abbrev Law (d : ℕ) := Measure (Pt d)

def moment (μ : Law d) : Matrix (Fin d) (Fin d) ℝ :=
  Matrix.of fun i j => ∫ x, x i * x j ∂μ

private def sgn (σ : Perm (Fin d)) : ℝ := ((Equiv.Perm.sign σ : ℤ) : ℝ)

private def expansion₂ (A : Fin d → Fin d → Fin d → ℝ) : ℝ :=
  ∑ σ : Perm (Fin d), ∑ τ : Perm (Fin d), sgn σ * sgn τ * ∏ i, A i (σ i) (τ i)

private lemma square_det (X : Fin d → Pt d) :
    expansion₂ (fun i j k => X i j * X i k) = (Matrix.of X).det ^ 2 := by
  rw [← det_transpose,det_apply',sq,Finset.sum_mul]
  unfold expansion₂
  refine sum_congr rfl fun σ _ => ?_
  rw [Finset.mul_sum]
  apply sum_congr rfl
  intro τ _
  simp only [sgn,transpose_apply,of_apply,prod_mul_distrib]
  ring

private lemma full_moment (A : Matrix (Fin d) (Fin d) ℝ) :
    expansion₂ (fun _ j k => A j k) = d.factorial * A.det := by
  have h (σ : Perm (Fin d)) : (∑ τ : Perm (Fin d),
      sgn σ * sgn τ * ∏ i, A (σ i) (τ i)) = A.det := by
    have he : sgn σ * (Aᵀ.submatrix id σ).det = A.det := by
      rw [det_permute',det_transpose]
      unfold sgn
      rcases Int.units_eq_one_or (Equiv.Perm.sign σ) with hs|hs <;> simp [hs]
    conv_rhs => rw [← he,det_apply',mul_sum]
    apply sum_congr rfl
    intro τ _
    simp only [submatrix_apply,id_eq,transpose_apply,sgn,mul_assoc]
  unfold expansion₂
  simp_rw [h]
  simp [Perm,Fintype.card_perm]


private def partialMoment (μ : Law d) (s : Finset (Fin d)) (X : Fin d → Pt d)
    (i j k : Fin d) := if i ∈ s then moment μ j k else X i j * X i k

private lemma integrate_column (μ : Law d)
    (hint : ∀ j k, Integrable (fun x => x j * x k) μ)
    (s : Finset (Fin d)) (X : Fin d → Pt d) {a : Fin d} (ha : a ∉ s) :
    Integrable (fun x => expansion₂ (partialMoment μ s (Function.update X a x))) μ ∧
    (∫ x, expansion₂ (partialMoment μ s (Function.update X a x)) ∂μ) =
      expansion₂ (partialMoment μ (insert a s) X) := by
  let term := fun (σ τ : Perm (Fin d)) (x : Pt d) =>
    sgn σ * sgn τ * ∏ i, partialMoment μ s (Function.update X a x) i (σ i) (τ i)
  let c := fun σ τ : Perm (Fin d) => sgn σ * sgn τ *
    ∏ i ∈ univ.erase a, partialMoment μ s X i (σ i) (τ i)
  have e (σ τ : Perm (Fin d)) (x : Pt d) :
      term σ τ x = c σ τ * (x (σ a) * x (τ a)) := by
    unfold term c
    rw [← prod_erase_mul _ _ (mem_univ a),mul_assoc]
    have eq : (∏ i ∈ univ.erase a, partialMoment μ s (Function.update X a x) i (σ i) (τ i)) =
        ∏ i ∈ univ.erase a, partialMoment μ s X i (σ i) (τ i) := by
      apply prod_congr rfl
      intro i hi
      simp [partialMoment,(mem_erase.mp hi).1]
    rw [eq]
    simp [partialMoment,ha,mul_assoc]
  have h (σ τ) : Integrable (term σ τ) μ := by
    simp_rw [show term σ τ = _ from funext (e σ τ)]
    exact (hint _ _).const_mul _
  have hi (σ) : Integrable (fun x => ∑ τ, term σ τ x) μ :=
    integrable_finsetSum _ fun τ _ => h σ τ
  refine ⟨integrable_finsetSum _ (fun σ _ => hi σ),?_⟩
  change (∫ x, ∑ σ, ∑ τ, term σ τ x ∂μ) = _
  rw [integral_finsetSum _ (fun σ _ => hi σ)]
  unfold expansion₂
  refine sum_congr rfl fun σ _ => ?_
  rw [integral_finsetSum _ (fun τ _ => h σ τ)]
  refine sum_congr rfl fun τ _ => ?_
  simp_rw [e]
  rw [integral_const_mul, ← prod_erase_mul univ
    (fun i => partialMoment μ (insert a s) X i (σ i) (τ i)) (mem_univ a)]
  have eq : (∏ i ∈ univ.erase a, partialMoment μ (insert a s) X i (σ i) (τ i)) =
      ∏ i ∈ univ.erase a, partialMoment μ s X i (σ i) (τ i) := by
    apply prod_congr rfl
    intro i hi
    simp [partialMoment,(mem_erase.mp hi).1]
  rw [eq]
  unfold c
  simp [partialMoment,moment,mul_assoc]

/-- Averaging a squared random determinant over independent points of a
compact set produces the factor d! times the moment determinant. -/
theorem large_determinant {Y : Set (Pt d)} (hk : IsCompact Y)
    (μ : Law d) [IsProbabilityMeasure μ] (hs : ∀ᵐ x ∂μ, x ∈ Y)
    (hint : ∀ j k, Integrable (fun x => x j * x k) μ) :
    ∃ X : Fin d → Pt d, (∀ i, X i ∈ Y) ∧
      (d.factorial : ℝ) * (moment μ).det ≤ (Matrix.of X).det ^ 2 := by
  obtain ⟨x,hx⟩ := hs.exists
  have c : Continuous (fun X : Fin d → Pt d => (Matrix.of X).det ^ 2) := by
    apply Continuous.pow
    exact Continuous.matrix_det (continuous_matrix fun i j => by simp only [of_apply];fun_prop)
  obtain ⟨M,hM,hbest⟩ := (isCompact_univ_pi (fun _ : Fin d => hk)).exists_isMaxOn
    ⟨fun _ => x, fun _ _ => hx⟩ c.continuousOn
  let B := (Matrix.of M).det ^ 2
  have bound (s : Finset (Fin d)) : ∀ X : Fin d → Pt d, (∀ i, X i ∈ Y) →
      expansion₂ (partialMoment μ s X) ≤ B := by
    induction s using Finset.induction_on with
    | empty =>
      intro X hX
      have e : partialMoment μ ∅ X = (fun i j k => X i j * X i k) := by
        funext i j k; simp [partialMoment]
      rw [e,square_det]
      exact hbest (show X ∈ Set.univ.pi (fun _ => Y) from fun i _ => hX i)
    | @insert a s ha ih =>
      intro X hX
      obtain ⟨hi,he⟩ := integrate_column μ hint s X ha
      rw [← he]
      have hh : (fun x => expansion₂ (partialMoment μ s (Function.update X a x))) ≤ᵐ[μ]
          (fun _ => B) := by
        filter_upwards [hs] with u hu
        apply ih
        intro i
        by_cases h : i = a
        · simpa [h] using hu
        · simpa [h] using hX i
      simpa using integral_mono_ae hi (integrable_const B) hh
  refine ⟨M,fun i => hM i (Set.mem_univ i),?_⟩
  have eq : partialMoment μ univ M = (fun _ j k => moment μ j k) := by
    funext i j k; simp [partialMoment]
  have h := bound univ M (fun i => hM i (Set.mem_univ i))
  rwa [eq,full_moment] at h

end EnclosingTetrahedron.Uniform
