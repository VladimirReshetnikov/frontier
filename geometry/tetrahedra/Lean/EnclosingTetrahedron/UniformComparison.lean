import EnclosingTetrahedron.UniformSupport
import EnclosingTetrahedron.SimplexAffine

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# Comparing the two constants and checking affine images of cubes
-/
open Simplex
variable {d : ℕ}

private lemma shared_step (hd : 6 ≤ d) : (d:ℝ) * shared d < shared (d+1) := by
  have hd' : (6:ℝ) ≤ d := by exact_mod_cast hd
  have h₀ : (0:ℝ) < d-2 := by linarith
  have h₁ : (2:ℝ) < (1 + ((d:ℝ)-2)⁻¹)^(d-1) := by
    refine lt_of_lt_of_le ?_ (one_add_mul_le_pow (by
      have : 0 < ((d:ℝ)-2)⁻¹ := by positivity
      linarith) (d-1))
    rw [Nat.cast_sub (by omega : 1 ≤ d),Nat.cast_one,← div_eq_mul_inv]
    have : 1 < ((d:ℝ)-1)/(d-2) := (one_lt_div h₀).mpr (by linarith)
    linarith
  have ht := mul_lt_mul_of_pos_right h₁
    (by positivity : (0:ℝ) < (((d:ℝ)-2)/2)^(d-1))
  rw [← mul_pow,show (1 + ((d:ℝ)-2)⁻¹)*(((d:ℝ)-2)/2) = (d-1)/2 by
    field_simp; ring] at ht
  unfold shared
  rw [Nat.cast_add,Nat.cast_one,Nat.add_sub_cancel,add_sub_cancel_right,
    show (d:ℝ)+1-2 = d-1 by ring]
  apply mul_lt_mul_of_pos_left _ (by positivity)
  have he (a : ℝ) : a^d = a^(d-1)*a := by
    rw [← pow_succ,Nat.sub_add_cancel (by omega)]
  rw [he]
  nlinarith [mul_lt_mul_of_pos_right ht (by linarith : 0 < (d:ℝ)-1)]

theorem shared_wins (hd : 6 ≤ d) : (((d-1).factorial:ℕ):ℝ) < shared d := by
  induction d, hd using Nat.le_induction with
  | base => norm_num [shared,Nat.factorial]
  | succ d hd ih =>
    apply lt_trans _ (shared_step hd)
    rw [Nat.add_sub_cancel,show d.factorial = d*(d-1).factorial by
      simpa [Nat.sub_add_cancel (show 1 ≤ d by omega)] using Nat.factorial_succ (d-1),Nat.cast_mul]
    exact mul_lt_mul_of_pos_left ih (by positivity)

lemma rootGain_le_factorial (hd : 3 ≤ d) : rootGain d ≤ ((d-1).factorial : ℝ) := by
  have h : (3:ℝ) ≤ d := by exact_mod_cast hd
  have h₁ : (d:ℝ)-1 ≤ (↑(d-1).factorial : ℝ) := by
    simpa [Nat.cast_sub (by omega : 1 ≤ d)] using
      (Nat.cast_le (α := ℝ)).mpr (Nat.self_le_factorial (d-1))
  apply (Real.rpow_inv_le_iff_of_pos (gain_pos d).le (by positivity)
    (show (0:ℝ) < d by positivity)).mpr
  rw [Real.rpow_natCast]
  refine max_le (le_self_pow₀ (by linarith) (by omega)) ?_
  unfold shared
  have e : (↑(d-1).factorial : ℝ)^d =
      (↑(d-1).factorial : ℝ) * (↑(d-1).factorial : ℝ)^(d-1) := by
    rw [← pow_succ',Nat.sub_add_cancel (by omega)]
  rw [e]
  exact mul_le_mul h₁ (pow_le_pow_left₀ (by linarith) (by linarith) _) (by
    apply pow_nonneg; linarith) (by positivity)

/-- Unconditional instance in every dimension, including non-orthogonal
parallelotopes and either orientation. -/
theorem parallelotope (hd : 3 ≤ d) (A : Mat d d) (b : Vec d) (ha : A.det ≠ 0) :
    ratio (transform A b '' cube d) ≤ explicitBound d ∧
    ratio (transform A b '' cube d) < (d:ℝ)^(d-1) := by
  suffices h : ratio (transform A b '' cube d) ≤ explicitBound d from
    ⟨h,h.trans_lt (beats_classical hd)⟩
  have hp : 0 < d := by omega
  rw [ratio_transform (K := cube d) isCompact_Icc A b ha,ratio_cube hp]
  apply ratio_algebra hd
  rw [show d.factorial = d*(d-1).factorial by
    simpa [Nat.sub_add_cancel hp] using Nat.factorial_succ (d-1),Nat.cast_mul]
  exact mul_le_mul_of_nonneg_left (rootGain_le_factorial hd) (by positivity)

end EnclosingTetrahedron.Uniform
