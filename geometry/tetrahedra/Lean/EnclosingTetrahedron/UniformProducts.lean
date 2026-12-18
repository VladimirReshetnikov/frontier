import EnclosingTetrahedron.UniformComparison
import EnclosingTetrahedron.LayerComparison

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# Unrestricted dimension four and lifting by prisms and pyramids

Even the classical bound in the base dimension suffices for the new
constant after one extrusion. The base can then be replaced by its
prism or cone and the argument repeated.
-/
open Simplex
variable {d : ℕ}

lemma rootGain_le_dim (hd : 2 ≤ d) : rootGain (d+1) ≤ (d:ℝ) := by
  have h : (2:ℝ) ≤ d := by exact_mod_cast hd
  apply (Real.rpow_inv_le_iff_of_pos (gain_pos _).le (by positivity)
    (show (0:ℝ) < ↑(d+1) by positivity)).mpr
  rw [Real.rpow_natCast,gain,Nat.add_sub_cancel]
  apply max_le
  · have hf : (d.factorial:ℝ) ≤ (d:ℝ)^d := by exact_mod_cast Nat.factorial_le_pow d
    exact hf.trans (pow_le_pow_right₀ (by linarith) (by omega))
  · rw [shared,Nat.cast_add,Nat.cast_one,Nat.add_sub_cancel,
      add_sub_cancel_right,pow_succ' (d:ℝ) d]
    exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by linarith) (by linarith) _)
      (by positivity)

theorem lift_bound {K : Set (Vec d)} (hd : 2 ≤ d) (hk : IsCompact K)
    (hne : K.Nonempty) (h : ratio K ≤ (d:ℝ)^(d-1)) :
    ratio (prism K) ≤ explicitBound (d+1) ∧ ratio (cone K) ≤ explicitBound (d+1) := by
  have hp : (0:ℝ) < d := by positivity
  have hr : 0 < rootGain (d+1) := zero_lt_one.trans (rootGain_gt (by omega))
  have e : (d:ℝ)^d = (d:ℝ)^(d-1) * d := by
    rw [← pow_succ,Nat.sub_add_cancel (by omega)]
  have hu : (((d:ℝ)+1)/d)^d * (d:ℝ)^(d-1) ≤ explicitBound (d+1) := by
    rw [div_pow,e,explicitBound,Nat.add_sub_cancel,Nat.cast_add,Nat.cast_one]
    have he : ((d:ℝ)+1)^d / ((d:ℝ)^(d-1)*d) * (d:ℝ)^(d-1) = ((d:ℝ)+1)^d/d := by
      field_simp
    rw [he]
    exact div_le_div_of_nonneg_left (by positivity) hr (rootGain_le_dim hd)
  rw [ratio_prism (by omega) hk hne,ratio_cone hk hne]
  refine ⟨(mul_le_mul_of_nonneg_left h (by positivity)).trans hu,h.trans (le_trans ?_ hu)⟩
  exact le_mul_of_one_le_left (by positivity)
    (one_le_pow₀ ((one_le_div hp).mpr (by linarith)))

theorem four {K : Set (Vec 4)} (hk : IsCompact K)
    (hc : Convex ℝ K) (hi : (interior K).Nonempty) :
    ratio K ≤ explicitBound 4 := by
  have h : rootGain 4 ≤ 2 := by
    apply (Real.rpow_inv_le_iff_of_pos (gain_pos 4).le (by norm_num)
      (show (0:ℝ) < ↑(4:ℕ) by norm_num)).mpr
    rw [Real.rpow_natCast]
    norm_num [gain,shared,Nat.factorial,max_def]
  have hp : 0 < rootGain 4 := zero_lt_one.trans (rootGain_gt (by decide))
  apply (Sections.ratio_bound hk hc hi).trans
  rw [explicitBound,le_div_iff₀ hp]
  norm_num
  linarith

theorem five_prism_cone {K : Set (Vec 4)} (hk : IsCompact K)
    (hc : Convex ℝ K) (hi : (interior K).Nonempty) :
    ratio (prism K) ≤ explicitBound 5 ∧ ratio (cone K) ≤ explicitBound 5 :=
  lift_bound (by decide) hk (hi.mono interior_subset)
    ((four hk hc hi).trans (beats_classical (by decide)).le)

end EnclosingTetrahedron.Uniform
