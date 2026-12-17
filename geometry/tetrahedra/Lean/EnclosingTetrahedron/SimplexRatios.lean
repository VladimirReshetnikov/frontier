import EnclosingTetrahedron.SimplexMeasure
import EnclosingTetrahedron.SimplexMinimum
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-!
# Exact enclosure ratios

Every nonsingular affine coordinate system cuts out a simplex, the inverse
image of the standard simplex. We take the infimum of its Lebesgue measure
over systems containing the base. Theorems below also cover affine images.
-/
open MeasureTheory Set Matrix
noncomputable section
namespace EnclosingTetrahedron.Simplex

variable {n : ℕ} {K : Set (Vec n)}

theorem minimum_eq_volume_inf (K : Set (Vec n)) :
    minimum K = sInf {v : ℝ | ∃ (A : Mat n n) (b : Vec n), A.det ≠ 0 ∧
      K ⊆ region A b ∧ v = (volume (region A b)).toReal} := by
  unfold minimum
  congr 1
  ext v
  constructor
  · rintro ⟨A,b,hf,hd,rfl⟩
    exact ⟨A,b,abs_pos.mp hd,fun x hx => hf x hx,(volume_region A b hd).symm⟩
  · rintro ⟨A,b,hd,hf,rfl⟩
    exact ⟨A,b,fun x hx => hf hx,abs_pos.mpr hd,volume_region A b (abs_pos.mpr hd)⟩

/-- The intended geometric use is for sets of positive, finite volume. -/
def ratio (K : Set (Vec n)) : ℝ := minimum K / (volume K).toReal

theorem ratio_prism (hn : 0 < n) (hk : IsCompact K) (hne : K.Nonempty) :
    ratio (prism K) = (((n:ℝ)+1) / n)^n * ratio K := by
  rw [ratio, minimum_prism hn (enclosable hk) hne, volume_prism hk, ratio, mul_div_assoc]

theorem ratio_cone (hk : IsCompact K) (hne : K.Nonempty) :
    ratio (cone K) = ratio K := by
  rw [ratio, minimum_cone (enclosable hk) hne, volume_cone hk, ENNReal.toReal_mul,
    ENNReal.toReal_ofReal (by positivity), ratio]
  rw [div_eq_mul_one_div (minimum K), mul_comm (minimum K),
    mul_div_mul_left _ _ (by positivity : (1 / (n+1:ℝ)) ≠ 0)]

theorem ratio_cube (hn : 0 < n) : ratio (cube n) = (n:ℝ)^n / n.factorial := by
  have he : volume (cube n) = 1 := by rw [cube, Real.volume_Icc_pi]; simp
  rw [ratio, he, ENNReal.toReal_one, div_one, minimum_cube hn]

theorem ratio_cube_four : ratio (cube 4) = 32 / 3 := by
  rw [ratio_cube (by decide)]
  norm_num [Nat.factorial]

theorem ratio_prism_four {B : Set (Vec 3)} (hk : IsCompact B) (hne : B.Nonempty) :
    ratio (prism B) = 64 / 27 * ratio B := by
  rw [ratio_prism (by decide) hk hne]
  norm_num

theorem cube_pyramid_four : ratio (cone (cube 3)) = 9 / 2 := by
  rw [ratio_cone (K := cube 3) isCompact_Icc ⟨0,le_rfl,zero_le_one⟩, ratio_cube (by decide)]
  norm_num [Nat.factorial]


lemma standard_zero (n : ℕ) : (0 : Vec n) ∈ standard n := by
  simp [standard]

/-- An enclosing region cannot have less measure than the enclosed set.
This also supplies the lower bound when the body is itself a simplex. -/
lemma volume_le_minimum (hk : IsCompact K) : (volume K).toReal ≤ minimum K := by
  apply le_csInf (enclosable hk)
  rintro _ ⟨A,b,hf,hd,rfl⟩
  have hs : K ⊆ region A b := fun x hx => hf x hx
  have hv : volume (region A b) ≠ ⊤ := by
    intro h
    have he := volume_region A b hd
    rw [h, ENNReal.toReal_top] at he
    exact (by positivity : 0 < 1 / ((n.factorial:ℝ)*|A.det|)).ne he
  rw [← volume_region A b hd]
  exact ENNReal.toReal_mono hv (measure_mono hs)

lemma ratio_standard (n : ℕ) : ratio (standard n) = 1 := by
  have hf : Fits (standard n) (1 : Mat n n) 0 1 := by
    intro x hx
    have he : val (1 : Mat n n) 0 x = x := by
      ext i
      simp [val, Matrix.one_apply, ite_mul]
    rw [he]
    exact hx
  have h₁ := volume_le_minimum (standard_compact n)
  have h₂ := minimum_le hf (by simp)
  simp only [det_one, abs_one, mul_one] at h₂
  rw [volume_standard, ENNReal.toReal_ofReal (by positivity)] at h₁
  rw [ratio, (h₁.antisymm h₂).symm, volume_standard, ENNReal.toReal_ofReal (by positivity)]
  exact div_self (by positivity)

theorem simplex_prism_four : ratio (prism (standard 3)) = 64/27 := by
  rw [ratio_prism_four (standard_compact _) ⟨0,standard_zero _⟩, ratio_standard, mul_one]

end EnclosingTetrahedron.Simplex
