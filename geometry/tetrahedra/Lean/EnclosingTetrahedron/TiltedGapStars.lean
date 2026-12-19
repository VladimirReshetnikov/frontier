import EnclosingTetrahedron.BalancedSupports

/-!
# Tilted tetrahedra for an arbitrary system of gaps

Write yᵢ = 1 − zᵢ, and let aᵢ be its maximum on the body. If G has
constant row sum S, form one tetrahedron per row. The three planes at i
bound cᵢ yⱼ + (Gᵢⱼ + dᵢ/3) yᵢ. The fourth uses −yᵢ ≤ 0.
The extra tilt dᵢ lets the determinant test stay useful even if S ≈ cᵢ.

Only the common row sum, the column caps Gⱼᵢ ≤ cᵢ and the six-support
bound enter. The points realizing G need not realize the heights a.
-/

open Set
open scoped RealInnerProductSpace

namespace EnclosingTetrahedron
noncomputable section
namespace GapStar

def W (G : Fin 4 → Fin 4 → ℝ) (i j : Fin 4) : Rd 3 :=
  (-G i j / 4) • vertP i + (-G j i / 4) • vertP j

private def n (i : Fin 4) (p : Fin 4 → ℝ) (S c d : ℝ) (j : Fin 4) : Rd 3 :=
  if j = i then ((S-c+d)/4) • vertP i
  else (-c/4) • vertP j + (-(p j+d/3)/4) • vertP i

private lemma balanced (i : Fin 4) (p : Fin 4 → ℝ) (S c d : ℝ)
    (hp : ∑ j, p j = S) (h0 : p i = 0) : ∑ j, n i p S c d j = 0 := by
  have hx (j : Fin 4) : n i p S c d j =
      (-c/4) • vertP j + (-(p j+d/3)/4) • vertP i +
        (if j = i then ((S+d+d/3)/4) • vertP i else 0) := by
    by_cases he : j = i
    · subst j
      simp only [n, ite_true, h0]
      module
    simp [n, he]
  simp only [hx, Finset.sum_add_distrib, ← Finset.smul_sum, sum_vertP,
    smul_zero, zero_add, ← Finset.sum_smul, ← Finset.sum_div, Finset.sum_neg_distrib,
    hp, Finset.sum_const, Finset.card_univ, Fintype.card_fin, Finset.sum_ite_eq',
    Finset.mem_univ, ite_true, nsmul_eq_mul]
  norm_num
  module

private lemma determinant (i : Fin 4) (p : Fin 4 → ℝ) (S c d : ℝ)
    (hp : ∑ j, p j = S) (h0 : p i = 0) :
    (Matrix.of fun j k : Fin 3 => n i p S c d j.castSucc k).det =
      c^2 * (S-c+d) / 16 := by
  subst S
  fin_cases i <;> rw [Matrix.det_fin_three] <;> simp [n, Fin.sum_univ_four, vertP]
  · ring
  · ring
  · ring
  · change p 3 = 0 at h0
    rw [h0]
    ring

variable {K : Set (Rd 3)} {G : Fin 4 → Fin 4 → ℝ}
  {a : Fin 4 → ℝ} {A S : ℝ}

private lemma row (hc : IsCompact K) (hPK : P_tet ⊆ K) (hm : minEnclosingVol K = 72)
    (hy : ∀ x ∈ K, ∀ i, 0 ≤ 1 - baryP i x ∧ 1 - baryP i x ≤ a i)
    (ha : ∑ i, a i = A + 3)
    (i : Fin 4) (hp : ∑ j, G i j = S) (h0 : G i i = 0)
    (c d D : ℝ) (hcap : ∀ j, G j i ≤ c) (hd : 0 ≤ d)
    (hs : 0 ≤ S - c + d) (hD : D^3 ≤ 27 * c^2 * (S-c+d)) :
    c * (a i - A) - d * a i + D ≤
      (∑ j, supportFun K (W G i j)) + 3*S/4 - ∑ j, G j i * (a j - 3/4) := by
  let b := fun j => supportFun K (W G i j) + (c - G j i) * (a j - 3/4) +
    (d/3) * (a i - 3/4)
  let h := fun j => if j = i then 3 * (S-c+d)/4 else b j
  have he (x) (hx : x ∈ K) (j) : ⟪n i (G i) S c d j, x⟫ ≤ h j := by
    by_cases hij : j = i
    · subst j
      simp only [n, h, ite_true, inner_smul_left, RCLike.conj_to_real]
      have h₁ := (hy x hx i).1
      unfold baryP at h₁
      linarith only [mul_nonneg hs h₁]
    have h₁ := mul_le_mul_of_nonneg_left (hy x hx j).2 (sub_nonneg.mpr (hcap j))
    have h₂ := mul_le_mul_of_nonneg_left (hy x hx i).2 hd
    have h₃ := inner_le_supportFun hc hx (W G i j)
    simp only [n, h, b, ite_eq_right hij, W, baryP, inner_add_left, inner_smul_left,
      RCLike.conj_to_real] at h₁ h₂ h₃ ⊢
    linarith only [h₁, h₂, h₃]
  have hh (j) : 0 ≤ h j := by simpa using he 0 (hPK zero_mem_P_tet) j
  have htot : D ≤ ∑ j, h j := by
    by_cases hpos : 0 < D
    · have hs' : 0 < S - c + d := by
        by_contra! hle
        rw [le_antisymm hle hs, mul_zero] at hD
        exact (not_lt.mpr hD) (pow_pos hpos _)
      have hii : 0 < h i := by
        simp only [h, ite_true]
        positivity
      have hb := balanced_slack_bound hm _ h (balanced i (G i) S c d hp h0) he
        (hii.trans_le (Finset.single_le_sum (fun j _ => hh j) (Finset.mem_univ i)))
      rw [determinant i (G i) S c d hp h0, abs_of_nonneg (by positivity)] at hb
      apply (show Odd 3 from ⟨1, rfl⟩).pow_le_pow.mp
      linarith only [hD, hb]
    exact (le_of_not_gt hpos).trans (Finset.sum_nonneg fun j _ => hh j)
  have hz : supportFun K (W G i i) = 0 := by
    obtain ⟨x, _, heq⟩ := exists_mem_inner_eq_supportFun hc ⟨0, hPK zero_mem_P_tet⟩ (W G i i)
    simpa [W, h0] using heq.symm
  have heq (j) : h j = b j + (if j = i then 3 * (S-c+d)/4 - b i else 0) := by
    by_cases hj : j = i <;> simp [h, hj]
  have hb : ∑ j, (c - G j i) * (a j - 3/4) =
      c * A - ∑ j, G j i * (a j - 3/4) := by
    simp only [sub_mul, Finset.sum_sub_distrib, ← Finset.mul_sum, ha,
      Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    norm_num
  simp only [heq, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ,
    ite_true] at htot
  simp only [b, Finset.sum_add_distrib, hb, hz, h0, Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul, Nat.cast_ofNat] at htot
  linarith only [htot]

/-- The sum of the four determinant tests is controlled by twice the
six-support sum, because every unordered pair occurs in two rows. -/
theorem bound (hc : IsCompact K) (hPK : P_tet ⊆ K) (hm : minEnclosingVol K = 72)
    (hy : ∀ x ∈ K, ∀ i, 0 ≤ 1 - baryP i x ∧ 1 - baryP i x ≤ a i)
    (ha : ∑ i, a i = A + 3) (hp : ∀ i, ∑ j, G i j = S) (h0 : ∀ i, G i i = 0)
    (c d D : Fin 4 → ℝ) (hcap : ∀ i j, G j i ≤ c i) (hd : ∀ i, 0 ≤ d i)
    (hs : ∀ i, 0 ≤ S - c i + d i) (hD : ∀ i, (D i)^3 ≤ 27 * (c i)^2 * (S-c i+d i)) :
    S * (A - 3) + ∑ i, (c i * (a i - A) - d i * a i + D i) ≤
      ∑ i, ∑ j, supportFun K (W G i j) := by
  have hrow := Finset.sum_le_sum (s := Finset.univ) fun i _ =>
    row hc hPK hm hy ha i (hp i) (h0 i) (c i) (d i) (D i) (hcap i) (hd i) (hs i) (hD i)
  have hid : (∑ i, ∑ j, G j i * (a j - 3/4)) = S * A := by
    rw [Finset.sum_comm]
    simp only [← Finset.sum_mul, hp, ← Finset.mul_sum, Finset.sum_sub_distrib,
      ha, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    norm_num
  conv_rhs at hrow =>
    rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, hid, Finset.sum_const,
      Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, Nat.cast_ofNat]
  linarith only [hrow]

end GapStar
end
end EnclosingTetrahedron
