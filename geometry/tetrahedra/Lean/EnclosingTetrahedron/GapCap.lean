import EnclosingTetrahedron.GapDeterminant
import Mathlib.Analysis.MeanInequalities

/-!
# A cap on the individual gaps

Apply AM–GM to each row of the gap matrix. If one entry is large, keeping
it separate and applying AM–GM to the remaining two entries gives a better
estimate for that row. All numerical comparisons below are rational.
-/

namespace EnclosingTetrahedron
noncomputable section

private lemma cap_prod_le {s : Finset (Fin 4)} (z : Fin 4 → ℝ) (hn : 0 < s.card)
    (hz : ∀ i ∈ s, 0 ≤ z i) :
    ∏ i ∈ s, z i ≤ ((∑ i ∈ s, z i) / (s.card : ℝ)) ^ s.card := by
  have hm := Real.geom_mean_le_arith_mean s (fun _ => (1 : ℝ)) z
    (by intros; norm_num) (by simpa using hn) hz
  simp only [Real.rpow_one, Finset.sum_const, nsmul_eq_mul, mul_one, one_mul] at hm
  have hp : 0 ≤ ∏ i ∈ s, z i := Finset.prod_nonneg hz
  have h := pow_le_pow_left₀ (Real.rpow_nonneg hp _) hm s.card
  rwa [Real.rpow_inv_natCast_pow hp hn.ne'] at h

/-- Beyond the mean U/3, increasing the exceptional entry can only
decrease the largest possible row product. -/
private lemma cap_exceptional {p S U c : ℝ} (hc : 0 ≤ c) (h3 : U ≤ 3 * c)
    (hp : c ≤ p) (hs : p ≤ S) (hS : S ≤ U) :
    p * ((S - p) / 2) ^ 2 ≤ c * ((U - c) / 2) ^ 2 := by
  have hu : 0 ≤ U - p := by linarith
  have hb : 0 ≤ c * ((U - c) + (U - p)) - (U - p) ^ 2 := by
    have h := mul_nonneg (show 0 ≤ 2*c - (U - p) by linarith) hu
    nlinarith only [h, mul_nonneg hc (sub_nonneg.mpr hp)]
  calc
    _ ≤ p * ((U - p) / 2) ^ 2 := by
      apply mul_le_mul_of_nonneg_left _ (by linarith)
      exact pow_le_pow_left₀ (by linarith) (by linarith) _
    _ ≤ _ := by nlinarith only [mul_nonneg (sub_nonneg.mpr hp) hb]

/-- One exceptional row and three unrestricted rows. The hypothesis
on the product involves only the proposed row sum bound U and cap c. -/
theorem gap_cap_of_product {G : Fin 4 → Fin 4 → ℝ} {S U c : ℝ}
    (hG : ∀ i j, i ≠ j → 0 < G i j) (h0 : ∀ i, G i i = 0)
    (hs : ∀ i, ∑ j, G i j = S) (hp : 1 ≤ gapProduct G)
    (hc : 0 ≤ c) (h3 : U ≤ 3 * c) (hbudget : c * ((U - c) / 2) ^ 2 * ((U / 3) ^ 3) ^ 3 < 1) :
    3 ≤ S ∧ (S ≤ U → ∀ i j, G i j ≤ c) := by
  let r (i : Fin 4) := Finset.univ.erase i
  let P (i : Fin 4) := ∏ j ∈ r i, G i j
  have hcard (i : Fin 4) : (r i).card = 3 := by simp [r]
  have hnn (i : Fin 4) : ∀ j ∈ r i, 0 ≤ G i j :=
    fun j hj => (hG i j (Finset.mem_erase.mp hj).1.symm).le
  have hsum (i : Fin 4) : ∑ j ∈ r i, G i j = S := by
    have h := hs i
    rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i), h0 i, zero_add] at h
    exact h
  have hs0 : 0 ≤ S := by
    rw [← hsum 0]
    exact Finset.sum_nonneg (hnn 0)
  have hP (i : Fin 4) : 0 ≤ P i := Finset.prod_nonneg (hnn i)
  have hrow (i : Fin 4) : P i ≤ (S / 3) ^ 3 := by
    have h := cap_prod_le (s := r i) (G i) (by rw [hcard]; norm_num) (hnn i)
    simpa only [hcard, hsum, Nat.cast_ofNat] using h
  have hrows (s : Finset (Fin 4)) :
      ∏ i ∈ s, P i ≤ ((S / 3) ^ 3) ^ s.card := by
    rw [← Finset.prod_const]
    exact Finset.prod_le_prod₀ (fun i _ => hP i) (fun i _ => hrow i)
  change 1 ≤ ∏ i, P i at hp
  constructor
  · have h := hp.trans (hrows Finset.univ)
    rw [Finset.card_univ, Fintype.card_fin, ← pow_mul] at h
    have h1 := (one_le_pow_iff_of_nonneg (by positivity : 0 ≤ S / 3) (by decide : 3 * 4 ≠ 0)).mp h
    linarith
  intro hS i j
  rcases eq_or_ne i j with rfl | hij
  · rw [h0]; exact hc
  by_contra! hbig
  have hj : j ∈ r i := Finset.mem_erase.mpr ⟨hij.symm, Finset.mem_univ _⟩
  have hcard2 : ((r i).erase j).card = 2 := by
    rw [Finset.card_erase_of_mem hj, hcard]
  have hsum2 : ∑ k ∈ (r i).erase j, G i k = S - G i j := by
    rw [← hsum i, ← Finset.add_sum_erase _ _ hj]
    ring
  have hn2 : ∀ k ∈ (r i).erase j, 0 ≤ G i k :=
    fun k hk => hnn i k (Finset.mem_erase.mp hk).2
  have hpair : ∏ k ∈ (r i).erase j, G i k ≤ ((S - G i j) / 2) ^ 2 := by
    have h := cap_prod_le (s := (r i).erase j) (G i) (by rw [hcard2]; norm_num) hn2
    simpa only [hcard2, hsum2, Nat.cast_ofNat] using h
  have hsingle : P i ≤ c * ((U - c) / 2) ^ 2 := by
    unfold P
    rw [← Finset.mul_prod_erase _ _ hj]
    have hs' := Finset.sum_nonneg hn2
    rw [hsum2] at hs'
    exact (mul_le_mul_of_nonneg_left hpair (hnn i j hj)).trans
      (cap_exceptional hc h3 hbig.le (sub_nonneg.mp hs') hS)
  have hrest : ∏ k ∈ r i, P k ≤ ((U / 3) ^ 3) ^ 3 := by
    have h := hrows (r i)
    rw [hcard] at h
    exact h.trans (pow_le_pow_left₀ (by positivity)
      (pow_le_pow_left₀ (by positivity) (by linarith) _) _)
  rw [← Finset.mul_prod_erase _ _ (Finset.mem_univ i)] at hp
  exact hbudget.not_ge (hp.trans (mul_le_mul hsingle hrest
    (Finset.prod_nonneg fun k _ => hP k) (by positivity)))

/-- A unit lower bound on the product forces the common row sum to be at
least three. For row sums up to 25/8 no single gap can exceed 39/20. -/
theorem gap_cap {G : Fin 4 → Fin 4 → ℝ} {S : ℝ}
    (hG : ∀ i j, i ≠ j → 0 < G i j) (h0 : ∀ i, G i i = 0)
    (hs : ∀ i, ∑ j, G i j = S) (hp : 1 ≤ gapProduct G) :
    3 ≤ S ∧ (S ≤ 25 / 8 → ∀ i j, G i j ≤ 39 / 20) :=
  gap_cap_of_product hG h0 hs hp (by norm_num) (by norm_num) (by norm_num)

/-- The smaller row sum ceiling 151/50 permits a cap of 27/20. -/
theorem gap_cap_small {G : Fin 4 → Fin 4 → ℝ} {S : ℝ}
    (hG : ∀ i j, i ≠ j → 0 < G i j) (h0 : ∀ i, G i i = 0)
    (hs : ∀ i, ∑ j, G i j = S) (hp : 1 ≤ gapProduct G) (hS : S ≤ 151 / 50) :
    ∀ i j, G i j ≤ 27 / 20 :=
  (gap_cap_of_product (U := 151 / 50) (c := 27 / 20) hG h0 hs hp
    (by norm_num) (by norm_num) (by norm_num)).2 hS

end
end EnclosingTetrahedron
