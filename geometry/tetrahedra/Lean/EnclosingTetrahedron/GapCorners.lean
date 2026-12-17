import EnclosingTetrahedron.BalancedSupports
import EnclosingTetrahedron.GapDeterminant
import EnclosingTetrahedron.GapProducts

/-!
# A corner enclosure from three edge normals (T37, Section 4)

For each point of the body, the six edge slacks sum to the total support
budget because the edge normals sum to zero. Any three of those slacks
therefore fit within the budget. Choose the triangle supplied by the gap
product and use its remaining budget as the slack of a fourth plane.
-/

open scoped RealInnerProductSpace

namespace EnclosingTetrahedron
noncomputable section

private def edge (q : Fin 4 → Rd 3) (i j : Fin 4) : Rd 3 :=
  (-gap q i j / 4) • vertP i + (-gap q j i / 4) • vertP j

private lemma edge_symm (q : Fin 4 → Rd 3) (i j : Fin 4) :
    edge q i j = edge q j i := add_comm _ _

private lemma sum_edges (q : Fin 4 → Rd 3) : ∑ i, ∑ j, edge q i j = 0 := by
  have hz : ∑ i, ∑ j, (-gap q i j / 4) • vertP i = 0 := by
    simp only [← Finset.sum_smul, ← Finset.sum_div, Finset.sum_neg_distrib,
      gap_row_sum, ← Finset.smul_sum, sum_vertP, smul_zero]
  simp only [edge, Finset.sum_add_distrib]
  rw [hz, zero_add, Finset.sum_comm]
  exact hz

/-- Counting both orientations avoids any ordering convention in the support sum. -/
private lemma triangle_sum_le (s : Fin 4 → Fin 4 → ℝ) (hs : ∀ i j, 0 ≤ s i j)
    (hsym : ∀ i j, s i j = s j i) {i j k : Fin 4} (hij : i < j) (hjk : j < k) :
    2 * (s i j + s j k + s k i) ≤ ∑ a, ∑ b, s a b := by
  let T (a : Fin 4) := ∑ b, s a b
  have pair (a b c : Fin 4) (hbc : b ≠ c) : s a b + s a c ≤ T a := by
    rw [← Finset.sum_pair hbc]
    exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _) (fun d _ _ => hs a d)
  have triple : ∑ a ∈ ({i, j, k} : Finset (Fin 4)), T a ≤ ∑ a, T a :=
    Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
      fun a _ _ => Finset.sum_nonneg fun b _ => hs a b
  have hik := hij.trans hjk
  rw [Finset.sum_insert (by simp [hij.ne, hik.ne]), Finset.sum_pair hjk.ne] at triple
  apply le_trans _ triple
  linarith only [pair i j k hjk.ne, pair j k i hik.ne', pair k i j hij.ne,
    hsym i k, hsym j i, hsym k j]

private def cornerNormals (q : Fin 4 → Rd 3) (i j k : Fin 4) : Fin 4 → Rd 3 :=
  ![edge q i j, edge q j k, edge q k i, -(edge q i j + edge q j k + edge q k i)]

private def vertexDet (i j k : Fin 4) : ℝ :=
  (Matrix.of fun a b : Fin 3 => ![vertP i, vertP j, vertP k] a b).det

private lemma abs_vertexDet {i j k : Fin 4} (hij : i < j) (hjk : j < k) :
    |vertexDet i j k| = 4 := by
  have cases4 : ∀ a b c : Fin 4, a < b → b < c →
      (a = 0 ∧ b = 1 ∧ c = 2) ∨ (a = 0 ∧ b = 1 ∧ c = 3) ∨
      (a = 0 ∧ b = 2 ∧ c = 3) ∨ (a = 1 ∧ b = 2 ∧ c = 3) := by decide
  rcases cases4 i j k hij hjk with
    ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ <;>
    norm_num [vertexDet, Matrix.det_fin_three, vertP, Matrix.cons_val_two]

/-- Factoring out the three chosen vertices leaves precisely the two cycles. -/
private lemma corner_det (q : Fin 4 → Rd 3) (i j k : Fin 4) :
    (Matrix.of fun a b : Fin 3 => cornerNormals q i j k a.castSucc b).det =
      -gapTriangle (gap q) i j k / 64 * vertexDet i j k := by
  simp [cornerNormals, Matrix.det_fin_three, edge, gapTriangle, vertexDet]
  ring

/-- The three edge slacks leave just enough room for the fourth supporting inequality. -/
private lemma corner_slacks {K : Set (Rd 3)} (hKcomp : IsCompact K)
    {q : Fin 4 → Rd 3} {r : ℝ} (hH : (∑ i, ∑ j, supportFun K (edge q i j)) ≤ 2 * r)
    {i j k : Fin 4} (hij : i < j) (hjk : j < k) {x : Rd 3} (hx : x ∈ K) :
    ⟪-(edge q i j + edge q j k + edge q k i), x⟫ ≤
      r - (supportFun K (edge q i j) + supportFun K (edge q j k) +
        supportFun K (edge q k i)) := by
  let s (a b : Fin 4) := supportFun K (edge q a b) - ⟪edge q a b, x⟫
  have hs : ∀ a b, 0 ≤ s a b := fun a b => sub_nonneg.mpr (inner_le_supportFun hKcomp hx _)
  have hsym : ∀ a b, s a b = s b a := by
    intro a b
    unfold s
    rw [edge_symm q a b]
  have htotal : (∑ a, ∑ b, s a b) ≤ 2 * r := by
    simpa only [s, Finset.sum_sub_distrib, ← sum_inner, sum_edges, inner_zero_left,
      sub_zero] using (show (∑ a, ∑ b, supportFun K (edge q a b)) ≤ 2 * r from hH)
  have h := (triangle_sum_le s hs hsym hij hjk).trans htotal
  simp only [inner_neg_left, inner_add_left]
  unfold s at h
  linarith only [h]

/-- The joint gap product and the support budget force the analytic cubic bound. -/
theorem gap_corner_bound {K : Set (Rd 3)} (hKcomp : IsCompact K)
    (hmin : minEnclosingVol K = 72) {q : Fin 4 → Rd 3}
    (hG : ∀ i j, i ≠ j → 0 < gap q i j) (hprod : 1 ≤ gapProduct (gap q))
    {r : ℝ} (hr : 0 < r)
    (hH : (∑ i, ∑ j, supportFun K ((-gap q i j / 4) • vertP i +
      (-gap q j i / 4) • vertP j)) ≤ 2 * r) : 54 ≤ r ^ 3 := by
  obtain ⟨i, j, k, hij, hjk, htri⟩ := exists_gapTriangle_ge_two hG hprod
  let H (a b : Fin 4) := supportFun K (edge q a b)
  let h : Fin 4 → ℝ := ![H i j, H j k, H k i, r - (H i j + H j k + H k i)]
  have hsum : ∑ a, cornerNormals q i j k a = 0 := by
    simp [Fin.sum_univ_four, cornerNormals]
  have htot : ∑ a, h a = r := by
    simp [Fin.sum_univ_four, h]
  have hencl : ∀ x ∈ K, ∀ a, ⟪cornerNormals q i j k a, x⟫ ≤ h a := by
    intro x hx a
    fin_cases a
    · exact inner_le_supportFun hKcomp hx (edge q i j)
    · exact inner_le_supportFun hKcomp hx (edge q j k)
    · exact inner_le_supportFun hKcomp hx (edge q k i)
    · exact corner_slacks hKcomp (q := q) hH hij hjk hx
  have hb := balanced_slack_bound hmin _ _ hsum hencl (htot.symm ▸ hr)
  rw [htot, corner_det, abs_mul, abs_vertexDet hij hjk, abs_div, abs_neg,
    abs_of_nonneg (show 0 ≤ gapTriangle (gap q) i j k by linarith only [htri]),
    abs_of_pos (by norm_num : (0 : ℝ) < 64)] at hb
  linarith only [htri, hb]

end
end EnclosingTetrahedron
