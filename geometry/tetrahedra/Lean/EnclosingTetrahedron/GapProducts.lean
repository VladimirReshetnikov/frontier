import EnclosingTetrahedron.Normalization
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.SpecialFunctions.Log.Deriv

/-!
# Joint maximization of the barycentric gaps

Section 3 of T37, *Joint products of barycentric gaps*. We maximize a product
on a closed subset of the fourth power of the body. A strictly positive
competitor lets us use logarithmic derivatives at the maximizer without
having to optimize a logarithm at the boundary of its domain.
-/

open Filter Set Topology
open scoped RealInnerProductSpace

namespace EnclosingTetrahedron
noncomputable section

/-- The displacement of point $i$ from the coordinate plane through point $j$. -/
def gap (q : Fin 4 → Rd 3) (i j : Fin 4) : ℝ := baryP j (q i) - baryP j (q j)

@[simp] lemma gap_self (q : Fin 4 → Rd 3) (i : Fin 4) : gap q i i = 0 := sub_self _

lemma gap_row_sum (q : Fin 4 → Rd 3) (i : Fin 4) :
    ∑ j, gap q i j = 1 - ∑ j, baryP j (q j) := by
  simp only [gap, Finset.sum_sub_distrib, sum_baryP]

/-- Joint objective over the twelve ordered pairs of distinct indices. -/
def gapObjective (q : Fin 4 → Rd 3) : ℝ :=
  ∏ i, ∏ j ∈ Finset.univ.erase i, gap q i j

/-- The four tangent expressions. Diagonal entries contribute zero. -/
def gapTangent (q : Fin 4 → Rd 3) (i : Fin 4) (x : Rd 3) : ℝ :=
  (∑ j, (baryP j x - baryP j (q j)) / gap q i j) -
    (∑ j, (gap q j i)⁻¹) * (baryP i x - baryP i (q i))

lemma sum_gapTangent (q : Fin 4 → Rd 3) (x : Rd 3) : ∑ i, gapTangent q i x = 0 := by
  unfold gapTangent
  rw [Finset.sum_sub_distrib, Finset.sum_comm, sub_eq_zero]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Finset.sum_mul]
  exact Finset.sum_congr rfl fun i _ => by rw [div_eq_mul_inv, mul_comm]

private lemma gap_continuous (i j : Fin 4) :
    Continuous (fun q : Fin 4 → Rd 3 => gap q i j) := by
  unfold gap baryP
  fun_prop

private lemma gapObjective_pos {q : Fin 4 → Rd 3}
    (hp : ∀ i j, i ≠ j → 0 < gap q i j) : 0 < gapObjective q :=
  Finset.prod_pos fun i _ => Finset.prod_pos fun j hj =>
    hp i j (Finset.mem_erase.mp hj).1.symm

/-- A maximizer exists, and every off-diagonal gap there is strictly positive. -/
theorem exists_gap_max {K : Set (Rd 3)} (hKcomp : IsCompact K) (hPK : P_tet ⊆ K) :
    ∃ q : Fin 4 → Rd 3, (∀ i, q i ∈ K) ∧ (∀ i j, i ≠ j → 0 < gap q i j) ∧
      ∀ p : Fin 4 → Rd 3, (∀ i, p i ∈ K) → (∀ i j, 0 ≤ gap p i j) →
        gapObjective p ≤ gapObjective q := by
  let F := (Set.pi Set.univ fun _ : Fin 4 => K) ∩
    {q : Fin 4 → Rd 3 | ∀ i j, 0 ≤ gap q i j}
  have hc : IsCompact F := by
    refine (isCompact_univ_pi fun _ => hKcomp).inter_right ?_
    simp only [ofPred_forall]
    exact isClosed_iInter fun i => isClosed_iInter fun j =>
      isClosed_le continuous_const (gap_continuous i j)
  -- Centroids of the four facets of P give twelve gaps equal to one third.
  let p : Fin 4 → Rd 3 := fun i => (-1 / 3 : ℝ) • vertP i
  have hp : ∀ i j, i ≠ j → 0 < gap p i j := by
    intro i j hij
    simp only [gap, baryP, p, inner_smul_right, vertP_inner_self, vertP_inner_ne hij.symm]
    norm_num
  have hpF : p ∈ F := by
    constructor
    · intro i _
      apply hPK
      intro j
      dsimp [p]
      rw [inner_neg_left, inner_smul_right]
      rcases eq_or_ne j i with rfl | h
      · rw [vertP_inner_self]
        norm_num
      · rw [vertP_inner_ne h]
        norm_num
    · intro i j
      rcases eq_or_ne i j with rfl | h
      · simp
      · exact (hp i j h).le
  have hcobj : Continuous gapObjective :=
    continuous_finsetProd _ fun i _ => continuous_finsetProd _ fun j _ => gap_continuous i j
  obtain ⟨q, hq, hmax⟩ := hc.exists_isMaxOn ⟨p, hpF⟩ hcobj.continuousOn
  have hpos : 0 < gapObjective q := (gapObjective_pos hp).trans_le (hmax hpF)
  refine ⟨q, fun i => hq.1 i (Set.mem_univ i), ?_, fun a ha h => hmax ⟨fun i _ => ha i, h⟩⟩
  intro i j hij
  refine lt_of_le_of_ne (hq.2 i j) ?_
  intro hz
  refine hpos.ne' ?_
  unfold gapObjective
  refine Finset.prod_eq_zero (Finset.mem_univ i) ?_
  exact Finset.prod_eq_zero (Finset.mem_erase.mpr ⟨hij.symm, Finset.mem_univ j⟩) hz.symm

private lemma sum_log_gap {q : Fin 4 → Rd 3}
    (hp : ∀ i j, i ≠ j → 0 < gap q i j) :
    ∑ i, ∑ j, Real.log (gap q i j) = Real.log (gapObjective q) := by
  unfold gapObjective
  rw [Real.log_prod (fun i _ => (Finset.prod_pos fun j hj =>
    hp i j (Finset.mem_erase.mp hj).1.symm).ne')]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Real.log_prod (fun j hj => (hp i j (Finset.mem_erase.mp hj).1.symm).ne'),
    ← Finset.add_sum_erase _ _ (Finset.mem_univ i)]
  simp

/-! ### First variation along a feasible segment -/

private def movePoint (q : Fin 4 → Rd 3) (i : Fin 4) (x : Rd 3) (t : ℝ) (a : Fin 4) :
    Rd 3 := if a = i then (1 - t) • q i + t • x else q a

private lemma movePoint_zero (q : Fin 4 → Rd 3) (i : Fin 4) (x : Rd 3) :
    movePoint q i x 0 = q := by
  funext a
  by_cases ha : a = i <;> simp [movePoint, ha]

private def gapSlope (q : Fin 4 → Rd 3) (i : Fin 4) (x : Rd 3) (a b : Fin 4) : ℝ :=
  (if a = i then baryP b x - baryP b (q i) else 0) -
  (if b = i then baryP b x - baryP b (q i) else 0)

private lemma gap_movePoint (q : Fin 4 → Rd 3) (i : Fin 4) (x : Rd 3) (a b : Fin 4) (t : ℝ) :
    gap (movePoint q i x t) a b = gap q a b + t * gapSlope q i x a b := by
  have move (c : Fin 4) :
      baryP b (movePoint q i x t c) = baryP b (q c) +
        t * (if c = i then baryP b x - baryP b (q i) else 0) := by
    by_cases h : c = i
    · subst c
      simp only [movePoint, ite_true, baryP, inner_add_right, inner_smul_right]
      ring
    · simp [movePoint, h]
  unfold gap gapSlope
  rw [move a, move b]
  ring

private lemma gap_log_deriv (q : Fin 4 → Rd 3) (i : Fin 4) (x : Rd 3)
    (hp : ∀ a b, a ≠ b → 0 < gap q a b) (a b : Fin 4) :
    HasDerivAt (fun t => Real.log (gap (movePoint q i x t) a b))
      (gapSlope q i x a b / gap q a b) (0 : ℝ) := by
  rcases eq_or_ne a b with rfl | hab
  · simp only [gap_self, Real.log_zero, div_zero]
    exact hasDerivAt_const (0 : ℝ) (0 : ℝ)
  · have hd : HasDerivAt (fun t : ℝ => gap (movePoint q i x t) a b)
        (gapSlope q i x a b) 0 := by
      simp only [gap_movePoint]
      simpa only [one_mul] using
        (((hasDerivAt_id' (0 : ℝ)).mul_const (gapSlope q i x a b)).const_add (gap q a b))
    have h := hd.log (by simpa only [movePoint_zero] using (hp a b hab).ne')
    simpa only [movePoint_zero] using h

private lemma gap_sum_slope (q : Fin 4 → Rd 3) (i : Fin 4) (x : Rd 3)
    (hp : ∀ a b, a ≠ b → 0 < gap q a b) :
    ∑ a, ∑ b, gapSlope q i x a b / gap q a b = gapTangent q i x - 3 := by
  -- The moved point appears once as a row and once as a column.
  have hsplit : ∑ a, ∑ b, gapSlope q i x a b / gap q a b =
      (∑ b, (baryP b x - baryP b (q i)) / gap q i b) -
      ∑ a, (baryP i x - baryP i (q i)) / gap q a i := by
    simp only [gapSlope, sub_div, ite_div, zero_div, Finset.sum_sub_distrib]
    congr 1
    · rw [Finset.sum_comm]
      simp
    · simp
  have hrow : ∑ b, (baryP b x - baryP b (q i)) / gap q i b =
      (∑ b, (baryP b x - baryP b (q b)) / gap q i b) - 3 := by
    have hw (b : Fin 4) :
        (baryP b x - baryP b (q i)) / gap q i b =
        (baryP b x - baryP b (q b)) / gap q i b - (if b = i then 0 else 1) := by
      rcases eq_or_ne b i with rfl | h
      · simp
      · rw [ite_eq_right h, ← div_self (hp i b h.symm).ne', ← sub_div]
        unfold gap
        ring
    simp_rw [hw]
    rw [Finset.sum_sub_distrib]
    have hcnt : ∑ b : Fin 4, (if b = i then (0 : ℝ) else 1) = 3 := by
      rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i), ite_eq_left rfl, zero_add]
      calc
        _ = ∑ _j ∈ Finset.univ.erase i, (1 : ℝ) :=
          Finset.sum_congr rfl fun j hj => ite_eq_right (Finset.mem_erase.mp hj).1
        _ = 3 := by simp
    rw [hcnt]
  have hcol : ∑ a, (baryP i x - baryP i (q i)) / gap q a i =
      (∑ a, (gap q a i)⁻¹) * (baryP i x - baryP i (q i)) := by
    rw [Finset.sum_mul]
    exact Finset.sum_congr rfl fun a _ => by rw [div_eq_mul_inv, mul_comm]
  rw [hsplit, hrow, hcol, gapTangent]
  ring

/-- At a joint maximizer, the four tangent inequalities hold on the entire body. -/
theorem gapTangent_le_of_max {K : Set (Rd 3)} (hKconv : Convex ℝ K)
    {q : Fin 4 → Rd 3} (hq : ∀ i, q i ∈ K)
    (hp : ∀ i j, i ≠ j → 0 < gap q i j)
    (hmax : ∀ p : Fin 4 → Rd 3, (∀ i, p i ∈ K) → (∀ i j, 0 ≤ gap p i j) →
      gapObjective p ≤ gapObjective q)
    (i : Fin 4) (x : Rd 3) (hx : x ∈ K) : gapTangent q i x ≤ 3 := by
  let f (t : ℝ) := ∑ a, ∑ b, Real.log (gap (movePoint q i x t) a b)
  have hd : HasDerivAt f (gapTangent q i x - 3) 0 := by
    rw [← gap_sum_slope q i x hp]
    exact HasDerivAt.fun_sum fun a _ => HasDerivAt.fun_sum fun b _ =>
      gap_log_deriv q i x hp a b
  -- Positivity persists simultaneously for the finitely many off-diagonal gaps.
  have he : ∀ᶠ t in 𝓝[>] (0 : ℝ), ∀ a b, a ≠ b → 0 < gap (movePoint q i x t) a b := by
    refine eventually_all.mpr fun a => eventually_all.mpr fun b => ?_
    by_cases hab : a = b
    · exact Eventually.of_forall fun _ h => False.elim (h hab)
    have hc : Continuous (fun t : ℝ => gap (movePoint q i x t) a b) := by
      simp only [gap_movePoint]
      fun_prop
    have hz : 0 < gap (movePoint q i x 0) a b := by
      rw [movePoint_zero]
      exact hp a b hab
    exact ((hc.continuousWithinAt (x := 0) (s := Ioi 0)).eventually
      (lt_mem_nhds hz)).mono fun _ h _ => h
  apply sub_nonpos.mp
  apply le_of_tendsto hd.tendsto_slope_zero_right
  have hlt : ∀ᶠ t in 𝓝[>] (0 : ℝ), t < 1 :=
    (gt_mem_nhds (show (0 : ℝ) < 1 by norm_num)).filter_mono nhdsWithin_le_nhds
  filter_upwards [self_mem_nhdsWithin, hlt, he] with t ht ht1 htpos
  have ht0 : 0 < t := ht
  have hmem : ∀ a, movePoint q i x t a ∈ K := by
    intro a
    unfold movePoint
    split
    · exact hKconv (hq i) hx (sub_nonneg.mpr ht1.le) ht0.le (by ring)
    · exact hq a
  have hnonneg : ∀ a b, 0 ≤ gap (movePoint q i x t) a b := by
    intro a b
    rcases eq_or_ne a b with rfl | hab
    · simp
    · exact (htpos a b hab).le
  have hle : f t ≤ f 0 := by
    unfold f
    rw [movePoint_zero, sum_log_gap htpos, sum_log_gap hp]
    exact Real.log_le_log (gapObjective_pos htpos) (hmax _ hmem hnonneg)
  rw [zero_add, smul_eq_mul]
  exact mul_nonpos_of_nonneg_of_nonpos (inv_nonneg.mpr ht0.le) (sub_nonpos.mpr hle)

/-- The tangent inequalities are attained at the corresponding points. -/
theorem gapTangent_eq_three {q : Fin 4 → Rd 3} (hp : ∀ a b, a ≠ b → 0 < gap q a b)
    (i : Fin 4) : gapTangent q i (q i) = 3 := by
  unfold gapTangent
  rw [sub_self, mul_zero, sub_zero]
  change ∑ j, gap q i j / gap q i j = 3
  rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i), gap_self, zero_div, zero_add]
  calc
    _ = ∑ _j ∈ Finset.univ.erase i, (1 : ℝ) :=
      Finset.sum_congr rfl fun j hj => div_self (hp i j (Finset.mem_erase.mp hj).1.symm).ne'
    _ = 3 := by simp

/-- The four supporting planes can be chosen simultaneously with all gaps positive. -/
theorem exists_gap_tangent {K : Set (Rd 3)} (hKcomp : IsCompact K) (hKconv : Convex ℝ K)
    (hPK : P_tet ⊆ K) :
    ∃ q : Fin 4 → Rd 3, (∀ i, q i ∈ K) ∧ (∀ i j, i ≠ j → 0 < gap q i j) ∧
      (∀ i x, x ∈ K → gapTangent q i x ≤ 3) := by
  obtain ⟨q, hq, hp, hmax⟩ := exists_gap_max hKcomp hPK
  exact ⟨q, hq, hp, gapTangent_le_of_max hKconv hq hp hmax⟩

end
end EnclosingTetrahedron
