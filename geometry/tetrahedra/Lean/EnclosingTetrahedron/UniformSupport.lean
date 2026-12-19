import EnclosingTetrahedron.UniformAllocations

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# Optimal contact tuples and the support lower bound

Use normalized coordinates with constant sum d. The tangent argument
extends the tetrahedral proof in GapProducts to arbitrary dimension.
The differential calculation uses the product rule on positive gaps.
The hypothesis EdgeComparison is kept separate from the support inequality.
-/
open Filter Topology Set
variable {d : ℕ}

def baryP (i : Fin (d+1)) (x : Fin (d+1) → ℝ) := -x i
def gap (q : Arr (d+1)) (i j : Fin (d+1)) : ℝ := baryP j (q i) - baryP j (q j)

@[simp] lemma gap_self (q : Arr (d+1)) (i : Fin (d+1)) : gap q i i = 0 := sub_self _

/-- Joint objective over all ordered pairs of distinct indices. -/
def gapObjective (q : Arr (d+1)) : ℝ :=
  ∏ i, ∏ j ∈ Finset.univ.erase i, gap q i j

/-- The tangent expressions. Diagonal entries contribute zero. -/
def gapTangent (q : Arr (d+1)) (i : Fin (d+1)) (x : Pt (d+1)) : ℝ :=
  (∑ j, (baryP j x - baryP j (q j)) / gap q i j) -
    (∑ j, (gap q j i)⁻¹) * (baryP i x - baryP i (q i))

lemma sum_gapTangent (q : Arr (d+1)) (x : Pt (d+1)) : ∑ i, gapTangent q i x = 0 := by
  unfold gapTangent
  rw [Finset.sum_sub_distrib, Finset.sum_comm, sub_eq_zero]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Finset.sum_mul]
  exact Finset.sum_congr rfl fun i _ => by rw [div_eq_mul_inv, mul_comm]

private lemma gap_continuous (i j : Fin (d+1)) :
    Continuous (fun q : Arr (d+1) => gap q i j) := by
  unfold gap baryP
  fun_prop

private lemma gapObjective_pos {q : Arr (d+1)}
    (hp : ∀ i j, i ≠ j → 0 < gap q i j) : 0 < gapObjective q :=
  Finset.prod_pos fun i _ => Finset.prod_pos fun j hj =>
    hp i j (Finset.mem_erase.mp hj).1.symm

/-- A maximizer exists, and every off-diagonal gap there is strictly positive. -/
theorem exists_gap_max {K : Set ((Pt (d+1)))} (hKcomp : IsCompact K) (hPK : ∃ p : Arr (d+1), (∀ i, p i ∈ K) ∧ ∀ i j, i ≠ j → 0 < gap p i j) :
    ∃ q : Arr (d+1), (∀ i, q i ∈ K) ∧ (∀ i j, i ≠ j → 0 < gap q i j) ∧
      ∀ p : Arr (d+1), (∀ i, p i ∈ K) → (∀ i j, 0 ≤ gap p i j) →
        gapObjective p ≤ gapObjective q := by
  let F := (Set.pi Set.univ fun _ : Fin (d+1) => K) ∩
    {q : Arr (d+1) | ∀ i j, 0 ≤ gap q i j}
  have hc : IsCompact F := by
    refine (isCompact_univ_pi fun _ => hKcomp).inter_right ?_
    simp only [ofPred_forall]
    exact isClosed_iInter fun i => isClosed_iInter fun j =>
      isClosed_le continuous_const (gap_continuous i j)
  obtain ⟨p,hpK,hp⟩ := hPK
  have hpF : p ∈ F := by
    constructor
    · exact fun i _ => hpK i
    · intro i j
      rcases eq_or_ne i j with rfl | h
      · simp
      · exact (hp i j h).le
  have hcobj : Continuous (gapObjective (d := d)) :=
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

/-! ### First variation along a feasible segment -/

private def movePoint (q : Arr (d+1)) (i : Fin (d+1)) (x : Pt (d+1)) (t : ℝ) (a : Fin (d+1)) :
    (Pt (d+1)) := if a = i then (1 - t) • q i + t • x else q a

private lemma movePoint_zero (q : Arr (d+1)) (i : Fin (d+1)) (x : Pt (d+1)) :
    movePoint q i x 0 = q := by
  funext a
  by_cases ha : a = i <;> simp [movePoint, ha]

private def gapSlope (q : Arr (d+1)) (i : Fin (d+1)) (x : Pt (d+1)) (a b : Fin (d+1)) : ℝ :=
  (if a = i then baryP b x - baryP b (q i) else 0) -
  (if b = i then baryP b x - baryP b (q i) else 0)

private lemma gap_movePoint (q : Arr (d+1)) (i : Fin (d+1)) (x : Pt (d+1)) (a b : Fin (d+1)) (t : ℝ) :
    gap (movePoint q i x t) a b = gap q a b + t * gapSlope q i x a b := by
  have move (c : Fin (d+1)) :
      baryP b (movePoint q i x t c) = baryP b (q c) +
        t * (if c = i then baryP b x - baryP b (q i) else 0) := by
    by_cases h : c = i
    · subst c
      simp only [movePoint, ite_true, baryP, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
      ring
    · simp [movePoint, h]
  unfold gap gapSlope
  rw [move a, move b]
  ring


private lemma diff_prod {α : Type} {t : Finset α} (f : α → ℝ → ℝ) (u : α → ℝ)
    (hf : ∀ i ∈ t, HasDerivAt (f i) (f i 0 * u i) 0) :
    HasDerivAt (fun x => ∏ i ∈ t, f i x) ((∏ i ∈ t, f i 0) * ∑ i ∈ t, u i) 0 := by
  classical
  have h := HasDerivAt.fun_finsetProd hf
  have he : (∏ i ∈ t, f i 0) * ∑ i ∈ t, u i =
      ∑ i ∈ t, (∏ j ∈ t.erase i, f j 0) • (f i 0 * u i) := by
    rw [mul_sum]
    refine Finset.sum_congr rfl fun i hi => ?_
    rw [smul_eq_mul,← mul_assoc,Finset.prod_erase_mul _ _ hi]
  rw [he]
  exact h

private lemma gap_sum_slope (q : Arr (d+1)) (i : Fin (d+1)) (x : Pt (d+1))
    (hp : ∀ a b, a ≠ b → 0 < gap q a b) :
    ∑ a, ∑ b, gapSlope q i x a b / gap q a b = gapTangent q i x - d := by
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
      (∑ b, (baryP b x - baryP b (q b)) / gap q i b) - d := by
    have hw (b : Fin (d+1)) :
        (baryP b x - baryP b (q i)) / gap q i b =
        (baryP b x - baryP b (q b)) / gap q i b - (if b = i then 0 else 1) := by
      rcases eq_or_ne b i with rfl | h
      · simp
      · rw [ite_eq_right h, ← div_self (hp i b h.symm).ne', ← sub_div]
        unfold gap
        ring
    simp_rw [hw]
    rw [Finset.sum_sub_distrib]
    have hcnt : ∑ b : Fin (d+1), (if b = i then (0 : ℝ) else 1) = (d : ℝ) := by
      rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i), ite_eq_left rfl, zero_add]
      calc
        _ = ∑ _j ∈ Finset.univ.erase i, (1 : ℝ) :=
          Finset.sum_congr rfl fun j hj => ite_eq_right (Finset.mem_erase.mp hj).1
        _ = (d : ℝ) := by simp
    rw [hcnt]
  have hcol : ∑ a, (baryP i x - baryP i (q i)) / gap q a i =
      (∑ a, (gap q a i)⁻¹) * (baryP i x - baryP i (q i)) := by
    rw [Finset.sum_mul]
    exact Finset.sum_congr rfl fun a _ => by rw [div_eq_mul_inv, mul_comm]
  rw [hsplit, hrow, hcol, gapTangent]
  ring

/-- At a joint maximizer, the tangent inequalities hold on the entire body. -/
theorem gapTangent_le_of_max {K : Set ((Pt (d+1)))} (hKconv : Convex ℝ K)
    {q : Arr (d+1)} (hq : ∀ i, q i ∈ K)
    (hp : ∀ i j, i ≠ j → 0 < gap q i j)
    (hmax : ∀ p : Arr (d+1), (∀ i, p i ∈ K) → (∀ i j, 0 ≤ gap p i j) →
      gapObjective p ≤ gapObjective q)
    (i : Fin (d+1)) (x : Pt (d+1)) (hx : x ∈ K) : gapTangent q i x ≤ d := by
  let f (t : ℝ) := gapObjective (movePoint q i x t)
  let u := fun a b => gapSlope q i x a b / gap q a b
  have hd : HasDerivAt f (gapObjective q * (gapTangent q i x - d)) 0 := by
    have he : (∑ a, ∑ b ∈ Finset.univ.erase a, u a b) = gapTangent q i x - d := by
      rw [← gap_sum_slope q i x hp]
      simp [Finset.sum_erase_eq_sub,u]
    rw [← he]
    have h₁ (a b : Fin (d+1)) (h : b ∈ Finset.univ.erase a) :
        HasDerivAt (fun t => gap (movePoint q i x t) a b)
          (gap (movePoint q i x 0) a b * u a b) 0 := by
      rw [movePoint_zero, show gap q a b * u a b = gapSlope q i x a b by
        unfold u;field_simp [(hp a b (Finset.mem_erase.mp h).1.symm).ne']]
      simp only [gap_movePoint]
      simpa only [one_mul] using
        (((hasDerivAt_id' (0:ℝ)).mul_const (gapSlope q i x a b)).const_add (gap q a b))
    have h₂ := diff_prod (t := Finset.univ)
      (fun a t => ∏ b ∈ Finset.univ.erase a, gap (movePoint q i x t) a b)
      (fun a => ∑ b ∈ Finset.univ.erase a, u a b)
      (fun a _ => diff_prod (fun b t => gap (movePoint q i x t) a b) (u a) (h₁ a))
    rw [movePoint_zero] at h₂
    exact h₂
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
  apply nonpos_of_mul_nonpos_right _ (gapObjective_pos hp)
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
    rw [movePoint_zero]
    exact hmax _ hmem hnonneg
  rw [zero_add,smul_eq_mul]
  exact mul_nonpos_of_nonneg_of_nonpos (inv_nonneg.mpr ht0.le) (sub_nonpos.mpr hle)


/-- Scale d in the hyperplane of constant coordinate sum. Each omission
and ordering of the coordinates gives a simplex chart of the same cost. -/
def Optimal (K : Set (Pt (d+1))) :=
  ∀ (σ : Perm (Idx d)) (A : Matrix (Fin d) (Fin d) ℝ) (b : Pt d) (w : ℝ),
    0 ≤ w → (∀ x ∈ K, let z := fun j : Fin d => x (σ j.succ); (∀ i, 0 ≤ slack A b z i) ∧ (∑ i, slack A b z i) ≤ w) →
      |A.det| ≤ (w / d)^d

def permute (G : Arr (d+1)) (σ : Perm (Idx d)) : Arr (d+1) :=
  fun i j => G (σ i) (σ j)

lemma tangent_linear (q : Arr (d+1)) (σ : Perm (Idx d)) (i : Idx d) (x : Pt (d+1)) :
    gapTangent q (σ i) x = gapTangent q (σ i) 0 +
      ∑ j, lap (fun a b => (gap q (σ b) (σ a))⁻¹) j i * x (σ j) := by
  simp only [lap,of_apply,sub_mul,ite_mul,zero_mul,Finset.sum_sub_distrib,
    Finset.sum_ite_eq',Finset.mem_univ,ite_true]
  rw [Equiv.sum_comp σ (fun k => (gap q k (σ i))⁻¹),
    Equiv.sum_comp σ (fun k => (gap q (σ i) k)⁻¹ * x k)]
  simp only [gapTangent,baryP,Pi.zero_apply,neg_zero,zero_mul,Finset.sum_const_zero,sub_neg_eq_add,
    div_eq_mul_inv,add_mul,neg_mul,Finset.sum_add_distrib,Finset.sum_neg_distrib]
  simp_rw [mul_comm (x _)]
  ring

lemma tangent_upper {K : Set (Pt (d+1))} (hd : 0 < d)
    (hs : ∀ x ∈ K, ∑ i, x i = d) (ho : Optimal K)
    {q : Arr (d+1)} (ht : ∀ i, ∀ x ∈ K, gapTangent q i x ≤ d)
    (σ : Perm (Idx d)) : (tangent (permute (gap q) σ)).det ≤ ((d:ℝ)+1)^d := by
  let L := lap (fun a b => (gap q (σ b) (σ a))⁻¹)
  let A := (reduced L)ᵀ
  let b := fun i : Fin d => (d:ℝ) - gapTangent q (σ i.succ) 0 - L 0 i.succ * d
  have hv (x : Pt (d+1)) (hx : x ∈ K) (i : Fin d) :
      slack A b (fun j => x (σ j.succ)) i = d - gapTangent q (σ i.succ) x := by
    have ex := (Equiv.sum_comp σ x).trans (hs x hx)
    rw [Fin.sum_univ_succ] at ex
    rw [tangent_linear q σ i.succ x,Fin.sum_univ_succ]
    change _ = (d:ℝ) - (gapTangent q (σ i.succ) 0 +
      (L 0 i.succ * x (σ 0) + ∑ j : Fin d, L j.succ i.succ * x (σ j.succ)))
    simp only [slack,A,b,transpose_apply,reduced,of_apply,sub_mul,Finset.sum_sub_distrib,
      ← Finset.mul_sum]
    linear_combination L 0 i.succ * ex
  have hh := ho σ A b (((d:ℝ)+1)*d) (by positivity) (by
    intro x hx
    dsimp only
    simp_rw [hv x hx]
    refine ⟨fun i => sub_nonneg.mpr (ht _ x hx),?_⟩
    have he := (Equiv.sum_comp σ (fun i => gapTangent q i x)).trans (sum_gapTangent q x)
    rw [Fin.sum_univ_succ] at he
    rw [Finset.sum_sub_distrib,Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul]
    linarith [ht (σ 0) x hx])
  rw [mul_div_cancel_right₀ _ (by positivity : (d:ℝ) ≠ 0),det_transpose] at hh
  exact (le_abs_self _).trans hh


def rootGain (d : ℕ) : ℝ := (gain d) ^ ((d:ℝ)⁻¹)

lemma gain_pos (d : ℕ) : 0 < gain d := by
  exact lt_of_lt_of_le (by exact_mod_cast Nat.factorial_pos (d-1)) (le_max_left _ _)

lemma rootGain_gt {d : ℕ} (hd : 3 ≤ d) : 1 < rootGain d := by
  apply Real.one_lt_rpow (lt_of_lt_of_le _ (le_max_left _ _)) (by positivity)
  have hn := Nat.factorial_le (show 2 ≤ d-1 by omega)
  exact_mod_cast lt_of_lt_of_le (by decide : 1 < Nat.factorial 2) hn

def explicitBound (d : ℕ) := (d:ℝ)^(d-1) / rootGain d

theorem beats_classical {d : ℕ} (hd : 3 ≤ d) : explicitBound d < (d:ℝ)^(d-1) :=
  div_lt_self (by positivity) (rootGain_gt hd)

lemma relabel_cost (G C : Arr (d+1)) (x : Pt (d+1)) (σ : Perm (Idx d)) :
    cost (permute G σ) (permute C σ) (x ∘ σ) = cost G C x := by
  simp only [cost,Finset.sum_erase_eq_sub (mem_univ _),pay,permute,Function.comp_apply]
  apply congrArg (· / 2)
  rw [← Equiv.sum_comp σ (fun i => (∑ j, (C i j - (G i j * x i + G j i * x j))) -
    (C i i - (G i i * x i + G i i * x i)))]
  exact Finset.sum_congr rfl fun i _ => congrArg
    (· - (C (σ i) (σ i) - (G (σ i) (σ i) * x (σ i) + G (σ i) (σ i) * x (σ i))))
    (Equiv.sum_comp σ (fun j => C (σ i) j - (G (σ i) j * x (σ i) + G j (σ i) * x j)))

lemma cost_constant {q : Arr (d+1)} (C : Arr (d+1)) (x : Pt (d+1))
    (hx : ∑ i, x i = d) (hq : ∀ i, ∑ j, q i j = d) :
    cost (gap q) C x =
      (∑ i, ∑ j ∈ univ.erase i, C i j)/2 - ((∑ j, q j j)-d)*d := by
  have row (i : Fin (d+1)) : ∑ j, gap q i j = (∑ j, q j j)-d := by
    simp only [gap,baryP,Finset.sum_sub_distrib,Finset.sum_neg_distrib,hq]
    ring
  have he : (∑ i, ∑ j, gap q j i * x j) = (∑ i, ∑ j, gap q i j * x i) :=
    Finset.sum_comm
  have ht : (∑ i, ∑ j, gap q i j * x i) = ((∑ j, q j j)-d)*d := by
    simp_rw [← Finset.sum_mul,row,← Finset.mul_sum,hx]
  simp only [cost,pay,Finset.sum_sub_distrib,Finset.sum_add_distrib,
    Finset.sum_erase_eq_sub (mem_univ _),gap_self,zero_mul,Finset.sum_const_zero,he,ht]
  ring

variable {K : Set (Pt (d+1))}

/-- The full support inequality. Given normalized coordinates on an optimal
simplex, there are simultaneous witnesses such that *every* symmetric
table of supporting levels on the edges has this lower bound. -/
theorem edge_lower (hd : 3 ≤ d) (hk : IsCompact K) (hc : Convex ℝ K)
    (hs : ∀ x ∈ K, ∑ i, x i = d) (ho : Optimal K)
    (hf : ∃ p : Arr (d+1), (∀ i, p i ∈ K) ∧ ∀ i j, i ≠ j → 0 < gap p i j) :
    ∃ q : Arr (d+1), (∀ i, q i ∈ K) ∧ (∀ i j, i ≠ j → 0 < gap q i j) ∧
      0 ≤ mass (gap q) ∧
      ∀ C : Arr (d+1), (∀ i j, C i j = C j i) →
        (∀ x ∈ K, ∀ i j, i ≠ j → 0 ≤ pay (gap q) C x i j) →
          ∀ x ∈ K, (d:ℝ) * rootGain d ≤ cost (gap q) C x := by
  obtain ⟨q,hq,hp,hm⟩ := exists_gap_max hk hf
  have hd' : 0 < d := by omega
  have hmass := mass_nonneg hd' hp (tangent_upper hd' hs ho
    (gapTangent_le_of_max hc hq hp hm))
  refine ⟨q,hq,hp,hmass,?_⟩
  intro C hC hpay x hx
  let H := cost (gap q) C x
  have hh : 0 ≤ H := by
    exact div_nonneg (Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j hj =>
      hpay x hx i j (Finset.mem_erase.mp hj).1.symm) (by norm_num)
  have he (y) (hy : y ∈ K) : cost (gap q) C y = H := by
    unfold H
    rw [cost_constant C y (hs y hy) (fun i => hs _ (hq i)),
        cost_constant C x (hs x hx) (fun i => hs _ (hq i))]
  rw [mul_comm,← le_div_iff₀ (by positivity : (0:ℝ) < d)]
  unfold rootGain
  apply (Real.rpow_inv_le_iff_of_pos (gain_pos d).le
    (div_nonneg hh (by positivity)) (by positivity : (0:ℝ) < d)).mpr
  rw [Real.rpow_natCast]
  refine best_allocation (G := fun σ : Perm (Idx d) => tailArr (permute (gap q) σ))
    hd (fun i j hij => gap_good hp hmass ((Fin.succ_injective _).ne hij))
    (fun σ => tailArr (permute C σ)) (fun σ i j => hC _ _) ?_
  intro σ A b ha
  refine (le_abs_self _).trans (ho σ A b H hh ?_)
  intro y hy
  have hn (i j : Idx d) (h : i ≠ j) : 0 ≤ pay (permute (gap q) σ)
      (permute C σ) (y ∘ σ) i j := hpay y hy _ _ (σ.injective.ne h)
  have hv := ha (fun j => y (σ j.succ)) (fun i j h => hn _ _ ((Fin.succ_injective _).ne h))
  refine ⟨hv.1,?_⟩
  have hl := relabel_cost (gap q) C y σ
  rw [cost_tail (permute (gap q) σ) (permute C σ) (fun i j => hC _ _),he y hy] at hl
  rw [hv.2,← hl]
  exact le_add_of_nonneg_left (Finset.sum_nonneg fun j _ => hn _ _ (Fin.succ_ne_zero j).symm)


/-- The geometric upper estimate on the sum of edge-support slacks.
This is the input corresponding to the mixed-volume comparison on p. 3. -/
def EdgeComparison (K : Set (Pt (d+1))) (H : ℝ) :=
  ∀ q : Arr (d+1), (∀ i, q i ∈ K) → (∀ i j, i ≠ j → 0 < gap q i j) →
    ∃ C : Arr (d+1), (∀ i j, C i j = C j i) ∧
      (∀ x ∈ K, ∀ i j, i ≠ j → 0 ≤ pay (gap q) C x i j) ∧
      (∀ x ∈ K, cost (gap q) C x ≤ H)

theorem normalized_bound (hd : 3 ≤ d) (hk : IsCompact K) (hc : Convex ℝ K)
    (hs : ∀ x ∈ K, ∑ i, x i = d) (ho : Optimal K)
    (hf : ∃ p : Arr (d+1), (∀ i, p i ∈ K) ∧ ∀ i j, i ≠ j → 0 < gap p i j)
    {H : ℝ} (he : EdgeComparison K H) :
    (d:ℝ) * rootGain d ≤ H := by
  obtain ⟨q,hq,hp,_,hl⟩ := edge_lower hd hk hc hs ho hf
  obtain ⟨C,hC,hpay,hub⟩ := he q hq hp
  exact (hl C hC hpay _ (hq 0)).trans (hub _ (hq 0))

theorem ratio_algebra {H : ℝ} (hd : 3 ≤ d) (hh : (d:ℝ)*rootGain d ≤ H) :
    (d:ℝ)^d / H ≤ explicitBound d := by
  have hr := zero_lt_one.trans (rootGain_gt hd)
  have hp : 0 < H := (mul_pos (by positivity) hr).trans_le hh
  have e : (d:ℝ)^d = (d:ℝ)^(d-1) * d := by
    exact (show (d:ℝ)^d = (d:ℝ)^((d-1)+1) by
      congr 1;omega).trans (pow_succ _ _)
  rw [e,explicitBound,div_le_div_iff₀ hp hr,mul_assoc]
  exact mul_le_mul_of_nonneg_left hh (by positivity)

end EnclosingTetrahedron.Uniform
