import EnclosingTetrahedron.HullAccounting

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# Removing ties and proving the finite hull inequality

Move the tested points toward the center and the chosen maxima toward
their respective facet centers by the same fraction. Every coordinate
maximum is now unique. All points remain in the original hull and the
tested cost is multiplied by the square of the contraction factor.
-/
namespace Hull
open Filter Topology
variable {d : ℕ} {K S : Set (V d)} {p q : Arr (d+1)} {r : Choices d}

def blend (t : ℝ) (u x : V d) := (1-t) • x + t • u

def avg (T : Finset (Idx d)) : V d := ∑ i ∈ T, ((T.card : ℝ)⁻¹) • centroid i

lemma avg_mem (hc : Convex ℝ K) (hm : ∀ i, centroid i ∈ K)
    (T : Finset (Idx d)) (ht : 0 < T.card) : avg T ∈ K := by
  apply hc.sum_mem (fun _ _ => by positivity) _ (fun i _ => hm i)
  rw [sum_const,nsmul_eq_mul,mul_inv_cancel₀ (by positivity)]

lemma avg_coord (T : Finset (Idx d)) (ht : 0 < T.card) (j : Idx d) :
    avg T j = 1 - if j ∈ T then (T.card : ℝ)⁻¹ else 0 := by
  have e (i : Idx d) : centroid i j = 1 - (if j = i then 1 else 0) := by
    unfold centroid;split <;> norm_num
  simp only [avg,Finset.sum_apply,Pi.smul_apply,smul_eq_mul,e,mul_sub,mul_one,mul_ite,
    mul_zero,sum_sub_distrib,sum_const,nsmul_eq_mul,mul_inv_cancel₀ (by positivity :
      (T.card : ℝ) ≠ 0)]
  simp

def center (d : ℕ) := avg (univ : Finset (Idx d))
def face (i : Idx d) := avg (univ.erase i)

lemma face_high (hd : 0 < d) (i : Idx d) : face i i = 1 := by
  have he : (univ.erase i).card = d := by simp
  rw [face,avg_coord _ (by omega)]
  simp

lemma face_low (hd : 0 < d) {i j : Idx d} (h : i ≠ j) : face j i < 1 := by
  have he : (univ.erase j).card = d := by simp
  rw [face,avg_coord _ (by omega),ite_eq_left (mem_erase.mpr ⟨h,mem_univ _⟩),he]
  exact sub_lt_self _ (by positivity)

lemma center_low (i : Idx d) : center d i < 1 := by
  rw [center,avg_coord _ (by simp),ite_eq_left (mem_univ i)]
  exact sub_lt_self _ (by simp;positivity)

def shrink (t : ℝ) (S : Set (V d)) (p : Arr (d+1)) :=
  blend t (center d) '' S ∪ Set.range (fun i => blend t (face i) (p i))

lemma peaks_shrink (hd : 0 < d) (D : Data K S) (hp : ∀ i, p i ∈ S)
    (hm : ∀ i x, x ∈ S → x i ≤ p i i) {t : ℝ} (ht : 0 < t) (ht' : t < 1) :
    Data K (shrink t S p) ∧ Peaks (shrink t S p) (fun i => blend t (face i) (p i)) := by
  have hb (x u) (hx : x ∈ S) (hu : u ∈ K) : blend t u x ∈ K :=
    D.conv (D.sub hx) hu (sub_nonneg.mpr ht'.le) ht.le (by ring)
  have hl (i : Idx d) (x u : V d) (hx : x ∈ S) (hu : u i < 1) :
      blend t u x i < blend t (face i) (p i) i := by
    simp only [blend,Pi.add_apply,Pi.smul_apply,smul_eq_mul,face_high hd]
    exact add_lt_add_of_le_of_lt
      (mul_le_mul_of_nonneg_left (hm _ _ hx) (sub_nonneg.mpr ht'.le))
      (mul_lt_mul_of_pos_left hu ht)
  refine ⟨⟨D.normal,D.conv,D.centers,?_,(D.finite.image _).union (Set.finite_range _)⟩,
    fun i => Or.inr ⟨i,rfl⟩,?_⟩
  · rintro x (⟨y,hy,rfl⟩|⟨i,rfl⟩)
    · exact hb _ _ hy (avg_mem D.conv D.centers univ (by simp))
    · exact hb _ _ (hp i) (avg_mem D.conv D.centers (univ.erase i) (by simpa))
  · rintro i x (⟨y,hy,rfl⟩|⟨j,rfl⟩) h
    · exact hl _ _ _ hy (center_low _)
    · exact hl _ _ _ (hp j) (face_low hd (show i ≠ j by rintro rfl;exact h rfl))


def moveQ (q : Arr (d+1)) (t : ℝ) : Arr (d+1) := fun i => blend t (center d) (q i)
def moveR (r : Choices d) (t : ℝ) : Choices d := fun i j => blend t (center d) (r i j)

lemma move_gap (q : Arr (d+1)) (t : ℝ) (i j : Idx d) :
    gap (moveQ q t) i j = (1-t)*gap q i j := by
  simp only [gap,baryP,moveQ,blend,Pi.add_apply,Pi.smul_apply,smul_eq_mul]
  ring

lemma move_sym (hs : ∀ i j, levels q r i j = levels q r j i)
    (t : ℝ) (i j : Idx d) :
    levels (moveQ q t) (moveR r t) i j = levels (moveQ q t) (moveR r t) j i := by
  have h := hs i j
  unfold levels level at h ⊢
  simp only [move_gap,moveR,blend,Pi.add_apply,Pi.smul_apply,smul_eq_mul]
  linear_combination (1-t)^2*h

lemma move_cost (q : Arr (d+1)) (r : Choices d) (t : ℝ) :
    witnessCost (moveQ q t) (moveR r t) = (1-t)^2*witnessCost q r := by
  have he (i j : Idx d) :
      pay (gap (moveQ q t)) (levels (moveQ q t) (moveR r t)) (moveQ q t 0) i j =
        (1-t)^2 * pay (gap q) (levels q r) (q 0) i j := by
    simp only [pay,levels,level,move_gap]
    simp only [moveR,moveQ,blend,Pi.add_apply,Pi.smul_apply,smul_eq_mul]
    ring
  simp only [witnessCost,cost,he,← mul_sum]
  ring

theorem comparison (hd : 0 < d) (D : Data K S) (hk : IsCompact K)
    (hq : ∀ i, q i ∈ S) (hg : ∀ i j, i ≠ j → 0 < gap q i j)
    (hr : ∀ i j, r i j ∈ S) (hs : ∀ i j, levels q r i j = levels q r j i) :
    witnessCost q r ≤ size (chart '' K) := by
  choose p hp hm using fun i : Idx d => D.finite.isCompact.exists_isMaxOn ⟨q 0,hq 0⟩
    (continuous_apply i).continuousOn
  have htend : Tendsto (fun t : ℝ => (1-t)^2*witnessCost q r) (𝓝[>] 0)
      (𝓝 (witnessCost q r)) := by
    have h : Continuous (fun t : ℝ => (1-t)^2*witnessCost q r) := by fun_prop
    simpa using (h.continuousWithinAt (x := 0) (s := Set.Ioi 0)).tendsto
  apply le_of_tendsto htend
  have hsmall : ∀ᶠ t in 𝓝[>] (0:ℝ), t < 1 :=
    (gt_mem_nhds (show (0:ℝ) < 1 by norm_num)).filter_mono nhdsWithin_le_nhds
  filter_upwards [self_mem_nhdsWithin,hsmall] with t ht ht'
  obtain ⟨D',hp'⟩ := peaks_shrink hd D hp (fun i _ hx => hm i hx) ht ht'
  rw [← move_cost]
  apply for_peaks hd D' hk hp' _ _ _ (move_sym hs t)
  · exact fun i => Or.inl ⟨q i,hq i,rfl⟩
  · intro i j hij
    rw [move_gap]
    exact mul_pos (sub_pos.mpr ht') (hg i j hij)
  · exact fun i j => Or.inl ⟨r i j,hr i j,rfl⟩

lemma normal_hull (hn : Normal S) : Normal (convexHull ℝ S) := by
  change convexHull ℝ S ⊆ {x : V d | ∑ i, x i = d}
  refine convexHull_min (fun x hx => hn x hx) ?_
  intro x hx y hy a b _ _ he
  change (∑ i, x i) = d at hx
  change (∑ i, y i) = d at hy
  simp only [Set.mem_ofPred_eq,Pi.add_apply,Pi.smul_apply,smul_eq_mul,sum_add_distrib,
    ← mul_sum,hx,hy,← add_mul,he,one_mul]

end Hull

open Simplex

/-- Finite hull inequality, including nonunique or lower-dimensional
projected support faces. No mixed-volume assumptions are needed. -/
theorem finite_hull {d : ℕ} (hd : 0 < d) (q : Arr (d+1)) (r : Choices d)
    (h : Admissible q r) : witnessCost q r ≤ hullSize q r := by
  have hs := finite_points q r
  have sub := subset_convexHull ℝ (points q r)
  have D : Hull.Data (convexHull ℝ (points q r)) (points q r) :=
    ⟨Hull.normal_hull h.total,convex_convexHull _ _,
      fun i => sub (Or.inl (Or.inl ⟨i,rfl⟩)),sub,hs⟩
  have hr (i j) : r i j ∈ points q r := Or.inr ⟨(i,j),rfl⟩
  have he (i j) : levels q r i j ≤ levels q r j i := by
    have hh := h.supports j i (r i j) (hr i j)
    exact (show levels q r i j = level q j i (r i j) from add_comm _ _).le.trans hh
  exact Hull.comparison hd D (hs.isCompact_convexHull ℝ)
    (fun i => Or.inl (Or.inr ⟨i,rfl⟩)) h.positive hr
    (fun i j => le_antisymm (he i j) (he j i))

/-- The unrestricted bound for every compact convex body with nonempty
interior, with strict improvement in every dimension at least three. -/
theorem unrestricted {d : ℕ} {K : Set (Vec d)} (hd : 3 ≤ d)
    (hk : IsCompact K) (hc : Convex ℝ K) (hi : (interior K).Nonempty) :
    ratio K ≤ explicitBound d ∧ ratio K < (d:ℝ)^(d-1) :=
  ratio_of_finite hd hk hc hi (finite_hull (by omega))


open MeasureTheory

/-- Vertex formulation. The enclosure attains the minimum, and the
strict comparison is between actual Lebesgue volumes. -/
theorem enclosing_simplex {n : ℕ} {K : Set (Vec n)} (hn : 3 ≤ n)
    (hk : IsCompact K) (hc : Convex ℝ K) (hi : (interior K).Nonempty) :
    ∃ v : Fin (n+1) → Vec n, AffineIndependent ℝ v ∧ K ⊆ convexHull ℝ (Set.range v) ∧
      (volume (convexHull ℝ (Set.range v))).toReal = minimum K ∧
      (volume (convexHull ℝ (Set.range v))).toReal ≤ explicitBound n * (volume K).toReal ∧
      (volume (convexHull ℝ (Set.range v))).toReal < (n:ℝ)^(n-1) * (volume K).toReal := by
  have hn' : 0 < n := by omega
  obtain ⟨F⟩ := exists_frame hn' hk hi
  let M := F.rows.submatrix (0 : Idx n).succAbove id
  let b := F.off ∘ (0 : Idx n).succAbove
  let A := (n:ℝ)⁻¹ • M
  let d := (n:ℝ)⁻¹ • b
  have hd : 0 < |M.det| := F.pos
  have e : |A.det| = |M.det| / (n:ℝ)^n := by
    unfold A
    rw [Matrix.det_smul,Fintype.card_fin,abs_mul,
      abs_of_pos (by positivity : (0:ℝ) < ((n:ℝ)⁻¹)^n),inv_pow,div_eq_mul_inv,mul_comm]
  have ha : 0 < |A.det| := by rw [e]; positivity
  have fit : Fits K A d 1 := by
    intro x hx
    have he (j : Fin n) : Simplex.val A d x j = (n:ℝ)⁻¹ * Simplex.val M b x j := by
      simp [Simplex.val,A,d,mul_add,mul_sum,mul_assoc]
    have h (j : Fin n) : Simplex.val M b x j = F.y x j.succ := rfl
    simp only [he,h,← mul_sum]
    refine ⟨fun j => mul_nonneg (by positivity) (F.nonneg x hx j.succ),?_⟩
    rw [inv_mul_le_iff₀ (by positivity : (0:ℝ) < n),mul_one]
    have hy := F.sum_y x
    rw [Fin.sum_univ_succ] at hy
    exact (le_add_of_nonneg_left (show 0 ≤ F.y x 0 from F.nonneg x hx _)).trans hy.le
  have best : Bound K |A.det| := by rw [e];exact F.best
  have hmin := le_antisymm (minimum_le fit ha) (best.lower (enclosable hk))
  let c := -(A⁻¹ *ᵥ d)
  let v : Fin (n+1) → Vec n := Fin.cons (α := fun _ => Vec n) c fun j => (A⁻¹).col j + c
  have he : edges v = A⁻¹ := by ext i j; simp [edges,v,Matrix.col]
  have hv : convexHull ℝ (Set.range v) = region A d := by
    rw [hull_eq,he,region_image A d (abs_pos.mp ha)]; rfl
  have vol : (volume (convexHull ℝ (Set.range v))).toReal = minimum K := by
    rw [hv,volume_region A d ha,hmin]
  have pos : 0 < (volume K).toReal := ENNReal.toReal_pos
    (ne_of_gt ((isOpen_interior.measure_pos volume hi).trans_le (measure_mono interior_subset)))
    hk.measure_lt_top.ne
  obtain ⟨h₁,h₂⟩ := unrestricted hn hk hc hi
  refine ⟨v,(independent v).mpr ?_,by rw [hv];exact fun x hx => fit x hx,vol,?_⟩
  · rw [he]; simp [Matrix.det_nonsing_inv,abs_pos.mp ha]
  · rw [vol]
    exact ⟨(div_le_iff₀ pos).mp h₁,(div_lt_iff₀ pos).mp h₂⟩

/-- Worst ratio over all convex bodies in dimension d. -/
def worstRatio (d : ℕ) : ℝ :=
  sSup {r | ∃ K : Set (Vec d), IsCompact K ∧ Convex ℝ K ∧
    (interior K).Nonempty ∧ r = ratio K}

/-- The same strict improvement holds for the supremum because the
intermediate upper bound depends only on the dimension. -/
theorem supremum_bound {d : ℕ} (hd : 3 ≤ d) :
    worstRatio d ≤ (d:ℝ)^(d-1) /
      (max ((d-1).factorial : ℝ) (((d:ℝ)-1)*(((d:ℝ)-2)/2)^(d-1))) ^ ((d:ℝ)⁻¹) ∧
    worstRatio d < (d:ℝ)^(d-1) := by
  have h : worstRatio d ≤ explicitBound d := by
    refine Real.sSup_le ?_ (div_nonneg (by positivity) (zero_le_one.trans (rootGain_gt hd).le))
    rintro _ ⟨K,hk,hc,hi,rfl⟩
    exact (unrestricted hd hk hc hi).1
  exact ⟨h,h.trans_lt (beats_classical hd)⟩

end EnclosingTetrahedron.Uniform
