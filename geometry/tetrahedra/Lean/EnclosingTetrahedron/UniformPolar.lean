import EnclosingTetrahedron.UniformMoments
import EnclosingTetrahedron.SimplexAffine

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# Enclosures from directions of width at most one

The volume on coordinate space is product Lebesgue measure. The Euclidean
ball used in the constants is defined by a sum of squares, independently
of the norm instance on the function type.
-/
open Simplex MeasureTheory

def widths {n : ℕ} (K : Set (Pt n)) : Set (Pt n) :=
  {y | ∀ x ∈ K, ∀ z ∈ K, ∑ i, y i * (x i - z i) ≤ 1}

section
variable {n : ℕ} {K : Set (Pt n)}

theorem compact_widths (hi : (interior K).Nonempty) : IsCompact (widths K) := by
  have hc : IsClosed (widths K) := by
    unfold widths
    simp only [Set.setOf_forall]
    exact isClosed_iInter fun x => isClosed_iInter fun _ =>
      isClosed_iInter fun z => isClosed_iInter fun _ => isClosed_le (by fun_prop) (by fun_prop)
  obtain ⟨x,hx⟩ := hi
  obtain ⟨r,hr,hs⟩ := Metric.mem_nhds_iff.mp (mem_interior_iff_mem_nhds.mp hx)
  let t := r/2
  have ht : 0 < t := by unfold t; linarith
  have hy (k : Fin n) : x + Pi.single k t ∈ K := by
    apply hs
    rw [Metric.mem_ball, dist_eq_norm, add_sub_cancel_left]
    have hb : ‖(Pi.single k t : Pt n)‖ ≤ t := by
      rw [pi_norm_le_iff_of_nonneg ht.le]
      intro i
      simp only [Pi.single_apply]
      split <;> simp [Real.norm_eq_abs,abs_of_pos ht,ht.le]
    exact hb.trans_lt (by unfold t; linarith)
  apply (isCompact_closedBall (0 : Pt n) (1/t)).of_isClosed_subset hc
  intro y h
  rw [Metric.mem_closedBall,dist_zero_right,pi_norm_le_iff_of_nonneg (by positivity)]
  intro k
  have h₁ := h _ (hy k) x (interior_subset hx)
  have h₂ := h x (interior_subset hx) _ (hy k)
  simp [Pi.single_apply,mul_ite] at h₁ h₂
  rw [Real.norm_eq_abs,le_div_iff₀ ht,← abs_of_pos ht,← abs_mul]
  exact abs_le.mpr ⟨by linarith,h₁⟩

lemma fit_widths (hk : IsCompact K) (hne : K.Nonempty)
    {X : Fin n → Pt n} (hX : ∀ i, X i ∈ widths K) :
    ∃ b, Fits K (Matrix.of X) b n := by
  let f := fun (i : Fin n) (x : Pt n) => ∑ j, X i j * x j
  choose m hm hmin using fun i => hk.exists_isMinOn hne
    (show Continuous (f i) by unfold f; fun_prop).continuousOn
  refine ⟨fun i => -f i (m i),fun x hx => ⟨fun i => ?_,?_⟩⟩
  · change 0 ≤ -f i (m i) + f i x
    rw [← sub_eq_neg_add]
    exact sub_nonneg.mpr (hmin i hx)
  · have he (i : Fin n) : -f i (m i) + f i x ≤ 1 := by
      rw [← sub_eq_neg_add]
      simpa only [mul_sub,sum_sub_distrib,f] using hX i x hx _ (hm i)
    simpa [f,Simplex.val] using sum_le_sum (s := univ) (fun i _ => he i)

theorem width_enclosure (hk : IsCompact K) (hne : K.Nonempty)
    {Y : Set (Pt n)} (hy : IsCompact Y) (hY : Y ⊆ widths K)
    (μ : Law n) [IsProbabilityMeasure μ] (hs : ∀ᵐ x ∂μ, x ∈ Y)
    (hint : ∀ j k, Integrable (fun x => x j * x k) μ) :
    minimum K * n.factorial * Real.sqrt (n.factorial * (moment μ).det) ≤ (n:ℝ)^n := by
  obtain ⟨X,hX,hdet⟩ := large_determinant hy μ hs hint
  obtain ⟨b,hb⟩ := fit_widths hk hne (fun i => hY (hX i))
  rcases (minimum_nonneg K).eq_or_lt with h|h
  · rw [← h,zero_mul,zero_mul]; positivity
  have ht := (minimum_bound h).scale _ b (by positivity) hb
  rw [← mul_div_assoc,mul_one,le_div_iff₀ (by positivity)] at ht
  apply le_trans _ ht
  rw [mul_comm (↑n.factorial : ℝ) (minimum K),mul_comm |(Matrix.of X).det|]
  exact mul_le_mul_of_nonneg_left ((Real.sqrt_le_sqrt hdet).trans_eq
    (Real.sqrt_sq_eq_abs _)) (by positivity)

def uniformLaw (Y : Set (Pt n)) : Law n := (volume Y)⁻¹ • volume.restrict Y

theorem polar_enclosure (hk : IsCompact K) (hi : (interior K).Nonempty)
    (hp : 0 < (volume (widths K)).toReal) :
    minimum K * n.factorial * Real.sqrt (n.factorial * (moment (uniformLaw (widths K))).det)
      ≤ (n:ℝ)^n := by
  obtain ⟨ha,hb⟩ := ENNReal.toReal_pos_iff.mp hp
  have hy := compact_widths hi
  haveI : IsProbabilityMeasure (uniformLaw (widths K)) := by
    rw [isProbabilityMeasure_iff,uniformLaw,Measure.smul_apply,Measure.restrict_apply_univ]
    exact ENNReal.inv_mul_cancel ha.ne' hb.ne
  apply width_enclosure hk (hi.mono interior_subset) hy (Set.Subset.refl _)
  · exact Measure.ae_smul_measure (ae_restrict_mem hy.measurableSet) _
  · intro j k
    apply (integrable_smul_measure (ENNReal.inv_ne_zero.mpr hb.ne)
      (ENNReal.inv_ne_top.mpr ha.ne')).mpr
    exact ContinuousOn.integrableOn_compact hy (by fun_prop)
end

variable {n : ℕ} {K : Set (Pt n)}

def kappa (n : ℕ) : ℝ :=
  (volume {x : Pt n | ∑ i, x i ^ 2 ≤ 1}).toReal

theorem kappa_pos (n : ℕ) : 0 < kappa n := by
  let Y := {x : Pt n | ∑ i, x i ^ 2 ≤ 1}
  have hy : IsCompact Y := by
    apply (isCompact_closedBall (0 : Pt n) 1).of_isClosed_subset
      (isClosed_le (by fun_prop) (by fun_prop))
    intro y h
    rw [Metric.mem_closedBall,dist_zero_right,pi_norm_le_iff_of_nonneg zero_le_one]
    intro i
    have ht := (single_le_sum (s := univ) (f := fun j => y j ^ 2)
      (fun _ _ => sq_nonneg _) (mem_univ i)).trans (show ∑ j, y j ^ 2 ≤ 1 from h)
    rw [Real.norm_eq_abs,abs_le]
    constructor <;> nlinarith
  have ho : IsOpen {x : Pt n | ∑ i, x i ^ 2 < 1} := isOpen_lt (by fun_prop) (by fun_prop)
  exact ENNReal.toReal_pos_iff.mpr
    ⟨(ho.measure_pos volume ⟨0,by simp⟩).trans_le (measure_mono
      (fun y h => (show ∑ i, y i ^ 2 < 1 from h).le)),hy.measure_lt_top⟩

def difference (K : Set (Pt n)) := {x | ∃ a ∈ K, ∃ b ∈ K, x = a - b}

def binom (n : ℕ) : ℝ := ((2*n).choose n : ℝ)

def polarBound (n : ℕ) (B : ℝ) :=
  (n:ℝ)^n * B * binom n * Real.sqrt (((n:ℝ)+2)^n) /
    (2^n * n.factorial * Real.sqrt n.factorial * kappa n)

def PolarProduct (K : Set (Pt n)) : Prop :=
  2^n * kappa n ^ 2 ≤ (volume (difference K)).toReal * (volume (widths K)).toReal * binom n

def BallMoment (Y : Set (Pt n)) : Prop :=
  (volume Y).toReal ≤ kappa n * Real.sqrt (((n:ℝ)+2)^n) *
    Real.sqrt (moment (uniformLaw Y)).det

/-- B is the difference body factor. The three geometric comparisons are
explicit arguments. The probability law, determinant and simplex are derived. -/
theorem polar_bound (hk : IsCompact K) (hi : (interior K).Nonempty)
    {B : ℝ} (hB : 0 < B)
    (hd : (volume (difference K)).toReal ≤ B * (volume K).toReal)
    (hp : PolarProduct K) (hm : BallMoment (widths K)) :
    ratio K ≤ polarBound n B := by
  have hb : 0 < binom n := by
    unfold binom
    exact_mod_cast Nat.choose_pos (show n ≤ 2*n by omega)
  have ha := kappa_pos n
  have hk' : 0 < (volume K).toReal := ENNReal.toReal_pos_iff.mpr
    ⟨(isOpen_interior.measure_pos volume hi).trans_le (measure_mono interior_subset),
      hk.measure_lt_top⟩
  unfold PolarProduct at hp
  have hy : 0 < (volume (widths K)).toReal := by
    by_contra! h
    rw [le_antisymm h ENNReal.toReal_nonneg,mul_zero,zero_mul] at hp
    exact (not_le.mpr (by positivity)) hp
  have e := polar_enclosure hk hi hy
  rw [Real.sqrt_mul (by positivity : (0:ℝ) ≤ n.factorial)] at e
  unfold BallMoment at hm
  have hn := minimum_nonneg K
  unfold ratio polarBound
  rw [div_le_div_iff₀ hk' (by positivity)]
  apply le_of_mul_le_mul_right _ ha
  calc
    _ = minimum K * n.factorial * Real.sqrt n.factorial * (2^n * kappa n ^ 2) := by ring
    _ ≤ minimum K * n.factorial * Real.sqrt n.factorial *
        (B * (volume K).toReal * (kappa n * Real.sqrt (((n:ℝ)+2)^n) *
          Real.sqrt (moment (uniformLaw (widths K))).det) * binom n) := by
      apply mul_le_mul_of_nonneg_left _ (by positivity)
      apply hp.trans
      gcongr
    _ = minimum K * n.factorial * (Real.sqrt n.factorial *
        Real.sqrt (moment (uniformLaw (widths K))).det) *
        (B * binom n * Real.sqrt (((n:ℝ)+2)^n) * (volume K).toReal * kappa n) := by ring
    _ ≤ (n:ℝ)^n * (B * binom n * Real.sqrt (((n:ℝ)+2)^n) *
        (volume K).toReal * kappa n) := mul_le_mul_of_nonneg_right e (by positivity)
    _ = _ := by ring

theorem general_polar_bound (hk : IsCompact K) (hi : (interior K).Nonempty)
    (hd : (volume (difference K)).toReal ≤ binom n * (volume K).toReal)
    (hp : PolarProduct K) (hm : BallMoment (widths K)) :
    ratio K ≤ polarBound n (binom n) :=
  polar_bound hk hi (by unfold binom; exact_mod_cast Nat.choose_pos (show n ≤ 2*n by omega))
    hd hp hm

open scoped Pointwise in
theorem volume_difference_symmetric (hc : Convex ℝ K)
    (sym : ∀ x ∈ K, -x ∈ K) :
    (volume (difference K)).toReal = 2^n * (volume K).toReal := by
  have e : difference K = (2:ℝ) • K := by
    ext y
    constructor
    · rintro ⟨a,ha,b,hb,rfl⟩
      refine ⟨_,hc ha (sym b hb) (show (0:ℝ) ≤ 1/2 by norm_num)
        (show (0:ℝ) ≤ 1/2 by norm_num) (by norm_num),?_⟩
      ext i
      simp
      ring
    · rintro ⟨a,ha,rfl⟩
      exact ⟨a,ha,-a,sym a ha,by change (2:ℝ) • a = _; rw [sub_neg_eq_add,two_smul ℝ]⟩
  rw [e,Measure.addHaar_smul,ENNReal.toReal_mul,ENNReal.toReal_ofReal (by positivity),
    abs_of_pos (by positivity)]
  simp [Pt]

theorem symmetric_polar_bound (hk : IsCompact K) (hi : (interior K).Nonempty)
    (hc : Convex ℝ K) (sym : ∀ x ∈ K, -x ∈ K)
    (hp : PolarProduct K) (hm : BallMoment (widths K)) :
    ratio K ≤ polarBound n (2^n) :=
  polar_bound hk hi (by positivity) (volume_difference_symmetric hc sym).le hp hm

end EnclosingTetrahedron.Uniform
