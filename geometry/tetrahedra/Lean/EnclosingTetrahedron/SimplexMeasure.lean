import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.LinearAlgebra.Determinant
import Mathlib.Tactic.FunProp
import EnclosingTetrahedron.SimplexProducts

/-!
# Lebesgue measure in simplex coordinates

Slice a prism or cone along its first coordinate. The cone formula applied
inductively gives the standard simplex measure, including dimension zero.
-/
open MeasureTheory Set Matrix Finset
open scoped Pointwise ENNReal
noncomputable section
namespace EnclosingTetrahedron.Simplex

variable {n : ℕ} {K : Set (Vec n)}

def standard (n : ℕ) : Set (Vec n) := {x | (∀ i, 0 ≤ x i) ∧ ∑ i, x i ≤ 1}

lemma standard_compact (n : ℕ) : IsCompact (standard n) := by
  have h₀ : IsClosed {x : Vec n | ∀ i, 0 ≤ x i} := by
    rw [Set.ofPred_forall]
    exact isClosed_iInter (fun i => isClosed_le continuous_const (continuous_apply i))
  have h₁ : IsClosed {x : Vec n | ∑ i, x i ≤ 1} :=
    isClosed_le (by fun_prop) continuous_const
  have h : IsClosed (standard n) := h₀.inter h₁
  apply (isCompact_Icc (a := (0 : Vec n)) (b := 1)).of_isClosed_subset h
  intro x hx
  exact ⟨hx.1, fun i => (single_le_sum (f := x) (fun j _ => hx.1 j)
    (mem_univ i)).trans hx.2⟩

lemma join_inj {t u : ℝ} {x y : Vec n} (h : join t x = join u y) : t = u ∧ x = y := by
  constructor
  · simpa [join] using congrFun h 0
  · ext i; simpa [join] using congrFun h i.succ

def sweep (f : ℝ → ℝ) (K : Set (Vec n)) : Set (Vec (n+1)) :=
  {y | ∃ t ∈ Icc (0:ℝ) 1, ∃ x ∈ K, y = join t (f t • x)}

lemma volume_sweep (hk : IsCompact K) (f : ℝ → ℝ) (hc : Continuous f)
    (hp : ∀ t ∈ Icc (0:ℝ) 1, 0 ≤ f t) :
    volume (sweep f K) = ENNReal.ofReal (∫ t in (0:ℝ)..1, f t ^ n) * volume K := by
  let F : ℝ × Vec n → Vec (n+1) := fun z => join z.1 (f z.1 • z.2)
  have hF : Continuous F := by
    refine continuous_pi fun i => ?_
    cases i using Fin.cases <;> simp [F, join] <;> fun_prop
  have he : sweep f K = F '' (Icc (0:ℝ) 1 ×ˢ K) := by
    ext y
    constructor
    · rintro ⟨t, ht, x, hx, rfl⟩; exact ⟨(t,x), ⟨ht,hx⟩, rfl⟩
    · rintro ⟨⟨t,x⟩, ⟨ht,hx⟩, rfl⟩; exact ⟨t,ht,x,hx,rfl⟩
  have hm : MeasurableSet (sweep f K) := by
    rw [he]; exact ((isCompact_Icc.prod hk).image hF).measurableSet
  have hmp := (volume_preserving_piFinSuccAbove (n := n) (fun _ => ℝ) 0).symm
  rw [← hmp.measure_preimage hm.nullMeasurableSet]
  change (volume.prod volume) _ = _
  rw [Measure.prod_apply (hm.preimage hmp.measurable)]
  have slice (t : ℝ) :
      volume {x : Vec n | join t x ∈ sweep f K} =
      (Icc (0:ℝ) 1).indicator (fun t => ENNReal.ofReal (f t ^ n) * volume K) t := by
    by_cases ht : t ∈ Icc (0:ℝ) 1
    · have eq : {x : Vec n | join t x ∈ sweep f K} = f t • K := by
        ext x
        constructor
        · rintro ⟨u, _, y, hy, hu⟩
          obtain ⟨rfl, rfl⟩ := join_inj hu
          exact ⟨y, hy, rfl⟩
        · rintro ⟨y, hy, rfl⟩
          exact ⟨t, ht, y, hy, rfl⟩
      rw [eq, indicator_of_mem ht, Measure.addHaar_smul_of_nonneg volume (hp t ht)]
      simp [Vec]
    · have eq : {x : Vec n | join t x ∈ sweep f K} = ∅ := by
        apply Set.eq_empty_of_forall_notMem
        rintro x ⟨u,hu,y,_,h⟩
        exact ht ((join_inj h).1.symm ▸ hu)
      rw [eq, measure_empty, indicator_of_notMem ht]
  have aux : ⇑(MeasurableEquiv.piFinSuccAbove (n := n) (fun _ => ℝ) 0).symm =
      (fun z : ℝ × Vec n => join z.1 z.2) := by
    funext z
    simp [MeasurableEquiv.piFinSuccAbove_symm_apply, Fin.insertNthEquiv, join]
  simp only [aux]
  change (∫⁻ t : ℝ, volume {x : Vec n | join t x ∈ sweep f K}) = _
  simp_rw [slice]
  rw [lintegral_indicator measurableSet_Icc, lintegral_mul_const _ (by fun_prop),
    ← ofReal_integral_eq_lintegral_ofReal (show Continuous (fun t => f t ^ n) from hc.pow n).continuousOn.integrableOn_Icc
      (ae_restrict_of_forall_mem measurableSet_Icc (fun t ht => pow_nonneg (hp t ht) n)),
    integral_Icc_eq_integral_Ioc, ← intervalIntegral.integral_of_le zero_le_one]

lemma volume_prism (hk : IsCompact K) : volume (prism K) = volume K := by
  have he : prism K = sweep (fun _ => 1) K := by simp [prism, sweep]
  rw [he, volume_sweep hk _ continuous_const (by intros; norm_num)]
  simp

lemma volume_cone (hk : IsCompact K) :
    volume (cone K) = ENNReal.ofReal (1 / (n+1:ℝ)) * volume K := by
  have h := volume_sweep hk (fun t => 1-t) (by fun_prop) (fun _ ht => sub_nonneg.mpr ht.2)
  change volume (cone K) = ENNReal.ofReal (∫ t in (0:ℝ)..1, (1-t)^n) * volume K at h
  rw [intervalIntegral.integral_comp_sub_left (fun t : ℝ => t^n), integral_pow] at h
  simpa using h

lemma standard_succ (n : ℕ) : standard (n+1) = cone (standard n) := by
  ext y
  constructor
  · rintro ⟨hp,hs⟩
    rw [Fin.sum_univ_succ] at hs
    have hy := sum_nonneg (s := Finset.univ) (fun i : Fin n => fun _ => hp i.succ)
    have ht : y 0 ≤ 1 := by linarith
    refine ⟨y 0, ⟨hp 0, ht⟩, (1-y 0)⁻¹ • Fin.tail y, ?_, ?_⟩
    · constructor
      · intro j
        exact mul_nonneg (inv_nonneg.mpr (sub_nonneg.mpr ht)) (hp j.succ)
      · simp only [Pi.smul_apply, smul_eq_mul, ← mul_sum, Fin.tail]
        rcases ht.eq_or_lt with e|e
        · rw [e, sub_self, _root_.inv_zero, zero_mul]; norm_num
        · rw [inv_mul_le_iff₀ (by linarith : 0 < 1-y 0), mul_one]; linarith
    · have he : (1-y 0) • ((1-y 0)⁻¹ • Fin.tail y) = Fin.tail y := by
        rcases ht.eq_or_lt with e|e
        · ext i
          have hu := single_le_sum (f := fun j : Fin n => y j.succ)
            (fun j _ => hp j.succ) (Finset.mem_univ i)
          simp [e, Fin.tail]; linarith [hp i.succ]
        · exact smul_inv_smul₀ (by linarith : 1-y 0 ≠ 0) _
      rw [he]
      exact (Fin.cons_self_tail y).symm
  · rintro ⟨t,ht,x,hx,rfl⟩
    constructor
    · intro i
      cases i using Fin.cases with
      | zero => simpa [join] using ht.1
      | succ i => simpa [join] using mul_nonneg (sub_nonneg.mpr ht.2) (hx.1 i)
    · rw [Fin.sum_univ_succ]
      simp only [join, Fin.cons_zero, Fin.cons_succ, Pi.smul_apply, smul_eq_mul, ← mul_sum]
      linarith [mul_le_mul_of_nonneg_left hx.2 (sub_nonneg.mpr ht.2)]

theorem volume_standard (n : ℕ) :
    volume (standard n) = ENNReal.ofReal (1 / (n.factorial:ℝ)) := by
  induction n with
  | zero =>
    have he : standard 0 = Set.Icc (0 : Vec 0) 1 := by
      ext x
      simp [standard, Set.mem_Icc]
    rw [he, Real.volume_Icc_pi]; simp
  | succ n ih =>
    rw [standard_succ, volume_cone (standard_compact _), ih, ← ENNReal.ofReal_mul (by positivity),
      Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one, div_mul_div_comm, one_mul]

/-- The preimage of the unit simplex by the affine map with rows A and offsets b. -/
def region (A : Mat n n) (b : Vec n) : Set (Vec n) :=
  {x | val A b x ∈ standard n}

theorem volume_region (A : Mat n n) (b : Vec n) (hd : 0 < |A.det|) :
    (volume (region A b)).toReal = 1 / ((n.factorial:ℝ) * |A.det|) := by
  have he : region A b = (Matrix.toLin' A) ⁻¹' ((fun x => x + b) ⁻¹' standard n) := by
    have eq (x : Vec n) : val A b x = Matrix.toLin' A x + b := by
      ext i
      simp [val, Matrix.mulVec, dotProduct, add_comm]
    ext x; simp only [region, mem_ofPred_eq, eq, Set.mem_preimage]
  have hn : LinearMap.det (Matrix.toLin' A) ≠ 0 := by
    rw [LinearMap.det_toLin']; exact abs_pos.mp hd
  rw [he, Measure.addHaar_preimage_linearMap volume hn, measure_preimage_add_right,
    LinearMap.det_toLin', volume_standard, ENNReal.toReal_mul,
    ENNReal.toReal_ofReal (abs_nonneg _), ENNReal.toReal_ofReal (by positivity), abs_inv]
  ring

end EnclosingTetrahedron.Simplex
