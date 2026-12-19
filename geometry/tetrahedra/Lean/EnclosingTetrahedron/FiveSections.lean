import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FunProp

/-!
# Exact optimum of the five-section relaxation at equal opposite volumes

T60 §5. This is a theorem about the finite inequalities, independent of the
geometric reduction. Two supporting lines replace derivatives and Jensen's
inequality. The diagonal entries are zero and ordered pairs are counted twice.
-/
open Finset
noncomputable section
namespace EnclosingTetrahedron.FiveSections

abbrev I := Fin 5

structure Data where
  s : I → ℝ
  τ : I → ℝ
  u : I → ℝ
  z : I → I → ℝ
  C : I → I → ℝ
  box : ∀ i, s i ∈ Set.Icc (0:ℝ) 1
  pos : ∀ i, 0 < u i
  root : ∀ i, τ i * (u i)^3 = 1
  total : ∑ i, (s i + τ i) = 8
  diag : ∀ i, z i i = 0
  diagC : ∀ i, C i i = 0
  rangeZ : ∀ i j, z i j ∈ Set.Icc (0:ℝ) (1 - s i)
  row : ∀ i, 3 * u i - 3 * s i ≤ ∑ j, z i j
  single : ∀ i j, z i j ≤ C i j
  quad : ∀ i j, s j * z i j + s i * z j i + z i j * z j i ≤ C i j
  symm : ∀ i j, C i j = C j i

def Data.cost (d : Data) : ℝ := 6 + (∑ i, ∑ j, d.C i j) / 2

def Root (r : ℝ) : Prop :=
  r ∈ Set.Icc (786424096/10^9 : ℝ) (786424097/10^9) ∧
    (4-r)^3 * (8/5-r) = 27

theorem root_exists : ∃ r, Root r := by
  let f := fun r : ℝ => (4-r)^3 * (8/5-r)
  have h : Continuous f := by unfold f; fun_prop
  exact intermediate_value_Icc' (by norm_num : (786424096/10^9:ℝ) ≤ 786424097/10^9)
    h.continuousOn (show (27:ℝ) ∈ Set.Icc (f (786424097/10^9)) (f (786424096/10^9)) by
      constructor <;> norm_num [f])

lemma tangent {u t : ℝ} (hu : 0 < u) (he : t * u^3 = 1) (a : ℝ) :
    4*a - t*a^4 ≤ 3*u := by
  apply le_of_mul_le_mul_right _ (pow_pos hu 3)
  have hn := mul_nonneg (sq_nonneg (a-u)) (add_nonneg (sq_nonneg (a+u))
    (mul_nonneg (by norm_num : (0:ℝ) ≤ 2) (sq_nonneg u)))
  linarith only [hn, congrArg (fun x => x * a^4) he]

def Data.S (d : Data) : ℝ := ∑ i, d.s i
def Data.U (d : Data) : ℝ := ∑ i, 3 * d.u i
def Data.Z (d : Data) : ℝ := ∑ i, ∑ j, d.z i j

lemma Data.tangent_sum (d : Data) (a : ℝ) : 20*a - (8-d.S)*a^4 ≤ d.U := by
  have h := sum_le_sum (s := univ) (fun i _ => tangent (d.pos i) (d.root i) a)
  rw [sum_sub_distrib, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, ← sum_mul] at h
  have he := d.total
  rw [sum_add_distrib] at he
  unfold S U
  rw [show 8 - ∑ i, d.s i = ∑ i, d.τ i by linarith]
  norm_num at h
  linarith

lemma Data.rows (d : Data) : d.U - 3*d.S ≤ d.Z ∧ d.U + d.S ≤ 20 := by
  have h := sum_le_sum (s := univ) fun i _ => d.row i
  rw [sum_sub_distrib, ← mul_sum] at h
  have cap (i : I) : 3*d.u i + d.s i ≤ 4 := by
    have bound (j : I) : d.z i j ≤ 1 - d.s i - if j = i then 1 - d.s i else 0 := by
      split
      · subst j; rw [d.diag, sub_self]
      · simpa using (d.rangeZ i j).2
    have he := (d.row i).trans (sum_le_sum fun j _ => bound j)
    simp [sum_sub_distrib, I] at he
    linarith
  have hh := sum_le_sum (s := univ) (fun i _ => cap i)
  rw [sum_add_distrib, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul] at hh
  unfold U Z S
  constructor
  · simpa only [mul_sum] using h
  · norm_num [I] at hh; exact hh

lemma Data.half (d : Data) : 6 + d.Z/2 ≤ d.cost := by
  have h := sum_le_sum (s := univ) fun i _ =>
    sum_le_sum (s := univ) fun j _ => d.single i j
  unfold Z cost
  linarith

lemma Data.full (d : Data) : 6 + d.Z - 2/5 * (5-d.S)^2 ≤ d.cost := by
  let w := fun i => 1 - d.s i
  have e : ∑ i, w i = 5 - d.S := by simp [w, sum_sub_distrib, S]
  have point (i j : I) :
      d.z i j + d.z j i - d.C i j ≤ w i * w j - if j = i then (w i)^2 else 0 := by
    split
    · subst j; rw [d.diag, d.diagC]; exact le_of_eq (by ring)
    · have h := mul_nonneg (sub_nonneg.mpr (d.rangeZ i j).2)
        (sub_nonneg.mpr (d.rangeZ j i).2)
      unfold w
      linarith only [d.quad i j, h]
  have h := sum_le_sum (s := univ) fun i _ =>
    sum_le_sum (s := univ) fun j _ => point i j
  simp only [sum_sub_distrib, sum_add_distrib, sum_ite_eq', mem_univ, ite_true,
    ← mul_sum, ← sum_mul, e] at h
  rw [sum_comm (f := fun i j => d.z j i)] at h
  have sq := sum_nonneg (s := univ) fun i _ => sq_nonneg (5*w i - (5-d.S))
  simp only [sub_sq, mul_pow, sum_add_distrib, sum_sub_distrib, ← sum_mul,
    ← mul_sum, e, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul] at sq
  norm_num [I] at sq
  unfold cost Z
  linarith only [sq, h]

/-- At the root the tangent line meets the row capacity exactly. -/
lemma root_line {r : ℝ} (hr : Root r) (d : Data) :
    20 - 5*r + ((4-r)/3)^4 * (d.S-5*r) ≤ d.U := by
  have he : 20*((4-r)/3) - (8-5*r)*((4-r)/3)^4 = 20 - 5*r := by
    linear_combination (5*(r-4)/81) * hr.2
  linarith only [he, d.tangent_sum ((4-r)/3)]

theorem lower {r : ℝ} (hr : Root r) (d : Data) :
    16 - 10*r^2 ≤ d.cost := by
  have hl : 78/100 ≤ r := by linarith [hr.1.1]
  have hu : r ≤ 79/100 := by linarith [hr.1.2]
  have ten : 16 - 10*r^2 ≤ 10 := by nlinarith
  obtain ⟨hz, hcap⟩ := d.rows
  have ht := d.tangent_sum 1
  by_cases h : d.S ≤ 2
  · exact ten.trans (by linarith [d.half])
  by_cases k : d.S ≤ 3
  · have hpos := mul_nonneg (sub_nonneg.mpr (le_of_not_ge h)) (sub_nonneg.mpr k)
    exact ten.trans (by linarith [d.full])
  have line := root_line hr d
  have hS : d.S ≤ 5*r := by
    by_contra! hbad
    have hmul := mul_nonneg (by positivity : 0 ≤ ((4-r)/3)^4) (sub_nonneg.mpr hbad.le)
    linarith
  have hpow : ((4-r)/3)^4 ≤ (11/10:ℝ)^4 :=
    pow_le_pow_left₀ (by linarith) (by linarith) _
  have hfin := mul_nonneg (sub_nonneg.mpr hS)
    (show 0 ≤ -1 - ((4-r)/3)^4 + 2/5*(d.S+5*r) by linarith)
  linarith only [d.full, hz, line, hfin]

/-- The upper bracket is proved by rational arithmetic, without an external verifier. -/
theorem ratio_bound (d : Data) {H : ℝ} (hh : d.cost ≤ H) :
    256 / H < 2608154 / 100000 := by
  obtain ⟨r,hr⟩ := root_exists
  have hsq : r^2 ≤ (786424097/10^9:ℝ)^2 :=
    pow_le_pow_left₀ (by linarith [hr.1.1]) hr.1.2 _
  have h := (lower hr d).trans hh
  rw [div_lt_iff₀ (by linarith : 0 < H)]
  linarith

private lemma off_sum (i : I) (t : ℝ) :
    (∑ j : I, if j = i then (0:ℝ) else t) = 4*t := by
  have h (j : I) : (if j = i then (0:ℝ) else t) = t - if j = i then t else 0 := by
    split <;> simp
  simp_rw [h, sum_sub_distrib]
  simp [I]; ring

def sharp {r : ℝ} (hr : Root r) : Data where
  s := fun _ => r
  τ := fun _ => 8/5-r
  u := fun _ => (4-r)/3
  z := fun i j => if j = i then 0 else 1-r
  C := fun i j => if j = i then 0 else 1-r^2
  box _ := ⟨by linarith [hr.1.1], by linarith [hr.1.2]⟩
  pos _ := by linarith [hr.1.2]
  root _ := by linarith only [hr.2]
  total := by simp [I]; ring
  diag _ := by simp
  diagC _ := by simp
  rangeZ i j := by
    have h : 0 ≤ 1-r := by linarith [hr.1.2]
    split <;> constructor <;> linarith
  row i := by rw [off_sum]; linarith
  single i j := by
    have h₁ : 0 ≤ r := by linarith [hr.1.1]
    have h₂ : r ≤ 1 := by linarith [hr.1.2]
    split <;> nlinarith
  quad i j := by
    by_cases he : j = i
    · subst j; simp
    · simp [he, Ne.symm he]; linarith
  symm i j := by simp [eq_comm]

theorem optimal {r : ℝ} (hr : Root r) :
    IsLeast (Set.range Data.cost) (16-10*r^2) := by
  constructor
  · refine ⟨sharp hr, ?_⟩
    simp only [Data.cost, sharp, off_sum]
    simp [I]; ring
  · rintro _ ⟨d,rfl⟩
    exact lower hr d

end EnclosingTetrahedron.FiveSections
