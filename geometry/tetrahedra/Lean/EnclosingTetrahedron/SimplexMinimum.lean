import Mathlib.Analysis.Normed.Group.Real
import Mathlib.Analysis.Normed.Group.Constructions
import EnclosingTetrahedron.SimplexProducts

/-!
# The simplex volume infimum

We use the determinant volume of an affine preimage of the coordinate
simplex. No extremizer or smoothness of the body is required.
-/
open Finset Matrix Set
noncomputable section
namespace EnclosingTetrahedron.Simplex

variable {n : ℕ} {K : Set (Vec n)} {D : ℝ}

def costs (K : Set (Vec n)) : Set ℝ :=
  {v | ∃ (A : Mat n n) (b : Vec n), Fits K A b 1 ∧
    0 < |A.det| ∧ v = 1 / ((n.factorial : ℝ) * |A.det|)}

def minimum (K : Set (Vec n)) : ℝ := sInf (costs K)

lemma minimum_nonneg (K : Set (Vec n)) : 0 ≤ minimum K := by
  unfold minimum
  apply Real.sInf_nonneg
  rintro _ ⟨A, _, _, hd, rfl⟩
  positivity

lemma minimum_le {A : Mat n n} {b : Vec n} (hf : Fits K A b 1) (hd : 0 < |A.det|) :
    minimum K ≤ 1 / ((n.factorial : ℝ) * |A.det|) := by
  have bb : BddBelow (costs K) := by
    refine ⟨0, ?_⟩
    rintro _ ⟨M, _, _, hp, rfl⟩
    positivity
  exact csInf_le bb ⟨A,b,hf,hd,rfl⟩

lemma Bound.lower (h : Bound K D) (hk : (costs K).Nonempty) :
    1 / ((n.factorial : ℝ) * D) ≤ minimum K := by
  apply le_csInf hk
  rintro _ ⟨A,b,hf,hd,rfl⟩
  exact one_div_le_one_div_of_le (by positivity)
    (mul_le_mul_of_nonneg_left (h A b hf) (by positivity))

lemma minimum_bound (hk : 0 < minimum K) :
    Bound K (1 / ((n.factorial : ℝ) * minimum K)) := by
  intro A b hf
  rcases (abs_nonneg A.det).eq_or_lt with h|h
  · rw [← h]; positivity
  have ha := minimum_le hf h
  rw [le_div_iff₀ (by positivity)] at ha ⊢
  linarith

/-- A transfer principle for the two matching determinant inequalities. -/
theorem transfer {J : Set (Vec (n+1))} {c : ℝ} (hc : 0 < c)
    (hk : (costs K).Nonempty)
    (forward : ∀ D, 0 ≤ D → Bound K D → Bound J (c*D))
    (back : ∀ (A : Mat n n) (b : Vec n), Fits K A b 1 →
      ∃ (M : Mat (n+1) (n+1)) (b' : Vec (n+1)), Fits J M b' 1 ∧ |M.det| = c * |A.det|) :
    minimum J = minimum K / ((n+1:ℝ) * c) := by
  have hc' : 0 < (n+1:ℝ)*c := by positivity
  have hj : (costs J).Nonempty := by
    obtain ⟨_,A,b,hf,hp,_⟩ := hk
    obtain ⟨M,b',hM,he⟩ := back A b hf
    exact ⟨_,M,b',hM,by rw [he]; exact mul_pos hc hp,rfl⟩
  apply le_antisymm
  · rw [le_div_iff₀ hc']
    apply le_csInf hk
    rintro _ ⟨A,b,hf,hd,rfl⟩
    obtain ⟨M,b',hM,he⟩ := back A b hf
    have h := minimum_le hM (show 0 < |M.det| by rw [he]; positivity)
    rw [he, Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one] at h
    rw [le_div_iff₀ (by positivity)] at h ⊢
    linarith
  · rcases (minimum_nonneg K).eq_or_lt with h|h
    · rw [← h, zero_div]; exact minimum_nonneg J
    have hf := forward _ (by positivity : 0 ≤ 1 / ((n.factorial : ℝ) * minimum K))
      (minimum_bound h)
    refine le_trans (le_of_eq ?_) (hf.lower hj)
    rw [Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one]
    field_simp

theorem minimum_cone (hk : (costs K).Nonempty) (h0 : K.Nonempty) :
    minimum (cone K) = minimum K / (n+1:ℝ) := by
  simpa only [mul_one] using transfer (J := cone K) (c := 1) zero_lt_one hk
    (fun _ hD h => by rw [one_mul]; exact h.cone hD h0)
    (fun _ _ hf => by simpa only [one_mul] using lift_cone hf)

theorem minimum_prism (hn : 0 < n) (hk : (costs K).Nonempty) (hne : K.Nonempty) :
    minimum (prism K) = (((n:ℝ)+1) / n)^n * minimum K := by
  rw [transfer (gain_pos hn) hk (fun _ hD h => h.prism hD hne hn)
    (fun _ _ hf => lift_prism hn hf)]
  have eq : (n+1:ℝ) * (1-rate n) = 1 := by unfold rate; field_simp; ring
  rw [gain, ← mul_assoc, eq, one_mul, div_eq_inv_mul, ← inv_pow, rate, inv_div]

lemma enclosable (hk : IsCompact K) : (costs K).Nonempty := by
  obtain ⟨r, hr⟩ := hk.isBounded.subset_closedBall 0
  let R := |r|+1
  have hR : 0 < R := by unfold R; positivity
  let t : ℝ := (2 * R * (n+1:ℝ))⁻¹
  have ht : 0 < t := by unfold t; positivity
  let A : Mat n n := t • (1 : Mat n n)
  let b : Vec n := fun _ => t * R
  have hd : 0 < |A.det| := by
    simp only [A, det_smul, det_one, mul_one, Fintype.card_fin]
    positivity
  refine ⟨_, A, b, ?_, hd, rfl⟩
  intro x hx
  have hnorm : ‖x‖ ≤ r := by simpa [Metric.mem_closedBall] using hr hx
  have bounds (i : Fin n) : -R ≤ x i ∧ x i ≤ R := by
    have h : |x i| ≤ ‖x‖ := norm_le_pi_norm x i
    exact abs_le.mp (h.trans (hnorm.trans ((le_abs_self r).trans (by unfold R; linarith))))
  have eq (i : Fin n) : val A b x i = t * (R + x i) := by
    simp [val, A, b, Matrix.one_apply, ite_mul, mul_ite, mul_add]
  constructor
  · intro i
    rw [eq]
    exact mul_nonneg ht.le (by linarith [(bounds i).1])
  · calc
      _ ≤ ∑ _ : Fin n, t * (2*R) := by
        apply sum_le_sum
        intro i _
        rw [eq]
        exact mul_le_mul_of_nonneg_left (by linarith [(bounds i).2]) ht.le
      _ ≤ 1 := by
        rw [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
        unfold t
        field_simp
        linarith

def cube (n : ℕ) : Set (Vec n) := Icc 0 1

lemma cube_prism (n : ℕ) : cube (n+1) = prism (cube n) := by
  ext y
  constructor
  · intro h
    exact ⟨y 0, ⟨h.1 0,h.2 0⟩, Fin.tail y,
      ⟨fun i => h.1 i.succ, fun i => h.2 i.succ⟩, (Fin.cons_self_tail y).symm⟩
  · rintro ⟨t,ht,x,hx,rfl⟩
    constructor
    · intro i
      cases i using Fin.cases with
      | zero => simpa [join] using ht.1
      | succ i => simpa [join] using hx.1 i
    · intro i
      cases i using Fin.cases with
      | zero => simpa [join] using ht.2
      | succ i => simpa [join] using hx.2 i

lemma cube_one : minimum (cube 1) = 1 := by
  have hf : Fits (cube 1) (1 : Mat 1 1) 0 1 := by
    intro x hx
    simpa [val, Fin.sum_univ_one, Fin.forall_fin_one] using
      (show 0 ≤ x 0 ∧ x 0 ≤ 1 from ⟨hx.1 0,hx.2 0⟩)
  have hb : Bound (cube 1) 1 := by
    intro A b h
    have h₀ := h 0 ⟨le_rfl, zero_le_one⟩
    have h₁ := h 1 ⟨zero_le_one, le_rfl⟩
    simp [val, Fin.forall_fin_one] at h₀ h₁
    rw [det_fin_one, abs_le]
    constructor <;> linarith
  apply le_antisymm
  · simpa using minimum_le hf (by simp)
  · simpa using hb.lower (enclosable isCompact_Icc)

/-- The unit cube in every positive dimension, by repeated extrusion. -/
theorem minimum_cube (hn : 0 < n) :
    minimum (cube n) = (n:ℝ)^n / n.factorial := by
  induction n, hn using Nat.le_induction with
  | base => simpa using cube_one
  | succ n hn ih =>
    rw [cube_prism, minimum_prism (K := cube n) hn (enclosable isCompact_Icc)
      ⟨0, le_rfl, zero_le_one⟩, ih, Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one,
      div_pow, pow_succ]
    have h : 0 < (n:ℝ) := by exact_mod_cast hn
    field_simp

theorem minimum_cube_four : minimum (cube 4) = 32 / 3 := by
  rw [minimum_cube (by decide)]
  norm_num [Nat.factorial]

end EnclosingTetrahedron.Simplex
