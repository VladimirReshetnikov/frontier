import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.LinearCombination
import Mathlib.LinearAlgebra.Matrix.Gershgorin
import Mathlib.LinearAlgebra.Matrix.SchurComplement
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Topology.Instances.Matrix
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Ring

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# Permutation averaging for determinants with nonnegative coefficients

We use the sum of the logarithms of the directed gaps. A weighted monomial
is a constant times an exponential, so AM–GM needs no extraction of roots.
The closure rules below also handle products of sums without constructing
the fully distributed expression.
-/

variable {S : Type} [Fintype S]

/-- A sum of nonnegative multiples of exponentials of mean-nonnegative scores.
The second argument records the value with every exponent set to zero. -/
inductive Good : (S → ℝ) → ℝ → Prop
  | atom (a : ℝ) (z : S → ℝ) (ha : 0 ≤ a) (hz : 0 ≤ ∑ s, z s) :
      Good (fun s => a * Real.exp (z s)) a
  | add {f g : S → ℝ} {a b : ℝ} (hf : Good f a) (hg : Good g b) :
      Good (fun s => f s + g s) (a+b)

namespace Good
variable {x y : S → ℝ} {a b : ℝ}

theorem avg (h : Good x a) : (Fintype.card S : ℝ) * a ≤ ∑ s, x s := by
  induction h with
  | atom c z hc hz =>
    rw [← Finset.mul_sum, mul_comm _ c]
    apply mul_le_mul_of_nonneg_left _ hc
    have h := Finset.sum_le_sum (s := univ) (fun i _ => Real.add_one_le_exp (z i))
    rw [sum_add_distrib] at h
    simpa using (le_trans (le_add_of_nonneg_left hz) h)
  | add _ _ hf hg =>
    rw [mul_add, sum_add_distrib]
    exact add_le_add hf hg

theorem le [Nonempty S] (h : Good x a) (hb : ∀ i, x i ≤ b) : a ≤ b := by
  apply le_of_mul_le_mul_left _ (show (0:ℝ) < Fintype.card S by positivity)
  exact h.avg.trans (by simpa using Finset.sum_le_sum (s := univ) (fun i _ => hb i))

theorem const (ha : 0 ≤ a) : Good (fun _ : S => a) a := by
  simpa using atom a (fun _ : S => 0) ha (by simp)

theorem mul (hx : Good x a) (hy : Good y b) :
    Good (fun s => x s * y s) (a*b) := by
  induction hx with
  | add hf hg ih jh =>
    simp_rw [add_mul]
    exact ih.add jh
  | atom c z hc hz =>
    induction hy with
    | add hf hg ih jh =>
      simp_rw [mul_add]
      exact ih.add jh
    | atom k w hk hw =>
      have h := atom (c*k) (fun s => z s + w s) (mul_nonneg hc hk)
        (by rw [sum_add_distrib]; exact add_nonneg hz hw)
      simp only [Real.exp_add] at h
      convert h using 1
      ext; ring

theorem sum {α : Type} (t : Finset α) (f : α → S → ℝ) (v : α → ℝ)
    (h : ∀ i ∈ t, Good (f i) (v i)) :
    Good (fun s => ∑ i ∈ t, f i s) (∑ i ∈ t, v i) := by
  classical
  induction t using Finset.induction_on with
  | empty => simpa using (const (S := S) (le_refl (0:ℝ)))
  | @insert i t hi ih =>
    simp only [sum_insert hi]
    exact (h i (by simp)).add (ih fun j hj => h j (by simp [hj]))

theorem prod {α : Type} (t : Finset α) (f : α → S → ℝ) (v : α → ℝ)
    (h : ∀ i ∈ t, Good (f i) (v i)) :
    Good (fun s => ∏ i ∈ t, f i s) (∏ i ∈ t, v i) := by
  classical
  induction t using Finset.induction_on with
  | empty => simpa using (const (S := S) (show (0:ℝ) ≤ 1 by norm_num))
  | @insert i t hi ih =>
    simp only [prod_insert hi]
    exact (h i (by simp)).mul (ih fun j hj => h j (by simp [hj]))

end Good

variable {ι : Type} [Fintype ι] [DecidableEq ι]
abbrev Perm (ι : Type) := Equiv.Perm ι

def mass (G : ι → ι → ℝ) := ∑ i, ∑ j ∈ univ.erase i, Real.log (G i j)

omit [Fintype ι] in
private lemma pairs (i j k l : ι) (h : i ≠ j) (h' : k ≠ l) :
    ∃ σ : Perm ι, σ i = k ∧ σ j = l := by
  let τ := Equiv.swap i k
  have hk : τ i = k := Equiv.swap_apply_left _ _
  have hj : k ≠ τ j := hk ▸ τ.injective.ne h
  exact ⟨Equiv.swap (τ j) l * τ, by
    change Equiv.swap (τ j) l (τ i) = k
    rw [hk, Equiv.swap_apply_of_ne_of_ne hj h'], Equiv.swap_apply_left _ _⟩

theorem uniform_edge (G : ι → ι → ℝ) (i j : ι) (hne : i ≠ j) :
    (Fintype.card ι : ℝ) * ((Fintype.card ι - 1 : ℕ) : ℝ) *
      (∑ σ : Perm ι, Real.log (G (σ i) (σ j))) = Fintype.card (Perm ι) * mass G := by
  let f := fun (a b : ι) (σ : Perm ι) => Real.log (G (σ a) (σ b))
  have side (a b : ι) (h : b ≠ a) : ∑ σ, f a b σ = ∑ σ, f i j σ := by
    obtain ⟨τ,hk,hl⟩ := pairs i j a b hne h.symm
    simpa [f,Equiv.Perm.mul_apply,hk,hl] using
      Equiv.sum_comp (Equiv.mulRight τ) (f i j)
  have reindex (σ : Perm ι) : ∑ a, ∑ b ∈ univ.erase a, f a b σ = mass G := by
    unfold mass
    rw [← Equiv.sum_comp σ (fun a => ∑ b ∈ univ.erase a, Real.log (G a b))]
    refine sum_congr rfl fun a _ => ?_
    apply sum_bij' (fun b _ => σ b) (fun b _ => σ.symm b)
    · simp
    · simp [Equiv.symm_apply_eq]
    · simp
    · simp
    · intros; rfl
  have e : ∑ a, ∑ b ∈ univ.erase a, ∑ σ, f a b σ =
      ∑ σ : Perm ι, mass G := by
    rw [show (∑ σ : Perm ι, mass G) = ∑ σ : Perm ι, ∑ a, ∑ b ∈ univ.erase a, f a b σ from (sum_congr rfl (fun σ _ => reindex σ)).symm]
    rw [sum_comm (s := univ) (t := univ) (f := fun σ a => ∑ b ∈ univ.erase a, f a b σ)]
    exact sum_congr rfl fun a _ => sum_comm
  have ht (a : ι) : ∑ b ∈ univ.erase a, ∑ σ, f a b σ =
      ((Fintype.card ι - 1 : ℕ) : ℝ) * ∑ σ, f i j σ := by
    rw [sum_congr rfl (fun b hb => side a b (mem_erase.mp hb).1)]
    simp [card_erase_of_mem]
  simp_rw [ht] at e
  simpa [f,mul_assoc] using e

theorem gap_good {G : ι → ι → ℝ} (hp : ∀ i j, i ≠ j → 0 < G i j)
    (hm : 0 ≤ mass G) {i j : ι} (h : i ≠ j) :
    Good (fun σ : Perm ι => G (σ i) (σ j)) 1 := by
  have hc : 1 < Fintype.card ι := Fintype.one_lt_card_iff_nontrivial.mpr ⟨⟨i,j,h⟩⟩
  have ha : 0 < Fintype.card ι - 1 := Nat.sub_pos_of_lt hc
  have hb : 0 ≤ ∑ σ : Perm ι, Real.log (G (σ i) (σ j)) := by
    apply nonneg_of_mul_nonneg_right _ (show 0 < (Fintype.card ι : ℝ) *
      ((Fintype.card ι - 1 : ℕ) : ℝ) by positivity)
    rw [uniform_edge G i j h]
    exact mul_nonneg (by positivity) hm
  have e (σ : Perm ι) := Real.exp_log (hp _ _ (σ.injective.ne h))
  simpa only [one_mul,e] using Good.atom 1 _ zero_le_one hb

/-- Nonnegativity of every row selection. Scale the nondiagonal part
continuously from zero to its full value. Before the endpoint the diagonal
is strictly dominant. This covers both signs without enumerating cycles. -/
lemma selection_nonneg {f : ι → ι} {a : ι → ℝ} (ha : ∀ i, |a i| ≤ 1)
    (hf : ∀ i, f i = i → a i = 0) :
    0 ≤ (Matrix.of fun i j => (if i = j then (1:ℝ) else 0) +
      if f i = j then a i else 0).det := by
  let M := fun t : ℝ => Matrix.of fun i j => (if i = j then (1:ℝ) else 0) +
      if f i = j then t * a i else 0
  have h0 : M 0 = 1 := by ext; simp [M,Matrix.one_apply]
  have cont : Continuous fun t => (M t).det := by
    apply Continuous.matrix_det
    apply continuous_matrix
    intro i j
    by_cases h : f i = j <;> simp only [M, of_apply, h, ↓reduceIte] <;> fun_prop
  suffices h : 0 ≤ (M 1).det by simpa [M] using h
  by_contra! h
  have hx : 0 ∈ Set.Icc (-(M 0).det) (-(M 1).det) := ⟨by simp [h0], by linarith⟩
  obtain ⟨t,⟨ht,ht'⟩,he⟩ := intermediate_value_Icc zero_le_one cont.neg.continuousOn hx
  have lt : t < 1 := ht'.lt_of_ne (by rintro rfl; change -(M 1).det = 0 at he; linarith)
  apply det_ne_zero_of_sum_row_lt_diag (A := M t) _ (neg_eq_zero.mp he)
  intro k
  have diag : M t k k = 1 := by
    by_cases hk : f k = k
    · simp [M,hk,hf k hk]
    · simp [M,hk]
  rw [diag,norm_one]
  calc
    _ = ∑ j ∈ univ.erase k, if f k = j then ‖t * a k‖ else 0 := by
      refine sum_congr rfl fun j hj => ?_
      have hkj := (mem_erase.mp hj).1.symm
      by_cases hfj : f k = j <;> simp [M,hkj,hfj]
    _ ≤ ∑ j, if f k = j then ‖t * a k‖ else 0 :=
      sum_le_sum_of_subset_of_nonneg (erase_subset _ _) (by intros; positivity)
    _ ≤ t := by
      simp only [sum_ite_eq, mem_univ, ite_true, Real.norm_eq_abs, abs_mul, abs_of_nonneg ht]
      exact mul_le_of_le_one_right ht (ha _)
    _ < 1 := lt


/-- Expansion by rows with nonnegative unweighted determinants. -/
theorem row_average {J : Type} [Fintype J] (a : ι → J → ι → ℝ)
    (w : ι → J → S → ℝ) (v : ι → J → ℝ)
    (hw : ∀ i j, Good (w i j) (v i j))
    (ha : ∀ f : ι → J, 0 ≤ (Matrix.of fun i k => a i (f i) k).det) :
    Good (fun s => (Matrix.of fun i => ∑ j, w i j s • a i j).det)
      (Matrix.of fun i => ∑ j, v i j • a i j).det := by
  let L := (Matrix.detRowAlternating (n := ι) (R := ℝ)).toMultilinearMap
  have expand (u : ι → J → ℝ) :
      (Matrix.of fun i => ∑ j, u i j • a i j).det =
      ∑ f : ι → J, (∏ i, u i (f i)) * (Matrix.of fun i k => a i (f i) k).det := by
    change L (fun i => ∑ j, u i j • a i j) = _
    rw [L.map_sum (α := fun _ => J) (fun i j => u i j • a i j)]
    exact sum_congr rfl fun f _ => L.map_smul_univ (fun i => u i (f i)) (fun i => a i (f i))
  have eq (s : S) := expand (fun i j => w i j s)
  simp_rw [eq,expand v]
  exact Good.sum univ (fun f s => (∏ i, w i (f i) s) * (Matrix.of fun i k => a i (f i) k).det)
    _ (fun f _ => (Good.prod univ (fun i => w i (f i)) _ (fun i _ => hw i _)).mul
      (Good.const (ha f)))

def signless (G : ι → ι → ℝ) : Matrix ι ι ℝ :=
  Matrix.of fun i j => if i = j then ∑ k ∈ univ.erase i, G i k else G i j

lemma signless_rows (G : ι → ι → ℝ) :
    signless G = Matrix.of fun i => ∑ j, (if i = j then 0 else G i j) •
      (fun k => (if i = k then (1:ℝ) else 0) +
        if j = k then (if i = j then 0 else 1) else 0) := by
  ext i k
  rw [of_apply,Finset.sum_apply]
  simp only [Pi.smul_apply,smul_eq_mul,mul_add,mul_ite,mul_zero,mul_one,
    sum_add_distrib,sum_ite_eq',mem_univ,ite_true]
  by_cases h : i = k
  · subst k
    simp [signless]
    rw [← sum_erase_add _ (fun x => if i = x then 0 else G i x) (mem_univ i)]
    simp only [ite_true,add_zero,← sum_erase_eq_sub (mem_univ i)]
    exact sum_congr rfl fun j hj => (ite_eq_right (mem_erase.mp hj).1.symm).symm
  · simp [signless,h]

theorem signless_good (G : S → ι → ι → ℝ)
    (h : ∀ i j, i ≠ j → Good (fun s => G s i j) 1) :
    Good (fun s => (signless (G s)).det) (signless (fun _ _ : ι => 1)).det := by
  simp_rw [signless_rows]
  refine row_average (fun (i j k : ι) => (if i = k then (1:ℝ) else 0) +
      if j = k then (if i = j then 0 else 1) else 0)
    (fun i j s => if i = j then 0 else G s i j) (fun i j => if i = j then 0 else 1) ?_ ?_
  · intro i j
    by_cases hij : i = j
    · simp only [hij, ite_true]; exact Good.const le_rfl
    · simp only [hij, ite_false]; exact h _ _ hij
  · intro f
    exact selection_nonneg (f := f) (a := fun i => if i = f i then 0 else 1)
      (by intro i; split <;> norm_num) (by intro i hi; simp [hi])

def shared (d : ℕ) : ℝ := (d-1 : ℝ)*(((d:ℝ)-2)/2)^(d-1)

lemma signless_unit {d : ℕ} (hd : 3 ≤ d) :
    ((1/2:ℝ) • signless (fun _ _ : Fin d => 1)).det = shared d := by
  let c : ℝ := d-2
  have hc : 0 < c := by
    have : (3:ℝ) ≤ d := by exact_mod_cast hd
    unfold c
    linarith
  have eq : signless (fun _ _ : Fin d => 1) =
      c • ((1 : Matrix (Fin d) (Fin d) ℝ) + replicateCol Unit (fun _ => c⁻¹) *
        replicateRow Unit (fun _ => (1:ℝ))) := by
    ext i j
    have hp : 1 ≤ d := by omega
    simp [signless,card_erase_of_mem,Matrix.one_apply,Matrix.mul_apply,Nat.cast_sub hp]
    split
    · rw [mul_add,mul_one,mul_inv_cancel₀ hc.ne'];unfold c;ring
    · simp [hc.ne']
  rw [eq,det_smul,det_smul,det_one_add_replicateCol_mul_replicateRow]
  simp only [Fintype.card_fin,dotProduct,one_mul,sum_const,card_univ,nsmul_eq_mul]
  have h : d = d-1+1 := by omega
  unfold shared
  rw [show (1/2:ℝ)^d = (1/2:ℝ)^(d-1)*(1/2) by conv_lhs => rw [h,pow_succ],
    show c^d = c^(d-1)*c by conv_lhs => rw [h,pow_succ],div_pow ((d:ℝ)-2) 2]
  have ce : (d:ℝ)-2 = c := rfl
  rw [ce, div_pow (1:ℝ) 2 (d-1),one_pow]
  field_simp
  unfold c
  ring

variable {d : ℕ}
abbrev Idx (d : ℕ) := Fin (d+1)
abbrev Sq (d : ℕ) := Matrix (Idx d) (Idx d) ℝ

/-- Remove the constant vector in the domain and codomain. -/
def reduced (L : Sq d) : Matrix (Fin d) (Fin d) ℝ :=
  Matrix.of fun i j => L i.succ j.succ - L 0 j.succ

def rooted (L : Sq d) (r : Idx d) : Sq d :=
  L.updateRow r (fun j => if r = j then 1 else 0)

private lemma expand_first (L : Sq d) (z : Idx d → ℝ) :
    (L.updateCol 0 z).det = ∑ r : Idx d, (-1:ℝ)^r.val * z r *
      (L.submatrix r.succAbove Fin.succ).det := by
  rw [det_succ_column_zero]
  refine sum_congr rfl fun r _ => ?_
  have he : (L.updateCol 0 z).submatrix r.succAbove Fin.succ =
      L.submatrix r.succAbove Fin.succ := by
    ext; simp [submatrix_apply]
  rw [he];simp

lemma reduced_expand (L : Sq d) (hL : ∀ i, ∑ j, L i j = 0) :
    (reduced L).det = ∑ r, (rooted L r).det := by
  let D : Sq d := 1 + replicateCol Unit (fun i : Idx d => if i = 0 then (0:ℝ) else -1) *
    replicateRow Unit (fun i : Idx d => if i = 0 then (1:ℝ) else 0)
  have hd : D.det = 1 := by
    unfold D
    rw [det_one_add_replicateCol_mul_replicateRow]
    simp [dotProduct]
    apply sum_eq_zero;intro i _;split <;> simp_all only [neg_zero]
  let B := L.updateCol 0 (fun _ => 1)
  have mul (i j : Idx d) : (D * B) i j = B i j +
      if i = 0 then 0 else -B 0 j := by
    unfold D
    rw [add_mul,one_mul,Matrix.add_apply]
    congr 1
    by_cases h : i = 0 <;> simp [Matrix.mul_apply,h,ite_mul,mul_ite]
  have red : ((D * B).submatrix (0 : Idx d).succAbove Fin.succ) = reduced L := by
    ext; simp [submatrix_apply,mul,reduced,B,sub_eq_add_neg]
  have eq : (reduced L).det = B.det := by
    conv_rhs => rw [← one_mul B.det, ← hd, ← det_mul, det_succ_column_zero]
    rw [sum_eq_single (0 : Idx d)]
    · rw [red,mul];simp [B]
    · intro i _ hi; simp [mul,hi,B]
    · simp
  rw [eq,expand_first]
  refine sum_congr rfl fun r _ => ?_
  let T := rooted L r
  have hs (i : Idx d) : ∑ j, (1:ℝ) • T i j = if i = r then 1 else 0 := by
    by_cases h : i = r <;> simp [T,rooted,updateRow_apply,h,hL]
  have e := T.det_updateCol_sum 0 (fun _ => 1)
  simp_rw [hs,one_smul] at e
  rw [← e,expand_first,sum_eq_single r]
  · have h : T.submatrix r.succAbove Fin.succ = L.submatrix r.succAbove Fin.succ := by
      ext; simp [T,rooted,submatrix_apply,updateRow_apply,Fin.succAbove_ne]
    rw [h, ite_eq_left rfl]
  · intro i _ hi; simp [hi]
  · simp

def lap (W : ι → ι → ℝ) : Matrix ι ι ℝ :=
  Matrix.of fun i j => (if i = j then ∑ k, W i k else 0) - W i j

lemma lap_balanced (W : ι → ι → ℝ) (i : ι) : ∑ j, lap W i j = 0 := by
  simp [lap,sum_sub_distrib]

lemma lap_unit (d : ℕ) :
    (reduced (lap (fun _ _ : Idx d => 1))).det = ((d:ℝ)+1)^d := by
  have e : reduced (lap (fun _ _ : Idx d => 1)) =
      ((d:ℝ)+1) • (1 : Matrix (Fin d) (Fin d) ℝ) := by
    ext i j
    simp [reduced,lap,Matrix.one_apply,Ne.symm (Fin.succ_ne_zero j)]
  rw [e,det_smul,det_one,Fintype.card_fin,mul_one]

private def rootedRow (r i j k : ι) : ℝ :=
  (if i = k then (1:ℝ) else 0) +
  if j = k then (if i = r ∨ i = j then 0 else -1) else 0

private def weight (W : ι → ι → ℝ) (r i j : ι) : ℝ :=
  if i = r then (if i = j then 1 else 0) else if i = j then 0 else W i j

lemma rooted_rows (W : Idx d → Idx d → ℝ) (r : Idx d) :
    rooted (lap W) r = Matrix.of fun i => ∑ j, weight W r i j • rootedRow r i j := by
  ext i k
  rw [of_apply,Finset.sum_apply]
  by_cases h : i = r
  · simp [rooted,weight,rootedRow,h,Pi.smul_apply]
  simp only [rooted,updateRow_apply,h,ite_false,weight,rootedRow,Pi.smul_apply,
    smul_eq_mul,mul_add,mul_ite,mul_zero,mul_one,sum_add_distrib,sum_ite_eq',mem_univ,ite_true]
  by_cases he : i = k
  · subst k
    have eq : ∑ j, (if i = j then 0 else W i j) = ∑ j, W i j - W i i := by
      rw [← sum_erase_add _ (fun x => if i = x then 0 else W i x) (mem_univ i)]
      simp only [ite_true,add_zero,← sum_erase_eq_sub (mem_univ i)]
      exact sum_congr rfl fun j hj => ite_eq_right (mem_erase.mp hj).1.symm
    simp [lap,eq]
  · simp [lap,he]


lemma lap_good (W : S → Idx d → Idx d → ℝ)
    (hw : ∀ i j, i ≠ j → Good (fun s => W s i j) 1) :
    Good (fun s => (reduced (lap (W s))).det) (((d:ℝ)+1)^d) := by
  rw [← lap_unit]
  simp_rw [reduced_expand _ (lap_balanced _)]
  refine Good.sum univ (fun r s => (rooted (lap (W s)) r).det) _ ?_
  intro r _
  simp_rw [rooted_rows]
  refine row_average (rootedRow r) (fun i j s => weight (W s) r i j)
    (weight (fun _ _ => 1) r) ?_ ?_
  · intro i j
    by_cases hi : i = r <;> by_cases hj : i = j <;>
      simp only [weight,hi,hj,↓reduceIte] <;> first | exact hw _ _ hj | apply Good.const; positivity
  · intro f
    exact selection_nonneg (f := f) (a := fun i => if i = r ∨ i = f i then 0 else -1)
      (by intro i; split <;> norm_num) (by intro i hi; simp [hi])

def tangent (G : Idx d → Idx d → ℝ) := reduced (lap (fun i j => (G j i)⁻¹))

/-- The directed gap theorem. An upper bound on the reduced determinant
of the reciprocal Laplacian forces a nonnegative total log gap. -/
theorem mass_nonneg {G : Idx d → Idx d → ℝ} (hd : 0 < d)
    (hp : ∀ i j, i ≠ j → 0 < G i j)
    (ht : ∀ σ : Perm (Idx d), (tangent (fun i j => G (σ i) (σ j))).det ≤ ((d:ℝ)+1)^d) :
    0 ≤ mass G := by
  by_contra! hn
  let z := mass G / (((d:ℝ)+1) * d)
  have neg : z < 0 := div_neg_of_neg_of_pos hn (by positivity)
  let c := Real.exp z
  have hc : 0 < c := Real.exp_pos _
  have hc1 : c < 1 := Real.exp_lt_one_iff.mpr neg
  let W := fun (σ : Perm (Idx d)) i j => c * (G (σ j) (σ i))⁻¹
  have hw : ∀ i j, i ≠ j → Good (fun σ => W σ i j) 1 := by
    intro i j hij
    let u := fun σ : Perm (Idx d) => z - Real.log (G (σ j) (σ i))
    have hz : ∑ σ, u σ = 0 := by
      have he := uniform_edge G j i hij.symm
      simp only [Idx,Fintype.card_fin,Nat.add_sub_cancel,Nat.cast_add,Nat.cast_one] at he
      unfold u z
      rw [sum_sub_distrib,sum_const,card_univ,nsmul_eq_mul]
      field_simp
      linarith
    have he (σ : Perm (Idx d)) : W σ i j = 1 * Real.exp (u σ) := by
      simp only [W,u,c,one_mul,Real.exp_sub,Real.exp_log (hp _ _ (σ.injective.ne hij.symm)),
        div_eq_mul_inv]
    simp_rw [he]
    exact Good.atom _ _ zero_le_one hz.ge
  have eq (σ : Perm (Idx d)) : reduced (lap (W σ)) =
      c • tangent (fun i j => G (σ i) (σ j)) := by
    ext i j
    simp only [W,tangent,reduced,lap,of_apply,Matrix.smul_apply,smul_eq_mul,
      ← mul_sum,mul_sub,mul_ite,mul_zero]
  have h := (lap_good W hw).le (b := c^d * ((d:ℝ)+1)^d) (fun σ => by
    rw [eq,det_smul,Fintype.card_fin]
    exact mul_le_mul_of_nonneg_left (ht σ) (by positivity))
  exact (mul_lt_of_lt_one_left (by positivity) (pow_lt_one₀ hc.le hc1 hd.ne')).not_ge h

end EnclosingTetrahedron.Uniform
