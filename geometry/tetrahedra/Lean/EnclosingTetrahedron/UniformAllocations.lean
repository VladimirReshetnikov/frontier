import EnclosingTetrahedron.UniformDeterminants

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# Edge allocations

Coordinates are the d surviving coordinates after one vertex is set aside.
An allocation gives d nonnegative affine slack variables. Their total is the
sum of the unordered internal edge slacks. The edges at the reserved vertex
are outside this system and have nonnegative slack of their own.
-/

variable {d : ℕ}
abbrev Arr (d : ℕ) := Fin d → Fin d → ℝ
abbrev Pt (d : ℕ) := Fin d → ℝ

def pay (G C : Arr d) (x : Pt d) (i j : Fin d) : ℝ :=
  C i j - (G i j * x i + G j i * x j)

def cost (G C : Arr d) (x : Pt d) :=
  (∑ i, ∑ j ∈ univ.erase i, pay G C x i j) / 2

def slack (A : Matrix (Fin d) (Fin d) ℝ) (b x : Pt d) (i : Fin d) :=
  b i - ∑ j, A i j * x j

def Allocates (G C : Arr d) (A : Matrix (Fin d) (Fin d) ℝ) (b : Pt d) :=
  ∀ x : Pt d, (∀ i j, i ≠ j → 0 ≤ pay G C x i j) →
    (∀ i, 0 ≤ slack A b x i) ∧ (∑ i, slack A b x i) = cost G C x

theorem split_allocates (G C : Arr d) :
    Allocates G C ((1/2:ℝ) • (signless G)ᵀ) (fun i => (∑ j ∈ univ.erase i, C i j)/2) := by
  intro x hx
  have eq (i : Fin d) : slack ((1/2:ℝ) • (signless G)ᵀ)
      (fun i => (∑ j ∈ univ.erase i, C i j)/2) x i =
      (∑ j ∈ univ.erase i, pay G C x i j)/2 := by
    unfold slack pay
    rw [← add_sum_erase _ (fun j => ((1/2:ℝ) • (signless G)ᵀ) i j * x j) (mem_univ i)]
    have aux : ∑ j ∈ univ.erase i, ((1/2:ℝ) • (signless G)ᵀ) i j * x j =
        (1/2:ℝ) * ∑ j ∈ univ.erase i, G j i * x j := by
      rw [mul_sum]
      refine sum_congr rfl fun j hj => ?_
      simp [signless,(mem_erase.mp hj).1,mul_assoc]
    rw [aux]
    simp only [Matrix.smul_apply,transpose_apply,signless,of_apply,ite_true,smul_eq_mul,
      sum_sub_distrib,sum_add_distrib,← sum_mul]
    ring
  constructor
  · intro i
    rw [eq]
    exact div_nonneg (sum_nonneg fun j hj => hx i j (mem_erase.mp hj).1.symm) (by norm_num)
  · simp_rw [eq]
    unfold cost
    simp only [div_eq_mul_inv,sum_mul]

def tailArr (G : Arr (d+1)) : Arr d := fun i j => G i.succ j.succ

lemma cost_tail (G C : Arr (d+1)) (hs : ∀ i j, C i j = C j i) (x : Pt (d+1)) :
    cost G C x = (∑ j : Fin d, pay G C x 0 j.succ) +
      cost (tailArr G) (tailArr C) (fun i => x i.succ) := by
  have h (i : Fin d) : pay G C x i.succ 0 = pay G C x 0 i.succ := by
    unfold pay;rw [hs i.succ 0,add_comm (G _ _ * _)]
  unfold cost
  simp only [sum_erase_eq_sub (mem_univ _),Fin.sum_univ_succ,h,
    sum_sub_distrib,sum_add_distrib]
  simp only [tailArr,pay]
  ring

def tri (G : Arr 3) : Matrix (Fin 3) (Fin 3) ℝ :=
  !![G 0 1, G 1 0, 0; 0,G 1 2,G 2 1; G 0 2,0,G 2 0]

def extendStar (G : Arr (d+1)) (A : Matrix (Fin d) (Fin d) ℝ) :
    Matrix (Fin (d+1)) (Fin (d+1)) ℝ :=
  Matrix.of (Fin.cons (α := fun _ => Pt (d+1))
    (Fin.cons (α := fun _ => ℝ) (∑ j : Fin d, G 0 j.succ) (fun j => G j.succ 0))
    (fun i => Fin.cons (α := fun _ => ℝ) 0 (A i)))

lemma extend_det (G : Arr (d+1)) (A : Matrix (Fin d) (Fin d) ℝ) :
    (extendStar G A).det = (∑ j : Fin d, G 0 j.succ)* A.det := by
  rw [det_succ_column_zero, Fin.sum_univ_succ]
  have e : (extendStar G A).submatrix (0 : Fin (d+1)).succAbove Fin.succ = A := by
    ext; simp [extendStar]
  rw [e]
  simp [extendStar]

def stars : (n : ℕ) → Arr (n+3) → Matrix (Fin (n+3)) (Fin (n+3)) ℝ
  | 0,G => tri G
  | n+1,G => extendStar G (stars n (tailArr G))

lemma stars_allocate (n : ℕ) (G C : Arr (n+3)) (hs : ∀ i j, C i j = C j i) :
    ∃ b, Allocates G C (stars n G) b := by
  induction n with
  | zero =>
    refine ⟨![C 0 1,C 1 2,C 2 0],?_⟩
    intro x hx
    rw [stars]
    constructor
    · intro i
      fin_cases i
      · simpa [slack,tri,Fin.sum_univ_three,pay] using hx 0 1 (by decide)
      · simpa [slack,tri,Fin.sum_univ_three,pay] using hx 1 2 (by decide)
      · simpa [slack,tri,Fin.sum_univ_three,pay,add_comm] using hx 2 0 (by decide)
    · change (∑ i : Fin 3, slack (tri G) ![C 0 1,C 1 2,C 2 0] x i) = cost (d := 3) G C x
      simp only [slack,cost,sum_erase_eq_sub (mem_univ _),Fin.sum_univ_three, pay]
      simp [tri]
      linarith only [hs 0 1,hs 1 2,hs 2 0]
  | succ n ih =>
    obtain ⟨b,hb⟩ := ih (tailArr G) (tailArr C) (fun i j => hs _ _)
    let v := Fin.cons (α := fun _ => ℝ) (∑ j : Fin (n+3), C 0 j.succ) b
    refine ⟨v,?_⟩
    intro x hx
    have hr := hb (fun i => x i.succ) (fun i j h => hx _ _ ((Fin.succ_injective _).ne h))
    have zero : slack (stars (n+1) G) v x 0 = ∑ j : Fin (n+3), pay G C x 0 j.succ := by
      rw [stars]
      simp only [slack,extendStar,v,of_apply,Fin.cons_zero,Fin.cons_succ,Fin.sum_univ_succ,
        pay,sum_sub_distrib,sum_add_distrib,← sum_mul]
    have succ (i : Fin (n+3)) : slack (stars (n+1) G) v x i.succ =
        slack (stars n (tailArr G)) b (fun j => x j.succ) i := by
      rw [stars]
      simp [slack,extendStar,v,Fin.sum_univ_succ]
    constructor
    · intro i
      cases i using Fin.cases with
      | zero => rw [zero];exact sum_nonneg fun j _ => hx _ _ (Fin.succ_ne_zero j).symm
      | succ i => rw [succ];exact hr.1 i
    · rw [cost_tail G C hs,Fin.sum_univ_succ,zero]
      simp_rw [succ]
      rw [hr.2]

variable {S : Type} [Fintype S]

lemma stars_good (n : ℕ) (G : S → Arr (n+3))
    (h : ∀ i j, i ≠ j → Good (fun s => G s i j) 1) :
    Good (fun s => (stars n (G s)).det) (((n+2).factorial:ℕ) : ℝ) := by
  induction n with
  | zero =>
    have eq (s : S) : (stars 0 (G s)).det =
        G s 0 1 * G s 1 2 * G s 2 0 + G s 1 0 * G s 2 1 * G s 0 2 := by
      rw [stars, det_fin_three]; simp [tri]
    simp_rw [eq]
    have hs := (((h 0 1 (by decide)).mul (h 1 2 (by decide))).mul (h 2 0 (by decide))).add
      (((h 1 0 (by decide)).mul (h 2 1 (by decide))).mul (h 0 2 (by decide)))
    norm_num [Nat.factorial] at hs ⊢
    exact hs
  | succ n ih =>
    have ht := ih (fun s => tailArr (G s)) (fun i j hij => h _ _ ((Fin.succ_injective _).ne hij))
    have hs := Good.sum univ (fun (j : Fin (n+3)) s => G s 0 j.succ) (fun _ => 1)
      (fun j _ => h _ _ (Fin.succ_ne_zero j).symm)
    simp only [sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul,mul_one] at hs
    simp only [stars,extend_det]
    rw [show (n.succ+2).factorial = (n+3)*(n+2).factorial from Nat.factorial_succ (n+2),Nat.cast_mul]
    exact hs.mul ht

def gain (d : ℕ) := max (((d-1).factorial : ℕ) : ℝ) (shared d)

/-- Both determinant formulas, with no geometric premises. The same
allocation works for every choice of edge supports after relabeling. -/
theorem best_allocation {G : S → Arr d} [Nonempty S] (hd : 3 ≤ d)
    (h : ∀ i j, i ≠ j → Good (fun s => G s i j) 1)
    (C : S → Arr d) (hs : ∀ s i j, C s i j = C s j i)
    {B : ℝ} (upper : ∀ s A b, Allocates (G s) (C s) A b → A.det ≤ B) :
    gain d ≤ B := by
  apply max_le
  · obtain ⟨n,rfl⟩ : ∃ n, d = n+3 := ⟨d-3,by omega⟩
    apply (stars_good n G h).le
    intro s
    obtain ⟨b,hb⟩ := stars_allocate n (G s) (C s) (hs s)
    exact upper s _ b hb
  · rw [← signless_unit hd]
    have hh := (Good.const (S := S) (show 0 ≤ (1/2:ℝ)^d by positivity)).mul (signless_good G h)
    rw [det_smul,Fintype.card_fin]
    apply hh.le
    intro s
    have hi := upper s _ _ (split_allocates (G s) (C s))
    rwa [det_smul,det_transpose,Fintype.card_fin] at hi

end EnclosingTetrahedron.Uniform
