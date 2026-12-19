import EnclosingTetrahedron.SectionFrame

/-!
# Attainment of the optimal affine frame

Fitting maps send a fixed interior ball to a bounded simplex, so both
their matrices and their translations are uniformly bounded. Maximize
the absolute determinant on this compact family.
-/

noncomputable section
open Finset Matrix
namespace EnclosingTetrahedron.Sections
open Simplex

private abbrev Param := (Fin 4 → E) × E

private def feasible (K : Set E) : Set Param :=
  {p | Fits K (Matrix.of p.1) p.2 1}

private lemma closed_feasible (K : Set E) : IsClosed (feasible K) := by
  unfold feasible Fits
  simp only [Set.ofPred_forall, Set.ofPred_and]
  apply isClosed_iInter
  intro x
  apply isClosed_iInter
  intro _
  simp only [Simplex.val, Matrix.of_apply]
  exact (isClosed_iInter fun i => isClosed_le (by fun_prop) (by fun_prop)).inter
    (isClosed_le (by fun_prop) (by fun_prop))

private lemma compact_feasible {K : Set E} (hi : (interior K).Nonempty) :
    IsCompact (feasible K) := by
  obtain ⟨x,hx⟩ := hi
  obtain ⟨r,hr,hs⟩ := Metric.mem_nhds_iff.mp (mem_interior_iff_mem_nhds.mp hx)
  let t := r/2
  have ht : 0 < t := by unfold t; linarith
  have hy (k : Fin 4) : x + Pi.single k t ∈ K := by
    apply hs
    rw [Metric.mem_ball, dist_eq_norm, add_sub_cancel_left]
    have hb : ‖(Pi.single k t : E)‖ ≤ t := by
      rw [pi_norm_le_iff_of_nonneg ht.le]
      intro i
      simp only [Pi.single_apply]
      split <;> simp [Real.norm_eq_abs,abs_of_pos ht,ht.le]
    exact hb.trans_lt (by unfold t; linarith)
  let R := 1/t
  let S := 1 + ∑ k, R * |x k|
  have hr' : 0 ≤ R := by unfold R; positivity
  have hs' : 0 ≤ S := by unfold S; positivity
  apply ((isCompact_closedBall (0 : Fin 4 → E) R).prod
    (isCompact_closedBall (0 : E) S)).of_isClosed_subset (closed_feasible K)
  rintro ⟨M,b⟩ h
  have hf : Fits K (Matrix.of M) b 1 := h
  have hx' := interior_subset hx
  have upper (y : E) (h : y ∈ K) (i : Fin 4) :
      Simplex.val (Matrix.of M) b y i ≤ 1 :=
    (single_le_sum (f := Simplex.val (Matrix.of M) b y)
      (fun j _ => (hf y h).1 j) (mem_univ i)).trans (hf y h).2
  have bound (i k : Fin 4) : |M i k| ≤ R := by
    let y := x + Pi.single k t
    have he : Simplex.val (Matrix.of M) b y i =
        Simplex.val (Matrix.of M) b x i + M i k * t := by
      simp [Simplex.val,y,Pi.single_apply,mul_add,sum_add_distrib,mul_ite,add_assoc]
    rw [show R = 1/t from rfl, le_div_iff₀ ht, ← abs_of_pos ht, ← abs_mul]
    apply abs_le.mpr
    constructor <;> linarith only [he,upper y (hy k) i,upper x hx' i,
      (hf x hx').1 i,(hf y (hy k)).1 i]
  constructor
  · change M ∈ Metric.closedBall (0 : Fin 4 → E) R
    rw [Metric.mem_closedBall, dist_zero_right, pi_norm_le_iff_of_nonneg hr']
    intro i
    rw [pi_norm_le_iff_of_nonneg hr']
    exact bound i
  · change b ∈ Metric.closedBall (0 : E) S
    rw [Metric.mem_closedBall, dist_zero_right, pi_norm_le_iff_of_nonneg hs']
    intro i
    have hb : |∑ k, M i k*x k| ≤ ∑ k, R*|x k| := by
      apply (abs_sum_le_sum_abs _ _).trans
      apply sum_le_sum
      intro k _
      rw [abs_mul]
      exact mul_le_mul_of_nonneg_right (bound i k) (abs_nonneg _)
    have hl := (hf x hx').1 i
    have hu := upper x hx' i
    simp only [Simplex.val,Matrix.of_apply] at hl hu
    rw [Real.norm_eq_abs,abs_le]
    unfold S
    constructor <;> linarith only [hl,hu,(abs_le.mp hb).1,(abs_le.mp hb).2]

theorem exists_frame {K : Set E} (hk : IsCompact K) (hi : (interior K).Nonempty) :
    Nonempty (Frame K) := by
  obtain ⟨_,A,b,hf,ha,_⟩ := enclosable hk
  have hn : (feasible K).Nonempty := ⟨(A,b),hf⟩
  have cont : Continuous (fun p : Param => |(Matrix.of p.1).det|) := by
    apply Continuous.abs
    apply Continuous.matrix_det
    exact continuous_matrix fun i j => by simp only [Matrix.of_apply]; fun_prop
  obtain ⟨⟨M,c⟩,hm,hmax⟩ := (compact_feasible hi).exists_isMaxOn hn cont.continuousOn
  let N : Mat 4 4 := Matrix.of M
  have hb : Bound K |N.det| := by
    intro A b hf
    have h := hmax (show (A,b) ∈ feasible K from hf)
    exact h
  have hp := ha.trans_le (hb A b hf)
  let L : Mat 5 4 := Matrix.of (Fin.cons (α := fun _ => E)
    (fun j => -(∑ i, 4*N i j)) (fun i j => 4*N i j))
  let v : Vec 5 := Fin.cons (α := fun _ => ℝ) (4-∑ i, 4*c i) (fun i => 4*c i)
  have hd : |(L.submatrix (0 : I).succAbove id).det| = 4^4 * |N.det| := by
    have he : L.submatrix (0 : I).succAbove id = (4:ℝ) • N := by
      ext i j; simp [L]
    rw [he,det_smul, Fintype.card_fin,abs_mul,abs_of_pos (by positivity : (0:ℝ)<4^4)]
  have fit : Fits K N c 1 := hm
  refine ⟨⟨L,v,?_,?_,?_,by rw [hd]; positivity,by rw [hd]; convert hb using 1; ring⟩⟩
  · intro j
    simp [Fin.sum_univ_succ,L]
  · simp [Fin.sum_univ_succ,v]
  · intro x hx i
    cases i using Fin.cases with
    | zero =>
      have h := (fit x hx).2
      simp only [Simplex.val,sum_add_distrib] at h
      simp only [Simplex.val,L,v,Matrix.of_apply,Fin.cons_zero,neg_mul,
        sum_neg_distrib, sum_mul]
      rw [sum_comm (f := fun j i => 4 * N i j * x j)]
      simp only [mul_assoc, ← mul_sum]
      linarith
    | succ i =>
      have h := (fit x hx).1 i
      simp only [Simplex.val,L,v,Matrix.of_apply,Fin.cons_succ,mul_assoc, ← mul_sum] at h ⊢
      linarith

end EnclosingTetrahedron.Sections
