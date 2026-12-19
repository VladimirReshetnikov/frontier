import EnclosingTetrahedron.UniformSupport
import EnclosingTetrahedron.SimplexAffine

open Finset Matrix
noncomputable section
namespace EnclosingTetrahedron.Uniform
/-!
# Optimal affine charts in every dimension

The compactness proof follows SectionExistence.lean. No contact theorem is
needed to start the product maximization. A small open ball in one chart
already supplies a tuple of strictly positive gaps.
-/

open Simplex MeasureTheory
variable {d : ℕ}

structure Frame (K : Set (Vec d)) where
  rows : Mat (d+1) d
  off : Vec (d+1)
  balanced : ∀ j, ∑ i, rows i j = 0
  total : ∑ i, off i = d
  nonneg : ∀ x ∈ K, ∀ i, 0 ≤ Simplex.val rows off x i
  pos : 0 < |(rows.submatrix (0 : Idx d).succAbove id).det|
  best : Bound K (|(rows.submatrix (0 : Idx d).succAbove id).det| / (d:ℝ)^d)

private abbrev Param (d : ℕ) := (Fin d → (Vec d)) × (Vec d)

private def feasible (K : Set (Vec d)) : Set (Param d) :=
  {p | Fits K (Matrix.of p.1) p.2 1}

private lemma closed_feasible (K : Set (Vec d)) : IsClosed (feasible K) := by
  unfold feasible Fits
  simp only [Set.ofPred_forall, Set.ofPred_and]
  apply isClosed_iInter
  intro x
  apply isClosed_iInter
  intro _
  simp only [Simplex.val, Matrix.of_apply]
  exact (isClosed_iInter fun i => isClosed_le (by fun_prop) (by fun_prop)).inter
    (isClosed_le (by fun_prop) (by fun_prop))

private lemma compact_feasible {K : Set (Vec d)} (hi : (interior K).Nonempty) :
    IsCompact (feasible K) := by
  obtain ⟨x,hx⟩ := hi
  obtain ⟨r,hr,hs⟩ := Metric.mem_nhds_iff.mp (mem_interior_iff_mem_nhds.mp hx)
  let t := r/2
  have ht : 0 < t := by unfold t; linarith
  have hy (k : Fin d) : x + Pi.single k t ∈ K := by
    apply hs
    rw [Metric.mem_ball, dist_eq_norm, add_sub_cancel_left]
    have hb : ‖(Pi.single k t : (Vec d))‖ ≤ t := by
      rw [pi_norm_le_iff_of_nonneg ht.le]
      intro i
      simp only [Pi.single_apply]
      split <;> simp [Real.norm_eq_abs,abs_of_pos ht,ht.le]
    exact hb.trans_lt (by unfold t; linarith)
  let R := 1/t
  let S := 1 + ∑ k, R * |x k|
  have hr' : 0 ≤ R := by unfold R; positivity
  have hs' : 0 ≤ S := by unfold S; positivity
  apply ((isCompact_closedBall (0 : Fin d → (Vec d)) R).prod
    (isCompact_closedBall (0 : (Vec d)) S)).of_isClosed_subset (closed_feasible K)
  rintro ⟨M,b⟩ h
  have hf : Fits K (Matrix.of M) b 1 := h
  have hx' := interior_subset hx
  have upper (y : (Vec d)) (h : y ∈ K) (i : Fin d) :
      Simplex.val (Matrix.of M) b y i ≤ 1 :=
    (single_le_sum (f := Simplex.val (Matrix.of M) b y)
      (fun j _ => (hf y h).1 j) (mem_univ i)).trans (hf y h).2
  have bound (i k : Fin d) : |M i k| ≤ R := by
    let y := x + Pi.single k t
    have he : Simplex.val (Matrix.of M) b y i =
        Simplex.val (Matrix.of M) b x i + M i k * t := by
      simp [Simplex.val,y,Pi.single_apply,mul_add,sum_add_distrib,mul_ite,add_assoc]
    rw [show R = 1/t from rfl, le_div_iff₀ ht, ← abs_of_pos ht, ← abs_mul]
    apply abs_le.mpr
    constructor <;> linarith only [he,upper y (hy k) i,upper x hx' i,
      (hf x hx').1 i,(hf y (hy k)).1 i]
  constructor
  · change M ∈ Metric.closedBall (0 : Fin d → (Vec d)) R
    rw [Metric.mem_closedBall, dist_zero_right, pi_norm_le_iff_of_nonneg hr']
    intro i
    rw [pi_norm_le_iff_of_nonneg hr']
    exact bound i
  · change b ∈ Metric.closedBall (0 : (Vec d)) S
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

theorem exists_frame (hdim : 0 < d) {K : Set (Vec d)} (hk : IsCompact K) (hi : (interior K).Nonempty) :
    Nonempty (Frame K) := by
  obtain ⟨_,A,b,hf,ha,_⟩ := enclosable hk
  have hn : (feasible K).Nonempty := ⟨(A,b),hf⟩
  have cont : Continuous (fun p : Param d => |(Matrix.of p.1).det|) := by
    apply Continuous.abs
    apply Continuous.matrix_det
    exact continuous_matrix fun i j => by simp only [Matrix.of_apply]; fun_prop
  obtain ⟨⟨M,c⟩,hm,hmax⟩ := (compact_feasible hi).exists_isMaxOn hn cont.continuousOn
  let N : Mat d d := Matrix.of M
  have hb : Bound K |N.det| := fun A b hf => hmax (show (A,b) ∈ feasible K from hf)
  have hp := ha.trans_le (hb A b hf)
  let L : Mat (d+1) d := Matrix.of (Fin.cons (α := fun _ => (Vec d))
    (fun j => -(∑ i, (d:ℝ)*N i j)) (fun i j => (d:ℝ)*N i j))
  let v : Vec (d+1) := Fin.cons (α := fun _ => ℝ) ((d:ℝ)-∑ i, (d:ℝ)*c i) (fun i => (d:ℝ)*c i)
  have hd : |(L.submatrix (0 : Idx d).succAbove id).det| = (d:ℝ)^d * |N.det| := by
    have he : L.submatrix (0 : Idx d).succAbove id = (d:ℝ) • N := by
      ext i j; simp [L]
    rw [he,det_smul, Fintype.card_fin,abs_mul,abs_of_pos (by positivity : (0:ℝ)<(d:ℝ)^d)]
  have fit : Fits K N c 1 := hm
  refine ⟨⟨L,v,?_,?_,?_,by rw [hd]; positivity,by rw [hd,mul_div_cancel_left₀ _ (by positivity : (d:ℝ)^d ≠ 0)]; exact hb⟩⟩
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
      rw [sum_comm (f := fun j i => (d:ℝ) * N i j * x j)]
      simp only [mul_assoc, ← mul_sum]
      have ht := mul_le_mul_of_nonneg_left h (Nat.cast_nonneg d : (0:ℝ) ≤ d)
      rw [mul_add] at ht
      linarith only [ht]
    | succ i =>
      have h := (fit x hx).1 i
      simp only [Simplex.val,L,v,Matrix.of_apply,Fin.cons_succ,mul_assoc, ← mul_sum] at h ⊢
      rw [← mul_add]
      exact mul_nonneg (Nat.cast_nonneg _) h

private lemma same_cof (M : Mat (d+1) d) (hM : ∀ j, ∑ i, M i j = 0) (i j : Idx d) :
    cof M i = cof M j := by
  let u : Vec (d+1) := fun k => (if k = i then 1 else 0) - (if k = j then 1 else 0)
  have hz : (1 : Vec (d+1)) ᵥ* col u M = 0 := by
    funext l
    cases l using Fin.cases with
    | zero => simp [vecMul, dotProduct, Simplex.col, u, sum_sub_distrib]
    | succ l => simp [vecMul,dotProduct,Simplex.col,hM]
  have hd : (col u M).det = 0 := by
    by_contra hn
    have hu := (Simplex.col u M).isUnit_iff_isUnit_det.mpr (isUnit_iff_ne_zero.mpr hn)
    have h := Matrix.vecMul_injective_of_isUnit hu (hz.trans (zero_vecMul _).symm)
    exact one_ne_zero h
  rw [expansion] at hd
  simpa [u, sub_mul,ite_mul,sum_sub_distrib,sub_eq_zero] using hd

namespace Frame
variable {K : Set (Vec d)} (F : Frame K)

def y (x : (Vec d)) : Vec (d+1) := Simplex.val F.rows F.off x

lemma sum_y (x : (Vec d)) : ∑ i, F.y x i = d := by
  simp only [y,Simplex.val,sum_add_distrib,total]
  rw [sum_comm]
  simp [← sum_mul,F.balanced]


def minorRows (σ : Perm (Idx d)) : Mat d d := F.rows.submatrix (σ ∘ Fin.succ) id

lemma minor_det (σ : Perm (Idx d)) :
    |(F.minorRows σ).det| = |(F.rows.submatrix (0 : Idx d).succAbove id).det| := by
  let v := fun i => if i = σ 0 then (1:ℝ) else 0
  let L := Simplex.col v F.rows
  have hL : L.det = (F.rows.submatrix (0 : Idx d).succAbove id).det := by
    rw [show L = Simplex.col v F.rows from rfl,expansion]
    simp only [v,ite_mul,one_mul,zero_mul,sum_ite_eq',mem_univ,ite_true]
    rw [same_cof F.rows F.balanced _ 0]
    simp [cof]
  have hM : (L.submatrix σ id).det = (F.minorRows σ).det := by
    rw [det_succ_column_zero,sum_eq_single (0 : Idx d)]
    · have e : (L.submatrix σ id).submatrix (0 : Idx d).succAbove Fin.succ =
          F.minorRows σ := by ext; simp [L,Simplex.col,minorRows]
      rw [e];simp [L,Simplex.col,v]
    · intro i _ hi; simp [L,Simplex.col,v,hi]
    · simp
  rw [← hM,det_permute,hL]
  rcases Int.units_eq_one_or (Equiv.Perm.sign σ) with h|h <;> simp [h]

def body := F.y '' K

lemma opt : Optimal F.body := by
  intro σ A b w hw hf
  let M := F.minorRows σ
  let u : Vec d := F.off ∘ σ ∘ Fin.succ
  have f : Fits K ((-A)*M) (transform (-A) b u) w := by
    intro x hx
    have he : Simplex.val ((-A)*M) (transform (-A) b u) x =
        slack A b (fun j => F.y x (σ j.succ)) := by
      rw [val_eq,← transform_comp,← val_eq,← val_eq]
      have hy : Simplex.val M u x = fun j => F.y x (σ j.succ) := rfl
      rw [hy]
      ext i; simp [Simplex.val,slack,sub_eq_add_neg]
    rw [he]
    exact hf _ ⟨x,hx,rfl⟩
  have h := F.best.scale _ _ hw f
  rw [det_mul,abs_mul,det_neg,Fintype.card_fin,abs_mul,abs_neg_one_pow,one_mul,
      show |M.det| = _ from F.minor_det σ] at h
  apply le_of_mul_le_mul_right _ F.pos
  rw [div_pow]
  rw [div_mul_eq_mul_div, mul_div_assoc]
  exact h

lemma compact (hk : IsCompact K) : IsCompact F.body := by
  apply hk.image
  unfold y Simplex.val
  fun_prop

lemma convex (hc : Convex ℝ K) : Convex ℝ F.body := by
  rintro _ ⟨x,hx,rfl⟩ _ ⟨z,hz,rfl⟩ a b ha hb he
  refine ⟨_,hc hx hz ha hb he,?_⟩
  ext i
  simp only [y,Simplex.val,Pi.add_apply,Pi.smul_apply,smul_eq_mul,mul_add,
    sum_add_distrib]
  simp_rw [mul_left_comm (F.rows i _) a, mul_left_comm (F.rows i _) b,← mul_sum]
  linear_combination -(F.off i) * he

lemma total_body : ∀ x ∈ F.body, ∑ i, x i = d := by
  rintro _ ⟨x,_,rfl⟩
  exact F.sum_y x

def block : Mat d d := F.rows.submatrix (0 : Idx d).succAbove id

def image := transform F.block (F.off ∘ Fin.succ) '' K

lemma projection : F.image = (fun x : Pt (d+1) => fun i => x i.succ) '' F.body := by
  rw [body,Set.image_image]
  unfold image
  congr 1
  funext x
  rw [← val_eq]
  ext i
  simp [block,y,Simplex.val]

lemma image_interior (hi : (interior K).Nonempty) : (interior F.image).Nonempty := by
  let M := F.block
  let v : Pt d := F.off ∘ Fin.succ
  have hu : IsUnit M.det := isUnit_iff_ne_zero.mpr (abs_pos.mp F.pos)
  obtain ⟨x,hx⟩ := hi
  let g := fun z : Pt d => M⁻¹ *ᵥ (z - v)
  have hg : Continuous g :=
    (Matrix.toLin' M⁻¹).continuous_of_finiteDimensional.comp (continuous_id.sub continuous_const)
  refine ⟨transform M v x,interior_maximal (t := g ⁻¹' interior K) ?_
    (isOpen_interior.preimage hg) ?_⟩
  · intro z hz
    refine ⟨g z,interior_subset hz,?_⟩
    change transform M v (g z) = z
    simp [transform,g,mulVec_mulVec,Matrix.mul_nonsing_inv M hu]
  · change g _ ∈ interior K
    simpa [g,transform,mulVec_mulVec,Matrix.nonsing_inv_mul M hu] using hx

lemma feasible_points (hi : (interior K).Nonempty) :
    ∃ p : Arr (d+1), (∀ i, p i ∈ F.body) ∧ ∀ i j, i ≠ j → 0 < gap p i j := by
  obtain ⟨x,hx⟩ := F.image_interior hi
  obtain ⟨r,hr,hs⟩ := Metric.mem_nhds_iff.mp (mem_interior_iff_mem_nhds.mp hx)
  let t := r/2
  have ht : 0 < t := half_pos hr
  let p : Idx d → Pt d := Fin.cons (α := fun _ => Pt d) x (fun i => x + Pi.single i t)
  have hp (i : Idx d) : p i ∈ F.image := by
    cases i using Fin.cases with
    | zero => exact interior_subset hx
    | succ k =>
      apply hs
      simp only [p,Fin.cons_succ,Metric.mem_ball,dist_eq_norm,add_sub_cancel_left]
      have hb : ‖(Pi.single k t : Pt d)‖ ≤ t := by
        rw [pi_norm_le_iff_of_nonneg ht.le]
        intro i; simp only [Pi.single_apply];split <;> simp [Real.norm_eq_abs,abs_of_pos ht,ht.le]
      exact hb.trans_lt (half_lt_self hr)
  rw [F.projection] at hp
  choose q hq he using hp
  have ev (i : Idx d) (j : Fin d) : q i j.succ = p i j := congrFun (he i) j
  have e (i) := F.total_body _ (hq i)
  simp only [Fin.sum_univ_succ,ev] at e
  refine ⟨q,hq,?_⟩
  intro i j hij
  cases j using Fin.cases with
  | zero =>
    cases i using Fin.cases with
    | zero => contradiction
    | succ i =>
      have h := e i.succ
      have g := e 0
      simp [p,Pi.single_apply,sum_add_distrib] at h g
      unfold gap baryP
      linarith
  | succ j =>
    cases i using Fin.cases with
    | zero => simp [gap,baryP,ev,p,ht]
    | succ i =>
      have ne : i ≠ j := by simpa using hij
      simp [gap,baryP,ev,p,ne.symm,ht]

/-- H expressed in the coordinate chart from which row 0 is deleted. -/
def H := (d.factorial:ℝ) * (volume F.image).toReal

lemma ratio_le (hk : IsCompact K) (hd : 0 < d) : ratio K ≤ (d:ℝ)^d / F.H := by
  let M := F.block
  let v := F.off ∘ Fin.succ
  have hm : M.det ≠ 0 := abs_pos.mp F.pos
  rw [← ratio_transform hk M v hm]
  change ratio F.image ≤ _
  have fit : Fits F.image (((d:ℝ)⁻¹) • (1 : Mat d d)) 0 1 := by
    rw [F.projection]
    rintro _ ⟨_,⟨x,hx,rfl⟩,rfl⟩
    have hv (i : Fin d) : Simplex.val ((d:ℝ)⁻¹ • (1 : Mat d d)) 0
        (fun j => F.y x j.succ) i = (d:ℝ)⁻¹ * F.y x i.succ := by
      simp [Simplex.val,Matrix.one_apply, mul_ite,ite_mul]
    simp_rw [hv]
    refine ⟨fun i => mul_nonneg (by positivity) (F.nonneg x hx _),?_⟩
    rw [← mul_sum,inv_mul_le_iff₀ (by positivity : (0:ℝ) < d),mul_one]
    have hy := F.sum_y x
    rw [Fin.sum_univ_succ] at hy
    exact (le_add_of_nonneg_left (show 0 ≤ F.y x 0 from F.nonneg x hx _)).trans hy.le
  have det : |((d:ℝ)⁻¹ • (1 : Mat d d)).det| = ((d:ℝ)^d)⁻¹ := by
    rw [det_smul,det_one,Fintype.card_fin,mul_one,abs_of_pos (by positivity),inv_pow]
  have h := minimum_le fit (by rw [det];positivity)
  rw [det] at h
  unfold ratio H
  refine (div_le_div_of_nonneg_right h ENNReal.toReal_nonneg).trans ?_
  rw [← div_mul_eq_div_div]
  apply le_of_eq
  field_simp

end Frame


theorem ratio_bound {K : Set (Vec d)} (hd : 3 ≤ d)
    (hk : IsCompact K) (hc : Convex ℝ K) (hi : (interior K).Nonempty)
    (comparison : ∀ F : Frame K, EdgeComparison F.body F.H) :
    ratio K ≤ explicitBound d ∧ ratio K < (d:ℝ)^(d-1) := by
  have hp : 0 < d := by omega
  obtain ⟨F⟩ := exists_frame hp hk hi
  have h := normalized_bound hd (F.compact hk) (F.convex hc) F.total_body F.opt
    (F.feasible_points hi) (comparison F)
  have hr' := (F.ratio_le hk hp).trans
    (ratio_algebra hd h)
  exact ⟨hr', hr'.trans_lt (beats_classical hd)⟩

end EnclosingTetrahedron.Uniform
