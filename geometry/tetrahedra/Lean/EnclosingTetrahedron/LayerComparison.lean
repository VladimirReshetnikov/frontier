import EnclosingTetrahedron.SimplexAffine
import EnclosingTetrahedron.ParallelVolume
import EnclosingTetrahedron.SectionGeometry
import EnclosingTetrahedron.SimplexHull
/-!
# Fibres of a simplex over two coordinates

A permutation of the five barycentric coordinates preserves the volume
in any chart. After moving a pair to the front, bound the volume above a
planar set by the product with the remaining two-dimensional simplex.
-/

noncomputable section
open MeasureTheory Matrix Set Finset
open scoped Pointwise ENNReal
namespace EnclosingTetrahedron.Sections.Layer
open Simplex
abbrev V := Vec 4
abbrev J := Fin 5
abbrev W := Vec 2

def box (n : ℕ) (R : ℝ) := {x : Vec n | (∀ j, 0 ≤ x j) ∧ ∑ j, x j ≤ R}

lemma box_eq {R : ℝ} (h : 0 < R) (n : ℕ) : box n R = R • standard n := by
  ext x
  constructor
  · rintro ⟨hx,hs⟩
    refine ⟨R⁻¹ • x,⟨fun j => mul_nonneg (inv_nonneg.mpr h.le) (hx j),?_⟩,smul_inv_smul₀ h.ne' _⟩
    simp only [Pi.smul_apply,smul_eq_mul,← mul_sum, inv_mul_le_iff₀ h,mul_one,hs]
  · rintro ⟨y,⟨hy,hs⟩,rfl⟩
    refine ⟨fun j => mul_nonneg h.le (hy j),?_⟩
    simp only [Pi.smul_apply,smul_eq_mul,← mul_sum]
    simpa using mul_le_mul_of_nonneg_left hs h.le

lemma box_compact {R : ℝ} (h : 0 < R) (n : ℕ) : IsCompact (box n R) := by
  rw [box_eq h]; exact (standard_compact n).image (continuous_const_smul _)

lemma box_volume {R : ℝ} (h : 0 < R) (n : ℕ) :
    (volume (box n R)).toReal = R^n / n.factorial := by
  have eq : box n R = transform (R • (1 : Mat n n)) 0 '' standard n := by
    rw [box_eq h]
    have e : transform (R • (1 : Mat n n)) 0 = (fun x => R • x) := by
      funext x
      simp [transform,Matrix.smul_mulVec]
    rw [e]
    rfl
  rw [eq,volume_transform,det_smul,det_one,mul_one,Fintype.card_fin,abs_of_pos (pow_pos h _),
    volume_standard,ENNReal.toReal_ofReal (by positivity)]
  ring

def coord (R : ℝ) (x : V) : Vec 5 :=
  Fin.cons (α := fun _ => ℝ) (R-∑ i, x i) x

lemma coord_sum (R : ℝ) (x : V) : ∑ j, coord R x j = R := by
  simp [coord, Fin.sum_univ_succ]

lemma mem_box {R : ℝ} {x : V} : x ∈ box 4 R ↔ ∀ i, 0 ≤ coord R x i := by
  simp [box,Fin.forall_fin_succ,coord,sub_nonneg,and_comm]

lemma restore {R : ℝ} {x : Vec 5} (hx : ∑ i, x i = R) :
    coord R (fun i => x i.succ) = x := by
  funext i
  cases i using Fin.cases with
  | zero => simp [coord,← hx,Fin.sum_univ_succ]
  | succ j => rfl

def rotate (σ : Equiv.Perm J) (R : ℝ) (x : V) : V :=
  fun j => coord R x (σ j.succ)

lemma rotate_coord (σ : Equiv.Perm J) (R : ℝ) (x : V) :
    coord R (rotate σ R x) = fun j => coord R x (σ j) := by
  apply restore (x := fun j => coord R x (σ j))
  rw [Equiv.sum_comp σ (coord R x),coord_sum]

private lemma rotate_box (σ : Equiv.Perm J) (R : ℝ) :
    rotate σ R '' box 4 R = box 4 R := by
  have h (τ : Equiv.Perm J) (x : V) (hx : x ∈ box 4 R) : rotate τ R x ∈ box 4 R := by
    rw [mem_box,rotate_coord]
    exact fun i => mem_box.mp hx _
  apply Set.Subset.antisymm
  · rintro _ ⟨x,hx,rfl⟩; exact h σ x hx
  · intro x hx
    refine ⟨_,h σ.symm x hx,?_⟩
    funext j
    change coord R (rotate σ.symm R x) (σ j.succ) = x j
    rw [rotate_coord]; dsimp only; rw [σ.symm_apply_apply]; rfl

private lemma rotate_affine (σ : Equiv.Perm J) (R : ℝ) :
    ∃ (M : Mat 4 4) (b : V), rotate σ R = transform M b := by
  let D : Mat 5 4 := Matrix.of (Fin.cons (α := fun _ => V)
    (fun _ => -1) (1 : Mat 4 4))
  let c : Vec 5 := Fin.cons (α := fun _ => ℝ) R 0
  refine ⟨D.submatrix (fun i : Fin 4 => σ i.succ) id,fun i => c (σ i.succ),?_⟩
  have e (x : V) (j : J) : coord R x j = Simplex.val D c x j := by
    cases j using Fin.cases with
    | zero =>
      have h0 : D 0 = (fun _ => -1) := rfl
      simp [Simplex.val,h0,c,coord,sub_eq_add_neg]
    | succ i =>
      have hs : D i.succ = (1 : Mat 4 4) i := rfl
      simp [Simplex.val,hs,c,coord,Matrix.one_apply,ite_mul]
  funext x i
  rw [← val_eq]
  exact e x _

lemma rotate_volume {R : ℝ} (hr : 0 < R) (σ : Equiv.Perm J) (S : Set V) :
    (volume (rotate σ R '' S)).toReal = (volume S).toReal := by
  obtain ⟨M,b,h⟩ := rotate_affine σ R
  have eq := rotate_box σ R
  rw [h] at eq
  have hv := volume_transform (box 4 R) M b
  rw [eq,box_volume hr] at hv
  have hd := mul_right_cancel₀ (show R^4 / (Nat.factorial 4:ℝ) ≠ 0 by positivity)
    (hv.symm.trans (one_mul _).symm)
  rw [h,volume_transform,hd,one_mul]

private lemma perm {i j k : J} (h : i ≠ j) (hi : k ≠ i) (hj : k ≠ j) :
    ∃ σ : Equiv.Perm J, σ 1 = i ∧ σ 2 = j ∧ σ 3 = k := by
  let a := Equiv.swap (1:J) i
  have ea : a 1 = i := Equiv.swap_apply_left _ _
  let b := a.trans (Equiv.swap (a 2) j)
  have eb : b 2 = j := Equiv.swap_apply_left _ _
  have eb' : b 1 = i := by
    change Equiv.swap (a 2) j (a 1) = i
    rw [Equiv.swap_apply_of_ne_of_ne (a.injective.ne (by decide)) (by rw [ea]; exact h),ea]
  refine ⟨b.trans (Equiv.swap (b 3) k),?_,?_,Equiv.swap_apply_left _ _⟩
  · change Equiv.swap (b 3) k (b 1) = i
    rw [Equiv.swap_apply_of_ne_of_ne (b.injective.ne (by decide)) (by rw [eb'];exact hi.symm),eb']
  · change Equiv.swap (b 3) k (b 2) = j
    rw [Equiv.swap_apply_of_ne_of_ne (b.injective.ne (by decide)) (by rw [eb];exact hj.symm),eb]

def pair (R : ℝ) (x : V) (i j : J) : W := ![coord R x i, coord R x j]

private lemma split_volume (S T : Set W) :
    volume {x : V | ![x 0,x 1] ∈ S ∧ ![x 2,x 3] ∈ T} = volume S * volume T := by
  let f := MeasurableEquiv.piFinSuccAbove (fun _ : Fin 4 => ℝ) 0
  let g := MeasurableEquiv.piFinSuccAbove (fun _ : Fin 3 => ℝ) 0
  let e := MeasurableEquiv.piFinTwo (fun _ => ℝ)
  let h : V ≃ᵐ W × W := ((f.trans ((MeasurableEquiv.refl ℝ).prodCongr g)).trans
    MeasurableEquiv.prodAssoc.symm).trans (e.symm.prodCongr (MeasurableEquiv.refl W))
  have mh : MeasurePreserving h := by
    have m₁ : MeasurePreserving f := volume_preserving_piFinSuccAbove (n := 3) (fun _ => ℝ) 0
    have m₂ : MeasurePreserving g := volume_preserving_piFinSuccAbove (n := 2) (fun _ => ℝ) 0
    have m₃ : MeasurePreserving e := volume_preserving_piFinTwo (fun _ => ℝ)
    exact ((m₁.trans ((MeasurePreserving.id (volume : Measure ℝ)).prod m₂)).trans
      (volume_preserving_prodAssoc (α₁ := ℝ) (β₁ := ℝ) (γ₁ := W)).symm).trans
      (m₃.symm.prod (MeasurePreserving.id (volume : Measure W)))
  have he (x : V) : h x = (![x 0,x 1],![x 2,x 3]) := by
    apply Prod.ext <;> funext i <;> fin_cases i <;> rfl
  have eq : {x : V | ![x 0,x 1] ∈ S ∧ ![x 2,x 3] ∈ T} = h ⁻¹' (S ×ˢ T) := by
    ext x; rw [Set.mem_preimage,he]; rfl
  rw [eq,mh.measure_preimage_equiv]
  exact Measure.prod_prod S T

private lemma fiber {R : ℝ} (hr : 0 < R) {S T : Set W} (hS : volume S ≠ ∞)
    (hT : volume T ≠ ∞) {i j k : J} (h : i ≠ j) (hi : k ≠ i) (hj : k ≠ j)
    (Y : Set V) (hs : ∀ x ∈ Y, pair R x i j ∈ S)
    (ht : ∀ x ∈ Y, ∀ l : J, l ≠ i → l ≠ j → l ≠ k → pair R x k l ∈ T) :
    volume.real Y ≤ volume.real S * volume.real T := by
  obtain ⟨σ,ei,ej,ek⟩ := perm h hi hj
  have sub : rotate σ R '' Y ⊆ {x : V | ![x 0,x 1] ∈ S ∧ ![x 2,x 3] ∈ T} := by
    rintro _ ⟨x,hx,rfl⟩
    change ![coord R x (σ 1),coord R x (σ 2)] ∈ S ∧
      ![coord R x (σ 3),coord R x (σ 4)] ∈ T
    rw [ei,ej,ek]
    exact ⟨hs x hx,ht x hx _ (by rw [← ei]; exact σ.injective.ne (by decide))
      (by rw [← ej]; exact σ.injective.ne (by decide))
      (by rw [← ek]; exact σ.injective.ne (by decide))⟩
  have hvol := measure_mono (μ := volume) sub
  rw [split_volume] at hvol
  rw [Measure.real,← rotate_volume hr σ Y,Measure.real,Measure.real,← ENNReal.toReal_mul]
  exact ENNReal.toReal_mono (ENNReal.mul_ne_top hS hT) hvol

def patch (R : ℝ) (i j : J) (S : Set W) :=
  {x ∈ box 4 R | pair R x i j ∈ S}

lemma patch_bound {R : ℝ} (hr : 0 < R) {i j : J} (h : i ≠ j)
    {S : Set W} (hs : volume S ≠ ∞) :
    volume.real (patch R i j S) ≤ volume.real S * (R^2/2) := by
  obtain ⟨k,_,hk⟩ := exists_mem_notMem_of_card_lt_card
    (show ({i,j} : Finset J).card < (univ : Finset J).card by
      rw [Finset.card_insert_of_notMem (by simpa using h),Finset.card_singleton,card_univ]
      decide)
  have hk' : k ≠ i ∧ k ≠ j := by simpa using hk
  have v : volume.real (box 2 R) = R^2/2 := by
    rw [Measure.real,box_volume hr]; norm_num
  rw [← v]
  apply fiber hr hs (box_compact hr 2).measure_lt_top.ne h hk'.1 hk'.2 (patch R i j S) (fun _ hx => hx.2)
  intro x hx l _ _ hl
  have hx' := mem_box.mp hx.1
  constructor
  · intro a; fin_cases a <;> simp [pair,hx']
  · have e : ({k,l} : Finset J) ⊆ univ := subset_univ _
    have ha := sum_le_sum_of_subset_of_nonneg (f := coord R x) e (fun a _ _ => hx' a)
    rw [coord_sum,sum_insert (by simp [Ne.symm hl]), sum_singleton] at ha
    simpa [pair,Fin.sum_univ_two] using ha

def corner (R : ℝ) (i j k : J) :=
  {x ∈ box 4 R | i ≠ j ∧ k ≠ i ∧ k ≠ j ∧
      coord R x i < 4 ∧ coord R x j < 4 ∧ coord R x k < 4}

lemma corner_bound {R : ℝ} (hr : 0 < R) (i j k : J) :
    volume.real (corner R i j k) ≤ 64*R := by
  obtain h|⟨x,hx⟩ := (corner R i j k).eq_empty_or_nonempty
  · rw [h]; simp [hr.le]
  obtain ⟨_,h,hi,hj,_⟩ := hx
  let S := Set.Icc (0 : W) ![4,4]
  let T := Set.Icc (0 : W) ![4,R]
  have e : 64*R = volume.real S * volume.real T := by
    simp [Measure.real,S,T,Real.volume_Icc_pi,Fin.prod_univ_two,hr.le]
    ring
  rw [e]
  apply fiber (S := S) (T := T) hr isCompact_Icc.measure_lt_top.ne isCompact_Icc.measure_lt_top.ne h hi hj
  · rintro y ⟨hy,_,_,_,ha,hb,_⟩
    have hm := mem_box.mp hy
    constructor <;> intro a <;> fin_cases a <;> simp [pair,hm,ha.le,hb.le]
  · rintro y ⟨hy,_,_,_,_,_,hc⟩ l _ _ _
    have hm := mem_box.mp hy
    have hu : coord R y l ≤ R := (single_le_sum (f := coord R y)
      (fun a _ => hm a) (mem_univ l)).trans_eq (coord_sum R y)
    constructor <;> intro a <;> fin_cases a <;> simp [pair,hm,hc.le,hu]

/-- Double counting gives the coefficient 1/4 in the area term.
The crude bound for three small coordinates only affects order R. -/
private def union₂ (f : J → J → Set V) := ⋃ i ∈ (Finset.univ : Finset J), ⋃ j ∈ (Finset.univ : Finset J), f i j

private lemma union₂_le (f : J → J → Set V) :
    volume.real (union₂ f) ≤ ∑ i, ∑ j, volume.real (f i j) :=
  by
    unfold union₂
    apply (measureReal_biUnion_finset_le _ _).trans
    exact sum_le_sum fun i _ => measureReal_biUnion_finset_le univ (f i)

private def thin (R : ℝ) := union₂ fun i j => ⋃ k ∈ (Finset.univ : Finset J), corner R i j k

private lemma thin_bound {R : ℝ} (hr : 0 < R) :
    volume.real (thin R) ≤ 8000*R := by
  apply (union₂_le _).trans
  calc
    _ ≤ ∑ _ : J, ∑ _ : J, ∑ _ : J, 64*R := by
      apply sum_le_sum; intro i _
      apply sum_le_sum; intro j _
      apply (measureReal_biUnion_finset_le _ _).trans
      exact sum_le_sum fun k _ => corner_bound hr i j k
    _ = _ := by simp [J]; ring

def omitted (B : Set V) (A : ℝ) (i j : J) : Set W :=
  {p | 0 ≤ p 0 ∧ 0 ≤ p 1 ∧
      ∀ y ∈ B, coord A y i ≤ p 0 → p 1 < coord A y j}

structure Body (B : Set V) (A : ℝ) : Prop where
  compact : IsCompact B
  small : ∀ y ∈ B, ∀ j, coord A y j ≤ 4
  touch : ∀ j, ∃ y ∈ B, coord A y j = 0

variable {B : Set V} {A R : ℝ}

private lemma omitted_finite (hb : Body B A) (i j : J) :
    volume (omitted B A i j) ≠ ∞ := by
  have h : omitted B A i j ⊆ Icc (0 : W) (fun _ => 4) := by
    rintro x ⟨h₀,h₁,hn⟩
    obtain ⟨u,hu,eu⟩ := hb.touch i
    obtain ⟨v,hv,ev⟩ := hb.touch j
    have hi : x 0 ≤ 4 := le_of_not_gt fun hh =>
      h₁.not_gt ((hn v hv ((hb.small _ hv _).trans hh.le)).trans_eq ev)
    have hj := (hn u hu (eu.trans_le h₀)).le.trans (hb.small _ hu j)
    constructor <;> intro l <;> fin_cases l <;> assumption
  exact measure_ne_top_of_subset h isCompact_Icc.measure_lt_top.ne

private lemma dominates {x y : V} {t : ℝ} (ht : 0 < t) (hy : y ∈ B)
    (hd : ∀ i, coord A y i ≤ coord (A+t) x i) :
    x ∈ B + t • standard 4 := by
  refine ⟨y,hy,x-y,?_,add_sub_cancel _ _⟩
  rw [← box_eq ht]
  have h := hd 0
  simp only [coord,Fin.cons_zero] at h
  exact ⟨fun j => sub_nonneg.mpr (hd j.succ),by simp only [Pi.sub_apply,sum_sub_distrib]; linarith⟩

private lemma pair_exists (hb : Body B A) {t : ℝ} (ht : 0 < t)
    {x : V} (hx : x ∈ box 4 (A+t)) (hn : x ∉ B + t • standard 4)
    (he : x ∉ thin (A+t)) :
    ∃ i j : J, i ≠ j ∧ ∀ k, k ≠ i → k ≠ j → 4 ≤ coord (A+t) x k := by
  have small : ∃ i, coord (A+t) x i < 4 := by
    by_contra! h
    obtain ⟨y,hy,_⟩ := hb.touch 0
    exact hn (dominates (A := A) ht hy fun k => (hb.small _ hy _).trans (h k))
  obtain ⟨i,hi⟩ := small
  obtain ⟨y,hy,ey⟩ := hb.touch i
  have small' : ∃ j, j ≠ i ∧ coord (A+t) x j < 4 := by
    by_contra! h
    refine hn (dominates (A := A) ht hy ?_)
    intro k
    by_cases hk : k = i
    · rw [hk,ey]; exact mem_box.mp hx _
    exact (hb.small _ hy _).trans (h k hk)
  obtain ⟨j,h,hh⟩ := small'
  refine ⟨i,j,h.symm,fun k hki hkj => le_of_not_gt fun hlt => he ?_⟩
  exact Set.mem_biUnion (Finset.mem_univ i) (Set.mem_biUnion (Finset.mem_univ j) (Set.mem_biUnion (Finset.mem_univ k)
    ⟨hx,h.symm,hki,hkj,hi,hh,hlt⟩))

private lemma missing_pair (hb : Body B A) {t : ℝ} (ht : 0 < t)
    {x : V} (hx : x ∈ box 4 (A+t)) (hn : x ∉ B + t • standard 4)
    (i j : J) (h : ∀ k, k ≠ i → k ≠ j → 4 ≤ coord (A+t) x k) :
    x ∈ patch (A+t) i j (omitted B A i j) := by
  refine ⟨hx,mem_box.mp hx i,mem_box.mp hx j,?_⟩
  intro y hy hi
  change coord A y i ≤ coord (A+t) x i at hi
  change coord (A+t) x j < coord A y j
  by_contra! hj
  refine hn (dominates (A := A) ht hy ?_)
  intro k
  by_cases a : k = i
  · rwa [a]
  by_cases b : k = j
  · rwa [b]
  exact (hb.small _ hy _).trans (h k a b)

private def pieces (ord : J → J → Prop) [DecidableRel ord] (B : Set V)
    (A R : ℝ) (i j : J) : Set V :=
  if ord i j then patch R i j (omitted B A i j) else ∅

private lemma estimate (hb : Body B A) {t : ℝ} (ht : 0 < t) (hr : 0 < A+t)
    (ord : J → J → Prop) [DecidableRel ord] (irr : ∀ i, ¬ord i i)
    (tr : ∀ i j, i ≠ j → ord i j ∨ ord j i) :
    (A+t)^4/24 ≤ volume.real (B + t • standard 4) + 8000*(A+t) +
      ∑ i, ∑ j, if ord i j then volume.real (omitted B A i j) * ((A+t)^2/2) else 0 := by
  let R := A+t
  let D := B + t • standard 4
  let f := pieces ord B A R
  have cover : box 4 R ⊆ D ∪ thin R ∪ union₂ f := by
    intro x hx
    by_cases h : x ∈ D ∪ thin R
    · exact Or.inl h
    obtain ⟨hd,he⟩ := not_or.mp h
    obtain ⟨i,j,hn,hs⟩ := pair_exists hb ht hx hd he
    right
    rcases tr i j hn with h|h
    · apply Set.mem_biUnion (Finset.mem_univ i)
      apply Set.mem_biUnion (Finset.mem_univ j)
      simp only [f,pieces,ite_eq_left h]
      exact missing_pair hb ht hx hd i j hs
    · apply Set.mem_biUnion (Finset.mem_univ j)
      apply Set.mem_biUnion (Finset.mem_univ i)
      simp only [f,pieces,ite_eq_left h]
      exact missing_pair hb ht hx hd j i fun k a b => hs k b a
  have sub : thin R ∪ union₂ f ⊆ box 4 R := by
    rintro x (h|h)
    · simp only [thin,union₂,mem_iUnion,Finset.mem_univ,exists_prop,true_and] at h
      obtain ⟨i,j,k,hx⟩ := h
      exact hx.1
    · simp only [union₂,mem_iUnion,Finset.mem_univ,exists_prop,true_and] at h
      obtain ⟨i,j,hx⟩ := h
      unfold f pieces at hx
      split at hx
      · exact hx.1
      · contradiction
  have fd : IsCompact D := hb.compact.add ((standard_compact 4).image (continuous_const_smul t))
  have hf : volume (D ∪ thin R ∪ union₂ f) ≠ ∞ :=
    measure_ne_top_of_subset (by rw [Set.union_assoc]; exact Set.union_subset_union Set.Subset.rfl sub)
      (fd.union (box_compact hr 4)).measure_lt_top.ne
  have eq : volume.real (box 4 R) = (A+t)^4/24 := by
    rw [Measure.real,box_volume hr]; norm_num [Nat.factorial]
  rw [← eq]
  apply (measureReal_mono cover hf).trans
  apply (measureReal_union_le _ _).trans
  refine add_le_add ((measureReal_union_le _ _).trans (add_le_add le_rfl (thin_bound hr))) ?_
  apply (union₂_le f).trans
  apply sum_le_sum
  intro i _
  apply sum_le_sum
  intro j _
  dsimp only [f,pieces]
  split
  next h => exact patch_bound hr (fun e => irr i (by subst j; exact h)) (omitted_finite hb i j)
  next => simp

def P₂ (B : Set V) (A : ℝ) :=
  A^2 - ∑ i : J, ∑ j : J, if i = j then 0 else volume.real (omitted B A i j)

/-- The lower estimate keeps even the error term explicit. -/
theorem lower (hb : Body B A) {t : ℝ} (ht : 0 < t) (hr : 0 < A+t) :
    (A+t)^4/24 ≤ volume.real (B + t • standard 4) + 8000*(A+t) +
      (A^2-P₂ B A)*((A+t)^2/4) := by
  have f := estimate hb ht hr (· < ·) (fun i => lt_irrefl _) (fun i j h => lt_or_gt_of_ne h)
  have g := estimate hb ht hr (· > ·) (fun i => lt_irrefl _) (fun i j h => (lt_or_gt_of_ne h).symm)
  have h := add_le_add f g
  rw [add_add_add_comm (volume.real _ + _) _ (volume.real _ + _) _] at h
  simp_rw [← sum_add_distrib] at h
  have e (i j : J) :
      (if i < j then volume.real (omitted B A i j)*((A+t)^2/2) else 0) +
      (if i > j then volume.real (omitted B A i j)*((A+t)^2/2) else 0) =
      (if i = j then 0 else volume.real (omitted B A i j))*((A+t)^2/2) := by
    rcases lt_trichotomy i j with a|a|a
    · simp [a,a.ne,not_lt.mpr a.le]
    · simp [a]
    · simp [a,a.ne',not_lt.mpr a.le]
  simp_rw [e,← sum_mul] at h
  unfold P₂
  linarith only [h]

end EnclosingTetrahedron.Sections.Layer






/-!
# Comparing the projected expression with volume

Move to the four gap coordinates omitting index zero. The body contains
a translate of the unit simplex and is contained in the simplex of
width A. Squeeze the quadratic coefficient of the parallel volume.
-/
noncomputable section
open MeasureTheory Set Filter Topology Finset
open scoped Pointwise RealInnerProductSpace
namespace EnclosingTetrahedron.Sections
open Simplex Layer Matrix

private def eu (x : E) : Rd 4 := WithLp.toLp 2 x

private lemma eu_cont : Continuous eu :=
  PiLp.continuous_toLp 2 (fun _ : Fin 4 => ℝ)

private lemma eu_volume (B : Set E) : vol (eu '' B) = volume.real B := by
  have h := (EuclideanSpace.volume_preserving_symm_measurableEquiv_toLp (Fin 4)).symm
  have hh := h.measure_preimage_equiv (eu '' B)
  have he : eu ⁻¹' (eu '' B) = B :=
    Set.preimage_image_eq _ (show Function.Injective eu from fun _ _ h => congrArg WithLp.ofLp h)
  change volume (eu ⁻¹' (eu '' B)) = _ at hh
  rw [he] at hh
  exact congrArg ENNReal.toReal hh.symm

private def delta : Set (Rd 4) := eu '' standard 4

private lemma delta_mem (x : Rd 4) :
    x ∈ delta ↔ (∀ i, 0 ≤ x i) ∧ ∑ i, x i ≤ 1 := by
  constructor
  · rintro ⟨x,hx,rfl⟩; exact hx
  · intro hx; exact ⟨WithLp.ofLp x,hx,rfl⟩

private lemma delta_poly : HasHRep delta := by
  let v : Rd 4 := eu fun _ => 1
  have hv (x : Rd 4) : ⟪v,x⟫ = ∑ i, x i := by
    simp [v,eu,PiLp.inner_apply,RCLike.inner_apply]
  apply hasHRep_of_list
    (show delta.Nonempty from ⟨_,0,standard_zero _,rfl⟩)
    ((standard_compact 4).image eu_cont).isBounded
    ((v,1) :: (List.finRange 4).map (fun i => (-EuclideanSpace.single i (1:ℝ),0)))
  ext x
  rw [delta_mem]
  simp only [Set.mem_ofPred_eq,List.forall_mem_cons,List.forall_mem_map,List.mem_finRange,
    forall_true_left,hv,inner_neg_left,EuclideanSpace.inner_single_left,
    RCLike.conj_to_real,one_mul,neg_nonpos]
  exact and_comm

private lemma delta_int : (interior delta).Nonempty := by
  let D : Set (Rd 4) := {x | (∀ i, 0 < x i) ∧ ∑ i, x i < 1}
  have ho : IsOpen D := by
    simp only [D,Set.ofPred_and,Set.ofPred_forall]
    exact (isOpen_iInter_of_finite fun i => isOpen_lt (by fun_prop) (by fun_prop)).inter
      (isOpen_lt (by fun_prop) (by fun_prop))
  have hs : D ⊆ delta := fun x hx => (delta_mem x).mpr ⟨fun i => (hx.1 i).le,hx.2.le⟩
  refine ⟨_,interior_maximal hs ho (show eu (fun _ => 1/8) ∈ D from ?_)⟩
  norm_num [D,eu]

lemma upper {B : Set E} (hk : IsCompact B) (hc : Convex ℝ B)
    {w : E} (inner : w +ᵥ standard 4 ⊆ B)
    {A : ℝ} (ha : 0 < A) (outer : B ⊆ box 4 A) {t : ℝ} (ht : 0 < t) :
    volume.real (B+t • standard 4) ≤
    (1+4*t+6*t^2)*volume.real B + (4*A*t^3+t^4)/24 := by
  let K := -eu w +ᵥ (eu '' B)
  have compact : IsCompact K := (hk.image eu_cont).image (continuous_const.add continuous_id)
  have conv : Convex ℝ K := by
    rintro _ ⟨_,⟨x,hx,rfl⟩,rfl⟩ _ ⟨_,⟨y,hy,rfl⟩,rfl⟩ a b ha hb he
    refine ⟨_,⟨_,hc hx hy ha hb he,rfl⟩,?_⟩
    change -eu w + (a • eu x + b • eu y) = a • (-eu w + eu x) + b • (-eu w + eu y)
    rw [smul_add,smul_add,add_add_add_comm (a • _) (a • _),← add_smul,he,one_smul]
  have hs : delta ⊆ K := by
    rintro _ ⟨x,hx,rfl⟩
    refine ⟨_,⟨w+x,inner (Set.vadd_mem_vadd_set hx),rfl⟩,?_⟩
    change -eu w + (eu w + eu x) = eu x
    abel
  have ho : K ⊆ -eu w +ᵥ A • delta := by
    rw [box_eq ha] at outer
    rintro _ ⟨_,⟨x,hx,rfl⟩,rfl⟩
    obtain ⟨y,hy,rfl⟩ := outer hx
    exact ⟨_,⟨_,⟨y,hy,rfl⟩,rfl⟩,rfl⟩
  have sum : K + t • delta = -eu w +ᵥ eu '' (B+t • standard 4) := by
    ext z; constructor
    · rintro ⟨_,⟨_,⟨x,hx,rfl⟩,rfl⟩,_,⟨_,⟨y,hy,rfl⟩,rfl⟩,rfl⟩
      refine ⟨_,⟨_,⟨x,hx,_,⟨y,hy,rfl⟩,rfl⟩,rfl⟩,?_⟩
      exact (add_assoc (-eu w) (eu x) (t • eu y)).symm
    · rintro ⟨_,⟨_,⟨x,hx,_,⟨y,hy,rfl⟩,rfl⟩,rfl⟩,rfl⟩
      exact ⟨_,⟨_,⟨x,hx,rfl⟩,rfl⟩,_,⟨_,⟨y,hy,rfl⟩,rfl⟩,add_assoc (-eu w) (eu x) (t • eu y)⟩
  have he (S : Set E) : vol (-eu w +ᵥ (eu '' S)) = volume.real S := by
    rw [vol,measure_vadd]
    exact eu_volume S
  have hd : vol delta = 1/24 := by
    rw [delta,eu_volume,Measure.real,volume_standard,ENNReal.toReal_ofReal (by positivity)]
    norm_num [Nat.factorial]
  have h := parallel compact conv delta_poly delta_int hs ha ho ht
  rw [sum,he,hd,show vol K = _ from he B] at h
  linarith only [h]

private lemma coefficient {A U V : ℝ} (h : ∀ t : ℝ, 0 < t →
    (A+t)^4/24 ≤ (1+4*t+6*t^2)*V + (4*A*t^3+t^4)/24 + 8000*(A+t) +
      (A^2-U)*((A+t)^2/4)) : U ≤ 24*V := by
  let f (s : ℝ) := 24*V + s*(16*V+32000+2*A*(A^2-U)-2*A^3/3) +
    s^2*(4*V+32000*A+A^2*(A^2-U)-A^4/6)
  have hf : Continuous f := by unfold f; fun_prop
  have lim : Tendsto f (𝓝[>] (0:ℝ)) (𝓝 (24*V)) := by
    have hz : f 0 = 24*V := by simp [f]
    rw [← hz]
    exact hf.continuousWithinAt
  apply ge_of_tendsto lim
  filter_upwards [self_mem_nhdsWithin] with s hs
  have hp : 0 < s := hs
  have hh := h s⁻¹ (by positivity)
  field_simp at hh
  unfold f
  apply le_of_mul_le_mul_left _ (pow_pos hp 2)
  linarith only [hh]

theorem comparison {B : Set E} {A : ℝ} (hb : Body B A) (hc : Convex ℝ B)
    {w : E} (h : w +ᵥ standard 4 ⊆ B) (ha : 0 < A) (ho : B ⊆ box 4 A) :
    P₂ B A ≤ 24*volume.real B := by
  apply coefficient (A := A)
  intro t ht
  exact (lower hb ht (add_pos ha ht)).trans
    (add_le_add (add_le_add (upper hb.compact hc h ha ho ht) le_rfl) le_rfl)

namespace Frame

variable {K : Set E} (F : Frame K)

/-- Drop coordinate zero in the opposite simplex. -/
def g (x : E) : E := fun i => F.gap i.succ x

def body := F.g '' K

lemma g_eq : F.g = transform (-(F.rows.submatrix (0:I).succAbove id))
    (fun i => F.width i.succ - F.off i.succ) := by
  funext x j
  rw [← val_eq]
  simp [g,gap,y,Simplex.val]
  ring

lemma reinsert (x : E) : coord F.A (F.g x) = fun i => F.gap i x :=
  restore (x := fun i => F.gap i x) (F.gap_sum x)

lemma frame_body (hk : IsCompact K) (hn : K.Nonempty) : Body F.body F.A := by
  constructor
  · rw [body,g_eq]; exact transform_compact hk _ _
  · rintro _ ⟨x,hx,rfl⟩ j
    rw [reinsert]
    obtain ⟨w,hw,hw',_⟩ := F.max_y hk hn j
    have h := single_le_sum (f := F.y w) (fun i _ => F.nonneg w hw i) (mem_univ j)
    rw [F.sum_y,hw'] at h
    exact (sub_le_self _ (F.nonneg _ hx j)).trans h
  · intro j
    obtain ⟨w,hw,hw',_⟩ := F.max_y hk hn j
    exact ⟨_,⟨w,hw,rfl⟩,by simp [F.reinsert,gap,hw']⟩

lemma contained (hk : IsCompact K) : F.body ⊆ box 4 F.A := by
  rintro _ ⟨x,hx,rfl⟩
  rw [mem_box,F.reinsert]
  exact fun i => F.gap_nonneg hk i hx

lemma body_convex (hc : Convex ℝ K) : Convex ℝ F.body := by
  rintro _ ⟨x,hx,rfl⟩ _ ⟨y,hy,rfl⟩ a b ha hb he
  refine ⟨_,hc hx hy ha hb he,?_⟩
  funext j
  change F.gap j.succ (a • x + b • y) = a * F.gap j.succ x + b * F.gap j.succ y
  rw [show b = 1 - a by linarith,F.gap_mix]

lemma inner_simplex (hk : IsCompact K) (hc : Convex ℝ K) (hn : K.Nonempty) :
    (fun j : Fin 4 => F.width j.succ - 1) +ᵥ standard 4 ⊆ F.body := by
  let w : E := fun j => F.width j.succ - 1
  let v : I → E := fun i j => w j + if i = j.succ then 1 else 0
  have hv : Set.range v ⊆ F.body := by
    rintro _ ⟨i,rfl⟩
    obtain ⟨x,hx,he,hh⟩ := F.contact hk hc hn i
    refine ⟨x,hx,?_⟩
    funext j
    dsimp only [g,gap,v,w]
    split
    next e => rw [← e,he]; ring
    next e => rw [hh _ (Ne.symm e)]; ring
  have h := convexHull_min hv (F.body_convex hc)
  have hd : edges v = 1 := by
    ext i j
    simp [edges,v,Matrix.one_apply,eq_comm]
  have h0 : v 0 = w := by ext j; simp [v,Ne.symm (Fin.succ_ne_zero j)]
  rw [hull_eq,hd,h0] at h
  rintro _ ⟨x,hx,rfl⟩
  exact h ⟨_,hx,by change transform 1 w x = w+x; simp [transform,add_comm]⟩

lemma projected_eq : F.projected = P₂ F.body F.A := by
  have e (i j : I) : omitted F.body F.A i j = F.missing i j := by
    ext p
    simp only [omitted,body,missing,Set.mem_ofPred_eq,Set.forall_mem_image,F.reinsert]
  unfold projected P₂
  congr 1
  simp only [e,sum_div]
  apply sum_congr rfl
  intro i _
  apply sum_congr rfl
  intro j _
  rw [loss, Measure.real]
  split <;> ring

theorem compare (hk : IsCompact K) (hc : Convex ℝ K) (hn : K.Nonempty) :
    F.projected ≤ F.normalizedVolume := by
  have h := comparison (F.frame_body hk hn) (F.body_convex hc)
    (F.inner_simplex hk hc hn) (by linarith [F.scale hk hn]) (F.contained hk)
  rw [← F.projected_eq,body,g_eq,Measure.real,volume_transform,Matrix.det_neg,Fintype.card_fin] at h
  simpa [normalizedVolume,mul_assoc] using h

end Frame

/-- The unrestricted four-dimensional bound, with no certificate or
geometric comparison hypothesis. -/
theorem ratio_bound {K : Set E} (hk : IsCompact K) (hc : Convex ℝ K)
    (hi : (interior K).Nonempty) : ratio K ≤ 256000000 / 8135759 :=
  ratio_bound_of_comparison hk hc hi fun F => F.compare hk hc (hi.mono interior_subset)


/-- An actual five-vertex enclosure attaining the minimum, with its
Lebesgue volume bounded in terms of the original body. -/
theorem enclosing_simplex_four {K : Set E} (hk : IsCompact K) (hc : Convex ℝ K)
    (hi : (interior K).Nonempty) :
    ∃ v : Fin 5 → E, AffineIndependent ℝ v ∧ K ⊆ convexHull ℝ (Set.range v) ∧
      (volume (convexHull ℝ (Set.range v))).toReal = minimum K ∧
      (volume (convexHull ℝ (Set.range v))).toReal ≤
        256000000 / 8135759 * (volume K).toReal := by
  obtain ⟨F⟩ := exists_frame hk hi
  let M := F.rows.submatrix (0:I).succAbove id
  let b := F.off ∘ (0:I).succAbove
  let A := (1/4:ℝ) • M
  let d := (1/4:ℝ) • b
  have hd : 0 < |M.det| := F.pos
  have e : |A.det| = |M.det| / 4^4 := by
    unfold A
    rw [Matrix.det_smul, Fintype.card_fin,abs_mul,
      abs_of_pos (by positivity : (0:ℝ) < (1/4)^4)]
    ring
  have ha : 0 < |A.det| := by rw [e]; positivity
  have fit : Fits K A d 1 := by
    intro x hx
    have he (j : Fin 4) : Simplex.val A d x j = (1/4)*Simplex.val M b x j := by
      simp [Simplex.val,A,d,mul_add,mul_sum,mul_assoc]
    have h : (∀ j, 0 ≤ Simplex.val M b x j) ∧ ∑ j, Simplex.val M b x j ≤ 4 :=
      F.encloses x hx
    simp only [he,← mul_sum]
    exact ⟨fun j => mul_nonneg (by norm_num) (h.1 j),by linarith [h.2]⟩
  have best : Bound K |A.det| := by rw [e]; exact F.best
  have hmin := le_antisymm (minimum_le fit ha) (best.lower (enclosable hk))
  let c := -(A⁻¹ *ᵥ d)
  let v : Fin 5 → E := Fin.cons (α := fun _ => E) c fun j => (A⁻¹).col j + c
  have he : edges v = A⁻¹ := by ext i j; simp [edges,v,Matrix.col]
  have hv : convexHull ℝ (Set.range v) = region A d := by
    rw [hull_eq,he,region_image A d (abs_pos.mp ha)]; rfl
  refine ⟨v,(independent v).mpr ?_,by rw [hv];exact fun x hx => fit x hx,?_,?_⟩
  · rw [he]; simp [Matrix.det_nonsing_inv,abs_pos.mp ha]
  · rw [hv,volume_region A d ha,hmin]
  · have pos : 0 < (volume K).toReal := ENNReal.toReal_pos
      (ne_of_gt ((isOpen_interior.measure_pos volume hi).trans_le (measure_mono interior_subset)))
      hk.measure_lt_top.ne
    rw [hv,volume_region A d ha,← hmin]
    exact (div_le_iff₀ pos).mp (ratio_bound hk hc hi)

end EnclosingTetrahedron.Sections
