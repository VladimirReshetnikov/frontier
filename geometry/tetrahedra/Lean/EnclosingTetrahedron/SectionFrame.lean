import EnclosingTetrahedron.SectionSeparation

/-!
# Centroid contact and changes of simplex coordinates

A first variation of diagonal enclosures proves centroid contact.
The signed deleted-row determinants of five balanced rows agree, so
each omitted coordinate gives an optimal chart of the same volume.
-/

open Finset Matrix Filter Topology MeasureTheory
noncomputable section
namespace EnclosingTetrahedron.Sections
open Simplex

private lemma first_variation (d : E) (c : ℝ)
    (h : ∀ᶠ t : ℝ in 𝓝[>] 0, (∏ j, (1+t*d j)) ≤ (4+t*c)^4 * (1/4^4)) :
    ∑ j, d j ≤ c := by
  let g := fun t : ℝ => (∏ j, (1+t*d j)) - (4+t*c)^4 * (1/4^4)
  have hd (j : Fin 4) : HasDerivAt (fun t : ℝ => 1+t*d j) (d j) 0 := by
    simpa using (((hasDerivAt_id' (0:ℝ)).mul_const (d j)).const_add 1)
  have hc : HasDerivAt (fun t : ℝ => 4+t*c) c 0 := by
    simpa using (((hasDerivAt_id' (0:ℝ)).mul_const c).const_add 4)
  have hg : HasDerivAt g ((∑ j, d j)-c) 0 := by
    have h₁ := (((hd 0).mul (hd 1)).mul (hd 2)).mul (hd 3)
    have h₂ := (hc.pow 4).mul_const (1/4^4)
    unfold g
    rw [Fin.sum_univ_four]
    simp only [Fin.prod_univ_four]
    convert h₁.sub h₂ using 1
    all_goals first | rfl | (norm_num; ring)
  have hl : (∑ j, d j)-c ≤ 0 := by
    apply le_of_tendsto hg.tendsto_slope_zero_right
    filter_upwards [h, self_mem_nhdsWithin] with t he ht
    have ht' : 0 < t := ht
    have gz : g 0 = 0 := by norm_num [g]
    rw [zero_add, gz, sub_zero, smul_eq_mul]
    exact mul_nonpos_of_nonneg_of_nonpos (by positivity) (sub_nonpos.mpr he)
  exact sub_nonpos.mp hl

/-- The point (1,1,1,1) is the centroid of the omitted facet. -/
lemma centroid {B : Set E} (hk : IsCompact B) (hc : Convex ℝ B) (hne : B.Nonempty)
    (ho : Optimal B) (hb : ∀ y ∈ B, (∀ j, 0 ≤ y j) ∧ 0 ≤ ht y) :
    (fun _ => (1:ℝ)) ∈ B := by
  by_contra hn
  obtain ⟨f,c,hf,hc'⟩ := geometric_hahn_banach_closed_point hc hk.isClosed hn
  let d : E := fun j => f (Pi.single j 1)
  have ev (x : E) : f x = ∑ j, d j * x j := by
    have eq : x = ∑ j, x j • (Pi.single j 1 : E) := by
      ext i; simp [Finset.sum_apply,Pi.single_apply]
    conv_lhs => rw [eq,map_sum]
    simp only [map_smul, smul_eq_mul, d, mul_comm]
  rw [ev] at hc'
  simp only [mul_one] at hc'
  refine hc'.not_ge (first_variation d c ?_)
  have good : ∀ᶠ t : ℝ in 𝓝[>] 0, ∀ j, 0 < 1+t*d j := by
    rw [eventually_all]
    intro j
    have ht : Tendsto (fun t : ℝ => 1+t*d j) (𝓝[>] 0) (𝓝 (1+0*d j)) :=
      (show Continuous (fun t : ℝ => 1+t*d j) by fun_prop).continuousWithinAt
    exact ht.eventually (lt_mem_nhds (by norm_num))
  filter_upwards [good, self_mem_nhdsWithin] with t hp ht'
  have ht₀ : 0 < t := ht'
  let D := Matrix.diagonal (fun j => 1+t*d j)
  have fit : Fits B D 0 (4+t*c) := by
    intro x hx
    have e (j : Fin 4) : Simplex.val D 0 x j = (1+t*d j)*x j := by
      simp [Simplex.val,D,Matrix.diagonal_apply,ite_mul]
    simp only [e]
    refine ⟨fun j => mul_nonneg (hp j).le ((hb x hx).1 j), ?_⟩
    have l := mul_le_mul_of_nonneg_left (hf x hx).le ht₀.le
    rw [ev,mul_sum] at l
    simp only [← mul_assoc] at l
    simp only [add_mul, one_mul, sum_add_distrib]
    exact add_le_add (sub_nonneg.mp (hb x hx).2) l
  obtain ⟨y,hy⟩ := hne
  have hw := (sum_nonneg (s := univ) fun j _ => (fit y hy).1 j).trans (fit y hy).2
  have h := (le_abs_self _).trans (Bound.scale ho _ _ hw fit)
  rwa [det_diagonal] at h

abbrev I := Fin 5

/-- Affine coordinates y with sum four. Removing any one row gives
a map to four explicit coordinates. -/
structure Frame (K : Set E) where
  rows : Mat 5 4
  off : Vec 5
  balanced : ∀ j, ∑ i, rows i j = 0
  total : ∑ i, off i = 4
  nonneg : ∀ x ∈ K, ∀ i, 0 ≤ Simplex.val rows off x i
  pos : 0 < |(rows.submatrix (0 : I).succAbove id).det|
  best : Bound K (|(rows.submatrix (0 : I).succAbove id).det| / 4^4)

private lemma same_cof (M : Mat 5 4) (hM : ∀ j, ∑ i, M i j = 0) (i j : I) :
    cof M i = cof M j := by
  let u : Vec 5 := fun k => (if k = i then 1 else 0) - (if k = j then 1 else 0)
  have hz : (1 : Vec 5) ᵥ* col u M = 0 := by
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
variable {K : Set E} (F : Frame K)

def y (x : E) : Vec 5 := Simplex.val F.rows F.off x

def chart (i : I) (x : E) : E := fun j => F.y x (i.succAbove j)

lemma chart_eq (i : I) : F.chart i =
    transform (F.rows.submatrix i.succAbove id) (F.off ∘ i.succAbove) := by
  funext x
  rw [← val_eq]
  rfl

lemma sum_y (x : E) : ∑ i, F.y x i = 4 := by
  simp only [y,Simplex.val,sum_add_distrib,total]
  rw [sum_comm]
  simp [← sum_mul,F.balanced]

lemma height (i : I) (x : E) : ht (F.chart i x) = F.y x i := by
  have h := F.sum_y x
  rw [Fin.sum_univ_succAbove _ i] at h
  unfold ht chart
  linarith

lemma chart_det (i : I) : |(F.rows.submatrix i.succAbove id).det| =
    |(F.rows.submatrix (0 : I).succAbove id).det| := by
  simpa [cof, abs_mul] using congrArg abs (same_cof F.rows F.balanced i 0)

lemma chart_optimal (i : I) : Optimal (F.chart i '' K) := by
  rw [F.chart_eq]
  intro A b hf
  let M := F.rows.submatrix i.succAbove id
  let v := F.off ∘ i.succAbove
  have fits : Fits K (A*M) (transform A b v) 1 := by
    intro x hx
    have h := hf (transform M v x) ⟨x,hx,rfl⟩
    simp only [val_eq,transform_comp] at h ⊢
    exact h
  have h := F.best _ _ fits
  rw [det_mul,abs_mul,show |M.det| = _ from F.chart_det i] at h
  apply le_of_mul_le_mul_right _ F.pos
  linarith only [h]

lemma compact (hk : IsCompact K) (i : I) : IsCompact (F.chart i '' K) := by
  rw [F.chart_eq]
  exact transform_compact hk _ _

lemma convex (hc : Convex ℝ K) (i : I) : Convex ℝ (F.chart i '' K) := by
  rw [F.chart_eq]
  rintro _ ⟨x,hx,rfl⟩ _ ⟨y,hy,rfl⟩ a b ha hb h
  refine ⟨_,hc hx hy ha hb h,?_⟩
  rw [transform, mulVec_add, mulVec_smul, mulVec_smul, transform, transform,
    smul_add,smul_add]
  have e (w : E) : a • w + b • w = w := by rw [← add_smul, h,one_smul]
  rw [add_add_add_comm (a • _) (a • _ : E),e]

lemma chart_box (i : I) (x : E) (hx : x ∈ F.chart i '' K) :
    (∀ j, 0 ≤ x j) ∧ 0 ≤ ht x := by
  obtain ⟨z,hz,rfl⟩ := hx
  rw [F.height]
  exact ⟨fun _ => F.nonneg z hz _, F.nonneg z hz i⟩

lemma contact (hk : IsCompact K) (hc : Convex ℝ K) (hne : K.Nonempty) (i : I) :
    ∃ x ∈ K, F.y x i = 0 ∧ ∀ j, j ≠ i → F.y x j = 1 := by
  obtain ⟨x,hx,he⟩ := centroid (F.compact hk i) (F.convex hc i) (hne.image _)
    (F.chart_optimal i) (F.chart_box i)
  refine ⟨x,hx, ?_, ?_⟩
  · rw [← F.height, he]
    norm_num [ht]
  · intro j
    induction j using i.succAboveCases with
    | x => simp
    | p k => exact fun _ => congrFun he k

lemma section_row (hk : IsCompact K) (hc : Convex ℝ K) (hne : K.Nonempty) (i : I) :
    ∃ (t u : ℝ) (x : Fin 4 → E), 0 < t ∧ 0 < u ∧ t*u^3 = 1 ∧
      (∀ j, x j ∈ K ∧ F.y (x j) i = t) ∧
      4 + 3*u - t ≤ ∑ j, F.y (x j) (i.succAbove j) := by
  obtain ⟨y,hy,h₀,_⟩ := F.contact hk hc hne i
  obtain ⟨z,hz,_,h₁⟩ := F.contact hk hc hne (i.succAbove 0)
  obtain ⟨t,u,X,ht,hu,he,hm,hs⟩ :=
    common_height (F.compact hk i) (F.convex hc i) (F.chart_optimal i)
      (fun x hx => (F.chart_box i x hx).2)
      ⟨_,⟨y,hy,rfl⟩,by rw [F.height,h₀]⟩
      ⟨_,⟨z,hz,rfl⟩,by rw [F.height,h₁ i (Fin.succAbove_ne _ _).symm]⟩
  choose x hx ex using fun j => (hm j).1
  refine ⟨t,u,x,ht,hu,he,fun j => ⟨hx j,?_⟩,hs.trans_eq ?_⟩
  · rw [← F.height,ex,(hm j).2]
  · exact sum_congr rfl fun j _ => congrFun (ex j).symm j

end Frame
end EnclosingTetrahedron.Sections
