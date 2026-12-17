import EnclosingTetrahedron.CommonSections
import EnclosingTetrahedron.SectionAreas
import EnclosingTetrahedron.SectionExistence

/-!
# From a convex body to the five-section bound

The projected-area expression uses actual planar Lebesgue measures.
All finite constraints in CommonSections.Data are consequences of the
geometry. The comparison with four-dimensional volume is isolated below.
-/
noncomputable section
open Finset Matrix MeasureTheory
namespace EnclosingTetrahedron.Sections
open Simplex
namespace Frame

variable {K : Set E} (F : Frame K)

lemma gap_sum (x : E) : ∑ j, F.gap j x = F.A := by
  simp only [gap,sum_sub_distrib,F.sum_y,A]

lemma scale (hk : IsCompact K) (hn : K.Nonempty) : 4 ≤ F.A := by
  obtain ⟨x,hx⟩ := hn
  have ha : 0 ≤ F.A := by
    rw [← F.gap_sum x]
    exact sum_nonneg fun j _ => F.gap_nonneg hk j hx
  let i : I := 0
  let b : E := fun j => F.width (i.succAbove j)
  have hfit : Fits (F.chart i '' K) (-1 : Mat 4 4) b F.A := by
    rintro _ ⟨y,hy,rfl⟩
    have e (j : Fin 4) :
        Simplex.val (-1 : Mat 4 4) b (F.chart i y) j = F.gap (i.succAbove j) y := by
      simp [Simplex.val,Matrix.one_apply,ite_mul,b,chart,gap,sub_eq_add_neg]
    simp only [e]
    refine ⟨fun _ => F.gap_nonneg hk _ hy, ?_⟩
    have h := F.gap_sum y
    rw [Fin.sum_univ_succAbove _ i] at h
    exact (le_add_of_nonneg_left (F.gap_nonneg hk i hy)).trans_eq h
  have h := Bound.scale (F.chart_optimal i) _ _ ha hfit
  rw [det_neg,det_one,Fintype.card_fin] at h
  apply le_of_pow_le_pow_left₀ (n := 4) (by decide) ha
  norm_num at h
  linarith only [h]

lemma width_range (hk : IsCompact K) (hc : Convex ℝ K) (hn : K.Nonempty)
    (i : I) : F.width i ∈ Set.Icc (1:ℝ) 4 := by
  obtain ⟨x,hx,he,hm⟩ := F.max_y hk hn i
  obtain ⟨w,hw,_,ew⟩ := F.contact hk hc hn (i.succAbove 0)
  refine ⟨(ew i (Fin.succAbove_ne _ _).symm).symm.trans_le (hm w hw),?_⟩
  rw [← he,← F.sum_y x]
  exact single_le_sum (f := F.y x) (fun j _ => F.nonneg x hx j) (mem_univ i)

/-- The normalized second projected-area expression of Section 4. -/
def projected : ℝ := F.A^2 - (∑ i, ∑ j, F.loss i j)/2

theorem data (hk : IsCompact K) (hc : Convex ℝ K) (hn : K.Nonempty) :
    ∃ d : CommonSections.Data, d.A = F.A ∧ d.a = F.width ∧ d.loss = F.loss := by
  choose q hq eq hmax using F.max_y hk hn
  choose t u x ht hu he hm hs using F.section_row hk hc hn
  let p := fun (i j : I) => F.gap j (q i)
  let z := fun (i : I) => i.insertNth (α := fun _ => ℝ) (0:ℝ) (fun j => F.gap (i.succAbove j) (x i j))
  have ep (i : I) : F.gap i (q i) = 0 := sub_eq_zero.mpr (eq i).symm
  have zp (i : I) (k : Fin 4) : z i (i.succAbove k) = F.gap (i.succAbove k) (x i k) := by
    simp [z]
  refine ⟨⟨F.A,F.width,t,u,p,z,F.loss,F.scale hk hn,F.width_range hk hc hn,
    by unfold A; ring,?_,hu,he,fun i => F.gap_sum (q i),?_,?_,?_,?_⟩,rfl,rfl,rfl⟩
  · intro i
    exact ⟨ht i, (hm i 0).2.symm.trans_le (hmax i _ (hm i 0).1)⟩
  · intro i j
    exact sub_le_self _ (F.nonneg _ (hq j) i)
  · intro i j
    induction j using i.succAboveCases with
    | x => simp [z]
    | p k => rw [zp]; exact F.gap_nonneg hk _ (hm i k).1
  · intro i
    rw [Fin.sum_univ_succAbove _ i,show z i i = 0 by simp [z],zero_add]
    simp only [zp,gap,sum_sub_distrib]
    unfold A
    rw [Fin.sum_univ_succAbove F.width i]
    linarith only [hs i]
  · intro i j
    induction j using i.succAboveCases with
    | x => simp [loss,p,ep]
    | p k =>
      rw [zp]
      have h := F.polygon hk hc i (i.succAbove k) (hq i) (hq _) (hm i k).1 (ep i) (ep _)
      rw [show F.gap i (x i k) = F.width i - t i by rw [gap,(hm i k).2]] at h
      exact h

theorem projected_bound (hk : IsCompact K) (hc : Convex ℝ K) (hn : K.Nonempty)
    (hA : F.A ≤ 33/4) :
    8135759/1000000 + 33/1250*(F.A-4)^2 ≤ F.projected := by
  obtain ⟨d,ha,_,hl⟩ := F.data hk hc hn
  have h := CommonSections.improved d (ha.trans_le hA)
  rwa [CommonSections.Data.H₂,ha,hl] at h

/- For large A the comparison H ≥ A is actually unnecessary.
Three fixed tangent parameters suffice, including at height four. -/
private lemma large_support {x t u A : ℝ} (hx : x ∈ Set.Icc (1:ℝ) 4)
    (ha : 8 ≤ A) (ht : 0 < t) (hu : 0 < u) (he : t*u^3 = 1) :
    (17/2)*x - 4 ≤ x^2 + (A-x)*t + 3*x*u := by
  have hx' : 0 ≤ x := by linarith [hx.1]
  have aux (c : ℝ) (h : (1+c^4)*x ≤ A) :
      x^2 + 4*c*x ≤ x^2 + (A-x)*t + 3*x*u := by
    linarith only [mul_le_mul_of_nonneg_right h ht.le,
      mul_le_mul_of_nonneg_left (FiveSections.tangent hu he c) hx']
  rcases le_total x 3 with h|h
  · exact le_trans (by linarith [sq_nonneg (x-2)]) (aux (9/8) (by linarith))
  rcases le_total x (7/2) with k|k
  · exact le_trans (by nlinarith [sq_nonneg (x-3)]) (aux (17/16) (by linarith))
  · exact le_trans (by nlinarith [sq_nonneg (x-7/2)]) (aux 1 (by linarith [hx.2]))

private lemma large (d : CommonSections.Data) (ha : 8 ≤ d.A) :
    7+d.A/4 ≤ d.H₂ := by
  have row (i : CommonSections.I) :
      ∑ j, d.loss i j ≤ 2*d.A*d.a i - (17/2)*d.a i + 4 := by
    have h := sum_le_sum (s := univ) fun j _ => (d.polygon i j).trans
      (add_le_add le_rfl (mul_le_mul_of_nonneg_right (d.cap i j) (d.positive i j)))
    rw [sum_add_distrib,← sum_mul,d.endpoint,← mul_sum] at h
    have hs := mul_le_mul_of_nonneg_left (d.rowSum i) (show 0 ≤ d.a i by linarith [(d.box i).1])
    linarith only [h,hs,large_support (d.box i) ha (d.height i).1 (d.root_pos i) (d.root i)]
  have h := sum_le_sum (s := univ) fun i _ => row i
  simp only [sum_add_distrib,sum_sub_distrib, ← mul_sum,d.total,sum_const,card_univ,
    Fintype.card_fin,nsmul_eq_mul] at h
  norm_num [CommonSections.I] at h
  unfold CommonSections.Data.H₂
  linarith only [h]

theorem projected_lower (hk : IsCompact K) (hc : Convex ℝ K) (hn : K.Nonempty) :
    8135759/1000000 ≤ F.projected := by
  rcases le_total F.A (33/4) with h|h
  · linarith only [F.projected_bound hk hc hn h, sq_nonneg (F.A-4)]
  obtain ⟨d,ha,_,hl⟩ := F.data hk hc hn
  have he := large d (by linarith)
  rw [CommonSections.Data.H₂,ha,hl] at he
  unfold projected
  linarith only [he,h]

def normalizedVolume : ℝ := 24 * |(F.rows.submatrix (0 : I).succAbove id).det| *
    (volume K).toReal

lemma encloses : Fits K (F.rows.submatrix (0 : I).succAbove id)
    (F.off ∘ (0 : I).succAbove) 4 := by
  intro x hx
  change (∀ j, 0 ≤ F.chart 0 x j) ∧ ∑ j, F.chart 0 x j ≤ 4
  have h := F.chart_box 0 _ ⟨x,hx,rfl⟩
  exact ⟨h.1,sub_nonneg.mp h.2⟩

theorem volume_bound (hk : IsCompact K) (hc : Convex ℝ K) (hn : K.Nonempty)
    (hv : F.projected ≤ F.normalizedVolume) :
    ratio K ≤ 256000000 / 8135759 := by
  have hp := (F.projected_lower hk hc hn).trans hv
  unfold normalizedVolume at hp
  let M := F.rows.submatrix (0 : I).succAbove id
  let b := F.off ∘ (0 : I).succAbove
  have hd : 0 < |M.det| := F.pos
  have hvol : 0 < (volume K).toReal := by
    by_contra! h
    have h' := mul_nonpos_of_nonneg_of_nonpos
      (show 0 ≤ 24*|M.det| by positivity) h
    change 8135759/1000000 ≤ 24 * |M.det| * (volume K).toReal at hp
    linarith
  have hf : Fits K ((1/4:ℝ) • M) ((1/4:ℝ) • b) 1 := by
    intro x hx
    have he (j : Fin 4) : Simplex.val ((1/4:ℝ) • M) ((1/4:ℝ) • b) x j =
        (1/4)*Simplex.val M b x j := by
      simp [Simplex.val, mul_add, mul_sum,mul_assoc]
    have h : (∀ j, 0 ≤ Simplex.val M b x j) ∧ ∑ j, Simplex.val M b x j ≤ 4 :=
      F.encloses x hx
    simp only [he,← mul_sum]
    exact ⟨fun j => mul_nonneg (by norm_num) (h.1 j),by linarith [h.2]⟩
  have h := minimum_le hf (by rw [det_smul,abs_mul]; positivity)
  rw [det_smul,abs_mul,Fintype.card_fin,abs_of_pos (by positivity : (0:ℝ)<(1/4)^4)] at h
  rw [ratio,div_le_iff₀ hvol]
  apply h.trans
  rw [div_le_iff₀ (by positivity)]
  norm_num [Nat.factorial]
  unfold M
  linarith only [hp]

end Frame

/-- The sole remaining input is comparison of the area expression with
the four-dimensional volume, in an optimal frame. -/
theorem ratio_bound_of_comparison {K : Set E} (hk : IsCompact K) (hc : Convex ℝ K)
    (hi : (interior K).Nonempty)
    (compare : ∀ F : Frame K, F.projected ≤ F.normalizedVolume) :
    ratio K ≤ 256000000 / 8135759 := by
  obtain ⟨F⟩ := exists_frame hk hi
  exact F.volume_bound hk hc (hi.mono interior_subset) (compare F)

end EnclosingTetrahedron.Sections
