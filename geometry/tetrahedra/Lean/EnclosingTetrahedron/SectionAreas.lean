import EnclosingTetrahedron.SectionFrame

/-!
# The projected area estimate

The missing region in the nonnegative quadrant consists of points
dominating no projected point. Split it along the ray through a section
witness. Each side fits inside a triangle, even for zero intercepts.
-/

noncomputable section
open Finset Matrix MeasureTheory
namespace EnclosingTetrahedron.Sections
open Simplex

abbrev Plane := Vec 2

/-- Missing points below the segment from (0,p) to (d,z) on the
vertical side of the ray through (d,z). -/
private lemma sector {p d z x y : ℝ} (hp : 0 ≤ p) (hd : 0 ≤ d)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hs : x*z ≤ y*d)
    (hm : ∀ r : ℝ, 0 ≤ r → r ≤ 1 → r*d ≤ x → y < r*z+(1-r)*p) :
    ∃ r s : ℝ, 0 ≤ r ∧ 0 ≤ s ∧ r+s ≤ 1 ∧ x = r*d ∧ y = r*z+s*p := by
  have hl : y < p := by simpa using hm 0 le_rfl zero_le_one (by simpa)
  have hp' := hy.trans_lt hl
  rcases hd.eq_or_lt with he|hd'
  · have hz : 0 < z := hy.trans_lt (by simpa using hm 1 zero_le_one le_rfl (by linarith))
    have xx : x = 0 := by
      rw [← he, mul_zero] at hs
      exact le_antisymm (nonpos_of_mul_nonpos_left hs hz) hx
    refine ⟨0,y/p,le_rfl,by positivity,?_,by simp [xx],by simp [hp'.ne']⟩
    rw [zero_add,div_le_iff₀ hp']; linarith
  let r := x/d
  have hr : 0 ≤ r := by unfold r; positivity
  have er : r*d = x := div_mul_cancel₀ x hd'.ne'
  have hz : r*z ≤ y := by
    apply le_of_mul_le_mul_right _ hd'
    rw [mul_right_comm,er]
    exact hs
  have hr' : r ≤ 1 := by
    by_contra! h
    have hz' : y < z := by
      simpa using hm 1 zero_le_one le_rfl
        ((mul_le_mul_of_nonneg_right h.le hd).trans_eq er)
    nlinarith
  have hy' := hm r hr hr' er.le
  refine ⟨r,(y-r*z)/p,hr,div_nonneg (sub_nonneg.mpr hz) hp,?_,er.symm,?_⟩
  · rw [← le_sub_iff_add_le',div_le_iff₀ hp']
    linarith
  · rw [div_mul_cancel₀ _ hp'.ne']; ring

private def triangle (M : Mat 2 2) : Set Plane := transform M 0 '' standard 2

private lemma triangle_area (M : Mat 2 2) :
    (volume (triangle M)).toReal = |M.det| / 2 := by
  rw [triangle, volume_transform, volume_standard, ENNReal.toReal_ofReal (by positivity)]
  norm_num [Nat.factorial]
  ring

lemma area_bound (S : Set Plane) {p q d z : ℝ}
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hd : 0 ≤ d) (hz : 0 ≤ z)
    (hxy : ∀ x ∈ S, 0 ≤ x 0 ∧ 0 ≤ x 1)
    (left : ∀ x ∈ S, ∀ r : ℝ, 0 ≤ r → r ≤ 1 → r*d ≤ x 0 → x 1 < r*z+(1-r)*p)
    (right : ∀ x ∈ S, ∀ r : ℝ, 0 ≤ r → r ≤ 1 → r*z ≤ x 1 → x 0 < r*d+(1-r)*q) :
    2 * (volume S).toReal ≤ p*d+q*z := by
  let L : Mat 2 2 := !![d,0;z,p]
  let R : Mat 2 2 := !![d,q;z,0]
  have cover : S ⊆ triangle L ∪ triangle R := by
    intro x hx
    obtain ⟨h₀,h₁⟩ := hxy x hx
    rcases le_total (x 0*z) (x 1*d) with h|h
    · obtain ⟨r,s,hr,hs,hb,er,es⟩ := sector hp hd h₀ h₁ h (left x hx)
      left
      refine ⟨![r,s],⟨?_,by simpa [Fin.sum_univ_two] using hb⟩,?_⟩
      · intro i; fin_cases i <;> simp [hr,hs]
      · ext i; fin_cases i <;>
          simp [transform,L,er,es,mul_comm]
    · obtain ⟨r,s,hr,hs,hb,er,es⟩ := sector hq hz h₁ h₀ h (right x hx)
      right
      refine ⟨![r,s],⟨?_,by simpa [Fin.sum_univ_two] using hb⟩,?_⟩
      · intro i; fin_cases i <;> simp [hr,hs]
      · ext i; fin_cases i <;>
          simp [transform,R,er,es,mul_comm]
  have fin (M : Mat 2 2) : volume (triangle M) ≠ ⊤ :=
    (transform_compact (standard_compact 2) M 0).measure_lt_top.ne
  have h := ENNReal.toReal_mono (ENNReal.add_ne_top.mpr ⟨fin L,fin R⟩)
    ((measure_mono cover).trans (measure_union_le _ _))
  rw [ENNReal.toReal_add (fin L) (fin R),triangle_area,triangle_area] at h
  simp [L,R,Matrix.det_fin_two,abs_mul,abs_of_nonneg hp,abs_of_nonneg hq,
    abs_of_nonneg hd,abs_of_nonneg hz] at h
  linarith

namespace Frame
variable {K : Set E} (F : Frame K)

/-- Width in the i-th facet coordinate. -/
def width (i : I) := sSup ((fun x => F.y x i) '' K)

def A := (∑ i, F.width i) - 4

def gap (i : I) (x : E) := F.width i - F.y x i

def missing (i j : I) : Set Plane :=
  {v | 0 ≤ v 0 ∧ 0 ≤ v 1 ∧ ∀ x ∈ K, F.gap i x ≤ v 0 → v 1 < F.gap j x}

def loss (i j : I) : ℝ := if i = j then 0 else 2*(volume (F.missing i j)).toReal

lemma max_y (hk : IsCompact K) (hne : K.Nonempty) (i : I) :
    ∃ x ∈ K, F.y x i = F.width i ∧ ∀ w ∈ K, F.y w i ≤ F.width i := by
  have h : Continuous (fun x => F.y x i) := by unfold y Simplex.val; fun_prop
  obtain ⟨x,hx,hm⟩ := hk.exists_isMaxOn hne h.continuousOn
  have e : F.y x i = F.width i :=
    (show IsGreatest ((fun x => F.y x i) '' K) (F.y x i) from
      ⟨⟨_,hx,rfl⟩,by rintro _ ⟨w,hw,rfl⟩; exact hm hw⟩).csSup_eq.symm
  exact ⟨x,hx,e,fun w hw => (hm hw).trans_eq e⟩

lemma gap_nonneg (hk : IsCompact K) (i : I) {x : E} (hx : x ∈ K) :
    0 ≤ F.gap i x :=
  sub_nonneg.mpr ((F.max_y hk ⟨x,hx⟩ i).choose_spec.2.2 x hx)

lemma gap_mix (i : I) (r : ℝ) (x y : E) :
    F.gap i (r • x + (1-r) • y) = r*F.gap i x + (1-r)*F.gap i y := by
  simp only [gap,Frame.y,Simplex.val,Pi.add_apply,Pi.smul_apply,smul_eq_mul,
    mul_add,sum_add_distrib]
  simp_rw [mul_left_comm (F.rows i _) r, mul_left_comm (F.rows i _) (1-r)]
  rw [← mul_sum,← mul_sum]
  ring

/-- Both endpoint witnesses and the projected section point belong to K. -/
theorem polygon (hk : IsCompact K) (hc : Convex ℝ K) (i j : I)
    {a b w : E} (ha : a ∈ K) (hb : b ∈ K) (hw : w ∈ K)
    (ei : F.gap i a = 0) (ej : F.gap j b = 0) :
    F.loss i j ≤ F.gap j a * F.gap i w + F.gap i b * F.gap j w := by
  have hp := F.gap_nonneg hk j ha
  have hq := F.gap_nonneg hk i hb
  have hd := F.gap_nonneg hk i hw
  have hz := F.gap_nonneg hk j hw
  unfold loss
  split
  · positivity
  apply area_bound (F.missing i j) hp hq hd hz (fun _ hx => ⟨hx.1,hx.2.1⟩)
  · intro x hx r hr hr' hl
    have h := hx.2.2 _ (hc hw ha hr (sub_nonneg.mpr hr') (by ring))
    rw [gap_mix, gap_mix, ei, mul_zero, add_zero] at h
    exact h hl
  · intro x hx r hr hr' hl
    have h := hx.2.2 _ (hc hw hb hr (sub_nonneg.mpr hr') (by ring))
    rw [gap_mix, gap_mix, ej, mul_zero, add_zero] at h
    exact lt_of_not_ge fun h' => hl.not_gt (h h')

end Frame
end EnclosingTetrahedron.Sections
