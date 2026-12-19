import EnclosingTetrahedron.SimplexAffine
import Mathlib.Analysis.LocallyConvex.Separation
import Mathlib.LinearAlgebra.Matrix.SchurComplement

/-!
# A common height by separation

In a chart of the optimal simplex, four of the five coordinates are
explicit. The remaining coordinate is the height. A tuple of four points
gives four heights and a score (the sum of the corresponding explicit
coordinates). Separate its attainable set from a closed convex epigraph.
The slope of a separating functional then gives a smaller simplex.
-/

noncomputable section
open Finset Matrix
namespace EnclosingTetrahedron.Sections
open Simplex

abbrev E := Vec 4

def ht (x : E) : ℝ := 4 - ∑ j, x j

/-- In coordinates of sum four, no affine map into the unit simplex
can have larger determinant than division by four. -/
def Optimal (B : Set E) : Prop := Bound B (1 / 4 ^ 4)

variable {B : Set E}

private def tilt (p : E) : Mat 4 4 :=
  1 + replicateCol Unit p * replicateRow Unit (fun _ => (-1:ℝ))

private lemma tilt_det (p : E) : (tilt p).det = 1 - ∑ j, p j := by
  rw [tilt, det_one_add_replicateCol_mul_replicateRow]
  simp [dotProduct, sub_eq_add_neg]

private lemma tilt_val (p b x : E) (i : Fin 4) :
    val (-(tilt p)) (fun j => b j - 4 * p j) x i = b i - (x i + p i * ht x) := by
  simp [Simplex.val, tilt, Matrix.mul_apply, Matrix.one_apply, ht, add_mul, ite_mul,
    sum_add_distrib, ← mul_sum]
  ring

lemma tilted_support (hk : IsCompact B) (hne : B.Nonempty) (ho : Optimal B)
    (hb : ∀ y ∈ B, 0 ≤ ht y) (p : E) {r : ℝ} (hr : 0 < r) (hp : ∑ j, p j = 1 + r^4) :
    ∃ x : Fin 4 → E, (∀ j, x j ∈ B) ∧
      4 + 4*r ≤ ∑ j, ((x j) j + p j * ht (x j)) := by
  have cont (j : Fin 4) : Continuous (fun x : E => x j + p j * ht x) := by
    unfold ht; fun_prop
  choose x hx hm using fun j => hk.exists_isMaxOn hne (cont j).continuousOn
  let b : E := fun j => x j j + p j * ht (x j)
  let w := (∑ j, b j) - 4
  have high (y : E) (hy : y ∈ B) (j : Fin 4) : y j + p j * ht y ≤ b j := hm j hy
  have hsum (y : E) :
      ∑ j, (b j - (y j + p j * ht y)) = w - r^4 * ht y := by
    rw [sum_sub_distrib, sum_add_distrib (f := fun i => y i), ← sum_mul, hp]
    unfold ht w
    ring
  have hfit (hb : ∀ y ∈ B, 0 ≤ ht y) :
      Fits B (-(tilt p)) (fun j => b j - 4 * p j) w := by
    intro y hy
    simp only [tilt_val, hsum]
    exact ⟨fun j => sub_nonneg.mpr (high y hy j), sub_le_self _ (mul_nonneg
      (by positivity) (hb y hy))⟩
  have hf := hfit hb
  obtain ⟨y,hy⟩ := hne
  have hw : 0 ≤ w := (sum_nonneg (s := univ) (fun j _ => (hf y hy).1 j)).trans (hf y hy).2
  have hd := Bound.scale ho _ _ hw hf
  rw [det_neg, Fintype.card_fin, tilt_det, hp] at hd
  norm_num at hd
  have hw' : 4*r ≤ w := by
    apply le_of_pow_le_pow_left₀ (n := 4) (by decide) hw
    rw [abs_of_pos hr] at hd
    linarith only [hd]
  exact ⟨x,hx,by unfold w b at hw'; linarith only [hw']⟩

private abbrev Output := ℝ × E

/-- The target is written as the intersection of closed half-spaces.
At fixed common height t the best test is r with t*r^3 = 1. -/
private def target : Set Output :=
  {z | (∀ j, z.2 j = z.2 0) ∧
    ∀ r : ℝ, 0 ≤ r → 4 + 4*r ≤ z.1 + (1+r^4) * z.2 0}

private lemma target_closed : IsClosed target := by
  unfold target
  simp only [Set.ofPred_and, Set.ofPred_forall]
  exact (isClosed_iInter fun j => isClosed_eq (by fun_prop) (by fun_prop)).inter
    (isClosed_iInter fun r => isClosed_iInter fun _ => isClosed_le (by fun_prop) (by fun_prop))

private lemma target_convex : Convex ℝ target := by
  rintro x ⟨hx,h⟩ y ⟨hy,k⟩ a b ha hb he
  change (∀ j, a*x.2 j + b*y.2 j = a*x.2 0 + b*y.2 0) ∧
    ∀ r : ℝ, 0 ≤ r → 4 + 4*r ≤ a*x.1+b*y.1 + (1+r^4)*(a*x.2 0+b*y.2 0)
  refine ⟨fun j => by rw [hx j,hy j], fun r hr => ?_⟩
  linarith only [mul_le_mul_of_nonneg_left (h r hr) ha,
    mul_le_mul_of_nonneg_left (k r hr) hb, congrArg (fun w : ℝ => w*(4+4*r)) he]

private lemma on_curve (u : ℝ) (hu : 0 < u) :
    (4 + 3*u - 1/u^3, fun _ => 1/u^3) ∈ target := by
  refine ⟨fun _ => rfl, fun r hr => ?_⟩
  change 4 + 4*r ≤ 4 + 3*u - 1/u^3 + (1+r^4) * (1/u^3)
  field_simp
  linarith only [show 0 ≤ (r-u)^2 * (r^2+2*r*u+3*u^2) by positivity]

private def output (x : Fin 4 → E) : Output := (∑ j, x j j, fun j => ht (x j))

private def scores (B : Set E) : Set Output :=
  output '' {x | ∀ j, x j ∈ B}

private lemma scores_compact (hk : IsCompact B) : IsCompact (scores B) := by
  apply (isCompact_pi_infinite (fun _ => hk)).image
  unfold output ht
  fun_prop

private lemma scores_convex (hc : Convex ℝ B) : Convex ℝ (scores B) := by
  rintro _ ⟨x,hx,rfl⟩ _ ⟨y,hy,rfl⟩ a b ha hb he
  refine ⟨fun j => a • x j + b • y j,fun j => hc (hx j) (hy j) ha hb he, ?_⟩
  apply Prod.ext
  · change ∑ j, (a * x j j + b * y j j) = a * (∑ j, x j j) + b * ∑ j, y j j
    rw [sum_add_distrib, mul_sum, mul_sum]
  · funext j
    change 4 - ∑ k, (a * x j k + b * y j k) = a * ht (x j) + b * ht (y j)
    rw [sum_add_distrib, ← mul_sum, ← mul_sum]
    unfold ht
    linarith

private lemma coeff (f : StrongDual ℝ Output) (s : ℝ) (x : E) :
    f (s,x) = s * f (1,0) + ∑ j, x j * f (0,Pi.single j 1) := by
  have eq : (s,x) = s • ((1,0) : Output) +
      ∑ j, x j • ((0,Pi.single j 1) : Output) := by
    apply Prod.ext
    · simp [Prod.fst_sum]
    · ext i
      simp [Prod.snd_sum, Finset.sum_apply, Pi.single_apply]
  rw [eq, map_add, map_smul, map_sum]
  simp only [map_smul, smul_eq_mul]

private lemma meet (hk : IsCompact B) (hc : Convex ℝ B) (ho : Optimal B)
    (hb : ∀ y ∈ B, 0 ≤ ht y) (h0 : ∃ y ∈ B, ht y = 0)
    (h1 : ∃ y ∈ B, ht y = 1) : (scores B ∩ target).Nonempty := by
  obtain ⟨y,hy,ey⟩ := h0
  obtain ⟨z,hz,ez⟩ := h1
  by_contra hn
  obtain ⟨f,a,b,hs,hab,htg⟩ :=
    geometric_hahn_banach_compact_closed (scores_convex hc) (scores_compact hk)
      target_convex target_closed (Set.disjoint_iff.mpr (fun x hx => (hn ⟨x,hx⟩).elim))
  have low (w : E) (hw : w ∈ B) : f (4-ht w, fun _ => ht w) < a := by
    apply hs
    exact ⟨fun _ => w, fun _ => hw, by simp [output,ht]⟩
  let c := f (1,0)
  have cp : 0 < c := by
    have h := low z hz
    have k := htg _ (on_curve 1 one_pos)
    rw [ez, coeff] at h
    rw [coeff] at k
    norm_num at h k
    unfold c
    linarith
  let p : E := fun j => f (0,Pi.single j 1) / c
  have repr (s : ℝ) (x : E) : f (s,x) = (s + ∑ j, p j * x j) * c := by
    rw [coeff, add_mul, sum_mul]
    congr 1
    apply sum_congr rfl
    intro i _
    dsimp [p]
    field_simp
  have upper (u : ℝ) (hu : 0 < u) :
      b < (4 + 3*u + ((∑ j, p j)-1) * (1/u^3)) * c := by
    have h := htg _ (on_curve u hu)
    rw [repr, ← sum_mul] at h
    convert h using 1
    ring
  have hp : 1 < ∑ j, p j := by
    by_contra! h
    have ha := low y hy
    rw [ey, repr] at ha
    simp only [mul_zero, sum_const_zero, add_zero, sub_zero] at ha
    let u := (b-4*c)/(4*c)
    have hu : 0 < u := div_pos (by linarith) (by positivity)
    have eq : u*(4*c) = b-4*c := div_mul_cancel₀ _ (by positivity)
    have hh := mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr h)
      (show 0 ≤ 1/u^3 by positivity)
    linarith only [upper u hu, mul_nonpos_of_nonpos_of_nonneg hh cp.le, eq,ha,hab]
  let r := ((∑ j, p j) - 1) ^ ((4:ℝ)⁻¹)
  have hr : 0 < r := Real.rpow_pos_of_pos (sub_pos.mpr hp) _
  have eq : (∑ j, p j) - 1 = r ^ 4 := by
    simpa [r] using (Real.rpow_inv_natCast_pow (sub_pos.mpr hp).le
      (by decide : (4:ℕ) ≠ 0)).symm
  obtain ⟨x,hx,H⟩ := tilted_support hk ⟨y,hy⟩ ho hb p hr (by linarith)
  have h := hs _ (show output x ∈ scores B from ⟨x,hx,rfl⟩)
  unfold output at h
  rw [repr, ← sum_add_distrib] at h
  have k := upper r hr
  rw [eq, show r^4 * (1/r^3) = r by field_simp] at k
  linarith only [h,k,hab,mul_le_mul_of_nonneg_right H cp.le]

/-- Four points at one strictly positive height. The j-th point is
used only in projection to coordinate j and the common height. -/
theorem common_height (hk : IsCompact B) (hc : Convex ℝ B) (ho : Optimal B)
    (hb : ∀ y ∈ B, 0 ≤ ht y) (h0 : ∃ y ∈ B, ht y = 0) (h1 : ∃ y ∈ B, ht y = 1) :
    ∃ (t u : ℝ) (x : Fin 4 → E), 0 < t ∧ 0 < u ∧ t*u^3 = 1 ∧
      (∀ j, x j ∈ B ∧ ht (x j) = t) ∧ 4 + 3*u - t ≤ ∑ j, x j j := by
  obtain ⟨_,⟨x,hx,rfl⟩,he,hs⟩ := meet hk hc ho hb h0 h1
  let t := ht (x 0)
  let s := ∑ j, x j j
  change ∀ r : ℝ, 0 ≤ r → 4 + 4*r ≤ s + (1+r^4)*t at hs
  have ht' : 0 < t := by
    have h : 0 ≤ t := hb _ (hx 0)
    rcases h.eq_or_lt with h|h
    · specialize hs (|s|+1) (by positivity)
      rw [← h,mul_zero] at hs
      linarith [le_abs_self s,abs_nonneg s]
    · exact h
  let u := (t⁻¹) ^ ((3:ℝ)⁻¹)
  have hu : 0 < u := Real.rpow_pos_of_pos (by positivity) _
  have hu' : u ^ 3 = t⁻¹ := by
    simpa [u] using Real.rpow_inv_natCast_pow (inv_nonneg.mpr ht'.le) (by decide : (3:ℕ) ≠ 0)
  have heq : t*u^3 = 1 := by rw [hu', mul_inv_cancel₀ ht'.ne']
  refine ⟨t,u,x,ht',hu,heq,fun j => ⟨hx j,he j⟩,?_⟩
  change 4 + 3*u - t ≤ s
  linarith only [hs u hu.le, congrArg (fun w : ℝ => w*u) heq]

end EnclosingTetrahedron.Sections
