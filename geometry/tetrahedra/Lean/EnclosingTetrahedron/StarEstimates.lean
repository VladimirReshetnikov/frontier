import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic

/-!
# Cubic determinant estimates for the two contact systems

For opposite supports the lower bound is quadratic in the height x.
For the joint optimizer we pay for a large column maximum x by a linear
function of x. The price per unit of loss decreases with the row sum.

All ten interval tests below have degree at most six. On [l,r] we expand
the slack in the basis (x-l)^i (r-x)^(6-i). The coefficients can be
recovered by taking the coefficients of (1+t)^6 times the slack at
(l+r*t)/(1+t), divided by (r-l)^6. Lean checks each identity and sign.
-/

namespace EnclosingTetrahedron
noncomputable section

private def target (A x : ℝ) : ℝ := 4*x + 3/4 + (A-3)/2 - x^2 + 1/25

private def joint (s x : ℝ) : ℝ :=
  103/25 + 37/50*s + (x-6/5)*(783/250-x) -
    (23/25 - 7/4*s)*((20/19 - 2/3)*x - 2287/5000)

private lemma lo0 {x : ℝ} (hl : 6/5 ≤ x) (hr : x ≤ 7/5) :
    joint 0 x ^ 3 ≤ 27*x^2*(3+0-x) := by
  have L := sub_nonneg.mpr hl
  have R := sub_nonneg.mpr hr
  have he : 27*x^2*(3+0-x) - joint 0 x ^ 3 =
        4271856281292163941/857375000000000 * (x - 6/5)^0 * (7/5 - x)^6 +
        9687411844382130273/428687500000000 * (x - 6/5)^1 * (7/5 - x)^5 +
        6976885450207159723/171475000000000 * (x - 6/5)^2 * (7/5 - x)^4 +
        43314798310260521557/1157456250000000 * (x - 6/5)^3 * (7/5 - x)^3 +
        29725646022128724607/1543275000000000 * (x - 6/5)^4 * (7/5 - x)^2 +
        22715263775625346657/3858187500000000 * (x - 6/5)^5 * (7/5 - x)^1 +
        22626591875811687707/23149125000000000 * (x - 6/5)^6 * (7/5 - x)^0 := by
    unfold joint
    ring
  apply sub_nonneg.mp
  rw [he]
  positivity

private lemma lo1 {x : ℝ} (hl : 7/5 ≤ x) (hr : x ≤ 8/5) :
    joint 0 x ^ 3 ≤ 27*x^2*(3+0-x) := by
  have L := sub_nonneg.mpr hl
  have R := sub_nonneg.mpr hr
  have he : 27*x^2*(3+0-x) - joint 0 x ^ 3 =
        22626591875811687707/23149125000000000 * (x - 7/5)^0 * (8/5 - x)^6 +
        7512639991999342919/1286062500000000 * (x - 7/5)^1 * (8/5 - x)^5 +
        29370958422874088807/1543275000000000 * (x - 7/5)^2 * (8/5 - x)^4 +
        4829849724611240873/128606250000000 * (x - 7/5)^3 * (8/5 - x)^3 +
        64826116293845565907/1543275000000000 * (x - 7/5)^4 * (8/5 - x)^2 +
        31007523751676194319/1286062500000000 * (x - 7/5)^5 * (8/5 - x)^1 +
        127176334314576519007/23149125000000000 * (x - 7/5)^6 * (8/5 - x)^0 := by
    unfold joint
    ring
  apply sub_nonneg.mp
  rw [he]
  positivity

private lemma lo2 {x : ℝ} (hl : 8/5 ≤ x) (hr : x ≤ 2) :
    joint 0 x ^ 3 ≤ 27*x^2*(3+0-x) := by
  have L := sub_nonneg.mpr hl
  have R := sub_nonneg.mpr hr
  have he : 27*x^2*(3+0-x) - joint 0 x ^ 3 =
        127176334314576519007/1481544000000000000 * (x - 8/5)^0 * (2 - x)^6 +
        21720428937074710123/27436000000000000 * (x - 8/5)^1 * (2 - x)^5 +
        287620618946227939207/98769600000000000 * (x - 8/5)^2 * (2 - x)^4 +
        14686414264016798641/2743600000000000 * (x - 8/5)^3 * (2 - x)^3 +
        507793980567039663407/98769600000000000 * (x - 8/5)^4 * (2 - x)^2 +
        66462498444350737723/27436000000000000 * (x - 8/5)^5 * (2 - x)^1 +
        635627998152454891607/1481544000000000000 * (x - 8/5)^6 * (2 - x)^0 := by
    unfold joint
    ring
  apply sub_nonneg.mp
  rw [he]
  positivity

private lemma hi0 {x : ℝ} (hl : 6/5 ≤ x) (hr : x ≤ 7/5) :
    joint (33/250) x ^ 3 ≤ 27*x^2*(3+33/250-x) := by
  have L := sub_nonneg.mpr hl
  have R := sub_nonneg.mpr hr
  have he : 27*x^2*(3+33/250-x) - joint (33/250) x ^ 3 =
        257303527161239262764187/54872000000000000000 * (x - 6/5)^0 * (7/5 - x)^6 +
        563439381207607456305561/27436000000000000000 * (x - 6/5)^1 * (7/5 - x)^5 +
        392973786464976230438561/10974400000000000000 * (x - 6/5)^2 * (7/5 - x)^4 +
        2441826302991483916224049/74077200000000000000 * (x - 6/5)^3 * (7/5 - x)^3 +
        1872691502152515553581049/98769600000000000000 * (x - 6/5)^4 * (7/5 - x)^2 +
        1899087451026723906018049/246924000000000000000 * (x - 6/5)^5 * (7/5 - x)^1 +
        2569229956787839893535049/1481544000000000000000 * (x - 6/5)^6 * (7/5 - x)^0 := by
    unfold joint
    ring
  apply sub_nonneg.mp
  rw [he]
  positivity

private lemma hi1 {x : ℝ} (hl : 7/5 ≤ x) (hr : x ≤ 8/5) :
    joint (33/250) x ^ 3 ≤ 27*x^2*(3+33/250-x) := by
  have L := sub_nonneg.mpr hl
  have R := sub_nonneg.mpr hr
  have he : 27*x^2*(3+33/250-x) - joint (33/250) x ^ 3 =
        2569229956787839893535049/1481544000000000000000 * (x - 7/5)^0 * (8/5 - x)^6 +
        1079790820849651960350683/82308000000000000000 * (x - 7/5)^1 * (8/5 - x)^5 +
        4553261525196979503649049/98769600000000000000 * (x - 7/5)^2 * (8/5 - x)^4 +
        728790327989515742369561/8230800000000000000 * (x - 7/5)^3 * (8/5 - x)^3 +
        9283630581663561334083049/98769600000000000000 * (x - 7/5)^4 * (8/5 - x)^2 +
        4242438979531415127306683/82308000000000000000 * (x - 7/5)^5 * (8/5 - x)^1 +
        16861265429276088744837049/1481544000000000000000 * (x - 7/5)^6 * (8/5 - x)^0 := by
    unfold joint
    ring
  apply sub_nonneg.mp
  rw [he]
  positivity

private lemma hi2 {x : ℝ} (hl : 8/5 ≤ x) (hr : x ≤ 2) :
    joint (33/250) x ^ 3 ≤ 27*x^2*(3+33/250-x) := by
  have L := sub_nonneg.mpr hl
  have R := sub_nonneg.mpr hr
  have he : 27*x^2*(3+33/250-x) - joint (33/250) x ^ 3 =
        16861265429276088744837049/94818816000000000000000 * (x - 8/5)^0 * (2 - x)^6 +
        2792129156737752830074561/1755904000000000000000 * (x - 8/5)^1 * (2 - x)^5 +
        36158107927008099456825049/6321254400000000000000 * (x - 8/5)^2 * (2 - x)^4 +
        1841364786333637780122187/175590400000000000000 * (x - 8/5)^3 * (2 - x)^3 +
        65103587694545504650093049/6321254400000000000000 * (x - 8/5)^4 * (2 - x)^2 +
        9004814347004836508578561/1755904000000000000000 * (x - 8/5)^5 * (2 - x)^1 +
        95680052885684075204641049/94818816000000000000000 * (x - 8/5)^6 * (2 - x)^0 := by
    unfold joint
    ring
  apply sub_nonneg.mp
  rw [he]
  positivity

private lemma base0 {x : ℝ} (hl : 1 ≤ x) (hr : x ≤ 23/20) :
    target (783/250) x ^ 3 ≤ 27*x^2*(783/250-x) := by
  have L := sub_nonneg.mpr hl
  have R := sub_nonneg.mpr hr
  have he : 27*x^2*(783/250-x) - target (783/250) x ^ 3 =
        1841231872/91125 * (x - 1)^0 * (23/20 - x)^6 +
        3248697344/30375 * (x - 1)^1 * (23/20 - x)^5 +
        1430243968/6075 * (x - 1)^2 * (23/20 - x)^4 +
        1019307968/3645 * (x - 1)^3 * (23/20 - x)^3 +
        1171355488/6075 * (x - 1)^4 * (23/20 - x)^2 +
        2273497064/30375 * (x - 1)^5 * (23/20 - x)^1 +
        1184149837/91125 * (x - 1)^6 * (23/20 - x)^0 := by
    unfold target
    ring
  apply sub_nonneg.mp
  rw [he]
  positivity

private lemma base1 {x : ℝ} (hl : 23/20 ≤ x) (hr : x ≤ 3/2) :
    target (783/250) x ^ 3 ≤ 27*x^2*(783/250-x) := by
  have L := sub_nonneg.mpr hl
  have R := sub_nonneg.mpr hr
  have he : 27*x^2*(783/250-x) - target (783/250) x ^ 3 =
        1184149837/14706125 * (x - 23/20)^0 * (3/2 - x)^6 +
        7768517292/14706125 * (x - 23/20)^1 * (3/2 - x)^5 +
        5555536044/2941225 * (x - 23/20)^2 * (3/2 - x)^4 +
        2424953952/588245 * (x - 23/20)^3 * (3/2 - x)^3 +
        14936108784/2941225 * (x - 23/20)^4 * (3/2 - x)^2 +
        46648285632/14706125 * (x - 23/20)^5 * (3/2 - x)^1 +
        11412983872/14706125 * (x - 23/20)^6 * (3/2 - x)^0 := by
    unfold target
    ring
  apply sub_nonneg.mp
  rw [he]
  positivity

private lemma base2 {x : ℝ} (hl : 3/2 ≤ x) (hr : x ≤ 319/125) :
    target (783/250) x ^ 3 ≤ 27*x^2*(783/250-x) := by
  have L := sub_nonneg.mpr hl
  have R := sub_nonneg.mpr hr
  have he : 27*x^2*(783/250-x) - target (783/250) x ^ 3 =
        348296626953125/330928743953809 * (x - 3/2)^0 * (319/125 - x)^6 +
        4092147726562500/330928743953809 * (x - 3/2)^1 * (319/125 - x)^5 +
        18719517942000000/330928743953809 * (x - 3/2)^2 * (319/125 - x)^4 +
        40819063186625000/330928743953809 * (x - 3/2)^3 * (319/125 - x)^3 +
        42602290746147000/330928743953809 * (x - 3/2)^4 * (319/125 - x)^2 +
        18310791681168000/330928743953809 * (x - 3/2)^5 * (319/125 - x)^1 +
        1882826023209184/330928743953809 * (x - 3/2)^6 * (319/125 - x)^0 := by
    unfold target
    ring
  apply sub_nonneg.mp
  rw [he]
  positivity

private lemma tilt {x : ℝ} (hl : 319/125 ≤ x) (hr : x ≤ 3) :
    (target (783/250) x + (x+29/50-783/250)*x)^3 ≤ 27*x^2*(29/50) := by
  have L := sub_nonneg.mpr hl
  have R := sub_nonneg.mpr hr
  have he : 27*x^2*(29/50) - (target (783/250) x + (x+29/50-783/250)*x)^3 =
        58838313225287/61681958912 * (x - 319/125)^0 * (3 - x)^6 +
        159332368664493/30840979456 * (x - 319/125)^1 * (3 - x)^5 +
        690891490838361/61681958912 * (x - 319/125)^2 * (3 - x)^4 +
        187900534944603/15420489728 * (x - 319/125)^3 * (3 - x)^3 +
        413530149215625/61681958912 * (x - 319/125)^4 * (3 - x)^2 +
        47763017578125/30840979456 * (x - 319/125)^5 * (3 - x)^1 +
        2532958984375/61681958912 * (x - 319/125)^6 * (3 - x)^0 := by
    unfold target
    ring
  apply sub_nonneg.mp
  rw [he]
  positivity

private lemma joint_endpoints {x : ℝ} (hx : 6/5 ≤ x) (hu : x ≤ 2) :
    joint 0 x ^ 3 ≤ 27*x^2*(3+0-x) ∧
    joint (33/250) x ^ 3 ≤ 27*x^2*(3+33/250-x) := by
  rcases le_total x (7/5) with h | h
  · exact ⟨lo0 hx h, hi0 hx h⟩
  rcases le_total x (8/5) with h' | h'
  · exact ⟨lo1 h h', hi1 h h'⟩
  exact ⟨lo2 h' hu, hi2 h' hu⟩

/-- The cubic of an affine nonnegative function is convex. -/
private lemma interpolate {s x u v : ℝ} (hs : 0 ≤ s) (ht : s ≤ 33/250)
    (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hl : u^3 ≤ 27*x^2*(3+0-x))
    (hr : (u+v*(33/250))^3 ≤ 27*x^2*(3+33/250-x)) :
    (u+v*s)^3 ≤ 27*x^2*(3+s-x) := by
  have h : 0 ≤ s*(33/250-s)*v^2*(3*u+v*(s+33/250)) :=
    mul_nonneg (mul_nonneg (mul_nonneg hs (sub_nonneg.mpr ht)) (sq_nonneg _)) (by positivity)
  linarith only [mul_le_mul_of_nonneg_left hl (sub_nonneg.mpr ht),
    mul_le_mul_of_nonneg_left hr hs, h]

/-- With the baseline coefficient the column incurs no loss. -/
theorem baseline_cube {s : ℝ} (hs : 0 ≤ s) (ht : s ≤ 33/250) :
    (103/25 + 37/50*s)^3 ≤ 27*(6/5)^2*(3+s-6/5) :=
  interpolate hs ht (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-- Above the baseline use the affine lower bound on the column loss. -/
theorem joint_cube {s x : ℝ} (hs : 0 ≤ s) (ht : s ≤ 33/250)
    (hx : 6/5 ≤ x) (hu : x ≤ 2) :
    (103/25 + 37/50*s + (x-6/5)*(783/250-x) -
      (23/25 - 7/4*s)*((20/19 - 2/3)*x - 2287/5000))^3 ≤ 27*x^2*(3+s-x) := by
  obtain ⟨hl, hr⟩ := joint_endpoints hx hu
  let v := 37/50 + 7/4*((20/19 - 2/3)*x - 2287/5000)
  have he (t) : joint t x = joint 0 x + v*t := by unfold joint v; ring
  have h0 : 0 ≤ joint 0 x := by
    unfold joint
    linarith only [hu, mul_nonneg (sub_nonneg.mpr hx) (show 0 ≤ 783/250-x by linarith)]
  rw [he (33/250)] at hr
  change joint s x ^ 3 ≤ _
  rw [he s]
  exact interpolate hs ht h0 (by unfold v; linarith) hl hr

private lemma cube_le_cube {x y : ℝ} (h : x ≤ y) : x^3 ≤ y^3 :=
  (show Odd (3 : ℕ) from ⟨1, rfl⟩).strictMono_pow.monotone h

/-- Once the cubed inequality holds at B, it propagates to every larger A
in the needed interval. -/
private lemma raise_scale {x A B : ℝ} (hx : 1 ≤ x) (hx' : x ≤ 3)
    (hB : 783/250 ≤ B) (hBA : B ≤ A) (hA : A ≤ 229/50) (h : B = 783/250 ∨ 2 ≤ x)
    (hbase : target B x ^ 3 ≤ 27 * x^2 * (B - x)) :
    target A x ^ 3 ≤ 27 * x^2 * (A - x) := by
  have h0 : 0 ≤ target B x := by unfold target; nlinarith
  have h1 : target B x ≤ target A x := by unfold target; linarith
  have h2 : target A x ≤ 229/50*x := by unfold target; nlinarith
  have h3 : target B x ≤ 193/50*x := by
    unfold target
    rcases h with rfl | h <;> nlinarith
  have hcoef : 0 ≤ 54*x^2 - (target A x ^ 2 + target A x * target B x + target B x ^ 2) := by
    linarith only [pow_le_pow_left₀ (h0.trans h1) h2 2, pow_le_pow_left₀ h0 h3 2,
      mul_le_mul h2 h3 h0 ((h0.trans h1).trans h2), sq_nonneg x]
  have hm := mul_nonneg (sub_nonneg.mpr hBA) hcoef
  unfold target at *
  linarith only [hm, hbase]

private lemma direct_row {A x : ℝ} (hx : 1 ≤ x) (hx' : x ≤ 3)
    (hA : 783/250 ≤ A) (hA' : A ≤ 229/50) :
    ∃ d : ℝ, 0 ≤ d ∧ (target A x + d*x)^3 ≤ 27*x^2*(A - x + d) := by
  rcases le_total x (319/125) with hlo | hhi
  · refine ⟨0, le_rfl, ?_⟩
    rw [zero_mul, add_zero, add_zero]
    apply raise_scale hx hx' le_rfl hA hA' (Or.inl rfl)
    rcases le_total x (23/20) with h | h
    · exact base0 hx h
    rcases le_total x (3/2) with h' | h'
    · exact base1 h h'
    exact base2 h' hlo
  have fixed (B : ℝ) (hb : 783/250 ≤ B) :
      (target B x + (x+29/50-B)*x)^3 ≤ 27*x^2*(29/50) := by
    apply le_trans (cube_le_cube _) (tilt hhi hx')
    unfold target
    linarith only [mul_nonneg (sub_nonneg.mpr hb) (show 0 ≤ x-1/2 by linarith)]
  rcases le_total A (x+29/50) with h | h
  · refine ⟨_, sub_nonneg.mpr h, ?_⟩
    rw [show A-x+(x+29/50-A) = 29/50 by ring]
    exact fixed A hA
  refine ⟨0, le_rfl, ?_⟩
  rw [zero_mul, add_zero, add_zero]
  apply raise_scale hx hx' (B := x+29/50) (by linarith) h hA' (Or.inr (by linarith))
  simpa only [sub_self, zero_mul, add_zero, add_sub_cancel_left] using
    fixed (x+29/50) (by linarith)

/-- The opposite supports suffice above the switching threshold. -/
theorem direct_stars {a : Fin 4 → ℝ} {A : ℝ}
    (ha : ∀ i, 1 ≤ a i ∧ a i ≤ 3) (hs : ∑ i, a i = A + 3)
    (hA : 783/250 ≤ A) (hA' : A ≤ 229/50) :
    ∃ d D : Fin 4 → ℝ, (∀ i, 0 ≤ d i) ∧ (∀ i, 0 ≤ A - a i + d i) ∧
      (∀ i, (D i)^3 ≤ 27 * (a i)^2 * (A - a i + d i)) ∧
      229/25 ≤ A * (A - 3) + ∑ i, (a i * (a i - A) - d i * a i + D i) := by
  choose d hd hD using fun i =>
    direct_row (ha i).1 (ha i).2 hA hA'
  refine ⟨d, fun i => target A (a i) + d i * a i, hd, fun i =>
    add_nonneg (sub_nonneg.mpr ((ha i).2.trans (by linarith))) (hd i), hD, ?_⟩
  have he (i : Fin 4) :
      a i * (a i - A) - d i * a i + (target A (a i) + d i * a i) =
        (4 - A)*a i + (3/4 + (A - 3)/2 + 1/25) := by unfold target; ring
  simp_rw [he]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, hs, Finset.sum_const]
  simp only [Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, Nat.cast_ofNat]
  linarith

end
end EnclosingTetrahedron
