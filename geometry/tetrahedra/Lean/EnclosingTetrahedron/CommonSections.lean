import EnclosingTetrahedron.FiveSections

/-!
# The unrestricted five-section inequality (T60, §4)

The input consists of the endpoint, common-height and missing-area
inequalities. No convex-geometric realization theorem is assumed globally.
Use multiplier 33/625 rather than 1/19. A single minorant affine in A for
fixed x reduces the calculation to A = 4 and A = 33/4.
-/
open Finset
noncomputable section
namespace EnclosingTetrahedron.CommonSections

private def target (A x : ℝ) :=
  82878159/25000*x + 417668787/500000 - 592*x^2 +
    (A-4)*((5528-82878159/25000)/5 + 132*(x-8/5))

private def poly (A x : ℝ) :=
  256*592*(A-x)*(592*x+33*A)^3 - (target A x)^4

/- On each interval [l,h] write the degree-eight polynomial as a positive
combination of (x-l)^i (h-x)^(8-i). Each identity is checked by ring. -/
set_option maxHeartbeats 1600000

private lemma piece0 {x : ℝ} (hl : (1) ≤ x) (hu : x ≤ (8/5)) :
    0 ≤ poly (4) x := by
  have hp := sub_nonneg.mpr hl
  have hq := sub_nonneg.mpr hu
  have he : poly (4) x =
      (762525588446794367171426747024350079 * (x-(1))^0 * ((8/5)-x)^8 +
       5411339511584835816677611499831791816 * (x-(1))^1 * ((8/5)-x)^7 +
       15778138532167756794871961537249692724 * (x-(1))^2 * ((8/5)-x)^6 +
       24176354223401396975230904399851921816 * (x-(1))^3 * ((8/5)-x)^5 +
       20522308431410785274805629191108322954 * (x-(1))^4 * ((8/5)-x)^4 +
       9149401663057294063173338082025699000 * (x-(1))^5 * ((8/5)-x)^3 +
       1673994925857677393353921476586812500 * (x-(1))^6 * ((8/5)-x)^2 +
       1166655438232554638173140625000 * (x-(1))^7 * ((8/5)-x)^1 +
       150027894128473553202880859375 * (x-(1))^8 * ((8/5)-x)^0) /
      1049760000000000000000 := by
    unfold poly target
    ring
  rw [he]
  positivity

private lemma piece1 {x : ℝ} (hl : (8/5) ≤ x) (hu : x ≤ (7/2)) :
    0 ≤ poly (4) x := by
  have hp := sub_nonneg.mpr hl
  have hq := sub_nonneg.mpr hu
  have he : poly (4) x =
      (150027894128473553202880859375 * (x-(8/5))^0 * ((7/2)-x)^8 +
       1306520916546028752547750000000 * (x-(8/5))^1 * ((7/2)-x)^7 +
       16786414294262129556771521604730562500 * (x-(8/5))^2 * ((7/2)-x)^6 +
       129124627629586592786366111788751024000 * (x-(8/5))^3 * ((7/2)-x)^5 +
       382282456382547506811392580667692534554 * (x-(8/5))^4 * ((7/2)-x)^4 +
       541364224850296370681954582333042393216 * (x-(8/5))^5 * ((7/2)-x)^3 +
       368651514357681413523140242049209712324 * (x-(8/5))^6 * ((7/2)-x)^2 +
       104022566543746063565895476243487513216 * (x-(8/5))^7 * ((7/2)-x)^1 +
       5487281151698871263507025388517261679 * (x-(8/5))^8 * ((7/2)-x)^0) /
      10614726900625000000000000 := by
    unfold poly target
    ring
  rw [he]
  positivity

private lemma piece2 {x : ℝ} (hl : (1) ≤ x) (hu : x ≤ (7/5)) :
    0 ≤ poly (33/4) x := by
  have hp := sub_nonneg.mpr hl
  have hq := sub_nonneg.mpr hu
  have he : poly (33/4) x =
      (477138160763320819430097371336704 * (x-(1))^0 * ((7/5)-x)^8 +
       3383138232461972485753551647539200 * (x-(1))^1 * ((7/5)-x)^7 +
       10272531561464810228721852528912384 * (x-(1))^2 * ((7/5)-x)^6 +
       17494559499453588354814697068502400 * (x-(1))^3 * ((7/5)-x)^5 +
       18443429318216012042528694916971999 * (x-(1))^4 * ((7/5)-x)^4 +
       12586844436845466072680139810815100 * (x-(1))^5 * ((7/5)-x)^3 +
       5642925528663471130783460482847034 * (x-(1))^6 * ((7/5)-x)^2 +
       1596620404855930724632828470018300 * (x-(1))^7 * ((7/5)-x)^1 +
       225136776259190456417111696806879 * (x-(1))^8 * ((7/5)-x)^0) /
      10000000000000000 := by
    unfold poly target
    ring
  rw [he]
  positivity

private lemma piece3 {x : ℝ} (hl : (7/5) ≤ x) (hu : x ≤ (4)) :
    0 ≤ poly (33/4) x := by
  have hp := sub_nonneg.mpr hl
  have hq := sub_nonneg.mpr hu
  have he : poly (33/4) x =
      (3602188420147047302673787148910064 * (x-(7/5))^0 * ((4)-x)^8 +
       50082783103806042798613068052700640 * (x-(7/5))^1 * ((4)-x)^7 +
       770517008594724229625590599638027784 * (x-(7/5))^2 * ((4)-x)^6 +
       5308084815866716879601577410737331880 * (x-(7/5))^3 * ((4)-x)^5 +
       17367382749400754955260647387981697439 * (x-(7/5))^4 * ((4)-x)^4 +
       29351041667185825167550484331660947820 * (x-(7/5))^5 * ((4)-x)^3 +
       25923099315522761697950926370432792514 * (x-(7/5))^6 * ((4)-x)^2 +
       11384550542853353108990576662773414660 * (x-(7/5))^7 * ((4)-x)^1 +
       1966538460643661951041413328022967199 * (x-(7/5))^8 * ((4)-x)^0) /
      509831700625000000000000 := by
    unfold poly target
    ring
  rw [he]
  positivity


private lemma weighted {p v t u R : ℝ} (hv : 0 < v) (ht : 0 < t)
    (hu : 0 < u) (he : t*u^3 = 1) (h : R^4 ≤ 256*p*v^3) :
    R ≤ p*t + 3*v*u := by
  let a := R/(4*v)
  have ha : a^4 * v ≤ p := by
    unfold a
    field_simp
    linarith
  have hb : a * (4*v) = R := div_mul_cancel₀ _ (by positivity)
  have hc := mul_le_mul_of_nonneg_right ha ht.le
  have hd := mul_le_mul_of_nonneg_right (FiveSections.tangent hu he a) hv.le
  linarith only [hb,hc,hd]

private lemma at_four {x t u : ℝ} (hx : x ∈ Set.Icc (1:ℝ) 4)
    (ht : 0 < t) (htx : t ≤ x) (hu : 0 < u) (he : t*u^3 = 1) :
    target 4 x ≤ 592*(4-x)*t + 3*(592*x+33*4)*u := by
  obtain ⟨hl,hh⟩ := hx
  by_cases h : x ≤ 7/2
  · apply weighted (by linarith) ht hu he
    have hp : 0 ≤ poly 4 x := by
      rcases le_total x (8/5) with e|e
      · exact piece0 hl e
      · exact piece1 e h
    unfold poly at hp
    linarith
  have H := mul_le_mul_of_nonneg_left (FiveSections.tangent hu he (63/100))
    (show 0 ≤ 592*x+33*4 by linarith)
  have hq := mul_le_mul_of_nonpos_left (htx.trans hh)
    (show 592*(4-x)-(592*x+33*4)*(63/100)^4 ≤ 0 by linarith)
  unfold target
  linarith only [H, hq, sq_nonneg (x-(4*592+82878159/25000-4*592*(63/100-(63/100)^4))/(2*592))]

private lemma at_upper {x t u : ℝ} (hx : x ∈ Set.Icc (1:ℝ) 4)
    (ht : 0 < t) (hu : 0 < u) (he : t*u^3 = 1) :
    target (33/4) x ≤ 592*(33/4-x)*t + 3*(592*x+33*(33/4))*u := by
  apply weighted (by linarith [hx.1]) ht hu he
  have hp : 0 ≤ poly (33/4) x := by
    rcases le_total x (7/5) with e|e
    · exact piece2 hx.1 e
    · exact piece3 e hx.2
  unfold poly at hp
  linarith

private lemma support {A x t u : ℝ} (hA : 4 ≤ A) (hB : A ≤ 33/4)
    (hx : x ∈ Set.Icc (1:ℝ) 4) (ht : 0 < t) (htx : t ≤ x)
    (hu : 0 < u) (he : t*u^3 = 1) :
    target A x ≤ 592*(A-x)*t + 3*(592*x+33*A)*u := by
  have l := mul_le_mul_of_nonneg_left (at_four hx ht htx hu he) (sub_nonneg.mpr hB)
  have r := mul_le_mul_of_nonneg_left (at_upper hx ht hu he) (sub_nonneg.mpr hA)
  unfold target at l r ⊢
  linarith only [l,r]

abbrev I := Fin 5

/-- Input from T60 §4. The variables u i are inverse cube roots of t i.
The quantities loss i j are twice the missing areas, with zero diagonal.
The arrays are summed over ordered pairs. -/
structure Data where
  A : ℝ
  a : I → ℝ
  t : I → ℝ
  u : I → ℝ
  p : I → I → ℝ
  z : I → I → ℝ
  loss : I → I → ℝ
  scale : 4 ≤ A
  box : ∀ i, a i ∈ Set.Icc (1:ℝ) 4
  total : ∑ i, a i = A + 4
  height : ∀ i, 0 < t i ∧ t i ≤ a i
  root_pos : ∀ i, 0 < u i
  root : ∀ i, t i * (u i)^3 = 1
  endpoint : ∀ i, ∑ j, p i j = A
  cap : ∀ i j, p j i ≤ a i
  positive : ∀ i j, 0 ≤ z i j
  rowSum : ∀ i, ∑ j, z i j ≤ A - a i + t i - 3*u i
  polygon : ∀ i j, loss i j ≤ p i j * (a i - t i) + p j i * z i j

def Data.H₂ (d : Data) : ℝ := d.A^2 - (∑ i, ∑ j, d.loss i j)/2

private lemma row (d : Data) (hA : d.A ≤ 33/4) (i : I) :
    625 * (∑ j, d.loss i j) ≤
      33*d.A^2 + 1184*d.A*d.a i - (592*(d.a i)^2 + target d.A (d.a i)) := by
  let v := 592*d.a i + 33*d.A
  have hv : 0 ≤ v := by unfold v; linarith [d.scale, (d.box i).1]
  have hw (j : I) : 625 * d.loss i j ≤
      d.p i j * (625*(d.a i-d.t i)) + v*d.z i j := by
    have h := mul_le_mul_of_nonneg_right
      (show 625*d.p j i ≤ v by
        unfold v; linarith [d.cap i j, (d.box i).2, d.scale]) (d.positive i j)
    linarith only [h, d.polygon i j]
  have h := sum_le_sum (s := univ) fun j _ => hw j
  rw [sum_add_distrib, ← sum_mul, d.endpoint, ← mul_sum, ← mul_sum] at h
  have ht := support d.scale hA (d.box i) (d.height i).1 (d.height i).2 (d.root_pos i) (d.root i)
  have hs := mul_le_mul_of_nonneg_left (d.rowSum i) hv
  unfold v at hs h
  linarith only [ht, hs, h]

/-- The unrestricted section calculation. The additional quadratic term
comes from summing the A-dependent slope of the minorant. -/
theorem improved (d : Data) (hA : d.A ≤ 33/4) :
    8135759/1000000 + 33/1250*(d.A-4)^2 ≤ d.H₂ := by
  have h := sum_le_sum (s := univ) fun i _ => row d hA i
  unfold target at h
  simp only [sum_sub_distrib, sum_add_distrib, ← mul_sum, sum_const, card_univ,
    Fintype.card_fin, nsmul_eq_mul, d.total] at h
  norm_num [I] at h
  unfold Data.H₂
  linarith only [h]

/-- The last step needs both normalized-volume comparisons in T60. -/
theorem ratio_bound (d : Data) {H : ℝ} (h₁ : d.A ≤ H) (h₂ : d.H₂ ≤ H) :
    256 / H ≤ 256000000 / 8135759 := by
  have h : 8135759/1000000 ≤ H := by
    by_cases e : d.A ≤ 33/4
    · linarith [improved d e, sq_nonneg (d.A-4)]
    · linarith
  rw [div_le_iff₀ (by linarith : 0 < H)]
  linarith

end EnclosingTetrahedron.CommonSections
